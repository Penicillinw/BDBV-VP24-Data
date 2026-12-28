#!/usr/bin/env python3
"""
WP2.2 step 2: low-end gap-atlas integration, upstream OBO & h2c retina repair,
zero-shot external holdout evaluation of WP2.1 frozen theta_hat vs Delta,
expanded hierarchical model fit, fixed I^2 (triple definition: no_d2 / d2_only /
d2_plus_o2), full strict LOAO (all folds + unique-pool dedup + atlas-stratified),
and expanded donor-level random-effect sensitivity (median-phi2 primary robust).

Reads WP2.1 outputs strictly read-only. Writes strictly wp2_2_* files inside
analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/.
"""
from __future__ import annotations

import json
import math
import pathlib
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp2_1_model as M  # read-only reuse of Obs, fit_model, fit_model_fixed_var, theta_summary

ROOT = pathlib.Path(r"<WORKSPACE>")
OBO_PATH = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/cl.obo"
LABEL_MAP_PATH = ROOT / "analysis/b5_harmonised_atlas_20260926/label_mapping.tsv"
B5_PAIRS_PATH = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/b5_matched_pairs.tsv"
B5_PB_PATH = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv"

GENES = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
MODULE = {
    "I": ["IFNAR1", "IFNAR2"],
    "III": ["IFNLR1", "IL10RB"],
    "P": ["ISG15", "MX1"],
}
FLOOR = 50
SEED = 20261220
Z975 = 1.959963984540054
TOL = 1e-7
MAX_ITER = 30000

# Exact one-to-one curated CL repair from analysis/h2c_photoreceptor_20260926/FINDINGS.md
H2C_RETINA_REPAIR = {
    "rod photoreceptor cells": "CL:0000604",
    "cone photoreceptor cells": "CL:0000573",
    "retinal amacrine cells": "CL:0000561",
    "retinal bipolar cells": "CL:0000748",
    "retinal horizontal cells": "CL:0000745",
    "m\u00fcller glia": "CL:0000636",
}

SPOTLIGHT_TYPES = [
    "retinal pigment epithelial cells",
    "rod photoreceptor cells",
    "cone photoreceptor cells",
    "retinal ganglion cells",
    "retinal bipolar cells",
    "retinal horizontal cells",
    "retinal amacrine cells",
    "m\u00fcller glia",
    "urothelial cells",
    "sertoli cells",
    "choroid plexus epithelial cells",
    "ependymal cells",
    "proximal tubule cells",
    "erythrocytes",
]

# Known developmental / degenerate flags
FETAL_ATLAS_PREFIXES = ("43dc52cb_",)
HCL_PREFIX = "2adb1f8a_"


def load_obo_fixed(obo_path: pathlib.Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    """
    Qualifier-safe Cell Ontology parser (fixes b5_common.parse_obo bug that kept
    {is_inferred="true"} on is_a lines). Uses regex for CL:\\d+ after is_a:/part_of.
    """
    parents: dict[str, set[str]] = {}
    labels: dict[str, str] = {}
    cur: str | None = None
    is_a_re = re.compile(r"^is_a:\s*(CL:\d+)\b")
    part_re = re.compile(r"^relationship:\s*part_of\s+(CL:\d+)\b")
    obsolete = False
    with obo_path.open(encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if line == "[Term]":
                cur = None
                obsolete = False
            elif line.startswith("id: "):
                tid = line[4:].strip()
                cur = tid if tid.startswith("CL:") else None
                if cur is not None:
                    parents.setdefault(cur, set())
            elif cur is not None:
                if line == "is_obsolete: true":
                    obsolete = True
                    parents.pop(cur, None)
                    labels.pop(cur, None)
                    cur = None
                elif not obsolete:
                    if line.startswith("name: "):
                        labels[cur] = line[6:].strip()
                    else:
                        m1 = is_a_re.match(line)
                        if m1:
                            parents[cur].add(m1.group(1))
                        else:
                            m2 = part_re.match(line)
                            if m2:
                                parents[cur].add(m2.group(1))
    return parents, labels


def ancestors(cl_id: str, parents: dict[str, set[str]], memo: dict[str, set[str]]) -> set[str]:
    if cl_id in memo:
        return memo[cl_id]
    seen = {cl_id}
    stack = [cl_id]
    while stack:
        node = stack.pop()
        for p in parents.get(node, ()):
            if p not in seen:
                seen.add(p)
                stack.append(p)
    memo[cl_id] = seen
    return seen


def build_mappings() -> tuple[dict[str, str], dict[str, str], dict]:
    lm = pd.read_csv(LABEL_MAP_PATH, sep="\t")
    arm_a = dict(zip(lm["hpa_cell_type"].astype(str), lm["cl_id"].astype(str)))
    # Check collateral conflict before adding h2c repair
    existing_cls = set(arm_a.values())
    existing_hpas = set(arm_a.keys())
    audit = []
    arm_b = dict(arm_a)
    for hpa, cid in H2C_RETINA_REPAIR.items():
        audit.append({
            "hpa_cell_type": hpa,
            "cl_id": cid,
            "already_in_b5_hpa": hpa in existing_hpas,
            "cl_shared_with_other_b5_type": cid in existing_cls,
        })
        arm_b[hpa] = cid
    return arm_a, arm_b, {"n_arm_a": len(arm_a), "n_arm_b": len(arm_b), "h2c_repair_audit": audit}


def match_new_atlases(
    pb_cl: pd.DataFrame,
    mapping: dict[str, str],
    parents: dict[str, set[str]],
    hpa_z: pd.DataFrame,
    floor: int = FLOOR,
    exclude_non_cl_from_stats: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, list[dict]]:
    """
    Match each atlas's n_cells>=floor CL terms to HPA cell types via reflexive
    is_a + part_of closure. Standardizes log10(CPM+1) across the atlas's valid
    n_cells>=floor labels (excluding non-'CL:' labels like 'unknown' by default;
    recorded explicitly).
    """
    memo: dict[str, set[str]] = {}
    hpa_delta = hpa_z.set_index("cell_type")["delta_frozen"].to_dict()
    stats_rows = []
    pair_rows = []
    atlas_summaries = []

    for atlas, grp in pb_cl.groupby("atlas"):
        src_tag = str(grp["source_tag"].iloc[0])
        use = grp[grp["n_cells"] >= floor].copy()
        if exclude_non_cl_from_stats:
            use_stats = use[use["cl_id"].astype(str).str.startswith("CL:")].copy()
        else:
            use_stats = use.copy()
        n_labels_all = int(len(use))
        n_labels_cl = int(len(use_stats))
        low_sd_genes = []
        stat_map: dict[str, tuple[float, float]] = {}
        for g in GENES:
            y = np.log10(use_stats[f"cpm_{g}"].to_numpy(float) + 1.0)
            mu = float(y.mean()) if len(y) else float("nan")
            sd = float(y.std(ddof=0)) if len(y) > 1 else 0.0
            stat_map[g] = (mu, sd)
            flag_low = (n_labels_cl < 5) or (sd < 0.05)
            if flag_low:
                low_sd_genes.append({"gene": g, "n_labels": n_labels_cl, "sd": sd})
            stats_rows.append({
                "atlas": atlas,
                "source_tag": src_tag,
                "gene": g,
                "n_labels": n_labels_cl,
                "n_labels_incl_non_cl": n_labels_all,
                "mean": mu,
                "sd": sd,
                "low_variance_flag": bool(flag_low),
            })

        # Determine matching terms per HPA type
        anc_by_term = {str(cid): ancestors(str(cid), parents, memo) for cid in use_stats["cl_id"].unique()}
        use_idx = use_stats.set_index("cl_id")
        matched_rows_this = []
        all_cl_set = set(use_stats["cl_id"].astype(str))
        for hpa, target_cl in sorted(mapping.items()):
            if hpa not in hpa_delta:
                continue
            hits = sorted(cid for cid, anc in anc_by_term.items() if target_cl in anc)
            if not hits:
                continue
            sub = use_idx.loc[hits]
            if isinstance(sub, pd.Series):
                sub = sub.to_frame().T
            lib = float(sub["lib_sum"].sum())
            ncells = int(sub["n_cells"].sum())
            rec: dict[str, Any] = {
                "hpa_cell_type": hpa,
                "cl_id": target_cl,
                "atlas": atlas,
                "source_tag": src_tag,
                "atlas_terms": ";".join(hits),
                "n_atlas_terms": len(hits),
                "n_cells": ncells,
                "lib_sum": lib,
                "covers_all_atlas_labels": (set(hits) == all_cl_set),
                "hpa_delta": float(hpa_delta[hpa]),
                "is_fetal": atlas.startswith(FETAL_ATLAS_PREFIXES),
                "is_hcl": atlas.startswith(HCL_PREFIX),
            }
            for g in GENES:
                cpm = float((sub[f"cpm_{g}"] * sub["lib_sum"]).sum() / lib) if lib > 0 else 0.0
                mu, sd = stat_map[g]
                rec[f"cpm_{g}"] = cpm
                rec[f"z_{g}"] = (math.log10(cpm + 1.0) - mu) / sd if sd > 0 else 0.0
            comps = [np.mean([math.log10(rec[f"cpm_{g}"] + 1.0) for g in gs]) for gs in MODULE.values()]
            rec["atlas_delta"] = float(np.mean(comps))
            matched_rows_this.append(rec)

        # Classify degeneracy / informativeness
        n_matched = len(matched_rows_this)
        any_all_pooled = any(r["covers_all_atlas_labels"] for r in matched_rows_this)
        if n_labels_cl <= 1:
            status = "degenerate_k1_excluded"
            reason = "Only 1 valid CL label >=50 cells; within-atlas z is identically 0"
        elif n_labels_cl == 2:
            status = "degenerate_k2_order_only"
            reason = "Only 2 valid CL labels >=50 cells; within-atlas z is +-1 (order-only check)"
        elif n_matched == 0:
            status = "no_matched_hpa_excluded"
            reason = "No matched HPA cell types"
        elif n_matched == 1 and any_all_pooled:
            status = "single_pooled_hpa_excluded"
            reason = "All atlas CL labels collapse into 1 HPA type; pooled z is mechanically ~0"
        elif any(stat_map[g][1] <= 0 for g in GENES):
            status = "zero_sd_gene_excluded"
            reason = "At least one panel gene has zero SD across atlas labels"
        else:
            status = "informative_included"
            reason = "Multi-label atlas with non-degenerate within-atlas z variance"

        for r in matched_rows_this:
            r["atlas_status"] = status
            pair_rows.append(r)
        atlas_summaries.append({
            "atlas": atlas,
            "source_tag": src_tag,
            "n_labels_all_ge50": n_labels_all,
            "n_labels_cl_ge50": n_labels_cl,
            "n_matched_hpa": n_matched,
            "atlas_status": status,
            "reason": reason,
            "has_all_pooled_pair": bool(any_all_pooled),
            "is_fetal": atlas.startswith(FETAL_ATLAS_PREFIXES),
            "low_variance_genes": low_sd_genes,
            "CL_0000706_n_cells": int(use.loc[use["cl_id"] == "CL:0000706", "n_cells"].sum()),
        })

    return pd.DataFrame(pair_rows), pd.DataFrame(stats_rows), atlas_summaries


def ols_stats(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    n = len(x)
    if n < 3 or np.std(x) == 0:
        return {"n": int(n), "slope": None, "intercept": None, "r2": None, "rmse_ols": None}
    A = np.column_stack([x, np.ones(n)])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    slope, intercept = float(coef[0]), float(coef[1])
    yhat = slope * x + intercept
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else None
    return {
        "n": int(n),
        "slope": slope,
        "intercept": intercept,
        "r2": float(r2) if r2 is not None else None,
        "rmse_ols": float(math.sqrt(ss_res / n)),
    }


def score_heldout_pairs(
    pairs_df: pd.DataFrame,
    lam: np.ndarray,
    sig2: np.ndarray,
    del2: np.ndarray,
    tau2: np.ndarray,
    omg2: np.ndarray,
    theta_mean_map: dict[str, float],
    theta_sd_map: dict[str, float],
    delta_z_map: dict[str, float],
) -> pd.DataFrame:
    rows = []
    for _, r in pairs_df.iterrows():
        c = str(r["hpa_cell_type"])
        n = float(r["n_cells"])
        zvec = np.array([float(r[f"z_{g}"]) for g in GENES], dtype=float)
        vg = sig2 + del2 + tau2 / n + omg2
        wg = lam / vg
        den = float(np.sum(lam * wg))
        s_obs = float(np.sum(wg * zvec) / den)
        var_obs = float(1.0 / den)
        tp = float(theta_mean_map[c])
        tsd = float(theta_sd_map[c])
        dp = float(delta_z_map[c])
        pvar = tsd ** 2 + var_obs
        cov_th = int(abs(s_obs - tp) <= Z975 * math.sqrt(pvar))
        cov_df = int(abs(s_obs - dp) <= Z975 * math.sqrt(var_obs))
        cov_ds = int(abs(s_obs - dp) <= Z975 * math.sqrt(pvar))
        rows.append({
            "atlas": r["atlas"],
            "source_tag": r.get("source_tag", "B5"),
            "hpa_cell_type": c,
            "cl_id": r["cl_id"],
            "n_cells": int(r["n_cells"]),
            "is_fetal": bool(r.get("is_fetal", False)),
            "is_hcl": bool(r.get("is_hcl", False)),
            "atlas_status": r.get("atlas_status", "informative_included"),
            "s_obs": s_obs,
            "var_obs": var_obs,
            "theta_pred": tp,
            "theta_sd": tsd,
            "pred_sd": math.sqrt(pvar),
            "residual_theta": s_obs - tp,
            "z_residual_theta": (s_obs - tp) / math.sqrt(pvar),
            "covered_theta": cov_th,
            "delta_pred": dp,
            "residual_delta": s_obs - dp,
            "covered_delta_fixed": cov_df,
            "covered_delta_same_width": cov_ds,
            **{f"z_{g}": float(r[f"z_{g}"]) for g in GENES},
        })
    return pd.DataFrame(rows)


def summarize_eval(df: pd.DataFrame, label: str) -> dict[str, Any]:
    if len(df) == 0:
        return {"label": label, "n": 0}
    s = df["s_obs"].to_numpy(float)
    tp = df["theta_pred"].to_numpy(float)
    dp = df["delta_pred"].to_numpy(float)
    rho_t, pt = spearmanr(s, tp) if len(df) >= 3 and np.std(tp) > 0 else (float("nan"), float("nan"))
    pr_t, ppr_t = pearsonr(s, tp) if len(df) >= 3 and np.std(tp) > 0 else (float("nan"), float("nan"))
    rho_d, pd_ = spearmanr(s, dp) if len(df) >= 3 and np.std(dp) > 0 else (float("nan"), float("nan"))
    pr_d, ppr_d = pearsonr(s, dp) if len(df) >= 3 and np.std(dp) > 0 else (float("nan"), float("nan"))
    res_t = s - tp
    res_d = s - dp
    # Deduplicated unique (atlas, z_6genes) pools
    acol = "atlas" if "atlas" in df.columns else "fold_atlas"
    ded = df.drop_duplicates(subset=[acol] + [f"z_{g}" for g in GENES])
    rho_t_ded = float(spearmanr(ded["s_obs"], ded["theta_pred"]).statistic) if len(ded) >= 3 else None
    rho_d_ded = float(spearmanr(ded["s_obs"], ded["delta_pred"]).statistic) if len(ded) >= 3 else None
    return {
        "label": label,
        "n_pairs": int(len(df)),
        "n_atlases": int(df[acol].nunique()),
        "n_unique_pools": int(len(ded)),
        "selection_shift": {
            "s_obs_mean": float(np.mean(s)),
            "theta_pred_mean": float(np.mean(tp)),
            "delta_pred_mean": float(np.mean(dp)),
        },
        "theta": {
            "coverage_count": int(df["covered_theta"].sum()),
            "coverage_fraction": float(df["covered_theta"].mean()),
            "spearman_rho": float(rho_t) if math.isfinite(rho_t) else None,
            "spearman_p": float(pt) if math.isfinite(pt) else None,
            "pearson_r": float(pr_t) if math.isfinite(pr_t) else None,
            "pearson_p": float(ppr_t) if math.isfinite(ppr_t) else None,
            "raw_rmse": float(math.sqrt(np.mean(res_t ** 2))),
            "raw_mae": float(np.mean(np.abs(res_t))),
            "raw_mean_resid": float(np.mean(res_t)),
            "ols": ols_stats(tp, s),
            "dedup_coverage_count": int(ded["covered_theta"].sum()),
            "dedup_coverage_fraction": float(ded["covered_theta"].mean()),
            "dedup_spearman_rho": rho_t_ded,
        },
        "delta": {
            "cov_fixed_count": int(df["covered_delta_fixed"].sum()),
            "cov_fixed_fraction": float(df["covered_delta_fixed"].mean()),
            "cov_same_width_count": int(df["covered_delta_same_width"].sum()),
            "cov_same_width_fraction": float(df["covered_delta_same_width"].mean()),
            "spearman_rho": float(rho_d) if math.isfinite(rho_d) else None,
            "spearman_p": float(pd_) if math.isfinite(pd_) else None,
            "pearson_r": float(pr_d) if math.isfinite(pr_d) else None,
            "pearson_p": float(ppr_d) if math.isfinite(ppr_d) else None,
            "raw_rmse": float(math.sqrt(np.mean(res_d ** 2))),
            "raw_mae": float(np.mean(np.abs(res_d))),
            "raw_mean_resid": float(np.mean(res_d)),
            "ols": ols_stats(dp, s),
            "dedup_cov_fixed_count": int(ded["covered_delta_fixed"].sum()),
            "dedup_cov_fixed_fraction": float(ded["covered_delta_fixed"].mean()),
            "dedup_spearman_rho": rho_d_ded,
        },
    }


def i2_per_cell_triple(fit: dict[str, Any], obs: M.Obs) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Fixed I^2 calculator reporting all 3 variance definitions (d2_only primary)."""
    lam, u = fit["lam"], fit["u"]
    sig2, del2, tau2, omg2 = fit["sigma2"], fit["delta2"], fit["tau2"], fit["omega2"]
    df = obs.df.copy()
    df["g"] = obs.gene_idx
    df["a"] = obs.atlas_idx
    atl = df[df["a"] >= 0]
    modes = {
        "d2_only": sig2 + del2,
        "no_d2": sig2,
        "d2_plus_o2": sig2 + del2 + omg2,
    }
    summaries: dict[str, Any] = {}
    rows_primary: list[dict[str, Any]] = []
    for mode, base_v in modes.items():
        sumQ = 0.0
        sumdf = 0.0
        i2_list = []
        n_gt05 = 0
        for cname in obs.cells:
            sub = atl[atl["cell"] == cname]
            if len(sub) == 0:
                continue
            pts = []
            for a in sorted(sub["atlas"].unique()):
                sa = sub[sub["atlas"] == a]
                gi = sa["g"].to_numpy()
                ai = obs.atlases.index(a)
                val = sa["z"].to_numpy() - u[ai, gi]
                vv = base_v[gi] + tau2[gi] / sa["n_cells"].to_numpy()
                den = float(np.sum(lam[gi] ** 2 / vv))
                num = float(np.sum(lam[gi] * val / vv))
                pts.append((a, num / den, 1.0 / den))
            k = len(pts)
            s = np.array([p[1] for p in pts])
            v = np.array([p[2] for p in pts])
            if k == 1:
                if mode == "d2_only":
                    rows_primary.append({
                        "cell": cname, "k_atlases": 1, "s_mean": float(s[0]), "s_var": float(v[0]),
                        "Q": np.nan, "df": 0, "I2": np.nan, "atlas_list": pts[0][0],
                    })
                continue
            w = 1.0 / v
            sbar = float(np.sum(w * s) / np.sum(w))
            Qc = float(np.sum(w * (s - sbar) ** 2))
            dfc = k - 1
            I2 = max(0.0, (Qc - dfc) / Qc) if Qc > 0 else 0.0
            sumQ += Qc
            sumdf += dfc
            i2_list.append(I2)
            if I2 > 0.5:
                n_gt05 += 1
            if mode == "d2_only":
                rows_primary.append({
                    "cell": cname, "k_atlases": k, "s_mean": sbar, "s_var": float(1.0 / np.sum(w)),
                    "Q": Qc, "df": dfc, "I2": float(I2), "atlas_list": ";".join(p[0] for p in pts),
                })
        summaries[mode] = {
            "n_cells_with_k_ge_2": len(i2_list),
            "sum_Q": float(sumQ),
            "sum_df": float(sumdf),
            "I2_pooled": float(max(0.0, (sumQ - sumdf) / sumQ)) if sumQ > 0 else None,
            "median_I2": float(np.median(i2_list)) if i2_list else None,
            "mean_I2": float(np.mean(i2_list)) if i2_list else None,
            "n_cells_I2_gt_0.5": int(n_gt05),
        }
    return pd.DataFrame(rows_primary), summaries


def _run_loao_fold(args: tuple) -> tuple[int, str, dict, list[dict]]:
    fold_id, hold_atlas, obs_df, init_map, delta_z_map, source_map = args
    train_df = obs_df[obs_df["atlas"] != hold_atlas].copy()
    test_df = obs_df[obs_df["atlas"] == hold_atlas].copy()
    tr_obs = M.Obs(train_df)
    init = np.array([init_map[c] for c in tr_obs.cells], dtype=float)
    fit = M.fit_model(tr_obs, n_iter=MAX_ITER, tol=TOL, theta_init=init)
    th_mean = {c: float(v) for c, v in zip(tr_obs.cells, fit["theta_mean"])}
    th_sd = {c: float(v) for c, v in zip(tr_obs.cells, fit["theta_sd"])}
    lam, sig2, del2, tau2, omg2 = fit["lam"], fit["sigma2"], fit["delta2"], fit["tau2"], fit["omega2"]

    pair_rows = []
    for cell, sub in test_df.groupby("cell"):
        sub = sub.set_index("gene").loc[GENES]
        zvec = sub["z"].to_numpy(float)
        n = float(sub["n_cells"].iloc[0])
        vg = sig2 + del2 + tau2 / n + omg2
        wg = lam / vg
        den = float(np.sum(lam * wg))
        s_obs = float(np.sum(wg * zvec) / den)
        var_obs = float(1.0 / den)
        tp = th_mean[cell]
        tsd = th_sd[cell]
        dp = delta_z_map[cell]
        pvar = tsd ** 2 + var_obs
        pair_rows.append({
            "fold_id": fold_id,
            "fold_atlas": hold_atlas,
            "source_tag": source_map[hold_atlas],
            "hpa_cell_type": cell,
            "n_cells": int(n),
            "s_obs": s_obs,
            "var_obs": var_obs,
            "theta_pred": tp,
            "theta_sd": tsd,
            "pred_sd": math.sqrt(pvar),
            "residual_theta": s_obs - tp,
            "z_residual_theta": (s_obs - tp) / math.sqrt(pvar),
            "covered_theta": int(abs(s_obs - tp) <= Z975 * math.sqrt(pvar)),
            "delta_pred": dp,
            "residual_delta": s_obs - dp,
            "covered_delta_fixed": int(abs(s_obs - dp) <= Z975 * math.sqrt(var_obs)),
            "covered_delta_same_width": int(abs(s_obs - dp) <= Z975 * math.sqrt(pvar)),
            **{f"z_{g}": float(zvec[i]) for i, g in enumerate(GENES)},
        })
    meta = {
        "fold_id": fold_id,
        "atlas": hold_atlas,
        "source_tag": source_map[hold_atlas],
        "n_pairs": len(pair_rows),
        "n_iter": int(fit["n_iter"]),
        "converged": bool(fit["converged"]),
        "dtheta_last": float(fit["trace_tail"][-1]),
    }
    return fold_id, hold_atlas, meta, pair_rows


def donor_sensitivity_expanded(
    obs_exp: M.Obs,
    fit_exp: dict[str, Any],
    hpa_z: pd.DataFrame,
    b5_pairs_df: pd.DataFrame,
    new_pairs_inc: pd.DataFrame,
    b5_stats_df: pd.DataFrame,
    new_stats_df: pd.DataFrame,
) -> dict[str, Any]:
    """Combine B5 donor PB + WP2.2 donor PB; median-phi2 primary robust, mean-phi2 upper bound."""
    dpb_b5 = pd.read_csv(HERE / "wp2_1_donor_pseudobulk.tsv", sep="\t")
    dpb_new = pd.read_csv(HERE / "wp2_2_new_donor_pseudobulk.tsv", sep="\t")
    keep_cols = ["atlas", "donor", "cl_id", "n_cells", "lib_sum"] + [f"cpm_{g}" for g in GENES]
    dpb = pd.concat([dpb_b5[keep_cols], dpb_new[keep_cols]], ignore_index=True)

    # Combine atlas label stats
    b5_st = b5_stats_df[["atlas", "gene", "n_labels", "mean", "sd"]].copy()
    new_st = new_stats_df[["atlas", "gene", "n_labels", "mean", "sd"]].copy()
    stats = pd.concat([b5_st, new_st], ignore_index=True).set_index(["atlas", "gene"])

    # Combine pair term mappings
    b5_mp = pd.read_csv(B5_PAIRS_PATH, sep="\t")[["hpa_cell_type", "atlas", "atlas_terms"]]
    pairs_all = pd.concat([
        b5_mp,
        new_pairs_inc[["hpa_cell_type", "atlas", "atlas_terms"]],
    ], ignore_index=True)

    dpb_by_atlas = {a: g for a, g in dpb.groupby("atlas")}
    phi_lists: dict[str, list[float]] = {g: [] for g in GENES}
    pair_nd: dict[tuple[str, str], int] = {}
    extreme_contributors: list[dict[str, Any]] = []
    n_pairs_nd_ge2 = 0
    for _, r in pairs_all.iterrows():
        atlas = str(r["atlas"])
        hpa = str(r["hpa_cell_type"])
        terms = set(str(r["atlas_terms"]).split(";"))
        sub_a = dpb_by_atlas.get(atlas)
        if sub_a is None:
            pair_nd[(hpa, atlas)] = 1
            continue
        sub = sub_a[sub_a["cl_id"].isin(terms)]
        if len(sub) == 0:
            pair_nd[(hpa, atlas)] = 1
            continue
        # pool per donor
        agg = {"n_cells": "sum", "lib_sum": "sum"}
        grp = sub.groupby("donor", as_index=False).agg(agg)
        donor_z: dict[str, np.ndarray] = {g: np.zeros(len(grp), float) for g in GENES}
        for i, d in enumerate(grp["donor"].tolist()):
            sd_ = sub[sub["donor"] == d]
            lib = float(sd_["lib_sum"].sum())
            for g in GENES:
                cpm = float((sd_[f"cpm_{g}"] * sd_["lib_sum"]).sum() / lib) if lib > 0 else 0.0
                mu = float(stats.loc[(atlas, g), "mean"])
                sdv = float(stats.loc[(atlas, g), "sd"])
                donor_z[g][i] = (math.log10(cpm + 1.0) - mu) / sdv if sdv > 0 else 0.0
        nd = len(grp)
        pair_nd[(hpa, atlas)] = nd
        if nd >= 2:
            n_pairs_nd_ge2 += 1
            for g in GENES:
                vv = float(np.var(donor_z[g], ddof=1))
                phi_lists[g].append(vv)
                if vv > 50.0:
                    extreme_contributors.append({
                        "atlas": atlas, "hpa_cell_type": hpa, "gene": g,
                        "within_pair_var": vv, "n_donors": int(nd),
                        "atlas_label_sd": float(stats.loc[(atlas, g), "sd"]),
                        "atlas_n_labels": int(stats.loc[(atlas, g), "n_labels"]),
                    })

    phi2_median = {g: float(np.median(phi_lists[g])) for g in GENES}
    phi2_mean = {g: float(np.mean(phi_lists[g])) for g in GENES}
    extreme_contributors.sort(key=lambda x: -x["within_pair_var"])

    # Run fixed-variance refits for median-phi2 (robust primary) and mean-phi2 (upper bound)
    atlas_cells = set(obs_exp.df.loc[obs_exp.df["atlas"] != "HPA", "cell"].unique())
    th_main = M.theta_summary(fit_exp, hpa_z, n_draws=20000, seed=SEED)
    top_main = set(th_main.nsmallest(20, "rank_theta")["cell_type"])
    bot_main = set(th_main.nlargest(20, "rank_theta")["cell_type"])
    main_idx = th_main.set_index("cell_type").loc[obs_exp.cells]

    results = {}
    for variant, phi_dict in [("median_phi2_primary", phi2_median), ("mean_phi2_upper_bound", phi2_mean)]:
        extra = np.zeros(len(obs_exp.df), dtype=float)
        for idx, (c, a, g) in enumerate(zip(obs_exp.df["cell"], obs_exp.df["atlas"], obs_exp.df["gene"])):
            if a == "HPA":
                continue
            nd = max(1, pair_nd.get((c, a), 1))
            extra[idx] = phi_dict[g] / nd
        refit = M.fit_model_fixed_var(
            obs_exp, fit_exp["sigma2"], fit_exp["delta2"], fit_exp["tau2"], fit_exp["omega2"],
            extra_var=extra, theta_init=fit_exp["theta_mean"], n_iter=20000, tol=TOL,
        )
        # Check zero-init same fixed point
        refit_z = M.fit_model_fixed_var(
            obs_exp, fit_exp["sigma2"], fit_exp["delta2"], fit_exp["tau2"], fit_exp["omega2"],
            extra_var=extra, theta_init=np.zeros(obs_exp.C), n_iter=20000, tol=TOL,
        )
        th_r = M.theta_summary(refit, hpa_z, n_draws=20000, seed=SEED)
        r_idx = th_r.set_index("cell_type").loc[obs_exp.cells]
        sd_ratio = r_idx["theta_sd"].to_numpy() / main_idx["theta_sd"].to_numpy()
        linked_mask = np.array([c in atlas_cells for c in obs_exp.cells])
        rho_r = float(spearmanr(r_idx["theta_mean"], main_idx["theta_mean"]).statistic)
        top_r = set(th_r.nsmallest(20, "rank_theta")["cell_type"])
        bot_r = set(th_r.nlargest(20, "rank_theta")["cell_type"])
        results[variant] = {
            "phi2_per_gene": phi_dict,
            "converged": bool(refit["converged"]),
            "n_iter": int(refit["n_iter"]),
            "zero_vs_warm_max_dtheta": float(np.max(np.abs(refit["theta_mean"] - refit_z["theta_mean"]))),
            "sd_ratio_all_median": float(np.median(sd_ratio)),
            "sd_ratio_linked_median": float(np.median(sd_ratio[linked_mask])),
            "sd_ratio_linked_max": float(np.max(sd_ratio[linked_mask])),
            "sd_ratio_hpa_only_median": float(np.median(sd_ratio[~linked_mask])),
            "spearman_vs_expanded_main": rho_r,
            "top20_overlap": len(top_main & top_r),
            "bottom20_overlap": len(bot_main & bot_r),
        }

    return {
        "n_pairs_total": int(len(pairs_all)),
        "n_pairs_nd_ge_2": int(n_pairs_nd_ge2),
        "n_donors_per_pair_median": float(np.median(list(pair_nd.values()))),
        "n_extreme_var_gt50": len(extreme_contributors),
        "top10_extreme_contributors": extreme_contributors[:10],
        "variants": results,
    }


def main() -> int:
    t0 = time.time()
    print("=== WP2.2 Analysis Pipeline ===", flush=True)

    # 1. Load frozen WP2.1 layer (read-only)
    hpa_z = pd.read_csv(HERE / "wp2_1_hpa_gene_z.tsv", sep="\t")
    b5_pairs = pd.read_csv(HERE / "wp2_1_pair_gene_z.tsv", sep="\t")
    b5_obs = pd.read_csv(HERE / "wp2_1_obs_long.tsv", sep="\t")
    b5_stats = pd.read_csv(HERE / "wp2_1_atlas_label_stats.tsv", sep="\t")
    wp21_ms = json.loads((HERE / "wp2_1_model_summary.json").read_text(encoding="utf-8"))
    wp21_th = pd.read_csv(HERE / "wp2_1_theta_posterior_154.tsv", sep="\t")
    wp21_loao = json.loads((HERE / "wp2_1_loao_summary.json").read_text(encoding="utf-8"))

    # Frozen delta z-standardized (ddof=0 over 154 HPA types)
    d_vals = hpa_z["delta_frozen"].to_numpy(float)
    d_z = (d_vals - d_vals.mean()) / d_vals.std(ddof=0)
    delta_z_map = dict(zip(hpa_z["cell_type"], d_z))
    wp21_tm_map = dict(zip(wp21_th["cell_type"], wp21_th["theta_mean"]))
    wp21_tsd_map = dict(zip(wp21_th["cell_type"], wp21_th["theta_sd"]))

    hy = wp21_ms["hyper"]
    lam21 = np.array([hy["lam"][g] for g in GENES], float)
    sig21 = np.array([hy["sigma2"][g] for g in GENES], float)
    del21 = np.array([hy["delta2"][g] for g in GENES], float)
    tau21 = np.array([hy["tau2"][g] for g in GENES], float)
    omg21 = np.array([hy["omega2"][g] for g in GENES], float)

    # 2. Load fixed OBO & mappings
    parents, cl_labels = load_obo_fixed(OBO_PATH)
    arm_a_map, arm_b_map, map_audit = build_mappings()
    print(f"[obo] loaded {len(parents)} CL terms (qualifier-safe parser); "
          f"arm_a={map_audit['n_arm_a']}, arm_b={map_audit['n_arm_b']}", flush=True)

    # Verify OBO fix caught mesothelial/Sertoli edge
    sertoli_anc = ancestors("CL:0000216", parents, {})
    obo_fix_verified = "CL:0000077" in sertoli_anc
    print(f"[obo-fix] CL:0000077 in ancestors(CL:0000216): {obo_fix_verified}", flush=True)

    # 3. Load newly extracted pseudobulk (7 H2 + newly downloaded HBCA choroid)
    pb_new = pd.read_csv(HERE / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t")
    pairs_a, stats_a, sum_a = match_new_atlases(pb_new, arm_a_map, parents, hpa_z)
    pairs_b, stats_b, sum_b = match_new_atlases(pb_new, arm_b_map, parents, hpa_z)

    # Save pair & stats tables
    pairs_b.to_csv(HERE / "wp2_2_new_pairs_armB.tsv", sep="\t", index=False, float_format="%.10g")
    pairs_a.to_csv(HERE / "wp2_2_new_pairs_armA.tsv", sep="\t", index=False, float_format="%.10g")
    stats_b.to_csv(HERE / "wp2_2_new_atlas_label_stats.tsv", sep="\t", index=False, float_format="%.10g")

    # Degenerate k=2 order check (7b75b2c4 photoreceptors: cone < rod)
    fovea = pairs_b[pairs_b["atlas"].str.startswith("7b75b2c4_")]
    fovea_order = []
    for _, r in fovea.iterrows():
        fovea_order.append({
            "hpa_cell_type": r["hpa_cell_type"], "cl_id": r["cl_id"], "n_cells": int(r["n_cells"]),
            "hpa_delta": float(r["hpa_delta"]), "wp21_theta": float(wp21_tm_map[r["hpa_cell_type"]]),
            "atlas_delta": float(r["atlas_delta"]),
            "atlas_z_mean6": float(np.mean([r[f"z_{g}"] for g in GENES])),
        })
    fovea_check = {"rows": fovea_order}
    if len(fovea_order) == 2:
        by_ct = {x["hpa_cell_type"]: x for x in fovea_order}
        cone, rod = by_ct.get("cone photoreceptor cells"), by_ct.get("rod photoreceptor cells")
        if cone and rod:
            fovea_check["cone_lt_rod_ref_delta"] = cone["hpa_delta"] < rod["hpa_delta"]
            fovea_check["cone_lt_rod_wp21_theta"] = cone["wp21_theta"] < rod["wp21_theta"]
            fovea_check["cone_lt_rod_atlas_z"] = cone["atlas_z_mean6"] < rod["atlas_z_mean6"]

    # Low-variance flags across BOTH B5 and new atlases
    b5_low_sd = b5_stats[(b5_stats["n_labels"] < 5) | (b5_stats["sd"] < 0.05)].to_dict("records")
    new_low_sd = stats_b[(stats_b["n_labels"] < 5) | (stats_b["sd"] < 0.05)].to_dict("records")

    # 4. ZERO-SHOT external holdout (WP2.1 frozen theta_hat -> brand-new informative atlases)
    inc_a = pairs_a[pairs_a["atlas_status"] == "informative_included"].copy()
    inc_b = pairs_b[pairs_b["atlas_status"] == "informative_included"].copy()
    zs_a = score_heldout_pairs(inc_a, lam21, sig21, del21, tau21, omg21, wp21_tm_map, wp21_tsd_map, delta_z_map)
    zs_b = score_heldout_pairs(inc_b, lam21, sig21, del21, tau21, omg21, wp21_tm_map, wp21_tsd_map, delta_z_map)
    zs_b.to_csv(HERE / "wp2_2_zero_shot_pairs_armB.tsv", sep="\t", index=False, float_format="%.10g")

    zs_summary = {
        "arm_A_all_informative": summarize_eval(zs_a, "Arm A (frozen B5) all informative new atlases"),
        "arm_A_no_hcl": summarize_eval(zs_a[~zs_a["is_hcl"]], "Arm A excluding 2adb1f8a (HCL)"),
        "arm_B_all_informative": summarize_eval(zs_b, "Arm B (+h2c retina) all informative new atlases"),
        "arm_B_no_hcl": summarize_eval(zs_b[~zs_b["is_hcl"]], "Arm B excluding 2adb1f8a (HCL)"),
        "arm_B_no_fetal": summarize_eval(zs_b[~zs_b["is_fetal"]], "Arm B excluding fetal gonad (43dc52cb)"),
        "arm_B_new_HBCA_choroid_only": summarize_eval(zs_b[zs_b["source_tag"] == "WP2_2_HBCA_choroid"], "Arm B new HBCA choroid atlases only"),
        "per_atlas_arm_B": {
            a: summarize_eval(sub, a) for a, sub in zs_b.groupby("atlas")
        },
    }
    print(f"[zero-shot Arm B] n={len(zs_b)} ({zs_b['atlas'].nunique()} atlases): "
          f"theta cov={zs_summary['arm_B_all_informative']['theta']['coverage_fraction']:.4f}, "
          f"rho={zs_summary['arm_B_all_informative']['theta']['spearman_rho']:.4f} | "
          f"delta fixed={zs_summary['arm_B_all_informative']['delta']['cov_fixed_fraction']:.4f}, "
          f"rho={zs_summary['arm_B_all_informative']['delta']['spearman_rho']:.4f}", flush=True)

    # Gap spotlight table (all appearances incl. degenerate flags)
    zs_all_b = score_heldout_pairs(pairs_b, lam21, sig21, del21, tau21, omg21, wp21_tm_map, wp21_tsd_map, delta_z_map)
    spot = zs_all_b[zs_all_b["hpa_cell_type"].isin(SPOTLIGHT_TYPES)].copy()
    spot["same_sign_vs_theta"] = np.sign(spot["s_obs"]) == np.sign(spot["theta_pred"])
    spot["same_sign_vs_delta"] = np.sign(spot["s_obs"]) == np.sign(spot["delta_pred"])
    spot.sort_values(["hpa_cell_type", "atlas"]).to_csv(HERE / "wp2_2_gap_spotlight.tsv", sep="\t", index=False, float_format="%.10g")

    # 5. EXPANDED HIERARCHICAL MODEL (18 B5 + informative new atlases, Arm B primary + Arm A sensitivity)
    def build_obs(base_obs: pd.DataFrame, new_inc: pd.DataFrame) -> pd.DataFrame:
        rows = []
        for _, r in new_inc.iterrows():
            for g in GENES:
                rows.append({
                    "cell": r["hpa_cell_type"],
                    "atlas": r["atlas"],
                    "gene": g,
                    "z": float(r[f"z_{g}"]),
                    "n_cells": int(r["n_cells"]),
                })
        return pd.concat([base_obs, pd.DataFrame(rows)], ignore_index=True)

    obs_exp_b = build_obs(b5_obs, inc_b)
    obs_exp_b.to_csv(HERE / "wp2_2_obs_long_expanded_armB.tsv", sep="\t", index=False, float_format="%.10g")
    O_b = M.Obs(obs_exp_b)
    init_map = delta_z_map
    init_b = np.array([init_map[c] for c in O_b.cells], float)
    fit_b = M.fit_model(O_b, n_iter=MAX_ITER, tol=TOL, theta_init=init_b)
    fit_b_zero = M.fit_model(O_b, n_iter=MAX_ITER, tol=TOL, theta_init=np.zeros(O_b.C))
    zw_diff_b = float(np.max(np.abs(fit_b["theta_mean"] - fit_b_zero["theta_mean"])))

    th_b = M.theta_summary(fit_b, hpa_z, n_draws=20000, seed=SEED)
    th_b.to_csv(HERE / "wp2_2_theta_posterior_154.tsv", sep="\t", index=False, float_format="%.8g")
    agree_b_delta = M.agreement_with_frozen(th_b)

    # Compare expanded theta vs WP2.1 theta
    m_th = th_b.merge(wp21_th[["cell_type", "theta_mean", "theta_sd", "rank_theta"]], on="cell_type", suffixes=("_wp22", "_wp21"))
    rho_22_21 = float(spearmanr(m_th["theta_mean_wp22"], m_th["theta_mean_wp21"]).statistic)
    top22 = set(th_b.nsmallest(20, "rank_theta")["cell_type"])
    bot22 = set(th_b.nlargest(20, "rank_theta")["cell_type"])
    top21 = set(wp21_th.nsmallest(20, "rank_theta")["cell_type"])
    bot21 = set(wp21_th.nlargest(20, "rank_theta")["cell_type"])
    atlas_cells_b = set(obs_exp_b.loc[obs_exp_b["atlas"] != "HPA", "cell"].unique())
    atlas_cells_21 = set(b5_obs.loc[b5_obs["atlas"] != "HPA", "cell"].unique())

    # Arm A expanded sensitivity
    obs_exp_a = build_obs(b5_obs, inc_a)
    O_a = M.Obs(obs_exp_a)
    fit_a = M.fit_model(O_a, n_iter=MAX_ITER, tol=TOL, theta_init=np.array([init_map[c] for c in O_a.cells], float))
    th_a = M.theta_summary(fit_a, hpa_z, n_draws=20000, seed=SEED)
    rho_ab = float(spearmanr(
        th_b.set_index("cell_type")["theta_mean"],
        th_a.set_index("cell_type").loc[th_b["cell_type"], "theta_mean"],
    ).statistic)

    # Fixed I^2 triple definition on expanded Arm B
    i2_df_b, i2_sums_b = i2_per_cell_triple(fit_b, O_b)
    i2_df_b.to_csv(HERE / "wp2_2_i2_per_cell_armB.tsv", sep="\t", index=False, float_format="%.8g")
    print(f"[expanded Arm B] atlases={O_b.A}, linked_cells={len(atlas_cells_b)} (was {len(atlas_cells_21)}), "
          f"iters={fit_b['n_iter']}, conv={fit_b['converged']}, zw_diff={zw_diff_b:.2e}, "
          f"I2(d2_only)={i2_sums_b['d2_only']['I2_pooled']:.4f} ({i2_sums_b['d2_only']['n_cells_I2_gt_0.5']} >0.5), "
          f"rho_vs_wp21={rho_22_21:.4f}, rho_vs_delta={agree_b_delta['spearman_theta_vs_frozen_delta']:.4f}", flush=True)

    # 6. Full strict LOAO across ALL expanded atlases (Arm B)
    loao_sum_path = HERE / "wp2_2_expanded_loao_summary.json"
    if "--reuse-loao" in sys.argv and loao_sum_path.exists():
        print("[LOAO] reusing existing wp2_2_expanded_loao_summary.json + wp2_2_expanded_loao_pairs.tsv", flush=True)
        loao_summary = json.loads(loao_sum_path.read_text(encoding="utf-8"))
        loao_df = pd.read_csv(HERE / "wp2_2_expanded_loao_pairs.tsv", sep="\t")
    else:
        b5_atlas_set = set(b5_obs["atlas"].unique()) - {"HPA"}
        source_map = {a: ("B5_18" if a in b5_atlas_set else str(inc_b.loc[inc_b["atlas"] == a, "source_tag"].iloc[0])) for a in O_b.atlases}
        fold_args = [(i + 1, a, obs_exp_b, init_map, delta_z_map, source_map) for i, a in enumerate(O_b.atlases)]
        fold_metas = []
        loao_rows = []
        print(f"[LOAO] running {len(fold_args)} folds with 3 workers...", flush=True)
        with ProcessPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(_run_loao_fold, fa) for fa in fold_args]
            for fut in as_completed(futs):
                fid, ha, meta, prows = fut.result()
                fold_metas.append(meta)
                loao_rows.extend(prows)
                print(f"  fold {fid:2d}/{len(fold_args)} {ha}: n={meta['n_pairs']}, it={meta['n_iter']}, conv={meta['converged']}", flush=True)
        fold_metas.sort(key=lambda x: x["fold_id"])
        loao_df = pd.DataFrame(loao_rows).sort_values(["fold_id", "hpa_cell_type"]).reset_index(drop=True)
        loao_df.to_csv(HERE / "wp2_2_expanded_loao_pairs.tsv", sep="\t", index=False, float_format="%.10g")

        loao_summary = {
            "n_folds": len(fold_metas),
            "all_converged": all(m["converged"] for m in fold_metas),
            "n_pairs_total": int(len(loao_df)),
            "all_folds": summarize_eval(loao_df, "All expanded LOAO folds"),
            "b5_18_folds": summarize_eval(loao_df[loao_df["source_tag"] == "B5_18"], "B5 18 atlas folds"),
            "new_atlas_folds": summarize_eval(loao_df[loao_df["source_tag"] != "B5_18"], "New WP2.2 atlas folds (H2 + HBCA choroid)"),
            "new_no_hcl": summarize_eval(loao_df[(loao_df["source_tag"] != "B5_18") & (~loao_df["fold_atlas"].str.startswith(HCL_PREFIX))], "New folds excl. 2adb1f8a"),
            "new_hbca_choroid_folds": summarize_eval(loao_df[loao_df["source_tag"] == "WP2_2_HBCA_choroid"], "New HBCA choroid folds only"),
            "folds": fold_metas,
        }
        loao_sum_path.write_text(json.dumps(loao_summary, ensure_ascii=False, indent=2), encoding="utf-8")

    # 7. Expanded donor random-effect sensitivity (median-phi2 primary robust)
    donor_sens = donor_sensitivity_expanded(O_b, fit_b, hpa_z, b5_pairs, inc_b, b5_stats, stats_b)
    (HERE / "wp2_2_donor_sensitivity.json").write_text(json.dumps(donor_sens, ensure_ascii=False, indent=2), encoding="utf-8")

    # 8. Master summary JSON
    summary = {
        "wp": "WP2.2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "obo_fix": {"parser": "regex CL:\\d+ qualifier-safe", "CL_0000077_in_ancestors_CL_0000216": obo_fix_verified},
        "mapping_audit": map_audit,
        "new_atlas_summaries_armB": sum_b,
        "new_atlas_summaries_armA": sum_a,
        "low_variance_qc": {"b5_flagged": b5_low_sd, "new_flagged": new_low_sd},
        "fovea_k2_order_only_check": fovea_check,
        "zero_shot_external_holdout": zs_summary,
        "expanded_model_armB": {
            "n_obs": int(len(obs_exp_b)),
            "n_cells": O_b.C,
            "n_atlases": O_b.A,
            "n_atlas_pairs": int(len(b5_pairs) + len(inc_b)),
            "n_linked_cells": len(atlas_cells_b),
            "new_linked_cells_added": sorted(atlas_cells_b - atlas_cells_21),
            "converged": bool(fit_b["converged"]),
            "n_iter": int(fit_b["n_iter"]),
            "dtheta_last": float(fit_b["trace_tail"][-1]),
            "zero_vs_warm_max_dtheta": zw_diff_b,
            "hyper": {
                "lam": dict(zip(GENES, map(float, fit_b["lam"]))),
                "sigma2": dict(zip(GENES, map(float, fit_b["sigma2"]))),
                "delta2": dict(zip(GENES, map(float, fit_b["delta2"]))),
                "tau2": dict(zip(GENES, map(float, fit_b["tau2"]))),
                "omega2": dict(zip(GENES, map(float, fit_b["omega2"]))),
            },
            "agreement_with_frozen_delta": agree_b_delta,
            "comparison_vs_wp21": {
                "spearman_theta_wp22_vs_wp21": rho_22_21,
                "top20_overlap": len(top22 & top21),
                "bottom20_overlap": len(bot22 & bot21),
                "armB_vs_armA_spearman": rho_ab,
            },
            "i2_triple_definition": i2_sums_b,
        },
        "expanded_loao_overview": {
            "n_folds": loao_summary["n_folds"],
            "all_converged": loao_summary["all_converged"],
            "n_pairs_total": loao_summary["n_pairs_total"],
            "all_theta_cov": loao_summary["all_folds"]["theta"]["coverage_fraction"],
            "all_theta_rho": loao_summary["all_folds"]["theta"]["spearman_rho"],
            "all_dedup_theta_cov": loao_summary["all_folds"]["theta"]["dedup_coverage_fraction"],
            "all_dedup_theta_rho": loao_summary["all_folds"]["theta"]["dedup_spearman_rho"],
            "all_delta_cov_fixed": loao_summary["all_folds"]["delta"]["cov_fixed_fraction"],
            "all_delta_rho": loao_summary["all_folds"]["delta"]["spearman_rho"],
            "new_theta_cov": loao_summary["new_atlas_folds"]["theta"]["coverage_fraction"],
            "new_theta_rho": loao_summary["new_atlas_folds"]["theta"]["spearman_rho"],
        },
        "expanded_donor_sensitivity_overview": donor_sens["variants"],
    }
    (HERE / "wp2_2_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"=== WP2.2 COMPLETE in {summary['elapsed_s']}s ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
