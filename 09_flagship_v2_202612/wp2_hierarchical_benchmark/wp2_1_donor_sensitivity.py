#!/usr/bin/env python3
"""
WP2.1 §3.1-B -- donor-level variance components and donor random-effect sensitivity.

Inputs (all read-only, frozen or produced by wp2_1_donor_pseudobulk.py):
  wp2_1_donor_pseudobulk.tsv        donor-level (atlas, donor, cl_id) pseudobulk
  wp2_1_pair_gene_z.tsv             140 B5-hierarchy pairs (+ per-atlas z stats)
  wp2_1_atlas_label_stats.tsv       per-(atlas, gene) mean/sd over n_cells>=50 labels
  wp2_1_model_summary.json          hyper-parameters of the main fit (lam/sigma2/delta2/tau2/omega2)
  wp2_1_obs_long.tsv                long observation table used by the main model
  wp2_1_theta_posterior_154.tsv     main-model posterior summary
  analysis/b5_harmonised_atlas_20260926/raw/b5_matched_pairs.tsv  (atlas_terms of the 140 pairs)

Steps:
  1. pool donor pseudobulk within each pair's atlas_terms (library-weighted) -> per-donor CPM
  2. log10(cpm+1) -> z with per-atlas mean/sd (identical to the main model standardisation)
  3. donor score  s_d = sum_g lam_g z_g / sum_g lam_g^2
  4. within-pair donor variance per gene -> phi_g^2 (mean over pairs with n_d >= 2, ddof=1)
  5. refit with wp2_1_model.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2,
     extra_var = phi_g^2 / n_donors(cell, atlas) for atlas observations, 0 for HPA)
  6. compare theta_sd / CI width ratios, theta_hat Spearman, top20/bottom20 overlap vs main model

Outputs (next to this script):
  wp2_1_donor_variance.json
  wp2_1_donor_sensitivity.json
  wp2_1_donor_sensitivity_theta.tsv
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp2_1_common as C  # noqa: E402
import wp2_1_model as M  # noqa: E402

OUT = C.OUTDIR
GENES = list(C.GENES)
SEED = C.SEED
Z_975 = M.Z_975
N_MC = 20000
OUT_VAR = OUT / "wp2_1_donor_variance.json"
OUT_SENS = OUT / "wp2_1_donor_sensitivity.json"
OUT_THETA = OUT / "wp2_1_donor_sensitivity_theta.tsv"


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    return obj


def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dist_stats(a) -> dict:
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        return {"n": 0}
    return {
        "n": int(a.size),
        "mean": float(a.mean()),
        "sd": float(a.std(ddof=1)) if a.size > 1 else 0.0,
        "median": float(np.median(a)),
        "q025": float(np.quantile(a, 0.025)),
        "q975": float(np.quantile(a, 0.975)),
        "min": float(a.min()),
        "max": float(a.max()),
    }


def main() -> int:
    t0 = time.time()
    print("[wp2_1_donor_sensitivity] start", flush=True)

    # ---------------------------------------------------------------- inputs
    summ = json.loads((OUT / "wp2_1_model_summary.json").read_text(encoding="utf-8"))
    hyper = summ["hyper"]
    lam = np.array([hyper["lam"][g] for g in GENES], dtype=float)
    sigma2 = np.array([hyper["sigma2"][g] for g in GENES], dtype=float)
    delta2 = np.array([hyper["delta2"][g] for g in GENES], dtype=float)
    tau2 = np.array([hyper["tau2"][g] for g in GENES], dtype=float)
    omega2 = np.array([hyper["omega2"][g] for g in GENES], dtype=float)
    lam_norm = float(np.sum(lam ** 2))
    print(f"  hyper lam={dict(zip(GENES, np.round(lam, 4)))}", flush=True)

    pairs = pd.read_csv(OUT / "wp2_1_pair_gene_z.tsv", sep="\t")
    mp = pd.read_csv(C.MATCHED_PAIRS, sep="\t")
    if "route" in mp.columns:
        mp = mp[mp["route"] == "B5-hierarchy"].copy()
    terms_df = mp[["hpa_cell_type", "cl_id", "atlas", "atlas_terms", "n_atlas_terms"]].copy()
    pj = pairs.merge(terms_df, on=["hpa_cell_type", "cl_id", "atlas"], how="left", suffixes=("", "_mp"))
    if len(pj) != 140:
        raise RuntimeError(f"pair/terms join != 140 rows: {len(pj)}")
    if pj["atlas_terms"].isna().any():
        raise RuntimeError("missing atlas_terms after join")
    if pj.duplicated(["hpa_cell_type", "cl_id", "atlas"]).any():
        raise RuntimeError("duplicate pair keys after join")
    nt_mismatch = int((pj["n_atlas_terms"] != pj["n_atlas_terms_mp"]).sum())
    if nt_mismatch:
        raise RuntimeError(f"n_atlas_terms mismatch for {nt_mismatch} pairs")
    print(f"  joined {len(pj)} pairs with atlas_terms ({pj['atlas'].nunique()} atlases)", flush=True)

    pb = pd.read_csv(OUT / "wp2_1_donor_pseudobulk.tsv", sep="\t")
    stats = pd.read_csv(OUT / "wp2_1_atlas_label_stats.tsv", sep="\t")
    stat_idx = stats.set_index(["atlas", "gene"])
    qc = json.loads((OUT / "wp2_1_donor_qc.json").read_text(encoding="utf-8"))

    # ---------------------------------------------------------------- pool donor pseudobulk to pairs
    pair_records: list[dict] = []
    pair_donor_rows: list[dict] = []
    pool_z_diffs: list[float] = []
    pool_cpm_diffs: list[float] = []
    z_bound: list[float] = []
    pair_ncell_diffs: list[int] = []
    missing_term_groups = 0
    t_pool = time.time()
    for r in pj.itertuples(index=False):
        terms = [t for t in str(r.atlas_terms).split(";") if t]
        sub = pb[(pb["atlas"] == r.atlas) & (pb["cl_id"].isin(terms))]
        if sub.empty:
            raise RuntimeError(f"no donor pseudobulk for pair {r.hpa_cell_type}/{r.atlas}/{r.atlas_terms}")
        present_terms = set(sub["cl_id"].unique())
        missing_term_groups += len([t for t in terms if t not in present_terms])

        # library-weighted pool across all donors (must reproduce the pair-level CPM/z)
        lib_all = float(sub["lib_sum"].sum())
        cpm_pool = {}
        for g in GENES:
            cg = float((sub[f"cpm_{g}"] * sub["lib_sum"]).sum())
            cpm_pool[g] = cg / lib_all if lib_all > 0 else 0.0
            pool_cpm_diffs.append(abs(cpm_pool[g] - float(getattr(r, f"cpm_{g}"))))
            mu = float(stat_idx.loc[(r.atlas, g), "mean"])
            sd = float(stat_idx.loc[(r.atlas, g), "sd"])
            zp = (math.log10(cpm_pool[g] + 1.0) - mu) / sd
            pool_z_diffs.append(abs(zp - float(getattr(r, f"z_{g}"))))
            if sd > 0:
                # bound on |dz| induced by the 4-dp rounding of the frozen pair CPM (half unit 5e-5)
                z_bound.append(5e-5 / ((cpm_pool[g] + 1.0) * math.log(10.0) * sd))

        # per-donor pooling
        donors = []
        for donor, s in sub.groupby("donor", sort=True):
            lib = float(s["lib_sum"].sum())
            nc = int(s["n_cells"].sum())
            zvals = {}
            for g in GENES:
                cg = float((s[f"cpm_{g}"] * s["lib_sum"]).sum())
                cpm = cg / lib if lib > 0 else 0.0
                mu = float(stat_idx.loc[(r.atlas, g), "mean"])
                sd = float(stat_idx.loc[(r.atlas, g), "sd"])
                zvals[g] = (math.log10(cpm + 1.0) - mu) / sd
            zvec = np.array([zvals[g] for g in GENES], dtype=float)
            score = float(np.dot(lam, zvec) / lam_norm)
            donors.append(
                {
                    "donor": str(donor),
                    "n_cells": nc,
                    "lib_sum": lib,
                    "z": {g: float(zvals[g]) for g in GENES},
                    "score": score,
                }
            )
        nd = len(donors)
        ncell_sum = int(sum(d["n_cells"] for d in donors))
        pair_ncell_diffs.append(ncell_sum - int(r.n_cells))
        scores = np.array([d["score"] for d in donors], dtype=float)
        zmat = np.array([[d["z"][g] for g in GENES] for d in donors], dtype=float)
        rec = {
            "hpa_cell_type": str(r.hpa_cell_type),
            "cl_id": str(r.cl_id),
            "atlas": str(r.atlas),
            "n_atlas_terms": int(r.n_atlas_terms),
            "atlas_terms": str(r.atlas_terms),
            "n_donors": int(nd),
            "n_cells": int(ncell_sum),
            "pair_n_cells": int(r.n_cells),
            "lib_sum": float(lib_all),
            "donor_score_mean": float(scores.mean()),
            "donor_score_sd": float(scores.std(ddof=1)) if nd >= 2 else None,
            "donor_score_min": float(scores.min()),
            "donor_score_max": float(scores.max()),
            "min_donor_n_cells": int(min(d["n_cells"] for d in donors)),
            "median_donor_n_cells": float(np.median([d["n_cells"] for d in donors])),
            "pair_atlas_delta": float(r.atlas_delta),
        }
        pair_records.append(rec)
        for d in donors:
            pair_donor_rows.append(
                {
                    "hpa_cell_type": str(r.hpa_cell_type),
                    "cl_id": str(r.cl_id),
                    "atlas": str(r.atlas),
                    "donor": d["donor"],
                    "n_cells": int(d["n_cells"]),
                    "score": float(d["score"]),
                    **{f"z_{g}": float(d["z"][g]) for g in GENES},
                }
            )
    pdr = pd.DataFrame(pair_donor_rows)
    print(f"  pooled donor pseudobulk into {len(pair_records)} pairs ({len(pdr)} pair-donor rows, {time.time()-t_pool:.1f}s)", flush=True)

    pool_validation = {
        "n_pairs": int(len(pair_records)),
        "n_pair_donor_rows": int(len(pdr)),
        "max_abs_cpm_diff_vs_pair_gene_z": float(max(pool_cpm_diffs)),
        "max_abs_z_diff_vs_pair_gene_z": float(max(pool_z_diffs)),
        "max_abs_z_diff_allowed_from_4dp_cpm_rounding": float(max(z_bound)),
        "n_cells_max_abs_diff_vs_pair_table": int(np.max(np.abs(np.array(pair_ncell_diffs, dtype=np.int64)))),
        "missing_term_groups": int(missing_term_groups),
        "note": "Donor rows pooled library-weighted within each pair's atlas_terms must reproduce the frozen pair-level CPM/z and n_cells. The frozen pair CPM comes from the B5 atlas pseudobulk TSV rounded to 4 decimals, so |dcpm| <= 5e-5 and |dz| is bounded by 5e-5 / ((cpm+1) ln10 sd).",
    }
    print(
        f"  pair validation: max|dz|={pool_validation['max_abs_z_diff_vs_pair_gene_z']:.3e} "
        f"max|dcpm|={pool_validation['max_abs_cpm_diff_vs_pair_gene_z']:.3e} "
        f"max|dn_cells|={pool_validation['n_cells_max_abs_diff_vs_pair_table']}",
        flush=True,
    )

    # ---------------------------------------------------------------- phi_g^2 and donor score variance
    nd_arr = np.array([r["n_donors"] for r in pair_records], dtype=int)
    multi = [r for r in pair_records if r["n_donors"] >= 2]
    single = [r for r in pair_records if r["n_donors"] < 2]
    phi2_samples = {g: [] for g in GENES}
    phi2_pair_vals: dict[str, list[tuple[float, dict]]] = {g: [] for g in GENES}
    score_vars = []
    score_dfs = []
    for r in multi:
        sub = pdr[(pdr["hpa_cell_type"] == r["hpa_cell_type"]) & (pdr["atlas"] == r["atlas"]) & (pdr["cl_id"] == r["cl_id"])]
        nd = len(sub)
        for g in GENES:
            v = float(np.var(sub[f"z_{g}"].to_numpy(float), ddof=1))
            phi2_samples[g].append(v)
            phi2_pair_vals[g].append((v, r))
        score_vars.append(float(np.var(sub["score"].to_numpy(float), ddof=1)))
        score_dfs.append(nd - 1)
    score_vars_arr = np.array(score_vars, dtype=float)
    phi2 = {g: float(np.mean(phi2_samples[g])) for g in GENES}
    phi2_median = {g: float(np.median(phi2_samples[g])) for g in GENES}
    phi2_dfw = {}
    for g in GENES:
        vals = np.array(phi2_samples[g], dtype=float)
        w = np.array(score_dfs, dtype=float)
        phi2_dfw[g] = float(np.sum(w * vals) / np.sum(w)) if np.sum(w) > 0 else 0.0
    top_phi2_contributors = {}
    for g in GENES:
        items = sorted(phi2_pair_vals[g], key=lambda t: -t[0])[:5]
        top_phi2_contributors[g] = [
            {
                "within_pair_variance": float(v),
                "hpa_cell_type": r["hpa_cell_type"],
                "atlas": r["atlas"],
                "n_donors": int(r["n_donors"]),
                "n_cells": int(r["n_cells"]),
                "min_donor_n_cells": int(r["min_donor_n_cells"]),
            }
            for v, r in items
        ]
    # predicted donor-score variance from phi^2 vs observed
    pred_score_var = float(np.sum(lam ** 2 * np.array([phi2[g] for g in GENES])) / lam_norm ** 2)
    score_sd = np.sqrt(score_vars_arr)
    donor_cells_all = pdr["n_cells"].to_numpy(float)
    donor_cell_diag = {
        "n_pair_donor_rows": int(len(pdr)),
        "n_lt5_cells": int((donor_cells_all < 5).sum()),
        "n_lt10_cells": int((donor_cells_all < 10).sum()),
        "share_lt5": float((donor_cells_all < 5).mean()),
        "share_lt10": float((donor_cells_all < 10).mean()),
        "min": float(donor_cells_all.min()),
        "median": float(np.median(donor_cells_all)),
        "max": float(donor_cells_all.max()),
        "note": "donor-level variance in z scale mixes biological donor variability with donor-level sampling noise (donors with few cells per pair can have extreme CPM/z), and atlases with few labels have small across-label sd, which inflates the z scale.",
    }
    print(f"  phi2 per gene = { {g: round(phi2[g], 5) for g in GENES} }", flush=True)
    print(
        f"  donor score sd distribution: mean={score_sd.mean():.4f} median={np.median(score_sd):.4f} "
        f"max={score_sd.max():.4f} | predicted var from phi2={pred_score_var:.5f} vs observed mean var={score_vars_arr.mean():.5f}",
        flush=True,
    )

    # ---------------------------------------------------------------- extra_var and refit
    obs_df = pd.read_csv(OUT / "wp2_1_obs_long.tsv", sep="\t")
    obs = M.Obs(obs_df)
    nd_map = {(r["hpa_cell_type"], r["atlas"]): int(r["n_donors"]) for r in pair_records}
    extra = np.zeros(len(obs_df), dtype=float)
    n_atlas_rows = 0
    n_missing_nd = 0
    for i, row in enumerate(obs_df.itertuples(index=False)):
        if row.atlas == "HPA":
            continue
        nd = nd_map.get((row.cell, row.atlas))
        if nd is None:
            n_missing_nd += 1
            continue
        extra[i] = phi2[row.gene] / float(nd)
        n_atlas_rows += 1
    if n_missing_nd:
        raise RuntimeError(f"missing n_donors for {n_missing_nd} atlas observation rows")
    extra_atlas = extra[obs.is_atlas]
    extra_desc = {
        "definition": "extra_var = phi_g^2 / n_donors(cell, atlas) for atlas observations; 0 for HPA observations",
        "n_obs": int(len(obs_df)),
        "n_atlas_obs": int(obs.is_atlas.sum()),
        "n_hpa_obs_extra_zero": int((~obs.is_atlas).sum()),
        "min": float(extra_atlas.min()),
        "median": float(np.median(extra_atlas)),
        "max": float(extra_atlas.max()),
        "mean": float(extra_atlas.mean()),
        "n_pairs_with_nd_ge_2": int(len(multi)),
        "n_pairs_with_nd_eq_1": int(len(single)),
        "nd_eq_1_handling": "pairs with n_donors==1 use extra_var = phi_g^2 / 1 (spec-sanctioned option 'use 1'); their 12 pair list is recorded in wp2_1_donor_variance.json -> pairs_with_nd_eq_1",
    }
    print(
        f"  extra_var assembled: n_atlas_obs={extra_desc['n_atlas_obs']} min={extra_desc['min']:.3e} "
        f"median={extra_desc['median']:.3e} max={extra_desc['max']:.3e}",
        flush=True,
    )

    main_th = pd.read_csv(OUT / "wp2_1_theta_posterior_154.tsv", sep="\t")
    hz = pd.read_csv(OUT / "wp2_1_hpa_gene_z.tsv", sep="\t")
    main_map = main_th.set_index("cell_type")
    theta_init = np.array([float(main_map.loc[c, "theta_mean"]) for c in obs.cells], dtype=float)

    t_fit = time.time()
    print("  refit control (extra_var=None) ...", flush=True)
    fit_ctrl = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=None)
    print(f"    n_iter={fit_ctrl['n_iter']} converged={fit_ctrl['converged']} ({time.time()-t_fit:.1f}s)", flush=True)
    t_fit = time.time()
    print("  refit donor random effect (extra_var=phi2/n_donors, zero init) ...", flush=True)
    fit_donor = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=extra)
    print(f"    n_iter={fit_donor['n_iter']} converged={fit_donor['converged']} ({time.time()-t_fit:.1f}s)", flush=True)
    t_fit = time.time()
    print("  refit donor random effect (warm start from main theta) ...", flush=True)
    fit_warm = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=extra, theta_init=theta_init)
    print(f"    n_iter={fit_warm['n_iter']} converged={fit_warm['converged']} ({time.time()-t_fit:.1f}s)", flush=True)

    th_ctrl = M.theta_summary(fit_ctrl, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")
    th_donor = M.theta_summary(fit_donor, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")
    th_warm = M.theta_summary(fit_warm, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")

    cells = list(main_th["cell_type"])
    # ---------------- main vs control (fixed hyper, no extra var): machinery check
    ctrl_dtheta = float(np.max(np.abs(th_ctrl.loc[cells, "theta_mean"].to_numpy() - main_th["theta_mean"].to_numpy())))
    ctrl_rho = spearmanr(th_ctrl.loc[cells, "theta_mean"].to_numpy(), main_th["theta_mean"].to_numpy())
    control_check = {
        "purpose": "fit_model_fixed_var with extra_var=None and the frozen hyper-parameters must reproduce the main posterior (validates the fixed-variance refit machinery).",
        "n_iter": int(fit_ctrl["n_iter"]),
        "converged": bool(fit_ctrl["converged"]),
        "max_abs_dtheta_vs_main": ctrl_dtheta,
        "spearman_vs_main": {"rho": float(ctrl_rho.statistic), "p": float(ctrl_rho.pvalue)},
        "max_abs_lam_diff_vs_main": float(np.max(np.abs(fit_ctrl["lam"] - lam))),
    }
    print(f"  control vs main: max|dtheta|={ctrl_dtheta:.3e} rho={ctrl_rho.statistic:.8f}", flush=True)

    warm_dtheta = float(np.max(np.abs(th_warm.loc[cells, "theta_mean"].to_numpy() - th_donor.loc[cells, "theta_mean"].to_numpy())))
    warm_sd = float(np.max(np.abs(th_warm.loc[cells, "theta_sd"].to_numpy() - th_donor.loc[cells, "theta_sd"].to_numpy())))
    warm_check = {
        "purpose": "zero-init vs warm-start (main theta) of the donor refit: same fixed point?",
        "n_iter_zero_init": int(fit_donor["n_iter"]),
        "n_iter_warm_start": int(fit_warm["n_iter"]),
        "max_abs_dtheta_zero_vs_warm": warm_dtheta,
        "max_abs_dtheta_sd_zero_vs_warm": warm_sd,
        "same_fixed_point_le_1e-6": bool(warm_dtheta <= 1e-6),
    }
    print(f"  zero-init vs warm-start: max|dtheta|={warm_dtheta:.3e} max|d_sd|={warm_sd:.3e}", flush=True)

    # ---------------- supplementary robustness: median-phi2 refit (guards against the heavy tail of pair-level phi2)
    phi2_med_vec = np.array([phi2_median[g] for g in GENES], dtype=float)
    extra_med = np.zeros(len(obs_df), dtype=float)
    for i, row in enumerate(obs_df.itertuples(index=False)):
        if row.atlas == "HPA":
            continue
        nd = nd_map[(row.cell, row.atlas)]
        extra_med[i] = phi2_med_vec[GENES.index(row.gene)] / float(nd)
    t_fit = time.time()
    print("  refit robustness variant (extra_var=median_phi2/n_donors) ...", flush=True)
    fit_med = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=extra_med)
    print(f"    n_iter={fit_med['n_iter']} converged={fit_med['converged']} ({time.time()-t_fit:.1f}s)", flush=True)
    th_med = M.theta_summary(fit_med, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")

    # ---------------- main vs donor refit comparison
    main_v = main_th.set_index("cell_type").loc[cells]
    don_v = th_donor.loc[cells]
    dm = main_v["theta_mean"].to_numpy(float)
    dd = don_v["theta_mean"].to_numpy(float)
    sdm = main_v["theta_sd"].to_numpy(float)
    sdd = don_v["theta_sd"].to_numpy(float)
    wmain = main_v["ci95_hi"].to_numpy(float) - main_v["ci95_lo"].to_numpy(float)
    wdon = don_v["ci95_hi"].to_numpy(float) - don_v["ci95_lo"].to_numpy(float)
    sd_ratio = sdd / sdm
    w_ratio = wdon / wmain
    rho_main_donor = spearmanr(dd, dm)
    top_main = list(main_th.nsmallest(20, "rank_theta")["cell_type"])
    bot_main = list(main_th.nlargest(20, "rank_theta")["cell_type"])
    top_don = list(th_donor.reset_index().nsmallest(20, "rank_theta")["cell_type"])
    bot_don = list(th_donor.reset_index().nlargest(20, "rank_theta")["cell_type"])
    atlas_linked_cells = set(pj["hpa_cell_type"])
    linked_mask = np.array([c in atlas_linked_cells for c in cells], dtype=bool)

    def _cmp_to_main(th_ref) -> dict:
        d2 = th_ref.loc[cells, "theta_mean"].to_numpy(float)
        s2 = th_ref.loc[cells, "theta_sd"].to_numpy(float)
        w2 = th_ref.loc[cells, "ci95_hi"].to_numpy(float) - th_ref.loc[cells, "ci95_lo"].to_numpy(float)
        r = s2 / sdm
        wr = w2 / wmain
        rho = spearmanr(d2, dm)
        top2 = list(th_ref.reset_index().nsmallest(20, "rank_theta")["cell_type"])
        bot2 = list(th_ref.reset_index().nlargest(20, "rank_theta")["cell_type"])
        return {
            "theta_sd_ratio": {**dist_stats(r), "n_gt_1": int((r > 1.0).sum()),
                               "n_eq_1_within_1e-9": int((np.abs(r - 1.0) <= 1e-9).sum())},
            "theta_sd_ratio_atlas_linked_cells": {
                **dist_stats(r[linked_mask]), "n_gt_1": int((r[linked_mask] > 1.0).sum())},
            "theta_sd_ratio_hpa_only_cells": {**dist_stats(r[~linked_mask]), "n_gt_1": int((r[~linked_mask] > 1.0).sum())},
            "ci_width": {
                "median_main": float(np.median(wmain)),
                "median_refit": float(np.median(w2)),
                "ratio_median": float(np.median(wr)),
                "ratio_max": float(np.max(wr)),
                "ratio_min": float(np.min(wr)),
                "ratio_q025": float(np.quantile(wr, 0.025)),
                "ratio_q975": float(np.quantile(wr, 0.975)),
                "ratio_max_cell": str(cells[int(np.argmax(wr))]),
            },
            "spearman_theta_mean_vs_main": {"rho": float(rho.statistic), "p": float(rho.pvalue)},
            "max_abs_delta_theta_mean_vs_main": float(np.max(np.abs(d2 - dm))),
            "mean_abs_delta_theta_mean_vs_main": float(np.mean(np.abs(d2 - dm))),
            "top20_overlap": int(len(set(top_main) & set(top2))),
            "bottom20_overlap": int(len(set(bot_main) & set(bot2))),
            "top20_entered_in_refit": sorted(set(top2) - set(top_main)),
            "top20_dropped_from_main": sorted(set(top_main) - set(top2)),
            "bottom20_entered_in_refit": sorted(set(bot2) - set(bot_main)),
            "bottom20_dropped_from_main": sorted(set(bot_main) - set(bot2)),
            "p_top20_sum_refit": float(th_ref["p_top20"].sum()),
            "p_bottom20_sum_refit": float(th_ref["p_bottom20"].sum()),
        }

    comparison = {
        "n_cells": int(len(cells)),
        "n_atlas_linked_cells": int(linked_mask.sum()),
        "n_hpa_only_cells": int((~linked_mask).sum()),
        **_cmp_to_main(th_donor),
        "p_top20_sum_main": float(main_th["p_top20"].sum()),
        "p_bottom20_sum_main": float(main_th["p_bottom20"].sum()),
        "mc_draws": int(N_MC),
        "mc_seed": int(SEED),
    }
    comparison_median_phi2 = {
        "description": "supplementary robustness refit using the median-over-pairs phi_g^2 instead of the mean (guards against the heavy right tail of pair-level donor variance); extra_var = median_phi2_g / n_donors",
        "extra_var_median": float(np.median(extra_med[obs.is_atlas])),
        "extra_var_max": float(np.max(extra_med[obs.is_atlas])),
        "refit": {"n_iter": int(fit_med["n_iter"]), "converged": bool(fit_med["converged"]),
                  "max_abs_lam_diff_vs_main": float(np.max(np.abs(fit_med["lam"] - lam)))},
        **_cmp_to_main(th_med),
    }
    print(
        f"  donor refit vs main: sd_ratio median={comparison['theta_sd_ratio']['median']:.4f} "
        f"max={comparison['theta_sd_ratio']['max']:.4f} | CI width ratio median={comparison['ci_width']['ratio_median']:.4f} "
        f"max={comparison['ci_width']['ratio_max']:.4f} | rho={rho_main_donor.statistic:.6f}",
        flush=True,
    )
    print(
        f"  atlas-linked cells (n={int(linked_mask.sum())}): sd_ratio median={comparison['theta_sd_ratio_atlas_linked_cells']['median']:.4f} "
        f"max={comparison['theta_sd_ratio_atlas_linked_cells']['max']:.4f} | hpa-only (n={int((~linked_mask).sum())}): "
        f"sd_ratio median={comparison['theta_sd_ratio_hpa_only_cells']['median']:.4f}",
        flush=True,
    )
    print(
        f"  top20 overlap={comparison['top20_overlap']}/20 bottom20 overlap={comparison['bottom20_overlap']}/20 | "
        f"median-phi2 variant: sd_ratio median={comparison_median_phi2['theta_sd_ratio']['median']:.4f} "
        f"max={comparison_median_phi2['theta_sd_ratio']['max']:.4f} rho={comparison_median_phi2['spearman_theta_mean_vs_main']['rho']:.6f}",
        flush=True,
    )

    # ---------------------------------------------------------------- rank changes top10
    tmp = pd.DataFrame(
        {
            "cell_type": cells,
            "delta_frozen": main_v["delta_frozen"].to_numpy(float),
            "theta_mean_main": dm,
            "theta_mean_donor": dd,
            "theta_sd_main": sdm,
            "theta_sd_donor": sdd,
            "rank_theta_main": main_v["rank_theta"].to_numpy(int),
            "rank_theta_donor": don_v["rank_theta"].to_numpy(int),
            "p_top20_main": main_v["p_top20"].to_numpy(float),
            "p_top20_donor": don_v["p_top20"].to_numpy(float),
            "p_bottom20_main": main_v["p_bottom20"].to_numpy(float),
            "p_bottom20_donor": don_v["p_bottom20"].to_numpy(float),
        }
    )
    tmp["rank_change"] = tmp["rank_theta_donor"] - tmp["rank_theta_main"]
    tmp["abs_rank_change"] = tmp["rank_change"].abs()
    top_rank_changes = (
        tmp.sort_values(["abs_rank_change", "cell_type"], ascending=[False, True])
        .head(10)[
            ["cell_type", "theta_mean_main", "theta_mean_donor", "rank_theta_main", "rank_theta_donor",
             "rank_change", "p_top20_main", "p_top20_donor"]
        ]
        .to_dict("records")
    )

    # ---------------------------------------------------------------- output theta table (main order)
    out_theta = pd.DataFrame(
        {
            "cell_type": cells,
            "delta_frozen": main_v["delta_frozen"].to_numpy(float),
            "theta_mean_main": dm,
            "theta_sd_main": sdm,
            "ci95_lo_main": main_v["ci95_lo"].to_numpy(float),
            "ci95_hi_main": main_v["ci95_hi"].to_numpy(float),
            "ci_width_main": wmain,
            "rank_theta_main": main_v["rank_theta"].to_numpy(int),
            "p_top20_main": main_v["p_top20"].to_numpy(float),
            "p_bottom20_main": main_v["p_bottom20"].to_numpy(float),
            "theta_mean_donor": dd,
            "theta_sd_donor": sdd,
            "ci95_lo_donor": don_v["ci95_lo"].to_numpy(float),
            "ci95_hi_donor": don_v["ci95_hi"].to_numpy(float),
            "ci_width_donor": wdon,
            "rank_theta_donor": don_v["rank_theta"].to_numpy(int),
            "p_top20_donor": don_v["p_top20"].to_numpy(float),
            "p_bottom20_donor": don_v["p_bottom20"].to_numpy(float),
            "theta_sd_ratio": sd_ratio,
            "ci_width_ratio": w_ratio,
            "delta_theta_mean": dd - dm,
            "rank_change": tmp["rank_change"].to_numpy(int),
        }
    )
    out_theta.to_csv(OUT_THETA, sep="\t", index=False, float_format="%.10g")
    print(f"  wrote {OUT_THETA.name}: {len(out_theta)} rows", flush=True)

    # ---------------------------------------------------------------- gates
    qc_n_atlases = int(qc["summary"]["n_atlases"])
    qc_nd = qc["summary"]["n_donors_per_atlas"]
    pb_nd = pb.groupby("atlas")["donor"].nunique().to_dict()
    n_donors_match_qc = bool(set(qc_nd) == set(pb_nd) and all(int(qc_nd[a]) == int(pb_nd[a]) for a in qc_nd))
    no_nan = bool(
        np.all(np.isfinite(dd)) and np.all(np.isfinite(dm)) and np.all(np.isfinite(sdd)) and np.all(np.isfinite(sdm))
        and np.all(np.isfinite(wdon)) and np.all(np.isfinite(wmain)) and np.all(np.isfinite(extra))
        and np.all(np.isfinite(extra_med))
    )
    gates = {
        "all_19_atlases_processed": bool(qc_n_atlases == 19 and pb["atlas"].nunique() == 19),
        "n_donors_match_qc": n_donors_match_qc,
        "n_pairs_eq_140": bool(len(pair_records) == 140),
        "pairs_n_cells_reconcile": bool(pool_validation["n_cells_max_abs_diff_vs_pair_table"] == 0),
        "all_donor_pseudobulk_n_cells_match_atlas_pseudobulk": bool(
            qc["gates"]["all_donor_pseudobulk_n_cells_match_atlas_pseudobulk"]
            and pool_validation["n_cells_max_abs_diff_vs_pair_table"] == 0
        ),
        "phi2_nonnegative": bool(all(v >= 0.0 for v in phi2.values()) and all(v >= 0.0 for v in phi2_median.values())),
        "refit_no_nan": no_nan,
        "refit_converged": bool(fit_donor["converged"] and fit_ctrl["converged"] and fit_warm["converged"] and fit_med["converged"]),
        "zero_vs_warm_same_fixed_point": bool(warm_dtheta <= 1e-6),
        "control_reproduces_main_le_1e-4": bool(ctrl_dtheta <= 1e-4),
        "pair_pool_reproduces_pair_cpm_le_5e-5": bool(pool_validation["max_abs_cpm_diff_vs_pair_gene_z"] <= 5.001e-5),
        "pair_pool_reproduces_pair_z_within_rounding_bound": bool(
            pool_validation["max_abs_z_diff_vs_pair_gene_z"]
            <= max(pool_validation["max_abs_z_diff_allowed_from_4dp_cpm_rounding"], 1e-6)
        ),
    }
    all_gates = bool(all(gates.values()))

    # ---------------------------------------------------------------- write variance JSON
    input_sha = {
        f: sha256_of(OUT / f)
        for f in (
            "wp2_1_donor_pseudobulk.tsv",
            "wp2_1_pair_gene_z.tsv",
            "wp2_1_atlas_label_stats.tsv",
            "wp2_1_model_summary.json",
            "wp2_1_obs_long.tsv",
            "wp2_1_theta_posterior_154.tsv",
        )
    }
    variance = {
        "meta": {
            "wp": "WP2.1",
            "section": "3.1-B donor variance components",
            "script": "wp2_1_donor_sensitivity.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "genes": GENES,
            "hyper_lam": {g: float(lam[k]) for k, g in enumerate(GENES)},
            "input_sha256": input_sha,
            "elapsed_s": None,
        },
        "n_atlases": int(pb["atlas"].nunique()),
        "n_donors_per_atlas": {str(k): int(v) for k, v in sorted(pb_nd.items())},
        "n_atlas_donor_pairs": int(sum(int(v) for v in pb_nd.values())),
        "n_pairs": int(len(pair_records)),
        "n_pairs_with_nd_ge_2": int(len(multi)),
        "n_pairs_with_nd_eq_1": int(len(single)),
        "n_donors_per_pair": {
            **dist_stats(nd_arr.astype(float)),
            "min": int(nd_arr.min()),
            "max": int(nd_arr.max()),
            "median": float(np.median(nd_arr)),
            "counts": {str(int(k)): int(v) for k, v in zip(*np.unique(nd_arr, return_counts=True))},
        },
        "pairs_with_nd_eq_1": [
            {"hpa_cell_type": r["hpa_cell_type"], "atlas": r["atlas"], "cl_id": r["cl_id"]} for r in single
        ],
        "phi2_per_gene": {g: float(phi2[g]) for g in GENES},
        "phi2_detail": {
            g: {
                "mean_over_pairs": float(phi2[g]),
                "median_over_pairs": float(phi2_median[g]),
                "df_weighted_mean": float(phi2_dfw[g]),
                "n_pairs": int(len(phi2_samples[g])),
                "definition": "within-pair across-donor variance of z_g (ddof=1), averaged (equal weight) over pairs with n_donors>=2",
            }
            for g in GENES
        },
        "top5_pair_phi2_contributors": top_phi2_contributors,
        "donor_cell_count_diagnostics": donor_cell_diag,
        "donor_score_sd_distribution": dist_stats(score_sd),
        "donor_score_var": {
            "observed_mean_over_pairs": float(score_vars_arr.mean()),
            "observed_median_over_pairs": float(np.median(score_vars_arr)),
            "predicted_from_phi2": pred_score_var,
            "score_definition": "s_d = sum_g lam_g z_g / sum_g lam_g^2",
            "n_pairs_used": int(len(score_vars_arr)),
        },
        "pair_validation": pool_validation,
        "per_pair_donor_scores": pair_records,
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "Donor-level z and scores are relative expression ordinations of the six IFN-tone genes; they are NOT IFN activity measurements and NOT viral phenotypes.",
            "phi_g^2 is a within-pair across-donor variance in the z scale; atlases with one donor (TS_kidney, TS_testis) contribute no within-atlas replication and pairs with n_donors=1 only inform the mean, not phi_g^2.",
            "Donor ids are atlas-scoped labels (same label across atlases is not assumed to be the same individual).",
            "phi_g^2 is a MIXTURE of biological donor variability and donor-level sampling noise: donors with few cells per pair can yield extreme CPM/z, and atlases with few labels (small across-label sd) inflate the z scale; the mean-over-pairs phi_g^2 is therefore heavy-tailed (mean >> median; see phi2_detail and top5_pair_phi2_contributors).",
        ],
    }

    sensitivity = {
        "meta": {
            "wp": "WP2.1",
            "section": "3.1-B donor random-effect sensitivity refit",
            "script": "wp2_1_donor_sensitivity.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "genes": GENES,
            "mc_draws": int(N_MC),
            "mc_seed": int(SEED),
            "metric_note": "theta is a dimensionless latent IFN-tone score; CI widths are conditional on the frozen hyper-parameters (empirical-Bayes point estimates).",
            "input_sha256": input_sha,
            "elapsed_s": None,
        },
        "hyper_used": {
            "lam": {g: float(lam[k]) for k, g in enumerate(GENES)},
            "sigma2": {g: float(sigma2[k]) for k, g in enumerate(GENES)},
            "delta2": {g: float(delta2[k]) for k, g in enumerate(GENES)},
            "tau2": {g: float(tau2[k]) for k, g in enumerate(GENES)},
            "omega2": {g: float(omega2[k]) for k, g in enumerate(GENES)},
            "source": "wp2_1_model_summary.json -> hyper (frozen main fit)",
        },
        "extra_var": extra_desc,
        "refit": {
            "n_iter": int(fit_donor["n_iter"]),
            "converged": bool(fit_donor["converged"]),
            "trace_tail": [float(x) for x in fit_donor["trace_tail"]],
            "lam_refit": {g: float(fit_donor["lam"][k]) for k, g in enumerate(GENES)},
            "max_abs_lam_diff_vs_main": float(np.max(np.abs(fit_donor["lam"] - lam))),
            "u_max_abs": float(np.max(np.abs(fit_donor["u"]))),
            "omega2_used": {g: float(omega2[k]) for k, g in enumerate(GENES)},
        },
        "control_no_extra_var": control_check,
        "zero_init_vs_warm_start": warm_check,
        "comparison": comparison,
        "comparison_median_phi2": comparison_median_phi2,
        "top10_rank_changes": top_rank_changes,
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "The donor random-effect refit re-estimates theta/lambda/u with variance components fixed at the frozen main-fit hyper-parameters plus extra_var = phi_g^2 / n_donors; it is a sensitivity check, not a replacement of the main model.",
            "theta_sd / CI width ratios quantify the extra uncertainty induced by donor-level sampling variance only; they do not include uncertainty in phi_g^2 or in the hyper-parameters themselves.",
            "The mean-over-pairs phi_g^2 is heavy-tailed (see wp2_1_donor_variance.json phi2_detail / top5_pair_phi2_contributors); the median-phi2 refit is reported as a supplementary robustness variant (comparison_median_phi2).",
            "Latent theta is a dimensionless relative IFN-tone ordering; it is NOT a validated restriction readout, NOT a viral titer and NOT virulence (D-024/D-025/D-026).",
        ],
    }
    variance["meta"]["elapsed_s"] = round(time.time() - t0, 2)
    sensitivity["meta"]["elapsed_s"] = round(time.time() - t0, 2)
    OUT_VAR.write_text(json.dumps(json_safe(variance), ensure_ascii=False, indent=2), encoding="utf-8")
    OUT_SENS.write_text(json.dumps(json_safe(sensitivity), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"  wrote {OUT_VAR.name} ({OUT_VAR.stat().st_size} B) and {OUT_SENS.name} ({OUT_SENS.stat().st_size} B)", flush=True)
    print(f"  gates: {json.dumps(gates)}", flush=True)
    print(f"  ALL_GATES_PASS={all_gates}  elapsed={time.time()-t0:.1f}s", flush=True)
    print("[wp2_1_donor_sensitivity] done", flush=True)
    return 0 if all_gates else 1


if __name__ == "__main__":
    sys.exit(main())
