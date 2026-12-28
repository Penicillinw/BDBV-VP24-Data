#!/usr/bin/env python3
"""
WP2.1 §3.1-B add-on (supplementary): FILTERED donor-variance sensitivity variant.

Motivation: the mean-over-pairs phi_g^2 reported in wp2_1_donor_variance.json is
heavy-tailed (pairs whose donor groups include a 1-cell donor, and atlases with a
tiny across-label sd, dominate).  This script adds a filtered variant that keeps
only (atlas, donor, pair) rows with n_cells >= 10 before computing phi_g^2, and
refits with extra_var = phi2_filtered_g / n_donors_used(cell, atlas).

It also re-derives the mean-phi2 and median-phi2 refits internally and checks them
against the stored wp2_1_donor_sensitivity.json / wp2_1_donor_variance.json values,
so the three-variant comparison table in the new JSON is self-contained.

Outputs (new file only; frozen files are read-only):
  wp2_1_donor_sensitivity_filtered.json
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
N_MC = 20000
MIN_DONOR_CELLS = 10
OUT_FILTERED = OUT / "wp2_1_donor_sensitivity_filtered.json"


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
    print("[wp2_1_donor_sensitivity_filtered] start", flush=True)

    summ = json.loads((OUT / "wp2_1_model_summary.json").read_text(encoding="utf-8"))
    hyper = summ["hyper"]
    lam = np.array([hyper["lam"][g] for g in GENES], dtype=float)
    sigma2 = np.array([hyper["sigma2"][g] for g in GENES], dtype=float)
    delta2 = np.array([hyper["delta2"][g] for g in GENES], dtype=float)
    tau2 = np.array([hyper["tau2"][g] for g in GENES], dtype=float)
    omega2 = np.array([hyper["omega2"][g] for g in GENES], dtype=float)
    lam_norm = float(np.sum(lam ** 2))

    stored_sens = json.loads((OUT / "wp2_1_donor_sensitivity.json").read_text(encoding="utf-8"))
    stored_var = json.loads((OUT / "wp2_1_donor_variance.json").read_text(encoding="utf-8"))

    pairs = pd.read_csv(OUT / "wp2_1_pair_gene_z.tsv", sep="\t")
    mp = pd.read_csv(C.MATCHED_PAIRS, sep="\t")
    if "route" in mp.columns:
        mp = mp[mp["route"] == "B5-hierarchy"].copy()
    terms_df = mp[["hpa_cell_type", "cl_id", "atlas", "atlas_terms", "n_atlas_terms"]].copy()
    pj = pairs.merge(terms_df, on=["hpa_cell_type", "cl_id", "atlas"], how="left", suffixes=("", "_mp"))
    if len(pj) != 140 or pj["atlas_terms"].isna().any():
        raise RuntimeError("pair/terms join failed")
    pb = pd.read_csv(OUT / "wp2_1_donor_pseudobulk.tsv", sep="\t")
    stats = pd.read_csv(OUT / "wp2_1_atlas_label_stats.tsv", sep="\t")
    stat_idx = stats.set_index(["atlas", "gene"])

    # ---------------------------------------------------------------- pool donor pseudobulk to pairs (same as wp2_1_donor_sensitivity.py)
    pair_records: list[dict] = []
    pair_donor_rows: list[dict] = []
    for r in pj.itertuples(index=False):
        terms = [t for t in str(r.atlas_terms).split(";") if t]
        sub = pb[(pb["atlas"] == r.atlas) & (pb["cl_id"].isin(terms))]
        if sub.empty:
            raise RuntimeError(f"no donor pseudobulk for pair {r.hpa_cell_type}/{r.atlas}")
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
            donors.append({"donor": str(donor), "n_cells": nc, "lib_sum": lib,
                           "z": {g: float(zvals[g]) for g in GENES}, "score": score})
        nd = len(donors)
        scores = np.array([d["score"] for d in donors], dtype=float)
        rec = {
            "hpa_cell_type": str(r.hpa_cell_type), "cl_id": str(r.cl_id), "atlas": str(r.atlas),
            "n_donors": int(nd), "n_cells": int(sum(d["n_cells"] for d in donors)),
            "donor_score_mean": float(scores.mean()),
            "donor_score_sd": float(scores.std(ddof=1)) if nd >= 2 else None,
        }
        pair_records.append(rec)
        for d in donors:
            pair_donor_rows.append({
                "hpa_cell_type": str(r.hpa_cell_type), "cl_id": str(r.cl_id), "atlas": str(r.atlas),
                "donor": d["donor"], "n_cells": int(d["n_cells"]), "score": float(d["score"]),
                **{f"z_{g}": float(d["z"][g]) for g in GENES},
            })
    pdr = pd.DataFrame(pair_donor_rows)
    print(f"  pooled {len(pdr)} pair-donor rows over {len(pair_records)} pairs ({time.time()-t0:.1f}s)", flush=True)

    # ---------------------------------------------------------------- phi2: mean / median / filtered
    def _subset(r) -> pd.DataFrame:
        return pdr[(pdr["hpa_cell_type"] == r["hpa_cell_type"]) & (pdr["atlas"] == r["atlas"]) & (pdr["cl_id"] == r["cl_id"])]

    # (a) original: pairs with total n_donors >= 2, all donors
    multi = [r for r in pair_records if r["n_donors"] >= 2]
    mean_samples = {g: [] for g in GENES}
    score_vars_mean = []
    dfs_mean = []
    for r in multi:
        sub = _subset(r)
        for g in GENES:
            mean_samples[g].append(float(np.var(sub[f"z_{g}"].to_numpy(float), ddof=1)))
        score_vars_mean.append(float(np.var(sub["score"].to_numpy(float), ddof=1)))
        dfs_mean.append(len(sub) - 1)
    phi2_mean = {g: float(np.mean(mean_samples[g])) for g in GENES}
    phi2_median = {g: float(np.median(mean_samples[g])) for g in GENES}

    # (b) filtered: only pair-donor rows with n_cells >= 10, pairs with n_donors_used >= 2
    kept_rows_total = int((pdr["n_cells"].to_numpy() >= MIN_DONOR_CELLS).sum())
    excl_rows_total = int((pdr["n_cells"].to_numpy() < MIN_DONOR_CELLS).sum())
    filt_samples = {g: [] for g in GENES}
    score_vars_f = []
    dfs_f = []
    nd_used_map: dict[tuple[str, str], int] = {}
    per_pair_filter: list[dict] = []
    for r in pair_records:
        sub = _subset(r)
        kept = sub[sub["n_cells"] >= MIN_DONOR_CELLS]
        ndu = int(len(kept))
        nd_used_map[(r["hpa_cell_type"], r["atlas"])] = ndu
        per_pair_filter.append({
            "hpa_cell_type": r["hpa_cell_type"], "atlas": r["atlas"], "cl_id": r["cl_id"],
            "n_donors_total": int(r["n_donors"]), "n_donors_used": ndu,
            "n_cells_total": int(r["n_cells"]),
            "n_cells_used": int(kept["n_cells"].sum()) if ndu else 0,
        })
        if ndu >= 2:
            for g in GENES:
                filt_samples[g].append(float(np.var(kept[f"z_{g}"].to_numpy(float), ddof=1)))
            score_vars_f.append(float(np.var(kept["score"].to_numpy(float), ddof=1)))
            dfs_f.append(ndu - 1)
    phi2_filtered = {g: float(np.mean(filt_samples[g])) for g in GENES}
    phi2_filtered_median = {g: float(np.median(filt_samples[g])) for g in GENES}
    phi2_filtered_dfw = {}
    for g in GENES:
        vals = np.array(filt_samples[g], dtype=float)
        w = np.array(dfs_f, dtype=float)
        phi2_filtered_dfw[g] = float(np.sum(w * vals) / np.sum(w)) if np.sum(w) > 0 else 0.0
    print(f"  phi2 mean (all rows)     = { {g: round(phi2_mean[g], 4) for g in GENES} }", flush=True)
    print(f"  phi2 filtered (>=10)     = { {g: round(phi2_filtered[g], 4) for g in GENES} }", flush=True)

    pairs_nd0 = [p for p in per_pair_filter if p["n_donors_used"] == 0]
    pairs_nd1 = [p for p in per_pair_filter if p["n_donors_used"] == 1]
    nd_used_arr = np.array([p["n_donors_used"] for p in per_pair_filter], dtype=int)
    print(
        f"  filter: rows {kept_rows_total}/{len(pdr)} kept ({excl_rows_total} excluded); "
        f"pairs nd_used>=2={len(filt_samples[GENES[0]])}, ==1={len(pairs_nd1)}, ==0={len(pairs_nd0)}",
        flush=True,
    )

    # ---------------------------------------------------------------- extra_var vectors
    obs_df = pd.read_csv(OUT / "wp2_1_obs_long.tsv", sep="\t")
    obs = M.Obs(obs_df)
    nd_all = {r["hpa_cell_type"] + "\x1f" + r["atlas"]: int(r["n_donors"]) for r in pair_records}

    def build_extra(phi_vec: np.ndarray, use_filtered_nd: bool) -> tuple[np.ndarray, int]:
        ex = np.zeros(len(obs_df), dtype=float)
        n_zero = 0
        for i, row in enumerate(obs_df.itertuples(index=False)):
            if row.atlas == "HPA":
                continue
            key = row.cell + "\x1f" + row.atlas
            if use_filtered_nd:
                nd = nd_used_map.get((row.cell, row.atlas), 0)
                if nd <= 0:
                    n_zero += 1
                    continue
            else:
                nd = nd_all[key]
            ex[i] = float(phi_vec[GENES.index(row.gene)]) / float(nd)
        return ex, n_zero

    extra_mean, _ = build_extra(np.array([phi2_mean[g] for g in GENES]), False)
    extra_med, _ = build_extra(np.array([phi2_median[g] for g in GENES]), False)
    extra_filt, n_zero_filt = build_extra(np.array([phi2_filtered[g] for g in GENES]), True)
    print(f"  extra_var filtered: median={np.median(extra_filt[obs.is_atlas]):.4f} max={extra_filt.max():.4f} "
          f"atlas obs with extra_var=0 (nd_used==0): {n_zero_filt}", flush=True)

    # ---------------------------------------------------------------- refits
    main_th = pd.read_csv(OUT / "wp2_1_theta_posterior_154.tsv", sep="\t")
    hz = pd.read_csv(OUT / "wp2_1_hpa_gene_z.tsv", sep="\t")
    cells = list(main_th["cell_type"])
    main_v = main_th.set_index("cell_type").loc[cells]
    dm = main_v["theta_mean"].to_numpy(float)
    sdm = main_v["theta_sd"].to_numpy(float)
    wmain = main_v["ci95_hi"].to_numpy(float) - main_v["ci95_lo"].to_numpy(float)
    main_map = main_th.set_index("cell_type")
    theta_init = np.array([float(main_map.loc[c, "theta_mean"]) for c in obs.cells], dtype=float)
    top_main = list(main_th.nsmallest(20, "rank_theta")["cell_type"])
    bot_main = list(main_th.nlargest(20, "rank_theta")["cell_type"])
    linked_mask = np.array([c in set(pj["hpa_cell_type"]) for c in cells], dtype=bool)

    def _cmp(th_ref: pd.DataFrame) -> dict:
        ref = th_ref.loc[cells]
        d2 = ref["theta_mean"].to_numpy(float)
        s2 = ref["theta_sd"].to_numpy(float)
        w2 = ref["ci95_hi"].to_numpy(float) - ref["ci95_lo"].to_numpy(float)
        r = s2 / sdm
        wr = w2 / wmain
        rho = spearmanr(d2, dm)
        top2 = list(th_ref.reset_index().nsmallest(20, "rank_theta")["cell_type"])
        bot2 = list(th_ref.reset_index().nlargest(20, "rank_theta")["cell_type"])
        return {
            "theta_sd_ratio": {"all_154": {"median": float(np.median(r)), "max": float(np.max(r)), "min": float(np.min(r)),
                                           "n_gt_1": int((r > 1.0).sum()), "n": int(len(r))},
                               "atlas_linked_38": {**{k: v for k, v in dist_stats(r[linked_mask]).items() if k in ("n", "median", "max", "min")},
                                                   "n_gt_1": int((r[linked_mask] > 1.0).sum())},
                               "hpa_only_116": {**{k: v for k, v in dist_stats(r[~linked_mask]).items() if k in ("n", "median", "max", "min")},
                                                "n_gt_1": int((r[~linked_mask] > 1.0).sum())}},
            "ci_width": {"median_main": float(np.median(wmain)), "median_refit": float(np.median(w2)),
                         "ratio_median": float(np.median(wr)), "ratio_max": float(np.max(wr)),
                         "ratio_min": float(np.min(wr)), "ratio_max_cell": str(cells[int(np.argmax(wr))])},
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

    fits = {}
    for label, ex in (("mean_phi2", extra_mean), ("median_phi2", extra_med), ("filtered_ncells_ge10", extra_filt)):
        t1 = time.time()
        fit = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=ex)
        th = M.theta_summary(fit, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")
        fits[label] = {"fit": fit, "theta": th}
        print(f"  refit {label:<22s} n_iter={fit['n_iter']} converged={fit['converged']} ({time.time()-t1:.1f}s)", flush=True)

    # warm-start check for the filtered variant
    fit_f = fits["filtered_ncells_ge10"]["fit"]
    fit_fw = M.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=extra_filt, theta_init=theta_init)
    th_fw = M.theta_summary(fit_fw, hz, n_draws=N_MC, seed=SEED).set_index("cell_type")
    th_f = fits["filtered_ncells_ge10"]["theta"]
    warm_dtheta = float(np.max(np.abs(th_f.loc[cells, "theta_mean"].to_numpy() - th_fw.loc[cells, "theta_mean"].to_numpy())))
    warm_sd = float(np.max(np.abs(th_f.loc[cells, "theta_sd"].to_numpy() - th_fw.loc[cells, "theta_sd"].to_numpy())))

    # ---------------------------------------------------------------- comparisons + cross-check vs stored
    cmp_mean = _cmp(fits["mean_phi2"]["theta"])
    cmp_med = _cmp(fits["median_phi2"]["theta"])
    cmp_filt = _cmp(fits["filtered_ncells_ge10"]["theta"])

    st_cmp = stored_sens["comparison"]
    st_med = stored_sens["comparison_median_phi2"]
    cross_check = {
        "phi2_mean_matches_stored_max_abs_diff": float(max(abs(phi2_mean[g] - stored_var["phi2_per_gene"][g]) for g in GENES)),
        "phi2_median_matches_stored_max_abs_diff": float(max(
            abs(phi2_median[g] - stored_var["phi2_detail"][g]["median_over_pairs"]) for g in GENES)),
        "mean_variant_vs_stored_sensitivity_json": {
            "theta_sd_ratio_median_abs_diff": float(abs(cmp_mean["theta_sd_ratio"]["all_154"]["median"] - st_cmp["theta_sd_ratio"]["median"])),
            "theta_sd_ratio_max_abs_diff": float(abs(cmp_mean["theta_sd_ratio"]["all_154"]["max"] - st_cmp["theta_sd_ratio"]["max"])),
            "ci_width_ratio_median_abs_diff": float(abs(cmp_mean["ci_width"]["ratio_median"] - st_cmp["ci_width"]["ratio_median"])),
            "ci_width_ratio_max_abs_diff": float(abs(cmp_mean["ci_width"]["ratio_max"] - st_cmp["ci_width"]["ratio_max"])),
            "spearman_rho_abs_diff": float(abs(cmp_mean["spearman_theta_mean_vs_main"]["rho"] - st_cmp["spearman_theta_mean_vs_main"]["rho"])),
            "top20_overlap_equal": bool(cmp_mean["top20_overlap"] == st_cmp["top20_overlap"]),
            "bottom20_overlap_equal": bool(cmp_mean["bottom20_overlap"] == st_cmp["bottom20_overlap"]),
            "max_abs_delta_theta_abs_diff": float(abs(cmp_mean["max_abs_delta_theta_mean_vs_main"] - st_cmp["max_abs_delta_theta_mean_vs_main"])),
        },
        "median_variant_vs_stored_sensitivity_json": {
            "theta_sd_ratio_median_abs_diff": float(abs(cmp_med["theta_sd_ratio"]["all_154"]["median"] - st_med["theta_sd_ratio"]["median"])),
            "theta_sd_ratio_max_abs_diff": float(abs(cmp_med["theta_sd_ratio"]["all_154"]["max"] - st_med["theta_sd_ratio"]["max"])),
            "spearman_rho_abs_diff": float(abs(cmp_med["spearman_theta_mean_vs_main"]["rho"] - st_med["spearman_theta_mean_vs_main"]["rho"])),
            "top20_overlap_equal": bool(cmp_med["top20_overlap"] == st_med["top20_overlap"]),
            "bottom20_overlap_equal": bool(cmp_med["bottom20_overlap"] == st_med["bottom20_overlap"]),
        },
    }

    # ---------------------------------------------------------------- variant summary table
    def _variant_row(label: str, phi: dict, ex: np.ndarray, cmp: dict, n_iter: int, converged: bool, lam_v: np.ndarray) -> dict:
        exa = ex[obs.is_atlas]
        return {
            "label": label,
            "phi2_per_gene": {g: float(phi[g]) for g in GENES},
            "extra_var": {"n_atlas_obs": int(obs.is_atlas.sum()), "min": float(exa.min()), "median": float(np.median(exa)),
                          "max": float(exa.max()), "mean": float(exa.mean())},
            "refit": {"n_iter": int(n_iter), "converged": bool(converged),
                      "max_abs_lam_diff_vs_main": float(np.max(np.abs(lam_v - lam)))},
            "theta_sd_ratio": cmp["theta_sd_ratio"],
            "ci_width": cmp["ci_width"],
            "spearman_theta_mean_vs_main": cmp["spearman_theta_mean_vs_main"],
            "max_abs_delta_theta_mean_vs_main": cmp["max_abs_delta_theta_mean_vs_main"],
            "top20_overlap": cmp["top20_overlap"],
            "bottom20_overlap": cmp["bottom20_overlap"],
            "top20_entered_in_refit": cmp["top20_entered_in_refit"],
            "top20_dropped_from_main": cmp["top20_dropped_from_main"],
            "bottom20_entered_in_refit": cmp["bottom20_entered_in_refit"],
            "bottom20_dropped_from_main": cmp["bottom20_dropped_from_main"],
        }

    variants = {
        "definition": "three donor random-effect sensitivity variants compared on the same 154 cells; all use fit_model_fixed_var with frozen main hyper-parameters and extra_var = phi_g^2 / n_donors(cell, atlas)",
        "mean_phi2": _variant_row("mean_phi2 (original, all pair-donor rows)", phi2_mean, extra_mean, cmp_mean,
                                  fits["mean_phi2"]["fit"]["n_iter"], fits["mean_phi2"]["fit"]["converged"], fits["mean_phi2"]["fit"]["lam"]),
        "median_phi2": _variant_row("median_phi2 (original robustness, median over pairs)", phi2_median, extra_med, cmp_med,
                                    fits["median_phi2"]["fit"]["n_iter"], fits["median_phi2"]["fit"]["converged"], fits["median_phi2"]["fit"]["lam"]),
        "filtered_ncells_ge10": _variant_row("filtered_ncells_ge10 (pair-donor rows with n_cells >= 10 only)", phi2_filtered, extra_filt, cmp_filt,
                                             fits["filtered_ncells_ge10"]["fit"]["n_iter"], fits["filtered_ncells_ge10"]["fit"]["converged"], fits["filtered_ncells_ge10"]["fit"]["lam"]),
    }

    score_sd_f = np.sqrt(np.array(score_vars_f, dtype=float)) if score_vars_f else np.array([])
    filt_detail = {
        g: {
            "mean_over_pairs": float(phi2_filtered[g]),
            "median_over_pairs": float(phi2_filtered_median[g]),
            "df_weighted_mean": float(phi2_filtered_dfw[g]),
            "n_pairs": int(len(filt_samples[g])),
            "min_over_pairs": float(np.min(filt_samples[g])) if filt_samples[g] else None,
            "max_over_pairs": float(np.max(filt_samples[g])) if filt_samples[g] else None,
        }
        for g in GENES
    }

    gates = {
        "filtered_phi2_nonnegative": bool(all(np.isfinite(v) and v >= 0.0 for v in phi2_filtered.values())),
        "filtered_refit_converged": bool(fit_f["converged"]),
        "filtered_refit_no_nan": bool(
            np.all(np.isfinite(th_f.loc[cells, "theta_mean"].to_numpy())) and np.all(np.isfinite(th_f.loc[cells, "theta_sd"].to_numpy()))
        ),
        "recomputed_mean_phi2_matches_stored_le_1e-12": bool(cross_check["phi2_mean_matches_stored_max_abs_diff"] <= 1e-12),
        "recomputed_mean_variant_matches_stored_le_1e-9": bool(
            max(cross_check["mean_variant_vs_stored_sensitivity_json"][k] for k in (
                "theta_sd_ratio_median_abs_diff", "theta_sd_ratio_max_abs_diff", "ci_width_ratio_median_abs_diff",
                "ci_width_ratio_max_abs_diff", "spearman_rho_abs_diff", "max_abs_delta_theta_abs_diff")) <= 1e-9
            and cross_check["mean_variant_vs_stored_sensitivity_json"]["top20_overlap_equal"]
            and cross_check["mean_variant_vs_stored_sensitivity_json"]["bottom20_overlap_equal"]
        ),
        "recomputed_median_variant_matches_stored_le_1e-9": bool(
            max(cross_check["median_variant_vs_stored_sensitivity_json"][k] for k in (
                "theta_sd_ratio_median_abs_diff", "theta_sd_ratio_max_abs_diff", "spearman_rho_abs_diff")) <= 1e-9
            and cross_check["median_variant_vs_stored_sensitivity_json"]["top20_overlap_equal"]
            and cross_check["median_variant_vs_stored_sensitivity_json"]["bottom20_overlap_equal"]
        ),
        "filtered_zero_init_vs_warm_start_same_fixed_point": bool(warm_dtheta <= 1e-6),
        "p_top20_sums_ok": bool(
            abs(cmp_filt["p_top20_sum_refit"] - 20.0) <= 0.5 and abs(cmp_filt["p_bottom20_sum_refit"] - 20.0) <= 0.5
        ),
    }
    all_gates = bool(all(gates.values()))

    out = {
        "meta": {
            "wp": "WP2.1",
            "section": "3.1-B add-on: filtered donor-variance sensitivity variant",
            "script": "wp2_1_donor_sensitivity_filtered.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "genes": GENES,
            "mc_draws": int(N_MC),
            "mc_seed": int(SEED),
            "min_donor_cells_filter": int(MIN_DONOR_CELLS),
            "note": "New file only; the original wp2_1_donor_sensitivity.json / wp2_1_donor_variance.json are read-only inputs and were not modified.",
            "input_sha256": {f: sha256_of(OUT / f) for f in (
                "wp2_1_donor_pseudobulk.tsv", "wp2_1_pair_gene_z.tsv", "wp2_1_atlas_label_stats.tsv",
                "wp2_1_model_summary.json", "wp2_1_obs_long.tsv", "wp2_1_theta_posterior_154.tsv",
                "wp2_1_donor_sensitivity.json", "wp2_1_donor_variance.json")},
            "elapsed_s": None,
        },
        "filter": {
            "rule": "keep (atlas, donor, pair) rows with n_cells >= 10 before computing within-pair donor variance; n_donors_used = number of kept donors in the pair",
            "min_donor_cells": int(MIN_DONOR_CELLS),
            "n_pair_donor_rows_total": int(len(pdr)),
            "n_rows_used": int(kept_rows_total),
            "n_rows_excluded": int(excl_rows_total),
            "share_rows_excluded": float(excl_rows_total / len(pdr)),
            "n_pairs_total": int(len(pair_records)),
            "n_pairs_with_nd_used_ge_2": int(len(filt_samples[GENES[0]])),
            "n_pairs_with_nd_used_eq_1": int(len(pairs_nd1)),
            "n_pairs_with_nd_used_eq_0": int(len(pairs_nd0)),
            "n_donors_used_per_pair": {
                **dist_stats(nd_used_arr.astype(float)),
                "counts": {str(int(k)): int(v) for k, v in zip(*np.unique(nd_used_arr, return_counts=True))},
            },
            "pairs_nd_used_eq_0": pairs_nd0,
            "pairs_nd_used_eq_1": pairs_nd1,
            "n_atlas_obs_with_extra_var_zero_due_to_nd_used_0": int(n_zero_filt),
        },
        "phi2_filtered_per_gene": {g: float(phi2_filtered[g]) for g in GENES},
        "phi2_filtered_detail": filt_detail,
        "donor_score_sd_distribution_filtered": dist_stats(score_sd_f),
        "donor_score_var_filtered": {
            "observed_mean_over_pairs": float(np.mean(score_vars_f)) if score_vars_f else None,
            "observed_median_over_pairs": float(np.median(score_vars_f)) if score_vars_f else None,
            "n_pairs_used": int(len(score_vars_f)),
        },
        "extra_var_filtered": {
            "definition": "extra_var = phi2_filtered_g / n_donors_used(cell, atlas) for atlas observations with n_donors_used >= 1; 0 for HPA observations and for atlas observations whose pair has n_donors_used == 0",
            "n_obs": int(len(obs_df)),
            "n_atlas_obs": int(obs.is_atlas.sum()),
            "n_hpa_obs_extra_zero": int((~obs.is_atlas).sum()),
            "n_atlas_obs_extra_zero_due_to_nd_used_0": int(n_zero_filt),
            "min": float(extra_filt[obs.is_atlas].min()),
            "median": float(np.median(extra_filt[obs.is_atlas])),
            "max": float(extra_filt[obs.is_atlas].max()),
            "mean": float(extra_filt[obs.is_atlas].mean()),
        },
        "refit_filtered": {
            "n_iter": int(fit_f["n_iter"]),
            "converged": bool(fit_f["converged"]),
            "trace_tail": [float(x) for x in fit_f["trace_tail"]],
            "lam_refit": {g: float(fit_f["lam"][k]) for k, g in enumerate(GENES)},
            "max_abs_lam_diff_vs_main": float(np.max(np.abs(fit_f["lam"] - lam))),
            "u_max_abs": float(np.max(np.abs(fit_f["u"]))),
        },
        "zero_init_vs_warm_start_filtered": {
            "n_iter_zero_init": int(fit_f["n_iter"]),
            "n_iter_warm_start": int(fit_fw["n_iter"]),
            "max_abs_dtheta_zero_vs_warm": warm_dtheta,
            "max_abs_dtheta_sd_zero_vs_warm": warm_sd,
            "same_fixed_point_le_1e-6": bool(warm_dtheta <= 1e-6),
        },
        "comparison_filtered": {
            "n_cells": int(len(cells)),
            "n_atlas_linked_cells": int(linked_mask.sum()),
            "n_hpa_only_cells": int((~linked_mask).sum()),
            **cmp_filt,
            "p_top20_sum_main": float(main_th["p_top20"].sum()),
            "p_bottom20_sum_main": float(main_th["p_bottom20"].sum()),
            "mc_draws": int(N_MC),
            "mc_seed": int(SEED),
        },
        "report": {
            "phi2_filtered_per_gene": {g: float(phi2_filtered[g]) for g in GENES},
            "theta_sd_ratio": {"all_154": {"median": cmp_filt["theta_sd_ratio"]["all_154"]["median"], "max": cmp_filt["theta_sd_ratio"]["all_154"]["max"]},
                               "atlas_linked_38": {"median": cmp_filt["theta_sd_ratio"]["atlas_linked_38"]["median"], "max": cmp_filt["theta_sd_ratio"]["atlas_linked_38"]["max"]},
                               "hpa_only_116": {"median": cmp_filt["theta_sd_ratio"]["hpa_only_116"]["median"], "max": cmp_filt["theta_sd_ratio"]["hpa_only_116"]["max"]}},
            "ci_width": cmp_filt["ci_width"],
            "spearman_theta_mean_vs_main": cmp_filt["spearman_theta_mean_vs_main"],
            "top20_overlap": cmp_filt["top20_overlap"],
            "bottom20_overlap": cmp_filt["bottom20_overlap"],
            "top20_entered_in_refit": cmp_filt["top20_entered_in_refit"],
            "top20_dropped_from_main": cmp_filt["top20_dropped_from_main"],
            "bottom20_entered_in_refit": cmp_filt["bottom20_entered_in_refit"],
            "bottom20_dropped_from_main": cmp_filt["bottom20_dropped_from_main"],
        },
        "variants": variants,
        "cross_check_vs_stored_json": cross_check,
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "Filtered variant keeps only pair-donor rows with n_cells >= 10; it reduces donor-level sampling noise but discards 322/1334 pair-donor rows (24.1%) and some pairs lose all donors (needing extra_var=0) or drop to one donor (no variance estimable).",
            "phi_g^2 is a within-pair across-donor variance in the z scale; it mixes biological donor variability with residual donor-level sampling noise and reflects the per-atlas label standardisation scale of the frozen main model.",
            "All three variants are sensitivity checks: theta is a dimensionless latent IFN-tone ordering; it is NOT IFN activity, NOT a viral titer, NOT validated restriction and NOT virulence (D-024/D-025/D-026).",
        ],
    }
    out["meta"]["elapsed_s"] = round(time.time() - t0, 2)
    OUT_FILTERED.write_text(json.dumps(json_safe(out), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"  wrote {OUT_FILTERED.name} ({OUT_FILTERED.stat().st_size} B)", flush=True)
    print(f"  filtered comparison: sd_ratio all(median/max)={cmp_filt['theta_sd_ratio']['all_154']['median']:.4f}/{cmp_filt['theta_sd_ratio']['all_154']['max']:.4f} "
          f"atlas-linked={cmp_filt['theta_sd_ratio']['atlas_linked_38']['median']:.4f}/{cmp_filt['theta_sd_ratio']['atlas_linked_38']['max']:.4f} "
          f"hpa-only={cmp_filt['theta_sd_ratio']['hpa_only_116']['median']:.4f}/{cmp_filt['theta_sd_ratio']['hpa_only_116']['max']:.4f}", flush=True)
    print(f"  filtered: ci_width ratio median/max={cmp_filt['ci_width']['ratio_median']:.4f}/{cmp_filt['ci_width']['ratio_max']:.4f} "
          f"rho={cmp_filt['spearman_theta_mean_vs_main']['rho']:.6f} top20={cmp_filt['top20_overlap']}/20 bottom20={cmp_filt['bottom20_overlap']}/20", flush=True)
    print(f"  gates: {json.dumps(gates)}", flush=True)
    print(f"  ALL_GATES_PASS={all_gates}  elapsed={time.time()-t0:.1f}s", flush=True)
    print("[wp2_1_donor_sensitivity_filtered] done", flush=True)
    return 0 if all_gates else 1


if __name__ == "__main__":
    sys.exit(main())
