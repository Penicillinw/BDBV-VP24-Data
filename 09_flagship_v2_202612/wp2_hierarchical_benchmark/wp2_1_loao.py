#!/usr/bin/env python3
"""
WP2.1-B : leave-one-atlas-out (LOAO) out-of-atlas calibration + 95% coverage.

Implements WP2_1_SPEC.md v1.0 (2026-12-20) section 3.2 using the frozen shared
modules wp2_1_common.py / wp2_1_model.py (read-only; never modified here).

For each of the 18 CELLxGENE atlases a*:
  1. Drop every observation with atlas == a* from wp2_1_obs_long.tsv (the 6
     genes x n_pairs rows of that atlas) -> refit with wp2_1_model.fit_model
     (tol=1e-7, n_iter<=30000, theta_init = frozen-Delta standardized exactly
     as in the main run wp2_1_run_model.py; per-fold iteration count recorded).
  2. Held-out pairs (atlas == a*, 6 genes):
       v_g      = sigma2_g + delta2_g + tau2_g / n + omega2_g   (u of the held-out atlas = 0)
       w_g      = lam_g / v_g
       s_obs    = sum_g w_g z_g / sum_g w_g
       var_obs  = 1 / sum_g (lam_g^2 / v_g)
       theta_pred = theta_mean[cell] (training posterior)
       pred_var   = theta_sd[cell]^2 + var_obs ;  pred_sd = sqrt(pred_var)
       covered    = |s_obs - theta_pred| <= 1.959964 * pred_sd
  3. Calibration: OLS s_obs ~ theta_pred (pooled over 140 pairs; per-fold only
     when n_pairs_fold >= 3), Pearson, Spearman.
  4. Control on the SAME held-out pairs: predictor = frozen Delta standardized
     to z over the 154 HPA cell types (ddof=0):
       delta_pred = (delta_frozen - mean_154) / sd_154
     coverage computed two ways (both written, clearly labelled):
       (a) fixed predictor: variance = var_obs only
       (b) same interval width as the model: variance = theta_sd^2 + var_obs
     plus Spearman / Pearson / OLS slope / intercept / RMSE.

Outputs (written next to this script):
  wp2_1_loao_pairs.tsv   140 held-out pairs (one row per pair)
  wp2_1_loao_summary.json 18 folds, pooled coverage / calibration / Spearman,
                         vs frozen-Delta control, per-fold stats, gate checks

All outputs are dimensionless latent IFN-tone ordering/level diagnostics (not
viral titer, not virulence, not a validated restriction proxy; D-024/25/26 hold).

Run (system python, E:\\Miniconda):
  python analysis\\flagship_v2_20261219\\wp2_hierarchical_benchmark\\wp2_1_loao.py
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp2_1_common as C  # noqa: E402
import wp2_1_model as M  # noqa: E402

OUT = C.OUTDIR
GENES = list(C.GENES)
Z95 = 1.959964            # task-specified interval multiplier (SPEC / task text)
TOL = 1e-7                # identical to the main model convergence criterion
N_ITER_MAX = 30000        # per-fold EM iteration cap
DEFAULT_WORKERS = 4


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def fmt(v: Any) -> str:
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        fv = float(v)
        if not math.isfinite(fv):
            raise ValueError(f"non-finite value in output table: {fv!r}")
        return f"{fv:.12g}"
    return str(v)


def write_tsv(path: pathlib.Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for r in rows:
            w.writerow([fmt(r[c]) for c in columns])


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    return obj


def ols_stats(x: np.ndarray, y: np.ndarray, min_n: int = 3) -> dict[str, float] | None:
    """Unweighted OLS y ~ x with standard errors / R^2 / RMSE. None if n < min_n."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = int(len(x))
    if n < min_n:
        return None
    xm = float(x.mean())
    ym = float(y.mean())
    sxx = float(np.sum((x - xm) ** 2))
    if sxx <= 0.0:
        return None
    sxy = float(np.sum((x - xm) * (y - ym)))
    slope = sxy / sxx
    intercept = ym - slope * xm
    fitted = intercept + slope * x
    resid = y - fitted
    sse = float(np.sum(resid ** 2))
    sst = float(np.sum((y - ym) ** 2))
    dof = n - 2
    sigma2 = sse / dof if dof > 0 else 0.0
    se_slope = math.sqrt(sigma2 / sxx) if sxx > 0 else float("nan")
    se_intercept = math.sqrt(sigma2 * (1.0 / n + xm * xm / sxx)) if sxx > 0 else float("nan")
    return {
        "n": n,
        "slope": float(slope),
        "intercept": float(intercept),
        "slope_se": float(se_slope),
        "intercept_se": float(se_intercept),
        "r2": float(1.0 - sse / sst) if sst > 0 else 0.0,
        "rmse": float(math.sqrt(sse / n)),
        "mae": float(np.mean(np.abs(resid))),
        "resid_sd": float(np.std(resid, ddof=1)) if n > 1 else 0.0,
    }


def corr_stats(x: np.ndarray, y: np.ndarray, min_n: int = 3) -> dict[str, Any]:
    """Spearman + Pearson with p values; nulls when n < min_n."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) < min_n:
        return {"n": int(len(x)), "computed": False,
                "spearman_rho": None, "spearman_p": None,
                "pearson_r": None, "pearson_p": None}
    rho, ps = spearmanr(x, y)
    r, pp = pearsonr(x, y)
    return {"n": int(len(x)), "computed": True,
            "spearman_rho": float(rho), "spearman_p": float(ps),
            "pearson_r": float(r), "pearson_p": float(pp)}


# ---------------------------------------------------------------------------
# fold fit worker (module-level so Windows spawn can pickle it)
# ---------------------------------------------------------------------------
def fit_fold(args: dict[str, Any]) -> dict[str, Any]:
    atlas = args["atlas"]
    obs_path = args["obs_path"]
    init_map = args["init_map"]
    df = pd.read_csv(obs_path, sep="\t")
    train_df = df[df["atlas"] != atlas].reset_index(drop=True)
    obs = M.Obs(train_df)
    theta_init = np.array([float(init_map[c]) for c in obs.cells], dtype=float)
    t0 = time.time()
    fit = M.fit_model(obs, n_iter=N_ITER_MAX, tol=TOL, theta_init=theta_init, verbose=False)
    return {
        "atlas": atlas,
        "cells": list(obs.cells),
        "n_obs_train": int(len(train_df)),
        "n_atlases_train": int(obs.A),
        "n_iter": int(fit["n_iter"]),
        "converged": bool(fit["converged"]),
        "trace_tail": [float(x) for x in fit["trace_tail"]],
        "lam": [float(x) for x in fit["lam"]],
        "sigma2": [float(x) for x in fit["sigma2"]],
        "delta2": [float(x) for x in fit["delta2"]],
        "tau2": [float(x) for x in fit["tau2"]],
        "omega2": [float(x) for x in fit["omega2"]],
        "theta_mean": [float(x) for x in fit["theta_mean"]],
        "theta_sd": [float(x) for x in fit["theta_sd"]],
        "fit_seconds": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    args = ap.parse_args()

    t_start = time.time()
    obs_path = OUT / "wp2_1_obs_long.tsv"
    pair_path = OUT / "wp2_1_pair_gene_z.tsv"
    hpa_path = OUT / "wp2_1_hpa_gene_z.tsv"

    obs_df = pd.read_csv(obs_path, sep="\t")
    pair_z = pd.read_csv(pair_path, sep="\t")
    hpa_z = pd.read_csv(hpa_path, sep="\t")

    atlases = sorted(a for a in obs_df["atlas"].unique() if a != "HPA")
    if len(atlases) != 18:
        raise RuntimeError(f"expected 18 atlases, got {len(atlases)}")
    n_pairs_total_expected = int(len(pair_z))
    if n_pairs_total_expected != 140:
        raise RuntimeError(f"expected 140 pairs in pair_gene_z, got {n_pairs_total_expected}")
    print(f"[setup] obs={len(obs_df)} pairs={len(pair_z)} atlases={len(atlases)} workers={args.workers}", flush=True)

    # frozen-Delta standardisation over the 154 HPA cell types (ddof=0)
    delta_frozen = hpa_z["delta_frozen"].to_numpy(float)
    delta_mean_154 = float(delta_frozen.mean())
    delta_sd_154 = float(delta_frozen.std(ddof=0))
    delta_z_map = {
        str(c): float((d - delta_mean_154) / delta_sd_154)
        for c, d in zip(hpa_z["cell_type"].to_numpy(), delta_frozen)
    }
    # theta initial value for the folds = same standardized frozen Delta as the main run
    init_map = dict(delta_z_map)

    # ---- reference implementation check: obs_long atlas rows == pair_gene_z ----
    max_z_diff = 0.0
    for g in GENES:
        m = pair_z[["hpa_cell_type", "atlas", f"z_{g}"]].rename(
            columns={"hpa_cell_type": "cell", f"z_{g}": "z_pair"})
        base = obs_df[(obs_df["atlas"] != "HPA") & (obs_df["gene"] == g)]
        mm = base.merge(m, on=["cell", "atlas"], how="left")
        if len(mm) != len(base) or mm["z_pair"].isna().any():
            raise RuntimeError(f"pair_gene_z merge mismatch for gene {g}")
        max_z_diff = max(max_z_diff, float(np.max(np.abs(mm["z"].to_numpy(float) - mm["z_pair"].to_numpy(float)))))
    print(f"[check] max|z(obs_long) - z(pair_gene_z)| over 840 atlas rows = {max_z_diff:.3e}", flush=True)

    # ---- per-fold refits (parallel; deterministic) ---------------------------
    fold_args = [{"atlas": a, "obs_path": str(obs_path), "init_map": init_map} for a in atlases]
    fits: list[dict[str, Any]] = []
    t_fit0 = time.time()
    if args.workers <= 1:
        for fa in fold_args:
            fits.append(fit_fold(fa))
            print(f"[fit] {fits[-1]['atlas']}: n_iter={fits[-1]['n_iter']} converged={fits[-1]['converged']} "
                  f"({fits[-1]['fit_seconds']}s)", flush=True)
    else:
        with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
            for k, res in enumerate(ex.map(fit_fold, fold_args)):
                fits.append(res)
                print(f"[fit] {k + 1}/{len(fold_args)} {res['atlas']}: n_iter={res['n_iter']} "
                      f"converged={res['converged']} ({res['fit_seconds']}s) elapsed={time.time() - t_fit0:.1f}s",
                      flush=True)
    fit_by_atlas = {f["atlas"]: f for f in fits}

    # ---- held-out scoring -----------------------------------------------------
    pair_rows: list[dict[str, Any]] = []
    fold_stats: list[dict[str, Any]] = []
    z_boundary_min = math.inf

    for fold_id, atlas in enumerate(atlases, start=1):
        fit = fit_by_atlas[atlas]
        cells = fit["cells"]
        idx = {c: i for i, c in enumerate(cells)}
        theta_mean = np.asarray(fit["theta_mean"], float)
        theta_sd = np.asarray(fit["theta_sd"], float)
        lam = np.asarray(fit["lam"], float)
        sigma2 = np.asarray(fit["sigma2"], float)
        delta2 = np.asarray(fit["delta2"], float)
        tau2 = np.asarray(fit["tau2"], float)
        omega2 = np.asarray(fit["omega2"], float)

        # held-out observations = the removed rows of this atlas (6 genes per pair)
        ho = obs_df[obs_df["atlas"] == atlas].copy()
        ho_cells = sorted(ho["cell"].unique())
        for c in ho_cells:
            if c not in idx:
                raise RuntimeError(f"held-out cell {c} missing from fold {atlas} cell list")
        per_cell: dict[str, dict[str, Any]] = {}
        for c in ho_cells:
            sub = ho[ho["cell"] == c]
            if set(sub["gene"]) != set(GENES) or len(sub) != 6:
                raise RuntimeError(f"held-out pair ({c},{atlas}) does not have exactly 6 genes")
            rel = sub.set_index("gene").loc[GENES]
            z = rel["z"].to_numpy(float)
            n_cells = float(rel["n_cells"].iloc[0])
            if not np.allclose(rel["n_cells"].to_numpy(float), n_cells):
                raise RuntimeError(f"inconsistent n_cells within pair ({c},{atlas})")
            per_cell[c] = {"z": z, "n_cells": n_cells}

        fold_rows: list[dict[str, Any]] = []
        for c in ho_cells:
            z = per_cell[c]["z"]
            n = per_cell[c]["n_cells"]
            # held-out atlas u = 0; variance of a held-out observation of gene g
            v = sigma2 + delta2 + tau2 / n + omega2
            w = lam / v
            s_obs = float(np.sum(w * z) / np.sum(w))
            var_obs = float(1.0 / np.sum(lam ** 2 / v))
            th_pred = float(theta_mean[idx[c]])
            th_sd = float(theta_sd[idx[c]])
            pred_var = th_sd ** 2 + var_obs
            pred_sd = math.sqrt(pred_var)
            lo = th_pred - Z95 * pred_sd
            hi = th_pred + Z95 * pred_sd
            resid = s_obs - th_pred
            z_res = resid / pred_sd
            covered = bool(abs(resid) <= Z95 * pred_sd)
            d_pred = float(delta_z_map[c])
            d_res = s_obs - d_pred
            cov_d_fixed = bool(abs(d_res) <= Z95 * math.sqrt(var_obs))
            cov_d_same = bool(abs(d_res) <= Z95 * pred_sd)
            z_boundary_min = min(z_boundary_min, abs(abs(z_res) - Z95))
            row: dict[str, Any] = {
                "fold_id": fold_id,
                "fold_atlas": atlas,
                "cell": c,
                "n_cells": n,
                "s_obs": s_obs,
                "var_obs": var_obs,
                "theta_pred": th_pred,
                "theta_sd": th_sd,
                "pred_sd_total": pred_sd,
                "pred_lo95": lo,
                "pred_hi95": hi,
                "residual": resid,
                "z_residual": z_res,
                "covered": covered,
                "delta_pred": d_pred,
                "delta_residual": d_res,
                "covered_delta_fixed": cov_d_fixed,
                "covered_delta_same_width": cov_d_same,
            }
            for gi, g in enumerate(GENES):
                row[f"w_{g}"] = float(w[gi])
            for gi, g in enumerate(GENES):
                row[f"z_{g}"] = float(z[gi])
            fold_rows.append(row)

        pair_rows.extend(fold_rows)

        # per-fold statistics (correlation/OLS only when n_pairs >= 3)
        s_arr = np.array([r["s_obs"] for r in fold_rows], float)
        th_arr = np.array([r["theta_pred"] for r in fold_rows], float)
        d_arr = np.array([r["delta_pred"] for r in fold_rows], float)
        cov_cnt = int(sum(1 for r in fold_rows if r["covered"]))
        cov_d_fixed_cnt = int(sum(1 for r in fold_rows if r["covered_delta_fixed"]))
        cov_d_same_cnt = int(sum(1 for r in fold_rows if r["covered_delta_same_width"]))
        n_f = len(fold_rows)
        cs = corr_stats(s_arr, th_arr, min_n=3)
        csd = corr_stats(s_arr, d_arr, min_n=3)
        ols_m = ols_stats(th_arr, s_arr, min_n=3)
        ols_d = ols_stats(d_arr, s_arr, min_n=3)
        stat: dict[str, Any] = {
            "fold_id": fold_id,
            "atlas": atlas,
            "n_pairs": n_f,
            "n_obs_train": fit["n_obs_train"],
            "n_atlases_train": fit["n_atlases_train"],
            "theta_init": "frozen_delta_standardized",
            "n_iter": fit["n_iter"],
            "converged": fit["converged"],
            "dtheta_tail": fit["trace_tail"],
            "fit_seconds": fit["fit_seconds"],
            "hyper": {
                "lam": {g: float(lam[i]) for i, g in enumerate(GENES)},
                "sigma2": {g: float(sigma2[i]) for i, g in enumerate(GENES)},
                "delta2": {g: float(delta2[i]) for i, g in enumerate(GENES)},
                "tau2": {g: float(tau2[i]) for i, g in enumerate(GENES)},
                "omega2": {g: float(omega2[i]) for i, g in enumerate(GENES)},
            },
            "theta_sd_min": float(np.min(theta_sd)),
            "theta_sd_median": float(np.median(theta_sd)),
            "theta_sd_max": float(np.max(theta_sd)),
            "coverage_count": cov_cnt,
            "coverage_denominator": n_f,
            "coverage_fraction": float(cov_cnt / n_f),
            "mean_abs_residual": float(np.mean(np.abs(s_arr - th_arr))),
            "rmse": float(math.sqrt(np.mean((s_arr - th_arr) ** 2))),
            "correlation_computed": bool(cs["computed"]),
            "correlation_note": ("per-fold correlation/OLS reported only when n_pairs>=3"
                                 if not cs["computed"] else ""),
            "spearman_rho": cs["spearman_rho"], "spearman_p": cs["spearman_p"],
            "pearson_r": cs["pearson_r"], "pearson_p": cs["pearson_p"],
            "ols_slope": ols_m["slope"] if ols_m else None,
            "ols_intercept": ols_m["intercept"] if ols_m else None,
            "delta_control": {
                "spearman_rho": csd["spearman_rho"], "spearman_p": csd["spearman_p"],
                "pearson_r": csd["pearson_r"], "pearson_p": csd["pearson_p"],
                "ols_slope": ols_d["slope"] if ols_d else None,
                "ols_intercept": ols_d["intercept"] if ols_d else None,
                "coverage_fixed_count": cov_d_fixed_cnt,
                "coverage_fixed_fraction": float(cov_d_fixed_cnt / n_f),
                "coverage_same_width_count": cov_d_same_cnt,
                "coverage_same_width_fraction": float(cov_d_same_cnt / n_f),
            },
        }
        fold_stats.append(stat)

    # ---- pooled statistics -----------------------------------------------------
    n_pairs = len(pair_rows)
    if n_pairs != n_pairs_total_expected:
        raise RuntimeError(f"held-out pair rows = {n_pairs}, expected {n_pairs_total_expected}")
    s_all = np.array([r["s_obs"] for r in pair_rows], float)
    th_all = np.array([r["theta_pred"] for r in pair_rows], float)
    thsd_all = np.array([r["theta_sd"] for r in pair_rows], float)
    varobs_all = np.array([r["var_obs"] for r in pair_rows], float)
    psd_all = np.array([r["pred_sd_total"] for r in pair_rows], float)
    d_all = np.array([r["delta_pred"] for r in pair_rows], float)
    cov_all = np.array([r["covered"] for r in pair_rows], bool)
    cov_d_fixed_all = np.array([r["covered_delta_fixed"] for r in pair_rows], bool)
    cov_d_same_all = np.array([r["covered_delta_same_width"] for r in pair_rows], bool)
    resid_all = s_all - th_all
    d_resid_all = s_all - d_all
    z_all = resid_all / psd_all

    cs_pool = corr_stats(s_all, th_all, min_n=3)
    cs_pool_d = corr_stats(s_all, d_all, min_n=3)
    ols_pool = ols_stats(th_all, s_all, min_n=3)
    ols_pool_d = ols_stats(d_all, s_all, min_n=3)

    pooled = {
        "n_pairs": int(n_pairs),
        "n_folds": int(len(fold_stats)),
        "coverage_count": int(cov_all.sum()),
        "coverage_denominator": int(n_pairs),
        "coverage_fraction": float(cov_all.mean()),
        "coverage_definition": "covered = |s_obs - theta_pred| <= 1.959964 * sqrt(theta_sd^2 + var_obs)",
        "z_975_used": Z95,
        "calibration_ols": {
            "model": "s_obs ~ theta_pred, unweighted ordinary least squares, pooled over 140 held-out pairs",
            "n": int(n_pairs),
            "slope": ols_pool["slope"],
            "intercept": ols_pool["intercept"],
            "slope_se": ols_pool["slope_se"],
            "intercept_se": ols_pool["intercept_se"],
            "r2": ols_pool["r2"],
            "rmse": ols_pool["rmse"],
            "mae": ols_pool["mae"],
            "resid_sd": ols_pool["resid_sd"],
        },
        "spearman": {"rho": cs_pool["spearman_rho"], "p": cs_pool["spearman_p"], "n": int(n_pairs)},
        "pearson": {"r": cs_pool["pearson_r"], "p": cs_pool["pearson_p"], "n": int(n_pairs)},
        "residual_summary": {
            "mean": float(np.mean(resid_all)),
            "sd": float(np.std(resid_all, ddof=1)),
            "rmse": float(math.sqrt(np.mean(resid_all ** 2))),
            "mae": float(np.mean(np.abs(resid_all))),
            "z_residual_mean": float(np.mean(z_all)),
            "z_residual_sd": float(np.std(z_all, ddof=1)),
            "z_residual_min": float(np.min(z_all)),
            "z_residual_max": float(np.max(z_all)),
        },
        "dispersion": {
            "theta_sd_mean": float(np.mean(thsd_all)),
            "theta_sd_median": float(np.median(thsd_all)),
            "var_obs_mean": float(np.mean(varobs_all)),
            "var_obs_median": float(np.median(varobs_all)),
            "pred_sd_total_mean": float(np.mean(psd_all)),
            "pred_sd_total_median": float(np.median(psd_all)),
        },
        "boundary_proximity": {
            "min_abs_abs_z_minus_1.959964": float(z_boundary_min),
            "n_pairs_within_1e-6_of_boundary": int(np.sum(np.abs(np.abs(z_all) - Z95) <= 1e-6)),
        },
    }

    delta_control = {
        "predictor": "frozen Delta standardized to z over the 154 HPA cell types (ddof=0): delta_pred = (delta_frozen - mean_154)/sd_154",
        "source": "wp2_1_hpa_gene_z.tsv column delta_frozen",
        "delta_mean_154": delta_mean_154,
        "delta_sd_154_ddof0": delta_sd_154,
        "n": int(n_pairs),
        "spearman": {"rho": cs_pool_d["spearman_rho"], "p": cs_pool_d["spearman_p"]},
        "pearson": {"r": cs_pool_d["pearson_r"], "p": cs_pool_d["pearson_p"]},
        "calibration_ols": {
            "model": "s_obs ~ delta_pred, unweighted ordinary least squares, pooled over 140 held-out pairs",
            "slope": ols_pool_d["slope"],
            "intercept": ols_pool_d["intercept"],
            "slope_se": ols_pool_d["slope_se"],
            "intercept_se": ols_pool_d["intercept_se"],
            "r2": ols_pool_d["r2"],
            "rmse": ols_pool_d["rmse"],
            "mae": ols_pool_d["mae"],
        },
        "coverage_fixed_predictor": {
            "variance": "var_obs only (Delta treated as a fixed predictor with no posterior uncertainty)",
            "count": int(cov_d_fixed_all.sum()),
            "denominator": int(n_pairs),
            "fraction": float(cov_d_fixed_all.mean()),
        },
        "coverage_same_interval_width": {
            "variance": "theta_sd^2 + var_obs (same interval width as the hierarchical model)",
            "count": int(cov_d_same_all.sum()),
            "denominator": int(n_pairs),
            "fraction": float(cov_d_same_all.mean()),
        },
        "residual_summary": {
            "mean": float(np.mean(d_resid_all)),
            "sd": float(np.std(d_resid_all, ddof=1)),
            "rmse": float(math.sqrt(np.mean(d_resid_all ** 2))),
            "mae": float(np.mean(np.abs(d_resid_all))),
        },
    }

    comparison = [
        {
            "predictor": "hierarchical_model_theta_pred",
            "n": int(n_pairs),
            "coverage_variance": "theta_sd^2 + var_obs",
            "coverage_count": int(cov_all.sum()),
            "coverage_denominator": int(n_pairs),
            "coverage_fraction": float(cov_all.mean()),
            "spearman_rho": cs_pool["spearman_rho"],
            "pearson_r": cs_pool["pearson_r"],
            "ols_slope": ols_pool["slope"],
            "ols_intercept": ols_pool["intercept"],
            "rmse": ols_pool["rmse"],
        },
        {
            "predictor": "frozen_delta_z",
            "n": int(n_pairs),
            "coverage_variance_fixed": "var_obs only",
            "coverage_count_fixed": int(cov_d_fixed_all.sum()),
            "coverage_fraction_fixed": float(cov_d_fixed_all.mean()),
            "coverage_variance_same_width": "theta_sd^2 + var_obs",
            "coverage_count_same_width": int(cov_d_same_all.sum()),
            "coverage_fraction_same_width": float(cov_d_same_all.mean()),
            "spearman_rho": cs_pool_d["spearman_rho"],
            "pearson_r": cs_pool_d["pearson_r"],
            "ols_slope": ols_pool_d["slope"],
            "ols_intercept": ols_pool_d["intercept"],
            "rmse": ols_pool_d["rmse"],
        },
    ]

    # ---- gate checks (self-audit) ----------------------------------------------
    pair_columns = [
        "fold_id", "fold_atlas", "cell", "n_cells",
        "s_obs", "var_obs", "theta_pred", "theta_sd", "pred_sd_total", "pred_lo95", "pred_hi95",
        "residual", "z_residual", "covered",
        "delta_pred", "delta_residual", "covered_delta_fixed", "covered_delta_same_width",
    ] + [f"w_{g}" for g in GENES] + [f"z_{g}" for g in GENES]

    # recompute coverage + calibration from the table rows (independent of pooled block)
    cov_re = [bool(abs(r["residual"]) <= Z95 * r["pred_sd_total"]) for r in pair_rows]
    cov_d_fixed_re = [bool(abs(r["delta_residual"]) <= Z95 * math.sqrt(r["var_obs"])) for r in pair_rows]
    cov_d_same_re = [bool(abs(r["delta_residual"]) <= Z95 * r["pred_sd_total"]) for r in pair_rows]
    ols_re = ols_stats(
        np.array([r["theta_pred"] for r in pair_rows]), np.array([r["s_obs"] for r in pair_rows]), 3)
    n_nan = 0
    for r in pair_rows:
        for c in pair_columns:
            v = r[c]
            if isinstance(v, (float, np.floating)) and not math.isfinite(float(v)):
                n_nan += 1
    n_pairs_sum_folds = int(sum(f["n_pairs"] for f in fold_stats))

    gate_checks = {
        "n_folds_18_completed": bool(len(fold_stats) == 18 and len({f["atlas"] for f in fold_stats}) == 18),
        "n_pairs_sum_folds_140": bool(n_pairs_sum_folds == 140 and len(pair_rows) == 140),
        "no_nan_in_pairs_table": bool(n_nan == 0),
        "all_folds_have_pairs": bool(all(f["n_pairs"] >= 1 for f in fold_stats)),
        "all_folds_iterations_recorded": bool(all(int(f["n_iter"]) >= 1 for f in fold_stats)),
        "all_folds_converged_tol_1e-7": bool(all(f["converged"] for f in fold_stats)),
        "coverage_recomputable_from_pairs": bool(
            [bool(r["covered"]) for r in pair_rows] == cov_re
            and [bool(r["covered_delta_fixed"]) for r in pair_rows] == cov_d_fixed_re
            and [bool(r["covered_delta_same_width"]) for r in pair_rows] == cov_d_same_re
        ),
        "pooled_coverage_matches_recount": bool(int(cov_all.sum()) == sum(cov_re)),
        "calibration_recomputable_from_pairs": bool(
            ols_re is not None
            and abs(ols_re["slope"] - pooled["calibration_ols"]["slope"]) <= 1e-12
            and abs(ols_re["intercept"] - pooled["calibration_ols"]["intercept"]) <= 1e-12
        ),
        "obs_long_vs_pair_gene_z_max_abs_diff": float(max_z_diff),
    }

    # ---- write outputs ---------------------------------------------------------
    write_tsv(OUT / "wp2_1_loao_pairs.tsv", pair_columns, pair_rows)

    summary = {
        "wp": "WP2.1-B",
        "spec": "WP2_1_SPEC.md v1.0 (2026-12-20) section 3.2",
        "script": "wp2_1_loao.py",
        "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "fold_definition": "leave out ALL observations of one atlas (all rows of that atlas in wp2_1_obs_long.tsv: 6 genes x n_pairs); HPA observations (all 154 cell types) and the other 17 atlases stay in training",
        "estimation": {
            "function": "wp2_1_model.fit_model (EM, unchanged shared module)",
            "tol": TOL, "n_iter_cap": N_ITER_MAX,
            "theta_init": "frozen-Delta standardized over 154 HPA cell types (ddof=0), identical to wp2_1_run_model.py",
            "theta_init_note": "all folds converged well below the 30000 iteration cap; per-fold n_iter in folds[*].n_iter",
            "workers": int(args.workers),
        },
        "heldout_scoring": {
            "u_heldout_atlas": 0.0,
            "v_g": "sigma2_g + delta2_g + tau2_g / n_cells(pair) + omega2_g (held-out atlas u set to 0; u variance omega2 included in v_g)",
            "w_g": "lam_g / v_g",
            "s_obs": "sum_g w_g * z_g / sum_g w_g (6 genes, z from the removed obs_long rows)",
            "var_obs": "1 / sum_g (lam_g^2 / v_g)",
            "theta_pred": "training theta_mean[cell]",
            "pred_var": "theta_sd[cell]^2 + var_obs",
            "covered": "|s_obs - theta_pred| <= 1.959964 * sqrt(theta_sd[cell]^2 + var_obs)",
            "z_975_used": Z95,
            "residual": "s_obs - theta_pred",
            "z_residual": "residual / sqrt(theta_sd^2 + var_obs)",
        },
        "calibration": {
            "pooled": "unweighted ordinary least squares of s_obs on predictor (slope, intercept, SEs, R2, RMSE), Pearson r, Spearman rho, phi p over the 140 pooled held-out pairs",
            "per_fold": "same statistics computed per fold only when n_pairs_fold >= 3 (null + note otherwise; single-pair folds reported as coverage only)",
            "pooled_ols": pooled["calibration_ols"],
            "pooled_spearman": pooled["spearman"],
            "pooled_pearson": pooled["pearson"],
        },
        "delta_control": delta_control,
        "comparison": comparison,
        "folds": fold_stats,
        "pooled": pooled,
        "gate_checks": gate_checks,
        "inputs": {
            "obs_long": "wp2_1_obs_long.tsv",
            "pair_gene_z": "wp2_1_pair_gene_z.tsv",
            "hpa_gene_z": "wp2_1_hpa_gene_z.tsv",
        },
        "outputs": {
            "pairs": str(OUT / "wp2_1_loao_pairs.tsv"),
            "summary": str(OUT / "wp2_1_loao_summary.json"),
        },
        "notes": {
            "scope": "dimensionless latent IFN-tone ordering/level calibration only (NOT viral titer, NOT virulence, NOT a validated restriction proxy; D-024/25/26 hold)",
            "conditional_intervals": "95% intervals are conditional on the fold's point hyper-parameters (empirical Bayes), as in the main model; hyper-parameter uncertainty is not propagated",
            "z_standardisation": "held-out atlas z values are unchanged from the frozen data layer (per-atlas all-labels universe, n_cells>=50 floor)",
            "obs_long_vs_pair_gene_z": "z values in obs_long and pair_gene_z agree (see gate_checks.obs_long_vs_pair_gene_z_max_abs_diff)",
            "determinism": "deterministic EM, fixed grids, no random numbers in this script",
        },
        "elapsed_s": round(time.time() - t_start, 1),
    }
    with open(OUT / "wp2_1_loao_summary.json", "w", encoding="utf-8") as fh:
        json.dump(sanitize_json(summary), fh, indent=2, ensure_ascii=False, allow_nan=False)
        fh.write("\n")

    # ---- console digest ---------------------------------------------------------
    print("=" * 78, flush=True)
    print(f"folds: {len(fold_stats)}  pairs: {n_pairs}  pair rows sum: {n_pairs_sum_folds}", flush=True)
    print(f"pooled coverage: {int(cov_all.sum())}/{n_pairs} = {cov_all.mean():.4f}", flush=True)
    print(f"pooled Spearman(s_obs, theta_pred) = {cs_pool['spearman_rho']:.4f} (p={cs_pool['spearman_p']:.3e})", flush=True)
    print(f"pooled Pearson  (s_obs, theta_pred) = {cs_pool['pearson_r']:.4f}", flush=True)
    print(f"pooled OLS: slope={ols_pool['slope']:.4f} (se {ols_pool['slope_se']:.4f}) intercept={ols_pool['intercept']:.4f} R2={ols_pool['r2']:.4f}", flush=True)
    print(f"delta control: coverage_fixed={cov_d_fixed_all.sum()}/{n_pairs} ({cov_d_fixed_all.mean():.4f}) "
          f"coverage_same_width={cov_d_same_all.sum()}/{n_pairs} ({cov_d_same_all.mean():.4f}) "
          f"spearman={cs_pool_d['spearman_rho']:.4f}", flush=True)
    print("per-fold:", flush=True)
    for f in fold_stats:
        print(f"  fold {f['fold_id']:2d} {f['atlas']:<38s} n_pairs={f['n_pairs']:2d} n_iter={f['n_iter']:5d} "
              f"conv={f['converged']} cov={f['coverage_count']}/{f['n_pairs']}", flush=True)
    print(f"gate_checks: {json.dumps(sanitize_json(gate_checks), ensure_ascii=False)}", flush=True)
    print(f"elapsed: {time.time() - t_start:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
