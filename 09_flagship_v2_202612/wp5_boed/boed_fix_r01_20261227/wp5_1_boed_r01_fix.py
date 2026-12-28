#!/usr/bin/env python3
"""
Isolated R01 fix for WP5.1 BOED (2026-12-27):
Fixes the 2x noise-variance double-counting in `eig_multi_contrast_mc` (original wp5_1_boed.py L123).

Mathematical derivation:
  Let sigma_paired be the per-observation paired BDBV-minus-EBOV SD across n biological donors.
  The cell-level donor-mean readout y_bar(c) has variance sigma_arm^2 = sigma_paired^2 / n.
  For a two-cell contrast d = y_bar(c1) - y_bar(c0), the effective contrast noise SD is
      sigma_eff = sqrt(2) * sigma_paired / sqrt(n)   =>   sigma_eff^2 = 2 * sigma_paired^2 / n.
  For a k-cell panel (k >= 2) with (k-1) x k contrast matrix C (C[r, r+1] = 1, C[r, 0] = -1),
  independent cell-arm sampling noise has covariance (sigma_paired^2 / n) * I_k, so the
  (k-1)-vector contrast noise covariance is
      Sigma_noise = C @ ((sigma_paired^2 / n) * I_k) @ C.T
                  = (sigma_paired^2 / n) * (C @ C.T)
                  = 0.5 * (sigma_eff^2) * (C @ C.T).
  At k = 2, C = [-1, 1] and C @ C.T = [[2]], giving Sigma_noise = [[sigma_eff^2]],
  which matches `eig_paired_contrast_mc` identically.

Frozen inputs in `analysis/flagship_v2_20261219/wp5_boed/` are kept strictly read-only.
All outputs are written exclusively into this isolated directory `boed_fix_r01_20261227/`.
"""
from __future__ import annotations

import json
import math
import pathlib
from datetime import datetime, timezone

import numpy as np
import pandas as pd

ROOT = pathlib.Path(r"<WORKSPACE>")
W2 = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"
W32 = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer2_filovirus"
W5_FROZEN = ROOT / "analysis/flagship_v2_20261219/wp5_boed"
OUT = pathlib.Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)

SEED_A = 20261220
SEED_B = 20261221
N_MC = 6000
MAX_BITS = math.log2(3.0)


def load_inputs() -> tuple[pd.DataFrame, float]:
    th = pd.read_csv(W2 / "wp2_2_theta_posterior_154.tsv", sep="\t")
    sc = pd.read_csv(W2 / "wp2_3_hpa_154_scores.tsv", sep="\t")
    r32 = json.loads((W32 / "wp3_2_results.json").read_text(encoding="utf-8"))
    h4_sd = float(r32["H4"]["24hpi"]["sd_delta"])
    df = th[["cell_type", "theta_mean", "theta_sd", "rank_theta", "p_top20", "p_bottom20"]].merge(
        sc[["cell_type", "DELTA6_frozen", "DeltaR_ODE_sqrt", "KPNA3_equal", "KPNA3_kappa_wt"]], on="cell_type"
    )
    t_sd_pop = float(df["theta_mean"].std(ddof=0))
    df["mu_th"] = (df["theta_mean"] - df["theta_mean"].mean()) / t_sd_pop
    df["sd_th"] = df["theta_sd"] / t_sd_pop
    k_sd_pop = float(df["KPNA3_kappa_wt"].std(ddof=0))
    df["kpna"] = (df["KPNA3_kappa_wt"] - df["KPNA3_kappa_wt"].mean()) / k_sd_pop
    df["sd_kp"] = 0.35
    assert len(df) == 154
    return df, h4_sd


def eig_paired_contrast_mc(
    mu_th: np.ndarray, sd_th: np.ndarray, kp: np.ndarray, sd_kp: float,
    i: int, j: int, beta: float, sigma_eff: float, rng: np.random.Generator, n_mc: int = N_MC
) -> tuple[float, float, float]:
    d_th = mu_th[i] - mu_th[j]
    d_kp = kp[i] - kp[j]
    v12 = sigma_eff ** 2 + (beta ** 2) * (sd_th[i] ** 2 + sd_th[j] ** 2)
    v3 = sigma_eff ** 2 + (beta ** 2) * (2.0 * sd_kp ** 2)
    means = np.array([+beta * d_th, -beta * d_th, +beta * d_kp])
    vars_ = np.array([v12, v12, v3])
    sds = np.sqrt(vars_)

    per_m = n_mc // 3
    ys = np.concatenate([rng.normal(means[m], sds[m], size=per_m) for m in range(3)])
    true_m = np.repeat([0, 1, 2], per_m)

    log_p = -0.5 * (np.log(2.0 * np.pi * vars_[None, :]) + ((ys[:, None] - means[None, :]) ** 2) / vars_[None, :])
    lmax = log_p.max(axis=1, keepdims=True)
    p_m = np.exp(log_p - lmax)
    p_m /= p_m.sum(axis=1, keepdims=True)

    h_post = -np.sum(p_m * np.log2(np.maximum(p_m, 1e-300)), axis=1)
    eig_bits = float(MAX_BITS - np.mean(h_post))

    idx_n = np.arange(len(ys))
    ll_true = log_p[idx_n, true_m]
    log_p_alt = log_p.copy()
    log_p_alt[idx_n, true_m] = -1e18
    ll_best_alt = log_p_alt.max(axis=1)
    bf_true_vs_alt = np.exp(np.clip(ll_true - ll_best_alt, -50, 50))
    return eig_bits, float(np.mean(bf_true_vs_alt >= 3.0)), float(np.mean(bf_true_vs_alt >= 10.0))


def eig_multi_contrast_mc_fixed(
    mu_th: np.ndarray, sd_th: np.ndarray, kp: np.ndarray, sd_kp: float,
    panel: list[int], beta: float, sigma_eff: float, rng: np.random.Generator, n_mc: int = 8000
) -> tuple[float, float, float]:
    """
    Exact multivariate Gaussian EIG for a panel of k >= 2 cell types using k-1 contrasts
    relative to panel[0], with corrected noise covariance:
        Sigma_noise = (sigma_paired^2 / n) * (C @ C.T) = 0.5 * (sigma_eff^2) * (C @ C.T)
    where sigma_eff = sqrt(2) * sigma_paired / sqrt(n) is the two-cell contrast noise SD.
    """
    k = len(panel)
    C = np.zeros((k - 1, k))
    for r in range(k - 1):
        C[r, r + 1] = 1.0
        C[r, 0] = -1.0
    m_th = C @ mu_th[panel]
    m_kp = C @ kp[panel]
    cov_th = C @ np.diag(sd_th[panel] ** 2) @ C.T
    cov_kp = C @ np.diag(np.full(k, sd_kp ** 2)) @ C.T
    # R01 FIX: 0.5 * sigma_eff^2 == sigma_paired^2 / n (per-arm variance)
    cov_noise = 0.5 * (sigma_eff ** 2) * (C @ C.T)
    mus = [beta * m_th, -beta * m_th, beta * m_kp]
    covs = [(beta ** 2) * cov_th + cov_noise, (beta ** 2) * cov_th + cov_noise, (beta ** 2) * cov_kp + cov_noise]
    invs = [np.linalg.inv(S) for S in covs]
    logdets = [float(np.linalg.slogdet(S)[1]) for S in covs]
    dim = k - 1
    per_m = n_mc // 3
    ys = np.vstack([rng.multivariate_normal(mus[m], covs[m], size=per_m) for m in range(3)])
    true_m = np.repeat([0, 1, 2], per_m)
    log_p = np.empty((len(ys), 3))
    for m in range(3):
        diff = ys - mus[m][None, :]
        quad = np.einsum("ni,ij,nj->n", diff, invs[m], diff)
        log_p[:, m] = -0.5 * (dim * np.log(2.0 * np.pi) + logdets[m] + quad)
    lmax = log_p.max(axis=1, keepdims=True)
    p_m = np.exp(log_p - lmax)
    p_m /= p_m.sum(axis=1, keepdims=True)
    eig = float(MAX_BITS - np.mean(-np.sum(p_m * np.log2(np.maximum(p_m, 1e-300)), axis=1)))
    idx_n = np.arange(len(ys))
    ll_true = log_p[idx_n, true_m]
    la = log_p.copy()
    la[idx_n, true_m] = -1e18
    bf = np.exp(np.clip(ll_true - la.max(axis=1), -50, 50))
    return eig, float(np.mean(bf >= 3.0)), float(np.mean(bf >= 10.0))


def main() -> int:
    df, h4_sd = load_inputs()
    mu_th = df["mu_th"].to_numpy(float)
    sd_th = df["sd_th"].to_numpy(float)
    kp = df["kpna"].to_numpy(float)
    sd_kp = float(df["sd_kp"].iloc[0])
    cts = df["cell_type"].tolist()

    beta = 1.0
    n_ref = 3
    sigma_opt = float(np.sqrt(2.0) * h4_sd / np.sqrt(n_ref))   # 0.4263...
    sigma_con = float(np.sqrt(2.0) * 0.80 / np.sqrt(n_ref))    # 0.6532...

    df["quadrant"] = [
        ("High_θ" if t >= 0 else "Low_θ") + "_" + ("High_KPNA" if k >= 0 else "Low_KPNA")
        for t, k in zip(mu_th, kp)
    ]
    df["leverage_score"] = (np.abs(mu_th) + np.abs(kp)) / np.sqrt(sd_th ** 2 + sd_kp ** 2)

    # Identical candidate pool as frozen wp5_1_boed.py
    cands = []
    for q in ["High_θ_Low_KPNA", "Low_θ_High_KPNA", "High_θ_High_KPNA", "Low_θ_Low_KPNA"]:
        sub_idx = df[df["quadrant"] == q].sort_values("leverage_score", ascending=False).index.tolist()[:8]
        cands.extend(sub_idx)
    for spot in ["alveolar macrophages", "hepatocytes", "choroid plexus epithelial cells", "retinal pigment epithelial cells",
                 "rod photoreceptor cells", "monocytes", "microglia", "ciliated cells", "proximal tubule cells", "sertoli cells"]:
        m = df.index[df["cell_type"] == spot].tolist()
        if m and m[0] not in cands:
            cands.append(m[0])
    cands = sorted(set(cands))

    # Verify top-1 pair matches frozen wp5_1_top25_pareto_pairs.tsv
    frozen_top = pd.read_csv(W5_FROZEN / "wp5_1_top25_pareto_pairs.tsv", sep="\t")
    frozen_pan = pd.read_csv(W5_FROZEN / "wp5_1_pareto_panels_k2_to_k4.tsv", sep="\t")
    frozen_k4_cells = [c.strip() for c in str(frozen_pan[frozen_pan["k_cells"] == 4].iloc[0]["cells"]).split(";")]
    panel = [cts.index(c) for c in frozen_k4_cells]
    assert cts[panel[0]] == frozen_top.iloc[0]["cell_1"] and cts[panel[1]] == frozen_top.iloc[0]["cell_2"]

    # Confirm greedy k=3 optimality at beta=1.0, conservative noise (avoids 1.58496 saturation tie)
    k3_scores = []
    for c_idx in cands:
        if c_idx in panel[:2]:
            continue
        ec_try, _, _ = eig_multi_contrast_mc_fixed(
            mu_th, sd_th, kp, sd_kp, panel[:2] + [c_idx], beta, sigma_con,
            np.random.default_rng(SEED_A), n_mc=15000
        )
        k3_scores.append((ec_try, cts[c_idx]))
    k3_scores.sort(reverse=True)
    assert k3_scores[0][1] == "tuft cells", f"Expected tuft cells #1 at beta=1.0 con, got {k3_scores[0]}"
    print(f"Greedy k=3 check (beta=1.0, con, N=15000): #1 = {k3_scores[0][1]} ({k3_scores[0][0]:.5f} bits) vs #2 = {k3_scores[1][1]} ({k3_scores[1][0]:.5f} bits)")

    # High-precision dual-seed evaluation of Pareto panels k = 2, 3, 4 on the canonical 4-cell panel
    panel_rows = []
    for k in [2, 3, 4]:
        pnl = panel[:k]
        ea, b3a, b10a = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta, sigma_opt, np.random.default_rng(SEED_A), n_mc=12000)
        eb, b3b, b10b = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta, sigma_opt, np.random.default_rng(SEED_B), n_mc=12000)
        ec_a, b3ca, b10ca = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta, sigma_con, np.random.default_rng(SEED_A), n_mc=12000)
        ec_b, b3cb, b10cb = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta, sigma_con, np.random.default_rng(SEED_B), n_mc=12000)
        panel_rows.append({
            "k_cells": k,
            "cells": "; ".join(cts[x] for x in pnl),
            "quadrants": "; ".join(df.loc[x, "quadrant"] for x in pnl),
            "eig_bits_opt": 0.5 * (ea + eb),
            "frac_of_max_log2_3": 0.5 * (ea + eb) / MAX_BITS,
            "dual_seed_rel_diff_opt": abs(ea - eb) / max(0.5 * (ea + eb), 1e-6),
            "p_bf3_opt": 0.5 * (b3a + b3b),
            "p_bf10_opt": 0.5 * (b10a + b10b),
            "eig_bits_con": 0.5 * (ec_a + ec_b),
            "dual_seed_rel_diff_con": abs(ec_a - ec_b) / max(0.5 * (ec_a + ec_b), 1e-6),
            "p_bf3_con": 0.5 * (b3ca + b3cb),
            "p_bf10_con": 0.5 * (b10ca + b10cb),
        })
    pan_df = pd.DataFrame(panel_rows)
    pan_df.to_csv(OUT / "wp5_1_r01_pareto_panels_k2_to_k4.tsv", sep="\t", index=False, float_format="%.5f")

    # Direct k=2 consistency verification vs frozen top-1 paired scalar formula
    p_eig_opt = float(frozen_top.iloc[0]["eig_bits_mean"])
    p_b10_opt = float(frozen_top.iloc[0]["p_bf10_opt"])
    p_eig_con = float(frozen_top.iloc[0]["eig_bits_conservative"])
    p_b10_con = float(frozen_top.iloc[0]["p_bf10_con"])
    m_eig_opt = float(pan_df.iloc[0]["eig_bits_opt"])
    m_b10_opt = float(pan_df.iloc[0]["p_bf10_opt"])
    m_eig_con = float(pan_df.iloc[0]["eig_bits_con"])
    m_b10_con = float(pan_df.iloc[0]["p_bf10_con"])
    assert abs(m_eig_opt - p_eig_opt) < 0.002 and abs(m_b10_con - p_b10_con) < 0.005, "k=2 consistency check failed!"
    print(f"k=2 consistency PASS: opt EIG {p_eig_opt:.5f} vs {m_eig_opt:.5f}; con P(BF>=10) {p_b10_con:.5f} vs {m_b10_con:.5f}")

    # Donor-count power curves (n = 2..12) with dual-seed stability verification (N=12000 per seed)
    pwr_rows = []
    max_drift = 0.0
    for beta_eff, blbl in [(1.0, "strong_1.0"), (0.50, "moderate_0.5"), (0.35, "weak_0.35")]:
        for k_lbl, pnl in [("k2_pair", panel[:2]), ("k3_triad", panel[:3]), ("k4_quartet", panel[:4])]:
            for nd in [2, 3, 4, 5, 6, 8, 12]:
                sig_o = float(np.sqrt(2.0) * h4_sd / np.sqrt(nd))
                sig_c = float(np.sqrt(2.0) * 0.80 / np.sqrt(nd))
                eo_a, b3o_a, b10o_a = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_o, np.random.default_rng(SEED_A + nd), n_mc=12000)
                eo_b, b3o_b, b10o_b = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_o, np.random.default_rng(SEED_B + nd), n_mc=12000)
                ec_a, b3c_a, b10c_a = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_c, np.random.default_rng(SEED_A + 100 + nd), n_mc=12000)
                ec_b, b3c_b, b10c_b = eig_multi_contrast_mc_fixed(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_c, np.random.default_rng(SEED_B + 100 + nd), n_mc=12000)
                eo = 0.5 * (eo_a + eo_b)
                ec = 0.5 * (ec_a + ec_b)
                d_o = abs(eo_a - eo_b) / max(eo, 1e-6)
                d_c = abs(ec_a - ec_b) / max(ec, 1e-6)
                max_drift = max(max_drift, d_o, d_c)
                pwr_rows.append({
                    "beta_regime": blbl, "beta": beta_eff,
                    "panel": k_lbl, "n_donors": nd,
                    "eig_opt": eo, "p_bf3_opt": 0.5 * (b3o_a + b3o_b), "p_bf10_opt": 0.5 * (b10o_a + b10o_b),
                    "eig_con": ec, "p_bf3_con": 0.5 * (b3c_a + b3c_b), "p_bf10_con": 0.5 * (b10c_a + b10c_b),
                    "dual_seed_rel_diff_opt": d_o, "dual_seed_rel_diff_con": d_c,
                })
    pwr_df = pd.DataFrame(pwr_rows)
    pwr_df.to_csv(OUT / "wp5_1_r01_donor_power_curves.tsv", sep="\t", index=False, float_format="%.5f")
    assert max_drift < 0.02, f"Dual-seed drift {max_drift:.4f} >= 2%!"

    old_pwr = pd.read_csv(W5_FROZEN / "wp5_1_donor_power_curves.tsv", sep="\t")
    min_summary = {}
    for reg in ["strong_1.0", "moderate_0.5", "weak_0.35"]:
        min_summary[reg] = {}
        for pk in ["k2_pair", "k3_triad", "k4_quartet"]:
            s_old = old_pwr[(old_pwr["beta_regime"] == reg) & (old_pwr["panel"] == pk)].sort_values("n_donors")
            s_new = pwr_df[(pwr_df["beta_regime"] == reg) & (pwr_df["panel"] == pk)].sort_values("n_donors")
            oo = s_old[s_old["p_bf10_opt"] >= 0.80]["n_donors"]
            oc = s_old[s_old["p_bf10_con"] >= 0.80]["n_donors"]
            no = s_new[s_new["p_bf10_opt"] >= 0.80]["n_donors"]
            nc = s_new[s_new["p_bf10_con"] >= 0.80]["n_donors"]
            min_summary[reg][pk] = {
                "old_opt": int(oo.iloc[0]) if len(oo) else ">12",
                "new_opt": int(no.iloc[0]) if len(no) else ">12",
                "old_con": int(oc.iloc[0]) if len(oc) else ">12",
                "new_con": int(nc.iloc[0]) if len(nc) else ">12",
            }

    summary = {
        "wp": "WP5.1_R01_FIX",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "fix_description": "Changed multi-cell noise covariance from sigma_eff^2 * (C @ C.T) to 0.5 * sigma_eff^2 * (C @ C.T) = (sigma_paired^2 / n) * (C @ C.T), removing 2x variance double-counting.",
        "seeds": [SEED_A, SEED_B],
        "max_eig_bits": MAX_BITS,
        "empirical_h4_mddc_sd": h4_sd,
        "sigma_paired_opt": h4_sd,
        "sigma_paired_con": 0.80,
        "sigma_eff_opt_n3": sigma_opt,
        "sigma_eff_con_n3": sigma_con,
        "canonical_k4_panel_cells": frozen_k4_cells,
        "k3_greedy_beta1_con_top2": [{"cell": c, "eig_con": round(e, 5)} for e, c in k3_scores[:2]],
        "k2_consistency_vs_paired_scalar": {
            "paired_eig_opt": p_eig_opt, "multi_fixed_eig_opt": m_eig_opt, "abs_diff_eig_opt": abs(m_eig_opt - p_eig_opt),
            "paired_p_bf10_opt": p_b10_opt, "multi_fixed_p_bf10_opt": m_b10_opt, "abs_diff_p_bf10_opt": abs(m_b10_opt - p_b10_opt),
            "paired_eig_con": p_eig_con, "multi_fixed_eig_con": m_eig_con, "abs_diff_eig_con": abs(m_eig_con - p_eig_con),
            "paired_p_bf10_con": p_b10_con, "multi_fixed_p_bf10_con": m_b10_con, "abs_diff_p_bf10_con": abs(m_b10_con - p_b10_con),
        },
        "pareto_panels": panel_rows,
        "power_curves_max_dual_seed_rel_diff": float(max_drift),
        "power_curves_dual_seed_pass_lt_2pct": bool(max_drift < 0.02),
        "min_donors_bf10_80pct_old_vs_new": min_summary,
    }
    (OUT / "wp5_1_r01_results.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE isolated R01 BOED fix: max dual-seed drift = {max_drift*100:.3f}% (<2% PASS)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
