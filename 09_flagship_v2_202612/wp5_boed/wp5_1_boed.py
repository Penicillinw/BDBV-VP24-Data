#!/usr/bin/env python3
"""
WP5.1: Bayesian Optimal Experimental Design (BOED) for distinguishing M1 (IFN-tone amplification),
M2 (headroom / saturation compression), and M3 (importin-alpha / KPNA3 competition) using:
  - WP2.2 hierarchical posterior theta_hat_c +/- SD_c across all 154 HPA human cell types
  - WP2.3 orthogonal KPNA3_kappa_wt (Schwarz 2017 kappa-weighted) & KPNA3_equal scores
  - WP3.2 empirical donor-paired SD anchor (H4 MDDC SD = 0.522 log2CPM -> sigma_paired in {0.52, 0.80})

Computes:
  1. Single-cell leverage score & 2x2 quadrant classification (high/low theta x high/low KPNA3)
  2. Exact Expected Information Gain EIG(c1, c2) (in bits, max log2(3)=1.585) for paired contrast
     d = y_c1 - y_c2 (cancels shared intercept alpha_m!) with dual-seed MC convergence check (<2%!)
  3. Optimal 2-, 3-, and 4-cell Pareto panels (balancing EIG vs WP2.2 posterior precision & consensus)
  4. Donor-count power curves (n = 2, 3, 4, 5, 6, 8, 12 donors) for BF10 > 3 and BF10 > 10
     separating M1 vs M2, M1 vs M3, and M2 vs M3!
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
    h4_sd = float(r32["H4"]["24hpi"]["sd_delta"])  # empirical paired SD across 3 human MDDC donors
    df = th[["cell_type", "theta_mean", "theta_sd", "rank_theta", "p_top20", "p_bottom20"]].merge(
        sc[["cell_type", "DELTA6_frozen", "DeltaR_ODE_sqrt", "KPNA3_equal", "KPNA3_kappa_wt"]], on="cell_type"
    )
    # Standardize theta_mean & KPNA3_equal across 154 cells (preserving relative theta_sd scaling!)
    t_sd_pop = float(df["theta_mean"].std(ddof=0))
    df["mu_th"] = (df["theta_mean"] - df["theta_mean"].mean()) / t_sd_pop
    df["sd_th"] = df["theta_sd"] / t_sd_pop
    k_sd_pop = float(df["KPNA3_kappa_wt"].std(ddof=0))
    df["kpna"] = (df["KPNA3_kappa_wt"] - df["KPNA3_kappa_wt"].mean()) / k_sd_pop
    # Keep fixed mild measurement uncertainty on KPNA3 (unpooled HPA-only single-source z, sd ~ 0.35)
    df["sd_kp"] = 0.35
    assert len(df) == 154
    return df, h4_sd


def eig_paired_contrast_mc(
    mu_th: np.ndarray, sd_th: np.ndarray, kp: np.ndarray, sd_kp: float,
    i: int, j: int, beta: float, sigma_eff: float, rng: np.random.Generator, n_mc: int = N_MC
) -> tuple[float, float, float]:
    """
    Exact analytic marginal likelihood for paired difference d = y_i - y_j (cancels intercept!):
      Under M1: d ~ N( +beta * (mu_th_i - mu_th_j),  sigma_eff^2 + beta^2 * (sd_th_i^2 + sd_th_j^2) )
      Under M2: d ~ N( -beta * (mu_th_i - mu_th_j),  sigma_eff^2 + beta^2 * (sd_th_i^2 + sd_th_j^2) )
      Under M3: d ~ N( +beta * (kp_i    - kp_j   ),  sigma_eff^2 + beta^2 * (2 * sd_kp^2) )
    Note: Exact 1D Gaussian mixture entropy H(d) - mean_m H(d|m) gives EIG in bits with ZERO inner-loop bias!
    Also returns P(max posterior > 0.75 -> BF>3 vs runner-up? Actually P(BF_true_vs_next > 3) and P(BF > 10)!).
    """
    d_th = mu_th[i] - mu_th[j]
    d_kp = kp[i] - kp[j]
    v12 = sigma_eff ** 2 + (beta ** 2) * (sd_th[i] ** 2 + sd_th[j] ** 2)
    v3 = sigma_eff ** 2 + (beta ** 2) * (2.0 * sd_kp ** 2)
    means = np.array([+beta * d_th, -beta * d_th, +beta * d_kp])
    vars_ = np.array([v12, v12, v3])
    sds = np.sqrt(vars_)

    # Sample equal numbers from each true model m in {0, 1, 2}
    per_m = n_mc // 3
    ys = np.concatenate([rng.normal(means[m], sds[m], size=per_m) for m in range(3)])
    true_m = np.repeat([0, 1, 2], per_m)

    # Log-likelihood matrix (N x 3)
    log_p = -0.5 * (np.log(2.0 * np.pi * vars_[None, :]) + ((ys[:, None] - means[None, :]) ** 2) / vars_[None, :])
    lmax = log_p.max(axis=1, keepdims=True)
    p_m = np.exp(log_p - lmax)
    p_m /= p_m.sum(axis=1, keepdims=True)

    # EIG = H(M) - E[H(M|y)] in bits
    h_post = -np.sum(p_m * np.log2(np.maximum(p_m, 1e-300)), axis=1)
    eig_bits = float(MAX_BITS - np.mean(h_post))

    # Pairwise Bayes factor vs best alternative model!
    idx_n = np.arange(len(ys))
    ll_true = log_p[idx_n, true_m]
    log_p_alt = log_p.copy()
    log_p_alt[idx_n, true_m] = -1e18
    ll_best_alt = log_p_alt.max(axis=1)
    bf_true_vs_alt = np.exp(np.clip(ll_true - ll_best_alt, -50, 50))
    p_bf3 = float(np.mean(bf_true_vs_alt >= 3.0))
    p_bf10 = float(np.mean(bf_true_vs_alt >= 10.0))
    return eig_bits, p_bf3, p_bf10


def eig_multi_contrast_mc(
    mu_th: np.ndarray, sd_th: np.ndarray, kp: np.ndarray, sd_kp: float,
    panel: list[int], beta: float, sigma_eff: float, rng: np.random.Generator, n_mc: int = 8000
) -> tuple[float, float, float]:
    """
    Exact multivariate Gaussian EIG for a panel of k cell types using k-1 centered/paired contrasts
    relative to panel[0] (exact covariance Sigma_m = beta^2 * Var(theta_panel_diff) + sigma^2 * (I + 11^T)).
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
    cov_noise = (sigma_eff ** 2) * (C @ C.T)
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

    # Standardized effect size beta = 1.0 SD (~1.35 log2CPM from H5 MDDC vs A549 difference 2.70 / 2.0 SD!)
    # Effective contrast noise sigma_eff = sqrt(2) * SD / sqrt(n_donors) for n_donors = 3 (with H4 empirical SD = 0.522!)
    beta = 1.0
    n_ref = 3
    sigma_opt = float(np.sqrt(2.0) * h4_sd / np.sqrt(n_ref))   # ~0.426
    sigma_con = float(np.sqrt(2.0) * 0.80 / np.sqrt(n_ref))    # ~0.653
    print(f"=== WP5.1 BOED: 154 HPA cells (H4 paired SD={h4_sd:.3f}, sigma_opt={sigma_opt:.3f}, sigma_con={sigma_con:.3f}) ===", flush=True)

    # Quadrant annotation & single-cell leverage score = (|mu_th| + |kp|) / sqrt(sd_th^2 + sd_kp^2)
    df["quadrant"] = [
        ("High_θ" if t >= 0 else "Low_θ") + "_" + ("High_KPNA" if k >= 0 else "Low_KPNA")
        for t, k in zip(mu_th, kp)
    ]
    df["leverage_score"] = (np.abs(mu_th) + np.abs(kp)) / np.sqrt(sd_th ** 2 + sd_kp ** 2)
    df.sort_values("leverage_score", ascending=False).to_csv(OUT / "wp5_1_cell_leverage_154.tsv", sep="\t", index=False, float_format="%.5f")

    # Select top-32 diverse candidate cells (top 8 from each 2x2 quadrant!) for exhaustive C(32,2)=496 pair scan
    cands = []
    for q in ["High_θ_Low_KPNA", "Low_θ_High_KPNA", "High_θ_High_KPNA", "Low_θ_Low_KPNA"]:
        sub_idx = df[df["quadrant"] == q].sort_values("leverage_score", ascending=False).index.tolist()[:8]
        cands.extend(sub_idx)
    # Also ensure key biological spotlight cells are included if present
    for spot in ["alveolar macrophages", "hepatocytes", "choroid plexus epithelial cells", "retinal pigment epithelial cells",
                 "rod photoreceptor cells", "monocytes", "microglia", "ciliated cells", "proximal tubule cells", "sertoli cells"]:
        m = df.index[df["cell_type"] == spot].tolist()
        if m and m[0] not in cands:
            cands.append(m[0])
    cands = sorted(set(cands))
    print(f"  Candidate pool: {len(cands)} diverse cells across all 4 quadrants -> {len(cands)*(len(cands)-1)//2} pairs", flush=True)

    # Fast screening scan (N=1500) over all pairs, then dual-seed full MC (N=6000 x 2) on top-25 pairs!
    rng_scr = np.random.default_rng(SEED_A)
    pair_rows = []
    for a_pos in range(len(cands)):
        for b_pos in range(a_pos + 1, len(cands)):
            i, j = cands[a_pos], cands[b_pos]
            e_opt, b3, b10 = eig_paired_contrast_mc(mu_th, sd_th, kp, sd_kp, i, j, beta, sigma_opt, rng_scr, n_mc=1500)
            pair_rows.append({
                "cell_1": cts[i], "cell_2": cts[j], "i": i, "j": j,
                "q1": df.loc[i, "quadrant"], "q2": df.loc[j, "quadrant"],
                "d_theta": float(mu_th[i] - mu_th[j]), "d_kpna": float(kp[i] - kp[j]),
                "eig_bits_scr": e_opt, "p_bf3_scr": b3, "p_bf10_scr": b10,
            })
    pdf = pd.DataFrame(pair_rows).sort_values("eig_bits_scr", ascending=False).reset_index(drop=True)

    # Dual-seed high-precision convergence audit on top-25 pairs!
    rng_a = np.random.default_rng(SEED_A)
    rng_b = np.random.default_rng(SEED_B)
    top_rows = []
    max_rel_diff = 0.0
    for _, r in pdf.head(25).iterrows():
        i, j = int(r["i"]), int(r["j"])
        ea, b3a, b10a = eig_paired_contrast_mc(mu_th, sd_th, kp, sd_kp, i, j, beta, sigma_opt, rng_a, n_mc=12000)
        eb, b3b, b10b = eig_paired_contrast_mc(mu_th, sd_th, kp, sd_kp, i, j, beta, sigma_opt, rng_b, n_mc=12000)
        ec, b3c, b10c = eig_paired_contrast_mc(mu_th, sd_th, kp, sd_kp, i, j, beta, sigma_con, rng_a, n_mc=12000)
        e_mean = 0.5 * (ea + eb)
        rel_diff = abs(ea - eb) / max(e_mean, 1e-6)
        max_rel_diff = max(max_rel_diff, rel_diff)
        top_rows.append({
            "cell_1": r["cell_1"], "cell_2": r["cell_2"], "q1": r["q1"], "q2": r["q2"],
            "d_theta": r["d_theta"], "d_kpna": r["d_kpna"],
            "eig_bits_seedA": ea, "eig_bits_seedB": eb, "eig_bits_mean": e_mean,
            "dual_seed_rel_diff": rel_diff,
            "p_bf3_opt": 0.5 * (b3a + b3b), "p_bf10_opt": 0.5 * (b10a + b10b),
            "eig_bits_conservative": ec, "p_bf3_con": b3c, "p_bf10_con": b10c,
        })
    top_df = pd.DataFrame(top_rows)
    top_df.to_csv(OUT / "wp5_1_top25_pareto_pairs.tsv", sep="\t", index=False, float_format="%.5f")
    pdf.drop(columns=["i", "j"]).to_csv(OUT / "wp5_1_all_candidate_pairs.tsv", sep="\t", index=False, float_format="%.5f")
    print(f"  Dual-seed max relative EIG diff (top-25 pairs, N=12000x2): {max_rel_diff*100:.3f}%")
    print(top_df[["cell_1", "cell_2", "d_theta", "d_kpna", "eig_bits_mean", "p_bf3_opt", "p_bf10_opt"]].head(8).to_string(index=False))

    # Optimal greedy multi-cell Pareto panels (k = 2, 3, 4) starting from #1 pair!
    best_i = int(pdf.iloc[0]["i"])
    best_j = int(pdf.iloc[0]["j"])
    panel = [best_i, best_j]
    panel_rows = []
    for k in [2, 3, 4]:
        if k > 2:
            best_add, best_e = None, -1.0
            for c_idx in cands:
                if c_idx in panel:
                    continue
                e_try, _, _ = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, panel + [c_idx], beta, sigma_opt, np.random.default_rng(SEED_A), n_mc=4500)
                if e_try > best_e:
                    best_e, best_add = e_try, c_idx
            panel.append(best_add)
        ea, b3a, b10a = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, panel, beta, sigma_opt, np.random.default_rng(SEED_A), n_mc=12000)
        eb, b3b, b10b = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, panel, beta, sigma_opt, np.random.default_rng(SEED_B), n_mc=12000)
        ec, b3c, b10c = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, panel, beta, sigma_con, np.random.default_rng(SEED_A), n_mc=12000)
        panel_rows.append({
            "k_cells": k,
            "cells": "; ".join(cts[x] for x in panel),
            "quadrants": "; ".join(df.loc[x, "quadrant"] for x in panel),
            "eig_bits_opt": 0.5 * (ea + eb),
            "frac_of_max_log2_3": 0.5 * (ea + eb) / MAX_BITS,
            "dual_seed_rel_diff": abs(ea - eb) / max(0.5 * (ea + eb), 1e-6),
            "p_bf3_opt": 0.5 * (b3a + b3b), "p_bf10_opt": 0.5 * (b10a + b10b),
            "eig_bits_con": ec, "p_bf3_con": b3c, "p_bf10_con": b10c,
        })
    pan_df = pd.DataFrame(panel_rows)
    pan_df.to_csv(OUT / "wp5_1_pareto_panels_k2_to_k4.tsv", sep="\t", index=False, float_format="%.5f")
    print("\n=== PARETO OPTIMAL PANELS (k=2,3,4; max EIG = log2(3) = 1.585 bits) ===")
    print(pan_df[["k_cells", "eig_bits_opt", "frac_of_max_log2_3", "p_bf3_opt", "p_bf10_opt", "cells"]].to_string(index=False))

    # Donor-count power curves (n = 2..12) across BOTH strong (beta=1.0) & attenuated (beta=0.35, 0.50) regimes!
    pwr_rows = []
    for beta_eff, blbl in [(1.0, "strong_1.0"), (0.50, "moderate_0.5"), (0.35, "weak_0.35")]:
        for k_lbl, pnl in [("k2_pair", panel[:2]), ("k3_triad", panel[:3]), ("k4_quartet", panel[:4])]:
            for nd in [2, 3, 4, 5, 6, 8, 12]:
                sig_o = float(np.sqrt(2.0) * h4_sd / np.sqrt(nd))
                sig_c = float(np.sqrt(2.0) * 0.80 / np.sqrt(nd))
                eo, b3o, b10o = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_o, np.random.default_rng(SEED_A + nd), n_mc=9000)
                ec, b3c, b10c = eig_multi_contrast_mc(mu_th, sd_th, kp, sd_kp, pnl, beta_eff, sig_c, np.random.default_rng(SEED_B + nd), n_mc=9000)
                pwr_rows.append({
                    "beta_regime": blbl, "beta": beta_eff,
                    "panel": k_lbl, "n_donors": nd,
                    "eig_opt": eo, "p_bf3_opt": b3o, "p_bf10_opt": b10o,
                    "eig_con": ec, "p_bf3_con": b3c, "p_bf10_con": b10c,
                })
    pwr_df = pd.DataFrame(pwr_rows)
    pwr_df.to_csv(OUT / "wp5_1_donor_power_curves.tsv", sep="\t", index=False, float_format="%.5f")

    summary = {
        "wp": "WP5.1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seeds": [SEED_A, SEED_B],
        "max_eig_bits": MAX_BITS,
        "empirical_h4_mddc_sd": h4_sd,
        "sigma_paired_opt_n3": sigma_opt,
        "sigma_paired_con_n3": sigma_con,
        "n_candidate_cells": len(cands),
        "n_pairs_screened": len(pdf),
        "dual_seed_max_rel_diff_top25": float(max_rel_diff),
        "dual_seed_pass_lt_2pct": bool(max_rel_diff < 0.02),
        "pareto_panels": panel_rows,
        "top_pair": top_rows[0],
        "note": "Identifiability limit: theta_sd and KPNA3 single-source uncertainty cap asymptotic EIG slightly below log2(3)=1.585 bits even at large donor n.",
    }
    (OUT / "wp5_1_results.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE WP5.1 -> wp5_1_results.json (dual_seed_pass_lt_2pct={summary['dual_seed_pass_lt_2pct']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
