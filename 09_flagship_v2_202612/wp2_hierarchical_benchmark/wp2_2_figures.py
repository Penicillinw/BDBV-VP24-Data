#!/usr/bin/env python3
"""
WP2.2 publication figures (4 PNG 300 dpi + PDF, English labels >= 8 pt, Okabe-Ito palette):
  1. fig_wp2_2_zero_shot_holdout   : WP2.1 frozen theta_hat vs Delta on unseen WP2.2 gap atlases
  2. fig_wp2_2_gap_compartments    : Spotlight gap cell types (RPE, rod, cone, urothelium, Sertoli, choroid)
  3. fig_wp2_2_expanded_loao       : Full expanded LOAO calibration (all pairs + B5 vs new + dedup)
  4. fig_wp2_2_i2_and_donor_audit  : Fixed I^2 triple definition & median- vs mean-phi2 donor audit
"""
from __future__ import annotations

import json
import pathlib

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_ORANGE = "#E69F00"
OI_GREEN = "#009E73"
OI_VERM = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_GREY = "#7A7A7A"

mpl.rcParams.update({
    "font.size": 8.8,
    "axes.titlesize": 9.6,
    "axes.labelsize": 8.6,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_fig(fig: plt.Figure, name: str) -> None:
    png = FIG_DIR / f"{name}.png"
    pdf = FIG_DIR / f"{name}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] wrote {png.name} ({png.stat().st_size} B) & {pdf.name} ({pdf.stat().st_size} B)")


def fig1_zero_shot(zs: pd.DataFrame, summ: dict) -> None:
    ev = summ["zero_shot_external_holdout"]["arm_B_all_informative"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.15), sharey=True)
    for ax, pred_col, cov_col, title, stats, col in [
        (axes[0], "theta_pred", "covered_theta", "(a) Frozen WP2.1 θ̂ → unseen gap atlases", ev["theta"], OI_BLUE),
        (axes[1], "delta_pred", "covered_delta_fixed", "(b) Frozen Δ (z) → unseen gap atlases", ev["delta"], OI_VERM),
    ]:
        cov = zs[cov_col].to_numpy(int) == 1
        x = zs[pred_col].to_numpy(float)
        y = zs["s_obs"].to_numpy(float)
        ax.axhline(0, color="#CCCCCC", lw=0.7, zorder=0)
        ax.axvline(0, color="#CCCCCC", lw=0.7, zorder=0)
        lims = [min(x.min(), y.min()) - 0.35, max(x.max(), y.max()) + 0.35]
        ax.plot(lims, lims, ls="--", color=OI_GREY, lw=0.9, label="y = x", zorder=1)
        ols = stats["ols"]
        if ols["slope"] is not None:
            xs = np.linspace(lims[0], lims[1], 50)
            ax.plot(xs, ols["slope"] * xs + ols["intercept"], color=col, lw=1.4, label=f"OLS slope={ols['slope']:.2f}")
        ax.scatter(x[cov], y[cov], s=26, color=col, alpha=0.85, edgecolors="white", lw=0.4, label=f"Covered ({int(cov.sum())}/{len(cov)})", zorder=3)
        if (~cov).any():
            ax.scatter(x[~cov], y[~cov], s=32, color=OI_ORANGE, marker="X", edgecolors="#222222", lw=0.4, label=f"Uncovered ({int((~cov).sum())}/{len(cov)})", zorder=4)
        # Highlight key low-end retina / RPE / choroid points with non-overlapping offsets
        offsets = {
            "retinal pigment epithelial cells": (-8, -14),
            "rod photoreceptor cells": (6, 4),
            "cone photoreceptor cells": (-28, 8),
            "choroid plexus epithelial cells": (-8, -13),
        }
        for _, r in zs.iterrows():
            nm = r["hpa_cell_type"]
            if nm in offsets:
                short = {
                    "retinal pigment epithelial cells": "RPE",
                    "rod photoreceptor cells": "Rod",
                    "cone photoreceptor cells": "Cone",
                    "choroid plexus epithelial cells": "ChP",
                }[nm]
                ax.annotate(short, (r[pred_col], r["s_obs"]), xytext=offsets[nm], textcoords="offset points",
                            fontsize=8.0, color="#222222",
                            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6))
        cf = stats["coverage_fraction"] if "coverage_fraction" in stats else stats["cov_fixed_fraction"]
        ax.set_title(title)
        ax.set_xlabel("Predicted latent score (z scale)")
        ax.text(0.03, 0.96, f"n = {ev['n_pairs']} pairs ({ev['n_atlases']} atlases)\n"
                f"Spearman ρ = {stats['spearman_rho']:.3f}\n"
                f"95% cov = {cf:.3f}\n"
                f"Raw RMSE = {stats['raw_rmse']:.3f}",
                transform=ax.transAxes, va="top", ha="left", fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.9))
        ax.legend(loc="lower right", frameon=True, framealpha=0.9)
    axes[0].set_ylabel("Observed unseen-atlas score (s_obs)")
    fig.suptitle("WP2.2 Zero-Shot External Holdout on Low-End Gap Atlases (No Refitting)", y=1.01, fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, "fig_wp2_2_zero_shot_holdout")


def fig2_gap_compartments(spot: pd.DataFrame) -> None:
    # Filter to informative + explicitly label fetal / k=1 / k=2
    keep = spot[~spot["atlas_status"].isin(["no_matched_hpa_excluded"])].copy()
    keep = keep.sort_values(["theta_pred", "hpa_cell_type", "atlas"]).reset_index(drop=True)
    if len(keep) == 0:
        return
    def short_atlas(a: str) -> str:
        if a.startswith("2adb1f8a"): return "HCL (adult)"
        if a.startswith("3e524d45"): return "Ureter"
        if a.startswith("43dc52cb"): return "Gonad (fetal)"
        if a.startswith("7b75b2c4"): return "Fovea (k=2*)"
        if a.startswith("8e5978bd"): return "Bladder (pool*)"
        if a.startswith("cfa755c1"): return "ChP-HBCA (k=1*)"
        if a.startswith("e6dad530"): return "HumanEye"
        return a[:8] + " (HBCA)"
    labels = [f"{r['hpa_cell_type']} [{short_atlas(r['atlas'])}]" for _, r in keep.iterrows()]
    y = np.arange(len(keep))
    fig, ax = plt.subplots(figsize=(8.8, max(4.2, 0.30 * len(keep) + 1.2)))
    ax.axvline(0, color="#CCCCCC", lw=0.8, zorder=0)
    # Connect reference theta_pred and observed s_obs
    for i, r in keep.iterrows():
        c = OI_GREY if r["atlas_status"] != "informative_included" else (OI_GREEN if (r["same_sign_vs_theta"] or abs(r["s_obs"]) < 0.05) else OI_VERM)
        ax.plot([r["theta_pred"], r["s_obs"]], [i, i], color=c, lw=1.3, alpha=0.85, zorder=1)
    ax.scatter(keep["theta_pred"], y, color=OI_BLUE, s=36, marker="o", label="Frozen WP2.1 θ̂", zorder=3)
    ax.scatter(keep["delta_pred"], y, color=OI_SKY, s=28, marker="D", alpha=0.85, label="Frozen Δ (z)", zorder=2)
    inf = keep["atlas_status"] == "informative_included"
    ax.scatter(keep.loc[inf, "s_obs"], y[inf], color=OI_VERM, s=40, marker="s", label="Atlas s_obs (informative)", zorder=4)
    if (~inf).any():
        ax.scatter(keep.loc[~inf, "s_obs"], y[~inf], color="white", edgecolors=OI_GREY, lw=1.2, s=40, marker="s", label="Atlas s_obs (*degenerate/flagged)", zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Dimensionless latent IFN-tone score (z scale)")
    ax.set_title("WP2.2 Gap Compartment Spotlight: Reference vs Independent Atlas Readouts")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, ncol=2)
    fig.tight_layout()
    save_fig(fig, "fig_wp2_2_gap_compartments")


def fig3_expanded_loao(loao_df: pd.DataFrame, loao_sum: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.15))
    ax = axes[0]
    b5 = loao_df[loao_df["source_tag"] == "B5_18"]
    nw = loao_df[loao_df["source_tag"] != "B5_18"]
    ax.axhline(0, color="#CCCCCC", lw=0.7)
    ax.axvline(0, color="#CCCCCC", lw=0.7)
    x = loao_df["theta_pred"].to_numpy(float)
    y = loao_df["s_obs"].to_numpy(float)
    lims = [min(x.min(), y.min()) - 0.3, max(x.max(), y.max()) + 0.3]
    ax.plot(lims, lims, ls="--", color=OI_GREY, lw=0.9, label="y = x")
    ols = loao_sum["all_folds"]["theta"]["ols"]
    xs = np.linspace(lims[0], lims[1], 50)
    ax.plot(xs, ols["slope"] * xs + ols["intercept"], color=OI_BLUE, lw=1.5, label=f"All OLS slope={ols['slope']:.2f}")
    ax.scatter(b5["theta_pred"], b5["s_obs"], s=18, color=OI_GREY, alpha=0.6, label=f"B5 18 atlases (n={len(b5)})")
    ax.scatter(nw["theta_pred"], nw["s_obs"], s=28, color=OI_GREEN, alpha=0.9, edgecolors="white", lw=0.4, label=f"New WP2.2 atlases (n={len(nw)})")
    ax.set_xlabel("LOAO predicted θ̂ (training fold)")
    ax.set_ylabel("Observed held-out score (s_obs)")
    af = loao_sum["all_folds"]
    ax.set_title(f"(a) Expanded {loao_sum['n_folds']}-fold LOAO (Arm B)")
    ax.text(0.03, 0.96, f"All: cov={af['theta']['coverage_count']}/{af['n_pairs']} ({af['theta']['coverage_fraction']:.3f})\n"
            f"Dedup: {af['theta']['dedup_coverage_count']}/{af['n_unique_pools']} ({af['theta']['dedup_coverage_fraction']:.3f})\n"
            f"ρ={af['theta']['spearman_rho']:.3f} (dedup {af['theta']['dedup_spearman_rho']:.3f})",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.9))
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    ax = axes[1]
    groups = ["All pairs", "Unique pools", "B5 18 folds", "New folds"]
    th_cov = [
        loao_sum["all_folds"]["theta"]["coverage_fraction"],
        loao_sum["all_folds"]["theta"]["dedup_coverage_fraction"],
        loao_sum["b5_18_folds"]["theta"]["coverage_fraction"],
        loao_sum["new_atlas_folds"]["theta"]["coverage_fraction"],
    ]
    d_cov = [
        loao_sum["all_folds"]["delta"]["cov_fixed_fraction"],
        loao_sum["all_folds"]["delta"]["dedup_cov_fixed_fraction"],
        loao_sum["b5_18_folds"]["delta"]["cov_fixed_fraction"],
        loao_sum["new_atlas_folds"]["delta"]["cov_fixed_fraction"],
    ]
    pos = np.arange(len(groups))
    w = 0.36
    ax.bar(pos - w / 2, th_cov, width=w, color=OI_BLUE, label="Hierarchical θ̂ (95% PI)")
    ax.bar(pos + w / 2, d_cov, width=w, color=OI_VERM, label="Frozen Δ (fixed var_obs)")
    ax.axhline(0.95, ls="--", color=OI_GREY, lw=0.9, label="Nominal 0.95")
    for i, (a, b) in enumerate(zip(th_cov, d_cov)):
        ax.text(i - w / 2, a + 0.015, f"{a:.2f}", ha="center", va="bottom", fontsize=8.0,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.9))
        ax.text(i + w / 2, b + 0.015, f"{b:.2f}", ha="center", va="bottom", fontsize=8.0,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.9))
    ax.set_xticks(pos)
    ax.set_xticklabels(groups)
    ax.set_ylim(0, 1.24)
    ax.set_ylabel("95% prediction interval coverage")
    ax.set_title("(b) Stratified coverage: θ̂ vs frozen Δ")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95)
    fig.suptitle("WP2.2 Expanded Cross-Atlas LOAO Validation", y=1.01, fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, "fig_wp2_2_expanded_loao")


def fig4_i2_and_donor(summ: dict, dsens: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.0))
    # Panel (a): I2 triple definition comparison (WP2.1 vs WP2.2 expanded)
    ax = axes[0]
    defs = ["no_d2\n(σ²+τ²/n)", "d2_only\n(σ²+δ²+τ²/n,\nprimary)", "d2_plus_o2\n(+ω², LOAO var)"]
    wp21_i2 = [0.228362, 0.199455, 0.185923]
    i2_t = summ["expanded_model_armB"]["i2_triple_definition"]
    wp22_i2 = [i2_t["no_d2"]["I2_pooled"], i2_t["d2_only"]["I2_pooled"], i2_t["d2_plus_o2"]["I2_pooled"]]
    pos = np.arange(3)
    w = 0.35
    ax.bar(pos - w / 2, wp21_i2, width=w, color=OI_SKY, label="WP2.1 (18 atlases, 20 k≥2)")
    ax.bar(pos + w / 2, wp22_i2, width=w, color=OI_BLUE, label=f"WP2.2 ({summ['expanded_model_armB']['n_atlases']} atlases, {i2_t['d2_only']['n_cells_with_k_ge_2']} k≥2)")
    for i, (a, b) in enumerate(zip(wp21_i2, wp22_i2)):
        ax.text(i - w / 2, a + 0.008, f"{a:.3f}", ha="center", va="bottom", fontsize=8.0)
        ax.text(i + w / 2, b + 0.008, f"{b:.3f}", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(pos)
    ax.set_xticklabels(defs)
    ax.set_ylim(0, max(max(wp21_i2), max(wp22_i2)) + 0.10)
    ax.set_ylabel("Pooled cross-atlas I²")
    ax.set_title("(a) Heterogeneity I² across 3 variance definitions")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel (b): Donor sensitivity robust median-phi2 vs heavy-tailed mean-phi2
    ax = axes[1]
    genes = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
    med = [dsens["variants"]["median_phi2_primary"]["phi2_per_gene"][g] for g in genes]
    mean = [dsens["variants"]["mean_phi2_upper_bound"]["phi2_per_gene"][g] for g in genes]
    gx = np.arange(len(genes))
    ax.bar(gx - w / 2, med, width=w, color=OI_GREEN, label=f"median-φ² (SD ratio {dsens['variants']['median_phi2_primary']['sd_ratio_linked_median']:.3f}, top20 {dsens['variants']['median_phi2_primary']['top20_overlap']}/20)")
    ax.bar(gx + w / 2, mean, width=w, color=OI_VERM, label=f"mean-φ² (SD ratio {dsens['variants']['mean_phi2_upper_bound']['sd_ratio_linked_median']:.3f}, top20 {dsens['variants']['mean_phi2_upper_bound']['top20_overlap']}/20)")
    ax.set_yscale("log")
    ax.set_xticks(gx)
    ax.set_xticklabels(genes, rotation=20)
    ax.set_ylabel("Within-pair donor variance φ² (z² scale, log)")
    ax.set_title("(b) Expanded donor variance: median vs mean φ²")
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)
    fig.suptitle("WP2.2 Variance Audit: Fixed I² Definitions & Low-SD-Driven φ² Tail", y=1.01, fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, "fig_wp2_2_i2_and_donor_audit")


def main() -> int:
    summ = json.loads((HERE / "wp2_2_summary.json").read_text(encoding="utf-8"))
    zs = pd.read_csv(HERE / "wp2_2_zero_shot_pairs_armB.tsv", sep="\t")
    spot = pd.read_csv(HERE / "wp2_2_gap_spotlight.tsv", sep="\t")
    loao_df = pd.read_csv(HERE / "wp2_2_expanded_loao_pairs.tsv", sep="\t")
    loao_sum = json.loads((HERE / "wp2_2_expanded_loao_summary.json").read_text(encoding="utf-8"))
    dsens = json.loads((HERE / "wp2_2_donor_sensitivity.json").read_text(encoding="utf-8"))

    fig1_zero_shot(zs, summ)
    fig2_gap_compartments(spot)
    fig3_expanded_loao(loao_df, loao_sum)
    fig4_i2_and_donor(summ, dsens)
    print("[done] all 4 WP2.2 figures written.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
