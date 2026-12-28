#!/usr/bin/env python3
"""
WP2.3 publication figures (3 PNG 300 dpi + PDF, English labels >= 8 pt, Okabe-Ito palette):
  1. fig_wp2_3_benchmark_forest : Non-circular ISG15_NON_D6 & HALLMARK_IFNA_NON_D6 Spearman rho (95% bootstrap CI)
  2. fig_wp2_3_method_heatmap   : 11-method HPA 154-cell Spearman correlation heatmap
  3. fig_wp2_3_stratified_auc   : B5 18 vs New 8 vs Unique pools rho & top-quartile AUC comparison
"""
from __future__ import annotations

import pathlib

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_GREY = "#7A7A7A"

mpl.rcParams.update({
    "font.size": 8.6,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save(fig: plt.Figure, name: str) -> None:
    png = FIG / f"{name}.png"
    pdf = FIG / f"{name}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {png.name} ({png.stat().st_size} B) & {pdf.name} ({pdf.stat().st_size} B)")


def main() -> int:
    bdf = pd.read_csv(HERE / "wp2_3_benchmark_summary.tsv", sep="\t")
    corr = pd.read_csv(HERE / "wp2_3_hpa_method_corr.tsv", sep="\t", index_col=0)

    # Fig 1: Forest plot on All 26 atlases (n=213)
    all26 = bdf[bdf["subset"] == "All_26_atlases"].copy()
    all26 = all26.sort_values("isg15_nond6_rho", ascending=True).reset_index(drop=True)
    y = np.arange(len(all26))
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.6), sharey=True)
    for ax, rcol, lcol, hcol, qcol, col, title in [
        (axes[0], "isg15_nond6_rho", "isg15_nond6_ci_lo", "isg15_nond6_ci_hi", "isg15_nond6_q_vs_D6", OI_BLUE, "(a) Held-out ISG15 (non-Δ6, 15 genes)"),
        (axes[1], "hall_ifna_nond6_rho", "hall_ifna_nond6_ci_lo", "hall_ifna_nond6_ci_hi", "hall_ifna_nond6_q_vs_D6", OI_GREEN, "(b) Held-out Hallmark IFN-α (non-Δ6, 95 genes)"),
    ]:
        ax.axvline(0, color="#CCCCCC", lw=0.8, zorder=0)
        d6_val = float(all26.loc[all26["method"] == "DELTA6_frozen", rcol].iloc[0])
        ax.axvline(d6_val, color=OI_VERM, ls="--", lw=1.0, alpha=0.8, label=f"DELTA6 = {d6_val:.3f}")
        for i, r in all26.iterrows():
            c = OI_VERM if r["method"] == "DELTA6_frozen" else (OI_PURPLE if r["method"] == "theta_EB_LOAO" else col)
            ax.plot([r[lcol], r[hcol]], [i, i], color=c, lw=1.5, zorder=2)
            ax.scatter([r[rcol]], [i], color=c, s=36, zorder=3)
            qtxt = "" if pd.isna(r[qcol]) else ("*" if r[qcol] < 0.05 else "")
            ax.text(r[hcol] + 0.015, i, f"{r[rcol]:.2f}{qtxt}", va="center", ha="left", fontsize=8.0)
        ax.set_xlabel("Cross-atlas Spearman ρ (95% bootstrap CI)")
        ax.set_title(title)
        ax.set_xlim(-0.35, 0.92)
        ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(all26["method"])
    fig.suptitle("WP2.3 Non-Circular Cross-Atlas Benchmark (26 Atlases, 213 Pairs; *q<0.05 vs DELTA6)", y=1.01, fontsize=10.2, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp2_3_benchmark_forest")

    # Fig 2: 11x11 Spearman correlation heatmap across 154 HPA cell types
    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    im = ax.imshow(corr.to_numpy(float), cmap="RdBu_r", vmin=-1.0, vmax=1.0)
    names = list(corr.index)
    ax.set_xticks(np.arange(len(names)))
    ax.set_yticks(np.arange(len(names)))
    ax.set_xticklabels(names, rotation=38, ha="right")
    ax.set_yticklabels(names)
    for i in range(len(names)):
        for j in range(len(names)):
            val = float(corr.iloc[i, j])
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.9 if len(names) > 10 else 8.0,
                    color="white" if abs(val) > 0.6 else "#111111")
    cbar = fig.colorbar(im, ax=ax, shrink=0.82)
    cbar.set_label("Spearman ρ (154 HPA cell types)")
    ax.set_title("WP2.3 Method Similarity Across 154 Human Cell Types (Full Genome)")
    fig.tight_layout()
    save(fig, "fig_wp2_3_method_heatmap")

    # Fig 3: Stratified subset comparison (Unique pools / B5 18 / New 8) + Top-quartile AUC
    keep_m = ["DELTA6_frozen", "theta_EB_LOAO", "DeltaR_ODE_sqrt", "ssGSEA_HallIFNA", "GSVA_HallIFNA", "AUCell_HallIFNA", "PROGENy_JAKSTAT", "KPNA3_equal"]
    sub_b = bdf[bdf["method"].isin(keep_m)].copy()
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.1))
    ax = axes[0]
    x = np.arange(len(keep_m))
    w = 0.26
    for k, (sn, col, lab) in enumerate([
        ("Unique_pools_dedup", OI_BLUE, "Unique pools (n=188)"),
        ("B5_18_atlases", OI_GREY, "B5 18 atlases (n=140)"),
        ("New_8_atlases", OI_GREEN, "New 8 atlases (n=73)"),
    ]):
        s = sub_b[sub_b["subset"] == sn].set_index("method").reindex(keep_m)
        ax.bar(x + (k - 1) * w, s["isg15_nond6_rho"].to_numpy(float), width=w, color=col, label=lab)
    ax.axhline(0, color="#999999", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace("_HallIFNA", "").replace("_JAKSTAT", "").replace("_frozen", "") for m in keep_m], rotation=28, ha="right")
    ax.set_ylabel("Spearman ρ vs atlas ISG15 (non-Δ6)")
    ax.set_title("(a) Stratified rank reproducibility")
    ax.set_ylim(-0.19, 0.96)
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)

    ax = axes[1]
    s_all = sub_b[sub_b["subset"] == "All_26_atlases"].set_index("method").reindex(keep_m)
    cols = [OI_VERM if m == "DELTA6_frozen" else (OI_PURPLE if m == "theta_EB_LOAO" else OI_BLUE) for m in keep_m]
    bars = ax.bar(x, s_all["topQ_isg15_auc"].to_numpy(float), color=cols, width=0.62)
    ax.axhline(0.5, ls="--", color=OI_GREY, lw=0.9, label="Chance (0.50)")
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.012, f"{b.get_height():.2f}", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace("_HallIFNA", "").replace("_JAKSTAT", "").replace("_frozen", "") for m in keep_m], rotation=28, ha="right")
    ax.set_ylim(0.3, 1.02)
    ax.set_ylabel("ROC-AUC (top-quartile ISG15 non-Δ6)")
    ax.set_title("(b) Discrimination of top-25% high-ISG cells")
    ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.8)
    fig.suptitle("WP2.3 Robustness Across Atlas Strata & Binary Discrimination", y=1.01, fontsize=10.2, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp2_3_stratified_auc")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
