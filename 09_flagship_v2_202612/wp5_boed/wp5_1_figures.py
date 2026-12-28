#!/usr/bin/env python3
"""WP5.1 publication figure (3 panels: 154-cell 2x2 design map, top-12 EIG pairs, weak/moderate/strong donor power curves)."""
from __future__ import annotations

import json
import math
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
    "font.size": 8.5, "axes.titlesize": 9.3, "axes.labelsize": 8.4,
    "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 7.4,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def main() -> int:
    lev = pd.read_csv(HERE / "wp5_1_cell_leverage_154.tsv", sep="\t")
    pwr = pd.read_csv(HERE / "wp5_1_donor_power_curves.tsv", sep="\t")
    top = pd.read_csv(HERE / "wp5_1_top25_pareto_pairs.tsv", sep="\t").head(10)
    summ = json.loads((HERE / "wp5_1_results.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0))

    # Panel (a): 154 HPA cells in (theta_hat, KPNA3_kappa_wt) 2x2 factorial space
    ax = axes[0]
    ax.axhline(0, color="#CCCCCC", lw=0.8); ax.axvline(0, color="#CCCCCC", lw=0.8)
    sc = ax.scatter(lev["mu_th"], lev["kpna"], c=lev["sd_th"], cmap="magma_r", s=26, alpha=0.85, edgecolor="none")
    cb = fig.colorbar(sc, ax=ax, shrink=0.78)
    cb.set_label("Posterior SD(θ̂)")
    top_names = set(summ["pareto_panels"][-1]["cells"].split("; "))
    offsets = {
        "ery. prog.": (-14, -22, "center"),
        "pdcs": (-4, -14, "right"),
        "tuft cells": (10, -2, "left"),
        "myonuclei": (10, 0, "left"),
    }
    for _, r in lev[lev["cell_type"].isin(top_names)].iterrows():
        ax.scatter([r["mu_th"]], [r["kpna"]], s=65, edgecolor=OI_VERM, facecolor="none", lw=1.6, zorder=5)
        short = r["cell_type"].replace("erythrocyte progenitors", "ery. prog.").replace("extravillous trophoblasts", "EVT")
        dx, dy, ha = offsets.get(short, (8, 8, "left"))
        ax.annotate(short, xy=(r["mu_th"], r["kpna"]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6.9, fontweight="bold", color=OI_VERM, ha=ha, va="center",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.7, alpha=0.9),
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=OI_VERM, shrinkA=0, shrinkB=4))
    ax.set_xlabel("Standardized latent IFN-tone θ̂ (WP2.2)")
    ax.set_ylabel("Standardized KPNA3 κ-weighted (axis M3)")
    ax.set_title("(a) 154-cell orthogonal design space\n(Circled: optimal k=4 Pareto panel)")

    # Panel (b): Top-10 cell pairs EIG (conservative noise sigma=0.653 vs optimal 0.427)
    ax = axes[1]
    y = np.arange(len(top))[::-1]
    ax.barh(y + 0.18, top["eig_bits_mean"], height=0.34, color=OI_BLUE, label="σ=0.52 (H4 emp.)")
    ax.barh(y - 0.18, top["eig_bits_conservative"], height=0.34, color=OI_ORANGE, label="σ=0.80 (cons.)")
    ax.axvline(math.log2(3.0), color="#111111", ls="--", lw=0.9, label="Max log₂3=1.585")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.cell_1[:12]} / {r.cell_2[:12]}" for r in top.itertuples()], fontsize=6.6)
    ax.set_xlim(1.30, 1.62)
    ax.set_xlabel("Expected information gain EIG (bits)")
    ax.set_title(f"(b) Top-10 pairs (dual-seed Δ={summ['dual_seed_max_rel_diff_top25']*100:.2f}%)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.5)

    # Panel (c): Realistic attenuated-effect donor power curves (P[BF >= 10]!)
    ax = axes[2]
    for (reg, pnl, col, ls, lab) in [
        ("weak_0.35", "k2_pair", OI_GREY, "--", "β=0.35, k=2 (cons. σ)"),
        ("weak_0.35", "k3_triad", OI_BLUE, "-", "β=0.35, k=3 (cons. σ)"),
        ("weak_0.35", "k4_quartet", OI_GREEN, "-", "β=0.35, k=4 (cons. σ)"),
        ("moderate_0.5", "k2_pair", OI_ORANGE, "--", "β=0.50, k=2 (cons. σ)"),
        ("strong_1.0", "k2_pair", OI_VERM, "-", "β=1.00, k=2 (cons. σ)"),
    ]:
        s = pwr[(pwr["beta_regime"] == reg) & (pwr["panel"] == pnl)].sort_values("n_donors")
        ax.plot(s["n_donors"], s["p_bf10_con"], color=col, ls=ls, marker="o", ms=4, lw=1.6, label=lab)
    ax.axhline(0.80, color="#111111", ls=":", lw=0.9)
    ax.set_xlabel("Number of biological donors (n)")
    ax.set_ylabel("P(Bayes factor ≥ 10 vs runner-up)")
    ax.set_ylim(0.0, 1.04)
    ax.set_xticks([2, 3, 4, 5, 6, 8, 12])
    ax.set_title("(c) Donor power across effect regimes\n(Conservative σ=0.80 log₂CPM)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.6)

    fig.suptitle("WP5.1 Bayesian Optimal Experimental Design (M1 vs M2 vs M3 Discrimination)", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG / "fig_wp5_1_boed.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / "fig_wp5_1_boed.pdf", bbox_inches="tight")
    plt.close(fig)
    print("[fig] fig_wp5_1_boed.png/.pdf")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
