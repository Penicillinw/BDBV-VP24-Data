#!/usr/bin/env python
"""Supplementary Fig. S4 v3 (CHG-0062; formerly S8) — syncs "OmniPath IFN-λ1" -> "OmniPath IFN-λ1" in (e) and widens x-axis to avoid clipping KPNA3 bar; — fixes bar-label collisions in (a)
(1.067 vs 1.227 bar edge and 1.257 vs 1.768 bar edge), widens (a) & (b) tick spacing,
and outputs exclusively to staging/Supplementary_Figures/.
"""
from __future__ import annotations

import os as _os
from pathlib import Path as _Path
_THIS_DIR = _Path(__file__).resolve().parent
_SUB = _THIS_DIR.parent
_FIG_IN = _SUB / "figure_inputs"
_OUT_BASE = _Path(_os.environ.get("BDBV_FIG_OUT", str(_SUB / "_reproduced_figures")))
_OUT_MAIN = _OUT_BASE / "Figures"
_OUT_SI = _OUT_BASE / "Supplementary_Figures"
_OUT_META = _OUT_BASE / "meta"

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

COORD = _SUB
WORK = _SUB
if str(COORD) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import scirep_figstyle as S

ROOT = S.ROOT
DATA = _SUB / "wp2_hierarchical_benchmark"
STAGE_SI = _OUT_SI

GENES = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
SUBSET = [("All_26_atlases", "All 26"), ("Unique_pools_dedup", "Unique pools"),
          ("B5_18_atlases", "Established 18"), ("New_8_atlases", "New 8")]
LABEL = {
    "DELTA6_frozen": "Frozen Δ6", "theta_EB_LOAO": r"Hierarchical $\hat{\theta}$", "DeltaR_ODE_sqrt": "ODE ΔR",
    "ssGSEA_HallIFNA": "ssGSEA IFN-α", "GSVA_HallIFNA": "GSVA IFN-α",
    "AUCell_HallIFNA": "AUCell IFN-α", "PROGENy_JAKSTAT": "PROGENy",
    "CytoSig_IFNL1": "OmniPath IFN-λ1", "CytoSig_IFNG": "CytoSig IFN-γ",
    "KPNA3_equal": "KPNA3 axis (equal)", "KPNA3_kappa_wt": "KPNA3 axis (κ-weighted)",
}
I2_DEFS = [("no_d2", "No δ²"), ("d2_only", "δ² only"), ("d2_plus_o2", "δ² + ω²")]


def main() -> int:
    S.apply_style()
    mpl.rcParams["savefig.bbox"] = None
    mpl.rcParams["savefig.pad_inches"] = 0.0

    ds = json.loads((DATA / "wp2_2_donor_sensitivity.json").read_text(encoding="utf-8"))
    s2 = json.loads((DATA / "wp2_2_summary.json").read_text(encoding="utf-8"))
    s1 = json.loads((DATA / "wp2_1_model_summary.json").read_text(encoding="utf-8"))
    i2b = pd.read_csv(DATA / "wp2_2_i2_per_cell_armB.tsv", sep="\t")
    i21 = pd.read_csv(DATA / "wp2_1_i2_per_cell.tsv", sep="\t")
    bsum = pd.read_csv(DATA / "wp2_3_benchmark_summary.tsv", sep="\t")

    v_med = ds["variants"]["median_phi2_primary"]
    v_mean = ds["variants"]["mean_phi2_upper_bound"]
    triple = s2["expanded_model_armB"]["i2_triple_definition"]
    i2_18 = s1["i2"]
    k2_b = i2b[i2b["k_atlases"] >= 2]
    k2_1 = i21[i21["k_atlases"] >= 2]

    W, H = 180.0, 144.0
    rect = lambda x0, y0, w, h: [x0 / W, y0 / H, w / W, h / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    # Give (a) extra width (50 -> 58 mm) and (b) extra width (32 -> 37 mm)
    ax_a = fig.add_axes(rect(18.0, 91.0, 56.0, 40.0))
    ax_b = fig.add_axes(rect(91.0, 91.0, 36.0, 40.0))
    ax_c = fig.add_axes(rect(142.0, 91.0, 34.0, 40.0))
    ax_d = fig.add_axes(rect(18.0, 16.0, 46.0, 46.0))
    ax_e = fig.add_axes(rect(88.0, 16.0, 88.0, 46.0))

    # (a) posterior SD ratio — clean gap between bars & labels strictly centered over each bar!
    metrics = [("sd_ratio_all_median", "All cells"),
               ("sd_ratio_linked_median", "Atlas-linked"),
               ("sd_ratio_linked_max", "Atlas-linked\nmax")]
    x = np.arange(len(metrics))
    w = 0.34
    gap_half = 0.21  # bar centers at x-0.21 and x+0.21 -> 0.08 gap between paired bars!
    vals_med = [float(v_med[k]) for k, _ in metrics]
    vals_mean = [float(v_mean[k]) for k, _ in metrics]
    ax_a.axhline(1.0, color=S.NEUTRAL_MID, lw=0.8, ls="--", zorder=1)
    ax_a.bar(x - gap_half, vals_med, width=w, color=S.PERI, edgecolor=S.INK_PERI, linewidth=0.4, zorder=2)
    ax_a.bar(x + gap_half, vals_mean, width=w, color=S.PEACH, edgecolor=S.INK_PEACH, linewidth=0.4, zorder=2)
    for i, (a_, b_) in enumerate(zip(vals_med, vals_mean)):
        ax_a.text(i - gap_half, a_ + 0.032, f"{a_:.3f}", ha="center", va="bottom",
                  fontsize=6.3, color=S.INK_PERI, zorder=5)
        ax_a.text(i + gap_half, b_ + 0.032, f"{b_:.3f}", ha="center", va="bottom",
                  fontsize=6.3, color=S.INK_PEACH, zorder=5)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([lab for _, lab in metrics], fontsize=7.4)
    ax_a.set_xlim(-0.55, len(metrics) - 0.45)
    ax_a.set_ylim(0.88, 2.02)
    ax_a.set_yticks([0.9, 1.2, 1.5, 1.8])
    ax_a.set_ylabel("Posterior SD ratio", fontsize=8.0)
    S.style_ax(ax_a)
    ax_a.tick_params(axis="x", length=0, pad=3.5)
    S.panel_label(ax_a, "a", x=-0.18, y=1.06)
    ax_a.legend(handles=[
        Patch(facecolor=S.PERI, edgecolor=S.INK_PERI, linewidth=0.4, label="Median φ²"),
        Patch(facecolor=S.PEACH, edgecolor=S.INK_PEACH, linewidth=0.4, label="Mean φ² (upper bound)"),
    ], loc="lower left", bbox_to_anchor=(-0.01, 1.015), ncol=1,
        handletextpad=0.4, labelspacing=0.25, borderpad=0.2, fontsize=7.5)

    # (b) within-pair variance phi^2
    gx = np.arange(len(GENES))
    wb = 0.34
    ax_b.bar(gx - 0.19, [float(v_med["phi2_per_gene"][g]) for g in GENES], width=wb,
             color=S.PERI, edgecolor=S.INK_PERI, linewidth=0.4, zorder=2)
    ax_b.bar(gx + 0.19, [float(v_mean["phi2_per_gene"][g]) for g in GENES], width=wb,
             color=S.PEACH, edgecolor=S.INK_PEACH, linewidth=0.4, zorder=2)
    ax_b.set_yscale("log")
    ax_b.set_ylim(0.25, 500.0)
    ax_b.set_yticks([0.3, 1, 10, 100])
    ax_b.set_yticklabels(["0.3", "1", "10", "100"])
    ax_b.set_xticks(gx)
    ax_b.set_xticklabels(GENES, fontsize=7.1, rotation=45, ha="right", rotation_mode="anchor")
    ax_b.set_xlim(-0.65, len(GENES) - 0.35)
    ax_b.set_ylabel("Within-pair variance φ² (log scale)", fontsize=7.8)
    S.style_ax(ax_b)
    ax_b.tick_params(axis="x", length=0, pad=2.5)
    S.panel_label(ax_b, "b", x=-0.28, y=1.06)

    # (c) pooled cross-atlas I^2
    cx = np.arange(len(I2_DEFS))
    pooled = [float(triple[k]["I2_pooled"]) for k, _ in I2_DEFS]
    ax_c.axhline(float(i2_18["I2_pooled"]), color=S.NEUTRAL_MID, lw=0.9, ls="--", zorder=1)
    ax_c.bar(cx, pooled, width=0.58, color=S.CYAN, edgecolor=S.INK_CYAN, linewidth=0.4, zorder=2)
    for i, v in enumerate(pooled):
        ax_c.text(i, v + 0.008, f"{v:.3f}", ha="center", va="bottom", fontsize=7.4)
    ax_c.set_xticks(cx)
    ax_c.set_xticklabels([lab for _, lab in I2_DEFS], fontsize=7.4)
    ax_c.set_ylim(0.0, 0.56)
    ax_c.set_yticks([0.0, 0.2, 0.4])
    ax_c.set_ylabel("Pooled cross-atlas I²", fontsize=7.8)
    S.style_ax(ax_c)
    ax_c.tick_params(axis="x", length=0, pad=3.0)
    S.panel_label(ax_c, "c", x=-0.22, y=1.06)

    # (d) per-cell I^2
    for xpos, df, col, edge in ((0.0, k2_b, S.CYAN, S.INK_CYAN), (1.0, k2_1, S.LILAC, S.INK_LILAC)):
        vals = df["I2"].to_numpy(float)
        jit = np.linspace(-0.17, 0.17, len(vals))
        ax_d.scatter(xpos + jit, vals, s=14, facecolor=col, edgecolor=edge, linewidth=0.4, zorder=3)
        ax_d.plot([xpos - 0.27, xpos + 0.27], [np.median(vals)] * 2, color=S.NEUTRAL_BLACK, lw=1.0, zorder=4)
    ax_d.axhline(0.5, color=S.NEUTRAL_MID, lw=0.8, ls="--", zorder=1)
    ax_d.text(0.50, 0.525, "I² = 0.5", ha="center", va="bottom", fontsize=7.6,
              color=S.NEUTRAL_DARK, zorder=6,
              bbox=dict(facecolor="white", alpha=1.0, edgecolor="none", pad=0.5))
    ax_d.set_xlim(-0.55, 1.55)
    ax_d.set_ylim(-0.04, 1.12)
    ax_d.set_xticks([0.0, 1.0])
    ax_d.set_xticklabels(["26 atlases", "18 atlases"], fontsize=7.8)
    ax_d.set_yticks([0.0, 0.5, 1.0])
    ax_d.set_ylabel("Per-cell I² (k ≥ 2 atlases)", fontsize=8.0)
    S.style_ax(ax_d)
    ax_d.tick_params(axis="x", length=0)
    S.panel_label(ax_d, "d", x=-0.18, y=1.06)

    # (e) top-quartile AUC across atlas strata
    all26 = bsum[bsum["subset"] == "All_26_atlases"]
    mean_rho = all26.set_index("method")[["isg15_nond6_rho", "hall_ifna_nond6_rho"]].mean(axis=1)
    order = list(mean_rho.sort_values(ascending=True).index)
    n_m = len(order)
    ypos = {m: n_m - 1 - i for i, m in enumerate(order)}
    STRAT_COLORS = [(S.PERI, S.INK_PERI), (S.CYAN, S.INK_CYAN), (S.LILAC, S.INK_LILAC), (S.PEACH, S.INK_PEACH)]
    h4 = 0.19
    for j, ((key, disp), (fc, ec)) in enumerate(zip(SUBSET, STRAT_COLORS)):
        sub = bsum[bsum["subset"] == key].set_index("method")
        n_sub = int(sub.loc[order[0], "n"])
        for m in order:
            ax_e.barh(ypos[m] + (j - 1.5) * h4, float(sub.loc[m, "topQ_isg15_auc"]), height=h4,
                      color=fc, edgecolor=ec, linewidth=0.3, zorder=2,
                      label=f"{disp} (n = {n_sub})" if m == order[0] else None)
    ax_e.axvline(0.5, color=S.NEUTRAL_MID, lw=0.8, ls="--", zorder=1)
    ax_e.set_yticks([ypos[m] for m in order])
    ax_e.set_yticklabels([LABEL[m] for m in order], fontsize=7.6)
    ax_e.set_ylim(-0.70, n_m + 0.50)
    ax_e.set_xlim(0.25, 1.02)
    ax_e.set_xticks([0.3, 0.5, 0.7, 0.9])
    ax_e.set_xlabel("Top-quartile AUC", fontsize=8.0)
    S.style_ax(ax_e)
    ax_e.tick_params(axis="y", length=0)
    ax_e.legend(loc="lower left", bbox_to_anchor=(-0.005, 1.015), ncol=2,
                handletextpad=0.4, columnspacing=1.2, labelspacing=0.25, borderpad=0.2, fontsize=7.6)
    S.panel_label(ax_e, "e", x=-0.18, y=1.135)
    ax_e.text(0.512, n_m + 0.12, "AUC = 0.50", ha="left", va="center", fontsize=7.6, color=S.NEUTRAL_MID, zorder=6)

    written = S.save_figure(fig, "Figure_S4", STAGE_SI, embed_dir=None, save_eps=True)
    print("[S4_v3] exported:", written)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
