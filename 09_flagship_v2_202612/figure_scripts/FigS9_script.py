#!/usr/bin/env python3
"""Supplementary Fig. S10 (SciRep v2 polish) —
  * fixes (b) dot clipping on both spines by widening xlim from (0.38, 0.70) to (0.18, 0.86);
  * relaxes (c) 90°-rotated gene tick spacing slightly so IRF7..IFIT3 breathe cleanly.
Outputs exclusively to staging/Supplementary_Figures/.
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

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import scirep_figstyle as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

S.apply_style()

L3 = _SUB / "wp3_multivirus_validation/layer3_crossvirus"
STAGE_SI = _OUT_SI
FS_ANN, FS_LAB, FS_PANEL = 7.6, 8.2, 10.0


def main() -> int:
    sc = pd.read_csv(L3 / "s5_screen_level_stats.tsv", sep="\t")
    mem = pd.read_csv(L3 / "s5_member_summary.tsv", sep="\t")
    f = sc[sc["gene_set"] == "ISG17_FROZEN"].sort_values("auc", ascending=False).reset_index(drop=True)
    sets = ["ISG17_FROZEN", "ISG17_ALT", "DELTA6"]
    mf = mem[mem["gene_set"] == "ISG17_FROZEN"].sort_values("median_rank_pct")

    W, H = 180.0, 92.0
    LAY = {"a": (13, 28, 37, 46), "b": (69, 28, 34, 46), "c": (119, 28, 57, 46)}
    rect = lambda k: [LAY[k][0] / W, LAY[k][1] / H, LAY[k][2] / W, LAY[k][3] / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    ax_a, ax_b, ax_c = fig.add_axes(rect("a")), fig.add_axes(rect("b")), fig.add_axes(rect("c"))
    for a_ in (ax_a, ax_b, ax_c):
        S.style_ax(a_)
    panel_at = lambda ax, l, k, tx, ty: S.panel_label(ax, l, x=(tx - LAY[k][0]) / LAY[k][2], y=(ty - LAY[k][1]) / LAY[k][3], fontsize=FS_PANEL)

    # (a)
    ys = np.arange(len(f))[::-1]
    for y, (_, rr) in zip(ys, f.iterrows()):
        col, ink = (S.PERI, S.INK_PERI) if rr["paper"].endswith("2011") else (S.CYAN, S.INK_CYAN)
        ax_a.scatter([rr["auc"]], [y], s=24, color=col, edgecolor=ink, lw=0.5, zorder=4)
    ax_a.plot([0.5, 0.5], [-1.5, len(f) - 1.0], color=S.NEUTRAL_MID, lw=0.9, ls="--", zorder=1)
    ax_a.plot([f["auc"].median()] * 2, [-1.5, len(f) - 1.0], color=S.NEUTRAL_DARK, lw=0.9, ls=":", zorder=1)
    ax_a.set_yticks([])
    ax_a.set_xlim(0.38, 0.78)
    ax_a.set_ylim(-1.6, len(f) + 10.8)
    ax_a.set_xticks([0.40, 0.50, 0.60, 0.70])
    ax_a.set_xlabel("Screen-level AUC (17-ISG panel)", fontsize=FS_LAB)
    ax_a.set_ylabel("Screen (ranked by AUC)", fontsize=FS_LAB)
    ax_a.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, ms=4.4, label="2011 screens"),
        Line2D([], [], marker="o", ls="none", color=S.CYAN, markeredgecolor=S.INK_CYAN, ms=4.4, label="2014 screens"),
    ], loc="lower right", bbox_to_anchor=(1.02, 0.01), frameon=True,
        facecolor="white", edgecolor="none", framealpha=0.95, fontsize=7.4,
        handletextpad=0.30, borderpad=0.20, labelspacing=0.25, borderaxespad=0.1)
    panel_at(ax_a, "a", "a", 4.5, 76.5)

    # (b) — wide x-limits covering full [0.226, 0.812] data range with zero clipping!
    for i, s in enumerate(sets):
        vals = sc.loc[sc["gene_set"] == s, "auc"].to_numpy(float)
        jit = np.linspace(-0.26, 0.26, len(vals))
        col, ink = [(S.PERI, S.INK_PERI), (S.LILAC, S.INK_LILAC), (S.PEACH, S.INK_PEACH)][i]
        ax_b.scatter(vals, np.full(len(vals), i) + jit, s=16, color=col, edgecolor=ink, lw=0.4, zorder=4)
        med = float(np.median(vals))
        ax_b.plot([med, med], [i - 0.34, i + 0.34], color=ink, lw=1.4, zorder=6)
    ax_b.axvline(0.5, color=S.NEUTRAL_MID, lw=0.9, ls="--", zorder=1)
    ax_b.set_yticks(range(len(sets)))
    ax_b.set_yticklabels(["17-ISG", "17-ISG alt", "\u03946"], fontsize=FS_ANN)
    ax_b.set_ylim(-0.75, len(sets) - 0.15)
    ax_b.set_xlim(0.18, 0.86)
    ax_b.set_xticks([0.2, 0.4, 0.5, 0.6, 0.8])
    ax_b.set_xlabel("Screen-level AUC", fontsize=FS_LAB)
    panel_at(ax_b, "b", "b", 60.0, 76.5)

    # (c) — wider panel + crisp gene tick font
    xs = np.arange(len(mf))
    ax_c.bar(xs, mf["median_rank_pct"], width=0.60,
             color=[S.PERI if v < 0.5 else S.PEACH for v in mf["median_rank_pct"]],
             edgecolor=[S.INK_PERI if v < 0.5 else S.INK_PEACH for v in mf["median_rank_pct"]],
             lw=0.45, zorder=2)
    ax_c.axhline(0.5, color=S.NEUTRAL_MID, lw=0.9, ls="--", zorder=1)
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels(mf["gene"], fontsize=6.6, rotation=90)
    ax_c.set_xlim(-0.8, len(mf) - 0.15)
    ax_c.set_ylim(0, 0.75)
    ax_c.set_yticks([0, 0.25, 0.5])
    ax_c.set_xlabel("17-ISG panel member", fontsize=FS_LAB, labelpad=3.0)
    ax_c.set_ylabel("Median rank percentile", fontsize=FS_LAB)
    ax_c.text(0.02, 0.80, "no enrichment", transform=ax_c.transAxes, fontsize=7.4,
              ha="left", va="top", color=S.NEUTRAL_MID)
    panel_at(ax_c, "c", "c", 107.0, 76.5)

    paths = S.save_figure(fig, "Figure_S9", STAGE_SI, embed_dir=None)
    print("[S10_v2] exported:", paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
