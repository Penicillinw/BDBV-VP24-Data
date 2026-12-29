#!/usr/bin/env python3
"""Supplementary Fig. S5 v3 (CHG-0063) — typography polish (log10 -> log₁₀, >= -> ≥, solid premixed CI bars).
Based on figS4_v2.py (kept read-only; renumbered Figure_S4 -> Figure_S5 in CHG-0053).
Retains the frozen 5-dataset pre-upgrade gap-audit matrix in panel (d).
Outputs exclusively to polish_fix_20261227/staging_chg0063/Supplementary_Figures/Figure_S5.{pdf,eps,png}.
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
import os
import sys
from pathlib import Path

import numpy as np

ROOT = _SUB
WORK = _SUB
OUT_STG = _OUT_SI

if str(_THIS_DIR) not in sys.path:

    sys.path.insert(0, str(_THIS_DIR))
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))
import mpl_ps_type42_fix  # noqa: E402
mpl_ps_type42_fix.install()

import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from f4_exact_helpers import exact_perm  # noqa: E402
from f4_exact_helpers import per_cell_values  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 7,
    "axes.labelsize": 7.5,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
})

REF_WARM = "#F59790"
REF_WARM_MID = "#F5DBB6"
REF_COOL_MID = "#C8D4E9"
REF_COOL = "#9EAAD1"
INK_WARM = "#A63F2E"
INK_ORANGE = "#8F6B2B"
INK_COOL = "#3F4E8C"
INK_GREY = "#4D4D4D"
NEUTRAL_GREY = "#BDBDBD"
ABSENT_FILL = "#ECECEC"

RULES = ["first_probe", "mean", "median", "min", "max", "top_probe", "top_var_probe"]


def tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


def panel_a(ax):
    rows = {"baseline": 2, "fold": 1, "level": 0}
    colours = {"baseline": REF_COOL, "fold": REF_WARM_MID, "level": REF_WARM}
    inks = {"baseline": INK_COOL, "fold": INK_ORANGE, "level": INK_WARM}
    marker = {"A": "o", "B": "s"}
    cache = {}
    for rule in RULES:
        vals = per_cell_values(rule)
        cells = list(vals)
        labels = [vals[c]["phenotype"] for c in cells]
        cache[rule] = (vals, cells, labels)

    for rule_i, rule in enumerate(RULES):
        vals, cells, labels = cache[rule]
        jitter = (rule_i - 3) * 0.058
        for mode in ("A", "B"):
            for q in ("baseline", "fold", "level"):
                v = {q: [vals[c][q] for c in cells]}
                res, _ = exact_perm(v, labels, mode=mode)
                ax.plot(res["auc"][q], rows[q] + jitter + (0.0 if mode == "A" else 0.24),
                        marker=marker[mode], ms=3.1,
                        mfc=colours[q] if mode == "A" else "white",
                        mec=inks[q], mew=0.7, ls="none", zorder=3)
    ax.axvline(0.5, color=fs.PALETTE["neutral_mid"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["level", "fold", "baseline"])
    ax.set_ylim(-0.45, 2.62)
    ax.set_xlim(0.42, 0.97)
    ax.set_xlabel("AUC, restricted vs permissive")
    ax.plot([], [], "o", ms=3.1, mfc=fs.PALETTE["neutral_dark"],
            mec=fs.PALETTE["neutral_dark"], label="Four permissive only")
    ax.plot([], [], "s", ms=3.1, mfc="white", mec=fs.PALETTE["neutral_dark"],
            label="Plus two partial")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2,
              handletextpad=0.25, borderaxespad=0.0, columnspacing=0.9,
              labelspacing=0.2, fontsize=6.0)
    fs.panel_label(ax, "a")
    return cache


def panel_b(ax, cache):
    for mode, colour in (("A", REF_WARM), ("B", REF_WARM_MID)):
        vals, cells, labels = cache["mean"]
        v = {q: [vals[c][q] for c in cells] for q in ("baseline", "level")}
        res, null = exact_perm(v, labels, mode=mode)
        diff = np.asarray(null["level"]) - np.asarray(null["baseline"])
        vals_u, counts = np.unique(np.round(diff, 6), return_counts=True)
        ax.step(vals_u, counts / counts.sum(), where="mid", color=colour, lw=1.0)
        obs = res["auc_diff_level_minus_baseline"]
        lo, hi = res["diff_null_ci95_level_minus_baseline"]
        ax.plot([lo, hi], [0.008, 0.008], lw=2.2, color=tint(colour, 0.45),
                solid_capstyle="butt", zorder=1)
        ax.plot([obs], [0.0025], marker="v", ms=4.2, clip_on=False,
                color=(INK_WARM if mode == "A" else INK_ORANGE), zorder=4)
    ax.set_xlabel("AUC(level) \u2212 AUC(baseline)")
    ax.set_ylabel("Null probability")
    ax.set_xlim(-0.45, 0.45)
    ax.set_ylim(0, 0.34)
    ax.set_yticks([0.0, 0.1, 0.2, 0.3])
    handles = [plt.Line2D([], [], color=REF_WARM, lw=1.0, label="Four permissive only"),
               plt.Line2D([], [], color=REF_WARM_MID, lw=1.0, label="Plus two partial")]
    ax.legend(handles=handles, loc="upper left", handlelength=1.4,
              handletextpad=0.35, borderaxespad=0.1, labelspacing=0.25, fontsize=6.0)
    fs.panel_label(ax, "b")


def panel_c(ax):
    src = _FIG_IN / "viral_mrna_summary.json"
    data = json.loads(src.read_text(encoding="utf-8"))
    totals = data["totals_reads"]
    viruses = ["EBOV", "RESTV", "BDBV", "SUDV"]
    colours = {"EBOV": REF_COOL, "RESTV": NEUTRAL_GREY, "BDBV": REF_WARM, "SUDV": REF_COOL_MID}
    edges = {"EBOV": INK_COOL, "RESTV": INK_GREY, "BDBV": INK_WARM, "SUDV": INK_COOL}
    days = [1, 2, 3]
    width = 0.19
    for i, virus in enumerate(viruses):
        y = [np.log10(totals[f"{virus}_D{d}"] + 1) for d in days]
        ax.bar([d + (i - 1.5) * width for d in days], y, width=width * 0.92,
               color=colours[virus], edgecolor=edges[virus], lw=0.5, label=virus)
    ax.set_xticks(days)
    ax.set_xticklabels([f"{d}" for d in days])
    ax.set_xlabel("Day post-infection", labelpad=1.5)
    ax.set_ylabel(r"Viral mRNA, $\mathrm{log}_{10}$(reads + 1)")
    ax.set_ylim(0, 7.6)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2,
              handlelength=0.8, columnspacing=0.8, handletextpad=0.3, labelspacing=0.25)
    fs.panel_label(ax, "c")


def panel_d(ax):
    datasets = ["GSE114905", "GSE309699", "GSE226106", "GSE46599", "GSE342661"]
    reqs = ["BDBV", "EBOV", "Same host cell type", "Host transcriptome",
            "IFN readout", "\u2265 2 replicates", "Publicly released"]
    grid = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0, 1.0, 1.0],
    ])
    colour_map = {1.0: REF_COOL_MID, 0.0: ABSENT_FILL}
    n_rows = grid.shape[0]
    for i in range(n_rows):
        for j in range(grid.shape[1]):
            ax.add_patch(plt.Rectangle((j, n_rows - 1 - i), 1, 1,
                                       facecolor=colour_map[grid[i, j]], edgecolor="none", zorder=2))
    for i in range(n_rows + 1):
        ax.plot([0, grid.shape[1]], [i, i], color="white", lw=1.6, zorder=3)
    for j in range(grid.shape[1] + 1):
        ax.plot([j, j], [0, n_rows], color="white", lw=1.6, zorder=3)
    ax.set_xlim(0, grid.shape[1])
    ax.set_ylim(0, n_rows)
    ax.set_xticks(np.arange(grid.shape[1]) + 0.5)
    ax.set_xticklabels(datasets, fontsize=5.4)
    ax.set_yticks(np.arange(n_rows) + 0.5)
    ax.set_yticklabels(reqs[::-1])
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0, pad=5.5)
    handles = [Patch(facecolor=REF_COOL_MID, edgecolor="none", label="present"),
               Patch(facecolor=ABSENT_FILL, edgecolor="#D0D0D0", label="absent or not applicable")]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.02),
              ncol=2, handlelength=0.9, handleheight=0.9, columnspacing=0.9,
              handletextpad=0.3, borderaxespad=0.0, labelspacing=0.2, fontsize=6.0)
    fs.panel_label(ax, "d")


def main() -> int:
    fig, axes = plt.subplots(2, 2, figsize=fs.figsize(170, 108))
    cache = panel_a(axes[0][0])
    panel_b(axes[0][1], cache)
    panel_c(axes[1][0])
    panel_d(axes[1][1])
    fig.subplots_adjust(left=0.085, right=0.975, wspace=0.42, hspace=0.62)
    for ax in axes.ravel():
        fs.no_top_right(ax)
    axes[1][1].spines["left"].set_visible(False)
    axes[1][1].spines["bottom"].set_visible(False)
    OUT_STG.mkdir(parents=True, exist_ok=True)
    OUT_STG.mkdir(parents=True, exist_ok=True)
    stem = OUT_STG / "Figure_S5"
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.eps", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.png", dpi=720, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"[figS5_v3] exported: {stem}.{{pdf,eps,png}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
