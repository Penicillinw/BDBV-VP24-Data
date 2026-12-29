#!/usr/bin/env python3
"""Supplementary Fig. S7 v2 (CHG-0063) — typography polish (log2 -> log₂, premixed solid colors for EPS).
Based on FigS4_nasal_epithelium.py (kept read-only; renumbered Figure_S6 -> Figure_S7 in CHG-0053).
Outputs exclusively to polish_fix_20261227/staging_chg0063/Supplementary_Figures/Figure_S7.{pdf,eps,png}.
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
WORK = _SUB
OUT_STG = _OUT_SI
DATA = _FIG_IN

if str(_THIS_DIR) not in sys.path:

    sys.path.insert(0, str(_THIS_DIR))
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))
import mpl_ps_type42_fix  # noqa: E402
mpl_ps_type42_fix.install()

import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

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
    "font.size": 8,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

TRT_ORDER = ["Ctrl", "IFNB1", "IFNL1", "IFNL2", "IFNL3", "IFNL4"]
TRT_LABEL = {"Ctrl": "untreated", "IFNB1": "IFN-\u03b21", "IFNL1": "IFN-\u03bb1",
             "IFNL2": "IFN-\u03bb2", "IFNL3": "IFN-\u03bb3", "IFNL4": "IFN-\u03bb4"}

REF_WARM = "#F59790"
REF_WARM_MID = "#F5DBB6"
REF_COOL_MID = "#C8D4E9"
REF_COOL = "#9EAAD1"
REF_SPARE = "#CDE2E8"
INK_GREY = "#4D4D4D"
NEUTRAL_GREY = "#BDBDBD"

COLOR = {"Ctrl": NEUTRAL_GREY, "IFNB1": REF_WARM, "IFNL1": REF_WARM_MID,
         "IFNL2": REF_COOL_MID, "IFNL3": REF_COOL, "IFNL4": REF_SPARE}
ROUTE_COLOR = {"apical-basal": REF_COOL, "apical-only": REF_WARM}
REF_CMAP = LinearSegmentedColormap.from_list("ref2seq", [REF_COOL, REF_COOL_MID, REF_WARM_MID, REF_WARM])
REF_VMIN, REF_VMAX = 0.0, 6.0

TIMES = ["6h", "24h", "72h"]
ROUTES = ["apical-basal", "apical-only"]
ROUTE_LABEL = {"apical-basal": "apical + basal", "apical-only": "apical only"}
ROUTE_BLOCK = {"apical-basal": "apical + basal", "apical-only": "apical only"}


def tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


def main() -> int:
    s = pd.read_csv(DATA / "gse342661_sample_scores.tsv", sep="\t")
    tests = pd.read_csv(DATA / "gse342661_paired_tests.tsv", sep="\t")

    fig = plt.figure(figsize=fs.figsize(170, 168))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.45,
                          wspace=0.56, left=0.145, right=0.985, top=0.955, bottom=0.085)

    # (a) level
    ax = fig.add_subplot(gs[0, 0], gid="a")
    width = 0.13
    xs = np.arange(len(TIMES))
    for r_i, route in enumerate(ROUTES):
        for t_i, trt in enumerate(TRT_ORDER):
            means, errs = [], []
            for t in TIMES:
                v = s[(s["route"] == route) & (s["time"] == t) & (s["treatment"] == trt)]["ISG17"]
                means.append(v.mean())
                errs.append(v.std(ddof=1) / np.sqrt(len(v)))
            offset = (t_i - 2.5) * width
            pos = xs + offset + (r_i - 0.5) * 0.75
            ax.errorbar(pos, means, yerr=errs, fmt="o", ms=2.6, lw=0.8,
                        color=COLOR[trt], mfc=COLOR[trt], mec="white", mew=0.3,
                        label=TRT_LABEL[trt] if r_i == 0 else None)
            if r_i == 1:
                ax.plot(pos, means, ls="none", marker="_", ms=3, color=tint(COLOR[trt], 0.45))
    ax.set_xticks(xs)
    ax.set_xticklabels([t.replace("h", " h") for t in TIMES], fontsize=6.5)
    ax.set_xlim(-0.75, len(TIMES) - 0.25)
    ax.set_ylabel("ISG17 module\n" + r"$\mathrm{log}_2$(TPM + 1)", fontsize=7.5)
    ax.legend(fontsize=6.0, ncol=5, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.20), handletextpad=0.2, columnspacing=0.55)
    ax.set_ylim(3, 12)
    ax.grid(axis="y", lw=0.3, color="#e6e6e6")
    ax.set_axisbelow(True)
    fs.panel_label(ax, "a")

    # (b) induction heatmap
    ax = fig.add_subplot(gs[0, 1], gid="b")
    arms = ["IFNB1", "IFNL1", "IFNL2", "IFNL3", "IFNL4"]
    mat = np.full((len(arms), len(ROUTES) * len(TIMES)), np.nan)
    cols = [(r, t) for r in ROUTES for t in TIMES]
    for i, a in enumerate(arms):
        for j, (r, t) in enumerate(cols):
            v = s[(s["route"] == r) & (s["time"] == t) & (s["treatment"] == a)]["fold_ISG17"]
            mat[i, j] = v.mean()
    im = ax.imshow(mat, cmap=REF_CMAP, vmin=REF_VMIN, vmax=REF_VMAX, aspect="auto")
    ax.set_yticks(range(len(arms)))
    ax.set_yticklabels([TRT_LABEL[a] for a in arms], fontsize=6.5)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([t.replace("h", " h") for _, t in cols], fontsize=6.0)
    for _xc, _r in ((1.0, "apical-basal"), (4.0, "apical-only")):
        ax.text(_xc, -0.20, ROUTE_BLOCK[_r], ha="center", va="top", fontsize=6.0,
                color=INK_GREY, transform=ax.get_xaxis_transform())
    ax.axvline(2.5, color="white", lw=1.2)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("\u0394 " + r"$\mathrm{log}_2$(TPM + 1)", fontsize=7.2)
    cb.ax.tick_params(labelsize=6.0)
    fs.panel_label(ax, "b")

    # (c) forest plot
    ax = fig.add_subplot(gs[1, 0], gid="c")
    rows = tests[(tests["kind"] == "level_I_vs_III_pooled")].copy()
    order = [("apical-basal", "IFNL1"), ("apical-basal", "IFNL2"),
             ("apical-basal", "IFNL3"), ("apical-basal", "IFNL4"),
             ("apical-basal", "IFNL123_mean"),
             ("apical-only", "IFNL1"), ("apical-only", "IFNL2"),
             ("apical-only", "IFNL3"), ("apical-only", "IFNL4"),
             ("apical-only", "IFNL123_mean")]
    labels, y, ypos = [], 0, []
    for r, iso in order:
        sel = rows[(rows["route"] == r) & (rows["isoform"] == iso)]
        if len(sel) == 0:
            continue
        rec = sel.iloc[0]
        n = int(rec["n_pairs"])
        sd = rec["sd_diff"]
        se = sd / np.sqrt(n) if not pd.isna(sd) else np.nan
        lo, hi = rec["mean_diff"] - 2.145 * se, rec["mean_diff"] + 2.145 * se
        col = ROUTE_COLOR[r]
        ax.errorbar(rec["mean_diff"], y, xerr=[[rec["mean_diff"] - lo], [hi - rec["mean_diff"]]],
                    fmt="o", ms=3.4, color=col, mfc=col, mec="white", mew=0.4, lw=0.9, capsize=1.8)
        star = "*" if rec["sign_flip_p"] <= 0.001 else ("n.s." if rec["sign_flip_p"] > 0.05 else "")
        tag = {"IFNL123_mean": "IFN-\u03bb1\u2013\u03bb3 mean"}.get(iso, TRT_LABEL.get(iso, iso))
        labels.append(f"{tag}   {star}")
        ypos.append(y)
        y += 1
        if iso == "IFNL123_mean":
            y += 0.6
    ax.axvline(0, color="#888888", lw=0.6, ls="--")
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=6.0)
    ax.invert_yaxis()
    ax.set_xlabel("IFN-\u03b21 minus type III (\u0394 " + r"$\mathrm{log}_2$, 3 time points pooled)", fontsize=7.3)
    ax.grid(axis="x", lw=0.3, color="#e6e6e6")
    ax.set_axisbelow(True)
    ax.legend(
        handles=[
            Line2D([], [], marker="o", ls="none", color=REF_COOL, ms=3.4, label="apical + basal"),
            Line2D([], [], marker="o", ls="none", color=REF_WARM, ms=3.4, label="apical only"),
        ],
        fontsize=6.0, frameon=False, loc="upper center",
        bbox_to_anchor=(0.5, -0.20), ncol=2, handletextpad=0.2,
    )
    ax.set_xlim(-1.1, 6.4)
    fs.panel_label(ax, "c")

    # (d) negative controls (solid premixed colors for zero EPS alpha warnings)
    ax = fig.add_subplot(gs[1, 1], gid="d")
    for mod, col, mk in (("HK", "#8C8C8C", "o"), ("RECEPTOR", REF_COOL, "s")):
        for r in ROUTES:
            xs2, ys, es = [], [], []
            for j, t in enumerate(TIMES):
                for k, trt in enumerate(TRT_ORDER):
                    v = s[(s["route"] == r) & (s["time"] == t) & (s["treatment"] == trt)][mod]
                    xs2.append(j * 1.0 + (k - 2.5) * 0.13 + (0.0 if r == "apical-basal" else 0.06))
                    ys.append(v.mean())
                    es.append(v.std(ddof=1) / np.sqrt(len(v)))
            c_draw = tint(col, 0.95) if r == "apical-basal" else tint(col, 0.55)
            ax.errorbar(xs2, ys, yerr=es, fmt=mk, ms=2.4, lw=0.7, color=c_draw,
                        mfc="white" if r == "apical-only" else c_draw, mew=0.6,
                        label=f"{mod} ({ROUTE_LABEL[r]})")
    ax.set_xticks(range(len(TIMES)))
    ax.set_xticklabels([t.replace("h", " h") for t in TIMES], fontsize=6.5)
    ax.set_ylim(3.6, 9.2)
    ax.set_ylabel("Module level\n" + r"$\mathrm{log}_2$(TPM + 1)", fontsize=7.5)
    ax.legend(fontsize=6.0, ncol=2, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.20), handletextpad=0.3, columnspacing=0.6)
    ax.grid(axis="y", lw=0.3, color="#e6e6e6")
    ax.set_axisbelow(True)
    fs.panel_label(ax, "d")

    OUT_STG.mkdir(parents=True, exist_ok=True)
    OUT_STG.mkdir(parents=True, exist_ok=True)
    stem = OUT_STG / "Figure_S7"
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.eps", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.png", dpi=720, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"[figS7_v2] exported: {stem}.{{pdf,eps,png}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
