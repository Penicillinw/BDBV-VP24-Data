#!/usr/bin/env python3
"""Supplementary Fig. S1 (SciRep v2 polish_fix_20261227):
  1. Panel (a) converted from ranked stem/lollipop plot to a crisp flat pastel
     bar chart consistent with main-manuscript Fig. 1's bar aesthetic (thin
     matching dark borders on highlighted bars, rectangular Patch legend
     swatches, zero lollipop circles, clean Coverage-limited rings + callouts).
  2. Panel (d) BUG FIX: plots Z-standardised `x_all_labels` (not raw
     `hpa_delta`) against `y_all_labels` so both axes share the exact same scale
     with the y = x identity line and [-2.2, 2.2] diverging colour range.
     (Linear standardisation preserves R^2 = 0.3177, P = 5.77e-15, and
     Spearman rho = 0.5191; OLS slope corrects from 1.9976 to 0.5934.)
  3. Preserves exact 180 x 150 mm 2x2 layout and panels (b)-(c) unchanged.

Outputs to BDBV_FIG_OUT (default: 09_flagship_v2_202612/_reproduced_figures/Supplementary_Figures/).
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

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats as sp_stats

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import scirep_figstyle as S

S.apply_style()

DELTA = _FIG_IN / "restriction_gradient.tsv"
COMP = _FIG_IN / "compartment_coverage.tsv"
PAIRS = _FIG_IN / "b5_matched_pairs.tsv"
OUT_DIR = _OUT_SI

HIGH = [
    "enterocytes", "urothelial cells", "kupffer cells", "monocytes",
    "macrophages", "microglia", "vascular endothelial cells",
    "colonocytes", "epididymal efferent duct ciliated cells",
    "respiratory ciliated cells", "ocular epithelial cells", "hepatocytes",
]
LOW = [
    "retinal pigment epithelial cells", "rod photoreceptor cells",
    "sertoli cells", "leydig cells", "choroid plexus epithelial cells",
]
COVERAGE_LIMITED = ("urothelial cells", "choroid plexus epithelial cells")
VMIN, VMAX = -2.2, 2.2
NORM = Normalize(VMIN, VMAX)


def read_delta():
    with DELTA.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        for k in ("delta_restriction", "IFN_I_capacity", "IFN_III_capacity", "ISG_priming"):
            r[k] = float(r[k])
    rows.sort(key=lambda r: -r["delta_restriction"])
    return rows


def main() -> int:
    rows = read_delta()
    by = {r["cell_type"]: r for r in rows}
    ranks = {r["cell_type"]: i for i, r in enumerate(rows, 1)}

    W, H = 180.0, 150.0
    fig = plt.figure(figsize=S.figsize(W, H))

    def _rect(x0, y0, w, h):
        return [x0 / W, y0 / H, w / W, h / H]

    ax_a = fig.add_axes(_rect(14.0, 96.0, 56.0, 44.0))
    ax_b = fig.add_axes(_rect(116.0, 96.0, 46.0, 44.0))
    ax_c = fig.add_axes(_rect(37.0, 11.0, 54.0, 68.0))
    ax_d = fig.add_axes(_rect(112.0, 11.0, 58.0, 68.0))

    # ---- (a) Ranked bar chart of all 154 cell types (Fig. 1 flat pastel bordered-bar style)
    high_set = set(HIGH)
    low_set = set(LOW)
    x_bg, y_bg = [], []
    x_hi, y_hi = [], []
    x_lo, y_lo = [], []
    for i, r in enumerate(rows, 1):
        ct = r["cell_type"]
        val = r["delta_restriction"]
        if ct in high_set:
            x_hi.append(i); y_hi.append(val)
        elif ct in low_set:
            x_lo.append(i); y_lo.append(val)
        else:
            x_bg.append(i); y_bg.append(val)

    ax_a.bar(x_bg, y_bg, width=0.88, color=S.NEUTRAL_LIGHT, edgecolor="none",
             linewidth=0.0, zorder=2)
    ax_a.bar(x_hi, y_hi, width=1.05, color=S.CORAL, edgecolor=S.INK_CORAL,
             linewidth=0.35, zorder=3)
    ax_a.bar(x_lo, y_lo, width=1.05, color=S.PERI, edgecolor=S.INK_PERI,
             linewidth=0.35, zorder=3)
    ax_a.axhline(0.0, color=S.NEUTRAL_DARK, lw=0.65, zorder=4)

    for name in COVERAGE_LIMITED:
        ax_a.plot([ranks[name]], [by[name]["delta_restriction"]], "o", ms=5.8,
                  mfc="none", mec=S.NEUTRAL_BLACK, mew=0.85, ls="none", zorder=5)
    for name, xy_t, ha in (
        ("urothelial cells", (15.0, 1.62), "left"),
        ("choroid plexus epithelial cells", (152.0, 0.80), "right"),
    ):
        ax_a.annotate(S.cell_label(name), xy=(ranks[name], by[name]["delta_restriction"]),
                      xytext=xy_t, ha=ha, va="bottom", fontsize=8.0, color=S.NEUTRAL_DARK,
                      arrowprops=dict(arrowstyle="-", lw=0.55, color=S.NEUTRAL_MID,
                                      shrinkA=1.0, shrinkB=2.8))

    ax_a.set_xlim(0, 158)
    ax_a.set_ylim(-2.25, 2.25)
    ax_a.set_xlabel("Cell types, ranked by Δ6 (1–154)")
    ax_a.set_ylabel("Δ6 (z units)")
    ax_a.legend(handles=[
        Patch(facecolor=S.CORAL, edgecolor=S.INK_CORAL, linewidth=0.45,
              label="Amplification set (12)"),
        Patch(facecolor=S.PERI, edgecolor=S.INK_PERI, linewidth=0.45,
              label="Sanctuary set (5)"),
        Line2D([], [], marker="o", ms=5.4, mfc="none", mec=S.NEUTRAL_BLACK, mew=0.85,
               ls="none", label="Coverage-limited"),
    ], loc="lower left", bbox_to_anchor=(0.01, 0.01), handlelength=1.0,
       handleheight=0.85, handletextpad=0.40, labelspacing=0.28, fontsize=7.8)
    S.style_ax(ax_a)
    S.panel_label(ax_a, "a", x=-0.18, y=1.06)

    # ---- (b) Three-component heatmap (unchanged)
    order_b = [
        "pdcs", "enterocytes", "urothelial cells", "kupffer cells", "monocytes",
        "macrophages", "microglia", "vascular endothelial cells", "colonocytes",
        "hepatocytes", "respiratory ciliated cells", "ocular epithelial cells",
        "choroid plexus epithelial cells", "leydig cells", "sertoli cells",
        "rod photoreceptor cells", "retinal pigment epithelial cells",
    ]
    keys = ["IFN_I_capacity", "IFN_III_capacity", "ISG_priming"]
    mat = np.array([[by[c][k] for k in keys] for c in order_b])
    im = ax_b.imshow(mat, cmap=S.CMAP_DIVERGING, vmin=VMIN, vmax=VMAX, aspect="auto")
    ax_b.set_xticks(range(3))
    ax_b.set_xticklabels(["Type I\nreceptor", "Type III\nreceptor", "Baseline\nISG priming"],
                         fontsize=8.0, linespacing=1.2)
    ax_b.set_yticks(range(len(order_b)))
    ax_b.set_yticklabels([S.cell_label(n) for n in order_b], fontsize=8.0)
    ax_b.tick_params(length=0)
    for sp in ax_b.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax_b, fraction=0.06, pad=0.04)
    cb.set_label("z score (154 cell types)", fontsize=8.0)
    cb.ax.tick_params(labelsize=8.0, width=0.8, length=2.2)
    cb.outline.set_linewidth(0.75)
    S.panel_label(ax_b, "b", x=-0.65, y=1.06)

    # ---- (c) Compartment medians and member spread (unchanged)
    comp_data = []
    with COMP.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mems = [m for m in r["present_members"].split(";") if m]
            vals = sorted(by[m]["delta_restriction"] for m in mems if m in by)
            if not vals:
                comp_data.append((r["compartment"], None, None, None, 0))
            else:
                mid = len(vals) // 2
                med = vals[mid] if len(vals) % 2 else 0.5 * (vals[mid - 1] + vals[mid])
                comp_data.append((r["compartment"], med, vals[0], vals[-1], len(vals)))
    comp_data.sort(key=lambda t: (t[1] is None, -(t[1] if t[1] is not None else 0)))
    ys = np.arange(len(comp_data))[::-1]
    ax_c.axvline(0.0, color=S.NEUTRAL_LIGHT, lw=0.8, zorder=1)
    for y0, (name, med, lo, hi, n_m) in zip(ys, comp_data):
        if med is None:
            ax_c.plot([0.0], [y0], marker="x", ms=4.8, color=S.NEUTRAL_MID, mew=1.0, zorder=3)
        else:
            ax_c.plot([lo, hi], [y0, y0], color=S.LILAC, lw=2.2, solid_capstyle="round", zorder=2)
            ax_c.plot([med], [y0], marker="o", ms=4.0,
                      mfc=S.CMAP_COOL_WARM(NORM(med)), mec=S.NEUTRAL_DARK, mew=0.35, zorder=4)
    ax_c.set_yticks(ys)

    def _comp_disp(nm: str) -> str:
        low = nm.lower()
        if low == "muller glia":
            s = "Müller glia"
        else:
            s = nm[0].upper() + nm[1:]
        if low in ("urothelium", "ventricular system"):
            s += "#"
        return s

    ax_c.set_yticklabels([_comp_disp(name) for name, *_ in comp_data], fontsize=7.8)
    ax_c.set_xlim(-1.6, 2.0)
    ax_c.set_xlabel("Compartment median Δ6")
    ax_c.tick_params(axis="y", length=0)
    S.style_ax(ax_c)
    S.panel_label(ax_c, "c", x=-0.52, y=1.03)

    # ---- (d) Independent-atlas ordering (162 matched pairs) — FIXED x_all_labels scale!
    with PAIRS.open(encoding="utf-8") as fh:
        pr = list(csv.DictReader(fh, delimiter="\t"))
    xs_d = np.array([float(r["x_all_labels"]) for r in pr])
    ys_d = np.array([float(r["y_all_labels"]) for r in pr])
    lr = sp_stats.linregress(xs_d, ys_d)
    slope, intercept = float(lr.slope), float(lr.intercept)
    r2_val = float(lr.rvalue ** 2)
    p_val = float(lr.pvalue)
    rho_val = float(sp_stats.spearmanr(xs_d, ys_d).statistic)
    lo_d = min(float(xs_d.min()), float(ys_d.min())) - 0.25
    hi_d = max(float(xs_d.max()), float(ys_d.max())) + 0.25
    ax_d.plot([lo_d, hi_d], [lo_d, hi_d], ls="--", color=S.NEUTRAL_MID, lw=0.85, zorder=1)
    fx = np.linspace(float(xs_d.min()) - 0.15, float(xs_d.max()) + 0.15, 50)
    ax_d.plot(fx, slope * fx + intercept, color=S.INK_PERI, lw=1.2, zorder=2)
    ax_d.scatter(xs_d, ys_d, c=xs_d, cmap=S.CMAP_COOL_WARM, vmin=VMIN, vmax=VMAX,
                 s=16, edgecolors=S.NEUTRAL_DARK, linewidths=0.25, zorder=3)
    ax_d.text(0.04, 0.96, "OLS fit",
              transform=ax_d.transAxes,
              ha="left", va="top", fontsize=8.0, color=S.INK_PERI,
              bbox=dict(facecolor="white", edgecolor="none", pad=1.8))
    ax_d.set_xlim(lo_d, hi_d)
    ax_d.set_ylim(lo_d, hi_d)
    ax_d.set_xlabel("Δ6 in the reference atlas (z units)")
    ax_d.set_ylabel("Δ6 in an independent atlas (z units)")
    S.style_ax(ax_d)
    S.panel_label(ax_d, "d", x=-0.20, y=1.03)

    out = S.save_figure(fig, "Figure_S10", OUT_DIR, embed_dir=None, save_eps=True)
    meta = {
        "n_pairs": len(pr),
        "x_col": "x_all_labels",
        "y_col": "y_all_labels",
        "x_range": [round(float(xs_d.min()), 4), round(float(xs_d.max()), 4)],
        "y_range": [round(float(ys_d.min()), 4), round(float(ys_d.max()), 4)],
        "slope": round(slope, 4),
        "intercept": round(intercept, 4),
        "r2": round(r2_val, 4),
        "p_ols": p_val,
        "spearman_rho": round(rho_val, 4),
        "outputs": out,
    }
    (_OUT_META.mkdir(parents=True, exist_ok=True) or (_OUT_META / "Figure_S10_meta.json")).write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("[S1_v2]", json.dumps(meta, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
