#!/usr/bin/env python
"""Supplementary Fig. S7 (Scientific Reports v1) - WP1 heterodimer-rule
sensitivity and the G2 tone x feedback phase grid.

Panels
  (a) dR under the pseudo-count 0.05 receptor rule against the production
      square-root rule (154 cell types)
  (b) dR under the pseudo-count 1.0 receptor rule against the square-root rule
  (c) dR under the arithmetic-mean receptor rule against the square-root rule
  (d) G2 phase grid: IFN-tone multiplier x feedback multiplier

Every number drawn on the canvas is read from a frozen analysis product or
computed in this script from values read from one.  The canvas is exactly
180 mm wide.

Run:  E:\\Miniconda\\python.exe figS7_scirep.py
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
import re
import sys
from pathlib import Path

import numpy as np

ROOT = _SUB
ROUND = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullLocator  # noqa: E402

import scirep_figstyle as fs  # noqa: E402

fs.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

WP1 = _SUB / "wp1_mechanistic_ode"
HETERO_TSV = WP1 / "wp1_2_heterodimer_cells.tsv"
HETERO_JSON = WP1 / "wp1_2_heterodimer_summary.json"
G2_TSV = WP1 / "wp1_2_phase_grid_G2.tsv"
PHASE_JSON = WP1 / "wp1_2_phase_summary.json"

SUP_DIR = _OUT_SI

RD = r"$\Delta R$"
RDR = r"$\Delta R/R$"

VARIANT_DISPLAY = {
    "sqrt": "square-root rule",
    "pseudocount_0.05": "pseudocount 0.05",
    "pseudocount_1.0": "pseudocount 1.0",
    "arithmetic": "arithmetic mean",
}
PANEL_VARIANTS = ["pseudocount_0.05", "pseudocount_1.0", "arithmetic"]


def load_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_grid(path: Path) -> dict:
    rows = load_tsv(path)
    nr = max(int(r["row_i"]) for r in rows) + 1
    nc = max(int(r["col_j"]) for r in rows) + 1
    X = np.full((nr, nc), np.nan)
    Y = np.full((nr, nc), np.nan)
    Z = np.full((nr, nc), np.nan)
    S = np.full((nr, nc), np.nan)
    PH = np.empty((nr, nc), dtype=object)
    for r in rows:
        i, j = int(r["row_i"]), int(r["col_j"])
        X[i, j] = float(r["x_value"])
        Y[i, j] = float(r["y_value"])
        Z[i, j] = float(r["max_DeltaR_rel"])
        S[i, j] = float(r["slope"])
        PH[i, j] = r["phase_label"]
    if np.isnan(Z).any():
        raise RuntimeError(f"grid {path.name} has gaps")
    return {"x": X[:, 0], "y": Y[0, :], "Z": Z.T, "S": S.T, "PH": PH.T}


# ==========================================================================
# (a)-(c)  heterodimer-rule sensitivity
# ==========================================================================
def panel_variant(ax, variant: str, panel: str, data: dict, hs: dict,
                  lim: tuple) -> None:
    cell_types = data["cell_types"]
    xs = np.array([data["dr"][("sqrt", c)] for c in cell_types])
    ys = np.array([data["dr"][(variant, c)] for c in cell_types])
    bz = np.array([c in data["both_zero"] for c in cell_types])
    ax.plot(list(lim), list(lim), ls=(0, (4.0, 2.0)), lw=0.8,
            color=fs.NEUTRAL_MID, zorder=1)
    ax.scatter(xs[~bz], ys[~bz], s=11.0, c=fs.PERI, edgecolors="white",
               linewidths=0.3, zorder=3)
    ax.scatter(xs[bz], ys[bz], s=26.0, c=fs.CORAL, edgecolors=fs.INK_CORAL2,
               linewidths=0.45, zorder=4)
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel(f"{RD} with the square-root rule")
    ax.set_ylabel(f"{RD} with the {VARIANT_DISPLAY[variant]} rule")
    sp = hs["per_variant"][variant]
    fs.style_ax(ax)
    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=3.6, mfc=fs.PERI,
               mec="white", label=f"other cell types (n = {int((~bz).sum())})"),
        Line2D([0], [0], marker="o", ls="none", ms=4.4, mfc=fs.CORAL,
               mec=fs.INK_CORAL2, label=f"both receptors zero (n = {int(bz.sum())})"),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=8.0,
              handletextpad=0.3, borderaxespad=0.3, labelspacing=0.35)


# ==========================================================================
# (d)  G2 tone x feedback phase grid
# ==========================================================================
def panel_g2(ax, cax) -> dict:
    g = read_grid(G2_TSV)
    ps = json.load(open(PHASE_JSON, encoding="utf-8"))
    counts = ps["grids"]["G2"]["phase_counts"]
    x, y, Z, S = g["x"], g["y"], g["Z"], g["S"]
    m3_level = float(re.search(r"<\s*([0-9.]+)", ps["phase_rules"]["M3"]).group(1))

    norm = LogNorm(vmin=float(Z.min()), vmax=float(Z.max()))
    m = ax.pcolormesh(x, y, Z, norm=norm, cmap=fs.CMAP_PHASE,
                      shading="nearest", rasterized=True, zorder=1)
    ax.set_xscale("log")
    if float(S.min()) < 0.0 < float(S.max()):
        ax.contour(x, y, S, levels=[0.0], colors=[fs.NEUTRAL_BLACK],
                   linewidths=1.1, zorder=3)
    if float(Z.min()) < m3_level < float(Z.max()):
        ax.contour(x, y, Z, levels=[m3_level], colors=[fs.NEUTRAL_BLACK],
                   linewidths=1.0, linestyles="dashed", zorder=3)
    ax.plot([1.0], [1.0], marker="o", ms=6.0, mfc="none", mec=fs.NEUTRAL_BLACK,
            mew=1.2, zorder=6)
    ax.annotate("nominal", xy=(1.0, 1.0), xytext=(8, -10),
                textcoords="offset points", fontsize=8.0,
                color=fs.NEUTRAL_BLACK, zorder=7,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=fs.NEUTRAL_BLACK,
                                shrinkA=0, shrinkB=2))
    ax.set_xlim(float(x.min()), float(x.max()))
    ax.set_ylim(float(y.min()), float(y.max()))
    ax.set_xticks([0.1, 0.3, 1.0, 3.0, 10.0])
    ax.set_xticklabels(["0.1", "0.3", "1", "3", "10"])
    ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax.set_yticklabels(["0", "0.5", "1", "1.5", "2"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("IFN-tone multiplier")
    ax.set_ylabel("Feedback multiplier")
    fs.style_ax(ax)

    cb = plt.colorbar(m, cax=cax)
    ticks = [0.18, 0.22, 0.26, 0.30, 0.34]
    ticks = [t for t in ticks if float(Z.min()) <= t <= float(Z.max())]
    cb.set_ticks(ticks)
    cb.set_ticklabels([f"{t:.2f}" for t in ticks])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8.0, width=0.85, length=2.5)
    cb.outline.set_linewidth(0.8)
    cb.set_label(f"max {RDR}", fontsize=8.0)
    return {"counts": counts, "n": int(Z.size), "m3_level": m3_level}


# ==========================================================================
# Layout and render
# ==========================================================================
FIG_W = 180.0
LABEL_PAD = 2.0
LABEL_H = 3.9
AX_H = 46.0
GAP = 1.2
TICK_PAD = 4.2
XLABEL_H = 4.6
YLABEL_PAD = 1.2

R2_BOT = 14.5
R2_TOP = R2_BOT + AX_H
R2_LABEL = R2_TOP + LABEL_PAD
R1_BOT = R2_LABEL + LABEL_H + GAP + TICK_PAD + XLABEL_H
R1_TOP = R1_BOT + AX_H
R1_LABEL = R1_TOP + LABEL_PAD
FIG_H = R1_LABEL + LABEL_H + 1.0

COL_L_X, COL_L_W = 24.0, 58.0
COL_R_X, COL_R_W = 100.0, 58.0
R_CBAR_X, R_CBAR_W = 160.5, 3.2


def build() -> None:
    rows = load_tsv(HETERO_TSV)
    hs = json.load(open(HETERO_JSON, encoding="utf-8"))
    variants = hs["meta"]["variants"]
    data = {
        "dr": {(r["variant"], r["cell_type"]): float(r["DeltaR"]) for r in rows},
        "cell_types": sorted({r["cell_type"] for r in rows}),
        "both_zero": set(hs["zero_counts"]["both_zero_cells"]),
    }
    vmax = max(data["dr"].values())
    lim = (-0.03 * vmax, vmax * 1.02)

    fig = plt.figure(figsize=fs.figsize(FIG_W, FIG_H))

    def ax_at(x, y, w, h):
        return fig.add_axes([x / FIG_W, y / FIG_H, w / FIG_W, h / FIG_H])

    ax_a = ax_at(COL_L_X, R1_BOT, COL_L_W, AX_H)
    ax_b = ax_at(COL_R_X, R1_BOT, COL_R_W, AX_H)
    ax_c = ax_at(COL_L_X, R2_BOT, COL_L_W, AX_H)
    ax_d = ax_at(COL_R_X, R2_BOT, COL_R_W, AX_H)
    ax_dc = ax_at(R_CBAR_X, R2_BOT, R_CBAR_W, AX_H)

    panel_variant(ax_a, "pseudocount_0.05", "a", data, hs, lim)
    panel_variant(ax_b, "pseudocount_1.0", "b", data, hs, lim)
    panel_variant(ax_c, "arithmetic", "c", data, hs, lim)
    info = panel_g2(ax_d, ax_dc)

    for ax, letter, x_mm, y_mm in (
            (ax_a, "a", 6.0, R1_LABEL),
            (ax_b, "b", 84.0, R1_LABEL),
            (ax_c, "c", 6.0, R2_LABEL),
            (ax_d, "d", 84.0, R2_LABEL)):
        rect = ax.get_position()
        fs.panel_label(ax, letter,
                       x=(x_mm / FIG_W - rect.x0) / rect.width,
                       y=(y_mm / FIG_H - rect.y0) / rect.height)

    out = fs.save_figure(fig, "Figure_S3", SUP_DIR, None, save_eps=True)
    print("[s7] canvas %.1f x %.1f mm" % (FIG_W, FIG_H))
    for k, v in out.items():
        print(f"[s7] {k:10s} {v} ({Path(v).stat().st_size} B)")
    print("[s7] variants", variants)
    print("[s7] G2", info)


if __name__ == "__main__":
    build()
