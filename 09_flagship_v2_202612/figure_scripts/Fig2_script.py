#!/usr/bin/env python3
"""Fig. 2 v6 (CHG-0058) — reverts (c) exactly to original fig2_v2.py horizontal bars
(neutral dark 95% CI whiskers, NO asterisks, clean label "Sobol index for DeltaR")
matching the author's uploaded reference image, while keeping (d) exact original
fig2_v2.py histogram with pre-blended solid 95% band (zero EPS transparency warnings)
and proper context-managed file reads (zero ResourceWarnings).
Outputs exclusively to polish_fix_20261227/staging_chg0058/Figures/.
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
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator

import scirep_figstyle as fs

fs.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

WP1 = _SUB / "wp1_mechanistic_ode"
G1_TSV = WP1 / "wp1_2_phase_grid_G1.tsv"
PHASE_JSON = WP1 / "wp1_2_phase_summary.json"
CELLS_TSV = WP1 / "wp1_2_phase_cells_154.tsv"
SOBOL_TSV = WP1 / "wp1_2_sobol_indices.tsv"
LHS_OUT = WP1 / "wp1_2_lhs_10k_outputs.tsv"
LHS_JSON = WP1 / "wp1_2_lhs_sobol_summary.json"

STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"

RD = r"$\Delta R$"
RDR = r"$\Delta R/R$"

PARAM_DISPLAY = {
    "stat1_pool_scale": "STAT1 pool",
    "sigma_v_scale": "VP24 synthesis",
    "kpna_pool_scale": "KPNA pool",
    "k_phos_scale": "STAT1 phosphorylation",
    "kd_pstat1_scale": r"pSTAT1 $K_{\mathrm{d}}$",
    "rho_stab": "VP24 stabilisation",
    "kd_bdbv_scale": r"BDBV $K_{\mathrm{d}}$",
    "eta_usp18": "USP18 feedback",
    "eta_socs1": "SOCS1 feedback",
    "delta_v_free_scale": "VP24 decay",
}

PHASE_STYLE = {
    "M1": (fs.PERI, "o", 18.0),
    "M2": (fs.PEACH, "s", 34.0),
    "M3": (fs.CYAN, "^", 34.0),
}
PHASE_EDGE = {"M1": "white", "M2": fs.INK_PEACH, "M3": fs.INK_CYAN}


def tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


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
    for r in rows:
        i, j = int(r["row_i"]), int(r["col_j"])
        X[i, j] = float(r["x_value"])
        Y[i, j] = float(r["y_value"])
        Z[i, j] = float(r["max_DeltaR_rel"])
        S[i, j] = float(r["slope"])
    return {"x": X[:, 0], "y": Y[0, :], "Z": Z.T, "S": S.T}


def panel_a(ax, cax) -> dict:
    g = read_grid(G1_TSV)
    with open(PHASE_JSON, encoding="utf-8") as fh:
        ps = json.load(fh)
    x, y, Z, S = g["x"], g["y"], g["Z"], g["S"]
    norm = LogNorm(vmin=float(Z.min()), vmax=float(Z.max()))
    m = ax.pcolormesh(x, y, Z, norm=norm, cmap=fs.CMAP_PHASE,
                      shading="nearest", rasterized=True, zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.contour(x, y, S, levels=[0.0], colors=[fs.NEUTRAL_BLACK],
               linewidths=1.1, linestyles="-", zorder=3)
    m3_level = float(re.search(r"<\s*([0-9.]+)", ps["phase_rules"]["M3"]).group(1))
    ax.contour(x, y, Z, levels=[m3_level], colors=[fs.NEUTRAL_BLACK],
               linewidths=1.0, linestyles="dashed", zorder=3)
    ax.plot([1.0], [1.0], marker="o", ms=6.0, mfc="none", mec=fs.NEUTRAL_BLACK,
            mew=1.2, zorder=6)
    ax.annotate("nominal", xy=(1.0, 1.0), xytext=(7, 7), textcoords="offset points",
                fontsize=8.0, color=fs.NEUTRAL_BLACK, zorder=7,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=fs.NEUTRAL_BLACK,
                                shrinkA=0, shrinkB=2))
    ax.text(0.55, 1.00, "M1", ha="center", va="center", fontsize=8.8,
            fontweight="bold", color=fs.NEUTRAL_BLACK, zorder=7)
    ax.text(2.15, 7.60, "M2", ha="center", va="center", fontsize=8.8,
            fontweight="bold", color=fs.NEUTRAL_BLACK, zorder=7)
    ax.text(0.318, 0.112, "M3", ha="left", va="bottom", fontsize=8.3,
            fontweight="bold", color="white", zorder=7)

    ax.set_xlim(float(x.min()), float(x.max()))
    ax.set_ylim(float(y.min()), float(y.max()))
    ax.set_xticks([0.3, 0.5, 1.0, 2.0, 3.0])
    ax.set_xticklabels(["0.3", "0.5", "1", "2", "3"])
    ax.set_yticks([0.1, 0.3, 1.0, 3.0, 10.0])
    ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"BDBV VP24 $K_{\mathrm{d}}$ multiplier ($\kappa_{\mathrm{scale}}$)")
    ax.set_ylabel("KPNA pool multiplier")
    fs.style_ax(ax)

    cb = plt.colorbar(m, cax=cax)
    cb.set_ticks([0.005, 0.02, 0.1, 0.5])
    cb.set_ticklabels(["0.005", "0.02", "0.1", "0.5"])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8.0, width=0.85, length=2.5)
    cb.outline.set_linewidth(0.8)
    cb.set_label(f"max {RDR}", fontsize=8.0)
    return {"M3_level": m3_level}


def panel_b(ax) -> dict:
    cells = load_tsv(CELLS_TSV)
    dr = np.array([float(r["DeltaR"]) for r in cells])
    drr = np.array([float(r["DeltaR_rel"]) for r in cells])
    ph = np.array([r["phase_label"] for r in cells])
    q2 = np.array([r["quadrant"] == "Q2_highD_lowK" for r in cells])
    for key in ("M1", "M2", "M3"):
        sel = (ph == key) & (~q2 if key == "M1" else True)
        col, mk, sz = PHASE_STYLE[key]
        ax.scatter(dr[sel], drr[sel], s=sz, c=col, marker=mk,
                   edgecolors=PHASE_EDGE[key], linewidths=0.5, zorder=3,
                   label=f"{key} (n = {int((ph == key).sum())})")
    q2_m1 = (ph == "M1") & q2
    ax.scatter(dr[q2_m1], drr[q2_m1], s=23.0, facecolors="none", marker="D",
               edgecolors=fs.INK_CORAL, linewidths=0.75, zorder=4,
               label=f"High-Δ6 / low-KPNA ({int(q2_m1.sum())}; M1)")
    ax.set_xlim(-0.04 * float(dr.max()), float(dr.max()) * 1.18)
    ax.set_ylim(-0.03 * float(drr.max()), float(drr.max()) * 1.12)
    ax.set_xlabel(f"{RD} (nominal)")
    ax.set_ylabel(f"{RDR} (nominal)")
    fs.style_ax(ax)
    ax.legend(loc="lower right", bbox_to_anchor=(1.045, 0.005), frameon=False,
              fontsize=7.1, handletextpad=0.22, borderaxespad=0.10,
              labelspacing=0.26, scatterpoints=1)
    return {k: int((ph == k).sum()) for k in ("M1", "M2", "M3")}


def panel_c(ax) -> dict:
    """Exact original fig2_v2.py panel (c) per author's uploaded reference image."""
    rows = [r for r in load_tsv(SOBOL_TSV) if r["output"] == "DeltaR"]
    with open(LHS_JSON, encoding="utf-8") as fh:
        summ = json.load(fh)
    sol = summ["sobol"]
    rows.sort(key=lambda r: float(r["ST"]))
    y = np.arange(len(rows), dtype=float)
    s1 = np.array([float(r["S1"]) for r in rows])
    s1_lo = np.array([float(r["S1_lo"]) for r in rows])
    s1_hi = np.array([float(r["S1_hi"]) for r in rows])
    st = np.array([float(r["ST"]) for r in rows])
    st_lo = np.array([float(r["ST_lo"]) for r in rows])
    st_hi = np.array([float(r["ST_hi"]) for r in rows])
    h = 0.36
    err = dict(ecolor=fs.NEUTRAL_DARK, elinewidth=0.7, capsize=1.8, capthick=0.7)
    ax.barh(y + h / 2 + 0.02, s1, height=h, color=fs.PEACH,
            edgecolor=fs.INK_PEACH, linewidth=0.5, zorder=3,
            label=r"$S_1$ (first order)",
            xerr=np.vstack([s1 - s1_lo, s1_hi - s1]), error_kw=err)
    ax.barh(y - h / 2 - 0.02, st, height=h, color=fs.PERI,
            edgecolor=fs.INK_PERI, linewidth=0.5, zorder=3,
            label=r"$S_T$ (total order)",
            xerr=np.vstack([st - st_lo, st_hi - st]), error_kw=err)
    ax.axvline(0.0, color=fs.NEUTRAL_MID, lw=0.8, zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels([PARAM_DISPLAY[r["parameter"]] for r in rows])
    ax.set_ylim(-0.65, len(rows) - 0.35)
    ax.set_xlim(min(-0.06, float(min(s1_lo.min(), st_lo.min())) - 0.03),
                float(max(s1_hi.max(), st_hi.max())) + 0.10)
    ax.set_xlabel(f"Sobol index for {RD}")
    fs.style_ax(ax)
    ax.legend(loc="lower right", frameon=False, fontsize=8.0,
              handlelength=1.2, handletextpad=0.4, borderaxespad=0.2,
              labelspacing=0.35)
    return {"V": sol["outputs"]["DeltaR"]["V"], "n_eval": sol["total_evals"]}


def panel_d(ax) -> dict:
    """Exact original fig2_v2.py log-scale 60-bin histogram (pre-blended solid fills)."""
    rows = load_tsv(LHS_OUT)
    with open(LHS_JSON, encoding="utf-8") as fh:
        summ = json.load(fh)
    st = summ["lhs"]["output_distributions"]["DeltaR"]
    prob = summ["lhs"]["probabilities"]
    nom = summ["model"]["nominal_outputs"]
    vals = np.array([float(r["DeltaR"]) for r in rows])
    pos = vals[vals > 0.0]
    lo = np.floor(np.log10(float(pos.min())))
    hi = np.ceil(np.log10(float(pos.max())))
    nb = 60
    edges = np.logspace(lo, hi, nb + 1)
    decade = (hi - lo) / nb
    ax.hist(pos, bins=edges, weights=np.full(pos.size, 1.0 / (pos.size * decade)),
            color=fs.CYAN, edgecolor=fs.INK_CYAN, linewidth=0.35, zorder=2)
    ax.set_xscale("log")
    ax.set_ylim(0.0, float(ax.get_ylim()[1]) * 1.55)
    ax.axvspan(st["q2_5"], st["q97_5"], color=tint(fs.LILAC, 0.45), lw=0.0, zorder=1)
    for q in (st["q2_5"], st["q97_5"]):
        ax.axvline(q, color=fs.NEUTRAL_MID, ls=(0, (2.0, 2.0)), lw=0.9, zorder=4)
    ax.axvline(st["median"], color=fs.INK_PERI, ls="-", lw=1.4, zorder=5)
    ax.axvline(nom["DeltaR"], color=fs.INK_CORAL, ls=(0, (5.0, 2.0)), lw=1.4, zorder=5)
    ax.set_xlim(edges[0] * 0.55, edges[-1] * 2.2)
    ax.set_xlabel(f"{RD} (log scale)")
    ax.set_ylabel("Density per decade")
    fs.style_ax(ax)
    handles = [
        Patch(facecolor=fs.CYAN, edgecolor=fs.INK_CYAN, lw=0.4, label="samples"),
        Patch(facecolor=tint(fs.LILAC, 0.65), edgecolor="none", label="95% band"),
        Line2D([0], [0], color=fs.INK_PERI, lw=1.4, label="median"),
        Line2D([0], [0], color=fs.INK_CORAL, lw=1.4, ls=(0, (5.0, 2.0)), label="nominal"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.205),
              ncol=4, frameon=False, fontsize=8.0, handlelength=1.1,
              handletextpad=0.35, columnspacing=1.1, labelspacing=0.35, borderaxespad=0.0)
    return {"n": len(rows), "P_gt_0": prob["P_DeltaR_gt_0"]}


FIG_W = 180.0
LABEL_PAD, LABEL_H, AX_H, GAP, TICK_PAD, XLABEL_H = 2.0, 3.9, 45.0, 1.2, 4.2, 4.6
R2_BOT = 20.5
R2_LABEL = R2_BOT + AX_H + LABEL_PAD
R1_BOT = R2_LABEL + LABEL_H + GAP + TICK_PAD + XLABEL_H
R1_LABEL = R1_BOT + AX_H + LABEL_PAD
FIG_H = R1_LABEL + LABEL_H + 1.0
A_X, A_W = 20.0, 58.0
A_CBAR_X, A_CBAR_W = 80.5, 3.2
B_X, B_W = 112.0, 56.0
C_X, C_W = 42.0, 44.0
D_X, D_W = 106.0, 62.0


def build() -> None:
    fig = plt.figure(figsize=fs.figsize(FIG_W, FIG_H))
    ax_at = lambda x, y, w, h: fig.add_axes([x / FIG_W, y / FIG_H, w / FIG_W, h / FIG_H])
    ax_a = ax_at(A_X, R1_BOT, A_W, AX_H)
    ax_cax = ax_at(A_CBAR_X, R1_BOT, A_CBAR_W, AX_H)
    ax_b = ax_at(B_X, R1_BOT, B_W, AX_H)
    ax_c = ax_at(C_X, R2_BOT, C_W, AX_H)
    ax_d = ax_at(D_X, R2_BOT, D_W, AX_H)
    panel_a(ax_a, ax_cax)
    panel_b(ax_b)
    panel_c(ax_c)
    d_info = panel_d(ax_d)
    fs.panel_label(ax_a, "a", x=(6.0 - A_X) / A_W, y=(R1_LABEL - R1_BOT) / AX_H)
    fs.panel_label(ax_b, "b", x=(92.0 - B_X) / B_W, y=(R1_LABEL - R1_BOT) / AX_H)
    fs.panel_label(ax_c, "c", x=(6.0 - C_X) / C_W, y=(R2_LABEL - R2_BOT) / AX_H)
    fs.panel_label(ax_d, "d", x=(92.0 - D_X) / D_W, y=(R2_LABEL - R2_BOT) / AX_H)
    out = fs.save_figure(fig, "Fig2", STAGE_DIR, EMBED_DIR)
    print("[fig2_v6] exported:", out, "d_info:", d_info)


if __name__ == "__main__":
    build()
