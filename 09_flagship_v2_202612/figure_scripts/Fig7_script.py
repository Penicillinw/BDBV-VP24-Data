#!/usr/bin/env python3
"""Fig. 7 v7 (CHG-0059) — fix (c) right panel data-point misalignment & remove ">12" text.
Changes vs fig7_v6.py (kept read-only):
  - (a) Unchanged (exact fig7_v4.py / CHG-0056 zero-collision Q2).
  - (b) Unchanged (pure white top-6 EIG dumbbell).
  - (c) Left: unchanged (pure white k = 2 donor power curves; all 42 points exact from TSV).
  - (c) Right: replaced overlaid white diamond markers (which straddled the top border of
        height-2 bars for k = 3 and k = 4 at beta = 1.00) with crisp side-by-side paired
        vertical bars grounded cleanly at y = 0:
          * filled bar = conservative sigma = 0.65
          * open (white-filled, coloured-border) bar = optimised sigma = 0.43
        For k = 2, beta = 0.35 conservative (>12), kept the dashed cap at 12 and upward
        arrow, and REMOVED the ">12" text label per author instruction.
Outputs exclusively to polish_fix_20261227/staging_chg0059/Figures/.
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

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import scirep_figstyle as S

S.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

W5 = _SUB / "wp5_boed"
W5_R01 = W5 / "boed_fix_r01_20261227"
STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"

FS_ANN, FS_LAB, FS_PANEL, LW_THIN = 7.9, 8.3, 10.0, 0.8
SHORT = {
    "pdcs": "pDCs", "erythrocyte progenitors": "ery. prog.",
    "vascular endothelial cells": "vasc. endoth.", "extravillous trophoblasts": "EVT",
    "retinal pigment epithelial cells": "RPE cells", "megakaryocyte-erythroid progenitors": "MEP",
    "esophageal apical cells": "oesoph. apical", "erythrocytes": "erythrocytes",
    "cone photoreceptor cells": "cone cells", "tuft cells": "tuft cells",
    "myonuclei": "myonuclei", "oocytes": "oocytes", "b-cells": "B cells",
}
short = lambda n: SHORT.get(n, n)


def main() -> int:
    lev = pd.read_csv(W5 / "wp5_1_cell_leverage_154.tsv", sep="\t")
    pareto = pd.read_csv(W5 / "wp5_1_pareto_panels_k2_to_k4.tsv", sep="\t")
    top = pd.read_csv(W5 / "wp5_1_top25_pareto_pairs.tsv", sep="\t")
    pwr = pd.read_csv(W5_R01 / "wp5_1_r01_donor_power_curves.tsv", sep="\t")
    summ = json.loads((W5 / "wp5_1_results.json").read_text(encoding="utf-8"))
    r01_summ = json.loads((W5_R01 / "wp5_1_r01_results.json").read_text(encoding="utf-8"))

    k4 = pareto[pareto["k_cells"] == 4].iloc[0]
    panel_cells = [c.strip() for c in str(k4["cells"]).split(";")]
    tp = top.head(6).reset_index(drop=True)
    regimes = [
        ("strong_1.0", "1.00", S.CORAL, S.INK_CORAL),
        ("moderate_0.5", "0.50", S.CYAN, S.INK_CYAN),
        ("weak_0.35", "0.35", S.PERI, S.INK_PERI),
    ]

    W, H = 180.0, 132.0
    LAY = {
        "a":  (15.0, 70.0, 57.0, 52.0),
        "cb": (75.5, 70.0, 2.4, 52.0),
        "b":  (118.0, 70.0, 58.0, 52.0),
        "c":  (15.0, 10.0, 99.0, 42.0),
        "m":  (128.0, 10.0, 48.0, 42.0),
    }
    rect = lambda k: [LAY[k][0] / W, LAY[k][1] / H, LAY[k][2] / W, LAY[k][3] / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    ax_a = fig.add_axes(rect("a"))
    ax_cb = fig.add_axes(rect("cb"))
    ax_b = fig.add_axes(rect("b"))
    ax_c = fig.add_axes(rect("c"))
    ax_m = fig.add_axes(rect("m"))
    for a_ in (ax_a, ax_b, ax_c, ax_m):
        S.style_ax(a_)
    panel_at = lambda ax, l, k, tx, ty: S.panel_label(
        ax, l, x=(tx - LAY[k][0]) / LAY[k][2], y=(ty - LAY[k][1]) / LAY[k][3], fontsize=FS_PANEL
    )

    # ── (a) Exact fig7_v4.py / CHG-0056 panel (a) ──────────────────────────
    ax_a.axhline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax_a.axvline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    sc = ax_a.scatter(lev["mu_th"], lev["kpna"], c=lev["sd_th"], cmap=S.CMAP_COOL_SEQ,
                      s=16, lw=0.0, zorder=3, vmin=0.0, vmax=float(lev["sd_th"].max()))
    sub = lev[lev["cell_type"].isin(panel_cells)]
    ax_a.scatter(sub["mu_th"], sub["kpna"], s=82, facecolors="none", edgecolors=S.INK_CORAL,
                 lw=1.45, zorder=6)

    lab_pos = {
        "pdcs": (1.80, 1.35, "right"),
        "erythrocyte progenitors": (-2.55, -0.78, "center"),
        "tuft cells": (0.28, -3.72, "left"),
        "myonuclei": (-1.64, 3.30, "center"),
    }
    text_artists = {}
    for ct, (tx, ty, ha) in lab_pos.items():
        row = lev[lev["cell_type"] == ct].iloc[0]
        ann = ax_a.annotate(short(ct), xy=(row["mu_th"], row["kpna"]), xytext=(tx, ty),
                            fontsize=FS_ANN, color=S.INK_CORAL, ha=ha, va="center",
                            bbox=dict(facecolor="white", edgecolor="none", pad=0.35),
                            arrowprops=dict(arrowstyle="-", lw=0.6, color=S.INK_CORAL, shrinkA=2.0, shrinkB=5.0))
        text_artists[short(ct)] = ann
    for txt, tx, ty, ha in (
        (r"low $\hat{\theta}$, high KPNA", -3.55, 4.24, "left"),
        (r"high $\hat{\theta}$, high KPNA", 3.05, 4.24, "right"),
        (r"low $\hat{\theta}$, low KPNA", -3.55, -5.70, "left"),
        (r"high $\hat{\theta}$, low KPNA", 3.05, -5.70, "right"),
    ):
        text_artists[txt] = ax_a.text(tx, ty, txt, fontsize=FS_ANN, ha=ha, va="center", color=S.NEUTRAL_MID)
    ax_a.set_xlim(-3.7, 3.2)
    ax_a.set_ylim(-6.2, 4.82)
    ax_a.set_xlabel(r"Latent interferon-tone $\hat{\theta}$", fontsize=FS_LAB)
    ax_a.set_ylabel("KPNA-NPI1 axis (\u03ba-weighted z)", fontsize=FS_LAB)
    ax_a.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax_a.set_yticks([-4, -2, 0, 2, 4])
    cb = fig.colorbar(sc, cax=ax_cb)
    cb.set_label(r"Posterior SD of $\hat{\theta}$", fontsize=FS_ANN)
    cb.ax.tick_params(labelsize=FS_ANN, width=0.6, length=2.0)
    cb.outline.set_linewidth(0.6)
    panel_at(ax_a, "a", "a", 4.5, 123.5)

    # Quantitative bbox collision audit for panel (a)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px_to_mm = 25.4 / fig.dpi
    boxes = {k: tuple(v * px_to_mm for v in (art.get_window_extent(renderer=r).x0,
                                             art.get_window_extent(renderer=r).y0,
                                             art.get_window_extent(renderer=r).x1,
                                             art.get_window_extent(renderer=r).y1))
             for k, art in text_artists.items()}
    overlaps = []
    keys = list(boxes.keys())
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            a, b = boxes[keys[i]], boxes[keys[j]]
            ix, iy = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
            if ix > 0 and iy > 0:
                overlaps.append((keys[i], keys[j], round(ix, 2), round(iy, 2)))
    print(f"[fig7_v7] panel (a) overlaps={overlaps}")

    # ── (b) Pure-white top-6 EIG dumbbell ──────────────────────────────────
    ys = np.arange(len(tp))[::-1]
    for y, (_, r_tp) in zip(ys, tp.iterrows()):
        ax_b.plot([r_tp["eig_bits_conservative"], r_tp["eig_bits_mean"]], [y, y],
                  color=S.INK_SKY, lw=1.35, zorder=2)
    ax_b.scatter(tp["eig_bits_conservative"], ys, s=30, color=S.PEACH, edgecolor=S.INK_PEACH, lw=0.6, zorder=4)
    ax_b.scatter(tp["eig_bits_mean"], ys, s=34, color=S.PERI, edgecolor=S.INK_PERI, lw=0.6, zorder=5)
    max_eig = float(summ["max_eig_bits"])
    ax_b.plot([max_eig, max_eig], [-0.45, 5.50], color=S.NEUTRAL_DARK, lw=0.9, ls=":", zorder=1)
    ax_b.text(max_eig, 5.62, r"$\mathrm{log}_2\,3$ = " + f"{max_eig:.3f}",
              ha="right", va="bottom", fontsize=7.2, color=S.NEUTRAL_DARK)
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([f"{short(r_tp['cell_1'])} /\n{short(r_tp['cell_2'])}" for _, r_tp in tp.iterrows()],
                         fontsize=FS_ANN - 0.5)
    ax_b.set_xlim(1.535, 1.594)
    ax_b.set_ylim(-1.60, 6.45)
    ax_b.set_xticks([1.54, 1.55, 1.56, 1.57, 1.58, 1.59])
    ax_b.set_xticklabels(["1.54", "1.55", "1.56", "1.57", "1.58", "1.59"], fontsize=FS_ANN - 0.35)
    ax_b.set_xlabel("Expected information gain (bits)", fontsize=FS_LAB)
    ax_b.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, ms=4.5,
               label=f"optimised \u03c3 = {summ['sigma_paired_opt_n3']:.2f} (n = 3)"),
        Line2D([], [], marker="o", ls="none", color=S.PEACH, markeredgecolor=S.INK_PEACH, ms=4.5,
               label=f"conservative \u03c3 = {summ['sigma_paired_con_n3']:.2f} (n = 3)"),
    ], loc="lower center", bbox_to_anchor=(0.48, 0.005), ncol=1, frameon=False, fontsize=6.4,
        handletextpad=0.35, borderpad=0.1, labelspacing=0.22)
    panel_at(ax_b, "b", "b", 104.0, 123.5)

    # ── (c) Left: Pure-white k = 2 donor power curves ──────────────────────
    ax_c.plot([1.3, 12.7], [0.80, 0.80], color=S.NEUTRAL_DARK, lw=0.85, ls=":", zorder=1)
    ax_c.text(12.55, 0.782, "80%", fontsize=6.1, ha="right", va="top", color=S.NEUTRAL_DARK)
    for reg, blab, col, ink in regimes:
        s_opt = pwr[(pwr["beta_regime"] == reg) & (pwr["panel"] == "k2_pair")].sort_values("n_donors")
        ax_c.plot(s_opt["n_donors"], s_opt["p_bf10_opt"], color=ink, lw=1.55, ls="-",
                  marker="o", ms=3.5, zorder=4)
        ax_c.plot(s_opt["n_donors"], s_opt["p_bf10_con"], color=ink, lw=1.20, ls="--",
                  marker="o", ms=3.1, markerfacecolor="white", markeredgewidth=0.9, zorder=3)
    ax_c.set_xlabel("Biological donors (n), k = 2 pair panel", fontsize=FS_LAB)
    ax_c.set_ylabel("P(BF \u2265 10 vs runner-up)", fontsize=FS_LAB)
    ax_c.set_xlim(1.3, 12.7)
    ax_c.set_ylim(0.0, 1.05)
    ax_c.set_xticks(sorted(int(v) for v in pwr["n_donors"].unique()))
    ax_c.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    leg_handles = [
        Line2D([], [], color=S.INK_CORAL, lw=1.5, label="\u03b2 = 1.00 SD"),
        Line2D([], [], color=S.INK_CYAN, lw=1.5, label="\u03b2 = 0.50 SD"),
        Line2D([], [], color=S.INK_PERI, lw=1.5, label="\u03b2 = 0.35 SD"),
        Line2D([], [], color=S.NEUTRAL_DARK, lw=1.4, ls="-", marker="o", ms=3.2,
               label=f"opt. ($\\sigma_{{\\mathrm{{paired}}}}$ = {r01_summ['sigma_paired_opt']:.2f})"),
        Line2D([], [], color=S.NEUTRAL_DARK, lw=1.15, ls="--", marker="o", ms=3.0,
               markerfacecolor="white", label=f"con. ($\\sigma_{{\\mathrm{{paired}}}}$ = {r01_summ['sigma_paired_con']:.2f})"),
    ]
    ax_c.legend(handles=leg_handles, loc="lower right", bbox_to_anchor=(0.99, 0.02),
                ncol=2, frameon=True, facecolor="white", framealpha=1.0, edgecolor="none",
                fontsize=6.45, columnspacing=0.85, handlelength=1.55, handletextpad=0.32,
                labelspacing=0.25, borderpad=0.2)
    panel_at(ax_c, "c", "c", 4.5, 54.0)

    # ── (c) Right: Side-by-side paired vertical BAR CHART (zero overlap, no ">12" text!) ──
    panels_meta = [
        ("k2_pair", "k = 2", S.CORAL, S.INK_CORAL, -0.27),
        ("k3_triad", "k = 3", S.CYAN, S.INK_CYAN, 0.0),
        ("k4_quartet", "k = 4", S.PERI, S.INK_PERI, +0.27),
    ]
    betas_meta = [
        ("strong_1.0", "1.00"),
        ("moderate_0.5", "0.50"),
        ("weak_0.35", "0.35"),
    ]
    sub_w = 0.106
    pair_half = 0.056  # adjacent con / opt bars separated cleanly by 0.006 data units
    for b_idx, (reg, blab) in enumerate(betas_meta):
        for pk, _, fc, ec, off in panels_meta:
            sub_p = pwr[(pwr["panel"] == pk) & (pwr["beta_regime"] == reg)].sort_values("n_donors")
            o = sub_p[sub_p["p_bf10_opt"] >= 0.80]["n_donors"]
            c = sub_p[sub_p["p_bf10_con"] >= 0.80]["n_donors"]
            assert len(o) > 0, f"Unexpected >12 for opt {pk} {reg}"
            om = int(o.iloc[0])
            cm = int(c.iloc[0]) if len(c) else None
            x_con = b_idx + off - pair_half
            x_opt = b_idx + off + pair_half

            # Conservative sigma bar (filled)
            if cm is not None:
                ax_m.bar([x_con], [cm], width=sub_w, color=fc, edgecolor=ec, lw=0.65, zorder=3)
            else:
                # Exceeds tested maximum (n = 12): dashed cap + upward arrow, NO ">12" text label
                ax_m.bar([x_con], [12.0], width=sub_w, color=fc, edgecolor=ec, lw=0.65, ls="--", zorder=3)
                ax_m.annotate("", xy=(x_con, 13.7), xytext=(x_con, 12.15),
                              arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22",
                                              color=ec, lw=0.8), zorder=5)
            # Optimised sigma bar (open white-filled with matching coloured edge, grounded at y = 0)
            ax_m.bar([x_opt], [om], width=sub_w, color="white", edgecolor=ec, lw=0.75, zorder=3)
            print(f"[fig7_v7] bar beta={blab} {pk}: con={cm if cm is not None else '>12'} opt={om}")

    ax_m.set_xticks([0, 1, 2])
    ax_m.set_xticklabels([bl for _, bl in betas_meta], fontsize=FS_ANN - 0.3)
    ax_m.set_xlim(-0.56, 2.56)
    ax_m.set_ylim(0, 15.4)
    ax_m.set_yticks([0, 4, 8, 12])
    ax_m.set_xlabel("Effect size \u03b2 (SD)", fontsize=FS_LAB)
    ax_m.set_ylabel("Min. donors (BF \u2265 10, 80%)", fontsize=FS_LAB - 0.6)
    ax_m.tick_params(axis="x", length=0, pad=3.0)
    ax_m.tick_params(axis="y", labelsize=FS_ANN - 0.5)
    ax_m.legend(handles=[
        Patch(facecolor=S.CORAL, edgecolor=S.INK_CORAL, lw=0.55, label="k = 2"),
        Patch(facecolor=S.CYAN, edgecolor=S.INK_CYAN, lw=0.55, label="k = 3"),
        Patch(facecolor=S.PERI, edgecolor=S.INK_PERI, lw=0.55, label="k = 4"),
        Patch(facecolor=S.NEUTRAL_LIGHT, edgecolor=S.NEUTRAL_DARK, lw=0.6,
              label=f"filled: con. ($\\sigma_{{\\mathrm{{paired}}}}$ = {r01_summ['sigma_paired_con']:.2f})"),
        Patch(facecolor="white", edgecolor=S.NEUTRAL_DARK, lw=0.7,
              label=f"open: opt. ($\\sigma_{{\\mathrm{{paired}}}}$ = {r01_summ['sigma_paired_opt']:.2f})"),
    ], loc="upper left", bbox_to_anchor=(0.0, 1.03), ncol=2, frameon=False,
        fontsize=5.75, columnspacing=0.55, handletextpad=0.28, handlelength=0.92, labelspacing=0.20)

    paths = S.save_figure(fig, "Fig7", STAGE_DIR, embed_dir=EMBED_DIR)
    print("[fig7_v7] exported:", paths)
    assert not overlaps, f"Found overlaps in panel (a): {overlaps}"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
