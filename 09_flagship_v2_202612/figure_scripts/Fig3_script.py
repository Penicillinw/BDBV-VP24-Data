#!/usr/bin/env python3
"""Fig. 3 v6 (CHG-0058) — removes count numbers above bars in (d) right bar chart.
Identical to fig3_v5.py otherwise (pure white axes, dead-centre +-1.96 SD bars on
uncovered red dots in (c), bar chart in (d) right).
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

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.textpath import TextPath

COORD = _SUB
if str(COORD) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import scirep_figstyle as S

ROOT = S.ROOT
DATA = _SUB / "wp2_hierarchical_benchmark"
HERE = _OUT_META
FIGDIR = _OUT_MAIN
EMBED = FIGDIR / "embed"

BRITISH_OVERRIDES = {
    "esophageal apical cells": "Oesophageal apical cells",
    "esophageal suprabasal cells": "Oesophageal suprabasal cells",
}


def uk_cell_label(name: str) -> str:
    return BRITISH_OVERRIDES.get(name.strip().lower(), S.cell_label(name))


def _tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


def main() -> int:
    S.apply_style()
    mpl.rcParams["savefig.bbox"] = None
    mpl.rcParams["savefig.pad_inches"] = 0.0

    th2 = pd.read_csv(DATA / "wp2_2_theta_posterior_154.tsv", sep="\t").sort_values("rank_theta").reset_index(drop=True)
    loao = pd.read_csv(DATA / "wp2_2_expanded_loao_pairs.tsv", sep="\t")
    zs = pd.read_csv(DATA / "wp2_2_zero_shot_pairs_armB.tsv", sep="\t")
    sum2 = json.loads((DATA / "wp2_2_summary.json").read_text(encoding="utf-8"))

    n_zs_pairs = int(sum2["zero_shot_external_holdout"]["arm_B_all_informative"]["n_pairs"])
    lr = stats.linregress(loao["theta_pred"], loao["s_obs"])

    W_MM, H_MM = 180.0, 154.0
    fig = plt.figure(figsize=S.figsize(W_MM, H_MM))
    rect = lambda x0, y0, w, h: [x0 / W_MM, y0 / H_MM, w / W_MM, h / H_MM]

    ax_al = fig.add_axes(rect(40.5, 106.5, 32.5, 40.5))
    ax_am = fig.add_axes(rect(76.5, 106.5, 27.0, 40.5))
    ax_ar = fig.add_axes(rect(107.0, 106.5, 32.5, 40.5))
    ax_b = fig.add_axes(rect(13.0, 56.5, 73.0, 33.5))
    ax_c = fig.add_axes(rect(105.5, 56.5, 73.0, 33.5))
    ax_dl = fig.add_axes(rect(13.0, 11.5, 47.0, 26.5))
    ax_dr = fig.add_axes(rect(65.5, 11.5, 47.0, 26.5))
    ax_dm = fig.add_axes(rect(128.5, 11.5, 49.0, 26.5))

    # ── (a) Pure-white mirrored forest plot ────────────────────────────────
    rk = th2["rank_theta"].to_numpy(int)
    y = th2["theta_mean"].to_numpy(float)
    lo = th2["ci95_lo"].to_numpy(float)
    hi = th2["ci95_hi"].to_numpy(float)
    names = [uk_cell_label(str(c)) for c in th2["cell_type"]]

    fp_reg = FontProperties(family=["Arial", "DejaVu Sans"], weight="normal")
    fp_bold = FontProperties(family=["Arial", "DejaVu Sans"], weight="bold")
    LABEL_PT = 6.00
    mt = max(TextPath((0, 0), names[k], size=LABEL_PT, prop=fp_bold if k < 5 else fp_reg).get_extents().width
             for k in range(20)) * 25.4 / 72.0
    mb = max(TextPath((0, 0), names[134 + k], size=LABEL_PT, prop=fp_bold if k >= 15 else fp_reg).get_extents().width
             for k in range(20)) * 25.4 / 72.0
    if max(mt, mb) > 38.6:
        LABEL_PT = 5.75

    RIBBON_CORAL = _tint(S.CORAL, 0.30)
    RIBBON_LILAC = _tint(S.LILAC, 0.44)
    RIBBON_PERI = _tint(S.PERI, 0.34)
    BOLD_CORAL, BOLD_PERI = "#9E3B34", "#2F3D73"
    yy = np.arange(20, 0, -1, dtype=float)
    XLIM_L, XLIM_R = (-0.35, 3.80), (-3.80, 0.35)

    ax_al.axvline(0.0, color=S.NEUTRAL_MID, lw=0.65, ls="--", zorder=1)
    for k in range(20):
        ax_al.plot([lo[k], hi[k]], [yy[k], yy[k]], color=BOLD_CORAL if k < 5 else S.INK_CORAL,
                   lw=0.88 if k < 5 else 0.70, solid_capstyle="butt", zorder=2)
    ax_al.scatter(y[:5], yy[:5], s=13.0, facecolor=S.CORAL, edgecolor=BOLD_CORAL, linewidth=0.58, zorder=3)
    ax_al.scatter(y[5:20], yy[5:20], s=10.5, facecolor=S.CORAL, edgecolor=S.INK_CORAL, linewidth=0.45, zorder=3)
    ax_al.set_yticks(yy)
    ax_al.set_yticklabels([names[k] for k in range(20)])
    ax_al.set_ylim(0.35, 20.65)
    ax_al.set_xlim(*XLIM_L)
    ax_al.set_xticks([0, 1, 2, 3])
    ax_al.set_xlabel("$\\hat{\\theta}$ (95% CI)", fontsize=7.2, labelpad=2.0)
    ax_al.set_title("Top-20 (ranks 1–20)", fontsize=7.2, color=BOLD_CORAL, fontweight="bold", pad=2.8)
    S.style_ax(ax_al)
    ax_al.spines["left"].set_linewidth(0.8)
    ax_al.spines["bottom"].set_linewidth(0.8)
    ax_al.tick_params(axis="x", labelsize=6.8, width=0.75, length=2.3)
    ax_al.tick_params(axis="y", length=0, pad=2.6, labelsize=LABEL_PT, colors=S.INK_CORAL)
    for k, lbl in enumerate(ax_al.get_yticklabels()):
        if k < 5:
            lbl.set_fontweight("bold")
            lbl.set_color(BOLD_CORAL)

    ax_am.fill_between(rk[:21], lo[:21], hi[:21], color=RIBBON_CORAL, lw=0, zorder=1)
    ax_am.fill_between(rk[20:135], lo[20:135], hi[20:135], color=RIBBON_LILAC, lw=0, zorder=1)
    ax_am.fill_between(rk[134:], lo[134:], hi[134:], color=RIBBON_PERI, lw=0, zorder=1)
    ax_am.axhline(0.0, color=S.NEUTRAL_MID, lw=0.6, ls="--", zorder=2)
    ax_am.axvline(20.5, color=S.CORAL, lw=0.55, ls=":", zorder=2)
    ax_am.axvline(134.5, color=S.PERI, lw=0.55, ls=":", zorder=2)
    ax_am.plot(rk[20:135], y[20:135], color=S.INK_LILAC, lw=0.90, zorder=3)
    ax_am.plot(rk[:21], y[:21], color=BOLD_CORAL, lw=1.25, zorder=4)
    ax_am.plot(rk[134:], y[134:], color=BOLD_PERI, lw=1.25, zorder=4)
    ax_am.set_xlim(1, 154)
    ax_am.set_ylim(-3.85, 3.85)
    ax_am.set_xticks([1, 77, 154])
    ax_am.set_yticks([-2, 0, 2])
    ax_am.set_xlabel("Rank (1–154)", fontsize=7.0, labelpad=2.0)
    ax_am.set_title("All 154 cells", fontsize=7.0, color=S.INK_LILAC, fontweight="bold", pad=2.8)
    S.style_ax(ax_am)
    ax_am.spines["left"].set_linewidth(0.8)
    ax_am.spines["bottom"].set_linewidth(0.8)
    ax_am.tick_params(axis="both", labelsize=6.3, width=0.75, length=2.0, pad=1.8)

    b_idx = list(range(134, 154))
    ax_ar.axvline(0.0, color=S.NEUTRAL_MID, lw=0.65, ls="--", zorder=1)
    for k, idx in enumerate(b_idx):
        is_ext = k >= 15
        ax_ar.plot([lo[idx], hi[idx]], [yy[k], yy[k]], color=BOLD_PERI if is_ext else S.INK_PERI,
                   lw=0.88 if is_ext else 0.70, solid_capstyle="butt", zorder=2)
    ax_ar.scatter(y[134:149], yy[:15], s=10.5, facecolor=S.PERI, edgecolor=S.INK_PERI, linewidth=0.45, zorder=3)
    ax_ar.scatter(y[149:154], yy[15:], s=13.0, facecolor=S.PERI, edgecolor=BOLD_PERI, linewidth=0.58, zorder=3)
    ax_ar.set_yticks(yy)
    ax_ar.set_yticklabels([names[idx] for idx in b_idx])
    ax_ar.yaxis.tick_right()
    ax_ar.set_ylim(0.35, 20.65)
    ax_ar.set_xlim(*XLIM_R)
    ax_ar.set_xticks([-3, -2, -1, 0])
    ax_ar.set_xlabel("$\\hat{\\theta}$ (95% CI)", fontsize=7.2, labelpad=2.0)
    ax_ar.set_title("Bottom-20 (ranks 135–154)", fontsize=7.2, color=BOLD_PERI, fontweight="bold", pad=2.8)
    ax_ar.spines["top"].set_visible(False)
    ax_ar.spines["left"].set_visible(False)
    ax_ar.spines["right"].set_visible(True)
    ax_ar.spines["right"].set_linewidth(0.8)
    ax_ar.spines["right"].set_color(S.NEUTRAL_BLACK)
    ax_ar.spines["bottom"].set_linewidth(0.8)
    ax_ar.spines["bottom"].set_color(S.NEUTRAL_BLACK)
    ax_ar.tick_params(axis="x", labelsize=6.8, width=0.75, length=2.3, colors=S.NEUTRAL_BLACK)
    ax_ar.tick_params(axis="y", length=0, pad=2.6, labelsize=LABEL_PT, colors=S.INK_PERI)
    for k, lbl in enumerate(ax_ar.get_yticklabels()):
        if k >= 15:
            lbl.set_fontweight("bold")
            lbl.set_color(BOLD_PERI)

    fig.text(2.5 / W_MM, 146.8 / H_MM, "(a)", fontsize=10.0, fontweight="bold",
             color=S.NEUTRAL_BLACK, va="bottom", ha="left")

    # ── (b) theta-hat vs frozen Delta ──────────────────────────────────────
    dl = th2["delta_frozen"].to_numpy(float)
    top_b, bot_b = rk <= 20, rk > 134
    mid_b = ~(top_b | bot_b)
    ax_b.axhline(0.0, color=S.NEUTRAL_LIGHT, lw=0.8, zorder=0)
    ax_b.axvline(0.0, color=S.NEUTRAL_LIGHT, lw=0.8, zorder=0)
    ax_b.plot([-2.4, 2.2], [-2.4, 2.2], ls=":", lw=0.8, color=S.NEUTRAL_LIGHT, zorder=1)
    ax_b.scatter(dl[mid_b], y[mid_b], s=13, facecolor=S.LILAC, edgecolor=S.NEUTRAL_MID, linewidth=0.35, zorder=2)
    ax_b.scatter(dl[top_b], y[top_b], s=17, facecolor=S.CORAL, edgecolor=S.INK_CORAL, linewidth=0.5, zorder=3)
    ax_b.scatter(dl[bot_b], y[bot_b], s=17, facecolor=S.PERI, edgecolor=S.INK_PERI, linewidth=0.5, zorder=3)
    ax_b.set_xlim(float(dl.min()) - 0.22, float(dl.max()) + 0.42)
    ax_b.set_ylim(float(lo.min()) - 0.30, float(hi.max()) + 0.58)
    ax_b.set_xlabel("Frozen $\\Delta$ (six-gene HPA z-mean)")
    ax_b.set_ylabel("$\\hat{\\theta}$ (posterior mean)")
    S.style_ax(ax_b)
    S.panel_label(ax_b, "b", x=-0.128, y=1.055)
    for name, dx, dy, ha, va in (
        ("pdcs", 0, 12, "center", "bottom"),
        ("erythrocytes", 10, -2, "left", "center"),
        ("enterocytes", -6, -15, "center", "top"),
    ):
        rr = th2.loc[th2["cell_type"] == name].iloc[0]
        ax_b.annotate(uk_cell_label(name), xy=(float(rr["delta_frozen"]), float(rr["theta_mean"])),
                      xytext=(dx, dy), textcoords="offset points", fontsize=7.6, ha=ha, va=va, zorder=6,
                      arrowprops=dict(arrowstyle="-", lw=0.55, color=S.NEUTRAL_MID, shrinkA=0, shrinkB=2))

    # ── (c) 26-fold LOAO calibration: +-1.96 SD bars DEAD-CENTRE on red dots! ─
    pc = loao["theta_pred"].to_numpy(float)
    sc = loao["s_obs"].to_numpy(float)
    psd = loao["pred_sd"].to_numpy(float)
    zres = loao["z_residual_theta"].to_numpy(float)
    covc = loao["covered_theta"].to_numpy(int) == 1
    xl = (float(pc.min()) - 0.45, float(pc.max()) + 0.45)
    yl = (float((sc - 1.96 * psd).min()) - 0.35, float((sc + 1.96 * psd).max()) + 1.95)
    ax_c.axhline(0.0, color=S.NEUTRAL_LIGHT, lw=0.75, zorder=0)
    ax_c.axvline(0.0, color=S.NEUTRAL_LIGHT, lw=0.75, zorder=0)
    ax_c.plot(xl, xl, ls=":", lw=0.9, color=S.NEUTRAL_MID, zorder=1)
    xs = np.linspace(xl[0], xl[1], 60)
    ax_c.plot(xs, lr.slope * xs + lr.intercept, color=S.INK_PERI, lw=1.25, zorder=2)
    whisk_col = _tint(S.CORAL, 0.72)
    ax_c.errorbar(pc[~covc], sc[~covc], yerr=1.96 * psd[~covc],
                  fmt="o", ms=3.8, mfc=S.CORAL, mec=S.INK_CORAL, mew=0.45,
                  ecolor=whisk_col, elinewidth=0.68, capsize=1.5, capthick=0.62, zorder=4)
    ax_c.scatter(pc[covc], sc[covc], s=10, facecolor=S.PERI, edgecolor="white", linewidth=0.25, zorder=3)
    ax_c.set_xlim(*xl)
    ax_c.set_ylim(*yl)
    ax_c.set_xlabel("Predicted $\\hat{\\theta}$ (leave-one-atlas-out fold)")
    ax_c.set_ylabel("Held-out score, $s_{obs}$")
    S.style_ax(ax_c)
    S.panel_label(ax_c, "c", x=-0.118, y=1.055)

    ax_in = ax_c.inset_axes([0.055, 0.625, 0.355, 0.325])
    edges_z = np.linspace(-4.8, 3.6, 22)
    cnt_cov, _ = np.histogram(zres[covc], bins=edges_z)
    cnt_unc, _ = np.histogram(zres[~covc], bins=edges_z)
    centers_z = 0.5 * (edges_z[:-1] + edges_z[1:])
    bw_z = edges_z[1] - edges_z[0]
    ax_in.bar(centers_z, cnt_cov, width=bw_z * 0.90, color=S.PERI, edgecolor="white", lw=0.25, zorder=2)
    ax_in.bar(centers_z, cnt_unc, bottom=cnt_cov, width=bw_z * 0.90, color=S.CORAL, edgecolor="white", lw=0.25, zorder=3)
    ax_in.axvline(-1.96, color=S.INK_CORAL, lw=0.65, ls=":", zorder=4)
    ax_in.axvline(1.96, color=S.INK_CORAL, lw=0.65, ls=":", zorder=4)
    ax_in.set_xlim(-4.8, 3.6)
    ax_in.set_xticks([-1.96, 0, 1.96])
    ax_in.set_xticklabels(["−2", "0", "+2"], fontsize=5.6)
    ax_in.set_yticks([])
    ax_in.set_title(r"$z_{\mathrm{res}}$", fontsize=7.4, color=S.NEUTRAL_DARK, pad=1.5)
    ax_in.spines["top"].set_visible(False)
    ax_in.spines["right"].set_visible(False)
    ax_in.spines["left"].set_visible(False)
    ax_in.spines["bottom"].set_linewidth(0.6)
    ax_in.tick_params(axis="x", length=1.8, width=0.6, pad=1.0)
    ax_in.set_facecolor("white")

    ax_c.legend(handles=[
        Line2D([0], [0], marker="o", ls="none", ms=4.0, mfc=S.PERI, mec="white", mew=0.3, label="Covered"),
        Line2D([0], [0], marker="o", ls="-", lw=0.75, color=whisk_col, ms=4.0, mfc=S.CORAL,
               mec=S.INK_CORAL, mew=0.45, label="Uncovered (±1.96 SD)"),
        Line2D([0], [0], color=S.INK_PERI, lw=1.25, label="OLS fit"),
        Line2D([0], [0], color=S.NEUTRAL_MID, lw=0.9, ls=":", label="$y = x$"),
    ], loc="upper right", bbox_to_anchor=(1.01, 1.02), ncol=1,
        handletextpad=0.35, labelspacing=0.22, borderpad=0.18, fontsize=6.6)

    # ── (d) Zero-shot holdout scatters + clean vertical BAR CHART (no numbers!) ─
    sz = zs["s_obs"].to_numpy(float)
    for ax, pcol, ccol, sub, kind in (
        (ax_dl, "theta_pred", "covered_theta", r"Hierarchical $\hat{\theta}$", "theta"),
        (ax_dr, "delta_pred", "covered_delta_fixed", r"Frozen $\Delta$", "delta"),
    ):
        p = zs[pcol].to_numpy(float)
        cov = zs[ccol].to_numpy(int) == 1
        xl2 = (float(p.min()) - 0.32, float(p.max()) + 0.32)
        yl2 = (float(sz.min()) - 0.85, float(sz.max()) + 0.40)
        ax.axhline(0.0, color=S.NEUTRAL_LIGHT, lw=0.7, zorder=0)
        ax.axvline(0.0, color=S.NEUTRAL_LIGHT, lw=0.7, zorder=0)
        ax.plot(xl2, xl2, ls=":", lw=0.9, color=S.NEUTRAL_MID, zorder=1)
        ax.scatter(p[cov], sz[cov], s=11, facecolor=S.CYAN, edgecolor=S.INK_CYAN, linewidth=0.25, zorder=3)
        ax.scatter(p[~cov], sz[~cov], s=14, facecolor=S.CORAL, edgecolor=S.INK_CORAL, linewidth=0.4, zorder=4)
        zs_labels = (
            ("rod photoreceptor cells", "Rod", -1.45, 0.30, "center", "bottom"),
            ("retinal pigment epithelial cells", "RPE", -0.95 if kind == "theta" else -0.85, -2.32, "left", "center"),
            ("choroid plexus epithelial cells", "CP", 0.58 if kind == "theta" else 0.65, -2.28, "left", "center"),
        )
        for cname, short_txt, tx, ty, ha, va in zs_labels:
            hit = zs[zs["hpa_cell_type"] == cname]
            if len(hit):
                rr = hit.iloc[0]
                ax.annotate(short_txt, xy=(float(rr[pcol]), float(rr["s_obs"])),
                            xytext=(tx, ty), textcoords="data", fontsize=7.6, ha=ha, va=va,
                            color=S.NEUTRAL_BLACK, zorder=7,
                            arrowprops=dict(arrowstyle="-", lw=0.55, color=S.NEUTRAL_MID, shrinkA=1.0, shrinkB=2.2),
                            bbox=dict(facecolor="white", edgecolor="none", pad=0.35))
        ax.set_xlim(*xl2)
        ax.set_ylim(*yl2)
        ax.set_title(f"{sub} ({int(cov.sum())}/{n_zs_pairs})", fontsize=7.8, pad=2.2)
        ax.set_xlabel(r"Predicted $\hat{\theta}$" if kind == "theta" else r"Predicted $\Delta$")
        S.style_ax(ax)
        ax.locator_params(axis="x", nbins=4)
        ax.locator_params(axis="y", nbins=4)
    ax_dl.set_ylabel("Observed score, $s_{obs}$")
    S.panel_label(ax_dl, "d", x=-0.195, y=1.105)
    ax_dr.tick_params(labelleft=False)

    ct_th = zs["covered_theta"].to_numpy(int) == 1
    ct_dl = zs["covered_delta_fixed"].to_numpy(int) == 1
    counts = [int((ct_th & ct_dl).sum()), int((ct_th & ~ct_dl).sum()),
              int((~ct_th & ct_dl).sum()), int((~ct_th & ~ct_dl).sum())]
    assert counts == [58, 7, 4, 4]
    cats = ["Both", r"$\hat{\theta}$ only", r"$\Delta$ only", "Neither"]
    fcs = [S.SKY, S.CYAN, S.PEACH, S.CORAL]
    ecs = [S.INK_SKY, S.INK_CYAN, S.INK_PEACH, S.INK_CORAL]
    xs_m = np.arange(4)
    ax_dm.bar(xs_m, counts, width=0.60, color=fcs, edgecolor=ecs, lw=0.65, zorder=3)
    ax_dm.set_xticks(xs_m)
    ax_dm.set_xticklabels(cats, fontsize=6.9)
    ax_dm.set_ylim(0, 66)
    ax_dm.set_yticks([0, 20, 40, 60])
    ax_dm.set_ylabel("Pairs (n = 73)", fontsize=7.6)
    ax_dm.set_title("Paired coverage (n.s.)", fontsize=7.6, pad=2.5)
    S.style_ax(ax_dm)
    ax_dm.tick_params(axis="x", length=0, pad=3.0)
    ax_dm.tick_params(axis="y", labelsize=7.0)

    written = S.save_figure(fig, "Fig3", FIGDIR, embed_dir=EMBED, save_eps=True)
    print("[fig3_v6] exported:", written)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
