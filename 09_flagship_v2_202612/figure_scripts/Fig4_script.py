#!/usr/bin/env python3
"""Fig. 4 v7 (CHG-0062) — syncs "OmniPath IFN-λ1" -> "OmniPath IFN-λ1" across (a), (c), (d); — removes redundant ** asterisks from panel (c) bars
while keeping horizontal bars and atlas-clustered bootstrap 95% CI error bars
(B = 2,000 across 26 atlases; x-label: "Spearman rho (95% CI)").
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

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

COORD = _SUB
WORK = _SUB
if str(COORD) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import scirep_figstyle as S

ROOT = S.ROOT
DATA = _SUB / "wp2_hierarchical_benchmark"
STAGE_ROOT = _FIG_IN
STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"
BOOT_JSON = STAGE_ROOT / "fig4c_cluster_boot_20261227.json"

LABEL = {
    "DELTA6_frozen": "Static Δ6",
    "theta_EB_LOAO": r"Hierarchical $\hat{\theta}$",
    "DeltaR_ODE_sqrt": "ODE ΔR",
    "ssGSEA_HallIFNA": "ssGSEA IFN-α",
    "GSVA_HallIFNA": "GSVA IFN-α",
    "AUCell_HallIFNA": "AUCell IFN-α",
    "PROGENy_JAKSTAT": "PROGENy",
    "CytoSig_IFNL1": "OmniPath IFN-λ1",
    "CytoSig_IFNG": "CytoSig IFN-γ",
    "KPNA3_equal": "KPNA-NPI1 (equal)",
    "KPNA3_kappa_wt": "KPNA-NPI1 (κ-weighted)",
}
SHORT = {
    "DELTA6_frozen": "Static Δ6",
    "theta_EB_LOAO": r"$\hat{\theta}$ (LOAO)",
    "DeltaR_ODE_sqrt": "ODE ΔR",
    "ssGSEA_HallIFNA": "ssGSEA",
    "GSVA_HallIFNA": "GSVA",
    "AUCell_HallIFNA": "AUCell",
    "PROGENy_JAKSTAT": "PROGENy",
    "CytoSig_IFNL1": "IFN-λ1",
    "CytoSig_IFNG": "IFN-γ",
    "KPNA3_equal": "KPNA-NPI1 (eq.)",
    "KPNA3_kappa_wt": "KPNA-NPI1 (κ)",
}
SIG_LABEL = {
    "DELTA6": "Static Δ6",
    "KPNA3": "KPNA-NPI1 axis",
    "HALLMARK_IFNA_97": "Hallmark IFN-α",
    "PROGENY_JAKSTAT_500": "PROGENy JAK–STAT",
    "CytoSig_IFNL1": "OmniPath IFN-λ1",
    "CytoSig_IFNG": "CytoSig IFN-γ",
}


def main() -> int:
    S.apply_style()
    mpl.rcParams["savefig.bbox"] = None
    mpl.rcParams["savefig.pad_inches"] = 0.0

    bsum = pd.read_csv(DATA / "wp2_3_benchmark_summary.tsv", sep="\t")
    corr = pd.read_csv(DATA / "wp2_3_hpa_method_corr.tsv", sep="\t", index_col=0)
    audit = pd.read_csv(DATA / "wp2_3_gene_overlap_audit.tsv", sep="\t")
    boot_data = json.loads(BOOT_JSON.read_text(encoding="utf-8"))
    ov = {r["method"]: r for r in boot_data["results"]}

    all26 = bsum[bsum["subset"] == "All_26_atlases"].copy()
    methods = list(all26["method"])
    mean_rho = all26.set_index("method")[["isg15_nond6_rho", "hall_ifna_nond6_rho"]].mean(axis=1)
    order = list(mean_rho.sort_values(ascending=False).index)
    d6 = all26.loc[all26["method"] == "DELTA6_frozen"].iloc[0]

    FAMILY_STYLE = {
        "PROGENy_JAKSTAT": (S.SKY, S.INK_SKY),
        "GSVA_HallIFNA": (S.SKY, S.INK_SKY),
        "ssGSEA_HallIFNA": (S.SKY, S.INK_SKY),
        "AUCell_HallIFNA": (S.SKY, S.INK_SKY),
        "CytoSig_IFNG": (S.LILAC, S.INK_LILAC),
        "CytoSig_IFNL1": (S.LILAC, S.INK_LILAC),
        "DeltaR_ODE_sqrt": (S.CYAN, S.INK_CYAN),
        "theta_EB_LOAO": (S.CORAL, S.INK_CORAL),
        "DELTA6_frozen": (S.PERI, S.INK_PERI),
        "KPNA3_equal": (S.PEACH, S.INK_PEACH),
        "KPNA3_kappa_wt": (S.PEACH, S.INK_PEACH),
    }

    W, H = 180.0, 179.0
    rect = lambda x0, y0, w, h: [x0 / W, y0 / H, w / W, h / H]
    fig = plt.figure(figsize=S.figsize(W, H))

    ax_a = fig.add_axes(rect(36.0, 138.0, 140.0, 34.5))
    ax_b = fig.add_axes(rect(32.5, 73.5, 47.5, 47.5))
    cax = fig.add_axes(rect(82.0, 73.5, 2.4, 47.5))
    ax_c = fig.add_axes(rect(134.5, 73.5, 41.5, 47.5))
    ax_dl = fig.add_axes(rect(10.0, 10.5, 57.5, 36.0))
    ax_dr = fig.add_axes(rect(112.5, 10.5, 57.5, 36.0))

    n_m = len(order)
    ypos = {m: n_m - 1 - i for i, m in enumerate(order)}

    # ── (a) Pure-white 11-method forest with dashed Frozen Δ6 lines ────────
    ax_a.axvline(0.0, color=S.NEUTRAL_MID, lw=0.8, zorder=1)
    ax_a.axvline(float(d6["isg15_nond6_rho"]), color=S.INK_PERI, lw=0.75, ls=":", zorder=1)
    ax_a.axvline(float(d6["hall_ifna_nond6_rho"]), color=S.INK_CYAN, lw=0.75, ls=":", zorder=1)
    dodge = 0.17
    for m in methods:
        r = all26.loc[all26["method"] == m].iloc[0]
        for dy, rho, lo, hi, face, ink in (
            (-dodge, r["isg15_nond6_rho"], r["isg15_nond6_ci_lo"], r["isg15_nond6_ci_hi"], S.PERI, S.INK_PERI),
            (+dodge, r["hall_ifna_nond6_rho"], r["hall_ifna_nond6_ci_lo"], r["hall_ifna_nond6_ci_hi"], S.CYAN, S.INK_CYAN),
        ):
            yy = ypos[m] + dy
            ax_a.hlines(yy, float(lo), float(hi), color=ink, lw=0.95, zorder=2)
            ax_a.plot([float(lo), float(hi)], [yy, yy], marker="|", ms=2.0, color=ink, lw=0, zorder=2)
            ax_a.plot([float(rho)], [yy], marker="o", ms=3.5, mfc=face, mec=ink, mew=0.55, zorder=3)
    ax_a.set_yticks([ypos[m] for m in order])
    ax_a.set_yticklabels([LABEL[m] for m in order], fontsize=7.8)
    ax_a.set_ylim(-0.70, n_m - 0.30)
    ax_a.set_xlim(-0.35, 0.78)
    ax_a.set_xticks([-0.2, 0.0, 0.2, 0.4, 0.6])
    ax_a.set_xlabel("Cross-atlas Spearman ρ")
    S.style_ax(ax_a)
    ax_a.tick_params(axis="y", length=0, pad=3.0)
    S.panel_label(ax_a, "a", x=-0.200, y=1.035)
    h_a = [
        Line2D([0], [0], marker="o", ls="none", ms=4.6, mfc=S.PERI, mec=S.INK_PERI, mew=0.55,
               label="15-ISG panel (Δ6-free)"),
        Line2D([0], [0], marker="o", ls="none", ms=4.6, mfc=S.CYAN, mec=S.INK_CYAN, mew=0.55,
               label="Hallmark IFN-α (Δ6-free)"),
        Line2D([0], [0], ls=":", lw=0.95, color=S.NEUTRAL_DARK, label="Static Δ6 ref."),
    ]
    ax_a.legend(handles=h_a, loc="lower left", bbox_to_anchor=(0.002, 1.015), ncol=3,
                handletextpad=0.4, columnspacing=1.4, borderpad=0.2, fontsize=7.8)

    # ── (b) Clean lower-triangle circle corrplot (NO upper-triangle text!) ─
    corr = corr.rename(index={"theta_EB_full_ref": "theta_EB_LOAO"},
                       columns={"theta_EB_full_ref": "theta_EB_LOAO"})
    cmat = corr.reindex(index=order, columns=order).to_numpy(float)
    norm_c = Normalize(vmin=-1.0, vmax=1.0)
    cmap_c = S.CMAP_CORR_COOL
    grid_line = "#E6EAF0"

    ax_b.set_xlim(-0.5, n_m - 0.5)
    ax_b.set_ylim(n_m - 0.5, -0.5)
    ax_b.set_aspect("equal")
    for i in range(n_m):
        for j in range(i + 1):
            ax_b.add_patch(Rectangle((j - 0.5, i - 0.5), 1.0, 1.0,
                                     facecolor="white", edgecolor=grid_line, lw=0.45, zorder=1))
            v = float(cmat[i, j])
            if i == j:
                fc, ec = FAMILY_STYLE[order[i]]
                ax_b.add_patch(Rectangle((j - 0.41, i - 0.41), 0.82, 0.82,
                                         facecolor=fc, edgecolor=ec, lw=0.55, zorder=2))
            else:
                rad = 0.10 + 0.34 * min(abs(v), 1.0)
                col = cmap_c(norm_c(v))
                ec = S.INK_PERI if v >= 0.45 else (S.INK_CORAL if v <= -0.15 else S.NEUTRAL_MID)
                ax_b.add_patch(Circle((j, i), radius=rad, facecolor=col, edgecolor=ec, lw=0.42, zorder=3))
    # Clarify diagonal squares denote method family (distinct from Spearman rho colorbar)
    ax_b.add_patch(Rectangle((6.2, 0.35), 0.72, 0.72, facecolor=S.CORAL, edgecolor=S.INK_CORAL, lw=0.55, zorder=4))
    ax_b.text(7.2, 0.72, "Diagonal:\nmethod family", ha="left", va="center", fontsize=5.8, color=S.NEUTRAL_DARK, linespacing=1.18, zorder=5)
    ax_b.set_xticks(np.arange(n_m))
    ax_b.set_yticks(np.arange(n_m))
    ax_b.set_xticklabels([SHORT[m] for m in order], rotation=48, ha="right",
                         rotation_mode="anchor", fontsize=6.7)
    ax_b.set_yticklabels([SHORT[m] for m in order], fontsize=7.0)
    ax_b.tick_params(length=0, pad=2.2)
    for sp in ("top", "right"):
        ax_b.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax_b.spines[sp].set_visible(True)
        ax_b.spines[sp].set_linewidth(0.75)
        ax_b.spines[sp].set_color(S.NEUTRAL_BLACK)
    sm = ScalarMappable(norm=norm_c, cmap=cmap_c)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax, ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_label("Spearman ρ, 154 cell types", fontsize=7.6)
    cb.ax.tick_params(labelsize=7.3, width=0.8, length=2.4)
    cb.outline.set_linewidth(0.75)
    cb.outline.set_edgecolor(S.NEUTRAL_BLACK)
    S.panel_label(ax_b, "b", x=-0.39, y=1.04)

    # ── (c) Horizontal BAR CHART + atlas-clustered bootstrap 95% CI (NO **) ─
    order_c = sorted(methods, key=lambda m: float(ov[m]["rho"]))
    ax_c.axvline(0.0, color=S.NEUTRAL_MID, lw=0.8, zorder=1)
    for i, m in enumerate(order_c):
        rr = ov[m]
        val = float(rr["rho"])
        lo, hi = float(rr["ci_lo"]), float(rr["ci_hi"])
        fc, ec = FAMILY_STYLE[m]
        ax_c.barh(i, val, height=0.62, color=fc, edgecolor=ec, lw=0.50, zorder=2,
                  xerr=[[val - lo], [hi - val]],
                  error_kw=dict(ecolor=ec, elinewidth=0.78, capsize=1.9, capthick=0.75))
    ax_c.set_yticks(np.arange(n_m))
    ax_c.set_yticklabels([LABEL[m] for m in order_c], fontsize=7.3)
    ax_c.set_ylim(-0.65, n_m - 0.35)
    ax_c.set_xlim(0.0, 0.74)
    ax_c.set_xticks([0.0, 0.2, 0.4, 0.6])
    ax_c.set_xlabel("Spearman ρ (95% CI)")
    S.style_ax(ax_c)
    ax_c.tick_params(axis="y", length=0, pad=2.5)
    S.panel_label(ax_c, "c", x=-0.65, y=1.04)

    # ── (d) Pure-white mirrored 0-100% butterfly overlap bars ──────────────
    sig_order = [
        "CytoSig_IFNL1", "CytoSig_IFNG", "HALLMARK_IFNA_97",
        "PROGENY_JAKSTAT_500", "KPNA3", "DELTA6",
    ]
    bar_h = 0.54
    ax_dl.axhline(3.5, color=S.NEUTRAL_LIGHT, lw=0.75, ls="--", zorder=1)
    ax_dr.axhline(3.5, color=S.NEUTRAL_LIGHT, lw=0.75, ls="--", zorder=1)
    for idx_s, s in enumerate(sig_order):
        row = audit.loc[audit["signature"] == s].iloc[0]
        v15 = int(row["overlap_ISG15_nonD6_of15"])
        v95 = int(row["overlap_HALL_IFNA_nonD6_of95"])
        p15, p95 = 100.0 * v15 / 15.0, 100.0 * v95 / 95.0
        if v15 > 0:
            ax_dl.barh(idx_s, p15, height=bar_h, color=S.PERI, edgecolor=S.INK_PERI, lw=0.55, zorder=3)
        else:
            ax_dl.text(3.5, idx_s, "0", va="center", ha="right", fontsize=6.9, color=S.INK_PERI, fontweight="bold", zorder=5)
        if v95 > 0:
            ax_dr.barh(idx_s, p95, height=bar_h, color=S.CYAN, edgecolor=S.INK_CYAN, lw=0.55, zorder=3)
        else:
            ax_dr.text(3.5, idx_s, "0", va="center", ha="left", fontsize=6.9, color=S.INK_CYAN, fontweight="bold", zorder=5)
        y_fig = (10.5 + 36.0 * ((idx_s - (-0.65)) / ((len(sig_order) - 0.35) - (-0.65)))) / H
        fig.text(90.0 / W, y_fig, SIG_LABEL[s], ha="center", va="center",
                 fontsize=7.5, fontweight="bold" if s in ("DELTA6", "KPNA3") else "normal",
                 color=S.NEUTRAL_BLACK)

    ax_dl.set_xlim(112.0, 0.0)
    ax_dl.set_ylim(-0.65, len(sig_order) - 0.35)
    ax_dl.set_xticks([0, 25, 50, 75, 100])
    ax_dl.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=7.4)
    ax_dl.set_yticks([])
    ax_dl.spines["top"].set_visible(False)
    ax_dl.spines["left"].set_visible(False)
    ax_dl.spines["right"].set_visible(True)
    ax_dl.spines["right"].set_linewidth(0.85)
    ax_dl.spines["right"].set_color(S.NEUTRAL_BLACK)
    ax_dl.spines["bottom"].set_linewidth(0.85)
    ax_dl.tick_params(axis="x", labelsize=7.4, width=0.8, length=2.5)
    ax_dl.set_title("15-ISG panel (Δ6-free, n = 15)", fontsize=7.7, color=S.INK_PERI, fontweight="bold", pad=3.5)
    ax_dl.set_xlabel("Target overlap (%)", fontsize=7.6)

    ax_dr.set_xlim(0.0, 112.0)
    ax_dr.set_ylim(-0.65, len(sig_order) - 0.35)
    ax_dr.set_xticks([0, 25, 50, 75, 100])
    ax_dr.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=7.4)
    ax_dr.set_yticks([])
    S.style_ax(ax_dr)
    ax_dr.spines["left"].set_linewidth(0.85)
    ax_dr.spines["bottom"].set_linewidth(0.85)
    ax_dr.tick_params(axis="x", labelsize=7.4, width=0.8, length=2.5)
    ax_dr.set_title("Hallmark IFN-α (Δ6-free, n = 95)", fontsize=7.7, color=S.INK_CYAN, fontweight="bold", pad=3.5)
    ax_dr.set_xlabel("Target overlap (%)", fontsize=7.6)

    fig.text(8.0 / W, 49.0 / H, "(d)", fontsize=10.0, fontweight="bold",
             color=S.NEUTRAL_BLACK, va="bottom", ha="left")

    written = S.save_figure(fig, "Fig4", STAGE_DIR, embed_dir=EMBED_DIR, save_eps=True)
    print("[fig4_v7] exported:", written)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
