#!/usr/bin/env python3
"""Fig. 5 v6 (CHG-0063) — dual-mark 11 overlapping ISG17 & Protein FDR < 0.05 genes in panel (a).
Changes vs fig5_v5.py (kept read-only):
  - (a) Split Protein FDR < 0.05 (n = 50) and ISG17 (n = 14) into three mutually
        exclusive point sets so the 11 overlapping genes are drawn with coral
        fill and dark-blue outline (no longer hiding the FDR < 0.05 outline);
        added explicit 3-entry legend ("Both sets (n = 11)").
  - (b), (c), (d1), (d2) identical to fig5_v5.py.
Outputs exclusively to polish_fix_20261227/staging_chg0063/Figures/.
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
from scipy.stats import spearmanr

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import scirep_figstyle as S

S.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

L1 = _SUB / "wp3_multivirus_validation/layer1_ifn_multiomics"
STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"

ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
FS_ANN, FS_LAB, FS_PANEL, LW_THIN = 7.6, 8.2, 10.0, 0.78

SUBTYPE_SHORT = {
    "NE": "NE",
    "Basal differentiating proliferating(G2M)": "Basal diff. (G2M)",
    "Secretory MSMB_hi MUC5B_lo MUC5AC_hi": r"Sec. M5AC$^+$",
    "Basal proliferating(S)": "Basal (S)",
    "Basal": "Basal",
    "Basal proliferating(S/G2M)": "Basal (S/G2M)",
    "Suprabasal": "Suprabasal",
    "Intermediate basal_like": "Interm. basal",
    "Secretory MSMB_hi MUC5B_hi MUC5AC_lo": r"Sec. MSMB$^+$ M5B$^+$",
    "Secretory MSMB_hi MUC5B_hi MUC5AC_hi": r"Sec. triple$^+$",
    "Basal proliferating(G2M)": "Basal (G2M)",
    "Deuterosomal": "Deuterosomal",
    "Secretory MSMB_lo MUC5B_hi MUC5AC_lo": r"Sec. M5B$^+$",
    "Intermediate secretory_like": "Interm. sec.",
    "Secretory MSMB_lo MUC5B_lo MUC5AC_lo": r"Sec. triple$^-$",
    "Ionocyte": "Ionocyte",
    "Ciliated": "Ciliated",
}


def tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


def stars(p: float) -> str:
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "n.s."))


def main() -> int:
    res31 = json.loads((L1 / "wp3_1_results.json").read_text(encoding="utf-8"))
    h2s_res = json.loads((L1 / "wp3_1_h2_s001_results.json").read_text(encoding="utf-8"))
    mp = pd.read_csv(L1 / "wp3_1_h1_mmc8_mrna_vs_protein.tsv", sep="\t")
    h1_t = pd.read_csv(L1 / "wp3_1_h1_gse267610_4h_20h.tsv", sep="\t")
    ct = pd.read_csv(L1 / "wp3_1_h9_gse330155_minor_ct_means.tsv", sep="\t")
    h2s = pd.read_csv(L1 / "wp3_1_h2_gse166877_scores.tsv", sep="\t")
    pxd = pd.read_csv(L1 / "wp3_1_h2_pxd022868_mrna_vs_protein.tsv", sep="\t")
    hos = pd.read_csv(L1 / "wp3_1_h2_s001_hos_mrna_vs_protein.tsv", sep="\t")

    both = mp.dropna(subset=["logFC_20h", "prot_logFC_20h"])
    is_fdr = both["prot_FDR_20h"] < 0.05
    is_isg = both["gene"].isin(ISG17)
    prot_only = both[is_fdr & ~is_isg]
    isg_only = both[~is_fdr & is_isg]
    both_ov = both[is_fdr & is_isg]
    assert len(prot_only) == 39 and len(isg_only) == 3 and len(both_ov) == 11, (
        len(prot_only), len(isg_only), len(both_ov)
    )

    h1_pg = res31["H1"]["proteomics_gate_closure"]
    exp = h1_t[(h1_t["CPM_20h"] + h1_t["CPM_4h"] + h1_t["cpm_mock_mean"]) > 1.0]
    isg_b = h1_t[h1_t["gene"].isin(ISG17)]
    st_isg_b = res31["H1"]["concordance_4h_vs_20h_ISG17"]
    h9 = res31["H9"]["minor"]
    st_c1 = h9["ct_mean_DELTA6_t0_vs_ISG17_t6"]
    st_c2 = h9["ct_mean_DELTA6_t0_vs_ISG17_fold6"]
    ct_ord = ct.sort_values("DELTA6_t0_z").reset_index(drop=True)

    lin = {}
    for name, df in (("DBTRG", pxd), ("HOS", hos)):
        sub = df[df["gene"].isin(ISG17)]
        rs = spearmanr(sub["mrna_log2FC"], sub["prot_log2FC"])
        lin[name] = {"isg": sub, "p_isg": float(rs.pvalue)}
    paired_isg = pd.merge(
        lin["HOS"]["isg"][["gene", "mrna_log2FC", "prot_log2FC"]],
        lin["DBTRG"]["isg"][["gene", "mrna_log2FC", "prot_log2FC"]],
        on="gene", suffixes=("_HOS", "_DBTRG"),
    )
    lvl = {cl: {c: h2s[(h2s["cell_line"] == cl) & (h2s["condition"] == c)]["ISG17_mean_log2cpm"].to_numpy(float)
                for c in ("Mock", "IFN")} for cl in ("HOS", "DBTRG")}
    wilc = h2s_res["paired_isg17_prot_log2FC_DBTRG_vs_HOS"]["ISG17_FROZEN"]

    W, H = 180.0, 140.0
    LAY = {
        "a": (15.0, 99.0, 66.0, 34.0),
        "b": (106.0, 99.0, 69.0, 34.0),
        "ctop": (15.0, 72.5, 68.0, 9.5),
        "c": (15.0, 23.0, 68.0, 47.0),
        "d1": (106.0, 56.5, 69.0, 25.5),
        "d2": (106.0, 12.5, 69.0, 24.5),
    }
    rect = lambda k: [LAY[k][0] / W, LAY[k][1] / H, LAY[k][2] / W, LAY[k][3] / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    axes = {k: fig.add_axes(rect(k)) for k in LAY}
    for a_ in axes.values():
        S.style_ax(a_)
    panel_at = lambda ax, l, k, tx, ty: S.panel_label(
        ax, l, x=(tx - LAY[k][0]) / LAY[k][2], y=(ty - LAY[k][1]) / LAY[k][3], fontsize=FS_PANEL
    )

    bg_dot = tint(S.NEUTRAL_LIGHT, 0.85)

    # ── (a) H1 20 h mRNA vs protein (dual-marked 11 overlap) ───────────────
    ax = axes["a"]
    ax.axhline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax.axvline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax.scatter(both["logFC_20h"], both["prot_logFC_20h"], s=2.6, color=bg_dot, lw=0, zorder=1, rasterized=True)
    ax.scatter(prot_only["logFC_20h"], prot_only["prot_logFC_20h"], s=16, color=S.PERI,
               edgecolor=S.INK_PERI, lw=0.45, zorder=3)
    ax.scatter(isg_only["logFC_20h"], isg_only["prot_logFC_20h"], s=24, color=S.CORAL,
               edgecolor="white", lw=0.55, zorder=5)
    ax.scatter(both_ov["logFC_20h"], both_ov["prot_logFC_20h"], s=26, color=S.CORAL,
               edgecolor=S.INK_PERI, lw=1.05, zorder=6)
    for gname, tx, ty, ha, xy in [
        ("OAS1", 14.5, 4.9, "right", (14.42, 5.86)),
        ("OAS2", 11.55, 7.85, "left", (10.95, 7.12)),
        ("IFIT3", 8.85, 9.25, "left", (7.75, 8.72)),
    ]:
        ax.annotate(gname, xy=xy, xytext=(tx, ty), fontsize=FS_ANN, color=S.NEUTRAL_DARK,
                    ha=ha, va="center", style="italic",
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=S.NEUTRAL_MID, shrinkA=1.5, shrinkB=2.5))
    ax.set_xlim(-4.4, 15.6)
    ax.set_ylim(-3.6, 10.1)
    ax.set_xlabel(r"mRNA $\mathrm{log}_2$ fold change, 20 h", fontsize=FS_LAB)
    ax.set_ylabel(r"Protein $\mathrm{log}_2$ fold change," "\n20 h", fontsize=FS_LAB)
    ax.set_xticks([-4, 0, 4, 8, 12])
    ax.set_yticks([-2, 0, 2, 4, 6, 8])
    ax.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, mew=0.6, ms=4.3,
               label=f"Protein FDR < 0.05 ({stars(h1_pg['primary_20h_prot_FDR_lt005']['p_two'])})"),
        Line2D([], [], marker="o", ls="none", color=S.CORAL, markeredgecolor="white", mew=0.5, ms=4.5,
               label=f"17-ISG panel ({stars(h1_pg['primary_20h_isg17']['p_two'])})"),
        Line2D([], [], marker="o", ls="none", color=S.CORAL, markeredgecolor=S.INK_PERI, mew=1.05, ms=4.5,
               label="Both sets (n = 11)"),
    ], loc="upper left", frameon=False, fontsize=6.6, handletextpad=0.35, borderpad=0.1,
        labelspacing=0.25, borderaxespad=0.18)
    panel_at(ax, "a", "a", 4.5, 134.0)

    # ── (b) H1 4 h vs 20 h ─────────────────────────────────────────────────
    ax = axes["b"]
    ax.axhline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax.axvline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax.plot([-2.5, 11.2], [-2.5, 11.2], ls=":", lw=0.8, color=S.NEUTRAL_MID, zorder=1)
    ax.text(8.4, 7.2, "$y = x$", fontsize=6.4, color=S.NEUTRAL_MID, ha="left", va="top", zorder=2)
    ax.scatter(exp["logFC_4h"], exp["logFC_20h"], s=2.6, color=bg_dot, lw=0, zorder=1, rasterized=True)
    ax.scatter(isg_b["logFC_4h"], isg_b["logFC_20h"], s=24, color=S.CYAN, edgecolor=S.INK_CYAN,
               lw=0.5, zorder=5)
    for gname, tx, ty, ha, xy in [
        ("OAS1", 9.75, 15.1, "right", (10.3, 14.35)),
        ("RSAD2", 7.35, 9.65, "left", (5.78, 8.78)),
        ("IFI27", 0.32, 10.2, "left", (2.33, 7.02)),
    ]:
        ax.annotate(gname, xy=xy, xytext=(tx, ty), fontsize=FS_ANN, color=S.NEUTRAL_DARK,
                    ha=ha, va="center", style="italic",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=S.NEUTRAL_MID, shrinkA=1.5, shrinkB=2.5))
    ax.set_xlim(-2.6, 11.4)
    ax.set_ylim(-5.6, 15.9)
    ax.set_xlabel(r"mRNA $\mathrm{log}_2$ fold change, 4 h", fontsize=FS_LAB)
    ax.set_ylabel(r"mRNA $\mathrm{log}_2$ fold" "\nchange, 20 h", fontsize=FS_LAB)
    ax.set_xticks([0, 4, 8])
    ax.set_yticks([0, 4, 8, 12])
    ax.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=bg_dot, ms=4.5, label="Expressed genes"),
        Line2D([], [], marker="o", ls="none", color=S.CYAN, markeredgecolor=S.INK_CYAN, ms=4.5,
               label=f"17-ISG panel ({stars(st_isg_b['p_two'])})"),
    ], loc="lower right", frameon=False, fontsize=7.0, handletextpad=0.35, borderpad=0.12,
        labelspacing=0.28, borderaxespad=0.2)
    panel_at(ax, "b", "b", 93.0, 134.0)

    # ── (c) H9: Pure white top Delta6 strip + vertical ceiling-arrow plot ──
    ax_ct = axes["ctop"]
    ax_c = axes["c"]
    xs_c = np.arange(len(ct_ord), dtype=float)
    d6_vals = ct_ord["DELTA6_t0_z"].to_numpy(float)
    t0_vals = ct_ord["ISG17_t0"].to_numpy(float)
    t2_vals = ct_ord["ISG17_t2"].to_numpy(float)
    t6_vals = ct_ord["ISG17_t6"].to_numpy(float)

    ax_ct.axhline(0.0, color=S.NEUTRAL_MID, lw=0.6, zorder=1)
    ax_ct.bar(xs_c, d6_vals, width=0.68,
              color=[S.PERI if v < 0 else S.CORAL for v in d6_vals],
              edgecolor=[S.INK_PERI if v < 0 else S.INK_CORAL for v in d6_vals],
              lw=0.45, zorder=3)
    ax_ct.set_xlim(-0.7, len(ct_ord) - 0.3)
    ax_ct.set_ylim(-1.65, 1.85)
    ax_ct.set_yticks([-1, 0, 1])
    ax_ct.set_xticks([])
    ax_ct.spines["bottom"].set_visible(False)
    ax_ct.tick_params(axis="y", labelsize=6.2, length=2.0, width=0.7)
    ax_ct.set_ylabel("Base\nΔ6 z", fontsize=6.5, labelpad=2.0)

    ax_c.axhline(float(t6_vals.mean()), color=S.INK_CYAN, lw=0.80, ls="--", zorder=1)
    for i in range(len(ct_ord)):
        ax_c.annotate(
            "", xy=(xs_c[i], t6_vals[i] - 0.14), xytext=(xs_c[i], t0_vals[i] + 0.12),
            arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22",
                            color=S.CORAL, lw=1.05, shrinkA=0, shrinkB=0),
            zorder=2,
        )
    ax_c.scatter(xs_c, t0_vals, s=16, facecolor="white", edgecolor=S.INK_PERI, lw=0.85, zorder=4)
    ax_c.scatter(xs_c, t2_vals, s=11, marker="d", facecolor=S.PEACH, edgecolor=S.INK_PEACH, lw=0.5, zorder=4)
    ax_c.scatter(xs_c, t6_vals, s=18, facecolor=S.CYAN, edgecolor=S.INK_CYAN, lw=0.7, zorder=5)
    slope_t0, int_t0 = np.polyfit(xs_c, t0_vals, 1)
    ax_c.plot([0, 16], [int_t0, int_t0 + 16 * slope_t0], color=S.INK_PERI, lw=0.75, ls=":", zorder=3)

    ax_c.set_xlim(-0.7, len(ct_ord) - 0.3)
    ax_c.set_ylim(2.15, 11.95)
    ax_c.set_yticks([4, 6, 8, 10])
    ax_c.set_xticks(xs_c)
    ax_c.set_xticklabels([SUBTYPE_SHORT[str(c)] for c in ct_ord["cell_type"]],
                         rotation=48, ha="right", rotation_mode="anchor", fontsize=6.0)
    ax_c.tick_params(axis="x", length=2.0, width=0.65, pad=1.2)
    ax_c.set_ylabel("17-ISG level\n" r"($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)
    ax_c.text(0.985, 0.96, f"t6: {stars(st_c1['p_two'])}", transform=ax_c.transAxes,
              ha="right", va="top", fontsize=6.4, color=S.INK_CYAN)
    ax_c.text(0.985, 0.145, f"fold: {stars(st_c2['p_two'])}", transform=ax_c.transAxes,
              ha="right", va="bottom", fontsize=6.4, color=S.INK_CORAL)
    ax_c.legend(handles=[
        Line2D([], [], marker="o", ls="none", mfc="white", mec=S.INK_PERI, mew=0.85, ms=3.8, label="t0"),
        Line2D([], [], marker="d", ls="none", mfc=S.PEACH, mec=S.INK_PEACH, mew=0.5, ms=3.6, label="t2"),
        Line2D([], [], marker="o", ls="none", mfc=S.CYAN, mec=S.INK_CYAN, mew=0.7, ms=4.0, label="t6"),
        Line2D([], [], color=S.CORAL, lw=1.2, label="fold"),
    ], loc="lower right", bbox_to_anchor=(0.995, 0.005), ncol=4, frameon=False,
        fontsize=6.0, handletextpad=0.25, columnspacing=0.65, borderpad=0.1, handlelength=0.95)
    panel_at(ax_ct, "c", "ctop", 4.5, 84.5)

    # ── (d1) Clean reaction-norm lines ─────────────────────────────────────
    ax_d1 = axes["d1"]
    m_hos, i_hos = lvl["HOS"]["Mock"], lvl["HOS"]["IFN"]
    m_dbt, i_dbt = lvl["DBTRG"]["Mock"], lvl["DBTRG"]["IFN"]
    jit = np.array([-0.055, 0.0, 0.055])
    ax_d1.scatter(0.0 + jit, m_hos, s=16, facecolor="white", edgecolor=S.INK_PERI, lw=0.8, zorder=4)
    ax_d1.scatter(1.0 + jit, i_hos, s=19, facecolor=S.PERI, edgecolor=S.INK_PERI, lw=0.6, zorder=5)
    ax_d1.plot([0.0, 1.0], [m_hos.mean(), i_hos.mean()], color=S.INK_PERI, lw=1.6, zorder=3)
    ax_d1.scatter(0.0 + jit, m_dbt, s=16, facecolor="white", edgecolor=S.INK_PEACH, lw=0.8, zorder=4)
    ax_d1.scatter(1.0 + jit, i_dbt, s=19, facecolor=S.PEACH, edgecolor=S.INK_PEACH, lw=0.6, zorder=5)
    ax_d1.plot([0.0, 1.0], [m_dbt.mean(), i_dbt.mean()], color=S.INK_PEACH, lw=1.6, zorder=3)
    ax_d1.text(0.42, 0.5 * (m_dbt.mean() + i_dbt.mean()) + 1.05, "DBTRG-05MG",
               ha="center", va="bottom", fontsize=6.9, color=S.INK_PEACH, fontweight="bold")
    ax_d1.text(0.56, 0.5 * (m_hos.mean() + i_hos.mean()) - 0.85, "HOS",
               ha="center", va="top", fontsize=6.9, color=S.INK_PERI, fontweight="bold")
    ax_d1.set_xticks([0.0, 1.0])
    ax_d1.set_xticklabels(["Mock", "+IFN"], fontsize=7.8)
    ax_d1.set_xlim(-0.32, 1.35)
    ax_d1.set_ylim(2.4, 10.6)
    ax_d1.set_yticks([4, 6, 8, 10])
    ax_d1.set_ylabel("17-ISG mRNA\n" r"($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)

    # ── (d2) Protein vs mRNA log2FC + paired lines ─────────────────────────
    ax_d2 = axes["d2"]
    ax_d2.axhline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax_d2.axvline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax_d2.scatter(hos["mrna_log2FC"], hos["prot_log2FC"], s=2.4, color=bg_dot, lw=0, zorder=1, rasterized=True)
    ax_d2.scatter(pxd["mrna_log2FC"], pxd["prot_log2FC"], s=2.4, color=bg_dot, lw=0, zorder=1, rasterized=True)
    for _, pr in paired_isg.iterrows():
        ax_d2.plot([pr["mrna_log2FC_HOS"], pr["mrna_log2FC_DBTRG"]],
                   [pr["prot_log2FC_HOS"], pr["prot_log2FC_DBTRG"]],
                   color="#9FA8BD", lw=0.75, zorder=4)
    ax_d2.scatter(lin["HOS"]["isg"]["mrna_log2FC"], lin["HOS"]["isg"]["prot_log2FC"], s=24,
                  color=S.PERI, edgecolor=S.INK_PERI, lw=0.55, zorder=6)
    ax_d2.scatter(lin["DBTRG"]["isg"]["mrna_log2FC"], lin["DBTRG"]["isg"]["prot_log2FC"], s=24,
                  color=S.PEACH, edgecolor=S.INK_PEACH, lw=0.55, zorder=7)
    ax_d2.text(0.03, 0.96, f"paired: {stars(wilc['wilcoxon_p_two'])}",
               transform=ax_d2.transAxes, ha="left", va="top", fontsize=6.4, color=S.NEUTRAL_DARK)
    ax_d2.set_xlim(-1.5, 6.5)
    ax_d2.set_ylim(-4.2, 7.2)
    ax_d2.set_xticks([-1, 1, 3, 5])
    ax_d2.set_yticks([-3, 0, 3, 6])
    ax_d2.set_xlabel(r"mRNA $\mathrm{log}_2$ fold change", fontsize=FS_LAB)
    ax_d2.set_ylabel(r"Protein $\mathrm{log}_2$" "\nfold change", fontsize=FS_LAB)
    ax_d2.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=S.PEACH, markeredgecolor=S.INK_PEACH, ms=4.4,
               label=f"DBTRG-05MG 17-ISG ({stars(lin['DBTRG']['p_isg'])})"),
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, ms=4.4,
               label=f"HOS 17-ISG ({stars(lin['HOS']['p_isg'])})"),
    ], loc="lower left", bbox_to_anchor=(-0.03, 1.03), ncol=2, frameon=False,
        fontsize=6.6, handletextpad=0.30, columnspacing=0.9, borderpad=0.1)
    panel_at(axes["d1"], "d", "d1", 93.0, 84.5)

    paths = S.save_figure(fig, "Fig5", STAGE_DIR, embed_dir=EMBED_DIR)
    print("[fig5_v6] exported:", paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
