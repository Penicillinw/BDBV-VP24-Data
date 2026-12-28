#!/usr/bin/env python3
"""WP3.1 publication figures (3 PNG 300 dpi + PDF, Okabe-Ito palette, >=8 pt)."""
from __future__ import annotations

import json
import pathlib

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_GREY = "#7A7A7A"

mpl.rcParams.update({
    "font.size": 8.5, "axes.titlesize": 9.3, "axes.labelsize": 8.4,
    "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 7.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

ISG17 = {
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "RIGI", "IFIH1",
}


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {name}.png/.pdf")


def main() -> int:
    res = json.loads((HERE / "wp3_1_results.json").read_text(encoding="utf-8"))

    # Fig 1: H1 (4h vs 20h) + H2 (GSE166877 level vs fold & REAL PRIDE PXD022868 mRNA-vs-protein!)
    h1 = pd.read_csv(HERE / "wp3_1_h1_gse267610_4h_20h.tsv", sep="\t")
    h1_e = h1[(h1["CPM_20h"] + h1["CPM_4h"] + h1["cpm_mock_mean"]) > 1.0]
    h1_i = h1[h1["gene"].isin(ISG17)]
    mp = pd.read_csv(HERE / "wp3_1_h2_pxd022868_mrna_vs_protein.tsv", sep="\t")
    mp_i = mp[mp["gene"].isin(ISG17)]

    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.85))
    ax = axes[0]
    ax.scatter(h1_e["logFC_4h"], h1_e["logFC_20h"], s=5, alpha=0.18, color=OI_GREY, rasterized=True, label="All expressed")
    ax.scatter(h1_i["logFC_4h"], h1_i["logFC_20h"], s=34, color=OI_VERM, edgecolor="white", lw=0.4, zorder=4, label="ISG17 (n=17)")
    ax.axhline(0, color="#CCCCCC", lw=0.7); ax.axvline(0, color="#CCCCCC", lw=0.7)
    ax.set_xlabel("HEK293 4 h IFN-α log2FC (−logFC_raw)")
    ax.set_ylabel("HEK293 20 h IFN-α log2FC (−logFC_raw)")
    r_i = res["H1"]["concordance_4h_vs_20h_ISG17"]["rho"]
    r_a = res["H1"]["concordance_4h_vs_20h_all_expr"]["rho"]
    ax.set_title(f"(a) H1 GSE267610\nISG17 ρ={r_i:.3f}, all ρ={r_a:.3f}")
    ax.set_xlim(-6, 12); ax.set_ylim(-6, 16)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    ax = axes[1]
    h2s = pd.read_csv(HERE / "wp3_1_h2_gse166877_scores.tsv", sep="\t")
    for cl, x0, col in [("HOS", 0, OI_BLUE), ("DBTRG", 1, OI_VERM)]:
        mk = h2s[(h2s["cell_line"] == cl) & (h2s["condition"] == "Mock")]["ISG17_mean_log2cpm"].to_numpy()
        ifn = h2s[(h2s["cell_line"] == cl) & (h2s["condition"] == "IFN")]["ISG17_mean_log2cpm"].to_numpy()
        ax.scatter(np.full(len(mk), x0 - 0.14), mk, color=col, alpha=0.7, s=34, marker="o", label=f"{cl} Mock" if x0 == 0 else f"{cl} Mock")
        ax.scatter(np.full(len(ifn), x0 + 0.14), ifn, color=col, s=40, marker="^", label=f"{cl} +IFN-α2b")
        ax.plot([x0 - 0.14, x0 + 0.14], [mk.mean(), ifn.mean()], color=col, lw=1.6)
        ax.text(x0, ifn.max() + 0.25, f"Δ={ifn.mean()-mk.mean():+.2f}", ha="center", fontsize=8.0, color=col, fontweight="bold")
    ax.set_xticks([0, 1])
    z_hos = res["H2"]["baseline_DELTA6_zmean"]["HOS_mean"]
    z_dbt = res["H2"]["baseline_DELTA6_zmean"]["DBTRG_mean"]
    ax.set_xticklabels([f"HOS\n(Δ6 z = {z_hos:+.2f})", f"DBTRG-05MG\n(Δ6 z = {z_dbt:+.2f})"])
    ax.set_ylabel("Mean ISG17 log2(CPM + 1)")
    ax.set_ylim(2.9, 9.9)
    ax.set_title("(b) H2 GSE166877 (n=2 lines, 12 reps)\nHigher level, smaller fold")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=6.6)

    ax = axes[2]
    ax.scatter(mp["mrna_log2FC"], mp["prot_log2FC"], s=8, alpha=0.25, color=OI_GREY, rasterized=True, label=f"Matched (n={len(mp)})")
    ax.scatter(mp_i["mrna_log2FC"], mp_i["prot_log2FC"], s=40, color=OI_GREEN, edgecolor="white", lw=0.4, zorder=4, label=f"ISG17 (n={len(mp_i)})")
    for _, r in mp_i.iterrows():
        if r["gene"] in ("MX1", "ISG15", "IFIT1", "IFIT3", "OAS1", "STAT1"):
            dx, dy = (0.12, 0.08) if r["gene"] != "IFIT3" else (-0.85, 0.22)
            ax.text(r["mrna_log2FC"] + dx, r["prot_log2FC"] + dy, r["gene"], fontsize=7.0, color="#111111")
    ax.axhline(0, color="#CCCCCC", lw=0.7); ax.axvline(0, color="#CCCCCC", lw=0.7)
    ax.set_xlabel("DBTRG-05MG mRNA log2FC (GSE166877)")
    ax.set_ylabel("DBTRG-05MG protein log2FC (PXD022868)")
    ra = res["H2"]["pxd022868_mrna_vs_protein_all"]["rho"]
    ri = res["H2"]["pxd022868_mrna_vs_protein_ISG17"]["rho"]
    ax.set_title(f"(c) PRIDE PXD022868 (0/4 receptors)\nAll ρ={ra:.3f}, ISG17 ρ={ri:.3f}")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)
    fig.suptitle("WP3.1 Layer-1 Multi-Omics: HEK293 Timecourse (H1), HOS/DBTRG (H2) & Real Proteome Validation", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp3_1_h1_h2_multiomics")

    # Fig 2: H3 GSE163949 (4 primary GBM lines, level vs fold)
    h3s = pd.read_csv(HERE / "wp3_1_h3_gse163949_scores.tsv", sep="\t")
    h3l = pd.read_csv(HERE / "wp3_1_h3_line_means.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.8))
    mk = h3s[h3s["cond"] == "Mock"].set_index(["line", "rep"])
    ifn = h3s[h3s["cond"] == "IFN"].set_index(["line", "rep"])
    both = mk[["DELTA6_zmean", "ISG17_raw"]].join(ifn[["ISG17_raw"]], lsuffix="_k", rsuffix="_a").reset_index()
    colors = {str(ln): c for ln, c in zip(sorted(h3l["line"].astype(str)), [OI_BLUE, OI_ORANGE, OI_GREEN, OI_VERM])}

    for ax, ycol_r, ycol_l, ylab, title, stat_d in [
        (axes[0], "ISG17_raw_a", "ISG17_IFN_raw", "Post-IFN ISG17 mean log2(CPM+1)",
         "(a) Post-IFN absolute level (n=4 lines)", res["H3"]["line_level_spearman_DELTA6_vs_ISG17_IFN_level"]),
        (axes[1], None, "ISG17_fold_raw", "IFN − Mock ISG17 Δ log2(CPM+1)",
         "(b) Fold induction (headroom compression)", res["H3"]["line_level_spearman_DELTA6_vs_ISG17_fold"]),
    ]:
        for ln in sorted(h3l["line"].astype(str)):
            sub = both[both["line"].astype(str) == ln]
            yr = sub[ycol_r] if ycol_r else (sub["ISG17_raw_a"] - sub["ISG17_raw_k"])
            ax.scatter(sub["DELTA6_zmean"], yr, color=colors[ln], alpha=0.45, s=26)
            lr = h3l[h3l["line"].astype(str) == ln].iloc[0]
            ax.scatter([lr["DELTA6_Mock_z"]], [lr[ycol_l]], color=colors[ln], s=95, edgecolor="black", lw=0.7, zorder=5, label=f"GBM {ln}")
            ax.text(lr["DELTA6_Mock_z"] + 0.05, lr[ycol_l] + 0.12, ln, fontsize=8.0, fontweight="bold")
        ax.set_xlabel("Baseline Mock DELTA6 z-mean")
        ax.set_ylabel(ylab)
        ax.set_title(f"{title}\nline ρ={stat_d['rho']:+.3f} (exact p={stat_d['p_exact_perm_two']:.3f})")
        ax.legend(loc="best", frameon=True, framealpha=0.92, fontsize=7.6)
    fig.suptitle("WP3.1 H3: Primary GBM Lines (GSE163949, 4 lines × 3 reps)", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp3_1_h3_primary_gbm")

    # Fig 3: H9 GSE330155 (17 minor subtypes, ceiling collapse t=0->t=2->t=6 & fold6 slope!)
    ct = pd.read_csv(HERE / "wp3_1_h9_gse330155_minor_ct_means.tsv", sep="\t")
    pair = pd.read_csv(HERE / "wp3_1_h9_gse330155_minor_paired.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 3.95))

    ax = axes[0]
    for _, r in ct.iterrows():
        c = OI_VERM if r["DELTA6_t0_z"] > 0.2 else (OI_BLUE if r["DELTA6_t0_z"] < -0.25 else OI_GREY)
        ax.plot([0, 2, 6], [r["ISG17_t0"], r["ISG17_t2"], r["ISG17_t6"]], color=c, alpha=0.78, lw=1.35)
    ax.set_xticks([0, 2, 6])
    ax.set_xticklabels(["t = 0\n(SD=0.43)", "t = 2\n(SD=0.38)", "t = 6\n(SD=0.27)"])
    ax.set_ylabel("Donor-mean ISG17 log2(CPM+1)")
    ax.set_title("(a) Plateau compression (17 subtypes)\nRed: high Δ6, Blue: low Δ6")

    ax = axes[1]
    for d, col in zip(["A", "B", "C", "E"], [OI_BLUE, OI_GREEN, OI_ORANGE, OI_PURPLE]):
        s = pair[pair["donor"] == d]
        ax.scatter(s["DELTA6_t0_z"], s["ISG17_t6"], s=18, alpha=0.35, color=col, label=f"Donor {d}")
    ax.scatter(ct["DELTA6_t0_z"], ct["ISG17_t6"], s=58, color="#111111", zorder=5, label="Subtype mean (n=17)")
    xs = np.linspace(ct["DELTA6_t0_z"].min(), ct["DELTA6_t0_z"].max(), 50)
    fe6 = res["H9"]["minor"]["donor_fe_slope_t6"]
    ax.plot(xs, fe6["intercept"] + fe6["slope"] * xs, color=OI_VERM, lw=1.6, ls="--")
    ax.set_xlabel("Baseline t=0 DELTA6 z-mean")
    ax.set_ylabel("Post-IFN-β t=6 ISG17 log2(CPM+1)")
    r6 = res["H9"]["minor"]["ct_mean_DELTA6_t0_vs_ISG17_t6"]
    ax.set_title(f"(b) Absolute level at t=6 (NULL)\nρ={r6['rho']:+.3f} (p={r6['p_two']:.3f}), slope={fe6['slope']:+.3f}")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)

    ax = axes[2]
    for d, col in zip(["A", "B", "C", "E"], [OI_BLUE, OI_GREEN, OI_ORANGE, OI_PURPLE]):
        s = pair[pair["donor"] == d]
        ax.scatter(s["DELTA6_t0_z"], s["ISG17_fold6"], s=18, alpha=0.35, color=col)
    ax.scatter(ct["DELTA6_t0_z"], ct["ISG17_fold6"], s=58, color="#111111", zorder=5)
    fef = res["H9"]["minor"]["donor_fe_slope_fold6"]
    ax.plot(xs, fef["intercept"] + fef["slope"] * xs, color=OI_VERM, lw=1.6, ls="-")
    ax.set_xlabel("Baseline t=0 DELTA6 z-mean")
    ax.set_ylabel("Fold induction ISG17 (t=6 − t=0)")
    rf = res["H9"]["minor"]["ct_mean_DELTA6_t0_vs_ISG17_fold6"]
    ax.set_title(f"(c) Fold induction (REVERSE/M2-like)\nρ={rf['rho']:+.3f} (p={rf['p_two']:.2e}), slope={fef['slope']:+.3f}")

    fig.suptitle("WP3.1 H9: Primary Human HAE ALI scRNA (GSE330155, 4 Donors × 17 Subtypes, Never Pooled as n=68)", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp3_1_h9_gse330155")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
