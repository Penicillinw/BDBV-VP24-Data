#!/usr/bin/env python3
"""WP3.3 figures + unified m=9 Confirmatory Primary Family summary forest/table."""
from __future__ import annotations

import json
import pathlib

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = pathlib.Path(r"<WORKSPACE>")
HERE = pathlib.Path(__file__).resolve().parent
W31 = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"
W32 = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer2_filovirus"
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
    "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {name}.png/.pdf")


def main() -> int:
    r31 = json.loads((W31 / "wp3_1_results.json").read_text(encoding="utf-8"))
    r32 = json.loads((W32 / "wp3_2_results.json").read_text(encoding="utf-8"))
    r33 = json.loads((HERE / "wp3_3_results.json").read_text(encoding="utf-8"))

    # Fig 1: H6 (IAV NS1 gradient), H7 (scRNA cluster DELTA6 vs ISG15_nonD6 & PR8_frac), H8 (ORF6KO/Orf9bKO/Rux!)
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0))

    ax = axes[0]
    h6 = pd.read_csv(HERE / "wp3_3_h6_gse243730_bulk_scores.tsv", sep="\t")
    grps = [("Mock", "Mock"), ("IAV HD", "IAV\nWT"), ("30T", "NS1-\n30T"), ("dNS1 HD", "IAV\ndNS1"), ("IFN 12hrs", "IFN\n12h")]
    cols = [OI_GREY, OI_BLUE, OI_ORANGE, OI_VERM, OI_GREEN]
    for i, ((pref, lab), c) in enumerate(zip(grps, cols)):
        vals = h6[h6["sample"].str.startswith(pref)]["ISG17_raw"].to_numpy(float)
        ax.bar([i], [vals.mean()], color=c, width=0.6, alpha=0.88)
        ax.scatter(np.full(len(vals), i) + np.linspace(-0.12, 0.12, len(vals)), vals, color="#111111", s=20, zorder=5)
        ax.text(i, vals.max() + 0.25, f"{vals.mean():.2f}", ha="center", fontsize=7.6, fontweight="bold")
    ax.set_xticks(range(len(grps)))
    ax.set_xticklabels([g[1] for g in grps])
    ax.set_ylabel("Mean ISG17 log2(CPM+1)")
    ax.set_ylim(0, 12.6)
    jt = r33["H6"]["jonckheere_terpstra_WT_30T_dNS1"]
    ax.set_title(f"(a) H6 IAV NS1 gradient (NHBE)\nJT={jt['JT']:.0f}/{jt['JT_max']:.0f}, p={jt['p_two_perm']:.2e}")

    ax = axes[1]
    cl = pd.read_csv(HERE / "wp3_3_h7_scrna_clusters.tsv", sep="\t")
    sc_plot = ax.scatter(cl["DELTA6_z"], cl["ISG15_ND6_raw"], c=cl["mean_pr8_frac"] * 100, cmap="viridis_r",
                         s=cl["n_cells"] * 0.08 + 30, edgecolor="black", lw=0.6, zorder=4)
    for _, r in cl.iterrows():
        if r["cluster"] == "C1":
            dx, dy = -0.28, 0.12
        elif r["cluster"] == "C3":
            dx, dy = -0.30, -0.18
        elif r["cluster"] == "C7":
            dx, dy = 0.12, 0.11
        else:
            dx, dy = 0.09, 0.09
        ax.text(r["DELTA6_z"] + dx, r["ISG15_ND6_raw"] + dy, r["cluster"], fontsize=7.5, fontweight="bold")
    cb = fig.colorbar(sc_plot, ax=ax, shrink=0.78)
    cb.set_label("Mean PR8 viral RNA (%)")
    r_no4 = float(spearmanr(cl[cl["cluster"] != "C4"]["DELTA6_z"], cl[cl["cluster"] != "C4"]["ISG15_ND6_raw"]).statistic)
    ax.set_xlabel("Cluster DELTA6 z-mean")
    ax.set_ylabel("Cluster ISG15 (non-Δ6) log2(CPM+1)")
    ax.set_xlim(-2.05, 1.55); ax.set_ylim(5.5, 8.35)
    ax.set_title(f"(b) H7 scRNA (10,342 cells, k=8)\nAll ρ={r33['H7']['DELTA6_vs_ISG15_nonD6']['rho']:+.2f}; excl. C4 ρ={r_no4:+.2f}")

    ax = axes[2]
    h8 = pd.read_csv(HERE / "wp3_3_h8_gse213759_scores.tsv", sep="\t")
    h8_grps = [
        ("UK5-Calu3-Mock-24h", "Mock", OI_GREY),
        ("UK5-Calu3-AlphaWT-24h", "α-WT", OI_BLUE),
        ("UK5-Calu3-AlphaOrf9bKO-24h", "α-Orf9b\nKO", OI_ORANGE),
        ("UK5-Calu3-AlphaOrf6KO-24h", "α-Orf6\nKO", OI_VERM),
        ("UK5-Calu3-AlphaAplusRux-24h", "α+Rux", OI_PURPLE),
        ("UK5-Calu3-Delta2A-24h", "δ-WT", OI_BLUE),
        ("UK5-Calu3-Delta2AplusRux-24h", "δ+Rux", OI_PURPLE),
        ("UK5-Calu3-PolyIC-24h", "PolyIC", OI_GREEN),
    ]
    for i, (gk, lab, c) in enumerate(h8_grps):
        vals = h8[h8["group"] == gk]["ISG17_raw"].to_numpy(float)
        ax.bar([i], [vals.mean()], color=c, width=0.62, alpha=0.88)
        ax.scatter(np.full(len(vals), i) + np.linspace(-0.12, 0.12, len(vals)), vals, color="#111111", s=16, zorder=5)
        ax.text(i, vals.max() + 0.18, f"{vals.mean():.1f}", ha="center", fontsize=6.9, fontweight="bold")
    ax.set_xticks(range(len(h8_grps)))
    ax.set_xticklabels([g[1] for g in h8_grps], fontsize=7.0)
    ax.set_ylabel("Mean ISG17 log2(CPM+1)")
    ax.set_ylim(0, 10.1)
    c6 = r33["H8"]["contrasts"]["Orf6KO_vs_WT_24h"]
    c9 = r33["H8"]["contrasts"]["Orf9bKO_vs_WT_24h"]
    ax.set_title(f"(c) H8 SARS-CoV-2 Calu3 (24 h)\nOrf6KO {c6['diff_a_minus_b']:+.2f}*, Orf9bKO {c9['diff_a_minus_b']:+.2f} NS")

    fig.suptitle("WP3.3 Layer-3 Convergent Antagonists: IAV NS1 & SARS-CoV-2 ORF6/Ruxolitinib (Not BDBV VP24)", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp3_3_crossvirus")

    # Unified m=9 Confirmatory Primary Family Table (two-sided p + BH-FDR across testable hypotheses!)
    m9_rows = [
        {"ID": "H1", "Layer": "L1", "Dataset": "GSE267610 + PMC12136899", "Endpoint": "mRNA 20h->4h ISG17 (prot mmc8 gated)", "Effect": f"ISG17 4v20 ρ={r31['H1']['concordance_4h_vs_20h_ISG17']['rho']:+.3f} (prot blocked)", "Expected": "ρ > 0", "p_two": np.nan, "Outcome": "ACCESS_BLOCKED_PROT (mRNA PASS)"},
        {"ID": "H2", "Layer": "L1", "Dataset": "GSE166877 + PXD022868", "Endpoint": "HOS vs DBTRG ISG17 level (n=2 lines)", "Effect": f"Δlevel={r31['H2']['ISG17_raw_log2cpm']['post_IFN_diff_DBTRG_minus_HOS']:+.3f}; prot ρ={r31['H2']['pxd022868_mrna_vs_protein_ISG17']['rho']:+.3f}", "Expected": "same_dir (+)", "p_two": np.nan, "Outcome": "DIRECTION_MATCH_LEVEL (fold -0.27)"},
        {"ID": "H3", "Layer": "L1", "Dataset": "GSE163949 (4 GBM lines)", "Endpoint": "Baseline Δ6 -> post-IFN ISG17 level", "Effect": f"ρ_lvl={r31['H3']['line_level_spearman_DELTA6_vs_ISG17_IFN_level']['rho']:+.3f} (fold {r31['H3']['line_level_spearman_DELTA6_vs_ISG17_fold']['rho']:+.3f})", "Expected": "ρ > 0", "p_two": float(r31["H3"]["line_level_spearman_DELTA6_vs_ISG17_IFN_level"]["p_exact_perm_two"]), "Outcome": "NULL (underpowered n=4)"},
        {"ID": "H4", "Layer": "L2", "Dataset": "GSE312754 (3 MDDC donors)", "Endpoint": "24hpi VP35m - WT ISG17 (paired)", "Effect": f"Δ={r32['H4']['24hpi']['mean_delta_VP35m_minus_WT']:+.3f} [{r32['H4']['24hpi']['ci95_t'][0]:+.2f},{r32['H4']['24hpi']['ci95_t'][1]:+.2f}]", "Expected": "Δ > 0", "p_two": float(r32["H4"]["24hpi"]["p_two_paired_t"]), "Outcome": "CONFIRMED_M1_PREMISE"},
        {"ID": "H5", "Layer": "L2", "Dataset": "GSE312754 vs GSE312753", "Endpoint": "DID (VP35m-WT) MDDC - A549 (24hpi)", "Effect": f"DID={r32['H5']['DID_VP35m_minus_WT']:+.3f} (z_DID={r32['H5']['DID_z_standardized']:+.3f})", "Expected": "M1: DID > 0", "p_two": float(r32["H5"]["p_two_DID"]), "Outcome": "REVERSE_M2_HEADROOM"},
        {"ID": "H6", "Layer": "L3", "Dataset": "GSE243730 bulk (NHBE)", "Endpoint": "JT trend WT < 30T < dNS1 (ISG17)", "Effect": f"JT=48/48, z={r33['H6']['jonckheere_terpstra_WT_30T_dNS1']['z_JT']:+.3f}", "Expected": "ascending (+)", "p_two": float(r33["H6"]["jonckheere_terpstra_WT_30T_dNS1"]["p_two_perm"]), "Outcome": "CONFIRMED_GRADIENT"},
        {"ID": "H7", "Layer": "L3", "Dataset": "GSE243730 scRNA (k=8)", "Endpoint": "Cluster Δ6 vs ISG15_nonD6 (PR8 conf.)", "Effect": f"ρ={r33['H7']['DELTA6_vs_ISG15_nonD6']['rho']:+.3f} (excl. C4 {r_no4:+.3f})", "Expected": "ρ > 0", "p_two": float(r33["H7"]["DELTA6_vs_ISG15_nonD6"]["p_two"]), "Outcome": "CONFIRMED_W_VIRAL_CONFOUND"},
        {"ID": "H8", "Layer": "L3", "Dataset": "GSE213759 (UK5 Calu3)", "Endpoint": "24h AlphaOrf6KO - AlphaWT (ISG17)", "Effect": f"Δ={r33['H8']['contrasts']['Orf6KO_vs_WT_24h']['diff_a_minus_b']:+.3f} (Rux {r33['H8']['contrasts']['AlphaRux_vs_Alpha_24h']['diff_a_minus_b']:+.2f})", "Expected": "Orf6KO > WT", "p_two": float(r33["H8"]["contrasts"]["Orf6KO_vs_WT_24h"]["p_two_welch"]), "Outcome": "CONFIRMED_PATHWAY_SPEC"},
        {"ID": "H9", "Layer": "L1", "Dataset": "GSE330155 (4 HAE donors)", "Endpoint": "t=0 Δ6 -> t=6 ISG17 level (n=17)", "Effect": f"ρ_lvl={r31['H9']['minor']['ct_mean_DELTA6_t0_vs_ISG17_t6']['rho']:+.3f} (fold {r31['H9']['minor']['ct_mean_DELTA6_t0_vs_ISG17_fold6']['rho']:+.3f})", "Expected": "ρ > 0", "p_two": float(r31["H9"]["minor"]["ct_mean_DELTA6_t0_vs_ISG17_t6"]["p_two"]), "Outcome": "NULL_LEVEL_REVERSE_FOLD_M2"},
    ]
    mdf = pd.DataFrame(m9_rows)
    valid = mdf["p_two"].notna()
    _, q_m7, _, _ = multipletests(mdf.loc[valid, "p_two"].to_numpy(float), method="fdr_bh")
    mdf["q_BH_m7"] = np.nan
    mdf.loc[valid, "q_BH_m7"] = q_m7
    # Also conservative m=9 denominator (fill 2 non-computed p's as 1.0 solely for upper-bound sensitivity)
    p_m9 = mdf["p_two"].fillna(1.0).to_numpy(float)
    _, q_m9, _, _ = multipletests(p_m9, method="fdr_bh")
    mdf["q_BH_m9_conservative"] = q_m9
    mdf.to_csv(HERE / "wp3_m9_confirmatory_master_table.tsv", sep="\t", index=False, float_format="%.5g")
    (HERE / "wp3_m9_confirmatory_master_table.json").write_text(json.dumps(mdf.to_dict(orient="records"), ensure_ascii=False, indent=2), encoding="utf-8")
    print("\n=== UNIFIED m=9 CONFIRMATORY PRIMARY FAMILY TABLE ===")
    print(mdf[["ID", "Layer", "Effect", "p_two", "q_BH_m7", "q_BH_m9_conservative", "Outcome"]].to_string(index=False))

    # Fig 2: Visual summary scorecard of m=9 (p-values -log10(q_BH_m9) colored by outcome!)
    sub = mdf[valid].copy().reset_index(drop=True)
    sub["neglog_q"] = -np.log10(sub["q_BH_m9_conservative"].clip(lower=1e-6))
    cmap_o = {
        "CONFIRMED_M1_PREMISE": OI_GREEN,
        "CONFIRMED_GRADIENT": OI_GREEN,
        "CONFIRMED_W_VIRAL_CONFOUND": OI_ORANGE,
        "CONFIRMED_PATHWAY_SPEC": OI_GREEN,
        "REVERSE_M2_HEADROOM": OI_VERM,
        "NULL (underpowered n=4)": OI_GREY,
        "NULL_LEVEL_REVERSE_FOLD_M2": OI_VERM,
    }
    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    y = np.arange(len(sub))
    bars = ax.barh(y, sub["neglog_q"], color=[cmap_o.get(o, OI_BLUE) for o in sub["Outcome"]], height=0.62)
    ax.axvline(-np.log10(0.05), color="#111111", ls="--", lw=1.0, label="BH-FDR q = 0.05")
    for i, r in sub.iterrows():
        ax.text(r["neglog_q"] + 0.06, i, f"q={r['q_BH_m9_conservative']:.3g}  |  {r['Outcome']}", va="center",
                fontsize=7.6, bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.94), zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['ID']} ({r['Layer']}): {r['Dataset']}" for _, r in sub.iterrows()])
    ax.set_xlim(0, 4.9)
    ax.set_xlabel("−log10(BH-FDR q, conservative m=9 family)")
    ax.set_title("WP3 Preregistered m=9 Summary (Green: Confirmed, Orange: Confounded, Vermilion: M2/Reverse, Grey: Null)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    fig.tight_layout()
    save(fig, "fig_wp3_m9_summary_scorecard")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
