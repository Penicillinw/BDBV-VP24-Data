#!/usr/bin/env python3
"""WP4.1 & WP4.2 publication figures (2 PNG 300 dpi + PDF, Okabe-Ito palette, >=8 pt)."""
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
    r41 = json.loads((HERE / "wp4_1_results.json").read_text(encoding="utf-8"))
    asr = pd.read_csv(HERE / "wp4_1_marginal_asr_focal_sites.tsv", sep="\t")
    f42 = pd.read_csv(HERE / "wp4_2_focal_sites_geometry.tsv", sep="\t")
    c16 = pd.read_csv(HERE / "wp4_2_16_combo_compatibility.tsv", sep="\t")

    # Fig 1: WP4.1 6-species ML topology likelihoods + marginal ASR posterior heatmap at S83/Q135/H140/A141/R184
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.85), gridspec_kw={"width_ratios": [1.05, 1.15]})
    ax = axes[0]
    topos = sorted(r41["ml_and_asr"]["all_topologies"], key=lambda x: x["AIC"], reverse=True)
    daic = [t["AIC"] - min(x["AIC"] for x in topos) for t in topos]
    labels = [t["name"].replace("_", " ").replace("T1 ", "T1: ").replace("T2 ", "T2: ").replace("T3 ", "T3: ").replace("T4 ", "T4: ").replace("T5 ", "T5: ") for t in topos]
    cols = [OI_VERM if d == 0 else OI_BLUE for d in daic]
    y = np.arange(len(topos))
    ax.barh(y, daic, color=cols, height=0.6)
    for i, d in enumerate(daic):
        ax.text(d + 1.2, i, f"ΔAIC={d:.1f}", va="center", fontsize=7.6)
    ax.set_yticks(y); ax.set_yticklabels([l.replace("((BDBV,TAFV),EBOV) ", "((B,T),E)|").replace("((BDBV,EBOV),TAFV) ", "((B,E),T)|").replace("((TAFV,EBOV),BDBV) ", "((T,E),B)|").replace("SUDV", "S").replace("RESTV", "R").replace("BOMV", "Bo") for l in labels], fontsize=7.6)
    ax.set_xlim(0, max(daic) * 1.28)
    ax.set_xlabel("ΔAIC vs best ML tree (T1)")
    ax.set_title("(a) 6-species VP24 ML topologies\n(BDBV,TAFV boot=99.6%; B=1,000)")

    ax = axes[1]
    sites = asr["site_1based"].tolist()
    node_cols = ["ASR_N_BTE_P", "ASR_N_BT_P"]
    mat = np.array([
        [1.0, 1.0, 1.0, 1.0, 1.0],  # EBOV (obs)
        asr["ASR_N_BTE_P"].to_numpy(float),
        asr["ASR_N_BT_P"].to_numpy(float),
        [1.0, 1.0, 1.0, 1.0, 1.0],  # BDBV (obs)
    ])
    aa_txt = [
        asr["EBOV"].tolist(),
        asr["ASR_N_BTE_MAP"].tolist(),
        asr["ASR_N_BT_MAP"].tolist(),
        asr["BDBV"].tolist(),
    ]
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0.35, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(sites)))
    ax.set_xticklabels([f"pos {s}" for s in sites])
    ax.set_yticks(range(4))
    ax.set_yticklabels(["EBOV (obs)", "Anc(BDBV,TAFV,EBOV)", "Anc(BDBV,TAFV)", "BDBV (obs, 32/32)"])
    for i in range(4):
        for j in range(len(sites)):
            p = mat[i, j]
            lab = f"{aa_txt[i][j]}" if i in (0, 3) else f"{aa_txt[i][j]}\n({p:.2f})"
            ax.text(j, i, lab, ha="center", va="center", color="white" if p > 0.72 else "#111111", fontsize=8.0, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, shrink=0.84)
    cbar.set_label("Marginal ASR posterior P(MAP)")
    ax.set_title("(b) Two-step origin of S83/Q135/H140/A141\n(N135Q & V141A stem -> P83S & Q140H BDBV)")
    fig.suptitle("WP4.1 Orthoebolavirus VP24 ML Phylogeny & Marginal Ancestral State Reconstruction", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp4_1_ml_asr")

    # Fig 2: WP4.2 4U2X 3-copy distance footprint + 2^4=16 combinatorial ΔVol / contact map
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.85))
    ax = axes[0]
    x = np.arange(len(f42))
    c_bar = [OI_VERM if r["dist_min_A"] <= 4.5 else (OI_ORANGE if r["dist_min_A"] <= 5.0 else OI_BLUE) for _, r in f42.iterrows()]
    ax.bar(x, f42["dist_mean_3copies_A"], color=c_bar, width=0.6)
    ax.errorbar(x, f42["dist_mean_3copies_A"],
                yerr=[f42["dist_mean_3copies_A"] - f42["dist_min_A"], f42["dist_max_A"] - f42["dist_mean_3copies_A"]],
                fmt="none", ecolor="#111111", capsize=3, lw=1.1)
    ax.axhline(4.5, color="#111111", ls="--", lw=0.9, label="Direct contact (4.5 Å)")
    for i, r in f42.iterrows():
        ytxt = max(r["dist_max_A"] + 0.35, 4.78) if i in (1, 2, 3, 4) else r["dist_max_A"] + 0.35
        ax.text(i, ytxt, f"{r['dist_mean_3copies_A']:.2f} Å\n({r['nearest_KPNA5_aa']}{int(r['nearest_KPNA5_pos'])})", ha="center", va="bottom", fontsize=6.9)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['EBOV_aa']}{int(r['vp24_pos'])}{r['BDBV_aa']}" + ("*" if r["in_4site_config"] else "") for _, r in f42.iterrows()])
    ax.set_ylim(0, 14.2)
    ax.set_ylabel("Min heavy-atom distance to KPNA5 (Å)")
    ax.set_title("(a) 4U2X 3-copy geometry (* = 4-site config)\n23/23 direct contacts conserved in KPNA1/5/6")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    ax = axes[1]
    sc = ax.scatter(c16["sum_abs_dVol_A3"], c16["net_dCharge"], c=c16["n_contact_le5A_mut"], cmap="viridis", vmin=-0.5, vmax=3.5, s=72, edgecolor="black", lw=0.6, zorder=4)
    for _, r in c16.iterrows():
        if r["note"] == "EBOV_ref":
            ax.annotate(f"{r['haplotype']} (EBOV ref)", (r["sum_abs_dVol_A3"], r["net_dCharge"]),
                        xytext=(14, -22), textcoords="offset points", fontsize=7.3, fontweight="bold",
                        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8))
        elif r["note"] == "BDBV_natural":
            ax.annotate(f"{r['haplotype']} (BDBV nat.)", (r["sum_abs_dVol_A3"], r["net_dCharge"]),
                        xytext=(-92, 22), textcoords="offset points", fontsize=7.3, fontweight="bold",
                        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8))
    cb = fig.colorbar(sc, ax=ax, shrink=0.82, ticks=[0, 1, 2, 3])
    cb.set_label("# Contact-site substitutions (≤5 Å)")
    ax.set_xlim(-8, 136); ax.set_ylim(-1.10, 0.22)
    ax.set_xlabel("Cumulative |Δside-chain volume| vs EBOV (Å³)")
    ax.set_ylabel("Cumulative Δnet charge vs EBOV (pH 7.4)")
    ax.set_title("(b) 2⁴ = 16 P83S/N135Q/R140H/V141A haplotypes\n(Physicochemical/BLOSUM62; no ESM-2 installed)")
    fig.suptitle("WP4.2 Crystal 4U2X Interface Geometry, KPNA1/5/6 Conservation & 2⁴ Combinatorial Map", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp4_2_4u2x_interface")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
