#!/usr/bin/env python3
"""WP3.2 publication figures (2 PNG 300 dpi + PDF, Okabe-Ito palette, >=8 pt)."""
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


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] {name}.png/.pdf")


def main() -> int:
    res = json.loads((HERE / "wp3_2_results.json").read_text(encoding="utf-8"))
    mbio = pd.read_csv(HERE / "wp3_2_gse312754_mddc_donor_means.tsv", sep="\t")
    a549 = pd.read_csv(HERE / "wp3_2_gse312753_a549_samples.tsv", sep="\t")
    s4 = pd.read_csv(HERE / "wp3_2_s4_a549_crispr_ko.tsv", sep="\t")

    # Fig 1: H4 (MDDC 8 & 24hpi) + H5 (MDDC vs A549 WT level vs VP35m-WT penalty!)
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.9))

    ax = axes[0]
    for d, col, mk in zip(["Donor1", "Donor2", "Donor3"], [OI_BLUE, OI_GREEN, OI_ORANGE], ["o", "s", "^"]):
        s8 = mbio[(mbio["donor"] == d) & (mbio["time"] == "8hpi")].set_index("cond").reindex(["Mock", "WT", "VP35m"])
        s24 = mbio[(mbio["donor"] == d) & (mbio["time"] == "24hpi")].set_index(["cond"]).reindex(["Mock", "WT", "VP35m"])
        ax.plot([0, 1, 2], s8["ISG17_raw"], color=col, ls="--", marker=mk, alpha=0.55, lw=1.2)
        ax.plot([0, 1, 2], s24["ISG17_raw"], color=col, ls="-", marker=mk, lw=1.7, label=f"{d} (24h solid / 8h dashed)")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Mock", "EBOV\n(WT)", "EBOV/\nVP35m"])
    ax.set_ylabel("Mean ISG17 log2(CPM+1)")
    ax.set_title(f"(a) H4 MDDC (GSE312754, n=3 donors)\n24h Δ={res['H4']['24hpi']['mean_delta_VP35m_minus_WT']:+.2f}, p={res['H4']['24hpi']['p_two_paired_t']:.2e}")
    ax.set_ylim(3.2, 11.2)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    ax = axes[1]
    conds = ["Mock", "WT", "VP35m"]
    m24 = mbio[mbio["time"] == "24hpi"]
    awt = a549[a549["genotype"] == "WT"]
    for label, df, xoff, col in [("MDDC (Δ6=5.06)", m24, -0.15, OI_VERM), ("A549 WT (Δ6=3.09)", awt, 0.15, OI_BLUE)]:
        means = [df[df["cond"] == c]["ISG17_raw"].mean() for c in conds]
        sds = [df[df["cond"] == c]["ISG17_raw"].std(ddof=1) for c in conds]
        ax.errorbar(np.arange(3) + xoff, means, yerr=sds, fmt="o-", color=col, lw=1.7, ms=6, capsize=3, label=label)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Mock", "EBOV\n(WT)", "EBOV/\nVP35m"])
    ax.set_ylabel("Mean ISG17 log2(CPM+1)")
    ax.set_title("(b) H5 Ceiling vs Floor (24 hpi)\nMDDC ceiling 10.02 > A549 8.48")
    ax.set_ylim(0.5, 11.5)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    ax = axes[2]
    m_piv = m24.pivot(index="donor", columns="cond", values="ISG17_raw")
    m_deltas = (m_piv["VP35m"] - m_piv["WT"]).to_numpy()
    a_d = float(awt[awt["cond"] == "VP35m"]["ISG17_raw"].mean() - awt[awt["cond"] == "WT"]["ISG17_raw"].mean())
    bars = ax.bar([0, 1], [m_deltas.mean(), a_d], color=[OI_VERM, OI_BLUE], width=0.58)
    ax.scatter(np.full(len(m_deltas), 0.0) + np.array([-0.08, 0.0, 0.08]), m_deltas, color="#111111", s=26, zorder=5)
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.18, f"{b.get_height():+.2f}", ha="center", fontweight="bold", fontsize=8.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["MDDC\n(High Δ6, n=3 donors)", "A549 WT\n(Low Δ6, n=3/3 reps)"])
    ax.set_ylabel("Penalty ΔISG17 = VP35m − WT")
    ax.set_ylim(0, 8.6)
    ax.set_title(f"(c) H5 DID = {res['H5']['DID_VP35m_minus_WT']:+.2f} (p={res['H5']['p_two_DID']:.2e})\nM2/headroom-like (z_DID={res['H5']['DID_z_standardized']:+.2f})")
    fig.suptitle("WP3.2 Layer-2 Filovirus VP35m Antagonism Loss (Note: VP35 IID ≠ BDBV VP24)", y=1.02, fontsize=10.0, fontweight="bold")
    fig.tight_layout()
    save(fig, "fig_wp3_2_h4_h5_filovirus")

    # Fig 2: S4 A549 6 CRISPR KOs exploratory
    s4s = s4.sort_values("delta_VP35m_minus_Mock", ascending=True).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.8, 3.8))
    cols = [OI_VERM if g == "WT" else OI_BLUE for g in s4s["genotype"]]
    y = np.arange(len(s4s))
    ax.barh(y, s4s["delta_VP35m_minus_Mock"], color=cols, height=0.62)
    wt_val = float(s4s.loc[s4s["genotype"] == "WT", "delta_VP35m_minus_Mock"].iloc[0])
    ax.axvline(wt_val, color=OI_VERM, ls="--", lw=1.0, label=f"WT = {wt_val:.2f}")
    for i, r in s4s.iterrows():
        ax.text(r["delta_VP35m_minus_Mock"] + 0.06, i, f"{r['delta_VP35m_minus_Mock']:.2f} ({r['diff_vs_WT_delta']:+.2f})", va="center", fontsize=8.0)
    ax.set_yticks(y); ax.set_yticklabels(s4s["genotype"])
    ax.set_xlim(0, 9.0)
    ax.set_xlabel("ISG17 Δ(VP35m − Mock) log2(CPM+1)")
    ax.set_title("WP3.2 Exploratory S4: A549 CRISPR-Cas9 KO Panel (GSE312753, 24 hpi)")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.01), frameon=True, framealpha=0.95)
    fig.tight_layout()
    save(fig, "fig_wp3_2_s4_crispr_ko")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
