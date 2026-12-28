#!/usr/bin/env python3
"""WP3.1b (v2) figure: ISG17 induction per primary GBM line, all 120 PXD022836 runs.

Reads only the v2 artefacts (no hard-coded statistics):
    wp3_1b_pxd022836_full_contrasts.tsv
    wp3_1b_pxd022836_full_label_audit.tsv
Writes figures/fig_wp3_1b_pxd022836_8lines_isg17.{png,pdf} at 300 dpi.

Run:  python wp3_1b_pxd022836_fig_isg17.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

C_A = "#0072B2"   # Okabe-Ito blue  -> IFN-alpha vs control
C_B = "#D55E00"   # Okabe-Ito vermillion -> IFN-beta vs control
C_ANOM = "#999999"

matplotlib.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.7,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})


def main() -> int:
    con = pd.read_csv(HERE / "wp3_1b_pxd022836_full_contrasts.tsv", sep="\t")
    lab = pd.read_csv(HERE / "wp3_1b_pxd022836_full_label_audit.tsv", sep="\t")
    f = con[(con["isg_definition"] == "ISG17_frozen") & (con["contrast"].isin(["A_vs_K", "B_vs_K"]))]
    wide = f.pivot_table(index="line", columns="contrast", values="isg_median_log2fc").reset_index()
    wide["line"] = wide["line"].astype(str)
    m = lab.copy()
    m["line"] = m["line"].astype(str)
    m = m.merge(wide, on="line", how="left")
    m["n_txt"] = m.apply(lambda r: f"{int(r.n_runs_A)}/{int(r.n_runs_B)}/{int(r.n_runs_K)}", axis=1)
    m["anom"] = (m["control_is_lowest_ISG"] == False)  # noqa: E712
    normal = m[~m["anom"]].sort_values("A_vs_K", ascending=False)
    anom = m[m["anom"]].sort_values("A_vs_K", ascending=False)
    order = pd.concat([normal, anom], ignore_index=True)

    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    ys = list(range(len(order)))
    for y, r in zip(ys, order.itertuples()):
        ax.plot([r.A_vs_K, r.B_vs_K], [y, y], color=C_ANOM, lw=1.0, zorder=1)
    ax.scatter(order["A_vs_K"], ys, s=46, marker="o", color=C_A, zorder=3,
               label="IFN-$\\alpha$ vs control (A vs K)")
    ax.scatter(order["B_vs_K"], ys, s=52, marker="v", color=C_B, zorder=3,
               label="IFN-$\\beta$ vs control (B vs K)")
    ax.axvline(0.0, color="black", lw=0.8, ls="--", zorder=0)
    ax.set_yticks(ys)
    ax.set_yticklabels([f"GBM {r.line}  ({r.n_txt})" for r in order.itertuples()])
    ax.set_xlabel("median log2 fold-change of detected ISG17 (frozen 17-gene set), as-deposited labels")
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.invert_yaxis()

    xmin = float(min(order["A_vs_K"].min(), order["B_vs_K"].min()))
    xmax = float(max(order["A_vs_K"].max(), order["B_vs_K"].max()))
    span = xmax - xmin
    ax.set_xlim(xmin - 0.06 * span, xmax + 0.62 * span)
    if anom.shape[0]:
        y_sep = len(normal) - 0.5
        ax.axhline(y_sep, color=C_ANOM, lw=0.6, ls=":")
        notes = {
            "3821": ("deposited control arm is NOT the lowest;\n"
                     "PRIDE sample-ID metadata flags K$\\leftrightarrow$B"),
            "5522": ("deposited control arm is NOT the lowest;\n"
                     "depositor metadata agrees with file names (unresolved)"),
        }
        for y, r in zip(ys, order.itertuples()):
            if r.anom:
                ax.annotate(notes.get(str(r.line), "control arm is NOT lowest"),
                            xy=(xmax + 0.05 * span, y), va="center", ha="left",
                            fontsize=6.5, color="#333333")
    ax.set_title("ISG17 protein induction per primary GBM line (PXD022836, 120 LFQ runs, 8 lines "
                 "$\\times$ A/B/K)", fontsize=9.0, loc="left", pad=8)
    leg = ax.legend(loc="center right", fontsize=7.2, handletextpad=0.5, borderaxespad=0.2,
                    frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    leg.set_zorder(6)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    meta = {"png": {"Software": None}, "pdf": {"CreationDate": None, "ModDate": None}}
    for ext in ("png", "pdf"):
        out = FIG_DIR / f"fig_wp3_1b_pxd022836_8lines_isg17.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight", metadata=meta[ext])
        print("wrote", out, out.stat().st_size, "bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
