#!/usr/bin/env python3
"""Supplementary Fig. S9 (SciRep v2 polish) —
  * fixes (c) labels −0.28/−0.27 colliding with the WT = 6.86 dashed line;
  * adds Welch-t 95% CI error bars + BH-adjusted q (m = 6 KOs vs WT) stars in (c)
    from the replicate-level wp3_2_gse312753_a549_samples.tsv;
  * adds slightly more breathing room between (a1) and (a2).
Outputs exclusively to staging/Supplementary_Figures/.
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
import scirep_figstyle as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

S.apply_style()

L1 = _SUB / "wp3_multivirus_validation/layer1_ifn_multiomics"
L2 = _SUB / "wp3_multivirus_validation/layer2_filovirus"
STATS_JSON = _FIG_IN / "stats_supplement_20261227.json"
STAGE_SI = _OUT_SI

FS_ANN, FS_LAB, FS_PANEL = 7.8, 8.2, 10.0


def main() -> int:
    h3s = pd.read_csv(L1 / "wp3_1_h3_gse163949_scores.tsv", sep="\t")
    h3l = pd.read_csv(L1 / "wp3_1_h3_line_means.tsv", sep="\t")
    runs = pd.read_csv(L1 / "wp3_1b_pxd022836_full_per_run_isg17.tsv", sep="\t")
    s4 = pd.read_csv(L2 / "wp3_2_s4_a549_crispr_ko.tsv", sep="\t")
    st_sup = json.loads(STATS_JSON.read_text(encoding="utf-8"))

    ko_stats = {r["genotype"]: r for r in st_sup["figS9c_ko_welch_did_bh6"]}
    wt_stat = st_sup["figS9c_wt"]

    ifn = h3s[h3s["cond"] == "IFN"].set_index(["line", "rep"])
    mck = h3s[h3s["cond"] == "Mock"].set_index(["line", "rep"])
    fold = (ifn["ISG17_raw"] - mck["ISG17_raw"]).rename("ISG17_fold_rep")
    med = runs.groupby(["line", "cond"])["per_run_isg17_median_log2pm"].median().unstack("cond").sort_index()
    ctrl_lowest = med["K"] < med[["A", "B"]].min(axis=1)
    s4s = s4.sort_values("delta_VP35m_minus_Mock", ascending=True).reset_index(drop=True)
    wt = float(s4s.loc[s4s["genotype"] == "WT", "delta_VP35m_minus_Mock"].iloc[0])

    W, H = 180.0, 116.0
    LAY = {"a1": (14, 68, 39, 39), "a2": (68, 68, 39, 39),
           "b": (132, 68, 44, 39), "c": (14, 7, 134, 44)}
    rect = lambda k: [LAY[k][0] / W, LAY[k][1] / H, LAY[k][2] / W, LAY[k][3] / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    axes = {k: fig.add_axes(rect(k)) for k in LAY}
    for a_ in axes.values():
        S.style_ax(a_)
    panel_at = lambda ax, l, k, tx, ty: S.panel_label(ax, l, x=(tx - LAY[k][0]) / LAY[k][2], y=(ty - LAY[k][1]) / LAY[k][3], fontsize=FS_PANEL)

    # (a)
    for k, col, lab in (
        ("a1", "ISG17_IFN_raw", "Post-IFN 17-ISG\n" r"($\mathrm{log}_2$ CPM + 1)"),
        ("a2", "ISG17_fold_raw", "17-ISG induction\n(IFN \u2212 Mock)"),
    ):
        a_ = axes[k]
        for _, rr in h3s.iterrows():
            y = (rr["ISG17_raw"] if k == "a1" else fold.get((rr["line"], rr["rep"]), np.nan)) if rr["cond"] == "IFN" else np.nan
            if np.isfinite(y):
                a_.scatter([rr["DELTA6_zmean"]], [y], s=13, color=S.NEUTRAL_LIGHT, lw=0.0, zorder=2)
        a_.scatter(h3l["DELTA6_Mock_z"], h3l[col], s=28,
                   color=S.PERI if k == "a1" else S.CYAN,
                   edgecolor=S.INK_PERI if k == "a1" else S.INK_CYAN, lw=0.55, zorder=5)
        for _, rr in h3l.iterrows():
            ln_s = str(rr["line"])
            dx, dy, ha = (0.14, 0.0, "left")
            if rr["DELTA6_Mock_z"] > 0.9:
                dx, dy, ha = (-0.14, 0.0, "right")
            elif ln_s == "4114":
                dx, dy, ha = (0.16, -0.14 if k == "a1" else 0.14, "left")
            elif ln_s == "4446":
                dx, dy, ha = (-0.14, 0.18 if k == "a1" else -0.18, "right")
            a_.annotate(ln_s, xy=(rr["DELTA6_Mock_z"], rr[col]),
                        xytext=(rr["DELTA6_Mock_z"] + dx, rr[col] + dy),
                        fontsize=FS_ANN, color=S.NEUTRAL_DARK, ha=ha, va="center")
        a_.set_xlabel("Baseline \u03946 z-score (Mock)", fontsize=FS_LAB)
        a_.set_ylabel(lab, fontsize=FS_LAB)
        a_.set_xlim(-1.55, 1.45)
    axes["a1"].set_ylim(6.0, 9.9)
    axes["a1"].set_yticks([6.5, 7.5, 8.5, 9.5])
    axes["a2"].set_ylim(0.2, 5.4)
    axes["a2"].set_yticks([1, 2, 3, 4, 5])
    panel_at(axes["a1"], "a", "a1", 4.5, 109.5)

    # (b) — keep exact existing non-significance row-flagging markers (*)
    ax_b = axes["b"]
    ys = np.arange(len(med))[::-1]
    for y, (line, row) in zip(ys, med.iterrows()):
        ax_b.plot([row["K"], row["A"]], [y, y], color=S.NEUTRAL_LIGHT, lw=1.0, zorder=1)
        ax_b.scatter([row["K"]], [y], s=24, marker="s", color=S.SKY, edgecolor=S.INK_SKY, lw=0.6, zorder=4)
        ax_b.scatter([row["A"]], [y], s=26, color=S.PERI, edgecolor=S.INK_PERI, lw=0.55, zorder=5)
        ax_b.scatter([row["B"]], [y], s=26, color=S.CORAL, edgecolor=S.INK_CORAL, lw=0.55, zorder=5)
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([f"GBM {ln}" + ("" if bool(ctrl_lowest.loc[ln]) else "*") for ln in med.index], fontsize=FS_ANN)
    ax_b.set_xlabel("Median 17-ISG per run", fontsize=FS_LAB)
    ax_b.set_xlim(5.6, 11.4)
    ax_b.set_ylim(-3.4, len(med) - 0.35)
    ax_b.set_xticks([6, 7, 8, 9, 10, 11])
    ax_b.legend(handles=[
        Line2D([], [], marker="s", ls="none", color=S.SKY, markeredgecolor=S.INK_SKY, ms=4.4, label="Control"),
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, ms=4.4, label="IFN-\u03b1"),
        Line2D([], [], marker="o", ls="none", color=S.CORAL, markeredgecolor=S.INK_CORAL, ms=4.4, label="IFN-\u03b2"),
    ], loc="lower left", frameon=False, fontsize=FS_ANN, handletextpad=0.35, borderpad=0.12,
        labelspacing=0.25, borderaxespad=0.2)
    panel_at(ax_b, "b", "b", 125.0, 109.5)

    # (c) — Welch 95% CI error bars + BH q (m = 6 KOs vs WT) badges strictly clear of WT = 6.86!
    ax_c = axes["c"]
    xs = np.arange(len(s4s))
    ax_c.axhline(wt, color=S.INK_PEACH, lw=0.9, ls="--", zorder=1)
    for x0, (_, rr) in zip(xs, s4s.iterrows()):
        g = str(rr["genotype"])
        val = float(rr["delta_VP35m_minus_Mock"])
        is_wt = g == "WT"
        fc, ec = (S.PEACH, S.INK_PEACH) if is_wt else (S.SKY, S.INK_SKY)
        ax_c.bar([x0], [val], width=0.58, color=fc, edgecolor=ec, lw=0.5, zorder=2)
        if is_wt:
            lo, hi = wt_stat["delta_ci95"]
            q_tag = ""
        else:
            info = ko_stats[g]
            lo, hi = info["delta_ci95"]
            qv = info["q_bh_6"]
            q_tag = "\n†" if qv < 0.05 else ""
        # Error bar: Welch 95% CI of VP35m - Mock mean difference
        ax_c.errorbar([x0], [val], yerr=[[val - lo], [hi - val]],
                      fmt="none", ecolor=S.NEUTRAL_DARK, elinewidth=0.9, capsize=2.6, capthick=0.85, zorder=5)
        # Put numeric difference cleanly ABOVE max(hi, wt) with white halo (zero overlap with WT line!)
        y_txt = max(hi, wt) + 0.30
        if g == "IDO1":
            y_txt = hi + 0.20
        txt_str = f"{rr['diff_vs_WT_delta']:+.2f}".replace("-", "\u2212") + q_tag
        ax_c.text(x0, y_txt, txt_str, ha="center", va="bottom", fontsize=7.0,
                  color=S.INK_PEACH if is_wt else (S.INK_PERI if q_tag else S.NEUTRAL_DARK),
                  fontweight="bold" if q_tag else "normal",
                  bbox=dict(facecolor="white", edgecolor="none", pad=0.4), zorder=6)
    ax_c.text(len(s4s) - 0.32, wt + 0.14, f"WT = {wt:.2f}", ha="left", va="bottom",
              fontsize=7.3, color=S.INK_PEACH,
              bbox=dict(facecolor="white", edgecolor="none", pad=0.35))
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels(s4s["genotype"], fontsize=FS_ANN)
    ax_c.set_xlim(-0.6, len(s4s) + 0.95)
    ax_c.set_ylim(0, 10.6)
    ax_c.set_yticks([0, 2, 4, 6, 8, 10])
    ax_c.set_xlabel("A549 CRISPR\u2013Cas9 knockout panel (24 hpi; † q < 0.05 vs WT)", fontsize=FS_LAB)
    ax_c.set_ylabel("17-ISG change (VP35m \u2212 mock)", fontsize=FS_LAB)
    panel_at(ax_c, "c", "c", 4.5, 52.5)

    paths = S.save_figure(fig, "Figure_S8", STAGE_SI, embed_dir=None)
    print("[S9_v2] exported:", paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
