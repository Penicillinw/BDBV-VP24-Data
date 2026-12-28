#!/usr/bin/env python3
"""Supplementary Fig. S6 v2 (CHG-0063) — typography polish (log2 -> log₂, CD14+ -> CD14⁺).
Based on FigS1_tone_tracking.py (kept read-only; renumbered Figure_S5 -> Figure_S6 in CHG-0053).
Outputs exclusively to polish_fix_20261227/staging_chg0063/Supplementary_Figures/Figure_S6.{pdf,eps,png}.
"""
from __future__ import annotations

import csv
import json
import sys
from math import factorial
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(r"<WORKSPACE>")
WORK = ROOT / "_coord" / "round_SCIREP_20261220" / "polish_fix_20261227"
OUT_STG = Path(r"<WORKSPACE>\_coord\round_SCIREP_20261220\post_chg0078_fix_20261228\staging_chg0086\Supplementary_Figures")

sys.path.insert(0, str(ROOT / "_coord" / "round_SCIREP_20261220" / "figs" / "figures-4" / "figS4_work"))
sys.path.insert(0, str(ROOT / "_coord" / "round_CBAC_EPSFIX_20261206"))

import mpl_ps_type42_fix  # noqa: E402
mpl_ps_type42_fix.install()

import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 7,
    "axes.labelsize": 7.5,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
})

REF_WARM = "#F59790"
REF_COOL = "#9EAAD1"
INK_WARM = "#A63F2E"
INK_COOL = "#3F4E8C"
NEUTRAL_GREY = "#BDBDBD"

G6E = ROOT / "analysis" / "g6e_gse46599_20260926" / "g6e_results.json"
G327 = ROOT / "analysis" / "g6c_primary_immune_20260926" / "gse327707" / "sample_scores.tsv"
G327R = ROOT / "analysis" / "g6c_primary_immune_20260926" / "gse327707" / "g6c_gse327707_results.json"
G306 = ROOT / "analysis" / "g6c_primary_immune_20260926" / "gse306664" / "g6c_gse306664_results.json"


def load_g6e():
    d = json.loads(G6E.read_text(encoding="utf-8"))
    imm = [r for r in d["per_cell_type"] if r["kind"] == "immortalized"]
    pri = [r for r in d["per_cell_type"] if r["kind"] == "primary"]
    col = lambda rows, k: np.array([r[k] for r in rows], dtype=float)
    return {
        "base_i": col(imm, "ISG_baseline"),
        "level_i": col(imm, "ISG_IFN"),
        "ind_i": col(imm, "ISG_induction"),
        "base_p": col(pri, "ISG_baseline"),
        "level_p": col(pri, "ISG_IFN"),
        "ind_p": col(pri, "ISG_induction"),
    }


def load_monocytes():
    with G327.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by = {}
    for r in rows:
        if r["cell_type"] != "CD14":
            continue
        by.setdefault(r["donor"], {})[r["treatment"]] = float(r["isg"])
    base = np.array([v["Baseline"] for v in by.values()], dtype=float)
    ind = np.array([v["IFNa"] - v["Baseline"] for v in by.values()], dtype=float)
    level = np.array([v["IFNa"] for v in by.values()], dtype=float)
    d = json.loads(G306.read_text(encoding="utf-8"))
    mono = d["per_cell_type_ifna"]["Monocyte"]
    b2 = np.array(mono["baseline_isg"], dtype=float)
    i2 = np.array(mono["induction_isg"], dtype=float)
    rho1, _ = spearmanr(base, ind)
    rho2, _ = spearmanr(b2, i2)
    assert abs(rho2 + 1.0) < 1e-9
    p_c1 = 2.0 / factorial(len(base))
    p_c2 = 2.0 / factorial(len(b2))
    assert round(p_c1, 3) == 0.003 and round(p_c2, 3) == 0.017
    return {"b1": base, "i1": ind, "l1": level, "b2": b2, "i2": i2, "ceil": d["ceiling_check_ifna"]["Monocyte"]}


def main() -> int:
    g = load_g6e()
    m = load_monocytes()

    fig, axes = plt.subplots(2, 2, figsize=fs.figsize(170, 105))
    fig.subplots_adjust(left=0.085, right=0.975, wspace=0.34, hspace=0.52)

    # (a)
    ax = axes[0, 0]
    ax.plot(g["base_i"], g["level_i"], "o", ms=3.4, mfc=REF_WARM, mec=INK_WARM,
            mew=0.5, ls="none", label="Immortalised line (n = 9)")
    ax.plot(g["base_p"], g["level_p"], "o", ms=3.8, mfc="white", mec=REF_WARM,
            mew=0.9, ls="none", label="Primary cell (n = 2)")
    xs = np.linspace(g["base_i"].min() - 0.2, g["base_i"].max() + 0.2, 20)
    fit = np.polyfit(g["base_i"], g["level_i"], 1)
    ax.plot(xs, np.polyval(fit, xs), color=INK_WARM, lw=0.8, ls="--", zorder=1)
    ax.set_xlabel(r"Baseline ISG module ($\mathrm{log}_2$)")
    ax.set_ylabel(r"IFN-stimulated level ($\mathrm{log}_2$)")
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.2)
    fs.no_top_right(ax)
    fs.panel_label(ax, "a")

    # (b)
    ax = axes[0, 1]
    ax.plot(g["base_i"], g["ind_i"], "o", ms=3.4, mfc=REF_WARM, mec=INK_WARM, mew=0.5, ls="none")
    ax.plot(g["base_p"], g["ind_p"], "o", ms=3.8, mfc="white", mec=REF_WARM, mew=0.9, ls="none")
    ax.axhline(float(np.mean(g["ind_i"])), color=NEUTRAL_GREY, lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_ylim(1.6, 5.4)
    ax.set_xlabel(r"Baseline ISG module ($\mathrm{log}_2$)")
    ax.set_ylabel("Induction, IFN \u2212 baseline\n" + r"($\mathrm{log}_2$)")
    fs.no_top_right(ax)
    fs.panel_label(ax, "b")

    # (c)
    ax = axes[1, 0]
    ax.plot(m["b1"], m["i1"], "o", ms=3.8, mfc=REF_WARM, mec=INK_WARM, mew=0.5,
            ls="none", label=r"GSE327707 $\mathrm{CD14}^+$ monocytes (n = 6)")
    ax.plot(m["b2"], m["i2"], "s", ms=3.6, mfc="white", mec=REF_COOL, mew=0.9,
            ls="none", label="GSE306664 monocytes (n = 5)")
    ax.set_ylim(-3.7, 9.4)
    ax.set_xlabel(r"Baseline IFN tone ($\mathrm{log}_2$)")
    ax.set_ylabel(r"Additional response ($\mathrm{log}_2$)")
    ax.legend(loc="lower left", handletextpad=0.3, borderaxespad=0.2, labelspacing=0.25, fontsize=7.2)
    fs.no_top_right(ax)
    fs.panel_label(ax, "c")

    # (d)
    ax = axes[1, 1]
    labels = ["GSE327707", "GSE306664"]
    base_r = [float(m["b1"].max() - m["b1"].min()), float(m["ceil"]["baseline_range"])]
    post_r = [float(m["l1"].max() - m["l1"].min()), float(m["ceil"]["post_ifn_range"])]
    y = np.arange(2)
    h = 0.26
    ax.barh(y + h, base_r, height=2 * h, color=REF_COOL, edgecolor=INK_COOL, lw=0.5, label="Before IFN")
    ax.barh(y - h, post_r, height=2 * h, color=REF_WARM, edgecolor=INK_WARM, lw=0.5, label="After IFN")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel(r"Spread across donors ($\mathrm{log}_2$ units)")
    ax.set_xlim(0, max(base_r) * 1.32)
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.2)
    fs.no_top_right(ax)
    fs.panel_label(ax, "d")

    OUT_STG.mkdir(parents=True, exist_ok=True)
    stem = OUT_STG / "Figure_S6"
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.eps", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.png", dpi=720, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"[figS6_v2] exported: {stem}.{{pdf,eps,png}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
