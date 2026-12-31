#!/usr/bin/env python3
"""Fig. 6 v9 (CHG-0061) — adds matched vehicle-control bar Alpha A (UK5-Calu3-AlphaA-24h) to panel (c3) with bracket Alpha A vs Alpha+Rux (***).
Changes vs fig6_v6.py (kept read-only):
  - (a2) Legend expanded cleanly from "D1  D2  D3" to "Donor 1 / Donor 2 / Donor 3".
  - (c2) Added clear biological context title "NHBE basal subclusters (C0–C7)" and
         explicit extreme cluster tags "C6 (Δ6-hi)" & "C4 (viral-hi, 98.5%+)".
  - All pure-white backgrounds, aligned scatter/error bars, and statistical markers kept.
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
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as t_dist

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import scirep_figstyle as S

S.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

L2 = _SUB / "wp3_multivirus_validation/layer2_filovirus"
L3 = _SUB / "wp3_multivirus_validation/layer3_crossvirus"
STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"

FS_ANN, FS_LAB, FS_PANEL, LW_THIN = 7.6, 8.1, 10.0, 0.78
SUP_TRANS = str.maketrans("-0123456789", "\u2212\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")


def tint(hex_col: str, alpha: float) -> str:
    r = int(hex_col[1:3], 16)
    g = int(hex_col[3:5], 16)
    b = int(hex_col[5:7], 16)
    return "#{:02X}{:02X}{:02X}".format(
        round(r * alpha + 255 * (1.0 - alpha)),
        round(g * alpha + 255 * (1.0 - alpha)),
        round(b * alpha + 255 * (1.0 - alpha)),
    )


def fmt_p_sci(p: float) -> str:
    if p >= 0.9995:
        return "1.000"
    if p >= 0.1:
        return f"{p:.3f}"
    if p >= 0.001:
        return f"{p:.5f}" if p < 0.01 else f"{p:.3f}"
    exp = int(math.floor(math.log10(p)))
    mant = p / (10.0 ** exp)
    if mant >= 9.95:
        mant /= 10.0
        exp += 1
    return rf"${mant:.1f} \times 10^{{{exp}}}$"


OUTCOME_DISPLAY = {
    "ACCESS_BLOCKED_PROT (mRNA PASS)": "Protein arm blocked (prespecified)",
    "DIRECTION_MATCH_LEVEL (fold -0.27)": "Direction match (level only)",
    "NULL (underpowered n=4)": "Null (underpowered)",
    "CONFIRMED_M1_PREMISE": "Confirmed (M1 premise)",
    "REVERSE_M2_HEADROOM": "Reverse (M2, headroom)",
    "CONFIRMED_GRADIENT": "Confirmed (gradient)",
    "CONFIRMED_W_VIRAL_CONFOUND": "Confirmed (viral confound)",
    "CONFIRMED_PATHWAY_SPEC": "Confirmed (pathway-specific)",
    "NULL_LEVEL_REVERSE_FOLD_M2": "Null level, reverse fold",
}


def effect_text(effect: str) -> str:
    s = effect.split(";")[0].strip()
    s = s.replace("ISG17", "17-ISG").replace("Δlevel", "Level diff.").replace("Δ=", "diff.=").replace("Δ =", "diff. =").replace("rho", "\u03c1").replace("_lvl", " (level)").replace("z_DID", "z")
    s = s.replace("=", " = ").replace(",", ", ").replace("  ", " ")
    s = re.sub(r"\+0\.5033\s+n\s*=\s*14\s*\(p\s*=\s*0\.066560\)", "+0.503 (n = 14, P = 0.0666)", s)
    s = re.sub(r"p\s*=\s*0\.066560", "P = 0.0666", s)
    s = re.sub(r"\bp\s*=\s*", "P = ", s)
    s = re.sub(r"(?<=[\s(\[])-\s?", "\u2212", s)
    return re.sub(r"\s+", " ", s).strip()


def _q_stars(qv: float) -> str:
    return "***" if qv < 0.001 else ("**" if qv < 0.01 else ("*" if qv < 0.05 else "n.s."))


def _draw_bracket(ax, x1: float, x2: float, y: float, h: float, label: str,
                  fs: float = 7.4, pad_frac: float = 0.012,
                  color: str = S.NEUTRAL_BLACK) -> None:
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, lw=0.78, zorder=7)
    yr = ax.get_ylim()[1] - ax.get_ylim()[0]
    ax.text(0.5 * (x1 + x2), y + h + pad_frac * yr, label,
            ha="center", va="bottom", fontsize=fs, color=color, zorder=7)


def main() -> int:
    r32 = json.loads((L2 / "wp3_2_results.json").read_text(encoding="utf-8"))
    r33 = json.loads((L3 / "wp3_3_results.json").read_text(encoding="utf-8"))
    mddc = pd.read_csv(L2 / "wp3_2_gse312754_mddc_donor_means.tsv", sep="\t")
    a549 = pd.read_csv(L2 / "wp3_2_gse312753_a549_samples.tsv", sep="\t")
    h6 = pd.read_csv(L3 / "wp3_3_h6_gse243730_bulk_scores.tsv", sep="\t")
    h7 = pd.read_csv(L3 / "wp3_3_h7_scrna_clusters.tsv", sep="\t")
    h8 = pd.read_csv(L3 / "wp3_3_h8_gse213759_scores.tsv", sep="\t")
    m9 = pd.read_csv(L3 / "wp3_m9_confirmatory_master_table_closure_v2_20261220.tsv", sep="\t")
    q_of = {str(r["ID"]): float(r["q_BH_m9_conservative"]) for _, r in m9.iterrows()}

    donors = ["Donor1", "Donor2", "Donor3"]
    arms_d = {
        t: {
            c: mddc[(mddc["time"] == t) & (mddc["cond"] == c)].set_index("donor").loc[donors, "ISG17_raw"].to_numpy(float)
            for c in ("Mock", "WT", "VP35m")
        }
        for t in ("8hpi", "24hpi")
    }
    delta_d = {t: arms_d[t]["VP35m"] - arms_d[t]["WT"] for t in ("8hpi", "24hpi")}

    wt = a549[a549["genotype"] == "WT"]
    a_wt = wt[wt["cond"] == "WT"]["ISG17_raw"].to_numpy(float)
    a_vp = wt[wt["cond"] == "VP35m"]["ISG17_raw"].to_numpy(float)
    m_wt = arms_d["24hpi"]["WT"]
    m_vp = arms_d["24hpi"]["VP35m"]

    pen_mddc = float(delta_d["24hpi"].mean())
    se_m = float(delta_d["24hpi"].std(ddof=1) / np.sqrt(len(delta_d["24hpi"])))
    t_m = float(t_dist.ppf(0.975, len(delta_d["24hpi"]) - 1))
    ci_m = (pen_mddc - t_m * se_m, pen_mddc + t_m * se_m)

    pen_a549 = float(a_vp.mean() - a_wt.mean())
    v_vp = a_vp.var(ddof=1) / len(a_vp)
    v_wt = a_wt.var(ddof=1) / len(a_wt)
    se_a = float(np.sqrt(v_vp + v_wt))
    df_a = float(((v_vp + v_wt) ** 2) / ((v_vp ** 2) / (len(a_vp) - 1) + (v_wt ** 2) / (len(a_wt) - 1)))
    t_a = float(t_dist.ppf(0.975, df_a))
    ci_a = (pen_a549 - t_a * se_a, pen_a549 + t_a * se_a)

    h6_groups = [("Mock", "Mock"), ("IAV HD", "IAV\nWT"), ("30T", "NS1-\n30T"), ("dNS1 HD", "dNS1")]
    h6_vals = {lab: h6[h6["sample"].str.startswith(pref)]["ISG17_raw"].to_numpy(float)
               for pref, lab in h6_groups}
    h8_groups = [
        ("UK5-Calu3-Mock-24h", "Mock"),
        ("UK5-Calu3-AlphaWT-24h", "Alpha\nWT"),
        ("UK5-Calu3-AlphaOrf6KO-24h", "ORF6\nKO"),
        ("UK5-Calu3-AlphaOrf9bKO-24h", "ORF9b\nKO"),
        ("UK5-Calu3-AlphaA-24h", "Alpha\nA"),
        ("UK5-Calu3-AlphaAplusRux-24h", "Alpha\n+Rux"),
    ]
    h8_vals = {lab: h8[h8["group"] == g]["ISG17_raw"].to_numpy(float) for g, lab in h8_groups}

    rows = []
    for _, r in m9.iterrows():
        p, q = r["p_two"], float(r["q_BH_m9_conservative"])
        p_txt = "\u2014" if pd.isna(p) else (
            "1.000" if float(p) >= 0.9995 else (
                f"{float(p):.3f}" if float(p) >= 0.1 else (
                    f"{float(p):.5f}" if float(p) >= 0.001 else fmt_p_sci(float(p))
                )
            )
        )
        q_txt = "1.000" if q >= 0.9995 else f"{q:.4f}"
        rows.append({
            "raw_id": str(r["ID"]),
            "layer": str(r["Layer"]),
            "effect": effect_text(str(r["Effect"])),
            "p": p_txt,
            "q": q_txt,
            "qnum": q,
            "star": _q_stars(q) if bool(r["pass_q_lt_005_frozen"]) else "",
            "outcome": OUTCOME_DISPLAY.get(str(r["Outcome_frozen"]), str(r["Outcome_frozen"])),
            "pass": bool(r["pass_q_lt_005_frozen"]),
        })

    W, H = 180.0, 160.0
    LAY = {
        "a1": (13.0, 111.5, 31.5, 41.0),
        "a2": (56.5, 111.5, 29.0, 41.0),
        "b1": (105.0, 111.5, 29.0, 41.0),
        "b2": (146.5, 111.5, 29.5, 41.0),
        "c1": (12.5, 61.5, 44.0, 34.0),
        "c2": (69.0, 61.5, 41.5, 34.0),
        "c3": (124.5, 61.5, 51.5, 34.0),
        "d":  (6.5, 4.5, 169.5, 43.0),
    }
    rect = lambda k: [LAY[k][0] / W, LAY[k][1] / H, LAY[k][2] / W, LAY[k][3] / H]
    fig = plt.figure(figsize=S.figsize(W, H))
    axes = {k: fig.add_axes(rect(k)) for k in LAY}
    for k in ("a1", "a2", "b1", "b2", "c1", "c2", "c3"):
        S.style_ax(axes[k])
    panel_at = lambda ax, l, k, tx, ty: S.panel_label(
        ax, l, x=(tx - LAY[k][0]) / LAY[k][2], y=(ty - LAY[k][1]) / LAY[k][3], fontsize=FS_PANEL
    )

    PAIR_LINE = "#B8C2D1"
    DONOR_OFF = np.array([-0.045, 0.0, 0.045])
    DONOR_LS = ["-", "--", ":"]
    DONOR_MK = ["o", "s", "^"]
    COND_OFF = {"Mock": -0.26, "WT": 0.0, "VP35m": 0.26}

    # ── (a1) H4 MDDC arms with paired-donor trajectories ──────────────────
    ax_a1, ax_a2 = axes["a1"], axes["a2"]
    for x0, t in ((0.0, "8hpi"), (1.0, "24hpi")):
        for di in range(3):
            xs = [x0 + COND_OFF[c] + DONOR_OFF[di] for c in ("Mock", "WT", "VP35m")]
            ys = [arms_d[t][c][di] for c in ("Mock", "WT", "VP35m")]
            ax_a1.plot(xs, ys, color=PAIR_LINE, lw=0.72, ls=DONOR_LS[di], zorder=2)
        for c, col, ink in (
            ("Mock", S.LILAC, S.INK_LILAC),
            ("WT", S.PERI, S.INK_PERI),
            ("VP35m", S.CORAL, S.INK_CORAL),
        ):
            v = arms_d[t][c]
            cx = x0 + COND_OFF[c]
            for di in range(3):
                ax_a1.scatter([cx + DONOR_OFF[di]], [v[di]], s=16.5, marker=DONOR_MK[di],
                              color=col, edgecolor=ink, lw=0.52, zorder=4)
            ax_a1.plot([cx - 0.105, cx + 0.105], [v.mean(), v.mean()], color=ink, lw=1.35, zorder=5)
    ax_a1.set_xticks([0, 1])
    ax_a1.set_xticklabels(["8 h", "24 h"], fontsize=FS_ANN)
    ax_a1.set_xlim(-0.56, 1.56)
    ax_a1.set_ylim(3.2, 16.0)
    ax_a1.set_yticks([4, 6, 8, 10, 12, 14])
    ax_a1.set_ylabel(r"17-ISG ($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)
    ax_a1.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=S.LILAC, markeredgecolor=S.INK_LILAC, ms=4.0, label="Mock"),
        Line2D([], [], marker="o", ls="none", color=S.PERI, markeredgecolor=S.INK_PERI, ms=4.0, label="EBOV WT"),
        Line2D([], [], marker="o", ls="none", color=S.CORAL, markeredgecolor=S.INK_CORAL, ms=4.0, label="EBOV/VP35m"),
    ], loc="upper left", bbox_to_anchor=(-0.02, 1.02), frameon=False, fontsize=6.4,
        handletextpad=0.28, borderpad=0.08, labelspacing=0.18, borderaxespad=0.15)
    q_h4 = q_of["H4"]
    _draw_bracket(ax_a1, 0.0, 0.26, float(max(arms_d["8hpi"]["WT"].max(), arms_d["8hpi"]["VP35m"].max())) + 0.65,
                  0.35, "n.s.", fs=6.4, color=S.NEUTRAL_DARK)
    _draw_bracket(ax_a1, 1.0, 1.26, float(max(arms_d["24hpi"]["WT"].max(), arms_d["24hpi"]["VP35m"].max())) + 0.65,
                  0.35, _q_stars(q_h4), fs=8.2)

    # ── (a2) H4 paired Δ ISG17: explicit Donor 1–3 legend! ────────────────
    jit_a2 = np.array([-0.06, 0.0, 0.06])
    for di in range(3):
        ax_a2.plot([0.0 + jit_a2[di], 1.0 + jit_a2[di]],
                   [delta_d["8hpi"][di], delta_d["24hpi"][di]],
                   color=PAIR_LINE, lw=0.72, ls=DONOR_LS[di], zorder=2)
    for x0, t, col_pt, ink_ci in ((0.0, "8hpi", S.SKY, S.INK_PERI), (1.0, "24hpi", S.CORAL, S.INK_CORAL)):
        d = delta_d[t]
        ci = r32["H4"][t]["ci95_t"]
        ax_a2.errorbar([x0], [d.mean()], yerr=[[d.mean() - ci[0]], [ci[1] - d.mean()]],
                       fmt="none", ecolor=ink_ci, elinewidth=1.25, capsize=3.2, capthick=1.15, zorder=3)
        ax_a2.plot([x0 - 0.14, x0 + 0.14], [d.mean(), d.mean()], color=ink_ci, lw=1.45, zorder=5)
        for di in range(3):
            ax_a2.scatter([x0 + jit_a2[di]], [d[di]], s=18, marker=DONOR_MK[di],
                          color=tint(col_pt, 0.72), edgecolor=ink_ci, lw=0.55, zorder=4)
    ax_a2.axhline(0, color=S.NEUTRAL_MID, lw=LW_THIN, ls="--", zorder=0)
    ax_a2.set_xticks([0, 1])
    ax_a2.set_xticklabels(["8 h", "24 h"], fontsize=FS_ANN)
    ax_a2.set_xlim(-0.52, 1.52)
    ax_a2.set_ylim(-1.6, 8.8)
    ax_a2.set_yticks([0, 2, 4, 6, 8])
    ax_a2.set_ylabel("17-ISG diff. (VP35m \u2212 WT)", fontsize=FS_LAB)
    ci8 = r32["H4"]["8hpi"]["ci95_t"]
    ci24 = r32["H4"]["24hpi"]["ci95_t"]
    ax_a2.text(0.0, ci8[1] + 0.45, "n.s.", ha="center", va="bottom",
               fontsize=6.5, color=S.NEUTRAL_DARK,
               bbox=dict(facecolor="white", edgecolor="none", pad=0.15), zorder=6)
    ax_a2.text(1.0, ci24[1] + 0.35, _q_stars(q_h4), ha="center", va="bottom",
               fontsize=8.2, color=S.INK_CORAL, zorder=6)
    ax_a2.legend(handles=[
        Line2D([], [], marker=DONOR_MK[i], ls=DONOR_LS[i], color=PAIR_LINE, lw=0.85,
               markerfacecolor="white", markeredgecolor=S.NEUTRAL_DARK, ms=3.8,
               label=f"Donor {i + 1}")
        for i in range(3)
    ], loc="upper left", bbox_to_anchor=(-0.02, 1.02), frameon=False, fontsize=6.1,
        ncol=1, handlelength=1.6, handletextpad=0.35, labelspacing=0.22, borderpad=0.08)
    panel_at(ax_a1, "a", "a1", 3.2, 155.0)

    # ── (b1) H5 DID: MDDC dots aligned dead-centre on error bar at x = 0 ──
    ax_b1, ax_b2 = axes["b1"], axes["b2"]
    ax_b1.axhline(0, color=S.NEUTRAL_MID, lw=LW_THIN, ls="--", zorder=0)
    ax_b1.errorbar([0.0], [pen_mddc], yerr=[[pen_mddc - ci_m[0]], [ci_m[1] - pen_mddc]],
                   fmt="none", ecolor=S.INK_PERI, elinewidth=1.25, capsize=3.2, capthick=1.15, zorder=3)
    ax_b1.plot([-0.14, 0.14], [pen_mddc, pen_mddc], color=S.INK_PERI, lw=1.45, zorder=5)
    for di in range(3):
        ax_b1.scatter([0.0 + jit_a2[di]], [delta_d["24hpi"][di]], s=17.5, marker=DONOR_MK[di],
                      color=S.PERI, edgecolor=S.INK_PERI, lw=0.52, zorder=4)
    ax_b1.errorbar([1.0], [pen_a549], yerr=[[pen_a549 - ci_a[0]], [ci_a[1] - pen_a549]],
                   fmt="s", ms=4.8, color=S.PEACH, markeredgecolor=S.INK_PEACH, markeredgewidth=0.9,
                   ecolor=S.INK_PEACH, elinewidth=1.25, capsize=3.2, capthick=1.15, zorder=6)
    ax_b1.set_xticks([0, 1])
    ax_b1.set_xticklabels(["MDDC", "A549 WT"], fontsize=FS_ANN)
    ax_b1.set_xlim(-0.55, 1.55)
    ax_b1.set_ylim(-0.5, 10.6)
    ax_b1.set_yticks([0, 2, 4, 6, 8, 10])
    ax_b1.set_ylabel("17-ISG diff. (VP35m \u2212 WT)", fontsize=FS_LAB)
    q_h5 = q_of["H5"]
    _draw_bracket(ax_b1, 0.0, 1.0, 7.65, 0.35, f"{_q_stars(q_h5)} (rev.)", fs=7.0, color=S.INK_PEACH)

    # ── (b2) H5 reaction-norm dumbbell ─────────────────────────────────────
    for di in range(3):
        ax_b2.plot([0.0 + DONOR_OFF[di] * 0.85, 1.0 + DONOR_OFF[di] * 0.85],
                   [m_wt[di], m_vp[di]], color=tint(S.PERI, 0.55), lw=0.68, ls=DONOR_LS[di], zorder=2)
        ax_b2.scatter([0.0 + DONOR_OFF[di] * 0.85], [m_wt[di]], s=13, marker=DONOR_MK[di],
                      color=S.PERI, edgecolor=S.INK_PERI, lw=0.45, zorder=4)
        ax_b2.scatter([1.0 + DONOR_OFF[di] * 0.85], [m_vp[di]], s=13, marker=DONOR_MK[di],
                      color=S.PERI, edgecolor=S.INK_PERI, lw=0.45, zorder=4)
    ax_b2.scatter(np.full(len(a_wt), 0.0) + np.array([-0.05, 0.0, 0.05]), a_wt, s=13,
                  marker="o", color=S.PEACH, edgecolor=S.INK_PEACH, lw=0.45, zorder=4)
    ax_b2.scatter(np.full(len(a_vp), 1.0) + np.array([-0.05, 0.0, 0.05]), a_vp, s=13,
                  marker="o", color=S.PEACH, edgecolor=S.INK_PEACH, lw=0.45, zorder=4)
    ax_b2.plot([0.0, 1.0], [m_wt.mean(), m_vp.mean()], color=S.INK_PERI, lw=1.75, zorder=5)
    ax_b2.scatter([0.0, 1.0], [m_wt.mean(), m_vp.mean()], s=32, color=S.PERI, edgecolor=S.INK_PERI, lw=0.95, zorder=6)
    ax_b2.plot([0.0, 1.0], [a_wt.mean(), a_vp.mean()], color=S.INK_PEACH, lw=1.75, zorder=5)
    ax_b2.scatter([0.0, 1.0], [a_wt.mean(), a_vp.mean()], s=30, marker="s", color=S.PEACH, edgecolor=S.INK_PEACH, lw=0.95, zorder=6)
    ax_b2.set_xticks([0, 1])
    ax_b2.set_xticklabels(["EBOV\nWT", "EBOV/\nVP35m"], fontsize=FS_ANN)
    ax_b2.set_xlim(-0.36, 1.36)
    ax_b2.set_ylim(0.3, 12.2)
    ax_b2.set_yticks([2, 4, 6, 8, 10, 12])
    ax_b2.set_ylabel(r"17-ISG, 24 h ($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)
    ax_b2.legend(handles=[
        Line2D([], [], color=S.INK_PERI, lw=1.6, marker="o", ms=3.8, markerfacecolor=S.PERI, label="MDDC"),
        Line2D([], [], color=S.INK_PEACH, lw=1.6, marker="s", ms=3.6, markerfacecolor=S.PEACH, label="A549 WT"),
    ], loc="upper left", bbox_to_anchor=(-0.02, 1.02), frameon=False, fontsize=6.4,
        handletextpad=0.32, borderpad=0.05, labelspacing=0.22)
    panel_at(ax_b1, "b", "b1", 92.8, 155.0)

    # ── (c1) H6 IAV NS1 gradient ───────────────────────────────────────────
    ax_c1, ax_c2, ax_c3 = axes["c1"], axes["c2"], axes["c3"]
    H6_PAL = {
        "Mock": (S.LILAC, S.INK_LILAC),
        "IAV\nWT": (S.SKY, S.INK_SKY),
        "NS1-\n30T": (S.CYAN, S.INK_CYAN),
        "dNS1": (S.PERI, S.INK_PERI),
    }
    h6_means = []
    for i, (_, lab) in enumerate(h6_groups):
        v = h6_vals[lab]
        m, sd = float(v.mean()), float(v.std(ddof=1))
        h6_means.append(m)
        col, ink = H6_PAL[lab]
        ax_c1.bar([i], [m], width=0.58, color=tint(col, 0.34), edgecolor=tint(ink, 0.28), lw=0.45, zorder=1)
        ax_c1.errorbar([i], [m], yerr=[sd], fmt="none", ecolor=ink, elinewidth=1.05, capsize=2.8, capthick=0.95, zorder=4)
        ax_c1.plot([i - 0.24, i + 0.24], [m, m], color=ink, lw=1.5, zorder=5)
        ax_c1.scatter(np.full(len(v), i) + np.linspace(-0.14, 0.14, len(v)), v, s=15,
                      color=S.NEUTRAL_BLACK, edgecolor="white", lw=0.35, zorder=6)
    ax_c1.plot([1, 2, 3], h6_means[1:], color=S.INK_PERI, lw=0.95, ls="--", zorder=3)
    ax_c1.set_xticks(range(len(h6_groups)))
    ax_c1.set_xticklabels([g[1] for g in h6_groups], fontsize=FS_ANN - 0.2)
    ax_c1.set_xlim(-0.62, 3.62)
    ax_c1.set_ylim(0, 14.5)
    ax_c1.set_yticks([0, 4, 8, 12])
    ax_c1.set_ylabel(r"17-ISG ($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)
    q_h6 = q_of["H6"]
    _draw_bracket(ax_c1, 1.0, 3.0,
                  float(max(h6_vals["IAV\nWT"].max(), h6_vals["NS1-\n30T"].max(), h6_vals["dNS1"].max())) + 0.85,
                  0.45, _q_stars(q_h6), fs=8.0)

    # ── (c2) H7 NHBE basal subclusters (C0–C7 explicitly contextualised!) ──
    ax_c2.set_xscale("log")
    c2_cols = [S.CORAL if c == "C4" else (S.CYAN if c == "C6" else S.PERI) for c in h7["cluster"]]
    c2_inks = [S.INK_CORAL if c == "C4" else (S.INK_CYAN if c == "C6" else S.INK_PERI) for c in h7["cluster"]]
    sizes = 18.0 + (h7["n_cells"].to_numpy(float) / float(h7["n_cells"].max())) * 80.0
    ax_c2.axhline(0, color=S.NEUTRAL_LIGHT, lw=LW_THIN, zorder=0)
    ax_c2.scatter(h7["mean_pr8_frac"] * 100.0, h7["DELTA6_z"], s=sizes, c=c2_cols,
                  edgecolors=c2_inks, lw=0.72, zorder=4)
    cl_labels = {
        "C6": ("C6 (\u03946-hi)", (4, 9, "left")),
        "C7": ("C7", (-10, -1, "right")),
        "C1": ("C1", (8, 5, "left")),
        "C0": ("C0", (-3, -15, "center")),
        "C5": ("C5", (10, -8, "left")),
        "C3": ("C3", (8, 6, "left")),
        "C2": ("C2", (-8, -10, "right")),
        "C4": ("C4 (viral-hi)", (-8, 10, "center")),
    }
    for _, rr in h7.iterrows():
        cl = str(rr["cluster"])
        txt, (dx, dy, ha) = cl_labels[cl]
        ink = S.INK_CORAL if cl == "C4" else (S.INK_CYAN if cl == "C6" else S.INK_PERI)
        ax_c2.annotate(txt, xy=(float(rr["mean_pr8_frac"]) * 100.0, float(rr["DELTA6_z"])),
                       xytext=(dx, dy), textcoords="offset points",
                       fontsize=5.85 if cl in ("C4", "C6") else 6.1,
                       fontweight="bold" if cl in ("C4", "C6") else "normal",
                       color=ink, ha=ha, va="center",
                       arrowprops=dict(arrowstyle="-", lw=0.48, color=S.NEUTRAL_MID, shrinkA=1.0, shrinkB=3.0),
                       zorder=6)
    q_h7 = q_of["H7"]
    h7_pr8 = r33["H7"]["DELTA6_vs_PR8_viral_frac"]
    ax_c2.text(0.96, 0.95, f"\u03c1 = {h7_pr8['rho']:+.3f} {_q_stars(q_h7)}".replace("-", "\u2212"),
               transform=ax_c2.transAxes, ha="right", va="top", fontsize=6.3, color=S.INK_PERI, zorder=6)
    ax_c2.text(0.03, 0.04, r"area $\propto$ $n_{\mathrm{cells}}$",
               transform=ax_c2.transAxes, ha="left", va="bottom", fontsize=7.2, color=S.NEUTRAL_DARK, zorder=6)
    ax_c2.set_xlim(0.35, 38.0)
    ax_c2.set_ylim(-2.25, 2.75)
    ax_c2.set_xticks([0.5, 1, 2, 5, 10, 25])
    ax_c2.set_xticklabels(["0.5", "1", "2", "5", "10", "25"], fontsize=FS_ANN - 0.2)
    ax_c2.minorticks_off()
    ax_c2.set_yticks([-2, -1, 0, 1, 2])
    ax_c2.set_xlabel("PR8 viral RNA in cluster (%, log scale)", fontsize=FS_LAB)
    ax_c2.set_ylabel("Cluster \u03946 z-score", fontsize=FS_LAB)

    # ── (c3) H8 SARS-CoV-2 Alpha (6 arms incl. matched vehicle control Alpha A) ──
    H8_PAL = [
        (S.LILAC, S.INK_LILAC), (S.SKY, S.INK_SKY), (S.CORAL, S.INK_CORAL),
        (S.PERI, S.INK_PERI), (S.PEACH, S.INK_PEACH), (S.CYAN, S.INK_CYAN),
    ]
    alpha_wt_mean = float(h8_vals["Alpha\nWT"].mean())
    ax_c3.axhline(alpha_wt_mean, color=S.INK_SKY, lw=0.78, ls=":", zorder=2)
    for i, (_, lab) in enumerate(h8_groups):
        v = h8_vals[lab]
        m, sd = float(v.mean()), float(v.std(ddof=1))
        col, ink = H8_PAL[i]
        ax_c3.bar([i], [m], width=0.56, color=tint(col, 0.34), edgecolor=tint(ink, 0.28), lw=0.45, zorder=1)
        ax_c3.errorbar([i], [m], yerr=[sd], fmt="none", ecolor=ink, elinewidth=1.0, capsize=2.4, capthick=0.9, zorder=4)
        ax_c3.plot([i - 0.22, i + 0.22], [m, m], color=ink, lw=1.4, zorder=5)
        ax_c3.scatter(np.full(len(v), i) + np.linspace(-0.12, 0.12, len(v)), v, s=13.0,
                      color=S.NEUTRAL_BLACK, edgecolor="white", lw=0.35, zorder=6)
    ax_c3.set_xticks(range(len(h8_groups)))
    ax_c3.set_xticklabels([g[1] for g in h8_groups], fontsize=FS_ANN - 0.9)
    ax_c3.set_ylim(0, 14.2)
    ax_c3.set_yticks([0, 4, 8, 12])
    ax_c3.set_xlim(-0.66, 5.66)
    ax_c3.set_ylabel(r"17-ISG ($\mathrm{log}_2$ CPM + 1)", fontsize=FS_LAB)
    q_h8 = q_of["H8"]
    y_h8 = float(max(h8_vals["Alpha\nWT"].max(), h8_vals["ORF6\nKO"].max())) + 0.72
    _draw_bracket(ax_c3, 1.0, 2.0, y_h8, 0.38, _q_stars(q_h8), fs=7.8)
    _draw_bracket(ax_c3, 1.0, 3.0, y_h8 + 2.05, 0.38, "n.s.", fs=6.4, color=S.NEUTRAL_DARK)
    p_rux = float(r33["H8"]["contrasts"]["AlphaRux_vs_Alpha_24h"]["p_two_welch"])
    y_rux = float(max(h8_vals["Alpha\nA"].max(), h8_vals["Alpha\n+Rux"].max())) + 0.85
    _draw_bracket(ax_c3, 4.0, 5.0, y_rux, 0.38, _q_stars(p_rux), fs=7.6, color=S.INK_CYAN)
    panel_at(ax_c1, "c", "c1", 3.2, 97.5)

    # ── (d) Pure-white m = 9 scorecard ─────────────────────────────────────
    ax_d = axes["d"]
    ax_d.set_xlim(0, 169.5)
    ax_d.set_ylim(0, 43.0)
    ax_d.axis("off")
    cols = {"id": 0.6, "layer": 7.5, "effect": 17.5, "p": 76.0, "q": 90.8, "star": 91.6, "bar": 97.5, "outcome": 119.0}
    bar_w = 18.0
    sig_x = cols["bar"] + bar_w * 1.301 / 3.0

    ax_d.text(cols["id"], 40.3, "ID", fontsize=FS_ANN - 0.1, ha="left", va="center", color=S.NEUTRAL_BLACK, fontweight="bold")
    ax_d.text(cols["layer"], 40.3, "Layer", fontsize=FS_ANN - 0.1, ha="left", va="center", color=S.NEUTRAL_DARK, fontweight="bold")
    ax_d.text(cols["effect"], 40.3, "Effect (primary metric)", fontsize=FS_ANN - 0.1, ha="left", va="center", color=S.NEUTRAL_BLACK, fontweight="bold")
    ax_d.text(cols["p"], 40.3, "P", fontsize=FS_ANN - 0.1, ha="right", va="center", color=S.NEUTRAL_BLACK, fontweight="bold", style="italic")
    ax_d.text(cols["q"], 40.3, "q (m = 9)", fontsize=FS_ANN - 0.1, ha="right", va="center", color=S.NEUTRAL_BLACK, fontweight="bold")
    ax_d.text(cols["bar"], 40.3, r"$\mathbf{-\mathrm{log}_{10}\,q}$", fontsize=FS_ANN - 0.1, ha="left", va="center", color=S.NEUTRAL_BLACK)
    ax_d.text(cols["outcome"], 40.3, "Outcome category", fontsize=FS_ANN - 0.1, ha="left", va="center", color=S.NEUTRAL_BLACK, fontweight="bold")
    ax_d.plot([0, 169.5], [38.1, 38.1], color=S.NEUTRAL_BLACK, lw=0.8)

    y = 35.1
    for i, r in enumerate(rows):
        if not r["pass"]:
            bar_fc, bar_ec, txt_ink = S.LILAC, S.INK_LILAC, S.NEUTRAL_DARK
        elif r["raw_id"] == "H5":
            bar_fc, bar_ec, txt_ink = S.PEACH, S.INK_PEACH, S.INK_PEACH
        elif r["raw_id"] == "H4":
            bar_fc, bar_ec, txt_ink = S.CORAL, S.INK_CORAL, S.INK_CORAL
        else:
            bar_fc, bar_ec, txt_ink = S.PERI, S.INK_PERI, S.INK_PERI
        if i > 0:
            ax_d.plot([0, 169.5], [y + 1.72, y + 1.72], color=S.NEUTRAL_FAINT, lw=0.55, zorder=0)
        ax_d.text(cols["id"], y, r["raw_id"], fontsize=FS_ANN - 0.15, ha="left", va="center",
                  color=S.NEUTRAL_BLACK, fontweight="bold")
        layer_col = S.INK_CYAN if r["layer"] == "L1" else (S.INK_CORAL if r["layer"] == "L2" else S.INK_PERI)
        ax_d.text(cols["layer"], y, r["layer"], fontsize=6.4, ha="left", va="center",
                  color=layer_col, fontweight="bold")
        ax_d.text(cols["effect"], y, r["effect"], fontsize=FS_ANN - 0.2, ha="left", va="center", color=S.NEUTRAL_BLACK)
        ax_d.text(cols["p"], y, r["p"], fontsize=FS_ANN - 0.3, ha="right", va="center", color=S.NEUTRAL_BLACK)
        ax_d.text(cols["q"], y, r["q"], fontsize=FS_ANN - 0.3, ha="right", va="center", color=S.NEUTRAL_BLACK)
        if r["star"]:
            ax_d.text(cols["star"], y, r["star"], fontsize=FS_ANN - 0.1, ha="left", va="center",
                      color=txt_ink, fontweight="bold")
        nl = min(-np.log10(max(r["qnum"], 1e-6)), 3.0) / 3.0 * bar_w
        ax_d.add_patch(Rectangle((cols["bar"], y - 1.12), max(nl, 0.3), 2.24,
                                 facecolor=bar_fc, edgecolor=bar_ec, lw=0.48, zorder=3))
        ax_d.text(cols["outcome"], y, r["outcome"], fontsize=FS_ANN - 0.2, ha="left", va="center", color=txt_ink)
        y -= 3.45

    ax_d.plot([0, 169.5], [y + 1.72, y + 1.72], color=S.NEUTRAL_MID, lw=0.65)
    ax_d.plot([sig_x, sig_x], [4.0, 38.1], color=S.INK_CYAN, lw=0.75, ls=":", zorder=4)
    ax_d.text(sig_x + 0.5, 2.0, "q = 0.05", fontsize=FS_ANN - 0.3, ha="left", va="center", color=S.INK_CYAN)
    panel_at(ax_d, "d", "d", 3.2, 49.0)

    paths = S.save_figure(fig, "Fig6", STAGE_DIR, embed_dir=EMBED_DIR)
    print("[fig6_v9] exported:", paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
