#!/usr/bin/env python3
"""Supplementary Fig. S11 v3 (CHG-0063) — add panel (b) x-axis label and cap panel (c) AUC axis at 1.05 (ticks 0.0–1.0).
Based on figs/figures-4/figS2_work/Fig3_joint_axis.py (kept read-only; renumbered Figure_S2 -> Figure_S11 in CHG-0053).
Outputs exclusively to polish_fix_20261227/staging_chg0063/Supplementary_Figures/Figure_S11.{pdf,eps,png}.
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

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = _SUB
WORK = _SUB
OUT_STG = _OUT_SI
S2_WORK = _THIS_DIR

if str(_THIS_DIR) not in sys.path:

    sys.path.insert(0, str(_THIS_DIR))
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))
import mpl_ps_type42_fix  # noqa: E402
mpl_ps_type42_fix.install()

import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

G7 = _FIG_IN
AXIS = G7 / "kpna_axis.tsv"
SUM = G7 / "g7_summary.json"
B6 = _FIG_IN / "compartment_coverage.tsv"
AUC_CI = _FIG_IN / "auc_ci.tsv"
TIN = _FIG_IN
LABELS_A = TIN / "Fig3a_outlier_labels.tsv"
STATS_B = TIN / "Fig3b_compartment_stats.tsv"

T_HIGH_HIGH = "#F59790"
T_HIGH_LOW = "#F5DBB6"
T_LOW_HIGH = "#C8D4E9"
T_LOW_LOW = "#9EAAD1"

QCOL = {"Q1_highD_highK": T_HIGH_HIGH, "Q2_highD_lowK": T_HIGH_LOW,
        "Q3_lowD_highK": T_LOW_HIGH, "Q4_lowD_lowK": T_LOW_LOW}
INK_C = {"delta": "#A63F2E", "meanZ": "#8F6B2B", "zMean": "#3F4E8C"}
MARKER_COLOR = "#1A1A1A"
MARKER_PT = 5.3
QUADS = ["Q1_highD_highK", "Q2_highD_lowK", "Q3_lowD_highK", "Q4_lowD_lowK"]
QLAB = {"Q1_highD_highK": "High \u03946 / high importin-\u03b1",
        "Q2_highD_lowK": "High \u03946 / low importin-\u03b1",
        "Q3_lowD_highK": "Low \u03946 / high importin-\u03b1",
        "Q4_lowD_lowK": "Low \u03946 / low importin-\u03b1"}
OUTLIER_PT = 5.0
ARROW_LABELS = {"plasma cells", "pdcs"}
ARROW_INK = "#1A1A1A"
MARKER_MS_PT, MARKER_MEW_PT, RULE_LW_PT, AUDIT_INSET_PT, PLACE_PAD_PT = 2.6, 0.25, 0.6, 0.6, 0.25


def _wrap_name(name):
    if len(name) <= 14:
        return [name]
    words, cur, lines = name.split(), "", []
    for word in words:
        if cur and len(cur) + 1 + len(word) > 13:
            lines.append(cur)
            cur = word
        else:
            cur = f"{cur} {word}".strip()
    lines.append(cur)
    return lines


def _label_outliers(fig, ax, rows, labels):
    keep = [(r["cell_type"], float(r["delta_restriction"]), float(r["KPNA_axis"]),
             int(r["rank"]), r["quadrant"]) for r in labels]
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    ppp = fig.dpi / 72.0
    ax_rect = ax.get_window_extent(renderer)
    x0, x1 = sorted(ax.get_xlim())
    y0, y1 = sorted(ax.get_ylim())
    med_x = float(labels[0]["panel_median_delta"])
    med_y = float(labels[0]["panel_median_kpna"])
    du_x, du_y = (x1 - x0) / 62.0, (y1 - y0) / 62.0
    to_px = lambda x, y: ax.transData.transform((x, y))
    pad = PLACE_PAD_PT * ppp
    marker_r = (0.5 * MARKER_MS_PT + 0.5 * MARKER_MEW_PT + AUDIT_INSET_PT) * ppp + pad
    rule_r = (0.5 * RULE_LW_PT + AUDIT_INSET_PT) * ppp + pad
    obstacles = []
    for r in rows:
        cx, cy = to_px(float(r["delta_restriction"]), float(r["KPNA_axis"]))
        obstacles.append((cx - marker_r, cy - marker_r, 2 * marker_r, 2 * marker_r))
    mx, my = to_px(med_x, med_y)
    obstacles.append((mx - rule_r, ax_rect.y0, 2 * rule_r, ax_rect.height))
    obstacles.append((ax_rect.x0, my - rule_r, ax_rect.width, 2 * rule_r))
    placed, label_boxes, leaders = list(obstacles), [], []
    directions = [(np.cos(a), np.sin(a)) for a in np.linspace(0, 2 * np.pi, 33)[:-1]]

    overlaps = lambda f, s: (f[0] < s[0] + s[2] and s[0] < f[0] + f[2] and f[1] < s[1] + s[3] and s[1] < f[1] + f[3])

    def segment_clear(anchor, box):
        ax0, ay0 = anchor
        bx = min(max(ax0, box[0]), box[0] + box[2])
        by = min(max(ay0, box[1] + pad), box[1] + box[3] - pad)
        for t in np.linspace(0.0, 1.0, 40):
            px, py = ax0 + (bx - ax0) * t, ay0 + (by - ay0) * t
            for b in label_boxes:
                if b[0] <= px <= b[0] + b[2] and b[1] <= py <= b[1] + b[3]:
                    return False
        return True

    def box_clear_of_leaders(box):
        for (ax0, ay0), (bx1, by1) in leaders:
            for t in np.linspace(0.0, 1.0, 40):
                px, py = ax0 + (bx1 - ax0) * t, ay0 + (by1 - ay0) * t
                if box[0] <= px <= box[0] + box[2] and box[1] <= py <= box[1] + box[3]:
                    return False
        return True

    for raw, xv, yv, _rank, _q in keep:
        if raw.lower() in ARROW_LABELS:
            continue
        name = fs.element_label(raw)
        lines = _wrap_name(name)
        probe = ax.text(0.5, 0.5, "\n".join(lines), ha="left", va="center",
                        fontsize=OUTLIER_PT, transform=ax.transAxes)
        size = probe.get_window_extent(renderer)
        probe.remove()
        w, h = size.width + 2 * pad, size.height + 2 * pad
        ax_anchor = to_px(xv, yv)
        best = None
        for dist in (1.4, 2.0, 2.7, 3.5, 4.4, 5.5, 6.8, 8.3, 10.0, 12.0, 14.0, 16.0):
            for dx, dy in directions:
                tx, ty = xv + dx * du_x * dist, yv + dy * du_y * dist
                ha = "right" if dx < 0 else "left"
                px, py = to_px(tx, ty)
                box = (px - w if ha == "right" else px, py - h / 2, w, h)
                if box[0] < ax_rect.x0 or box[0] + box[2] > ax_rect.x1:
                    continue
                if box[1] < ax_rect.y0 or box[1] + box[3] > ax_rect.y1:
                    continue
                if any(overlaps(box, b) for b in placed):
                    continue
                if not box_clear_of_leaders(box):
                    continue
                if dist > 2.0 and not segment_clear(ax_anchor, box):
                    continue
                best = (tx, ty, ha, box, dist, px, py)
                break
            if best:
                break
        assert best is not None, f"Could not place {name}"
        tx, ty, ha, box, dist, px, py = best
        placed.append(box)
        label_boxes.append(box)
        if dist > 2.0:
            lx_px = box[0] if ha == "left" else box[0] + box[2]
            lx = ax.transData.inverted().transform((lx_px, py))[0]
            ax.add_line(Line2D([xv, lx], [yv, ty], color="#c3c3cb", lw=0.35, zorder=4))
            leaders.append((ax_anchor, (lx_px, py)))
        ax.text(tx, ty, "\n".join(lines), ha=ha, va="center",
                fontsize=OUTLIER_PT, color=fs.PALETTE["neutral_black"], zorder=5)


def _label_highlight_arrows(ax, rows):
    by_name = {r["cell_type"].lower(): r for r in rows}
    specs = {
        "plasma cells": {"xytext": (1.27, -0.47), "ha": "left", "shrinkB_pt": 1.62, "tail_x": 1.33},
        "pdcs": {"xytext": (1.62, 0.48), "ha": "left", "shrinkB_pt": 1.62},
    }
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    ppp = fig.dpi / 72.0
    for raw, spec in specs.items():
        r = by_name[raw]
        name = fs.element_label(raw)
        xv, yv = float(r["delta_restriction"]), float(r["KPNA_axis"])
        tx, ty = spec["xytext"]
        txt = ax.text(tx, ty, name, ha=spec["ha"], va="center",
                      fontsize=OUTLIER_PT, color=fs.PALETTE["neutral_black"], zorder=7)
        box = txt.get_window_extent(renderer)
        if "tail_x" in spec:
            tail_px = (ax.transData.transform((spec["tail_x"], 0.0))[0], box.y1 + 0.8 * ppp)
        else:
            tail_px = (box.x0 - 0.8 * ppp, box.y0 + 0.5 * box.height)
        tail = ax.transData.inverted().transform(tail_px)
        ax.add_patch(FancyArrowPatch(
            tail, (xv, yv), arrowstyle="-|>", mutation_scale=4.4, lw=0.55,
            color=ARROW_INK, shrinkA=0.0, shrinkB=spec["shrinkB_pt"], zorder=6,
        ))


def main() -> int:
    with AXIS.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    s = json.loads(SUM.read_text(encoding="utf-8"))
    with LABELS_A.open(encoding="utf-8") as fh:
        labels = list(csv.DictReader(fh, delimiter="\t"))
    with STATS_B.open(encoding="utf-8") as fh:
        stats = list(csv.DictReader(fh, delimiter="\t"))

    fig = plt.figure(figsize=fs.figsize(170, 122))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[0.92, 1.08])
    ax_a = fig.add_subplot(gs[0, 0], gid="a")
    ax_c = fig.add_subplot(gs[1, 0], gid="c")
    ax_b = fig.add_subplot(gs[:, 1], gid="b")
    fig.subplots_adjust(wspace=0.66, hspace=0.42)

    # (a)
    for q, col in QCOL.items():
        sel = [r for r in rows if r["quadrant"] == q]
        ax_a.plot([float(r["delta_restriction"]) for r in sel],
                  [float(r["KPNA_axis"]) for r in sel], "o", ms=2.6, mfc=col,
                  mec=fs.PALETTE["neutral_dark"], mew=0.25, ls="none", zorder=3)
    ax_a.axvline(s["medians"]["delta"], color=fs.PALETTE["neutral_mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax_a.axhline(s["medians"]["kpna_axis"], color=fs.PALETTE["neutral_mid"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax_a.margins(x=0.08, y=0.10)
    ax_a.set_xlim(right=max(ax_a.get_xlim()[1], 2.34))
    ax_a.set_xlabel("\u03946, baseline IFN tone (z)", fontsize=5.8)
    ax_a.set_ylabel("Importin-\u03b1 axis (z)")
    fs.no_top_right(ax_a)

    # (c) AUC capped at theoretical max 1.0 (xlim 0..1.05, ticks 0.0..1.0)
    wanted = {
        ("def2_partial_neg_n11", "first_probe", "C0_delta"): ("\u03946 (three components)", T_HIGH_HIGH, INK_C["delta"]),
        ("def2_partial_neg_n11", "first_probe", "C1_kpna_meanZ"): ("importin-\u03b1, mean(z)", T_HIGH_LOW, INK_C["meanZ"]),
        ("def2_partial_neg_n11", "first_probe", "C1_kpna_zMean"): ("importin-\u03b1, z(mean)", T_LOW_LOW, INK_C["zMean"]),
    }
    c_rows = {}
    with AUC_CI.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (r["negative_class_definition"], r["probe_rule"], r["candidate"])
            if key in wanted and r["bootstrap"] == "stratified":
                c_rows[key] = r
    order_c = [("def2_partial_neg_n11", "first_probe", "C0_delta"),
               ("def2_partial_neg_n11", "first_probe", "C1_kpna_meanZ"),
               ("def2_partial_neg_n11", "first_probe", "C1_kpna_zMean")]
    xs_c = np.arange(len(order_c))
    for i, key in enumerate(order_c):
        r = c_rows[key]
        lab, fill, ink = wanted[key]
        val, lo, hi = float(r["auc_insample"]), float(r["ci_lo2.5"]), float(r["ci_hi97.5"])
        ax_c.barh(i, val, height=0.52, color=fill, edgecolor=fs.PALETTE["neutral_dark"], lw=0.5)
        ax_c.plot([lo, hi], [i, i], color=ink, lw=1.2, solid_capstyle="butt")
        ax_c.plot([lo, hi], [i, i], "|", color=ink, ms=4, mew=0.9)
    ax_c.axhline(0.5, color=fs.PALETTE["neutral_mid"], lw=0.6, ls=(0, (3, 2)))
    ax_c.set_yticks(xs_c)
    ax_c.set_yticklabels([wanted[k][0] for k in order_c], fontsize=5.7)
    ax_c.set_xlim(0.0, 1.05)
    ax_c.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_c.set_ylim(-0.6, len(order_c) - 0.4)
    ax_c.invert_yaxis()
    ax_c.set_xlabel("AUC")
    fs.no_top_right(ax_c)

    # (b) stacked compartment counts + explicit x-axis label
    order_b = [r["compartment"] for r in sorted(stats, key=lambda r: int(r["display_rank"]))]
    by_comp = {r["compartment"]: r for r in stats}
    yb = np.arange(len(order_b))[::-1]
    left = np.zeros(len(order_b))
    for q in QUADS:
        vals = np.array([int(by_comp[c]["n_" + q]) for c in order_b], dtype=float)
        ax_b.barh(yb, vals, left=left, height=0.62, color=QCOL[q],
                  edgecolor=fs.PALETTE["neutral_dark"], lw=0.4, label=QLAB[q])
        left = left + vals
    star_dx = 0.02 * float(max(left))
    for i, c in enumerate(order_b):
        m = by_comp[c]["marker"]
        if m:
            ax_b.text(left[i] + star_dx, yb[i], m, ha="left", va="center",
                      fontsize=MARKER_PT, color=MARKER_COLOR, zorder=6)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([fs.element_label(c) for c in order_b], fontsize=5.0)
    ax_b.set_xlim(0, float(max(left)) * 1.08)
    ax_b.set_ylim(-0.6, len(order_b) - 0.4)
    ax_b.set_xlabel("Number of cell types", fontsize=5.8)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.145), ncol=2,
                handletextpad=0.25, borderaxespad=0.0, labelspacing=0.22,
                fontsize=5.2, columnspacing=1.0)
    fs.no_top_right(ax_b)

    _label_outliers(fig, ax_a, rows, labels)
    _label_highlight_arrows(ax_a, rows)
    fig.canvas.draw()
    pos_a, pos_b = ax_a.get_position(), ax_b.get_position()
    top_offset = 0.04 * pos_a.height
    fs.panel_label(ax_a, "a", x=-0.14, y=1.0 + top_offset / pos_a.height)
    fs.panel_label(ax_c, "c", x=-0.14, y=1.04)
    fs.panel_label(ax_b, "b", x=-0.14, y=1.0 + top_offset / pos_b.height)

    OUT_STG.mkdir(parents=True, exist_ok=True)
    OUT_STG.mkdir(parents=True, exist_ok=True)
    stem = OUT_STG / "Figure_S11"
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.eps", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(f"{stem}.png", dpi=720, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"[figS11_v3] exported: {stem}.{{pdf,eps,png}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
