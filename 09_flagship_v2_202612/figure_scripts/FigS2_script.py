#!/usr/bin/env python
"""Supplementary Fig. S3 (SciRep v2 polish) — relaxes horizontal gap between (a) and (b)
so panel (b)'s y-label 'Carrying S83/Q135/H140/A141' sits cleanly with (b), well clear of (a).
Outputs exclusively to figpolish_v2_20261227/staging/Supplementary_Figures/.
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

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import scirep_figstyle as S

S.apply_style()

PAN = _FIG_IN
IFACE = _FIG_IN / "interface_species.tsv"
CROSSDB = _FIG_IN / "g1b_summary.json"
STAGE_SI = _OUT_SI

PLOTTED = {117, 121, 124, 125, 134, 135, 137, 138, 140, 141, 184, 185, 186, 203, 217}
P83 = 83


def read_lines(path: Path):
    with open(path, encoding="utf-8") as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]


def main() -> int:
    W, H = 180.0, 76.0
    fig = plt.figure(figsize=S.figsize(W, H))
    # Generous wspace so (b)'s left labels stay cleanly attached to (b), well away from (a)
    ax_a = fig.add_axes([15.0 / W, 15.0 / H, 62.0 / W, 52.0 / H])
    ax_b = fig.add_axes([106.0 / W, 15.0 / H, 70.0 / W, 52.0 / H])

    # (a)
    rows = read_lines(IFACE)
    hdr = rows[0]
    i_pos, i_atoms, i_diff = hdr.index("ebov_full_pos"), hdr.index("n_contact_atoms"), hdr.index("bdbv_differs")
    data = [(int(r[i_pos]), int(r[i_atoms]), r[i_diff] == "True")
            for r in rows[1:] if int(r[i_pos]) in PLOTTED]
    data.sort(key=lambda t: t[1])
    y = np.arange(len(data) + 1)
    ax_a.barh(y[1:], [d[1] for d in data], height=0.72,
              color=[S.CORAL if d[2] else S.NEUTRAL_LIGHT for d in data], edgecolor="none")
    ax_a.plot([0], [y[0]], marker="x", ms=3.5, mew=0.9, color=S.NEUTRAL_DARK, linestyle="none")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([str(P83)] + [str(d[0]) for d in data], fontsize=6.6)
    ax_a.set_ylim(-0.8, len(y) - 0.2)
    ax_a.set_xlim(0, 118)
    ax_a.set_ylabel("VP24 residue", fontsize=8.0)
    ax_a.set_xlabel("Contact atoms (4U2X, three copies)", fontsize=7.8)
    ax_a.plot([], [], "s", ms=4.0, color=S.CORAL, label="BDBV differs from EBOV")
    ax_a.plot([], [], "s", ms=4.0, color=S.NEUTRAL_LIGHT, label="Identical across the six species")
    ax_a.legend(loc="lower right", bbox_to_anchor=(1.0, 0.02), handletextpad=0.35,
                labelspacing=0.25, borderaxespad=0.0, fontsize=6.4, frameon=False)
    S.style_ax(ax_a)
    S.panel_label(ax_a, "a", x=-0.20, y=1.05)

    # (b)
    cross = json.load(open(CROSSDB, encoding="utf-8"))
    other = ["EBOV", "SUDV", "RESTV", "TAFV", "BOMV"]
    sources = ["UniProt", "BV-BRC", "ENA", "NCBI VP24\ncensus"]
    summary = json.load(open(PAN / "vp24_six_species_summary.json", encoding="utf-8"))["species"]
    cells_by_row = {
        "BDBV": [
            (cross["uniprot"]["BDBV"]["n_with_all_four_bdbv_type"], cross["uniprot"]["BDBV"]["n_entries"]),
            (cross["bvbrc"]["BDBV"]["n_with_all_four_bdbv_type"], cross["bvbrc"]["BDBV"]["n_sequences_screened"]),
            (cross["ena"]["BDBV"]["n_with_all_four_bdbv_type"], cross["ena"]["BDBV"]["n_vp24_cds_called"]),
            (summary["BDBV"]["four_position_motif_counts"].get("SQHA", 0), summary["BDBV"]["sequences_assessed"]),
        ],
        "All other\northoebolaviruses": [
            (sum(cross["uniprot"][s]["n_with_all_four_bdbv_type"] for s in other), sum(cross["uniprot"][s]["n_entries"] for s in other)),
            (sum(cross["bvbrc"][s]["n_with_all_four_bdbv_type"] for s in other), sum(cross["bvbrc"][s]["n_sequences_screened"] for s in other)),
            (sum(cross["ena"][s]["n_with_all_four_bdbv_type"] for s in other), sum(cross["ena"][s]["n_vp24_cds_called"] for s in other)),
            (sum(summary[s]["four_position_motif_counts"].get("SQHA", 0) for s in other), sum(summary[s]["sequences_assessed"] for s in other)),
        ],
    }
    row_items = list(cells_by_row.items())
    for i, (_, cells) in enumerate(row_items):
        for j, (c, n) in enumerate(cells):
            warm = (c / n if n else 0.0) > 0.5
            ax_b.add_patch(Rectangle((j + 0.03, 1 - i + 0.05), 0.94, 0.90,
                                     facecolor=S.CORAL if warm else S.NEUTRAL_LIGHT,
                                     edgecolor="white", lw=0.9, zorder=2))
            ax_b.text(j + 0.50, 1 - i + 0.50, f"{c:,}/{n:,}", ha="center", va="center",
                      fontsize=7.3, fontweight="bold" if warm else "normal", zorder=3, color="#6B1D17" if warm else S.NEUTRAL_DARK)
    ax_b.set_xlim(0, 4)
    ax_b.set_ylim(-0.02, 2.02)
    ax_b.set_xticks([j + 0.50 for j in range(4)])
    ax_b.set_xticklabels(sources, fontsize=6.7)
    ax_b.set_yticks([1.50, 0.50])
    ax_b.set_yticklabels([r[0] for r in row_items], fontsize=6.7)
    ax_b.set_ylabel("Carrying S83/Q135/H140/A141", fontsize=7.6, labelpad=4.0)
    ax_b.tick_params(length=0, pad=3.0)
    for side in ("top", "right", "left", "bottom"):
        ax_b.spines[side].set_visible(False)
    ax_b.plot([], [], "s", ms=4.0, color=S.CORAL, label="Carries all four BDBV-type positions")
    ax_b.plot([], [], "s", ms=4.0, color=S.NEUTRAL_LIGHT, label="Does not carry the four positions")
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.45, -0.18), ncol=2,
                handletextpad=0.35, labelspacing=0.25, borderaxespad=0.0,
                columnspacing=1.1, fontsize=6.4, frameon=False)
    S.panel_label(ax_b, "b", x=-0.34, y=1.05)

    out = S.save_figure(fig, "Figure_S2", STAGE_SI, embed_dir=None, save_eps=True)
    print("[S3_v2] exported:", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
