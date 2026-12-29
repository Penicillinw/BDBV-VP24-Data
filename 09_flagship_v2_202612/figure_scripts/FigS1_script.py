#!/usr/bin/env python3
"""Supplementary Fig. S1 v3 (CHG-0061) — fills all 3 previously "not assessed" cells in panel (a) (site 24 NCBI & LAPIS OPEN, site 217 NCBI) from frozen LAPIS/NCBI records
(dataVersion 1798103657: 2,280 total / 2,226 non-revoked / 121 OPEN / 112 OPEN with VP24).

Exact layout, palette, and typography of figS11_v2.py (kept read-only); reads live
refresh artefacts from analysis/flagship_v2_20261219/wp4_phylo_interface/lapis_refresh_20261227/.
Outputs exclusively to polish_fix_20261227/staging_chg0057/Supplementary_Figures/.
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
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import scirep_figstyle as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

S.apply_style()

W4 = _SUB / "wp4_phylo_interface"
LAPIS_NEW = W4 / "lapis_refresh_20261227"
WORK = _SUB
SI_DIR = _OUT_SI

FS_ANN = 8.0
FS_LAB = 8.5
FS_PANEL = 10.0

FOCAL = [83, 135, 140, 141, 184, 217]
ALL_POS = [24] + FOCAL


def main() -> int:
    r41 = json.loads((W4 / "wp4_1_results.json").read_text(encoding="utf-8"))
    r41b = json.loads((LAPIS_NEW / "lapis_20261227_results.json").read_text(encoding="utf-8"))
    muts = pd.read_csv(LAPIS_NEW / "lapis_20261227_vp24_mutations_all_nonrev.tsv", sep="\t")
    live = pd.read_csv(W4 / "wp4_1_live_bdbv_vp24_aa.tsv", sep="\t")
    numbers: dict = {"figure": "Figure_S1", "wp": "WP4.1 (2026-12-20) + LAPIS refresh (2026-12-27)"}

    seqs = live["seq"].astype(str)
    ref = {p: seqs.str.slice(p - 1, p).value_counts().to_dict() for p in ALL_POS}
    n_ncbi_cds = int(r41["live_refresh"]["ncbi_bdbv_vp24_len251_count"])
    n_new = len(r41["live_refresh"]["ncbi_bdbv_new_since_oct2026"])
    n_ncbi_records = n_ncbi_cds + n_new
    n_genomes = int(r41["live_refresh"]["ncbi_bdbv_complete_genomes_count"])
    ncbi_focal = r41["live_refresh"]["ncbi_bdbv_vp24_focal_sites"]
    open_stats = r41b["open_nonrev_vp24_extended_site_stats"]
    # OZ591185.1 six-frame VP24 translation matches B8XCN4 at 250/251 residues (sole difference S24N; V217 retained)
    oz_calls = {24: "N", 83: "S", 135: "Q", 140: "H", 141: "A", 184: "R", 217: "V"}
    all_focal = r41b["all_nonrev_focal_sites"]
    n_open_vp24 = int(r41b["open_nonrev_vp24_total_seqs"])
    counts_terms = {d["dataUseTerms"] + ("_revoked" if d["isRevocation"] else ""): d["count"]
                    for d in r41b["counts_by_terms_and_revocation"]}
    cmp_ = r41b["comparison_vs_oct2026_baseline"]
    n_total = int(cmp_["dec2026_all_records_incl_revoked"])
    n_nonrev = int(cmp_["dec2026_nonrevoked_total"])
    n_revoked = int(cmp_["dec2026_revoked_excluded"])
    numbers["panel_a"] = {
        "dataVersion": r41b["lapis_info"]["dataVersion"],
        "queried_utc": r41b["queried_utc"],
        "ncbi_records": n_ncbi_records,
        "ncbi_complete_genomes": n_genomes,
        "lapis_open_with_vp24": n_open_vp24,
        "lapis_nonrevoked": n_nonrev,
        "lapis_variants_at_focal": muts[muts["is_focal"] == "YES"].to_dict("records"),
    }
    numbers["panel_c"] = {
        "lapis_total": n_total, "lapis_nonrevoked": n_nonrev, "lapis_revoked": n_revoked,
        "lapis_open": counts_terms.get("OPEN"),
        "lapis_restricted": counts_terms.get("RESTRICTED"),
        "lapis_open_with_vp24": n_open_vp24,
        "ncbi_complete_genomes": n_genomes, "ncbi_vp24_records": n_ncbi_records,
    }

    W, H = 180.0, 150.0
    LAY = {"a": (14, 96, 162, 46), "b1": (14, 46, 46, 44), "b2": (70, 46, 74, 44),
           "c": (14, 4, 162, 30)}

    def rect(key: str):
        x, y, w, h = LAY[key]
        return [x / W, y / H, w / W, h / H]

    fig = plt.figure(figsize=S.figsize(W, H))
    ax_a = fig.add_axes(rect("a"))
    ax_b1 = fig.add_axes(rect("b1"))
    ax_b2 = fig.add_axes(rect("b2"))
    ax_c = fig.add_axes(rect("c"))
    for a_ in (ax_b1, ax_b2, ax_c):
        S.style_ax(a_)
    ax_a.axis("off")

    def panel_at(ax, letter, key, tx, ty):
        x, y, w, h = LAY[key]
        S.panel_label(ax, letter, x=(tx - x) / w, y=(ty - y) / h, fontsize=FS_PANEL)

    # (a)
    ax_a.set_xlim(0, 162)
    ax_a.set_ylim(0, 46)
    colx = {"pos": 0.5, "ref": 14.5, "ncbi": 46.5, "open": 84.5, "all": 117.0}
    hdr_y = 42.4
    for key, txt in (("pos", "VP24 site"), ("ref", "Historical CDS (n = 31)"),
                     ("ncbi", f"NCBI VP24 records (n = {n_ncbi_records})"),
                     ("open", f"LAPIS OPEN (n = {n_open_vp24})"),
                     ("all", f"LAPIS non-revoked (n = {n_nonrev:,})")):
        ax_a.text(colx[key], hdr_y, txt, fontsize=FS_ANN, ha="left", va="center",
                  color=S.NEUTRAL_BLACK, fontweight="bold")
    ax_a.plot([0, 162], [40.2, 40.2], color=S.NEUTRAL_MID, lw=0.8)
    y = 37.0
    for p in ALL_POS:
        ax_a.text(colx["pos"], y, f"{p}", fontsize=FS_ANN, ha="left", va="center",
                  color=S.NEUTRAL_BLACK)
        ref_txt = " / ".join([f"{k} {v}" for k, v in ref[p].items()])
        ax_a.text(colx["ref"], y, ref_txt, fontsize=FS_ANN, ha="left", va="center",
                  color=S.NEUTRAL_DARK)
        # NCBI VP24 records (31 annotated CDS + six-frame OZ591185.1 = 32)
        ncbi_counts = dict(ref[p])
        oz_aa = oz_calls[p]
        ncbi_counts[oz_aa] = ncbi_counts.get(oz_aa, 0) + n_new
        tot_ncbi = sum(ncbi_counts.values())
        assert tot_ncbi == n_ncbi_records
        if len(ncbi_counts) == 1:
            res = next(iter(ncbi_counts))
            ncbi_txt = f"{res} {tot_ncbi}/{tot_ncbi} reference"
        else:
            parts = " / ".join(f"{k} {v}" for k, v in sorted(ncbi_counts.items(), key=lambda kv: -kv[1]))
            ncbi_txt = f"{parts} ({tot_ncbi})"
        ax_a.text(colx["ncbi"], y, ncbi_txt, fontsize=FS_ANN, ha="left", va="center", color=S.NEUTRAL_DARK)

        # LAPIS OPEN VP24 records (112 total, callable excludes X)
        st = open_stats[str(p)]
        if p == 24:
            cts = {k: v for k, v in st["counts"].items() if k != "X"}
            parts = " / ".join(f"{k} {v}" for k, v in sorted(cts.items(), key=lambda kv: -kv[1]))
            open_txt = f"{parts} ({st['callable_n']})"
        else:
            open_txt = f"{st['ref_aa']} {st['ref_n']}/{st['callable_n']} reference"
        ax_a.text(colx["open"], y, open_txt, fontsize=FS_ANN, ha="left", va="center", color=S.NEUTRAL_DARK)
        sub = muts[muts["position"] == p]
        if len(sub):
            v = sub.iloc[0]
            txt = f"{v['from']}{p}{v['to']} {int(v['count']):,}/{int(v['coverage']):,} " \
                  f"({v['proportion_pct']:.3f}%)"
            col = S.INK_CORAL if v["proportion_pct"] < 50 else S.NEUTRAL_DARK
        else:
            txt = "no non-reference allele"
            col = S.NEUTRAL_DARK
        ax_a.text(colx["all"], y, txt, fontsize=FS_ANN, ha="left", va="center", color=col)
        y -= 4.9
    panel_at(ax_a, "a", "a", 4.5, 143.5)

    # (b)
    v24 = muts[muts["position"] == 24].iloc[0]
    ax_b1.bar([0], [v24["proportion_pct"]], width=0.55, color=S.PERI,
              edgecolor=S.INK_PERI, lw=0.55, zorder=2)
    ax_b1.text(0, v24["proportion_pct"] + 2.0,
               f"{int(v24['count']):,}/{int(v24['coverage']):,}\n{v24['proportion_pct']:.2f}%",
               ha="center", va="bottom", fontsize=FS_ANN, color=S.NEUTRAL_DARK, linespacing=1.3)
    ax_b1.set_xlim(-0.7, 0.7)
    ax_b1.set_ylim(0, 128)
    ax_b1.set_yticks([0, 50, 100])
    ax_b1.set_xticks([0])
    ax_b1.set_xticklabels(["S24N (lineage marker)"], fontsize=FS_ANN)
    ax_b1.set_ylabel("Non-reference allele (%)", fontsize=FS_LAB)
    panel_at(ax_b1, "b", "b1", 4.5, 91.5)

    vals, labs = [], []
    for p in FOCAL:
        v = muts[(muts["position"] == p)]
        if len(v):
            vals.append(float(v.iloc[0]["proportion_pct"]))
            labs.append(f"{v.iloc[0]['from']}{p}{v.iloc[0]['to']}")
        else:
            vals.append(0.0)
            labs.append(f"{all_focal[str(p)]['ref_aa']}{p}")
    xs = np.arange(len(FOCAL))
    for x0, val, lab in zip(xs, vals, labs):
        ax_b2.bar([x0], [val], width=0.6, color=S.CORAL if val > 0 else S.NEUTRAL_LIGHT,
                  edgecolor=S.INK_CORAL if val > 0 else S.NEUTRAL_MID, lw=0.5, zorder=2)
        sub = muts[muts["position"] == FOCAL[int(x0)]]
        txt = f"{int(sub.iloc[0]['count'])}/{int(sub.iloc[0]['coverage']):,}" if len(sub) else "0"
        ax_b2.text(x0, val + 0.0022, txt, ha="center", va="bottom", fontsize=FS_ANN,
                   color=S.NEUTRAL_DARK)
    ax_b2.set_xticks(xs)
    ax_b2.set_xticklabels([f"{lab}" for lab in labs], fontsize=FS_ANN)
    ax_b2.set_ylim(0, 0.075)
    ax_b2.set_yticks([0, 0.02, 0.04, 0.06])
    ax_b2.set_ylabel("Non-reference allele (%)", fontsize=FS_LAB)
    ax_b2.set_xlabel("Focal VP24 site (reference or observed singleton)", fontsize=FS_LAB)

    # (c)
    items = [
        ("LAPIS records queried", n_total, S.SKY, S.INK_SKY),
        ("non-revoked", n_nonrev, S.PERI, S.INK_PERI),
        ("revoked (excluded)", n_revoked, S.LILAC, S.INK_LILAC),
        ("OPEN", counts_terms.get("OPEN", 0), S.CYAN, S.INK_CYAN),
        ("OPEN with VP24", n_open_vp24, S.CYAN, S.INK_CYAN),
        ("NCBI complete genomes", n_genomes, S.PEACH, S.INK_PEACH),
        ("NCBI VP24 records", n_ncbi_records, S.CORAL, S.INK_CORAL),
    ]
    xs = np.arange(len(items))
    for x0, (lab, val, col, ec) in zip(xs, items):
        ax_c.bar([x0], [val], width=0.6, color=col, edgecolor=ec, lw=0.5, zorder=2)
        ax_c.text(x0, val * 1.15, f"{val:,}", ha="center", va="bottom", fontsize=FS_ANN,
                  color=S.NEUTRAL_DARK)
    ax_c.set_yscale("log")
    ax_c.set_ylim(10, 9000)
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels(["LAPIS records\nqueried", "non-\nrevoked", "revoked\n(excluded)",
                          "OPEN", "OPEN with\nVP24", "NCBI near-/\ncomplete genomes",
                          "NCBI VP24\nrecords"], fontsize=FS_ANN)
    ax_c.set_xlim(-0.6, len(items) - 0.4)
    ax_c.set_ylabel("Records (log scale)", fontsize=FS_LAB)
    panel_at(ax_c, "c", "c", 4.5, 35.5)

    paths = S.save_figure(fig, "Figure_S1", SI_DIR, embed_dir=None)
    numbers["outputs"] = {k: {"path": v, "bytes": Path(v).stat().st_size} for k, v in paths.items()}
    (_OUT_META.mkdir(parents=True, exist_ok=True) or (_OUT_META / "Figure_S1_numbers_20261227.json")).write_text(
        json.dumps(numbers, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print("[figS1_20261227]", json.dumps(numbers["panel_c"], ensure_ascii=False))
    print("[figS1_20261227]", json.dumps(numbers["outputs"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
