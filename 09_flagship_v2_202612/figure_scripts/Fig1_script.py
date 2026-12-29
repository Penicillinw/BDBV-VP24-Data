#!/usr/bin/env python
"""Fig. 1 (SciRep v2 polish) — comprehensive upgrade addressing every author request:
  (a) Relaxed residue-call matrix: wider cells & smaller count font so 3263/3261/3260
      sit comfortably inside each box with generous padding and clear row/line spacing.
  (b) Mutation labels unified to N135Q, R140H, V141A, Q184R (no arrow symbols); clean
      gutters strictly outside the protein close-up inside the dashed zoom frame.
  (c) Phylogeny-native redesign:
      - c1: IQ-TREE 2.4.0 Q.plant+G4 ML phylogram (proportional branch lengths + scale
            bar, UFBoot 100/95/79, Anc(B,T)/Anc(B,T,E) node markers, direct above-branch
            two-step substitution labels N135Q, V141A and P83S* with no arrow callouts).
      - c2: Compact T1–T5 ΔAIC strip + IQ-TREE AU-test significance (10,000 RELL;
            T4/T5 significantly excluded, p-AU <= 0.0011; † marker).
      - c3: Marginal empirical-Bayes ASR heatmap ordered top-to-bottom matching c1
            (BDBV obs -> Anc(B,T) -> Anc(B,T,E) -> EBOV obs) with site-role brackets.
  (d) Left: PyMOL 4U2X 3-copy contact shell WITH translucent vdW protein surface shell
            matching Fig. 1b overview (rendered in pymol_fig1d/).
      Right: 16-haplotype compatibility landscape WITH Hamming-1 mutational lattice
            and bold dashed two-step evolutionary path PNRV -> PQRA -> SQHA.

Outputs exclusively to _coord/round_SCIREP_20261220/figpolish_v2_20261227/staging/Figures/.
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
import re
import sys
from pathlib import Path

import numpy as np

ROOT = _SUB
ROUND = _SUB
WORK = _SUB
if str(ROUND) not in sys.path:
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

import scirep_figstyle as fs

fs.apply_style()
mpl.rcParams["savefig.bbox"] = None
mpl.rcParams["savefig.pad_inches"] = 0.0

# --------------------------------------------------------------------------
# Read-only inputs
# --------------------------------------------------------------------------
PAN = _FIG_IN
SUMMARY = PAN / "vp24_six_species_summary.json"
WP4 = _SUB / "wp4_phylo_interface"
WP4_1_RERUN_DIR = WP4 / "iqtree_mafft_rerun_20261226"
WP4_1_RERUN_JSON = WP4_1_RERUN_DIR / "wp4_1_rerun_results.json"
WP4_1_RERUN_ASR = WP4_1_RERUN_DIR / "asr_focal_comparison.tsv"
WP4_1_OBS_ASR = WP4 / "wp4_1_marginal_asr_focal_sites.tsv"
WP4_2_CONTACT = WP4 / "wp4_2_4u2x_kpna156_contact_table.tsv"
WP4_2_COMBO = WP4 / "wp4_2_16_combo_compatibility.tsv"

AU_JSON = _FIG_IN / "stats_supplement_20261227.json"

PYMOL_B_DIR = _FIG_IN
OVERVIEW_PNG = PYMOL_B_DIR / "Fig1b_4U2X_overview.png"
ZOOM_PNG = PYMOL_B_DIR / "Fig1b_4U2X_zoom.png"
GEOMETRY_B_JSON = PYMOL_B_DIR / "Fig1b_4U2X_geometry.json"

PYMOL_D_DIR = _FIG_IN
CONTACT_PNG = PYMOL_D_DIR / "Fig1d_4U2X_contacts_shell.png"
GEOMETRY_D_JSON = PYMOL_D_DIR / "Fig1d_4U2X_shell_geometry.json"

STAGE_DIR = _OUT_MAIN
EMBED_DIR = STAGE_DIR / "embed"

CELL_BDBV = (fs.CORAL, fs.INK_CORAL)
CELL_TAFV_SHARED = (fs.PEACH, fs.INK_PEACH)
CELL_BOMBALI = (fs.CYAN, fs.INK_CYAN)
CELL_REST = (fs.LILAC, fs.INK_LILAC)
INK_FRAME = fs.NEUTRAL_BLACK
LEADER_GREY = fs.NEUTRAL_MID
CMAP_POST = fs.CMAP_POST
CHARGE_FILL = {0.0: fs.SKY, -0.9: fs.PEACH}
CHARGE_EDGE = {0.0: fs.INK_SKY, -0.9: fs.INK_PEACH}


def tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def lbl(ax, letter: str, x_mm: float, y_mm: float, rect_mm) -> None:
    rx, ry, rw, rh = rect_mm
    fs.panel_label(ax, letter, x=(x_mm - rx) / rw, y=(y_mm - ry) / rh)


# ==========================================================================
# (a) Six-species residue-call matrix + assembled motif (relaxed cells!)
# ==========================================================================
POSITIONS = [83, 135, 140, 141]
SPECIES_ORDER = ["BDBV", "EBOV", "SUDV", "TAFV", "RESTV", "BOMV"]
SPECIES_LABEL = {
    "BDBV": "Bundibugyo", "EBOV": "Ebola", "SUDV": "Sudan",
    "TAFV": "Tai Forest", "RESTV": "Reston", "BOMV": "Bombali",
}
ROW_PITCH = 1.12
CELL_W, CELL_H = 0.88, 0.92
X_MOTIF_RULE = 4.24
X_MOTIF = 5.26
XLIM_A = 6.26


def panel_a(ax) -> dict:
    blob = json.load(open(SUMMARY, encoding="utf-8"))
    species = blob["species"]
    ebov_major, bdbv_type = {}, {}
    for pos in POSITIONS:
        for holder, sp in ((ebov_major, "EBOV"), (bdbv_type, "BDBV")):
            counts = {k: v for k, v in
                      species[sp]["per_position_residue_counts"][str(pos)].items()
                      if k not in ("X", "-")}
            holder[pos] = max(counts, key=counts.get)

    n_rows = len(SPECIES_ORDER)
    y_top = (n_rows - 1) * ROW_PITCH + 0.30
    for i, sp in enumerate(SPECIES_ORDER):
        per = species[sp]["per_position_residue_counts"]
        y = y_top - i * ROW_PITCH
        for j, pos in enumerate(POSITIONS):
            resolved = {k: v for k, v in per[str(pos)].items() if k not in ("X", "-")}
            major = max(resolved, key=resolved.get)
            if sp == "BDBV" and major == bdbv_type[pos]:
                face, ink = CELL_BDBV
            elif major == bdbv_type[pos]:
                face, ink = CELL_TAFV_SHARED
            elif sp == "BOMV" and major != ebov_major[pos]:
                face, ink = CELL_BOMBALI
            else:
                face, ink = CELL_REST
            ax.add_patch(Rectangle((j + (1.0 - CELL_W) / 2, y + (1.0 - CELL_H) / 2),
                                   CELL_W, CELL_H, facecolor=face, edgecolor="white",
                                   lw=0.9, zorder=2))
            ax.text(j + 0.50, y + 0.67, major, ha="center", va="center",
                    fontsize=8.2, fontweight="bold", color=ink, zorder=4)
            ax.text(j + 0.50, y + 0.25, f"{resolved[major]:,}", ha="center",
                    va="center", fontsize=6.1, color=ink, zorder=4)

    y_bot = y_top - (n_rows - 1) * ROW_PITCH
    ax.add_line(Line2D([X_MOTIF_RULE, X_MOTIF_RULE], [y_bot + 0.04, y_top + 0.96],
                       color=fs.NEUTRAL_LIGHT, lw=0.9, zorder=1))
    for i, sp in enumerate(SPECIES_ORDER):
        mc = species[sp]["four_position_motif_counts"]
        dominant = max(mc, key=mc.get)
        ink = (CELL_BDBV if species[sp].get("carries_SQHA") else CELL_REST)[1]
        y = y_top - i * ROW_PITCH
        ax.text(X_MOTIF, y + 0.67, dominant, ha="center", va="center",
                fontsize=8.0, fontweight="bold" if species[sp].get("carries_SQHA") else "normal",
                color=ink, zorder=4)
        ax.text(X_MOTIF, y + 0.25, f"{mc[dominant]:,}", ha="center",
                va="center", fontsize=6.5, color=ink, zorder=4)

    ax.text(X_MOTIF, y_top + 1.56, "Assembled\nmotif", ha="center", va="center",
            fontsize=7.3, color=fs.INK_LILAC, linespacing=1.18)
    for j, pos in enumerate(POSITIONS):
        ax.text(j + 0.50, y_top + 1.32, str(pos), ha="center", va="center",
                fontsize=8.0, color=fs.NEUTRAL_DARK, zorder=4)

    ax.set_xlim(0.0, XLIM_A)
    ax.set_ylim(y_bot - 0.10, y_top + 2.08)
    ax.set_xticks([])
    ax.set_yticks([y_top - i * ROW_PITCH + 0.50 for i in range(n_rows)])
    ax.set_yticklabels([f"{SPECIES_LABEL[s]} ({species[s]['sequences_assessed']:,})"
                        for s in SPECIES_ORDER])
    ax.tick_params(axis="y", length=0, pad=3.5, labelsize=7.5)
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("VP24 position (EBOV numbering)", fontsize=7.9)
    ax.xaxis.set_label_coords(0.5 * len(POSITIONS) / XLIM_A + 0.02, -0.04)

    key = [("BDBV", CELL_BDBV[0]), ("Shared", CELL_TAFV_SHARED[0]),
           ("Bombali", CELL_BOMBALI[0]), ("Other", CELL_REST[0])]
    handles = [Rectangle((0, 0), 1, 1, facecolor=col, edgecolor="none") for _, col in key]
    ax.legend(handles, [n for n, _ in key], loc="upper center",
              bbox_to_anchor=(0.5 * len(POSITIONS) / XLIM_A + 0.08, -0.14), ncol=4,
              frameon=False, fontsize=7.4, handlelength=0.90, handleheight=0.80,
              handletextpad=0.30, columnspacing=0.85, borderaxespad=0.0)
    return {"bdbv_type": bdbv_type}


# ==========================================================================
# (b) PDB 4U2X interface composite — unified labels N135Q/R140H/V141A/Q184R
# ==========================================================================
BOX_LW = 1.05
BOX_DASH = (2.8, 1.6)
BOX_PAD_FRAC = 0.030
CROP_WHITE = 0.990
CROP_WHITE_PAD = 0.012


def _crop(path: Path):
    raw = plt.imread(str(path))
    rgb = raw[..., :3].astype(float)
    ys, xs = np.where(rgb.min(axis=2) < CROP_WHITE)
    pad = int(round(CROP_WHITE_PAD * max(raw.shape[:2])))
    x0 = max(int(xs.min()) - pad, 0)
    x1 = min(int(xs.max()) + pad + 1, raw.shape[1])
    y0 = max(int(ys.min()) - pad, 0)
    y1 = min(int(ys.max()) + pad + 1, raw.shape[0])
    return raw[y0:y1, x0:x1], (x0, y0)


def panel_b(fig, rect_mm: tuple, geo: dict):
    x_mm, y_mm, w_mm, h_mm = rect_mm
    ax = fig.add_axes([x_mm / FIG_W, y_mm / FIG_H, w_mm / FIG_W, h_mm / FIG_H])
    ax.set_xlim(0.0, w_mm)
    ax.set_ylim(0.0, h_mm)
    ax.axis("off")

    ov_img, (ov_x0, ov_y0) = _crop(OVERVIEW_PNG)
    zm_img, (zm_x0, zm_y0) = _crop(ZOOM_PNG)
    ov_ratio = ov_img.shape[1] / ov_img.shape[0]
    zm_ratio = zm_img.shape[1] / zm_img.shape[0]

    gap = 2.8
    # Generous side gutters so R140H/N135Q/V141A/Q184R sit cleanly outside the sticks
    zm_pad_l, zm_pad_r, zm_pad_tb = 9.4, 9.8, 1.4
    max_img_h = h_mm - 0.8 - 2.0 * zm_pad_tb
    img_h = min((w_mm - gap - zm_pad_l - zm_pad_r) / (ov_ratio + zm_ratio), max_img_h)
    ov_w, zm_img_w = img_h * ov_ratio, img_h * zm_ratio
    zm_frame_w = zm_img_w + zm_pad_l + zm_pad_r
    zm_frame_h = img_h + 2.0 * zm_pad_tb
    total = ov_w + gap + zm_frame_w
    x_base = 0.5 * (w_mm - total)
    y_frame = 0.5 * (h_mm - zm_frame_h)
    y_ov = 0.5 * (h_mm - img_h)
    ov_rect = (x_base, y_ov, ov_w, img_h)
    zm_rect = (x_base + ov_w + gap, y_frame, zm_frame_w, zm_frame_h)
    zm_img_rect = (zm_rect[0] + zm_pad_l, zm_rect[1] + zm_pad_tb, zm_img_w, img_h)

    def image_axes(rect, img):
        a = fig.add_axes([(x_mm + rect[0]) / FIG_W, (y_mm + rect[1]) / FIG_H,
                          rect[2] / FIG_W, rect[3] / FIG_H])
        a.imshow(img, interpolation="lanczos")
        a.set_xticks([])
        a.set_yticks([])
        for s in ("top", "right", "left", "bottom"):
            a.spines[s].set_visible(False)
        return a

    image_axes(ov_rect, ov_img)
    image_axes(zm_img_rect, zm_img)
    ax.set_zorder(6)
    ax.patch.set_visible(False)

    def to_mm(rect, px, py, size_px):
        return (rect[0] + px / size_px[0] * rect[2],
                rect[1] + (1.0 - py / size_px[1]) * rect[3])

    ov = geo["overview"]
    ov_size = (ov_img.shape[1], ov_img.shape[0])
    fx0, fy0, fx1, fy1 = ov["focus_bbox_px"]
    pad_px = BOX_PAD_FRAC * ov_size[0]
    bx0, by1 = to_mm(ov_rect, fx0 - pad_px - ov_x0, fy0 - pad_px - ov_y0, ov_size)
    bx1, by0 = to_mm(ov_rect, fx1 + pad_px - ov_x0, fy1 + pad_px - ov_y0, ov_size)
    bx0, bx1 = (max(bx0, ov_rect[0]), min(bx1, ov_rect[0] + ov_rect[2]))
    by0, by1 = (max(by0, ov_rect[1]), min(by1, ov_rect[1] + ov_rect[3]))
    ax.add_patch(Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fill=False,
                           edgecolor=INK_FRAME, lw=BOX_LW, ls=(0, BOX_DASH), zorder=5))
    ax.add_patch(Rectangle((zm_rect[0], zm_rect[1]), zm_rect[2], zm_rect[3],
                           fill=False, edgecolor=INK_FRAME, lw=BOX_LW, ls=(0, BOX_DASH), zorder=5))
    for y_from, y_to in ((by1, zm_rect[1] + zm_rect[3]), (by0, zm_rect[1])):
        ax.add_line(Line2D([bx1, zm_rect[0]], [y_from, y_to], color=INK_FRAME,
                           lw=BOX_LW, solid_capstyle="butt", zorder=5))

    zm = geo["zoom"]
    zm_size = (zm_img.shape[1], zm_img.shape[0])
    fs_pt = 7.6
    # Unified mutation format: R140H, N135Q, V141A, Q184R (no arrows!)
    side_plan = {
        "R140H": ("left", zm_frame_h * 0.84),
        "E475": ("left", zm_frame_h * 0.62),
        "Y477": ("left", zm_frame_h * 0.42),
        "R398": ("left", zm_frame_h * 0.13),
        "N135Q": ("right", zm_frame_h * 0.84),
        "V141A": ("right", zm_frame_h * 0.63),
        "D480": ("right", zm_frame_h * 0.43),
        "Q184R": ("right", zm_frame_h * 0.19),
    }
    x_left_text = zm_rect[0] + 1.0
    x_right_text = zm_rect[0] + zm_rect[2] - 1.0
    for lab in zm["labels"]:
        disp = lab["text"].replace("\u2192", "")
        px, py = to_mm(zm_img_rect, lab["x_px"] - zm_x0, lab["y_px"] - zm_y0, zm_size)
        colour = fs.INK_CORAL if lab["role"] == "viral" else fs.NEUTRAL_DARK
        side, rel_y = side_plan.get(disp, ("right" if lab["role"] == "viral" else "left", py - zm_rect[1]))
        ty = min(max(zm_rect[1] + rel_y, zm_rect[1] + 2.6), zm_rect[1] + zm_rect[3] - 2.6)
        est_w = len(disp) * fs_pt / 72.0 * 25.4 * 0.60
        if side == "left":
            lx = x_left_text + est_w + 0.6
            ax.add_line(Line2D([px, lx], [py, ty], color=LEADER_GREY, lw=0.45, zorder=5))
            ax.text(x_left_text, ty, disp, ha="left", va="center",
                    fontsize=fs_pt, fontweight="bold" if lab["role"] == "viral" else "normal",
                    color=colour, zorder=7)
        else:
            lx = x_right_text - est_w - 0.6
            ax.add_line(Line2D([px, lx], [py, ty], color=LEADER_GREY, lw=0.45, zorder=5))
            ax.text(x_right_text, ty, disp, ha="right", va="center",
                    fontsize=fs_pt, fontweight="bold" if lab["role"] == "viral" else "normal",
                    color=colour, zorder=7)
    return ax


# ==========================================================================
# (c) Phylogeny-native composite:
#     c1 = IQ-TREE 2.4.0 Q.plant+G4 ML phylogram + UFBoot + mapped mutations
#     c2 = Compact T1–T5 ΔAIC + AU-test exclusion badges
#     c3 = Marginal empirical-Bayes ASR heatmap (aligned top-to-bottom with tree!)
# ==========================================================================
def parse_mfp_branches(rerun: dict) -> dict[str, float]:
    """Read exact IQ-TREE Q.plant+G4 branch lengths from wp4_1_mfp.treefile."""
    nwk = rerun["iqtree"]["mfp"]["tree_newick"]
    def grab(pat):
        m = re.search(pat, nwk)
        assert m, f"pattern not found: {pat} in {nwk}"
        return float(m.group(1))
    return {
        "BDBV": grab(r"BDBV\|VP24\|251aa:([0-9.]+)"),
        "TAFV": grab(r"TAFV\|VP24\|251aa:([0-9.]+)"),
        "EBOV": grab(r"EBOV\|VP24\|251aa:([0-9.]+)"),
        "SUDV": grab(r"SUDV\|VP24\|251aa:([0-9.]+)"),
        "RESTV": grab(r"RESTV\|VP24\|251aa:([0-9.]+)"),
        "BOMV": grab(r"BOMV\|VP24\|251aa:([0-9.]+)"),
        "N_SR": grab(r"\)79:([0-9.]+)"),
        "N_SRB": grab(r"\)95:([0-9.]+)"),
        "N_BT": grab(r"\)100:([0-9.]+)"),
    }


def panel_c(ax_tree, ax_daic, ax_asr) -> dict:
    rerun = json.load(open(WP4_1_RERUN_JSON, encoding="utf-8"))
    au_blob = json.load(open(AU_JSON, encoding="utf-8"))
    au_rows = {r["tree"]: r for r in au_blob["iqtree_au"]["mfp_model"]["rows"]}
    bl = parse_mfp_branches(rerun)
    ufb = rerun["iqtree"]["mfp"]["ufboot_splits"]

    # --- c1: ML phylogram (midpoint-split display of unrooted T1 across the 95% split)
    split_half = bl["N_SRB"] / 2.0
    x_root = 0.0
    x_bte = x_root + split_half
    x_bt = x_bte + bl["N_BT"]
    x_srb = x_root + split_half
    x_sr = x_srb + bl["N_SR"]

    # Tip y positions (top to bottom): BDBV, TAFV, EBOV, BOMV, RESTV, SUDV
    y_bdbv, y_tafv, y_ebov = 5.15, 4.05, 2.95
    y_bomv, y_restv, y_sudv = 2.0, 1.0, 0.0
    y_bt = 0.5 * (y_bdbv + y_tafv)
    y_bte = 0.5 * (y_bt + y_ebov)
    y_sr = 0.5 * (y_restv + y_sudv)
    y_srb = 0.5 * (y_bomv + y_sr)

    def draw_l(x0, y0, x1, y1, col=fs.NEUTRAL_DARK, lw=1.15, z=3):
        ax_tree.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round", zorder=z)

    # Highlight two-step path (N_BTE -> N_BT -> BDBV)
    draw_l(x_root, y_bte, x_root, y_srb, col=fs.NEUTRAL_MID, lw=1.05, z=2)
    draw_l(x_root, y_bte, x_bte, y_bte, col=fs.NEUTRAL_DARK, lw=1.15)
    draw_l(x_bte, y_bte, x_bte, y_ebov, col=fs.NEUTRAL_DARK, lw=1.15)
    draw_l(x_bte, y_ebov, x_bte + bl["EBOV"], y_ebov, col=fs.INK_SKY, lw=1.35)
    # Stem N_BTE -> N_BT (N135Q, V141A)
    draw_l(x_bte, y_bte, x_bte, y_bt, col=fs.INK_PEACH, lw=1.65, z=4)
    draw_l(x_bte, y_bt, x_bt, y_bt, col=fs.INK_PEACH, lw=1.85, z=4)
    # BDBV branch (P83S) & TAFV branch
    draw_l(x_bt, y_bt, x_bt, y_tafv, col=fs.NEUTRAL_DARK, lw=1.15)
    draw_l(x_bt, y_tafv, x_bt + bl["TAFV"], y_tafv, col=fs.INK_PEACH, lw=1.35)
    draw_l(x_bt, y_bt, x_bt, y_bdbv, col=fs.INK_CORAL, lw=1.65, z=4)
    draw_l(x_bt, y_bdbv, x_bt + bl["BDBV"], y_bdbv, col=fs.INK_CORAL, lw=1.85, z=4)
    # Outgroup clade (BOMV, RESTV, SUDV)
    draw_l(x_root, y_srb, x_srb, y_srb, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_srb, y_srb, x_srb, y_bomv, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_srb, y_bomv, x_srb + bl["BOMV"], y_bomv, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_srb, y_srb, x_srb, y_sr, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_srb, y_sr, x_sr, y_sr, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_sr, y_sr, x_sr, y_restv, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_sr, y_restv, x_sr + bl["RESTV"], y_restv, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_sr, y_sr, x_sr, y_sudv, col=fs.NEUTRAL_MID, lw=1.05)
    draw_l(x_sr, y_sudv, x_sr + bl["SUDV"], y_sudv, col=fs.NEUTRAL_MID, lw=1.05)

    # Tip labels with short motif tag for clarity
    tip_specs = [
        (x_bt + bl["BDBV"], y_bdbv, "BDBV (SQHA)", fs.INK_CORAL, "bold"),
        (x_bt + bl["TAFV"], y_tafv, "TAFV (PQQA)", fs.INK_PEACH, "normal"),
        (x_bte + bl["EBOV"], y_ebov, "EBOV (PNRV)", fs.INK_SKY, "normal"),
        (x_srb + bl["BOMV"], y_bomv, "BOMV (PNSV)", fs.NEUTRAL_DARK, "normal"),
        (x_sr + bl["RESTV"], y_restv, "RESTV (PNSV)", fs.NEUTRAL_DARK, "normal"),
        (x_sr + bl["SUDV"], y_sudv, "SUDV (QNRV)", fs.NEUTRAL_DARK, "normal"),
    ]
    for xt, yt, name, col, fw in tip_specs:
        ax_tree.plot([xt], [yt], marker="o", ms=3.4, mfc=col, mec="white", mew=0.35, zorder=5)
        ax_tree.text(xt + 0.009, yt, name, ha="left", va="center", fontsize=6.6, color=col, fontweight=fw)

    # Internal node markers matching ASR rows (labels cleanly off branches, zero overlap)
    ax_tree.plot([x_bt], [y_bt], marker="s", ms=4.0, mfc=fs.PEACH, mec=fs.INK_PEACH, mew=0.6, zorder=6)
    ax_tree.plot([x_bte], [y_bte], marker="s", ms=4.0, mfc=fs.SKY, mec=fs.INK_SKY, mew=0.6, zorder=6)
    ax_tree.text(x_bte + 0.009, y_bte - 0.08, "Anc(B,T,E)", ha="left", va="top",
                 fontsize=5.4, color=fs.INK_SKY, zorder=7)
    ax_tree.text(x_bt - 0.006, y_bt - 0.14, "Anc(B,T)", ha="right", va="top",
                 fontsize=5.4, color=fs.INK_PEACH, zorder=7)

    # UFBoot 1000 support labels (clear of branches and node text)
    ax_tree.text(x_bt + 0.008, y_bt, f"{ufb['BDBV,TAFV']}", ha="left", va="center",
                 fontsize=5.9, fontweight="bold", color=fs.INK_CORAL)
    ax_tree.text(x_root + 0.007, 0.5 * (y_bte + y_srb), f"{ufb['BDBV,EBOV,TAFV']}", ha="left", va="center",
                 fontsize=5.9, fontweight="bold", color=fs.NEUTRAL_DARK)
    ax_tree.text(x_sr + 0.007, y_sr + 0.10, f"{ufb['RESTV,SUDV']}", ha="left", va="bottom",
                 fontsize=5.8, color=fs.NEUTRAL_MID)

    # Direct above-branch two-step substitution labels (no arrows, no border boxes)
    ax_tree.text(x_bt - 0.007, y_bt + 0.16, "Step 1\nN135Q, V141A",
                 ha="right", va="bottom", multialignment="center", fontsize=5.7,
                 fontweight="bold", color=fs.INK_PEACH, linespacing=1.18, zorder=7)
    xm2 = x_bt + 0.5 * bl["BDBV"]
    ax_tree.text(xm2, y_bdbv + 0.16, "Step 2\nP83S*",
                 ha="center", va="bottom", multialignment="center", fontsize=5.7,
                 fontweight="bold", color=fs.INK_CORAL, linespacing=1.18, zorder=7)

    # Scale bar (0.05 substitutions/site)
    sb_x0, sb_y = 0.015, -0.58
    ax_tree.plot([sb_x0, sb_x0 + 0.05], [sb_y, sb_y], color=fs.NEUTRAL_BLACK, lw=1.15)
    ax_tree.plot([sb_x0, sb_x0], [sb_y - 0.06, sb_y + 0.06], color=fs.NEUTRAL_BLACK, lw=0.9)
    ax_tree.plot([sb_x0 + 0.05, sb_x0 + 0.05], [sb_y - 0.06, sb_y + 0.06], color=fs.NEUTRAL_BLACK, lw=0.9)
    ax_tree.text(sb_x0 + 0.025, sb_y - 0.14, "0.05 subst./site", ha="center", va="top",
                 fontsize=6.5, color=fs.NEUTRAL_DARK)

    ax_tree.set_xlim(-0.015, 0.545)
    ax_tree.set_ylim(-0.98, 6.22)
    ax_tree.axis("off")

    # --- c2: Compact ΔAIC + AU-test strip (T1..T5)
    mfp_eval = rerun["iqtree"]["topology_eval"]["mfp_model"]
    topos = mfp_eval["rows"]
    daic = np.array([float(t["delta_aic_vs_best"]) for t in topos], dtype=float)
    ll = np.array([float(t["loglik"]) for t in topos], dtype=float)
    order = sorted(range(len(topos)), key=lambda i: (daic[i], -ll[i]), reverse=True)
    vmax = float(daic.max())

    # Colour by AU-test confidence set (p-AU >= 0.05 retained; < 0.05 excluded)
    short_desc = {
        "T1": "T1 (BT)E",
        "T2": "T2 (RB)S",
        "T3": "T3 (SB)R",
        "T4": "T4 (BE)T†",
        "T5": "T5 (TE)B†",
    }
    for k, idx in enumerate(order):
        tag = topos[idx]["topology"].split("_")[0]
        pau = float(au_rows[tag]["p_AU"])
        best = daic[idx] == 0.0
        excl = pau < 0.05
        if best:
            fc, ec, tc, fw = fs.CYAN, fs.INK_CYAN, fs.INK_CYAN, "bold"
        elif excl:
            fc, ec, tc, fw = fs.CORAL, fs.INK_CORAL, fs.INK_CORAL, "bold"
        else:
            fc, ec, tc, fw = fs.SKY, fs.INK_SKY, fs.NEUTRAL_DARK, "normal"
        ax_daic.barh(k, daic[idx], height=0.56, color=fc, edgecolor=ec, linewidth=0.55, zorder=3)
        suffix = "†" if excl else ""
        ax_daic.text(max(daic[idx], 0.0) + 0.03 * vmax, k, f"{daic[idx]:.1f}{suffix}",
                     ha="left", va="center", fontsize=6.7, color=tc, fontweight=fw, zorder=4)
    ax_daic.set_yticks(np.arange(len(topos)))
    ax_daic.set_yticklabels([short_desc[topos[i]["topology"].split("_")[0]] for i in order],
                            fontsize=6.9)
    ax_daic.tick_params(axis="y", length=0, pad=2.5)
    ax_daic.set_ylim(-0.62, len(topos) - 0.38)
    ax_daic.set_xlim(0.0, vmax * 1.38)
    ax_daic.set_xticks([0, 20, 40, 60])
    ax_daic.set_xlabel("ΔAIC († P-AU < 0.05)", fontsize=7.4)
    ax_daic.tick_params(axis="x", labelsize=7.0)
    fs.style_ax(ax_daic)

    # --- c3: Marginal empirical-Bayes ASR heatmap (aligned top-to-bottom: BDBV -> EBOV!)
    obs_rows = sorted(tsv(WP4_1_OBS_ASR), key=lambda r: int(r["site_1based"]))
    sites = [int(r["site_1based"]) for r in obs_rows]
    obs_by_site = {int(r["site_1based"]): r for r in obs_rows}
    asr_rows = [r for r in tsv(WP4_1_RERUN_ASR) if r["model_tag"] == "mfp_model"]
    asr_map = {(r["node"], int(r["site_1based"])): (r["new_MAP"], float(r["new_P"])) for r in asr_rows}

    node_specs = [
        ("EBOV (obs)", None, "EBOV"),
        ("Anc(B,T,E)", "N_BTE", None),
        ("Anc(B,T)", "N_BT", None),
        ("BDBV (obs)", None, "BDBV"),
    ]
    n_row, n_col = len(node_specs), len(sites)
    pgrid = np.full((n_row, n_col), np.nan)
    letters = [[""] * n_col for _ in range(n_row)]
    for i, (_, node_key, obskey) in enumerate(node_specs):
        for j, s in enumerate(sites):
            if obskey is not None:
                letters[i][j] = obs_by_site[s][obskey]
            else:
                letters[i][j], pgrid[i, j] = asr_map[(node_key, s)]

    vmin, vmax_p = 0.35, 1.0
    for i in range(n_row):
        for j in range(n_col):
            p = pgrid[i, j]
            if np.isnan(p):
                face, tcol = fs.NEUTRAL_FAINT, fs.NEUTRAL_BLACK
            else:
                face = CMAP_POST(min(max((p - vmin) / (vmax_p - vmin), 0.0), 1.0))
                rgb = to_rgb(face)
                lum = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
                tcol = fs.NEUTRAL_BLACK if lum > 0.58 else "white"
            ax_asr.add_patch(Rectangle((j + 0.06, i + 0.07), 0.88, 0.86,
                                       facecolor=face, edgecolor="white", lw=0.9, zorder=2))
            if np.isnan(p):
                ax_asr.text(j + 0.5, i + 0.5, letters[i][j], ha="center", va="center",
                            fontsize=8.6, fontweight="bold", color=tcol, zorder=4)
            else:
                ax_asr.text(j + 0.5, i + 0.66, letters[i][j], ha="center", va="center",
                            fontsize=8.6, fontweight="bold", color=tcol, zorder=4)
                ax_asr.text(j + 0.5, i + 0.26, f"{p:.2f}", ha="center", va="center",
                            fontsize=6.7, color=tcol, zorder=4)
    # Subtle column role tags above ASR grid
    role_tags = [(0.5, "tip", fs.INK_CORAL), (1.5, "stem", fs.INK_PEACH),
                 (2.5, "unres.", fs.NEUTRAL_MID), (3.5, "stem", fs.INK_PEACH), (4.5, "unres.", fs.NEUTRAL_MID)]
    for xx, txt, col in role_tags:
        ax_asr.text(xx, n_row + 0.14, txt, ha="center", va="bottom", fontsize=5.8, color=col)
    ax_asr.set_xlim(0, n_col)
    ax_asr.set_ylim(0, n_row + 0.42)
    ax_asr.set_xticks([j + 0.5 for j in range(n_col)])
    ax_asr.set_xticklabels([str(s) for s in sites], fontsize=7.2)
    ax_asr.set_yticks([i + 0.5 for i in range(n_row)])
    ax_asr.set_yticklabels([s[0] for s in node_specs], fontsize=7.0)
    ax_asr.tick_params(axis="both", length=0, pad=2.5)
    for s in ("top", "right", "left", "bottom"):
        ax_asr.spines[s].set_visible(False)
    ax_asr.set_xlabel("VP24 position", labelpad=2.0, fontsize=7.4)

    return {
        "model": mfp_eval["model"],
        "ufboot": ufb,
        "au_p": {k: v["p_AU"] for k, v in au_rows.items()},
        "branch_lengths": bl,
    }


# ==========================================================================
# (d) Translucent-shell 4U2X 3-copy contacts + 2^4 evolutionary haplotype path
# ==========================================================================
def panel_d(fig, ax_contact, ax_combo) -> dict:
    contacts = tsv(WP4_2_CONTACT)
    combo = tsv(WP4_2_COMBO)
    geo_d = json.load(open(GEOMETRY_D_JSON, encoding="utf-8"))

    ax_contact.axis("off")
    ax_contact.set_xlim(0.0, D1_W)
    ax_contact.set_ylim(0.0, AX_H_3)

    img, (cx0, cy0) = _crop(CONTACT_PNG)
    ratio = img.shape[1] / img.shape[0]
    legend_w = 27.5
    img_h = min(AX_H_3 - 1.0, (D1_W - legend_w) / ratio)
    img_w = img_h * ratio
    img_x, img_y = 14.0, (AX_H_3 - img_h) / 2.0
    a_img = fig.add_axes([(D1_X + img_x) / FIG_W, (R3_BOT + img_y) / FIG_H,
                          img_w / FIG_W, img_h / FIG_H])
    a_img.imshow(img, interpolation="lanczos")
    a_img.set_xticks([])
    a_img.set_yticks([])
    for s in ("top", "right", "left", "bottom"):
        a_img.spines[s].set_visible(False)
    ax_contact.set_zorder(6)
    ax_contact.patch.set_visible(False)

    cmap_d = geo_d["colour_map"]
    fs_pt = 7.2
    label_plan_d = {
        "E475": ("left", 31.2, "E475", fs.NEUTRAL_DARK),
        "L390": ("left", 14.2, "L390 (2/3)", fs.INK_CYAN),
        "D480": ("right", 33.4, "D480", fs.NEUTRAL_DARK),
        "Y477": ("right", 25.6, "Y477", fs.NEUTRAL_DARK),
        "E489": ("right", 17.8, "E489 (1/3)", fs.INK_PEACH),
        "M436": ("right", 10.0, "M436", fs.NEUTRAL_DARK),
    }
    x_l_d = img_x - 1.5
    x_r_d = img_x + img_w + 0.8
    for lab in geo_d["focal_partners"]:
        if lab["text"] not in label_plan_d:
            continue
        px = img_x + (lab["x_px"] - cx0) / img.shape[1] * img_w
        py = img_y + (1.0 - (lab["y_px"] - cy0) / img.shape[0]) * img_h
        side, ty, disp, col = label_plan_d[lab["text"]]
        if side == "left":
            ax_contact.add_line(Line2D([px, x_l_d + 0.6], [py, ty], color=LEADER_GREY, lw=0.45, zorder=7))
            ax_contact.text(x_l_d, ty, disp, ha="right", va="center", fontsize=fs_pt, color=col, zorder=8)
        else:
            ax_contact.add_line(Line2D([px, x_r_d - 0.6], [py, ty], color=LEADER_GREY, lw=0.45, zorder=7))
            ax_contact.text(x_r_d, ty, disp, ha="left", va="center", fontsize=fs_pt, color=col, zorder=8)

    key = [
        ("3 copies (21/23)", cmap_d["copy3"], fs.INK_PERI),
        ("2 copies (L390)", cmap_d["copy2"], fs.INK_CYAN),
        ("1 copy (E489)", cmap_d["copy1"], fs.INK_PEACH),
        ("VP24 135/140/\n141/184", cmap_d["focal_coral"], fs.INK_CORAL),
    ]
    key_x = img_x + img_w + 18.0
    yy = AX_H_3 - 7.5
    for name, face, edge in key:
        ax_contact.add_patch(Rectangle((key_x, yy - 1.0), 2.2, 2.0, facecolor=face, edgecolor=edge, lw=0.5, zorder=8))
        va_m = "top" if "\n" in name else "center"
        ax_contact.text(key_x + 2.9, yy + (1.1 if "\n" in name else 0.0), name, ha="left", va=va_m,
                        fontsize=7.0, color=fs.NEUTRAL_BLACK, linespacing=1.18, zorder=8)
        yy -= 4.4 if "\n" not in name else 5.6

    # --- d2: 2^4 evolutionary haplotype landscape with Hamming-1 lattice + 2-step trajectory!
    dvol = np.array([float(r["sum_abs_dVol_A3"]) for r in combo])
    blos = np.array([float(r["BLOSUM62_delta_vs_EBOV"]) for r in combo])
    dchg = np.array([float(r["net_dCharge"]) for r in combo])
    ncon = np.array([int(r["n_contact_le5A_mut"]) for r in combo])
    bits = [r["bits_83_135_140_141"] for r in combo]
    haps = [r["haplotype"] for r in combo]
    notes = [r["note"] for r in combo]
    idx_of = {h: i for i, h in enumerate(haps)}

    # Draw subtle Hamming-1 lattice edges across the 16 combinatorial states
    for i in range(len(combo)):
        for j in range(i + 1, len(combo)):
            if sum(a != b for a, b in zip(bits[i], bits[j])) == 1:
                ax_combo.plot([dvol[i], dvol[j]], [blos[i], blos[j]],
                              color=fs.NEUTRAL_LIGHT, lw=0.45, alpha=0.55, zorder=1)

    # Highlight inferred two-step phylogenetic trajectory: PNRV -> PQRA (stem N135Q+V141A) -> SQHA (+P83S, R140H)
    i0, i1, i2 = idx_of["PNRV"], idx_of["PQRA"], idx_of["SQHA"]
    ax_combo.add_patch(FancyArrowPatch((dvol[i0], blos[i0]), (dvol[i1], blos[i1]),
                                       arrowstyle="-|>", mutation_scale=7.5, lw=1.2,
                                       ls="--", color=fs.INK_PEACH, shrinkA=4, shrinkB=5.5, zorder=3))
    ax_combo.add_patch(FancyArrowPatch((dvol[i1], blos[i1]), (dvol[i2], blos[i2]),
                                       arrowstyle="-|>", mutation_scale=7.5, lw=1.2,
                                       ls="--", color=fs.INK_CORAL, shrinkA=5.5, shrinkB=6.5, zorder=3))

    size_map = {0: 16.0, 1: 32.0, 2: 52.0, 3: 78.0}
    for k in range(len(combo)):
        is_nat = notes[k] == "BDBV_natural"
        is_stem = haps[k] == "PQRA"
        ax_combo.scatter(dvol[k], blos[k], s=size_map.get(int(ncon[k]), 30.0),
                         c=fs.CORAL if is_nat else CHARGE_FILL.get(float(dchg[k]), fs.LILAC),
                         edgecolors=fs.INK_CORAL if is_nat else (fs.INK_PEACH if is_stem else CHARGE_EDGE.get(float(dchg[k]), fs.NEUTRAL_DARK)),
                         linewidths=1.15 if (is_nat or is_stem) else 0.55,
                         zorder=5 if (is_nat or is_stem) else 4)

    xmax = float(dvol.max())
    ax_combo.set_xlim(-0.10 * xmax, xmax * 1.16)
    ax_combo.set_ylim(float(blos.min()) * 1.44, 4.2)
    ax_combo.set_xlabel("Cumulative |Δ side-chain volume| (Å³)", fontsize=7.6)
    ax_combo.set_ylabel("Δ BLOSUM62 vs EBOV", fontsize=7.6)
    ax_combo.tick_params(labelsize=7.2)
    fs.style_ax(ax_combo)

    # Clean non-overlapping labels for PNRV, PQRA (stem proxy), and SQHA
    ax_combo.annotate("PNRV", xy=(dvol[i0], blos[i0]), xytext=(0, -11), textcoords="offset points",
                      fontsize=7.2, color=fs.INK_SKY, ha="center", va="top",
                      arrowprops=dict(arrowstyle="-", lw=0.5, color=LEADER_GREY, shrinkB=2.0))
    ax_combo.annotate("PQRA\n(stem*)", xy=(dvol[i1], blos[i1]), xytext=(14, 10), textcoords="offset points",
                      fontsize=6.5, color=fs.INK_PEACH, ha="left", va="bottom",
                      bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
                      arrowprops=dict(arrowstyle="-", lw=0.5, color=fs.INK_PEACH, shrinkB=3.0))
    ax_combo.annotate("SQHA", xy=(dvol[i2], blos[i2]), xytext=(0, -13), textcoords="offset points",
                      fontsize=7.4, color=fs.INK_CORAL, fontweight="bold", ha="center", va="top",
                      arrowprops=dict(arrowstyle="-", lw=0.5, color=LEADER_GREY, shrinkB=2.5))

    chandles = [
        Line2D([0], [0], marker="o", ls="none", ms=4.2, mfc=CHARGE_FILL[0.0], mec=CHARGE_EDGE[0.0], mew=0.55, label="Δ net charge 0"),
        Line2D([0], [0], marker="o", ls="none", ms=4.2, mfc=CHARGE_FILL[-0.9], mec=CHARGE_EDGE[-0.9], mew=0.55, label="Δ net charge −0.9"),
        Line2D([0], [0], marker="o", ls="none", ms=4.5, mfc=fs.CORAL, mec=fs.INK_CORAL, mew=0.9, label="Natural SQHA"),
        Line2D([0], [0], color=fs.INK_CORAL, lw=1.1, ls="--", label="2-step path"),
    ]
    ax_combo.legend(handles=chandles, loc="lower left", frameon=False,
                    fontsize=6.7, handletextpad=0.35, borderaxespad=0.1, labelspacing=0.32)
    return {"n_contacts": len(contacts), "n_combo": len(combo)}


# ==========================================================================
# Layout (180 × 192 mm — airy, crisp, single-page A4 ready!)
# ==========================================================================
FIG_W = 180.0
LABEL_PAD, LABEL_H, GAP = 2.0, 3.8, 1.4
AX_H_1, AX_H_2, AX_H_3 = 50.0, 40.0, 44.0

R3_BOT = 12.5
R3_LABEL = R3_BOT + AX_H_3 + LABEL_PAD
R2_BOT = R3_LABEL + LABEL_H + 10.5
R2_LABEL = R2_BOT + AX_H_2 + LABEL_PAD
R1_BOT = R2_LABEL + LABEL_H + 13.5
R1_LABEL = R1_BOT + AX_H_1 + LABEL_PAD
FIG_H = R1_LABEL + LABEL_H + 1.0

A_X, A_W = 24.5, 58.0
B_X, B_W = 87.0, 90.0
C_TREE_X, C_TREE_W = 5.5, 76.5
C_DAIC_X, C_DAIC_W = 94.5, 27.5
C_ASR_X, C_ASR_W = 137.0, 39.5
D1_X, D1_W = 6.5, 105.0
D2_X, D2_W = 126.5, 49.5


def build() -> None:
    geo_b = json.load(open(GEOMETRY_B_JSON, encoding="utf-8"))
    fig = plt.figure(figsize=fs.figsize(FIG_W, FIG_H))
    ax_at = lambda x, y, w, h: fig.add_axes([x / FIG_W, y / FIG_H, w / FIG_W, h / FIG_H])

    ax_a = ax_at(A_X, R1_BOT, A_W, AX_H_1)
    ax_c_tree = ax_at(C_TREE_X, R2_BOT, C_TREE_W, AX_H_2)
    ax_c_daic = ax_at(C_DAIC_X, R2_BOT, C_DAIC_W, AX_H_2 - 2.0)
    ax_c_asr = ax_at(C_ASR_X, R2_BOT, C_ASR_W, AX_H_2 - 2.0)
    ax_d1 = ax_at(D1_X, R3_BOT, D1_W, AX_H_3)
    ax_d2 = ax_at(D2_X, R3_BOT, D2_W, AX_H_3)

    panel_a(ax_a)
    info_c = panel_c(ax_c_tree, ax_c_daic, ax_c_asr)
    info_d = panel_d(fig, ax_d1, ax_d2)
    ax_b = panel_b(fig, (B_X, R1_BOT, B_W, AX_H_1), geo_b)

    lbl(ax_a, "a", 6.0, R1_LABEL, (A_X, R1_BOT, A_W, AX_H_1))
    lbl(ax_b, "b", B_X - 2.5, R1_LABEL, (B_X, R1_BOT, B_W, AX_H_1))
    lbl(ax_c_tree, "c", 6.0, R2_LABEL, (C_TREE_X, R2_BOT, C_TREE_W, AX_H_2))
    lbl(ax_d1, "d", 6.0, R3_LABEL, (D1_X, R3_BOT, D1_W, AX_H_3))

    out = fs.save_figure(fig, "Fig1", STAGE_DIR, EMBED_DIR)
    print(f"[fig1_v2] canvas {FIG_W:.1f} x {FIG_H:.1f} mm")
    for k, v in out.items():
        print(f"[fig1_v2] {k:10s} {v} ({Path(v).stat().st_size} B)")
    print("[fig1_v2] c:", json.dumps(info_c, ensure_ascii=False))
    print("[fig1_v2] d:", info_d)


if __name__ == "__main__":
    build()
