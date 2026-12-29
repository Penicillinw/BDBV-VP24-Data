"""Unified Scientific Reports figure styling module (refined 2026-12-20).

Strictly built from the author's six-hue pastel reference swatch:
  - Periwinkle  #9EAAD1  (RGB 158, 170, 209)  [primary cool]
  - Lilac       #DACFE5  (RGB 218, 207, 229)  [lavender / neutral]
  - Cyan        #CDE2E8  (RGB 205, 226, 232)  [mist teal-cyan / cool]
  - Sky         #C8D4E9  (RGB 200, 212, 233)  [pale slate-blue / cool]
  - Peach       #F5DBB6  (RGB 245, 219, 182)  [soft warm cream / conditional]
  - Coral       #F59790  (RGB 245, 151, 144)  [selective warm accent]

Four of the six swatches are cool hues; figures therefore lean cool-balanced and
airy, reserving coral and peach for meaningful highlights and contrasts rather
than flooding entire panels with red-orange tones.

Typography and export contract:
  - Clean sans-serif (Arial / DejaVu Sans / Liberation Sans), 8-11 pt at final
    print width (180 mm double-column), sentence-case labels, bold lower-case
    panel identifiers (a), (b), (c), (d).
  - Top/right spines removed, frameless legends, no gridlines.
  - TrueType Type 42 font embedding (pdf.fonttype=42, ps.fonttype=42) with
    mpl_ps_type42_fix installed so 100% of EPS glyphshow calls hit /CharStrings.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EPSFIX_DIR = Path(__file__).resolve().parent
if str(EPSFIX_DIR) not in sys.path:
    sys.path.insert(0, str(EPSFIX_DIR))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import mpl_ps_type42_fix
mpl_ps_type42_fix.install()

# ---------------------------------------------------------------------------
# Author's six-hue pastel reference palette (exact uploaded HEX values)
# ---------------------------------------------------------------------------
PERI = "#9EAAD1"       # Periwinkle (primary cool: M1 main mass, reference, covered)
LILAC = "#DACFE5"      # Soft lavender (neutral / control / other / secondary)
CYAN = "#CDE2E8"       # Pale ice-cyan (cool companion / M3 / Hallmark / Bombali)
SKY = "#C8D4E9"        # Pale sky-blue (tertiary cool / background series / S1)
PEACH = "#F5DBB6"      # Soft peach/cream (M2 / conditional / partial / headroom)
CORAL = "#F59790"      # Soft coral/salmon (selective accent: BDBV, focal, knockouts)

# Harmonised darker inks (same hue families, crisp print contrast on white)
INK_PERI = "#3F4E8C"   # Deep periwinkle-indigo
INK_LILAC = "#685582"  # Muted plum-lavender
INK_CYAN = "#3B7482"   # Deep muted slate-teal
INK_SKY = "#4B6799"    # Mid slate-blue
INK_PEACH = "#966B2C"  # Warm muted ochre
INK_CORAL = "#B84A42"  # Deep muted coral
INK_CORAL2 = "#C95E55" # Mid-deep coral accent

# Cool-tinted neutrals (cleaner alongside pastel fills than harsh grey/black)
NEUTRAL_FAINT = "#ECEFF4"
NEUTRAL_LIGHT = "#D5DBE3"
NEUTRAL_MID = "#8A92A0"
NEUTRAL_DARK = "#4A5160"
NEUTRAL_BLACK = "#1E222A"

# Rich, cool-balanced colormaps built exclusively from the six-hue family
CMAP_COOL_SEQ = LinearSegmentedColormap.from_list(
    "sr_cool_seq", ["#F4F7FA", CYAN, SKY, PERI, INK_PERI]
)
CMAP_COOL_WARM = LinearSegmentedColormap.from_list(
    "sr_cool_warm", [INK_SKY, PERI, CYAN, "#FFFFFF", PEACH, CORAL]
)
CMAP_PERI_CORAL = LinearSegmentedColormap.from_list(
    "sr_peri_coral", [PERI, SKY, LILAC, PEACH, CORAL]
)
CMAP_PHASE = LinearSegmentedColormap.from_list(
    "sr_phase", [INK_PERI, PERI, SKY, CYAN, LILAC, PEACH, CORAL]
)
CMAP_DIVERGING = LinearSegmentedColormap.from_list(
    "sr_div", [INK_PERI, PERI, CYAN, "#F7F8FA", PEACH, CORAL, INK_CORAL2]
)
CMAP_CORR_COOL = LinearSegmentedColormap.from_list(
    "sr_corr_cool", [INK_CORAL2, CORAL, PEACH, "#F8F9FB", CYAN, SKY, PERI, INK_PERI]
)
CMAP_POST = LinearSegmentedColormap.from_list(
    "sr_post", ["#F5F4F8", LILAC, SKY, PERI, "#5E6DA8"]
)

MM_PER_IN = 25.4
DOUBLE_COL_MM = 180.0
DPI_PUB = 600
DPI_EMBED = 240


def mm(val: float) -> float:
    return val / MM_PER_IN


def figsize(w_mm: float, h_mm: float) -> tuple[float, float]:
    return (mm(w_mm), mm(h_mm))


def apply_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
        "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "ps.useafm": False,
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.0,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "xtick.major.width": 0.85,
        "ytick.major.width": 0.85,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "xtick.color": NEUTRAL_BLACK,
        "ytick.color": NEUTRAL_BLACK,
        "axes.edgecolor": NEUTRAL_BLACK,
        "axes.labelcolor": NEUTRAL_BLACK,
        "text.color": NEUTRAL_BLACK,
        "legend.frameon": False,
        "axes.grid": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
    })


def style_ax(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.spines["left"].set_color(NEUTRAL_BLACK)
    ax.spines["bottom"].set_color(NEUTRAL_BLACK)
    ax.tick_params(colors=NEUTRAL_BLACK, labelsize=8.0, width=0.85, length=2.8)


def panel_label(ax, letter: str, x: float = -0.14, y: float = 1.05, fontsize: float = 10.0) -> None:
    """Place bold lowercase panel label (a), (b), ... cleanly above panel."""
    ax.text(
        x, y, f"({letter})",
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        color=NEUTRAL_BLACK,
        va="bottom",
        ha="left",
    )


def save_figure(fig, stem: str, pub_dir: Path, embed_dir: Path | None = None, save_eps: bool = True) -> dict:
    pub_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    pdf_p = pub_dir / f"{stem}.pdf"
    png_p = pub_dir / f"{stem}.png"
    fig.savefig(str(pdf_p))
    fig.savefig(str(png_p), dpi=DPI_PUB)
    out["pdf"] = str(pdf_p)
    out["png"] = str(png_p)
    if save_eps:
        eps_p = pub_dir / f"{stem}.eps"
        fig.savefig(str(eps_p))
        out["eps"] = str(eps_p)
    if embed_dir is not None:
        embed_dir.mkdir(parents=True, exist_ok=True)
        emb_p = embed_dir / f"{stem}_embed.png"
        fig.savefig(str(emb_p), dpi=DPI_EMBED)
        out["embed_png"] = str(emb_p)
    plt.close(fig)
    return out


# Canonical sentence-case display names matching VJ v2 ELEMENT_CASE
CELL_DISPLAY = {
    "pdcs": "pDCs",
    "plasmacytoid dendritic cells": "pDCs",
    "enterocytes": "Enterocytes",
    "urothelial cells": "Urothelial cells",
    "kupffer cells": "Kupffer cells",
    "monocytes": "Monocytes",
    "macrophages": "Macrophages",
    "microglia": "Microglia",
    "vascular endothelial cells": "Vascular endothelial cells",
    "colonocytes": "Colonocytes",
    "hepatocytes": "Hepatocytes",
    "respiratory ciliated cells": "Respiratory ciliated cells",
    "ocular epithelial cells": "Ocular epithelial cells",
    "choroid plexus epithelial cells": "Choroid plexus epithelial cells",
    "leydig cells": "Leydig cells",
    "sertoli cells": "Sertoli cells",
    "rod photoreceptor cells": "Rod photoreceptor cells",
    "cone photoreceptor cells": "Cone photoreceptor cells",
    "retinal pigment epithelial cells": "Retinal pigment epithelial cells",
    "retinal bipolar cells": "Retinal bipolar cells",
    "retinal ganglion cells": "Retinal ganglion cells",
    "muller glia cells": "Müller glia cells",
    "müller glia cells": "Müller glia cells",
    "neutrophils": "Neutrophils",
    "plasma cells": "Plasma cells",
    "tuft cells": "Tuft cells",
    "extravillous trophoblasts": "Extravillous trophoblasts",
    "erythrocyte progenitors": "Erythrocyte progenitors",
    "erythrocytes": "Erythrocytes",
    "oocytes": "Oocytes",
    "myonuclei": "Myonuclei",
    "proximal tubular cells": "Proximal tubular cells",
    "epididymal efferent duct ciliated cells": "Epididymal efferent-duct ciliated cells",
}


def cell_label(name: str) -> str:
    k = name.strip().lower()
    if k in CELL_DISPLAY:
        return CELL_DISPLAY[k]
    if not name:
        return name
    return name[0].upper() + name[1:]
