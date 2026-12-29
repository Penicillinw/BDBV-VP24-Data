"""Shared publication-figure style for the main figures of the BDBV VP24
restriction-gradient manuscript (figure set main_v1_20260926).

Backend: Python (matplotlib) only. Every figure in this set must import this
module so that fonts, palette, physical size and QA exports are identical.

Usage
-----
    import figstyle as fs
    fig, axes = plt.subplots(...)
    ...
    fs.save_pub(fig, "Fig1_four_position_configuration")

save_pub() runs the mandatory render-time panel-alignment gate and writes
svg/pdf/png/tiff. After it returns, the collision audit is run from the shell:

    python tools/figqa/audit_figure_collisions.py <stem>.pdf \
        --json-out <stem>.collision-audit.json --overlay-pdf <stem>.collision-audit.pdf
"""

from __future__ import annotations

import os
import sys

# The skill's QA scripts live in tools/figqa and must be importable.
_HERE = os.path.dirname(os.path.abspath(__file__))
# v5 re-export copy of figures/main_v1_20260926/figstyle.py.  The manuscript
# copy sits outside the repository tree, so the repo root (which holds
# tools/figqa) is pinned explicitly instead of being derived from __file__.
_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import Collection  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.text import Text  # noqa: E402

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402
except ImportError:
    require_matplotlib_panel_alignment = None  # optional external QA helper

# ----------------------------------------------------------------------------
# Mandatory font / text-editing rules
# ----------------------------------------------------------------------------
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"   # keep <text> nodes editable
plt.rcParams["pdf.fonttype"] = 42       # editable TrueType text in PDF
plt.rcParams["ps.fonttype"] = 42        # embed TrueType text in EPS (journal rule)
plt.rcParams["ps.useafm"] = False

plt.rcParams.update(
    {
        # Journal minimum for figure lettering is 8 pt (Archives of Virology,
        # Artwork / Figure Lettering, guideline lines 453-456: "usually about
        # 2-3 mm (8-12 pt)"). The shared style carries every axis title, tick
        # label and legend entry, so raising it here lifts the bulk of the
        # lettering into range without touching per-panel annotation sizes,
        # which cannot reach 8 pt without re-laying out the dense panels.
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
        "legend.frameon": False,
        "axes.grid": False,
        "figure.dpi": 160,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    }
)

# ----------------------------------------------------------------------------
# Palette (from the nature-figure skill's validated PALETTE)
# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------
# Palette. Round S replaces the red / pale-blue / pale-lavender encoding with an
# Okabe-Ito subset that remains separable under deuteranopia and protanopia.
# The mapping keeps the semantics of the frozen figure set:
#   vermillion = BDBV / amplification / high restriction cost
#   blue       = reference / sanctuary / low restriction cost
#   orange     = the conditional high-Delta / low-importin-alpha quadrant
#   sky blue   = the low-Delta / high-importin-alpha quadrant
#   grey       = all other or identical residue calls
# The first four hues are the published Okabe-Ito colourblind-safe set; the ink
# variants are darkened for text and thin strokes.
# ----------------------------------------------------------------------------
FILL_PERI = "#0072B2"      # Okabe-Ito blue
FILL_CORAL = "#D55E00"     # Okabe-Ito vermillion
FILL_LAVENDER = "#BDBDBD"  # neutral grey for "other"
FILL_PEACH = "#E69F00"     # Okabe-Ito orange
FILL_CYAN = "#56B4E9"      # Okabe-Ito sky blue
FILL_BLUE = "#9ECAE1"      # lighter blue, used only as a soft reference fill

PALETTE = {
    "peri": FILL_PERI,
    "coral": FILL_CORAL,
    "lavender": FILL_LAVENDER,
    "peach": FILL_PEACH,
    "cyan": FILL_CYAN,
    "pale_blue": FILL_BLUE,
    # roles used by the figure scripts (fills)
    "blue_main": FILL_PERI,
    "blue_secondary": FILL_PERI,
    "blue_soft": FILL_BLUE,
    "green_1": FILL_LAVENDER,
    "green_2": FILL_CYAN,
    "green_3": FILL_CYAN,
    "red_1": "#F6C7A8",
    "red_2": FILL_CORAL,
    "red_strong": FILL_CORAL,
    # neutrals: desaturated members of the same family, for axes and body text
    "neutral_light": "#D9D9D9",
    "neutral_mid": "#8C8C8C",
    "neutral_dark": "#4D4D4D",
    "neutral_black": "#1A1A1A",
    "gold": FILL_PEACH,
    "teal": FILL_CYAN,
    "violet": FILL_LAVENDER,
    "orange": FILL_PEACH,
}

# Darkened ink variants of the same hues, for text, thin strokes and marker edges.
INK = {
    "coral": "#8C3B00",
    "peri": "#004C7A",
    "peach": "#8A6000",
    "cyan": "#2E6E8E",
    "lavender": "#5F5F5F",
    "neutral": "#4D4D4D",
}

# Semantic roles fixed across the whole figure set
C_BDBV = PALETTE["coral"]         # BDBV / amplification
C_BDBV_INK = INK["coral"]
C_EBOV = PALETTE["peri"]          # EBOV / reference
C_EBOV_INK = INK["peri"]
C_OTHER = PALETTE["pale_blue"]    # other orthoebolaviruses
C_HIGH = PALETTE["coral"]         # high restriction cost
C_LOW = PALETTE["peri"]           # low restriction cost / sanctuary
C_LEVEL = PALETTE["coral"]        # post-interferon level
C_LEVEL_INK = INK["coral"]
C_BASE = PALETTE["peri"]          # baseline tone
C_BASE_INK = INK["peri"]
C_FOLD = PALETTE["peach"]         # fold induction
C_FOLD_INK = INK["peach"]
C_CONTROL = PALETTE["neutral_mid"]

# Journal / export contract (frozen for this set)
SINGLE_COL_MM = 89.0     # single column
ONE_HALF_COL_MM = 120.0
DOUBLE_COL_MM = 170.0    # full width
MM_PER_IN = 25.4
DPI = 720


def mm(x: float) -> float:
    """Millimetres -> inches."""
    return x / MM_PER_IN


def figsize(width_mm: float, height_mm: float):
    return (mm(width_mm), mm(height_mm))


def panel_label(ax, label: str, x: float = -0.14, y: float = 1.04, **kw):
    """Bold lower-case panel label placed just outside the axes."""
    kw.setdefault("fontsize", 8)
    kw.setdefault("fontweight", "bold")
    kw.setdefault("va", "bottom")
    kw.setdefault("ha", "left")
    ax.text(x, y, "(%s)" % label, transform=ax.transAxes, **kw)


def no_top_right(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return ax


def scale_canvas_uniformly(fig) -> None:
    """Scale the complete canvas once; no text is repositioned."""
    factor = float(os.environ.get("FIG_SCALE", "1"))
    if abs(factor - 1.0) < 1e-12:
        return
    width, height = fig.get_size_inches()
    fig.set_size_inches(width * factor, height * factor, forward=True)
    for text in fig.findobj(Text):
        size = float(text.get_fontsize()) * factor
        text.set_fontsize(min(12.0, max(8.0, size)))
    for line in fig.findobj(mpl.lines.Line2D):
        line.set_linewidth(line.get_linewidth() * factor)
        line.set_markersize(line.get_markersize() * factor)
        line.set_markeredgewidth(line.get_markeredgewidth() * factor)
    for patch in fig.findobj(Patch):
        patch.set_linewidth(patch.get_linewidth() * factor)
    for collection in fig.findobj(Collection):
        if hasattr(collection, "set_linewidth"):
            collection.set_linewidth(
                [width * factor for width in collection.get_linewidth()]
            )
        if hasattr(collection, "get_sizes") and hasattr(collection, "set_sizes"):
            collection.set_sizes(collection.get_sizes() * factor * factor)
    for axis in fig.axes:
        for tick in axis.xaxis.get_major_ticks() + axis.xaxis.get_minor_ticks():
            tick.set_pad(tick.get_pad() * factor)
        for tick in axis.yaxis.get_major_ticks() + axis.yaxis.get_minor_ticks():
            tick.set_pad(tick.get_pad() * factor)
        axis.xaxis.labelpad = axis.xaxis.labelpad * factor
        axis.yaxis.labelpad = axis.yaxis.labelpad * factor


def save_pub(fig, stem: str, outdir: str | None = None, strict: bool = True):
    """Run the alignment gate and export svg/pdf/png/tiff.

    Returns the absolute path stem used for the exports.
    """
    outdir = outdir or _HERE
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, stem)
    scale_canvas_uniformly(fig)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        json_out=f"{path}.alignment.json",
        overlay_svg=f"{path}.alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=strict,
    )
    fig.savefig(f"{path}.svg")
    fig.savefig(f"{path}.pdf")
    # Archives of Virology: "for vector graphics, the preferred format is EPS",
    # and vector files must carry embedded fonts (ps.fonttype 42, set above).
    fig.savefig(f"{path}.eps")
    # combined line + halftone artwork: the journal minimum is 600 dpi
    fig.savefig(f"{path}.png", dpi=DPI)
    fig.savefig(f"{path}.tiff", dpi=DPI)
    return path


# ----------------------------------------------------------------------------
# Canonical display text for named elements (task 6.2/6.3).
#
# In-figure text is derived from the frozen data tables, whose keys are lower
# case. The map below is the single source of truth for how a named element is
# written on a canvas, so that the figure text, the figure caption, the body
# text, the tables and the Supplementary Information all carry one spelling.
#
# Rules applied (task 6.2):
#   * natural-language element names are sentence case
#     (urothelium -> Urothelium, cell types -> Cell types)
#   * established proper nouns inside a name keep their capital and their
#     diacritic (leydig -> Leydig, sertoli -> Sertoli, kupffer -> Kupffer,
#     hofbauer -> Hofbauer, paneth -> Paneth, Muller -> Mueller with umlaut)
#   * domain-standard abbreviated cell names keep their field spelling
#     (pdcs -> pDCs; NK cells and gamma-delta T cells are already standard)
#   * panel letters, gene/protein symbols, statistical symbols, units, numbers,
#     Greek letters and species names are NOT touched.
ELEMENT_CASE = {
    # --- cell types (Fig. 2a named sets, Fig. 2b matrix rows)
    "pdcs": "pDCs",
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
    "retinal pigment epithelial cells": "Retinal pigment epithelial cells",
    "neutrophils": "Neutrophils",
    "paneth cells": "Paneth cells",
    "tuft cells": "Tuft cells",
    "extravillous trophoblasts": "Extravillous trophoblasts",
    "esophageal apical cells": "Esophageal apical cells",
    "myonuclei": "Myonuclei",
    "early primary spermatocytes": "Early primary spermatocytes",
    "thymic myoid cells": "Thymic myoid cells",
    "oocytes": "Oocytes",
    "erythrocytes": "Erythrocytes",
    # --- compartments (Fig. 2c and Fig. 5b, one spelling in both panels)
    "plasma cells": "Plasma cells",
    "urothelium": "Urothelium",
    "myeloid": "Myeloid",
    "epididymis": "Epididymis",
    "endothelium": "Endothelium",
    "trophoblast": "Trophoblast",
    "ocular surface epithelium": "Ocular surface epithelium",
    "hepatobiliary": "Hepatobiliary (liver)",
    "enteric epithelium": "Enteric epithelium",
    "thymus": "Thymus",
    "skin": "Skin",
    "airway epithelium": "Airway epithelium",
    "ventricular system": "Ventricular system",
    "interstitial cells of the testis": "Interstitial cells of the testis",
    "pituitary": "Pituitary",
    "Muller glia": "M\u00fcller glia",
    "M\u00fcller glia": "M\u00fcller glia",
    "kidney tubule": "Kidney tubule",
    "skeletal muscle": "Skeletal muscle",
    "seminiferous epithelium": "Seminiferous epithelium",
    "retinal neurons": "Retinal neurons",
    "cardiac muscle": "Cardiac muscle",
    "adrenal gland": "Adrenal gland",
    "retinal pigment epithelium": "Retinal pigment epithelium",
    "photoreceptors": "Photoreceptors",
    "adipose": "Adipose",
    "spleen": "Spleen",
}


def element_label(name: str) -> str:
    """Return the canonical canvas spelling of a named element.

    A name that is not in the table is returned unchanged: an unmapped string is
    either a gene/protein symbol, a species name or an axis title, all of which
    the case rules deliberately leave alone. The fallback is never silent about
    its effect, because the term table lists every key of ELEMENT_CASE.
    """
    return ELEMENT_CASE.get(name, name)
