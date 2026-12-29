#!/usr/bin/env python3
"""In-process fix for Matplotlib 3.11.1 PostScript Type 42 glyph-name mismatch.

Root cause in Matplotlib 3.11.1 (`matplotlib/backends/backend_ps.py`):
  - Type 42 font embedding (`_font_to_ps_type42` -> `_generate_charstrings`)
    uses `fontTools.ttLib.TTFont` to write `/CharStrings`. For Windows TrueType
    fonts with OpenType `post` table format 3.0 (e.g., `arial.ttf`, `arialbd.ttf`),
    `fontTools` synthesizes Adobe Glyph List names (`/A`, `/one`, `/uni0394`, ...).
  - Body text rendering (`RendererPS.draw_text` L813 and `draw_mathtext` L851)
    calls `FT2Font.get_glyph_name(glyph_index)`. For `post` 3.0 fonts, FreeType
    has no name table and Matplotlib fabricates hex-GID names (`/uni00000024`,
    `/uni00000014`, ...).
  - Consequently 100% of Arial `glyphshow` calls miss `/CharStrings` and render
    as blank `/.notdef` glyphs.

Fix:
  When `rcParams['ps.fonttype'] == 42`, resolve glyph names in `draw_text` and
  `draw_mathtext` via `fontTools.ttLib.TTFont(fname, fontNumber=face_index).getGlyphName(gid)`,
  matching `_generate_charstrings` identically while keeping standard AGL names
  for full PostScript/PDF searchability and editability.
"""
from __future__ import annotations

import itertools
import fontTools.ttLib
import matplotlib as mpl
import matplotlib.backends.backend_ps as bps

_TT_CACHE: dict[tuple[str, int], fontTools.ttLib.TTFont] = {}
_INSTALLED = False


def resolve_ps_glyph_name(ft_obj, glyph_index: int) -> str:
    if mpl.rcParams["ps.fonttype"] == 42:
        key = (str(ft_obj.fname), int(getattr(ft_obj, "face_index", 0)))
        tt = _TT_CACHE.get(key)
        if tt is None:
            tt = fontTools.ttLib.TTFont(key[0], fontNumber=key[1], lazy=True)
            _TT_CACHE[key] = tt
        return tt.getGlyphName(glyph_index)
    return ft_obj.get_glyph_name(glyph_index)


def _patched_draw_text(self, gc, x, y, s, prop, angle, ismath=False, mtext=None):
    if self._is_transparent(gc.get_rgb()):
        return

    if ismath == "TeX":
        return self.draw_tex(gc, x, y, s, prop, angle)

    if ismath:
        return self.draw_mathtext(gc, x, y, s, prop, angle)

    stream = []

    if mpl.rcParams["ps.useafm"]:
        font = self._get_font_afm(prop)
        ps_name = font.postscript_name.encode("ascii", "replace").decode("ascii")
        scale = 0.001 * prop.get_size_in_points()
        thisx = 0
        last_name = ""
        for c in s:
            name = bps.uni2type1.get(ord(c), f"uni{ord(c):04X}")
            try:
                width = font.get_width_from_char_name(name)
            except KeyError:
                name = "question"
                width = font.get_width_char(ord("?"))
            kern = font.get_kern_dist_from_name(last_name, name)
            last_name = name
            thisx += kern * scale
            stream.append((ps_name, thisx, 0, name))
            thisx += width * scale
    else:
        if mtext is not None:
            features = mtext.get_fontfeatures()
            language = mtext.get_language()
        else:
            features = language = None
        font = self._get_font_ttf(prop)
        for item in bps._text_helpers.layout(
            s, font, features=features, language=language
        ):
            subset, _ = self._character_tracker.track_glyph(
                item.ft_object, item.char, item.glyph_index
            )
            ps_name = (
                item.ft_object.postscript_name.encode("ascii", "replace").decode(
                    "ascii"
                )
            )
            glyph_name = resolve_ps_glyph_name(item.ft_object, item.glyph_index)
            stream.append((f"{ps_name}-{subset}", item.x, item.y, glyph_name))

    self.set_color(*gc.get_rgb())

    for ps_name, group in itertools.groupby(stream, lambda entry: entry[0]):
        self.set_font(ps_name, prop.get_size_in_points(), False)
        thetext = "\n".join(
            f"{gx:g} {gy:g} m /{name:s} glyphshow" for _, gx, gy, name in group
        )
        self._pswriter.write(
            f"gsave\n"
            f"{self._get_clip_cmd(gc)}\n"
            f"{x:g} {y:g} translate\n"
            f"{angle:g} rotate\n"
            f"{thetext}\n"
            f"grestore\n"
        )


def _patched_draw_mathtext(self, gc, x, y, s, prop, angle):
    width, height, descent, glyphs, rects = (
        self._text2path.mathtext_parser.parse(s, 72, prop)
    )
    self.set_color(*gc.get_rgb())
    self._pswriter.write(
        f"gsave\n"
        f"{x:g} {y:g} translate\n"
        f"{angle:g} rotate\n"
    )
    lastfont = None
    for font, fontsize, ccode, glyph_index, ox, oy in glyphs:
        subset, _ = self._character_tracker.track_glyph(
            font, ccode, glyph_index
        )
        if (font.postscript_name, subset, fontsize) != lastfont:
            lastfont = font.postscript_name, subset, fontsize
            self._pswriter.write(
                f"/{font.postscript_name}-{subset} {fontsize} selectfont\n"
            )
        glyph_name = resolve_ps_glyph_name(font, glyph_index)
        self._pswriter.write(
            f"{ox:g} {oy:g} moveto\n"
            f"/{glyph_name} glyphshow\n"
        )
    for ox, oy, w, h in rects:
        self._pswriter.write(f"{ox} {oy} {w} {h} rectfill\n")
    self._pswriter.write("grestore\n")


def install() -> None:
    global _INSTALLED
    if _INSTALLED:
        return
    bps.RendererPS.draw_text = _patched_draw_text
    bps.RendererPS.draw_mathtext = _patched_draw_mathtext
    _INSTALLED = True
