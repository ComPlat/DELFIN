"""Vector schematic primitives in millimetre coordinates (boxes, arrows, badges, tags).

A schematic figure is drawn on one axes that covers the whole figure, with data units = mm
and the origin at the bottom-left corner; ``T(y)`` converts a distance from the top edge.
Role colours come from the design system: boxes are drawn with a thin role-coloured edge
and a very light tint of the same colour (the visual language of the earlier pipeline and
three-pillar schematics of the draft).

Line widths passed to :func:`rbox` and :func:`arrow` are NOMINAL widths = PRINT widths in pt; they
are drawn scaled by ``lw_scale()`` = 1 / print_scale (= TYPO.axis / 0.5 with the 0.5 pt print axis),
so a nominal 0.5 is 0.5 pt on the printed page.
"""
from __future__ import annotations

import matplotlib.colors as mcolors
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch
from matplotlib.textpath import TextPath

import style as S


def lw_scale():
    """Drawn width of a nominal (= PRINT) line width of 1 pt: 1 / print_scale.  A nominal width, marker
    size or arrow head times this factor is that many pt on the printed page."""
    return 1.0 / S.TYPO.print_scale


def line_h(size, spacing=1.2):
    """Line pitch (mm) of text of ``size`` pt."""
    return size * S.PT_MM * spacing


def text_w(text, size, weight="normal", style="normal"):
    """Width (mm) of one line of text in the house font."""
    import matplotlib.pyplot as plt
    fam = plt.rcParams["font.sans-serif"][0]
    tp = TextPath((0, 0), text, size=size, prop=FontProperties(family=fam, weight=weight, style=style))
    return tp.get_extents().width * S.PT_MM


_UNIT_TOKEN = None


def wrap_mm(text, width_mm, size, weight="normal", balanced=False):
    """Greedy word wrap to ``width_mm`` with measured widths; explicit line breaks are re-flowed
    (only the line breaks change, never the words).  A word that does not fit a line on its own
    is broken after one of its hyphens; NBSP (\\u00a0) binds two words.
    ``balanced``: for centred labels -- the same number of lines as the greedy wrap, but the breaks are
    chosen so that the longest line is as short as possible (no orphan word on the last line), and a unit
    (Å, °, %) never starts a line apart from its number."""
    import re
    global _UNIT_TOKEN
    if _UNIT_TOKEN is None:
        _UNIT_TOKEN = re.compile(r"^(Å|°|%|pts?|pp)[\)\],;.:]*$")
    width_mm = width_mm * 0.96                  # margin for kerning/hinting differences
    toks = []                                   # (piece, space before it)
    for w in (w for w in text.replace("\n", " ").split(" ") if w):
        if text_w(w, size, weight) > width_mm and "-" in w.strip("-"):
            parts = [p for p in re.split(r"(?<=-)", w) if p]
            toks += [(p, i == 0) for i, p in enumerate(parts)]
        else:
            toks.append((w, True))
    lines, cur = [], ""
    for w, sp in toks:
        t = (cur + (" " if sp else "") + w) if cur else w
        if cur and text_w(t, size, weight) > width_mm:
            lines.append(cur)
            cur = w
        else:
            cur = t
    if cur:
        lines.append(cur)
    if not balanced or len(lines) < 2:
        return "\n".join(lines)
    return _wrap_balanced_breaks(toks, len(lines), width_mm, size, weight) or "\n".join(lines)


def _wrap_balanced_breaks(toks, n, width_mm, size, weight):
    """Split ``toks`` into ``n`` lines minimising the longest line (every line within ``width_mm``);
    no break before a unit token.  None if no such split exists."""
    from functools import lru_cache
    K = len(toks)
    can_break = [i > 0 and toks[i][1] and not _UNIT_TOKEN.match(toks[i][0]) for i in range(K)]

    def _wrap_seg_text(i, j):
        s = ""
        for w, sp in toks[i:j]:
            s = (s + (" " if sp else "") + w) if s else w
        return s

    @lru_cache(maxsize=None)
    def _wrap_seg_width(i, j):
        return text_w(_wrap_seg_text(i, j), size, weight)

    @lru_cache(maxsize=None)
    def _wrap_min_longest(i, m):                # (longest line, break indices) for toks[i:] in m lines
        if m == 1:
            w = _wrap_seg_width(i, K)
            return (w, ()) if w <= width_mm else (float("inf"), ())
        out = (float("inf"), ())
        for j in range(i + 1, K - m + 2):
            w = _wrap_seg_width(i, j)
            if w > width_mm:
                break
            if not can_break[j]:
                continue
            rest, br = _wrap_min_longest(j, m - 1)
            cand = (max(w, rest), (j,) + br)
            if cand[0] < out[0] - 1e-9:
                out = cand
        return out
    w, br = _wrap_min_longest(0, n)
    if w == float("inf"):
        return None
    cuts = (0,) + br + (K,)
    return "\n".join(_wrap_seg_text(a, b) for a, b in zip(cuts, cuts[1:]))


def tint(colour, a=0.10):
    r, g, b = mcolors.to_rgb(colour)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def canvas(fig):
    W, H = (s / S.MM for s in fig.get_size_inches())
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax, W, H


def rbox(ax, x, y, w, h, colour=None, fill=0.08, lw=0.6, dashed=False, radius=1.4, z=1, fc=None):
    colour = colour or S.PALETTE["rule"]
    k = lw_scale()
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={radius}",
                       fc=fc if fc is not None else (tint(colour, fill) if fill else "none"), ec=colour, lw=lw * k,
                       ls=(0, (2.5, 1.6)) if dashed else "-", zorder=z)
    ax.add_patch(p)
    return p


def arrow(ax, p0, p1, colour=None, lw=0.8, head=4.0, rad=0.0, z=3, style="-|>", ls="-"):
    k = lw_scale()
    head = head * k
    a = FancyArrowPatch(p0, p1, arrowstyle=f"{style},head_length={head * 0.55},head_width={head * 0.32}",
                        connectionstyle=f"arc3,rad={rad}", color=colour or S.PALETTE["ink2"], lw=lw * k,
                        shrinkA=0, shrinkB=0, zorder=z, linestyle=ls, mutation_scale=1.0)
    ax.add_patch(a)
    return a


def badge(ax, x, y, text, colour, r=2.0, fs=None, z=6):
    ax.add_patch(Circle((x, y), r, fc=colour, ec="none", zorder=z))
    ax.text(x, y - 0.05, text, ha="center", va="center", color="white", fontsize=fs or S.TYPO.base,
            fontweight="bold", zorder=z + 1)


def label(ax, x, y, text, size=None, colour=None, weight="normal", ha="left", va="top", z=6, **kw):
    return ax.text(x, y, text, fontsize=size or S.TYPO.base, color=colour or S.PALETTE["ink"], fontweight=weight,
                   ha=ha, va=va, zorder=z, **kw)


def step_title(ax, x, y, n, title, colour, size=None):
    """Panel title in the role colour, placed right of the panel letter (``n`` kept for the API)."""
    return label(ax, x + S.title_dx_mm() - 0.2, y - 0.05, title, size=(size or S.TYPO.title), colour=colour,
                 weight="bold")


def tag(ax, x, y, text, colour=None, ha="left", va="center", size=None, z=8):
    """Rounded chip: white text on ``colour`` (a semantic chip), or without a colour the recessive status
    tag of the design system (dark grey on light grey, as style.prelim_tag)."""
    fc, ink = (colour, "white") if colour else (S.PALETTE["prelim_fill"], S.PALETTE["prelim_ink"])
    return ax.text(x, y, text, ha=ha, va=va, fontsize=size or S.fsz(S.TYPO.small - 0.4), color=ink,
                   fontweight="bold", zorder=z,
                   bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.5", fc=fc, ec="none"))   # 0.25 before 24.11.2026:
    # bold glyphs set in the PDF ran up to the right end of the chip
