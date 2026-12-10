"""Design system for the main figures (Nature-family house style).

One place for sizes, typography, line widths, colours and the small helpers every
figure uses.  Values are overridden from ``figures/figures_config.yaml`` (section
``style``); :func:`apply_house_style` must be called once before any figure is drawn.

Sizes: drawn at the Nature widths (single 89 mm, 1.5 column 120 mm, double 183 mm, max. height
247 mm), but TEXT sizes are set for the PRINTED page: figures_config.yaml gives print sizes and
``font.print_scale`` (printed width / drawn width; the manuscript prints the 183 mm figures at
131 mm, 0.714), and every saved text is raised to the print floor ``TYPO.min`` (>= 6.5 pt in print,
co-author review 05.10.).  Line widths and marker sizes scale with ``TYPO.axis`` / ``TYPO.line``.
Fonts are embedded as TrueType (pdf.fonttype 42) in PDF and kept as real text in SVG (svg.fonttype none), so a
graphic designer can edit every label in Illustrator or Inkscape.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

MM = 1 / 25.4  # inch per mm

SIZES_MM = {"single": 89.0, "onehalf": 120.0, "double": 183.0, "max_height": 247.0}

# --------------------------------------------------------------------------- palette
# Fixed SEMANTIC colours: an entity keeps its colour in every figure, never by rank.
# The four series hues were checked with the dataviz validator (Okabe-Ito / Tol based):
# lightness band, chroma floor, all-pairs CVD separation >= 9.6 dE (deutan/protan),
# normal-vision separation >= 15.6 dE.  Amber and magenta sit below 3:1 contrast on
# white, so they are always used with direct labels.
PALETTE = {
    # data series
    "constructor": "#0072B2",   # MANTA constructor path (metal never free in a force field)
    "legacy": "#D55E00",        # legacy force-field path (UFF over the whole complex)
    "architector": "#AA3377",   # Architector
    "molsimplify": "#DDAA33",   # molSimplify
    "mace": "#332288",          # epic-MACE (indigo; distinct from the constructor blue in lightness)
    # 30.11.2026 (author: colour every tool like the others): rxembed, Molassembler, MeCoBi get house hues,
    # checked with the dataviz validator against the five above (all pairs: CVD dE >= 9.0, normal-vision dE >= 17.4;
    # the brown sits just under the chroma floor and the cyan below 3:1 on white -- every tool is named in place)
    "rxembed": "#228833",       # rxembed (green)
    "molassembler": "#44BBDD",  # Molassembler (cyan)
    "mecobi": "#7A4A1E",        # MeCoBi (brown), with and without its xTB relaxation
    "crystal": "#1A1A1A",       # crystal reference / paired floor (reference mark, not a hue)
    "all": "#5A5A5A",           # all systems pooled
    # schematic roles
    "manta": "#0072B2",         # = constructor
    "weddell": "#009E73",       # crystal-anchored audit
    "loop": "#6A3D9A",          # agentic LLM loop
    "human": "#7F7F7F",         # human approval (drawn dashed)
    "defect": "#E8112D",        # highlighted defect (atoms, bonds, markers)
    "prelim": "#8C8C8C",        # 'preliminary' / 'placeholder' tag
    # neutrals
    "ink": "#222222",
    "ink2": "#555555",
    "ink3": "#8A8A8A",
    "rule": "#C8C8C8",
    "grid": "#E9E9E9",
    "fill": "#F4F4F4",
    "paper": "#FFFFFF",
    # status tags ('preliminary', 'pending', notes): dark grey text on a light grey pill (contrast 6.9:1),
    # recessive next to the data; the former white-on-#8C8C8C pill (3.3:1) was the loudest mark of a panel
    "prelim_fill": "#E4E4E4",
    "prelim_ink": "#4A4A4A",
    # tools without a house hue (named by their row label wherever they appear): one neutral, so that a
    # tool never changes colour between figures and no ninth hue is generated
    "other_tool": "#6E6E6E",
}

# Tool key (as in the data tables) -> palette key.  Every figure colours a tool through tool_colour(), so a
# tool has ONE colour in all figures: MANTA = constructor blue, the four series hues of the competitors
# (validated, see above), both epic-MACE specifications share the epic-MACE hue, every other tool the neutral.
TOOL_KEYS = {"manta": "manta", "architector": "architector", "architector_norelax": "architector",
             "rxembed": "rxembed", "molassembler": "molassembler", "mecobi": "mecobi", "mecobi_norelax": "mecobi",
             "mecobi_xtb": "mecobi",
             "molsimplify": "molsimplify", "mace": "mace", "mace_ext": "mace"}


def tool_colour(tool):
    """The one colour of a tool in every figure (see TOOL_KEYS)."""
    return PALETTE[TOOL_KEYS.get(tool, "other_tool")]


# WEDDELL finding class (code key, as in the readings) -> the name every figure prints (main and SI figures;
# figure text never shows code names).  The names follow the text and the SI tables.  lib.labels re-exports
# this mapping (finding_name), so main panels, SI figures and data/si_analyses.py read one source.
FINDING_NAMES = {
    "pyramidal_sp2": "pyramidalized sp² center",
    "smiles_hyb-angle": "hybridization angle",
    "smiles_topology": "wrong connectivity",
    "intclash_pair": "inter-ligand contact",
    "core_bond": "distorted core bond",
    "core_torn": "torn core bond",
    "donor_local_geom_linear": "linearized donor",
    "bond_too_short": "bond too short",
    "xh_hh_clash": "X–H / H–H clash",                 # as the hard-class table of the SI (not core_hhclash)
    "core_hhclash": "core H···H clash",
    "geomfault_isolated": "isolated geometry fault",
    "methyl_broken": "broken methyl group",
    "severe_overlap": "atom overlap",
    "h_axis_H_proximal_via_donor": "misplaced donor hydrogen",
    "core_coord": "distorted metal geometry",          # coordination polyhedron beyond the crystal (COD p99) band
    "core_planar": "puckered sp² ring",                 # core scan: aromatic/conjugated 5-/6-ring out of plane
    "smiles_aromatic-nonplanar": "aromatic ring not planar",   # SMILES-aromatic ring out of plane
    "smiles_xh-angle": "X–H angle",                     # as the hard-class table of the SI
    "smiles_h-contact": "H contact",
}


def finding_name(key):
    """Printed name of a finding class; keys written with '_' instead of '-' map to the same name."""
    if key in FINDING_NAMES:
        return FINDING_NAMES[key]
    alt = {k.replace("-", "_"): v for k, v in FINDING_NAMES.items()}
    if key.replace("-", "_") in alt:
        return alt[key.replace("-", "_")]
    k = key
    for pre in ("smiles_", "core_", "fv_"):
        if k.startswith(pre):
            k = k[len(pre):]
    return k.replace("_", " ").replace("-", " ")

LABELS = {
    "constructor": "Constructor",
    "legacy": "Force-field path",
    "architector": "Architector",
    "molsimplify": "molSimplify",
    "mace": "MACE",
    "crystal": "Crystal",
    "all": "All systems",
}


@dataclass
class Typo:
    family: tuple = ("Arial", "Helvetica", "Arimo", "Liberation Sans", "DejaVu Sans")
    base: float = 6.0          # body text, tick labels
    small: float = 5.0         # annotations, n=, source stamps
    label: float = 6.0         # axis labels
    title: float = 6.5         # panel titles (sentence case, not bold)
    panel: float = 8.0         # panel letters a, b, c
    min: float = 0.0           # floor of every text in a saved figure (0 = none)
    line: float = 0.75         # default data line width (pt)
    axis: float = 0.5          # spine and tick width (pt)
    marker: float = 3.0        # default marker size (pt)
    print_scale: float = 1.0   # printed width / drawn width (text sizes are given in PRINT pt)


TYPO = Typo()

_TEXT_KEYS = ("base", "small", "label", "title", "panel", "min")
# line widths and marker sizes are given in PRINT pt as well (Nature: axes 0.5, data lines 0.75,
# markers 2-3 pt on the printed page) and drawn at print / print_scale
_PRINT_KEYS = _TEXT_KEYS + ("line", "axis", "marker")


def fsz(size):
    """A font size never below the print floor (``TYPO.min``)."""
    return max(float(size), TYPO.min)


_FONT_DIRS = ("/usr/share/fonts/truetype/croscore", "/usr/share/fonts/truetype/msttcorefonts",
              "/usr/share/fonts/truetype/liberation", "/usr/share/fonts/truetype/liberation2",
              os.path.expanduser("~/.fonts"), os.path.expanduser("~/.local/share/fonts"))


def _register_fonts():
    """Make Arial-metric TrueType fonts visible to matplotlib even if its cache predates them."""
    for d in _FONT_DIRS:
        if not os.path.isdir(d):
            continue
        for f in os.listdir(d):
            if f.lower().endswith(".ttf") and f.split("-")[0].lower() in ("arial", "arimo", "helvetica",
                                                                          "liberationsans"):
                try:
                    font_manager.fontManager.addfont(os.path.join(d, f))
                except Exception:
                    pass


def _available_family(pref):
    _register_fonts()
    have = {f.name for f in font_manager.fontManager.ttflist}
    for f in pref:
        if f in have:
            return f
    return "DejaVu Sans"


def apply_house_style(cfg: dict | None = None, print_scale: float | None = None):
    """Apply rcParams; ``cfg`` is the ``style`` section of figures_config.yaml.
    Text sizes in ``style.font`` are PRINT sizes (pt on the printed page); they are divided by
    ``font.print_scale`` (printed width / drawn width), or by ``print_scale`` when given (a figure
    printed at another scale, ``figures.<fig>.print_scale``).  Line widths and marker sizes are
    drawn sizes.  Returns the font family actually used."""
    cfg = cfg or {}
    for k, v in (cfg.get("palette") or {}).items():
        PALETTE[k] = v
    for k, v in (cfg.get("labels") or {}).items():
        LABELS[k] = v
    font = dict(cfg.get("font") or {})
    sc = float(print_scale or font.get("print_scale") or 1.0)
    TYPO.print_scale = sc
    for k, v in font.items():
        if k == "family":
            TYPO.family = tuple(v)
        elif k == "print_scale":
            continue
        elif hasattr(TYPO, k):
            setattr(TYPO, k, float(v) / sc if k in _PRINT_KEYS else float(v))
    fam = _available_family(TYPO.family)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [fam, "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": fam, "mathtext.it": f"{fam}:italic", "mathtext.bf": f"{fam}:bold",
        "font.size": TYPO.base,
        "axes.titlesize": TYPO.title, "axes.titleweight": "normal", "axes.titlelocation": "left",
        "axes.titlepad": 3.0 * TYPO.base / 6.0,
        "axes.labelsize": TYPO.label, "axes.labelcolor": PALETTE["ink"], "axes.labelpad": 2.0 * TYPO.base / 6.0,
        "axes.edgecolor": PALETTE["ink"], "axes.linewidth": TYPO.axis,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "axes.axisbelow": True,
        "grid.color": PALETTE["grid"], "grid.linewidth": 0.25 / sc,
        "xtick.labelsize": TYPO.base, "ytick.labelsize": TYPO.base,
        "xtick.color": PALETTE["ink"], "ytick.color": PALETTE["ink"],
        "xtick.major.width": TYPO.axis, "ytick.major.width": TYPO.axis,
        "xtick.minor.width": TYPO.axis * 0.8, "ytick.minor.width": TYPO.axis * 0.8,
        "xtick.major.size": 2.0 * TYPO.axis / 0.5, "ytick.major.size": 2.0 * TYPO.axis / 0.5,
        "xtick.minor.size": 1.2 * TYPO.axis / 0.5, "ytick.minor.size": 1.2 * TYPO.axis / 0.5,
        "xtick.major.pad": 1.5 * TYPO.base / 6.0, "ytick.major.pad": 1.5 * TYPO.base / 6.0,
        "lines.linewidth": TYPO.line, "lines.markersize": TYPO.marker,
        "patch.linewidth": 0.5 * TYPO.axis / 0.5,
        "legend.fontsize": TYPO.base, "legend.frameon": False, "legend.handlelength": 1.2,
        "legend.handleheight": 0.6, "legend.handletextpad": 0.4, "legend.borderaxespad": 0.2,
        "legend.columnspacing": 1.0, "legend.labelspacing": 0.3,
        "text.color": PALETTE["ink"],
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600, "figure.dpi": 150, "savefig.transparent": False,
        "figure.facecolor": "white", "savefig.facecolor": "white",
    })
    return fam


# --------------------------------------------------------------------------- helpers
def house_figure(width="double", height_mm=120.0):
    """New figure at a Nature width ('single', 'onehalf', 'double' or mm) and height in mm."""
    w = SIZES_MM[width] if isinstance(width, str) else float(width)
    h = min(float(height_mm), SIZES_MM["max_height"])
    return plt.figure(figsize=(w * MM, h * MM))


def mm_rect(fig, x_mm, y_mm, w_mm, h_mm):
    """Axes rectangle from millimetres measured from the TOP-left corner of the figure."""
    W, H = (s / MM for s in fig.get_size_inches())
    return [x_mm / W, 1 - (y_mm + h_mm) / H, w_mm / W, h_mm / H]


def panel_letter(fig, letter, x_mm, y_mm):
    """Bold lowercase panel letter at (x_mm, y_mm) from the figure's top-left corner."""
    W, H = (s / MM for s in fig.get_size_inches())
    return fig.text(x_mm / W, 1 - y_mm / H, letter, fontsize=TYPO.panel, fontweight="bold", ha="left",
                    va="top", color=PALETTE["ink"])


PT_MM = 25.4 / 72.0  # mm per pt


def title_dx_mm():
    """Distance from a panel letter's left edge to its title (follows the letter size)."""
    return max(3.8, TYPO.panel * PT_MM * 0.62 + 1.6)


def title_dy_mm():
    """Top offset of a panel title so that it shares the letter's baseline."""
    return max(0.55, 0.17 + (TYPO.panel - TYPO.title) * PT_MM * 0.72)


def panel_head(fig, letter, x_mm, y_mm, title=None, tag=None, tag_x_mm=None, title_w_mm=None):
    """Panel letter at (x_mm, y_mm) from the top-left, the panel title right of it on the same
    line, and optionally a grey status tag right-aligned at ``tag_x_mm``.  ``title_w_mm``: the
    title is wrapped to this width (measured)."""
    W, H = (s / MM for s in fig.get_size_inches())
    panel_letter(fig, letter, x_mm, y_mm)
    if title and title_w_mm:
        from lib.schematic import wrap_mm
        title = wrap_mm(title, title_w_mm, TYPO.title)
    if title:
        fig.text((x_mm + title_dx_mm()) / W, 1 - (y_mm + title_dy_mm()) / H, title, fontsize=TYPO.title, ha="left", va="top",
                 color=PALETTE["ink"])
    if tag:
        prelim_tag(fig, (tag_x_mm if tag_x_mm is not None else W - 2) / W, 1 - (y_mm + 0.5) / H, tag,
                   ha="right", va="top")


def prelim_tag(target, x=1.0, y=1.0, text="preliminary", ha="right", va="top", transform=None, **kw):
    """Small grey rounded tag marking preliminary or placeholder content."""
    tr = transform or (target.transAxes if hasattr(target, "transAxes") else target.transFigure)
    return target.text(x, y, text, transform=tr, ha=ha, va=va, fontsize=fsz(TYPO.small - 0.6),
                       color=PALETTE["prelim_ink"], zorder=30, fontweight="bold",
                       bbox=dict(boxstyle="round,pad=0.32,rounding_size=0.4", fc=PALETTE["prelim_fill"], ec="none"),
                       **kw)


def vector_colorbar(cb, lw_k=1.0, fontsize=None):
    """Colour bar drawn as vector patches without hairline seams: every one of the colormap's quads gets
    an edge in its own colour (PDF viewers and print otherwise show the anti-aliasing gaps between them as
    a comb of thin white lines); thin outline and ticks."""
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    cb.solids.set_linewidth(0.3)
    cb.outline.set_linewidth(0.4 * lw_k)
    cb.ax.tick_params(labelsize=fontsize or TYPO.small, width=0.4 * lw_k, length=1.5 * lw_k, pad=1.0)
    cb.ax.minorticks_off()
    return cb


def placeholder_panel(ax, text, sub=None, tag="placeholder"):
    """Mark an axes as a placeholder: dashed frame, text block under the grey tag (top-right)."""
    ax.set_axis_off()
    ax.add_patch(FancyBboxPatch((0.01, 0.01), 0.98, 0.98, boxstyle="round,pad=0,rounding_size=0.02",
                                transform=ax.transAxes, fc=PALETTE["fill"], ec=PALETTE["rule"],
                                lw=0.6 * TYPO.axis / 0.5, ls=(0, (3, 2)), zorder=0))
    # the text block starts below the tag (offsets in points, so it holds at every text size)
    top = -(TYPO.small * 1.9 + 4.0)
    ax.annotate(text, (0.5, 0.99), xycoords="axes fraction", xytext=(0, top), textcoords="offset points",
                ha="center", va="top", fontsize=TYPO.base, color=PALETTE["ink2"])
    if sub:
        ax.annotate(sub, (0.5, 0.99), xycoords="axes fraction",
                    xytext=(0, top - TYPO.base * 1.25 * (text.count("\n") + 1) - 3.0), textcoords="offset points",
                    ha="center", va="top", fontsize=TYPO.small, color=PALETTE["ink3"], linespacing=1.25)
    prelim_tag(ax, 0.975, 0.975, tag)


def ygrid(ax):
    ax.yaxis.grid(True, color=PALETTE["grid"], lw=0.25 / TYPO.print_scale)
    ax.set_axisbelow(True)


def xgrid(ax):
    ax.xaxis.grid(True, color=PALETTE["grid"], lw=0.25 / TYPO.print_scale)
    ax.set_axisbelow(True)


def despine_axes(ax, left=False, bottom=False):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if left:
        ax.spines["left"].set_visible(False)
        ax.tick_params(left=False)
    if bottom:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(bottom=False)


def provenance_stamp(fig, text, y=0.003):
    """Provenance line (small grey) at the bottom right; switched off with style.stamp: false."""
    return fig.text(0.997, y, text, ha="right", va="bottom", fontsize=TYPO.small - 1.0, color=PALETTE["ink3"])


def enforce_min_font(fig):
    """Raise every text of the figure (tick labels, legends, annotations) to the print floor
    ``TYPO.min``; the figure is drawn once first so that lazily created tick labels exist."""
    if TYPO.min <= 0:
        return
    from matplotlib.text import Text
    fig.canvas.draw()
    for t in fig.findobj(Text):
        if t.get_text() and t.get_fontsize() < TYPO.min - 1e-6:
            t.set_fontsize(TYPO.min)


def save_all_formats(fig, outdir, name, formats=("pdf", "png", "svg"), dpi=600, vector_dpi=None, close=True):
    """Vector PDF (fonts embedded), 600-dpi PNG and SVG with live text.  ``vector_dpi`` sets the
    resolution at which bitmaps inside the vector formats are embedded (text and lines stay vector)."""
    os.makedirs(outdir, exist_ok=True)
    enforce_min_font(fig)
    out = []
    for ext in formats:
        p = os.path.join(outdir, f"{name}.{ext}")
        fig.savefig(p, dpi=dpi if ext == "png" else vector_dpi)
        out.append(p)
    if close:
        plt.close(fig)
    return out
