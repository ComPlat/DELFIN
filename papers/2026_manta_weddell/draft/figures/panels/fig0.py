"""Figure 'system' (first figure of the paper, review by N.J. 07.12.2026): the components and their dependencies,
named by function first ("independent of the names you give them -> components and dependencies", databases
included, MANTA, WEDDELL and the interaction with the tools).

Columns left to right: input set -> builders -> check against the crystal -> comparison; the two crystal
databases above (statistics feed BOTH the constructor and the judge: the shared dependency that the outside
checks answer); the loop below, which sees only the development pool and returns new versions of the
constructor and the judge.  Pure schematic, no data.
"""
from __future__ import annotations

import style as S
from lib.schematic import arrow, canvas, label, line_h, lw_scale, rbox, tint, wrap_mm

M = 2.0          # outer margin
G = 9.0          # gutter between columns (arrows and their labels live here)
PAD = 1.8        # inner padding of a box
LS = 1.18        # line spacing
WD, WB, WJ = 34.0, 45.0, 48.0       # widths: data, build, judge; comparison takes the rest
Y0, H0 = M, 17.0                     # databases row
Y1, H1 = Y0 + H0 + 7.0, 52.0         # main row
Y2, H2 = Y1 + H1 + 7.0, 29.0         # loop row


def make_figure(fc):
    F = fc.fig_cfg("fig0")
    P = S.PALETTE
    W = S.SIZES_MM[F.get("width", "double")]
    H = Y2 + H2 + M
    fig = S.house_figure(W, H)
    ax, W, H = canvas(fig)
    fs, fb = S.TYPO.small, S.TYPO.base
    k = lw_scale()
    NEUTRAL = P["crystal"]

    def T(y):
        return H - y

    def box(x, top, w, h, colour, fill=0.06, **kw):
        rbox(ax, x, T(top + h), w, h, colour=colour, fill=fill, **kw)

    def text_block(x, top, w, title, body, colour, centre=False, tsize=None, bsize=None):
        """Title (bold, role colour) and body (ink2) wrapped to width w from distance ``top``; returns the
        distance from the top edge of the figure to the bottom of the last line."""
        tsize, bsize = tsize or fb, bsize or fs
        y = top
        ha, xx = ("center", x + w / 2) if centre else ("left", x)
        for t, size, col, wt in ((title, tsize, colour, "bold"), (body, bsize, P["ink2"], "normal")):
            if not t:
                continue
            for ln in wrap_mm(t, w, size, wt, balanced=centre).split("\n"):
                y += line_h(size, LS)
                ax.text(xx, T(y), ln, fontsize=size, color=col, fontweight=wt, ha=ha, va="baseline", zorder=6)
            y += 0.8
        return y

    def node(x, top, w, title, body, colour, h=None, centre=False, fill=0.10):
        """A box sized to its text (or of height h); returns its height."""
        probe = text_block(x + PAD, -1000, w - 2 * PAD, title, body, colour, centre)   # measure off-canvas
        need = probe + 1000 + PAD - 0.6
        for t in ax.texts[:]:
            if t.get_position()[1] > H + 500:
                t.remove()
        hh = h or (PAD + need)
        box(x, top, w, hh, colour, fill=fill)
        text_block(x + PAD, top + PAD - 0.4, w - 2 * PAD, title, body, colour, centre)
        return hh

    def harrow(x0, x1, y, text=None, colour=None, above=True):
        arrow(ax, (x0, T(y)), (x1, T(y)), colour=colour or P["ink2"], lw=0.7)
        if text:
            ax.text((x0 + x1) / 2, T(y) + (0.9 if above else -0.9), text, fontsize=fs - 0.5, style="italic",
                    color=colour or P["ink2"], ha="center", va="bottom" if above else "top", zorder=7,
                    bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none"))

    def varrow(x, y0, y1, text=None, colour=None, side="right"):
        arrow(ax, (x, T(y0)), (x, T(y1)), colour=colour or P["ink2"], lw=0.7)
        if text:
            dx = 0.9 if side == "right" else -0.9
            ax.text(x + dx, T((y0 + y1) / 2), text, fontsize=fs - 0.5, style="italic", color=colour or P["ink2"],
                    ha="left" if side == "right" else "right", va="center", zorder=7)

    xD = M
    xB = xD + WD + G
    xJ = xB + WB + G
    xR = xJ + WJ + G
    WR = W - M - xR

    # ------------------------------------------------------------------ databases (top row)
    node(xB, Y0, WB, "Crystal statistics",
         "from the CSD and COD: metal–donor distances, bond and angle distributions", NEUTRAL, h=H0, fill=0.04)
    node(xJ, Y0, WJ, "Crystal structures (CSD)",
         "the crystal of the same compound, the reference for every verdict", NEUTRAL, h=H0, fill=0.04)

    # ------------------------------------------------------------------ input set (left column, rows 0-1)
    top_in = Y0
    h_in = Y1 + H1 - Y0
    box(xD, top_in, WD, h_in, NEUTRAL, fill=0.04)
    yb = text_block(xD + PAD, top_in + PAD - 0.4, WD - 2 * PAD, "Input set",
                    "SMILES of mononuclear transition-metal complexes, derived from the CSD by Rasmussen et al.",
                    NEUTRAL)
    # the two disjoint parts of the input set
    y_ho = yb + 1.6
    h_ho = node(xD + PAD, y_ho, WD - 2 * PAD, "Held-out set",
                "never seen in development; used only for the comparison", P["ink2"], fill=0.08)
    y_dev = y_ho + h_ho + 2.2
    ch = node(xD + PAD, y_dev, WD - 2 * PAD, "Development pool", "seen by the loop", P["loop"], fill=0.10)

    # ------------------------------------------------------------------ builders
    box(xB, Y1, WB, H1, P["constructor"], fill=0.03)
    yb = text_block(xB + PAD, Y1 + PAD - 0.4, WB - 2 * PAD, "Build: SMILES → 3D frames", None,
                    P["constructor"])
    h_m = node(xB + PAD, yb + 0.8, WB - 2 * PAD, "Constructor (MANTA)",
               "counts the isomers, builds each one with the metal on its polyhedron; deterministic",
               P["constructor"])
    node(xB + PAD, yb + 0.8 + h_m + 2.0, WB - 2 * PAD, "Six other builders",
         "Architector, molSimplify, epic-MACE, Molassembler, rxembed, MeCoBi; each with its recommended input",
         P["ink2"], h=Y1 + H1 - PAD - (yb + 0.8 + h_m + 2.0), fill=0.06)

    # ------------------------------------------------------------------ check against the crystal
    box(xJ, Y1, WJ, H1, P["weddell"], fill=0.03)
    yb = text_block(xJ + PAD, Y1 + PAD - 0.4, WJ - 2 * PAD, "Check against the crystal", None, P["weddell"])
    h_w = node(xJ + PAD, yb + 0.8, WJ - 2 * PAD, "Judge (WEDDELL)",
               "the same checks on every frame and on the crystal: (1) is the crystal isomer among the frames? "
               "(2) is each frame free of hard findings?", P["weddell"])
    node(xJ + PAD, yb + 0.8 + h_w + 2.0, WJ - 2 * PAD, "Outside checks",
         "identity: xyz2mol_tm, by other authors; geometry: Mogul", P["ink2"],
         h=Y1 + H1 - PAD - (yb + 0.8 + h_w + 2.0), fill=0.06)

    # ------------------------------------------------------------------ comparison
    node(xR, Y1, WR, "Comparison",
         "seven builders on the held-out set under rules registered in advance", P["ink"], h=H1, fill=0.04)

    # ------------------------------------------------------------------ loop (bottom row)
    xL0, xL1 = xB, W - M
    box(xL0, Y2, xL1 - xL0, H2, P["loop"], fill=0.04)
    label(ax, xL0 + PAD, T(Y2 + PAD - 0.4), "Loop on the development pool", size=fb, colour=P["loop"],
          weight="bold")
    steps = [("Scientist", "sets the direction"),
             ("LLM coding agent", "writes one change"),
             ("Build both versions", "with and without the change"),
             ("Judge", "reads the molecules whose output differs"),
             ("Gate and approval", "never-worse gate, landing rule, approval")]
    n = len(steps)
    gap = 4.6
    top_s = Y2 + PAD + line_h(fb, LS) + 0.8
    hs = Y2 + H2 - PAD - top_s
    ws = (xL1 - xL0 - 2 * PAD - (n - 1) * gap) / n
    for i, (t, b) in enumerate(steps):
        xs = xL0 + PAD + i * (ws + gap)
        node(xs, top_s, ws, t, b, P["ink"] if i in (0, 4) else P["loop"], h=hs, centre=True, fill=0.10)
        if i:
            harrow(xs - gap + 0.5, xs - 0.5, top_s + hs / 2, colour=P["loop"])

    # ------------------------------------------------------------------ arrows between components
    y_mid = Y1 + H1 * 0.42
    harrow(xD + WD + 0.5, xB - 0.5, Y1 + 12.0, "SMILES")
    harrow(xB + WB + 0.5, xJ - 0.5, y_mid, "frames")
    harrow(xJ + WJ + 0.5, xR - 0.5, y_mid, "verdicts")
    varrow(xB + WB * 0.30, Y0 + H0 + 0.5, Y1 - 0.5, "distances")
    varrow(xJ + WJ * 0.30, Y0 + H0 + 0.5, Y1 - 0.5, "reference")
    # statistics -> judge thresholds: from the statistics box into the judge column (the shared dependency)
    xs0, xs1 = xB + WB * 0.82, xJ + WJ * 0.12
    ax.plot([xs0, xs0, xs1], [T(Y0 + H0 + 0.5), T(Y0 + H0 + 3.5), T(Y0 + H0 + 3.5)], color=P["ink2"],
            lw=0.7 * k, zorder=3, solid_joinstyle="miter")
    varrow(xs1, Y0 + H0 + 3.5, Y1 - 0.5)
    ax.text((xs0 + xs1) / 2, T(Y0 + H0 + 3.5) - 0.7, "thresholds", fontsize=fs - 0.5, style="italic",
            color=P["ink2"], ha="center", va="top", zorder=7)
    # loop -> new versions of constructor and judge
    varrow(xB + WB * 0.5, Y2 - 0.5, Y1 + H1 + 0.5, "new MANTA", colour=P["loop"])
    varrow(xJ + WJ * 0.5, Y2 - 0.5, Y1 + H1 + 0.5, "refined WEDDELL", colour=P["loop"])
    # development pool -> loop (dashed)
    xdp = xD + WD * 0.5
    ax.plot([xdp, xdp, xL0 - 0.5], [T(Y1 + H1 + 0.3), T(Y2 + H2 / 2), T(Y2 + H2 / 2)], color=P["loop"],
            lw=0.7 * k, ls=(0, (2.5, 1.6)), zorder=3)
    arrow(ax, (xL0 - 2.0, T(Y2 + H2 / 2)), (xL0 - 0.4, T(Y2 + H2 / 2)), colour=P["loop"], lw=0.7)
    ax.plot([xdp, xdp], [T(y_dev + ch), T(Y1 + H1 + 0.3)], color=P["loop"], lw=0.7 * k, ls=(0, (2.5, 1.6)),
            zorder=3)

    fc.provenance.setdefault("figures", {})["fig0"] = dict(kind="schematic, no data")
    return fc.save(fig, "fig0_system")
