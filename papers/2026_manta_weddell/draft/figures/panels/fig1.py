"""Figure 1 -- overview: Lewis structure -> counted isomer space -> deterministic construction ->
crystal-anchored audit -> agentic LLM loop with the landing rule.

Layout: ONE grid derived from a few constants (outer margin, gutter, heading band, inner padding,
row heights, top-row panel widths).  Every panel has its letter and title at the same offset
above its box; boxes of a row share top and bottom lines; arrows between panels sit in the gutters,
centred on the box centre line, all of one length; the last footer lines of a, b and c share one
baseline.  Molecule images are cropped to their content and centred in their cells.

Text is set at the print sizes of the house style (style.font, >= 6.5 pt in print) and wrapped to
the measured width of its box (lib.schematic.wrap_mm); boxes of the schematics take the height of
their wrapped text.
"""
from __future__ import annotations

import math

import style as S
from lib.chem import formula_mathtext
from lib.molecules import place_image, place_images_common_scale, place_scenes_common_scale
from lib.schematic import arrow, badge, canvas, label, line_h, lw_scale, rbox, tag, text_w, tint, wrap_mm
from render.lewis2d import draw_lewis
from render.molrender import chelate_helicity, perceive_bonds

# ---------------------------------------------------------------- layout constants (mm)
MARGIN = 2.0      # outer margin, all four sides
GUTTER = 4.5      # gap between panel boxes (the arrows of the top row live here)
BAND = 6.0        # heading band above each box (panel letter + title)
PAD = 2.5         # inner padding of every box
ROWGAP = 4.0      # extra space between the two rows
H1, H2 = 86.0, 65.0          # box heights of the top and the bottom row (H2: about the natural height of d)
WA, WC = 30.0, 50.0          # widths of panels a and c; b takes the rest of the top row
WD = 78.0                    # width of panel d; e takes the rest of the bottom row
ARROW_LEN = GUTTER - 1.6
ROW_GAP_E = 5.5   # gap between the two node rows of panel e (the 'block' elbow runs through its middle)
NODE_GAP = 7.2    # horizontal gap between the nodes of panel e (the words 'pass' / 'land' sit in it)
MID_EXTRA = 2.0   # extra width of the middle column of panel e (taken from the two outer columns)
BLOCK_DX = 4.0    # the 'block' elbow's vertical legs sit this far beside the vertical arrows of panel e
LS = 1.15         # line spacing of wrapped schematic text
# Status tag on the numbers of panels c and d: off since 24.11.2026 (frozen build, final WEDDELL version).
PRELIM_TAG = False
# 07.12.2026 (review N.J.: "separate the pictures and put them in apart", "split, use more space"): the overview is
# drawn once and saved as three figures cropped from it -- a-c (MANTA), d (WEDDELL), e (the loop); fig1 config
# "split: false" restores the single overview.
SPLIT = True

GREEK = {"Delta": "Δ", "Lambda": "Λ"}


def _frame_helicity(fc, cand, k):
    from lib.molecules import frame_of
    fr = frame_of(cand, "main", k, fc.cfg)
    bonds = perceive_bonds(fr["symbols"], fr["xyz"], cn=(cand.get("meta") or {}).get("cn"))
    return chelate_helicity(fr["symbols"], fr["xyz"], bonds)


def make_figure(fc):
    global SPLIT
    F = fc.fig_cfg("fig1")
    SPLIT = F.get("split", SPLIT)
    P = S.PALETTE
    W = S.SIZES_MM[F.get("width", "double")] if isinstance(F.get("width", "double"), str) else float(F["width"])
    H = 2 * MARGIN + 2 * BAND + H1 + H2 + ROWGAP
    fig = S.house_figure(W, H)
    ax, W, H = canvas(fig)
    fs, fb, ft = S.TYPO.small, S.TYPO.base, S.TYPO.title
    k_lw = lw_scale()
    lh = line_h(fs, LS)

    def T(y):                                   # distance from the top edge -> data y
        return H - y

    def heading(x, top, letter, title, colour):
        """Panel letter and title on one baseline, identical offset above every box (letter None: the
        panel stands alone as its own figure, title only)."""
        yb = T(top - 1.9)
        if letter:
            ax.text(x, yb, letter, fontsize=S.TYPO.panel, fontweight="bold", color=P["ink"], ha="left",
                    va="baseline", zorder=6)
        ax.text(x + (S.title_dx_mm() if letter else 0.0), yb, title, fontsize=ft, fontweight="bold", color=colour,
                ha="left", va="baseline", zorder=6)

    def box(x, top, w, h, colour, fill=0.05, **kw):
        rbox(ax, x, T(top + h), w, h, colour=colour, fill=fill, **kw)

    FOOT_LINES = {}                             # footer Text objects per box (x -> [(Text, block)])

    def foot(x, top, w, blocks, reserve=0.0):
        """Footer of a top-row box: text blocks (text, size, colour, weight), each wrapped to the box
        width, stacked upwards from the shared last baseline; returns (distance from the top edge of
        the footer's top, the Text of the last line)."""
        yb = top + H1 - PAD - 0.8 - reserve      # shared last baseline (distance from the top); reserve: room below it
        lines = []
        for i, (txt, size, col, wt) in enumerate(blocks):
            if not txt:
                continue
            for ln in wrap_mm(txt, w - 2 * PAD, size, wt).split("\n"):
                lines.append((ln, size, col, wt, i))
        y, last, prev, prev_i = yb, None, None, None
        FOOT_LINES[x] = []
        for ln, size, col, wt, i in reversed(lines):
            if prev is not None:
                y -= line_h(prev, LS) + (0.9 if i != prev_i else 0.0)
            t = ax.text(x + w / 2, T(y), ln, fontsize=size, color=col, fontweight=wt, ha="center",
                        va="baseline", zorder=6)
            last = last or t
            FOOT_LINES[x].append((t, i))
            prev, prev_i = size, i
        ftop = y - (prev or fs) * S.PT_MM * 0.75 - 1.2
        return ftop, last

    cand = fc.pick("fig1_system", "F1")
    VECTOR = F.get("molecule_renderer", "pymol") == "vector"      # vector patches or PyMOL raster
    m = cand["meta"] if cand else {}

    # ================================================================== top row
    top1 = MARGIN + BAND
    ax_ = MARGIN
    WB = W - 2 * MARGIN - 2 * GUTTER - WA - WC
    bx = ax_ + WA + GUTTER
    cx = bx + WB + GUTTER
    ymid = T(top1 + H1 / 2)
    for x0 in (ax_ + WA, bx + WB):
        xa = x0 + (GUTTER - ARROW_LEN) / 2
        arrow(ax, (xa, ymid), (xa + ARROW_LEN, ymid), colour=P["ink2"])

    # ------------------------------------------------------------------ a: Lewis structure
    heading(ax_, top1, "a", "Lewis structure", P["ink"])
    box(ax_, top1, WA, H1, P["rule"], fill=0, fc="white")
    ftop_a, _ = foot(ax_, top1, WA, [(formula_mathtext(m.get("formula", ""), m.get("charge") or 0), fb, P["ink"],
                                      "normal"),
                                     ("graph, charges, bond orders", fs, P["ink2"], "normal")])
    smi = fc.smiles_of_candidate(cand) if cand else None
    la_h = ftop_a - (top1 + PAD)
    if cand and cand.get("lewis_svg"):         # the candidate's own drawing, kept as vector
        fc.place_svg(ax, cand["lewis_svg"], ax_ + PAD, T(ftop_a), WA - 2 * PAD, la_h)
    elif smi:
        draw_lewis(ax, smi, fit=(ax_ + PAD, T(ftop_a), WA - 2 * PAD, la_h),
                   max_scale=6.0, fontsize=fs, lw=0.5 * k_lw, metal_colour=P["constructor"], dative=True)

    # ------------------------------------------------------------------ b: counted isomer space
    heading(bx, top1, "b", "Counted isomer space (MANTA)", P["constructor"])
    box(bx, top1, WB, H1, P["constructor"])
    groups = (cand or {}).get("frames", {}).get("isomer_groups") or []
    nc = m.get("n_isomers_counted")
    RL = 3.6                                   # row-label strip (Delta / Lambda) left of the grid
    LBL = line_h(fb, 1.0) + 1.2                # column-label strip above the grid
    gx0, gx1 = bx + PAD + RL, bx + WB - PAD - 0.6
    gtop = top1 + PAD + LBL
    n_line = ""
    if cand and groups:
        cols, hands = [], []
        for lab, ks in groups:
            h = {k: _frame_helicity(fc, cand, k) for k in ks}
            ks = sorted(ks, key=lambda k: {"Delta": 0, "Lambda": 1}.get(h[k], 2))
            cols.append((lab, ks))
            hands.append([h[k] for k in ks])
        nrow = max(len(ks) for _, ks in cols)
        ncol = len(cols)
        n_line = f"N = {nc} coordination isomers ({ncol}\u00a0diastereomers\u00a0×\u00a0{nrow}\u00a0enantiomers)" if nc else ""
    elif cand:
        n_line = f"N = {nc} coordination isomers" if nc else ""
    ftop_b, _ = foot(bx, top1, WB, [(n_line, fb, P["constructor"], "bold"),
                                    ("orbits of admissible donor-to-vertex maps under rotations and ligand "
                                     "symmetries; mirror images distinct", fs, P["ink2"], "normal")])
    gbot = ftop_b
    if cand and groups:
        # columns = diastereomers, rows = the two enantiomers (Delta on top when determinable)
        # the camera rule draws a mirror image as the LEFT-RIGHT reflection of its partner; the mirror
        # line of this grid is HORIZONTAL (between the rows), so the second row is turned by 180 deg in
        # the screen plane: left-right reflection + 180 deg = up-down reflection, i.e. each lower
        # drawing is the reflection of the upper one in the dashed line (the frames themselves are the
        # built ones, only the camera turns)
        items = [(cand, "main", k, f"isomer_{lab.replace(' ', '_')}_{r + 1}", (0, 0, 180) if r == 1 else None)
                 for lab, ks in cols for r, k in enumerate(ks)]
        # cell size from the drawings themselves: the common scale that fits every molecule into its
        # column, the row height = the tallest molecule at that scale; the block (labels + grid) is
        # then centred vertically between the box top and the footer
        if VECTOR:
            scenes = fc.scene_set("fig1", items, highlight="none")
            sizes = [(e[1] - e[0], e[3] - e[2]) for e in (sc_["extent"] for sc_ in scenes)]
        else:
            from PIL import Image
            imgs = fc.render_set("fig1", [it[:4] for it in items], highlight="none", trim="each")
            sizes = [Image.open(p).size for p, _ in imgs]
        cpad = 0.35
        rgap = 2.0                             # gap between the rows (the mirror line sits in it)
        cw = (gx1 - gx0) / ncol
        s = min(min((cw - 2 * cpad) / w_, ((gbot - gtop - (nrow - 1) * rgap) / nrow - 2 * cpad) / h_)
                for w_, h_ in sizes)
        ch = max(h_ for _, h_ in sizes) * s + 2 * cpad
        free = (gbot - gtop) - nrow * ch - (nrow - 1) * rgap
        gtop = gtop + free / 2
        cells = [(gx0 + q * cw, T(gtop + r * (ch + rgap) + ch), cw, ch)
                 for q, (_, ks) in enumerate(cols) for r in range(len(ks))]
        for q, (lab, _) in enumerate(cols):
            ax.text(gx0 + (q + 0.5) * cw, T(gtop - 1.0), lab, fontsize=fb, fontweight="bold", color=P["ink"],
                    ha="center", va="baseline", zorder=6)
        if VECTOR:
            place_scenes_common_scale(ax, scenes, cells, pad=cpad)
        else:
            place_images_common_scale(ax, [p for p, _ in imgs], cells, pad=cpad)
        # row labels: Delta / Lambda only if every column agrees and each pair is a true mirror pair
        consistent = all(len(hs) == nrow and len(set(hs)) == nrow and None not in hs for hs in hands) and \
            all(hs == hands[0] for hs in hands)
        for r in range(nrow):
            yc = T(gtop + r * (ch + rgap) + ch / 2)
            if consistent:
                ax.text(bx + PAD + RL / 2, yc, GREEK[hands[0][r]], fontsize=fb, fontweight="bold", color=P["ink"],
                        ha="center", va="center", zorder=6)
            elif r > 0:
                ax.text(bx + PAD + RL / 2, yc, "mirror image", fontsize=fs, color=P["ink2"], ha="center",
                        va="center", rotation=90, zorder=6)
        if nrow > 1:                           # thin mirror line between the rows
            ym = T(gtop + ch + rgap / 2)
            ax.plot([gx0 + 1.0, gx1 - 1.0], [ym, ym], color=P["rule"], lw=0.4 * k_lw, ls=(0, (2, 1.5)), zorder=4)
    elif cand:
        iso = cand["frames"]["isomers"][: int(F.get("isomers_max", 6))]
        n = len(iso)
        ncol = 3 if n > 4 else (2 if n > 1 else 1)
        nrow = (n + ncol - 1) // ncol if n else 1
        cw, ch = (gx1 - gx0) / ncol, (gbot - gtop) / nrow
        if iso:
            imgs = fc.render_set("fig1", [(cand, "main", k, f"isomer_{i + 1}") for i, k in enumerate(iso)],
                                 highlight="none", trim="each")
            cells = [(gx0 + (i % ncol) * cw, T(gtop + (i // ncol + 1) * ch), cw, ch) for i in range(n)]
            place_images_common_scale(ax, [p for p, _ in imgs], cells, pad=0.5)

    # ------------------------------------------------------------------ c: construction
    heading(cx, top1, "c", "Deterministic build (MANTA)", P["constructor"])
    box(cx, top1, WC, H1, P["constructor"])
    share = fc.num("ffree.system_share_pct" + ("_per_molecule" if fc.unit() == "molecules" else ""))
    share_txt = f"builds {share:.1f} % of the built benchmark {fc.unit()}" if share is not None else ""
    other_txt = "all others: force-field path" if share is not None else ""
    # the 'preliminary' tag follows the grey line or the last bold line when it fits there; else it
    # takes a footer line of its own (so it never covers the molecule)
    tag_w = 1.05 * text_w("preliminary", S.fsz(fs - 0.4), "bold") + 2.4   # + the bbox padding of the tag
    room = WC - 2 * PAD - 1.6 - tag_w
    own_tag_line = PRELIM_TAG and bool(share_txt) and 1.05 * text_w(other_txt, fs) > room and \
        1.05 * text_w(wrap_mm(share_txt, WC - 2 * PAD, fs, "bold").split("\n")[-1], fs, "bold") > room
    ftop_c, l2 = foot(cx, top1, WC,
                      [(share_txt, fs, P["constructor"], "bold"), (other_txt, fs, P["ink2"], "normal")],
                      reserve=line_h(fs, LS) + 0.4 if own_tag_line else 0.0)
    bullets = ["donors on the ideal vertices at covalent-radius distances",
               "each ligand turned so that its lone pair points at the metal",
               "metal and donors frozen; only the ligand periphery is relieved",
               "constructor path: no force field on a free metal center",
               "same input, same bytes"]
    BX = 2.6                                   # bullet indent
    BGAP = 0.7                                 # gap between bullets
    bullets = [wrap_mm(b, WC - 2 * PAD - 1.0 - BX, fs) for b in bullets]
    bl_h = sum(lh * (b.count("\n") + 1) for b in bullets) + BGAP * (len(bullets) - 1)
    bbot = ftop_c - 0.6
    btop = bbot - bl_h
    IMG_H = btop - 1.5 - (top1 + PAD)          # the molecule takes all height above the list
    if cand:
        k_main = cand["frames"]["main"]
        for lab, ks in groups:                 # the top-row member of the main frame's column
            if k_main in ks:
                k_main = sorted(ks, key=lambda k: {"Delta": 0, "Lambda": 1}.get(_frame_helicity(fc, cand, k), 2))[0]
        if VECTOR:
            sc_c = fc.scene_set("fig1", [(cand, "main", k_main, "constructed_frame")], highlight="none")
            place_scenes_common_scale(ax, sc_c, [(cx + PAD, T(top1 + PAD + IMG_H), WC - 2 * PAD, IMG_H)])
        else:
            png, _ = fc.asset("fig1", "constructed_frame", cand, "main", k_main, highlight="none")
            place_image(ax, png, cx + PAD, T(top1 + PAD + IMG_H), WC - 2 * PAD, IMG_H)
    bxl = cx + PAD + 0.6
    yy = btop
    for b in bullets:
        ax.plot([bxl + 0.6], [T(yy) - fs * S.PT_MM * 0.62], marker="o", ms=1.6 * k_lw, color=P["constructor"],
                zorder=6)
        label(ax, bxl + BX, T(yy), b, size=fs, linespacing=LS)
        yy += lh * (b.count("\n") + 1) + BGAP
    if PRELIM_TAG and share is not None and l2 is not None:
        # the 'preliminary' tag: centred on its own reserved footer line, or after the last footer line
        # (or the last bold line above it) when it fits there; the line + tag pair is centred on the box
        r = fig.canvas.get_renderer()
        inv = ax.transData.inverted()

        def width(a):
            return inv.transform(a.get_window_extent(r).get_points())[:, 0] @ [-1, 1]

        t = tag(ax, 0, 0, "preliminary", ha="left", va="center")
        tw = width(t)
        if own_tag_line:
            t.set_ha("center")
            t.set_position((cx + WC / 2, T(top1 + H1 - PAD - 0.8) + fs * S.PT_MM * 0.36))
        else:
            cand_lines = [l2] + [tx for tx, i in FOOT_LINES.get(cx, []) if i == 0][:1]   # bottom line of block 0
            for ln_ in cand_lines:
                lw_ = width(ln_)
                if lw_ + 1.6 + tw <= WC - 2 * PAD:
                    x0 = cx + (WC - lw_ - 1.6 - tw) / 2
                    ln_.set_ha("left")
                    ln_.set_x(x0)
                    t.set_position((x0 + lw_ + 1.6 + 0.35, ln_.get_position()[1] + fs * S.PT_MM * 0.36))
                    break
            else:
                t.set_ha("right")
                t.set_va("top")
                t.set_position((cx + WC - PAD - 0.4, T(top1 + PAD)))

    # ================================================================== bottom row
    top2 = top1 + H1 + ROWGAP + BAND
    WE = W - 2 * MARGIN - GUTTER - WD
    dx, ex = MARGIN, MARGIN + WD + GUTTER

    # ------------------------------------------------------------------ d: audit
    heading(dx, top2, None if SPLIT else "d", "Crystal-anchored audit (WEDDELL)", P["weddell"])
    box(dx, top2, WD, H2, P["weddell"])
    LC = 18.0                                  # left column: frames and crystal
    qx = dx + PAD + LC + 4.0
    qw = dx + WD - PAD - qx
    qgap = 1.8
    BR = 2.0                                   # badge radius
    xh = fc.num("curated.crystal_hard_pct") or {}
    texts = [("Is the crystal's isomer among the frames?", "best-of over valid frames; alternatives never penalized"),
             ("Is every frame free of hard findings?", "no frame can hide behind a good one"),
             ("Reference: the same checks on the crystal",
              f"{xh.get('metal_crystals_pct', '?')} % of the crystals carry a hard finding "
              "(crystal errors, disorder and false alarms)")]
    tagw = text_w("preliminary", S.fsz(fs - 0.4), "bold") + 1.6
    QP = 1.5                                   # inner padding of the question boxes
    blocks, hs = [], []
    for i, (t1, t2) in enumerate(texts):
        ref = i == 2
        tx_off = QP + (2 * BR + 1.2 if not ref else 0.6)
        w = qw - tx_off - QP
        a1, a2 = wrap_mm(t1, w, fs, "bold"), wrap_mm(t2, w, fs)
        n1, n2 = a1.count("\n") + 1, a2.count("\n") + 1
        tag_line = False
        if ref and PRELIM_TAG:   # the 'preliminary' tag follows the last body line, or takes a line of its own
            tag_line = text_w(a2.split("\n")[-1], fs) + 1.8 + tagw > w
        blocks.append((tx_off, a1, a2, n1, n2, tag_line))
        hs.append(2 * QP + (n1 + n2 + tag_line) * lh + 0.8)
    extra = max(0.0, (H2 - 2 * PAD - 2 * qgap - sum(hs)) / 3)
    hs = [h_ + extra for h_ in hs]
    qtops = [top2 + PAD + sum(hs[:i]) + i * qgap for i in range(3)]
    for i, (tx_off, a1, a2, n1, n2, tag_line) in enumerate(blocks):
        ref = i == 2
        qh = hs[i]
        rbox(ax, qx, T(qtops[i] + qh), qw, qh, colour=P["crystal"] if ref else P["weddell"],
             fill=0.04 if ref else 0.12, lw=0.5 if ref else 0.6, z=2, dashed=ref)
        tx = qx + tx_off
        y0 = qtops[i] + QP + extra / 2         # text block centred vertically in its box
        if not ref:
            badge(ax, qx + QP + BR, T(y0 + fs * S.PT_MM * 0.62), str(i + 1), P["weddell"], r=BR, fs=fs)
        label(ax, tx, T(y0), a1, size=fs, weight="bold", linespacing=LS)
        label(ax, tx, T(y0 + n1 * lh + 0.8), a2, size=fs, colour=P["ink2"], linespacing=LS)
        if ref and PRELIM_TAG:
            yl = y0 + n1 * lh + 0.8 + (n2 - 1 + tag_line) * lh + fs * S.PT_MM * 0.62
            xt = tx if tag_line else tx + text_w(a2.split("\n")[-1], fs) + 1.8 + 0.35
            tag(ax, xt, T(yl), "preliminary", ha="left", va="center")
    # frames: centred on the two question boxes
    fw_, fh_, fgap = 3.0, 5.6, 0.7
    frow_w = 5 * fw_ + 4 * fgap
    fx0 = dx + PAD + (LC - frow_w) / 2
    fcy = (qtops[0] + qtops[1] + hs[1]) / 2
    for i in range(5):
        rbox(ax, fx0 + i * (fw_ + fgap), T(fcy + fh_ / 2), fw_, fh_, colour=P["constructor"], fill=0.18, lw=0.5,
             radius=0.6, z=3)
    ax.text(dx + PAD + LC / 2, T(fcy + fh_ / 2 + 1.0), wrap_mm("every emitted frame", LC + 1.0, fs), fontsize=fs,
            color=P["ink2"], ha="center", va="top", linespacing=LS, zorder=6)
    for i in range(2):
        arrow(ax, (fx0 + frow_w + 0.6, T(fcy)), (qx - 0.5, T(qtops[i] + hs[i] / 2)), colour=P["weddell"], lw=0.6)
    ccy = qtops[2] + hs[2] / 2
    dmx = dx + PAD + LC / 2
    ax.plot([dmx], [T(ccy - 2.4)], marker="D", ms=5.0 * k_lw, mfc=tint(P["crystal"], 0.15), mec=P["crystal"],
            mew=0.6 * k_lw, zorder=6)
    ax.text(dmx, T(ccy), wrap_mm("the system's own crystal (never shown)", LC + 2.0, fs), fontsize=fs,
            color=P["ink2"], ha="center", va="top", linespacing=LS, zorder=6)
    arrow(ax, (dmx + 2.4, T(ccy - 2.4)), (qx - 0.5, T(ccy - 1.0)), colour=P["crystal"], lw=0.5, ls=(0, (2, 1.4)))

    # ------------------------------------------------------------------ e: loop
    heading(ex, top2, None if SPLIT else "e", "Agentic LLM loop under audit", P["loop"])
    box(ex, top2, WE, H2, P["loop"], fill=0.04)
    ng = NODE_GAP
    bw0 = (WE - 2 * PAD - 2 * ng) / 3
    bws = [bw0 - MID_EXTRA / 2, bw0 + MID_EXTRA, bw0 - MID_EXTRA / 2]   # the middle column holds the rule list
    xs = [ex + PAD + sum(bws[:i]) + i * ng for i in range(3)]
    NODES = {"agent": ("LLM coding agent", "one root-cause change behind a default-off switch", 0),
             "ab": ("A/B build of the pool", "byte-identical systems are not re-read", 1),
             "weddell": ("WEDDELL", "version-stamped; both arms under one version", 2),
             "gate": ("Never-worse gate", "every capability kept; absolute hard frames", 2),
             "manta": ("MANTA main branch", "landed change; next round starts here", 0)}
    NP = 1.8                                   # inner padding of the nodes
    wrapped = {k: (wrap_mm(a, bws[c] - 2 * NP, fs, "bold"), wrap_mm(b, bws[c] - 2 * NP, fs))
               for k, (a, b, c) in NODES.items()}

    def node_h(k):
        a, b = wrapped[k]
        return NP + (a.count("\n") + b.count("\n") + 2) * lh + 0.6 + NP - 0.3

    nh1 = max(node_h(k) for k in ("agent", "ab", "weddell"))
    nh2 = max(node_h(k) for k in ("gate", "manta"))
    ya = top2 + PAD
    yb_ = ya + nh1 + ROW_GAP_E

    def node(c, ytop, col, k, nh):
        a, b = wrapped[k]
        x = xs[c]
        rbox(ax, x, T(ytop + nh), bws[c], nh, colour=col, fill=0.12, lw=0.6, z=2)
        label(ax, x + NP, T(ytop + NP), a, size=fs, weight="bold", linespacing=LS)
        label(ax, x + NP, T(ytop + NP + (a.count("\n") + 1) * lh + 0.6), b, size=fs, colour=P["ink2"],
              linespacing=LS)

    node(0, ya, P["loop"], "agent", nh1)
    node(1, ya, P["constructor"], "ab", nh1)
    node(2, ya, P["weddell"], "weddell", nh1)
    node(2, yb_, P["loop"], "gate", nh2)
    node(0, yb_, P["constructor"], "manta", nh2)
    hl = top2 + H2 - PAD - yb_
    rbox(ax, xs[1], T(yb_ + hl), bws[1], hl, colour=P["human"], fill=0.05, lw=0.6, z=2, dashed=True)
    label(ax, xs[1] + NP, T(yb_ + NP), "Landing rule", size=fs, weight="bold")
    RX = 2.0                                   # rule text indent (after the square marker)
    rules = [wrap_mm(r_, bws[1] - NP - RX - 0.8, fs) for r_ in
             ("capability kept under the previous judge", "absolute hard frames fall (not a share)", "human approval")]
    rtop = yb_ + NP + lh + 1.0
    rh = [(r_.count("\n") + 1) * lh for r_ in rules]
    rgap_ = min(1.4, max(0.5, (yb_ + hl - 1.0 - rtop - sum(rh)) / len(rules)))   # even list, not stretched
    yy_ = rtop
    for r_, h_ in zip(rules, rh):
        ax.plot([xs[1] + NP + 0.6], [T(yy_) - fs * S.PT_MM * 0.62], marker="s", ms=1.4 * k_lw, color=P["human"], zorder=6)
        label(ax, xs[1] + NP + RX, T(yy_), r_, size=fs, colour=P["ink2"], linespacing=LS)
        yy_ += h_ + rgap_
    ym = T(ya + nh1 / 2)
    for i in (0, 1):
        arrow(ax, (xs[i] + bws[i] + 0.4, ym), (xs[i + 1] - 0.4, ym), colour=P["ink2"], lw=0.6)
    arrow(ax, (xs[2] + bws[2] / 2, T(ya + nh1 + 0.4)), (xs[2] + bws[2] / 2, T(yb_ - 0.4)), colour=P["ink2"], lw=0.6)
    yr = T(yb_ + nh2 / 2)
    arrow(ax, (xs[2] - 0.4, yr), (xs[1] + bws[1] + 0.4, yr), colour=P["ink2"], lw=0.6)
    arrow(ax, (xs[1] - 0.4, yr), (xs[0] + bws[0] + 0.4, yr), colour=P["ink2"], lw=0.6)
    for xg, word in ((xs[2] - ng / 2, "pass"), (xs[1] - ng / 2, "land")):
        ax.text(xg, yr + 0.8, word, fontsize=fs, color=P["ink2"], ha="center", va="bottom", style="italic", zorder=6)
    arrow(ax, (xs[0] + bws[0] / 2, T(yb_ - 0.4)), (xs[0] + bws[0] / 2, T(ya + nh1 + 0.4)), colour=P["ink2"], lw=0.6)
    # 'block': an orthogonal (elbow) arrow from the gate's top edge up into the gap between the rows,
    # left through the gap, up into the agent's bottom edge; both vertical legs sit BLOCK_DX beside
    # the vertical arrows (Weddell -> gate, MANTA -> agent), so it crosses no box and no arrow
    ym_ = T(ya + nh1 + ROW_GAP_E / 2)
    xg_ = xs[2] + bws[2] / 2 - BLOCK_DX
    xa_ = xs[0] + bws[0] / 2 + BLOCK_DX
    yh_ = T(ya + nh1 + 0.4) - 1.8 * k_lw         # the dashed leg ends where a solid arrow head takes over
    lw_ = 0.6 * k_lw
    on_ = 2.0                                    # dash and nominal gap in units of the line width
    pts = [(xg_, T(yb_ - 0.4)), (xg_, ym_), (xa_, ym_), (xa_, yh_)]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        # each leg gets its own dash pattern, stretched so that it starts AND ends on a dash:
        # both corners are then solid instead of falling into a gap of one global pattern
        L_lw = math.hypot(x1 - x0, y1 - y0) * 72.0 / 25.4 / lw_
        n = max(1, round((L_lw + 1.3) / (on_ + 1.3)))
        off = (L_lw - n * on_) / (n - 1) if n > 1 else 0.0
        ax.plot([x0, x1], [y0, y1], color=P["loop"], lw=lw_,
                ls=(0, (on_, max(off, 0.6))) if n > 1 else "-", dash_capstyle="butt", zorder=3)
    e_ = on_ * lw_ * 25.4 / 72.0
    for (xp, yp), (xc, yc), (xn, yn) in zip(pts[:-2], pts[1:-1], pts[2:]):
        # a short solid elbow on each corner, mitred, so the turn reads as one clean right angle
        lu = math.hypot(xp - xc, yp - yc) or 1.0
        lv = math.hypot(xn - xc, yn - yc) or 1.0
        ax.plot([xc + (xp - xc) / lu * e_, xc, xc + (xn - xc) / lv * e_],
                [yc + (yp - yc) / lu * e_, yc, yc + (yn - yc) / lv * e_],
                color=P["loop"], lw=lw_, solid_joinstyle="miter", solid_capstyle="butt", zorder=3)
    arrow(ax, (xa_, yh_ - 0.3), (xa_, T(ya + nh1 + 0.4)), colour=P["loop"], lw=0.6)
    # the word sits ON the dashed line (panel-tinted background), so it needs no room above it
    ax.text((xg_ + xa_) / 2, ym_, "block", fontsize=fs, color=P["loop"], ha="center", va="center",
            style="italic", zorder=6,
            bbox=dict(boxstyle="square,pad=0.15", fc=tint(P["loop"], 0.04), ec="none"))

    prov = dict(system=cand["id"] if cand else None, isomer_frames=(cand or {}).get("frames", {}).get("isomers"))
    if cand and cand.get("local"):
        prov.update(isomer_groups=groups, isomer_count=m.get("isomer_count"))
    fc.provenance.setdefault("figures", {})["fig1"] = prov
    if not SPLIT:
        return fc.save(fig, "fig1_overview", image_dpi=F.get("image_dpi"))

    def crop(name, x0, x1, y0, y1, **kw):
        """Save the region [x0, x1] x [y0, y1] (data mm) as a figure of its own, text at the same size."""
        fig.set_size_inches((x1 - x0) * S.MM, (y1 - y0) * S.MM)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        return fc.save(fig, name, image_dpi=F.get("image_dpi"), origin=(x0, y0), **kw)

    y_row2 = T(top2 - BAND)                     # top edge of the bottom row's heading band
    ovl, fc._overlays = fc._overlays, []        # the only overlay (Lewis structure) belongs to panel a
    out = crop("fig1d_audit", 0.0, dx + WD + MARGIN, 0.0, y_row2, close=False)
    out += crop("fig1e_loop", ex - MARGIN, W, 0.0, y_row2, close=False)
    fc._overlays = ovl
    out += crop("fig1abc_manta", 0.0, W, T(top1 + H1 + MARGIN), H)
    return out
