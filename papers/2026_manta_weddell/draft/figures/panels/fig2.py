"""Figure 2 -- completeness: counted vs realised coordination isomers.

a  isomer gallery of one system: every counted isomer, grouped by diastereomer with both enantiomers
   (vector ball-and-stick as in Fig. 1, one camera rule, one scale); the crystal's diastereomer framed
b  counted vs realised isomers per system (all systems; heat map, log colour)
c  share of counted isomers realised, by the size of the counted set, per path
d  per-system coverage of the counted set, per path
e  the crystal's own isomer built on a valid frame, per structural class and path
"""
from __future__ import annotations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm

import style as S
from lib.intervals import wilson
from lib.chem import formula_mathtext
from lib.molecules import place_scenes_common_scale
from lib.schematic import canvas, label, line_h, lw_scale, rbox, tag, tint, wrap_mm


def rows_where(tab, **kw):
    return [r for r in (tab or []) if all(r.get(k) == v for k, v in kw.items())]




# ---------------------------------------------------------------- layout constants (mm from the top-left)
# Panel a (left) is a grid as in Fig. 1b: one column per diastereomer, its two enantiomers one
# above the other with the mirror line between them; b and d share the right column next to a,
# c and e the full-width row below.
GX, GY, GW = 2.0, 7.5, 117.0  # the gallery box (its height follows from its content)
PAD = 2.5          # inner padding
COL_GAP = 4.0      # gap between two diastereomer columns
MOL_H = 31.0       # height of one molecule cell (38 before the design pass of 23.11.2026: the figure was
                   # 197 mm high and printed at 0.653 of its width, its text below the 5.8 pt floor)
ROW_GAP = 3.0      # gap between the two enantiomer rows (the mirror line sits in it)
LS = 1.15          # line spacing of wrapped text
RX = GX + GW + 4.0  # left edge of the right column (panel letters of b and d)
GREEK = {"Delta": "Δ", "Lambda": "Λ"}


def _isomer_gallery(fc, ax, T, cand, draw=True):
    """Every counted isomer as a vector ball-and-stick (Fig. 1 style, all H, one scale, one camera
    rule): one column per diastereomer, its enantiomers one above the other with a mirror line
    between them; the crystal's diastereomer is framed.  N from MANTA's enumerator.  Header, column
    labels and footer take the height of their (wrapped) text.  Returns the height of the box."""
    from panels.fig1 import _frame_helicity
    P = S.PALETTE
    fs, fb = S.TYPO.small, S.TYPO.base
    lhs, lhb = line_h(fs, LS), line_h(fb, LS)
    m = cand["meta"]
    groups = cand["frames"].get("isomer_groups") or [(str(i + 1), [k]) for i, k in enumerate(cand["frames"]["isomers"])]
    cols = []
    for lab, ks in groups:                       # Delta first in every group
        h = {k: _frame_helicity(fc, cand, k) for k in ks}
        cols.append((lab, sorted(ks, key=lambda k: {"Delta": 0, "Lambda": 1}.get(h[k], 2)), h))
    ncol = len(cols)
    nrow = max(len(ks) for _, ks, _ in cols)
    x0, x1 = GX + PAD, GX + GW - PAD
    cw = (x1 - x0 - COL_GAP * (ncol - 1)) / ncol
    crys = m.get("crystal_isomer")
    path = {"legacy": "force-field path", "constructor": "constructor"}.get(m.get("built_by"), "")
    nb = sum(len(ks) for _, ks, _ in cols)       # built isomers = every frame of every group
    built = f"all {nb} counted isomers built" if nb == m.get("n_isomers_counted") else \
        f"{nb} of {m.get('n_isomers_counted')} counted isomers built"
    hf = m.get("weddell_note") or ("no hard frame by WEDDELL" + (f"; {m['weddell_missed']}" if m.get("weddell_missed") else ""))
    how = f"built by the {path} ({m.get('build_note', 'shipped configuration')})" if path else ""
    how2 = hf if (path and (m.get("n_hard_frames") == 0 or m.get("weddell_note"))) else ""
    head = lhb + lhs + (lhs if how else 0.0) + (lhs if how2 else 0.0) + 1.2
    # column labels: wrapped to the column width (the crystal's column adds 'crystal isomer')
    glabs = []
    for lab, ks, _ in cols:
        t = lab + (" · crystal isomer" if crys is not None and lab == crys else "")
        glabs.append(wrap_mm(t, cw + COL_GAP - 1.0, fb, "bold"))
    ghead = max(g.count("\n") + 1 for g in glabs) * lhb + 1.4
    # footer: N (bold) and its definition, wrapped to the box width
    nc = m.get("n_isomers_counted")
    f1 = wrap_mm(f"N = {nc} coordination isomers ({ncol} diastereomers × {nrow} enantiomers)", GW - 2 * PAD,
                 fb, "bold")
    f2 = wrap_mm("counted by MANTA's enumerator: orbits of donor-to-vertex maps under the rotation group; "
                 "mirror images counted separately", GW - 2 * PAD, fs)
    n1, n2 = f1.count("\n") + 1, f2.count("\n") + 1
    foot = n1 * lhb + 0.9 + n2 * lhs + 1.6
    # Delta/Lambda only for octahedral tris-chelates (IUPAC skew-line rule on every frame); a
    # mirror pair of another polyhedron is shown by the mirror line alone
    handed = (cand.get("view") or {}).get("orient") == "chelate_propeller" and \
        all(h[k] in GREEK for _, ks, h in cols for k in ks)
    hand = lhb + 0.6 if handed else 0.0
    GH = 2 * PAD + head + ghead + nrow * (MOL_H + hand) + (nrow - 1) * ROW_GAP + foot
    if not draw:
        return GH
    rbox(ax, GX, T(GY + GH), GW, GH, colour=P["rule"], fill=0, fc="white", lw=0.5)
    # header: the system in words (line 1), its formula (line 2, left) with what was built (right)
    label(ax, x0, T(GY + PAD), m.get("name") or m.get("description", ""), size=fb, weight="bold")
    label(ax, x0, T(GY + PAD + lhb), formula_mathtext(m["formula"], m.get("charge") or 0), size=fs,
          colour=P["ink2"])
    label(ax, x1, T(GY + PAD + lhb), built, size=fs, weight="bold", colour=P["ink"], ha="right")
    if how:
        label(ax, x1, T(GY + PAD + lhb + lhs), how, size=fs,
              colour=P["legacy"] if "legacy" in path else P["constructor"], ha="right")
    if how2:                                     # the WEDDELL reading, with what it misses
        label(ax, x1, T(GY + PAD + lhb + 2 * lhs), how2, size=fs, colour=P["ink2"], ha="right")
    ytop = GY + PAD + head + ghead               # top of the first molecule row
    items, cells = [], []
    for q, (lab, ks, h) in enumerate(cols):
        cx = x0 + q * (cw + COL_GAP)
        for r, k in enumerate(ks):
            yr = ytop + r * (MOL_H + hand + ROW_GAP)
            # second row turned 180 deg in the screen plane: the camera rule draws a mirror image as the
            # left-right reflection, the mirror line here is horizontal -> up-down reflection in that line
            items.append((cand, "main", k, f"isomer_{lab}_{GREEK.get(h[k], k)}", (0, 0, 180) if r == 1 else None))
            cells.append((cx, T(yr + MOL_H), cw, MOL_H))
            if handed:
                ax.text(cx + cw / 2, T(yr + MOL_H + hand - 0.9), GREEK[h[k]], fontsize=fb, fontweight="bold",
                        color=P["ink"], ha="center", va="baseline", zorder=6)
        is_x = crys is not None and lab == crys
        gb = ytop + nrow * (MOL_H + hand) + (nrow - 1) * ROW_GAP
        if is_x:                                 # the crystal's diastereomer (both enantiomers: racemic crystal)
            rbox(ax, cx - COL_GAP / 2 + 0.4, T(gb + 0.4), cw + COL_GAP - 0.8, gb + 0.4 - (ytop - ghead - 0.2),
                 colour=P["crystal"], fill=0.035, lw=0.5, dashed=True, radius=1.2, z=2)
        ax.text(cx + cw / 2, T(ytop - 1.0), glabs[q], fontsize=fb, fontweight="bold", color=P["ink"],
                ha="center", va="bottom", linespacing=LS, zorder=6)
        if len(ks) > 1:                          # mirror line between the two enantiomers
            ym = T(ytop + MOL_H + hand + ROW_GAP / 2)
            ax.plot([cx + 1.5, cx + cw - 1.5], [ym, ym], color=P["rule"], lw=0.4 * lw_scale(),
                    ls=(0, (2, 1.5)), zorder=4)
    scenes = fc.scene_set("fig2", items, highlight=None)     # per-molecule override (config molecules:)
    place_scenes_common_scale(ax, scenes, cells, pad=0.35)
    yf = GY + GH - PAD - foot + 1.6              # top of the footer block
    ax.text(GX + GW / 2, T(yf), f1, fontsize=fb, fontweight="bold", color=P["constructor"],
            ha="center", va="top", linespacing=LS, zorder=6)
    ax.text(GX + GW / 2, T(yf + n1 * lhb + 0.9), f2, fontsize=fs, color=P["ink2"], ha="center", va="top",
            linespacing=LS, zorder=6)
    return GH


# ---------------------------------------------------------------- data panels (mm from the top-left)
AX_H2 = 35.0       # axes height of c and e (the row below panel a; 37 before 23.11.2026)
B_AX = (RX + 11.0, 14.5, 37.0)   # panel b: axes x, top, size (square heat map)
D_AX_X, D_AX_W = RX + 19.0, 38.5  # panel d: axes left edge and width


def make_figure(fc):
    F = fc.fig_cfg("fig2")
    P, L = S.PALETTE, S.LABELS
    cand = fc.pick("fig2_system", "F3")
    GH = _isomer_gallery(fc, None, None, cand, draw=False) if cand else 100.0
    A_BOT = GY + GH                     # bottom edge of panel a (b and d end there too)
    ROW2 = A_BOT + 7.0                  # panel letters of c and e
    AX_TOP2 = ROW2 + 10.5
    fig = S.house_figure(F.get("width", "double"), AX_TOP2 + AX_H2 + 19.0)
    ax0, W, H = canvas(fig)
    k = lw_scale()

    def T(y):
        return H - y

    # ------------------------------------------------------------------ a: gallery
    S.panel_head(fig, "a", 1.0, 1.0, "Counted and built isomers of one system")
    if cand:
        _isomer_gallery(fc, ax0, T, cand)

    # ------------------------------------------------------------------ b: heat map
    M = fc.table("isomers_theory_vs_realised.csv") or []
    U, U1 = fc.unit(), fc.unit(False)
    bx, btop, bs = B_AX
    ax = fig.add_axes(S.mm_rect(fig, bx, btop, bs, bs))
    S.panel_head(fig, "b", RX, 1.0, f"Counted vs realized, per {U1}", title_w_mm=W - RX - S.title_dx_mm() - 1)
    if M:
        keys = [k_ for k_ in M[0].keys() if k_ != "n_realised_by_n_theory"]
        A = np.array([[float(r[k_] or 0) for k_ in keys] for r in M])
        cmap = LinearSegmentedColormap.from_list("seq", ["#EAF2F8", "#6BAED6", "#08306B"])
        n_ = A.shape[0]
        e_ = np.arange(n_ + 1) - 0.5                # one vector cell per count (no embedded bitmap)
        im = ax.pcolormesh(e_, e_, np.ma.masked_where(A == 0, A), cmap=cmap, norm=LogNorm(1, A.max()),
                           edgecolors="none", linewidth=0, rasterized=False)
        ax.set_aspect("equal")
        n = len(keys)
        ax.plot([-0.5, n - 0.5], [-0.5, n - 0.5], color=P["ink3"], lw=0.5 * k, ls=(0, (2, 1.5)))
        ticks = list(range(0, n, 3))
        ax.set_xticks(ticks)
        ax.set_xticklabels([keys[t].replace(">=", "≥") for t in ticks], fontsize=S.TYPO.small)
        ax.set_yticks(ticks)
        ax.set_yticklabels([keys[t].replace(">=", "≥") for t in ticks], fontsize=S.TYPO.small)
        ax.set_xlabel("counted isomers")
        ax.set_ylabel("realized isomers")
        cax = fig.add_axes(S.mm_rect(fig, bx + bs + 1.5, btop, 1.8, bs))
        cb = fig.colorbar(im, cax=cax)
        S.vector_colorbar(cb, k)                      # vector colour bar, no seams, decades only
        cb.set_label(U, fontsize=S.TYPO.small, labelpad=1.0)
    # status tag "preliminary" removed 24.11.2026: frozen build, final WEDDELL version

    # ------------------------------------------------------------------ c: realised share vs counted-set size
    D = fc.table("isomers_by_count_and_path.csv") or []
    ax = fig.add_axes(S.mm_rect(fig, 14, AX_TOP2, RX - 24.0, AX_H2))
    S.panel_head(fig, "c", 1.0, ROW2, "Counted isomers realized")
    for nm, ck, mk in (("FF-free constructor", "constructor", "o"), ("legacy FF path", "legacy", "s")):
        rr = [r for r in rows_where(D, builder_path=nm) if (r["n_systems"] or 0) >= 10]
        xi = [int(str(r["n_counted"]).replace(">=", "")) for r in rr]
        ys = [100.0 * r["sum_realised"] / r["sum_counted"] for r in rr]
        ax.plot(xi, ys, marker=mk, ms=2.5 * k, lw=0.75 * k, color=P[ck], mec="none", label=L[ck])
    ax.set_xlabel(f"counted isomers per {U1}")
    ax.set_ylabel("realized (%)")
    ax.set_ylim(0, 102)
    ax.set_yticks(range(0, 101, 20))          # fixed steps (the auto locator changes them with the axes height)
    ax.set_xticks([1, 2, 4, 6, 8, 10, 12])
    ax.set_xticklabels(["1", "2", "4", "6", "8", "10", "≥12"])
    S.ygrid(ax)
    ax.legend(loc="lower left", fontsize=S.TYPO.small)
    ax.text(1.0, 1.03, f"groups with ≥ 10 {U}", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=S.TYPO.small, color=P["ink3"])

    # ------------------------------------------------------------------ d: coverage distribution
    Cb = fc.table("isomer_coverage_bins.csv") or []
    # d: two slim bars (Nature: bars with air between them); the block (title, legend, axes) sits
    # on the bottom line of panel a, the white goes between b and d
    d_h = 19.0
    d_axtop = A_BOT - 9.5 - d_h
    D_TOP = max(btop + bs + 11.0, d_axtop - (6.0 + 3 * line_h(S.TYPO.small, 1.25) + 1.5))   # panel letter of d
    d_axtop = D_TOP + 6.0 + 3 * line_h(S.TYPO.small, 1.25) + 1.5
    ax = fig.add_axes(S.mm_rect(fig, D_AX_X, d_axtop, D_AX_W, A_BOT - 9.5 - d_axtop))
    S.panel_head(fig, "d", RX, D_TOP, "Coverage of the counted set")
    bins = [("cov_0", "0 %"), ("cov_1_49", "1–49"), ("cov_50_99", "50–99"), ("cov_100", "100 %")]
    shades = [0.18, 0.40, 0.65, 1.0]
    for j, (nm, ck) in enumerate((("FF-free constructor", "constructor"), ("legacy FF path", "legacy"))):
        r = next(iter(rows_where(Cb, builder_path=nm)), None)
        if not r:
            continue
        left = 0.0
        for (k_, lab), a in zip(bins, shades):
            w = 100.0 * r[k_] / r["n"]
            ax.barh(j, w, left=left, height=0.55, color=tint(P[ck], a), edgecolor="white", lw=0.5 * k)
            if w > 9:
                ax.text(left + w / 2, j, f"{w:.0f}", ha="center", va="center", fontsize=S.TYPO.small,
                        color="white" if a > 0.6 else P["ink"])
            left += w
    ax.set_yticks([0, 1])
    ax.set_yticklabels([L["constructor"], L["legacy"].replace(" ", "\n")], fontsize=S.TYPO.small)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel(f"{U} (%)")
    from matplotlib.patches import Patch
    hs = [Patch(fc=tint(P["ink2"], a), ec="none", label=lab) for (_, lab), a in zip(bins, shades)]
    ax.legend(handles=hs, loc="lower left", bbox_to_anchor=(-0.45, 1.03), ncol=4, fontsize=S.TYPO.small,
              handlelength=0.8, handletextpad=0.3, columnspacing=0.6, title=f"coverage per {U1} (%)",
              title_fontsize=S.TYPO.small)

    # ------------------------------------------------------------------ e: crystal isomer per class
    X = fc.table("crystal_isomer_by_class.csv") or []
    classes = ["CN <= 3", "CN 4", "CN 5", "CN 6", "CN >= 7", "hapto (eta)", "multinuclear"]
    ax = fig.add_axes(S.mm_rect(fig, RX + 14.0, AX_TOP2, W - RX - 16.0, AX_H2))
    S.panel_head(fig, "e", RX, ROW2, "Crystal isomer built")
    for nm, ck, dx, mk in (("FF-free constructor", "constructor", -0.14, "o"),
                           ("legacy FF path", "legacy", 0.14, "s")):
        for i, c in enumerate(classes):
            r = next(iter(rows_where(X, **{"class": c}, builder_path=nm)), None)
            if not r or r.get("pct_of_determinable") is None:
                continue
            # 95 % Wilson interval over the molecules where the crystal isomer is determinable
            lo_, hi_ = wilson(r["pct_of_determinable"], (r.get("realised") or 0) + (r.get("not_realised") or 0))
            if lo_ is not None:
                ax.plot([i + dx, i + dx], [lo_, hi_], color=P[ck], lw=0.5 * k, zorder=2)
            ax.plot(i + dx, r["pct_of_determinable"], marker=mk, ms=2.5 * k, color=P[ck], mec="none", lw=0,
                    zorder=3)
    for i, c in enumerate(classes):
        r = next(iter(rows_where(X, **{"class": c}, builder_path="all systems")), None)
        if r and r.get("pct_of_determinable") is not None:
            ax.plot([i - 0.3, i + 0.3], [r["pct_of_determinable"]] * 2, color=P["all"], lw=0.75 * k)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(["≤3", "4", "5", "6", "≥7", "hapto", "multi-\nnucl."], fontsize=S.TYPO.small,
                       rotation=40, ha="right", rotation_mode="anchor")
    ax.set_xlabel("coordination number / class")
    ax.set_ylabel(f"of determinable\n{U} (%)")
    ax.set_ylim(0, 102)
    ax.set_yticks(range(0, 101, 20))
    S.ygrid(ax)
    h = [ax.plot([], [], marker=m_, ms=2.5 * k, lw=0, color=P[c_], mec="none", label=L[c_])[0]
         for m_, c_ in (("o", "constructor"), ("s", "legacy"))]
    h.append(ax.plot([], [], color=P["all"], lw=0.75 * k, label="all")[0])
    ax.legend(handles=h, loc="lower left", fontsize=S.TYPO.small, ncol=1)
    fc.provenance.setdefault("figures", {})["fig2"] = dict(system=cand["id"] if cand else None)
    return fc.save(fig, "fig2_completeness")
