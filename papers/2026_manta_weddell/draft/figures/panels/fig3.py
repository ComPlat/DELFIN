"""Figure 3 -- construction versus whole-complex optimisation.

a  four pairs: constructor frame vs force-field frame of the same system (vector ball-and-stick as in
   Fig. 1, superimposed on metal + donors, one scale per pair) with values measured on the two frames; one counterexample
b-e  the frozen build read with the final judge version, one vote per molecule (95 % bootstrap over molecules):
b  mean per-molecule hard-frame fraction: constructor frames, force-field frames added to the same molecules
   (the two form the paired comparison, bracketed), force-field-only molecules, all; crystal reference line
c  molecules without a hard frame: molecules with constructor frames (all their frames), force-field-only, all
d  paired within the same molecules: constructor minus force-field frames, per structural class
e  the largest hard-finding classes: constructor frames, added force-field frames, force-field-only molecules,
   crystal floor; right of it the key of b-e and the paired reading (per molecule against pooled over frames)
Before 29.11.2026 the block had six panels (b-g: a cumulative distribution as d, the paired bars as g).
"""
from __future__ import annotations

import numpy as np

import style as S
from lib.chem import formula_mathtext
from lib.labels import finding_name
from lib.molecules import place_scenes_common_scale
from lib.schematic import canvas, label, line_h, lw_scale, rbox, tag, text_w, wrap_mm

PNAME = {"FF-free constructor": "constructor", "legacy FF path": "legacy", "all systems": "all"}


def _row(tab, **kw):
    for r in tab or []:
        if all(r.get(k) == v for k, v in kw.items()):
            return r
    return None


# ---------------------------------------------------------------- layout constants of panel a (mm)
# Panel a is a 2 x 2 grid of pair cards (light tint, no outline; white gutters separate them).  In
# every card the header line carries the system (and its tag), below it the two frames side by side
# (constructor left, force field right) with their path names, and right of them the measured rows;
# the four cards share one height.  The molecule cells are narrow enough that every measured
# quantity and value fits one line (the card height then follows from the molecules, not the text).
MARGIN = 1.0      # outer margin left/right (the pair cards span the width between the margins)
GUTTER = 3.0      # white gap between the pair cards (both directions)
PAD = 1.6         # inner padding of every pair card
MOL_W = 19.6      # width of one molecule cell (two per card)
MOL_H = 21.5      # height of the molecule cells
TAB_GAP = 1.8     # gap between the molecule cells and the measured rows
ROWS = 3          # measured rows per pair (config: selection.fig3_pairs[].rows)
RGAP = 0.55       # gap between two measured rows
LS = 1.1          # line spacing of wrapped text
CARD = "#F4F4F4"  # card tint (the counterexample: a light tint of the force-field colour)
ROWGAP = 2.8      # gap between the pair cards and the data block (panel letters of b-d; 4.0 before the design
                  # pass of 23.11.2026, with R2 37.0: the figure printed at 0.702, now at full width)
# data block (b-g) on a three-column grid: panel letters at COLS, axes inside the column;
# positions relative to the row top; each row = heading band + axes + tick/label band
COLS = (1.0, 62.0, 123.0)
R1_AX, R1_H = 6.0, 19.0          # row 1 (b, c, d): axes top below the row top, axes height
R1 = 35.0                        # height of row 1 (incl. the gap to row 2)
R2_AX, R2_H = 5.5, 20.0          # row 2 (e, f, g)
R2 = 36.0                        # height of row 2


def _pair_measures(fc):
    """{"@P1/m_se_c": (constructor text, force-field text)} from data/tables/fig5a_pair_measures.csv, read
    as text (the printed strings, unit included)."""
    import csv
    import os
    with open(os.path.join(fc.repo, "data", "tables", "fig5a_pair_measures.csv")) as fh:
        return {f"@{r['pair']}/{r['measure']}": (r["constructor"], r["forcefield"]) for r in csv.DictReader(fh)}


def _pairs_panel(fc, fig, ax0, W, T):
    """Panel a: per pair the constructor frame and the force-field frame of the same system, both
    superimposed on metal + donors (element-preserving), one physical scale per pair,
    vector ball-and-stick with every hydrogen (Fig. 1 style), and values measured on the frames (no crystal).
    Returns (pairs, bottom edge of the pair boxes in mm from the top)."""
    P, L = S.PALETTE, S.LABELS
    fs = S.TYPO.small
    lh = line_h(fs, LS)
    S.panel_head(fig, "a", 1.0, 1.0, "The same system, built by the constructor and by the force-field path")
    sub_y = 1.0 + S.TYPO.panel * S.PT_MM * 1.05
    label(ax0, 1.0 + S.title_dx_mm(), T(sub_y),
          "median frame of each path; frames superimposed on metal and donors; one scale per pair",
          size=fs, colour=P["ink2"])
    TOP = sub_y + lh + 1.6
    pairs = fc.pick("fig3_pairs", "F2", n=4)
    if not pairs:
        label(ax0, W / 2, T(TOP + 20), "no candidate pairs", ha="center", colour=P["ink3"])
        return pairs, TOP + 40
    n = len(pairs)
    ncol = 2 if n > 1 else 1
    nrow = (n + ncol - 1) // ncol
    WP = (W - 2 * MARGIN - (ncol - 1) * GUTTER) / ncol
    tx0 = PAD + 2 * MOL_W + TAB_GAP              # left edge of the measured rows inside a box
    tw = WP - tx0 - PAD                          # their width
    vw = tw / 2                                  # width of one value column
    tag_fs = S.fsz(fs - 0.4)
    # text of every box, wrapped to its column; the header takes one line when name, formula and
    # tag fit side by side, else two (the same for all boxes)
    boxes = []
    for c in pairs:
        m = c["meta"]
        cx = m.get("counterexample")
        tg = (m.get("tag") or "counterexample") if (cx or m.get("tag")) else None
        name = m.get("name") or m.get("description", "")
        form = formula_mathtext(m["formula"], m.get("charge") or 0)
        need = text_w(name, fs, "bold") + 2.5 + text_w(form, fs) + (text_w(tg, tag_fs, "bold") + 3.0 if tg else 0)
        # value columns per card: the constructor column as wide as its widest value (+ a gap), so
        # that both values of a row stay on one line whenever the two fit side by side
        # a row [quantity, "@<pair>/<measure>"] takes both values from data/tables/fig5a_pair_measures.csv
        # (figures/tools/fig5a_pair_measures_2026_12_01.py, measured on the shipped pair frames, no crystal)
        raw = [[r_[0], *_pair_measures(fc)[r_[1]]] if len(r_) == 2 else r_ for r_ in (m.get("rows") or [])][:ROWS]
        w0 = max([text_w(r_[1], fs, "bold") for r_ in raw] + [0.0]) + 2.2
        w1 = max([text_w(r_[2], fs, "bold") for r_ in raw] + [0.0])
        v0w = min(max(w0, vw), tw - w1 - 0.2) if w0 + w1 + 0.2 <= tw else vw
        rows = [(wrap_mm(row[0], tw, fs), wrap_mm(row[1], (v0w - 1.0) / 0.96, fs, "bold"),   # 0.96: wrap_mm margin
                 wrap_mm(row[2], (tw - v0w) / 0.96, fs, "bold")) for row in raw]
        note = wrap_mm(m.get("note") or "", tw, fs) if m.get("note") else ""
        boxes.append(dict(c=c, m=m, cx=cx, tg=tg, name=name, form=form, one=need <= WP - 2 * PAD, rows=rows, v0w=v0w,
                          note=note))
    one = all(b["one"] for b in boxes)
    head = lh + 0.6 + (0.5 if any(b_["tg"] for b_ in boxes) else 0.0)   # header line: system name (+ formula
    # when it fits) and tag; + 0.5 mm with a chip, whose padding otherwise reaches the first body line
    form_h = 0.0 if one else lh + 0.2            # else the formula heads the molecule columns
    who = lh + 0.4                               # path names under the molecules
    tab_h = max(sum((r[0].count("\n") + 1 + max(r[1].count("\n"), r[2].count("\n")) + 1) * lh + RGAP
                    for r in b["rows"]) + ((b["note"].count("\n") + 1) * lh + 0.4 if b["note"] else 0)
                for b in boxes)
    body = max(form_h + MOL_H + who, tab_h)
    HA = PAD + head + body + PAD
    for i, b in enumerate(boxes):
        q, r_ = i % ncol, i // ncol
        x = MARGIN + q * (WP + GUTTER)
        y0 = TOP + r_ * (HA + GUTTER)
        m, cx, c = b["m"], b["cx"], b["c"]
        rbox(ax0, x, T(y0 + HA), WP, HA, colour=P["legacy"] if cx else CARD, fill=0.07 if cx else 0,
             fc=None if cx else CARD, lw=0, radius=1.0)
        label(ax0, x + PAD, T(y0 + PAD), b["name"], size=fs, weight="bold")
        ytop = y0 + PAD + head                   # top of the body
        if one:
            label(ax0, x + PAD + text_w(b["name"], fs, "bold") + 2.5, T(y0 + PAD), b["form"], size=fs,
                  colour=P["ink2"])
        else:
            label(ax0, x + PAD, T(ytop), b["form"], size=fs, colour=P["ink2"])
        if b["tg"]:                             # counterexample, or a pair where both paths fail
            tag(ax0, x + WP - PAD - 0.3, T(y0 + PAD + fs * S.PT_MM * 0.55), b["tg"],
                colour=P["legacy"] if cx else P["ink2"], ha="right")
        mh = body - form_h - who
        sc = fc.scene_set("fig3", [(c, "main", c["frames"]["constructor"], f"pair{i + 1}_constructor"),
                                   (c, "main", c["frames"]["legacy"], f"pair{i + 1}_forcefield")],
                          highlight="none", align=True)
        place_scenes_common_scale(ax0, sc, [(x + PAD + j * MOL_W, T(ytop + form_h + mh), MOL_W, mh) for j in range(2)],
                                  pad=0.4)              # one scale per PAIR (pairs differ in size)
        for j, w_ in enumerate(("constructor", "legacy")):
            ax0.text(x + PAD + (j + 0.5) * MOL_W, T(ytop + body - 0.6),
                     L[w_] if w_ == "constructor" else "Force field",   # the figure's one word for it
                     fontsize=fs, color=P[w_], fontweight="bold", ha="center", va="baseline", zorder=6)
        # measured rows: the quantity (grey), under it the two values in the path colours
        xt = x + tx0
        yl = ytop
        for lab, v0, v1 in b["rows"]:
            ax0.text(xt, T(yl), lab, fontsize=fs, color=P["ink2"], ha="left", va="top", linespacing=LS, zorder=6)
            yv = yl + (lab.count("\n") + 1) * lh
            for j, (w_, v) in enumerate((("constructor", v0), ("legacy", v1))):
                ax0.text(xt + j * b["v0w"], T(yv), v, fontsize=fs, color=P[w_], fontweight="bold", ha="left", va="top",
                         linespacing=LS, zorder=6)
            yl = yv + (max(v0.count("\n"), v1.count("\n")) + 1) * lh + RGAP
        if b["note"]:
            ax0.text(xt, T(ytop + body - (b["note"].count("\n") + 1) * lh), b["note"], fontsize=fs, style="italic",
                     color=P["legacy"] if cx else P["ink2"], ha="left", va="top", linespacing=LS, zorder=6)
    return pairs, TOP + nrow * HA + (nrow - 1) * GUTTER


def make_figure(fc):
    F = fc.fig_cfg("fig3")
    P, L = S.PALETTE, S.LABELS
    k_lw = lw_scale()
    # panel a first on a provisional canvas height: its height follows from its wrapped text
    import matplotlib.pyplot as plt
    probe = S.house_figure(F.get("width", "double"), 100)
    pax, PW, PH = canvas(probe)
    _, a_bot = _pairs_panel(fc, probe, pax, PW, lambda y: PH - y)
    plt.close(probe)
    fc.provenance.get("assets", {})
    D0 = a_bot + ROWGAP                         # top of the data block
    fig = S.house_figure(F.get("width", "double"), D0 + R1 + R2)
    ax0, W, H = canvas(fig)

    def T(y):
        return H - y

    # ------------------------------------------------------------------ a: pairs
    pairs, _ = _pairs_panel(fc, fig, ax0, W, T)

    # ------------------------------------------------------------------ data block: three-column grid
    # panel letters at COLS (the same three left edges in both rows); every line width, marker and
    # error bar below is given in PRINT pt (x k_lw): data lines 0.75, error bars and reference lines
    # 0.5 with 1.2 pt caps, markers 2.5 pt
    # 29.11.2026 (author): the data block is four panels and one key instead of six panels. b holds the
    # paired comparison (the former g, which repeated b's first two bars) and names it; the per-molecule
    # distribution (the former d) is gone; the finding classes (now e) get a key that names all four marks;
    # one vocabulary throughout: constructor and force-field path (the former "own" / "appended legacy").
    _data_block(fc, fig, ax0, W, T, D0, F, k_lw)
    fc.provenance.setdefault("figures", {})["fig3"] = dict(pairs=[c["id"] for c in pairs])
    print(f"fig3: pairs end {a_bot:.1f} mm, figure {H:.1f} mm (LaTeX limit 161.3 mm at full width)")
    return fc.save(fig, "fig3_construction_vs_optimisation")


# group key -> (axis label, colour key, hatched)
GROUPS = {"constructor_own": ("Constructor", "constructor", False),
          "constructor_appended": ("Force field, same", "legacy", True),
          "constructor_all": ("Constructor", "constructor", False),
          "legacy_molecules": ("Force field only", "legacy", False),
          "all_molecules": ("All", "all", False)}


def _hbar(ax, i, v, ck, hatched, k_lw, bar_w=0.56):
    P = S.PALETTE
    if hatched:
        ax.barh(i, v, height=bar_w, color=P[ck], alpha=0.30, hatch="////", edgecolor=P[ck], lw=0.35 * k_lw, zorder=2)
    else:
        ax.barh(i, v, height=bar_w, color=P[ck], zorder=2, lw=0)


def _data_block(fc, fig, ax0, W, T, D0, F, k_lw):
    import matplotlib.patches as mpatches
    P = S.PALETTE
    c1, c2, c3 = COLS
    TW = c2 - c1 - 1.5 - S.title_dx_mm()
    TW3 = W - c3 - 1.0 - S.title_dx_mm()
    EBH = dict(fmt="none", ecolor=P["ink"], elinewidth=0.5 * k_lw, capsize=1.2 * k_lw, capthick=0.5 * k_lw, zorder=3)
    MS = 2.5 * k_lw
    fs = S.TYPO.small
    grp = fc.table("fig3_frozen_groups.csv") or []
    ci = fc.table("fig3_frozen_classes.csv") or []
    U, U1 = fc.unit(), fc.unit(False)
    xh = (fc.num("curated.crystal_hard_pct") or {}).get("metal_crystals_pct")
    call = _row(ci, **{"class": "all"}) or {}

    def bars(letter, xl, key, order, ttl, xlab):
        ax = fig.add_axes(S.mm_rect(fig, xl + 26.5, D0 + R1_AX, 30.5, R1_H))
        S.panel_head(fig, letter, xl, D0, ttl, title_w_mm=TW)
        for i, g in enumerate(order):
            r = _row(grp, group=g)
            if not r:
                continue
            name, ck, hatched = GROUPS[g]
            v, lo, hi = r[key], r[key + "_lo"], r[key + "_hi"]
            _hbar(ax, i, v, ck, hatched, k_lw)
            ax.errorbar(v, i, xerr=[[v - lo], [hi - v]], **EBH)
            ax.annotate(f"{v:.1f}", (hi, i), xytext=(2.0, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=fs)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels([GROUPS[g][0] for g in order], fontsize=fs, linespacing=0.95)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 50, 100])
        ax.set_xlabel(xlab)
        return ax

    # ------------------------------------------------------------------ b: hard frames per molecule
    order_b = ("constructor_own", "constructor_appended", "legacy_molecules", "all_molecules")
    ax = bars("b", c1, "hard_mean_of_molecules", order_b, f"Hard frames, mean per {U1}", f"hard frames per {U1} (%)")
    ax.set_ylim(len(order_b) - 0.5, -1.15)                   # top band: crystal line label
    if xh is not None:
        ax.axvline(xh, color=P["crystal"], lw=0.5 * k_lw, ls=(0, (3, 1.5)), zorder=4)
        ax.text(xh, -0.95, f" crystals {xh:.1f}", ha="left", va="center", fontsize=fs, color=P["crystal"])
    # the two upper bars are the paired comparison (same molecules): a bracket at the right says so
    if call.get("n_paired"):
        xb = 0.80
        ax.plot([xb, xb + 0.025, xb + 0.025, xb], [0, 0, 1, 1], transform=ax.get_yaxis_transform(),
                color=P["ink2"], lw=0.5 * k_lw, clip_on=False, zorder=4)
        ax.text(xb + 0.05, 0.5, f"paired\nn={call['n_paired']}", transform=ax.get_yaxis_transform(), ha="left",
                va="center", fontsize=fs, color=P["ink2"], linespacing=1.0)

    # ------------------------------------------------------------------ c: clean molecules
    order_c = ("constructor_all", "legacy_molecules", "all_molecules")
    ax = bars("c", c2, "clean_built", order_c, f"{U.capitalize()} without a hard frame", f"{U} (%)")
    ax.set_ylim(len(order_c) - 0.5, -0.6)
    ax.set_xlim(0, 50)
    ax.set_xticks([0, 25, 50])

    # ------------------------------------------------------------------ d: per structural class (paired)
    classes = [c for c in (F.get("classes") or ["CN 4", "CN 5", "CN 6", "hapto (eta)", "multinuclear"])
               if (_row(ci, **{"class": c}) or {}).get("diff") is not None]
    ax = fig.add_axes(S.mm_rect(fig, c3 + 9.0, D0 + R1_AX, W - c3 - 10.5, R1_H))
    S.panel_head(fig, "d", c3, D0, "Same molecules, by class", title_w_mm=TW3)
    ax.axhline(0, color=P["rule"], lw=0.5 * k_lw, zorder=1)
    ns = []
    for i, c in enumerate(classes):
        r = _row(ci, **{"class": c})
        v, lo, hi = r["diff"], r["diff_lo"], r["diff_hi"]
        ck = "legacy" if lo > 0 else ("constructor" if hi < 0 else "all")
        ax.errorbar(i, v, yerr=[[v - lo], [hi - v]], fmt="o", ms=MS, color=P[ck], mec="none",
                    elinewidth=0.5 * k_lw, capsize=0, zorder=3)
        ns.append(r["n_paired"])
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels([c.replace(" (eta)", "").replace("multinuclear", "multi-\nnuclear") + f"\nn={n}"
                        for c, n in zip(classes, ns)], fontsize=fs, linespacing=1.0)
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(-40, 40)
    ax.set_yticks([-40, -20, 0, 20, 40])
    ax.set_xlim(-0.6, len(classes) - 0.4)
    ax.set_ylabel("difference (pts)")
    ax.text(0.02, 0.97, "constructor worse", transform=ax.transAxes, ha="left", va="top", fontsize=fs,
            color=P["legacy"])
    ax.text(0.02, 0.03, "constructor better", transform=ax.transAxes, ha="left", va="bottom", fontsize=fs,
            color=P["constructor"])

    # ------------------------------------------------------------------ e: finding classes, two columns wide
    D1 = D0 + R1
    top = (fc.table("fig3_frozen_findings.csv") or [])[: int(F.get("top_findings", 8))]
    ax = fig.add_axes(S.mm_rect(fig, c1 + 36.0, D1 + R2_AX - 1.0, c3 - c1 - 36.0 - 6.0, R2_H + 2.5))
    S.panel_head(fig, "e", c1, D1, "Largest hard-finding classes", title_w_mm=c3 - c1 - 2.0)
    y = np.arange(len(top))[::-1]
    for yy, r in zip(y, top):
        a, b, c_ = r["own_pct"], r["appended_pct"], r["legacy_mol_pct"]
        ax.plot([min(a, b, c_), max(a, b, c_)], [yy, yy], color=P["rule"], lw=0.5 * k_lw, zorder=1)
        ax.plot(a, yy, "o", ms=MS, color=P["constructor"], mec="none", zorder=3)
        ax.plot(b, yy, "o", ms=MS, color="white", mec=P["legacy"], mew=0.6 * k_lw, zorder=3)
        ax.plot(c_, yy, "o", ms=MS, color=P["legacy"], mec="none", zorder=3)
        if r.get("clean_crystal_pct") is not None:
            ax.plot(r["clean_crystal_pct"], yy, "|", ms=4.0 * k_lw, mew=0.75 * k_lw, color=P["crystal"], zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([finding_name(r["finding_class"]) for r in top], fontsize=fs)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"frames carrying it, mean per {U1} (%)")
    ax.set_xlim(0, max([max(r["own_pct"], r["appended_pct"], r["legacy_mol_pct"]) for r in top] + [10]) * 1.1)
    ax.set_ylim(-0.6, len(top) - 0.4)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=P["rule"], lw=0.3 * k_lw, alpha=0.6, zorder=0)

    # ------------------------------------------------------------------ key and the paired reading
    kx, ky = c3 + 1.0, D1 + 1.0
    label(ax0, kx, T(ky), "Key (b–e)", size=fs, weight="bold")
    lh = line_h(fs, 1.25)
    sw = 4.2
    entries = (("bar", "constructor", False, "constructor frames"),
               ("bar_open", "legacy", True, "force-field frames, same molecules"),
               ("bar", "legacy", False, "force-field-only molecules"),
               ("tick", "crystal", None, "the molecules' own crystals"))
    yk = ky + lh + 0.6
    tw_key = W - kx - sw - 2.5
    for kind, ck, hatched, txt in entries:
        lines = wrap_mm(txt, tw_key, fs)
        yc = T(yk + 0.5 * lh)
        if kind in ("bar", "bar_open"):
            ax0.add_patch(mpatches.Rectangle((kx, yc - 0.9), sw, 1.8, facecolor=P[ck], alpha=0.30 if hatched else 1.0,
                                             hatch="////" if hatched else None, edgecolor=P[ck] if hatched else "none",
                                             lw=0.35 * k_lw, zorder=5))
            if kind == "bar_open":               # the open circle of e stands for the same frames
                ax0.plot(kx + sw / 2, yc, "o", ms=MS, color="white", mec=P[ck], mew=0.6 * k_lw, zorder=6)
        else:
            ax0.plot([kx + sw / 2] * 2, [yc - 1.0, yc + 1.0], color=P[ck], lw=0.75 * k_lw, zorder=6)
        ax0.text(kx + sw + 1.5, T(yk), lines, fontsize=fs, color=P["ink2"], ha="left", va="top", linespacing=1.05,
                 zorder=6)
        yk += (lines.count("\n") + 1) * line_h(fs, 1.05) + 0.9
    pooled = {g: (_row(grp, group=g) or {}).get("hard_pooled") for g in ("constructor_own", "constructor_appended")}
    if call.get("n_paired") and all(v is not None for v in pooled.values()):
        note = (f"Same {call['n_paired']} molecules: {call['own']:.1f} vs {call['appended']:.1f} % per molecule, "
                f"{pooled['constructor_own']:.1f} vs {pooled['constructor_appended']:.1f} % pooled over frames.")
        ax0.text(kx, T(yk + 1.2), wrap_mm(note, W - kx - 1.0, fs), fontsize=fs, color=P["ink"], style="italic",
                 ha="left", va="top", linespacing=1.08, zorder=6)
