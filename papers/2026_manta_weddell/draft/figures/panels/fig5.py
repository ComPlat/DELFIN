"""Figure 5 (printed as Fig. 3) -- the seven tools under one judge (held-out comparison, level B).

a  one system as built by the four construction tools of the abstract (MANTA, rxembed, Molassembler, MeCoBi without
   relaxation; local frames figures/assets/fig5_RuCl3, no private file), first emitted frame; vector ball-and-stick
   as in the other main figures, all H, metal bonds from the SMILES graph, one orientation (MANTA's polyhedron), one scale
b  axis map of the fair held-out comparison: one small multiple per endpoint, one row per tool (data/tables/si_fair_endpoints.csv, subset common)
c  failure profile: one row per tool as in b, one column per hard judge type, cell = % of the common molecules
   with the type in >= 1 frame (data/tables/si_fair_types.csv; descriptive, not registered)
"""
from __future__ import annotations

import re

import numpy as np
from matplotlib.colors import to_rgb

import style as S
from lib.chem import formula_mathtext
from lib.intervals import wilson
from lib.molecules import place_scenes_common_scale
from lib.schematic import canvas, label, line_h, lw_scale, rbox, tag, text_w, tint, wrap_mm

TOOLS3 = (("manta", "MANTA"), ("architector", "Architector"), ("molsimplify", "molSimplify"))
TOOLS = TOOLS3 + (("mace", "epic-MACE"),)
# panel a (30.11.2026): the four tools of the abstract, construction only, in this order
TOOLS_A = (("manta", "MANTA"), ("rxembed", "rxembed"), ("molassembler", "Molassembler"),
           ("mecobi_norelax", "MeCoBi, no relaxation")) + TOOLS[1:]
# shares of molecules with a 95 % Wilson interval: metric key -> key of its denominator (molecules)
WILSON_N = {"success_pct": "n_set", "clean_system_pct_read": "n_read",
            "crystal_isomer_pct_determinable": "n_crystal_isomer_determinable"}

# ---------------------------------------------------------------- layout constants (mm from the top-left)
MARGIN = 2.0      # outer margin left/right
TOP = 6.5         # top edge of the tool boxes (below the panel title)
GUTTER = 2.0      # gap between the tool boxes
PAD = 1.4         # inner padding
MOL_H = 34.5      # molecule cell height (24.5 with the level-A rows in b, 30.11.2026; 27 before; 35 before panel c)
LS = 1.12         # line spacing of wrapped text
BF_AX_H = 20.0    # axes height of the metric small multiples b-f
GI_AX_H = 33.0    # axes height of g-i
ROW_PITCH = 2.7   # mm per tool row in b and c (3.0 before panel c, 23.11.2026)

def tool_colour(t):
    return S.tool_colour(t)         # the one tool colour of every figure (style.TOOL_KEYS)


_FIG5_COVR = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "Cl": 1.02, "Br": 1.20, "I": 1.39}
_FIG5_METAL = {"Ru", "Rh", "Ir", "Os", "Pt", "Pd", "Fe", "Co", "Ni", "Cu", "Zn", "Re", "Mn", "Cr", "Mo", "W", "Ti", "V"}


def _fig5_nbrs(sym, X, i):
    r = lambda s: 1.40 if s in _FIG5_METAL else _FIG5_COVR.get(s, 0.8)     # noqa: E731
    return [j for j in range(len(sym)) if j != i and np.linalg.norm(X[j] - X[i]) < 1.25 * (r(sym[i]) + r(sym[j]))]


def _fig5_best_turn(cand, which, k, cfg, view):
    """Screen rotation (x, y, 0 deg, 15-deg grid) under which a finding is seen best (author 30.11.2026).
    view = {mode, atoms, also}: 'pair' -- the two atoms at full projected length; 'angle' [a, b, c] -- the eye
    perpendicular to the angle's plane; 'pyramid' [centres] -- each centre seen edge-on to the plane of its three
    neighbours, so its pyramid shows; 'spread' -- the atoms spread out.  'also': further pyramid centres (weight
    1/2).  Always: as few atoms as possible in front of the finding's atoms.  Deterministic; ties -> smaller turn."""
    from lib.molecules import prepare_molecule
    mode, atoms, also = view.get("mode", "spread"), list(view["atoms"]), list(view.get("also") or [])
    best = None
    for rx in range(0, 360, 15):
        for ry in range(0, 360, 15):
            sym, X, _b, _st, _ha, _hb, _r, _l = prepare_molecule(cand, which, k, cfg, highlight="none",
                                                                 extra_rotate=(rx, ry, 0))
            rad = np.array([0.30 if s == "H" else 0.55 for s in sym])
            group = set(atoms)
            for c in atoms + also if mode in ("pyramid", "angle") or also else []:
                group |= set(_fig5_nbrs(sym, X, c))
            occ = 0.0
            for i in group:
                d = np.linalg.norm(X[:, :2] - X[i, :2], axis=1)
                front = (X[:, 2] > X[i, 2] + 0.3) & (d < 0.85 * (rad + rad[i]))
                front[list(group)] = False
                occ += (1.0 if i in atoms else 0.5) * float(front.sum())
            good = 0.0
            if mode == "pair" and len(atoms) == 2:
                a, b = atoms
                good = np.linalg.norm(X[a, :2] - X[b, :2]) / max(np.linalg.norm(X[a] - X[b]), 1e-6)
            elif mode == "angle" and len(atoms) == 3:
                n = np.cross(X[atoms[0]] - X[atoms[1]], X[atoms[2]] - X[atoms[1]])
                good = abs(n[2]) / max(np.linalg.norm(n), 1e-9)
            elif mode == "spread" and len(atoms) > 1:
                P = X[atoms]
                good = float(np.ptp(P[:, :2], axis=0).sum() / max(np.ptp(P, axis=0).sum(), 1e-6))
            for w, cs in ((1.0, atoms if mode == "pyramid" else []), (0.5, also)):
                for c in cs:
                    nb = _fig5_nbrs(sym, X, c)
                    if len(nb) != 3:
                        continue
                    n = np.cross(X[nb[1]] - X[nb[0]], X[nb[2]] - X[nb[0]])
                    good += w * (1.0 - abs(n[2]) / max(np.linalg.norm(n), 1e-9)) / max(len(cs), 1)
            zc = X[:, 2]
            front_ = float(np.mean([(X[i, 2] - zc.mean()) / max(np.ptp(zc), 1e-6) for i in atoms]))
            score = -3.0 * occ + 4.0 * good + 1.0 * front_     # the finding towards the viewer, not behind
            if view.get("readable"):
                # 30.11.2026 (rxembed, author: "I see nothing"): also as little self-overlap of the whole molecule
                # on the page as possible, so the crowded metal surroundings open up
                D = np.linalg.norm(X[:, None, :2] - X[None, :, :2], axis=2)
                R3 = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
                ov = (D < 0.6 * (rad[:, None] + rad[None, :])) & (R3 > 1.9)
                score -= 0.15 * float(np.triu(ov, 1).sum())
            if best is None or score > best[0] + 1e-9:
                best = (score, (rx, ry, 0))
    return best[1]


def _rel_lum_fig5(rgb):
    """WCAG relative luminance of an sRGB colour given as floats in [0, 1]."""
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb[:3]]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def _contrast(a, b):
    la, lb = sorted((_rel_lum_fig5(a), _rel_lum_fig5(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


_ROWS = {}


def _tool_reading(fc, tool, rc):
    """Weddell reading of one system for a tool that was not in the candidate draw (MACE):
    dict(n_frames, n_hard_frames, hard0) or None."""
    import json
    import os
    if not rc:
        return None
    P = fc.cfg["paths"]
    if tool not in _ROWS:
        f = P.get(f"{tool}_rows")
        path = os.path.join(P["results"], f) if f else None
        rows = json.load(open(path)) if path and os.path.exists(path) else []
        rows = list(rows.values()) if isinstance(rows, dict) else rows
        _ROWS[tool] = {r.get("refcode"): r for r in rows}
    r = _ROWS[tool].get(rc)
    if not r or not r.get("n_frames"):
        return None
    ft = r.get("fv_frame_types")
    h0 = list(ft[0] or []) if ft and len(ft) == r["n_frames"] else ([] if r.get("n_hard_frames") == 0 else None)
    from lib.labels import finding_name
    return dict(n_frames=r["n_frames"], n_hard_frames=r.get("n_hard_frames"),
                hard0=None if h0 is None else [finding_name(h) for h in h0])


def make_figure(fc):
    F = fc.fig_cfg("fig5")
    P, L = S.PALETTE, S.LABELS
    fig = S.house_figure(F.get("width", "double"), F.get("height_mm", 165))
    ax0, W, H = canvas(fig)
    k_lw = lw_scale()
    fs = S.TYPO.small
    lh = line_h(fs, LS)

    def T(y):
        return H - y

    cmp_ = fc.num("comparison") or {}
    bench, inter = cmp_.get("bench", {}), cmp_.get("intersection", {})
    inter4 = cmp_.get("intersection4") or {}
    split = cmp_.get("bench_manta_by_path", {})
    n_int = (cmp_.get("checks") or {}).get("n_read_by_all_three")
    n_int4 = (cmp_.get("checks") or {}).get("n_read_by_all_four")
    tools_bf = [(t, nm) for t, nm in TOOLS if t in bench]

    # ------------------------------------------------------------------ a: one system, every tool
    import os
    cand = fc.pick("fig5_system", "F5")
    tools_a = []
    if cand:
        fr_ = dict(cand["frames"])
        if "mace" not in fr_ and cand.get("refcode"):
            from lib.molecules import archive_for
            if os.path.exists(archive_for(cand, "mace", fc.cfg)):
                fr_["mace"] = 0
        cand = dict(cand, frames=fr_)
        tools_a = [(t, nm) for t, nm in TOOLS_A if t in fr_]
    nw = {2: "two", 3: "three", 4: "four", 5: "five"}.get(len(tools_a), str(len(tools_a)))
    ttl_a = (f"Each tool fails in its own way: one held-out molecule, {nw} tools (one frame each, showing one hard finding)"
             if cand and cand.get("local") else f"One system, {nw} generators (first emitted frame)")
    S.panel_head(fig, "a", 1.0, 1.0, ttl_a)
    y_a = TOP + 10.0
    if cand and tools_a:
        m = cand["meta"]
        n = len(tools_a)
        WB = (W - 2 * MARGIN - (n - 1) * GUTTER) / n
        items = [(cand, "main" if t == "manta" else t, cand["frames"][t], t) for t, _ in tools_a]
        pt_ = m.get("per_tool") or {}
        # red: every atom of the tool's hard finding (an angle's three atoms, a contact's pair); amber: further
        # deviations of the same frame that the judge reads as soft or does not flag (per_tool extra)
        hl_ = {t: {"hard": pt_[t]["atoms"], "extra": pt_[t].get("extra") or []}
               for t, _ in tools_a if (pt_.get(t) or {}).get("atoms") is not None}
        if hl_:
            # each frame turned so that its finding is seen best (author 30.11.2026), not one common orientation
            items = [it + (tuple(pt_[it[3]]["turn"]) if pt_[it[3]].get("turn") else   # a turn chosen by eye wins
                           _fig5_best_turn(it[0], it[1], it[2], fc.cfg, pt_[it[3]].get("view") or
                                           {"mode": "spread", "atoms": hl_[it[3]]["hard"]}),) if it[3] in hl_ else it
                     for it in items]
        scenes = fc.scene_set("fig5", items, highlight=hl_ or "none", align=not hl_)   # else one orientation (MANTA's polyhedron)
        if hl_:
            from lib.molecules import prepare_molecule
            for it, (t, _nm), sc_ in zip(items, tools_a, scenes):
                # the pale cloud of the other figures (Fig. 7), no rim; the dashed red pair line as in Fig. 7
                kinds = (pt_.get(t) or {}).get("kinds") or []
                if set(kinds) & {"intclash_pair", "core_torn", "core_hhclash"} and len(sc_.get("halo") or []) == 2:
                    sc_["pair_dash"] = [(sc_["halo"][0][0], sc_["halo"][1][0])]   # the two atoms of the pair
                elif "smiles_topology" in kinds and t in hl_:
                    # wrong connectivity: a dashed red line for every bond among the finding's atoms that the SMILES
                    # does not have (here Cl-Cl), at the same turn as the scene
                    sym, X, *_r = prepare_molecule(it[0], it[1], it[2], fc.cfg, highlight="none",
                                                   extra_rotate=it[4] if len(it) > 4 else None)
                    at = hl_[t]["hard"]
                    sc_["pair_dash"] = [(X[a, :2].copy(), X[b, :2].copy()) for ia, a in enumerate(at) for b in at[ia + 1:]
                                        if np.linalg.norm(X[a] - X[b]) < 1.40 * 2 * _FIG5_COVR.get(sym[a], 0.8)]   # Cl-Cl 2.6 A here
        notes, reads = [], []
        for t, nm in tools_a:
            d = (m.get("per_tool") or {}).get(t) or _tool_reading(fc, t, cand.get("refcode")) or {}
            reads.append(d)
            h0 = d.get("hard0")
            txt = d.get("note") or ("shown frame: " + ", ".join(sorted(set(h0)))) if h0 else (   # note: as Fig. 7
                "shown frame: no hard finding" if h0 == [] else "WEDDELL reading pending")
            notes.append(wrap_mm(txt, WB - 2 * PAD, fs, balanced=True))
        HEAD = line_h(S.TYPO.base, LS) + lh + 0.6          # tool name, then its reading
        NOTE = max(t_.count("\n") + 1 for t_ in notes) * lh + 0.4
        HA = PAD + HEAD + MOL_H + NOTE + PAD
        cells = []
        for i, ((t, nm), d, note) in enumerate(zip(tools_a, reads, notes)):
            x = MARGIN + i * (WB + GUTTER)
            rbox(ax0, x, T(TOP + HA), WB, HA, colour=tool_colour(t), fill=0.04, lw=0.5)
            label(ax0, x + PAD, T(TOP + PAD), nm, size=S.TYPO.base, weight="bold", colour=tool_colour(t))
            if d.get("n_frames"):
                label(ax0, x + PAD, T(TOP + PAD + line_h(S.TYPO.base, LS)),
                      f"{d.get('n_hard_frames')} of {d.get('n_frames')} frames hard", size=fs, colour=P["ink2"])
            cells.append((x + PAD, T(TOP + PAD + HEAD + MOL_H), WB - 2 * PAD, MOL_H))
            h0 = d.get("hard0")
            ax0.text(x + WB / 2, T(TOP + HA - PAD - NOTE + 0.4), note, fontsize=fs, ha="center", va="top",
                     linespacing=LS, color=P["defect"] if h0 else P["ink3"], zorder=6)
        place_scenes_common_scale(ax0, scenes, cells, pad=0.2)
        # how the four frames are drawn: on the free right end of the panel title line when it fits
        # there (one line less under the boxes), else after the system description
        how = ("one scale; each frame turned to show its finding" if hl_ else
               "metal bonds from the SMILES graph; one orientation and scale")
        ttl_end = 1.0 + S.title_dx_mm() + text_w(ttl_a, S.TYPO.title)
        if ttl_end + 6.0 + text_w(how, fs) <= W - MARGIN:
            label(ax0, W - MARGIN, T(1.0 + S.title_dy_mm() + (S.TYPO.title - fs) * S.PT_MM * 0.75), how,
                  size=fs, colour=P["ink2"], ha="right")
            how = ""
        cap = wrap_mm(formula_mathtext(m["formula"], m.get("charge") or 0) + "   " + m.get("description", "") +
                      (";  " + how if how else ""), W - 2 * MARGIN - 1.0, fs)
        label(ax0, MARGIN + 1.0, T(TOP + HA + 0.8), cap, size=fs, colour=P["ink2"], linespacing=LS)
        y_a = TOP + HA + 0.8 + (cap.count("\n") + 1) * lh

    # ------------------------------------------------------------------ b: axis map of the fair held-out comparison
    # one small multiple per endpoint, one row per tool, dot = share of molecules, whisker = 95 % interval
    # (family bootstrap, data/fair_heldout.py); identity by the row label, every tool in its house colour
    # (MANTA constructor blue, the competitors as in panel a, tools without a house hue neutral grey),
    # readings without relaxation as open dots.  Data: data/tables/si_fair_endpoints.csv, subset 'common'.
    rows_ = fc.table("si_fair_endpoints.csv") or []
    E = {(r["tool"], r["metric"]): r for r in rows_ if r.get("subset") == "common"}
    n_common = (E.get(("manta", "clean")) or {}).get("n_determinable")
    AXES = (("clean", "Clean frame", "%"), ("k2_005", "Within 0.05 Å of the crystal", "%"),
            ("iso", "Crystal isomer", "%"), ("isocov", "Isomer coverage", "%"),
            ("clean_k1", "First frame clean", "%"), ("k2_005_k1", "First frame within 0.05 Å", "%"),
            ("f0_df", "First frame defect-free", "%"), ("distinct", "Distinct clean frames", "mean"))
    # level B of the registration (construction only): MeCoBi and Architector without their shipped xTB
    # relaxation, labelled as such; below them (referee M1, 24.11.2026) the same two tools as shipped (level A,
    # the registered primary level) as diamonds -- every other tool is the same at both levels.  Third field:
    # True = level-A row.  Panel c keeps the level-B rows only.  In the closeness panel an open square marks the
    # registered endpoint (same frame also within 5 degrees of every crystal donor angle, k2_005_reg).
    TOOLS_B = (("manta", "MANTA", False), ("mace_ext", "epic-MACE, ext.", False), ("mace", "epic-MACE", False),
               ("molsimplify", "molSimplify", False), ("mecobi_norelax", "MeCoBi (no relaxation)", False),
               ("architector_norelax", "Architector (no relaxation)", False), ("molassembler", "Molassembler", False),
               ("rxembed", "rxembed", False))   # level-A rows (MeCoBi, Architector with xTB) removed 30.11.2026 (author: one level only)
    ROW_PITCH_B = 2.5                         # 2.3 until 30.11.2026: the row labels touched each other
    ready = {t for (t, _m) in E}
    prov_b = {t for (t, _m), r in E.items() if r.get("status") == "provisional"}   # reading not final yet
    labels_b = [(nm + "†" if t in prov_b else nm) if t in ready else nm + " (reading)" for t, nm, _ in TOOLS_B]
    ROW_B = y_a + 2.5
    S.panel_head(fig, "b", 1.0, ROW_B,
                 "Held-out set, construction only (level B): best frame (top), first frame (bottom)" +
                 (f" ({n_common:,.0f} molecules)".replace(",", "\u2009") if n_common else ""))
    if any(r.get("status") == "provisional" for r in rows_ if r.get("subset") == "common" and r.get("tool") == "manta"):
        S.prelim_tag(fig, (W - MARGIN) / W, 1 - (ROW_B + 0.5) / H, "MANTA provisional", ha="right", va="top")
    NCOL, x0b, gapb = 4, 39.0, 6.0
    x1b = W - MARGIN - 2.0                     # room for the last tick label ("100") inside the page
    wb = (x1b - x0b - (NCOL - 1) * gapb) / NCOL
    hb = len(TOOLS_B) * ROW_PITCH_B
    ttls = [wrap_mm(ttl, wb + gapb - 2.5, fs, "bold", balanced=True) for _k, ttl, _u in AXES]   # >= 2.5 mm
    # of white before the next column's title (24.11.2026: 'Within 0.05 A of the crystal' ran into 'Crystal isomer')
    ttl_hs = [max(t_.count("\n") + 1 for t_ in ttls[r0 * NCOL:(r0 + 1) * NCOL]) * line_h(fs, 1.1) + 1.6
              for r0 in range(2)]
    top1 = ROW_B + line_h(S.TYPO.title, 1.1) + 2.2
    ROWGAP_B = 5.0                             # x tick labels and axis label under each row of small multiples
    for j, (key, ttl, unit) in enumerate(AXES):
        r_, c_ = divmod(j, NCOL)
        xa = x0b + c_ * (wb + gapb)
        ya = top1 + sum(ttl_hs[:r_]) + r_ * (hb + ROWGAP_B) + ttl_hs[r_]
        ax = fig.add_axes(S.mm_rect(fig, xa, ya, wb, hb))
        label(ax0, xa, T(ya - 0.8), ttls[j], size=fs, colour=P["ink"], weight="bold", va="bottom",
              linespacing=1.1)
        vals = []
        for i, (t, nm, open_) in enumerate(TOOLS_B):
            e = E.get((t, key))
            if not e or e.get("value") in (None, ""):
                continue
            v, lo, hi = e["value"], e.get("ci_lo"), e.get("ci_hi")
            vals.append(hi if isinstance(hi, (int, float)) else v)
            col = S.tool_colour(t)               # one colour per tool in every figure (style.TOOL_KEYS)
            if isinstance(lo, (int, float)) and isinstance(hi, (int, float)):
                ax.plot([lo, hi], [i, i], "-", color=col, lw=0.8 * k_lw, solid_capstyle="butt", zorder=3,
                        clip_on=False)
            ax.plot(v, i, "D" if open_ else "o", ms=(2.2 if open_ else 2.6) * k_lw, mfc=col, mec=col,
                    mew=0.6 * k_lw, zorder=4, clip_on=False)     # a value at 0 is drawn whole, not cut by the axis
            er = E.get((t, "k2_005_reg")) if key == "k2_005" else None
            if er and isinstance(er.get("value"), (int, float)):
                vals.append(er["value"])
                # the open square sits a third of a row below the dot, so the two never cover each other
                ax.plot(er["value"], i + 0.34, "s", ms=1.9 * k_lw, mfc="white", mec=col, mew=0.5 * k_lw, zorder=5,
                        clip_on=False)
        # (no level-A rows since 30.11.2026, so no dividing line)
        ax.set_ylim(len(TOOLS_B) - 0.5, -0.5)
        ax.set_yticks(range(len(TOOLS_B)))
        ax.set_yticklabels(labels_b if c_ == 0 else [], fontsize=fs)
        for lab, (t, _nm, _o) in zip(ax.get_yticklabels(), TOOLS_B):
            lab.set_color(P["manta"] if t == "manta" else (P["ink"] if t in ready else P["ink3"]))
        # 30.11.2026: the two 0.05-A panels span 0-25 %, so on a 0-100 axis their dots crowded at the left edge;
        # they get an axis to the next ten above their largest value (the tick labels say so).  The distinct
        # frames run from about 1 to a few hundred per molecule and get a log axis.  Every axis starts a little
        # below its first tick so that a dot at the lower end is not cut.
        if unit == "%" and key in ("k2_005", "k2_005_k1"):
            top_ = 10.0 * np.ceil(max(vals + [10.0]) * 1.05 / 10.0)
            ax.set_xlim(-0.025 * top_, top_ * 1.025)
            ax.set_xticks(np.arange(0, top_ + 0.1, 10.0))
        elif unit == "%":
            ax.set_xlim(-2.5, 102.5)
            ax.set_xticks([0, 50, 100])
        else:
            ax.set_xscale("log")
            ax.set_xlim(0.5, max(vals + [10.0]) * 1.6)
            ax.set_xticks([1, 10, 100])
            ax.set_xticklabels(["1", "10", "100"])
            ax.minorticks_off()
        ax.tick_params(axis="both", labelsize=fs, length=1.5, pad=1.2)
        ax.tick_params(axis="y", length=0)
        S.xgrid(ax)
        S.despine_axes(ax, left=True)
        ax.set_xlabel("molecules (%)" if unit == "%" else "per molecule (log)", fontsize=fs, labelpad=1.0)
    y_end = top1 + sum(ttl_hs) + 2 * (hb + ROWGAP_B)

    # ------------------------------------------------------------------ c: failure profile (heatmap)
    # rows = the tools of b (same order, labels, dagger), columns = hard judge types, cell = % of the common
    # molecules the tool built and the judge read with the type in >= 1 frame (data/tables/si_fair_types.csv,
    # written by data/fair_heldout.py; descriptive, not registered).  One sequential single-hue scale (light =
    # rare), the value printed in every cell; types grouped by what they say about the construction.  Column
    # labels are the shared finding names (lib/labels.py, as in Fig. 3f); each column is as wide as its longest
    # word needs and the remaining width is shared out evenly.
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle
    from lib.labels import finding_name
    trows = fc.table("si_fair_types.csv") or []
    TY = {(r["tool"], r["type"]): r["pct_molecules_with_type"] for r in trows}
    prov_c = {r["tool"] for r in trows if r.get("status") == "provisional"}
    TYPES = (   # (judge type, group): elementary contacts and bonds | local shape | hydrogen positions
        ("intclash_pair", 0), ("core_torn", 0), ("core_bond", 0), ("bond_too_short", 0),
        ("smiles_topology", 1), ("smiles_hyb-angle", 1), ("pyramidal_sp2", 1), ("smiles_aromatic-nonplanar", 1),
        ("core_planar", 1), ("core_coord", 1),
        ("core_hhclash", 2), ("methyl_broken", 2))
    types_c = [(ty, finding_name(ty), g) for ty, g in TYPES if any((t, ty) in TY for t, _n, _o in TOOLS_B)]
    tools_c = [(t, nm) for t, nm, _o in TOOLS_B if not _o and any((t, ty) in TY for ty, _l, _g in types_c)]
    ROW_C = y_end + 2.0
    S.panel_head(fig, "c", 1.0, ROW_C, "Failure profile, construction only: molecules with the hard finding in at least one frame (%)")
    if types_c and tools_c:
        GGAP = 0.9                                       # extra white between the three groups of types
        x0c = 29.0                                       # the heatmap starts left of b: wider columns for the labels
        ng = len({g for _t, _l, g in types_c}) - 1
        avail = x1b - x0c - ng * GGAP
        need = [max(text_w(p_, fs) for w_ in lb.split() for p_ in re.split(r"(?<=-)", w_) if p_) + 1.2
                for _t, lb, _g in types_c]          # a hyphenated word may break after its hyphen (wrap_mm)
        if sum(need) <= avail:
            wcs = [n_ + (avail - sum(need)) / len(need) for n_ in need]
        else:                                            # labels too long for the row: equal columns, hyphen breaks
            wcs = [avail / len(need)] * len(need)
        hc = ROW_PITCH
        lab_c = [wrap_mm(lb, wc_ - 0.6, fs) for (_t, lb, _g), wc_ in zip(types_c, wcs)]
        nl = max(s.count("\n") + 1 for s in lab_c)
        yc_lab = ROW_C + line_h(S.TYPO.title, 1.1) + 0.8   # top of the column labels
        yc0 = yc_lab + nl * lh + 0.8                     # top of the first row of cells
        vals_c = [TY.get((t, ty)) for t, _n in tools_c for ty, _l, _g in types_c]
        vmax = max(50.0, 10.0 * np.ceil(max(v for v in vals_c if v is not None) / 10.0))
        cmap = LinearSegmentedColormap.from_list("fail", ["#FDF3EF", "#FCD5C8", "#F08A6E", "#C42B1F", "#6B0A0A"])
        xs, gi, prev, xc = [], 0, types_c[0][2], x0c
        for (ty, _lb, g), wc_ in zip(types_c, wcs):
            if g != prev:
                gi, prev, xc = gi + 1, g, xc + GGAP
            xs.append(xc)
            xc += wc_
        for x, wc_, s in zip(xs, wcs, lab_c):
            label(ax0, x + wc_ / 2, T(yc0 - 0.8), s, size=fs, colour=P["ink"], ha="center", va="bottom",
                  linespacing=1.05)
        for i, (t, nm) in enumerate(tools_c):
            y = yc0 + i * hc
            nm_c = nm.replace(" (no relaxation)", ", no relax.")    # shorter row label: the heatmap needs the width
            lab = nm_c + "†" if (t in prov_c or t in prov_b) else nm_c
            label(ax0, x0c - 1.2, T(y + hc / 2), lab, size=fs, ha="right", va="center",
                  colour=P["manta"] if t == "manta" else P["ink"])
            for (ty, _lb, _g), x, wc in zip(types_c, xs, wcs):
                v = TY.get((t, ty))
                if v is None:
                    rbox(ax0, x + 0.15, T(y + hc - 0.15), wc - 0.3, hc - 0.3, fc=P["fill"], colour=P["fill"],
                         lw=0.0, radius=0.0)
                    continue
                c = cmap(min(v, vmax) / vmax)
                ax0.add_patch(Rectangle(
                    (x + 0.15, T(y + hc - 0.15)), wc - 0.3, hc - 0.3, facecolor=c, edgecolor="none", zorder=2))
                # 30.11.2026: text colour by the higher WCAG contrast ratio against the cell (relative luminance
                # of linear sRGB), not by a fixed brightness cut: mid-red cells had white text at about 3:1
                txt = "white" if _contrast(c, (1.0, 1.0, 1.0)) > _contrast(c, to_rgb(P["ink"])) else P["ink"]
                ax0.text(x + wc / 2, T(y + hc / 2), f"{v:.0f}" if v >= 9.95 else f"{v:.1f}",
                         fontsize=fs, ha="center", va="center", zorder=3,
                         color=txt, fontweight="bold" if t == "manta" else "normal")
        y_end = yc0 + len(tools_c) * hc
    else:
        S.placeholder_panel(fig.add_axes(S.mm_rect(fig, x0b, ROW_C + 6.0, x1b - x0b, 20.0)),
                            "failure profile pending", sub="data/tables/si_fair_types.csv")
        y_end = ROW_C + 26.0
    print(f"fig5: content ends at {y_end:.1f} mm of {H:.0f} mm")

    return fc.save(fig, "fig5_comparison")
