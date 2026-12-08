"""Figure 7 -- what the judge sees: one tool frame per hard finding class, and what it does not see.

a  contacts and bonds        (inter-ligand contact, torn core bond, distorted core bond, bond too short)
b  local shape               (wrong connectivity, hybridisation angle, pyramidalised sp2 centre, aromatic ring not
                              planar, puckered sp2 ring, distorted metal geometry)
c  hydrogen positions        (core H...H clash, broken methyl group)
d  not seen                  a frame without any hard finding that is wrong for a reason WEDDELL does not test
                             (d8 centre built tetrahedral), next to the list of WEDDELL's blind spots

The groups and class names are those of the failure profile (Fig. comparison c; lib/labels.py).  Every molecule is
a frame emitted by a tool on the held-out set (figures/assets/fig7_judge/<class>/frame.xyz, written by
tools/judge_examples_materialise.py; never a crystal structure), drawn like Figs. 1-3 (vector ball-and-stick, all
hydrogens, metal bonds from the SMILES graph).  Red: the atoms of WEDDELL's finding, from a re-run of its battery on
that frame that reproduces the frame's reading (finding.json); dashed red: the atom pair of a two-atom finding.
"""
from __future__ import annotations

import json
import os
import re

import numpy as np

import style as S
from lib.labels import finding_name
from lib.molecules import prepare_molecule
from lib.schematic import canvas, label, line_h, lw_scale, rbox, wrap_mm
from render.molrender import draw_vector_scene, vector_scene

# ---------------------------------------------------------------- layout constants (mm from the top-left)
MARGIN = 1.0      # outer margin left/right
GUTTER = 2.0      # gap between the cells
PAD = 1.2         # inner padding of a cell
MOL_H = 18.0      # molecule height in a cell (figure must print at full width under its legend; 21 before the
                  # design pass of 23.11.2026, when the figure printed at 0.686 instead of 0.714)
MAX_SCALE = 5.2   # mm per angstrom at most (small molecules are not blown up)
LS = 1.10         # line spacing
NCOL = 4
GROUP_GAP = 6.5   # space above a row that starts with panel titles (5.0 left no white between a title and the
                  # boxes above it)
SPLIT = 2.5       # extra gap (with a divider) between the local-shape block (3 columns) and the hydrogen column
ZOOM_R = 3.4      # ring cells: atoms within this distance (A) of the ring centre are drawn, enlarged
ZOOM_SCALE = 9.0  # mm per angstrom at most in an enlarged ring cell

TOOL_NAME = {"manta": "MANTA", "architector_norelax": "Architector", "molsimplify": "molSimplify",
             "mace": "epic-MACE", "mace_ext": "epic-MACE, ext.", "mecobi_norelax": "MeCoBi",
             "molassembler": "Molassembler", "rxembed": "rxembed"}

# (directory, class shown in the title, panel); arom_ring carries two findings on one ring (SMILES-aromatic ring
# not planar + puckered ring of the core scan), its title is the SMILES-aromatic class
CELLS = (("intclash_pair", "intclash_pair", "b"), ("core_torn", "core_torn", "b"), ("core_bond", "core_bond", "b"),
         ("bond_too_short", "bond_too_short", "b"),
         ("smiles_topology", "smiles_topology", "c"), ("smiles_hyb-angle", "smiles_hyb-angle", "c"),
         ("pyramidal_sp2", "pyramidal_sp2", "c"), ("arom_ring", "smiles_aromatic-nonplanar", "c"),
         ("core_planar", "core_planar", "c"), ("core_coord", "core_coord", "c"),
         ("core_hhclash", "core_hhclash", "d"), ("methyl_broken", "methyl_broken", "d"))
PANELS = {"b": "Contacts and bonds", "c": "Local shape", "d": "Hydrogen positions"}
# grid (row, column): a fills the first row; b is a 3 x 2 block below it, c the column right of b (two rows), so
# every panel title stands above its own cells only
GRID = {"intclash_pair": (0, 0), "core_torn": (0, 1), "core_bond": (0, 2), "bond_too_short": (0, 3),
        "smiles_topology": (1, 0), "smiles_hyb-angle": (1, 1), "pyramidal_sp2": (1, 2),
        "arom_ring": (2, 0), "core_planar": (2, 1), "core_coord": (2, 2),
        "core_hhclash": (1, 3), "methyl_broken": (2, 3)}
# cells drawn edge-on: the plane of the defect is turned so that the reader looks along it (the out-of-plane
# displacement becomes vertical); pyramidal centre: only the centre atom is marked
EDGE_ON = {"pyramidal_sp2": "centre", "arom_ring": "ring", "core_planar": "ring"}
PAIR_DASH = {"intclash_pair", "core_torn", "core_hhclash"}      # a dashed line between the two atoms
# per-cell extra screen rotation (deg about x, y, z after the principal-axis view) so the defect faces the viewer;
# figures_config.yaml figures.fig7.rotate overrides
ROTATE = {}
DOT3 = "···"
DASH = "–"
ANG = "Å"


def _pair_len(X, i, j):
    return float(np.linalg.norm(X[i] - X[j]))


def _bend_deg(X, i, j, k):
    u, v = X[i] - X[j], X[k] - X[j]
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def _detail_num(s, rx):
    m = re.search(rx, s or "")
    return float(m.group(1)) if m else None


def measure_line(key, sym, X, f):
    """one line with the measured quantity of the finding (computed on the drawn frame)"""
    a = f.get("atoms") or []
    det = " ".join(str(x) for x in (f.get("detail") or []))
    if key in ("intclash_pair", "core_hhclash") and len(a) == 2:
        i, j = a
        return f"{sym[i]}{DOT3}{sym[j]} {_pair_len(X, i, j):.2f} {ANG} between two ligands"
    if key == "core_torn" and len(a) == 2:
        i, j = a
        ref = _detail_num(det, r"bonded ~([\d.]+)")
        return f"{sym[i]}{DASH}{sym[j]} {_pair_len(X, i, j):.2f} {ANG}, a bond of the SMILES" + (
            f" (~{ref:.2f} {ANG})" if ref else "")
    if key == "core_bond" and len(a) == 2:
        i, j = a
        ref = _detail_num(det, r"ideal ([\d.]+)")
        return f"{sym[i]}{DASH}{sym[j]} bond {_pair_len(X, i, j):.2f} {ANG}" + (
            f" (ideal {ref:.2f} {ANG})" if ref else "")
    if key == "bond_too_short" and len(a) == 2:
        i, j = a
        ref = _detail_num(det, r"floor ([\d.]+)")
        return f"{sym[i]}{DASH}{sym[j]} {_pair_len(X, i, j):.2f} {ANG}, shortest known {ref:.2f} {ANG}"
    if key == "smiles_topology" and len(a) == 2:
        i, j = a
        return f"{sym[i]}{DASH}{sym[j]} bond not in the SMILES"
    if key == "smiles_hyb-angle":
        m = re.search(r"([A-Z][a-z]?)(\d+)-([A-Z][a-z]?)(\d+)-([A-Z][a-z]?)(\d+)", det)
        ideal = _detail_num(det, r"strain-ideal ([\d.]+)")
        if m:
            i, j, k = int(m.group(2)), int(m.group(4)), int(m.group(6))
            return (f"{sym[i]}{DASH}{sym[j]}{DASH}{sym[k]} {_bend_deg(X, i, j, k):.0f}° at sp³ {sym[j]} "
                    f"(ideal {ideal:.0f}°)")
    if key == "pyramidal_sp2":
        w = _detail_num(det, r"Walsh ([\d.]+)")
        m = re.match(r"([A-Z][a-z]?)\d+", str((f.get("where") or [""])[0]))
        el = m.group(1) if m else "atom"
        return f"aromatic {el} pyramidalized by {w:.0f}°" if w is not None else ""
    if key in ("arom_ring", "core_planar"):
        r = _detail_num(det, r"RMS ([\d.]+)")
        return f"ring atoms {r:.2f} {ANG} out of plane (r.m.s.)"
    if key == "core_coord":
        c, p = _detail_num(det, r"CShM ([\d.]+)"), _detail_num(det, r"p99 ([\d.]+)")
        shp = "tetrahedron" if "T-4" in det else ("octahedron" if "OC-6" in det else "polyhedron")
        return f"shape deviation {c:.1f} from the {shp}, crystals ≤ {p:.1f}"
    if key == "methyl_broken":
        angs = re.search(r"angles \[([\d., ]+)\]", det)
        if angs:
            v = [float(x) for x in angs.group(1).split(",")]
            return "H" + DASH + "C" + DASH + "H " + ", ".join(f"{x:.0f}" for x in v) + "° (tetrahedral 109°)"
    return ""


def _small_rings(sym, bonds, seeds, sizes=(5, 6)):
    """5- and 6-rings of the organic bond graph (metal bonds left out) through at least two seed atoms"""
    from render.molrender import METALS
    nb = {}
    for i, j in bonds:
        if sym[i] in METALS or sym[j] in METALS:
            continue
        nb.setdefault(i, set()).add(j)
        nb.setdefault(j, set()).add(i)
    found = set()

    def walk(path):
        if len(path) > max(sizes):
            return
        for n in nb.get(path[-1], ()):
            if n == path[0] and len(path) in sizes:
                found.add(frozenset(path))
            elif n not in path:
                walk(path + [n])
    for s in seeds:
        walk([s])
    seeds = set(seeds)
    return [sorted(r) for r in found if len(r & seeds) >= 2]


def _ring_rms(X, ring):
    P_ = X[ring] - X[ring].mean(0)
    n = np.linalg.svd(P_)[2][-1]
    return float(np.sqrt(np.mean((P_ @ n) ** 2)))


def _edge_on(X, plane, axis=None, tilt=0.0):
    """turn X so that the best plane through atoms ``plane`` is seen edge-on: its normal becomes the screen y axis,
    ``axis`` (a vector) projected into the plane the screen x axis; then a tilt (deg) about x"""
    c = X[plane].mean(0)
    n = np.linalg.svd(X[plane] - c)[2][-1]
    if axis is None:
        axis = np.linalg.svd(X[plane] - c)[2][0]
    ex = axis - (axis @ n) * n
    ex /= np.linalg.norm(ex)
    ez = np.cross(ex, n)
    Y = (X - c) @ np.array([ex, n, ez]).T
    t = np.radians(tilt)
    Rx = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
    return Y @ Rx.T


def _cell_scene(fc, d, key, rotate, highlight):
    """(symbols, oriented coordinates, vector scene, marked atoms) of one cell"""
    from render.molrender import METALS
    cand = dict(id=f"J-{key}", tool_files={"t": os.path.join(d, "frame.xyz")},
                smiles=open(os.path.join(d, "input.smi")).read().split()[0])
    sym, X, bonds, st, ha, _hb, _ref, _loc = prepare_molecule(cand, "t", 0, fc.cfg, highlight=highlight,
                                                               extra_rotate=rotate,
                                                               style_override=fc.render_style("fig7"))
    mode = EDGE_ON.get(key)
    guide = None
    if mode == "centre":            # pyramidalised centre: its ring seen edge-on, the ring plane continued through
        f = json.load(open(os.path.join(d, "finding.json")))   # the centre as a guide line towards the metal
        m = re.match(r"[A-Z][a-z]?(\d+)", str((f.get("where") or [""])[0]))
        ctr = int(m.group(1)) if m else highlight[0]
        nbs = [i for i in highlight if i != ctr]
        met = [i for i in nbs if sym[i] in METALS]
        ring = next((r for r in _small_rings(sym, bonds, highlight) if ctr in r), nbs)
        X = _edge_on(X, ring, X[ring].mean(0) - X[ctr], tilt=7.0)
        ha = {ctr}
        if met:
            guide = (X[ctr, :2], np.array([X[met[0], 0] - 0.6, X[ctr, 1]]))
    elif mode == "ring":            # out-of-plane ring: look along the plane of the worst flagged ring
        rings = _small_rings(sym, bonds, highlight)
        if rings:
            worst = max(rings, key=lambda r: _ring_rms(X, r))
            X = _edge_on(X, worst, None, tilt=0.0)
            # turn about the plane normal (screen y) so that no two ring atoms hide behind each other
            def _ring_gap_min(t):
                xs = np.sort(X[worst, 0] * np.cos(t) + X[worst, 2] * np.sin(t))
                return float(np.min(np.diff(xs)))
            t = max(np.radians(np.arange(0, 180, 3)), key=_ring_gap_min)
            Ry = np.array([[np.cos(t), 0, np.sin(t)], [0, 1, 0], [-np.sin(t), 0, np.cos(t)]])
            X = X @ Ry.T
            ha = set(worst)
            x0_, x1_ = X[worst, 0].min() - 0.9, X[worst, 0].max() + 0.9     # the best plane, seen as a line
            guide = (np.array([x0_, 0.0]), np.array([x1_, 0.0]))
            # enlarged: only the ring and its surroundings (atoms within ZOOM_R of the ring centre)
            near = {i for i in range(len(sym)) if np.linalg.norm(X[i]) <= ZOOM_R}
            linked = {a for i, j in bonds if i in near and j in near for a in (i, j)}
            keep = sorted(near & linked)          # no loose atom whose bonded partner lies outside
            new = {o: n for n, o in enumerate(keep)}
            sym = [sym[i] for i in keep]
            X = X[keep]
            bonds = [(new[i], new[j]) for i, j in bonds if i in new and j in new]
            ha = {new[i] for i in ha if i in new}
            sc = vector_scene(sym, X, bonds, st, ha)
            sc["zoom"] = True
            return sym, X, sc, sorted(keep[i] for i in ha), guide      # marked atoms in frame numbering
    return sym, X, vector_scene(sym, X, bonds, st, ha), sorted(ha), guide


def _put_scene(ax, scene, cell, max_scale=MAX_SCALE):
    x, y, w, h = cell
    e = list(scene["extent"])
    for xy, r in scene.get("halo") or []:         # the red cloud must stay inside the cell too
        r = r * 1.15
        e = [min(e[0], xy[0] - r), max(e[1], xy[0] + r), min(e[2], xy[1] - r), max(e[3], xy[1] + r)]
    e0 = scene["extent"]
    sc = min((w - 0.4) / (e[1] - e[0]), (h - 0.4) / (e[3] - e[2]), ZOOM_SCALE if scene.get("zoom") else max_scale)
    dw, dh = (e[1] - e[0]) * sc, (e[3] - e[2]) * sc
    o = (x + (w - dw) / 2 + (e0[0] - e[0]) * sc, y + (h - dh) / 2 + (e0[2] - e[2]) * sc)
    draw_vector_scene(ax, scene, o, sc, zorder=5)
    return o, sc


def make_figure(fc):
    F = fc.fig_cfg("fig7")
    P = S.PALETTE
    fs = S.TYPO.small
    lh = line_h(fs, LS)
    lhb = line_h(S.TYPO.base, LS)
    k_lw = lw_scale()
    base = os.path.join(fc.repo, "figures", "assets", "fig7_judge")
    rot = dict(ROTATE)
    rot.update({k: tuple(v) for k, v in (F.get("rotate") or {}).items()})
    W = S.SIZES_MM["double"]
    WB = (W - 2 * MARGIN - (NCOL - 1) * GUTTER - SPLIT) / NCOL
    HEAD = lhb + lh + 0.4                    # class name, then the tool
    HC = PAD + HEAD + MOL_H + 2 * lh + 0.6 + PAD  # one cell (two lines for the measured value)
    TITLE_H = S.TYPO.panel * S.PT_MM * 1.25

    def xcol(c):
        return MARGIN + c * (WB + GUTTER) + (SPLIT if c == NCOL - 1 else 0.0)

    pos = [GRID[d] for d, _c, _p in CELLS]
    starts = {}
    for (d, _c, pnl), rc in zip(CELLS, pos):
        starts.setdefault(pnl, rc)

    # ------------------------------------------------------------------ a: the three levels (schematic)
    crys = (fc.num("curated.crystal_hard_pct") or {}).get("metal_crystals_pct")
    crys_txt = f" ({crys:.1f} % flagged)" if isinstance(crys, (int, float)) else ""
    levels = (
        ("1  Chemical space", "all molecules: share of clean molecules per structural class and per tool",
         "a clean molecule; class shares read against the crystals' own flag rate" + crys_txt,
         "molecules without a crystal of the same sum formula"),
        ("2  Ensemble", "all frames of one molecule: the crystal's isomer among the valid frames, isomer coverage "
         "of the symmetry enumeration, distinct clean frames, ring puckers",
         "crystal isomer built; at least one clean frame",
         "energies (frames are not ranked); spin states"),
        ("3  Frame", "one structure: hard findings in three families (b–d), localized to atoms",
         "no hard finding (a clean frame)",
         "polyhedron against the d-electron count (right); systematic metal–ligand length deviations; "
         "most bond and angle outliers that Mogul flags"))
    wt = WB - 2 * PAD
    blocks = []
    for ttl, reads, ok, miss in levels:
        b = [("t", ttl), ("r", wrap_mm(reads, wt, fs)), ("h", "passes"),
             ("p", wrap_mm(ok, wt, fs, weight="bold")), ("h", "not seen"), ("n", wrap_mm(miss, wt, fs))]
        blocks.append(b)

    def block_h(b):
        h = PAD
        for kind, txt in b:
            n = txt.count("\n") + 1
            h += (lhb if kind == "t" else lh) * n + (0.5 if kind in ("s", "r", "p") else 0.0)
        return h + PAD
    HA = max(HC, max(block_h(b) for b in blocks))
    r0 = TITLE_H + 1.0
    rb = r0 + HA + GROUP_GAP                         # first row of finding cells (panel b)
    ROW_Y = [rb, rb + HC + GROUP_GAP, rb + 2 * HC + GROUP_GAP + GUTTER]
    fig = S.house_figure(F.get("width", "double"), ROW_Y[-1] + HC + 1.0)
    ax0, W, H = canvas(fig)

    def T(y):
        return H - y

    S.panel_head(fig, "a", xcol(0), 0.6, "Three levels at which WEDDELL reads: what passes, and what it does not see")
    for i, b in enumerate(blocks):
        x = xcol(i)
        rbox(ax0, x, T(r0 + HA), WB, HA, colour=P["weddell"], fill=0.05, lw=0.5, radius=1.0)
        yy = r0 + PAD
        for kind, txt in b:
            n = txt.count("\n") + 1
            if kind == "t":
                label(ax0, x + PAD, T(yy), txt, size=S.TYPO.base, weight="bold", colour=P["weddell"])
                yy += lhb * n
                continue
            col = {"s": P["ink2"], "h": P["ink3"], "r": P["ink"], "p": P["weddell"], "n": P["ink2"]}[kind]
            label(ax0, x + PAD, T(yy), txt, size=fs, colour=col, linespacing=LS,
                  weight="bold" if kind in ("h", "p") else "normal", style="italic" if kind == "h" else "normal")
            yy += lh * n + (0.5 if kind in ("s", "r", "p") else 0.0)
        if i < 2:                                     # level i contains level i+1: a small arrow between the boxes
            ya = T(r0 + 3.0)
            ax0.annotate("", xy=(xcol(i + 1) + 0.1, ya), xytext=(x + WB - 0.1, ya),
                         arrowprops=dict(arrowstyle="-|>", lw=0.5 * k_lw, color=P["weddell"],
                                         mutation_scale=4.0, shrinkA=0, shrinkB=0), zorder=8)

    # the example of the frame level's blind spot, right of the schematic
    dd = os.path.join(base, "blind_d8_td")
    f = json.load(open(os.path.join(dd, "finding.json")))
    x = xcol(3)
    rbox(ax0, x, T(r0 + HA), WB, HA, colour=P["rule"], fill=0.0, lw=0.4, radius=1.0, dashed=True)
    label(ax0, x + PAD, T(r0 + PAD), "d⁸ center built tetrahedral", size=S.TYPO.base, weight="bold",
          colour=P["ink"])
    label(ax0, x + PAD, T(r0 + PAD + lhb), TOOL_NAME.get(f["tool"], f["tool"]) + ", no hard finding", size=fs,
          colour=P["ink2"])
    sym, X, sc_, _ha, _g = _cell_scene(fc, dd, "blind_d8_td", rot.get("blind_d8_td"), f["atoms"])
    mol_h = HA - (PAD + HEAD + 2 * lh + 0.6 + PAD)
    _put_scene(ax0, sc_, (x + PAD, T(r0 + PAD + HEAD + mol_h), WB - 2 * PAD, mol_h))
    mtl = sym[f["atoms"][0]] if f["atoms"] else "M"
    ax0.text(x + WB / 2, T(r0 + HA - PAD - 2 * lh + 0.2),
             wrap_mm(f"{mtl}(II), τ₄ = {f.get('tau4', 0):.2f}; square planar expected", WB - 2 * PAD, fs,
                     balanced=True),
             fontsize=fs, ha="center", va="top", color=P["ink2"], zorder=6, linespacing=LS)

    # ------------------------------------------------------------------ b-d: one frame per hard finding class
    for pnl, (r, c) in starts.items():
        S.panel_head(fig, pnl, xcol(c), ROW_Y[r] - TITLE_H - 0.2, PANELS[pnl])
    # divider between the local-shape block and the hydrogen column (titles included)
    xd = (xcol(NCOL - 2) + WB + xcol(NCOL - 1)) / 2
    ax0.plot([xd, xd], [T(ROW_Y[1] - TITLE_H - 0.2), T(ROW_Y[2] + HC)], color=P["rule"], lw=0.5 * k_lw, zorder=1)
    prov = []
    for (d, cls, pnl), (r, c) in zip(CELLS, pos):
        dd = os.path.join(base, d)
        f = json.load(open(os.path.join(dd, "finding.json")))
        x, y = xcol(c), ROW_Y[r]
        rbox(ax0, x, T(y + HC), WB, HC, colour=P["rule"], fill=0.0, lw=0.4, radius=1.0)
        label(ax0, x + PAD, T(y + PAD), finding_name(cls), size=S.TYPO.base, weight="bold", colour=P["ink"])
        label(ax0, x + PAD, T(y + PAD + lhb), TOOL_NAME.get(f["tool"], f["tool"]), size=fs, colour=P["ink2"])
        sym, X, sc_, _ha, guide = _cell_scene(fc, dd, d, rot.get(d), f["atoms"])
        cell = (x + PAD, T(y + PAD + HEAD + MOL_H), WB - 2 * PAD, MOL_H)
        o, k = _put_scene(ax0, sc_, cell)
        a = f["atoms"]
        if d in PAIR_DASH and len(a) == 2:
            e = sc_["extent"]
            p0, p1 = ((X[i, :2] - [e[0], e[2]]) * k + np.asarray(o) for i in a)
            ax0.plot([p0[0], p1[0]], [p0[1], p1[1]], ls=(0, (1.6, 1.2)), lw=0.6 * k_lw, color=P["defect"],
                     zorder=9, solid_capstyle="round")
        if guide is not None:       # the ring plane continued through the centre (dashed grey)
            e = sc_["extent"]
            g0, g1 = ((np.asarray(p) - [e[0], e[2]]) * k + np.asarray(o) for p in guide)
            ax0.plot([g0[0], g1[0]], [g0[1], g1[1]], ls=(0, (2.0, 1.4)), lw=0.45 * k_lw, color=P["ink2"],
                     zorder=9)
        ml = measure_line(d, sym, X, f)
        ax0.text(x + WB / 2, T(y + HC - PAD - 2 * lh + 0.2), wrap_mm(ml, WB - 2 * PAD, fs, balanced=True), fontsize=fs, ha="center",
                 va="top", color=P["defect"], zorder=6, linespacing=LS)
        prov.append(dict(cell=d, cls=cls, tool=f["tool"], atoms=a, marked=_ha, reproduced=f["reproduced"]))
    fc.provenance["fig7"] = prov
    print(f"fig7: schematic {HA:.1f} mm, content ends at {ROW_Y[-1] + HC:.1f} mm of {H:.0f} mm")
    return fc.save(fig, "fig7_judge")
