"""Molecule renderer for the main figures (PyMOL open-source, ray-traced, transparent PNG).

Every rendered molecule goes through the same steps, so all images share one visual
language:

1. ``load_xyz_frames``    multi-frame xyz (count, comment, 'El x y z')
2. ``perceive_bonds``     covalent-radius bonding (Cordero radii), metal-ligand bonds kept
3. ``orient_molecule``    metal at the origin, principal axes of the heavy atoms aligned
                          (widest extent horizontal, view along the thinnest axis), then an
                          optional user rotation (degrees about x, y, z) from the config
4. ``localise_defects``   transparent geometric localisation of defects on this frame
                          (bond far from its covalent sum, non-bonded overlap, H...H clash,
                          pyramidalised three-connected sp2 carbon); used only to place the
                          red highlight, never to count defects (counts come from Weddell)
5. ``render_molecule``    ball-and-stick, muted CPK-like colours, metal enlarged, optional
                          red halo on highlighted atoms and red highlighted bonds, thin black
                          outline (ray_trace_mode 1), orthographic camera, transparent
                          background; fixed physical scale (angstrom per image half-width)
                          when ``half_width`` is given, so molecules in one row share a scale.

Only structures built by MANTA or by the competitor tools are rendered here; crystal
coordinates are never read.
"""
from __future__ import annotations

import hashlib
import json
import os
import threading
from collections import Counter

import numpy as np

METALS = set(
    "Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge Rb Sr Y Zr Nb Mo Tc Ru Rh "
    "Pd Ag Cd In Sn Sb Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os "
    "Ir Pt Au Hg Tl Pb Bi Po Th U Np Pu Am".split())

# Cordero et al. 2008 covalent radii (angstrom); low-spin values for Mn, Fe, Co.
COV = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32,
    "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Rb": 2.20, "Sr": 1.95, "Y": 1.90,
    "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45,
    "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Cs": 2.44, "Ba": 2.15,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94,
    "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75, "Ta": 1.70,
    "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45,
    "Pb": 1.46, "Bi": 1.48, "Th": 2.06, "U": 1.96,
}

# Muted CPK-like element colours (hex).  Oxygen is a soft coral so that the vivid
# defect red stays unambiguous; metals get saturated, element-specific tones.
ELEMENT_COLOURS = {
    "H": "#EDEDED", "C": "#6E6E6E", "N": "#3D6CB3", "O": "#E06A5C", "F": "#8CC98C", "Cl": "#4FAE5B",
    "Br": "#9C5B3E", "I": "#7C4E9C", "S": "#E2BE3E", "P": "#E88E47", "B": "#EDB39E", "Si": "#C4AE86",
    "Se": "#DD9A3A", "As": "#B07AC8", "Te": "#B8894A", "Sb": "#9E6FB0", "Sn": "#8E9AA8",
    # metals
    "Fe": "#CF7336", "Co": "#C9608F", "Ni": "#4FA374", "Cu": "#C47A3F", "Zn": "#7F84AE", "Mn": "#9565AE",
    "Cr": "#7E92C2", "V": "#8E8E9E", "Ti": "#9AA0A6", "Ru": "#2A8A8A", "Rh": "#2F77A6", "Pd": "#4A7FA8",
    "Ag": "#9EA2B6", "Cd": "#D8A850", "Os": "#2F6E80", "Ir": "#2B5F8E", "Pt": "#3F74A3", "Au": "#D3A635",
    "Hg": "#8C8CB4", "Mo": "#4E9A96", "W": "#3F7FA0", "Re": "#3E7E8E", "Zr": "#7FA0A8", "Hf": "#6F90A0",
}
METAL_DEFAULT = "#3F8C9A"
OTHER_DEFAULT = "#B07FC0"


def hex2rgb(h):
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


# --------------------------------------------------------------------------- input
def load_xyz_frames(path):
    """All frames of a multi-frame xyz file: list of dict(comment, symbols, xyz)."""
    frames = []
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            i += 1
            continue
        try:
            n = int(s)
        except ValueError:
            i += 1
            continue
        comment = lines[i + 1] if i + 1 < len(lines) else ""
        sym, xyz = [], []
        for ln in lines[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) < 4:
                continue
            e = "".join(c for c in t[0] if c.isalpha())
            sym.append(e[:1].upper() + e[1:].lower())
            xyz.append([float(t[1]), float(t[2]), float(t[3])])
        frames.append(dict(comment=comment, symbols=sym, xyz=np.array(xyz, float)))
        i += 2 + n
    return frames


def frame_label(comment):
    """Label part of a comment line '<id> frame<k> <label>' without the leading identifier."""
    t = comment.split(None, 2)
    if len(t) >= 2 and t[1].startswith("frame"):
        return t[2] if len(t) > 2 else ""
    return comment


def sum_formula_hill(symbols):
    c = Counter(symbols)
    out = []
    for e in ("C", "H"):
        if e in c:
            out.append(e + (str(c[e]) if c[e] > 1 else ""))
    for e in sorted(k for k in c if k not in ("C", "H")):
        out.append(e + (str(c[e]) if c[e] > 1 else ""))
    return "".join(out)


# --------------------------------------------------------------------------- bonds
def perceive_bonds(symbols, xyz, tol=1.15, metal_tol=1.28, cn=None):
    """Distance-based bonds.  ``cn`` (the coordination number of the Lewis structure): when the
    distance rule finds MORE metal-ligand contacts at the metal, only the ``cn`` shortest are kept
    (a ring atom next to a donor, e.g. the P of a P-O donor, is otherwise drawn as bonded)."""
    bonds = _perceive_bonds_raw(symbols, xyz, tol, metal_tol)
    mi = metal_index(symbols)
    if not cn or mi is None:
        return bonds
    ml = [(i, j) for i, j in bonds if mi in (i, j) and symbols[i if j == mi else j] not in METALS]
    if len(ml) <= cn:
        return bonds
    X = np.asarray(xyz, float)
    drop = set(sorted(ml, key=lambda b: np.linalg.norm(X[b[0]] - X[b[1]]))[int(cn):])
    return [b for b in bonds if b not in drop]


def _perceive_bonds_raw(symbols, xyz, tol=1.15, metal_tol=1.28):
    n = len(symbols)
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    r = np.array([COV.get(s, 1.5) for s in symbols])
    lim = r[:, None] + r[None, :]
    ism = np.array([s in METALS for s in symbols])
    fac = np.where(ism[:, None] | ism[None, :], metal_tol, tol)
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            if symbols[i] == "H" and symbols[j] == "H":
                continue
            if ism[i] and ism[j] and d[i, j] > 2.9:
                continue
            if 0.4 < d[i, j] < lim[i, j] * fac[i, j]:
                bonds.append((i, j))
    return bonds


def metal_index(symbols):
    for i, s in enumerate(symbols):
        if s in METALS:
            return i
    return None


# --------------------------------------------------------------------------- orientation
def _rot(ax, deg):
    t = np.radians(deg)
    c, s = np.cos(t), np.sin(t)
    if ax == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    if ax == "y":
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def orient_molecule(symbols, xyz, rotate=(0.0, 0.0, 0.0), mode="principal"):
    """Metal at the origin; heavy-atom principal axes -> x (widest), y, z (towards the viewer).
    ``rotate`` = extra rotation in degrees about the screen axes x, y, z (applied in that order).
    mode 'none' keeps the input orientation (only centres)."""
    xyz = np.asarray(xyz, float)
    mi = metal_index(symbols)
    c = xyz[mi] if mi is not None else xyz.mean(0)
    X = xyz - c
    if mode == "principal":
        heavy = np.array([s != "H" for s in symbols])
        P = X[heavy] if heavy.sum() >= 3 else X
        cov = P.T @ P / max(len(P), 1)
        _, v = np.linalg.eigh(cov)            # ascending eigenvalues
        R = v[:, ::-1].copy()                 # columns: widest, middle, thinnest
        Y = P @ R
        for k in (0, 1):                      # deterministic sign
            if np.sum(Y[:, k] ** 3) < 0:
                R[:, k] *= -1
        if np.linalg.det(R) < 0:
            R[:, 2] *= -1
        X = X @ R
    for ax, deg in zip("xyz", rotate or (0, 0, 0)):
        if deg:
            X = X @ _rot(ax, float(deg)).T
    return X


def rotate_xyz(X, rotate):
    """Rotate already oriented coordinates by (x, y, z) degrees about the screen axes."""
    for ax, deg in zip("xyz", rotate or (0, 0, 0)):
        if deg:
            X = X @ _rot(ax, float(deg)).T
    return X


def donor_vectors(symbols, X, bonds):
    """Unit vectors metal -> bonded non-metal atoms (metal assumed at the origin)."""
    mi = metal_index(symbols)
    if mi is None:
        return None
    nb = sorted(j if i == mi else i for i, j in bonds if mi in (i, j))
    nb = [j for j in nb if symbols[j] not in METALS]
    V = np.array([X[j] - X[mi] for j in nb])
    return V / np.linalg.norm(V, axis=1)[:, None] if len(V) else None


def donor_labels(symbols, bonds):
    """Per donor (in the order of :func:`donor_vectors`): its element and the ligand it belongs to
    (index of the connected component of the graph without metals, numbered by first donor)."""
    mi = metal_index(symbols)
    if mi is None:
        return [], []
    nb = {i: [] for i in range(len(symbols))}
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    donors = sorted(j for j in nb[mi] if symbols[j] not in METALS)
    comp = {}
    for d in donors:
        if d in comp:
            continue
        stack, comp[d] = [d], d
        while stack:
            a = stack.pop()
            for b in nb[a]:
                if b not in comp and symbols[b] not in METALS:
                    comp[b] = d
                    stack.append(b)
    order = {}
    lig = [order.setdefault(comp[d], len(order)) for d in donors]
    return [symbols[d] for d in donors], lig


def align_donors(symbols, X, bonds, ref):
    """Rotate X (metal at the origin) so that its donor directions best match ``ref`` over all
    donor-to-vertex permutations (proper rotations only).  Used to show every isomer of one
    system on the same polyhedron orientation.  Unchanged if the donor counts differ or > 7.
    ``ref`` may also be a tuple (vectors, donor elements[, donor ligand ids]) as returned with the
    frame (see :func:`donor_labels`): then only permutations that keep every donor's element and
    keep donors of one ligand together are tried (a chelate is never torn apart by the overlay)."""
    from itertools import permutations
    ref_el = ref_lig = None
    if isinstance(ref, tuple):
        ref, ref_el, *rest = ref
        ref_lig = rest[0] if rest else None
    V = donor_vectors(symbols, X, bonds)
    if V is None or ref is None or len(V) != len(ref) or len(V) > 7 or len(V) < 2:
        return X
    ref = np.asarray(ref)
    el, lig = donor_labels(symbols, bonds)
    if ref_el is not None and sorted(el) != sorted(ref_el):
        ref_el = None
    if ref_lig is not None and sorted(np.bincount(lig)) != sorted(np.bincount(ref_lig)):
        ref_lig = None
    n = len(V)
    best = (np.inf, None)
    for p in permutations(range(n)):
        if ref_el is not None and any(el[q] != e for q, e in zip(p, ref_el)):
            continue
        if ref_lig is not None and any((ref_lig[a] == ref_lig[b]) != (lig[p[a]] == lig[p[b]])
                                       for a in range(n) for b in range(a + 1, n)):
            continue
        A = V[list(p)]
        H = A.T @ ref
        U, _, Wt = np.linalg.svd(H)
        D = np.diag([1, 1, np.sign(np.linalg.det(Wt.T @ U.T))])
        R = Wt.T @ D @ U.T
        e = np.sum((A @ R.T - ref) ** 2)
        if e < best[0]:
            best = (e, R)
    if best[1] is None:
        return X
    mi = metal_index(symbols)
    c = X[mi]
    return (X - c) @ best[1].T + c


def chelate_donor_pairs(symbols, X, bonds):
    """(metal index, [(donor_a, donor_b, ligand_signature), ...]) for every ligand bound through
    exactly two donors (bidentate); ligands = connected components of the graph without metals.
    The signature (sorted element counts of the ligand) tells identical ligands apart from others."""
    mi = metal_index(symbols)
    if mi is None:
        return None, []
    n = len(symbols)
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    comp = {}
    for s in range(n):
        if s in comp or symbols[s] in METALS:
            continue
        stack, comp[s] = [s], s
        while stack:
            a = stack.pop()
            for b in nb[a]:
                if b not in comp and symbols[b] not in METALS:
                    comp[b] = s
                    stack.append(b)
    donors = sorted(j for j in nb[mi] if symbols[j] not in METALS)
    by = {}
    for d in donors:
        by.setdefault(comp[d], []).append(d)
    out = []
    for root, ds in by.items():
        if len(ds) != 2:
            continue
        atoms = [i for i, r in comp.items() if r == root]
        sig = tuple(sorted(Counter(symbols[i] for i in atoms).items()))
        out.append((ds[0], ds[1], sig))
    return mi, sorted(out)


def orient_axial_unique(symbols, X, bonds, tilt=30.0):
    """Camera rule for a coordination centre with one trans (axial) donor pair and exactly one
    donor outside every chelate (e.g. trigonal bipyramidal M(AB)2C): the axial axis vertical (the
    axial donor of the lower element symbol up), the unique donor pointing at the viewer, then the
    view tilted by ``tilt`` degrees about the horizontal axis so that the unique donor sits below the
    metal.  Built from geometry and element symbols only (not the atom order), and the horizontal
    axis is a cross product, so the mirror image of a frame comes out as the left-right reflection
    of its picture (the unique donor and the axis lie in that mirror plane, so they always project
    onto the vertical line through the metal).  None if the centre has no clear trans pair or not
    exactly one such donor."""
    mi, ch = chelate_donor_pairs(symbols, X, bonds)
    if mi is None:
        return None
    R0 = np.asarray(X, float) - X[mi]
    don = sorted(j if i == mi else i for i, j in bonds if mi in (i, j))
    don = [d for d in don if symbols[d] not in METALS]
    if len(don) < 3:
        return None
    U = {d: R0[d] / np.linalg.norm(R0[d]) for d in don}
    pairs = [(U[a] @ U[b], a, b) for i, a in enumerate(don) for b in don[i + 1:]]
    c, a, b = min(pairs)
    if c > -0.8:
        return None
    inch = {d for p in ch for d in p[:2]}
    mono = [d for d in don if d not in inch and d not in (a, b)]
    if len(mono) != 1:
        return None
    up = a if symbols[a] < symbols[b] else b if symbols[b] < symbols[a] else min(a, b)
    y = U[up]
    z = R0[mono[0]] - (R0[mono[0]] @ y) * y
    z /= np.linalg.norm(z)
    x = np.cross(y, z)
    Y = R0 @ np.column_stack([x, y, z])
    return rotate_xyz(Y, (tilt, 0.0, 0.0))


def orient_chelate_propeller(symbols, X, bonds):
    """Camera rule for tris-chelate complexes: view down the pseudo-C3 axis (normal of the plane of
    the three chelate bite midpoints), the odd-one-out ligand (unique signature; else the one with
    the lowest donor index) pointing down, its lower-index donor towards the viewer.  The rule is
    built only from the frame's own donor set and atom order, so it is equivariant: the mirror image
    of a frame comes out as the left-right reflection of its picture.  None if not tris-chelate."""
    mi, ch = chelate_donor_pairs(symbols, X, bonds)
    if mi is None or len(ch) != 3:
        return None
    R0 = np.asarray(X, float) - X[mi]
    mids = [(R0[a] + R0[b]) / 2 for a, b, _ in ch]
    z = np.cross(mids[1] - mids[0], mids[2] - mids[0])
    if np.linalg.norm(z) < 1e-6:
        return None
    z /= np.linalg.norm(z)
    sigs = Counter(s for _, _, s in ch)
    k = next((i for i, (_, _, s) in enumerate(ch) if sigs[s] == 1), None)
    if k is None:
        # identical ligands (e.g. M(N^O)3): the odd one out by its geometric environment -- the
        # elements trans to its two donors -- so that the choice does not depend on the atom order
        # and mirror images stay mirror images; smallest environment when several are unique
        don = [d for a, b, _ in ch for d in (a, b)]
        U = {d: R0[d] / np.linalg.norm(R0[d]) for d in don}
        trans = {d: min((e for e in don if e != d), key=lambda e: U[d] @ U[e]) for d in don}
        env = [tuple(sorted((symbols[d], symbols[trans[d]]) for d in (a, b))) for a, b, _ in ch]
        ce = Counter(env)
        uniq = [i for i in range(len(ch)) if ce[env[i]] == 1]
        k = min(uniq, key=lambda i: env[i]) if uniq else 0
    a_, b_ = ch[k][0], ch[k][1]
    near = min(a_, b_) if symbols[a_] == symbols[b_] else min((a_, b_), key=lambda d: (symbols[d], d))
    if R0[near] @ z < 0:
        z = -z
    y = -(mids[k] - (mids[k] @ z) * z)
    y /= np.linalg.norm(y)
    x = np.cross(y, z)
    return R0 @ np.column_stack([x, y, z])


def chelate_helicity(symbols, X, bonds):
    """Delta/Lambda of a tris(or bis)-chelate centre by the IUPAC skew-line rule (IR-9.3.4.12): two
    chelate edges (donor-donor lines) define a helix, one being its axis and the other a tangent at
    the common normal; right-handed = Delta.  Returns 'Delta', 'Lambda' or None (fewer than two
    chelates, or the chelate pairs disagree)."""
    mi, ch = chelate_donor_pairs(symbols, X, bonds)
    if mi is None or len(ch) < 2:
        return None
    X = np.asarray(X, float)
    signs = []
    for p in range(len(ch)):
        for q in range(p + 1, len(ch)):
            u = X[ch[p][1]] - X[ch[p][0]]
            v = X[ch[q][1]] - X[ch[q][0]]
            w = (X[ch[q][0]] + X[ch[q][1]]) / 2 - (X[ch[p][0]] + X[ch[p][1]]) / 2
            s = (v @ np.cross(u, w)) * (u @ v)
            if abs(s) > 1e-6:
                signs.append(np.sign(s))
    if not signs or len(set(signs)) != 1:
        return None
    return "Delta" if signs[0] > 0 else "Lambda"


# --------------------------------------------------------------------------- defect localisation
def localise_defects(symbols, xyz, bonds, short=0.76, long=1.30, overlap=0.72, hh=1.55, pyr_sum=345.0):
    """Atoms/bonds at which a local geometric fault sits on THIS frame.

    Checks (element-generic, no reference structure):
      bond      covalent bond outside [short, long] x (sum of covalent radii); metal-ligand bonds
                only on the short side
      contact   non-bonded heavy atoms closer than ``overlap`` x sum of covalent radii + 0.6 A,
                more than two bonds apart
      hh        H...H closer than ``hh`` A, more than two bonds apart
      pyramid   three-connected carbon (sp2 by connectivity) whose bond angles sum below
                ``pyr_sum`` degrees
    Returns dict(atoms=set, bonds=set, kinds=Counter)."""
    n = len(symbols)
    ism = [s in METALS for s in symbols]
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    bset = set(bonds)
    atoms, hb, kinds = set(), set(), Counter()
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    for i, j in bonds:
        ref = COV.get(symbols[i], 1.5) + COV.get(symbols[j], 1.5)
        if ism[i] or ism[j]:
            if d[i, j] < short * ref:
                atoms |= {i, j}; hb.add((i, j)); kinds["short metal-ligand bond"] += 1
            continue
        if d[i, j] < short * ref or d[i, j] > long * ref:
            atoms |= {i, j}; hb.add((i, j)); kinds["distorted bond"] += 1
    close = [{i} | set(nb[i]) | {k for j in nb[i] for k in nb[j]} for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if j in close[i] or (i, j) in bset:
                continue
            if symbols[i] == "H" and symbols[j] == "H":
                if d[i, j] < hh:
                    atoms |= {i, j}; kinds["H...H clash"] += 1
                continue
            if symbols[i] == "H" or symbols[j] == "H" or ism[i] or ism[j]:
                continue
            ref = COV.get(symbols[i], 1.5) + COV.get(symbols[j], 1.5)
            if d[i, j] < overlap * ref + 0.6:
                atoms |= {i, j}; kinds["close contact"] += 1
    for i in range(n):
        if symbols[i] != "C" or len(nb[i]) != 3 or any(ism[j] for j in nb[i]):
            continue
        v = [xyz[j] - xyz[i] for j in nb[i]]
        v = [x / np.linalg.norm(x) for x in v]
        s = sum(np.degrees(np.arccos(np.clip(np.dot(v[a], v[b]), -1, 1))) for a, b in ((0, 1), (0, 2), (1, 2)))
        if s < pyr_sum:
            atoms.add(i); kinds["pyramidalised sp2 carbon"] += 1
    return dict(atoms=atoms, bonds=hb, kinds=kinds)


# --------------------------------------------------------------------------- rendering
DEFAULT_STYLE = dict(
    width_px=1400, height_px=1400,
    stick_radius=0.11, metal_bond_radius=0.075, metal_bond_colour="#9A9A9A",
    sphere_scale=0.21, h_scale=0.13, metal_scale=0.40,
    hydrogens="all",                  # all | polar | none
    outline=True, outline_gain=0.12,  # ray_trace_mode 1 with thin black outline
    ambient=0.42, direct=0.55, reflect=0.30, specular=0.15, shininess=25,
    halo_scale=0.62, halo_transparency=0.55, defect_bond_radius=0.17,
    defect_colour="#E8112D", half_width=None, margin=1.4,
    element_colours={},
)

_LOCK = threading.Lock()
_PYMOL = None


def _pymol():
    global _PYMOL
    if _PYMOL is None:
        import pymol2
        _PYMOL = pymol2.PyMOL()
        _PYMOL.start()
    return _PYMOL


def render_cache_key(symbols, xyz, bonds, style, highlight_atoms, highlight_bonds):
    h = hashlib.sha1()
    h.update(json.dumps([symbols, np.round(xyz, 4).tolist(), sorted(bonds), sorted(highlight_atoms or []),
                         sorted(tuple(b) for b in (highlight_bonds or [])), {k: style[k] for k in sorted(style)}],
                        default=str).encode())
    return h.hexdigest()[:16]


def render_molecule(symbols, xyz, bonds, out_png, style=None, highlight_atoms=(), highlight_bonds=(),
                    use_cache=True):
    """Ray-trace one oriented structure to a transparent PNG.  ``xyz`` must already be oriented
    (see :func:`orient_molecule`); the camera looks down -z with x to the right."""
    st = dict(DEFAULT_STYLE)
    st.update(style or {})
    cols = dict(ELEMENT_COLOURS)
    cols.update(st.get("element_colours") or {})
    hlset = set(highlight_atoms or [])
    keep = list(range(len(symbols)))
    if st["hydrogens"] != "all":
        nbm = {i: set() for i in range(len(symbols))}
        for i, j in bonds:
            nbm[i].add(j); nbm[j].add(i)
        keep = [i for i, s in enumerate(symbols)
                if s != "H" or i in hlset
                or (st["hydrogens"] == "polar" and any(symbols[j] not in ("C", "H") for j in nbm[i]))]
    kset = set(keep)
    key = render_cache_key(symbols, xyz, bonds, st, hlset, highlight_bonds)
    meta = out_png + ".key"
    if use_cache and os.path.exists(out_png) and os.path.exists(meta) and open(meta).read() == key:
        return out_png
    from chempy import Atom, Bond, models
    with _LOCK:
        cmd = _pymol().cmd
        cmd.reinitialize()
        m = models.Indexed()
        idx = {}
        for k, i in enumerate(keep):
            a = Atom()
            a.symbol = symbols[i]
            a.name = f"A{i}"
            a.resn = "MOL"
            a.resi = "1"
            a.hetatm = 1
            a.coord = [float(x) for x in xyz[i]]
            a.index = k + 1
            m.add_atom(a)
            idx[i] = k
        for i, j in bonds:
            if i in kset and j in kset:
                b = Bond()
                b.index = [idx[i], idx[j]]
                b.order = 1
                m.add_bond(b)
        cmd.load_model(m, "mol")
        cmd.hide("everything")
        cmd.show("sticks", "mol")
        cmd.show("spheres", "mol")
        cmd.set("valence", 0)
        cmd.set("stick_radius", st["stick_radius"])
        cmd.set("sphere_scale", st["sphere_scale"])
        cmd.set("sphere_scale", st["h_scale"], "mol and elem H")
        for e in sorted(set(symbols[i] for i in keep)):
            rgb = cols.get(e) or (METAL_DEFAULT if e in METALS else OTHER_DEFAULT)
            cmd.set_color(f"c_{e}", hex2rgb(rgb))
            cmd.color(f"c_{e}", f"mol and elem {e}")
        mets = [i for i in keep if symbols[i] in METALS]
        if mets:
            cmd.set("sphere_scale", st["metal_scale"], "mol and (" + " or ".join(f"name A{i}" for i in mets) + ")")
            cmd.set_color("c_mbond", hex2rgb(st["metal_bond_colour"]))
            for i, j in bonds:
                if (i in mets or j in mets) and i in kset and j in kset:
                    cmd.set_bond("stick_radius", st["metal_bond_radius"], f"mol and name A{i}", f"mol and name A{j}")
        cmd.set_color("c_defect", hex2rgb(st["defect_colour"]))
        for i, j in (highlight_bonds or []):
            if i in kset and j in kset:
                s1, s2 = f"mol and name A{i}", f"mol and name A{j}"
                cmd.set_bond("stick_radius", st["defect_bond_radius"], s1, s2)
                cmd.set_bond("stick_color", "c_defect", s1, s2)
        hl = [i for i in hlset if i in kset]
        if hl:
            cmd.create("halo", "mol and (" + " or ".join(f"name A{i}" for i in hl) + ")")
            cmd.hide("everything", "halo")
            cmd.show("spheres", "halo")
            cmd.set("sphere_scale", st["halo_scale"], "halo")
            cmd.set("sphere_transparency", st["halo_transparency"], "halo")
            cmd.color("c_defect", "halo")
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 0)
        cmd.set("orthoscopic", 1)
        cmd.set("depth_cue", 0)
        cmd.set("ray_shadows", 0)
        cmd.set("antialias", 2)
        for k in ("ambient", "direct", "reflect", "specular", "shininess"):
            cmd.set(k, st[k])
        cmd.set("light_count", 2)
        cmd.set("spec_count", 1)
        if st["outline"]:
            cmd.set("ray_trace_mode", 1)
            cmd.set("ray_trace_gain", st["outline_gain"])
            cmd.set("ray_trace_color", "black")
        else:
            cmd.set("ray_trace_mode", 0)
        cmd.reset()
        W, H = int(st["width_px"]), int(st["height_px"])
        cmd.viewport(W // 4, H // 4)
        if st.get("half_width"):
            R = float(st["half_width"])
            Ry = R * H / W
            cmd.pseudoatom("box1", pos=[-R, -Ry, 0.0])
            cmd.pseudoatom("box2", pos=[R, Ry, 0.0])
            cmd.zoom("box1 or box2", 0.0)
            cmd.delete("box1 or box2")
        else:
            cmd.zoom("mol", st["margin"])
        view = list(cmd.get_view())
        view[:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        cmd.set_view(view)
        os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
        cmd.png(out_png, width=W, height=H, dpi=600, ray=1)
    with open(meta, "w") as fh:
        fh.write(key)
    return out_png


def trim_png(path, pad_px=12):
    """Crop a transparent PNG to its content (+pad); returns the new size."""
    from PIL import Image
    im = Image.open(path)
    if im.mode != "RGBA":
        return im.size
    bbox = im.getchannel("A").getbbox()
    if bbox:
        x0, y0, x1, y1 = bbox
        im = im.crop((max(0, x0 - pad_px), max(0, y0 - pad_px), min(im.width, x1 + pad_px),
                      min(im.height, y1 + pad_px)))
        im.save(path)
    return im.size


def trim_common(paths, pad_px=12):
    """Crop a set of same-size transparent PNGs by ONE box (union of their contents), so that a
    series rendered at a common scale keeps that scale after cropping."""
    from PIL import Image
    ims = [Image.open(p) for p in paths]
    boxes = [im.getchannel("A").getbbox() for im in ims if im.mode == "RGBA"]
    boxes = [b for b in boxes if b]
    if not boxes or len({im.size for im in ims}) != 1:
        return
    W, H = ims[0].size
    x0 = max(0, min(b[0] for b in boxes) - pad_px)
    y0 = max(0, min(b[1] for b in boxes) - pad_px)
    x1 = min(W, max(b[2] for b in boxes) + pad_px)
    y1 = min(H, max(b[3] for b in boxes) + pad_px)
    for im, p in zip(ims, paths):
        im.crop((x0, y0, x1, y1)).save(p)


# --------------------------------------------------------------------------- vector rendering
# Van der Waals radii (angstrom) as PyMOL uses them for sphere_scale, so the vector and the
# ray-traced renderer give the same ball sizes for the same style.
VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "S": 1.80, "Cl": 1.75, "Br": 1.85,
       "I": 1.98, "B": 1.85, "Si": 2.10, "Se": 1.90, "As": 1.85, "Te": 2.06}
VDW_METAL = 1.39


def _mix(rgb, target, f):
    return tuple(float(a + (b - a) * f) for a, b in zip(rgb, target))


def vector_scene(symbols, X, bonds, style=None, highlight_atoms=()):
    """Depth-sorted 2D primitives of one oriented structure for the vector renderer.

    The camera looks down -z (x right, y up), orthographic, like :func:`render_molecule`.
    Atoms become discs of radius vdW x scale; every bond becomes two half-bonds, each running
    from the point where the stick leaves its atom's sphere to the bond midpoint, coloured by
    its atom.  Returns dict(prims=[...] sorted back to front, extent=(x0, x1, y0, y1) in angstrom,
    zrange=(zmin, zmax)).  Nothing is rasterised."""
    st = dict(DEFAULT_STYLE)
    st.update(style or {})
    cols = dict(ELEMENT_COLOURS)
    cols.update(st.get("element_colours") or {})
    X = np.asarray(X, float)
    hl = set(highlight_atoms or [])
    nb = {i: set() for i in range(len(symbols))}
    for i, j in bonds:
        nb[i].add(j); nb[j].add(i)
    keep = [i for i, s in enumerate(symbols)
            if s != "H" or st["hydrogens"] == "all" or i in hl
            or (st["hydrogens"] == "polar" and any(symbols[j] not in ("C", "H") for j in nb[i]))]
    kset = set(keep)

    def rad(i):
        s = symbols[i]
        if s in METALS:
            return VDW_METAL * st["metal_scale"]
        return VDW.get(s, 1.8) * (st["h_scale"] if s == "H" else st["sphere_scale"])

    def col(i):
        s = symbols[i]
        return tuple(hex2rgb(cols.get(s) or (METAL_DEFAULT if s in METALS else OTHER_DEFAULT)))

    prims = []
    for i in keep:
        prims.append(dict(kind="atom", z=X[i, 2], xy=X[i, :2].copy(), r=rad(i), rgb=col(i), el=symbols[i]))
    for i, j in bonds:
        if i not in kset or j not in kset:
            continue
        d = X[j] - X[i]
        L = np.linalg.norm(d)
        if L < 1e-6:
            continue
        u = d / L
        metal = symbols[i] in METALS or symbols[j] in METALS
        rs = st["metal_bond_radius"] if metal else st["stick_radius"]
        a = X[i] + u * np.sqrt(max(rad(i) ** 2 - rs ** 2, 0.0))
        b = X[j] - u * np.sqrt(max(rad(j) ** 2 - rs ** 2, 0.0))
        if np.dot(b - a, u) <= 0:
            continue
        mid = (a + b) / 2
        for p0, p1, k in ((a, mid, i), (mid, b, j)):
            prims.append(dict(kind="bond", z=(p0[2] + p1[2]) / 2, p0=p0[:2].copy(), p1=p1[:2].copy(), w=rs,
                              rgb=col(k)))
    prims.sort(key=lambda p: p["z"])
    ext = [np.inf, -np.inf, np.inf, -np.inf]
    for p in prims:
        if p["kind"] == "atom":
            ext = [min(ext[0], p["xy"][0] - p["r"]), max(ext[1], p["xy"][0] + p["r"]),
                   min(ext[2], p["xy"][1] - p["r"]), max(ext[3], p["xy"][1] + p["r"])]
    zs = [p["z"] for p in prims] or [0.0]
    # highlighted atoms get a translucent red halo (vdW x halo_scale), as in the ray-traced renderer
    halo = [(X[i, :2].copy(), VDW.get(symbols[i], 1.8) * st["halo_scale"]) for i in sorted(hl) if i in kset]
    # second marking (30.11.2026, Fig. 3a): style halo2_atoms = further deviations of the same frame, drawn
    # in halo2_colour, never on an atom of the first marking
    halo2 = [(X[i, :2].copy(), VDW.get(symbols[i], 1.8) * st["halo_scale"])
             for i in sorted(set(int(a) for a in (st.get("halo2_atoms") or [])) - set(hl)) if i in kset]
    return dict(prims=prims, extent=tuple(ext), zrange=(min(zs), max(zs)), style=st, halo=halo, halo2=halo2)


def draw_vector_scene(ax, scene, origin, scale, zorder=5):
    """Draw a :func:`vector_scene` into ``ax`` as matplotlib patches (fully vector in PDF/SVG).

    ``origin`` = data coordinates of the scene's lower-left extent corner, ``scale`` = data
    units per angstrom.  Atoms: disc with a thin darker outline and a vector 'radial gradient'
    (a few off-centre, progressively lighter discs towards the light at the upper left).  Bonds:
    flat polygons with dark outlines along both sides and a lighter stripe (cylinder look).
    Depth cue: primitives far behind are mixed slightly towards white."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Circle, Polygon
    st = scene["style"]
    x0, _, y0, _ = scene["extent"]
    zmin, zmax = scene["zrange"]
    fog = float(st.get("vec_fog", 0.18))
    olw = float(st.get("vec_outline_pt", 0.22))
    white, black = (1.0, 1.0, 1.0), (0.0, 0.0, 0.0)
    light = np.array([-0.38, 0.42])                 # highlight offset (fraction of r), upper left

    def T(v):
        return (np.asarray(v) - [x0, y0]) * scale + np.asarray(origin)

    patches = []
    if st.get("vec_shading", "cartoon") == "smooth":
        _smooth_patches(scene, T, scale, patches)
        pc = PatchCollection(patches, match_original=True, zorder=zorder)
        ax.add_collection(pc)
        _draw_halos(ax, scene, T, scale, zorder)
        return pc
    for p in scene["prims"]:
        f = fog * (zmax - p["z"]) / (zmax - zmin) if zmax > zmin else 0.0
        base = _mix(p["rgb"], white, f)
        edge = _mix(_mix(p["rgb"], black, 0.62), white, f) if p["rgb"] != white else _mix((0.25,) * 3, white, f)
        if p["kind"] == "atom":
            c, r = T(p["xy"]), p["r"] * scale
            patches.append(Circle(c, r, fc=base, ec=edge, lw=olw))
            for k, (fr, fm) in enumerate(((0.78, 0.10), (0.58, 0.22), (0.40, 0.36), (0.23, 0.52), (0.11, 0.70))):
                off = light * r * (1 - fr) * 0.95
                patches.append(Circle(c + off, r * fr, fc=_mix(base, white, fm), ec="none", lw=0))
        else:
            a, b = T(p["p0"]), T(p["p1"])
            d = b - a
            L = np.linalg.norm(d)
            if L < 1e-9:
                continue
            n = np.array([-d[1], d[0]]) / L
            w = p["w"] * scale
            patches.append(Polygon([a + n * w, b + n * w, b - n * w, a - n * w], closed=True, fc=base, ec="none",
                                   lw=0))
            sgn = 1.0 if n @ light >= 0 else -1.0     # stripe on the lit side
            c0, c1 = a + sgn * n * w * 0.30, b + sgn * n * w * 0.30
            patches.append(Polygon([c0 + n * w * 0.28, c1 + n * w * 0.28, c1 - n * w * 0.28, c0 - n * w * 0.28],
                                   closed=True, fc=_mix(base, white, 0.40), ec="none", lw=0))
            for s_ in (1, -1):
                patches.append(Polygon([a + s_ * n * w, b + s_ * n * w], closed=False, fill=False, ec=edge, lw=olw))
    pc = PatchCollection(patches, match_original=True, zorder=zorder)
    ax.add_collection(pc)
    _draw_halos(ax, scene, T, scale, zorder)
    return pc


def _draw_halos(ax, scene, T, scale, zorder):
    """Defect marker: ONE pale red cloud around the highlighted atoms, drawn behind the molecule.
    The discs are opaque in a pre-mixed pale colour, so where they overlap the cloud keeps one
    uniform tone (no darker overlaps of stacked translucent spheres); the atoms stay on top."""
    from matplotlib.patches import Circle
    st = scene["style"]
    pale = _mix(tuple(hex2rgb(st.get("defect_colour", "#E8112D"))), (1.0, 1.0, 1.0),
                float(st.get("halo_transparency", 0.55)))
    # optional (30.11.2026, Fig. 3a): a red rim round each halo disc (style halo_edge_lw > 0) and a dashed red
    # line between the two atoms of a pair finding (scene['pair_dash'] = [(xy_i, xy_j)], drawn above the atoms)
    edge = float(st.get("halo_edge_lw", 0.0))
    red = tuple(hex2rgb(st.get("defect_colour", "#E8112D")))
    amber = tuple(hex2rgb(st.get("halo2_colour", "#E8890C")))
    pale2 = _mix(amber, (1.0, 1.0, 1.0), float(st.get("halo_transparency", 0.55)))
    for xy, r in scene.get("halo2") or []:
        ax.add_patch(Circle(T(xy), r * scale * float(st.get("halo_factor", 1.15)), fc=pale2,
                            ec=amber if edge > 0 else "none", lw=edge, ls=(0, (1.5, 1.0)) if edge > 0 else "solid",
                            zorder=zorder - 0.02))
    for xy, r in scene.get("halo") or []:
        ax.add_patch(Circle(T(xy), r * scale * float(st.get("halo_factor", 1.15)), fc=pale,
                            ec=red if edge > 0 else "none", lw=edge, zorder=zorder - 0.01))
    for a, b in scene.get("pair_dash") or []:
        pa, pb = T(a), T(b)
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], ls=(0, (2.0, 1.4)), color=red, lw=max(edge, 0.6) * 1.2,
                solid_capstyle="round", zorder=zorder + 50)
    for a, b in scene.get("guide_dash") or []:          # a plane seen edge-on (grey, dashed; as Fig. 7)
        pa, pb = T(a), T(b)
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], ls=(0, (2.0, 1.4)), color=(0.25, 0.25, 0.25), lw=0.6,
                solid_capstyle="round", zorder=zorder + 49)


def _smooth_patches(scene, T, scale, patches):
    """Smooth vector shading (style ``vec_shading: smooth``; Avogadro-like, no outlines).

    Atoms: a Lambert-shaded sphere approximated by ``vec_atom_steps`` concentric discs whose
    centres move towards the light (upper left) as they shrink; colour ramp shadow -> base ->
    a small soft specular spot.  Bonds: ``vec_bond_stripes`` parallel stripes across the stick
    width, each shaded by the cylinder normal under the same light (dark rim, light band off
    centre), coloured half-and-half by atom.  Depth cue: far primitives mixed slightly to white.
    Everything stays vector (matplotlib patches)."""
    from matplotlib.patches import Circle, Polygon
    st = scene["style"]
    zmin, zmax = scene["zrange"]
    fog = float(st.get("vec_fog", 0.10))
    n_at = int(st.get("vec_atom_steps", 28))
    n_bd = int(st.get("vec_bond_stripes", 11))
    amb = float(st.get("vec_ambient", 0.42))            # shadow side = base x ambient-ish
    spec = float(st.get("vec_specular", 0.45))          # strength of the soft highlight
    white, black = (1.0, 1.0, 1.0), (0.0, 0.0, 0.0)
    L3 = np.array([-0.45, 0.55, 0.70])
    L3 /= np.linalg.norm(L3)
    light2 = L3[:2] / np.linalg.norm(L3[:2])

    def shade(rgb, lam, hi):
        """rgb lit with Lambert term lam (0..1) and highlight hi (0..1)."""
        c = _mix(rgb, black, (1 - amb) * (1 - lam) * 0.85)
        return _mix(c, white, spec * hi)

    for p in scene["prims"]:
        f = fog * (zmax - p["z"]) / (zmax - zmin) if zmax > zmin else 0.0
        base = p["rgb"]
        if p["kind"] == "atom":
            c, r = T(p["xy"]), p["r"] * scale
            peak = L3[:2] * r * 0.62                       # where the sphere normal meets the light
            for k in range(n_at):
                t = k / n_at                               # 0 = full disc (rim), -> 1 = brightest spot
                rr = r * (1 - t)
                off = peak * t
                lam = np.sqrt(max(0.0, 1 - (1 - t) ** 2)) * 0.55 + 0.45 * t   # rim dark, centre lit
                hi = max(0.0, (t - 0.62) / 0.38) ** 2
                patches.append(Circle(c + off, rr, fc=_mix(shade(base, lam, hi), white, f), ec="none", lw=0))
        else:
            a, b = T(p["p0"]), T(p["p1"])
            d = b - a
            Ln = np.linalg.norm(d)
            if Ln < 1e-9:
                continue
            n = np.array([-d[1], d[0]]) / Ln
            w = p["w"] * scale
            lx = float(n @ light2) * np.linalg.norm(L3[:2])   # light component across the stick
            lz = L3[2]
            edges = np.linspace(-1, 1, n_bd + 1)
            for k in range(n_bd):
                s0, s1 = edges[k], edges[k + 1]
                sm = (s0 + s1) / 2
                nz = np.sqrt(max(0.0, 1 - sm * sm))
                lam = max(0.0, sm * lx + nz * lz)
                hi = max(0.0, (lam - 0.75) / 0.25) ** 2
                col = _mix(shade(base, lam, hi), white, f)
                e0, e1 = s0 - 0.04, s1 + 0.04               # slight overlap: no hairline seams
                patches.append(Polygon([a + n * w * e0, b + n * w * e0, b + n * w * e1, a + n * w * e1],
                                       closed=True, fc=col, ec="none", lw=0))
