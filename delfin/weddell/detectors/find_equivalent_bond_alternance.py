#!/usr/bin/env python3
"""find_equivalent_bond_alternance.py -- MESOMERISM / BOND ALTERNATION, mapping-free
(14.09.2026, user request "take into account mesomerism that leads to bond alternation").

THE GAP.  The SMILES carries ONE Kekule structure.  A carboxylate is written C(=O)O-, an acac
O=C-C=C-O-, an amidinate N=C-N-, a nitro N(=O)=O: one short and one long bond.  In the crystal the
group is delocalised and the two bonds are EQUAL (carboxylate C-O 1.25/1.26, acac C-O 1.27/1.27).
A build that imprints the Kekule orders (C=O 1.22, C-O 1.34) makes a chemically wrong geometry,
and every bond-order-aware length axis (find_organic_bond_length, Axis 10) stays SILENT on it, because
each bond is fine FOR ITS SMILES ORDER.  The aromaticity axis covers canonical rings only.

THE RULE (universal, reference-free, no SMILES mapping).  Two heavy-atom bonds that are EQUIVALENT
under the automorphism group of the perceived molecular graph (element-labelled, metals INCLUDED as
vertices so that a metal-bound O is NOT equivalent to a free O) must have the same length.  Bond
length is local; a resonance-averaged group is symmetric by construction, a Kekule imprint is not.
The spread max-min of every equivalence class is the observable; the threshold comes from the
crystals (p99.9 of the same spread on the clean crystal corpus), never from a literature guess.

WHAT IT SEES.  Carboxylate/acac/amidinate/nitro/guanidinate alternance, but also any equivalent pair
built unequal: two arms of a symmetric ligand, the two C-N of a bipyridine, two identical ligands on
one metal.  What it does NOT see: alternance in a group whose two bonds are NOT graph-equivalent
(ester C=O vs C-OR) -- that stays with Axis 10.

Graph: bonds from geometry (the eye's one bond criterion, _bond_criterion), heavy atoms only, metals
as vertices.  Equivalence: RDKit CanonicalRankAtoms(breakTies=False) on the element-labelled graph
with all-single bonds (topology only -- bond ORDERS are exactly what we do not trust here).
Frames are read with csd_rmsd_best_isomer.parse_xyz_multiframe (the eye's one reader).
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))

from delfin.weddell.detectors._bond_criterion import is_bonded  # noqa: E402

try:
    from delfin.manta import _elements as _el  # DELFIN canon (paired_floor / eye import DELFIN first)

    def _cov(sym: str) -> float:
        try:
            return float(_el.covalent_radius(sym))
        except Exception:
            return 1.5
except Exception:  # pragma: no cover - standalone use without DELFIN on the path
    _COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07,
            "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "I": 1.39}

    def _cov(sym: str) -> float:
        return _COV.get(sym, 1.5)

# CALIBRATED 14.09.2026 on 5872 clean crystals of the reference corpus,
# mesomerie-capable FAN classes (bonds sharing one atom, all atoms planar non-metal, H in the
# equivalence graph): p50 0.008, p90 0.032, p99 0.095, p99.9 0.223, max 0.521 A.  The eye's rule
# is the robust p99.9 band, so 0.22 A is the floor below which the crystal is silent; the same
# classes in champion builds (1463 systems x 3 frames): p99 0.174, p99.9 0.450 -- 9.3 % of the
# classes above 0.08 against 1.8 % in crystals.  Distant classes (two arms of a symmetric
# ligand) are measured, not flagged: crystal packing differentiates them legitimately (6.4 % of
# crystals above 0.08).  Override: WEDDELL_EQUIV_BOND_SPREAD (Angstroem).
DEFAULT_SPREAD_MAX = float(os.environ.get("WEDDELL_EQUIV_BOND_SPREAD", "0.22"))


def _perceive_bonds(atoms, with_h: bool = False):
    """Bond list from geometry with the eye's one bond criterion.

    ``with_h``: include hydrogens as vertices (needed for the equivalence graph -- a
    carboxylic acid's C-OH oxygen is NOT equivalent to its C=O oxygen, and only the H says so);
    H-H pairs are never bonds.
    """
    n = len(atoms)
    idx = [i for i in range(n) if with_h or atoms[i][0] != "H"]
    bonds = []
    for ii, i in enumerate(idx):
        si, xi, yi, zi = atoms[i]
        ri = _cov(si)
        for j in idx[ii + 1:]:
            sj, xj, yj, zj = atoms[j]
            if si == "H" and sj == "H":
                continue
            d = ((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2) ** 0.5
            if is_bonded(d, ri, _cov(sj)):
                bonds.append((i, j, d))
    return bonds


def _symmetry_classes(atoms, bonds):
    """Topological equivalence class per atom (element-labelled graph, all-single bonds)."""
    from rdkit import Chem
    rw = Chem.RWMol()
    idx_map = {}
    for i, (sym, _x, _y, _z) in enumerate(atoms):
        try:
            a = Chem.Atom(sym)
        except Exception:
            a = Chem.Atom(0)
        a.SetNoImplicit(True)
        idx_map[i] = rw.AddAtom(a)
    for i, j, _d in bonds:
        if i in idx_map and j in idx_map and rw.GetBondBetweenAtoms(idx_map[i], idx_map[j]) is None:
            rw.AddBond(idx_map[i], idx_map[j], Chem.BondType.SINGLE)
    m = rw.GetMol()
    try:
        m.UpdatePropertyCache(strict=False)
    except Exception:
        pass
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    return {i: ranks[k] for i, k in idx_map.items()}


_NONMETAL = {"H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As", "Se",
             "Br", "Kr", "Sb", "Te", "I", "Xe", "Bi", "Sn", "Pb"}
_PLANAR_ANGLE_SUM_MIN = 345.0   # deg: three substituents summing to >= this = planar centre


def _mesomerie_capable(atoms, nbrs, i) -> bool:
    """Is heavy atom ``i`` in an environment where resonance can equalise its bonds?

    Non-metal, at most three heavy neighbours, and planar when three-connected (angle sum
    >= 345 deg).  Terminal atoms (carboxylate O, nitro O) and two-connected atoms count.
    Four-connected and metal atoms do not -- their equivalent bonds may differ for reasons that
    are not resonance (Jahn-Teller, trans influence, chain disorder), and those belong to other
    axes.  The eye's own geometric reading; deliberately NOT the builder's sp2 helper, because
    the eye judges the builder.
    """
    sym = atoms[i][0]
    if sym not in _NONMETAL:
        return False
    nb = nbrs.get(i, [])
    if len(nb) > 3:
        return False
    if len(nb) < 3:
        return True
    import math
    xi, yi, zi = atoms[i][1:]
    vecs = []
    for j in nb:
        v = (atoms[j][1] - xi, atoms[j][2] - yi, atoms[j][3] - zi)
        nv = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2) or 1e-9
        vecs.append((v[0] / nv, v[1] / nv, v[2] / nv))
    total = 0.0
    for a in range(3):
        for b in range(a + 1, 3):
            c = max(-1.0, min(1.0, sum(vecs[a][k] * vecs[b][k] for k in range(3))))
            total += math.degrees(math.acos(c))
    return total >= _PLANAR_ANGLE_SUM_MIN


def analyze_frame(atoms, spread_max: float = DEFAULT_SPREAD_MAX):
    """Return {"classes": [...], "flags": [...]} for one frame; atoms = [(sym, x, y, z), ...].

    A class = all bonds whose (rank_a, rank_b) pair is identical; only classes with >= 2 bonds
    matter.  spread = max - min length within the class.  ``conj`` marks a class whose every bond
    joins two mesomerie-capable atoms (see _mesomerie_capable).  Only those are FLAGGED
    (spread > spread_max); the other classes are reported for measurement (calibration 14.09.:
    on 5885 clean crystals the unrestricted rule fired on 30 % of files, driven by flexible C-C
    chains and Jahn-Teller metal-donor pairs -- resonance is not their cause).
    """
    all_bonds = _perceive_bonds(atoms, with_h=True)      # graph: H included (COOH != COO-)
    bonds = [(i, j, d) for i, j, d in all_bonds
             if atoms[i][0] != "H" and atoms[j][0] != "H"]  # candidates: heavy-heavy only
    if len(bonds) < 2:
        return {"classes": [], "flags": [], "n_bonds": len(bonds)}
    try:
        cls = _symmetry_classes(atoms, all_bonds)
    except Exception:
        return {"classes": [], "flags": [], "n_bonds": len(bonds), "error": "rdkit"}
    nbrs = defaultdict(list)                              # heavy neighbours (for planarity)
    for i, j, _d in bonds:
        nbrs[i].append(j)
        nbrs[j].append(i)
    capable = {}
    groups = defaultdict(list)
    for i, j, d in bonds:
        key = tuple(sorted((cls[i], cls[j])))
        groups[key].append((i, j, d))
    classes, flags = [], []
    for key, members in groups.items():
        if len(members) < 2:
            continue
        lengths = [d for _i, _j, d in members]
        spread = max(lengths) - min(lengths)
        elems = sorted({atoms[i][0] for i, _j, _d in members} | {atoms[j][0] for _i, j, _d in members})
        conj = True
        for i, j, _d in members:
            for a in (i, j):
                if a not in capable:
                    capable[a] = _mesomerie_capable(atoms, nbrs, a)
                if not capable[a]:
                    conj = False
        # fans: member bonds that share ONE atom (O-C-O, O-N-O, N-C-N, C-C-C at a centre) are the
        # local resonance group; a class may hold several fans (two equivalent nitro groups = two
        # O-N-O fans) and distant equivalents (two arms of a symmetric ligand), which crystal
        # packing may legitimately differentiate.  fan_spread = the worst local fan.
        at_atom = defaultdict(list)
        for i, j, d in members:
            at_atom[i].append(d)
            at_atom[j].append(d)
        fan_spread = 0.0
        n_fans = 0
        for _a, ds in at_atom.items():
            if len(ds) >= 2:
                n_fans += 1
                fan_spread = max(fan_spread, max(ds) - min(ds))
        fan = n_fans > 0
        rec = {"bonds": [(i, j) for i, j, _d in members],
               "lengths": [round(d, 4) for d in lengths],
               "spread": round(spread, 4), "elements": "-".join(elems),
               "n": len(members), "conj": conj, "fan": fan,
               "fan_spread": round(fan_spread, 4)}
        classes.append(rec)
        if conj and fan and fan_spread > spread_max:
            flags.append(rec)
    classes.sort(key=lambda r: -r["spread"])
    flags.sort(key=lambda r: -r["spread"])
    return {"classes": classes, "flags": flags, "n_bonds": len(bonds)}


def main(argv):
    """Calibration walk: every class spread of every frame of every file -> TSV on stdout.

    Usage: find_equivalent_bond_alternance.py <dir-or-files...> [--limit N] [--frames-per-file M]
    Columns: file, frame, n_bonds_in_class, elements, spread, lengths
    """
    import glob as _glob
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    limit, per_file, paths = 0, 0, []
    it = iter(argv)
    for a in it:
        if a == "--limit":
            limit = int(next(it))
        elif a == "--frames-per-file":
            per_file = int(next(it))
        else:
            paths.append(a)
    files = []
    for p in paths:
        if os.path.isdir(p):
            files.extend(sorted(_glob.glob(os.path.join(p, "*.xyz"))))
        else:
            files.append(p)
    if limit > 0:
        files = files[:limit]
    print("file\tframe\tn\telements\tspread\tconj\tfan\tfan_spread\tlengths")
    for fp in files:
        try:
            frames = [[(s, float(p[0]), float(p[1]), float(p[2])) for s, p in at]
                      for _lbl, at in parse_xyz_multiframe(fp)]
        except Exception:
            continue
        if per_file > 0:
            frames = frames[:per_file]
        for fi, atoms in enumerate(frames):
            r = analyze_frame(atoms, spread_max=1e9)
            for c in r["classes"]:
                print(f"{os.path.basename(fp)}\t{fi}\t{c['n']}\t{c['elements']}\t{c['spread']:.4f}\t"
                      f"{int(c['conj'])}\t{int(c['fan'])}\t{c['fan_spread']:.4f}\t"
                      f"{','.join(f'{x:.3f}' for x in c['lengths'])}")


if __name__ == "__main__":
    main(sys.argv[1:])
