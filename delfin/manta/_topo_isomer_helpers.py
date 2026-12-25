"""Leaf helpers of the topological isomer generator: the one-substituent lone-pair sibling gate and the output-only diagnostic traces (LEGCONF, ONESUB, U5V) of the legacy topology path.

Moved verbatim from delfin/manta/topo_isomers.py (topo_isomers split, 2026-12);
every statement is the original text, only the imports below are new.
delfin.manta.topo_isomers re-exports every name defined here.
"""
from __future__ import annotations

import math
import os

from delfin.manta.ligand_placement import (
    _one_sub_lp_scope,
)
from delfin.manta.ml_tables import (
    _METAL_SET,
)


def _one_sub_lp_has_seat(mol, donor_indices) -> bool:
    """DELFIN_FFFREE_ORIENT_ONE_SUB_LP: True if one of ``donor_indices`` is a one-substituent donor in
    the seating's scope (ligand_placement._one_sub_lp_scope) on a MONODENTATE ligand -- the only
    fragments the lone-pair seat moves.  Graph only."""
    try:
        dset = set(int(d) for d in donor_indices)
        for d in dset:
            if _one_sub_lp_scope(mol, d) is None:
                continue
            seen, stack = {d}, [d]
            while stack:
                a = stack.pop()
                for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                    j = nb.GetIdx()
                    if j not in seen and nb.GetSymbol() not in _METAL_SET:
                        seen.add(j)
                        stack.append(j)
            if len(seen & dset) == 1:
                return True
    except Exception:
        return False
    return False


_ONE_SUB_LP_GATE_CATS = ("pi", "mpl", "hyb", "con", "bnd")


def _one_sub_lp_sibling_keeps(sib, par) -> bool:
    """DELFIN_FFFREE_ORIENT_ONE_SUB_LP: an additive lone-pair-seated sibling enters only if, per geometry
    class, it has no more units beyond the class p99 than its own primary (pi, mpl, hyb, con, bnd) and
    fewer in dang -- else it adds nothing a crystal would recognise, or a new defect.  ``sib`` / ``par``
    are frame_realism.category_excess_counts dicts; None (not measurable) -> dropped."""
    if not sib or not par:
        return False
    if any(sib.get(c, 0) > par.get(c, 0) for c in _ONE_SUB_LP_GATE_CATS):
        return False
    return sib.get("dang", 0) < par.get("dang", 0)


def _one_sub_trace(tag: str, xyz, mol, extra: str = "") -> None:
    """DELFIN_ONE_SUB_TRACE output (see _legconf_trace): ``M<i>-D<j>-X<k>:<angle>/<D-X length>`` for
    every donor bonded to exactly one metal and one non-metal atom."""
    try:
        if hasattr(xyz, "GetAtomPosition"):
            P = [tuple(xyz.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        else:
            P = [tuple(float(v) for v in _ln.split()[1:4])
                 for _ln in str(xyz).strip().splitlines() if len(_ln.split()) >= 4]
        if len(P) != mol.GetNumAtoms():
            os.write(2, ("[ONESUB] %s %s natoms-mismatch\n" % (tag, extra)).encode())
            return
        out = []
        for d in mol.GetAtoms():
            if d.GetSymbol() in _METAL_SET or d.GetAtomicNum() <= 1:
                continue
            ms = [n for n in d.GetNeighbors() if n.GetSymbol() in _METAL_SET]
            xs = [n for n in d.GetNeighbors() if n.GetSymbol() not in _METAL_SET]
            if len(ms) != 1 or len(xs) != 1:
                continue
            m, x, di = ms[0].GetIdx(), xs[0].GetIdx(), d.GetIdx()
            u = [P[m][k] - P[di][k] for k in range(3)]
            v = [P[x][k] - P[di][k] for k in range(3)]
            nu, nv = math.dist(P[m], P[di]), math.dist(P[x], P[di])
            if nu < 1e-6 or nv < 1e-6:
                continue
            cs = max(-1.0, min(1.0, sum(a * b for a, b in zip(u, v)) / (nu * nv)))
            out.append("%s%d-%s%d-%s%d:%.0f/%.3f" % (ms[0].GetSymbol(), m, d.GetSymbol(), di,
                                                     xs[0].GetSymbol(), x, math.degrees(math.acos(cs)), nv))
        os.write(2, ("[ONESUB] %s %s %s\n" % (tag, extra, " ".join(out))).encode())
    except Exception as _os_exc:
        os.write(2, ("[ONESUB] %s trace-failed %s\n" % (tag, str(_os_exc)[:60])).encode())


def _legconf_trace(tag: str, xyz, mol, extra: str = "") -> None:
    """DELFIN_LEGCONF_TRACE=1 (default off, output only): the worst ligand bond of one legacy topology
    frame at one stage of the pipeline (template conformer, pre-UFF placement, raw UFF, flattened,
    kept).  Reads the SMILES graph (``mol``) -- bond ratio = distance / (rcov_i + rcov_j) over every
    non-metal bond, the longest X-H, and the count of bonds below 0.85 x rcov or X-H above 1.20 A.
    ``xyz`` is a DELFIN xyz string (atom order of ``mol``) or an RDKit conformer.

    DELFIN_ONE_SUB_TRACE=1 (default off, output only, independent switch): one ``[ONESUB]`` line per
    call with M-D-X angle (deg) / D-X length (A) of every monodentate one-substituent donor, to name
    the stage that bends, straightens or stretches a seated donor (DELFIN_FFFREE_ORIENT_ONE_SUB_LP)."""
    if os.environ.get("DELFIN_ONE_SUB_TRACE", "0") == "1":
        _one_sub_trace(tag, xyz, mol, extra)
    if os.environ.get("DELFIN_LEGCONF_TRACE", "0") != "1":
        return
    try:
        from rdkit import Chem as _lc_Chem
        _pt = _lc_Chem.GetPeriodicTable()
        if hasattr(xyz, "GetAtomPosition"):
            P = [tuple(xyz.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        else:
            P = []
            for _ln in str(xyz).strip().splitlines():
                _p = _ln.split()
                if len(_p) >= 4:
                    P.append((float(_p[1]), float(_p[2]), float(_p[3])))
        if len(P) != mol.GetNumAtoms():
            os.write(2, ("[LEGCONF] %s natoms-mismatch %d/%d %s\n"
                         % (tag, len(P), mol.GetNumAtoms(), extra)).encode())
            return
        worst, wtxt, xh, xtxt, n_short, n_xh = 9.0, "-", 0.0, "-", 0, 0
        for b in mol.GetBonds():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            s1, s2 = a1.GetSymbol(), a2.GetSymbol()
            if s1 in _METAL_SET or s2 in _METAL_SET:
                continue
            i, j = a1.GetIdx(), a2.GetIdx()
            d = math.dist(P[i], P[j])
            if s1 == "H" or s2 == "H":
                if d > xh:
                    xh, xtxt = d, "%s%d-%s%d" % (s1, i, s2, j)
                n_xh += int(d > 1.20)
                continue
            r = d / max(1e-6, _pt.GetRcovalent(a1.GetAtomicNum()) + _pt.GetRcovalent(a2.GetAtomicNum()))
            n_short += int(r < 0.85)
            if r < worst:
                worst, wtxt = r, "%s%d-%s%d:%.3f" % (s1, i, s2, j, d)
        os.write(2, ("[LEGCONF] %s bond %s r=%.2f nshort=%d xh %s %.2f nxh=%d %s\n"
                     % (tag, wtxt, worst, n_short, xtxt, xh, n_xh, extra)).encode())
    except Exception as _lc_exc:
        os.write(2, ("[LEGCONF] %s trace-failed %s\n" % (tag, str(_lc_exc)[:60])).encode())


def _legconf_census(tag: str, mol, results) -> None:
    """DELFIN_LEGCONF_TRACE=1 (default off, output only): one line per pipeline stage of the legacy
    post-processing -- frames, frames with a ligand bond below 0.88 x its bond-order-aware reference
    (rcov sum x 1 / 0.87 / 0.78 / 0.91 for single / double / triple / aromatic), frames with X-H above
    1.20 A, frames whose atom count does not match ``mol`` (not assessed)."""
    if os.environ.get("DELFIN_LEGCONF_TRACE", "0") != "1":
        return
    try:
        from rdkit import Chem as _lc_Chem
        _pt = _lc_Chem.GetPeriodicTable()
        _sc = {_lc_Chem.BondType.SINGLE: 1.0, _lc_Chem.BondType.DOUBLE: 0.87,
               _lc_Chem.BondType.TRIPLE: 0.78, _lc_Chem.BondType.AROMATIC: 0.91}
        bonds = []
        for b in mol.GetBonds():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if a1.GetSymbol() in _METAL_SET or a2.GetSymbol() in _METAL_SET:
                continue
            ish = 1 in (a1.GetAtomicNum(), a2.GetAtomicNum())
            ref = (_pt.GetRcovalent(a1.GetAtomicNum()) + _pt.GetRcovalent(a2.GetAtomicNum())) \
                * _sc.get(b.GetBondType(), 1.0)
            bonds.append((a1.GetIdx(), a2.GetIdx(), ish, ref))
        n = nb = nh = nna = 0
        for item in (results or []):
            xyz = item[0] if isinstance(item, (tuple, list)) else item
            P = []
            for _ln in str(xyz).strip().splitlines():
                _p = _ln.split()
                if len(_p) >= 4:
                    P.append((float(_p[1]), float(_p[2]), float(_p[3])))
            n += 1
            if len(P) != mol.GetNumAtoms():
                nna += 1
                continue
            bad_b = bad_h = False
            for i, j, ish, ref in bonds:
                d = math.dist(P[i], P[j])
                if ish:
                    bad_h = bad_h or d > 1.20
                else:
                    bad_b = bad_b or d < 0.88 * ref
            nb += int(bad_b)
            nh += int(bad_h)
        os.write(2, ("[LEGCONF_CENSUS] %s frames=%d bond_short=%d xh_long=%d not_assessed=%d\n"
                     % (tag, n, nb, nh, nna)).encode())
    except Exception as _lc_exc:
        os.write(2, ("[LEGCONF_CENSUS] %s failed %s\n" % (tag, str(_lc_exc)[:60])).encode())


def _u5_vwhy(kind: str, m_sym: str, x_sym: str, x_idx: int, d: float) -> None:
    """DELFIN_U5_TRACE=1 (output only): which metal-sphere test of rule 1 fired, on which atom."""
    if os.environ.get("DELFIN_U5_TRACE", "0") == "1":
        try:
            os.write(2, ("[U5V] rule1 %s %s-%s%d %.2f\n" % (kind, m_sym, x_sym, x_idx, d)).encode())
        except Exception:
            pass


def _u5_vfail(rule: int) -> bool:
    """DELFIN_U5_TRACE=1 (output only): name the rule of _verify_topology_from_graph that rejected a
    frame (its source line in this file at 27.10.2026); always returns False."""
    if os.environ.get("DELFIN_U5_TRACE", "0") == "1":
        try:
            os.write(2, ("[U5V] verify-fail rule L%d\n" % rule).encode())
        except Exception:
            pass
    return False
