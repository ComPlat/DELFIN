"""SMILES-topology-per-frame match — the reference axis the user asked for
(2026-07-07): "from the SMILES we can derive the topology / the shape that the
system MUST have ... we have MolBar, xyz2smiles ... everything you can see
and can localise in the SMILES, and where the defect in the construction lies".

From the input SMILES we know the CORRECT connectivity: every heavy atom's set of
heavy neighbours (a nitrate N has {O,O,O}; an acetate CH3-C has {C}; an ether O has
{C,C}).  For each built frame we perceive the ACTUAL heavy-atom connectivity from
geometry and compare, ORDER-INVARIANTLY (multiset of per-element neighbour-
environments), so a broken group shows up as an atom whose neighbour set does not
match anything the SMILES expects for that element — LOCALISED to that atom.

Catches, universally + license-clean (RDKit SMILES parse + geometric bonds, no
CCDC): a broken NO3 (N {O,O} instead of {O,O,O}), a detached substituent (missing a
neighbour), a collapsed/fused contact (an extra neighbour), any topology-breaking
construction defect.  Heavy-only (X-ray/constructed H handled elsewhere; H bond
perception is noisy).  Metals are excluded from BOTH sides (coordination number is
judged by the CShM/coord axis, not here).
"""
from collections import Counter, defaultdict
from typing import List, Dict, Sequence

try:
    import numpy as _np
except Exception:                                     # pragma: no cover
    _np = None
try:
    from rdkit import Chem
    _RDKIT = True
except Exception:                                     # pragma: no cover
    _RDKIT = False

from delfin.weddell.detectors import whole_system_anomaly as _W  # _is_metal + bd._geometric_bonds (license-clean)

_METAL = _W._is_metal


_SECONDARY = set("S Se Te P As Sb Bi Br I Si Ge Sn Pb".split())


def _secondary_on():
    import os
    return os.environ.get("DELFIN_EYE_TOPOLOGY_SECONDARY", "0") == "1"


def _is_secondary_contact(syms, P, i, k):
    """A perceived heavy-heavy contact that is a SECONDARY bond, not topology (17.09.2026, crystal floor
    #456: Se...Se 2.9-3.1, Te...O 2.6-2.9, Te...I, As...As, Si...Si on 112 of 4365 clean crystals): at
    least one heavy p-block partner and a distance clearly beyond a covalent bond (> 1.12 x ideal)."""
    if syms[i] not in _SECONDARY and syms[k] not in _SECONDARY:
        return False
    try:
        ideal = float(_W.bd._ideal_bond(syms[i], syms[k]))
    except Exception:
        return False
    if ideal <= 0:
        return False
    d = float(_np.linalg.norm(_np.asarray(P[i], float) - _np.asarray(P[k], float)))
    return d > 1.12 * ideal


def _long_partners(syms, P, adj, i):
    """Heavy non-metal atoms k with a heavy p-block partner (i or k) that sit BEYOND the perception cut
    but within 1.5 x ideal: the long hypervalent / secondary bonds the SMILES may write as bonds
    (Te-N 2.3-2.6, Te-Br 2.7-2.9, I...N).  Mirror of _is_secondary_contact for the MISSING side."""
    out = []
    pi = _np.asarray(P[i], float)
    for k in range(len(syms)):
        if k == i or k in adj[i] or syms[k] == "H" or _METAL(syms[k]):
            continue
        if syms[i] not in _SECONDARY and syms[k] not in _SECONDARY:
            continue
        try:
            ideal = float(_W.bd._ideal_bond(syms[i], syms[k]))
        except Exception:
            continue
        if ideal <= 0:
            continue
        d = float(_np.linalg.norm(pi - _np.asarray(P[k], float)))
        if d <= 1.5 * ideal:
            out.append(k)
    return out


def _expected_env(smiles: str):
    """element -> Counter of expected heavy-neighbour multisets (tuples), from SMILES."""
    if not _RDKIT:
        return None
    m = None
    for sz in (True, False):
        try:
            m = Chem.MolFromSmiles(smiles, sanitize=sz)
            if m is not None:
                break
        except Exception:
            m = None
    if m is None:
        return None
    exp = defaultdict(Counter)
    for a in m.GetAtoms():
        el = a.GetSymbol()
        if el == "H" or _METAL(el):
            continue
        nb = tuple(sorted(nbr.GetSymbol() for nbr in a.GetNeighbors()
                          if nbr.GetSymbol() != "H" and not _METAL(nbr.GetSymbol())))
        exp[el][nb] += 1
    return exp


def topology_match_violations(syms: Sequence[str], P, smiles: str) -> List[Dict]:
    """Per-frame heavy-atom neighbour-environment mismatch vs the SMILES.  Returns
    localised violations [{atom, element, actual, note, severity}], or [] if the
    topology matches (or inputs are unusable)."""
    if _np is None or not _RDKIT or not smiles:
        return []
    exp = _expected_env(smiles)
    if not exp:
        return []
    try:
        bonds = _W.bd._geometric_bonds_frame(list(syms), _np.asarray(P))
    except Exception:
        return []
    adj = defaultdict(list)
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    # actual per-atom heavy env, grouped by element (skip H + metals)
    actual = defaultdict(list)   # element -> list of (atom_idx, env_tuple)
    _sec = _secondary_on()
    n = len(syms)
    for i in range(n):
        el = syms[i]
        if el == "H" or _METAL(el):
            continue
        nbh_all = [k for k in adj[i] if syms[k] != "H" and not _METAL(syms[k])]
        env = tuple(sorted(syms[k] for k in nbh_all))
        # 17.09. (#456, DELFIN_EYE_TOPOLOGY_SECONDARY): the SMILES decides what a long heavy p-block
        # contact is.  Per atom, in this order: the perceived env if the SMILES knows it; else the env
        # WITHOUT secondary contacts (> 1.12 x ideal: Se...Se, Te...O on clean crystals); else the env
        # COMPLETED by long partners (<= 1.5 x ideal: Te-N, Te-Br written as bonds).  Deterministic per
        # atom -- no greedy-order artefact (one crystal: a stretched C-Br dropped as "secondary" pushed a
        # sound [CC] carbon out of its slot).
        if _sec and el in exp and env not in exp[el]:
            _short = tuple(sorted(syms[k] for k in nbh_all if not _is_secondary_contact(syms, P, i, k)))
            if _short in exp[el]:
                env = _short
            else:
                _ext = tuple(sorted(list(env) + [syms[k] for k in _long_partners(syms, P, adj, i)]))
                if _ext in exp[el]:
                    env = _ext
        actual[el].append((i, env))
    viol = []
    for el, items in actual.items():
        avail = Counter(exp.get(el, {}))
        # greedily match each frame atom's env to an expected env of the same element
        unmatched = []
        for idx, env in items:
            if avail.get(env, 0) > 0:
                avail[env] -= 1
            else:
                unmatched.append((idx, env))
        # what the SMILES still expects for this element but the frame did not supply
        leftover = [e for e, c in avail.items() for _ in range(c) if c > 0]
        for idx, env in unmatched:
            # localise: how does this atom's env differ from the nearest expected one?
            near = min(exp.get(el, {}).keys(), key=lambda e: _envdist(env, e),
                       default=None) if exp.get(el) else None
            sev = 4.0 + 2.0 * _envdist(env, near) if near is not None else 5.0
            viol.append({
                "type": "smiles_topology",
                "atom": idx, "element": el,
                "actual": "".join(env) or "(none)",
                "expected": ("".join(near) if near else "?"),
                "note": f"{el}{idx} heavy-neighbours [{''.join(env) or '-'}] "
                        f"!= SMILES [{''.join(near) if near else '?'}]",
                "severity": round(min(8.0, sev), 3),
            })
    return viol


def _envdist(a, b):
    if b is None:
        return 3
    ca, cb = Counter(a), Counter(b)
    return sum((ca - cb).values()) + sum((cb - ca).values())
