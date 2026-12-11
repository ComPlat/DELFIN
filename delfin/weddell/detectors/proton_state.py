#!/usr/bin/env python
"""proton_state.py — PROTONATION-STATE / TAUTOMER / mobile-H anomaly detector.

Closes a PROVEN eye blind spot: a build whose HEAVY-ATOM connectivity is correct
but whose PROTON is missing, added, or sitting on the WRONG heteroatom.  These
defects change charge / oxidation-state / donor character while leaving the heavy
graph untouched, so the whole reference-free + topology battery scores them 0
(demonstrated: a reference amine/carboxylate complex with its coordinating amine N-H deleted -> amido, or that
same H relocated onto the carboxylate O -> COOH + N-; both leave n_hard = 0).

The species this axis separates (all heavy-graph-preserving):
    aqua  <->  hydroxo  <->  oxo           (O:  2H / 1H / 0H)
    carboxylic-acid  <->  carboxylate       (one COO oxygen: 1H / 0H)
    amine  <->  amido                        (N: n / n-1 H)
    imine  <->  enamine                      (N gains an H; alpha-C loses one)
    azole / 2-pyridone / guanidine tautomers (mobile ring N-H / O-H)
    N-oxide, phosphine-oxide protonation, thiol/thiolate, ...

TWO independent layers, both license-clean (RDKit SMILES parse + geometric bonds,
no CCDC):

  (1) SMILES-REFERENCED, per-heteroatom H-count  (tier: topology).
      From the input SMILES every heavy atom's protonation is fixed
      (RDKit GetTotalNumHs).  We count the GEOMETRIC H on each heavy atom of the
      build (H assigned to its nearest heavy atom, within covalent range) and
      compare the H-count *distribution* of every heteroatom ENVIRONMENT CLASS
      (element, its sorted non-metal heavy-neighbour elements, whether it touches
      a metal) to what the SMILES prescribes for that class.  The comparison is a
      MULTISET reconciliation, so it is ORDER-INVARIANT (works on CCDC-ordered and
      DELFIN-ordered files alike) and it does NOT false-fire on chemically
      equivalent atoms — a correctly built -COOH whose two oxygens the writer
      happens to list in the other order still reconciles to {0 H, 1 H} = {0 H,
      1 H}; only a genuine deprotonation ({0 H, 0 H}) or over-protonation is
      flagged, LOCALISED to the offending atom.  When a heteroatom loses an H
      AND another gains one, the detail records the mobile-H tautomer shift.
      A heavy-graph FIDELITY gate (>= 0.90 of the SMILES heavy atoms placed in a
      matching XYZ environment class, same discipline as the md_break /
      bridging_hapticity adapters) plus an H-COMPLETENESS gate (the build must
      carry >= 80% of the SMILES H, so X-ray H-stripped crystals auto-skip) make
      this layer SILENT on clean crystals / unmappable or wrong SMILES.

  (2) REFERENCE-FREE gross-valence floor  (needs NO SMILES).
      Fires only on physically IMPOSSIBLE protonation that no chemistry allows:
      an O carrying >= 3 H, an N whose sigma frame (non-metal neighbours + H)
      exceeds 4, a C with >= 5 H, a terminal halogen with >= 2 H, ...  Metals are
      excluded from the sigma count (mu-oxo / mu-hydroxo bridges and dative donors
      are legitimate), so this floor is silent on the clean-CCDC set yet catches
      gross build errors even when no SMILES is available.

Adapter contract (matches full_verdict.py): proton_state_violations(syms, P,
smiles=None) -> [{type, where, detail, severity, atoms}, ...].

CLI:  cd delfin/weddell/detectors && python proton_state.py <frame.xyz> [smiles]
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    _RDKIT = True
except Exception:                                            # pragma: no cover
    _RDKIT = False

from delfin.weddell.detectors import find_bridging_hapticity as BH  # covalent radii + heavy-graph builder
from delfin.weddell.detectors import whole_system_anomaly as _W  # COMPLETE metal test (d/f/s-block), license-clean

_COV = BH._COV_RADII
_is_metal = _W._is_metal   # includes lanthanides/actinides/s-block (BH.METAL_SET misses them)
_H_R = _COV.get("H", 0.31)

# Heteroatoms whose per-atom H-count encodes a RELIABLE, chemically-meaningful
# protonation / tautomer state.  Restricted to N, O, S: these carry every case the
# axis targets (aqua/hydroxo/oxo, acid/carboxylate, amine/amido, imine/enamine,
# azole/pyridone/guanidine, N-oxide, thiol/thiolate) and their X-H is reliably
# placed.  Heavy metalloids (B/Si/P/As/Se/Sn/Sb/Te) are EXCLUDED — their X-H is
# XRD-unreliable and they are not mobile-H acid/base sites (they false-fire on the
# real-crystal-vs-SMILES comparison; boranes/carboranes especially).
_HETERO = {"N", "O", "S"}

# H assignment: an H belongs to its NEAREST heavy atom if within
# (r_heavy + r_H) * this factor (generous, so a present H is never missed).
_H_FACTOR = 1.35
# Strict, bond-length-accurate heavy-heavy cutoff used ONLY by the reference-free
# valence floor (a real single bond sits <= ~1.15x the covalent-radii sum; looser
# 1.2-1.3x contacts are transannular / disorder and must not inflate a valence).
_STRICT_FACTOR = 1.15

# --- reference-free gross-valence floor -----------------------------------
# Max PLAUSIBLE H on a single atom (fire strictly above); unambiguous, no
# metal-bonding subtlety (an atom simply cannot carry this many H).  BORON is
# excluded on purpose: BH4- borohydride has 4 H and boranes/carboranes are
# legitimately hyper-coordinate (clean-CCDC false positives otherwise).
_MAX_H_ALONE = {"C": 4, "N": 4, "O": 2, "S": 2, "P": 4,
                "F": 1, "Cl": 1, "Br": 1, "I": 1, "Se": 2, "Te": 2}
# Max sigma frame = (non-metal heavy neighbours + H); metals EXCLUDED (mu-oxo /
# dative donors are legitimate) and the rule fires only when the excess actually
# involves a proton (n_H >= 1) — pure heavy over-connectivity is a TOPOLOGY defect
# owned by the topology adapters, not a protonation defect.  Fire strictly above.
# CARBON is intentionally absent: a CH2 whose 3rd C contact is over-perceived
# (~1.9A) would read 3 heavy + 2 H = 5 and false-fire; carbon keeps only its
# unambiguous n_H >= 5 rule above.  O/N/S/P sit far enough above normal valence
# that a single over-perceived neighbour cannot trip them.
_MAX_SIGMA = {"N": 4, "O": 3, "S": 6, "P": 5}


# ----------------------------------------------------------------------
#  SMILES helper
# ----------------------------------------------------------------------
def _mk_mol(smiles: str):
    """Parse a (possibly dative-bond, organometallic) SMILES and make implicit-H
    counts available.  Returns a mol or None."""
    if not _RDKIT or not smiles:
        return None
    m = None
    try:
        m = Chem.MolFromSmiles(smiles, sanitize=True)
    except Exception:
        m = None
    if m is None:
        try:
            m = Chem.MolFromSmiles(smiles, sanitize=False)
            if m is not None:
                Chem.SanitizeMol(m, sanitizeOps=Chem.SANITIZE_SETAROMATICITY
                                 | Chem.SANITIZE_SETHYBRIDIZATION
                                 | Chem.SANITIZE_SYMMRINGS)
        except Exception:
            m = None
    if m is not None:
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            pass
    return m


def _env_key(elem: str, nonmetal_nbrs: Sequence[str], has_metal: bool):
    """Order-invariant local environment class of a heavy atom."""
    return (elem, tuple(sorted(nonmetal_nbrs)), bool(has_metal))


def _smiles_profile(mol):
    """Return (all_class_counts, hetero_class_expH, total_expected_H).

    all_class_counts : Counter over EVERY heavy atom's env-class (fidelity gate).
    hetero_class_expH: {env_key -> Counter{expected_H: n_atoms}} for heteroatoms.
    total_expected_H : sum of H over all heavy atoms (H-completeness gate).
    """
    all_classes: Counter = Counter()
    hetero: Dict[tuple, Counter] = defaultdict(Counter)
    total_H = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() <= 1:
            continue
        el = a.GetSymbol()
        if _is_metal(el):
            continue
        nonmetal, has_metal = [], False
        for nb in a.GetNeighbors():
            if nb.GetAtomicNum() <= 1:
                continue
            if _is_metal(nb.GetSymbol()):
                has_metal = True
            else:
                nonmetal.append(nb.GetSymbol())
        try:
            nH = a.GetTotalNumHs(includeNeighbors=True)
        except TypeError:                                    # pragma: no cover
            nH = a.GetTotalNumHs()
        key = _env_key(el, nonmetal, has_metal)
        all_classes[key] += 1
        total_H += nH
        if el in _HETERO:
            hetero[key][nH] += 1
    return all_classes, hetero, total_H


# ----------------------------------------------------------------------
#  XYZ helper
# ----------------------------------------------------------------------
def _xyz_profile(atoms):
    """Perceive the built structure.

    Returns (all_class_counts, hetero_class_obs, per_heavy, n_H_total, n_H_per).
      hetero_class_obs : {env_key -> {observed_H -> [full_atom_idx,...]}}
      per_heavy        : {full_idx -> (elem, n_org, n_H)}  (floor input)
    """
    hf = BH._HAPTO_FACTOR
    heavy_idxs, adj = BH.build_xyz_graph(atoms, factor_metal=hf, factor_org=hf)
    heavy_syms = [atoms[i][0] for i in heavy_idxs]

    # assign every H to its nearest heavy atom (within covalent range)
    nH_local: Dict[int, int] = defaultdict(int)
    n_H_total = 0
    for (s, x, y, z) in atoms:
        if s != "H":
            continue
        n_H_total += 1
        best, best_d = -1, 1e18
        for loc, f in enumerate(heavy_idxs):
            _, hx, hy, hz = atoms[f]
            d = (x - hx) ** 2 + (y - hy) ** 2 + (z - hz) ** 2
            if d < best_d:
                best_d, best = d, loc
        if best >= 0:
            hs = heavy_syms[best]
            cut = (_COV.get(hs, 1.5) + _H_R) * _H_FACTOR
            if math.sqrt(best_d) <= cut:
                nH_local[best] += 1

    all_classes: Counter = Counter()
    hetero: Dict[tuple, Dict[int, List[int]]] = defaultdict(lambda: defaultdict(list))
    per_heavy: Dict[int, tuple] = {}
    for loc in range(len(heavy_syms)):
        el = heavy_syms[loc]
        if _is_metal(el):
            continue
        full = heavy_idxs[loc]
        _, ix, iy, iz = atoms[full]
        ri = _COV.get(el, 1.5)
        nonmetal, has_metal, has_B, n_org_strict = [], False, False, 0
        for j in adj.get(loc, []):
            js = heavy_syms[j]
            if _is_metal(js):
                has_metal = True
                continue
            nonmetal.append(js)              # loose graph -> env class
            if js == "B":
                has_B = True
            # strict, bond-length-accurate count for the valence floor: a loose
            # 1.30x hapticity contact (transannular/disorder ~1.2-1.3x) must NOT
            # inflate the sigma frame.
            _, jx, jy, jz = atoms[heavy_idxs[j]]
            d = math.sqrt((ix - jx) ** 2 + (iy - jy) ** 2 + (iz - jz) ** 2)
            if d <= (ri + _COV.get(js, 1.5)) * _STRICT_FACTOR:
                n_org_strict += 1
        nH = nH_local.get(loc, 0)
        key = _env_key(el, nonmetal, has_metal)
        all_classes[key] += 1
        per_heavy[full] = (el, n_org_strict, nH, has_B)
        if el in _HETERO:
            hetero[key][nH].append(full)
    return all_classes, hetero, per_heavy, n_H_total


# ----------------------------------------------------------------------
#  Layer 1 — SMILES-referenced per-heteroatom protonation
# ----------------------------------------------------------------------
_PROT_HINT = {
    "O": "aqua/hydroxo/oxo or acid/carboxylate",
    "N": "amine/amido or imine/enamine or azole/guanidine tautomer",
    "S": "thiol/thiolate", "P": "phosphine/phosphine-oxide",
}


def _smiles_layer(mol, atoms) -> List[Dict]:
    sm_all, sm_het, sm_total_H = _smiles_profile(mol)
    if sum(sm_all.values()) == 0 or sm_total_H == 0:
        return []                       # nothing protonatable to compare
    xy_all, xy_het, _per, xy_total_H = _xyz_profile(atoms)

    # heavy-graph fidelity gate (order-invariant): fraction of SMILES heavy
    # atoms whose env-class is realised in the XYZ.  Low on wrong/crystal SMILES.
    matched = sum(min(c, xy_all.get(k, 0)) for k, c in sm_all.items())
    if matched / float(sum(sm_all.values())) < 0.90:
        return []
    # H-completeness gate: skip H-stripped / partial-H crystals.
    if xy_total_H < 0.80 * sm_total_H:
        return []

    missing, extra = [], []
    out: List[Dict] = []
    for key in sorted(set(sm_het) | set(xy_het)):
        exp = Counter(sm_het.get(key, Counter()))
        obs_map = xy_het.get(key, {})
        obs = Counter({h: len(v) for h, v in obs_map.items()})
        # only compare STRUCTURALLY matched classes (present both sides, equal
        # count) — a class that exists on one side only is a topology issue,
        # owned by the topology adapters, not a protonation issue.
        if sum(exp.values()) != sum(obs.values()):
            continue
        if exp == obs:
            continue
        # reconcile equal H-counts greedily; leftover observed atoms are wrong.
        rem = Counter(exp)
        leftover: List[tuple] = []
        for h in sorted(obs_map):
            for full in sorted(obs_map[h]):
                if rem[h] > 0:
                    rem[h] -= 1
                else:
                    leftover.append((full, h))
        exp_left = sorted(h for h, c in rem.items() for _ in range(c))
        for full, h_obs in leftover:
            if exp_left:
                h_exp = min(exp_left, key=lambda e: abs(e - h_obs))
                exp_left.remove(h_exp)
            else:
                h_exp = min(exp, key=lambda e: abs(e - h_obs)) if exp else 0
            el = key[0]
            delta = h_obs - h_exp
            rec = {"where": f"{el}{full}",
                   "_el": el, "_delta": delta, "atoms": [full],
                   "severity": round(min(8.0, 3.5 + 1.5 * abs(delta)), 3)}
            hint = _PROT_HINT.get(el, "protonation state")
            if delta < 0:
                rec["type"] = "proton_missing_H"
                rec["detail"] = (f"{el}{full} carries {h_obs} H but the SMILES protonation "
                                 f"prescribes {h_exp} for this {el}({'/'.join(key[1]) or '-'})"
                                 f"{'+M' if key[2] else ''} environment "
                                 f"(deprotonated: {hint})")
                missing.append(full)
            else:
                rec["type"] = "proton_extra_H"
                rec["detail"] = (f"{el}{full} carries {h_obs} H but the SMILES protonation "
                                 f"prescribes {h_exp} for this {el}({'/'.join(key[1]) or '-'})"
                                 f"{'+M' if key[2] else ''} environment "
                                 f"(over-protonated: {hint})")
                extra.append(full)
            out.append(rec)

    # mobile-H tautomer: a heteroatom lost an H while another gained one.
    if missing and extra:
        for rec in out:
            partners = extra if rec["_delta"] < 0 else missing
            rec["detail"] += (f"; mobile-H tautomer shift — a proton relocated between "
                              f"heteroatoms (paired with atom(s) {sorted(partners)})")
            rec["severity"] = round(min(8.0, rec["severity"] + 0.5), 3)
    for rec in out:
        rec.pop("_el", None)
        rec.pop("_delta", None)
    return out


# ----------------------------------------------------------------------
#  Layer 2 — reference-free gross impossible-valence floor
# ----------------------------------------------------------------------
def _floor_layer(atoms) -> List[Dict]:
    _all, _het, per_heavy, _n = _xyz_profile(atoms)
    out: List[Dict] = []
    for full in sorted(per_heavy):
        el, n_org, n_H, has_B = per_heavy[full]
        if el == "B":
            continue                      # boranes/carboranes/BH4- are hyper-coordinate
        reasons = []
        cap_h = _MAX_H_ALONE.get(el)
        if cap_h is not None and n_H > cap_h:
            reasons.append(f"{n_H} H on one {el} (max {cap_h})")
        cap_s = _MAX_SIGMA.get(el)
        # sigma-frame rule fires ONLY when the over-valence involves a proton and
        # the atom is not part of a boron cage (carborane vertices over-count).
        if (cap_s is not None and n_H >= 1 and not has_B
                and (n_org + n_H) > cap_s):
            reasons.append(f"sigma frame {n_org} non-metal heavy + {n_H} H = "
                           f"{n_org + n_H} on {el} (max {cap_s})")
        if reasons:
            over = max((n_H - cap_h) if cap_h is not None else 0,
                       (n_org + n_H - cap_s) if cap_s is not None else 0, 1)
            out.append({"type": "proton_valence_impossible",
                        "where": f"{el}{full}",
                        "detail": f"{el}{full} impossible protonation/valence: " + "; ".join(reasons),
                        "severity": round(min(8.0, 5.0 + 1.0 * over), 3),
                        "atoms": [full]})
    return out


# ----------------------------------------------------------------------
#  Public entry point (adapter-shaped)
# ----------------------------------------------------------------------
def proton_state_violations(syms: Sequence[str], P, smiles: Optional[str] = None) -> List[Dict]:
    """Localized protonation-state / tautomer / mobile-H anomalies for ONE frame.

    Returns [{type, where, detail, severity, atoms}, ...] (possibly empty).
    Silent when smiles is missing/unmappable (only the reference-free floor runs)
    and on H-stripped crystals; fires on proton missing/added/relocated builds."""
    try:
        atoms = [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2]))
                 for i in range(len(syms))]
    except Exception:
        return []
    out: List[Dict] = []
    # Layer 1 — SMILES-referenced (only if a SMILES maps faithfully)
    if smiles:
        try:
            mol = _mk_mol(smiles)
            if mol is not None:
                out.extend(_smiles_layer(mol, atoms))
        except Exception:
            pass
    # Layer 2 — reference-free gross floor (always valid)
    try:
        seen = {tuple(r["atoms"]) for r in out}
        for r in _floor_layer(atoms):
            if tuple(r["atoms"]) not in seen:      # avoid duplicating a flagged atom
                out.append(r)
    except Exception:
        pass
    out.sort(key=lambda r: (-r["severity"], r.get("atoms", [])))
    return out


# ----------------------------------------------------------------------
#  CLI
# ----------------------------------------------------------------------
def _read_xyz(path: str):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    syms, Q = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            syms.append(t[0])
            Q.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, Q


def main(argv: List[str]) -> int:
    if len(argv) < 2:
        print("usage: python proton_state.py <frame.xyz> [smiles]", file=sys.stderr)
        return 2
    syms, P = _read_xyz(argv[1])
    smi = argv[2] if len(argv) > 2 else None
    res = proton_state_violations(syms, P, smi)
    print(json.dumps({"n": len(res), "smiles": smi, "violations": res}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
