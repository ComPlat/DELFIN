#!/usr/bin/env python3
"""FUNDAMENTAL SMILES-vs-built geometry checker (user 2026-07-03: "you can derive from the SMILES
how the structure has to be ... can the mechanism not be fundamental, so that you detect
ALL abnormal structures, not just restricted to linear ones").

Instead of one hand-built metric per anomaly TYPE, ONE universal check: the SMILES DEFINES how
every atom must be locally — RDKit gives per-atom hybridisation (SP->180, SP2->120, SP3->109.5),
aromaticity (ring must be planar), and bond orders.  We compare the BUILT geometry to that
expectation at every atom and flag ANY deviation, localized.  This subsumes linear-ligand
(SP->180: nitrile/carbonyl/allene C=C=C), aromatic-planarity, and sp2-pyramidalisation in one
mechanism, and is EXACT (no geometric guessing of hybridisation).

Atom mapping: DELFIN's built xyz preserves the RDKit(SMILES) heavy-atom order (verified) -> the
build mapping is the identity on heavy atoms.  For a CCDC crystal (arbitrary order) pass an
explicit mapping (graph isomorphism); see calibrate().

Tolerances calibrated on graph-matched clean CCDC (silent on ground truth): SP dev-from-180 MAX
6deg, SP2 max-angle-dev MAX 16, SP3 MAX 15, aromatic out-of-plane RMS MAX 0.028 -> thresholds set
generously above those so real crystals never fire.  License-clean (SMILES is the INPUT, not CCDC).
"""
import math
import os
import numpy as np

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:
    Chem = None

from delfin.crystaltables import table

_MET = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir "
           "Pt Au Hg La Pb Sn Sb Bi Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Yb Lu U Th".split())
_HYB = None  # lazily built after Chem import

# tolerances (deg) — generously above the clean-CCDC maxima so crystals stay silent
_SP_FLAG = table("smiles_geometry_check._SP_FLAG", default=20.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="SP (linear) deviation from 180 that fires (deg; CCDC max 6)")  # SP (linear) deviation from 180 (CCDC max 6)
_SP2_FLAG = table("smiles_geometry_check._SP2_FLAG", default=25.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="SP2 max-angle deviation from 120 that fires (deg; CCDC max 16)")  # SP2 max-angle deviation from 120 (CCDC max 16)
_SP3_FLAG = table("smiles_geometry_check._SP3_FLAG", default=25.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="SP3 max-angle deviation from 109.5 that fires (deg; CCDC max 15)")  # SP3 max-angle deviation from 109.5 (CCDC max 15)
_AROM_RMS_FLAG = table("smiles_geometry_check._AROM_RMS_FLAG", default=0.10,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="aromatic ring out-of-plane RMS that fires (deg; CCDC max 0.028)")  # aromatic ring out-of-plane RMS (CCDC max 0.028)


def _hyb_table():
    return {Chem.HybridizationType.SP: 180.0,
            Chem.HybridizationType.SP2: 120.0,
            Chem.HybridizationType.SP3: 109.5}


# ---------------------------------------------------------------------------------------------
# CHEMISTRY-AWARE ANGLE EXPECTATION (17.09.2026, dark switch DELFIN_EYE_HYB_ANGLE_CHEM, default 0)
# The paired crystal floor with a TRUE graph mapping showed that the largest
# defect mass of the builds, `hyb-angle`, fires on 10 % of clean organic and 4 % of clean metal
# crystals -- always on chemistry the label-to-one-ideal model cannot express: thiophene /
# selenophene / phosphole heteroatoms (label SP2, real angle 82-92 deg), three- and four-membered
# rings (60 / 90 deg), siloxane and phosphate oxygen (130-180 deg), silylamine nitrogen (planar),
# heavy pnictogen / chalcogen donors (p-orbital angles 90-100 deg), hypervalent centres
# (T-shaped SeCl2, SF4, I(III)) and cluster vertices (carboranes).  The ideal must come from the
# ELEMENT, its connectivity and the ring it sits in -- textbook, license-clean, universal.
_AROM_RMS_FLAG_CHEM = 0.15   # helicene / cyclophane twist tolerated; cage rings not judged at all
_HEAVY_PBLOCK = set("Si P S Ge As Se Sn Sb Te Pb Bi".split())
_WIDENERS = set("B Al Si P S Ge As Se Sn Sb Te Pb Bi".split())   # neighbours that widen / flatten O and N
_HALOGEN = {"F", "Cl", "Br", "I", "At"}
_NOBLE = {"He", "Ne", "Ar", "Kr", "Xe", "Rn"}


def _chem_on():
    import os
    return os.environ.get("DELFIN_EYE_HYB_ANGLE_CHEM", "0") == "1"


def _chem_centre_expectation(a, hybtab):
    """(ideal, tol) for the angles at atom `a` from its ELEMENT and connectivity; None = no single
    ideal exists (hypervalent, cluster vertex, noble gas, terminal halogen) -> not judged here."""
    el = a.GetSymbol()
    conn = a.GetDegree() + a.GetTotalNumHs()
    nbs = [n.GetSymbol() for n in a.GetNeighbors()]
    hb = a.GetHybridization()
    if el in _NOBLE or conn >= 5:
        return None
    if el in _HALOGEN:
        if conn >= 2 and all(n == "O" for n in nbs):
            return (109.5, 25.0) if conn == 4 else (105.0, 25.0)   # perchlorate / chlorate / iodate
        return None                                   # terminal (no angle) or hypervalent I(III), ICl2-
    if el in ("S", "Se", "Te"):
        if conn >= 3 and any(n in _HALOGEN for n in nbs):
            return None                               # 10-X-3 / 12-X-4 hypervalent (SeCl2 T-shape, SF4)
        if conn <= 2:
            return (96.0, 25.0)                       # divalent chalcogen: p-orbital angles 82-105
        if conn == 3:
            return (102.0, 25.0)                      # sulfonium / metal-bound thioether
        return (109.5, 25.0) if el == "S" else None    # sulfone tetrahedral; Se(IV)/Te(IV) see-saw
    if el in ("P", "As", "Sb", "Bi"):
        if conn <= 3:
            return (112.0, 30.0) if hb == Chem.HybridizationType.SP2 else (98.0, 25.0)   # P=C / lone pair
        return (109.5, 27.0)                          # phosphonium / metal-bound phosphine
    if el in ("Si", "Ge", "Sn", "Pb"):
        return (109.5, 25.0) if conn == 4 else None
    w = sum(1 for n in nbs if n in _WIDENERS)
    if el == "O" and w:
        return (130.0, 50.0)                          # siloxane / phosphate / borate O: 110-180
    if el == "N" and w >= 2:
        return (140.0, 40.0)                          # disilylamine, phosphazene N: 120-180
    if el == "N" and w == 1:
        return (118.0, 30.0) if conn == 3 else (125.0, 35.0)
    if el == "B" and conn == 3:
        return (120.0, 25.0)
    ideal = hybtab.get(hb)
    if ideal is None:
        return None
    return (ideal, _SP2_FLAG if hb == Chem.HybridizationType.SP2 else _SP3_FLAG)


def _chem_pair_expectation(rings, a, u, v, base):
    """Ring-strain override on METAL-FREE rings: an angle whose three atoms share a 3- or 4-membered
    ring is the polygon's interior angle (cyclopropane, epoxide, aziridine, beta-lactam, Si4 / P4
    rings); the exocyclic angles at such an atom open accordingly (planar centre: 150 / 135, tetra-
    hedral centre: 117 / 114, geminal exo-exo 115).  Chelate rings through the metal are NOT rings
    in this sense (an amidinate N-C-N stays 115 deg)."""
    ai = a.GetIdx()
    heavy = a.GetSymbol() in _HEAVY_PBLOCK
    common = [len(r) for r in rings if ai in r and u in r and v in r]
    if common:
        r = min(common)
        if r == 3:
            return (60.0, 10.0)
        if r == 4:
            return (90.0, 25.0 if heavy else 14.0)
        return base
    small = [len(r) for r in rings if ai in r and len(r) <= 4]
    if not small:
        return base
    r = min(small)
    if heavy:
        return (100.0, 25.0)                          # heavy p-block in a small ring: p-orbital angles all round
    one_in = any((ai in rr and (u in rr or v in rr)) for rr in rings if len(rr) <= 4)
    if not one_in:
        return (115.0, 15.0)
    planar = (a.GetHybridization() == Chem.HybridizationType.SP2
              and a.GetDegree() + a.GetTotalNumHs() == 3)
    if planar:
        return (150.0, 20.0) if r == 3 else (135.0, 20.0)
    return (117.0, 15.0) if r == 3 else (114.0, 15.0)


def _chem_atom_check(a, nb, P, mapping, rings, hybtab):
    base = _chem_centre_expectation(a, hybtab)
    if base is None:
        return None
    c = P[mapping[a.GetIdx()]]
    worst = None                                      # (excess over tolerance, angle, ideal)
    for i in range(len(nb)):
        for j in range(i + 1, len(nb)):
            v1 = P[mapping[nb[i]]] - c
            v2 = P[mapping[nb[j]]] - c
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
            ideal, tol = _chem_pair_expectation(rings, a, nb[i], nb[j], base)
            excess = abs(ang - ideal) - tol
            if worst is None or excess > worst[0]:
                worst = (excess, ang, ideal)
    if worst is None or worst[0] <= 0.0:
        return None
    dev = abs(worst[1] - worst[2])
    return {"type": "hyb-angle", "where": f"{a.GetSymbol()}{mapping[a.GetIdx()]}",
            "detail": f"{str(a.GetHybridization()).split('.')[-1]} atom angle off by {dev:.0f}deg "
                      f"(chem-ideal {worst[2]:.0f}, angle {worst[1]:.0f})",
            "severity": dev / 30.0}


# 08.10.2026 (dark): BLIND SPOTS OF THE ANGLE LAYER, each behind its own switch (default 0).
#
# DELFIN_EYE_XH_ANGLE -- the angle check never saw a hydrogen.  `nb` is built from the RDKit molecule of the
# SMILES, which carries its H implicitly, so H-X-H and X-A-H angles were never measured: an aqua with H-O-H
# 141 deg (a zinc aqua complex, 6 of 12 frames), a CH2 with H-C-H 166 deg, an amine with C-N-H 157 deg
# read clean.  With the switch the frame's H atoms are assigned to their SMILES parent (nearest mapped non-
# metal heavy atom that carries H in the SMILES, within 1.25 x covalent) and every pair that contains an H is
# judged against the SAME element/connectivity ideal and tolerance as the heavy pairs (type `xh-angle`).  An
# atom is judged only when the number of H found equals the SMILES H count (a misplaced H is a topology
# question, not an angle).
#
# DELFIN_EYE_HYB_RING_STRAIN -- the ideal knew no ring strain beyond the bare 3-/4-ring polygon and no multi-
# centre bonding.  The paired crystal floor (freeze eye: 44 metal + 15 organic crystals) is almost entirely
# that: the one-atom As/P/Si bridge of a 7-hetero-norbornene (C-As-C 76-81, two shared 5-rings), thiirane /
# phosphirane / diphosphirane apex angles (48-50, 73: a 3-ring with one long bond is not equilateral), exo
# angles at Si/P/N atoms in fused 4-ring cages (125-137: compressed endocyclic angles open the exocyclic
# ones), the outer angle at a planar atom fusing two 5-rings (144-146 = 360 - 108 - 108), Te2N2 / P2N2 /
# boretane 4-rings (long bonds deform the square), sulfur diimide N=S=N (124: S(IV) is not a divalent sulfide),
# metal-bound Se/Te between two N donors (N-E-N 164-166: 3c-4e hypervalent) and explicit bridging hydrides
# whose SMILES atoms were mapped onto non-bonded H.  The ideal now comes from the ring the angle sits in:
#   endocyclic, 3-ring: the triangle of covalent radii (law of cosines), tol 10;
#   endocyclic, 4-ring: 90, tol 25 when the ring holds a heavy p-block atom, else 14;
#   endocyclic, 5-ring: heavy p-block centre 92 +- 22 (p-orbital angle: phospholane 93, arsole 88, bridge 76),
#                       planar centre 108 (pentagon), otherwise the base ideal;
#   exocyclic at an atom in a ring <= 5 (angle-deficit redistribution): planar centre (360 - sum endo) / n_exo
#                       (the exact angle sum), tetrahedral centre base + sum(base - endo) / n_exo_pairs;
#   centre rules: S/Se/Te with a double bond to a non-metal and two substituents -> 117 +- 25; Se/Te with >= 3
#                       substituents of which >= 2 are N/O/halogen -> abstain (10-E-3 hypervalent);
#                       N/P/As in a 3-ring are pyramidal (aziridine), N with a B/Si/P/S... neighbour is planar;
#                       a pair with an explicit SMILES hydrogen is judged only when both bonds are realised.
#
# DELFIN_EYE_HYPERVALENT_ANGLE -- a 5-/6-coordinate p-block centre (conn >= 5: silicate, phosphorane, SF6,
# TeF6) had NO ideal and was not judged (one build: O-Si-O 72 / 74 deg at a TBP silicate).  In every such
# polyhedron the smallest angle between two ligands is 90 deg; crystal census (metal + organic pool crystals,
# 36 centres): smallest angle outside rings <= 4 is 81 (TeF5O), 83 (P(N)6), 86-88 (AsO5, SiO4C 87, SF6).
# Floor 90 - 15 = 75 deg, pairs inside a 3-/4-ring excluded (type `hypervalent-angle`).
_HYPERVALENT_ELEMS = frozenset("Si Ge P As S Se Te Cl Br I".split())
_HYPERVALENT_MIN_ANGLE = 75.0
_STRAIN_COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07,
               "S": 1.05, "Cl": 1.02, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Sn": 1.39, "Sb": 1.39,
               "Te": 1.38, "I": 1.39, "Al": 1.21, "Ga": 1.22, "Bi": 1.48, "Pb": 1.46}
_ELECTRONEG = {"N", "O", "F", "Cl", "Br", "I"}


from delfin.weddell.detectors import falsealarm2 as _FA2  # noqa: E402  (WEDDELL2_FALSEALARM2 readings)


def _xh_on():
    return os.environ.get("DELFIN_EYE_XH_ANGLE", "0") == "1"


def _strain_on():
    return os.environ.get("DELFIN_EYE_HYB_RING_STRAIN", "0") == "1"


def _hv_on():
    return os.environ.get("DELFIN_EYE_HYPERVALENT_ANGLE", "0") == "1"


def _strain_rcov(el):
    r = _STRAIN_COV.get(el)
    if r is None:
        try:
            pt = Chem.GetPeriodicTable()
            r = pt.GetRcovalent(pt.GetAtomicNumber(el))
        except Exception:
            r = 0.8
    return r


def _assign_smiles_h(m, syms, P, mapping):
    """{rdkit idx -> [xyz H idx]}: every xyz H that is not itself a mapped (explicit SMILES) atom goes to the
    nearest mapped non-metal heavy atom that carries H in the SMILES, if within 1.25 x (r_X + r_H).

    WEDDELL2_MAP_ORDER_FREE (wf-34, default off): the H's are processed in a canonical order (sorted by
    their frame position, then index) and each goes to its nearest mapped non-metal heavy atom that
    carries H in the SMILES and still has capacity, the hosts taken in canonical (position-sorted)
    order -- so the assignment does not depend on the file's atom order.  Off = the historical
    file-order loop, byte-identical to origin/main."""
    if os.environ.get("WEDDELL2_MAP_ORDER_FREE", "0").strip() == "1":
        return _assign_smiles_h_order_free(m, syms, P, mapping)
    used = set(mapping.values())
    hosts = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in _MET and a.GetAtomicNum() > 1
             and a.GetIdx() in mapping and a.GetTotalNumHs() > 0]
    out = {}
    if not hosts:
        return out
    HP = np.array([P[mapping[k]] for k in hosts])
    for h in range(len(syms)):
        if syms[h] != "H" or h in used:
            continue
        d = np.linalg.norm(HP - P[h], axis=1)
        j = int(np.argmin(d))
        k = hosts[j]
        if float(d[j]) < 1.25 * (_strain_rcov(m.GetAtomWithIdx(k).GetSymbol()) + 0.31):
            out.setdefault(k, []).append(h)
    return out


def _assign_smiles_h_order_free(m, syms, P, mapping):
    """Canonical (order-independent) H assignment, WEDDELL2_MAP_ORDER_FREE.  Each frame H that is not a
    mapped (explicit SMILES) atom goes to its nearest mapped non-metal heavy atom carrying H in the
    SMILES with remaining capacity, within 1.25 x (r_X + r_H).  The H's are visited in canonical order
    (frame position, then index) and the hosts are visited in canonical (position-sorted) order, so the
    result is the same for every permutation of the frame's atom lines."""
    P = np.asarray(P, float)
    used = set(mapping.values())
    hosts = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in _MET and a.GetAtomicNum() > 1
             and a.GetIdx() in mapping and a.GetTotalNumHs() > 0]
    out = {}
    if not hosts:
        return out
    # canonical host order: by frame position (x, y, z), then rdkit idx -- a frame-geometry invariant
    hosts_sorted = sorted(hosts, key=lambda k: (tuple(np.round(P[mapping[k]], 6)), k))
    capacity = {k: m.GetAtomWithIdx(k).GetTotalNumHs() for k in hosts_sorted}
    # canonical H order: the free (unmapped) H's by frame position, then index
    free_h = sorted((h for h in range(len(syms)) if syms[h] == "H" and h not in used),
                    key=lambda h: (tuple(np.round(P[h], 6)), h))
    for h in free_h:
        best_k, best_d = None, None
        for k in hosts_sorted:                                  # canonical host order
            if capacity.get(k, 0) <= 0:
                continue
            d = float(np.linalg.norm(P[mapping[k]] - P[h]))
            if d < 1.25 * (_strain_rcov(m.GetAtomWithIdx(k).GetSymbol()) + 0.31) \
                    and (best_d is None or d < best_d):
                best_k, best_d = k, d
        if best_k is not None:
            out.setdefault(best_k, []).append(h)
            capacity[best_k] -= 1
    return out


def _strain_planar(a, rings):
    el = a.GetSymbol()
    conn = _FA2.fa2_sigma_connectivity(a, rings) if _FA2.fa2_on() else a.GetDegree() + a.GetTotalNumHs()
    if conn != 3:
        return False
    if el in ("N", "P", "As") and any(a.GetIdx() in r and len(r) == 3 for r in rings):
        return False                          # aziridine / phosphirane: pyramidal, ring strain blocks inversion
    if el in _HEAVY_PBLOCK:
        return a.GetIsAromatic()              # P/As/S... stay pyramidal unless aromatic (phosphole P; a P-H crystal at 106)
    if el == "N" and any(n.GetSymbol() in _WIDENERS for n in a.GetNeighbors()):
        return True                           # silyl / phosphino / sulfonyl amine N: planar
    return a.GetHybridization() == Chem.HybridizationType.SP2 or a.GetIsAromatic()


def _strain_centre_expectation(a, hybtab, rings=()):
    el = a.GetSymbol()
    conn = a.GetDegree() + a.GetTotalNumHs()
    if el == "N" and (conn == 4 or (conn == 3 and any(a.GetIdx() in r and len(r) == 3 for r in rings))):
        return (109.5, 25.0)                  # ammonium N and aziridine N are tetrahedral whatever their neighbours
    nm = [n for n in a.GetNeighbors() if n.GetSymbol() not in _MET]
    if el in ("Se", "Te") and conn >= 3 and sum(1 for n in nm if n.GetSymbol() in _ELECTRONEG) >= 2:
        return None                           # N-E-N / X-E-X 3c-4e hypervalent (164-166 in crystals)
    if el in ("S", "Se", "Te") and conn == 2 and any(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() not in _MET
            for b in a.GetBonds()):
        return (117.0, 25.0)                  # S(IV) diimide / sulfinylamine: bent ~113-125, not a sulfide
    return _chem_centre_expectation(a, hybtab)


def _strain_endo(m, rings, a, u, v, base, planar):
    """(ideal, tol, ring size) of an endocyclic pair, None when u-a-v share no metal-free ring."""
    ai = a.GetIdx()
    common = [r for r in rings if ai in r and u in r and v in r]
    if not common:
        return None
    r = min(common, key=len)
    n = len(r)
    if n == 3:
        da = _strain_rcov(a.GetSymbol()) + _strain_rcov(m.GetAtomWithIdx(u).GetSymbol())
        db = _strain_rcov(a.GetSymbol()) + _strain_rcov(m.GetAtomWithIdx(v).GetSymbol())
        dc = _strain_rcov(m.GetAtomWithIdx(u).GetSymbol()) + _strain_rcov(m.GetAtomWithIdx(v).GetSymbol())
        x = (da * da + db * db - dc * dc) / (2.0 * da * db)
        return (math.degrees(math.acos(max(-1.0, min(1.0, x)))), 10.0, 3)
    if n == 4:
        hv = any(m.GetAtomWithIdx(i).GetSymbol() in _HEAVY_PBLOCK for i in r)
        return (90.0, 25.0 if hv else 14.0, 4)
    if n == 5:
        if a.GetSymbol() in _HEAVY_PBLOCK:
            return (92.0, 22.0, 5)
        if planar:
            # pentagon angle sum 540: each heavy p-block ring atom takes ~92, the light planar atoms share the rest
            # (thiophene C 112, 1,3-dithiole / -diselenole C 117-119; all-light ring 108)
            nh = sum(1 for i in r if m.GetAtomWithIdx(i).GetSymbol() in _HEAVY_PBLOCK)
            if nh == 0:
                return (108.0, 15.0, 5)       # crystal census 16 099 angles: p0.1 100.7, max 120.5 (min 90.7)
            return ((540.0 - 92.0 * nh) / (5 - nh), base[1], 5)
    return (base[0], base[1], n)


def _strain_pair_table(m, rings, a, toks, base):
    """{(t1, t2): (ideal, tol)} for every pair of substituent tokens of `a` (rdkit idx >= 0, H tokens < 0)."""
    planar = _strain_planar(a, rings)
    conn = _FA2.fa2_sigma_connectivity(a, rings) if _FA2.fa2_on() else a.GetDegree() + a.GetTotalNumHs()
    pairs = [(toks[i], toks[j]) for i in range(len(toks)) for j in range(i + 1, len(toks))]
    # endocyclic pairs from ALL heavy neighbours -- the deficit is a property of the atom, not of the judged pairs
    hn = [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() not in _MET]
    endo = {}
    for i in range(len(hn)):
        for j in range(i + 1, len(hn)):
            e = _strain_endo(m, rings, a, hn[i], hn[j], base, planar)
            if e is not None:
                endo[frozenset((hn[i], hn[j]))] = e
    small = any(e[2] <= 5 for e in endo.values())
    exo = base
    if small:
        tiny = any(e[2] <= 4 for e in endo.values())
        ex = None
        if planar and conn == 3 and len(endo) < 3:
            ex = (360.0 - sum(e[0] for e in endo.values())) / (3 - len(endo))      # exact planar angle sum
            if ex > 140.0 and a.GetSymbol() == "N" and not a.GetIsAromatic():
                ex = None                     # a non-aromatic N pyramidalises instead (bicyclic beta-lactam N 127)
        if ex is not None:
            exo = (ex, 20.0 if tiny else base[1])
        else:
            # tetrahedral (lone pairs count as substituents): each compressed endocyclic angle opens the five
            # other angles of the tetrahedron -- cyclopropane 119, cyclobutane 113, aziridine N 119, Si4 cage 121
            # long bonds in the atom's small rings (a heavy p-block ring member) distort every angle of it, as in
            # the 4-ring rule (a C in a PC2 ring + two 5-rings: exo 134)
            b0 = base[0] if not planar else 109.5
            hvring = a.GetSymbol() in _HEAVY_PBLOCK or any(
                m.GetAtomWithIdx(i).GetSymbol() in _HEAVY_PBLOCK for r in rings if a.GetIdx() in r and len(r) <= 4
                for i in r)
            exo = (b0 + sum(b0 - e[0] for e in endo.values()) / 5.0,
                   25.0 if hvring else (15.0 if tiny else base[1]))
    out = {}
    for p in pairs:
        e = endo.get(frozenset(p))
        out[p] = e[:2] if e is not None else exo
    return out


def _bond_realised(P, i, j, ei, ej):
    return float(np.linalg.norm(P[i] - P[j])) <= 1.30 * (_strain_rcov(ei) + _strain_rcov(ej)) + 0.10


def _angle_check_tokens(m, a, toks, pos, rings, hybtab, strain, only_h, P, mapping):
    """Worst pair of `a` over substituent tokens -> finding or None.  only_h: pairs that contain an H token."""
    base = _strain_centre_expectation(a, hybtab, rings) if strain else _chem_centre_expectation(a, hybtab)
    if base is None:
        return None
    _ohband = None
    if _FA2.fa2_on():                         # WEDDELL2_FALSEALARM2
        if a.GetHybridization() == Chem.HybridizationType.SP3 and _FA2.fa2_three_substituent_carbon(a):
            return None                       # three substituents = no tetrahedral centre
        if _FA2.fa2_bent_oxygen(a) and abs(base[0] - 120.0) < 1e-9:
            base = (_FA2.fa2_bent_oxygen_angle(a), base[1])   # hydroxyl / alkyl ether 109.5, ester / aryl ether 117
        _ohband = _FA2.fa2_hydroxyl_band(a)   # X-O-H at a hydroxyl: the COD crystal band, not ideal +- tol
    c = pos(a.GetIdx())
    table = _strain_pair_table(m, rings, a, toks, base) if strain else None
    worst = None
    for i in range(len(toks)):
        for j in range(i + 1, len(toks)):
            u, v = toks[i], toks[j]
            if only_h and u >= 0 and v >= 0:
                continue
            if strain and any(t >= 0 and m.GetAtomWithIdx(t).GetAtomicNum() == 1
                              and not _bond_realised(P, mapping[a.GetIdx()], mapping[t], a.GetSymbol(), "H")
                              for t in (u, v)):
                continue
            v1 = pos(u) - c
            v2 = pos(v) - c
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
            ideal, tol = table[(u, v)] if strain else _chem_pair_expectation(rings, a, u, v, base)
            excess = abs(ang - ideal) - tol
            if _ohband is not None and (u < 0 or v < 0 or any(
                    t >= 0 and m.GetAtomWithIdx(t).GetAtomicNum() == 1 for t in (u, v))):
                excess = max(_ohband[0] - ang, ang - _ohband[1])
            if worst is None or excess > worst[0]:
                worst = (excess, ang, ideal, u, v)
    if worst is None or worst[0] <= 0.0:
        return None
    dev = abs(worst[1] - worst[2])

    def lab(t):
        return f"{m.GetAtomWithIdx(t).GetSymbol()}{mapping[t]}" if t >= 0 else f"H{-t - 1}"
    return {"type": "xh-angle" if only_h else "hyb-angle",
            "where": f"{a.GetSymbol()}{mapping[a.GetIdx()]}",
            "detail": f"{str(a.GetHybridization()).split('.')[-1]} atom angle {lab(worst[3])}-{a.GetSymbol()}"
                      f"{mapping[a.GetIdx()]}-{lab(worst[4])} {worst[1]:.0f} off by {dev:.0f}deg "
                      f"({'strain' if strain else 'chem'}-ideal {worst[2]:.0f})",
            "severity": dev / 30.0}


def _hypervalent_check(m, a, P, mapping):
    """Smallest angle between two ligands of a >= 5-coordinate p-block centre (pairs in a ring <= 4 excluded)."""
    ai = a.GetIdx()
    nb = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() in mapping]
    rings4 = [set(r) for r in m.GetRingInfo().AtomRings() if len(r) <= 4 and ai in r]
    lo = None
    c = P[mapping[ai]]
    for i in range(len(nb)):
        for j in range(i + 1, len(nb)):
            if any(nb[i] in r and nb[j] in r for r in rings4):
                continue
            v1, v2 = P[mapping[nb[i]]] - c, P[mapping[nb[j]]] - c
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
            if lo is None or ang < lo[0]:
                lo = (ang, nb[i], nb[j])
    if lo is None or lo[0] >= _HYPERVALENT_MIN_ANGLE:
        return None

    def s(t):
        return f"{m.GetAtomWithIdx(t).GetSymbol()}{mapping[t]}"
    return {"type": "hypervalent-angle", "where": f"{a.GetSymbol()}{mapping[ai]}",
            "detail": f"{a.GetDegree() + a.GetTotalNumHs()}-coordinate {a.GetSymbol()}: {s(lo[1])}-"
                      f"{a.GetSymbol()}{mapping[ai]}-{s(lo[2])} {lo[0]:.0f} deg (< {_HYPERVALENT_MIN_ANGLE:.0f}; "
                      f"polyhedral minimum 90)",
            "severity": (90.0 - lo[0]) / 30.0}


_ID_MAP_MIN_FIDELITY = 0.90   # same gate as full_verdict._map_and_verify (wrong orders sit at 0.1-0.45)


def _identity_fidelity_on():
    import os
    return os.environ.get("DELFIN_EYE_IDENTITY_MAP_FIDELITY", "0") == "1"


def _identity_map_fidelity(m, P, mapping):
    """Fraction of the SMILES' non-metal heavy-heavy bonds realised as contacts under `mapping`.
    The element sequence alone is NO proof of the build-order identity (17.09.2026): a pure-carbon
    fullerene cage from the CSD (heavy atoms exported element-sorted) passed the element
    check with a scrambled order and drew 60 hyb-angle findings on a clean crystal.  A faithful map
    realises >= 90 % of the organic bonds (torn builds stay above that)."""
    pt = Chem.GetPeriodicTable()
    n = ok = 0
    for b in m.GetBonds():
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if a.GetSymbol() in _MET or c.GetSymbol() in _MET:
            continue
        if a.GetIdx() not in mapping or c.GetIdx() not in mapping:
            continue
        n += 1
        thr = 1.30 * (pt.GetRcovalent(a.GetAtomicNum()) + pt.GetRcovalent(c.GetAtomicNum())) + 0.10
        if float(np.linalg.norm(P[mapping[a.GetIdx()]] - P[mapping[c.GetIdx()]])) <= thr:
            ok += 1
    return 1.0 if n == 0 else ok / n




def _identity_build_mapping(m, syms, P):
    """The BUILD identity map (rdkit heavy atom k -> k-th heavy atom of the xyz), verified by element
    sequence and, under DELFIN_EYE_IDENTITY_MAP_FIDELITY, by bond fidelity; None when not trustworthy."""
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if m.GetNumAtoms() != len(heavy):
        return None
    mapping = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
    if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms()):
        return None
    if _identity_fidelity_on() and _identity_map_fidelity(m, P, mapping) < _ID_MAP_MIN_FIDELITY:
        return None
    return mapping


def check_vs_smiles(syms, P, smi, mapping=None):
    """Compare built geometry to the SMILES-derived per-atom expectation.

    mapping: dict {rdkit_atom_idx -> xyz_atom_idx}.  If None, use the BUILD identity mapping
    (rdkit heavy-atom k -> the k-th heavy atom in the xyz).  Returns a list of anomaly dicts
    {type, where, detail, severity} (empty = the build matches the SMILES chemistry)."""
    if Chem is None:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    P = np.asarray(P, float)
    if mapping is None:
        mapping = _identity_build_mapping(m, syms, P)
        if mapping is None:
            # (28.09.2026): the identity is only one way a build can be ordered.  The FF-free
            # constructor puts the metal at index 0 and appends H blocks, so EVERY one of its frames
            # failed the identity test and this detector returned None -- 16 057 of 16 057 FF-free
            # frames of the champion were never measured, which read as "0 % hyb-angle" for the
            # constructor.  Dark switch DELFIN_EYE_HYB_BUILD_MAP (default 0): fall back to the shared
            # structure mapping of the eye (identity -> full graph isomorphism -> ligand map + metal,
            # find_ml_bond_length._structure_mapping), the same map the M-L and pyramid axes use.
            if os.environ.get("DELFIN_EYE_HYB_BUILD_MAP", "0") != "1":
                return None
            if _FA2.fa2_on():                 # WEDDELL2_FALSEALARM2: prefer a map that realises the SMILES bonds;
                #                               a frame that offers none is judged through the shipped fallback
                mapping = _FA2.fa2_ring_map(syms, P, smi, m) or _FA2.fa2_fallback_map(syms, P, smi, m)
                if mapping is None:
                    return None
            else:
                try:
                    from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping as _smap
                    _sm = _smap(list(syms), P, smi, m)
                except Exception:
                    _sm = None
                if not _sm:
                    return None
                mapping = {int(k): int(v) for k, v in _sm.items()}
                if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms() if a.GetIdx() in mapping):
                    return None
    hybtab = _hyb_table()
    anoms = []
    _chem = _chem_on()
    _rings = ([set(r) for r in m.GetRingInfo().AtomRings()
               if not any(m.GetAtomWithIdx(i).GetSymbol() in _MET for i in r)] if _chem else [])
    _fa2 = _FA2.fa2_on()
    if _fa2 and _chem:
        # WEDDELL2_FALSEALARM2: the ligand rings are the rings of the graph WITHOUT the metal (an eta-arene
        # is otherwise replaced by metal triangles and its fused small ring is judged without it)
        _org = _FA2.fa2_organic_rings(m)
        _rings = _org if _org is not None else _rings
    _xhon, _stron, _hvon = _xh_on(), _strain_on(), _hv_on()
    _hmap = _assign_smiles_h(m, syms, P, mapping) if (_chem and _xhon) else {}

    def _pos(t):
        return P[mapping[t]] if t >= 0 else P[-t - 1]
    # --- per-atom hybridisation angle (SP linear / SP2 / SP3) ---
    for a in m.GetAtoms():
        if a.GetSymbol() in _MET or a.GetIdx() not in mapping:
            continue
        hb = a.GetHybridization()
        ideal = hybtab.get(hb)
        if _chem and _hvon and hb != Chem.HybridizationType.SP and a.GetSymbol() in _HYPERVALENT_ELEMS \
                and a.GetDegree() + a.GetTotalNumHs() >= 5:
            _res = _hypervalent_check(m, a, P, mapping)
            if _res is not None:
                anoms.append(_res)
        if ideal is None:
            continue
        nb = [n.GetIdx() for n in a.GetNeighbors()
              if n.GetSymbol() not in _MET and n.GetIdx() in mapping]
        if _chem and _xhon and hb != Chem.HybridizationType.SP and a.GetTotalNumHs() > 0 \
                and len(_hmap.get(a.GetIdx(), [])) == a.GetTotalNumHs() and len(nb) + a.GetTotalNumHs() >= 2:
            _res = _angle_check_tokens(m, a, list(nb) + [-(h + 1) for h in _hmap[a.GetIdx()]], _pos, _rings,
                                       hybtab, _stron, True, P, mapping)
            if _res is not None:
                anoms.append(_res)
        if len(nb) < 2:
            continue
        if _chem and hb != Chem.HybridizationType.SP:
            if _stron:
                _res = _angle_check_tokens(m, a, list(nb), _pos, _rings, hybtab, True, False, P, mapping)
            else:
                _res = _chem_atom_check(a, nb, P, mapping, _rings, hybtab)
            if _res is not None:
                anoms.append(_res)
            continue
        c = P[mapping[a.GetIdx()]]
        angs = []
        for u in range(len(nb)):
            for v in range(u + 1, len(nb)):
                v1 = P[mapping[nb[u]]] - c; v2 = P[mapping[nb[v]]] - c
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-9:
                    continue
                angs.append(math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn))))))
        if not angs:
            continue
        if hb == Chem.HybridizationType.SP:
            # Only enforce linearity for a GENUINE linear motif.  RDKit mis-labels SP on
            # (a) metal-coordinated [C+] carbene/metallacycle RING carbons (a chelate drawn as
            # [C+]4=..CC4) and (b) metal-bound VINYL-CATION [C+]=[C+] arms with a single double
            # bond (a metallacyclopentadiene) — both are geometrically BENT, not linear.
            # A real sp-linear centre has either a TRIPLE bond (nitrile/alkyne/isonitrile, C#O
            # carbonyl) or TWO cumulated double bonds (allene/ketenimine/azide/thiocyanate,
            # X=C=Y).  A single double bond is NOT linear.  This keeps a bent MeCN build (N#C
            # triple) caught while silencing every clean-CCDC false-positive.
            if a.IsInRing():
                continue
            _nt = sum(1 for b in a.GetBonds() if b.GetBondType() == Chem.BondType.TRIPLE)
            _nd = sum(1 for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
            if _nt < 1 and _nd < 2:
                continue
            # Enforce strict linearity only at sp CARBON.  sp NITROGEN centres (aryl isocyanide
            # Ar-N#C, azide, diazo) legitimately BEND on coordination/packing (lone-pair
            # rehybridisation) — crystal sp-N angles of 159deg and 148deg are real crystal geometry, not
            # defects.  The rigidly-linear vertex of every real linear ligand (nitrile C, alkyne,
            # allene central C, CO carbon, thiocyanate C, the MeCN carbon) is CARBON, so this
            # keeps every user-relevant catch while silencing the sp-N crystal bends.
            if a.GetSymbol() != "C":
                continue
            dev = 180.0 - max(angs)                     # how far from linear
            if dev > _SP_FLAG:
                anoms.append({"type": "sp-not-linear", "where": f"{a.GetSymbol()}{mapping[a.GetIdx()]}",
                              "detail": f"SP atom bent to {max(angs):.0f}deg (must be ~180, SMILES-linear)",
                              "severity": dev / 30.0})
        else:
            dev = max(abs(x - ideal) for x in angs)
            thr = _SP2_FLAG if hb == Chem.HybridizationType.SP2 else _SP3_FLAG
            if dev > thr:
                anoms.append({"type": "hyb-angle", "where": f"{a.GetSymbol()}{mapping[a.GetIdx()]}",
                              "detail": f"{str(hb).split('.')[-1]} atom angle off by {dev:.0f}deg "
                                        f"(SMILES-ideal {ideal:.0f})",
                              "severity": dev / 30.0})
    # --- aromatic rings must be planar (SMILES says which rings are aromatic) ---
    for ring in m.GetRingInfo().AtomRings():
        if not all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        if any(i not in mapping for i in ring):
            continue
        if _fa2 and not _FA2.fa2_ring_planarity_judged(m, ring):
            continue                          # a macrocycle, or folded by partial eta coordination
        pts = np.array([P[mapping[i]] for i in ring])
        ctr = pts.mean(0); _, _, vv = np.linalg.svd(pts - ctr)
        rms = float(np.sqrt(np.mean(np.dot(pts - ctr, vv[2]) ** 2)))
        if _chem and all(sum(1 for r in _rings if i in r) >= 3 for i in ring):
            continue                          # fused cage (fullerene, bowl): curvature IS the chemistry
        if rms > (_AROM_RMS_FLAG_CHEM if _chem else _AROM_RMS_FLAG):
            anoms.append({"type": "aromatic-nonplanar",
                          "where": f"ring@{mapping[ring[0]]}",
                          "detail": f"SMILES-aromatic ring out-of-plane RMS {rms:.2f} (must be planar)",
                          "severity": rms / 0.1})
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        # WEDDELL2 W29: acos(dot) drifts ~1e-15 under a pure rotation and re-orders
        # near-tied records; quantise above the roundoff and tie-break canonically.
        from delfin.weddell.detectors._frame_invariant import canonical_anomalies
        return canonical_anomalies(anoms)
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


# =====================================================================================
# DUAL-DERIVED (SMILES ∧ CCDC) sp2/sp3 STRICT LIGAND CHECK (user 2026-07-16, precise):
# "Derive the ideal hybridisation/geometry from BOTH SMILES topology AND the CCDC crystal atom --
#  they must agree, and the built geometry MUST match them in EVERY frame.  If topology+CCDC say
#  trigonal-planar (sp2), the build may NEVER be trigonal-pyramidal (sp3) in any frame.  On CONFLICT
#  the CCDC WINS."  This closes a miss of the SMILES-only check: RDKit mis-labelled a ligand C as sp3, so the
# pyramidal build passed check_vs_smiles (which trusts the RDKit label alone); the CRYSTAL C is
# planar (sp2), so with the crystal as ground truth the strict check FIRES on the pyramidal frame
# (H off the ring bisector).  LIGAND-only (metals + the M-donor vector are excluded — the metal's
# OWN coordination geometry is isomer COMPLETENESS, not a ligand error).  XRD-silent by construction
# (build := crystal -> walsh delta 0).  License-clean (the SMILES is the input; CCDC only calibrates).
# =====================================================================================
_COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07,
        "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Sn": 1.39, "Sb": 1.39,
        "Te": 1.38, "I": 1.39, "Ge": 1.20, "Ga": 1.22, "Al": 1.21}
# thresholds (calibrated to be XRD-silent on clean CCDC / clean DELFIN builds, p99.9 band)
_SP2_PLANAR_WALSH = table("smiles_geometry_check._SP2_PLANAR_WALSH", default=10.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="crystal 3-substituent Walsh below which the centre is held planar (deg)")  # crystal 3-substituent Walsh < this -> the crystal holds this centre PLANAR (sp2)
_SP2_PYR_WALSH = table("smiles_geometry_check._SP2_PYR_WALSH", default=22.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="crystal Walsh above which the centre is held pyramidal (deg)")  # crystal Walsh > this -> the crystal holds it PYRAMIDAL (sp3) -> CCDC vetoes an RDKit sp2
# DELFIN_EYE_WALSH_PYR_CUT (05.10.2026, dark): 22 deg lies ABOVE the ideal sp3 value of this formula
# (18.4, see _walsh_at), so a crystal C or N centre held fully tetrahedral (median 17.2 / 17.7) never
# counted as "pyramidal" -- only P/As (bond angles ~100 deg) did.  Consequence: an RDKit-sp2 atom the
# crystal holds sp3 got neither the CCDC veto nor the sp3-flattened check.  With the switch the cut is
# 12 deg: the middle of the empty gap between the sp2 band (p95 <= 6) and the sp3 band (median >= 17).
_SP2_PYR_WALSH_FIXED = table("smiles_geometry_check._SP2_PYR_WALSH_FIXED", default=12.0,
             generator={"cod": "delfin.weddell.detectors.smiles_geometry_check", "csd": None},
             source="CSD-legacy",
             what="Walsh cut with DELFIN_EYE_WALSH_PYR_CUT: mid of the sp2/sp3 empty gap (deg)")


def _sp2_pyr_cut():
    return _SP2_PYR_WALSH_FIXED if os.environ.get("DELFIN_EYE_WALSH_PYR_CUT", "0") == "1" else _SP2_PYR_WALSH
_HEAVY_PLANAR_OOP = 0.25    # crystal heavy-patch out-of-plane (A) < this -> planar site (crystal H unreliable fallback)
_HEAVY_PYR_OOP = 0.55       # crystal heavy-patch oop > this -> pyramidal site
_BUILD_PYR_MIN = 12.0       # only judge a build centre actually bent past this Walsh (deg)
_BUILD_PYR_OVER = 12.0      # build Walsh exceeds the crystal reference by more than this (deg) -> over-pyramidalised
_BUILD_FLAT_MAX = 6.0       # build Walsh below this while the crystal is pyramidal -> over-planarised (the flattened direction)


def _full_neighbors(i, syms, P, scale=1.30):
    """Heavy + H neighbours of atom i by covalent-radius sum (deterministic, geometry-only)."""
    ri = _COV.get(syms[i], 0.9)
    heavy, hs = [], []
    for j in range(len(syms)):
        if j == i or syms[j] in _MET:
            continue                                     # LIGAND-scoped: the metal is NOT a sigma substituent
        d = float(np.linalg.norm(np.asarray(P[i], float) - np.asarray(P[j], float)))
        if d < scale * (ri + _COV.get(syms[j], 0.9)):
            (hs if syms[j] == "H" else heavy).append(j)
    return heavy, hs


def _walsh_at(i, syms, P):
    """Walsh pyramidalization angle (deg) of a 3-sigma-substituent centre: atan(oop_distance / mean
    bond).  0 = planar (sp2); 18.4 = ideal tetrahedral (sp3: the centre sits r/3 above the plane of
    its three substituents, atan(1/3)).  The value 31.6 quoted here until 05.10.2026 was wrong; the
    crystal census (graph-mapped CCDC ligands, 1500 systems) gives sp3 C-H median 17.2, sp3 N 17.7,
    P 22.9, As 23.7, every sp2 class p95 <= 6.  None unless EXACTLY 3 sigma substituents (heavy + H,
    metals excluded) — i.e. the atom where sp2-vs-sp3 is the open question."""
    heavy, hs = _full_neighbors(i, syms, P)
    sig = heavy + hs
    if len(sig) != 3 or len(heavy) < 1:
        return None
    P = np.asarray(P, float); c = P[i]
    a, b, d = P[sig[0]], P[sig[1]], P[sig[2]]
    nrm = np.cross(a - b, a - d); nl = float(np.linalg.norm(nrm))
    if nl < 1e-9:
        return None
    oop = abs(float(np.dot(c - a, nrm)) / nl)
    rmean = (float(np.linalg.norm(c - a)) + float(np.linalg.norm(c - b)) + float(np.linalg.norm(c - d))) / 3.0
    if rmean < 1e-6:
        return None
    return math.degrees(math.atan2(oop, rmean))


def _heavy_patch_oop(i, syms, P):
    """Fallback planarity when a centre's H is absent (unreliable XRD H): max out-of-plane distance
    (A) of {i + its heavy neighbours} from the mean plane of the local 2-shell heavy patch.  Small =
    the crystal holds the site PLANAR (ring member); large = a genuine 3D (sp3) site.  None if the
    patch is too small to define a plane."""
    heavy, _ = _full_neighbors(i, syms, P)
    if len(heavy) < 2:
        return None
    patch = {i} | set(heavy)
    for j in heavy:                                       # 2-shell: heavy neighbours of the heavy neighbours
        hj, _ = _full_neighbors(j, syms, P)
        patch.update(hj)
    patch = sorted(patch)
    if len(patch) < 4:
        return None
    P = np.asarray(P, float); pts = P[patch]
    ctr = pts.mean(0)
    _, _, vv = np.linalg.svd(pts - ctr)
    n = vv[2]
    return max(abs(float(np.dot(P[k] - ctr, n))) for k in ([i] + heavy))


def ccdc_sp2_reference(smi, ccdc_syms, ccdc_P):
    """Precompute ONCE per crystal the per-RDKit-atom planarity verdict from the CCDC crystal:
    {rdkit_k: (ccdc_planar, ccdc_pyr, ref_walsh)}.  Reused across ALL build frames of a manifold (the
    crystal is constant) so the expensive graph-isomorphism map + Walsh run once, not per frame.
    Crystal H is unreliable/absent -> the heavy-patch planarity fallback (ref=0.0)."""
    if Chem is None or ccdc_syms is None or ccdc_P is None:
        return {}
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    try:
        cmap = ccdc_mapping(ccdc_syms, ccdc_P, smi)       # {rdkit_idx -> ccdc_xyz_idx}
    except Exception:
        cmap = None
    if not cmap:
        return {}
    ccdc_P = np.asarray(ccdc_P, float)
    ref = {}
    for k, ci in cmap.items():
        cw = _walsh_at(ci, ccdc_syms, ccdc_P)
        if cw is not None:                                # crystal has all 3 substituents -> its Walsh is the truth
            ref[k] = (cw < _SP2_PLANAR_WALSH, cw > _sp2_pyr_cut(), cw)
        else:                                             # crystal H unreliable/absent -> heavy-patch planarity
            oop = _heavy_patch_oop(ci, ccdc_syms, ccdc_P)
            if oop is not None:
                ref[k] = (oop < _HEAVY_PLANAR_OOP, oop > _HEAVY_PYR_OOP, 0.0)
    return ref


def sp2_pyramidalization_vs_ccdc(syms, P, smi, ccdc_syms=None, ccdc_P=None, mapping=None, crystal_ref=None):
    """DUAL-DERIVED per-atom sp2/sp3 STRICT check on the LIGAND.  For every ligand heavy atom the
    ideal is derived from BOTH the SMILES (RDKit sp2/aromatic) AND the CCDC crystal (its LOCAL
    planarity); CCDC WINS on conflict.  A centre the two references call trigonal-PLANAR that the
    BUILD pyramidalises (Walsh over the crystal by > _BUILD_PYR_OVER, or absolute > ceiling with no
    crystal) is flagged sp2-pyramidalized; the reverse (crystal pyramidal, build flattened) is
    sp3-flattened.  Metals + the M-donor vector are excluded (metal coordination = completeness).
    crystal_ref (from ccdc_sp2_reference) may be passed to reuse the crystal verdict across frames.
    Returns a severity-sorted anomaly list (same schema as check_vs_smiles)."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    P = np.asarray(P, float)
    if mapping is None:
        heavy = [i for i in range(len(syms)) if syms[i] != "H"]
        if m.GetNumAtoms() != len(heavy):
            return []                                     # can't trust the identity mapping (not a DELFIN build)
        mapping = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
        if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms()):
            return []
    if crystal_ref is None:
        crystal_ref = ccdc_sp2_reference(smi, ccdc_syms, ccdc_P)
    anoms = []
    for a in m.GetAtoms():
        k = a.GetIdx()
        if a.GetSymbol() in _MET or k not in mapping:
            continue
        bi = mapping[k]
        bw = _walsh_at(bi, syms, P)                       # build pyramidalization at this atom
        if bw is None:
            continue                                      # not a 3-substituent centre -> sp2/sp3 question N/A
        rdkit_sp2 = a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP2
        rd = crystal_ref.get(k)
        ccdc_planar, ccdc_pyr, ref = rd if rd else (False, False, None)
        # DUAL-DERIVE: CCDC wins.  sp2 if the crystal holds it planar (even when RDKit mis-labelled it
        # sp3 -> the mislabel fix), OR if the SMILES says sp2 and the crystal does not veto it as pyramidal.
        sp2_expected = ccdc_planar or (rdkit_sp2 and not ccdc_pyr)
        sp3_expected = ccdc_pyr and rdkit_sp2             # crystal overrides an RDKit sp2 (the flattened direction)
        if sp2_expected:
            reference = ref if ref is not None else 0.0
            excess = bw - reference
            if bw > _BUILD_PYR_MIN and excess > _BUILD_PYR_OVER:
                src = "CCDC-planar" if ccdc_planar else "SMILES-sp2"
                anoms.append({
                    "type": "sp2-pyramidalized", "where": f"{a.GetSymbol()}{bi}",
                    "detail": (f"ligand sp2 centre built pyramidal: Walsh {bw:.0f}deg "
                               f"(crystal {reference:.0f}; {src} says planar) -> must stay trigonal-planar"),
                    "severity": max(4.5, 3.0 + excess / 12.0)})   # ROOT-level: ranks above small angle noise
        elif sp3_expected and bw < _BUILD_FLAT_MAX:
            anoms.append({
                "type": "sp3-flattened", "where": f"{a.GetSymbol()}{bi}",
                "detail": (f"ligand centre built planar (Walsh {bw:.0f}deg) but the crystal is pyramidal "
                           f"({ref:.0f}); CCDC overrides the SMILES sp2"),
                "severity": 3.0 + (ref - bw) / 12.0})
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        from delfin.weddell.detectors._frame_invariant import canonical_anomalies
        return canonical_anomalies(anoms)
    anoms.sort(key=lambda x: -x["severity"])
    return anoms


def _sp2ccdc_build_mapping(syms, P, smi):
    """None when the build keeps the RDKit heavy-atom element order (the old identity path applies);
    else the eye's shared structure mapping {rdkit_idx -> xyz_idx} (find_ml_bond_length), or {} when
    no trustworthy mapping exists (the check then stays silent, as before)."""
    if Chem is None:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if m.GetNumAtoms() == len(heavy) and all(syms[heavy[a.GetIdx()]] == a.GetSymbol() for a in m.GetAtoms()):
        return None
    try:
        from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping as _smap
        _sm = _smap(list(syms), np.asarray(P, float), smi, m)
    except Exception:
        _sm = None
    if not _sm:
        return {}
    mp = {int(k): int(v) for k, v in _sm.items()}
    if any(syms[mp[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms() if a.GetIdx() in mp):
        return {}
    return mp


# ---------------------------------------------------------------------------------------------
# 08.10.2026 (dark): THE SMILES-REFERENCED H LAYER.  The eye's H detectors are reference-free: they
# perceive bonds from distances, so an H pushed to 1.0-1.4 A of a foreign atom simply READS AS BONDED there
# (TRIANGLE_H needs two bond-range partners with tight ratios, xh_collision < 0.55 A, the H-H floors do not
# apply) and the frame is clean: one Cu build (ligand CH2 H 1.27 A from a pyridine N and 1.39 A from C -- the
# eye's own donor perception then counted that H as a Cu donor, "6-dentate CCHNNN"), a thioether build (S..H 1.36 A),
# another (S..H 1.24 A), and one (an aryl H 1.06 A from a carbonyl O and 1.08 A from the CO carbon).  Only the
# SMILES knows which atom an H belongs to.
#
# DELFIN_EYE_H_FOREIGN_CONTACT: every frame H is assigned to its SMILES parent (as for xh-angle); an H closer
# than k x (r_H + r_X) to any mapped non-metal heavy atom X that is not bonded to its parent (1,4 and beyond,
# across ligands included; 1,3 contacts belong to the angle check) is `h-contact`.  k = 1.35 for C-H, 1.20 for
# polar X-H (strong hydrogen bonds); B/Al/Ga on either side abstain (3c-2e bridges).  Crystal census
# (graph-mapped metal + organic pool crystals): 1,4+ C-H min ratio 1.43, polar O-H..O min 1.31 (short
# intramolecular hydrogen bonds).
#
# DELFIN_EYE_DONOR_H_METAL: the H of a metal-bound heteroatom donor (SMILES parent N/O/P/As/S/Se...; carbon
# donors excluded -- alpha-agostic C-H is real) inside 1.20 x (r_M + r_H) of its metal is `donor-h-metal`.
# The existing floors are metal-blind: donor_h_fold only looks at N/O with M-X-H < 30 deg, H_proximal_via_donor
# at an absolute 2.0 A -- a W/Zr/Re radius (1.5-1.75 A) puts real bonding contacts at 2.0-2.6 A: an As-H
# 2.17-2.20 A from W (M-As-H 37 deg), an As-H 2.18 A from Zr (46 deg), an N-H 2.00 A from Re (68 deg).
# Distance alone is not enough: Sc anilides hold the N-H at 2.21-2.33 A from Sc (ratio 1.10-1.16, M-N-H 90 deg,
# three crystals) as real crystal geometry.  The defect is the FOLD: H inside the metal's bonding range
# AND M-X-H below 75 deg (the old severe band of donor_h_fold, crystal p1).  Builds: 37-68 deg.  Crystal census:
# both conditions only where the crystal's own riding H points into the metal (one amine, M-N-H 54-62 deg,
# M..H 1.92-2.06 A).
_HC_K_CH = 1.35
_HC_K_POLAR = 1.20
_HC_ABSTAIN = {"B", "Al", "Ga"}
_DHM_K = 1.20
_DHM_FOLD = 75.0


def _hc_on():
    return os.environ.get("DELFIN_EYE_H_FOREIGN_CONTACT", "0") == "1"


def _dhm_on():
    return os.environ.get("DELFIN_EYE_DONOR_H_METAL", "0") == "1"


def check_h_graph(syms, P, smi):
    """SMILES-referenced H layer (h-contact, donor-h-metal); [] when both switches are off or unmappable."""
    if Chem is None or not smi or not (_hc_on() or _dhm_on()):
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    P = np.asarray(P, float)
    mapping = _identity_build_mapping(m, syms, P)
    if mapping is None:
        try:
            from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping as _smap
            _sm = _smap(list(syms), P, smi, m)
        except Exception:
            _sm = None
        if not _sm:
            return []
        mapping = {int(k): int(v) for k, v in _sm.items()}
        if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms() if a.GetIdx() in mapping):
            return []
    hmap = _assign_smiles_h(m, syms, P, mapping)
    out = []
    if _hc_on():
        heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in _MET and a.GetAtomicNum() > 1
                 and a.GetIdx() in mapping]
        adj = {k: {n.GetIdx() for n in m.GetAtomWithIdx(k).GetNeighbors()} for k in heavy}
        for p, hs in hmap.items():
            pe = m.GetAtomWithIdx(p).GetSymbol()
            if pe in _HC_ABSTAIN:
                continue
            k = _HC_K_CH if pe == "C" else _HC_K_POLAR
            for h in hs:
                worst = None
                for x in heavy:
                    if x == p or x in adj[p]:
                        continue
                    xe = m.GetAtomWithIdx(x).GetSymbol()
                    if xe in _HC_ABSTAIN:
                        continue
                    r = float(np.linalg.norm(P[h] - P[mapping[x]])) / (0.31 + _strain_rcov(xe))
                    if r < k and (worst is None or r < worst[0]):
                        worst = (r, x, xe)
                if worst is not None:
                    d = worst[0] * (0.31 + _strain_rcov(worst[2]))
                    out.append({"type": "h-contact", "where": f"{worst[2]}{mapping[worst[1]]}..H{h}",
                                "detail": f"H{h} (on {pe}{mapping[p]}) {d:.2f} A from non-bonded {worst[2]}"
                                          f"{mapping[worst[1]]} (ratio {worst[0]:.2f} < {k:.2f} x covalent sum)",
                                "severity": round(2.0 + (k - worst[0]) * 5.0, 3)})
    if _dhm_on():
        try:
            from delfin.weddell.detectors.find_donor_h_toward_metal import COV as _MCOV
        except Exception:
            _MCOV = {}
        for p, hs in hmap.items():
            a = m.GetAtomWithIdx(p)
            if a.GetSymbol() == "C":
                continue
            for mt in a.GetNeighbors():
                if mt.GetSymbol() not in _MET or mt.GetIdx() not in mapping:
                    continue
                rm = _MCOV.get(mt.GetSymbol(), 1.5)
                for h in hs:
                    d = float(np.linalg.norm(P[h] - P[mapping[mt.GetIdx()]]))
                    v1 = P[mapping[mt.GetIdx()]] - P[mapping[p]]
                    v2 = P[h] - P[mapping[p]]
                    mxh = math.degrees(math.acos(max(-1.0, min(1.0, float(
                        np.dot(v1, v2) / max(1e-9, np.linalg.norm(v1) * np.linalg.norm(v2)))))))
                    if d < _DHM_K * (rm + 0.31) and mxh < _DHM_FOLD:
                        out.append({"type": "donor-h-metal",
                                    "where": f"{mt.GetSymbol()}{mapping[mt.GetIdx()]}-{a.GetSymbol()}{mapping[p]}-H{h}",
                                    "detail": f"donor H on {a.GetSymbol()}{mapping[p]} {d:.2f} A from "
                                              f"{mt.GetSymbol()} (< {_DHM_K:.2f} x (r_M + r_H) = "
                                              f"{_DHM_K * (rm + 0.31):.2f} A), M-X-H {mxh:.0f} deg (< {_DHM_FOLD:.0f}): "
                                              f"H folded into the metal's bonding range",
                                    "severity": round(2.0 + (_DHM_K * (rm + 0.31) - d) * 3.0, 3)})
    return out


def check_vs_smiles_ccdc(syms, P, smi, ccdc_syms=None, ccdc_P=None, crystal_ref=None):
    """The DUAL-REFERENCE entry: check_vs_smiles (SMILES-only per-atom hybridisation: sp-linear /
    sp2-120 / sp3-109 / aromatic-planar) PLUS the CCDC-anchored sp2/sp3 strict check
    (sp2_pyramidalization_vs_ccdc, CCDC wins on conflict).  Merged + severity-sorted so the STRONGEST
    defect ranks first (the eye must always surface the worst).  crystal_ref (from ccdc_sp2_reference)
    may be passed to reuse the crystal verdict across frames.  Returns None only when the SMILES
    cannot be mapped (same guard as check_vs_smiles)."""
    base = check_vs_smiles(syms, P, smi)
    if base is None:
        return None
    # DELFIN_EYE_SP2CCDC_BUILD_MAP (05.10.2026, dark; acts together with DELFIN_EYE_HYB_BUILD_MAP):
    # The HYB_BUILD_MAP switch gave check_vs_smiles the shared structure mapping for builds whose atom order is not the
    # RDKit order (the FF-free constructor: metal first, H blocks appended), but the dual-derived
    # sp2-pyramidalized / sp3-flattened half below still tried ONLY the identity map and returned []
    # for every such frame -- the same blindness, one function further.  With the switch it receives
    # the same structure map; frames whose element sequence is the RDKit order keep the old path.
    _map = _sp2ccdc_build_mapping(syms, P, smi) if os.environ.get(
        "DELFIN_EYE_SP2CCDC_BUILD_MAP", "0") == "1" else None
    extra = sp2_pyramidalization_vs_ccdc(syms, P, smi, ccdc_syms, ccdc_P, mapping=_map,
                                         crystal_ref=crystal_ref)
    # de-dup: an atom already flagged by the SMILES-only hyb-angle is not doubled by the sp2 check
    seen = {a.get("where") for a in base}
    merged = base + [a for a in extra if a.get("where") not in seen]
    merged.sort(key=lambda a: -a.get("severity", 0.0))
    return merged


def ccdc_mapping(syms, P, smi):
    """Graph-isomorphism mapping {rdkit_idx -> xyz_idx} for a CCDC crystal (arbitrary atom order).
    Ligand heavy-atom graph (metals dropped, which break distance bond-perception).  For CALIBRATION
    (crystals) — builds use the identity mapping instead."""
    if Chem is None:
        return None
    import networkx as nx
    from networkx.algorithms import isomorphism
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    COV = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "Cl": 1.02, "Br": 1.2,
           "F": 0.57, "Se": 1.2, "I": 1.39, "B": 0.84}
    Gs = nx.Graph()
    # heavy-only ligand graph: drop the metals (their distance-perceived bonds are unreliable) AND the
    # explicit [H]/[H+] nodes a bridging-hydride / borohydride SMILES carries -- the crystal side
    # (hv below) is already H-free, so an explicit-H node would make the counts differ and the iso fail.
    # No-op for a normal SMILES (no explicit H node) -> byte-identical map for every system already mapped.
    for a in m.GetAtoms():
        if a.GetSymbol() not in _MET and a.GetSymbol() != "H":
            Gs.add_node(a.GetIdx(), el=a.GetSymbol())
    for b in m.GetBonds():
        ai, aj = b.GetBeginAtom(), b.GetEndAtom()
        si, sj = ai.GetSymbol(), aj.GetSymbol()
        if si not in _MET and sj not in _MET and si != "H" and sj != "H":
            Gs.add_edge(ai.GetIdx(), aj.GetIdx())
    Gc = nx.Graph(); hv = [i for i in range(len(syms)) if syms[i] != "H" and syms[i] not in _MET]
    for i in hv:
        Gc.add_node(i, el=syms[i])
    P = np.asarray(P, float)
    for a in range(len(hv)):
        for b in range(a + 1, len(hv)):
            i, j = hv[a], hv[b]
            if float(np.linalg.norm(P[i] - P[j])) < 1.3 * (COV.get(syms[i], .9) + COV.get(syms[j], .9)):
                Gc.add_edge(i, j)
    # DELFIN_EYE_ISO_BUDGET (12.10.2026): WL pre-check + deterministic VF2 budget + VF2++ fallback (iso_guard);
    # off = the plain VF2 below, byte-identical.  One ScCl2(OAsPh3)4 frame hung here > 95 min.
    if os.environ.get("DELFIN_EYE_ISO_BUDGET", "0") == "1":
        from delfin.weddell.detectors.iso_guard import iso_mapping
        _gm = iso_mapping(Gc, Gs, "el")
        return None if _gm is None else {sidx: cidx for cidx, sidx in _gm.items()}
    GM = isomorphism.GraphMatcher(Gc, Gs, node_match=lambda a, b: a["el"] == b["el"])
    if not GM.is_isomorphic():
        return None
    if os.environ.get("WEDDELL2_MAP_ORDER_FREE", "0").strip() == "1":
        return _ccdc_mapping_canonical(m, syms, P, Gc, Gs, GM, hv)
    return {sidx: cidx for cidx, sidx in GM.mapping.items()}


def _ccdc_mapping_canonical(m, syms, P, Gc, Gs, GM, hv):
    """WEDDELL2_MAP_ORDER_FREE: the ligand-map fallback keeps its role but takes the SAME tie rule as
    the full-graph route -- among the bounded isomorphisms the one of smallest geometric cost, ties
    broken by the canonical-rank / frame-position signature (REUSE find_ml_bond_length's cost and
    signature, never a second copy).  Returns None when the count bound is reached (undecidable)."""
    from delfin.weddell.detectors.find_ml_bond_length import (
        _tie_signature, _canonical_ranks, _MAP_OF_BUDGET)
    P = np.asarray(P, float)
    ranks = _canonical_ranks(m)
    best, best_key = None, None
    n_tests = 0
    for sig_map in GM.isomorphisms_iter():          # {crystal-heavy-idx: rdkit idx}
        n_tests += 1
        if n_tests > _MAP_OF_BUDGET:
            return None                               # count bound reached: undecidable, not load-dependent
        mp = {sidx: cidx for cidx, sidx in sig_map.items()}   # rdkit idx -> frame idx
        cost = _map_geom_cost_from_mol(m, syms, P, mp)
        key = (round(cost, 6), _tie_signature(mp, P, ranks))
        if best_key is None or key < best_key:
            best, best_key = mp, key
    return best


def _map_geom_cost_from_mol(mol, syms, P, mp):
    """Geometric cost of a candidate map for an ALREADY-PARSED molecule (same rule as
    find_ml_bond_length._map_geom_cost, which re-parses the SMILES; this avoids the second parse)."""
    P = np.asarray(P, float)
    cost = 0.0
    for b in mol.GetBonds():
        ai, aj = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if ai not in mp or aj not in mp:
            continue
        ri = _strain_rcov(syms[mp[ai]])
        rj = _strain_rcov(syms[mp[aj]])
        cost += abs(float(np.linalg.norm(P[mp[ai]] - P[mp[aj]])) - (ri + rj))
    return cost
