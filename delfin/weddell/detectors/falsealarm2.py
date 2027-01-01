"""Readings a chemist makes before calling a real structure broken (switch WEDDELL2_FALSEALARM2).

A judge must not reject real crystal structures.  On 2117 crystal structures the judge gave a
hard finding to 15.2 %; most of them are the input's doing (the frame lacks atoms or hydrogens
of its SMILES) and stay reported.  The rest were readings the judge got wrong, each a general
rule and none tied to a compound:

* which rings must be flat is a statement of the SMILES, on any atom order -- a frame whose
  atoms are not in SMILES order (every crystal) was read with a neighbour-count guess that
  takes a saturated ring without its hydrogens for an aromatic one;
* a ring bound to a metal through only part of its atoms (eta-2 ... eta-(n-1)) has given up
  its aromaticity and folds; a macrocycle (more than eight atoms) is not flat because a
  valence model calls it aromatic -- a seven- or eight-membered aromatic ring is;
* a five- or six-membered ring whose atoms are all sp2 is flat, aromatic or not (maleimide);
* a carbon with three substituents is not tetrahedral (alkylidene, carbene, metallacycle
  carbon), so the 109.5 degree demand of an sp3 donor does not apply to it;
* the rings of a ligand are the rings of the ligand without the metal -- with the metal in the
  ring search an eta-arene is replaced by six metal triangles and its fused small ring is
  judged without it; the metal over the face of an sp2 carbon is no fourth sigma substituent;
* a carbon group is a decoordinated eta-ring only if the SMILES bonds one of its carbons to a
  metal (a cyclopropyl or phenyl ring near the metal has never been bound);
* a mapping is preferred when it realises the SMILES bonds; a frame that offers none (broken
  bonds) is still judged through the mapping the judge uses with the switch off;
* an X-O-H angle is judged against the band of real crystals for its class (alcohol, phenol,
  acid, other), measured on license-free COD structures (FA2_HYDROXYL_BAND);
* atoms that are twins of the bare graph -- the two oxygens of an acid, a bound ring and its
  free twin -- are told apart by their hydrogens and metal contacts, so the verdict does not
  depend on the atom order of the frame;
* the free lone pair of a coordinated O/S donor is not "occupied" by the donor's own 1,3
  neighbours: that distance is set by a bond angle.  (Other donors of the same metal are NOT
  excluded: on built frames that reading was the only one that saw a compressed cis contact.)

With the switch off nothing here is read and every verdict is unchanged.
"""
from __future__ import annotations

import os


def fa2_on() -> bool:
    """The switch, read at call time (one process can judge with and without it)."""
    return os.environ.get("WEDDELL2_FALSEALARM2", "0").strip() == "1"


def _fa2_is_metal(sym: str) -> bool:
    from delfin.weddell.detectors import whole_system_anomaly as _W
    return bool(_W._is_metal(sym))


def fa2_organic_rings(m):
    """The rings of the ligands: the ring set of the SMILES graph WITHOUT its metal atoms, as
    sets of the original atom indices.  None when the ring search is not possible."""
    try:
        from rdkit import Chem
        rw = Chem.RWMol(m)
        for a in rw.GetAtoms():
            a.SetIntProp("_fa2", a.GetIdx())
        for i in sorted((a.GetIdx() for a in rw.GetAtoms() if _fa2_is_metal(a.GetSymbol())), reverse=True):
            rw.RemoveAtom(i)
        return [set(rw.GetAtomWithIdx(i).GetIntProp("_fa2") for i in r) for r in Chem.GetSymmSSSR(rw)]
    except Exception:
        return None


def fa2_partial_hapto(m, ring) -> bool:
    """True when one metal binds at least two but not all atoms of the ring."""
    count = {}
    for i in ring:
        for nb in m.GetAtomWithIdx(i).GetNeighbors():
            if _fa2_is_metal(nb.GetSymbol()):
                count[nb.GetIdx()] = count.get(nb.GetIdx(), 0) + 1
    return any(2 <= c < len(ring) for c in count.values())


FA2_MACROCYCLE_MIN = 9   # a ring of this many atoms or more is a macrocycle (porphyrin inner ring: 16)


def fa2_ring_planarity_judged(m, ring) -> bool:
    """A ring the SMILES calls aromatic is held to planarity unless
    * it is a macrocycle (more than eight atoms: the inner ring of a porphyrin ruffles), or
    * it has seven or eight atoms and a heteroatom: there a heteroatom gives a lone pair, which
      makes eight pi electrons and a boat (azepine, oxepine, a dibenzo-dioxaphosphepine that a
      valence model draws aromatic); the carbocycles tropylium and azulene stay judged, or
    * a metal binds it through part of its atoms."""
    if len(ring) >= FA2_MACROCYCLE_MIN or fa2_partial_hapto(m, ring):
        return False
    return len(ring) <= 6 or all(m.GetAtomWithIdx(int(i)).GetSymbol() == "C" for i in ring)


def fa2_ring_is_flat(m, ring, dbl) -> bool:
    """Flat by the SMILES: every ring atom aromatic, or every ring atom on a double bond, or every
    ring atom sp2 (maleimide N, a conjugated ring that no Kekule form makes aromatic).  A
    two-coordinate S/Se/Te counts only in an aromatic ring: its ~100 degree angle folds a
    non-aromatic ring (thianthrene, phenothiazine); a six-ring with 4n pi electrons folds too."""
    from rdkit import Chem
    atoms = [m.GetAtomWithIdx(i) for i in ring]
    if all(a.GetIsAromatic() for a in atoms) or all(i in dbl for i in ring):
        return True
    if any(a.GetSymbol() in ("S", "Se", "Te") and a.GetDegree() + a.GetTotalNumHs() <= 2 for a in atoms):
        return False
    if not all(a.GetHybridization() == Chem.HybridizationType.SP2 for a in atoms):
        return False
    if len(ring) <= 5:
        return True                                   # no envelope without an sp3 atom
    return not fa2_ring_is_4n(m, ring)                # six sp2 atoms with 4n pi electrons fold (phenoxazine)


def fa2_ring_is_4n(m, ring) -> bool:
    """True when the ring's pi-electron count is 4, 8, ...: one electron per atom with a double or
    aromatic bond inside the ring, two per lone-pair atom without one (N, O, S, P, a carbanion),
    none for an atom whose double bond leaves the ring (C=O, C=S), for a cation and for boron.
    Phenoxazine and dihydrophenazine (8) fold along their heteroatom axis; an imidazole-2-thione,
    a pyrimidinone (6) and a ring that only holds a metal over its face (0) do not."""
    from rdkit import Chem
    rs = set(int(i) for i in ring)
    n = 0
    for i in rs:
        a = m.GetAtomWithIdx(i)
        multiple = [b for b in a.GetBonds() if b.GetIsAromatic() or b.GetBondType() == Chem.BondType.DOUBLE]
        if any(b.GetOtherAtomIdx(i) in rs for b in multiple):
            n += 1
        elif multiple or a.GetFormalCharge() > 0 or a.GetSymbol() == "B":
            n += 0
        elif a.GetSymbol() in ("N", "O", "S", "Se", "P") or a.GetFormalCharge() < 0:
            n += 2
        else:
            n += 1
    return n >= 4 and n % 4 == 0


def fa2_fallback_map(syms, P, smiles, m):
    """The mapping the judge uses with the switch off for a frame that is not in SMILES order (the
    shared structure mapping, element-consistent), WITHOUT a demand on the bonds it realises: a
    frame with broken bonds is exactly the frame that must still be judged.  None when there is none."""
    try:
        from delfin.weddell.detectors import find_ml_bond_length as _ML
        sm = _ML._structure_mapping(list(syms), P, smiles, m)
    except Exception:
        sm = None
    if not sm:
        return None
    mapping = {int(k): int(v) for k, v in sm.items()}
    if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms() if a.GetIdx() in mapping):
        return None
    return fa2_twin_resolved(syms, P, m, mapping)


def fa2_group_has_metal_bound_carbon(m, smiles_idxs) -> bool:
    """True when the SMILES bonds at least one carbon of the group to a metal -- or one of its
    carbons is, in the ligand graph without the metal bonds, equivalent to a metal-bound carbon:
    a detached ring has lost exactly those bonds, so a mapping may put it on its twin (the free
    phenyl rings of an eta-6 bound tetraphenylborate)."""
    def bound(a):
        return a.GetSymbol() == "C" and any(_fa2_is_metal(nb.GetSymbol()) for nb in a.GetNeighbors())
    group = [int(i) for i in smiles_idxs]
    if any(bound(m.GetAtomWithIdx(i)) for i in group):
        return True
    try:
        from rdkit import Chem
        rw = Chem.RWMol(m)
        for b in list(rw.GetBonds()):
            if _fa2_is_metal(b.GetBeginAtom().GetSymbol()) or _fa2_is_metal(b.GetEndAtom().GetSymbol()):
                rw.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for a in rw.GetAtoms():                       # equivalence of the bare ligand skeleton only
            a.SetFormalCharge(0); a.SetNoImplicit(True); a.SetNumExplicitHs(0); a.SetIsAromatic(False)
        for b in rw.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
        rank = list(Chem.CanonicalRankAtoms(rw, breakTies=False))
    except Exception:
        return True                                   # equivalence unknown: the geometric reading stands
    twins = {rank[a.GetIdx()] for a in m.GetAtoms() if bound(a)}
    return any(rank[i] in twins for i in group)


def fa2_never_bound_group(syms, P, smiles, frame_idxs) -> bool:
    """True only when it is KNOWN that the SMILES bonds no carbon of this frame group to a metal:
    the SMILES has no metal-carbon bond at all, or the frame maps onto the SMILES and none of the
    group's atoms is a metal-bound carbon.  Unreadable SMILES or no mapping -> False (the geometric
    reading stands)."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return False
        if not fa2_group_has_metal_bound_carbon(m, range(m.GetNumAtoms())):
            return True
        mapping = fa2_ring_map(syms, P, smiles, m) or fa2_fallback_map(syms, P, smiles, m)
        if not mapping:
            return False
        inv = {v: k for k, v in mapping.items()}
        if any(int(i) not in inv for i in frame_idxs):
            return False
        return not fa2_group_has_metal_bound_carbon(m, [inv[int(i)] for i in frame_idxs])
    except Exception:
        return False


def fa2_ring_map(syms, P, smiles, m):
    """SMILES atom -> frame atom for a frame in ANY atom order, through the judge's shared
    structure mapping (graph match); None when the frame does not carry the SMILES graph."""
    try:
        from delfin.weddell.detectors import find_ml_bond_length as _ML
        from delfin.weddell.detectors import smiles_geometry_check as _SG
    except Exception:
        return None
    # the shared mapping first; its identity fast path accepts any frame whose element sequence
    # happens to equal the SMILES order (an element-sorted crystal export), so the mapping must
    # also REALISE the SMILES bonds -- otherwise the graph match alone decides
    for fn in (lambda: _ML._structure_mapping(list(syms), P, smiles, m),
               lambda: _ML._full_graph_mapping(smiles, list(syms), P)):
        try:
            sm = fn()
        except Exception:
            sm = None
        if not sm:
            continue
        mapping = {int(k): int(v) for k, v in sm.items()}
        if any(syms[mapping[a.GetIdx()]] != a.GetSymbol() for a in m.GetAtoms() if a.GetIdx() in mapping):
            continue
        if _SG._identity_map_fidelity(m, P, mapping) >= _SG._ID_MAP_MIN_FIDELITY:
            return fa2_twin_resolved(syms, P, m, mapping)
    return None


FA2_AUTOMORPHISM_CAP = 2000   # automorphisms of the SMILES heavy-atom graph tried at most per frame


def fa2_frame_h_count(syms, P):
    """{frame heavy non-metal atom -> number of frame H whose nearest heavy non-metal atom it is,
    within 1.25 x (r_X + r_H)} -- the same host rule the H checks use (smiles_geometry_check
    _assign_smiles_h), read from the geometry alone."""
    import numpy as np
    from delfin.weddell.detectors import smiles_geometry_check as _SG
    heavy = [i for i, e in enumerate(syms) if e != "H" and not _fa2_is_metal(e)]
    cnt = {i: 0 for i in heavy}
    if not heavy:
        return cnt
    P = np.asarray(P, float)
    HP = P[heavy]
    for h, e in enumerate(syms):
        if e != "H":
            continue
        d = np.linalg.norm(HP - P[h], axis=1)
        j = int(np.argmin(d))
        if float(d[j]) < 1.25 * (_SG._strain_rcov(syms[heavy[j]]) + 0.31):
            cnt[heavy[j]] += 1
    return cnt


def fa2_twin_resolved(syms, P, m, mapping):
    """The mapping, moved by an automorphism of the SMILES ligand graph (heavy atoms matched by
    element and hybridisation, metals left out) so that the frame's hydrogens sit where the SMILES
    puts them and the SMILES bonds -- the metal-ligand bonds included -- are realised as contacts.
    Matching the hybridisation keeps an sp2 centre from being re-read as an sp3 twin of the bare
    graph (a ring C=C and a CH2-CH2 across it) when a distorted frame miscounts its hydrogens.

    The shared structure mapping (find_ml_bond_length._structure_mapping) matches the heavy atoms
    by element and bonds only, and its last route drops the metal: between atoms that are twins in
    that graph -- the two oxygens of a carboxylic acid, the eta-bound ring of a ligand and its free
    twin -- the first match found wins, and which one that is depends on the atom order of the
    frame.  A hydroxyl hydrogen then has no SMILES host, or a free ring is read as the partially
    bound one, on one atom order and not on another.  Among the automorphisms (at most
    FA2_AUTOMORPHISM_CAP, enumerated on the SMILES alone; metals stay where they are) the first
    with the fewest H-count disagreements plus unrealised SMILES bonds is taken; the mapping is
    kept unless one is strictly better."""
    try:
        from rdkit import Chem
        pt = Chem.GetPeriodicTable()
        import numpy as np
        P = np.asarray(P, float)
        want = {a.GetIdx(): a.GetTotalNumHs() for a in m.GetAtoms()
                if a.GetSymbol() != "H" and not _fa2_is_metal(a.GetSymbol()) and a.GetIdx() in mapping}
        have = fa2_frame_h_count(syms, P)
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
                  1.30 * (pt.GetRcovalent(b.GetBeginAtom().GetAtomicNum())
                          + pt.GetRcovalent(b.GetEndAtom().GetAtomicNum())) + 0.10)
                 for b in m.GetBonds() if b.GetBeginAtomIdx() in mapping and b.GetEndAtomIdx() in mapping
                 and b.GetBeginAtom().GetSymbol() != "H" and b.GetEndAtom().GetSymbol() != "H"]

        def cost(mp):
            return (sum(abs(want[k] - have.get(mp[k], 0)) for k in want)
                    + sum(1 for i, j, thr in bonds if float(np.linalg.norm(P[mp[i]] - P[mp[j]])) > thr))
        best, bc = mapping, cost(mapping)
        if bc == 0:
            return mapping
        import networkx as nx
        from networkx.algorithms import isomorphism
        G = nx.Graph()
        for a in m.GetAtoms():
            if a.GetSymbol() != "H" and not _fa2_is_metal(a.GetSymbol()):
                G.add_node(a.GetIdx(), el=(a.GetSymbol(), str(a.GetHybridization())))
        for b in m.GetBonds():
            if b.GetBeginAtomIdx() in G and b.GetEndAtomIdx() in G:
                G.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        gm = isomorphism.GraphMatcher(G, G, node_match=lambda x, y: x["el"] == y["el"])
        for n, sig in enumerate(gm.isomorphisms_iter()):
            if n >= FA2_AUTOMORPHISM_CAP:
                break
            if any(sig.get(k, k) not in mapping for k in mapping):
                continue
            cand = {k: mapping[sig.get(k, k)] for k in mapping}
            c = cost(cand)
            if c < bc:
                best, bc = cand, c
                if bc == 0:
                    break
        return best
    except Exception:
        return mapping


def fa2_bent_oxygen(a) -> bool:
    """A two-coordinate oxygen without a metal (hydroxyl, ether, ester O): its angle is near the
    tetrahedral one (water 104.5, oxime N-O-H 102, phenol 109, ester 116), never the 120 degrees
    that a conjugation label suggests."""
    return (a.GetSymbol() == "O" and a.GetDegree() + a.GetTotalNumHs() == 2
            and not any(_fa2_is_metal(nb.GetSymbol()) for nb in a.GetNeighbors()))


def fa2_bent_oxygen_angle(a) -> float:
    """Ideal angle at a bent oxygen (fa2_bent_oxygen): 109.5 for a hydroxyl and for an ether between
    two sp3 atoms; 117 when the oxygen carries no hydrogen and is bound to an sp2 or sp atom (ester
    C-O-C 116, aryl ether 118, enol ether 116: its lone pair conjugates)."""
    from rdkit import Chem
    if a.GetTotalNumHs() == 0 and any(
            nb.GetIsAromatic() or nb.GetHybridization() in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP)
            for nb in a.GetNeighbors()):
        return 117.0
    return 109.5


#: X-O-H angle band (degrees) at a hydroxyl oxygen, by the atom X that carries it: the 0.1st to
#: 99.9th percentile of the COD crystal structures (CC0) the shipped calibration tables come from
#: (calibration/README.md: COD as of 2026-05-21, 117 427 metal-complex and 54 216 organic structures,
#: ids in calibration/cod/), the wider of the two sets on each side.  Measured on the geometry
#: alone (an O with one non-metal heavy neighbour X and one H, no metal within 1.30 x (r_M + r_O)),
#: median 109.5 in every class; X-ray hydrogens on oxygen scatter far, mostly towards wide angles.
#: Derived by fa2_hydroxyl_band.py of the FA2 hydroxyl rework (24.12.2026); no CSD data.
#:   class    metal set: n, p0.1, p99.9      organic set: n, p0.1, p99.9
#:   alcohol  2261,  86.2, 148.5            6306,  88.8, 141.9      (X = sp3 carbon)
#:   phenol   2126,  95.0, 139.3            3444,  94.4, 147.1      (X = aromatic / sp2 carbon)
#:   acid     1919,  91.6, 168.7            1600,  94.2, 156.1      (X = carboxyl carbon)
#:   other    1697,  84.8, 149.3             815,  82.1, 137.3      (X = N, P, S, B, Si, ...)
FA2_HYDROXYL_BAND = {"alcohol": (86.2, 148.5), "phenol": (94.4, 147.1),
                     "acid": (91.6, 168.7), "other": (82.1, 149.3)}


def fa2_hydroxyl_class(a):
    """'alcohol' / 'phenol' / 'acid' / 'other' for a hydroxyl oxygen of the SMILES (one H, one
    non-metal heavy neighbour X, no metal), else None."""
    from rdkit import Chem
    if a.GetSymbol() != "O" or a.GetTotalNumHs() != 1 or a.GetDegree() != 1:
        return None
    x = a.GetNeighbors()[0]
    if _fa2_is_metal(x.GetSymbol()) or x.GetSymbol() == "H":
        return None
    if x.GetSymbol() != "C":
        return "other"
    if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(x).GetSymbol() == "O"
           and b.GetOtherAtomIdx(x.GetIdx()) != a.GetIdx() for b in x.GetBonds()):
        return "acid"
    if not x.GetIsAromatic() and x.GetHybridization() == Chem.HybridizationType.SP3:
        return "alcohol"
    return "phenol"


def fa2_hydroxyl_band(a):
    """(low, high) X-O-H band of a hydroxyl oxygen (FA2_HYDROXYL_BAND), None for any other atom."""
    c = fa2_hydroxyl_class(a)
    return FA2_HYDROXYL_BAND[c] if c is not None else None


def fa2_flat_ring_kinds(smiles):
    """For a frame that cannot be mapped onto its SMILES (atoms missing): the kinds of ring the
    SMILES holds flat (fa2_ring_is_flat), as sorted element tuples of its five- and six-membered
    ligand rings.  A frame ring of another kind is not held to planarity by a
    neighbour count.  None when the SMILES cannot be read."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return None
        dbl = set()
        for b in m.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE:
                dbl.update((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        kinds = set()
        for r in fa2_organic_rings(m) or []:
            if 5 <= len(r) <= 6 and fa2_ring_is_flat(m, sorted(r), dbl):
                kinds.add(tuple(sorted(m.GetAtomWithIdx(i).GetSymbol() for i in r)))
        return kinds
    except Exception:
        return None


def fa2_three_substituent_carbon(a) -> bool:
    """A carbon with at most three substituents (metal and H included): not a tetrahedral centre."""
    return a.GetSymbol() == "C" and a.GetDegree() + a.GetTotalNumHs() <= 3


def fa2_sigma_connectivity(a, rings) -> int:
    """Substituents that count for the planarity of a ring atom: a metal that binds EVERY atom of
    the atom's ligand ring of four to eight atoms (eta-4 ... eta-8) sits over the ring face and is no
    sigma substituent.  An eta-2 olefin carbon keeps the metal as a substituent (it pyramidalises)."""
    conn = a.GetDegree() + a.GetTotalNumHs()
    mets = [nb.GetIdx() for nb in a.GetNeighbors() if _fa2_is_metal(nb.GetSymbol())]
    if not mets or conn - len(mets) != 3:
        return conn
    mol = a.GetOwningMol()
    for r in rings:
        if a.GetIdx() in r and 4 <= len(r) <= 8 and any(
                all(mol.GetBondBetweenAtoms(i, mi) is not None for i in r) for mi in mets):
            return 3
    return conn

