"""Readings a chemist makes before calling a real structure broken (switch WEDDELL2_FALSEALARM2).

A judge must not reject real crystal structures.  On 2117 crystal structures the judge gave a
hard finding to 15.2 %; most of them are the input's doing (the frame lacks atoms or hydrogens
of its SMILES) and stay reported.  The rest were readings the judge got wrong, each a general
rule and none tied to a compound:

* which rings must be flat is a statement of the SMILES, on any atom order -- a frame whose
  atoms are not in SMILES order (every crystal) was read with a neighbour-count guess that
  takes a saturated ring without its hydrogens for an aromatic one;
* a ring bound to a metal through only part of its atoms (eta-2 ... eta-(n-1)) has given up
  its aromaticity and folds; a ring of more than six atoms is not flat because a valence
  model calls it aromatic;
* a carbon with three substituents is not tetrahedral (alkylidene, carbene, metallacycle
  carbon), so the 109.5 degree demand of an sp3 donor does not apply to it;
* the rings of a ligand are the rings of the ligand without the metal -- with the metal in the
  ring search an eta-arene is replaced by six metal triangles and its fused small ring is
  judged without it; the metal over the face of an sp2 carbon is no fourth sigma substituent;
* a carbon ring is a decoordinated eta-ring only if the SMILES binds a ring of that size to a
  metal through at least two carbons;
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


def fa2_ring_planarity_judged(m, ring) -> bool:
    """A ring the SMILES calls aromatic is held to planarity only with five or six atoms and
    only when no metal binds it through part of its atoms."""
    return 5 <= len(ring) <= 6 and not fa2_partial_hapto(m, ring)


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
            return mapping
    return None


def fa2_bent_oxygen(a) -> bool:
    """A two-coordinate oxygen without a metal (hydroxyl, ether, ester O): its angle is near the
    tetrahedral one (water 104.5, oxime N-O-H 102, phenol 109, ester 116), never the 120 degrees
    that a conjugation label suggests."""
    return (a.GetSymbol() == "O" and a.GetDegree() + a.GetTotalNumHs() == 2
            and not any(_fa2_is_metal(nb.GetSymbol()) for nb in a.GetNeighbors()))


def fa2_flat_ring_kinds(smiles):
    """For a frame that cannot be mapped onto its SMILES (atoms missing): the kinds of ring the
    SMILES holds flat, as sorted element tuples of its aromatic or fully unsaturated five- and
    six-membered ligand rings.  A frame ring of another kind is not held to planarity by a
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
            if 5 <= len(r) <= 6 and (all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r) or all(i in dbl for i in r)):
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


def fa2_eta_ring_sizes(smiles):
    """Sizes of the carbon groups the SMILES binds to a metal through at least two atoms: ligand
    rings holding >= 2 metal-bound carbons, and connected runs of metal-bound carbons (allyl,
    olefin).  None when the SMILES cannot be read (the caller then keeps its geometric reading)."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return None
        bound = {a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C"
                 and any(_fa2_is_metal(nb.GetSymbol()) for nb in a.GetNeighbors())}
        sizes = set()
        for r in fa2_organic_rings(m) or []:
            if len(r & bound) >= 2:
                sizes.add(len(r))
        seen = set()
        for s in bound:
            if s in seen:
                continue
            comp, stack = set(), [s]
            while stack:
                i = stack.pop()
                if i in comp:
                    continue
                comp.add(i)
                stack.extend(nb.GetIdx() for nb in m.GetAtomWithIdx(i).GetNeighbors() if nb.GetIdx() in bound)
            seen |= comp
            if len(comp) >= 2:
                sizes.add(len(comp))
        return sizes
    except Exception:
        return None
