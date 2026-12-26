"""Heavy atoms of a frame in the atom order of a SMILES, found through the bond graph.

Shared by the stereo reader (stereo_consistency, behind WEDDELL_STEREO_GRAPHMAP) and the
stereo gate of the global-optimiser stage (delfin.common.stereo_gate). Both read stereo with
RDKit on a molecule built from the SMILES, so each needs to know which coordinate belongs to
which SMILES atom. A SMILES names a molecule, not an atom order: pairing atoms per element in
file order reads a correct crystal as inverted as soon as its atoms come in another order.

The frame is mapped onto the SMILES by its bond graph (elements, hydrogen counts,
connectivity read from the coordinates). No mapping, no verdict: when the bond graph of the
frame is not that of the SMILES (another species, another hydrogen count on an atom, a broken
or stretched bond, a metal-ligand bond the connectivity perception does not see), the caller
gets no frame and stays undecidable.

Symmetry. A molecule may map onto itself in many ways, and a mapping that exchanges two stereo
elements can read a correct frame as flipped. A frame matches when ONE mapping matches. The
reading depends on a mapping only through the stereo atoms and their neighbours, so the search
asks directly where the symmetry can put THOSE atoms and returns one mapping per answer.
Symmetry that moves no stereo atom -- CF3 and tBu groups, phenyl flips, equivalent arms --
costs nothing.

What the coordinates cannot show. A frame carries elements and positions: not isotopes, not
formal charges, not bond orders. The symmetry is therefore searched twice, on the graph the
frame can show and on the full graph of the SMILES (isotope, charge and bond type included).
When the first has placements the second lacks (two methyl groups that differ only by a 13C,
two amide groups written in different resonance forms), the frame cannot tell those atoms
apart: the result says so (``hidden``), and a caller that reads different answers under such
placements must not take the matching one.

Cost. Every isomorphism is found through canonical atom ranks and then checked bond by bond
against both graphs, so no search backtracks. The number of placements (MAX_MAPPINGS), of
isomorphism tests (MAX_ISOMORPHISM_TESTS) and of candidate contact sets
(MAX_CONTACT_COMBINATIONS) are the bounds: counts, so the verdict on a frame does not depend
on the machine. A search that reaches one says so (``bound_reached``, and the note names the
bound) and the caller stays undecidable unless a verified mapping already matched. A
watchdog on time (MAX_MAPPING_SECONDS) sits far above every count-bounded case; should it
ever stop a search, the note says that result depends on the load.
"""
from __future__ import annotations

import collections
import functools
import itertools
import re
import time
from typing import List, NamedTuple, Optional, Tuple

__all__ = ["MAX_MAPPINGS", "MAX_ISOMORPHISM_TESTS", "MAX_MAPPING_SECONDS", "ATOM_LINE_RE",
           "StereoGraphMapping", "stereo_graph_mapping", "stereo_graph_symmetry",
           "frames_in_smiles_order"]

ATOM_LINE_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+"
    r"(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*$")

#: Bound on the placements of the stereo-relevant atoms the symmetry of one
#: SMILES is searched for (once per SMILES, not per frame). Ordinary
#: molecules have one to a few. A frame that finds no match after a search
#: that reached the bound is undecidable.
MAX_MAPPINGS = 20_000

#: Work bound: isomorphism tests (two canonical rankings and a bond check
#: each) one symmetry search, or one frame's mapping, may spend. Six equal
#: chiral arms on a ring need 720; a search past the bound is undecidable.
MAX_ISOMORPHISM_TESTS = 3_000

#: Watchdog of one search pass, in seconds. Not a bound of the verdict: the
#: counts above bind first (eight equal chiral arms reach the test bound in
#: a few seconds). A result it stops depends on the load and says so.
MAX_MAPPING_SECONDS = 60.0

#: Label offset of a pinned atom in the symmetry search (above any class).
_PIN = 1_000_000

#: The isotope of a SMILES atom enters the full graph's node label in steps
#: above any hydrogen-count label.
_ISOTOPE_STEP = 64

#: Most contacts (bonds the coordinates show and the SMILES does not have) a
#: frame may carry and still be mapped, and most sets of candidate bonds tried.
MAX_CONTACTS = 3
MAX_CONTACT_COMBINATIONS = 200_000

#: Start of every note of a contact search that reached a bound.
_CONTACT_BOUND_NOTE = "the contact search reached its bound"


class StereoGraphMapping(NamedTuple):
    """A frame mapped onto a SMILES.

    texts: the frame rewritten in SMILES order, once per symmetry placement
    of the stereo-relevant atoms (empty: no mapping). bound_reached: a search
    reached MAX_MAPPINGS, MAX_ISOMORPHISM_TESTS or MAX_CONTACT_COMBINATIONS
    (or its watchdog; the note says which).
    hidden: the SMILES tells stereo-relevant atoms apart by isotope, charge or
    bond order only, which the coordinates cannot show. in_order_text: the
    frame as written, when its heavy atoms already stand in SMILES order
    (the only place a frame can carry what ``hidden`` names), else None.
    note: why there is no mapping or a bound was reached ("" otherwise).
    """
    texts: List[str]
    bound_reached: bool
    hidden: bool
    in_order_text: Optional[str]
    note: str


class _StereoGraphBudget:
    """Isomorphism tests one search pass may still spend, and its watchdog."""

    def __init__(self, tests: int, seconds: float):
        self.tests = int(tests)
        self.left = int(tests)
        self.seconds = float(seconds)
        self.until = time.monotonic() + float(seconds)
        self.exhausted = False
        self.timed_out = False

    def spend_one_test(self) -> bool:
        if self.exhausted:
            return False
        self.left -= 1
        if self.left < 0:
            self.exhausted = True
        elif time.monotonic() > self.until:
            self.exhausted = self.timed_out = True
        return not self.exhausted

    def stereo_budget_why(self) -> str:
        """Which bound stopped the pass ("" when none did)."""
        if self.timed_out:
            return (f"the {self.seconds:g} s watchdog stopped it, so this result depends "
                    f"on the load of the machine")
        if self.exhausted:
            return f"{self.tests} isomorphism tests"
        return ""


class _StereoGraphSymmetry(tuple):
    """(heavy graph, symmetry mappings, bound_reached, hidden) of one SMILES;
    ``why`` names the bound reached ("" when none was)."""
    why = ""


def stereo_graph_heavy(mol, hydrogens_of, full: bool = False):
    """Graph of the heavy atoms of *mol*; returns (graph, heavy atom indices
    of mol in graph order).

    The node label is the element plus the hydrogen count, stored as isotope
    label count + 1: a label of 0 would match any label, and an atom the
    SMILES gives no hydrogen must not match one that carries one. All bonds
    are single: what the coordinates of a frame can show. *full* (the SMILES
    side only) adds what they cannot: the atom's isotope and formal charge,
    and the bond types.
    """
    from rdkit import Chem

    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    position = {idx: k for k, idx in enumerate(heavy)}
    graph = Chem.RWMol()
    for idx in heavy:
        atom = mol.GetAtomWithIdx(idx)
        node = Chem.Atom(atom.GetAtomicNum())
        node.SetNoImplicit(True)
        tag = int(hydrogens_of(atom)) + 1
        if full:
            tag += _ISOTOPE_STEP * int(atom.GetIsotope())
            node.SetFormalCharge(atom.GetFormalCharge())
            node.SetIsAromatic(atom.GetIsAromatic())
        node.SetIsotope(tag)
        graph.AddAtom(node)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in position and b in position:
            kind = bond.GetBondType() if full else Chem.BondType.SINGLE
            graph.AddBond(position[a], position[b], kind)
            if full:
                graph.GetBondBetweenAtoms(position[a], position[b]).SetIsAromatic(
                    bond.GetIsAromatic())
    out = graph.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out, heavy


def _stereo_graph_iso(a, b) -> Optional[Tuple[int, ...]]:
    """An isomorphism of graph *a* onto graph *b* (atom i of a -> atom out[i]
    of b) that keeps element, label, charge and bond type, or None.

    Found through canonical ranks (equal ranks correspond) and checked bond by
    bond, so a mapping it returns is an isomorphism whatever the ranking did."""
    from rdkit import Chem

    if a.GetNumAtoms() != b.GetNumAtoms() or a.GetNumBonds() != b.GetNumBonds():
        return None
    ranks_a = list(Chem.CanonicalRankAtoms(a, breakTies=True, includeChirality=False))
    ranks_b = list(Chem.CanonicalRankAtoms(b, breakTies=True, includeChirality=False))
    where = {rank: j for j, rank in enumerate(ranks_b)}
    if len(where) != b.GetNumAtoms():
        return None
    out = tuple(where.get(rank, -1) for rank in ranks_a)
    for i, j in enumerate(out):
        if j < 0:
            return None
        x, y = a.GetAtomWithIdx(i), b.GetAtomWithIdx(j)
        if (x.GetAtomicNum() != y.GetAtomicNum() or x.GetIsotope() != y.GetIsotope()
                or x.GetFormalCharge() != y.GetFormalCharge()):
            return None
    for bond in a.GetBonds():
        other = b.GetBondBetweenAtoms(out[bond.GetBeginAtomIdx()], out[bond.GetEndAtomIdx()])
        if other is None or other.GetBondType() != bond.GetBondType():
            return None
    return out


def stereo_graph_relevant_atoms(template) -> List[int]:
    """Atoms of the SMILES whose positions decide the reader's answer: the
    declared stereo centres, the atoms of the declared stereo bonds, and
    the neighbours of both."""
    from rdkit import Chem

    seeds = {idx for idx, _tag in
             Chem.FindMolChiralCenters(template, includeUnassigned=False)}
    for bond in template.GetBonds():
        if bond.GetStereo() not in (Chem.BondStereo.STEREONONE,
                                    Chem.BondStereo.STEREOANY):
            seeds.update((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
    relevant = set(seeds)
    for idx in seeds:
        relevant.update(n.GetIdx() for n in template.GetAtomWithIdx(idx).GetNeighbors())
    return sorted(relevant)


@functools.lru_cache(maxsize=32)
def _stereo_graph_wanted(smiles: str):
    """(heavy graph of the SMILES as a frame can show it, the full heavy graph,
    positions of its stereo-relevant atoms), or None for a SMILES that cannot
    be read."""
    from rdkit import Chem

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        return None
    wanted, wanted_heavy = stereo_graph_heavy(template, lambda a: a.GetTotalNumHs())
    full, _ = stereo_graph_heavy(template, lambda a: a.GetTotalNumHs(), full=True)
    position = {idx: k for k, idx in enumerate(wanted_heavy)}
    relevant = tuple(position[i] for i in stereo_graph_relevant_atoms(template)
                     if i in position)
    return wanted, full, relevant


def _stereo_graph_placements(graph, relevant, max_mappings: int, budget: _StereoGraphBudget):
    """(one mapping of *graph* onto itself per distinct placement of the
    *relevant* atoms, the bound reached -- "" when none was).

      1. every atom gets its symmetry class (canonical rank, ties kept);
      2. the relevant atoms, with the bonds among them, are searched in the
         class-labelled graph -- each hit is a placement the symmetry might
         allow;
      3. a placement counts when the graph with the relevant atoms pinned
         there is isomorphic to the graph with them pinned at home.
    """
    from rdkit import Chem

    identity = tuple(range(graph.GetNumAtoms()))
    if not relevant:
        return (identity,), ""
    ranks = list(Chem.CanonicalRankAtoms(graph, breakTies=False, includeChirality=False))
    classed = Chem.RWMol(graph)
    for atom in classed.GetAtoms():
        atom.SetIsotope(1 + int(ranks[atom.GetIdx()]))
    local = Chem.RWMol()
    slot = {}
    for k in relevant:
        source = classed.GetAtomWithIdx(k)
        node = Chem.Atom(source.GetAtomicNum())
        node.SetNoImplicit(True)
        node.SetIsotope(source.GetIsotope())
        node.SetFormalCharge(source.GetFormalCharge())
        slot[k] = local.AddAtom(node)
    for bond in classed.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in slot and b in slot:
            local.AddBond(slot[a], slot[b], bond.GetBondType())
    local = local.GetMol()
    local.UpdatePropertyCache(strict=False)
    whole = classed.GetMol()
    whole.UpdatePropertyCache(strict=False)
    placements = whole.GetSubstructMatches(local, uniquify=False, maxMatches=max_mappings)

    symmetry = []
    for placement in placements:
        if all(placement[slot[k]] == k for k in relevant):
            symmetry.append(identity)
            continue
        if not budget.spend_one_test():
            break
        pinned_from = Chem.RWMol(whole)
        pinned_onto = Chem.RWMol(whole)
        for n, k in enumerate(relevant):
            pinned_from.GetAtomWithIdx(k).SetIsotope(_PIN + n)
            pinned_onto.GetAtomWithIdx(placement[slot[k]]).SetIsotope(_PIN + n)
        found = _stereo_graph_iso(pinned_from.GetMol(), pinned_onto.GetMol())
        if found is not None:
            symmetry.append(found)
    if identity not in symmetry:
        symmetry.insert(0, identity)
    why = [f"{max_mappings} placements"] if len(placements) >= max_mappings else []
    if budget.exhausted:
        why.append(budget.stereo_budget_why())
    return tuple(symmetry), " and ".join(why)


@functools.lru_cache(maxsize=32)
def stereo_graph_symmetry(smiles: str, max_mappings: int,
                          max_tests: int = MAX_ISOMORPHISM_TESTS,
                          max_seconds: float = MAX_MAPPING_SECONDS):
    """What one SMILES contributes to every frame judged against it:
    (heavy graph as a frame shows it, symmetry mappings of that graph,
    whether a bound was reached, hidden), or None for a SMILES that cannot be
    read; the result's ``why`` names the bound reached.

    The symmetry mappings are one per distinct placement of the
    stereo-relevant atoms (see _stereo_graph_placements). Symmetry that moves
    no relevant atom never enters: three trityl ethers beside one double bond
    give one mapping, two C(CF3)3 ends two. *hidden*: the graph a frame shows
    has a placement the full graph of the SMILES (isotope, charge, bond type)
    does not -- atoms the coordinates cannot tell apart. Each pass spends its
    own budget, and *hidden* is said only when the full-graph pass completed:
    a full pass cut short finds fewer placements than there are, which would
    read as hidden ones."""
    known = _stereo_graph_wanted(smiles)
    if known is None:
        return None
    wanted, full, relevant = known
    symmetry, why = _stereo_graph_placements(
        wanted, relevant, max_mappings, _StereoGraphBudget(max_tests, max_seconds))
    why_all = [f"frame graph: {why}"] if why else []
    hidden = False
    if len(symmetry) > 1:
        true_symmetry, true_why = _stereo_graph_placements(
            full, relevant, max_mappings, _StereoGraphBudget(max_tests, max_seconds))
        if true_why:
            why_all.append(f"full graph: {true_why}")
        else:
            seen = {tuple(m[k] for k in relevant) for m in symmetry}
            true_seen = {tuple(m[k] for k in relevant) for m in true_symmetry}
            hidden = bool(seen - true_seen)
    out = _StereoGraphSymmetry((wanted, symmetry, bool(why_all), hidden))
    out.why = "; ".join(why_all)
    return out


def _stereo_graph_contact_mapping(geometry, wanted, relevant, symmetry, n_contacts: int,
                                  budget: _StereoGraphBudget):
    """(mapping of the SMILES graph onto a frame graph that has *n_contacts*
    bonds more, note): the bonds whose removal leaves the SMILES graph are the
    contacts. Only bonds between atoms of element/label classes that carry
    more bonds than in the SMILES are tried. None when no removal leaves the
    SMILES graph, or when two removals place the stereo-relevant atoms
    differently (a contact opens a second reading)."""
    from rdkit import Chem

    def stereo_contact_class(atom):
        return atom.GetAtomicNum(), atom.GetIsotope()

    excess = collections.Counter()
    for atom in geometry.GetAtoms():
        excess[stereo_contact_class(atom)] += atom.GetDegree()
    for atom in wanted.GetAtoms():
        excess[stereo_contact_class(atom)] -= atom.GetDegree()
    if any(n < 0 for n in excess.values()):
        return None, ""
    excess = +excess
    want = collections.Counter((stereo_contact_class(a), a.GetDegree()) for a in wanted.GetAtoms())
    candidates = [b for b in geometry.GetBonds()
                  if stereo_contact_class(b.GetBeginAtom()) in excess
                  and stereo_contact_class(b.GetEndAtom()) in excess]
    found = []
    tried = 0
    for combo in itertools.combinations(candidates, n_contacts):
        tried += 1
        if tried > MAX_CONTACT_COMBINATIONS:
            return None, f"{_CONTACT_BOUND_NOTE}: {MAX_CONTACT_COMBINATIONS} candidate sets"
        used = collections.Counter()
        degree = collections.Counter()
        for bond in combo:
            for atom in (bond.GetBeginAtom(), bond.GetEndAtom()):
                used[stereo_contact_class(atom)] += 1
                degree[atom.GetIdx()] += 1
        if used != excess:
            continue
        after = collections.Counter((stereo_contact_class(a), a.GetDegree() - degree[a.GetIdx()])
                                    for a in geometry.GetAtoms())
        if after != want:
            continue
        if not budget.spend_one_test():
            return None, f"{_CONTACT_BOUND_NOTE}: {budget.stereo_budget_why()}"
        cut = Chem.RWMol(geometry)
        for bond in combo:
            cut.RemoveBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        cut = cut.GetMol()
        cut.UpdatePropertyCache(strict=False)
        onto = _stereo_graph_iso(wanted, cut)
        if onto is not None:
            found.append(onto)
    if not found:
        return None, ""
    expected = {tuple(found[0][m[k]] for k in relevant) for m in symmetry}
    if any(tuple(onto[k] for k in relevant) not in expected for onto in found[1:]):
        return None, "a contact read as a bond gives the stereo atoms a second placement"
    return found[0], ""


def _stereo_graph_in_order(geometry, wanted) -> bool:
    """The frame's heavy atoms already stand in SMILES order: same labels at
    the same positions and every SMILES bond present."""
    if geometry.GetNumAtoms() != wanted.GetNumAtoms():
        return False
    for k in range(wanted.GetNumAtoms()):
        x, y = wanted.GetAtomWithIdx(k), geometry.GetAtomWithIdx(k)
        if x.GetAtomicNum() != y.GetAtomicNum() or x.GetIsotope() != y.GetIsotope():
            return False
    return all(geometry.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) is not None
               for b in wanted.GetBonds())


def stereo_graph_mapping(xyz: str, smiles: str, max_mappings: int = MAX_MAPPINGS,
                         allow_extra_bonds: bool = False,
                         max_tests: Optional[int] = None,
                         max_seconds: Optional[float] = None) -> StereoGraphMapping:
    """*xyz* mapped onto *smiles* by the bond graph (see StereoGraphMapping).

    *allow_extra_bonds*: a frame whose bond graph holds every bond of the
    SMILES plus up to MAX_CONTACTS contacts (bonds the coordinates show and
    the SMILES does not have) is mapped too, when that mapping is
    unambiguous; a missing bond, more contacts or another hydrogen count
    still means no mapping. Off, the bond graphs must be equal (the stereo
    gate)."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    def no_mapping(note="", bound=False, hidden=False):
        return StereoGraphMapping([], bound, hidden, None, note)

    lines = [ln for ln in str(xyz or "").splitlines() if ATOM_LINE_RE.match(ln)]
    if not lines:
        return no_mapping()
    try:
        max_tests = MAX_ISOMORPHISM_TESTS if max_tests is None else max_tests
        max_seconds = MAX_MAPPING_SECONDS if max_seconds is None else max_seconds
        known = stereo_graph_symmetry(smiles, max_mappings, max_tests, max_seconds)
        if known is None:
            return no_mapping()
        wanted, symmetry, bound_reached, hidden = known
        symmetry_why = getattr(known, "why", "")
        relevant = _stereo_graph_wanted(smiles)[2]
        block = f"{len(lines)}\n\n" + "\n".join(lines) + "\n"
        mol = Chem.MolFromXYZBlock(block)
        if mol is None:
            return no_mapping()
        rdDetermineBonds.DetermineConnectivity(mol)
        geometry, heavy = stereo_graph_heavy(
            mol, lambda a: sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1))
        extra = geometry.GetNumBonds() - wanted.GetNumBonds()
        if geometry.GetNumAtoms() == wanted.GetNumAtoms() and allow_extra_bonds \
                and extra > MAX_CONTACTS:
            return no_mapping(
                f"more than {MAX_CONTACTS} contacts ({extra} bonds the coordinates show "
                f"and the SMILES does not have); stereo not read", hidden=hidden)
        if (geometry.GetNumAtoms() != wanted.GetNumAtoms()
                or extra < 0 or extra > (MAX_CONTACTS if allow_extra_bonds else 0)):
            return no_mapping(hidden=hidden)
        if extra == 0:
            onto, note = _stereo_graph_iso(wanted, geometry), ""
        else:
            onto, note = _stereo_graph_contact_mapping(
                geometry, wanted, relevant, symmetry, extra,
                _StereoGraphBudget(max_tests, max_seconds))
    except Exception:  # noqa: BLE001 - no mapping is an answer, not a failure
        return no_mapping()
    if onto is None:
        return no_mapping(note, bound=note.startswith(_CONTACT_BOUND_NOTE), hidden=hidden)
    hydrogens = [ln for ln in lines if ATOM_LINE_RE.match(ln).group(1) == "H"]
    out: List[str] = []
    for mapping in symmetry:
        body = [lines[heavy[onto[k]]] for k in mapping] + hydrogens
        out.append(f"{len(body)}\nheavy atoms in SMILES order\n" + "\n".join(body) + "\n")
    in_order = None
    if hidden and _stereo_graph_in_order(geometry, wanted):
        body = [lines[i] for i in heavy] + hydrogens
        in_order = f"{len(body)}\nheavy atoms as written\n" + "\n".join(body) + "\n"
    note = f"the symmetry search reached its bound: {symmetry_why}" if bound_reached else ""
    return StereoGraphMapping(out, bound_reached, hidden, in_order, note)


def frames_in_smiles_order(xyz: str, smiles: str,
                           max_mappings: int = MAX_MAPPINGS) -> List[str]:
    """*xyz* rewritten with its heavy atoms in the order of *smiles*.

    One text per symmetry mapping that places the stereo atoms or their
    neighbours differently (mappings that only permute other atoms read the
    same); hydrogens follow the heavy atoms. Empty when the bond graph of
    the coordinates is not the bond graph of the SMILES or cannot be read.
    """
    return stereo_graph_mapping(xyz, smiles, max_mappings).texts
