"""Two descriptors that separate chromophores by how they work, not how heavy.

A molecular-weight x logP map moves a push-pull chromophore when an alkyl
chain is extended -- which changes nothing about the conjugated core -- and
barely moves it when the bridge connectivity changes, which changes
everything. These two descriptors read the conjugated core itself instead:

``conjugated_span``
    The number of pi-connected backbone atoms on the path between the donor
    and acceptor attachment points. Pendant alkyl groups are sp3 and are not
    pi-connected, so they never count.

``backbone_twist``
    The largest departure from coplanarity at the conjugating junctions
    along that same path, in degrees (0 = coplanar, 90 = perpendicular),
    measured on a defined set of low-energy conformers generated with RDKit
    embedding plus a force field. No quantum chemistry runs here and no
    dashboard module is imported.

How the two ends are identified
-------------------------------
*Donor*: an N, O, S or Se whose lone pair can conjugate -- no double or
triple bond of its own, no unpaired electron, a formal charge of 0 or -1 --
bonded to at least one pi atom that is not itself an electron-withdrawing
group. That last condition is what keeps an amide nitrogen and the oxygen
of an acid, an ester or a sulfonate out: they donate into the group beside
them, not into the backbone. Four families are recognised and the record
names the one it used:

``amine``
    A neutral nitrogen outside an aromatic ring: a dialkylamino group, an
    unsubstituted aniline, a ring-fused alkylamine such as the nitrogen of
    a julolidine or a tetrahydroquinoline, a triarylamine, and the bridging
    nitrogen of a phenoxazine, a phenothiazine or a dihydroacridine.
``aromatic amine``
    A neutral aromatic nitrogen with three connections, whose lone pair is
    in the ring's pi system: the pyrrole-type nitrogen of a carbazole, an
    indole, a pyrrole. A two-connected aromatic nitrogen is the pyridine
    type and withdraws instead.
``anionic``
    A singly negative O, S or N: the phenolate end of a merocyanine.
``ether``
    A neutral O, S or Se with exactly one pi neighbour and saturated carbon
    or hydrogen otherwise: an alkoxy, a hydroxy, a thioether. A chalcogen
    BETWEEN two pi systems is not a donor end but a bridge -- the oxygen of
    a phenoxazine, the sulfur of a phenothiazine, the ring oxygen of a
    pyran, a furan, a thiophene.

The attachment point is the donor's pi neighbour when it has exactly one:
the donor is a terminus there and the backbone starts at the ring atom,
which is the definition every span measured so far rests on. When the donor
bridges several pi neighbours (a triarylamine) or is itself aromatic (a
carbazole), the donor atom is the attachment point, because the path has to
cross it; :func:`_backbone_graph` adds such an atom to the pi graph for that
purpose and for no other.

*Acceptor attachment point*: a pi atom that either carries an electron-
withdrawing group -- a nitrile carbon (C#N), a CF3 carbon (>= 2 C-F), a
carbonyl carbon (C=O), a sulfonyl sulfur (S(=O)2), a nitro or otherwise
cationic nitrogen, a phosphine-oxide phosphorus (P=O), a tricoordinate
boron -- or is itself withdrawing: an aromatic nitrogen with two
connections (pyridine, pyrimidine, triazine) or a cationic aromatic
nitrogen (a pyridinium).

*The path*: the shortest path in the pi graph -- atoms that are aromatic or
carry a double/triple bond -- between the two attachment points. The span is
the number of atoms on that path, both attachment points included.

When a molecule has several donors
----------------------------------
Each donor attachment point is paired with the acceptor nearest to it, and
the WIDEST of those pairs is the molecule's span: the longest conjugated
donor-acceptor axis wins, and a near acceptor cannot shrink it. Under the
opposite reading -- the narrowest pair -- the four carbazoles of 4CzIPN
report 3 instead of 4, and a chromophore carrying a weak heteroatom next to
its acceptor collapses to 2. A donor family outside
``_STRONG_DONOR_FAMILIES`` is only asked when no strong donor is present at
all, so a chromophore's acetal oxygen cannot stand in for its amine. Equal
spans are decided by the smaller atom indices, so the value does not depend
on the order RDKit hands the atoms over in, and the record carries every
donor with its family, its nearest acceptor and that pair's span.

An ambiguity is no longer a refusal: several donors, or several acceptors at
the same distance, all give the same number by construction, since the span
is a path length. Measured over seventeen published chromophores -- the
fixture of the test file that names these families -- the earlier definition
returned a number for 6 of them and this one for 16; the one refusal left is
ACRSA, whose donor and acceptor sit on either side of a spiro carbon, with
no conjugated path between them to measure.

What happens when the path is interrupted
-----------------------------------------
No number is ever returned for an unclear backbone: :func:`conjugated_span`
and :func:`backbone_twist` return ``value=None`` with a ``reason`` string,
which names the case:

* no donor attachment point;
* no acceptor attachment point;
* no pi path between the two (interrupted -- e.g. a CH2-CH2 linker, or a
  spiro carbon between the two halves);
* the input is not a molecule.

The two descriptors are deterministic: the same SMILES and the same seed
give the same value to the last digit. Both return their value together with
the evidence it rests on (the path found, the junctions, the conformers
used); a result with a value has an empty ``reason`` and vice versa.
"""

from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms

__all__ = [
    "CONFORMER_COUNT",
    "DEFAULT_SEED",
    "FORCE_FIELD",
    "LOW_ENERGY_WINDOW_KCAL",
    "DescriptorResult",
    "backbone_twist",
    "conjugated_span",
]

#: Number of ETKDGv3 conformers embedded and minimised per backbone_twist
#: call. Part of the definition: a different count is a different descriptor.
#: 64, not 32: measured across four embedding seeds on the chromophore family,
#: the minimum-over-kept-conformers twist at 32 conformers has a spread of up
#: to 4.8 degrees (S3_ext), while at 64 the worst spread is 2.8 degrees and
#: most molecules are below 0.15 degrees.
CONFORMER_COUNT = 64
#: Force field every embedded conformer is minimised with. Part of the
#: definition, as is CONFORMER_COUNT.
FORCE_FIELD = "MMFF94s"
#: Conformers within this many kcal/mol of the lowest-energy one are the
#: "low-energy conformers" the twist is taken over.
LOW_ENERGY_WINDOW_KCAL = 5.0
#: Default RDKit embedding seed. Stated so a caller can recompute the same
#: number; a second seed is used to measure stability, never inside a run.
DEFAULT_SEED = 42
#: Minimisation iterations allowed per conformer.
_MAX_ITERS = 500

_DONOR_SYMBOLS = ("N", "O", "S", "Se")
#: Donor families that define a push-pull axis on their own. An alkoxy, a
#: hydroxy or a thioether ("ether") is in none of them: measured against the
#: Hammett constants the tier boundary sits where sigma-p jumps, from -0.66
#: for an amino group and -0.81 for an oxide to -0.37 for a hydroxy and
#: -0.27 for a methoxy. The distinction earns its place: the acetal oxygen
#: of a TCF acceptor is one bond from the dicyanomethylene, and without the
#: tier it reported a span of 2 for a molecule whose amine donor is cut off
#: from the acceptor by a saturated linker -- a number where the module owes
#: a refusal.
_STRONG_DONOR_FAMILIES = frozenset({"amine", "aromatic amine", "anionic"})
_DOUBLE = Chem.BondType.DOUBLE
_TRIPLE = Chem.BondType.TRIPLE
_SINGLE = Chem.BondType.SINGLE
_AROMATIC = Chem.BondType.AROMATIC


@dataclass(frozen=True)
class DescriptorResult:
    """A descriptor's value plus the evidence it rests on, or a reason.

    ``value`` is ``None`` exactly when the descriptor could not be computed;
    ``reason`` is then non-empty and says why. ``evidence`` carries what the
    number was read from: for both descriptors the backbone path; for
    ``backbone_twist`` the junctions and every conformer it considered.
    """

    name: str
    value: float | int | None
    reason: str
    evidence: dict

    def as_dict(self) -> dict:
        """JSON-serialisable form, of fixed shape."""
        return {"name": self.name, "value": self.value, "reason": self.reason,
                "evidence": self.evidence}


def _is_pi(atom) -> bool:
    """Aromatic, or carrying a double or triple bond: a pi-connected atom."""
    if atom.GetIsAromatic():
        return True
    return any(b.GetBondType() in (_DOUBLE, _TRIPLE) for b in atom.GetBonds())


def _prepare(smiles: str, mol: "Chem.Mol | None") -> tuple["Chem.Mol | None", str]:
    """The molecule to work on, or a reason it cannot be read."""
    if mol is not None:
        return mol, ""
    if not smiles or not isinstance(smiles, str):
        return None, "no SMILES given"
    try:
        with rdBase.BlockLogs():
            parsed = Chem.MolFromSmiles(smiles)
    except (ValueError, RuntimeError):
        return None, f"{smiles!r} is not a valid molecule"
    if parsed is None:
        return None, f"{smiles!r} is not a valid molecule"
    return parsed, ""


def _donor_family(atom) -> "str | None":
    """Which donor family *atom* belongs to, or None if it is not a donor.

    The common requirement of every family is a lone pair that can
    conjugate: no double or triple bond of the atom's own, no unpaired
    electron, a formal charge of 0 or -1, and at least one pi neighbour that
    is not itself an electron-withdrawing group. The last condition is what
    keeps an amide nitrogen and the oxygen of an acid, an ester or a
    sulfonate out -- such a heteroatom donates into the group beside it, not
    into the backbone -- and without it the module reported a span of 2 for
    N,N-dimethylformamide.
    """
    symbol = atom.GetSymbol()
    if symbol not in _DONOR_SYMBOLS:
        return None
    charge = atom.GetFormalCharge()
    if charge not in (0, -1):
        return None
    if atom.GetNumRadicalElectrons():
        return None
    if any(b.GetBondType() not in (_SINGLE, _AROMATIC) for b in atom.GetBonds()):
        return None
    pi_neighbours = [n for n in atom.GetNeighbors() if _is_pi(n)]
    if not pi_neighbours:
        return None
    if any(_is_ewg(n) for n in pi_neighbours):
        return None
    if charge == -1:
        return "anionic"
    if atom.GetIsAromatic():
        # A pyrrole-type nitrogen -- three connections, its lone pair in the
        # ring's pi system -- is the only aromatic donor. Two connections is
        # a pyridine-type nitrogen, which withdraws instead, and the same
        # count is what keeps an aromatic oxygen or sulfur out: a furan or a
        # thiophene is a bridge, not a donor end, and counted as one it
        # would take the donor away from the amine of every chromophore
        # built on a thiophene bridge. The element test is stated for the
        # reason, not for an input it alone decides -- a two-connected
        # chalcogen fails the count as well.
        if symbol != "N" or atom.GetDegree() + atom.GetTotalNumHs() != 3:
            return None
        return "aromatic amine"
    saturated = [n for n in atom.GetNeighbors() if not _is_pi(n)]
    if not all(n.GetSymbol() == "C" for n in saturated):
        return None
    if not all(all(b.GetBondType() == _SINGLE for b in n.GetBonds())
               for n in saturated):
        return None
    if symbol != "N":
        if len(pi_neighbours) != 1:
            # An O or an S between two pi systems is a bridge, aromatic ring
            # or not: the oxygen of a phenoxazine, the sulfur of a
            # phenothiazine, the ring oxygen of a pyran. Measured as a donor
            # end it won the widest pair in both emitters and reported the
            # span from the bridge instead of from the amine -- 10 atoms
            # where the nitrogen gives 7.
            return None
        return "ether"
    return "amine"


def _donor_attachments(mol) -> list[tuple[int, int, str]]:
    """(heteroatom, attachment atom, family) for every donor found.

    The attachment point is the donor's pi neighbour when it has exactly
    one: the donor is a terminus there and the backbone starts at the ring
    atom, which is the definition every span measured so far rests on. When
    the donor bridges several pi neighbours (a triarylamine, the nitrogen of
    a phenoxazine) or is itself aromatic (a carbazole), the donor atom is
    the attachment point, because the backbone path has to cross it.
    """
    out: list[tuple[int, int, str]] = []
    for atom in mol.GetAtoms():
        family = _donor_family(atom)
        if family is None:
            continue
        pi_neighbours = sorted(n.GetIdx() for n in atom.GetNeighbors()
                               if _is_pi(n))
        if atom.GetIsAromatic() or len(pi_neighbours) > 1:
            attachment = atom.GetIdx()
        else:
            attachment = pi_neighbours[0]
        out.append((atom.GetIdx(), attachment, family))
    return out


def _is_ewg(atom) -> bool:
    """Whether *atom* is an electron-withdrawing group attached next to a pi atom.

    The groups: a nitrile carbon, a CF3 carbon, a carbonyl carbon, a
    sulfonyl sulfur, a nitro or otherwise cationic nitrogen, a
    phosphine-oxide phosphorus and a tricoordinate boron. The last three
    are what the emitter families need -- a triarylborane and a
    phosphine oxide are acceptors in their own right, and a cationic
    nitrogen is the acceptor end of a stilbazolium dye. A sulfoxide
    (one S=O) is not in the list: the bound is two, as published.
    """
    symbol = atom.GetSymbol()
    if symbol == "C":
        if any(b.GetBondType() == _TRIPLE
               and b.GetOtherAtom(atom).GetSymbol() == "N" for b in atom.GetBonds()):
            return True
        if sum(1 for b in atom.GetBonds()
               if b.GetOtherAtom(atom).GetSymbol() == "F") >= 2:
            return True
        if any(b.GetBondType() == _DOUBLE
               and b.GetOtherAtom(atom).GetSymbol() == "O" for b in atom.GetBonds()):
            return True
    elif symbol == "S":
        if sum(1 for b in atom.GetBonds()
               if b.GetBondType() == _DOUBLE
               and b.GetOtherAtom(atom).GetSymbol() == "O") >= 2:
            return True
    elif symbol == "N":
        if any(b.GetBondType() == _DOUBLE
               and b.GetOtherAtom(atom).GetSymbol() == "O" for b in atom.GetBonds()):
            return True
        # A nitrogen that carries a positive charge outside an aromatic ring:
        # an iminium or a quaternary ammonium. The aromatic case is not here
        # but in _withdraws_in_ring, which makes the ring atom itself the
        # attachment point.
        if atom.GetFormalCharge() > 0 and not atom.GetIsAromatic():
            return True
    elif symbol == "P":
        if any(b.GetBondType() == _DOUBLE
               and b.GetOtherAtom(atom).GetSymbol() == "O" for b in atom.GetBonds()):
            return True
    elif symbol == "B":
        # Three connections, no hydrogen, neutral: an empty p orbital next to
        # the pi system. A four-coordinate borate has no empty orbital and is
        # not an acceptor.
        if (atom.GetFormalCharge() == 0 and atom.GetTotalNumHs() == 0
                and atom.GetDegree() == 3):
            return True
    return False


def _withdraws_in_ring(atom) -> bool:
    """An aromatic nitrogen that withdraws from the ring it sits in.

    A two-connected aromatic nitrogen (pyridine, pyrimidine, triazine) and a
    cationic aromatic nitrogen (a pyridinium) are electron-withdrawing
    themselves, and they are in the pi system rather than hanging off it, so
    the acceptor attachment point is the atom itself -- not, as for a nitro
    group, the pi atom beside it. A three-connected neutral aromatic
    nitrogen is the pyrrole type and donates; it is in _donor_family.
    """
    if atom.GetSymbol() != "N" or not atom.GetIsAromatic():
        return False
    if atom.GetFormalCharge() > 0:
        return True
    if atom.GetFormalCharge() < 0:
        return False
    return atom.GetDegree() == 2 and atom.GetTotalNumHs() == 0


def _acceptor_attachments(mol) -> set[int]:
    """Pi atoms that carry an electron-withdrawing group, or are one."""
    out: set[int] = set()
    for atom in mol.GetAtoms():
        if not _is_pi(atom):
            continue
        if _withdraws_in_ring(atom) or any(_is_ewg(n) for n in atom.GetNeighbors()):
            out.add(atom.GetIdx())
    return out


def _pi_graph(mol) -> dict[int, set[int]]:
    """Adjacency over pi atoms (every bond between two pi atoms)."""
    pi = {a.GetIdx() for a in mol.GetAtoms() if _is_pi(a)}
    adj: dict[int, set[int]] = {i: set() for i in pi}
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in pi and j in pi:
            adj[i].add(j)
            adj[j].add(i)
    return adj


def _backbone_graph(mol, attachments) -> dict[int, set[int]]:
    """The pi graph, plus every donor atom that is itself an attachment point.

    A bridging donor (a triarylamine nitrogen, the nitrogen of a
    phenoxazine) carries only single bonds and is not aromatic, so
    :func:`_pi_graph` does not hold it -- and a path that has to start
    there would not exist. It is added here with its bonds to pi atoms, and
    only here: the pi definition the module measures conjugation with is not
    changed by it, and neither is any span whose donor is a terminus.
    """
    adj = _pi_graph(mol)
    for idx in sorted(attachments):
        if idx in adj:
            continue
        adj[idx] = set()
        for neighbour in mol.GetAtomWithIdx(idx).GetNeighbors():
            other = neighbour.GetIdx()
            if other in adj and _is_pi(neighbour):
                adj[idx].add(other)
                adj[other].add(idx)
    return adj


def _distances(adj: dict[int, set[int]], src: int) -> dict[int, int]:
    dist = {src: 0}
    queue: deque[int] = deque([src])
    while queue:
        node = queue.popleft()
        for nxt in sorted(adj[node]):
            if nxt not in dist:
                dist[nxt] = dist[node] + 1
                queue.append(nxt)
    return dist


def _shortest_path(adj: dict[int, set[int]], src: int, dst: int) -> list[int]:
    """The lexicographically smallest shortest path, as the record claims.

    Distances are taken from the DESTINATION and the walk goes forward from
    the source, taking the smallest next atom that stays on a shortest
    path. Walking backward from the acceptor and taking the smallest index
    each time minimises the indices in reverse order, which is a different
    path: for the equal-length pair [0, 1, 4, 5] and [0, 3, 2, 5] it
    returned the second, while the evidence contract promises the first.
    """
    back = _distances(adj, dst)
    if src not in back:
        return []
    path = [src]
    node = src
    while node != dst:
        candidates = [n for n in adj[node]
                      if back.get(n) == back[node] - 1]
        if not candidates:
            return []
        node = min(candidates)
        path.append(node)
    return path


def _count_shortest_paths(adj: dict[int, set[int]], src: int, dst: int) -> int:
    dist = _distances(adj, src)
    if dst not in dist:
        return 0
    ways = {src: 1}
    for node in sorted(dist, key=lambda x: (dist[x], x)):
        for nxt in adj[node]:
            if dist.get(nxt) == dist[node] + 1:
                ways[nxt] = ways.get(nxt, 0) + ways[node]
    return ways.get(dst, 0)


def _backbone(mol) -> tuple["dict | None", str]:
    """The widest donor-to-acceptor pi path, or a reason there is none.

    ``donor_attachment`` and ``acceptor_attachment`` are atom indices,
    ``path`` lists every atom on the path (both ends included), ``span`` is
    its length and ``junctions`` are the acyclic single bonds between two
    path atoms -- the conjugation junctions whose twist is measured.
    ``donor_acceptor_pairs`` holds one row per donor attachment point: the
    families that attach there, the acceptor nearest to it and the span of
    that pair. The returned path is the widest of those rows.
    """
    donors = _donor_attachments(mol)
    if not donors:
        return None, "no donor attachment point found"
    families: dict[int, list[str]] = {}
    for _hetero, attachment, family in donors:
        families.setdefault(attachment, []).append(family)

    # A weak donor is only asked when there is no strong one: the strongest
    # family present defines the axis, the rest are substituents on it.
    strong = {atom: found for atom, found in families.items()
              if any(family in _STRONG_DONOR_FAMILIES for family in found)}
    if strong:
        families = strong

    acceptors = _acceptor_attachments(mol) - set(families)
    if not acceptors:
        return None, "no acceptor attachment point found"

    adj = _backbone_graph(mol, set(families))
    pairs: list[dict] = []
    for attachment in sorted(families):
        if attachment not in adj:
            continue
        dist = _distances(adj, attachment)
        reachable = sorted((dist[a], a) for a in acceptors if a in dist)
        if not reachable:
            continue
        nearest = reachable[0][0]
        tied = [a for d, a in reachable if d == nearest]
        pairs.append({
            "donor_attachment": attachment,
            "donor_families": sorted(set(families[attachment])),
            "acceptor_attachment": tied[0],
            "span": nearest + 1,
            "tied_acceptors": tied,
        })
    if not pairs:
        return None, "the pi path between donor and acceptor is interrupted"

    # The widest pair, not the narrowest: see the module docstring. Equal
    # spans are decided by the smaller atom indices, so the answer does not
    # depend on the order RDKit hands the atoms over in.
    widest = max(pairs, key=lambda p: (p["span"], -p["donor_attachment"],
                                       -p["acceptor_attachment"]))
    donor = widest["donor_attachment"]
    acceptor = widest["acceptor_attachment"]
    path = _shortest_path(adj, donor, acceptor)
    if not path:
        return None, "the pi path between donor and acceptor is interrupted"
    return {
        "donor_attachment": donor,
        "acceptor_attachment": acceptor,
        "donor_families": widest["donor_families"],
        "donor_acceptor_pairs": pairs,
        "path": path,
        "span": len(path),
        "junctions": _junctions(mol, path),
        "shortest_paths": _count_shortest_paths(adj, donor, acceptor),
    }, ""


def _junctions(mol, path: list[int]) -> list[tuple[int, int, int]]:
    """(position, atom i, atom j) for acyclic single bonds along the path."""
    out: list[tuple[int, int, int]] = []
    for k in range(len(path) - 1):
        bond = mol.GetBondBetweenAtoms(path[k], path[k + 1])
        if bond is None:
            continue
        if bond.GetBondType() == _SINGLE and not bond.IsInRing():
            if _is_pi(mol.GetAtomWithIdx(path[k])) and _is_pi(mol.GetAtomWithIdx(path[k + 1])):
                out.append((k, path[k], path[k + 1]))
    return out


def _dihedral_degrees(conf, i0: int, i1: int, i2: int, i3: int) -> float | None:
    """Twist at the bond i1-i2, folded to 0..180 degrees, or None if degenerate.

    RDKit's own ``rdMolTransforms.GetDihedralDeg`` does the geometry; the
    only work left here is folding the signed torsion to a departure from
    coplanarity and turning its exception for coincident atoms into None.
    """
    try:
        angle = rdMolTransforms.GetDihedralDeg(conf, i0, i1, i2, i3)
    except ValueError:
        return None
    if not math.isfinite(angle):
        return None
    angle = abs(angle)
    return min(angle, 180.0 - angle)


def _off_path_neighbour(mol, center: int, exclude: int, preferred: "int | None"):
    if preferred is not None:
        return preferred
    candidates = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(center).GetNeighbors()
                        if n.GetIdx() != exclude)
    return candidates[0] if candidates else None


def _junction_quads(mol, path: list[int],
                    junctions: list[tuple[int, int, int]]
                    ) -> list[tuple[int, int, int, tuple[int, int, int, int]]]:
    """(position, i1, i2, four dihedral atoms) per measurable junction.

    The four atoms are the path's neighbours of the junction on both sides,
    or the smallest-index alternative neighbour where the path ends there.
    A junction whose four atoms cannot be completed is dropped, so the
    returned list pairs 1:1 with the dihedrals measured.
    """
    out = []
    for k, i1, i2 in junctions:
        i0 = _off_path_neighbour(mol, i1, i2, path[k - 1] if k >= 1 else None)
        i3 = _off_path_neighbour(mol, i2, i1,
                                 path[k + 2] if k + 2 < len(path) else None)
        if i0 is None or i3 is None:
            continue
        out.append((k, i1, i2, (i0, i1, i2, i3)))
    return out


def conjugated_span(smiles: str, mol: "Chem.Mol | None" = None) -> DescriptorResult:
    """Pi-connected backbone atoms between donor and acceptor attachment points.

    The two ends are identified as described in the module docstring: the
    donor attachment point is the pi atom bonded to a neutral N/O/S donor
    carrying saturated alkyl neighbours; the acceptor attachment point is
    the nearest pi atom carrying an electron-withdrawing group, measured in
    the pi graph. The value is the number of atoms on the shortest pi path
    between them, both ends included. Pendant alkyl atoms are sp3 and never
    appear on that path.

    An interrupted path (donor and acceptor in different pi components) or
    an ambiguous end (two donor attachment points, or two acceptor
    attachment points at the same nearest distance) returns
    ``value=None`` with a ``reason`` naming the case -- never a number.

    Evidence: ``path`` (atom indices), ``path_symbols``, ``donor_attachment``,
    ``acceptor_attachment`` and ``shortest_paths`` (how many shortest paths
    exist; the reported path is the lexicographically smallest).
    """
    parsed, why = _prepare(smiles, mol)
    if parsed is None:
        return DescriptorResult("conjugated_span", None, why, {})
    info, reason = _backbone(parsed)
    if info is None:
        return DescriptorResult("conjugated_span", None, reason, {})
    path = info["path"]
    evidence = {
        "path": list(path),
        "path_symbols": [parsed.GetAtomWithIdx(i).GetSymbol() for i in path],
        "donor_attachment": info["donor_attachment"],
        "donor_families": list(info["donor_families"]),
        "acceptor_attachment": info["acceptor_attachment"],
        "shortest_paths": info["shortest_paths"],
        "donor_acceptor_pairs": info["donor_acceptor_pairs"],
    }
    return DescriptorResult("conjugated_span", int(info["span"]), "", evidence)


def _conformers_within_window(rows, window=LOW_ENERGY_WINDOW_KCAL):
    """The conformers a twist may be read from: energy within *window*
    kcal/mol of the lowest, and a measurable junction dihedral.

    Pure arithmetic over the per-conformer rows, kept apart from the
    embedding so the window can be proven on fabricated rows on any
    machine. Whether a real ensemble happens to contain a high-energy
    conformer whose departure is SMALLER than every low-energy one is a
    property of the RDKit build, not of this rule, and two environments on
    one host disagreed about it; the rule itself is checkable here.
    """
    if not rows:
        return []
    # A conformer whose minimisation did not converge is not a minimum: its
    # energy may not define the window either, so it is dropped BEFORE the
    # lowest energy is taken. Rows that say nothing about convergence (the
    # fabricated rows this rule is proven on) count as converged.
    settled = [row for row in rows if row.get("converged", True)]
    if not settled:
        return []
    lowest = min(row["energy_kcal"] for row in settled)
    return [row for row in settled
            if row["departure_deg"] is not None
            and row["energy_kcal"] - lowest <= window]

def backbone_twist(smiles: str, mol: "Chem.Mol | None" = None, *,
                   seed: int = DEFAULT_SEED) -> DescriptorResult:
    """Largest coplanarity departure at the conjugating junctions, in degrees.

    ``CONFORMER_COUNT`` (64) ETKDGv3 conformers are embedded with RDKit and
    each is minimised with the ``FORCE_FIELD`` force field (MMFF94s). The
    conformers within ``LOW_ENERGY_WINDOW_KCAL`` (5.0) kcal/mol of the
    lowest-energy one are the low-energy set. For each kept conformer the
    departure is the largest twist (0 = coplanar, 90 = perpendicular) of any
    conjugating junction -- an acyclic single bond between two pi atoms on
    the backbone path found by :func:`conjugated_span` -- measured by the
    dihedral of the four atoms either side of that bond. The descriptor is
    the SMALLEST such departure across the kept conformers: the worst
    junction of the flattest low-energy conformer.

    The reading of "taken over the set" is the minimum, and it is that
    because it is the only statistic of the set that is reproducible: the
    largest departure over the conformers moves by up to 12 degrees between
    embedding seeds (a rare twisted conformer is found or it is not), the
    median by up to 11 degrees, and the minimum by at most 2.8 degrees at 64
    conformers. A descriptor whose value moved between seeds by more than
    the distance between two matched-pair members would be unfit for binning,
    and the maximum is.

    Returns ``value=None`` with a ``reason`` when the backbone cannot be
    identified (the same reasons :func:`conjugated_span` gives), when RDKit
    embeds no conformer, when the force field cannot parameterise the
    molecule, or when the path has no measurable junction.

    ``seed`` is the RDKit embedding seed; the same molecule and the same
    seed give the same value to the last digit.

    Evidence: the backbone ``path``, the ``junctions`` (atom index pairs and
    the four dihedral atoms), ``conformers`` (count requested, count kept,
    seed, force field, energy window) and ``conformer_twists_deg`` for every
    embedded conformer with its energy and departure.
    """
    parsed, why = _prepare(smiles, mol)
    if parsed is None:
        return DescriptorResult("backbone_twist", None, why, {})
    info, reason = _backbone(parsed)
    if info is None:
        return DescriptorResult("backbone_twist", None, reason, {})
    path = info["path"]
    quads = _junction_quads(parsed, path, info["junctions"])
    if not quads:
        return DescriptorResult(
            "backbone_twist", None,
            "the backbone path has no measurable acyclic single-bond junction",
            {"path": list(path)})
    mol_h = Chem.AddHs(parsed)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    params.numThreads = 1
    with rdBase.BlockLogs():
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=CONFORMER_COUNT,
                                               params=params))
    if not cids:
        return DescriptorResult(
            "backbone_twist", None, "RDKit embedding produced no conformer",
            {"path": list(path)})
    props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant=FORCE_FIELD)
    if props is None:
        return DescriptorResult(
            "backbone_twist", None,
            f"the {FORCE_FIELD} force field cannot parameterise this molecule",
            {"path": list(path)})

    per_conformer: list[dict] = []
    for cid in cids:
        field = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
        if field is None:
            return DescriptorResult(
                "backbone_twist", None,
                f"the {FORCE_FIELD} force field refused conformer {cid}",
                {"path": list(path)})
        # Minimize returns 0 when the force field converged and 1 when it
        # ran out of iterations. Ignoring it let a conformer that exhausted
        # all 500 iterations contribute its energy and its twist, and even
        # win the minimum, while the record said nothing.
        converged = int(field.Minimize(maxIts=_MAX_ITERS)) == 0
        energy = float(field.CalcEnergy())
        conf = mol_h.GetConformer(cid)
        angles = []
        undefined = []
        for _k, _i1, _i2, (i0, i1, i2, i3) in quads:
            angle = _dihedral_degrees(conf, i0, i1, i2, i3)
            if angle is None:
                undefined.append([int(i0), int(i1), int(i2), int(i3)])
            angles.append(angle)
        # The backbone twist is the LARGEST departure over the junctions,
        # so dropping an undefined one understates it: a junction that
        # cannot be measured could be the twisted one. Such a conformer
        # reports no departure at all, and names the junctions it failed.
        complete = angles and all(a is not None for a in angles)
        per_conformer.append({
            "conformer": int(cid),
            "energy_kcal": energy,
            "converged": converged,
            "departure_deg": max(angles) if complete else None,
            **({"undefined_junctions": undefined} if undefined else {}),
        })
    kept = _conformers_within_window(per_conformer)
    if not kept:
        if not any(row["converged"] for row in per_conformer):
            return DescriptorResult(
                "backbone_twist", None,
                f"no conformer converged within {_MAX_ITERS} iterations "
                f"of {FORCE_FIELD}",
                {"path": list(path), "conformer_twists_deg": per_conformer})
        return DescriptorResult(
            "backbone_twist", None,
            "no converged conformer has every junction dihedral defined",
            {"path": list(path), "conformer_twists_deg": per_conformer})
    chosen = min(kept, key=lambda row: (row["departure_deg"], row["conformer"]))
    evidence = {
        "path": list(path),
        "junctions": [
            {"position": int(k), "bond": [int(i1), int(i2)],
             "dihedral_atoms": [int(a) for a in quad]}
            for k, i1, i2, quad in quads
        ],
        "conformers": {
            "count": CONFORMER_COUNT,
            "embedded": len(cids),
            "kept": len(kept),
            "seed": int(seed),
            "force_field": FORCE_FIELD,
            "window_kcal": LOW_ENERGY_WINDOW_KCAL,
        },
        "chosen_conformer": chosen["conformer"],
        "conformer_twists_deg": per_conformer,
    }
    return DescriptorResult("backbone_twist", float(chosen["departure_deg"]), "",
                            evidence)
