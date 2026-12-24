"""Stereo gate for the global-optimiser stage (GOAT / MLIP GOAT / CREST).

CONTROL key ``global_opt_stereo_gate`` = off | report | pick (default off).

The gate takes the SMILES and the structures a conformer search returned and
says, per structure, one of three things: its double-bond E/Z and tetrahedral
R/S are the ones the SMILES orders (match), they are not (flipped), or the
gate cannot tell (undecidable). Only "flipped" ever changes what a stage
does; "undecidable" leaves the search result as it is, with a warning.

Every stereo judgement is made by
delfin.weddell.detectors.stereo_consistency.stereo_consistency_report (the
WEDDELL judge's own reader -- no second stereo perception here). That reader
pairs the heavy atoms of the coordinates with the heavy atoms of the SMILES
per element in file order, and a SMILES names a molecule, not an atom order.
The gate therefore maps each frame onto the SMILES by its bond graph
(elements, hydrogen counts, connectivity read from the coordinates) and hands
the reader the heavy atoms in SMILES order.

  * Symmetry. A molecule may map onto itself in many ways, and a mapping
    that exchanges two stereo elements can read a correct frame as flipped.
    A frame matches when ONE mapping matches. The reader's answer depends
    on a mapping only through the stereo atoms and their neighbours, so the
    gate asks directly where the symmetry can put THOSE atoms and reads one
    mapping per answer. That comes from the SMILES once (one mapping of the
    frame onto the SMILES, then the symmetry of the SMILES). Symmetry that
    moves no stereo atom -- CF3 and tBu groups, phenyl flips, equivalent
    arms -- costs nothing. The number of placements is bounded
    (MAX_MAPPINGS); a frame without a match after a search that reached
    the bound is undecidable, not flipped.
  * No mapping, no verdict. When the bond graph of the frame is not the
    bond graph of the SMILES (another species, another hydrogen count on an
    atom, a broken or stretched bond, a metal-ligand bond the connectivity
    perception does not see) the frame is undecidable. The file order is
    never used for a verdict: it was measured to read a correct frame as
    flipped and a flipped one as correct.
  * A reader error (it could not build its 3D molecule, the stereo
    assignment failed) is undecidable as well.
  * Stereo the reader does not cover is never a match. The reader reads
    centres with a CIP label and double bonds. A SMILES may order more:
    cis/trans on a ring (atoms with a chiral mark and no CIP label), or
    the stereo of cumulated double bonds of any length, which the parser
    drops (an axis for an even number of double bonds, as in an allene;
    cis/trans for an odd number, as in a butatriene). A chain end with two
    equal groups has neither. Because the parser drops these marks, any
    mark in the text counts as ordering such a chain. Atropisomers cannot
    be written in SMILES and are not seen at all. For such
    a SMILES the gate answers "flipped" when the covered part is flipped
    and "undecidable" otherwise. A declared double bond or centre whose
    stereo gets no label from the frame is
    undecidable too.

Why not the judge's own structure mapping
(weddell.detectors.find_ml_bond_length._structure_mapping): it starts with
an identity fast path that trusts the file order whenever the element
sequence fits (the very assumption that fails here), and its graph step
returns ONE isomorphism of an element-only graph.

Ensemble reading is REUSED, not reimplemented: ensembles are parsed by
delfin.analysis_tools.pre_gxtb_sp_workflow.prescreen.read_ensemble (the
existing multi-frame XYZ reader: atom-order-validated frames, GOAT energy
from the first comment token) and serialized back through xyz_string.
The only thing added is a fallback for ``energy=``-labelled comment lines
the GOAT reader leaves unread. A file that reader refuses is an ensemble
the gate cannot judge, not an error of the stage.
"""
from __future__ import annotations

import functools
import json
import logging
import re
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from delfin.analysis_tools.pre_gxtb_sp_workflow.prescreen import (
    read_ensemble as _read_goat_ensemble,
    xyz_string as _goat_xyz_string,
)
from delfin.weddell.detectors.stereo_consistency import (
    _xyz_to_rdkit_mol_with_coords,
    stereo_consistency_report,
)

__all__ = ["gate_frames", "pick_matching_frame", "energy_of", "read_ensemble",
           "apply_gate", "frames_in_smiles_order"]

_ENERGY_LABEL_RE = re.compile(
    r"energy\s*[=:]\s*(-?\d+(?:\.\d+)?(?:[eE]-?\d+)?)", re.IGNORECASE)
_ATOM_LINE_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+"
    r"(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*$")

#: Bound on the placements of the stereo-relevant atoms the symmetry of one
#: SMILES is searched for (once per SMILES, not per frame). Ordinary
#: molecules have one to a few. A frame that finds no match after a search
#: that reached the bound is undecidable.
MAX_MAPPINGS = 20_000

#: Label offset of a pinned atom in the symmetry search (above any class).
_PIN = 1_000_000


def energy_of(frame) -> Optional[float]:
    energy = frame.get("energy")
    if energy is None:
        return None
    try:
        return float(energy)
    except (TypeError, ValueError):
        return None


def _stereo_gate_heavy_graph(mol, hydrogens_of):
    """Element + hydrogen-count graph of the heavy atoms of *mol*, all bonds
    single; returns (graph, heavy atom indices of mol in graph order).

    The hydrogen count is stored as isotope label count + 1: a label of 0
    would match any label in a substructure search, and an atom the SMILES
    gives no hydrogen must not match one that carries one.
    """
    from rdkit import Chem

    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    position = {idx: k for k, idx in enumerate(heavy)}
    graph = Chem.RWMol()
    for idx in heavy:
        atom = mol.GetAtomWithIdx(idx)
        node = Chem.Atom(atom.GetAtomicNum())
        node.SetNoImplicit(True)
        node.SetIsotope(int(hydrogens_of(atom)) + 1)
        graph.AddAtom(node)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in position and b in position:
            graph.AddBond(position[a], position[b], Chem.BondType.SINGLE)
    out = graph.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out, heavy


def _stereo_gate_cumulenes(template) -> Tuple[int, int]:
    """Chains of two or more cumulated double bonds that have stereo: (number
    with an axis, number with cis/trans).

    A chain has stereo when each of its two end atoms carries two groups
    that differ (symmetry class; a hydrogen is a group). An even number of
    double bonds (allene) turns the two end planes against each other -- an
    axis; an odd number (butatriene) leaves them in one plane -- cis/trans.
    """
    from rdkit import Chem

    def doubles(atom):
        return [b for b in atom.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE]

    inner = {a.GetIdx() for a in template.GetAtoms()
             if a.GetDegree() == 2 and len(doubles(a)) == 2}
    if not inner:
        return 0, 0
    ranks = list(Chem.CanonicalRankAtoms(template, breakTies=False))

    def end_has_two_different_groups(end, chain_neighbour):
        if end.GetTotalDegree() != 3:
            return False
        groups = [ranks[n.GetIdx()] for n in end.GetNeighbors()
                  if n.GetIdx() != chain_neighbour]
        groups += [-1] * end.GetTotalNumHs()
        return len(groups) == 2 and groups[0] != groups[1]

    axial = planar = 0
    seen = set()
    for start in sorted(inner):
        if start in seen:
            continue
        run, stack, ends = set(), [start], []
        while stack:
            idx = stack.pop()
            if idx in run:
                continue
            run.add(idx)
            for bond in doubles(template.GetAtomWithIdx(idx)):
                other = bond.GetOtherAtomIdx(idx)
                if other in inner:
                    stack.append(other)
                else:
                    ends.append((template.GetAtomWithIdx(other), idx))
        seen |= run
        if len(ends) != 2 or not all(end_has_two_different_groups(e, n)
                                     for e, n in ends):
            continue
        if (len(run) + 1) % 2 == 0:
            axial += 1
        else:
            planar += 1
    return axial, planar


@functools.lru_cache(maxsize=32)
def _stereo_gate_declared(smiles: str):
    """What the SMILES orders, in the reader's terms, or None for a SMILES
    that cannot be read: (template, centres the reader covers, double bonds
    the reader covers, the stereo the reader does not cover -- one sentence
    per cause)."""
    from rdkit import Chem

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        return None
    centres = tuple(idx for idx, _tag in
                    Chem.FindMolChiralCenters(template, includeUnassigned=False))
    bonds = tuple((b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                  for b in template.GetBonds()
                  if b.GetStereo() not in (Chem.BondStereo.STEREONONE,
                                           Chem.BondStereo.STEREOANY))
    uncovered = tuple(a.GetIdx() for a in template.GetAtoms()
                      if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                      and a.GetIdx() not in centres)
    reasons = []
    if uncovered:
        reasons.append(f"{len(uncovered)} atom(s) with a chiral mark that has "
                       "no CIP label (such as cis/trans on a ring)")
    # Stereo RDKit drops when it parses a SMILES: that of cumulated double
    # bonds. The marks are gone from the parsed molecule, so the text decides
    # whether the SMILES orders anything at all.
    if any(mark in smiles for mark in "@/\\"):
        axial, planar = _stereo_gate_cumulenes(template)
        if axial:
            reasons.append(f"{axial} chain(s) of cumulated double bonds with "
                           "an axis (allene-like)")
        if planar:
            reasons.append(f"{planar} chain(s) of cumulated double bonds with "
                           "cis/trans (butatriene-like)")
    return template, centres, bonds, tuple(reasons)


def _stereo_gate_relevant_atoms(template) -> List[int]:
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
def _stereo_gate_symmetry(smiles: str, max_mappings: int):
    """What one SMILES contributes to every frame judged against it:
    (heavy graph, symmetry mappings, whether their search hit its bound), or
    None for a SMILES that cannot be read.

    The symmetry mappings are the ways the molecule maps onto itself, one
    per distinct placement of the stereo-relevant atoms. They are found
    from those atoms outward, not by listing every symmetry:

      1. every atom gets its symmetry class (canonical rank, ties kept);
      2. the relevant atoms, with the bonds among them, are searched in the
         class-labelled molecule -- each hit is a placement the symmetry
         might allow;
      3. a placement counts when ONE full mapping of the molecule onto
         itself has it (the relevant atoms pinned, one search each).

    Symmetry that moves no relevant atom never enters: three trityl ethers
    beside one double bond give one mapping, two C(CF3)3 ends two.
    """
    from rdkit import Chem

    declared = _stereo_gate_declared(smiles)
    if declared is None:
        return None
    template = declared[0]
    wanted, wanted_heavy = _stereo_gate_heavy_graph(
        template, lambda a: a.GetTotalNumHs())
    position = {idx: k for k, idx in enumerate(wanted_heavy)}
    relevant = [position[i] for i in _stereo_gate_relevant_atoms(template)
                if i in position]
    identity = tuple(range(wanted.GetNumAtoms()))
    if not relevant:
        return wanted, (identity,), False

    ranks = list(Chem.CanonicalRankAtoms(wanted, breakTies=False))
    classed = Chem.RWMol(wanted)
    for atom in classed.GetAtoms():
        atom.SetIsotope(1 + int(ranks[atom.GetIdx()]))
    local = Chem.RWMol()
    slot = {}
    for k in relevant:
        node = Chem.Atom(classed.GetAtomWithIdx(k).GetAtomicNum())
        node.SetNoImplicit(True)
        node.SetIsotope(classed.GetAtomWithIdx(k).GetIsotope())
        slot[k] = local.AddAtom(node)
    for bond in classed.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in slot and b in slot:
            local.AddBond(slot[a], slot[b], Chem.BondType.SINGLE)
    local = local.GetMol()
    local.UpdatePropertyCache(strict=False)
    whole = classed.GetMol()
    whole.UpdatePropertyCache(strict=False)
    placements = whole.GetSubstructMatches(local, uniquify=False,
                                           maxMatches=max_mappings)

    symmetry = []
    for placement in placements:
        if all(placement[slot[k]] == k for k in relevant):
            symmetry.append(identity)
            continue
        pinned_from = Chem.RWMol(whole)
        pinned_onto = Chem.RWMol(whole)
        for n, k in enumerate(relevant):
            pinned_from.GetAtomWithIdx(k).SetIsotope(_PIN + n)
            pinned_onto.GetAtomWithIdx(placement[slot[k]]).SetIsotope(_PIN + n)
        full = pinned_onto.GetMol().GetSubstructMatch(pinned_from.GetMol())
        if full:
            symmetry.append(tuple(full))
    if identity not in symmetry:
        symmetry.insert(0, identity)
    return wanted, tuple(symmetry), len(placements) >= max_mappings


def _stereo_gate_mapped_frames(xyz: str, smiles: str,
                               max_mappings: int) -> Tuple[List[str], bool]:
    """(*xyz* rewritten in SMILES order, once per symmetry mapping that
    places the stereo-relevant atoms differently; whether the symmetry
    search hit its bound)."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    lines = [ln for ln in str(xyz or "").splitlines() if _ATOM_LINE_RE.match(ln)]
    if not lines:
        return [], False
    try:
        known = _stereo_gate_symmetry(smiles, max_mappings)
        if known is None:
            return [], False
        wanted, symmetry, bound_reached = known
        block = f"{len(lines)}\n\n" + "\n".join(lines) + "\n"
        mol = Chem.MolFromXYZBlock(block)
        if mol is None:
            return [], False
        rdDetermineBonds.DetermineConnectivity(mol)
        geometry, heavy = _stereo_gate_heavy_graph(
            mol, lambda a: sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1))
        if (geometry.GetNumAtoms() != wanted.GetNumAtoms()
                or geometry.GetNumBonds() != wanted.GetNumBonds()):
            return [], False
        onto = geometry.GetSubstructMatch(wanted)
    except Exception:  # noqa: BLE001 - no mapping is an answer, not a failure
        return [], False
    if not onto:
        return [], False
    hydrogens = [ln for ln in lines if _ATOM_LINE_RE.match(ln).group(1) == "H"]
    out: List[str] = []
    for mapping in symmetry:
        body = [lines[heavy[onto[k]]] for k in mapping] + hydrogens
        out.append(f"{len(body)}\nheavy atoms in SMILES order\n" + "\n".join(body) + "\n")
    return out, bound_reached


def frames_in_smiles_order(xyz: str, smiles: str,
                           max_mappings: int = MAX_MAPPINGS) -> List[str]:
    """*xyz* rewritten with its heavy atoms in the order of *smiles*.

    One text per symmetry mapping that places the stereo atoms or their
    neighbours differently (mappings that only permute other atoms read the
    same); hydrogens follow the heavy atoms. Empty when the bond graph of
    the coordinates is not the bond graph of the SMILES or cannot be read.
    """
    return _stereo_gate_mapped_frames(xyz, smiles, max_mappings)[0]


def _stereo_gate_undecidable(detail: str, mapping: str = "none") -> dict:
    return {"matches_smiles": False, "undecidable": True,
            "mismatched_bonds": [], "mismatched_centers": [],
            "atom_mapping": mapping, "detail": detail}


def _stereo_gate_bonds_unread(text: str, smiles: str, bonds) -> int:
    """How many declared double bonds have no stereo readable from *text*.

    The reader lets such a bond pass (nothing contradicts the SMILES). For
    the gate it is not a match. (A bond twisted to exactly 90 degrees still
    gets a label from the 3D assignment; that case is not caught here.)
    Same construction as the reader's: its 3D molecule, stereo from 3D.
    """
    from rdkit import Chem

    mol_3d, ok = _xyz_to_rdkit_mol_with_coords(text, smiles)
    if not ok or mol_3d is None:
        return len(bonds)
    Chem.AssignStereochemistryFrom3D(mol_3d)
    unread = 0
    for begin, end in bonds:
        bond = mol_3d.GetBondBetweenAtoms(begin, end)
        if bond is None or bond.GetStereo() in (Chem.BondStereo.STEREONONE,
                                                Chem.BondStereo.STEREOANY):
            unread += 1
    return unread


def _stereo_gate_read_one(text: str, smiles: str, bonds) -> Tuple[str, dict]:
    """One mapping read by the reader: ("match" | "flipped" | "unread", report).

    flipped: at least one declared centre or bond has the other label.
    unread: nothing contradicts the SMILES, but the reader failed or a
    declared element has no label in the frame.
    """
    report = stereo_consistency_report(text, smiles)
    if report.get("error") or report.get("ok") is None:
        return "unread", report
    opposite = ([c for c in report.get("mismatched_centers", [])
                 if c.get("actual") != "none"]
                + [b for b in report.get("mismatched_bonds", [])
                   if b.get("actual") != "missing"])
    if opposite:
        return "flipped", report
    if report.get("ok") is not True:
        return "unread", report
    if bonds and _stereo_gate_bonds_unread(text, smiles, bonds):
        return "unread", report
    return "match", report


def _stereo_gate_frame_verdict(xyz: str, smiles: str) -> dict:
    declared = _stereo_gate_declared(smiles)
    if declared is None:
        return _stereo_gate_undecidable("smiles parse failed")
    _template, centres, bonds, uncovered = declared
    if not centres and not bonds and not uncovered:
        # the SMILES orders no stereo: nothing can be flipped
        return {"matches_smiles": True, "undecidable": False,
                "mismatched_bonds": [], "mismatched_centers": [],
                "atom_mapping": "not_needed"}
    not_covered = "; ".join(uncovered) + ": not covered by the reader"
    if not centres and not bonds:
        return _stereo_gate_undecidable(not_covered)
    mapped, bound_reached = _stereo_gate_mapped_frames(xyz, smiles, MAX_MAPPINGS)
    if not mapped:
        return _stereo_gate_undecidable(
            "no bond-graph mapping of the frame onto the SMILES (another "
            "species, another hydrogen count, another connectivity, or a "
            "bond not read)")
    flipped = None
    unread = None
    for text in mapped:
        state, report = _stereo_gate_read_one(text, smiles, bonds)
        if state == "match":
            if uncovered:
                return _stereo_gate_undecidable(
                    "the covered stereo matches; " + not_covered, "graph")
            return {"matches_smiles": True, "undecidable": False,
                    "mismatched_bonds": [], "mismatched_centers": [],
                    "atom_mapping": "graph"}
        if state == "flipped" and flipped is None:
            flipped = report
        if state == "unread" and unread is None:
            unread = report
    if unread is not None or flipped is None:
        return _stereo_gate_undecidable(
            str((unread or {}).get("error")
                or "a declared centre or double bond has no stereo readable "
                   "from the frame"), "graph")
    if bound_reached:
        return _stereo_gate_undecidable(
            f"symmetry: no match among the first {MAX_MAPPINGS} placements", "graph")
    return {"matches_smiles": False, "undecidable": False,
            "mismatched_bonds": flipped.get("mismatched_bonds", []),
            "mismatched_centers": flipped.get("mismatched_centers", []),
            "atom_mapping": "graph"}


def _stereo_gate_safe_verdict(xyz: str, smiles: str) -> dict:
    """The verdict; a frame that makes it raise is undecidable."""
    try:
        return _stereo_gate_frame_verdict(xyz, smiles)
    except Exception as exc:  # noqa: BLE001 - one bad frame ends nothing
        return _stereo_gate_undecidable(f"{type(exc).__name__}: {exc}")


def gate_frames(smiles: str, frames: Sequence[dict]) -> List[dict]:
    """Per-frame stereo verdict against ``smiles`` (judge's reader, reused).

    ``matches_smiles`` True: the frame is the ordered molecule.
    ``undecidable`` True: the gate cannot tell (``detail`` says why); such a
    frame is neither a match nor a flip. Both False: flipped, with the
    bonds and centres named. ``atom_mapping``: ``graph`` (read through the
    bond graph), ``none`` (no mapping) or ``not_needed`` (the SMILES orders
    no stereo).
    """
    return [_stereo_gate_safe_verdict(frame.get("xyz", ""), smiles) for frame in frames]


def pick_matching_frame(smiles: str, frames: Sequence[dict],
                        verdicts: Optional[List[dict]] = None) -> Optional[int]:
    """First frame, in the given order, whose stereo matches; None when
    none does."""
    if verdicts is None:
        verdicts = gate_frames(smiles, frames)
    for i, verdict in enumerate(verdicts):
        if verdict.get("undecidable"):
            continue
        if verdict.get("matches_smiles"):
            return i
    return None


def read_ensemble(path) -> List[dict]:
    """Multi-frame GOAT/CREST ensemble as {xyz, energy} frames.

    Reuses the existing GOAT ensemble reader (atom-order-validated frames,
    GOAT energy from the first comment token); the ``energy=``-labelled
    comment form ORCA also writes is read here as a fallback.
    """
    frames = _read_goat_ensemble(path)
    out: List[dict] = []
    for nat, comment, symbols, atoms, goat_energy in frames:
        energy = goat_energy
        if energy is None:
            m = _ENERGY_LABEL_RE.search(comment)
            energy = float(m.group(1)) if m else None
        out.append({
            "xyz": _goat_xyz_string((nat, comment, symbols, atoms, energy)),
            "energy": energy,
        })
    return out


def _stereo_gate_read_or_none(path) -> Tuple[List[dict], str]:
    """(frames, "") or ([], why the file cannot be read as an ensemble)."""
    try:
        frames = read_ensemble(Path(path))
    except Exception as exc:  # noqa: BLE001 - a broken file is an answer
        return [], f"{type(exc).__name__}: {exc}"
    return frames, ("" if frames else "no frame in the file")


def _stereo_gate_atom_rows(xyz: str) -> List[List[str]]:
    return [ln.split() for ln in str(xyz or "").splitlines() if _ATOM_LINE_RE.match(ln)]


def _stereo_gate_pick_order(frames: Sequence[dict]) -> List[int]:
    """Frame indices, lowest energy first when every frame has an energy
    (ties keep the file order); the file order otherwise."""
    energies = [energy_of(frame) for frame in frames]
    if any(energy is None for energy in energies):
        return list(range(len(frames)))
    return sorted(range(len(frames)), key=lambda i: (energies[i], i))


def apply_gate(smiles: str, ensemble_path, gate_mode: str, work_dir,
               log_prefix: str = "stereo gate", minimum_path=None,
               start_path=None):
    """Gate one global-optimiser result against the SMILES.

    *minimum_path* is the structure the stage continues with (the
    optimiser's minimum file); the verdict is about THAT structure. Without
    it the first frame of *ensemble_path* stands for the minimum.

    ``gate_mode``:
      off    -> None; nothing is read or written.
      report -> the minimum is used as today; when it is flipped a loud
                warning is logged. ``stereo_gate.json`` records the verdict.
      pick   -> when the minimum is flipped, the lowest frame of the
                ensemble that IS the ordered molecule (graph-mapped, same
                connectivity and hydrogen counts, matching stereo) is
                written to ``stereo_gate_chosen.xyz`` and returned. Lowest
                by the energies in the file when every frame has one, else
                by file order. When no frame qualifies, the start
                structure (*start_path*) is returned as
                ``stereo_gate_start.xyz`` -- but only when its own stereo
                was checked and is the ordered one; otherwise the minimum
                stays and a loud warning says that no frame matched.

    Why the unchecked start never replaces the result: the start is not
    optimised and nobody has looked at its stereo; putting it in place of a
    finished search on the strength of a verdict about other frames would
    trade a known structure for an unknown one. A checked start is the
    ordered molecule, which is what pick is asked to deliver.

    An undecidable minimum (unreadable file, no graph mapping, reader
    error, SMILES of another species, stereo the reader does not cover)
    never changes the result.
    Returns (path of the replacing structure or None, record), or None for
    "off". The optimiser's own files are never written, and
    ``stereo_gate.json`` is written in every other case.
    """
    if gate_mode == "off" or not smiles:
        return None
    work_dir = Path(work_dir)
    frames, ensemble_error = _stereo_gate_read_or_none(ensemble_path)
    if minimum_path is not None:
        minimum_frames, minimum_error = _stereo_gate_read_or_none(minimum_path)
    else:
        minimum_frames, minimum_error = frames, ensemble_error
    record = {
        "gate_mode": gate_mode,
        "smiles": smiles,
        "ensemble": str(ensemble_path),
        "judged_structure": str(minimum_path if minimum_path is not None
                                else ensemble_path),
        "n_frames": len(frames),
        "lowest_energy": None,
        "lowest_frame_matches_smiles": None,
        "undecidable": False,
        "undecidable_reason": None,
        "atom_mapping": None,
        "mismatched_bonds": [],
        "mismatched_centers": [],
        "energy_difference_to_discarded_minimum": None,
        "chosen_frame_index": 0,
        "result": "minimum",
    }

    def _store_gate_record():
        (work_dir / "stereo_gate.json").write_text(
            json.dumps(record, indent=2), encoding="utf-8")

    if not minimum_frames:
        verdict = _stereo_gate_undecidable(f"structure not readable ({minimum_error})")
    else:
        verdict = _stereo_gate_safe_verdict(minimum_frames[0].get("xyz", ""), smiles)
        record["lowest_energy"] = energy_of(minimum_frames[0])
        if record["lowest_energy"] is None and frames:
            record["lowest_energy"] = energy_of(frames[0])
    record["atom_mapping"] = verdict.get("atom_mapping")
    if verdict["undecidable"]:
        record["undecidable"] = True
        record["undecidable_reason"] = verdict.get("detail", "undecidable")
        record["result"] = "undecidable"
        logging.warning(
            "%s: the stereo of the global minimum could NOT be judged against "
            "the SMILES (%s); the minimum is used as today. See stereo_gate.json.",
            log_prefix, record["undecidable_reason"])
        _store_gate_record()
        return None, record

    swapped = verdict["matches_smiles"] is False
    record["lowest_frame_matches_smiles"] = not swapped
    record["mismatched_bonds"] = verdict["mismatched_bonds"]
    record["mismatched_centers"] = verdict["mismatched_centers"]
    if not swapped:
        _store_gate_record()
        return None, record

    if gate_mode == "report":
        logging.warning(
            "%s: the global minimum does NOT match the SMILES stereo "
            "(E/Z or R/S swapped, %d bond(s), %d centre(s)); the minimum "
            "is used as today. See stereo_gate.json.",
            log_prefix, len(record["mismatched_bonds"]),
            len(record["mismatched_centers"]))
        _store_gate_record()
        return None, record

    # pick: the lowest frame that is the ordered molecule. The structure
    # already judged (the minimum) is not read a second time.
    judged = _stereo_gate_atom_rows(minimum_frames[0].get("xyz", ""))
    for i in _stereo_gate_pick_order(frames):
        if _stereo_gate_atom_rows(frames[i].get("xyz", "")) == judged:
            continue
        candidate = _stereo_gate_safe_verdict(frames[i].get("xyz", ""), smiles)
        if candidate["undecidable"] or not candidate["matches_smiles"]:
            continue
        chosen_energy = energy_of(frames[i])
        if record["lowest_energy"] is not None and chosen_energy is not None:
            record["energy_difference_to_discarded_minimum"] = (
                chosen_energy - record["lowest_energy"])
        record["chosen_frame_index"] = i
        record["result"] = "other_frame"
        logging.warning(
            "%s: global minimum does NOT match the SMILES stereo; using the "
            "stereo-correct frame %d (delta-E %.6f to the discarded minimum).",
            log_prefix, i,
            record["energy_difference_to_discarded_minimum"] or 0.0)
        chosen_xyz = work_dir / "stereo_gate_chosen.xyz"
        chosen_xyz.write_text(frames[i]["xyz"], encoding="utf-8")
        _store_gate_record()
        return chosen_xyz, record

    record["chosen_frame_index"] = None
    if start_path is not None:
        try:
            body = Path(start_path).read_text(encoding="utf-8")
        except OSError:
            body = ""
        n_atoms = sum(1 for ln in body.splitlines() if _ATOM_LINE_RE.match(ln))
        start_xyz = f"{n_atoms}\nstereo gate: original start geometry\n" + body
        start_verdict = _stereo_gate_safe_verdict(start_xyz, smiles) if n_atoms else None
        if (start_verdict and start_verdict["matches_smiles"]
                and not start_verdict["undecidable"]):
            record["kept_original_start_structure"] = True
            record["result"] = "original_start"
            logging.warning(
                "%s: NO frame of the search matches the SMILES stereo; "
                "continuing with the original start structure (its stereo was "
                "checked and is the ordered one) instead of the global minimum.",
                log_prefix)
            kept = work_dir / "stereo_gate_start.xyz"
            kept.write_text(start_xyz, encoding="utf-8")
            _store_gate_record()
            return kept, record
    record["result"] = "minimum_kept_no_frame_matches"
    logging.warning(
        "%s: the global minimum does NOT match the SMILES stereo and NO frame "
        "of the search does; the start structure could not be confirmed "
        "either. The run CONTINUES WITH THE STEREO-WRONG MINIMUM. See "
        "stereo_gate.json.", log_prefix)
    _store_gate_record()
    return None, record
