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
    mappings are reduced to those that differ there and all of them are
    read. They come from the SMILES once (one mapping of the frame onto the
    SMILES, then the symmetry of the SMILES), with equivalent end atoms
    numbered first, so CF3 and tBu groups cost nothing. The symmetry search
    is bounded (MAX_MAPPINGS); a frame without a match after a search that
    reached the bound is undecidable, not flipped.
  * No mapping, no verdict. When the bond graph of the frame is not the
    bond graph of the SMILES (another species, a broken or stretched bond,
    a metal-ligand bond the connectivity perception does not see) the frame
    is undecidable. The file order is never used for a verdict: it was
    measured to read a correct frame as flipped and a flipped one as
    correct.
  * A reader error (it could not build its 3D molecule, the stereo
    assignment failed) is undecidable as well.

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
from delfin.weddell.detectors.stereo_consistency import stereo_consistency_report

__all__ = ["gate_frames", "pick_matching_frame", "energy_of", "read_ensemble",
           "apply_gate", "frames_in_smiles_order"]

_ENERGY_LABEL_RE = re.compile(
    r"energy\s*[=:]\s*(-?\d+(?:\.\d+)?(?:[eE]-?\d+)?)", re.IGNORECASE)
_ATOM_LINE_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+"
    r"(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*$")

#: Bound of the symmetry search for one SMILES (done once, not per frame).
#: Far above ordinary molecules: equivalent end atoms are numbered first, so
#: two C(CF3)3 ends need 2 mappings. A frame that finds no match after a
#: search that reached the bound is undecidable.
MAX_MAPPINGS = 200_000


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
    single; returns (graph, heavy atom indices of mol in graph order)."""
    from rdkit import Chem

    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    position = {idx: k for k, idx in enumerate(heavy)}
    graph = Chem.RWMol()
    for idx in heavy:
        atom = mol.GetAtomWithIdx(idx)
        node = Chem.Atom(atom.GetAtomicNum())
        node.SetNoImplicit(True)
        node.SetIsotope(int(hydrogens_of(atom)))
        graph.AddAtom(node)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in position and b in position:
            graph.AddBond(position[a], position[b], Chem.BondType.SINGLE)
    out = graph.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out, heavy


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
    per distinct placement of the stereo-relevant atoms. Equivalent end
    atoms on one parent (the fluorines of a CF3, the methyls of a tBu) are
    numbered before the search when no verdict depends on them: any
    symmetry is one that keeps their numbering followed by a permutation
    among them, and that permutation moves no stereo-relevant atom. Two
    C(CF3)3 ends then give 2 mappings to read instead of 3.4 million.
    """
    from rdkit import Chem

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        return None
    wanted, wanted_heavy = _stereo_gate_heavy_graph(
        template, lambda a: a.GetTotalNumHs())
    position = {idx: k for k, idx in enumerate(wanted_heavy)}
    relevant = [position[i] for i in _stereo_gate_relevant_atoms(template)
                if i in position]
    relevant_set = set(relevant)
    numbered = Chem.RWMol(wanted)
    for atom in numbered.GetAtoms():
        atom.SetIsotope(atom.GetIsotope() + 1)        # hydrogen count, never 0
    for parent in wanted.GetAtoms():
        siblings: dict = {}
        for leaf in parent.GetNeighbors():
            if leaf.GetDegree() == 1 and leaf.GetIdx() not in relevant_set:
                siblings.setdefault((leaf.GetAtomicNum(), leaf.GetIsotope()),
                                    []).append(leaf.GetIdx())
        for group in siblings.values():
            if len(group) > 1:
                for rank, idx in enumerate(group, start=1):
                    atom = numbered.GetAtomWithIdx(idx)
                    atom.SetIsotope(atom.GetIsotope() + 1000 * rank)
    numbered = numbered.GetMol()
    numbered.UpdatePropertyCache(strict=False)
    found = numbered.GetSubstructMatches(numbered, uniquify=False,
                                         maxMatches=max_mappings)
    symmetry, seen = [], set()
    for mapping in found:
        key = tuple(mapping[k] for k in relevant)
        if key not in seen:
            seen.add(key)
            symmetry.append(mapping)
    return wanted, tuple(symmetry), len(found) >= max_mappings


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

    One text per graph mapping that places the stereo atoms or their
    neighbours differently (mappings that only permute other atoms read the
    same); hydrogens follow the heavy atoms. Empty when the bond graph of
    the coordinates is not the bond graph of the SMILES or cannot be read.
    """
    return _stereo_gate_mapped_frames(xyz, smiles, max_mappings)[0]


def _stereo_gate_undecidable(detail: str, mapping: str = "none") -> dict:
    return {"matches_smiles": False, "undecidable": True,
            "mismatched_bonds": [], "mismatched_centers": [],
            "atom_mapping": mapping, "detail": detail}


def _stereo_gate_frame_verdict(xyz: str, smiles: str) -> dict:
    report = stereo_consistency_report(xyz, smiles)
    if report.get("ok") is None:
        return _stereo_gate_undecidable(str(report.get("error", "undecidable")))
    declared = (int(report.get("n_declared_centers") or 0)
                + int(report.get("n_declared_bond_stereos") or 0))
    if not declared:
        # the SMILES orders no stereo: nothing can be flipped
        return {"matches_smiles": True, "undecidable": False,
                "mismatched_bonds": [], "mismatched_centers": [],
                "atom_mapping": "not_needed"}
    mapped, bound_reached = _stereo_gate_mapped_frames(xyz, smiles, MAX_MAPPINGS)
    if not mapped:
        return _stereo_gate_undecidable(
            "no bond-graph mapping of the frame onto the SMILES "
            "(another species, another connectivity, or a bond not read)")
    flipped = None
    reader_error = None
    for text in mapped:
        report = stereo_consistency_report(text, smiles)
        if report.get("error") or report.get("ok") is None:
            reader_error = str(report.get("error", "undecidable"))
            continue
        if report.get("ok") is True:
            return {"matches_smiles": True, "undecidable": False,
                    "mismatched_bonds": [], "mismatched_centers": [],
                    "atom_mapping": "graph"}
        if flipped is None:
            flipped = report
    if flipped is None:
        return _stereo_gate_undecidable(reader_error or "undecidable", "graph")
    if bound_reached:
        return _stereo_gate_undecidable(
            f"symmetry: no match among the first {MAX_MAPPINGS} mappings", "graph")
    return {"matches_smiles": False, "undecidable": False,
            "mismatched_bonds": flipped.get("mismatched_bonds", []),
            "mismatched_centers": flipped.get("mismatched_centers", []),
            "atom_mapping": "graph"}


def gate_frames(smiles: str, frames: Sequence[dict]) -> List[dict]:
    """Per-frame stereo verdict against ``smiles`` (judge's reader, reused).

    ``matches_smiles`` True: the frame is the ordered molecule.
    ``undecidable`` True: the gate cannot tell (``detail`` says why); such a
    frame is neither a match nor a flip. Both False: flipped, with the
    bonds and centres named. ``atom_mapping``: ``graph`` (read through the
    bond graph), ``none`` (no mapping) or ``not_needed`` (the SMILES orders
    no stereo).
    """
    return [_stereo_gate_frame_verdict(frame.get("xyz", ""), smiles) for frame in frames]


def pick_matching_frame(smiles: str, frames: Sequence[dict],
                        verdicts: Optional[List[dict]] = None) -> Optional[int]:
    """Lowest-energy frame whose stereo matches; None when none does."""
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
                connectivity, matching stereo) is written to
                ``stereo_gate_chosen.xyz`` and returned. When no frame
                qualifies, the start structure (*start_path*) is returned
                as ``stereo_gate_start.xyz`` -- but only when its own
                stereo was checked and is the ordered one; otherwise the
                minimum stays and a loud warning says that no frame
                matched.

    Why the unchecked start never replaces the result: the start is not
    optimised and nobody has looked at its stereo; putting it in place of a
    finished search on the strength of a verdict about other frames would
    trade a known structure for an unknown one. A checked start is the
    ordered molecule, which is what pick is asked to deliver.

    An undecidable minimum (unreadable file, no graph mapping, reader
    error, SMILES of another species) never changes the result.
    Returns (path of the replacing structure or None, record), or None for
    "off". The optimiser's own files are never written.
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
        verdict = gate_frames(smiles, minimum_frames[:1])[0]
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

    # pick: the lowest frame that is the ordered molecule
    first = 0 if minimum_path is not None else 1
    for i in range(first, len(frames)):
        if pick_matching_frame(smiles, frames[i:i + 1]) != 0:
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
        start_verdict = gate_frames(smiles, [{"xyz": start_xyz}])[0] if n_atoms else None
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
