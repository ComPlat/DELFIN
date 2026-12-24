"""Stereo gate for the global-optimiser stage (GOAT / MLIP GOAT / CREST).

CONTROL key ``global_opt_stereo_gate`` = off | report | pick (default off).

The gate takes the SMILES and the final ensemble (frames with energies,
lowest energy first) and returns, per frame, whether its double-bond E/Z
and tetrahedral R/S match the SMILES. Every stereo judgement is made by
delfin.weddell.detectors.stereo_consistency.stereo_consistency_report (the
WEDDELL judge's own reader -- no second stereo perception here).

Atom order: that reader pairs the heavy atoms of the coordinates with the
heavy atoms of the SMILES per element in file order. A SMILES names a
molecule, not an atom order, and a builder may write the atoms in another
order than the SMILES string (a canonicalising builder does). The gate
therefore first maps the frame onto the SMILES by its bond graph (elements,
hydrogen counts, connectivity read from the coordinates) and hands the
reader the heavy atoms in SMILES order; over the symmetry-equivalent
mappings a frame matches when one of them matches. When no graph mapping
exists (connectivity not readable, another topology, a metal centre RDKit
cannot bond) the file order is used as before.

Why not the judge's own structure mapping
(weddell.detectors.find_ml_bond_length._structure_mapping): it starts with
an identity fast path that trusts the file order whenever the element
sequence fits (the very assumption that fails here), and its graph step
returns ONE isomorphism of an element-only graph. A stereo verdict needs
the symmetry-equivalent mappings, or a twin mapping reports a flip that is
none.

Ensemble reading is REUSED, not reimplemented: GOAT ensembles are parsed by
delfin.analysis_tools.pre_gxtb_sp_workflow.prescreen.read_ensemble (the
existing multi-frame XYZ reader: atom-order-validated frames, GOAT energy
from the first comment token) and serialized back through xyz_string.
The only thing added is a fallback for ``energy=``-labelled comment lines
the GOAT reader leaves unread.
"""
from __future__ import annotations

import json
import logging
import re
from typing import List, Optional, Sequence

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

#: How many symmetry-equivalent graph mappings one frame is read under.
MAX_MAPPINGS = 16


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


def frames_in_smiles_order(xyz: str, smiles: str,
                           max_mappings: int = MAX_MAPPINGS) -> List[str]:
    """*xyz* rewritten with its heavy atoms in the order of *smiles*.

    One text per symmetry-equivalent graph mapping (at most *max_mappings*,
    duplicates removed); hydrogens follow the heavy atoms. Empty when the
    bond graph of the coordinates is not the bond graph of the SMILES or
    cannot be read -- the caller then keeps the file order.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        return []
    lines = [ln for ln in str(xyz or "").splitlines() if _ATOM_LINE_RE.match(ln)]
    if not lines:
        return []
    try:
        block = f"{len(lines)}\n\n" + "\n".join(lines) + "\n"
        mol = Chem.MolFromXYZBlock(block)
        if mol is None:
            return []
        rdDetermineBonds.DetermineConnectivity(mol)
        geometry, heavy = _stereo_gate_heavy_graph(
            mol, lambda a: sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1))
        wanted, _ = _stereo_gate_heavy_graph(template, lambda a: a.GetTotalNumHs())
        if (geometry.GetNumAtoms() != wanted.GetNumAtoms()
                or geometry.GetNumBonds() != wanted.GetNumBonds()):
            return []
        matches = geometry.GetSubstructMatches(wanted, uniquify=False,
                                               maxMatches=max_mappings)
    except Exception:  # noqa: BLE001 - no mapping is an answer, not a failure
        return []
    hydrogens = [ln for ln in lines if _ATOM_LINE_RE.match(ln).group(1) == "H"]
    out: List[str] = []
    seen = set()
    for match in matches:
        if match in seen:
            continue
        seen.add(match)
        body = [lines[heavy[k]] for k in match] + hydrogens
        out.append(f"{len(body)}\nheavy atoms in SMILES order\n" + "\n".join(body) + "\n")
    return out


def _stereo_gate_frame_verdict(xyz: str, smiles: str) -> dict:
    report = stereo_consistency_report(xyz, smiles)
    if report.get("ok") is None:
        return {"matches_smiles": False, "undecidable": True,
                "mismatched_bonds": [], "mismatched_centers": [],
                "detail": report.get("error", "undecidable")}
    declared = (int(report.get("n_declared_centers") or 0)
                + int(report.get("n_declared_bond_stereos") or 0))
    mapping = "file_order"
    if declared:
        mapped = frames_in_smiles_order(xyz, smiles)
        if mapped:
            mapping = "graph"
            first = None
            for text in mapped:
                report = stereo_consistency_report(text, smiles)
                if first is None:
                    first = report
                if report.get("ok") is True:
                    break
            else:
                report = first
    return {"matches_smiles": bool(report.get("ok")), "undecidable": False,
            "mismatched_bonds": report.get("mismatched_bonds", []),
            "mismatched_centers": report.get("mismatched_centers", []),
            "atom_mapping": mapping}


def gate_frames(smiles: str, frames: Sequence[dict]) -> List[dict]:
    """Per-frame stereo verdict against ``smiles`` (judge's reader, reused).

    ``undecidable`` marks ok=None (SMILES unreadable): never a match and
    never a mismatch -- the gate then leaves the minimum alone and says so.
    ``atom_mapping`` says whether the frame was read through its bond graph
    (``graph``) or in file order (``file_order``).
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


def apply_gate(smiles: str, ensemble_path, gate_mode: str, work_dir,
               log_prefix: str = "stereo gate"):
    """Gate one global-optimiser minimum against the SMILES.

    ``gate_mode``: "off" -> None (caller keeps today's path byte-identical);
    "report" -> the minimum is used as today, a loud warning is logged and
    ``stereo_gate.json`` records which bonds/centres differ; "pick" -> the
    lowest-energy matching frame is written to ``stereo_gate_chosen.xyz``
    and the caller uses it; when no frame matches, the caller keeps the
    original start structure and the record says so. Both modes name the
    energy difference to the discarded minimum. A SMILES the reader cannot
    judge (``undecidable``) never changes the result: the minimum is used,
    with a warning and a record.
    Returns (chosen_xyz_path_or_None, record_dict), or None for "off".
    """
    if gate_mode == "off" or not smiles:
        return None
    frames = read_ensemble(ensemble_path)
    # only the minimum is judged here; pick reads further frames as needed
    verdicts = gate_frames(smiles, frames[:1])
    lowest_energy = energy_of(frames[0]) if frames else None
    mismatched_bonds = verdicts[0]["mismatched_bonds"] if verdicts else []
    mismatched_centers = verdicts[0]["mismatched_centers"] if verdicts else []
    # an ensemble with no readable frame cannot be judged either
    undecidable = not verdicts or verdicts[0].get("undecidable", False)
    swapped = (bool(verdicts) and not undecidable
               and verdicts[0]["matches_smiles"] is False)

    record = {
        "gate_mode": gate_mode,
        "smiles": smiles,
        "ensemble": str(ensemble_path),
        "n_frames": len(frames),
        "lowest_energy": lowest_energy,
        "lowest_frame_matches_smiles": not swapped,
        "undecidable": undecidable,
        "atom_mapping": verdicts[0].get("atom_mapping") if verdicts else None,
        "mismatched_bonds": mismatched_bonds,
        "mismatched_centers": mismatched_centers,
        "energy_difference_to_discarded_minimum": None,
        "chosen_frame_index": 0,
    }
    record_path = work_dir / "stereo_gate.json"

    def _store_gate_record():
        record_path.write_text(json.dumps(record, indent=2), encoding="utf-8")

    if undecidable:
        logging.warning(
            "%s: the stereo of the global minimum could NOT be judged against "
            "the SMILES (%s); the minimum is used as today. See stereo_gate.json.",
            log_prefix, verdicts[0].get("detail", "undecidable") if verdicts
            else "no readable frame in the ensemble")
        _store_gate_record()
        return None, record

    if gate_mode == "report":
        if swapped:
            logging.warning(
                "%s: the global minimum does NOT match the SMILES stereo "
                "(E/Z or R/S swapped, %d bond(s), %d centre(s)); the minimum "
                "is used as today. See stereo_gate.json.",
                log_prefix, len(mismatched_bonds), len(mismatched_centers))
        _store_gate_record()
        return None, record

    # pick
    pick_idx = 0 if not swapped else None
    if swapped:
        for i in range(1, len(frames)):
            if pick_matching_frame(smiles, frames[i:i + 1]) == 0:
                pick_idx = i
                break
    if pick_idx is None:
        record["kept_original_start_structure"] = True
        logging.warning(
            "%s: NO frame matches the SMILES stereo; continuing with the "
            "original start structure instead of the global minimum.",
            log_prefix)
        _store_gate_record()
        return "keep_original_start_structure", record
    if pick_idx != 0:
        chosen_energy = energy_of(frames[pick_idx])
        if lowest_energy is not None and chosen_energy is not None:
            record["energy_difference_to_discarded_minimum"] = (
                chosen_energy - lowest_energy)
        record["chosen_frame_index"] = pick_idx
        logging.warning(
            "%s: global minimum does NOT match the SMILES stereo; using the "
            "stereo-correct frame %d (delta-E %.6f to the discarded minimum).",
            log_prefix, pick_idx,
            record["energy_difference_to_discarded_minimum"] or 0.0)
        chosen_xyz = work_dir / "stereo_gate_chosen.xyz"
        chosen_xyz.write_text(frames[pick_idx]["xyz"], encoding="utf-8")
        _store_gate_record()
        return chosen_xyz, record
    record["chosen_frame_index"] = 0
    _store_gate_record()
    return None, record
