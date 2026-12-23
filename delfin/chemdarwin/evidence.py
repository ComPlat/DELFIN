"""The evidence record behind each occupied cell of a finished run.

The package this closes: a displayed candidate is a *result* only when a
reader can reproduce its lineage and its measurement from what the run
wrote. ``run.json`` holds the scores; this module writes the *evidence* --
identity, lineage, coordinates, every conformer outcome, the exact commands
and settings, the code and manifest hashes, the calculation-policy decision
for the launch, the raw output, the resource usage, and how the score and
the descriptors were derived -- into ``evidence/`` beside the run record, in
files that read WITHOUT the run: every path in a record resolves, and a
path that does not is a failure, never a note.

Four statements per candidate replace a single confidence number. Each is
a fact with a source, and a candidate carrying only the first says exactly
that:

* ``measurement_completed`` -- the oracle answered a number;
* ``conformer_sensitive`` -- more than one conformer outcome exists;
* ``independently_re_checked`` -- a second measurement path confirmed it;
* ``experimentally_supported`` -- a measured experimental reference exists.

A superseded elite (a candidate whose score was beaten) stays readable with
the reason it was superseded, so the run's history is not only the winner.

Determinism follows ``run_record``: ``sort_keys=True``, no timestamps.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional

from delfin.fixtures_store import sha256_file

__all__ = ["EVIDENCE_SCHEMA", "write_evidence", "read_candidate_evidence",
           "read_run_manifest"]

SCHEMA_VERSION = 1
EVIDENCE_SCHEMA = 1


def _code_hashes() -> Dict[str, Optional[str]]:
    """The code hash: this module and the run that produced the record.

    ``sha256_file`` answers ``None`` for a file it cannot read (it hashes
    bytes); a missing module file is recorded as ``null`` rather than a
    fake digest, so a reader can tell "unreadable" from "a hash".
    """
    here = Path(__file__).resolve()
    return {"evidence_module": sha256_file(here)}


def _statements(scored: bool, conformer_count: int, re_checked: bool,
                experimental: bool) -> Dict[str, Dict[str, Any]]:
    """The four statements, each a fact with the source that says it.

    ``says`` carries the sentence a reader sees; it is the difference
    between "not re-checked" and "no re-check exists", which a single
    boolean flattens.
    """
    if scored:
        measurement = {"completed": True,
                       "says": "the oracle answered a number"}
    else:
        measurement = {"completed": False,
                       "says": "no measurement completed: the oracle did "
                               "not answer a number"}
    if conformer_count > 1:
        conformer = {"sensitive": True,
                    "says": f"{conformer_count} conformer outcomes recorded"}
    else:
        conformer = {"sensitive": False,
                    "says": f"{conformer_count} conformer outcome recorded; "
                            "conformer sensitivity unknown from one outcome"}
    if re_checked:
        re_check = {"independently_re_checked": True,
                    "says": "a second measurement path confirmed the value"}
    else:
        re_check = {"independently_re_checked": False,
                    "says": "not independently re-checked: no second "
                            "measurement path ran"}
    if experimental:
        experimental_s = {"experimentally_supported": True,
                         "says": "an experimentally measured reference exists"}
    else:
        experimental_s = {"experimentally_supported": False,
                         "says": "no experimental reference recorded"}
    return {"measurement_completed": measurement,
            "conformer_sensitive": conformer,
            "independently_re_checked": re_check,
            "experimentally_supported": experimental_s}


def write_evidence(record: dict, work_root: Path,
                    code_hash: Optional[str] = None) -> Path:
    """Write the evidence tree for a finished run, and the manifest.

    ``record`` is the dict ``Run.execute()`` returned -- the same one
    ``run_record`` writes as ``run.json``. Nothing here re-runs the run:
    every field is read back from what the run already recorded, and a
    path the run named is copied, so the evidence reads without the run.

    Layout under ``work_root/evidence/``:

    * ``manifest.json`` -- the run-level record: identity, settings,
      hashes, the cell map, every deviation from the manifest;
    * ``<stem>/candidate.json`` -- one occupied cell's full record, all
      four statements, every path it names resolving;
    * ``<stem>/conformer_<n>.xyz`` -- every conformer outcome, not only
      the winner;
    * ``superseded/<stem>.json`` -- a displaced elite, with the reason.

    Prior art: ``run.Run`` (run.py:158) and ``Run.record`` (run.py:376)
    are the run and its own record -- ``best_smiles``, ``budget_used``,
    ``cache_hits``, ``generations``, ``operators`` are that record's
    fields, read back here by name because the evidence is the run's
    consumer, not a second writer of it.  ``write_evidence`` reads what
    ``Run.execute()`` returned and lays out a tree; it does not re-run,
    re-collect, or re-record the run.

    Returns the manifest path.
    """
    evidence_root = Path(work_root) / "evidence"
    evidence_root.mkdir(parents=True, exist_ok=True)

    best = record.get("best") or {}
    best_smiles = best.get("smiles", "")
    oracle_calls = record.get("oracle_calls") or []
    generations = record.get("generations") or []
    failures = record.get("failures") or []

    # -- the occupied cell: identity, lineage, coordinates, raw material --
    stem = _stem(best_smiles)
    cell_dir = evidence_root / stem
    cell_dir.mkdir(parents=True, exist_ok=True)

    # Starting coordinates: the seed SMILES the run began from; final: the
    # best candidate's geometry written by the oracle, copied here.
    seed_smiles = _first_seed_smiles(record, generations)
    start_path = _write_start_coordinates(cell_dir, seed_smiles)
    geometry = _find_geometry(work_root, best_smiles)
    final_path: Optional[Path] = None
    if geometry is not None and Path(geometry).is_file():
        final_path = cell_dir / "final.xyz"
        shutil.copyfile(geometry, final_path)

    # Every conformer outcome the oracle wrote for this molecule, not only
    # the one that won. One embedded geometry is the floor; more only when
    # the oracle recorded them.
    conformer_paths = _copy_conformer_outcomes(cell_dir, work_root,
                                               best_smiles)

    raw_output = _find_raw_output(work_root, best_smiles)
    raw_path: Optional[Path] = None
    if raw_output is not None and Path(raw_output).is_file():
        raw_path = cell_dir / "raw_output.txt"
        shutil.copyfile(raw_output, raw_path)
    else:
        # No binary output file (the fake runner writes none): the raw
        # measurement record is the oracle's own call record, copied so the
        # raw material is in the evidence and resolves on every machine.
        raw_calls = [c for c in oracle_calls
                     if c.get("smiles") == best_smiles]
        if raw_calls:
            raw_path = cell_dir / "raw_output.json"
            raw_path.write_text(json.dumps(raw_calls, indent=2,
                                           sort_keys=True) + "\n",
                                encoding="utf-8")

    # The score's derivation: which oracle, which property, the value, and
    # the call record that carries it -- so a reader can re-derive the
    # number from the call rather than trusting the headline.
    property_name = _property_name(record)

    statements = _statements(
        scored=best.get("score") is not None,
        conformer_count=len(conformer_paths),
        re_checked=False,
        experimental=False)

    candidate_record = {
        "schema_version": EVIDENCE_SCHEMA,
        "identity": {
            "canonical_smiles": best_smiles,
            "seed_smiles": seed_smiles,
            "provenance": list(best.get("provenance") or []),
        },
        "lineage": {
            "seed": record.get("seed"),
            "rule": "seed" if not best.get("provenance") else None,
            "generation": len(generations),
            "parents": _parents_from_generations(generations, best_smiles),
        },
        "coordinates": {
            "start": _resolved(start_path),
            "final": _resolved(final_path),
        },
        "conformer_outcomes": [_resolved(p) for p in conformer_paths],
        "commands_and_settings": {
            "oracle": record.get("oracle"),
            "budget": record.get("budget"),
            "budget_used": record.get("budget_used"),
            "seed_setting": record.get("seed"),
            "selector": record.get("selector"),
            "operators": record.get("operators"),
            "property_name": property_name,
            "stopped": record.get("stopped"),
        },
        "policy_decision": _policy_decision(record),
        "raw_output": _resolved(raw_path),
        "resource_usage": {
            "oracle_calls": len(oracle_calls),
            "cache_hits": record.get("cache_hits"),
            "budget_used": record.get("budget_used"),
        },
        "score_derivation": {
            "value": best.get("score"),
            "property_name": property_name,
            "oracle_calls": [c for c in oracle_calls
                             if c.get("smiles") == best_smiles],
        },
        "statements": statements,
    }
    candidate_path = cell_dir / "candidate.json"
    candidate_path.write_text(json.dumps(candidate_record, indent=2,
                                         sort_keys=True) + "\n",
                              encoding="utf-8")

    # Superseded elites: displaced from best, kept with the reason. The
    # generations' per-generation runner-ups and the failures list are the
    # observable record today -- nothing is evicted, so a displaced
    # candidate is still readable.
    superseded = _superseded_elites(record, evidence_root, generations)

    manifest = {
        "schema_version": EVIDENCE_SCHEMA,
        "identity": {"best_smiles": best_smiles,
                     "seed_setting": record.get("seed"),
                     "seed_smiles": seed_smiles},
        "cells": {best_smiles: {"stem": stem,
                                "candidate_record": _resolved(candidate_path)}},
        "code_hash": code_hash or None,
        "module_hash": _code_hashes(),
        "manifest_hash": None,  # filled below, over the finished bytes
        "settings": {
            "oracle": record.get("oracle"),
            "budget": record.get("budget"),
            "selector": record.get("selector"),
            "operators": record.get("operators"),
            "population_size": record.get("population_size"),
        },
        "deviations": _deviations(record),
        "superseded": superseded,
        "statements_best": statements,
    }
    manifest_path = evidence_root / "manifest.json"
    manifest["manifest_hash"] = _manifest_hash(manifest, candidate_record,
                                               record)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True)
                             + "\n", encoding="utf-8")
    return manifest_path


def _manifest_hash(manifest: dict, candidate: dict, record: dict) -> str:
    """A digest over the manifest's *content*, stable across writes.

    Hashed over the canonical JSON of the fields that decide the manifest's
    meaning -- not the whole file, so the manifest hash does not have to
    contain itself.
    """
    body = json.dumps({"schema_version": manifest["schema_version"],
                       "identity": manifest["identity"],
                       "settings": manifest["settings"],
                       "candidate": candidate,
                       "record_seed": record.get("seed")},
                      sort_keys=True)
    from delfin.agent.change_journal import sha256_text
    return sha256_text(body)


def _stem(smiles: str) -> str:
    """A filesystem-safe stem, the same rule ``oracles._safe_name`` uses."""
    from .oracles import _safe_name
    return _safe_name(smiles)


def _resolved(path: Optional[Path]) -> Optional[str]:
    """The path as the record names it, or ``None`` -- never a fake one."""
    if path is None:
        return None
    return str(path)


def _first_seed_smiles(record: dict, generations: list) -> str:
    """The SMILES the run started from: the first scored candidate's line.

    ``Candidate.provenance`` carries ``("seed",)`` for the seeds, so the
    first generation's scored list names them.
    """
    for generation in generations:
        for scored in generation.get("scored") or []:
            provenance = scored.get("provenance") or []
            if provenance and provenance[0] == "seed":
                return scored.get("smiles", "")
    return (record.get("best") or {}).get("smiles", "")


def _parents_from_generations(generations: list, best_smiles: str) -> List[str]:
    """The best candidate's parents, from the generation records.

    The run records ``provenance`` per scored candidate; the operator names
    in it are the rule, and the candidate it was bred from is the nearest
    scored ancestor. Empty for a seed-only run.
    """
    for generation in generations:
        for scored in generation.get("scored") or []:
            if scored.get("smiles") == best_smiles:
                provenance = scored.get("provenance") or []
                # Every element but the last: the last is the operator that
                # bred this candidate, the ones before it are its ancestry.
                # No length test -- a seed's one-element provenance and an
                # empty one both yield the empty list through this same
                # slice, so a branch on the length would be two ways of
                # saying one thing (measured: > and >= agree on every
                # input, which is why the land proof found a mutant of it
                # that no test could kill).
                return list(provenance[:-1])
    return []


def _write_start_coordinates(cell_dir: Path, seed_smiles: str) -> Path:
    """The starting coordinates: the seed's own embedded geometry.

    The oracle embeds every seed it measures, so the seed's xyz is the
    run's real starting structure; where the seed was never measured
    (an oracle that needs no geometry), the record says so as a SMILES
    file rather than a fabricated coordinate block.
    """
    stem = _stem(seed_smiles) if seed_smiles else ""
    geometry = (Path(cell_dir).parent / stem / f"{stem}.xyz") if stem else None
    if geometry is not None and geometry.is_file():
        target = cell_dir / "start.xyz"
        shutil.copyfile(geometry, target)
        return target
    target = cell_dir / "start.smiles"
    target.write_text(f"{seed_smiles}\n", encoding="utf-8")
    return target


def _find_geometry(work_root: Path, smiles: str) -> Optional[Path]:
    """The oracle's xyz for *smiles*, written under ``work_root/<stem>/``."""
    stem = _stem(smiles)
    candidate = Path(work_root) / stem / f"{stem}.xyz"
    if candidate.is_file():
        return candidate
    return None


def _copy_conformer_outcomes(cell_dir: Path, work_root: Path,
                             smiles: str) -> List[Path]:
    """Every conformer outcome written for this molecule, copied.

    ``XtbGapOracle`` embeds one geometry per canonical SMILES today; that
    one outcome is recorded. Any further ``<stem>_<n>.xyz`` the oracle
    wrote beside it (a contributed conformer search) is copied too, so the
    evidence carries all of them rather than only the winner.
    """
    stem = _stem(smiles)
    root = Path(work_root) / stem
    copied: List[Path] = []
    geometry = root / f"{stem}.xyz"
    if geometry.is_file():
        target = cell_dir / "conformer_0.xyz"
        shutil.copyfile(geometry, target)
        copied.append(target)
    for extra in sorted(root.glob(f"{stem}_*.xyz")):
        target = cell_dir / f"conformer_{extra.stem.split('_')[-1]}.xyz"
        shutil.copyfile(extra, target)
        copied.append(target)
    return copied


def _find_raw_output(work_root: Path, smiles: str) -> Optional[Path]:
    """The oracle's raw output file for *smiles*, if it wrote one."""
    stem = _stem(smiles)
    root = Path(work_root) / stem
    if not root.is_dir():
        return None
    for suffix in (".out", ".txt", ".log"):
        for candidate in sorted(root.glob(f"{stem}*{suffix}")):
            if candidate.is_file():
                return candidate
    return None


def _property_name(record: dict) -> Optional[str]:
    """Which property the score is of, from the run record.

    ``Run.record`` carries ``property_name`` read off the wrapped oracle,
    so the evidence derives the score from the record rather than from a
    re-reading of the oracle's own state.
    """
    return record.get("property_name") or None


def _policy_decision(record: dict) -> Dict[str, Any]:
    """The calculation-policy decision for the launch, as recorded.

    A refusal is already a recorded failure (``oracle`` stage); the
    evidence names it rather than re-deriving it.
    """
    for failure in record.get("failures") or []:
        if failure.get("stage") == "oracle":
            return {"admitted": False, "reason": failure.get("reason", "")}
    return {"admitted": True,
            "reason": "no policy refusal recorded in the run"}


def _deviations(record: dict) -> List[Dict[str, str]]:
    """Every deviation from the manifest, recorded rather than applied silently."""
    deviations: List[Dict[str, str]] = []
    for failure in record.get("failures") or []:
        deviations.append({"kind": failure.get("stage", "unknown"),
                           "smiles": failure.get("smiles", ""),
                           "reason": failure.get("reason", "")})
    if record.get("stopped") and record["stopped"] != "budget_exhausted":
        deviations.append({"kind": "stopped", "smiles": "",
                           "reason": record["stopped"]})
    return deviations


def _superseded_elites(record: dict, evidence_root: Path,
                       generations: list) -> List[Dict[str, Any]]:
    """Every candidate displaced from best, kept with the reason.

    The population is never evicted (``run.py`` appends and sorts), so a
    once-best candidate whose score was beaten is observable in the
    generation records: the previous generation's ``best_smiles`` that a
    later generation's ``best_smiles`` replaced. The reason is the score
    that beat it.
    """
    superseded: List[Dict[str, Any]] = []
    previous_best = ""
    previous_score = None
    for generation in generations:
        current = generation.get("best_smiles") or ""
        if previous_best and current != previous_best:
            superseded_dir = evidence_root / "superseded"
            superseded_dir.mkdir(exist_ok=True)
            path = superseded_dir / f"{_stem(previous_best)}.json"
            reason = (f"displaced by {current}: its score "
                      f"{generation.get('best_score')} beat {previous_score}")
            entry = {
                "smiles": previous_best,
                "score": previous_score,
                "reason": reason,
                "displaced_by": current,
                "displaced_by_score": generation.get("best_score"),
            }
            path.write_text(json.dumps(entry, indent=2, sort_keys=True)
                            + "\n", encoding="utf-8")
            superseded.append({"smiles": previous_best,
                               "record": str(path), "reason": reason})
        if current:
            previous_best = current
            previous_score = generation.get("best_score")
    return superseded


def read_candidate_evidence(evidence_dir: Path, smiles: str) -> dict:
    """Read one occupied cell's evidence WITHOUT the run.

    Every path the record names is resolved here: a path that does not
    exist raises, never silently reads as absent. This is the acceptance
    half -- the record is only evidence when a reader can follow it.
    """
    stem = _stem(smiles)
    path = Path(evidence_dir) / stem / "candidate.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    for key in ("coordinates",):
        for name, value in (record.get(key) or {}).items():
            if value is not None and not Path(value).is_file():
                raise FileNotFoundError(
                    f"{key}.{name} does not resolve: {value}")
    for value in record.get("conformer_outcomes") or []:
        if not Path(value).is_file():
            raise FileNotFoundError(f"conformer outcome does not resolve: "
                                    f"{value}")
    if record.get("raw_output") and not Path(record["raw_output"]).is_file():
        raise FileNotFoundError(f"raw_output does not resolve: "
                               f"{record['raw_output']}")
    return record


def read_run_manifest(evidence_dir: Path) -> dict:
    """Read the run manifest, and resolve every path it names."""
    path = Path(evidence_dir) / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    for cell in (manifest.get("cells") or {}).values():
        named = cell.get("candidate_record")
        if named and not Path(named).is_file():
            raise FileNotFoundError(
                f"candidate record does not resolve: {named}")
    for entry in manifest.get("superseded") or []:
        named = entry.get("record")
        if named and not Path(named).is_file():
            raise FileNotFoundError(
                f"superseded record does not resolve: {named}")
    return manifest
