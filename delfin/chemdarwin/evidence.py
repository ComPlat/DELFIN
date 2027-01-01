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
import os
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


def _generation_of(generations: list, smiles: str) -> Optional[int]:
    """The generation index *smiles* was first scored in, or None.

    The number of generations the run performed is not the generation a
    molecule came from: every elite carried the run's total, so a seed and
    a ninth-generation descendant both read "generation 9". A seed, scored
    before any generation, is None rather than 0 -- 0 is the first bred
    generation and means something else.
    """
    for generation in generations:
        for scored in generation.get("scored") or []:
            if str(scored.get("smiles", "")) == smiles:
                index = generation.get("index")
                return int(index) if isinstance(index, int) else None
    return None


def _write_cell(evidence_root: Path, work_root: Path, record: dict,
                generations: list, oracle_calls: list, smiles: str,
                score, provenance) -> tuple:
    """Write one occupied cell's directory and return what it wrote.

    The same record for the run's best candidate and for every other
    elite on the map: the design document promises one directory per
    occupied cell, and only the best one was written, so opening any
    other cell's evidence failed on an archive run with several elites.

    Returns (candidate.json path, the record written, its statements).
    """
    stem = _stem(smiles)
    cell_dir = evidence_root / stem
    cell_dir.mkdir(parents=True, exist_ok=True)

    # Starting coordinates: the seed SMILES the run began from; final: the
    # best candidate's geometry written by the oracle, copied here.
    seed_smiles = _root_seed_smiles(record, generations, smiles)
    start_path = _write_start_coordinates(cell_dir, seed_smiles, work_root)
    geometry = _find_geometry(work_root, smiles)
    final_path: Optional[Path] = None
    if geometry is not None and Path(geometry).is_file():
        final_path = cell_dir / "final.xyz"
        shutil.copyfile(geometry, final_path)

    # Every conformer outcome the oracle wrote for this molecule, not only
    # the one that won. One embedded geometry is the floor; more only when
    # the oracle recorded them.
    conformer_paths = _copy_conformer_outcomes(cell_dir, work_root,
                                               smiles)

    raw_output = _find_raw_output(work_root, smiles)
    raw_path: Optional[Path] = None
    if raw_output is not None and Path(raw_output).is_file():
        raw_path = cell_dir / "raw_output.txt"
        shutil.copyfile(raw_output, raw_path)
    else:
        # No binary output file (the fake runner writes none): the raw
        # measurement record is the oracle's own call record, copied so the
        # raw material is in the evidence and resolves on every machine.
        raw_calls = [c for c in oracle_calls
                     if c.get("smiles") == smiles]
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
        scored=score is not None,
        conformer_count=len(conformer_paths),
        re_checked=False,
        experimental=False)

    candidate_record = {
        "schema_version": EVIDENCE_SCHEMA,
        "identity": {
            "canonical_smiles": smiles,
            "seed_smiles": seed_smiles,
            "provenance": list(provenance or []),
        },
        "lineage": {
            "seed": record.get("seed"),
            "rule": "seed" if not provenance else None,
            "generation": _generation_of(generations, smiles),
            "parents": _parents_from_generations(generations, smiles),
        },
        "coordinates": {
            "start": _resolved(start_path, evidence_root),
            "final": _resolved(final_path, evidence_root),
        },
        "conformer_outcomes": [_resolved(p, evidence_root)
                               for p in conformer_paths],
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
        "policy_decision": _policy_decision(record, smiles),
        "raw_output": _resolved(raw_path, evidence_root),
        "resource_usage": {
            "oracle_calls": len(oracle_calls),
            "cache_hits": record.get("cache_hits"),
            "budget_used": record.get("budget_used"),
        },
        "score_derivation": {
            "value": score,
            "property_name": property_name,
            "oracle_calls": [c for c in oracle_calls
                             if c.get("smiles") == smiles],
        },
        "statements": statements,
    }
    candidate_path = cell_dir / "candidate.json"
    candidate_path.write_text(json.dumps(candidate_record, indent=2,
                                         sort_keys=True) + "\n",
                              encoding="utf-8")
    return candidate_path, candidate_record, statements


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
      the winner. An ensemble run writes them one directory deeper in the
      work tree (``<stem>/conformer_<n>/<stem>.xyz``, one directory per
      conformer because the programs write their restart files where they
      run) and they are copied from there too;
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
    # A run with no best candidate (every seed unmeasurable) has no
    # candidate to record: the empty string was written as a full record
    # under the fallback stem "molecule", which the manifest then named
    # nowhere -- a directory no reader can reach, in a tree that promises
    # one directory per occupied cell.
    if best_smiles:
        (candidate_path, candidate_record,
         statements) = _write_cell(evidence_root, work_root, record,
                                   generations, oracle_calls, best_smiles,
                                   best.get("score"),
                                   best.get("provenance"))
    else:
        candidate_path = None
        candidate_record = {}
        statements = _statements(False, 0, False, False)
    stem = _stem(best_smiles)
    seed_smiles = _root_seed_smiles(record, generations, best_smiles)

    # Every occupied cell of the map, each with the same record: the
    # archive's elites are the result of an archive run, and a reader
    # opening a cell that is not the best one found nothing.
    best_entry = {"stem": stem,
                  "candidate_record": _resolved(candidate_path,
                                                evidence_root)}
    cell_entries: dict = {}
    # Whether the run HAD a map is the archive key, not the number of
    # cells it filled: an archive run can fill none (measured: seed 1,
    # budget 1, four bins -- benzene is the best candidate and occupies
    # no cell at 0/4 coverage), and reading an empty cell list as "no
    # map" put that winner under "cells" and invented an occupied cell.
    has_archive = isinstance(record.get("archive"), dict)
    archive_cells = (record.get("archive") or {}).get("cells") or []
    for cell in archive_cells:
        elite = str(cell.get("elite_smiles") or "")
        if not elite or elite in cell_entries:
            continue
        elite_path, _elite_record, _elite_statements = _write_cell(
            evidence_root, work_root, record, generations, oracle_calls,
            elite, cell.get("elite_score"),
            cell.get("elite_provenance"))
        key = cell.get("cell")
        cell_entries[elite] = {
            "stem": _stem(elite),
            # One axis gives an int key, several a tuple: both are the
            # map's own key for the cell, recorded as it stands.
            "cell": (list(key) if isinstance(key, (list, tuple)) else key),
            "candidate_record": _resolved(elite_path, evidence_root)}

    # The run's best candidate belongs under "cells" only when it HOLDS a
    # cell. In archive mode a winner can sit off the grid (its
    # coordinates outside every bin), and listing it among the occupied
    # cells contradicted the one-record-per-occupied-cell contract this
    # manifest states. Its directory is written either way -- it is the
    # run's headline and a GA run has no map at all -- and when it holds
    # no cell the manifest names it as what it is.
    best_off_grid = None
    if not best_smiles:
        # A run with no best candidate (every seed unmeasurable) names
        # none: the empty string was listed as an occupied cell under the
        # fallback stem "molecule".
        pass
    elif best_smiles in cell_entries:
        cell_entries[best_smiles].update(best_entry)
    elif not has_archive:
        cell_entries[best_smiles] = best_entry
    elif best_smiles:
        best_off_grid = dict(best_entry)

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
        "cells": cell_entries,
        "best_off_grid": best_off_grid,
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


def _resolved(path: Optional[Path], base: Path) -> Optional[str]:
    """The path as the record names it: relative to the evidence root.

    A record that names paths the way the CALLER typed them is readable
    only from the directory the run was started in: with --out results,
    every path in the evidence read "results/evidence/...", and a reader
    handed the evidence directory itself resolved them against its own
    working directory and found nothing. Relative to the evidence root,
    the tree is readable wherever it is copied to, and the readers below
    resolve the paths against the directory they were handed.
    """
    if path is None:
        return None
    target = Path(path).resolve()
    root = Path(base).resolve()
    try:
        return target.relative_to(root).as_posix()
    except ValueError:
        # Outside the evidence tree (nothing writes there today): named in
        # full rather than as a relative path that climbs out of it.
        return str(target)


def _root_seed_smiles(record: dict, generations: list,
                      smiles: str) -> str:
    """The seed MOLECULE *smiles* descends from, walked parent by parent.

    The run records the declared seeds and, per scored candidate, the
    molecules it was bred from, so the line can be walked back to the
    seed it actually started at. Before that, this function returned the
    first scored candidate whose provenance began with "seed" -- and a
    descendant inherits that prefix, so a run from ethanol and benzene
    reported its biphenyl offspring as its own seed.

    Falls back to the first declared seed (a best candidate that IS a
    seed, or a record written before the lineage was kept), and to "" when
    the record declares none: a fabricated seed is worse than none.
    """
    # Canonical on both sides: the run records its population and parents
    # canonically while record["seeds"] keeps what the caller typed, so
    # comparing them raw never matched a seed that was written in another
    # spelling. Measured: seeds ["C", "OCC"] and a winning ethanol recorded
    # as "CCO" walked past its own seed and fell back to methane -- naming
    # an unrelated molecule, and its coordinates, as the start of the line.
    from .molecule import canonical
    declared_raw = [str(s) for s in (record.get("seeds") or [])]
    declared_by_canon = {}
    for text in declared_raw:
        key = canonical(text) or text
        declared_by_canon.setdefault(key, text)
    declared = set(declared_by_canon) | set(declared_raw)
    parents_of: Dict[str, List[str]] = {}
    for generation in generations:
        for scored in generation.get("scored") or []:
            parents_of.setdefault(str(scored.get("smiles", "")),
                                  [str(p) for p in
                                   (scored.get("parents") or [])])
    seen = set()
    frontier = [str(smiles)]
    while frontier:
        current = frontier.pop(0)
        if current in seen:
            continue
        seen.add(current)
        if current in declared:
            # The CANONICAL seed, which is what the run measured and what
            # the oracle wrote its geometry under: returning the caller's
            # spelling instead ("OCC" for ethanol) made the coordinate
            # lookup miss the directory the oracle had written and the
            # record fall back to start.smiles. The spelling the caller
            # typed stays in the run record's "seeds" list.
            return canonical(current) or current
        frontier.extend(parents_of.get(current) or [])
    # No line back to a declared seed. Naming the first declared seed is a
    # guess, so it is only taken when there is exactly one: with several,
    # the guess would be wrong more often than right, and the reader is
    # better served by nothing.
    if len(declared_raw) == 1:
        return canonical(declared_raw[0]) or declared_raw[0]
    return ""


def _parents_from_generations(generations: list, best_smiles: str) -> List[str]:
    """The best candidate's parents, from the generation records.

    The run records ``provenance`` per scored candidate; the operator names
    in it are the rule, and the candidate it was bred from is the nearest
    scored ancestor. Empty for a seed-only run.
    """
    for generation in generations:
        for scored in generation.get("scored") or []:
            if scored.get("smiles") == best_smiles:
                # The molecules the run bred this candidate from, as the
                # run recorded them. provenance is NOT a parent list: it
                # names the rules, so slicing it published ["seed",
                # "seed"] as the parents of a biaryl coupling product.
                return [str(p) for p in (scored.get("parents") or [])]
    return []


def _write_start_coordinates(cell_dir: Path, seed_smiles: str,
                             work_root: Path) -> Path:
    """The starting coordinates: the seed's own embedded geometry.

    The oracle embeds every seed it measures, so the seed's xyz is the
    run's real starting structure; where the seed was never measured
    (an oracle that needs no geometry), the record says so as a SMILES
    file rather than a fabricated coordinate block.

    It is looked up where the oracle WRITES, under work_root/<stem>/ --
    the same place _find_geometry reads. Before that this function looked
    under the evidence directory (cell_dir.parent), one level away from
    the geometry, so a measured starting structure was always recorded as
    start.smiles while its xyz sat beside the run.
    """
    geometry = _find_geometry(work_root, seed_smiles) if seed_smiles else None
    if geometry is not None and geometry.is_file():
        target = cell_dir / "start.xyz"
        shutil.copyfile(geometry, target)
        return target
    target = cell_dir / "start.smiles"
    target.write_text(f"{seed_smiles}\n", encoding="utf-8")
    return target


def _find_geometry(work_root: Path, smiles: str) -> Optional[Path]:
    """The oracle's xyz for *smiles*, written under ``work_root/<stem>/``.

    An ensemble run writes no geometry directly under the structure
    directory: every conformer has its own subdirectory, because the
    programs write their restart files where they run. Then the first
    conformer -- the relaxed, lowest-force-field-energy member, which is not
    necessarily the one the score was combined from -- stands for the
    molecule here, and ``conformer_outcomes`` carries all of them.
    """
    stem = _stem(smiles)
    root = Path(work_root) / stem
    candidate = root / f"{stem}.xyz"
    if candidate.is_file():
        return candidate
    for folder in sorted(root.glob("conformer_*")):
        member = folder / f"{stem}.xyz"
        if member.is_file():
            return member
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
    # The ensemble's own layout: one directory per conformer, because the
    # programs write their restart files into the directory they run in.
    # Measured before this was read: an eight-conformer run exported an
    # EMPTY conformer_outcomes list and the record then said "conformer
    # sensitivity unknown from one outcome" about a run that had measured
    # eight of them.
    for folder in sorted(root.glob("conformer_*")):
        member = folder / f"{stem}.xyz"
        if not member.is_file():
            continue
        target = cell_dir / f"{folder.name}.xyz"
        shutil.copyfile(member, target)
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
    # The molecule's own stem is not the only name an adapter uses: the
    # registered xtb_sp adapter writes xtb_sp.out into the same directory,
    # which the stem-prefixed globs above never matched -- so a real xTB
    # run fell through to the oracle call record, and the "raw output"
    # behind the score was the already-parsed score.
    for suffix in (".out", ".txt", ".log"):
        for candidate in sorted(root.glob(f"*{suffix}")):
            if candidate.is_file():
                return candidate
    # An ensemble runs its programs one directory deeper, so the raw output
    # of a run that measured conformers is under conformer_NN/.
    for suffix in (".out", ".txt", ".log"):
        for candidate in sorted(root.glob(f"conformer_*/*{suffix}")):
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


def _policy_decision(record: dict, smiles: str) -> Dict[str, Any]:
    """The calculation-policy decision for THIS candidate's launch.

    The oracle records what the policy answered per molecule, so the
    evidence reads that decision rather than inferring one. Three answers,
    kept apart because they are three different facts:

    * admitted True with the policy's own wording -- the policy was asked
      about this launch and allowed it;
    * admitted False with the refusal -- it was asked and refused;
    * admitted None -- no policy was consulted for this launch.

    Measured before this: ANY oracle-stage failure anywhere in the run
    became the winning candidate's policy refusal (a parse failure on one
    molecule made another molecule's evidence say admitted=false with that
    molecule's error), and the absence of failures was reported as
    admission even where no policy had been asked anything.
    """
    recorded = (record.get("policy_decisions") or {}).get(smiles)
    if isinstance(recorded, dict):
        return {"admitted": bool(recorded.get("admitted")),
                "reason": str(recorded.get("reason", ""))}
    for failure in record.get("failures") or []:
        if failure.get("stage") != "oracle":
            continue
        reason = str(failure.get("reason", ""))
        named = str(failure.get("smiles", ""))
        if named and named != smiles:
            continue
        if "policy" in reason.lower():
            return {"admitted": False, "reason": reason}
    return {"admitted": None,
            "reason": "no calculation policy decision was recorded for "
                      "this launch"}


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
                               "record": _resolved(path, evidence_root),
                               "reason": reason})
        if current:
            previous_best = current
            previous_score = generation.get("best_score")
    return superseded


def _against(evidence_dir: Path, value: str) -> Path:
    """A path the record names, resolved against the evidence directory.

    The record stores paths relative to its own root, so the tree can be
    copied or read from anywhere; an absolute path (one written outside
    the tree) is kept as the root it names. The answer is always
    absolute -- a reader can open it from any working directory -- and
    normalised without following symlinks, so a symlinked tree is read
    under the name it was handed. A RELATIVE path that leaves the
    evidence root raises instead of resolving: a record naming
    "../../etc/passwd" is not evidence about this run.
    """
    candidate = Path(value)
    if candidate.is_absolute():
        return Path(os.path.normpath(candidate))
    root = Path(os.path.abspath(evidence_dir))
    # Absolute, because the record promises a path its reader can open
    # from anywhere: handed a relative evidence directory ("results/
    # evidence"), the resolved path was relative too and broke as soon as
    # the caller changed directory. Normalised WITHOUT following
    # symlinks, because resolve() reported a path under the link target
    # rather than under the root the record is relative to.
    resolved = Path(os.path.normpath(root / candidate))
    # And a relative path may not leave the evidence root: "../../etc/
    # passwd" resolved to a file outside the tree and the reader opened
    # it. A record that names such a path is not evidence about this run.
    if root != resolved and root not in resolved.parents:
        raise FileNotFoundError(
            f"{value!r} leaves the evidence root {str(root)!r}")
    return resolved


def read_candidate_evidence(evidence_dir: Path, smiles: str) -> dict:
    """Read one occupied cell's evidence WITHOUT the run.

    Every path the record names is resolved here -- against the evidence
    directory handed in, not against the reader's working directory -- and
    a path that does not exist raises instead of silently reading as
    absent. The returned record carries the resolved paths, so a caller
    can open them wherever it stands. This is the acceptance half: the
    record is only evidence when a reader can follow it.
    """
    stem = _stem(smiles)
    root = Path(evidence_dir)
    path = root / stem / "candidate.json"
    if not path.is_file():
        # A tree written before long stems carried a digest names its
        # directory by the truncated stem alone. The record is the same;
        # only the directory name changed, so the reader accepts both
        # rather than raising on evidence it can open.
        from .molecule import canonical
        from .oracles import _legacy_safe_name
        legacy = root / _legacy_safe_name(smiles) / "candidate.json"
        if legacy.is_file():
            # The truncated name is not unique -- that is exactly why the
            # digest was added -- so the record there must say it is THIS
            # molecule. Without that check, asking for "C"*82 returned
            # the evidence of "C"*81.
            written = json.loads(legacy.read_text(encoding="utf-8"))
            identity = written.get("identity")
            identity = identity if isinstance(identity, dict) else {}
            named = identity.get("canonical_smiles")
            named = named if isinstance(named, str) else ""
            # A record that does not say which molecule it is cannot be
            # accepted under a name that is not unique: the first version
            # of this guard only compared when the record happened to say,
            # so a record without an identity block still came back for
            # the wrong molecule. Both sides fall back to the spelling as
            # written, so a key this stack cannot canonicalise is
            # compared with itself instead of refusing its own record.
            asked = canonical(smiles) or smiles
            holds = (canonical(named) or named) if named else ""
            if holds != asked:
                raise FileNotFoundError(
                    f"no evidence for {smiles!r}: the directory written "
                    f"under the previous stem rule holds "
                    f"{named or 'no named molecule'}")
            path = legacy
    record = json.loads(path.read_text(encoding="utf-8"))
    for key in ("coordinates",):
        for name, value in list((record.get(key) or {}).items()):
            if value is None:
                continue
            resolved = _against(root, value)
            if not resolved.is_file():
                raise FileNotFoundError(
                    f"{key}.{name} does not resolve: {value}")
            record[key][name] = str(resolved)
    outcomes = []
    for value in record.get("conformer_outcomes") or []:
        resolved = _against(root, value)
        if not resolved.is_file():
            raise FileNotFoundError(f"conformer outcome does not resolve: "
                                    f"{value}")
        outcomes.append(str(resolved))
    if outcomes:
        record["conformer_outcomes"] = outcomes
    if record.get("raw_output"):
        resolved = _against(root, record["raw_output"])
        if not resolved.is_file():
            raise FileNotFoundError(f"raw_output does not resolve: "
                                    f"{record['raw_output']}")
        record["raw_output"] = str(resolved)
    return record


def read_run_manifest(evidence_dir: Path) -> dict:
    """Read the run manifest, and resolve every path it names."""
    root = Path(evidence_dir)
    path = root / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    for cell in (manifest.get("cells") or {}).values():
        named = cell.get("candidate_record")
        if not named:
            continue
        resolved = _against(root, named)
        if not resolved.is_file():
            raise FileNotFoundError(
                f"candidate record does not resolve: {named}")
        cell["candidate_record"] = str(resolved)
    off_grid = manifest.get("best_off_grid") or {}
    off_named = off_grid.get("candidate_record")
    if off_named:
        # The off-grid winner names a record like any cell does, and a
        # reader that is handed an unresolved path finds nothing: the
        # manifest resolved its cells and left this entry relative, so a
        # missing record read as present.
        resolved = _against(root, off_named)
        if not resolved.is_file():
            raise FileNotFoundError(
                f"best_off_grid record does not resolve: {off_named}")
        off_grid["candidate_record"] = str(resolved)
    for entry in manifest.get("superseded") or []:
        named = entry.get("record")
        if not named:
            continue
        resolved = _against(root, named)
        if not resolved.is_file():
            raise FileNotFoundError(
                f"superseded record does not resolve: {named}")
        entry["record"] = str(resolved)
    return manifest
