"""The result gate answers in ontology Findings, and each one carries evidence.

Two types answered one concept: the gate built its own ``Critique`` (no
evidence field) while the ontology's ``Finding`` (delfin/ontology/core/
rules.py) carried ``rule / severity / reason / evidence``. Step 3 of
docs/ONTOLOGY.md decided the gate speaks the ontology's type. This file
pins the four things that decision must mean, and nothing else:

* every finding ``critique_output`` / ``critique_folder`` emits is a
  ``delfin.ontology.core.rules.Finding`` with a NON-EMPTY ``evidence``
  tuple, over every fixture ``.out`` the repository already has and over
  the synthetic shapes the existing suites use;
* ``Critique(`` is gone from ``delfin/`` (measured over the shipped tree,
  not through git, so it answers the same wherever it runs);
* the ontology is no longer unmounted: at least one module OUTSIDE
  ``delfin/ontology/`` imports it (today exactly the gate);
* the gate's verdicts are UNCHANGED — recomputed here and compared with
  the baseline frozen on the untouched base
  (``tests/fixtures/result_critic_base_verdicts.json``: 46 files, 114
  findings, 3 folder reports, ``(code, level, message)`` per finding).

RED on the base, on its own terms (measured 2026-12-14 on a
``git archive origin/main`` copy: 6 failed, 1 passed): there,
``delfin/agent/result_critic.py`` builds ``Critique`` records with no
``evidence`` attribute at all, and no module outside the ontology imports
it -- each test fails naming its own missing thing. The parity test is
green on the branch and green over the base CODE (the change is
verdict-free, proven against the frozen file); on the untouched base
checkout it reads as failed only because the baseline fixture itself is
not there yet -- the fail-closed rule, an absent baseline is never a
pass. The corpus-size assertion is folded into
test_every_finding_is_an_ontology_finding_with_evidence (which is red on the
base on its own terms), so no test here passes on the base.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pytest

from delfin.agent import result_critic as rc
from delfin.ontology.core.rules import Finding

ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT / "tests" / "fixtures" / "result_critic_base_verdicts.json"
CORPUS = sorted((ROOT / "tests" / "fixtures").rglob("*.out"))
FOLDER_CORPUS = [
    ROOT / "tests" / "fixtures" / "gibbs_profile" / "synthetic" / "orca6" / s
    for s in ("saddle", "cation", "")
]


def _verdict(findings) -> list:
    """(code, gate-level, message) on either tree: the base records have
    code/level/message, branch Findings have rule/severity/reason."""
    rows = []
    for f in findings:
        code = getattr(f, "code", None) or f.rule
        level = f.level if hasattr(f, "level") else rc.finding_level(f)
        message = getattr(f, "message", None) or f.reason
        rows.append([code, level, message])
    return rows


def test_every_finding_is_an_ontology_finding_with_evidence():
    """Named input that makes it fail: any finding whose evidence tuple is
    empty, or any record that is not a Finding -- e.g. the base's Critique,
    which has no evidence field at all.
    """
    assert CORPUS, "the corpus is empty, so this test would assert nothing"
    assert len(CORPUS) >= 46, f"only {len(CORPUS)} fixture .out files"
    n = 0
    for out in CORPUS:
        for f in rc.critique_output(out):
            assert isinstance(f, Finding), f"{out.name}: {type(f).__name__}"
            assert f.evidence, f"{out.name}: rule {f.rule} has no evidence"
            n += 1
    assert n >= 100, f"only {n} findings seen -- the corpus did not run"


def test_synthetic_shapes_also_carry_evidence(tmp_path):
    """The shapes the suites pin (clean minimum, saddle, empty file) too --
    evidence is not an accident of the recorded fixtures.
    """
    clean = tmp_path / "ok.out"
    clean.write_text("ORCA TERMINATED NORMALLY\n"
                     "FINAL SINGLE POINT ENERGY     -1234.567890\n"
                     "GEOMETRY OPTIMIZATION CYCLE   12\n"
                     "THE OPTIMIZATION HAS CONVERGED\n"
                     "VIBRATIONAL FREQUENCIES\n")
    for findings in (rc.critique_output(clean),
                     rc.critique_output(tmp_path / "missing.out")):
        assert findings
        for f in findings:
            assert isinstance(f, Finding)
            assert f.evidence, f"rule {f.rule} emitted a finding without evidence"
            assert f.to_json()["evidence"], f"rule {f.rule}: JSON drops evidence"


def test_no_critique_construction_is_left_in_the_product():
    """Measured over the shipped tree (git may be absent where this runs).

    Named input that makes it fail: any 'Critique(' inside delfin/ -- on
    the base there are 32 of them.
    """
    pattern = re.compile(r"Critique\(")
    hits = [str(p.relative_to(ROOT))
            for p in sorted((ROOT / "delfin").rglob("*.py"))
            if pattern.search(p.read_text(encoding="utf-8", errors="replace"))]
    assert not hits, f"Critique is still constructed in: {hits}"


def test_the_gate_is_the_ontology_consumer_outside_the_package():
    """At least one module outside delfin/ontology imports it, and the call
    that reaches it is real: the ontology Finding is what the gate returns.
    """
    pattern = re.compile(r"(?:from|import)\s+delfin\.ontology\b")
    importers = [str(p.relative_to(ROOT))
                 for p in sorted((ROOT / "delfin").rglob("*.py"))
                 if "delfin/ontology/" not in str(p.relative_to(ROOT))
                 and pattern.search(p.read_text(encoding="utf-8", errors="replace"))]
    assert importers, "nothing outside delfin/ontology imports the ontology"
    out = Path("tests/fixtures/gibbs_profile/synthetic/orca6/saddle/saddle.out")
    findings = rc.critique_output(ROOT / out)
    assert findings and all(isinstance(f, Finding) for f in findings), (
        f"{importers} import the ontology but the gate does not return its type")


def test_verdicts_are_identical_to_the_frozen_base():
    """CONTROL (green on both trees): the same inputs, the same verdicts.

    The baseline holds (code, level, message) per finding for 46 fixture
    files, 3 folder scans, the worst-level per file, and the formatted
    reports, recorded on the untouched base. Fail-closed: a missing
    baseline is a failure, not a pass.

    Fixtures the baseline predates are checked on their own terms instead:
    every verdict row must carry a known (code, level) pair whose message
    is a non-empty string, and the file must have produced at least one
    finding -- a new fixture that drifts from the gate's own vocabulary
    fails here, without re-freezing the base's recorded verdicts.
    """
    assert BASELINE.is_file(), f"the frozen baseline is absent: {BASELINE}"
    frozen = json.loads(BASELINE.read_text(encoding="utf-8"))
    assert len(frozen["files"]) >= 46 and len(frozen["reports"]) == 3

    known_pairs = {(row[0], row[1])
                   for rows in frozen["files"].values() for row in rows}
    assert known_pairs, "the baseline holds no verdict rows at all"

    files = {str(p.relative_to(ROOT)): _verdict(rc.critique_output(p))
             for p in CORPUS}
    frozen_files = frozen["files"]
    missing = sorted(set(frozen_files) - set(files))
    assert not missing, (
        f"frozen fixtures no longer in the corpus, so their verdicts would "
        f"go unchecked: {missing}")
    for rel, rows in files.items():
        if rel in frozen_files:
            continue
        assert rows, f"{rel}: a fixture added after the freeze must be judged"
        for row in rows:
            assert (row[0], row[1]) in known_pairs, (
                f"{rel}: verdict {row[:2]} is outside the base's known "
                f"(code, level) vocabulary {sorted(known_pairs)}")
            assert isinstance(row[2], str) and row[2].strip(), (
                f"{rel}: empty verdict message")
    frozen_view = {rel: frozen_files[rel] for rel in files if rel in frozen_files}
    current_view = {rel: files[rel] for rel in frozen_view}
    assert current_view == frozen_view, "verdicts drifted from the base"

    worst = {k: rc.worst_level(rc.critique_output(ROOT / k))
             for k in frozen["worst"]}
    assert worst == frozen["worst"]

    folders, reports = {}, {}
    for path in FOLDER_CORPUS:
        rel = str(path.relative_to(ROOT))
        by_file = rc.critique_folder(path)
        folders[rel] = {name: _verdict(crits) for name, crits in by_file.items()}
        reports[rel] = rc.format_report(by_file)
    assert folders == frozen["folders"]
    assert reports == frozen["reports"], "the human report text drifted"


def test_a_frozen_fixture_missing_from_the_corpus_fails_the_parity(monkeypatch):
    """The parity check compares only the files both sides hold, so it must
    also refuse a frozen file the corpus no longer holds: otherwise a deleted
    or renamed fixture drops out of the comparison and its verdicts are never
    checked again.

    Failing input: the corpus minus one frozen file (the file stays on disk,
    so only the corpus-side comparison can notice it).
    """
    frozen = json.loads(BASELINE.read_text(encoding="utf-8"))
    gone = sorted(frozen["files"])[0]
    corpus = [p for p in CORPUS if str(p.relative_to(ROOT)) != gone]
    assert len(corpus) == len(CORPUS) - 1, gone
    monkeypatch.setattr(sys.modules[__name__], "CORPUS", corpus)
    with pytest.raises(AssertionError, match="no longer in the corpus"):
        test_verdicts_are_identical_to_the_frozen_base()
