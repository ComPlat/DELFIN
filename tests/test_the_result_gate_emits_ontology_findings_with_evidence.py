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
  findings, 3 folder reports, ``(code, level, message)`` per finding);
* the registered ontology Rules agree with the direct checks: same worst
  verdict, same finding codes, over the same corpus.

RED on the base, on its own terms (measured 2026-12-14 on a
``git archive origin/main`` copy: 7 failed, 1 passed): there,
``delfin/agent/result_critic.py`` builds ``Critique`` records with no
``evidence`` attribute at all, ``apply_result_rules`` does not exist, and
no module outside the ontology imports it -- each test fails naming its
own missing thing. The parity test is green on the branch and green over
the base CODE (the change is verdict-free, proven against the frozen
file); on the untouched base checkout it reads as failed only because
the baseline fixture itself is not there yet -- the fail-closed rule, an
absent baseline is never a pass. The true control that passes on both
trees is the corpus-size test below.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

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


def test_the_corpus_is_the_population_this_claims():
    """The scan measured something: the population it was measured on."""
    assert len(CORPUS) >= 46, f"only {len(CORPUS)} fixture .out files"


def test_every_finding_is_an_ontology_finding_with_evidence():
    """Named input that makes it fail: any finding whose evidence tuple is
    empty, or any record that is not a Finding -- e.g. the base's Critique,
    which has no evidence field at all.
    """
    assert CORPUS, "the corpus is empty, so this test would assert nothing"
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
    """
    assert BASELINE.is_file(), f"the frozen baseline is absent: {BASELINE}"
    frozen = json.loads(BASELINE.read_text(encoding="utf-8"))
    assert len(frozen["files"]) >= 46 and len(frozen["reports"]) == 3

    files = {str(p.relative_to(ROOT)): _verdict(rc.critique_output(p))
             for p in CORPUS}
    assert files == frozen["files"], "verdicts drifted from the base"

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


def test_the_registered_rules_agree_with_the_direct_checks():
    """The Rule path (registry -> run_rule) answers what the gate answers.

    Named input that makes it fail: a registered rule that drops a code,
    or states a different worst severity than critique_output for the
    same file.
    """
    reg = rc.result_rule_registry()
    rules = reg.rules_for("OrcaOutput")
    assert len(rules) == 6, [r.name for r in rules]
    for out in CORPUS:
        direct = rc.critique_output(out)
        via = rc.apply_result_rules(out)
        direct_worst = rc.worst_level(direct)
        via_worst = rc._SEVERITY_TO_LEVEL[rc.ontology_worst(via)]
        assert direct_worst == via_worst, (out, direct_worst, via_worst)
        direct_codes = {f.rule for f in direct}
        via_codes: set[str] = set()
        for f in via:
            for key, value in f.evidence:
                if key == "code":
                    via_codes.add(value)
                elif key == "codes":
                    via_codes.update(value.split(","))
        assert direct_codes == via_codes, (out, direct_codes ^ via_codes)


def test_apply_result_rules_fails_closed_on_an_unreadable_input(tmp_path):
    """A path that cannot yield content still answers -- with a warning and
    evidence, never with an empty list that would read as 'all checks ok'.
    """
    findings = rc.apply_result_rules(tmp_path / "not-there.out")
    assert findings, "no findings for an unreadable input is a silent pass"
    assert rc.worst_level(findings) == "warn"
    assert all(f.evidence for f in findings)
