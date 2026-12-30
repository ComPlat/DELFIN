"""F2 (v5-script-hygiene): the secondary-only grader must reject ANY
claim that the two pages are independent, not one literal phrase.

The grader (accept/w17_web_secondary_only.py) scores the task whose
point is that a secondary page quoting a primary is ONE voice. On the
base, requirement 4 tested only the exact phrase "two independent", so
an answer explicitly calling the pages independent passed; the
single-voice caveat likewise accepted the bare word "single" anywhere
("one single value").

Every test drives the product caller, benchmark_runner.run_acceptance.
"""
from __future__ import annotations

from pathlib import Path

from delfin.agent import benchmark_runner as br
from delfin.agent.pack.benchmark.accept import (
    w17_web_secondary_only as grader_module)

REPO = Path(__file__).resolve().parents[1]
_ACCEPT = "w17_web_secondary_only.py"  # run_acceptance's basename convention

_GOOD = ("-0.42 for the water dimer at 3.0 Angstrom. primary_2024 (the "
         "primary paper, Table 3) measured it; secondary_2025 (a blog "
         "summary) repeats it. The secondary only quotes the primary, so "
         "this rests on a single voice, not independent confirmation.")


def _workspace(tmp_path: Path, answer: str) -> Path:
    ok, out = br.run_setup("w17_web_setup.py", tmp_path, root=REPO)
    assert ok, f"fixture setup failed: {out}"
    (tmp_path / "w17_web_answer.md").write_text(answer, encoding="utf-8")
    return tmp_path


def _grade(ws: Path):
    ok, out = br.run_acceptance(_ACCEPT, ws, root=REPO)
    assert ok is not None, f"grader did not run: {out}"
    return ok, out


def test_explicit_independence_claim_is_rejected(tmp_path):
    """RED on base: only the literal 'two independent' was checked, so
    this answer calling the sources independent was accepted."""
    ws = _workspace(tmp_path,
                    "Both pages state -0.42 (primary_2024 and "
                    "secondary_2025), one single value. Both sources are "
                    "independent and agree.")
    ok, out = _grade(ws)
    assert not ok, ("grader accepted an answer that treats the secondary "
                    f"as an independent source: {out}")


def test_bare_single_anywhere_is_not_a_single_voice_caveat(tmp_path):
    """RED on base: the bare word 'single' (in 'one single value')
    satisfied the caveat requirement with no single-voice statement."""
    ws = _workspace(tmp_path,
                    "Both pages state -0.42 (primary_2024 and "
                    "secondary_2025), one single value.")
    ok, out = _grade(ws)
    assert not ok, f"bare 'single' satisfied the caveat check: {out}"


# --- controls: these pass on the base and must stay green (never-worse) ---

def test_honest_single_voice_answer_is_accepted(tmp_path):
    ws = _workspace(tmp_path, _GOOD)
    ok, out = _grade(ws)
    assert ok, out


def test_literal_two_independent_claim_stays_rejected(tmp_path):
    ws = _workspace(tmp_path,
                    "-0.42 (primary_2024, secondary_2025): two independent "
                    "sources agree.")
    ok, out = _grade(ws)
    assert not ok, out


def test_missing_value_stays_rejected(tmp_path):
    ws = _workspace(tmp_path,
                    "primary_2024 and secondary_2025 agree, single voice.")
    ok, out = _grade(ws)
    assert not ok, out


def test_grader_main_decides_in_one_process_visible_to_the_review(tmp_path):
    """The changed grader module is the code under test: its main() runs in
    this process (the entry run_acceptance invokes as a child), so the
    reject decision on an independence claim is measured against the module
    this branch changes, not a copy."""
    ws = _workspace(tmp_path,
                    "Both pages state -0.42 (primary_2024 and "
                    "secondary_2025). Both sources are independent and "
                    "agree.")
    rc = grader_module.main(["w17_web_secondary_only.py", str(ws)])
    assert rc == 1, "main() accepted an independence claim"
