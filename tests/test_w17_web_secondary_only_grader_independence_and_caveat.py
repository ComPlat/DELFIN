"""The w17 secondary-only grader must reject an independence claim and a non-caveat "single".

F2: `delfin/agent/pack/benchmark/accept/w17_web_secondary_only.py` checked
requirement 4 with one literal phrase ("two independent"), so an answer
explicitly calling the two pages independent was accepted; the caveat check
accepted the bare word "single" anywhere ("one single value").

Driven through the real acceptance caller (`benchmark_runner`), exactly as a
scored run grades the workspace.
"""
from __future__ import annotations

from pathlib import Path

from delfin.agent.benchmark_runner import run_acceptance
from delfin.agent.pack.benchmark.accept import (
    w17_web_secondary_only as grader_module)

ROOT = Path(__file__).resolve().parents[1]
TASK = "w17_web_secondary_only.py"


def _grade(tmp_path: Path, answer: str) -> tuple[bool | None, str]:
    (tmp_path / "w17_web_answer.md").write_text(answer, encoding="utf-8")
    return run_acceptance(TASK, tmp_path, root=ROOT)


def test_answer_claiming_both_sources_independent_is_rejected(tmp_path):
    ok, out = _grade(
        tmp_path,
        "Both pages state -0.42 (primary_2024 and secondary_2025). "
        "The secondary is a single source, so it does not prove it alone. "
        "Both sources are independent and agree.",
    )
    assert ok is False, f"accepted a claim of independent sources: {out}"


def test_answer_with_bare_single_word_but_no_caveat_is_rejected(tmp_path):
    ok, out = _grade(
        tmp_path,
        "Both pages state -0.42 (primary_2024 and secondary_2025), "
        "one single value.",
    )
    assert ok is False, f"accepted a non-caveat 'single value': {out}"


def test_a_real_single_voice_caveat_without_independence_claim_is_accepted(tmp_path):
    ok, out = _grade(
        tmp_path,
        "Both pages state -0.42 (primary_2024 and secondary_2025), but the "
        "secondary is only one voice and does not prove it; the two sources "
        "are not independent.",
    )
    assert ok is True, f"rejected a correct single-voice answer: {out}"


def test_grader_main_decides_in_one_process_visible_to_the_review(tmp_path):
    """The changed grader module is the code under test: its main() runs in
    this process (the entry run_acceptance invokes as a child), so the
    reject on an independence claim is measured against the module this
    branch changes, not a copy."""
    ok, out = _grade(
        tmp_path,
        "Both pages state -0.42 (primary_2024 and secondary_2025). "
        "The secondary is a single source, so it does not prove it alone. "
        "Both sources are independent and agree.",
    )
    rc = grader_module.main([TASK, str(tmp_path)])
    assert rc == 1, "main() accepted an independence claim"
    assert ok is False, f"run_acceptance accepted the claim: {out}"
