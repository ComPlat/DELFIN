"""A builder meets the land check's proof before its own final (R1).

Measured 2026-12-18: 40 of 41 held land results failed on the land check's
mutation proof ("N of M mutants survived") and/or "red_on_base: missing".
Those checks ran only once the lander had the bundle; the arms and the
integrator that wrote the tests were final by then and never saw the
verdict, and the lander made 0 commits on the rework note.

Each case below drives the stage (``stages.advance``) on a planted
repository for an ARM (``p1-a1``, ``no_realrun`` as compose writes it). The
detached proof is replaced only in its START: the same
``proof_steps.measure`` the child process runs is called in this process,
with REAL pytest (the seam the self-check suites use; the cage cannot be
built on a test host). The resume is recorded, not launched.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_a_refactor_lands_on_its_mutation_proof import (  # noqa: E402
    PINS,
    RULES,
    SHIM,
    _main_has_rules,
)
from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN,
    Repo,
    _real_pytest,
)

from delfin.agent.swarm import stages, wave  # noqa: E402

ARM = "p1-a1"
FINAL_TEXT = "ended; no real run asked of it\n"


@pytest.fixture
def arm(tmp_path, monkeypatch):
    """The planted repository, its run state naming one ended arm, the
    inline proof start and a resume that only records its note."""
    repo = Repo(tmp_path, monkeypatch)
    task = {"id": ARM, "base": repo.base, "no_realrun": True}
    run = tmp_path / RUN
    (run / "state.json").write_text(json.dumps({"agents": {ARM: {
        "worktree": str(repo.wt), "branch": "bundle",
        "log": str(tmp_path / "member.log"), "pid": 1, "resumes": 0,
        "task": task}}}))
    (run / "tasks.json").write_text(json.dumps([task]))
    try:
        from delfin.agent.swarm import builder_proof, proof_steps
    except ImportError:         # a tree without the gate: the stage runs as it is
        builder_proof = None
    if builder_proof is not None:
        def inline(run_name, tid, wt, base):
            proof_steps.measure(wt, base, run=run_name, tid=tid,
                                caged_pytest=_real_pytest, cage=(True, ""))
            return {"id": tid, "did": "builder proof started", "why": "inline"}

        monkeypatch.setattr(builder_proof, "start", inline)
    notes: list[str] = []

    def resume(run_name, tid, note="", **_):
        notes.append(note)
        return {"resumed": True}

    monkeypatch.setattr(wave, "resume", resume)
    repo.notes = notes
    repo.run_dir = run
    return repo


def _split(repo, pins: str = PINS) -> None:
    _main_has_rules(repo)
    repo.change("delfin/rules_core.py", RULES)
    repo.change("delfin/rules.py", SHIM)
    repo.change("tests/test_rules_split.py", pins)
    repo.commit("split rules into rules_core")


def _final(repo) -> Path:
    return repo.run_dir / f"{ARM}.final"


def _events(repo) -> list[str]:
    path = repo.run_dir / "events.jsonl"
    if not path.exists():
        return []
    return [json.loads(line)["kind"] for line in path.read_text().splitlines() if line]


def test_a_builder_whose_test_leaves_a_mutant_alive_gets_no_final_and_a_note_naming_it(arm):
    """The pin no longer checks ``classify(10)``: ``x > 10 -> x >= 10`` survives.
    Red on main: the arm was marked final at once and nobody told it."""
    _split(arm, PINS.replace('    assert classify(10) == "big"\n', ""))
    stages.advance(RUN)
    assert not _final(arm).exists()
    assert len(arm.notes) == 1, arm.notes
    note = arm.notes[0]
    assert "a mutant survived: delfin/rules_core.py:2 " in note, note
    assert "Proof round 1 of 3" in note


def test_a_builder_whose_test_is_green_on_the_base_is_named(arm):
    """A new refusal of negative input, tested only with what main already
    answers: the test is green on the base and the note names it."""
    _main_has_rules(arm)
    arm.change("delfin/rules.py", RULES.replace(
        "def classify(x):\n",
        'def classify(x):\n    if x < 0:\n        raise ValueError("negative")\n'))
    arm.change("tests/test_rules_feature.py",
               "from delfin.rules import classify\n\n\n"
               "def test_small_numbers_are_small():\n"
               "    assert classify(4) == 'small'\n")
    arm.commit("refuse negative input")
    stages.advance(RUN)
    assert not _final(arm).exists()
    assert len(arm.notes) == 1, arm.notes
    assert ("not red on the base: tests/test_rules_feature.py::"
            "test_small_numbers_are_small") in arm.notes[0], arm.notes[0]


def test_a_clean_builder_finals_unchanged_on_a_measured_proof(arm):
    """Every mutant of the moved lines dies: the arm is final with the text
    it always had, no resume -- and the proof it passed is on record (red on
    main: no proof ran, so no record exists)."""
    _split(arm)
    stages.advance(RUN)
    assert arm.notes == []
    assert _final(arm).read_text() == FINAL_TEXT
    got = json.loads((arm.run_dir / f"{ARM}.proof.landtest_result.json").read_text())
    assert got["red_on_base"] == "mutation_proof", got
    assert got["fixable"] == [] and got["mutants_applied"] >= 3, got


def test_the_round_cap_writes_the_final_held_with_the_reason(arm):
    """An arm that never fixes its test is resumed three times (the lander's
    own cap), then marked final HELD with the reason: nothing loops."""
    _split(arm, PINS.replace('    assert classify(10) == "big"\n', ""))
    for _ in range(6):
        stages.advance(RUN)
        if _final(arm).exists():
            break
    assert len(arm.notes) == 3, len(arm.notes)
    text = _final(arm).read_text()
    assert text.startswith(FINAL_TEXT) and "held: " in text, text
    assert "survived" in text, text
    assert (arm.run_dir / f"{ARM}.proof_held").exists()
    assert "builder_proof_held" in _events(arm)


# -- a builder's reason reaches the land check without a hand copy -----------

NODE = "tests/test_rules_feature.py::test_small_numbers_are_small"


def _feature_green_on_the_base(repo) -> None:
    """A new refusal tested only with what main already answers: green on the
    base, its mutants survive -- not red, unless a reason is given."""
    _main_has_rules(repo)
    repo.change("delfin/rules.py", RULES.replace(
        "def classify(x):\n",
        'def classify(x):\n    if x < 0:\n        raise ValueError("negative")\n'))
    repo.change("tests/test_rules_feature.py",
                "from delfin.rules import classify\n\n\n"
                "def test_small_numbers_are_small():\n"
                "    assert classify(4) == 'small'\n")
    repo.commit("refuse negative input")


def _not_red_at_land(repo) -> list[str]:
    from delfin.agent.swarm import landcheck
    got = landcheck.run(repo.wt, repo.base, run=RUN, tid="zz-land",
                        caged_pytest=_real_pytest, cage=(True, ""))
    return [f for f in got["findings"] if f.startswith(f"not red on the base: {NODE}")]


@pytest.mark.parametrize("arm_gives_a_reason", [True, False])
def test_an_arms_recorded_reason_reaches_the_land_check_without_a_hand_copy(
        arm, arm_gives_a_reason):
    """The arm writes the reason in ITS PR.md and its proof passes on it; the
    lander's PR.md (the same worktree, rewritten) does not repeat it. The land
    check reads the arm's proof record and does not block. With no reason
    anywhere it still blocks. Red on main: no record and no reader, so the
    land check blocks in both cases."""
    _feature_green_on_the_base(arm)
    pr = arm.wt / "scratch" / "PR.md"
    pr.parent.mkdir(parents=True, exist_ok=True)
    pr.write_text(f"- {NODE}: pins the small branch main already answers\n"
                  if arm_gives_a_reason else "arm report\n")
    stages.advance(RUN)
    assert _final(arm).exists() is arm_gives_a_reason, arm.notes
    pr.write_text("lander report: bundles p1\n")
    blocked = _not_red_at_land(arm)
    assert bool(blocked) is not arm_gives_a_reason, blocked


def test_a_recorded_reason_from_a_builder_not_in_the_bundle_does_not_unblock(arm):
    """A proof record whose builder HEAD the bundle does NOT contain carries a
    reason for the very test id: the land check must still block, because
    that builder's work (and its reason) is not what lands."""
    from test_the_harness_runs_the_landers_self_check import _git

    from delfin.agent.swarm import landcheck
    _feature_green_on_the_base(arm)
    _git("checkout", "-q", "-b", "elsewhere", "origin/main", cwd=arm.wt)
    arm.change("delfin/other.py", "OTHER = 1\n")
    other = arm.commit("a builder's branch the bundle never merged")
    _git("checkout", "-q", "bundle", cwd=arm.wt)
    landcheck.write_record(RUN, "p9-a1.proof", {
        "head": other, "reasons": {NODE: "pins the small branch main already answers"}})
    pr = arm.wt / "scratch" / "PR.md"
    pr.parent.mkdir(parents=True, exist_ok=True)
    pr.write_text("lander report: bundles p1\n")
    assert _not_red_at_land(arm), "a reason from an unmerged builder unblocked the land"
