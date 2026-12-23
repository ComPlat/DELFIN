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


def test_the_round_cap_holds_the_arm_for_a_person_with_the_reason(arm):
    """An arm that never fixes its test is resumed three times (the lander's
    own cap), then HELD for a person -- never final, never resumed again by
    the stage: the marker and the event say why."""
    _split(arm, PINS.replace('    assert classify(10) == "big"\n', ""))
    rows = []
    for _ in range(6):
        rows = stages.advance(RUN)
    assert len(arm.notes) == 3, len(arm.notes)
    assert not _final(arm).exists()
    assert [r["did"] for r in rows if r["id"] == ARM] == ["held for a person"], rows
    held = (arm.run_dir / f"{ARM}.proof_held").read_text()
    assert "after 3 round(s)" in held and "survived" in held, held
    assert _events(arm).count("builder_proof_held") == 1
    from delfin.agent.swarm import guard
    state = json.loads((arm.run_dir / "state.json").read_text())
    (arm.run_dir / "state.json").write_text(json.dumps({**state, "driven": True}))
    assert [f["kind"] for f in guard.find_stalls() if f["id"] == ARM] == ["held"]


# -- a builder cannot excuse itself -------------------------------------------

FEATURE_NODE = "tests/test_rules_feature.py::test_small_numbers_are_small"


def _feature_green_on_the_base(repo) -> None:
    """A new refusal tested only with what main already answers."""
    _main_has_rules(repo)
    repo.change("delfin/rules.py", RULES.replace(
        "def classify(x):\n",
        'def classify(x):\n    if x < 0:\n        raise ValueError("negative")\n'))
    repo.change("tests/test_rules_feature.py",
                "from delfin.rules import classify\n\n\n"
                "def test_small_numbers_are_small():\n"
                "    assert classify(4) == 'small'\n")
    repo.commit("refuse negative input")


def _report(repo, text: str, rel: str = "scratch/PR.md") -> None:
    path = repo.wt / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def test_an_arm_with_a_reason_line_for_its_green_on_base_test_is_still_resumed(arm):
    """The arm's own PR.md names the test with a reason: the land check's
    rule for the LANDER would accept it, the builder's proof does not. Red on
    the reason-reading proof: the line cleared it and the arm went final."""
    _feature_green_on_the_base(arm)
    _report(arm, f"- {FEATURE_NODE}: pins the small branch main already answers\n")
    stages.advance(RUN)
    assert not _final(arm).exists()
    assert len(arm.notes) == 1 and FEATURE_NODE in arm.notes[0], arm.notes


def test_an_arm_that_says_blocked_is_shown_held_for_a_person(arm):
    """The way out of a proof it cannot meet is BLOCKED: no final, no resume,
    and the tick's stall reader and ``wave status`` both name the arm as held
    for a person -- the hold mechanism every other stage hold uses."""
    from delfin.agent.swarm import guard
    _feature_green_on_the_base(arm)
    _report(arm, "the base already answers every input this test can give\n",
            "scratch/BLOCKED.md")
    state = json.loads((arm.run_dir / "state.json").read_text())
    (arm.run_dir / "state.json").write_text(json.dumps({**state, "driven": True}))
    stages.advance(RUN)
    assert arm.notes == [] and not _final(arm).exists()
    held = (arm.run_dir / f"{ARM}.proof_held").read_text()
    assert "BLOCKED by the member (the base already answers" in held, held
    stalls = [f for f in guard.find_stalls() if f["id"] == ARM]
    assert [f["kind"] for f in stalls] == ["held"], stalls
    assert "builder_proof_blocked" in stalls[0]["why"], stalls
    row = next(m for m in wave.status(RUN)["members"] if m["id"] == ARM)
    assert "proof_held" in row["marks"], row


def test_the_lander_does_not_start_while_an_arm_is_held_on_its_proof(arm):
    """While an arm of the run is held on its proof, a lander whose integrator
    is final still does not start; a person's resume lifts the hold (the
    marker is a ``wave.HOLD_MARKERS`` name) and the lander may start."""
    _feature_green_on_the_base(arm)
    _report(arm, "cannot be met\n", "scratch/BLOCKED.md")
    stages.advance(RUN)
    (arm.run_dir / "p1-int.final").write_text("after its real run\n")
    lander = {"id": "zz-land", "after": [f"{RUN}/p1-int.final"]}
    assert wave.ready(lander) is False
    assert "proof_held" in wave.HOLD_MARKERS
    (arm.run_dir / f"{ARM}.proof_held").unlink()     # what a person's resume does
    assert wave.ready(lander) is True


# -- builder proofs share the land duties' cap -------------------------------


def test_arms_finishing_together_start_at_most_the_cap_of_proofs(arm, monkeypatch):
    """Three arms end in one tick with ``land_check_max_parallel`` 2: two
    proofs start, the third waits for a slot, and no arm is final. Red on an
    uncapped gate: three detached proofs start at once."""
    import os

    from delfin.agent.swarm import builder_proof, land
    _split(arm)
    arms = ["p1-a1", "p1-a2", "p1-a3"]
    tasks = [{"id": t, "base": arm.base, "no_realrun": True} for t in arms]
    (arm.run_dir / "state.json").write_text(json.dumps({"agents": {t["id"]: {
        "worktree": str(arm.wt), "branch": "bundle",
        "log": str(arm.root / "member.log"), "pid": 1, "resumes": 0, "task": t}
        for t in tasks}}))
    (arm.run_dir / "tasks.json").write_text(json.dumps(tasks))
    monkeypatch.setattr(land, "_swarm_settings", lambda: {"land_check_max_parallel": 2})
    me = os.getpid()
    monkeypatch.setattr(wave, "alive", lambda pid: pid == me)
    started = []

    def detached_start(run_name, tid, wt, base):
        started.append(tid)
        (wave.run_dir(run_name) / f"{tid}.proof_running").write_text(str(me))
        return {"id": tid, "did": "builder proof started", "why": "held open"}

    monkeypatch.setattr(builder_proof, "start", detached_start)
    rows = stages.advance(RUN)
    assert len(started) == 2, started
    assert [r["id"] for r in rows if r["did"].startswith("waiting for a duty slot")] \
        == [t for t in arms if t not in started], rows
    assert not any((arm.run_dir / f"{t}.final").exists() for t in arms)


# -- the mutants run only when a survivor could be named ----------------------


def _feature_red_on_the_base(repo) -> None:
    """A new refusal and a test that is RED on the base (main has no refusal)."""
    _main_has_rules(repo)
    repo.change("delfin/rules.py", RULES.replace(
        "def classify(x):\n",
        'def classify(x):\n    if x < 0:\n        raise ValueError("negative")\n'))
    repo.change("tests/test_rules_refusal.py",
                "import pytest\n\nfrom delfin.rules import classify\n\n\n"
                "def test_negative_input_is_refused():\n"
                "    with pytest.raises(ValueError):\n"
                "        classify(-1)\n")
    repo.commit("refuse negative input")


@pytest.mark.parametrize("security_relevant", [False, True])
def test_the_builders_mutants_run_only_when_a_survivor_could_block(
        arm, monkeypatch, security_relevant):
    """Every added test is red on the base: no survivor could be named, so a
    builder's proof skips the mutants -- unless one is security-relevant, whose
    survivor blocks by itself. Red on main: no proof record at all."""
    from delfin.agent.swarm import landcheck
    if security_relevant:
        monkeypatch.setattr(landcheck, "SECURITY_RELEVANT_MODULES", ("delfin/rules.py",))
    _feature_red_on_the_base(arm)
    stages.advance(RUN)
    got = json.loads((arm.run_dir / f"{ARM}.proof.landtest_result.json").read_text())
    assert got["not_red"] == [] and got["mutants_chosen"] >= 1, got
    if security_relevant:
        # ``x < 0 -> x <= 0`` survives (no test asks about 0): a blocking
        # survivor, so the arm is resumed with it rather than finalled.
        assert got["mutants_applied"] >= 1 and "mutants_skipped" not in got, got
        assert not _final(arm).exists() and "security-relevant" in arm.notes[0]
    else:
        assert got["mutants_applied"] == 0 and got.get("mutants_skipped"), got
        assert _final(arm).read_text() == FINAL_TEXT


# -- the remaining edges: no record, an integrator, a test red on its head ----


def test_a_proof_that_never_leaves_a_record_is_started_three_times_then_final(
        arm, monkeypatch):
    """A proof process that dies without a record is started again on the
    next tick -- at most ROUNDS times on one HEAD, then the arm is final with
    the sentence that the proof was not measured. Nothing restarts for ever."""
    from delfin.agent.swarm import builder_proof
    _split(arm)
    started = []
    monkeypatch.setattr(builder_proof, "start", lambda r, t, w, b: started.append(t)
                        or {"id": t, "did": "builder proof started", "why": "no record"})
    for _ in range(8):
        stages.advance(RUN)
        if _final(arm).exists():
            break
    assert len(started) == builder_proof.ROUNDS, started
    assert "proof not measured: 3 runs on" in _final(arm).read_text()


def test_an_integrator_meets_the_proof_before_its_final(arm):
    """The integrator (``<pkg>-int``) writes tests too: its surviving mutant
    keeps it from final and is named to it."""
    _split(arm, PINS.replace('    assert classify(10) == "big"\n', ""))
    task = {"id": "p1-int", "base": arm.base}
    (arm.run_dir / "state.json").write_text(json.dumps({"agents": {"p1-int": {
        "worktree": str(arm.wt), "branch": "bundle",
        "log": str(arm.root / "member.log"), "pid": 1, "resumes": 0, "task": task}}}))
    held = stages._mark_final(RUN, "p1-int", "after its real run\n", arm.wt)
    assert held and held["did"] == "builder proof findings", held
    assert not (arm.run_dir / "p1-int.final").exists()
    assert "a mutant survived: delfin/rules_core.py:2 " in arm.notes[0]


def test_an_added_test_red_on_the_builders_own_head_is_named(arm):
    """An added test that FAILS on the branch merged with the base is red on
    the base too, so no not-red line names it: the proof's own line does."""
    _main_has_rules(arm)
    arm.change("tests/test_rules_wrong.py",
               "from delfin.rules import classify\n\n\n"
               "def test_four_is_big():\n"
               "    assert classify(4) == 'big'\n")
    arm.commit("a test that is wrong")
    stages.advance(RUN)
    assert not _final(arm).exists()
    assert ("your added test is not green on your branch merged with the base: "
            "tests/test_rules_wrong.py::test_four_is_big") in arm.notes[0], arm.notes
