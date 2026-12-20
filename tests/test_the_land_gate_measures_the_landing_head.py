"""The land gate measures the LANDING head, not always the asker's own (R1).

Measured 2026-12-17 (three bundles: d-rework-gate, night-hold-deadline,
d-move-renders-identical): each passed its land check and was judged FIX
FIRST twice, because the fixer's commits (``wave/<run>/zz-fix``) never
reached the head the land check measured (``wave/<run>/zz-land``) -- the
gate compared every record against zz-land's HEAD only, so a result for old
code was served and the fixer's work was never the measurement.

Each case drives the product path this package wires:

* the gate through ``stages._land_test_gate`` -- the stage function
  ``advance`` calls (the harness suite's own convention for the tick);
* the resume through ``wave.resume`` -- the function the
  ``delfin-agent swarm wave resume`` verb calls (cli_swarm ``resume``).

Red on origin/main for the reason each names: ``landline`` does not exist
there, and the gate compares the record against the asking member's HEAD
only -- a finalled ``zz-fix`` is never the measured head, a diverged one is
never refused, and a resume never parks the ``.final``.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN,
    Repo,
    TID,
)

from delfin.agent.swarm import landcheck, stages, wave  # noqa: E402

FIXER = "zz-fix"


def _git(*args: str, cwd: Path) -> None:
    subprocess.run(["git", *args], cwd=str(cwd), check=True,
                   capture_output=True, text=True)


def _head(wt: Path) -> str:
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(wt),
                          check=True, capture_output=True, text=True
                          ).stdout.strip()


def _add_fixer(repo: Repo, *, from_main: bool = False):
    """A second member ``zz-fix``: a clone of the lander whose branch carries
    zz-land's HEAD plus one commit -- or diverges (``from_main``), which is
    the refusal case."""
    fixer_wt = repo.root / "zzfix-wt"
    if from_main:
        # A commit ONLY the lander has: zz-fix's branch from origin/main now
        # misses it, which is the diverged line the gate must refuse.
        repo.change("delfin/lander.py", "LAND = 1\n")
        repo.commit("the lander's own commit")
    _git("clone", "-q", str(repo.wt), str(fixer_wt), cwd=repo.root)
    start = "origin/main" if from_main else "origin/bundle"
    _git("checkout", "-q", "-b", "zzfixline", start, cwd=fixer_wt)
    (fixer_wt / "delfin" / "fix.py").write_text("FIX = 1\n")
    _git("add", "-A", cwd=fixer_wt)
    _git("commit", "-qm", "the fixer's commit", cwd=fixer_wt)
    head = _head(fixer_wt)
    run = repo.root / RUN
    state = json.loads((run / "state.json").read_text())
    state["agents"][FIXER] = {
        "worktree": str(fixer_wt), "branch": "zzfixline",
        "log": str(repo.root / "fixer.log"), "pid": 1, "resumes": 0,
        "task": {"id": FIXER, "base": repo.base}}
    (run / "state.json").write_text(json.dumps(state))
    tasks = json.loads((run / "tasks.json").read_text())
    tasks.append({"id": FIXER, "base": repo.base})
    (run / "tasks.json").write_text(json.dumps(tasks))
    repo.run_dir = run
    return fixer_wt, head


def _finish_line(repo: Repo) -> None:
    """zz-land AND zz-fix finished: the landing head is zz-fix's."""
    run = repo.run_dir
    (run / f"{TID}.final").write_text("ended\n")
    (run / f"{FIXER}.final").write_text("ended\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _record_for(repo, head):
    return landcheck.write_record(RUN, TID, {"head": head, "findings": [],
                                             "base": repo.base})


def test_gate_measures_the_zzfix_head_once_zzfix_has_finalled(repo):
    """(a) A run with a finalled zz-fix -> the gate measures the zz-fix head.

    Red on origin/main: the gate compares the record against zz-land's HEAD,
    sees no record for IT, and starts a duty on zz-land's worktree -- the
    fixer's commits are never what is measured, which is why the three
    bundles were judged FIX FIRST twice."""
    fixer_wt, fixer_head = _add_fixer(repo)
    _finish_line(repo)
    _record_for(repo, fixer_head)
    started = []

    def start(run, tid, wt, base):
        started.append((wt, base))
        return {"id": tid, "did": "land-test started (inline)", "why": "inline"}

    task = {"id": TID, "base": repo.base}
    row = stages._land_test_gate(RUN, TID, Path(repo.wt), task, start=start)
    got = landcheck.read_record(RUN, TID)
    # The record for the LANDING head is served as clean -- never re-measured
    # on the asker's own HEAD, and never a duty on zz-land's worktree.
    assert row["did"] == "land-test clean", row
    assert str(got.get("head")) == fixer_head
    assert started == [], started


def test_gate_refuses_a_landing_head_missing_a_finished_stage(repo):
    """(b) A landing head missing the finished zz-land -> refused, no record.

    Red on origin/main: no refusal exists there -- the gate proceeds to
    measure the asker's HEAD and serves the stale record for old code."""
    fixer_wt, fixer_head = _add_fixer(repo, from_main=True)
    _finish_line(repo)
    _record_for(repo, fixer_head)
    started = []

    def start(run, tid, wt, base):
        started.append((wt, base))
        return {"id": tid, "did": "land-test started (inline)", "why": "inline"}

    task = {"id": TID, "base": repo.base}
    row = stages._land_test_gate(RUN, TID, Path(repo.wt), task, start=start)
    assert row["did"] == "land-test refused", row
    assert "does not contain the finished zz-land" in row["why"], row
    assert started == [], started


def test_resume_of_a_finalled_member_parks_the_final(repo, monkeypatch):
    """(c) Resume of a finalled member -> .final parked, the tick re-measures.

    Red on origin/main: ``wave.resume`` never moves the mark -- an operator
    renamed it by hand (the 2026-12-17 field case)."""

    def launch(run, tid, *a, **kw):
        return {"resumed": True}

    monkeypatch.setattr(wave, "_launch_resume", launch)
    run = repo.root / RUN
    run.mkdir(exist_ok=True)
    (run / f"{TID}.final").write_text("ended\n")
    wave.resume(RUN, TID, wait_for_room=False)
    parked = run / f"{TID}.final.pre-resume-1"
    assert parked.exists(), "the .final was never parked"
    assert not (run / f"{TID}.final").exists()


def test_control_gate_on_a_line_without_a_fixer(repo):
    """Control, green on BOTH sides: no zz-fix in the run -> the gate measures
    the asker's own HEAD and serves its record. The change adds no behaviour
    where the land line has one stage."""
    _record_for(repo, _head(repo.wt))
    started = []

    def start(run, tid, wt, base):
        started.append((wt, base))
        return {"id": tid, "did": "land-test started (inline)", "why": "inline"}

    task = {"id": TID, "base": repo.base}
    row = stages._land_test_gate(RUN, TID, Path(repo.wt), task, start=start)
    assert row["did"] == "land-test clean", row


# --- Mutation-proof killers (proof round 1: 9 survivors) -----------------
# Each test asserts the exact branch/value a surviving mutant flips. Every
# one is red on origin/main: `landline` is new on this branch, so the lazy
# import fails there (ModuleNotFoundError), and the gate killer's serve can
# only happen with the landing-head logic.


def test_contains_is_false_when_a_head_is_missing(repo, monkeypatch):
    """Kills landline.py:79 flip_return (empty-argument guard).

    The guard returns False when either side of the containment is unknown;
    flipped, it answers True -- "the line contains it" -- which would let a
    landing head that misses a finished stage be measured. The exact
    contract: an unanswerable containment is False, never True.
    """
    from delfin.agent.swarm import landline
    head = _head(repo.wt)
    assert landline.contains(repo.wt, "", head) is False
    assert landline.contains(repo.wt, head, "") is False


def test_contains_fails_closed_when_git_raises(repo, monkeypatch):
    """Kills landline.py:84 flip_return (the except arm).

    A git that cannot answer must say False (fail closed), never True --
    a flipped mutant turns every git failure into "the line contains it".
    """
    import delfin.agent.swarm.landline as landline

    def boom(args, wt, timeout=120):
        raise RuntimeError("injected git failure")

    monkeypatch.setattr(landline, "_git", boom)
    assert landline.contains(repo.wt, _head(repo.wt), _head(repo.wt)) is False


def test_annotate_members_empty_range_says_no_commit(repo):
    """Kills landline.py:224 negate_condition (`if not shas:`).

    Empty range (HEAD == base): the reason must be named -- a flipped guard
    returns ``{"annotated": [], "why": ""}``, the silent empty answer. Real
    range: the commit is annotated -- a flipped guard refuses a real one.
    """
    import delfin.agent.swarm.landline as landline
    out = landline.annotate_members(repo.wt, repo.base, RUN, TID)
    assert out["annotated"] == [], out
    assert "no commit to attribute" in out["why"], out
    # The other direction: a real commit IS annotated (the flip would refuse).
    repo.change("delfin/mod.py", "X = 1\n")
    sha = repo.commit("the bundle's commit")
    out = landline.annotate_members(repo.wt, repo.base, RUN, TID)
    assert out["annotated"] == [sha], out
    assert out["why"] == "", out


def test_annotate_members_refused_note_is_never_recorded_as_annotated(repo, monkeypatch):
    """Kills landline.py:236 negate_condition (`if rc != 0:`) and :237
    (`if not out["why"]:`).

    The note write is refused (exit 1, no exception): the commit must stay
    out of ``annotated`` (236 -- a flip records a refused write as done) and
    the reason must be filled (237 -- a flip writes it only when it is
    already non-empty, i.e. never here)."""
    import subprocess

    import delfin.agent.swarm.landline as landline
    repo.change("delfin/mod.py", "X = 2\n")
    sha = repo.commit("the bundle's second commit")
    real = landline._git

    def refuse_notes(args, wt, timeout=120):
        if args[:1] == ["notes"]:
            return subprocess.CompletedProcess(args, 1, "", "refused")
        return real(args, wt, timeout=timeout)

    monkeypatch.setattr(landline, "_git", refuse_notes)
    out = landline.annotate_members(repo.wt, repo.base, RUN, TID)
    assert out["annotated"] == [], out
    assert "refused" in out["why"], out


def test_annotate_members_raised_git_failure_is_never_annotated(repo, monkeypatch):
    """Kills landline.py:236 negate_condition, the except-arm spelling.

    When the note write RAISES, the except arm sets ``rc = -1`` so the
    commit is refused, never recorded as annotated. Flipped to ``rc = 0``,
    the raised failure falls through to ``annotated.append`` -- authorship
    recorded for a commit whose note could not be written. The same test
    also pins the reason text the except arm writes (the 237 guard reads
    it as already-set)."""
    import delfin.agent.swarm.landline as landline
    repo.change("delfin/mod.py", "X = 4\n")
    sha = repo.commit("the bundle's fourth commit")
    real = landline._git

    def raise_notes(args, wt, timeout=120):
        if args[:1] == ["notes"]:
            raise RuntimeError("injected: the note write failed")
        return real(args, wt, timeout=timeout)

    monkeypatch.setattr(landline, "_git", raise_notes)
    out = landline.annotate_members(repo.wt, repo.base, RUN, TID)
    assert out["annotated"] == [], out
    assert "could not be written" in out["why"], out


def test_member_notes_reads_the_note_back(repo):
    """Kills landline.py:248 negate_condition (`if got.returncode != 0`).

    Acceptance (d): the model is recoverable from the note. A flipped guard
    answers [] for a note that EXISTS -- the attribution is unreadable.
    """
    import delfin.agent.swarm.landline as landline
    repo.change("delfin/mod.py", "X = 3\n")
    sha = repo.commit("the bundle's third commit")
    landline.annotate_members(repo.wt, repo.base, RUN, TID)
    got = landline.member_notes(repo.wt, sha)
    assert got != [], got
    assert "agent: r140/zz-land" in got, got


def test_park_final_counts_existing_parked_marks(repo):
    """Kills landline.py:281 negate_condition (`if tail.isdigit():`).

    Two parked marks exist, so the next park is ``pre-resume-3``; a flipped
    guard skips the max() and parks as ``pre-resume-1``, silently
    overwriting the older parked mark."""
    import delfin.agent.swarm.landline as landline
    run = repo.root / RUN
    run.mkdir(exist_ok=True)
    (run / f"{TID}.final.pre-resume-1").write_text("older\n")
    (run / f"{TID}.final.pre-resume-2").write_text("oldest\n")
    (run / f"{TID}.final").write_text("ended\n")
    parked = landline.park_final(RUN, TID, d=run)
    assert parked == f"{TID}.final.pre-resume-3", parked
    assert (run / f"{TID}.final.pre-resume-1").read_text() == "older\n"
    assert not (run / f"{TID}.final").exists()


def test_park_final_raises_when_the_mark_cannot_move(repo, monkeypatch):
    """Kills landline.py:287 drop_raise (the OSError arm).

    A mark that cannot be renamed must raise ``wave.WaveError`` -- the
    resume is refused rather than half-applied. Dropped, the OSError
    escapes raw and the caller never hears the refusal."""
    import delfin.agent.swarm.landline as landline
    run = repo.root / RUN
    run.mkdir(exist_ok=True)
    (run / f"{TID}.final").write_text("ended\n")

    def boom(*a, **kw):
        raise OSError("injected: the mark cannot move")

    monkeypatch.setattr(Path, "rename", boom)
    with pytest.raises(wave.WaveError):
        landline.park_final(RUN, TID, d=run)


def test_gate_serves_the_inline_starter_record_for_the_landing_head(repo):
    """Kills stages.py:1826 negate_condition.

    The inline starter finishes inside the call, so its record for the
    landing head is served THIS tick -- the served marker is written. A
    flipped condition skips the serve and no marker appears."""
    fixer_wt, fixer_head = _add_fixer(repo)
    _finish_line(repo)
    started = []

    def start(run, tid, wt, base):
        started.append((wt, base))
        _record_for(repo, fixer_head)
        return {"id": tid, "did": "land-test started (inline)", "why": "inline"}

    task = {"id": TID, "base": repo.base}
    stages._land_test_gate(RUN, TID, Path(repo.wt), task, start=start)
    served = wave.run_dir(RUN) / f"{TID}.landtest_served"
    assert served.exists(), "the inline starter's record was never served"
    assert started != [], started
    assert str(landcheck.read_record(RUN, TID).get("head")) == fixer_head


def test_clean_record_for_the_landing_head_lets_the_lander_go_final(repo, monkeypatch):
    """The hold that decides ``final`` asks the LANDING head too.

    Red on origin/main: no ``landline`` exists there and the hold compares
    the record with the lander's own HEAD -- a clean record measured for the
    finalled fixer's head (the head the gate now measures) was read as
    "the self-check measured <fixer>, the branch is at <zz-land>" and held
    the lander for ever.
    """
    fixer_wt, fixer_head = _add_fixer(repo)
    run = repo.run_dir
    (run / f"{FIXER}.final").write_text("ended\n")
    _record_for(repo, fixer_head)
    (run / f"{TID}.realrun").write_text("0")
    resumed = []
    monkeypatch.setattr(wave, "resume",
                        lambda run_, tid, note="", **kw: (resumed.append(note),
                                                          {"resumed": True})[1])
    started = []
    rows = stages.advance(RUN, start_land_test=lambda *a, **k: started.append(a))
    row = [r for r in rows if r["id"] == TID][0]
    assert (run / f"{TID}.final").exists(), rows
    assert row["did"] == "final", row
    assert resumed == [], resumed
    assert started == [], started


def test_a_lander_commit_the_landing_head_lacks_is_never_final(repo, monkeypatch):
    """A resumed lander (its .final parked) commits past the finalled fixer's
    head: the fixer's clean record must not stand for the lander's new
    commit. The lander is held with the containment reason, never final."""
    fixer_wt, fixer_head = _add_fixer(repo)
    run = repo.run_dir
    (run / f"{FIXER}.final").write_text("ended\n")
    _record_for(repo, fixer_head)
    repo.change("delfin/lander_new.py", "NEW = 1\n")
    repo.commit("the lander's commit after the fixer finalled")
    (run / f"{TID}.realrun").write_text("0")
    monkeypatch.setattr(wave, "resume", lambda *a, **k: {"resumed": True})
    rows = stages.advance(RUN, start_land_test=lambda *a, **k: None)
    row = [r for r in rows if r["id"] == TID][0]
    assert not (run / f"{TID}.final").exists(), row
    assert "does not contain the asking member's HEAD" in row["why"], row
