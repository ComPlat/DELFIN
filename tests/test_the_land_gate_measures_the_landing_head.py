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
