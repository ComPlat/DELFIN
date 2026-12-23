"""A run a person closed is never measured again.

Field case (2026-12-17): a run carrying ``zz-land.closed`` -- the marker a
person writes when the land stage is DONE with, one way or another -- got a
NEW land duty 14 minutes after the marker was written; the duty spent 70
minutes of CPU measuring a run nobody would land. Nothing on the base read
the marker at all (``git grep zz-land.closed`` on main: no code hit). From
this change on, ONE predicate (``wave.land_closed``) owns the answer, and
all four measure routes ask it: the stage gate (``_land_test_wanted``, via
the tick's ``advance``), the ``swarm wave land-test`` verb, and the MCP
``wave_land_test`` handler. This suite drives all three.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import stages, wave

# The planted repository and the real-pytest seam are the published fixtures
# of the harness's own suite (same as the land-gate suite does); the `repo`
# fixture is re-declared, not imported, to stay clear of F811.
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest)

RED_TEST = ("from delfin.mod import decide\n\n\n"
            "def test_new():\n    assert decide(1) == 2\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


@pytest.fixture
def seam(monkeypatch):
    """A duty starter that RECORDS every start without running anything:
    the claim here is "no duty is started", so what a started duty measures
    afterwards is another suite's business."""
    started = []

    def start(run, tid, wt, base):
        started.append((run, tid, base))
        return {"id": tid, "did": "land-test started", "why": "recorded only"}

    monkeypatch.setattr(wave, "resume", lambda run, tid, note="", **kw:
                        {"resumed": True})
    return start, started


def _closed_start(repo, seam):
    """A lander that ended with an unmeasured HEAD; returns its advance rows."""
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    (repo.root / RUN / "member.log").write_text(
        '{"type": "result", "stop_reason": "end_turn"}\n')
    start, started = seam
    rows = {r["id"]: r for r in stages.advance(RUN, start_land_test=start)}
    return rows, started


def test_an_open_run_is_still_measured(repo, seam):
    """CONTROL (green on main AND here, for the same reason): without the
    marker the stage still starts the duty -- the change did not disable
    measuring."""
    rows, started = _closed_start(repo, seam)
    assert started, "an OPEN lander with an unmeasured HEAD must still be " \
                    "measured; without this control the closed-run test " \
                    "could pass because measuring is broken outright"


def test_a_closed_run_gets_no_new_duty_from_the_stage(repo, seam):
    """RED on main: the marker is written, the next advance must not start a
    duty. On main nothing reads zz-land.closed, so the duty starts (the
    field case) and the assertion below fails."""
    rows, started = _closed_start(repo, seam)
    started.clear()
    (repo.root / RUN / "zz-land.closed").write_text("closed by hand\n")
    rows = {r["id"]: r for r in stages.advance(RUN, start_land_test=seam[0])}
    assert not started, "the tick started a land duty on a CLOSED run"


def test_the_land_test_verb_refuses_a_closed_run(repo, capsys):
    """RED on main: ``swarm wave land-test`` on a closed run refuses (exit 1,
    the reason named) instead of spending the duty's CPU. On main it runs
    the duty (or fails for an unrelated reason) and never says closed."""
    (repo.root / RUN / "zz-land.closed").write_text("closed by hand\n")
    code = cli_swarm.main(["wave", "land-test", RUN, TID])
    err = capsys.readouterr().err
    assert code == 1 and "closed" in err, (code, err)


def test_the_mcp_handler_refuses_a_closed_run(repo):
    """RED on main: the MCP route answers with an error naming the marker,
    not with a duty's JSON."""
    from delfin.agent.swarm import mcp_server as M
    (repo.root / RUN / "zz-land.closed").write_text("closed by hand\n")
    out = json.loads(M.h_land_test(RUN, TID))
    assert "error" in out and "closed" in out["error"], out


def test_the_predicate_is_the_single_owner(repo):
    """One predicate owns the answer: the marker PATH is built in exactly
    one place in delfin/ (wave.land_closed), and every measure-route caller
    asks that predicate. Each assertion here can fail: delete a caller's
    gate and its file no longer names land_closed; hand-build the path in a
    caller and the path count goes to 2. RED on main: wave.land_closed does
    not exist there (AttributeError before the first assert)."""
    assert wave.land_closed(RUN) is False
    (repo.root / RUN / "zz-land.closed").write_text("x\n")
    assert wave.land_closed(RUN) is True
    root = Path(wave.__file__).parent.parent.parent   # the delfin package root
    path_hits, callers = 0, set()
    for py in root.rglob("*.py"):
        src = py.read_text(encoding="utf-8", errors="replace")
        # a hand-built marker path: the literal joined with a directory
        path_hits += src.count('run_dir(run) / "zz-land.closed"')
        if "land_closed(" in src and py.name != "wave.py":
            callers.add(py.name)
    assert path_hits == 1, f"the marker path is built in {path_hits} places"
    assert callers >= {"stages.py", "cli_swarm.py", "mcp_server.py"}, callers


def test_a_closed_lander_is_not_held_again_every_tick(repo, monkeypatch):
    """RED on main: field case 2026-12-22. Two closed runs whose lander had
    repeating findings wrote ``land_selfcheck_held`` on EVERY tick (about
    5000 events each), because the self-check hold never asked the marker:
    it re-read the last result, appended to ``landtest_seen`` and recorded
    the hold again. A closed run is answered "closed" with no event, no
    resume and no write, and it never goes final."""
    recorded, resumed = [], []
    monkeypatch.setattr(wave, "record", lambda run, kind, tid, **kw:
                        recorded.append(kind))
    monkeypatch.setattr(wave, "resume", lambda *a, **kw: resumed.append(a))
    monkeypatch.setattr(stages, "_clean_for_head",
                        lambda run, tid, wt: (False, "same finding"))
    monkeypatch.setattr(stages, "_measured",
                        lambda run, tid: {"findings": ["same finding"]})
    (repo.root / RUN / "zz-land.closed").write_text("closed by hand\n")
    seen = repo.root / RUN / f"{TID}.landtest_seen"
    row = stages._self_check_hold(RUN, TID, repo.root)
    assert row and "closed" in row["did"], row
    assert not recorded and not resumed, (recorded, resumed)
    assert not seen.exists(), "a closed run still counts its findings"
