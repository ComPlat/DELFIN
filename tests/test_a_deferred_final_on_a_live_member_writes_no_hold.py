"""A deferred final on a LIVE member writes no hold: the deferral is a row,
not an ``.undelivered`` marker (review fix point 2).

RED on the branch before the fix (measured): ``final_guard.final_guard``
answered the live-member case with ``undelivered(run, tid, "final deferred:
member is live")`` — which WROTE ``<tid>.undelivered`` and recorded a
``member_undelivered`` event. ``.undelivered`` is in ``wave.HOLD_MARKERS``
(wave.py:678), so a live member that merely happened to be examined mid-
session became permanently invisible to the stage's ask/nudge paths (they
skip held members) and showed as a manager hold — the real ending was never
examined and the member waited for a person.

GREEN after the fix: the deferral returns a plain row
(``{"did": "final deferred", "why": "member is live"}``), writes no marker,
records no event; when the live session later ends, the next pass judges the
ending normally (final or nudge) — measured here as the F1 replay: mark final
while live (deferred, no marker), let the member end, ``advance`` again ->
the ending is judged, no ``.undelivered`` anywhere.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import stages, wave

#: A stand-in member ending ``done`` (or ``timeout`` when its brief says so),
#: with no commit. It imports nothing of delfin.
_MEMBER = r'''
import json
import os
import sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
Path = __import__("pathlib").Path
Path("scratch/PR.md").write_text("# done\n")
print(json.dumps({"type": "result",
                  "stop_reason": brief if brief in ("done", "timeout") else "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] * 3, "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository and a stand-in member (no model, no
    network): the fixture of test_a_member_without_final_or_process_is_nudged_once.py."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    t = {"id": tid, "brief": brief, "provider": "", "model": "", "base": "main"}
    t.update(kw)
    return t


def _wait_ended(run, tid, n_results, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            text = Path(a["log"]).read_text(errors="replace")
            if text.count('{"type": "result"') >= n_results:
                return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end session {n_results}")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _make_live(run, tid):
    """The member is live again: a fresh process holds its recorded pid, no
    fingerprint and no started stamp (the plain-pid record shape the guard
    test uses)."""
    st = wave.load_state(run)
    st["agents"][tid] = dict(st["agents"][tid], pid=os.getpid(), proc_start="")
    st["agents"][tid].pop("started", None)
    wave._save_state(run, st)


def test_a_deferred_final_on_a_live_member_writes_no_hold(waves):
    """F1 replay: while the member is live the final door DEFERS (no final,
    no ``.undelivered``, no event); when the session ends, the next pass
    judges the ending normally. RED on the branch before the fix: the
    deferral wrote ``<tid>.undelivered`` and recorded
    ``member_undelivered``, and the marker (a HOLD_MARKER) then kept the
    member out of every later stage path."""
    wave.start("r-defer", [_task("quiet", "done")], str(waves["repo"]),
               wait=False)
    _wait_ended("r-defer", "quiet", 1)
    d = wave.run_dir("r-defer")
    _make_live("r-defer", "quiet")
    # While live: the door defers.
    held = stages._mark_final("r-defer", "quiet", "an ending\n")
    assert held is not None, "the door must defer a live member"
    assert held.get("did") == "final deferred", held
    assert "live" in str(held.get("why") or ""), held
    assert not (d / "quiet.final").exists(), "a deferred final must not mark"
    assert not (d / "quiet.undelivered").exists(), (
        "the deferral wrote the undelivered hold: a live member became a "
        "manager hold and its real ending was never examined")
    assert [e for e in _events("r-defer")
            if e.get("kind") == "member_undelivered"] == [], \
        "the deferral recorded an undelivered event"
    # The session ends for real; the next pass judges the ending normally:
    # no hold marker anywhere, the member is judged (not stuck as held).
    st = wave.load_state("r-defer")
    st["agents"]["quiet"]["pid"] = 999999  # a number no process holds
    wave._save_state("r-defer", st)
    done = stages.advance("r-defer")
    rows = [r for r in done if r["id"] == "quiet"]
    assert not any(str(r.get("did") or "").startswith("held as undelivered")
                   for r in rows), rows
    assert not (d / "quiet.undelivered").exists(), \
        "the real ending was held as undelivered through the old deferral"


def test_a_live_member_with_an_undelivered_ending_is_deferred_before_any_hold(waves):
    """The live check comes FIRST in the door. A member whose last ending
    was ``timeout`` with no commit -- the undelivered shape -- that is live
    again (a resume brought it back after the pass's snapshot) must be
    deferred, not held: the undelivered hold writes ``<tid>.undelivered``
    (a HOLD_MARKER) on a running session. RED with the live check after the
    holds (measured on the PR head 7e1ce5624: ``held as undelivered`` and
    the marker written)."""
    wave.start("r-defer-to", [_task("quiet", "timeout")], str(waves["repo"]),
               wait=False)
    _wait_ended("r-defer-to", "quiet", 1)
    d = wave.run_dir("r-defer-to")
    _make_live("r-defer-to", "quiet")
    held = stages._mark_final("r-defer-to", "quiet", "an ending\n")
    assert held is not None and held.get("did") == "final deferred", held
    assert not (d / "quiet.undelivered").exists(), (
        "a live member was held as undelivered: the hold ran before the "
        "live check")
    assert not (d / "quiet.final").exists()
    assert [e for e in _events("r-defer-to")
            if e.get("kind") == "member_undelivered"] == []
