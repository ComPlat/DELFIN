"""The nudge's own guards are load-bearing: a FRESH-read live member is
never nudged, and a member under a hold marker the ladder does not branch on
is never nudged (review fix point 3 — kills mutants M2 and M6).

M2 survived the duty's mutation run: dropping the fresh-``wave.load_state``
liveness check in ``final_nudge.stage_final_nudge`` (final_nudge.py:85) left
every test green, because the existing live-member control
(``test_a_live_member_on_a_fresh_read_is_never_nudged``) monkeypatches
``wave.member_alive`` — a mutant that stops READING state passes a test that
never looks at the record. M6 survived too: dropping the
``wave.HOLD_MARKERS`` check (final_nudge.py:87) left every test green,
because the ladder branches before the ``else`` only for ``endpoint_failed``,
``undelivered``, ``no_deliverable`` and ``dirty`` — a member under
``start_failed``, ``proof_held`` or ``held`` with stop ``incomplete`` falls
through to the nudge unless the nudge itself checks the marker (the
reviewer's controls ended ``done``, which the completed-stop guard already
left alone — the wrong ending to probe with).

RED on the unfixed branch: each case here nudges (measured for the
stale-snapshot shape: 2 ``member_undelivered``-free passes but a
``final_nudge`` event and a ``.final_nudged`` marker where the assertion
demands none). GREEN after the fix. On the base the capability assertion
fails (``final_nudge`` is absent) — the stated red-on-base reason.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

# The capability under test, guarded (house style): on the base ``final_nudge``
# does not exist, so the file must still COLLECT and fail on the capability
# assertion, not die at import.
try:
    from delfin.agent.swarm import final_nudge  # noqa: F401  (capability under test)
except ImportError:
    final_nudge = None
from delfin.agent.swarm import stages, wave

#: A stand-in member ending ``incomplete`` on EVERY session -- the ending no
#: branch of the ladder names (F2), so without the nudge's own guards the
#: member is nudged. It imports nothing of delfin.
_MEMBER = r'''
import json
import os
import sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
Path = __import__("pathlib").Path
Path("scratch/PR.md").write_text("nothing to merge because\n")
Path("scratch/NOTE.txt").write_text(brief)
print(json.dumps({"type": "result", "stop_reason": "incomplete",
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


def _spend_the_ask(waves, run, tid):
    """End session 1, let the pass ask for a real run (the ``.asked`` marker
    is set and session 2 ends), so the NEXT pass reaches the ``else``."""
    wave.start(run, [_task(tid, "incomplete")], str(waves["repo"]), wait=False)
    _wait_ended(run, tid, 1)
    stages.advance(run)
    _wait_ended(run, tid, 2)


def test_a_stale_dead_pid_with_a_fresh_live_process_is_not_nudged(waves):
    """M2 KILLER: the pass's snapshot says the member is dead, but the state
    re-read FRESH says a live process holds the record — the nudge must not
    resume. The record is shaped so the snapshot and the fresh read DISAGREE
    the way F1's race shaped it: the snapshot carries the (now dead) launch
    pid, the fresh read a live process. RED on the unfixed branch: the
    nudge fires (a ``final_nudge`` event and a ``.final_nudged`` marker)."""
    assert final_nudge is not None, (
        "delfin.agent.swarm.final_nudge is absent -- the capability this test "
        "pins is not on this tree (red on the base, for the stated reason)")
    run, tid = "r-m2", "pkg-int"
    _spend_the_ask(waves, run, tid)
    d = wave.run_dir(run)
    # The member is live on a FRESH read: a process holds its recorded pid,
    # no fingerprint and no started stamp (the plain-pid record shape).
    st = wave.load_state(run)
    st["agents"][tid] = dict(st["agents"][tid], pid=os.getpid(), proc_start="")
    st["agents"][tid].pop("started", None)
    wave._save_state(run, st)
    done = stages.advance(run)
    nudges = [r for r in done if r["id"] == tid and "nudge" in str(r.get("did") or "")]
    assert not nudges, f"a live member on a fresh read was nudged: {done}"
    assert not (d / f"{tid}.final_nudged").exists(), \
        "a live member got the nudge marker"
    assert [e for e in _events(run) if e.get("kind") == "final_nudge"] == [], \
        "a live member got a final_nudge event"


@pytest.mark.parametrize("mark", ["start_failed", "proof_held", "held"])
def test_a_member_under_a_hold_marker_the_ladder_does_not_branch_on_is_not_nudged(waves, mark):
    """M6 KILLER: ``start_failed``, ``proof_held`` and ``held`` are
    ``wave.HOLD_MARKERS`` the ladder has NO branch for (it branches only for
    ``endpoint_failed``, ``undelivered``, ``no_deliverable`` and ``dirty``),
    so a member under one of them with stop ``incomplete`` falls through to
    the nudge unless the nudge checks the markers itself. RED on the unfixed
    branch: the nudge fires. GREEN after: no resume, no marker, no event.
    (The reviewer's controls used stop ``done``, which the completed-stop
    guard already left alone — ``incomplete`` is the ending that probes the
    marker check.)"""
    assert final_nudge is not None, (
        "delfin.agent.swarm.final_nudge is absent -- the capability this test "
        "pins is not on this tree (red on the base, for the stated reason)")
    run, tid = f"r-m6-{mark}", "pkg-int"
    _spend_the_ask(waves, run, tid)
    d = wave.run_dir(run)
    # The hold marker a person's hold leaves (land_hold writes ``.held``,
    # builder_proof ``.proof_held``, the start path ``.start_failed``).
    (d / f"{tid}.{mark}").write_text("a person's hold\n")
    done = stages.advance(run)
    nudges = [r for r in done if r["id"] == tid and "nudge" in str(r.get("did") or "")]
    assert not nudges, f"a held member was nudged: {done}"
    assert not (d / f"{tid}.final_nudged").exists(), \
        f"a member under .{mark} got the nudge marker"
    assert [e for e in _events(run) if e.get("kind") == "final_nudge"] == [], \
        f"a member under .{mark} got a final_nudge event"