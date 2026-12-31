"""The final door is called ONCE per ending: a member whose session ended
``timeout`` on the ladder's ``else`` records exactly ONE
``member_undelivered`` event, not two.

RED on this branch before the fix (measured): ``final_nudge.stage_final_nudge``
called ``final_guard.final_guard`` (the door has side effects: it writes
``<tid>.undelivered`` and records the event, and can call ``ceiling_resume``
and ``claim_gate.integrator_end``, both of which RESUME the member) and then
returned ``None``, so ``advance`` continued to ``_mark_final``, which walked
the door a SECOND time. A stub ending ``timeout`` recorded 2
``member_undelivered`` events; in the resume cases the second call ran against
a member the first call had just resumed. On origin/main the same stub
records 1 (there is no nudge; the single call is ``_mark_final``'s).

GREEN after the fix: the nudge returns the door's row when the door holds, so
``advance`` appends it and stops — exactly one event, one marker write.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

# The capability under test, guarded (house style, e.g.
# test_a_held_start_names_why_it_holds.py): on the base ``final_nudge`` does not
# exist, so the file must still COLLECT and fail on the capability assertion
# below, not die at import. ``stages``/``wave`` exist on the base and are the
# modules the test drives.
try:
    from delfin.agent.swarm import final_nudge  # noqa: F401  (capability under test)
except ImportError:
    final_nudge = None
from delfin.agent.swarm import stages, wave

#: A stand-in member that ends ``timeout`` on its FIRST session -- an ending
#: no branch of the ladder names (F2) that also sits in ``ENDED_WITHOUT_ANSWER``,
#: so the door holds it as undelivered. It imports nothing of delfin.
_MEMBER = r'''
import json
import os
import sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
print(json.dumps({"type": "result", "stop_reason": "timeout",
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
    """Until ``tid`` has ended ``n_results`` sessions (its log's result lines)."""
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


def test_a_timeout_ending_on_the_else_branch_is_held_exactly_once(waves):
    """ONE door call, ONE event: the reviewer-measured defect (2 events on the
    branch, 1 on main). The member ends ``timeout`` on its first session; the
    ask marker is set so the pass reaches the ladder's ``else``; the nudge's
    door call must be the LAST one and its row the one ``advance`` returns."""
    assert final_nudge is not None, (
        "delfin.agent.swarm.final_nudge is absent -- the capability this test "
        "pins is not on this tree (red on the base, for the stated reason)")
    wave.start("r-once", [_task("quiet", "timeout")], str(waves["repo"]),
               wait=False)
    _wait_ended("r-once", "quiet", 1)
    d = wave.run_dir("r-once")
    # The ask already happened, so the pass reaches the ``else`` -- the exact
    # shape the reviewer's probe used.
    (d / "quiet.asked").write_text("")
    done = stages.advance("r-once")
    rows = [r for r in done if r["id"] == "quiet"]
    undelivered = [e for e in _events("r-once")
                   if e.get("kind") == "member_undelivered"]
    assert len(undelivered) == 1, (
        f"the door ran twice for one ending: {len(undelivered)} "
        f"member_undelivered events")
    # The row advance returns is the door's hold (the same why).
    assert rows and str(rows[0].get("why") or "").startswith("ended timeout"), rows
    assert (d / "quiet.undelivered").exists()
    # The nudge never spent: no marker, no final_nudge event, no resume.
    assert not (d / "quiet.final_nudged").exists()
    assert [e for e in _events("r-once") if e.get("kind") == "final_nudge"] == []
    assert not (d / "quiet.final").exists(), "a held ending must not go final"