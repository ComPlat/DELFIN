"""A clean ending is never nudged: the nudge is for endings NO branch names.

RED on the base (origin/main): the test body asserts ``final_nudge is not
None`` -- the capability this bundle adds is not there on the base, so the
assertion fails. That is the reason the test is red on the base, and it is a
capability absence, not a re-labelled pass. (The import is guarded so the file
COLLECTS on the base and fails as a finished run, not at collection -- a
collection error is "no verdict", which the land duty refuses to read.)

RED on the UNFIXED bundle (merge 0ab6ade65): the nudge fired for EVERY ending
reaching the ladder's ``else``, so a member that ended ``done`` -- a clean
ending -- was nudged instead of falling through to ``_mark_final``. The land-test
measured that: nine tests in
test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py and
test_a_wave_is_run_through_delfin.py::test_the_stage_asks_once_runs_what_is_asked_and_marks_final
were red on the merged tree. This file pins the fix's own claim on a NEW file:
a ``done`` ending is NOT nudged, it reaches the ``else``'s final path.

GREEN on the fixed branch: ``final_nudge`` exists and leaves a clean ending
alone, so the ``else``'s ``_mark_final`` owns it exactly as on main.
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
# exist, so the file must still COLLECT and fail on the behaviour/capability
# below, not die at import. ``stages``/``wave`` exist on the base and are the
# modules the test actually drives.
try:
    from delfin.agent.swarm import final_nudge  # noqa: F401  (capability under test)
except ImportError:
    final_nudge = None
from delfin.agent.swarm import stages, wave

#: A stand-in member that ends ``done`` with its deliverable on disk -- the
#: clean ending the nudge must leave alone. It imports nothing of delfin.
_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
wt = args[args.index("--cwd") + 1]
os.chdir(wt)
os.makedirs("scratch", exist_ok=True)
Path = __import__("pathlib").Path
Path("scratch/PR.md").write_text("# done\n")
print(json.dumps({"type": "result", "stop_reason": "done",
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


def test_a_clean_done_ending_is_not_nudged(waves):
    """A non-lander that ended ``done`` -- a clean ending -- is NOT nudged: it
    reaches the ladder's ``else``, whose ``_mark_final`` owns it (here: a final
    "ended twice without asking", the shape main produced). The nudge is for
    endings NO branch names (F2: ``incomplete``), not for a clean one.

    RED on the unfixed bundle: the nudge fired for this ``done`` ending (a
    ``final_nudge`` event and a ``.final_nudged`` marker), so no final was
    written and the row's ``did`` named the nudge. GREEN on the fixed branch:
    the clean ending is left alone, the ``else``'s final path runs, and no nudge
    marker or event exists.
    """
    # RED on the base: the capability under test is not there (final_nudge is
    # None because the guarded import could not find it), so this fails as a
    # finished run -- the reason the file is red on the base. GREEN on the fixed
    # branch: the module exists and the clean ending is left alone.
    assert final_nudge is not None, (
        "delfin.agent.swarm.final_nudge is absent -- the capability this test "
        "pins is not on this tree (red on the base, for the stated reason)")
    wave.start("r-clean", [_task("quiet", "done")], str(waves["repo"]), wait=False)
    _wait_ended("r-clean", "quiet", 1)
    d = wave.run_dir("r-clean")
    # The ask already happened, so the pass reaches the ``else`` -- the exact
    # shape test_the_stage_asks_once_runs_what_is_asked_and_marks_final uses.
    (d / "quiet.asked").write_text("")
    done = stages.advance("r-clean")
    rows = [r for r in done if r["id"] == "quiet"]
    # The nudge must NOT have fired for this clean ``done`` ending.
    nudges = [r for r in rows if "nudge" in str(r.get("did") or "")]
    assert not nudges, rows
    assert not (d / "quiet.final_nudged").exists(), "a clean ending got the nudge marker"
    assert [e for e in _events("r-clean") if e.get("kind") == "final_nudge"] == []
    # The clean ending reached the ``else``'s final path, as on main.
    assert (d / "quiet.final").exists(), \
        "a clean ``done`` ending did not reach the ``else``'s final path"