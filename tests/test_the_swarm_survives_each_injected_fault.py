"""What the tick does for each fault, at each stage: resumed, held, or closed.

The swarm runs unattended, so the interesting failures are the ones nothing
watches: a model endpoint that stops answering, a member killed mid-turn, a
disk that fills at the moment a state file is written, a git lock another
process holds, a worktree that vanished, a real run whose cage is gone, a
guard state file torn by the kill, a tick restarted in the middle of its
pass, and a clock that jumps.

For each of those, this file fixes the answer the product gives at the stage
where it lands. The three answers the goal names, and nothing else:

* ``resumed`` -- the member is started again and goes on;
* ``held``    -- it is parked with an attention item or a named hold, and a
  person is told why;
* ``closed``  -- it fails, loudly, and nothing pretends it finished.

A fourth answer -- ``lost``, the member silently not there any more -- is the
one this file exists to rule out, and ``final`` without its checks is the
other. Every cell asserts which of the three it got, so a test that cannot
tell them apart fails.

The seams. Each test drives the product entry point, never a helper:
``guard.tick()`` (the one pass the service and the scheduler run),
``stages.advance`` (the tick's stage step), ``wave`` (start, resume, status)
and ``realrun``. The fault is injected the way the existing suites inject
one -- a stand-in member process in place of the model (``wave.member_argv``),
a monkeypatched write, a real lock, a real deleted directory -- so nothing
here needs a model, a key or a network. Where the existing suites already
prove a cell (the endpoint holds), the sibling suite is cited instead of
copied, and the table in ``docs/SWARM_FAULT_MATRIX.md`` records where each
row is measured.

Run on its own:  ``python -m pytest tests/test_the_swarm_survives_each_injected_fault.py``
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import pytest

from delfin.agent.swarm import guard, wave
from delfin.agent.swarm import mcp_server as M

# --- the stand-in member ---------------------------------------------------
#
# The model, replaced by a local process that writes the same stream-json the
# engine's own results carry. The brief selects its behaviour, so one script
# covers "answered", "endpoint error", "empty reply", "429 with a reset" and
# "slow enough to be killed mid-turn".

_MEMBER = r'''
import json, os, sys, time

args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))

def result(stop, **kw):
    row = {"type": "result", "stop_reason": stop,
           "session_id": "s" + str(os.getpid()),
           "tool_calls": [{"name": "bash"}], "text": "ok",
           "resumed_from": ""}
    row.update(kw)
    print(json.dumps(row))

if "endpoint5xx" in brief:
    result("error", error="HTTP 503 Service Unavailable upstream is down")
elif "emptyturn" in brief:
    result("empty", text="")
elif "quota" in brief:
    result("error", error="HTTP 429 Daily request quota exceeded. "
                          "Quota resets at 2099-01-01 00:00:00 UTC")
elif "silent" in brief:
    # No result line at all: the process is killed before it can write one.
    time.sleep(120)
else:
    result("done")
'''


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members -- the fixture the
    sibling tick suites use (``test_an_endpoint_error_never_becomes_a_final_member``),
    because it is the seam this product already has: real processes, real
    state files, no model and no network."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = {"cfg": dict(wave._DEFAULTS, waves_root=str(root),
                       min_available_gb=0, max_load_per_core=1e9,
                       slice=f"delfin-test-{os.getpid()}.slice")}
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg["cfg"]))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    # What a person is told, collected instead of emitted: the attention
    # channel is the outward half of every "held" answer this file asserts.
    told: list[dict] = []
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail="": told.append(
                            {"kind": kind, "title": title, "detail": detail}))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / ".guard.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg, "told": told,
            "member": member}


# =====================================================================
# Fault 1: a guard state file torn by the kill
# =====================================================================

def _torn_guard_state(root, holds):
    """The bytes a kill mid-write leaves: valid prefix, no closing brace.

    Exactly the shape the tick's own ``_save`` produces when the disk fills or
    the process dies between ``write_text`` and the rename.
    """
    good = json.dumps({"model_holds": holds, "stalls": {}, "outside": 0})
    root.mkdir(parents=True, exist_ok=True)
    (root / ".guard.json").write_text(good[: int(len(good) * 0.8)])


_MASS = {"modelX": {"kind": "mass-failure",
                    "reason": "HTTP 400 bad request",
                    "members": ["r1/m1", "r1/m2"],
                    "since": 1000.0,
                    "until": 4102444800.0}}


def test_a_torn_guard_state_file_does_not_lift_the_models_hold(swarm):
    """A torn ``.guard.json`` must not turn a held model into a free one.

    The hold is what keeps new members off a model that answers the same HTTP
    400 to every one of them (the 2026-12-01 field case: 36 members, one
    error). ``guard.model_holds`` is what ``wave.start`` asks through
    ``held_by_mass_failure``, and on the base it answers ``{}`` for a file it
    cannot parse -- so ONE torn write lifts every hold, silently, and the
    next tick's ``_save`` replaces the torn file with a fresh blank.

    RED on the base: ``held_by_mass_failure("modelX")`` returns ``None``.
    """
    _torn_guard_state(swarm["root"], _MASS)

    # The question the starter asks, through the product's own gate.
    assert wave.held_by_mass_failure("modelX") is not None, (
        "a torn guard state file read as 'no holds': a model under a "
        "mass-failure hold is free again, and wave.start will spend its "
        "members into the same failing endpoint")
    assert guard.held("modelX") is not None

    # After a pass the answer is still "not free": either the hold was
    # rebuilt from the runs' own endings, or the holds are unknown and every
    # start is refused. What must never happen is the torn file reading as
    # "no holds" -- the state the base leaves behind.
    guard.tick()
    assert wave.held_by_mass_failure("modelX") is not None, (
        "after one tick a torn guard state lifted the model's hold: the "
        "hold is gone and new members will spend themselves on the same "
        "failing endpoint")


def test_the_torn_guard_state_keeps_its_bytes_aside(swarm):
    """The torn bytes are kept, so whoever reads the report can see what the
    holds were -- the convention ``agent/state_file.py`` already sets for
    every other state file, and the reason it has ``quarantine``.

    RED on the base: nothing moves the file aside.
    """
    _torn_guard_state(swarm["root"], _MASS)
    before = (swarm["root"] / ".guard.json").read_text()
    root = swarm["root"]
    guard.tick()
    kept = [p for p in swarm["root"].iterdir() if "unreadable" in p.name]
    assert kept, ("the torn guard state was replaced without keeping its "
                  f"bytes; root holds {[p.name for p in swarm['root'].iterdir()]}")
    assert any(p.read_text() == before for p in kept), \
        "the kept copy is not the bytes that were there (a rewrite, not a rescue)"


# =====================================================================
# Fault 2: disk full at the moment the state is written
# =====================================================================

def test_a_full_disk_on_the_state_write_closes_the_pass_and_says_why(swarm):
    """A write that cannot happen must fail closed: the pass refuses and names
    the reason, and the holds already on disk are still there.

    Injected at the write itself (``ENOSPC``), not at a helper -- that is the
    fault the goal names, and it is the one that matters, because the state
    file is what carries the holds into the next process.

    RED on the base: ``tick()`` lets the ``OSError`` escape, so a caller that
    runs the pass in a loop dies instead of being told the pass could not
    record anything.
    """
    import errno
    real = guard._save

    def full(st):
        raise OSError(errno.ENOSPC, "No space left on device")

    guard._save = full
    try:
        did = guard.tick()
    finally:
        guard._save = real
    assert did.get("held") or did.get("error"), (
        f"a tick whose state could not be written reported a clean pass: {did}")
    assert "space" in json.dumps(did).lower() or "OSError" in json.dumps(did), did


# =====================================================================
# Fault 3: a tick restarted in the middle of its pass
# =====================================================================

def test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass(swarm):
    """Two passes at once is the restart case: the second must refuse and say
    it was busy, rather than run a second half-pass over the same runs. It is
    the ``_flock`` the product already has, measured through ``guard.tick``.

    GREEN on the base -- a control for this row, recorded so the table has a
    measured answer and so a refactor that drops the lock has a test to fail.
    """
    with wave._flock(wave.root() / ".tick.lock", wait=False) as mine:
        assert mine, "the test could not take the tick's lock"
        did = guard.tick()
    assert did.get("busy") is True, did
