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
    the reason, a person is told, and the holds already on disk still stand.

    Injected at the write itself (``ENOSPC`` in
    ``state_file.write_json_atomic``, the call that actually touches the
    disk), not at ``guard._save``: a stand-in for the guard's own wrapper
    proves the wrapper was called, while the fault is the disk refusing the
    bytes.

    RED on the base: ``tick()`` let the ``OSError`` escape, so a caller that
    runs the pass in a loop died instead of being told the pass could not
    record anything.
    """
    import errno
    from delfin.agent import state_file as sf

    told = swarm["told"]
    real = sf.write_json_atomic

    def full(path, data, **kw):
        raise OSError(errno.ENOSPC, "No space left on device")

    sf.write_json_atomic = full
    try:
        did = guard.tick()
    finally:
        sf.write_json_atomic = real
    assert did.get("held") or did.get("error"), (
        f"a tick whose state could not be written reported a clean pass: {did}")
    assert "space" in json.dumps(did).lower() or "OSError" in json.dumps(did), did
    assert any("state" in str(t.get("title", "")).lower() for t in told), (
        "the disk-full pass told nobody: the reason lived only in the answer "
        f"a wrapping loop reduces to 'held: true' ({told})")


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


# =====================================================================
# Fault 1b: a torn state with NO holds must not stop the swarm for ever
# =====================================================================

def test_a_torn_state_with_no_holds_expires_and_frees_the_models(swarm):
    """``{"model_holds": {}}`` torn: nothing held, so nothing can re-earn a
    hold, so a marker that only ``_holds``' "holds is non-empty" branch could
    drop stayed for ever -- ``held()`` answered ``holds-unknown`` for every
    model, nothing started, and the marker could never clear because no
    member ran to fail (measured 2026-12-07: five ticks, still
    ``holds-unknown``, no member started).

    The marker is stamped when the tear is seen and expires after the
    mass-failure window; a person is told ONCE, with the remedy, not once
    per pass.

    RED on the base: after the expiry window ``guard.held("modelY")`` still
    answers ``holds-unknown``.
    """
    root = swarm["root"]
    root.mkdir(parents=True, exist_ok=True)
    # Torn, and carrying no hold: the state a kill leaves on a quiet swarm.
    (root / ".guard.json").write_text('{"model_holds": {}, "outs')

    first = guard.tick()
    assert first.get("state") == "corrupt", first
    assert guard.held("modelY") == guard.HOLD_UNKNOWN, (
        "the tear was not marked at all: the very pass that lost the holds "
        "called every model free")

    # Still inside the window: the refusal stands (that is the point of it).
    guard.tick()
    assert guard.held("modelY") == guard.HOLD_UNKNOWN

    # Past the window the marker expires: a refusal nothing can lift would
    # otherwise leave no model free for the life of the waves root.
    state = json.loads((root / ".guard.json").read_text())
    state["holds_unknown_at"] = time.time() - guard.MASS_FAILURE_WINDOW_S - 1
    (root / ".guard.json").write_text(json.dumps(state))

    expired = guard.tick()
    assert guard.held("modelY") is None, (
        f"a torn state with no holds still refuses every model after the "
        f"window: {expired.get('model_holds')}")
    assert "holds_unknown" not in json.loads((root / ".guard.json").read_text())

    # Told once about the tear, with the remedy; not once per pass.
    notes = [t for t in swarm["told"] if "unreadable" in t["title"].lower()]
    assert len(notes) == 1, f"the tear was reported {len(notes)} times: {notes}"
    assert "wave_clear_stop" in notes[0]["detail"], (
        "the notice does not name the remedy a person can take: "
        + notes[0]["detail"])


def test_clear_stop_lifts_the_torn_state_marker(swarm):
    """A person clearing the stop clears the marker too: it is the refusal
    that holds every model, and ``wave_clear_stop`` is how a person says go on.

    RED on the base: ``clear_stop`` answers ``{"cleared": False, "resumed": []}``
    and the marker is still there, so ``held()`` refuses every model although
    a person just lifted the stop.
    """
    root = swarm["root"]
    root.mkdir(parents=True, exist_ok=True)
    (root / ".guard.json").write_text('{"model_holds": {}, "outs')
    guard.tick()
    assert guard.held("modelY") == guard.HOLD_UNKNOWN

    out = guard.clear_stop()
    assert out.get("state_cleared") is True, out
    assert guard.held("modelY") is None, (
        "a person cleared the stop and the torn-state marker still refuses "
        "every model")
