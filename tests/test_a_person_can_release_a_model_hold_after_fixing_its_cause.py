"""A person can lift a model hold once the cause is fixed -- and the tick
cannot undo that decision.

Field case (2026-12-17, the key outage): every member on one model died at
its first request with the same 401, the tick held the model, and after the
operator had installed a new key and verified it there was no door: the hold
stands ``MASS_FAILURE_WINDOW_S`` after the LAST failure, and the only way
out was waiting an hour or hand-editing ``.guard.json`` under the running
tick -- which the tick's next ``_save`` silently overwrote (the control test
below shows exactly that, and it passes on main AND on the branch: the tick
re-derives the hold from the failures still on disk; a hand-edit changes
nothing). The door added here is ``swarm wave release-hold MODEL --reason``:
it goes through the TICK's own lock and reader/writer, records the release
IN the tick's store, and from then on the tick is deaf to the failures
before the release -- while a NEWER failure still re-earns the hold.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from delfin.agent import attention, cli_swarm
from delfin.agent.swarm import guard, wave

_MEMBER = r'''
import json, os, sys
brief = sys.argv[sys.argv.index("-p") + 1]
calls = []
err = ("Error code: 401 - {"
       "\"error\": \"Your API key has been revoked. Please rotate your key.\"}")
# The endpoint this stand-in member talks to is switchable: the fixture
# starts it broken (every first request dies on the 401 below), and a test
# that models the operator having FIXED the cause flips DELFIN_TEST_ENDPOINT_OK
# to 1 (item 4 of #1293: a release resumes the held members, so the resumed
# member's ending depends on whether the endpoint was repaired -- the release
# row's own promise). The env passes through the launch like a real key does.
if os.environ.get("DELFIN_TEST_ENDPOINT_OK") == "1":
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
elif "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": calls, "text": "", "resumed_from": "",
                      "error": err}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''

MODEL = "alias-qwen3.8-flash-next"


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members that die at their
    first request, the attention inbox redirected into the tmp dir."""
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
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    return {"root": root, "repo": repo}


def _plant(waves, run, tids):
    """A driven run whose members died on the endpoint error."""
    from delfin.agent.swarm import mcp_server as M
    tasks = [{"id": t, "brief": "error", "provider": "", "model": MODEL,
              "base": "main"} for t in tids]
    out = M.h_start(run, tasks, str(waves["repo"]))
    assert '"error"' not in out, out
    deadline = time.time() + 30
    for tid in tids:
        while time.time() < deadline:
            a = wave.load_state(run)["agents"].get(tid)
            if a and not wave.alive(a["pid"]):
                break
            time.sleep(0.05)
        else:
            raise AssertionError(f"{run}/{tid} did not end")
        (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")


def _release(*argv, capsys=None):
    """The VERB, through the real CLI entry point."""
    code = cli_swarm.main(["wave", "release-hold", *argv])
    out = capsys.readouterr().out.strip()
    return code, json.loads(out) if out.startswith("{") else out


def _held():
    return guard.model_holds()


# -- the control: what main does, and what the branch STILL does -------------

def test_hand_editing_the_store_under_the_tick_resurrects_the_hold(waves):
    """CONTROL (passes on main AND on the branch): with no release recorded,
    a hand-edit that pops the hold is undone by the next tick -- the field
    case. This is why the release had to be recorded IN the store: it pins
    that the resurrection gate below is the release record doing the work,
    not some change to how the tick re-derives holds in general."""
    _plant(waves, "r1", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    st = json.loads(guard._state_file().read_text())
    st["model_holds"] = {}                      # the hand-edit
    guard._state_file().write_text(json.dumps(st))
    guard.tick()
    assert MODEL in _held(), "the tick must still re-derive a hold it " \
        "cannot see released -- hand-editing is not the door"


# -- the door ----------------------------------------------------------------

def test_the_verb_releases_the_hold_and_the_tick_never_resurrects_it(waves, capsys,
                                                                     monkeypatch):
    """RED ON MAIN: the verb does not exist there (argparse exits 2, so this
    test errors on the FIRST assertion). On the branch: release-hold lifts
    the mass-failure hold, and two later ticks -- with the very same
    endpoint errors still sitting on disk, still inside the hour -- do not
    bring the hold back. The release also queues the held members (item 4),
    and the two ticks drain that queue: the run models the operator's own
    world (the cause FIXED), so the resumed members answer now -- which is
    exactly why the hold does not come back."""
    _plant(waves, "r2", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    code, res = _release(MODEL, "--reason", "new key installed and verified",
                         capsys=capsys)
    assert res.get("released") is True, res
    assert code == 0
    assert MODEL not in _held()
    monkeypatch.setenv("DELFIN_TEST_ENDPOINT_OK", "1")   # the cause is fixed
    guard.tick()
    guard.tick()
    assert MODEL not in _held(), "a tick resurrected a hold a person released"
    st = json.loads(guard._state_file().read_text())
    assert st["hold_releases"][MODEL] > 0


def test_the_release_lands_in_the_run_events_and_in_attention(waves, capsys):
    """The decision is visible where people look: the run's events.jsonl and
    the attention inbox (the field case was silent in both)."""
    _plant(waves, "r3", ["m1", "m2"])
    guard.tick()
    _release(MODEL, "--reason", "rotated key, verified", capsys=capsys)
    events = [json.loads(x) for x in
              (wave.run_dir("r3") / "events.jsonl").read_text().splitlines()
              if x.strip()]
    rel = [e for e in events if e["kind"] == "hold_released"]
    assert rel and rel[-1]["model"] == MODEL and "rotated key" in rel[-1]["reason"]
    items = attention.list_pending() or []
    hits = [i for i in items if MODEL in str(i.get("title", "")) + str(i.get("detail", ""))
            and "released" in (str(i.get("title", "")) + str(i.get("detail", ""))).lower()]
    assert hits, items


def test_a_release_of_a_model_that_is_not_held_is_refused(waves, capsys):
    """Nothing to release must not silently suppress a FUTURE real hold:
    releasing an unheld model is an error, and no release record is written."""
    code, res = _release(MODEL, "--reason", "nothing was ever held",
                         capsys=capsys)
    assert res.get("released") is False and "not held" in res.get("error", ""), res
    assert code == 1
    st = json.loads(guard._state_file().read_text()) if guard._state_file().exists() else {}
    assert MODEL not in (st.get("hold_releases") or {})


def test_a_release_waits_for_the_tick_and_survives_its_next_save(waves):
    """The race, made deterministic: a tick pass holds the tick's lock for its
    WHOLE load-sleep-save of a STALE copy -- exactly what ``_tick`` does
    (``tick`` takes ``.tick.lock`` non-waiting and holds it through its
    ``_load`` ... ``_save(st)``) -- and release_hold must WAIT for that lock,
    then its write lands AFTER the pass's stale save, never under it.

    The pass must save stale state inside the lock, not merely sleep holding
    it (follow-up item 3 of #1293's final review): with only a sleep, a
    release_hold that forgot the lock would still pass, because nothing wrote
    over it. With the stale ``_save`` the lost-lock mutant is caught twice
    over: the release does not wait (the timing assert), and the pass's stale
    save resurrects the hold and drops the release record (the state asserts).
    The next tick then re-raises the hold from the failures still on disk."""
    _plant(waves, "r4", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    gate = threading.Event()

    def fake_tick_pass():
        with wave._flock(wave.root() / ".tick.lock"):
            st = guard._load()                  # the pass's read (stale by design)
            gate.set()
            time.sleep(1.2)                     # a pass mid-write
            guard._save(st)                     # stale copy, written at the end

    t = threading.Thread(target=fake_tick_pass)
    t.start()
    gate.wait(5)
    t0 = time.time()
    res = guard.release_hold(MODEL, "key rotated while a tick was mid-pass")
    waited = time.time() - t0
    t.join()
    assert res["released"] is True, res
    assert waited >= 0.9, "the release did not wait for the tick's lock"
    st = json.loads(guard._state_file().read_text())
    assert MODEL not in st["model_holds"] and MODEL in st["hold_releases"], \
        "the pass's stale save resurrected the hold / lost the release"
    guard.tick()
    assert MODEL not in _held()


def test_a_failure_newer_than_the_release_re_earns_the_hold(waves, capsys):
    """The release deafens the tick to the outage it covered, not to a new
    one: a member that dies AFTER the release is evidence again."""
    _plant(waves, "r5", ["m1", "m2"])
    guard.tick()
    _release(MODEL, "--reason", "key fixed", capsys=capsys)
    assert MODEL not in _held()
    # One tick drains the queue the release wrote (item 4): its held members
    # go back onto the endpoint. Here the fix did not take -- the outage
    # never really ended -- so their relaunched sessions die on the same 401
    # again, and the queue that claims the provider's place is empty before
    # the next run starts.
    guard.tick()
    # a THIRD member dies now, and the old two logs are touched to now as
    # if they died after the fix too (the outage never really ended).
    _plant(waves, "r6", ["m1"])
    for run, tid in (("r5", "m1"), ("r5", "m2"), ("r6", "m1")):
        log = Path(wave.load_state(run)["agents"][tid]["log"])
        os.utime(log, None)
    guard.tick()
    assert MODEL in _held(), "a model still failing after the release must " \
        "re-earn its hold from its members' own NEW endings"


def test_an_error_at_the_release_instant_is_released_and_a_later_one_is_not(
        waves, capsys, monkeypatch):
    """The release boundary, pinned from both sides: a failure whose member
    log last grew AT the recorded release time stays covered by the release,
    while one that grew AFTER it is evidence again. RED on the mutant that
    swaps ``at <= rel`` for ``at < rel`` in the release comparison: with it
    the at-the-instant failure is counted again and raises the hold."""
    _plant(waves, "rb", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    logs = [Path(wave.load_state("rb")["agents"][tid]["log"])
            for tid in ("m1", "m2")]
    # a whole second, then the value the filesystem actually kept, so
    # ``at == rel`` holds exactly whatever the filesystem's resolution is.
    t_rel = float(int(time.time()) - 5)
    for log in logs:
        os.utime(log, (t_rel, t_rel))
    t_rel = logs[0].stat().st_mtime
    for log in logs:
        os.utime(log, (t_rel, t_rel))
    assert logs[1].stat().st_mtime == t_rel
    assert round(t_rel, 1) == t_rel
    monkeypatch.setattr(guard, "_now", lambda: t_rel)
    code, res = _release(MODEL, "--reason", "key fixed; release boundary",
                         capsys=capsys)
    assert code == 0 and res.get("released") is True, res
    rel = json.loads(guard._state_file().read_text())["hold_releases"][MODEL]
    assert float(rel) == t_rel
    guard.tick()
    assert MODEL not in _held(), \
        "a failure at the release instant must stay covered by the release"
    for log in logs:
        os.utime(log, (t_rel + 60.0, t_rel + 60.0))
    guard.tick()
    assert MODEL in _held(), \
        "a failure after the release must re-earn the hold"


def test_release_hold_requires_a_reason(waves, capsys):
    """The verb's --reason is required at the parser level: a release with
    no reason cannot be recorded. RED on main for a sharper reason than the
    missing verb: main's parser rejects the whole VERB, so its stderr never
    names --reason; the branch's parser knows the verb and refuses the
    missing option."""
    with pytest.raises(SystemExit) as exc:
        cli_swarm.main(["wave", "release-hold", MODEL])
    assert exc.value.code != 0
    assert "--reason" in capsys.readouterr().err
