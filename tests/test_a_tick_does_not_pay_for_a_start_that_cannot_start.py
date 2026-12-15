"""A tick does not pay for a start attempt that cannot start anything.

Measured 2026-12-08 by the operator: one tick took ~126 s, ~97 s of it in
``wave.start`` attempts for members that cannot start yet (no room under the
load or live cap, a stage that has not moved). The tick calls
``wave.start(run, tasks, repo, wait=False)`` for EVERY driven run with a waiting
task, every pass, and each of those attempts is the full start: task
validation, ``git rev-parse --git-dir``, the deny-pattern ``ls-tree``, the task
list merge and write -- and then it picks nothing.

The rule this file holds the tick to: an attempt whose verdict cannot have
changed is not made again. The verdict is remembered, and stops being remembered
when something that could change it does -- a live member ended or appeared, the
live cap moved, the load on the host changed bucket, a task's dependencies
moved, a new task arrived, the configuration changed. The members that DO start,
and the order they start in, are untouched.

Every case drives the product entry point (``mcp_server.h_tick``: the handler
the CLI verb ``delfin-agent swarm wave tick`` and the MCP ``wave_tick`` both
call), with a real waves root, a real git repository and real member processes
that need no model and no network.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import pytest

from delfin.agent.swarm import guard, mcp_server as M, wave

from conftest import child_env

#: A stand-in member: ``sleep:S`` sleeps, then writes the stream-json line the
#: run reads. A member with ``sleep:`` stays live (and holds a place under the
#: live cap) for that long, which is what a pass "with nothing changed" is.
#: ``hold:S`` holds its place the same way, and ends as soon as the case says
#: so (``_free_the_place`` writes the file named after ``--release``) instead
#: of after S seconds: the cases that wait for a place to free waited out
#: five 12 s sleeps, 60 of this file's 62 s. S stays the ceiling, so a member
#: nobody releases still ends.
_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
release = args[args.index("--release") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
    if word.startswith("hold:"):
        deadline = time.time() + float(word[5:])
        while not os.path.exists(release) and time.time() < deadline:
            time.sleep(0.02)
print(json.dumps({"type": "result", "stop_reason": "end_of_turn",
                  "tool_calls": [], "text": "brief was: " + brief[:80],
                  "resumed_from": ""}), flush=True)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository with a ``main`` branch, and stand-in
    members. One member may be live at a time unless a case says otherwise."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    released = tmp_path / "released"      # outside the run directories
    released.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice",
               max_live=1, max_parallel=1)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"]),
                         "--release", str(released / f"{run}.{task['id']}")])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo, "cfg": cfg, "released": released}


def _task(tid, brief="hold:12", **kw):
    t = {"id": tid, "brief": brief, "provider": "prov", "model": "m1",
         "base": "main"}
    t.update(kw)
    return t


def _wait(pred, timeout=60.0, what="the condition"):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if pred():
            return
        time.sleep(0.02)
    raise AssertionError(f"{what} did not happen within {timeout}s")


def _free_the_place(waves, what="the place freeing"):
    """End every member that is live NOW, and wait until none is.

    Only the members live at this moment are released: one started by the
    next tick holds its place again until the case frees it too."""
    live = wave.live_members()
    assert live, f"{what}: no member is live, so no place was held"
    for m in live:
        (waves["released"] / f"{m['run']}.{m['id']}").write_text("")
    _wait(lambda: not wave.live_members(), what=what)


def _ended(run: str, tid: str) -> bool:
    a = wave.load_state(run)["agents"].get(tid)
    return bool(a) and not wave.alive(a["pid"])


def _plant(waves, run, *, waiting=3, parallel=1):
    """A driven run whose first member (``m0``) starts and ends, leaving
    ``waiting`` tasks ready behind it -- each one long enough to stay live once
    started, so a place it takes is held.

    ``parallel`` is the run's own limit: 1 keeps a start from filling the whole
    run in one call, so the run still has something waiting for the next tick.
    """
    tasks = [_task("m0", "sleep:0.01")]
    tasks += [_task(f"m{i}", after=[f"{run}/m0"]) for i in range(1, waiting + 1)]
    # stages off: a stage's real run is not this file's question, and it would
    # write into the run directory between the passes being counted.
    out = M.h_start(run, tasks, str(waves["repo"]), stages_on=False,
                    parallel=parallel)
    assert '"error"' not in out, out
    _wait(lambda: _ended(run, "m0"), what=f"{run}/m0 starting and ending")
    return run


def _attempts(monkeypatch):
    """Every ``wave.start`` call made BY THE TICK, by wrapping the function the
    tick reaches: the attempt is the cost this package is about."""
    seen: list[str] = []
    real = wave.start

    def counted(run, *a, **kw):
        seen.append(run)
        return real(run, *a, **kw)
    monkeypatch.setattr(wave, "start", counted)
    return seen


def _tick() -> dict:
    return json.loads(M.h_tick())


def _started(did: dict) -> list[str]:
    return [f"{run}/{tid}" for run, rd in sorted(did["runs"].items())
            for tid in (rd.get("started") or [])]


def test_a_blocked_run_is_not_asked_to_start_on_every_pass(waves, monkeypatch):
    """THE CASE THE PACKAGE NAMES. Six driven runs with ready tasks and a live
    cap of one: the first pass spends the free place, and every other run is
    blocked on the cap with nothing that could change between passes. Those
    passes must not re-ask the blocked runs.

    Measured on this state: the base calls ``wave.start`` 6 times on the first
    pass and 6 on every pass after it (18 for 1 start over three passes); here
    the first pass costs ONE attempt -- the run that could actually start -- and
    a pass with nothing changed costs none.
    """
    runs = [_plant(waves, f"r{n:02d}") for n in range(6)]
    seen = _attempts(monkeypatch)

    first = _tick()
    assert _started(first) == ["r00/m1"], first["runs"]   # the cap held: one
    assert len(seen) <= 1, (
        f"the first pass asked {len(seen)} runs; all {len(runs)} are blocked "
        f"on the cap except the one that starts: {seen}")
    # And the runs it did not ask say why, in the pass's own report.
    assert first["runs"]["r05"].get("start_deferred"), first["runs"]["r05"]
    assert wave.live_members(), "the started member must hold the place"

    # Nothing changes: the same live member, the same caps, the same tasks.
    seen.clear()
    second = _tick()
    learned = list(seen)
    assert _started(second) == [], second["runs"]
    assert learned == [], (
        f"a pass with nothing changed asked {len(learned)} runs: {learned} "
        f"(the base asks all {len(runs)})")

    seen.clear()
    third = _tick()
    idle = list(seen)
    assert _started(third) == [], third["runs"]
    assert idle == [], (
        f"a pass with nothing changed re-asked {len(idle)} runs: {idle} "
        f"(the base asks all {len(runs)})")


def test_the_place_frees_and_the_same_member_starts(waves, monkeypatch):
    """What must NOT change, on the case above: when the live member ends, the
    next pass starts the next member -- the oldest run's next task -- exactly as
    the base does. A memory that skipped this tick would hold the swarm still.
    """
    runs = [_plant(waves, f"r{n:02d}") for n in range(6)]
    _tick()                                     # r00/m1 takes the only place
    _free_the_place(waves, what="r00/m1 ending")
    seen = _attempts(monkeypatch)

    did = _tick()
    assert _started(did) == ["r00/m2"], (
        f"the freed place must go to the oldest run's next task: {did['runs']}")
    assert len(seen) <= len(runs), seen


def test_a_run_with_nothing_ready_is_not_asked_to_start(waves, monkeypatch):
    """A stage that has not moved is the second half of the operator's
    measurement: the run's waiting task names a dependency that has not ended,
    so no answer of ``wave.start``'s could start anything. Once is enough until
    the dependency moves -- the base asks on every pass."""
    out = M.h_start("s01", [_task("m0", "hold:12"),
                            _task("m1", after=["s01/m0"])],
                    str(waves["repo"]), stages_on=False, parallel=2)
    assert '"error"' not in out, out
    _wait(lambda: (wave.load_state("s01")["agents"].get("m0") or {}).get("pid")
          and wave.alive(wave.load_state("s01")["agents"]["m0"]["pid"]),
          what="m0 being live (so m1 is not ready)")
    seen = _attempts(monkeypatch)

    _tick()
    first = list(seen)
    seen.clear()
    _tick()
    again = list(seen)
    assert len(first) <= 1, first
    assert again == [], (
        f"a run whose only waiting task is behind a live member was asked "
        f"again with nothing changed: {again}")

    # The dependency moves: m0 ends, and the next pass starts m1.
    _free_the_place(waves, what="m0 ending")
    did = _tick()
    assert _started(did) == ["s01/m1"], (
        f"the ended dependency must still start the next task: {did['runs']}")


def test_a_new_task_wakes_a_run_the_tick_had_stopped_asking(waves, monkeypatch):
    """The verdict is not a latch: a task added later is a change the last
    verdict did not see, so the next pass asks again rather than leaving the new
    task for a tick that never looks.

    The added task is ready immediately (no ``after``), and one place is free,
    so this pass is the one that starts it."""
    _plant(waves, "r01")
    first = _tick()
    assert _started(first) == ["r01/m1"], first["runs"]
    second = _tick()                       # nothing changed: no attempt
    assert not (second["runs"]["r01"].get("started") or []), second["runs"]
    declared = wave.add_tasks("r01", [_task("late", "sleep:0.01")])
    assert declared["added"] == ["late"], declared
    _free_the_place(waves)
    seen = _attempts(monkeypatch)
    third = _tick()
    assert seen, ("a run whose task list changed must be asked again, or the "
                  "new task waits for a tick that never looks")
    # The free place goes in the run's own queue order, as it always did: every
    # waiting task before the added one, then the added one.
    assert _started(third) == ["r01/m2"], third["runs"]
    for left in ("m3", "late"):
        _free_the_place(waves, what="the place freeing again")
        did = _tick()
        assert _started(did) == [f"r01/{left}"], (
            f"the queue must reach {left} in order: {did['runs']}")


def test_the_same_members_start_in_the_same_order(waves, monkeypatch):
    """The behaviour that must NOT change, stated as its own case: with room for
    everything, every ready member of every run starts on one pass, in the run's
    own order, and none is lost or started twice. Green on the base too -- a
    control for the cases above."""
    cfg = dict(waves["cfg"], max_live=0, max_parallel=8)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    runs = [_plant(waves, f"c{n:02d}", waiting=2, parallel=3) for n in range(3)]
    seen = _attempts(monkeypatch)
    did = _tick()
    assert seen, "the first pass must ask"
    for r in runs:
        assert (did["runs"][r].get("started") or []) == ["m1", "m2"], \
            (r, did["runs"][r])
    for r in runs:
        st = wave.load_state(r)
        assert sorted(st["agents"]) == ["m0", "m1", "m2"], (r, sorted(st["agents"]))


def test_a_run_its_own_limit_lets_run_again_is_not_deferred(waves, monkeypatch):
    """A run's OWN ``parallel`` is the limit ``wave.start`` uses when the tick
    calls it without one (``parallel or st.get("parallel") or
    cfg["max_parallel"]``), so a run composed for four members must not be
    deferred for having ONE member live while the config default is one.

    Red on a build that read ``cfg["max_parallel"]`` for the run's own limit:
    it answered "this run has 1 member(s) live, its limit is 1" and started
    nothing, though the start would have launched the three waiting tasks in
    the same pass. Green on the base (it always asks) and here.
    """
    cfg = dict(waves["cfg"], max_parallel=1, max_live=0)   # default one, no swarm cap
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    # One long-lived member holds the run's single place at start time; three
    # ready tasks wait behind it with nothing in their way.
    tasks = [_task("m0", "sleep:5")] + [_task(f"m{i}", "sleep:0.01") for i in range(1, 4)]
    out = M.h_start("p01", tasks, str(waves["repo"]), stages_on=False, parallel=1)
    assert '"error"' not in out, out
    _wait(lambda: (wave.load_state("p01")["agents"].get("m0") or {}).get("pid")
          and wave.alive(wave.load_state("p01")["agents"]["m0"]["pid"]),
          what="m0 being live")
    # The run's own limit, larger than the config default the tick's call has
    # to fall back on when it passes no ``parallel``.
    st = wave.load_state("p01")
    st["parallel"] = 4
    wave._save_state("p01", st)

    seen = _attempts(monkeypatch)
    did = _tick()
    started = did["runs"]["p01"].get("started") or []
    assert "p01" in seen and started, (
        f"a run whose own limit is {st['parallel']} was deferred with one member "
        f"live: asked={'p01' in seen} started={started} report={did['runs']['p01']}")
    assert sorted(started) == ["m1", "m2", "m3"], started

def test_a_member_that_ended_before_its_turn_does_not_hold_the_pass(
        waves, monkeypatch, tmp_path):
    """The pass reads the live members ONCE; a member that exits before a later
    run's turn must not keep that run deferred. ``wave.start`` re-reads the
    sample on every turn of its loop, so the base starts the next member in the
    SAME pass; a filter that trusts the stale sample defers it a whole tick.

    The member here is a real process that is really gone (started, reaped),
    not a fake: ``alive`` is the product's own answer.
    """
    from delfin.agent.swarm import startable

    _plant(waves, "q01", waiting=1)
    # A real python child, started and reaped: its pid is dead. It runs under
    # child_env's private HOME so nothing it touches resolves against the real
    # one (the suite's guard refuses a DELFIN-touching child without it).
    child = subprocess.Popen([sys.executable, "-c", "pass"],
                             env=child_env(tmp_path))
    child.wait()
    st = wave.load_state("q01")
    tasks = json.loads((wave.run_dir("q01") / "tasks.json").read_text())
    stale = [{"run": "q01", "id": "old", "pid": child.pid,
              "provider": "prov", "model": "m1", "key": ""}]
    assert not wave.member_alive({"pid": child.pid, "started": time.time()}), \
        "the child must be gone for this case to mean anything"

    cfg = dict(waves["cfg"], max_live=1)           # one place in the whole swarm
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    why = startable.why_not(tasks, st["agents"], stale, cfg)
    assert why == "", (
        f"a member that had already exited kept the pass deferred: {why!r}")

def test_a_run_at_its_own_limit_is_not_asked_to_start(waves, monkeypatch):
    """A run whose own limit is exactly filled must not pay for ``wave.start``.

    The boundary, not the neighbourhood: ``why_not`` compares the live members
    of THIS run against the limit ``wave.start`` would use, and at equality
    there is no place. A build that compared with ``>`` would answer "yes,
    worth asking" at exactly the limit, and the tick would spend a whole
    ``wave.start`` -- task validation, the queue, two ``git`` calls -- to learn
    that the run is full. That is the cost this package exists to remove, and
    the equality case is the one line of it that a strict comparison misses.

    Red on a build whose limit check reads ``>``: it attempted the start. Green
    on the base (it always attempts) and here.
    """
    cfg = dict(waves["cfg"], max_parallel=1, max_live=0)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    # m0 stays live and fills the run's single place. m1 has NO dependency --
    # it is READY -- so the run's own limit is the only thing that can defer
    # it. With a dependency the "none ready" branch would defer it instead and
    # the limit comparison would never be the deciding line.
    tasks = [_task("m0", "sleep:5"), _task("m1", "sleep:0.01")]
    out = M.h_start("z01", tasks, str(waves["repo"]), stages_on=False, parallel=1)
    assert '"error"' not in out, out
    _wait(lambda: (wave.load_state("z01")["agents"].get("m0") or {}).get("pid")
          and wave.alive(wave.load_state("z01")["agents"]["m0"]["pid"]),
          what="m0 being live")

    seen = _attempts(monkeypatch)
    did = _tick()
    assert "z01" not in seen, (
        f"the run is at its own limit of 1 with one live member, yet the tick "
        f"paid for a start: asked={'z01' in seen} report={did['runs'].get('z01')}")

def test_a_provider_at_its_cap_is_not_asked_to_start(waves, monkeypatch):
    """A provider whose cap is exactly filled must not pay for ``wave.start``.

    The second boundary, and a different one from the run's own limit: here the
    run has room (``parallel`` is far above one) and the swarm is not full
    (``max_live=0``), so the only line that can hold the ready task back is the
    provider's ``provider_caps`` entry. At equality that provider is full --
    ``wave.start``'s own pick loop skips a task on it -- so asking is a paid
    start that launches nothing.

    Red on a build whose cap check reads ``>``: at equality it answered "worth
    asking" and the tick attempted the start. Green on the base (it always
    attempts) and here.
    """
    cfg = dict(waves["cfg"], max_parallel=8, max_live=0,
               provider_caps={"prov": 1})
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    # One member already live on "prov" fills that provider's single place.
    # The second task is READY and on the same provider: the cap is the only
    # thing that can defer it.
    tasks = [_task("m0", "sleep:5"), _task("m1", "sleep:0.01")]
    out = M.h_start("y01", tasks, str(waves["repo"]), stages_on=False,
                    parallel=8)
    assert '"error"' not in out, out
    _wait(lambda: (wave.load_state("y01")["agents"].get("m0") or {}).get("pid")
          and wave.alive(wave.load_state("y01")["agents"]["m0"]["pid"]),
          what="m0 being live")
    st = wave.load_state("y01")
    assert (st["agents"].get("m1") or {}) == {}, (
        f"the fixture needs exactly one live member: {sorted(st['agents'])}")

    seen = _attempts(monkeypatch)
    did = _tick()
    assert "y01" not in seen, (
        f"provider 'prov' is at its cap of 1 with one member live, yet the tick "
        f"paid for a start: asked={'y01' in seen} report={did['runs'].get('y01')}")
