"""A run that never started gets a place, even while the runs in flight keep
asking for every free one.

Measured 2026-12-30/31: runs composed at 16:2x UTC launched no member for more
than 12 h. The tick visited runs oldest first and drained the resume queue at
the head of every turn, so the stages of the runs in flight (lander,
reviewers, fixer, resumes) took each freed place, and the new runs were
deferred with "N member(s) live across the swarm, the cap is 40".

``swarm/run_order.py`` adds two rules: an ageing level after a person's
priority, and a minimum share (one place in ``start_share_every`` for a run
that never started, ahead of the resume drain). These tests prove

* the order: ageing, a person's priority still wins, both knobs off is the
  old order exactly;
* the share's count;
* a simulation of the tick's loop -- 30 runs in flight, cap 40, stage churn
  -- where on the old order a new run waits for ever and on the new one it
  starts within a few ticks, with the cost to the stage members measured;
* the product tick (real worktrees, stand-in members): a queued resume and an
  older run's ready task no longer take the place a never-started run waits
  for, and the caps still hold.
"""
from __future__ import annotations

import collections
import json
import math
import os
import random
import time

import pytest
from test_a_priority_run_starts_first_in_the_tick import (
    _plant,
    _task,
    _tick_repo,
    _wait_ended,
)

# The priority tests' fixture, under a name of its own (wrapped as ``swarm``).
from test_a_priority_run_starts_first_in_the_tick import (  # noqa: F401
    waves as _waves_fixture,
)

from delfin.agent.swarm import guard, run_order, wave
from delfin.agent.swarm import mcp_server as M

H = 3600.0


@pytest.fixture
def swarm(request):
    """The priority tests' ``waves``: a root, a repository, stand-in members."""
    return request.getfixturevalue("_waves_fixture")


def _v(run, *, priority=0, began=math.inf, starts=(), fresh=False, idle_since=None):
    return {"run": run, "priority": priority, "began": began, "starts": list(starts),
            "fresh": fresh, "idle_since": idle_since}


# -- the order ---------------------------------------------------------------

def test_a_run_waiting_two_hours_goes_before_the_runs_in_flight():
    now = 100 * H
    views = [_v("old", began=1.0, starts=[1.0]),
             _v("mid", began=2.0, starts=[2.0]),
             _v("new", fresh=True, idle_since=now - 2.5 * H)]
    assert run_order.order(views, now, 2 * H) == ["new", "old", "mid"]
    # Under one step it keeps the old place: last, a run with no member yet.
    views[2]["idle_since"] = now - 1.5 * H
    assert run_order.order(views, now, 2 * H) == ["old", "mid", "new"]


def test_a_persons_priority_still_wins_over_any_age():
    now = 100 * H
    views = [_v("urgent", priority=1, began=50 * H, starts=[50 * H]),
             _v("starved", fresh=True, idle_since=0.0)]      # capped at AGE_CAP
    assert run_order.level(views[1], now, 2 * H) == run_order.AGE_CAP
    assert run_order.order(views, now, 2 * H) == ["urgent", "starved"]


def test_the_longest_wait_first_among_aged_runs():
    now = 100 * H
    views = [_v("a", fresh=True, idle_since=now - 5 * H),
             _v("b", fresh=True, idle_since=now - 9 * H),
             _v("c", began=3.0, idle_since=now - 4.1 * H)]
    assert run_order.order(views, now, 2 * H) == ["b", "a", "c"]


def test_both_knobs_off_is_the_old_order(swarm, monkeypatch):
    """With ``start_age_step_s`` and ``start_share_every`` at 0 the plan is
    ``wave.runs_oldest_first`` itself and offers no share; with them on, on
    runs where nobody waited a step, the order is the same."""
    _plant(swarm, "r1")
    _plant(swarm, "r2", priority=3)
    _plant(swarm, "r3")
    cfg = dict(wave.settings(), start_age_step_s=0, start_share_every=0)
    assert run_order.plan({}, cfg) == (wave.runs_oldest_first(), {"runs": [], "places": 0})
    order, _ = run_order.plan({}, wave.settings())
    assert order == wave.runs_oldest_first() == ["r2", "r1", "r3"]


def test_the_view_reads_waiting_from_the_runs_own_state(swarm, monkeypatch):
    """A run waits (``idle_since``) only when it is driven, has nothing live
    and has a task that could start; one that never started is ``fresh`` and
    waits since it was queued."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings", lambda: dict(base, max_live=1, max_parallel=1))
    _plant(swarm, "old")                                  # a ended, b ready
    t = time.time()
    M.h_start("busy", [_task("x", "sleep:3"), _task("y")], str(swarm["repo"]))
    M.h_start("new", [_task("n1")], str(swarm["repo"]))    # no room: queued
    old, busy, new = (run_order.view(r) for r in ("old", "busy", "new"))
    assert not old["fresh"] and old["idle_since"] is not None and old["starts"]
    assert busy["idle_since"] is None                      # y is ready, x is live
    assert new["fresh"] and new["starts"] == [] and math.isinf(new["began"])
    assert t - 5 <= new["idle_since"] <= time.time()
    _wait_ended("busy", "x")
    assert run_order.view("busy")["idle_since"] is not None  # now y waits
    # A task whose dependency has not ended cannot start: that run waits on
    # its dependency, not for a place.
    M.h_start("blocked", [_task("p", after=["old/never"])], str(swarm["repo"]))
    blocked = run_order.view("blocked")
    assert blocked["fresh"] and blocked["idle_since"] is None, blocked


# -- the share's count -------------------------------------------------------

def test_the_share_is_due_after_every_minus_one_places_elsewhere():
    share: dict = {}
    t0 = 1000.0
    busy = _v("busy", began=1.0, starts=[1.0])
    new = _v("new", fresh=True, idle_since=t0)
    idle = _v("idle", began=2.0, starts=[2.0], idle_since=t0 - 9 * H)
    step = run_order.share_step
    assert step(share, [busy, new], t0, 4) == ([], 0)                  # first sight
    busy["starts"] += [t0 + 1, t0 + 2]
    assert step(share, [busy, new], t0 + 300, 4) == ([], 0)            # 2 places
    busy["starts"] += [t0 + 301]
    assert step(share, [busy, new], t0 + 600, 4) == (["new"], 1)       # 3
    # The new run took a place: the count starts again from what came after.
    new.update(fresh=False, idle_since=None, starts=[t0 + 601], began=t0 + 601)
    assert step(share, [busy, new], t0 + 900, 4) == ([], 0)
    assert share["given"] == 0
    # No run waits: nothing is offered, whatever the count.
    busy["starts"] += [t0 + 901 + i for i in range(9)]
    assert step(share, [busy, new], t0 + 1200, 4) == ([], 0)
    # Eleven places counted: two places, a never-started run before an idle
    # one that waited longer, and spare tries behind them.
    late = _v("late", fresh=True, idle_since=t0 + 1000)
    runs, places = step(share, [busy, new, idle, late], t0 + 1500, 4)
    assert (runs[:2], places) == (["late", "idle"], 2)
    assert step({}, [busy, new], t0, 0) == ([], 0)                     # off


def test_a_run_that_cannot_take_its_place_goes_behind_the_others(swarm, monkeypatch):
    """A never-started run whose start is refused (a model the roster no
    longer lists, a hold) would head every offer for ever; once it could not
    take a place it is offered after the others."""
    share: dict = {"t": 1.0, "given": 9}
    calls = []

    def fake(run, tasks, state, live, cfg, share=False):
        calls.append(run)
        return {"started": ["t"]} if run == "b" else {"start_deferred": "refused"}
    monkeypatch.setattr(run_order.startable, "start_or_why_not", fake)
    for r in ("a", "b"):
        (wave.run_dir(r)).mkdir(parents=True)
        (wave.run_dir(r) / "tasks.json").write_text("[]")
    views = [_v("a", fresh=True, idle_since=10.0), _v("b", fresh=True, idle_since=20.0)]
    runs, places = run_order.share_step(share, views, 100.0, 4)
    assert (runs, places) == (["a", "b"], 2)
    out = run_order.give({"runs": runs, "places": 1}, [], {}, share)
    assert [r["run"] for r in out] == ["a", "b"] and share["passed"] == ["a"]
    share["given"] = 9
    assert run_order.share_step(share, views, 200.0, 4)[0] == ["b", "a"]


# -- a simulation of the tick's loop -----------------------------------------

def simulate(policy: str, *, ticks=300, cap=40, inflight=30, seed=11, every=4):
    """The tick's loop as guard.tick runs it, on a model swarm.

    Every pass (5 min): members whose time is up end; each run in flight
    keeps two members wanted (its stage asks for the next step -- reviewer,
    fixer, lander, resume -- the moment one ends, through the resume queue
    when there is no room). Then, in the run order: the resume drain at the
    head of every turn, the run's own start of a ready task, its stage. New
    runs (four tasks each) arrive at ticks 0, 30, 60 and 90. ``policy`` is
    "base" (the old order, no share) or "head" (``run_order``)."""
    rng = random.Random(seed)
    t0 = 1.8e9
    runs = {f"r{i:02d}": {"began": t0 - (inflight - i) * H, "starts": [], "live": [],
                          "fresh": False, "tasks": 0, "arrived": None}
            for i in range(inflight)}
    arrivals = {0: "n0", 30: "n1", 60: "n2", 90: "n3"}
    queue: collections.deque = collections.deque()
    first_start: dict = {}
    last_start: dict = {}
    stage_waits: list = []
    share: dict = {}
    launched = {"stage": 0, "new": 0}

    def launch(r, k, now):
        if runs[r]["arrived"] is not None:
            first_start.setdefault(r, k - (runs[r]["arrived"] - t0) / 300.0)
            last_start[r] = k - (runs[r]["arrived"] - t0) / 300.0
        runs[r]["live"].append(k + rng.randint(3, 12))      # 15-60 min a member
        runs[r]["starts"].append(now + 1.0)
        if math.isinf(runs[r]["began"]):
            runs[r]["began"] = now + 1.0

    for k in range(ticks):
        now = t0 + k * 300.0
        if k in arrivals:
            runs[arrivals[k]] = {"began": math.inf, "starts": [], "live": [], "fresh": True,
                                 "tasks": 4, "arrived": now}
        for r in runs.values():
            r["live"] = [e for e in r["live"] if e > k]
        live = lambda: sum(len(r["live"]) for r in runs.values())  # noqa: E731
        queued = collections.Counter(q[0] for q in queue)
        for name, r in runs.items():                 # the stages ask again
            if not name.startswith("r"):
                continue
            for _ in range(2 - len(r["live"]) - queued[name]):
                queue.append((name, k))
        views = [_v(n, began=r["began"], starts=r["starts"],
                    fresh=not r["starts"],
                    idle_since=(r["arrived"] if (r["tasks"] and not r["live"]
                                                 and r["arrived"] is not None) else None))
                 for n, r in runs.items()]
        if policy == "head":
            order = run_order.order(views, now, run_order.AGE_STEP_S)
            offer, places = run_order.share_step(share, views, now, every)
        else:
            order = sorted(runs, key=lambda n: (runs[n]["began"], n))
            offer, places = [], 0
        for name in offer:                           # run_order.give
            if places and live() < cap and runs[name]["tasks"]:
                runs[name]["tasks"] -= 1
                launch(name, k, now)
                launched["new"] += 1
                places -= 1
        for name in order:
            while queue and live() < cap:            # wave.drain_resumes
                r, since = queue.popleft()
                launch(r, k, now)
                launched["stage"] += 1
                stage_waits.append(k - since)
            r = runs[name]
            while r["tasks"] and live() < cap and len(r["live"]) < 4:  # its start
                r["tasks"] -= 1
                launch(name, k, now)
                launched["new"] += 1
    waits = sorted(stage_waits)
    return {"first_start_ticks": {n: first_start.get(n) for n in arrivals.values()},
            "all_four_ticks": {n: last_start.get(n) for n in arrivals.values()},
            "stage_wait_mean": sum(waits) / len(waits),
            "stage_wait_p95": waits[int(0.95 * (len(waits) - 1))],
            "stage_launches": launched["stage"], "new_launches": launched["new"]}


def test_on_the_old_order_a_new_run_waits_for_ever_and_on_the_new_it_starts():
    base, head = simulate("base"), simulate("head")
    print("\nbase", json.dumps(base), "\nhead", json.dumps(head))
    # Base: 300 ticks (25 h) and not one of the four new runs started.
    assert all(v is None for v in base["first_start_ticks"].values()), base
    assert base["new_launches"] == 0
    # Head: every new run starts within K ticks of arriving.
    K = 4
    assert all(v is not None and v <= K for v in head["first_start_ticks"].values()), head
    assert head["new_launches"] == 16                  # all four tasks of all four
    # The stage members keep their throughput: what the new runs took is the
    # whole difference, and a stage member still waits about one tick.
    assert head["stage_launches"] >= base["stage_launches"] - head["new_launches"] - 4
    assert head["stage_wait_mean"] <= base["stage_wait_mean"] + 0.5, (base, head)
    assert head["stage_wait_p95"] <= base["stage_wait_p95"] + 1, (base, head)


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_the_simulation_holds_for_other_seeds(seed):
    base, head = simulate("base", seed=seed), simulate("head", seed=seed)
    assert all(v is None for v in base["first_start_ticks"].values()), base
    assert all(v is not None and v <= 4 for v in head["first_start_ticks"].values()), head


# -- the product tick --------------------------------------------------------

def _fill_and_queue(swarm, monkeypatch, *, every=4, given=3):
    """Cap 1. "old" has an ended member "a", a ready task "b" and a queued
    resume of "a"; "new" was started while the place was taken, so it has a
    task list and no member. The tick's share record says ``given`` places
    went elsewhere."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings", lambda: dict(
        base, max_live=1, max_parallel=1, start_share_every=every))
    _plant(swarm, "old")
    out = json.loads(M.h_start("busy", [_task("x", "sleep:1.5")], str(swarm["repo"])))
    assert out.get("started") == ["x"], out
    out = json.loads(M.h_start("new", [_task("n1", "sleep:4"), _task("n2", "sleep:4")],
                             str(swarm["repo"])))
    assert not out.get("started"), out
    assert wave.load_state("new")["agents"] == {}
    _wait_ended("busy", "x")
    wave._queue_resume("old", "a", note="go on", fresh=False, after_stop=False,
                       why="test: no room")
    st = guard._load()
    st["start_share"] = {"t": time.time(), "given": given, "fresh": ["new"]}
    guard._save(st)


def test_the_tick_gives_the_place_to_the_run_that_never_started(swarm, monkeypatch):
    """The field case: one free place, a queued resume and an older run's
    ready task ask for it. On the base the drain launches the resume and
    "new" is deferred; here the share gives it to "new", the resume stays
    queued for the next place, and the cap holds (one member)."""
    _fill_and_queue(swarm, monkeypatch)
    did = _tick_repo(swarm)
    assert [r["run"] for r in did["start_share"] if r.get("started")] == ["new"], did
    assert len(wave.load_state("new")["agents"]) == 1        # one place, not two
    assert ("old", "a") in [(e["run"], e["id"]) for e in wave.resume_queue()]
    assert not [r for r in did["resumes"] if r.get("resumed")], did["resumes"]
    assert not did["runs"]["old"].get("started"), did["runs"]["old"]
    assert [(m["run"], m["id"]) for m in wave.live_members()] == [("new", "n1")]


def test_the_share_waits_its_turn(swarm, monkeypatch):
    """Two places went elsewhere, the share needs three: the drain keeps the
    place, as before."""
    _fill_and_queue(swarm, monkeypatch, given=1)
    did = _tick_repo(swarm)
    assert not any(r.get("started") for r in did["start_share"]), did
    assert wave.load_state("new")["agents"] == {}
    # The place went where it went before: the drain's head, old/a.
    assert [(r["run"], r["id"]) for r in did["resumes"] if r.get("resumed")] == [("old", "a")]


def test_a_tick_that_may_not_start_tasks_gives_no_share(swarm, monkeypatch):
    """Starting turned off (``tick(start_tasks=False)``) while the share is
    due and "new" waits with a ready task: the share hands out no place and
    no member of "new" starts."""
    _fill_and_queue(swarm, monkeypatch)
    did = guard.tick(start_tasks=False)
    assert did["start_share"] == [], did["start_share"]
    assert wave.load_state("new")["agents"] == {}
    assert not [m for m in wave.live_members() if m["run"] == "new"]


def test_the_share_is_one_member(swarm, monkeypatch):
    """Three places free, a never-started run composed for three at once: the
    share gives it one member; the rest is the run loop's, as before."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings", lambda: dict(
        base, max_live=1, max_parallel=3, start_share_every=1))
    M.h_start("busy", [_task("x", "sleep:1.5")], str(swarm["repo"]))
    M.h_start("new", [_task(f"n{i}", "sleep:4") for i in (1, 2, 3)], str(swarm["repo"]),
              parallel=3)
    _wait_ended("busy", "x")
    monkeypatch.setattr(wave, "settings", lambda: dict(
        base, max_live=3, max_parallel=3, start_share_every=1))
    st = guard._load()
    st["start_share"] = {"t": time.time(), "given": 0, "fresh": ["new"]}
    guard._save(st)
    did = _tick_repo(swarm)
    assert [r.get("started") for r in did["start_share"]] == [["n1"]], did["start_share"]


def test_the_tick_visits_the_longest_idle_run_first(swarm, monkeypatch):
    """Ageing in the product tick (the share off): "old1" began first but its
    member ended a moment ago; "old2" has had nothing live for three hours.
    One free place: the old order gives it to old1, the ageing to old2."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings", lambda: dict(
        base, max_live=1, max_parallel=1, start_share_every=0))
    _plant(swarm, "old1")
    _plant(swarm, "old2")
    now = time.time()
    for run, began, idle in (("old1", now - 5 * H, now), ("old2", now - 3 * H, now - 3 * H)):
        # "b" stays live through the tick: a member that ends at once frees
        # the one place before the tick reaches old1, which then starts too.
        tasks_path = wave.run_dir(run) / "tasks.json"
        tasks = json.loads(tasks_path.read_text())
        for t in tasks:
            if t["id"] == "b":
                t["brief"] = "sleep:3"
        tasks_path.write_text(json.dumps(tasks))
        st = wave.load_state(run)
        st["agents"]["a"]["started"] = began
        st["agents"]["a"].pop("proc_start", None)
        wave._save_state(run, st)
        os.utime(st["agents"]["a"]["log"], (idle, idle))
    assert wave.runs_oldest_first()[:2] == ["old1", "old2"]
    did = _tick_repo(swarm)
    assert did["runs"]["old2"].get("started") == ["b"], did["runs"]
    assert not did["runs"]["old1"].get("started"), did["runs"]


def test_a_persons_priority_wins_inside_the_share_too():
    """Among the runs that wait, a run a person raised takes the share's
    place before a never-started run of a lower priority."""
    views = [_v("fresh0", fresh=True, idle_since=50.0),
             _v("raised", priority=5, began=1.0, starts=[1.0], idle_since=60.0)]
    runs, places = run_order.share_step({"t": 1.0, "given": 3}, views, 100.0, 4)
    assert (runs[0], places) == ("raised", 1), runs


@pytest.mark.parametrize("damaged", [{"t": "x"}, {"t": 1.0, "fresh": 3}, {"t": 1.0, "given": "x"}])
def test_a_damaged_share_record_is_rebuilt_not_kept(swarm, damaged):
    """A share record the tick cannot read gives the old order once and is
    rebuilt, so the share is not off for ever after one bad write."""
    _plant(swarm, "r1")
    share = dict(damaged)
    order, offer = run_order.plan(share, wave.settings())
    assert order == wave.runs_oldest_first() and offer["places"] == 0
    run_order.plan(share, wave.settings())
    assert isinstance(share.get("t"), float) and share.get("given") == 0, share


def test_the_tick_rebuilds_a_share_record_that_is_not_an_object(swarm):
    """A store whose ``start_share`` is no object is the tick's to replace,
    not a share that stays off."""
    st = guard._load()
    st["start_share"] = [1, 2]
    guard._save(st)
    _tick_repo(swarm)
    assert isinstance(guard._load()["start_share"], dict)


def test_the_share_is_bounded_per_tick_and_in_its_record():
    """However many places went elsewhere and however many runs wait, one
    tick gives at most ``SHARE_TRIES`` places and keeps a bounded count."""
    views = [_v(f"w{i}", fresh=True, idle_since=float(i)) for i in range(20)]
    share = {"t": 1.0, "given": 10 ** 6}
    runs, places = run_order.share_step(share, views, 100.0, 4)
    assert places == run_order.SHARE_TRIES
    assert len(runs) == 2 * run_order.SHARE_TRIES
    assert share["given"] <= run_order.SHARE_TRIES * 4


def test_the_share_gives_only_the_places_it_offers(swarm, monkeypatch):
    """One place offered, two runs able to take it: one member, not two."""
    calls = []

    def fake(run, tasks, state, live, cfg, share=False):
        calls.append(run)
        return {"started": ["t"]}
    monkeypatch.setattr(run_order.startable, "start_or_why_not", fake)
    for r in ("a", "b"):
        wave.run_dir(r).mkdir(parents=True)
        (wave.run_dir(r) / "tasks.json").write_text("[]")
    out = run_order.give({"runs": ["a", "b"], "places": 1}, [], {}, {})
    assert calls == ["a"] and len(out) == 1


def test_both_knobs_off_leave_the_share_record_alone(swarm):
    """Off is off: no count is kept, so turning it on later starts clean."""
    _plant(swarm, "r1")
    share: dict = {}
    run_order.plan(share, dict(wave.settings(), start_age_step_s=0, start_share_every=0))
    assert share == {}
