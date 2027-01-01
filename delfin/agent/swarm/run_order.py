"""Which run the tick spends a free place on first: priority, ageing and a
minimum share for runs that wait with nothing live.

Measured 2026-12-30/31: runs composed at 16:2x UTC launched no member for more
than 12 h. ``wave.runs_oldest_first`` gives every free place to the oldest
runs, and those runs' stages (lander, reviewers, fixer, resumes) keep asking
for places: the tick drains the resume queue at the head of every turn of its
run loop, and a run with no member yet sorts last. ``startable.why_not`` then
deferred the new runs with "N member(s) live across the swarm, the cap is
40". Only a person's priority moved them.

Two rules, one place (this module), both read from the state the tick walks
anyway:

* **Ageing.** A driven run with no live member and a waiting task that could
  start gains one level per ``start_age_step_s`` (default 2 h) of waiting, at
  most ``AGE_CAP`` levels. The level sorts AFTER the person's priority, so a
  run a person raised still goes first; within one priority an aged run goes
  before every run that is not waiting, the longest wait first. A run that
  has waited less than one step keeps the old place (priority, then age).
* **Minimum share.** Every place the swarm launched since the last tick is
  counted. Once ``start_share_every - 1`` (default 3) places went to other
  runs while a run waits with a ready task and nothing live, the tick gives
  one place per ``start_share_every`` counted (at most ``SHARE_TRIES`` a
  tick) to the waiting runs FIRST -- before the resume drain and before any
  stage, one member per run: a person's priority first, then a run that
  never started, then the longest wait. A run that started its first member
  is offered again whenever it waits with nothing live, so its other ready
  tasks do not starve either. Each place is one member (``wave.start(share=True)``) and
  may be one a queued resume of the same provider was waiting for;
  everything else -- ``max_live``, the provider and model caps, the host's
  room, holds, daily quotas -- still decides. A waiting run that got a place
  resets the count.

The trade-off: stage members of runs in flight lose at most one place in
``start_share_every`` while a new run waits, and nothing when none waits.
Both knobs at 0 give exactly the old order (``runs_oldest_first``).
"""
from __future__ import annotations

import json
import math
import subprocess
import time
from pathlib import Path

from . import startable, wave

AGE_STEP_S = 7200.0      # one ageing level per two hours of waiting
AGE_CAP = 12             # a day of waiting; never crosses a person's priority
SHARE_EVERY = 4          # one place in four for a run that waits
SHARE_TRIES = 3          # at most this many share places (and spare tries) a tick


def knobs(cfg: dict) -> tuple[float, int]:
    """``(age step in seconds, share every N places)``; 0 turns a rule off."""
    def num(key: str, default: float) -> float:
        try:
            return max(0.0, float(cfg.get(key, default)))
        except (TypeError, ValueError):
            return default
    return num("start_age_step_s", AGE_STEP_S), int(num("start_share_every", SHARE_EVERY))


def _mtime(path) -> float:
    try:
        return path.stat().st_mtime
    except OSError:
        return 0.0


def _queued_at(run: str) -> float:
    """When the run began waiting for its first member: its first recorded
    event, or its task list's time when it has none (the earlier of the two)."""
    d = wave.run_dir(run)
    seen = [_mtime(d / "tasks.json")]
    try:
        with open(d / "events.jsonl", "rb") as fh:
            seen.append(float(json.loads(fh.readline() or b"{}").get("t") or 0.0))
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    seen = [t for t in seen if t > 0]
    return min(seen) if seen else 0.0


def view(run: str) -> dict:
    """What the order needs to know of one run, from its state (and, for a
    driven run with no live member, its task list):

    ``priority``, ``began`` (the earliest member start, ``inf`` for none),
    ``starts`` (every member's launch time), ``fresh`` (no member ever), and
    ``idle_since`` -- set only when the run is driven, has no live member and
    has a waiting task that could start (``startable._could_start``)."""
    st = wave.load_state(run)
    agents = {k: a for k, a in (st.get("agents") or {}).items() if isinstance(a, dict)}
    starts = []
    for a in agents.values():
        try:
            starts.append(float(a["started"]))
        except (KeyError, TypeError, ValueError):
            pass
    try:
        prio = int(st.get("priority", 0))
    except (TypeError, ValueError):
        prio = 0
    out = {"run": run, "priority": prio, "began": min(starts) if starts else math.inf,
           "starts": starts, "fresh": not agents, "idle_since": None}
    if st.get("driven") is not True or any(wave.member_alive(a) for a in agents.values()):
        return out
    try:
        tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    except (OSError, ValueError):
        return out
    waiting = [t for t in tasks if isinstance(t, dict) and t.get("id") not in agents]
    if not any(startable._could_start(t) for t in waiting):
        return out
    if agents:
        # The last member's log was written when it ended: the wait began.
        logs = [_mtime(Path(str(a["log"]))) for a in agents.values() if a.get("log")]
        out["idle_since"] = max([*starts, *logs, 0.0])
    else:
        out["idle_since"] = _queued_at(run)
    return out


def level(v: dict, now: float, step: float) -> int:
    """The run's ageing level: whole steps waited, at most ``AGE_CAP``."""
    if v.get("idle_since") is None or step <= 0:
        return 0
    return min(int(max(0.0, now - float(v["idle_since"])) // step), AGE_CAP)


def order(views: list[dict], now: float, step: float) -> list[str]:
    """Run names, in the order the tick visits them: priority (higher first),
    then the ageing level (higher first, the longest wait first), then the
    old order -- the earliest member start, a run with none last, the name."""
    def key(v: dict) -> tuple:
        lv = level(v, now, step)
        waited = (now - float(v["idle_since"])) if lv else 0.0
        return (-v["priority"], -lv, -waited, v["began"], v["run"])
    return [v["run"] for v in sorted(views, key=key)]


def share_step(share: dict, views: list[dict], now: float,
               every: int) -> tuple[list[str], int]:
    """Count the places launched since the last tick and say which waiting
    runs to offer places first, and how many places: one per ``every``
    places counted (``([], 0)`` when the share is not due). ``share`` is the
    tick's own record (``{"t", "given", "fresh"}``), updated in place."""
    since = float(share.get("t") or 0.0)
    before = set(share.get("fresh") or [])
    got_fresh, others = False, 0
    for v in views:
        new = sum(1 for s in v["starts"] if since and s > since)
        if new and v["run"] in before:
            got_fresh = True
        else:
            others += new
    given = others if got_fresh else int(share.get("given") or 0) + others
    # Every run that waits with nothing live: a person's priority first, then
    # one that never started, one the share offered a place and that could
    # not take it last (a run its model's roster or a hold refuses would
    # otherwise head every offer).
    passed = set(share.get("passed") or [])
    waiting = sorted((v for v in views if v["idle_since"] is not None),
                     key=lambda v: (v["run"] in passed, -v["priority"], not v["fresh"],
                                    float(v["idle_since"]), v["run"]))
    places = min((given + 1) // every, len(waiting), SHARE_TRIES) if every > 0 else 0
    share.clear()
    share.update({"t": now, "given": min(given, SHARE_TRIES * max(every, 1)),
                  "fresh": [v["run"] for v in waiting],
                  "passed": sorted(passed & {v["run"] for v in waiting})})
    if not places:
        return [], 0
    return [v["run"] for v in waiting[:places + SHARE_TRIES]], places


def plan(share: dict, cfg: dict, now: float | None = None) -> tuple[list[str], dict]:
    """The tick's run order and its share offer (``{"runs", "places"}``). A
    run whose state cannot be read keeps the old answer; a plan that cannot
    be made at all falls back to ``wave.runs_oldest_first`` with no share --
    the tick's other work never depends on this module."""
    step, every = knobs(cfg)
    none = {"runs": [], "places": 0}
    if step <= 0 and every <= 0:
        return wave.runs_oldest_first(), none
    now = time.time() if now is None else now
    try:
        views = []
        for run in wave.runs():
            try:
                views.append(view(run))
            except (OSError, wave.WaveError):
                views.append({"run": run, "priority": 0, "began": math.inf,
                              "starts": [], "fresh": False, "idle_since": None})
        runs, places = share_step(share, views, now, every)
        return order(views, now, step), {"runs": runs, "places": places}
    except Exception:  # noqa: BLE001 -- the old order, never a dead tick
        # A record this module cannot read (a torn or hand-edited store) is
        # rebuilt from the next tick on, so one bad write does not turn the
        # share off for good.
        share.clear()
        return wave.runs_oldest_first(), none


def give(offer: dict, live: list, cfg: dict, share: dict | None = None) -> list[dict]:
    """Give the offer's places, one per waiting run, in the offer's order.
    Each try is ``startable.start_or_why_not(share=True)``: the cheap filter
    first, then the one start path, one member. ``live`` is the tick's list,
    so a place taken here is a place the run loop sees as taken. A run that
    could not take its place is noted in ``share["passed"]`` and offered
    after the others from then on."""
    out: list[dict] = []
    left = int(offer.get("places") or 0)
    for run in offer.get("runs") or []:
        if left <= 0:
            break
        rep: dict = {"run": run}
        try:
            state = wave.load_state(run)
            tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
            rep.update(startable.start_or_why_not(run, tasks, state, live, cfg, share=True))
        except (OSError, ValueError, wave.WaveError, subprocess.CalledProcessError) as exc:
            rep["start_error"] = str(exc)[:300]
        out.append(rep)
        if rep.get("started"):
            left -= 1
        elif share is not None:
            share["passed"] = sorted(set(share.get("passed") or []) | {run})
    return out
