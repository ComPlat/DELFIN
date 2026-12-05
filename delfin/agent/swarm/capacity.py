"""How many members each MODEL may run, decided from what its members measured.

An endpoint limit is per key *and* per model: on 2026-12-04 one model's
deployment refused 20-24 % of its calls and 27 members gave up after seven
retries while two other models on the same key sat at 0 %, and the swarm's
size was one number for all of them. A swarm-wide allowance cannot say that.
Neither can a stall count: the refusals were ``RateLimitError``s, the streams
kept their bytes moving, and nothing stalled.

So this module decides per model, from what the members themselves leave on
disk:

  * ``stall`` and ``slow`` -- from the members' turn records
    (``turn_metrics``), the same evidence ``autoscale`` reads, through the
    same two functions (``autoscale.member_records`` / ``kind_of``): a second
    copy of that rule would drift from the first;
  * ``rate_limit`` -- a turn whose error says 429 / rate limit, per model;
  * ``give-up`` -- a member log's ``retrying N/N``: the last retry was
    issued, so the next refusal ends the turn (``friction`` classifies it);
  * ``calls`` and ``finals`` -- the work done, so a raise can be judged by
    whether it PAID (``calls + 20 * finals``, the score the operator's own
    script used) rather than by whether it felt healthy.

The three measured rules, each from a defect on 2026-12-04:

1. **A saturated model's cap falls, a binding one does not fall again.** A
   refused-call share above ``rl_bad``, a stall of a third of the live
   members, or ``giveup_bad`` give-ups lower the model's cap to live minus one
   step -- but only while the cap is ABOVE the live count. The first attempt
   lowered every round while the cap was already binding and took the
   allowance from 100 to 4 under 40 running members.
2. **A raise is kept only when it pays.** Below ``rl_good`` refused calls and
   otherwise clean, the cap rises one step, on trial: ``trial_intervals``
   later its score is compared with the intervals before it, and a gain below
   ``pay`` restores the old cap and holds raises for ``hold_s``.
3. **Starts move to an idle sibling.** One model saturated while siblings
   answered cleanly. ``wave.start`` reads :func:`cap_of` and, at the cap,
   starts the queued task on a sibling named in ``agent.swarm.model_siblings``
   -- never a model id hard-coded here.

The person's ``agent.swarm.model_caps`` is the hard bound; a decided cap is
kept in ``<root>/.capacity.json`` and can only lower it, never raise past it.
Off by default (``agent.swarm.capacity`` unset): no decision is taken and the
settings decide exactly as before. Each decision is one row in
``<root>/capacity.jsonl`` and ``delfin-agent swarm wave capacity`` prints the
current picture per model.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

from . import wave

#: What a bare ``agent.swarm.capacity: {}`` means. The thresholds are the
#: numbers the operator's script used after the 2026-12-04 measurements:
#: above 12.5 % refused calls the model is the limit, below 8 % it is healthy,
#: and a raise must pay 1.1x to stay.
_DEFAULTS = {
    "min": 1,
    "max": 100,
    "interval_s": 300.0,
    "slow_s": 120.0,
    # A rate-limit share counts only once there are calls to divide by: one
    # 429 in five calls is not 20 % of a workload.
    "min_calls": 50,
    "rl_bad": 0.125,
    "rl_good": 0.08,
    # Give-ups with the last retry issued, in one interval, on one model.
    "giveup_bad": 3,
    # A raise must improve the work done by this factor to stay.
    "pay": 1.1,
    # How many intervals a raise is judged over, and how long a raise that did
    # not pay is held off.
    "trial_intervals": 2,
    "hold_s": 7200.0,
}

#: A step up or down: smaller below 24 live, as ``autoscale`` steps.
_SMALL_STEP = 4
_BIG_STEP = 8
_BIG_FROM = 24

#: How many per-model rows the verb displays. The count printed beside them is
#: over every model with capacity state, so a report cannot quietly stop at the
#: display cap.
SHOWN = 8


def _now() -> float:
    """This decision's idea of now. One seam, as ``guard._now`` is."""
    return time.time()


def config(cfg: dict | None = None) -> dict | None:
    """The capacity settings, or ``None`` when the decision is off.

    Off is the shipped state: ``agent.swarm.capacity`` is ``None`` (the key is
    declared in ``wave.settings()`` so a person can see it), no caps are
    decided from evidence, and ``agent.swarm.model_caps`` alone decides -- the
    same shape ``autoscale`` has, and for the same reason.
    """
    own = (cfg if cfg is not None else wave.settings()).get("capacity")
    if not isinstance(own, dict):
        return None
    out = dict(_DEFAULTS)
    for key in _DEFAULTS:
        if own.get(key) is not None:
            out[key] = own[key]
    out["min"] = max(1, int(out["min"]))
    out["max"] = max(out["min"], int(out["max"]))
    out["interval_s"] = max(10.0, float(out["interval_s"]))
    out["slow_s"] = max(1.0, float(out["slow_s"]))
    out["min_calls"] = max(1, int(out["min_calls"]))
    out["trial_intervals"] = max(1, int(out["trial_intervals"]))
    return out


# -- the person's caps, and the siblings a full model may hand a start to --------

def person_caps(cfg: dict | None = None) -> dict:
    """``agent.swarm.model_caps``: the hard bound per model, read as written.

    A value that is not a whole number is dropped rather than read as 0: a
    typo must not stop every start of that model.
    """
    cfg = cfg if cfg is not None else wave.settings()
    out = {}
    for name, value in (cfg.get("model_caps") or {}).items():
        try:
            n = int(value)
        except (TypeError, ValueError):
            continue
        if n >= 0:
            out[str(name)] = n
    return out


def siblings(model: str, cfg: dict | None = None) -> list[str]:
    """The other deployments of ``model``'s family, named in settings.

    ``agent.swarm.model_siblings`` maps a model to the model ids that serve
    the same thing on another deployment, e.g. two deployments of one model
    behind different ids. The relation is read both ways -- a model named as
    another's sibling may hand a start back -- and never includes the model
    itself. Nothing is inferred from a name: which ids are interchangeable is
    a person's statement, because a guess would move work to a model nobody
    chose.
    """
    cfg = cfg if cfg is not None else wave.settings()
    table = cfg.get("model_siblings") or {}
    if not isinstance(table, dict):
        return []
    out: list[str] = []
    for name, others in table.items():
        if not isinstance(others, (list, tuple)):
            continue
        own = str(name)
        pool = {str(o) for o in others if str(o)}
        if own == model:
            out += sorted(pool)
        elif model in pool:
            out.append(own)
    return [m for m in dict.fromkeys(out) if m and m != model]


# -- where the decided caps live ----------------------------------------------------

def _state_file() -> Path:
    return wave.root() / ".capacity.json"


def audit_path() -> Path:
    """One row per decision, append-only."""
    return wave.root() / "capacity.jsonl"


def _load() -> dict:
    try:
        got = json.loads(_state_file().read_text())
        return got if isinstance(got, dict) else {}
    except (OSError, ValueError):
        return {}


def _save(st: dict) -> None:
    p = _state_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(st))
    os.replace(tmp, p)


def _append(row: dict) -> None:
    p = audit_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a") as fh:
        fh.write(json.dumps(row, default=str) + "\n")


def decided(model: str, cfg: dict | None = None) -> int | None:
    """The cap the last decision set for ``model``, clamped to the settings.

    ``None`` means no decision covers this model -- the person's cap, or no
    cap at all, decides. A stored value is clamped to ``[min, max]`` every
    time it is read, so a person who lowers ``max`` sees it applied at once
    and a corrupt value never reads as "no limit".
    """
    got = ((_load().get("models") or {}).get(str(model)) or {}).get("cap")
    try:
        got = int(got) if got is not None else None
    except (TypeError, ValueError):
        return None
    if got is None:
        return None
    auto = config(cfg)
    if auto is None:
        return max(1, got)
    return max(int(auto["min"]), min(got, int(auto["max"])))


def cap_of(model: str, cfg: dict | None = None) -> int | None:
    """The cap that binds ``model`` at a member start, or ``None`` for none.

    The smaller of the person's ``model_caps`` entry and the decided cap: a
    decision may lower the person's bound and never raise past it.
    """
    cfg = cfg if cfg is not None else wave.settings()
    person = person_caps(cfg).get(str(model))
    dec = decided(model, cfg)
    if person is None:
        return dec
    if dec is None:
        return person
    return min(person, dec)


def room(model: str, live: list[dict], cfg: dict | None = None) -> str:
    """The model a task asking for ``model`` should actually start on: itself
    when it has room, a sibling that has room, or "" when neither does.

    This is the rule the 2026-12-04 measurement asked for. One model's
    deployment saturated while its siblings answered cleanly, and every task
    queued for the saturated model waited although another deployment of the
    same model had room. The sibling is the one with the most free places, so
    two full models do not both pile onto one idle deployment.

    A model with no cap has room by definition. A model at its cap whose
    siblings all have none keeps queueing -- a start that cannot go anywhere
    is not moved to a model nobody chose.
    """
    cfg = cfg if cfg is not None else wave.settings()
    model = str(model or "")
    if not model:
        return ""
    live = list(live or [])

    def free(name: str) -> int | None:
        cap = cap_of(name, cfg)
        if cap is None:
            return None                    # unbounded: room for anything
        return cap - sum(1 for m in live if m.get("model") == name)

    here = free(model)
    if here is None or here > 0:
        return model
    best, best_free = "", 0
    for other in siblings(model, cfg):
        got = free(other)
        if got is not None and got > best_free:
            best, best_free = other, got
    return best


# -- what the members measured, per model -------------------------------------------

def _index() -> dict:
    """``{(run, member): {"provider", "model"}}`` over every run's state.

    The turn records name the run and the member they served and carry the
    model they asked for; the state is what says which model that member was
    STARTED with, so a record with no model of its own still resolves.
    """
    out: dict = {}
    for run in wave.runs():
        for tid, a in (wave.load_state(run).get("agents") or {}).items():
            task = a.get("task") if isinstance(a.get("task"), dict) else {}
            out[(run, tid)] = {"provider": str(task.get("provider") or ""),
                               "model": str(task.get("model") or "")}
    return out


def _finals(since: float, until: float, index: dict) -> dict:
    """Members that ENDED ``done`` in the window, per model.

    An ending is what ``wave.observe`` records: an ``ended`` event with its
    ``stop_reason``. A stop by a person, an endpoint failure or a run out of
    time is not work done, so only ``done`` counts -- the score a raise is
    judged by must not be inflated by members that ended because nothing
    answered.
    """
    out: dict = {}
    for run in wave.runs():
        try:
            lines = (wave.run_dir(run) / "events.jsonl").read_text(
                errors="replace").splitlines()
        except OSError:
            continue
        for line in lines:
            line = line.strip()
            if not line:
                continue
            try:
                e = json.loads(line)
            except ValueError:
                continue
            if not isinstance(e, dict) or e.get("kind") != "ended":
                continue
            if str(e.get("stop_reason") or "") != "done":
                continue
            try:
                t = float(e.get("t") or 0)
            except (TypeError, ValueError):
                continue
            if not (since < t <= until):
                continue
            who = index.get((run, str(e.get("id") or "")), {})
            model = str(who.get("model") or "")
            if model:
                out[model] = out.get(model, 0) + 1
    return out


def _giveups(since: float, until: float) -> dict:
    """Member give-ups (``retrying N/N``) in the window, per model.

    Read from the friction ledger, which the tick fills from the members' own
    logs and which names the model each record belonged to. ``decide`` sweeps
    before it reads, so the count is this interval's. A row with no ``t`` was
    written before the ledger carried one and is not counted: a count over an
    unknown window is not a measurement.
    """
    try:
        from . import friction
        rows = friction.read_ledger()
    except Exception:
        return {}
    out: dict = {}
    for r in rows:
        if str(r.get("kind") or "") != "giveup":
            continue
        try:
            t = float(r.get("t"))
        except (TypeError, ValueError):
            continue
        if not (since < t <= until):
            continue
        model = str(r.get("model") or "")
        if model:
            out[model] = out.get(model, 0) + 1
    return out


def score(r: dict) -> float:
    """The work done in one interval: ``calls + 20 * finals``.

    Not bytes: the log size swings with what a tool printed and measured
    noise. Not calls alone either -- a member that finishes a piece of work
    and ends is worth more to the wave than one that is still turning.
    """
    try:
        return float(r.get("calls") or 0) + 20.0 * float(r.get("finals") or 0)
    except (TypeError, ValueError):
        return 0.0


def measure(since: float, until: float, live: list[dict] | None = None,
            cfg: dict | None = None) -> dict:
    """``{model: {...}}``: what every model's members measured in the window.

    ``calls`` counts the tool calls the model made (a turn record's
    ``tool_calls``). A model with no evidence in the window is absent; a model
    live with no evidence is present with zeros -- the two are different
    statements, and the second is what a stalled member looks like.
    """
    from . import autoscale
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg) or dict(_DEFAULTS)
    live = wave.live_members() if live is None else list(live)
    index = _index()
    rows: dict = {}

    def row(model: str) -> dict:
        return rows.setdefault(model, {"live": 0, "calls": 0, "stalls": 0,
                                       "slow": 0, "rate_limits": 0,
                                       "giveups": 0, "finals": 0})

    for m in live:
        model = str(m.get("model") or "")
        if model:
            row(model)["live"] += 1
    # A model with a cap and no member running gets a row of zeros as well:
    # an idle model's cap is still its cap, and a decision that dropped it
    # would silently forget the bound a person set the moment its last member
    # ended (2026-12-04: the siblings sat idle while their sibling saturated).
    for name in set(person_caps(cfg)) | set((_load().get("models") or {})):
        if str(name):
            row(str(name))
    slow_ms = float(auto["slow_s"]) * 1000.0
    for e in autoscale.member_records(since, until):
        who = index.get((str(e.get("workflow_id") or ""),
                         str(e.get("subagent_name") or "")), {})
        model = str(e.get("model") or who.get("model") or "")
        if not model:
            continue
        r = row(model)
        try:
            r["calls"] += int(e.get("tool_calls") or 0)
        except (TypeError, ValueError):
            pass
        kind = autoscale.kind_of(e, slow_ms)
        if kind == "stall":
            r["stalls"] += 1
        elif kind == "slow":
            r["slow"] += 1
        elif kind == "rate_limit":
            r["rate_limits"] += 1
    for model, n in _giveups(since, until).items():
        row(model)["giveups"] += n
    for model, n in _finals(since, until, index).items():
        row(model)["finals"] += n
    for model, r in rows.items():
        r["score"] = score(r)
        r["rl_share"] = round(r["rate_limits"] / r["calls"], 4) if r["calls"] else 0.0
        r["cap"] = cap_of(model, cfg)
        r["siblings"] = siblings(model, cfg)
    return rows


# -- the decision -------------------------------------------------------------------

def _step(n: int) -> int:
    return _BIG_STEP if n >= _BIG_FROM else _SMALL_STEP


def _bad(r: dict, auto: dict) -> str:
    """Why this model's interval was bad, or "" when it was not.

    ``stalls`` of a third of the live members, a refused share above
    ``rl_bad`` (once there are ``min_calls`` calls to divide by), or
    ``giveup_bad`` give-ups. A model with no calls and no live members is not
    judged: silence about a model nobody ran is not evidence about it.
    """
    live = int(r.get("live") or 0)
    if not live and not int(r.get("calls") or 0):
        return ""
    if live and r["stalls"] >= max(2, live // 3):
        return f"{r['stalls']} stall(s) over {live} live"
    if r["calls"] >= int(auto["min_calls"]) and r["rl_share"] > float(auto["rl_bad"]):
        return f"{r['rl_share']:.1%} of {r['calls']} calls refused"
    if r["giveups"] >= int(auto["giveup_bad"]):
        return f"{r['giveups']} member(s) gave up after the last retry"
    return ""


def _healthy(r: dict, auto: dict) -> bool:
    """Whether an interval is clean enough that a raise may be tried."""
    live = int(r.get("live") or 0)
    if not live or not int(r.get("calls") or 0):
        return False
    if r["stalls"] or r["giveups"]:
        return False
    return r["rl_share"] < float(auto["rl_good"])


def decide(*, live: list[dict] | None = None, now: float | None = None,
           cfg: dict | None = None) -> dict:
    """One pass: measure every model, then lower, raise or hold each.

    Called once per tick by the guard, next to the swarm-wide decision and
    from the same evidence. Returns the row it appended, so the tick's answer
    carries the numbers that produced it.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    if auto is None:
        return {"decision": "off"}
    now = _now() if now is None else float(now)
    every = float(auto["interval_s"])
    st = _load()
    last = float(st.get("at") or 0)
    if last and now - last < every:
        return {"decision": "waiting", "next_in_s": round(every - (now - last), 1)}
    since = last if last else now - every
    # The give-up count comes from the friction ledger, and the sweep is what
    # fills it. Run it here so the bytes a member wrote since the last decision
    # are in the ledger THIS interval reads, not the next one's.
    try:
        from . import friction
        friction.sweep()
    except Exception:
        pass
    live = wave.live_members() if live is None else list(live)
    rows = measure(since, now, live, cfg)
    lo, top = int(auto["min"]), int(auto["max"])
    models = st.get("models") if isinstance(st.get("models"), dict) else {}
    held_until = float(st.get("hold_until") or 0)
    trial = st.get("trial") if isinstance(st.get("trial"), dict) else None
    # The trial is judged BEFORE this interval's decision, on this interval's
    # score: an increase is measured by what it produced, never by the
    # intention behind it.
    trial_note = ""
    if trial:
        m = str(trial.get("model") or "")
        r = rows.get(m)
        judged = not trial.get("bad")
        if r is not None and _bad(r, auto):
            judged = False
            trial["bad"] = _bad(r, auto)
        if judged:
            trial.setdefault("after", []).append(score(r or {}))
        if len(trial.get("after") or []) >= int(auto["trial_intervals"]) or trial.get("bad"):
            base = float(trial.get("base") or 0)
            got = trial.get("after") or [0.0]
            gain = (sum(got) / len(got)) / base if base else 0.0
            slot = models.setdefault(m, {})
            # A judged raise leaves a fresh streak behind: the next raise has
            # to earn its own two clean intervals, as the operator's rule did
            # (``good = 0`` beside every ``trial = None``). Without it the
            # continuation of the same streak raised again on the next
            # interval, so one pay judged 8 -> 12 -> 16 with nothing measured
            # for the second step.
            slot["clean"] = 0
            if gain < float(auto["pay"]):
                slot["cap"] = trial.get("from")
                held_until = now + float(auto["hold_s"])
                trial_note = (f"raise {trial.get('from')}->{trial.get('to')} gained "
                              f"x{gain:.2f} (<{auto['pay']}), back to {trial.get('from')}")
            else:
                trial_note = f"raise {trial.get('from')}->{trial.get('to')} paid: x{gain:.2f}"
            trial = None
    decided_rows: list[dict] = []
    for model in sorted(rows):
        r = rows[model]
        slot = models.setdefault(model, {})
        hist = [float(x) for x in (slot.get("hist") or [])][-6:]
        cap = slot.get("cap")
        if cap is None:
            cap = cap_of(model, cfg)
        if cap is None:
            cap = top
        cap = max(lo, min(int(cap), top))
        why = _bad(r, auto)
        live_n = int(r.get("live") or 0)
        action = "hold"
        if why:
            if cap > live_n:
                new = max(lo, live_n - _step(live_n))
                if new < cap:
                    slot["cap"] = new
                    action = "down"
                    why = f"{why}; cap {cap} -> {new} (live {live_n})"
                else:
                    why = f"{why}; cap {cap} already binds (live {live_n}); waiting"
            else:
                # A cap at or under the live count is binding: lowering it
                # again while nothing has ended is the 100 -> 4 defect.
                why = f"{why}; cap {cap} already binds (live {live_n}); waiting"
            slot["clean"] = 0
            if trial and trial.get("model") == model:
                trial = None
        elif _healthy(r, auto):
            # While a raise on this model is on trial the streak does not
            # run: the trial is the pending decision, and counting clean
            # intervals under it would queue a second raise nobody measured.
            on_trial = bool(trial and trial.get("model") == model)
            clean = 0 if on_trial else int(slot.get("clean") or 0) + 1
            slot["clean"] = clean
            if (clean >= 2 and cap < top and not held_until > now and not on_trial):
                to = min(top, cap + _step(cap))
                base_hist = hist[-2:] or [score(r)]
                trial = {"model": model, "from": cap, "to": to,
                         "base": sum(base_hist) / len(base_hist), "after": []}
                slot["cap"] = to
                action = "up"
                why = f"two clean intervals: +{to - cap} to {to} (ceiling {top})"
                slot["clean"] = 0
            else:
                why = f"healthy ({clean}); cap {cap}"
        else:
            slot["clean"] = 0
            why = f"not bad, not clean; cap {cap}"
        slot["hist"] = (hist + [score(r)])[-6:]
        slot["last"] = why
        decided_rows.append({"model": model, "action": action, "cap": slot.get("cap", cap),
                             "cap_before": cap, "live": live_n,
                             "rl_share": r["rl_share"], "calls": r["calls"],
                             "stalls": r["stalls"], "giveups": r["giveups"],
                             "finals": r["finals"], "what": why})
    row = {"t": round(now, 1), "decision": "decide", "interval_s": every,
           "live": len(live), "models": decided_rows,
           "rate_limits": sum(r["rate_limits"] for r in rows.values()),
           "giveups": sum(r["giveups"] for r in rows.values())}
    if trial_note:
        row["trial"] = trial_note
    _append(row)
    _save({"at": now, "models": models, "trial": trial,
           "hold_until": held_until, "last": row})
    return dict(row)


# -- what a person can see ----------------------------------------------------------

def view(cfg: dict | None = None) -> dict:
    """The per-model picture: live, cap, refused share, give-ups, last decision.

    ``models`` is EVERY model with capacity state (a cap someone set, a cap a
    decision set, or a member running now), not the few ``SHOWN`` prints: the
    count beside the table is the population, so a reader can see that the
    display stopped short of it. ``decisions`` counts every row in the audit
    file for the same reason.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    st = _load()
    state = st.get("models") if isinstance(st.get("models"), dict) else {}
    live: dict = {}
    for m in wave.live_members():
        model = str(m.get("model") or "")
        if model:
            live[model] = live.get(model, 0) + 1
    names = set(state) | set(live) | set(person_caps(cfg))
    rows = []
    for model in sorted(names):
        slot = state.get(model) or {}
        rows.append({"model": model, "live": live.get(model, 0),
                     "cap": cap_of(model, cfg),
                     "person_cap": person_caps(cfg).get(model),
                     "siblings": siblings(model, cfg),
                     "last": slot.get("last") or ""})
    try:
        lines = audit_path().read_text(errors="replace").splitlines()
    except OSError:
        lines = []
    decisions = 0
    last: dict = {}
    for line in lines:
        line = line.strip()
        if not line:
            continue
        try:
            got = json.loads(line)
        except ValueError:
            continue
        if isinstance(got, dict):
            decisions += 1
            last = got
    # The last decision's per-model numbers are what a reader actually wants:
    # the cap on its own says nothing about why it is that number.
    for r in rows:
        for d in last.get("models") or []:
            if isinstance(d, dict) and d.get("model") == r["model"]:
                r["rl_share"] = d.get("rl_share")
                r["giveups"] = d.get("giveups")
                r["calls"] = d.get("calls")
                r["last"] = d.get("what") or r["last"]
    return {"enabled": auto is not None, "min": (auto or {}).get("min"),
            "max": (auto or {}).get("max"),
            "interval_s": (auto or {}).get("interval_s"),
            "decisions": decisions, "models_total": len(rows),
            "models": rows, "shown": SHOWN,
            "last": st.get("last") or last}
