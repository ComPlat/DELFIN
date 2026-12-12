"""Whether a run's start could start anything right now -- the cheap question.

The tick calls ``wave.start`` for every driven run with a waiting task, every
pass. That call is the whole start: task validation, ``git rev-parse --git-dir``
and the deny-pattern ``ls-tree`` on the start's base, the task list merge and
write -- and then, when nothing could be launched, it picks nothing. The
operator measured one pass at ~126 s, ~97 s of it in those attempts (2026-12-08).

This module answers the question those attempts were re-asking, from state the
tick has already read: "is there a waiting task this run could launch, within
the limits that apply now?" It is a filter, not a second start and not a second
set of rules -- every question is either the product's own function
(:func:`~delfin.agent.swarm.wave.ended`,
:func:`~delfin.agent.swarm.capacity.room`, ``autoscale.live_cap``,
``daily_quota.can_start``) or names, in :func:`why_not`, the ``wave.start`` line
it stands for.

WHY IT ASKS ``wave.ended`` AND NOT ``wave.ready``: ``ready`` is the product's
rule, but it also OBSERVES (``moved_dependencies`` -> ``branch_moved_by_another``
: two ``git`` subprocesses and the member's HEAD log per dependency), and that
observation is a side effect: it never changes ``ready``'s answer. A filter that
called it for every waiting task of every run paid MORE git than the start it
was trying to avoid (measured on a 12-run copy: 84 ``git`` calls, 0.68 s of a
0.82 s pass). The cheap half is enough for the only case this filter may skip:

* a waiting task with no ``after`` at all -- ``ready`` is True, no git needed;
* a waiting task with an ``after`` ref that ``wave.ended`` says ended -- then
  the start is worth paying for anyway (it is the one that may launch), so the
  filter says yes and lets it ask ``ready`` and observe;
* nothing ended anywhere -- ``ready`` could not be True for any task (all-ended
  is False, and ``after_min`` counts only ended refs), so no start could launch
  anything. This module returns that answer.

So the git cost of the observation is paid exactly when a start could launch a
member, never per waiting task.

Why no remembered verdict: the operator's package asks for backoff "until
something that could change the answer changes". The answer IS the inputs --
live members, their providers and models, the host's load, the caps, and the
dependencies' ended-ness -- and they are read from one walk of the root per
pass. A remembered verdict would need a fresher clock than the tick has (member
logs and ``/proc`` do not move on the tick's seam), so it would skip attempts
that WOULD have started.

WHAT IS NOT ASKED HERE, and why -- each measures the start itself, so a "no"
would be a claim this module cannot make:

* the login-node refusal (``_refuse_on_a_login_node``): one function call.
* the harness refresh (``refresh_harness``): one git call that ALSO moves the
  checkout a member runs from; skipped only while members are live, so the
  first start of a pass must keep doing it.
* the deny-pattern ``ls-tree`` (``denied_tracked_files``): a refusal, not a
  "nothing to start". Letting the start refuse keeps its own message the thing
  a person reads.

A "yes" therefore means "worth paying for the start", never "a member will
start": the start still decides, with its own rules and its own messages.
"""
from __future__ import annotations

from . import capacity, wave


def _could_start(task: dict) -> bool:
    """Whether ``wave.start``'s pick could launch this task, by the cheap half
    of ``wave.ready``: no dependency, or one that ``wave.ended`` says ended.

    Conservative in one direction only: it says True whenever ``ready`` MIGHT
    be True (an ``after_min`` rule needs an ended ref, and this is exactly that
    condition), so a task it says yes to still gets ``ready``'s own answer from
    the start.
    """
    refs = task.get("after") or []
    if not refs:
        return True
    return any(wave.ended(r) for r in refs)


def _members_by_provider(live: list[dict]) -> dict:
    out: dict = {}
    for m in live:
        p = str(m.get("provider") or "")
        out[p] = out.get(p, 0) + 1
    return out


def start_or_why_not(run: str, tasks: list[dict], state: dict, live: list,
                     cfg: dict) -> dict:
    """The pass's start step for one run, as the report it wrote.

    ``{}`` when the run has no waiting task; ``{"started": [...]}`` when the
    start was worth paying for; ``{"start_deferred": why}`` when it was not. A
    place taken here is appended to ``live`` (the caller's list, read once a
    pass), so the next run is answered against the swarm as it now is.
    """
    waiting = [t for t in tasks if t["id"] not in state["agents"]]
    if not waiting:
        return {}
    why = why_not(tasks, state["agents"], live, cfg)
    if why:
        # Said, never dropped: a run held back is readable in the pass report.
        return {"start_deferred": why}
    out = {"started": wave.start(run, tasks, state.get("repo") or ".",
                                 wait=False)["started"]}
    live.extend(m for m in wave.live_members()
                if (m["run"], m["id"]) not in {(x["run"], x["id"]) for x in live})
    return out


def why_not(tasks: list[dict], agents: dict, live: list[dict], cfg: dict) -> str:
    """Why ``wave.start`` for this run would launch nothing, or ``""`` when it
    could (and is therefore worth its cost).

    ``live`` is every live member of every run (``wave.live_members()``, read
    once a pass by the caller); ``agents`` this run's own state entries.
    """
    waiting = [t for t in tasks if isinstance(t, dict) and t.get("id") not in agents]
    if not waiting:
        return "no task is waiting"
    if not any(_could_start(t) for t in waiting):
        return (f"{len(waiting)} task(s) waiting, none ready: no dependency of "
                f"any of them has ended")
    # -- the caps ``wave.start``'s pick loop applies ------------------------
    #
    # ``start`` picks inside ONE turn of its loop with
    # ``len(running) < parallel and (not max_live or len(everyone) < max_live)``
    # and then, per task, the provider's cap, its model's room, its hold.
    parallel = int(cfg.get("max_parallel") or 4)
    from . import autoscale
    max_live = autoscale.live_cap(cfg)
    running = sum(1 for a in agents.values() if wave.member_alive(a))
    if running >= parallel:
        return f"this run has {running} member(s) live, its limit is {parallel}"
    if max_live and len(live) >= max_live:
        return f"{len(live)} member(s) live across the swarm, the cap is {max_live}"
    have_room, why_room = wave._room(cfg)
    if not have_room:
        return f"the host has no room: {why_room}"
    # A queued resume claims the next free place of ITS provider, and
    # ``start`` filters those tasks out of its queue (``_queue_providers``).
    from_resume = wave._queue_providers()
    caps = {str(k): int(v) for k, v in (cfg.get("provider_caps") or {}).items()}
    by_provider = _members_by_provider(live)
    for t in waiting:
        if not _could_start(t):
            continue
        provider = str(t.get("provider") or "")
        if provider in from_resume:
            continue
        if by_provider.get(provider, 0) >= caps.get(provider, 10 ** 6):
            continue
        model = str(t.get("model") or "")
        if wave.held_by_mass_failure(model):
            continue
        if model and not capacity.room(model, live, cfg, provider):
            # Full on its own model and on every sibling of it: ``start``
            # passes this task over and tries the next one.
            continue
        try:
            from ..daily_quota import can_start as _quota
            if not _quota(provider)[0]:
                continue
        except Exception:
            pass                            # ``start`` answers the same (True)
        return ""                           # one task could be launched
    return (f"{len(waiting)} task(s) waiting, none could start: the caps, a "
            f"model hold, a daily quota or a queued resume refuses every one")
