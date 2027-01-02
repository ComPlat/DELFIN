"""The swarm's size, decided from what its members measured.

The number of live members is a person's setting today: ``max_live`` across
all runs, ``max_parallel`` within one, ``provider_caps`` per endpoint. A host
with 384 cores, a provider that answers in a second when it is healthy and
does not answer at all when it is not -- one hand-set number cannot be right
for both, and the person setting it has no evidence to set it with.

What the members DO have is evidence, and it is already on disk: every turn
and every request writes a record (``delfin/agent/turn_metrics.py``) with its
time to the first token, its wall time and its error, attributed to the run
and the member it served. That is the signal. A one-word probe is not: probes
to the same endpoint answered in 0.5-1.1 s while the members' real requests
hung past 600 s ("No byte from the endpoint in 600 s"), because a probe asks a
cheap question and the members ask expensive ones.

So the tick asks the members, once per ``interval_s``:

  * stalls -- a turn whose first token never arrived within ``slow_s``, OR a
    request the endpoint cut before the model started (a ``no_first_byte`` row
    in the friction ledger) and that the client then retried. Both are the
    endpoint not answering; the second leaves no turn record because the turn
    survived, so reading turn records alone read 0 on it. Which ledger rows
    count is ``capacity.stall_witnesses``' decision, shared with the per-model
    report so the size and the report cannot disagree about one member;
    A turn record's clock starts before the LOCAL endpoint gate
    (``delfin.agent.endpoint_gate``): a member queued for a slot of our own
    wrote the same token-less turn as one whose endpoint never answered. A
    member the friction ledger shows waiting for a local slot in the window
    (:func:`gate_witnesses`) is therefore counted as a ``slot_wait``, not a
    stall, unless an endpoint witness names it too -- a request record (its
    clock starts after the slot) or a ``no_first_byte`` row. Slot waits and
    the 429s a member retried through are counted and reported in every
    decision row; they never step the size down. A slot timeout, or a third
    of the live members waiting for slots, holds growth: the gate is full,
    and more members would only queue behind it;
  * slow answers -- a turn whose FIRST TOKEN took ``slow_s`` or more. The
    whole turn's wall time is not the signal: it counts the member's own
    tool rounds, so a busy member on a healthy endpoint always exceeds it.
  * rate limits -- a turn or request whose error is a 429 / rate limit.

An interval is judged by SHARES, each signal over its own unit, not by
whether any one record was bad: an endpoint serving 40 members cuts one or two
requests in almost every interval while answering hundreds, and a rule that
let one such cut veto growth held the size at its floor indefinitely.

  * stalls over MEMBERS -- a stall is counted once per member, so it is
    divided by the members (``max(live, members seen)``), the unit
    ``capacity`` judges stalls in;
  * slow answers over ANSWERS -- request records, plus the turn records of a
    member that wrote no request record (a turn row repeats its first
    request's time to first token, so counting both counted one slow answer
    twice).

Each provider is judged on its own evidence and the WORST provider decides: a
healthy endpoint's hundreds of records must not dilute a dead one's. At or
under ``stall_share_max`` (default 10 %) a provider is clean; above twice
that, or with a third of its members stalled (:func:`stalls_are_bad`, the
bound ``capacity`` uses), it is bad and the size takes one step down at once;
in between it holds and resets the clean streak. A provider with fewer than
``min_records`` records (default 20) is no sample: any stall or slow answer
there is bad, as before. A rate-limit error is bad whatever the share: it is
the endpoint saying no, not a sample of its latency. A provider with live
members and no record at all holds: silence is not health. A clean interval
with fewer than ``min_records`` records in all is not a clean interval on its
own: its records are CARRIED into the next one, and the interval that brings
the carried total to ``min_records`` counts clean -- so a small, quiet swarm
grows at the pace its evidence arrives, and never on less than
``min_records`` clean records. Anything not clean drops the carry. Two clean
intervals in a row raise the allowance by one step (+4 below 24 live, +8 at
or above). The guard's own
envelope is the ceiling's ceiling: while the host is outside it the size is
held, and the guard's stop stays authoritative over everything here.

Every decision is one row in ``<root>/autoscale.jsonl`` and the last few are
in ``wave status``, with the counts that produced them -- a person must be
able to see why the swarm is the size it is, and a size nobody can explain is
worse than the hand-set number it replaced.

Off by default (``agent.swarm.autoscale`` unset): the size is then exactly the
one a person set, and nothing in this module is consulted except
:func:`live_cap`, which then returns that number unchanged.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

from . import wave
from ..state_file import write_json_atomic

#: What a bare ``agent.swarm.autoscale: {}`` means. ``min`` is at least 1
#: because ``max_live`` uses 0 for "no limit": a decided allowance of 0 would
#: read as no limit at all, which is the opposite of what it says.
_DEFAULTS = {"min": 1, "max": 100, "interval_s": 300.0,
             # No more live members per credential than this: a provider's
             # rate limit is shared over its keys (``agent.swarm.key_pool``).
             "per_key": 8,
             # The first-token budget, and at the same time the wall time
             # past which an answer counts as slow. 120 s is the number the
             # field report names: past it a member's turn is not merely
             # thinking.
             "slow_s": 120.0,
             # The share of a provider's members that may stall (and of its
             # answers that may be slow) with the interval still clean; above
             # twice this it counts bad. 0 restores the rule that any stall
             # is bad. Tuned on the shared swarm's 2026-12 audit rows.
             "stall_share_max": 0.10,
             # Below this many records the share is not evidence: any stall
             # or slow answer then counts bad, as a single one always did,
             # and an interval this small is never counted clean.
             "min_records": 20}

#: The highest ``stall_share_max`` a setting can reach. With the down band at
#: twice the threshold, 0.25 still steps down at half the members stalled; a
#: typo such as ``5`` for 5 % lands here rather than switching the stall
#: signal off (and :func:`stalls_are_bad` binds whatever the setting says).
_SHARE_CAP = 0.25

#: How far above ``stall_share_max`` the share must lie before the interval
#: takes a step DOWN; between the two it only holds. A band, so the size does
#: not flip between up and down on a share sitting at the threshold.
_DOWN_FACTOR = 2.0

#: A step up or down: smaller below 24 live, so the swarm approaches a small
#: host's real capacity without overshooting it by a quarter.
_SMALL_STEP = 4
_BIG_STEP = 8
_BIG_FROM = 24

_RATE_LIMIT = re.compile(r"\b429\b|rate.?limit|too many requests|quota",
                         re.I)

#: How many decisions ``wave status`` shows; the count beside them is over
#: every row in the audit file.
SHOWN = 5


def _now() -> float:
    """This decision's idea of now. One seam, as ``guard._now`` is for ages."""
    return time.time()


def settings_block(cfg: dict | None, name: str, defaults: dict,
               clamps: dict) -> dict | None:
    """One ``agent.swarm`` settings block over its defaults, or ``None``.

    The ONE reader for the two sizing blocks -- ``agent.swarm.autoscale`` and
    ``agent.swarm.capacity`` -- because they were a copy of each other, and a
    copy of a clamp is a clamp that drifts: the four numbers both blocks share
    (``min``, ``max``, ``interval_s``, ``slow_s``) are clamped here, in one
    place, so a person setting either block gets the same reading.

    ``None`` means OFF, and off is the shipped state for both: the block is
    absent, or it is not a dict. A dict -- even an empty one -- turns it on,
    with ``defaults`` filled in for whatever it leaves out. A key the person
    left out or set to ``None`` takes its default; every other value is passed
    through the matching entry of ``clamps``, which raises on a value that is
    not a number rather than reading it as 0 -- a typo must not set a size.

    ``min`` is clamped before ``max`` is, and ``max`` is clamped UP to ``min``:
    a ``max`` below ``min`` is a block a person mis-typed, and reading it
    literally would decide a size below the floor.
    """
    own = (cfg if cfg is not None else wave.settings()).get(name)
    if not isinstance(own, dict):
        return None
    out = dict(defaults)
    for key in defaults:
        if own.get(key) is not None:
            out[key] = own[key]
    out["min"] = max(1, int(out["min"]))
    out["max"] = max(out["min"], int(out["max"]))
    out["interval_s"] = max(10.0, float(out["interval_s"]))
    out["slow_s"] = max(1.0, float(out["slow_s"]))
    for key, floor in clamps.items():
        out[key] = floor(out[key])
    return out


def config(cfg: dict | None = None) -> dict | None:
    """The autoscale settings, or ``None`` when it is off.

    Off is the shipped state and the default: ``agent.swarm.autoscale`` is
    absent, and then every caller behaves as if this module did not exist.
    A dict -- even an empty one -- turns it on, with the defaults above
    filled in for whatever it leaves out.
    """
    return settings_block(cfg, "autoscale", _DEFAULTS,
                      {"per_key": lambda v: max(1, int(v)),
                       "stall_share_max": lambda v: min(_SHARE_CAP, max(0.0, float(v))),
                       "min_records": lambda v: max(0, int(v))})


# -- where the decisions live ---------------------------------------------------------

def _state_file() -> Path:
    return wave.root() / ".autoscale.json"


def audit_path() -> Path:
    """The audit file: one row per decision, append-only."""
    return wave.root() / "autoscale.jsonl"


def _load() -> dict:
    try:
        got = json.loads(_state_file().read_text())
        return got if isinstance(got, dict) else {}
    except (OSError, ValueError):
        return {}


def _save(st: dict) -> None:
    write_json_atomic(_state_file(), st, ensure_ascii=True, indent=None)


def _append(row: dict) -> None:
    p = audit_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a") as fh:
        fh.write(json.dumps(row) + "\n")


def target(cfg: dict | None = None) -> int | None:
    """The allowance the last decision set, clamped to what the settings
    allow NOW, or ``None`` when autoscale is off.

    Read by :func:`live_cap` on every ``wave.start`` and on every resume
    (``wave.policy_cap``), which is what makes a decision a size and not a
    number in a file. The stored value is clamped to ``[min, ceiling]``:
    a person who lowers ``max`` to 4 while the stored allowance is 40 gets
    4, and a corrupt or out-of-range stored 0 never reads as the sentinel
    "no limit" (review 2026-12-03).
    """
    auto = config(cfg)
    if auto is None:
        return None
    got = _load().get("target")
    try:
        got = int(got) if got is not None else None
    except (TypeError, ValueError):
        return None
    if got is None:
        return None
    return max(int(auto["min"]), min(got, ceiling(cfg)))


def live_cap(cfg: dict | None = None) -> int:
    """How many members may be live at once: 0 means no limit.

    ``max_live`` (a person's number) and the decided allowance both apply,
    whichever is smaller; autoscale off returns ``max_live`` unchanged, which
    is what every caller got before this module existed.
    """
    cfg = cfg if cfg is not None else wave.settings()
    hard = int(cfg.get("max_live") or 0)
    got = target(cfg)
    if got is not None:
        hard = min(hard, got) if hard else got
    # The host's headroom (``host_headroom``), when that block is on: one
    # more limit, the smallest wins. 0 here would read "no limit", so an
    # allowance of 0 is held at 1 -- the start gate (``host_room``) is what
    # refuses every start while the headroom allows none.
    from . import host_headroom
    room = host_headroom.allowance(cfg)
    if room is not None:
        room = max(1, room)
        hard = min(hard, room) if hard else room
    return hard


# -- the members' own records ---------------------------------------------------------

def member_index(fields: tuple[str, ...] = ("provider", "key", "model")) -> dict:
    """``{(run, member): {field: value}}`` over every run's state, read once.

    The turn records say which run and member they served but not which
    credential or model that member ran on; the state does. Joined here rather
    than passed, so a member that ended during the interval still resolves.

    ``provider`` and ``model`` are what the member's TASK was started with;
    ``key`` is the credential its agent record was assigned (``wave._state``
    writes it beside ``pid``, not inside ``task``). Each field is read from the
    record that owns it: projecting every field from ``task`` silently blanked
    the credential and emptied ``by_key`` (measured 2026-12-06).

    ONE reader for every consumer: ``_tally`` needs the credential a refusal
    charged, ``capacity.measure`` needs the model a member was STARTED with, and
    both used to walk ``wave.runs()`` and ``wave.load_state`` themselves. On a
    tick that had both settings on, that join was resolved four times (measured
    2026-12-06); one walk hands the same dict to both decisions.
    """
    out: dict = {}
    for run in wave.runs():
        for tid, a in (wave.load_state(run).get("agents") or {}).items():
            task = a.get("task") if isinstance(a.get("task"), dict) else {}
            out[(run, tid)] = {
                f: str((a if f == "key" else task).get(f) or "") for f in fields}
    return out


def shared_index():
    """A once-only reader of :func:`member_index`, for one tick's decisions.

    The tick hands the SAME reader to both decisions -- the swarm-wide size and
    the per-model caps -- so a tick where both decide walks every run's state
    once. The walk happens on the first call, not when the reader is made: a
    tick where both decisions answer ``waiting`` (most ticks, since the guard
    ticks every 60 s and a decision acts once per ``interval_s``) walks it zero
    times, as it did while each decision read the join for itself.

    A walk that raises is not remembered: the exception reaches the decision
    that asked, inside that decision's own ``try``, so an unreadable state file
    costs that decision and never the tick.
    """
    memo: list = []

    def once() -> dict:
        if not memo:
            memo.append(member_index())
        return memo[0]
    return once


def resolve_index(index) -> dict:
    """The member join a caller handed down: a dict, a reader, or nothing."""
    if index is None:
        return member_index()
    return index() if callable(index) else index


def member_records(since: float, until: float, index=None) -> list[dict]:
    """Every turn/request record a swarm member wrote in ``(since, until]``.

    A member's row names the run and the member it served, and only rows
    whose ``workflow_id`` is a run in some state join the evidence -- a
    member's own rows and its delegations' (``attribution.with_subagent``
    keeps the run and names the child type, and a 429 from a member's
    ``explore`` child is the swarm's load on the same key). ``subagent_name``
    alone is not the test: ordinary sessions' sub-agents set it too
    (``subagents.py``) with no run, and a side session's 429 must not
    shrink the swarm (review 2026-12-03). The tick shares this home with
    those sessions; their turns say nothing about the swarm's capacity.

    A file not written since ``since`` cannot hold a row from the window, so
    the scan is over recently touched files only -- this runs once per
    ``interval_s``, but a year of sessions is still a lot of files to open.

    Each row carries ``_member``, the member it is evidence about
    (:func:`member_of`): a delegation's row names its CHILD (``subagent_name``
    is the child type), and only the member is the unit a stall is counted in.
    """
    from delfin.agent import turn_metrics as tm
    root = Path(getattr(tm, "_DIR"))
    # The join is read here only when the caller did not pass one: the tick
    # resolves it once for both decisions and hands the same dict down, so a
    # tick with both settings on walks every run's state once, not four times
    # (measured 2026-12-06).
    index = resolve_index(index)
    _runs = {run for run, _tid in index}
    out: list[dict] = []
    #: (run, session) -> the members whose OWN rows that session's file holds.
    sessions: dict = {}
    try:
        files = list(root.glob("*.jsonl"))
    except OSError:
        return out
    for p in files:
        try:
            if p.stat().st_mtime < since - 1.0:
                continue
        except OSError:
            continue
        try:
            lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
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
            if not isinstance(e, dict):
                continue
            run = str(e.get("workflow_id") or "")
            if run not in _runs:
                continue
            name = str(e.get("subagent_name") or "")
            if (run, name) in index:
                stem = p.name.removesuffix(".jsonl").removesuffix(".requests")
                sessions.setdefault((run, stem), set()).add(name)
            try:
                ts = float(e.get("ts") or 0)
            except (TypeError, ValueError):
                continue
            # Strictly after: a record stamped exactly at the previous
            # interval's boundary was that interval's and must not be
            # counted again in this one.
            if since < ts <= until:
                # WHICH FILE the row came from is the only reliable statement
                # of what kind it is: a request row and a turn row both carry
                # ``tool_calls``, and a request recorder that omits
                # ``finish_reason`` was indistinguishable from a turn row --
                # so a consumer that needs to tell them apart counted every
                # tool call twice (2026-12-05 review, P3). Named here, where
                # the file is known, instead of guessed from the fields.
                if p.name.endswith(".requests.jsonl"):
                    e = dict(e, _record="request")
                out.append(e)
    return [dict(e, _member=member_of(e, index, sessions)) for e in out]


def member_of(entry: dict, index: dict, sessions: dict) -> str:
    """The member a record is evidence about: its own, or its parent's.

    A member's own row names it (``subagent_name`` is the member id, from
    ``attribution.from_env``). A delegation's row names the child type
    (``attribution.child_of``) and carries the member's session as
    ``parent_session`` -- the same session that names the member's own file
    (``turn_metrics.metrics_path``) -- so it is mapped to the one member whose
    own rows that file holds. Counting the child under its own name made one
    member two stalls: its ``explore`` child's stalled turn and its own cut
    request (review of #1101, 2026-12-08).

    A child whose parent cannot be named -- no ``parent_session``, or a file
    shared by several members -- keeps its own name: it is then one unit of
    its own, which over-counts rather than drops a stall.
    """
    from delfin.agent import turn_metrics as tm
    run = str(entry.get("workflow_id") or "")
    name = str(entry.get("subagent_name") or "")
    if (run, name) in index:
        return name
    parent = str(entry.get("parent_session") or "")
    owners = sessions.get((run, tm._safe(parent))) if parent else None
    if owners and len(owners) == 1:
        return next(iter(owners))
    return name


def member_key(entry: dict) -> tuple[str, str]:
    """``(run, member)`` for a record :func:`member_records` returned.

    The one key both decisions count a stall under -- this module's
    swarm-wide size and ``capacity``'s per-model cap -- so the two cannot
    disagree about what one stalled member is.
    """
    return (str(entry.get("workflow_id") or ""),
            str(entry.get("_member") or entry.get("subagent_name") or ""))


def gate_witnesses(since: float, until: float) -> dict:
    """What the friction ledger says about the LOCAL gate in ``(since, until]``.

    ``{"slot_wait": {(run, member): n}, "slot_timeout": {...},
    "rate_limit_retry": {...}}`` -- rows per member. ``slot_wait`` and
    ``slot_timeout`` are the member's own ``waiting for a slot`` and ``Waited
    N s for a local slot`` notices: the request was queued here and the
    endpoint never saw it. ``rate_limit_retry`` is a 429 the member SURVIVED
    (``Transient API error (RateLimitError); retrying``), which leaves no
    record with an error in it. A probe's rows (``friction._SRC_REALRUN``) are
    the harness's requests, not a member's, and are left out, as in
    ``capacity.stall_witnesses``. Never raises: an unreadable ledger is {}s.
    """
    out: dict = {"slot_wait": {}, "slot_timeout": {}, "rate_limit_retry": {}}
    try:
        from . import friction
        rows = friction.read_ledger()
    except Exception:
        return out
    for r in rows:
        kind, code = str(r.get("kind") or ""), str(r.get("code") or "")
        if kind == "api_retry" and code == "RateLimitError":
            kind = "rate_limit_retry"
        if kind not in out or str(r.get("src") or "").startswith(friction._SRC_REALRUN):
            continue
        try:
            t = float(r.get("t"))
        except (TypeError, ValueError):
            continue
        if since < t <= until:
            pair = (str(r.get("run") or ""), str(r.get("id") or ""))
            out[kind][pair] = out[kind].get(pair, 0) + 1
    return out


def slot_waiters(gate: dict) -> set:
    """The members :func:`gate_witnesses` shows queued for a local slot."""
    return set(gate.get("slot_wait") or {}) | set(gate.get("slot_timeout") or {})


def kind_of(entry: dict, slow_ms: float, waited=frozenset()) -> str:
    """``"stall"``, ``"slow"``, ``"rate_limit"``, ``"slot_wait"`` or "" for one
    member record.

    ``waited`` is :func:`slot_waiters`' answer for the window: a TURN record
    that would be a stall, of a member that waited for a local gate slot, is a
    ``slot_wait`` -- the turn's clock ran while the request queued here, and
    the endpoint had not been asked. A REQUEST record stays a stall: its
    clock starts after the slot is taken (``api_client``), so a silent one is
    the endpoint's silence.

    A crash is neither: a turn that raised says nothing about how much of the
    endpoint there is, and counting it as a stall would shrink the swarm for
    a bug in the member's own code. A rate-limit error is the exception --
    it is the endpoint saying how much of itself it will give.

    ``slow`` is the FIRST TOKEN's time, not the turn's wall time: the engine
    records ``total_ms`` as the whole turn including every tool round
    (engine.py), so judging the total calls every working member slow and
    the swarm can only shrink (measured 2026-12-03: first token after 2 s,
    15 min of tool work, answer "down" 12->8).
    """
    text = str(entry.get("error") or "")
    if text.strip():
        return "rate_limit" if _RATE_LIMIT.search(text) else ""
    ttft = entry.get("ttft_ms", "missing")
    try:
        total = int(entry.get("total_ms") or 0)
    except (TypeError, ValueError):
        total = 0
    if ttft is None:
        # Present-and-None is an instrumented turn whose first token never
        # came; the turn's wall time is the only bound on that wait.
        if total < slow_ms:
            return ""
        if entry.get("_record") != "request" and member_key(entry) in waited:
            return "slot_wait"
        return "stall"
    if ttft == "missing":
        # A record written before the field existed: judged on its total,
        # the documented rule for old rows (the rule ``turn_metrics``
        # states). It cannot separate work from waiting, so it keeps the
        # conservative reading.
        return "slow" if total >= slow_ms else ""
    try:
        ttft_ms = int(ttft)
    except (TypeError, ValueError):
        return ""
    return "slow" if ttft_ms >= slow_ms else ""


def stalls_are_bad(stalls: int, members: int) -> bool:
    """Whether ``stalls`` stalled members out of ``members`` is a bad interval.

    A third of the members, and at least two: the ONE bound both sizing
    decisions apply -- ``capacity._bad`` per model, :func:`step` per provider
    -- so the swarm's size and a model's cap cannot read the same stalled
    members as healthy in one and bad in the other.
    """
    return bool(members) and stalls >= max(2, members // 3)


def _tally(entries: list[dict], index: dict, slow_ms: float,
           cut: dict, waited=frozenset()) -> tuple[dict, dict, dict, dict]:
    """Count the three signals overall, per provider and per key.

    A stall is counted once per MEMBER (:func:`member_key`), the unit
    ``capacity`` counts it in too: one member whose first token never came on
    two turns is one stall in both rows a person reads. Slow answers and
    refusals stay per record -- each is one request the endpoint answered late
    or refused.

    ``cut`` is ``capacity.stall_witnesses``' answer -- the members a
    ``no_first_byte`` ledger row makes stalled, as ``{(run, member): model}``.
    A stalled member is therefore one stall for the size as well as for the
    report, whatever the endpoint did to it: the turn records alone miss the
    request that was cut before the first token and then retried, which is the
    shape ``capacity``'s own stall rule was written for. WHICH rows count is
    decided in that ONE function; this is that window's answer
    (``capacity.stall_witnesses``, asked by :func:`step`), passed in rather than
    asked for again -- the same answer, one window. These members stay
    attributed to their own provider and key, because the endpoint that cut the
    request is the endpoint to back off from.

    The fourth value is each provider's EVIDENCE, the denominators the shares
    are taken over: ``members`` seen (a record, or a ledger stall),
    ``records``, and ``answers`` -- request records, plus the turn records of
    a member that wrote no request record. A slow answer is counted only on
    an answer, so a slow first request is one slow answer and not two (its
    turn row repeats the request's time to first token).

    ``waited`` is :func:`slot_waiters`' answer: their token-less turns are
    counted in ``counts["slot_wait"]`` (members), never as stalls.
    """
    counts = {"stall": 0, "slow": 0, "rate_limit": 0, "slot_wait": 0}
    queued: set = set()
    by_provider: dict = {}
    by_key: dict = {}
    stalled: set = set()
    evidence: dict = {}

    def seen(provider: str) -> dict:
        return evidence.setdefault(provider, {
            "members": set(), "stalled": set(), "records": 0, "answers": 0,
            "slow": 0, "rate_limit": 0})
    with_requests = {member_key(e) for e in entries
                     if e.get("_record") == "request"}
    # One stall per member, counted ONCE each: a member that stalled a turn AND
    # had a request cut is one stalled member, not two (the union
    # ``capacity.measure`` counts). Seeded first so that the turn-record loop
    # below can only add members, never count one twice.
    for pair in list(cut):
        stalled.add(pair)
    for pair in stalled:
        who = index.get(pair, {})
        provider = str(who.get("provider") or "unknown")
        key = str(who.get("key") or "")
        counts["stall"] += 1
        seen(provider)["members"].add(pair)
        seen(provider)["stalled"].add(pair)
        for bucket, name in ((by_provider, provider), (by_key, key)):
            if not name:
                continue
            slot = bucket.setdefault(name, {"stall": 0, "slow": 0, "rate_limit": 0})
            slot["stall"] += 1
    for e in entries:
        member = member_key(e)
        who = index.get(member, {})
        provider = str(e.get("provider") or who.get("provider") or "unknown")
        ev = seen(provider)
        ev["members"].add(member)
        ev["records"] += 1
        answer = e.get("_record") == "request" or member not in with_requests
        ev["answers"] += int(answer)
        kind = kind_of(e, slow_ms, waited)
        if kind == "slot_wait":
            queued.add(member)
            continue
        if not kind or (kind == "slow" and not answer):
            continue
        if kind == "stall":
            if member in stalled:
                continue
            stalled.add(member)
            ev["stalled"].add(member)
        else:
            ev[kind] += 1
        counts[kind] += 1
        key = str(who.get("key") or "")
        for bucket, name in ((by_provider, provider), (by_key, key)):
            if not name:
                continue
            slot = bucket.setdefault(name, {"stall": 0, "slow": 0, "rate_limit": 0})
            slot[kind] += 1
    counts["slot_wait"] = len(queued - stalled)
    shown = {name: {"members": len(ev["members"]), "stalls": len(ev["stalled"]),
                    "records": ev["records"], "answers": ev["answers"],
                    "slow": ev["slow"], "rate_limits": ev["rate_limit"]}
             for name, ev in evidence.items()}
    return counts, by_provider, by_key, shown


def _judge(ev: dict, live: int, auto: dict) -> dict:
    """One provider's verdict for one interval: ``ok``, ``marginal``, ``bad``.

    ``ev`` is that provider's row of :func:`_tally`'s evidence and ``live`` its
    live members. Stalls are divided by members, slow answers by answers; the
    larger share is the provider's share. The verdict and the rule that gave
    it are returned beside the numbers, so the audit row says which one bound.
    """
    limit = float(auto["stall_share_max"])
    stalls, slow = ev["stalls"], ev["slow"]
    # The live members are the unit while there are any: a delegation row
    # that could not be mapped to its member names a child type, and counting
    # it as one more member would dilute the share. A provider with no live
    # member (its members ended inside the window) falls back to the members
    # seen. Stalled members that ended keep the share at most 1.
    members = max(int(live), stalls) if live else ev["members"]
    stall_share = stalls / members if stalls else 0.0
    slow_share = slow / max(ev["answers"], slow) if slow else 0.0
    share = max(stall_share, slow_share)
    unit = (f"{stalls} of {members} member(s)" if stall_share >= slow_share
            else f"{slow} of {ev['answers']} answer(s)")
    out = dict(ev, live=int(live), share=round(share, 4), unit=unit,
               verdict="ok", rule="")
    if ev["rate_limits"]:
        out.update(verdict="bad", rule="a rate-limit error is bad at any share")
    elif stalls or slow:
        if ev["records"] < int(auto["min_records"]):
            out.update(verdict="bad", rule=(
                f"fewer than {int(auto['min_records'])} records: any stall is bad"))
        elif stalls_are_bad(stalls, members):
            out.update(verdict="bad", rule=f"{stalls} of {members} members stalled")
        elif share > limit * _DOWN_FACTOR:
            out.update(verdict="bad", rule=f"above {limit * _DOWN_FACTOR:.1%}")
        elif share > limit:
            out.update(verdict="marginal", rule=(
                f"above {limit:.1%} but not above {limit * _DOWN_FACTOR:.1%}"))
    return out


_RANK = {"ok": 0, "silent": 1, "marginal": 2, "bad": 3}


# -- the ceiling the limits put on the size -------------------------------------------

def _providers(cfg: dict, live: list[dict]) -> set:
    """Every provider whose limit can bound this swarm's size."""
    out = {str(k) for k in (cfg.get("provider_caps") or {})}
    out |= {str(k) for k in (cfg.get("key_pool") or {})}
    out |= {str(m.get("provider") or "") for m in live}
    out.discard("")
    return out


def ceiling(cfg: dict | None = None, live: list[dict] | None = None) -> int:
    """The largest allowance the settings permit, never above ``max``.

    A provider that is bounded at all -- by ``provider_caps`` or by the number
    of keys in ``key_pool`` times ``per_key`` -- contributes its bound; a
    provider with neither contributes ``max``, which unbounds the total. So a
    swarm on one capped provider is bounded by that cap, and a mixed swarm is
    bounded by the sum of what its providers will give. The per-provider cap
    itself is enforced where members are started (``wave.start``); this is the
    total the decision may not exceed.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg) or dict(_DEFAULTS)
    top = int(auto["max"])
    live = wave.live_members() if live is None else list(live)
    caps = {str(k): int(v) for k, v in (cfg.get("provider_caps") or {}).items()}
    pool = {str(k): list(v or []) for k, v in (cfg.get("key_pool") or {}).items()}
    total = 0
    for prov in _providers(cfg, live):
        bound = top
        if prov in caps:
            bound = min(bound, max(0, int(caps[prov])))
        keys = [k for k in pool.get(prov, []) if str(k)]
        if keys:
            bound = min(bound, len(keys) * int(auto["per_key"]))
        total += bound
    if not total:
        return top
    return max(int(auto["min"]), min(top, total))


# -- the decision ---------------------------------------------------------------------

def _step_size(n: int) -> int:
    return _BIG_STEP if n >= _BIG_FROM else _SMALL_STEP


def step(lim: dict, *, outside: str = "", live: list[dict] | None = None,
         host: tuple | None = None, now: float | None = None,
         index=None, cut: dict | None = None) -> dict:
    """One decision, at most every ``interval_s``; the tick's call.

    ``lim`` is the guard's limits (its envelope is the ceiling here too),
    ``outside`` what ``guard.outside_envelope()`` answered this tick, and
    ``live``/``host`` the member list and host readings it already took, so
    the decision and the guard read the same numbers in the same pass.
    ``cut`` is ``capacity.stall_witnesses``' answer for this window: the ONE
    definition of a stall taken from the friction ledger, which the per-model
    report reads as well. A caller that already asked passes its answer, and
    one that did not asks here -- the same function either way, so the size
    and the report cannot classify the same member differently.
    ``index`` is the member join (a dict, or the tick's
    :func:`shared_index` reader) the guard hands to the per-model decision
    beside this one too -- two consumers, one walk of every run's state, and
    none on a tick where this decision only waits.
    """
    cfg = wave.settings()
    auto = config(cfg)
    if auto is None:
        return {"decision": "off"}
    now = _now() if now is None else float(now)
    live = wave.live_members() if live is None else list(live)
    host = host if host is not None else (None, None, None, None)
    load1, cores, avail_gb, _total = host
    st = _load()
    last = float(st.get("at") or 0)
    every = float(auto["interval_s"])
    if last and now - last < every:
        return {"decision": "waiting", "next_in_s": round(every - (now - last), 1),
                "target": int(st.get("target") or auto["min"])}
    lo, top = int(auto["min"]), int(auto["max"])
    top = min(top, ceiling(cfg, live))
    since = last if last else now - every
    from . import capacity
    index = resolve_index(index)
    entries = member_records(since, now, index)
    slow_ms = float(auto["slow_s"]) * 1000.0
    # The one definition of a stall from the friction ledger, asked for this
    # window unless the caller already asked: the swarm-sized tally and the
    # per-model report both read it (`capacity.stall_witnesses`), so the two
    # rows a person reads cannot disagree about what one stalled member is.
    cut = capacity.stall_witnesses(since, now) if cut is None else cut
    gate = gate_witnesses(since, now)
    counts, by_provider, by_key, evidence = _tally(
        entries, index, slow_ms, cut=cut, waited=slot_waiters(gate))
    gate_n = {k: sum(v.values()) for k, v in gate.items()}
    records = len(entries)
    limit = float(auto["stall_share_max"])
    # A live member is counted under the provider its task names, or, when
    # the task names none, the one its own records name -- the provider its
    # evidence is filed under, so its live count and its records meet.
    named = {member_key(e): str(e.get("provider")) for e in entries
             if e.get("provider")}
    live_by: dict = {}
    for m in live:
        name = str(m.get("provider")
                   or named.get((str(m.get("run") or ""), str(m.get("id") or "")))
                   or "unknown")
        live_by[name] = live_by.get(name, 0) + 1
    # Every provider is judged on its own evidence and the worst one decides.
    judged = {name: _judge(ev, live_by.get(name, 0), auto)
              for name, ev in sorted(evidence.items())}
    # A provider whose live members wrote nothing is not healthy for it: the
    # swarm must not grow on the strength of another provider's records.
    for name, n in sorted(live_by.items()):
        if name not in judged:
            judged[name] = {"members": 0, "stalls": 0, "records": 0,
                            "answers": 0, "slow": 0, "rate_limits": 0,
                            "live": n, "share": 0.0, "unit": "",
                            "verdict": "silent",
                            "rule": f"{n} live member(s) on {name} wrote no record"}
    worst = max(judged.values(), key=lambda j: (_RANK[j["verdict"]], j["share"]),
                default={"verdict": "ok", "share": 0.0, "rule": "", "unit": ""})
    verdict, share = worst["verdict"], float(worst["share"])
    where = next((n for n, j in judged.items() if j is worst), "")
    tally = (f"{counts['stall']} stall(s), {counts['slow']} slow "
             f"answer(s), {counts['rate_limit']} rate-limit error(s) in "
             f"{records} record(s) in the last {every / 60:.0f} min"
             + (f"; worst {where}: {worst['unit']}, {share:.1%}"
                if where else "")
             + (f"; local gate: {counts['slot_wait']} member(s) queued for a "
                f"slot, {gate_n['slot_timeout']} slot timeout(s), "
                f"{gate_n['rate_limit_retry']} retried 429(s)"
                if counts["slot_wait"] or any(gate_n.values()) else ""))
    # A request that waited the whole slot timeout, or a third of the members
    # queued: the gate is the bound, and a member started now only queues too.
    gate_full = bool(gate_n["slot_timeout"]) or stalls_are_bad(counts["slot_wait"], len(live))
    before = st.get("target")
    # The stored number is clamped here too: a person who lowered ``max``
    # between intervals sees THIS decision act on the clamped size, and the
    # ``_save`` below stores the clamped value, so the state repairs itself
    # (review 2026-12-03).
    decided = (min(top, max(lo, int(before))) if before is not None
               else max(lo, min(top, len(live))))
    clean = int(st.get("clean") or 0)
    carry = int(st.get("carry") or 0)

    if outside:
        clean = carry = 0
        decision, why = "hold", f"the host is outside the guard's envelope ({outside})"
    elif verdict == "bad":
        clean = carry = 0
        decision = "down"
        decided = max(lo, decided - _step_size(decided))
        why = f"{tally}; {worst['rule']}"
    elif verdict == "marginal":
        clean = carry = 0
        decision, why = "hold", f"{tally}; {worst['rule']}"
    elif not entries and live:
        # No evidence is not good evidence: a swarm whose members write
        # nothing must not be raised on the strength of the silence.
        clean = carry = 0
        decision, why = "hold", (f"{len(live)} live member(s) wrote no turn or "
                                 f"request record in the last {every / 60:.0f} min")
    elif verdict == "silent":
        clean = carry = 0
        decision, why = "hold", worst["rule"]
    elif carry + records < int(auto["min_records"]):
        # Too few answers to show the endpoint is healthy -- the argument that
        # makes one stall in them bad -- but not evidence against it either:
        # the streak is kept and the records wait for the next interval's.
        carry += records
        decision, why = "hold", (f"{records} clean record(s), {carry} carried, "
                                 f"fewer than {int(auto['min_records'])}: "
                                 "waiting for more before this counts clean")
    else:
        carry = 0
        clean += 1
        if clean < 2:
            decision, why = "hold", "one clean interval; two in a row are needed"
        elif len(live) < decided:
            decision, why = "hold", (f"{len(live)} live of {decided} allowed: "
                                     "the allowance is not in use yet")
        elif gate_full:
            decision, why = "hold", (
                f"the local endpoint gate is full: {counts['slot_wait']} of "
                f"{len(live)} live member(s) queued for a slot, "
                f"{gate_n['slot_timeout']} slot timeout(s); more members "
                f"would only queue ({tally})")
        elif decided >= top:
            decision, why = "hold", (f"at the ceiling ({top}: "
                                     f"{'provider caps and key count' if top < int(auto['max']) else 'autoscale max'})")
        else:
            new = min(top, decided + _step_size(decided))
            decision = "up"
            why = f"two clean intervals: +{new - decided} to {new} (ceiling {top})"
            if counts["stall"] or counts["slow"]:
                why += f"; {tally}, within {limit:.1%}"
            decided = new

    row = {"t": round(now, 1), "decision": decision, "why": why,
           "target_before": before, "target": decided, "min": lo,
           "ceiling": top, "live": len(live), "clean_streak": clean,
           "interval_s": every, "records": records,
           "stalls": counts["stall"], "slow": counts["slow"],
           "rate_limits": counts["rate_limit"], "carried_records": carry,
           # The local gate, apart from the endpoint: members whose token-less
           # turn was a wait for our own slot, the ledger's slot-wait and
           # slot-timeout rows, and the 429s members retried through.
           "slot_wait_members": counts["slot_wait"],
           "slot_waits": gate_n["slot_wait"],
           "slot_timeouts": gate_n["slot_timeout"],
           "rate_limit_retries": gate_n["rate_limit_retry"],
           "bad_share": round(share, 4), "stall_share_max": limit,
           "min_records": int(auto["min_records"]),
           "by_provider": by_provider, "by_key": by_key, "judged": judged,
           "load1": load1, "cores": cores, "available_gb": avail_gb,
           "max_load_per_core": lim.get("guard_max_load_per_core")}
    _append(row)
    _save({"at": now, "target": decided, "clean": clean, "carry": carry,
           "last": row})
    return dict(row)


def view(cfg: dict | None = None) -> dict:
    """What ``wave status`` shows: the size, why, and how many decisions.

    ``decisions`` counts every row in the audit file -- not the ones shown --
    so a report of the swarm's history cannot quietly stop counting at the
    display cap.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    if auto is None:
        return {"enabled": False}
    st = _load()
    rows: list[dict] = []
    try:
        for line in audit_path().read_text(errors="replace").splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                got = json.loads(line)
            except ValueError:
                continue
            if isinstance(got, dict):
                rows.append(got)
    except OSError:
        pass
    return {"enabled": True, "target": st.get("target"),
            "min": int(auto["min"]), "max": int(auto["max"]),
            "interval_s": float(auto["interval_s"]),
            "slow_s": float(auto["slow_s"]), "per_key": int(auto["per_key"]),
            "decisions": len(rows), "recent": rows[-SHOWN:],
            "last": st.get("last") or (rows[-1] if rows else {})}


def tick_step(lim: dict, members: list[dict], outside: str, host_readings,
              now, index=None) -> dict:
    """Decide how many members may be live, from what they measured.

    Called once per guard tick, after the envelope: the decision's only
    inputs are the members' own turn records, the host the guard just read,
    and the limits the person set. It never overrides the guard -- while the
    host is outside the envelope the size is held, and a stop (the flag,
    checked by the guard) returns before this is reached. Off by default;
    with ``agent.swarm.autoscale`` unset this is one dict and no work.
    ``host_readings`` and ``now`` are the guard's own seams (callables), read
    here inside the ``try``. ``index`` is the tick's once-only member-join
    reader, shared with the per-model decision; a join it cannot read raises
    inside the ``try`` here, so this decision answers ``error`` like any
    other failure.
    """
    try:
        return step(lim, outside=outside, live=members, host=host_readings(),
                    now=now(), index=index)
    except Exception as exc:      # a size must never stop the tick's real work
        return {"decision": "error", "error": f"{type(exc).__name__}: {str(exc)[:160]}"}


def view_safe() -> dict:
    """Why the swarm is the size it is, for ``wave status``: the last decision,
    and how many there have been. ``{"enabled": False}`` while
    ``agent.swarm.autoscale`` is unset, which is the shipped state and the only
    thing a person saw before this. Never raises: a size view must never break
    status."""
    try:
        return view()
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {str(exc)[:160]}"}


__all__ = ["audit_path", "ceiling", "config", "gate_witnesses", "kind_of", "live_cap",
           "member_index", "member_key", "member_of", "member_records",
           "resolve_index", "settings_block", "shared_index", "slot_waiters",
           "step", "target", "tick_step", "view", "view_safe"]


def own_cap_full(provider: str, model: str, cfg: dict, live: list[dict]) -> bool:
    """Whether ``provider`` or ``model`` is at ITS OWN cap among ``live``.

    A per-provider (or per-model) fact: the resume drain skips such an entry
    and still launches a later one with room (2026-12-03 review, S1: one
    capped provider's queue blocked every other provider's drain; 2026-12-04:
    one model's deployment refused calls while its siblings answered). A
    global no-room (max_live, the host) is not this, and stops the drain.
    """
    cap = int((cfg.get("provider_caps") or {}).get(provider, 10 ** 6))
    if sum(1 for m in live if m.get("provider") == provider) >= cap:
        return True
    if not model:
        return False
    from .capacity import cap_of      # capacity imports this module
    mcap = cap_of(model, cfg, provider)
    return mcap is not None and sum(
        1 for m in live
        if m.get("model") == model and m.get("provider") == provider) >= mcap
