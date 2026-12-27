"""The start gate: a model the endpoint no longer lists is never started.

The measured defect (2026-12-11): py-a2 and reap-a2 were started on a model
the endpoint had stopped serving, and both sessions ended at once on the
HTTP 404 ``Model alias-... not found`` (``stop_reason`` 'error', zero
commits). Nothing asked the endpoint what it serves before spending a
session on a name it would refuse, so the run paid for two failed sessions
and the integrator had to read the error afterwards to learn that the model
was gone. This module asks once per endpoint before the members start.

Two properties the field case made non-negotiable:

* **One listing per endpoint per decision, never per member.** A run of
  thirty members on one provider asks once -- a per-member probe would turn
  a start into thirty round trips on a path the tick repeats every few
  seconds.
* **A listing that cannot be read does not block the start.** An endpoint
  having a bad minute must not stop a run whose work is fine: an empty
  answer means "could not ask", and every caller treats it as an allow (the
  fail-OPEN direction). A refusal is only ever made against a roster that
  was actually read and does not list the model.

The provider's endpoint and credential name are read from the product's own
tables (:func:`realrun.provider_endpoint` and ``realrun.PROVIDER_KEYS``) so
this module branches on no provider name of its own -- the census rule that
keeps provider forks in the provider table (2026-12-11) holds here.
"""
from __future__ import annotations

import time

from . import realrun

#: How long a listing that did NOT answer is left alone before it is asked
#: again. ``model_capabilities`` records a SUCCESSFUL listing and its own TTL
#: covers that case; a failure is deliberately not recorded there (so the
#: next fetch retries instead of inheriting one bad minute), which on a tick
#: that repeats every few seconds would mean a fresh timeout on every pass.
#: This side keeps that bounded: a down endpoint costs one probe a minute.
_FAILED_FOR_S = 60.0
_failed_at: dict[str, float] = {}


def endpoint_for(provider: str) -> str:
    """The base URL a listing for ``provider`` is asked of, or "" when this
    build does not know one. An unknown endpoint is not a refusal: the
    caller cannot ask, so it must not hold the start."""
    try:
        return str(realrun.provider_endpoint(provider) or "")
    except Exception:
        return ""


def served_models(endpoint: str, api_key: str = "") -> set[str]:
    """Chat model ids the endpoint lists, or an empty set.

    Empty means "could not ask", NEVER "there are none" -- the same contract
    ``model_capabilities.kit_models_served`` has, and the reason this returns
    a set rather than raising. A provider whose listing is not the OpenAI
    ``/v1/models`` shape (Claude keeps its own) answers nothing here, which
    is the allow direction.

    ``fetch=True`` asks the endpoint; the answer is cached for the module's
    TTL (``model_capabilities._SERVED_CACHE``), so the tick's repeated passes
    do not repeat the round trip.
    """
    if not endpoint:
        return set()
    if time.time() - _failed_at.get(endpoint, -_FAILED_FOR_S) < _FAILED_FOR_S:
        return set()                    # asked a moment ago and it did not answer
    try:
        from delfin.agent import model_capabilities as _mc
        served = set(_mc.kit_models_served(endpoint, api_key, fetch=True))
    except Exception:  # fail-open: a listing that cannot be read does not block a start
        served = set()
    if not served:
        # Not recorded as an answer: the model_capabilities cache stays honest
        # ("could not ask"), and this module's own timer keeps the next tick
        # from paying the same timeout again a second later.
        _failed_at[endpoint] = time.time()
    return served


def _listing(provider: str, fetched: dict) -> set[str]:
    """The provider's listing through the per-start cache ``fetched`` (keyed
    by endpoint), or an empty set when there is no endpoint or no answer."""
    endpoint = endpoint_for(provider)
    if not endpoint:
        return set()                    # nothing to ask
    if endpoint not in fetched:
        # The shared reader: an unreadable credential is "", not a refusal.
        from delfin.agent.credential_read import read_credential
        key = read_credential(realrun.PROVIDER_KEYS.get(provider, ""))
        fetched[endpoint] = served_models(endpoint, key)
    return fetched[endpoint]


def excluded_model(model: str) -> str:
    """Why ``model`` is kept out of every swarm start by the operator's
    exclusion list, or "" when it is not on it.

    ``agent.swarm.excluded_models`` holds shell patterns matched against the
    model id (case ignored); the shipped value is ``["kit.*"]``. Measured
    over every run to 2026-12-27: kit.glm-5.3-flash stalled 104 times per
    100 calls and kit.deepseek-v4-flash 46 -- a member started there spends
    much of its session waiting, under the KIT request quota it shares with
    people. The list is the override: ``[]`` (or a list without
    the pattern) lets those models start again, and nothing else reads it.
    A start the list refuses is refused like one the endpoint does not
    serve: ``start_refused`` with this sentence, the task left waiting."""
    from fnmatch import fnmatchcase

    from . import wave
    mid = (model or "").strip().lower()
    if not mid:
        return ""
    for pattern in wave.settings().get("excluded_models") or ():
        if isinstance(pattern, str) and fnmatchcase(mid, pattern.strip().lower()):
            return (f"model {model} matches {pattern!r} in "
                    "agent.swarm.excluded_models, the models a swarm does not "
                    "start (measured stalls); pick another model, or remove "
                    "the pattern from that setting to start it anyway")
    return ""


def held_by_roster(provider: str, model: str, *, fetched: dict | None = None) -> str:
    """Why a start of ``model`` on ``provider`` is refused, or "" to start it.

    Refused when ``model`` is on the operator's exclusion list
    (:func:`excluded_model`), and when the endpoint's roster was READ and lists no model
    matching ``model`` (``model_capabilities._model_matches``: the gateway
    prefixes and ``:tag`` suffixes a served id may carry). The refusal is a
    sentence naming the provider and the model, so a start_failed reason
    reads as the endpoint's answer and not as a bug in the run.

    ``fetched`` is the per-start cache: a dict the caller passes through its
    loop, keyed by endpoint, so one listing answers every member of that
    provider. Passing the same dict to every call is what keeps a start from
    asking once per member.
    """
    if not (model or "").strip():
        return ""                       # nothing to check
    excluded = excluded_model(model)
    if excluded:
        return excluded                 # the operator's list, before any listing
    served = _listing(provider, {} if fetched is None else fetched)
    if not served:
        # Could not ask (or the provider lists nothing here): allow. This is
        # the measured fail-open direction; the alternative (hold every start
        # whenever the listing is down) turned one endpoint's bad minute into
        # a stalled run.
        return ""
    try:
        from delfin.agent.model_capabilities import _model_matches as _matches
    except Exception:
        return ""
    if any(_matches(sid, model) for sid in served):
        return ""
    return (f"the endpoint for provider {provider} does not list model "
            f"{model} any more (/v1/models); a start on it would end on the "
            f"model-not-found refusal -- pick a model the listing serves")


def self_check(run: str, tasks: list[dict], fetched: dict) -> dict:
    """Name every model this provider's roster LOST since the listing was read.

    The roster gate asks one question per member ("may I start this model?").
    This asks the other half, once per start: the provider's own ranked
    roster -- the models DELFIN intends for that provider
    (``MODEL_PREFERENCE_BY_PROVIDER``) -- against the same listing, and names
    each intended model the endpoint no longer lists. The measured gap
    (2026-12-18/19 log): a model vanished from the listing mid-project, and
    nothing said so until a member was started ON it and died on the 404;
    the recovery roster silently had holes nobody could see. A dropped model
    is named at the start, in the start's own return, in the run's event log,
    and in ``wave status`` -- not discovered by the next failed session.

    Fail-open like the gate: a listing that cannot be read names nothing (it
    proves nothing), and a provider nobody's task asks for is not asked about
    -- one listing per provider per start, the SAME cache the gate filled.
    Writes the gap (or clears it) into the run state, whole on each check,
    so a recovered endpoint clears it on the next start; the event log keeps
    the history.
    """
    from delfin.agent import model_capabilities as _mc
    from . import wave
    gaps: dict = {}
    lost: dict = {}
    for provider in {str(t.get("provider") or "") for t in tasks}:
        wanted = list(_mc.MODEL_PREFERENCE_BY_PROVIDER.get(provider, ()))
        own = {str(t.get("model") or "") for t in tasks
               if str(t.get("provider") or "") == provider and t.get("model")}
        wanted = sorted({*wanted, *own})
        if not provider or not wanted:
            continue
        served = _listing(provider, fetched)
        if not served:
            continue                          # could not ask: names nothing
        try:
            dropped = [m for m in wanted
                       if not any(_mc._model_matches(s, m) for s in served)]
        except Exception:  # fail-open, same direction as held_by_roster
            continue
        if dropped:
            why = (f"the endpoint for provider {provider} no longer lists "
                   f"{', '.join(dropped)} (/v1/models); a start or a fallback "
                   "onto it would end on the model-not-found refusal")
            gaps[provider] = why
            lost[provider] = dropped
    with wave._state_lock(run):
        st = wave.load_state(run)
        was = st.get("roster_gap") or {}
        # One event per CHANGE, not per start: the tick drives start every few
        # seconds, and re-adding the same sentence would bury the log (the
        # rule refuse_start and start_wait_timeout follow -- the log IS the
        # record, the state row is what status shows).
        for provider, why in gaps.items():
            if was.get(provider) != why:
                wave.record(run, "roster_gap", "", why=why[:300],
                            provider=provider, dropped=lost[provider])
        if gaps or was:
            st["roster_gap"] = gaps
            wave._save_state(run, st)
    return gaps


def refuse_start(run: str, tasks: list[dict], listed: dict) -> list[dict]:
    """Record ``start_refused`` for every still-queued task this gate refuses,
    once per task, and return the events it wrote.

    The pick condition leaves such a task alone, so without this a start that
    refused everything would end with an empty ``started`` and no reason
    anywhere. The event carries the roster's own sentence, which is what a
    person needs to pick a model the endpoint serves -- the same "clear
    start_failed reason" the field case asked for. Recorded once: the run's
    log IS the record, and a tick that retries the start every few seconds
    would otherwise repeat it on every pass (``start_wait_timeout`` has the
    same shape).

    The wave module keeps only the call: the question, its sentence and this
    record are one policy, and they live together here.
    """
    from . import wave
    st = wave.load_state(run)
    # The parse is wave.events', not a second one here: it already answers
    # "could not read" as no events, and it is the module that owns the log's
    # JSONL shape. Reading it by hand named a module this file never imported
    # and raised on the second tick of every refused run (2026-12-12).
    already = {str(e.get("id") or "") for e in wave.events(run)["events"]
               if e.get("kind") == "start_refused"}
    written: list[dict] = []
    for t in tasks:
        tid = str(t.get("id") or "")
        if not tid or tid in st["agents"] or tid in already:
            continue
        why = held_by_roster(str(t.get("provider") or ""),
                             str(t.get("model") or ""), fetched=listed)
        if why:
            written.append(wave.record(
                run, "start_refused", tid, why=why[:200],
                provider=t.get("provider"), model=t.get("model")))
    return written
