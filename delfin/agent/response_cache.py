"""A measurement must not be served from the endpoint's response cache.

Measured 2026-12-01: the KIT toolbox (LiteLLM) answers an identical chat
request from a response cache. Same prompt to one model at temperature
1.0, three times: 19.6 s, then 0.12 s and 0.25 s with the SAME text. The
benchmark runner, bench A/B, the nightly bench and the endpoint probes
sent no cache-control field, so the first request of every repeat of a
task was the same answer replayed: pass^k and repeat variance were
overstated, and a "fast" probe was sometimes a cache hit rather than a
cold round trip. LiteLLM honours a request field
``{"cache": {"no-cache": true}}``.

The module owns three decisions:

* **Is this provider a LiteLLM endpoint that accepts the field?** Gated
  by provider identity, never by a base_url substring (the same rule
  ``_infer_provider_from_base_url`` applies to key routing after a
  substring match sent the wrong key to the wrong host).
* **Has an endpoint already refused the field?** Then asking again costs
  a 400 round per request and answers the same way; the refusal is
  remembered per provider for the process, exactly as ``sampling``
  remembers a refused sampling parameter. The request that was refused
  is retried once WITHOUT the field, so the refusal never fails a run.
* **Was this request already answered?** When a retry re-sends a request
  identical to one the endpoint already answered, at a caching endpoint
  the answer comes back replayed -- that is not model progress, and the
  run record must say so. A normal session keeps its cache (a resumed
  identical request may legitimately be served from it) but still gets
  this naming; only a measurement gets the no-cache field.

Why the wrapper sits on the SDK boundary rather than inside the request
builder: ``delfin/agent/api_client.py`` is the agent's own safety layer
and refuses in-session edits (the self-mod guard; rule 13). The request
exit -- ``client.chat.completions.create`` -- is the established seam
for shaping what leaves DELFIN (the model-switch and error-body tests
drive the real stream loop through exactly this replacement), so
wrapping it keeps every send covered: streamed rounds, the non-stream
fallback, the empty-round retry, the quota retry and a model-switched
round all pass through the one wrapper, wherever in the stream loop
their kwargs were built.
"""
from __future__ import annotations

import hashlib
import json
import time
from typing import Any, Callable, Optional

from . import provider_table as _provider_table

#: The request field that turns the endpoint's response cache off. The
#: openai SDK merges ``extra_body`` into the TOP LEVEL of the JSON body,
#: so the endpoint sees exactly ``{"cache": {"no-cache": true}}``.
FIELD: dict[str, Any] = {"cache": {"no-cache": True}}

#: The providers whose endpoints are LiteLLM gateways that honour the
#: field. Both were measured 2026-12-01 to replay identical requests.
#: Derived from the one provider table (its ``litellm`` field).
LITELLM_PROVIDERS = _provider_table.litellm_providers()

#: Where the record says what was done about the cache.
SENT = "off_for_measurement"
REFUSED = "refused_by_endpoint"
NOT_MEASUREMENT = "session_cache_allowed"

# Providers whose endpoint answered the field with a 400 naming it.
# Process-wide like sampling._disabled: one refusal per endpoint is
# enough to know, and re-asking costs a failed round per request.
_refused: set[str] = set()


def disable(provider: str) -> None:
    """Remember that this provider's endpoint rejects the field."""
    _refused.add((provider or "").strip().lower())


def disabled(provider: str = "") -> bool:
    """Whether this provider's endpoint is remembered as refusing."""
    if provider:
        return (provider or "").strip().lower() in _refused
    return bool(_refused)


def _reset_for_tests() -> None:
    """Forget every remembered refusal (test isolation only)."""
    _refused.clear()


def should_send(provider: str) -> bool:
    """Whether a measurement request to *provider* should carry the field.

    True for a LiteLLM endpoint that has not refused it; False for every
    other provider (the field would be an unknown input there, and no
    non-LiteLLM endpoint is the measured defect) and for an endpoint
    that already answered 400 to it.
    """
    p = (provider or "").strip().lower()
    return p in LITELLM_PROVIDERS and p not in _refused


def attach(kwargs: dict[str, Any], *, provider: str,
           measuring: bool) -> bool:
    """Add the field to *kwargs* when it applies; report whether it went.

    Only a measurement to a provider that accepts it gets the field, so
    a normal session's payload is untouched. Rides ``extra_body`` (the
    SDK merges it into the top level of the body); an existing
    ``extra_body`` is kept, not replaced.
    """
    if not measuring or not should_send(provider):
        return False
    eb = dict(kwargs.get("extra_body") or {})
    eb.update(FIELD)
    kwargs["extra_body"] = eb
    return True


def strip(kwargs: dict[str, Any]) -> None:
    """Remove the field from *kwargs* (the refusal-retry path)."""
    eb = kwargs.get("extra_body")
    if isinstance(eb, dict) and "cache" in eb:
        eb = {k: v for k, v in eb.items() if k != "cache"}
        if eb:
            kwargs["extra_body"] = eb
        else:
            kwargs.pop("extra_body", None)


def looks_like_a_cache_field_refusal(exc: BaseException) -> bool:
    """Whether *exc* is the endpoint rejecting THIS field, not something else.

    Narrow on purpose (same rule as the sampling refusal check): the 400
    has to name the cache field, or a real error about the messages or
    the model would be hidden behind a pointless retry.
    """
    text = f"{type(exc).__name__}: {exc}".lower()
    if "400" not in text and "invalid" not in text and \
            "unsupported" not in text and "not permitted" not in text:
        return False
    # The quoted field name is how a gateway names an input it does not
    # accept ("Additional inputs are not permitted: 'cache'"). Requiring
    # the quotes keeps a real error that merely mentions caching
    # (cached_tokens, a cache hint) from being mistaken for this one.
    return "'cache'" in text or '"cache"' in text


def fingerprint(kwargs: dict[str, Any]) -> str:
    """The request's identity: what the endpoint's cache keys on.

    Deliberately model + messages ONLY -- the same key the measured
    cache uses. Transport shape (stream vs non-stream, timeouts,
    sampling) does not change what is asked, so a non-stream retry of a
    streamed request IS the identical request for replay purposes.
    """
    core = json.dumps([kwargs.get("model"), kwargs.get("messages")],
                      sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha1(core.encode("utf-8")).hexdigest()[:16]


def record(*, provider: str, sent: bool, measuring: bool,
           source: str = "") -> Optional[dict[str, Any]]:
    """What the run record should carry about the cache.

    Every field is present and named (same contract as
    ``sampling.record``): a reader never decides whether an absent key
    means "not applicable" or "forgotten". Returns None when there is
    nothing to say -- a client that was never marked records nothing, so
    a normal session's manifest stays exactly as it was.
    """
    if not measuring:
        return None
    p = (provider or "").strip().lower()
    if not source:
        if sent:
            source = SENT
        elif p in _refused:
            source = REFUSED
        else:
            source = NOT_MEASUREMENT
    return {
        "provider": p,
        "cache_disabled": bool(sent),
        "source": source,
        "field": dict(FIELD),
    }


def install(client: Any, *, measuring: bool) -> None:
    """Wrap one API client's request exit for cache handling.

    Callers that MEASURE (the benchmark engine factory, and through it
    bench A/B and the nightly bench) pass ``measuring=True``: every
    request then carries the no-cache field for LiteLLM endpoints, and
    an endpoint that refuses it gets it once and is remembered. A normal
    session (``measuring=False``, from ``cli._build_engine``) sends
    nothing extra but still gets the identical-retry naming, because a
    replayed answer must not be booked as model progress there either.

    Idempotent: a client already wrapped keeps its first mark; re-marking
    a measuring client True is allowed (a session engine reused as a
    benchmark engine must measure), never the reverse.
    """
    if getattr(client, "_response_cache_wrapped", False):
        if measuring:
            client._measuring = True
        return
    chat = getattr(getattr(client, "client", None), "chat", None)
    completions = getattr(chat, "completions", None)
    create = getattr(completions, "create", None)
    if not callable(create):
        return                      # a CLI-backend client: no SDK to wrap
    client._measuring = bool(measuring)
    client.cache_record = None
    client.identical_retry_record = None
    answered: dict[str, float] = {}

    def wrapped(**kwargs: Any) -> Any:
        provider = (getattr(client, "_provider", "") or "").lower()
        sent = attach(kwargs, provider=provider,
                      measuring=bool(getattr(client, "_measuring", False)))
        try:
            resp = create(**kwargs)
        except Exception as exc:                    # noqa: BLE001
            # An endpoint that does not know the field must never fail the
            # run: strip it, retry once, remember the provider.
            if not looks_like_a_cache_field_refusal(exc) \
                    or "extra_body" not in kwargs:
                raise
            disable(provider)
            strip(kwargs)
            resp = create(**kwargs)
            client.cache_record = record(
                provider=provider, sent=False, measuring=True,
                source=REFUSED)
        if client.cache_record is None:
            client.cache_record = record(provider=provider, sent=sent,
                                         measuring=bool(getattr(
                                             client, "_measuring", False)))
        # A create() that returned HAS answered (even a stream that then
        # yielded nothing -- that empty answer is what makes the
        # empty-round retry re-send the identical request).
        fp = fingerprint(kwargs)
        if fp in answered:
            prev = client.identical_retry_record or {}
            client.identical_retry_record = {
                "count": int(prev.get("count", 0)) + 1,
                "cache_off_at_retry": bool(sent),
                "ts": time.time(),
                "note": ("a retry re-sent a request identical to one "
                         "already answered; at an endpoint with a "
                         "response cache its answer is a replay, not "
                         "model progress"),
            }
        answered[fp] = time.time()
        return resp

    completions.create = wrapped
    client._response_cache_wrapped = True
