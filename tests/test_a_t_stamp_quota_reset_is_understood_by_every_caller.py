"""A quota reset stated as ``YYYY-MM-DDTHH:MM`` parses in ALL THREE callers.

The quota-reset parser was copied three times: the hourly one in
``transport_retry._quota_429_reset``, the daily one in
``daily_quota.parse_daily_429`` and the swarm one in
``swarm/quota_wait.quota_reset_wait_s``. All three accept a ``T``-separated
stamp in their regex (``[ T]`` in the character class) but parse it with the
SPACE format only (``%Y-%m-%d %H:%M``), so the ISO spelling — the one most
JSON-shaped endpoints answer with — never resolves to its instant:

* hourly: strptime raises, the local handler resets it to None, the parser
  falls back to the relative "(in Ns)" of the moment the endpoint answered;
* daily: strptime raises and NOTHING catches it locally — the outer
  ``except Exception: return None`` swallows it, so a body carrying BOTH a
  T-stamp and a usable "(in Ns)" returns None and the daily counter is never
  corrected from the endpoint's own numbers (this test is red on the base
  for exactly that);
* swarm: strptime raises and the function returns None — the tick treats the
  stated reset as "no reset stated" and spends an error resume every 15
  minutes into the outage the endpoint already priced.

The fix is one shared parser (owner: ``transport_retry.parse_quota_reset``)
that normalises the separator before strptime; the three callers keep their
own marker, clamp value and reject-vs-clamp policy as parameters.

Every test drives a PRODUCT entry point, not a helper alone:
``client.stream_message`` (the quota-wait path), the client's request round
through ``endpoint_gate.report_result`` -> ``daily_quota.correct_from_429``,
and the tick's error-resume path through ``stages`` ->
``quota_reset_wait_s``.
"""
from __future__ import annotations

import datetime
import sys
import time
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))

EPOCH = datetime.datetime(2026, 12, 24, 12, 0,
                          tzinfo=datetime.timezone.utc).timestamp()
RESET_T = datetime.datetime(2026, 12, 24, 13, 0,
                            tzinfo=datetime.timezone.utc).timestamp()

HOURLY_T = ("Hourly token quota exceeded: 7,000,000 / 6,000,000 free "
            "tokens used. Quota resets at 2026-12-24T13:00 UTC (in 410s).")
HOURLY_SPACE = HOURLY_T.replace("2026-12-24T13:00", "2026-12-24 13:00")

DAILY_T = ("429 Daily request quota exceeded: 2,001 / 2,000 requests today. "
           "Quota resets at 2026-12-24T13:00 UTC.")
DAILY_T_REL = ("429 Daily request quota exceeded: 2,001 / 2,000 requests "
               "today. Quota resets at 2026-12-24T13:00 UTC (in 43251s).")

QUOTA_WAIT_T = ("HTTP 429 Daily request quota exceeded. Quota resets at "
                "2026-12-24T13:00 UTC")


def _at(t: float):
    """Patch the three modules' clock reads to one instant.

    The modules call ``time.time()`` at run time, and every clock they
    touch is the shared stdlib module, so patching the attribute once
    freezes them all without touching any caller's code.
    """
    import time as _time_mod
    real = _time_mod.time
    _time_mod.time = lambda: t
    yield
    _time_mod.time = real


@pytest.fixture()
def frozen_clock():
    g = _at(EPOCH)
    next(g)
    yield EPOCH
    try:
        next(g)
    except StopIteration:
        pass


# ---------------------------------------------------------------------------
# 1. hourly: the client's quota-wait path (api_client.stream_message)
# ---------------------------------------------------------------------------

def test_hourly_t_stamp_waits_for_its_instant_not_the_relative_fallback(
        monkeypatch, tmp_path):
    """THE LATENT BUG, hourly copy (red on the base for the named reason).

    A T-stamp body whose absolute instant (+3600 s) differs from its own
    "(in 410s)". The base matches the T-stamp in the regex, fails strptime
    against the space format, and falls back to +410 s (after the +5..30 s
    jitter). The shared parser resolves the T-stamp: the wait notice names
    13:00 UTC, the hour the endpoint stated.
    """
    from test_the_hourly_token_quota_429_is_waited_out import _drive, _make_client
    _client, client, _gate_root = _make_client(monkeypatch, tmp_path)
    # Freeze the clock the client's quota path reads (same time module).
    monkeypatch.setattr(time, "time", lambda: EPOCH)
    calls = {"n": 0}

    class RateLimited(Exception):
        status_code = 429

    def _create(**kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            exc = RateLimited(HOURLY_T)
            exc.args = (HOURLY_T,)
            raise exc
        from test_the_hourly_token_quota_429_is_waited_out import (
            _Chunk, _Choice, _Delta, _Stream, _Usage)
        return _Stream([_Chunk([_Choice(_Delta(content="ok"), finish="stop")],
                               usage=_Usage())])

    client.client.chat.completions.create = _create
    events = list(_drive(client))
    texts = "".join(getattr(ev, "text", "") for ev in events)
    assert "13:00" in texts, (
        "the T-stamp reset must be waited to the instant the body states "
        "(13:00 UTC), not to the stale relative fallback: " + texts)
    assert calls["n"] == 2


# ---------------------------------------------------------------------------
# 2. daily: the round's gate slot (report_result -> correct_from_429)
# ---------------------------------------------------------------------------

@pytest.fixture()
def daily(tmp_path, monkeypatch):
    """A private runtime dir for the counter + shipped defaults (same shape
    as the sibling daily-quota suite's fixture)."""
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    import delfin.agent.service.rundir as rundir
    monkeypatch.setattr(rundir, "ensure_runtime_dir", lambda *a, **k: rt)
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda: {})
    import delfin.agent.daily_quota as D
    return {"rt": rt, "D": D}


KIT_URL = "https://ki-toolbox.scc.kit.edu/api/v1"   # == model_capabilities


class RateLimited(Exception):
    status_code = 429


def test_daily_t_stamp_corrects_the_counter_from_the_endpoint(
        daily, monkeypatch, tmp_path):
    """THE LATENT BUG, daily copy — RED on the base.

    A T-stamp body with a usable "(in Ns)" fallback: the base's daily parser
    raises inside strptime with nothing catching it locally, the outer
    ``except Exception: return None`` answers None, and the shared counter
    is NEVER corrected from the endpoint's own numbers (2,001/2,000) — the
    swarm keeps starting members onto the spent key. The gate-slot entry the
    round loop uses must adopt them: used == 2001.
    """
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "4")
    D = daily["D"]
    D.count("kit", n=5)
    import delfin.agent.endpoint_gate as G
    gate = G.EndpointGate(KIT_URL, "m")
    assert gate.enabled
    G.report_result(gate, base_url=KIT_URL,
                    exception=RateLimited(DAILY_T_REL), first_byte_s=None)
    snap = D.snapshot("kit")
    assert snap["used"] == 2001, (
        "a T-stamp daily 429 states 2,001/2,000 and must move the counter "
        f"up to it; the counter says {snap['used']} — the body parsed to "
        "None and the swarm keeps starting members onto the spent key")


def test_daily_t_stamp_without_relative_records_its_reset(
        daily):
    """The brief's red case, daily copy — RED on the base (parse = None).

    ``parse_daily_429('... resets at 2026-12-24T13:00 UTC.')`` returns
    ``(epoch_of_that_instant, 2001, 2000)`` — the very stamp text the task
    names.
    """
    D = daily["D"]
    got = D.parse_daily_429(DAILY_T, now=EPOCH)
    assert got is not None, "a T-stamp daily body must parse"
    reset, used, limit = got
    assert reset == RESET_T, got
    assert (used, limit) == (2001, 2000), got
    # through the product entry the counter is corrected and the stated
    # instant is carried in the corrected snapshot, not dropped:
    snap = D.correct_from_429("kit", KIT_URL, DAILY_T, now=EPOCH)
    assert snap is not None and snap["used"] == 2001, snap
    assert snap["reset_epoch"] == RESET_T, snap


# ---------------------------------------------------------------------------
# 3. swarm: the tick's error-resume path (stages -> quota_reset_wait_s)
# ---------------------------------------------------------------------------

def test_swarm_t_stamp_waits_for_its_instant_not_the_flat_pause(frozen_clock):
    """THE LATENT BUG, swarm copy — RED on the base (returns None).

    A member's error line carries a T-stamp; ``quota_reset_wait_s`` must
    answer the seconds to the stated reset (3600 at the frozen clock), so
    the tick holds the resume for it. On the base it returns None — the
    stage reads that as "no reset stated" and resumes every 15 min into the
    outage. The parse is the value the tick's own branch keys on
    (``q is None or q <= 0.0`` spends the resume), so this pins the
    product decision, not a helper's mood.
    """
    from delfin.agent.swarm import stages
    parse = getattr(stages, "_quota_reset_wait_s")
    q = parse(QUOTA_WAIT_T, log_age_s=1000.0)
    assert q is not None, "a T-stamp reset must not read as 'no reset stated'"
    assert abs(q - (RESET_T - EPOCH)) <= 2.0, q


# ---------------------------------------------------------------------------
# 4. controls — green on BOTH sides (the bug is the T, not the parser)
# ---------------------------------------------------------------------------

def test_control_space_stamp_still_waits_for_its_instant_hourly(
        monkeypatch, tmp_path):
    from test_the_hourly_token_quota_429_is_waited_out import _drive, _make_client
    _client, client, _gate_root = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(time, "time", lambda: EPOCH)
    calls = {"n": 0}

    class RateLimited(Exception):
        status_code = 429

    def _create(**kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            exc = RateLimited(HOURLY_SPACE)
            exc.args = (HOURLY_SPACE,)
            raise exc
        from test_the_hourly_token_quota_429_is_waited_out import (
            _Chunk, _Choice, _Delta, _Stream, _Usage)
        return _Stream([_Chunk([_Choice(_Delta(content="ok"), finish="stop")],
                               usage=_Usage())])

    client.client.chat.completions.create = _create
    events = list(_drive(client))
    texts = "".join(getattr(ev, "text", "") for ev in events)
    assert "13:00" in texts, texts
    assert calls["n"] == 2


def test_control_space_stamp_still_corrects_the_daily_counter(
        daily, monkeypatch, tmp_path):
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "4")
    D = daily["D"]
    D.count("kit", n=5)
    import delfin.agent.endpoint_gate as G
    gate = G.EndpointGate(KIT_URL, "m")
    body = DAILY_T_REL.replace("2026-12-24T00:00", "2026-12-24 00:00")
    G.report_result(gate, base_url=KIT_URL,
                    exception=RateLimited(body), first_byte_s=None)
    assert D.snapshot("kit")["used"] == 2001


def test_control_space_stamp_still_prices_the_swarm_wait(frozen_clock):
    from delfin.agent.swarm import stages
    parse = getattr(stages, "_quota_reset_wait_s")
    q = parse(QUOTA_WAIT_T.replace("2026-12-24T13:00", "2026-12-24 13:00"),
              log_age_s=1000.0)
    assert q is not None and abs(q - (RESET_T - EPOCH)) <= 2.0, q
