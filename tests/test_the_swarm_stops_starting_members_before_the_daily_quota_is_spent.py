"""The swarm counts its KIT requests per day and stops starting members
before the quota is gone, through the product entry points (the client's
request round, the MCP wave start/status/tick handlers the CLI drives --
never a helper alone).

Field case (2026-12-01/02): the KIT toolbox allows 2,000 requests per day
per key, resetting 00:00 UTC. With 3 KIT seats the quota was gone by
mid-morning; every KIT member after it died at its FIRST request with
``429 Daily request quota exceeded: 2,001 / 2,000 requests today. Quota
resets at <time>``, landers among them, and the tick's resume drain kept
re-launching them onto the spent key, burning all three error resumes
inside the outage.

Package kq1:
1. a per-provider daily request counter shared by every DELFIN process of
   the account (same runtime dir + locking as the endpoint gate), fed from
   the round loop's gate-slot call, corrected from a daily-429 that states
   the endpoint's own numbers (which only move UP);
2. the tick (and ``wave start``) refuses a NEW member while the provider's
   remaining requests for today sit at or below a reserve (default 10%),
   and ``wave status`` says so; running members are never touched;
3. the resume drain keeps a queued resume queued over the outage and
   launches it after the reset instead of feeding it to the 429.

Red on the base for the named reason: ``delfin.agent.daily_quota`` does not
exist there (every test below dies at the fixture import), the round loop
counts nothing, the tick starts KIT members at 1,995/2,000, and the drain
launches onto the spent key. The control cases (provider with room,
untracked provider, plain-429 halving) pass on both sides.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import pytest

from delfin.agent.swarm import guard, mcp_server as M, wave

_MEMBER = r'''
import json, os, subprocess, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [], "text": "brief was: " + brief[:200],
                  "resumed_from": ""}), flush=True)
'''

# The verbatim measured body (field case 2026-12-01).
KIT_DAILY_429 = ("429 Daily request quota exceeded: 2,001 / 2,000 requests "
                 "today. Quota resets at 2029-01-01 00:00 UTC (in 43251s).")

KIT_URL = "https://ki-toolbox.scc.kit.edu/api/v1"   # == model_capabilities


class Boom(Exception):
    """What the fake endpoint's create() raises."""


@pytest.fixture
def daily(tmp_path, monkeypatch):
    """A private runtime dir for the counter + empty settings, so the
    provider table is exactly the shipped defaults (kit: 2,000 / 00:00
    UTC, reserve 10%). Patching rundir (not just the env) is what makes
    BOTH endpoint_gate and daily_quota write here, never the real
    ~/delfin_service."""
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    import delfin.agent.service.rundir as rundir
    monkeypatch.setattr(rundir, "ensure_runtime_dir", lambda *a, **k: rt)
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda: {})
    import delfin.agent.daily_quota as D
    return {"rt": rt, "D": D}


def _seed(D, provider: str, used: int) -> None:
    """Add ``used`` counted requests today on one provider -- through the
    module's own count(), the same entry the round loop uses. Returns the
    day's total after seeding (the count accumulates by design)."""
    got = D.count(provider, n=used)
    assert got == (D.snapshot(provider)["used"]), got


# ---------------------------------------------------------------------------
# 1. the round loop counts every request through the product client
# ---------------------------------------------------------------------------

def _make_client(monkeypatch, tmp_path, **kw):
    """A real DelfinClient whose endpoint only ever errors, so each
    stream_message drives real request rounds through the gate slot."""
    import delfin.agent.model_capabilities as mc
    import delfin.agent.api_client as A

    caps = mc.ModelCapabilities(model="m", provider=kw.get("provider", "kit"),
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)

    class _Completions:
        def create(self, **kwargs):
            raise Boom("connection reset by peer")

    class _Chat:
        completions = _Completions()

    class _FakeOpenAI:
        chat = _Chat()

    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "0")
    monkeypatch.setattr(A._doc_executor, "_ensure_loaded", lambda: False)
    monkeypatch.setattr(A._doc_executor, "_ensure_calc_loaded", lambda: False)
    import delfin.agent.mcp_client as mcp
    monkeypatch.setattr(mcp, "get_registry",
                        lambda *a, **k: type("R", (), {
                            "discover_all": lambda s: [],
                            "discover_resources": lambda s: [],
                            "discover_prompts": lambda s: []})())
    monkeypatch.setattr(A.time, "sleep", lambda *a, **k: None)
    client = A.create_client(backend="api", cwd=str(tmp_path), **kw)
    client.client = _FakeOpenAI()
    return A, client


def _drive(client):
    try:
        return [ev for ev in client.stream_message(
            "sys", [{"role": "user", "content": "go"}], max_tokens=10)]
    except Exception:
        return None


def test_every_request_round_through_the_client_counts_once(
        daily, monkeypatch, tmp_path):
    """The KIT client through the product: the counter sees the rounds and
    keeps counting across drives. On the base there is no counter at all
    (the fixture import already dies there)."""
    A, client = _make_client(monkeypatch, tmp_path, provider="kit",
                             api_key="k", model="m")
    assert client._base_url == KIT_URL
    before = daily["D"].snapshot("kit")["used"]
    _drive(client)
    after = daily["D"].snapshot("kit")["used"]
    assert after > before, (before, after)
    _drive(client)
    assert daily["D"].snapshot("kit")["used"] > after


def test_a_kit_endpoint_shares_the_kit_counter_and_a_foreign_one_is_untracked(
        daily, monkeypatch, tmp_path):
    """Keying through the product: the KIT endpoint feeds the KIT counter
    (host rule == api_client's); a foreign base_url is untracked and feeds
    nothing, and a second client on the same runtime dir shares the count
    (that is the "all processes of the account" property)."""
    A, kit1 = _make_client(monkeypatch, tmp_path, provider="kit",
                           api_key="k", model="m")
    _drive(kit1)
    u1 = daily["D"].snapshot("kit")["used"]
    assert u1 >= 1
    A, kit2 = _make_client(monkeypatch, tmp_path, provider="ollama",
                           api_key="k", model="m", ollama_host=KIT_URL)
    _drive(kit2)
    assert daily["D"].snapshot("kit")["used"] > u1   # same counter, other client
    A, foreign = _make_client(monkeypatch, tmp_path, provider="ollama",
                              api_key="k", model="m",
                              ollama_host="http://127.0.0.1:9/v1")
    _drive(foreign)
    assert daily["D"].snapshot("", base_url="http://127.0.0.1:9/v1") is None


def test_a_daily_429_corrects_the_counter_up_and_does_not_halve_the_gate(
        daily, monkeypatch):
    """The endpoint's own numbers (2,001/2,000) replace a smaller local
    count, and the shared adaptive limit is NOT halved: the key is spent,
    not the endpoint congested. CONTROL in the same test: a plain
    congestion 429 still halves (passes on main too)."""
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "4")
    daily["D"].count("kit", n=5)
    import delfin.agent.endpoint_gate as G
    gate = G.EndpointGate(KIT_URL, "m")
    assert gate.enabled
    lim0 = gate.current_limit()

    class RateLimited(Exception):
        status_code = 429

    G.report_result(gate, base_url=KIT_URL,
                    exception=RateLimited(KIT_DAILY_429), first_byte_s=None)
    snap = daily["D"].snapshot("kit")
    # The endpoint said 2,001/2,000; the limit never sits below the used
    # count (remaining stays >= 0), so 2,001 is the floor it stores.
    assert snap["used"] == 2001 and snap["limit"] == 2001
    assert gate.current_limit() == lim0              # not punished
    G.report_result(gate, base_url=KIT_URL,
                    exception=RateLimited("429 too many requests"),
                    first_byte_s=None)
    assert gate.current_limit() < lim0               # plain congestion: halves
    assert daily["D"].snapshot("kit")["used"] == 2001  # unchanged by it


def test_the_hourly_quota_body_is_not_mistaken_for_the_daily_one(daily):
    """The two KIT quotas share the word "quota": only the DAILY request
    body feeds the daily counter; the hourly token body parses to None."""
    hourly = ("Hourly token quota exceeded: 6,233,280 / 6,000,000 free "
              "tokens used. Quota resets at 2029-01-01 22:00 UTC (in 410s).")
    assert daily["D"].parse_daily_429(hourly) is None
    got = daily["D"].parse_daily_429(KIT_DAILY_429, now=1_767_000_000.0)
    assert got is not None and got[1] == 2001 and got[2] == 2000
    # The hourly body never moves the counter either:
    daily["D"].correct_from_429("", KIT_URL, hourly)
    assert daily["D"].snapshot("kit")["used"] == 0


# ---------------------------------------------------------------------------
# 2. the tick / start refuse a new member below the reserve
# ---------------------------------------------------------------------------

@pytest.fixture
def waves(tmp_path, monkeypatch, daily):
    """A waves root + git repo (stand-in members, no model, no network);
    the runtime dir of the ``daily`` fixture keeps the counter hermetic."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(
        wave, "member_argv",
        lambda run, task, session="", cfg=None, python=None:
        [sys.executable, str(member), "-p", task["brief"], "--cwd",
         str(wave.run_dir(run) / task["id"])]
        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def _task(tid, provider="kit", brief="sleep:0.02", **kw):
    t = {"id": tid, "brief": brief, "provider": provider, "model": "",
         "base": "main"}
    t.update(kw)
    return t


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def test_a_spent_provider_starts_no_new_member(daily, waves):
    """KIT at 1,995/2,000 (reserve 200): start launches NOTHING, and wave
    status says WHY. On main the member starts (and would die at the key)
    and the status carries no such line."""
    _seed(daily["D"], "kit", 1995)
    out = json.loads(M.h_start("spent", [_task("a")], str(waves["repo"]),
                               stages_on=False))
    st = wave.load_state("spent")
    assert not st["agents"], out                    # nothing launched here
    status = json.loads(M.h_status("spent"))
    holds = status.get("daily_quota_holds") or {}
    assert "kit" in holds, status
    assert "1995/2000" in holds["kit"], holds


def test_a_provider_with_room_starts_normally(daily, waves):
    """CONTROL (passes on main too): KIT at 500/2,000 starts as always;
    the counter only bites below the reserve."""
    _seed(daily["D"], "kit", 500)
    out = json.loads(M.h_start("room", [_task("a")], str(waves["repo"]),
                               stages_on=False))
    assert "error" not in json.dumps(out).lower(), out
    _wait_ended("room", "a")
    assert not (json.loads(M.h_status("room"))
                .get("daily_quota_holds") or {}).get("kit")


def test_an_untracked_provider_starts_normally(daily, waves):
    """CONTROL (passes on main too): a provider with no daily quota
    configured leaves the start path untouched."""
    out = json.loads(M.h_start("untracked", [_task("a", provider="")],
                               str(waves["repo"]), stages_on=False))
    assert "error" not in json.dumps(out).lower(), out
    _wait_ended("untracked", "a")


def test_status_shows_every_held_provider_without_a_cap(
        daily, monkeypatch):
    """No display cap: with five tracked providers all below their reserve,
    status_lines returns all five."""
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda: {"agent": {
        "daily_quota": {p: {"limit": 10, "reset_utc": "00:00"}
                        for p in ("kit", "alpha", "bravo", "charlie",
                                  "delta")}}})
    for p in ("kit", "alpha", "bravo", "charlie", "delta"):
        _seed(daily["D"], p, 9)
    lines = daily["D"].status_lines()
    assert set(lines) == {"alpha", "bravo", "charlie", "delta", "kit"}, lines


# ---------------------------------------------------------------------------
# 3. the resume drain waits the outage out instead of feeding it members
# ---------------------------------------------------------------------------

def test_a_queued_resume_is_not_launched_onto_the_spent_key(
        daily, waves, monkeypatch):
    """An ended KIT member with a resume queued: the product tick does NOT
    launch it while KIT sits at its reserve, and launches it once the day
    rolls. On main the drain launches immediately, into the 429."""
    _seed(daily["D"], "kit", 500)
    M.h_start("dr", [_task("a")], str(waves["repo"]), stages_on=False)
    _wait_ended("dr", "a")
    wave._queue_resume("dr", "a", note="test", fresh=False,
                       after_stop=False, why="test")
    _seed(daily["D"], "kit", 1495)                  # 500 + 1495 = 1995
    did = json.loads(M.h_tick())
    assert wave.resume_queued("dr", "a"), did       # still queued here
    assert not any(r.get("id") == "a" for r in did.get("resumes", [])), did
    # The day rolls (the same roll the clock drives after the reset):
    monkeypatch.setattr(daily["D"], "_quota_day",
                        lambda now, h, m: "2999-01-01")
    did2 = json.loads(M.h_tick())
    assert any(r.get("id") == "a" for r in did2.get("resumes", [])), did2
    assert not wave.resume_queued("dr", "a")
    _wait_ended("dr", "a", timeout=30)
