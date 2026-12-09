"""Holds clear, endpoint-failed markers follow the launch, a real-run wait
cannot finalise, caps block per provider.

Rework of the w98 lander bundle (PR #993), from an independent review that
measured each defect with probes against the real tick (2026-12-03). Every
test drives the product entry points -- ``guard.tick()`` (the scheduler pass
the tick service runs), ``mcp_server.h_*`` (what ``delfin-agent swarm wave``
drives) and ``stages.advance`` (what the tick's stage step runs) -- against
real stand-in member processes (the same stand-in as the sibling suites:
real processes writing the same stream-json, no model, no network).

Which test is RED on the tree before the fix, and for which named reason:

* B1  an_unhealthy_hold_clears_when_the_model_answers_again -- the hold was
  written with until=0 and the recovery branch only `continue`d: one flaky
  member stopped a model forever, even after the same model answered the
  very next member.
* B1b an_unhealthy_hold_carries_a_real_expiry -- the same defect from the
  other side: until=0 can never expire.
* B2  the_queued_endpoint_hold_does_not_survive_the_drain_launch,
  a_stage_does_not_re_hold_a_member_whose_resume_is_queued -- the marker was
  unlinked BEFORE the caps check, the next tick's stage re-wrote it, and the
  drain's launch never removed it: the member ran on and stayed "held as
  endpoint-failed" to every later tick, invisible forever.
* B3  the_real_run_member_is_not_final_when_its_read_resume_had_no_room --
  the resume after the real runs let a WaitTimeout escape the thread, and
  the next advance marked the member final "after its real run" without its
  verdict ever reaching the model that ran the probes.
* S1  a_queued_resume_on_one_provider_does_not_block_another_provider_start,
  the_drain_skips_a_capped_provider_and_launches_the_next_one -- one capped
  provider's queued resume blocked fresh starts on every provider and froze
  the whole drain queue.
* S2  a_mass_failure_hold_does_not_spend_error_resumes,
  a_quota_error_that_names_its_reset_waits_for_the_reset -- the error path
  burned one of three error resumes per member per 15 min into an outage the
  tick had already called a hold, and re-tried a daily quota every quarter
  hour.
* S4  a_wait_ceiling_of_zero_means_no_ceiling -- ``wait_max_s: 0`` is
  documented as "the ceiling is off" but made every bounded wait give up at
  once.
* S5  an_error_resume_the_caps_queued_costs_no_error_resume -- a queued
  (not performed) resume was counted as performed; the ask path checks this,
  the error path did not.
* S6  a_resume_whose_launch_raises_leaves_the_queue -- one entry whose
  launch raised sat at the head and stopped every later resume forever.
* M1  one_tick_parses_each_member_log_at_most_twice -- ``_holds`` re-parsed
  every member log per model per tick (2 s a tick, ~10 s with several
  failing models).

Controls GREEN on BOTH sides (they must keep passing):
  a_resume_that_launches_clears_the_endpoint_hold
  a_plain_endpoint_error_still_gets_its_error_resume
  a_bounded_wait_still_gives_up_and_says_so
  the_drain_still_launches_the_head_when_its_provider_frees_up (in the S1
  pair: the same-provider ordering the old break kept)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, member_files, stages, wave
from delfin.agent.swarm import mcp_server as M

_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
if "error" in brief and "[review" not in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [], "text": "", "resumed_from": "",
                      "error": "HTTP 400 bad request id=12345"}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''

_QUOTA_ERR = ("HTTP 429 Daily request quota exceeded. Quota resets at "
              "{stamp} UTC")


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    state = {"cfg": dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                         max_load_per_core=1e9,
                         slice=f"delfin-test-{os.getpid()}.slice")}
    monkeypatch.setattr(wave, "settings", lambda: dict(state["cfg"]))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": state, "monkey": monkeypatch}


def _set_cfg(waves, **kw):
    waves["cfg"]["cfg"] = dict(waves["cfg"]["cfg"], **kw)


def _task(tid, brief="error", model="", provider=""):
    return {"id": tid, "brief": brief, "provider": provider, "model": model, "base": "main"}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _wait_live(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} never came up live")


def _plant(waves, run, tids, brief="error", model="", provider="", spent=False,
           stages_on=True):
    """A driven run whose listed members ENDED; ``spent`` leaves the error
    resumes at their ceiling -- the state the endpoint-failed hold is
    reached from."""
    tasks = [_task(t, brief, model, provider) for t in tids]
    out = M.h_start(run, tasks, str(waves["repo"]), stages_on=stages_on)
    assert '"error"' not in out, out
    for tid in tids:
        _wait_ended(run, tid)
    if spent:
        for tid in tids:
            (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")


def _keeper(waves, run, tid, provider):
    """A run whose one member is alive and stays alive (sleep:60): it holds
    a place at the provider's cap while the test asks for a resume."""
    out = M.h_start(run, [_task(tid, "sleep:60 done", "", provider)],
                    str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    _wait_live(run, tid)


def _age(run, tid, seconds):
    log = Path(wave.load_state(run)["agents"][tid]["log"])
    old = time.time() - seconds
    os.utime(log, (old, old))


def _stage_of(did, run):
    return (did.get("runs") or {}).get(run, {}).get("stage") or []


def _dids(did, run):
    return [row.get("did", "") for row in _stage_of(did, run)]


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    try:
        return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]
    except OSError:
        return []


# -- B1: the unhealthy hold must clear when the model answers again ----------

def test_an_unhealthy_hold_clears_when_the_model_answers_again(waves):
    """One member, one error 30 min old -> the tick calls the model
    unhealthy. A person resumes the member and the model ANSWERS (the
    session ends 'done'): the next tick must drop the hold -- its reason is
    over. On the base the hold carries until=0 and the recovery branch only
    skips the verdict, so every later tick still refuses to start anything
    on a model that demonstrably answers (review probe A)."""
    _plant(waves, "u1", ["m1"], model="modelX", spent=True)
    _age("u1", "m1", 30 * 60)
    did = guard.tick()
    assert did["model_holds"].get("modelX", {}).get("kind") == "unhealthy", did["model_holds"]
    # the model answers again: the resumed session ends 'done'
    out = wave.resume("u1", "m1", "the model answers again", after_stop=True,
                      wait_for_room=False)
    assert out.get("resumed"), out
    _wait_ended("u1", "m1")
    res = wave._last_result(Path(wave.load_state("u1")["agents"]["m1"]["log"]))
    assert res.get("stop_reason") == "done", res
    did2 = guard.tick()
    assert "modelX" not in did2["model_holds"], \
        f"the hold survived the model answering again: {did2['model_holds']}"
    assert guard.held("modelX") is None, "wave.start would still refuse the model"


def test_an_unhealthy_hold_carries_a_real_expiry(waves):
    """The same defect from the other side: the hold is written with
    until=0, which the tick's expiry loop can never pop -- a hold whose
    failing run later leaves the root freezes the model forever. The hold
    must carry an expiry that refreshes while the quiet continues (review
    B1)."""
    _plant(waves, "u2", ["m1"], model="modelY", spent=True)
    _age("u2", "m1", 30 * 60)
    did = guard.tick()
    row = did["model_holds"].get("modelY", {})
    assert row.get("kind") == "unhealthy", did["model_holds"]
    assert float(row.get("until") or 0.0) > 0.0, \
        "an unhealthy hold was written with until=0: nothing can ever clear it"


# -- B2: the endpoint-failed marker follows the launch -----------------------

def test_a_stage_does_not_re_hold_a_member_whose_resume_is_queued(waves):
    """A held member's resume is asked at a full provider cap, so it is
    queued; the next tick's stage sees the member's spent error state again.
    It must NOT write the endpoint_failed marker behind the queued resume:
    the member is on its way back and the marker makes it invisible to ask,
    real-run and final. On the base the stage re-wrote it (probe B, the
    middle beat)."""
    _plant(waves, "q1", ["m1"], provider="prov", spent=True)
    guard.tick()
    d = wave.run_dir("q1")
    assert (d / "m1.endpoint_failed").exists()          # the hold exists
    _keeper(waves, "q2", "live", "prov")
    _set_cfg(waves, provider_caps={"prov": 1})
    out = json.loads(M.h_resume("q1", "m1", "the model answers again", after_stop=True))
    assert out.get("queued"), out
    assert not (d / "m1.endpoint_failed").exists(), "the resume did not clear the hold"
    did = guard.tick()                                  # stage sees it again
    assert not (d / "m1.endpoint_failed").exists(), \
        (f"the stage re-held the member behind its queued resume; tick said "
         f"{_dids(did, 'q1')}")
    assert wave.resume_queued("q1", "m1")
    wave.stop("q2", "live")


def test_the_queued_endpoint_hold_does_not_survive_the_drain_launch(waves):
    """The review's probe B end-to-end through the real tick: held member,
    a person's resume at a full provider cap is queued, the next tick
    re-holds it (base) or does not (branch); the live member ends and the
    drain launches the resume. After that the marker must be gone -- on the
    base the stage's re-write stayed through the launch and every following
    tick answered 'held as endpoint-failed' for a member that was running
    and had answered."""
    _plant(waves, "k1", ["m1"], provider="prov", spent=True)
    guard.tick()
    d = wave.run_dir("k1")
    assert (d / "m1.endpoint_failed").exists()
    _keeper(waves, "k2", "live", "prov")
    _set_cfg(waves, provider_caps={"prov": 1})
    out = json.loads(M.h_resume("k1", "m1", "go on", after_stop=True))
    assert out.get("queued"), out
    did = guard.tick()                                  # stage beat (probe's re-hold)
    launched = [e for e in did.get("resumes", []) if e.get("resumed")]
    assert launched == [], "nothing should launch while prov is at its cap"
    wave.stop("k2", "live")                             # the place frees
    did2 = guard.tick()
    launched = [(e["run"], e["id"]) for e in did.get("resumes", []) if e.get("resumed")]
    launched2 = [(e["run"], e["id"]) for e in did2.get("resumes", []) if e.get("resumed")]
    assert ("k1", "m1") in launched + launched2, (did.get("resumes"), did2.get("resumes"))
    _wait_ended("k1", "m1")                             # the relaunched session answers
    did3 = guard.tick()
    assert not (d / "m1.endpoint_failed").exists(), \
        (f"the marker survived the drain's launch; tick said {_dids(did3, 'k1')} "
         "-- the member ran and answered, yet stayed invisible to every stage path")
    assert "held as endpoint-failed" not in " ".join(_dids(did3, "k1"))


def test_a_resume_that_launches_clears_the_endpoint_hold(waves):
    """Control, green on BOTH sides: a resume that launches right away lifts
    the endpoint-failed hold, exactly as before."""
    _plant(waves, "c0", ["m1"], spent=True)
    guard.tick()
    d = wave.run_dir("c0")
    assert (d / "m1.endpoint_failed").exists()
    out = wave.resume("c0", "m1", "the model answers again", after_stop=True,
                      wait_for_room=False)
    assert out.get("resumed"), out
    assert not (d / "m1.endpoint_failed").exists()
    _wait_ended("c0", "m1")


# -- S1: the queue blocks per provider, not everywhere -----------------------

def test_a_queued_resume_on_one_provider_does_not_block_another_provider_start(waves):
    """A resume queued under provider A's cap must not stop a fresh start
    on provider B: the claim the queue holds is on A's next free place, not
    on every provider's (probe C: one capped provider froze starts on all of
    them)."""
    _plant(waves, "s1", ["a1"], brief="done", provider="A")
    _keeper(waves, "s2", "live", "A")
    _set_cfg(waves, provider_caps={"A": 1})
    out = json.loads(M.h_resume("s1", "a1", "go"))
    assert out.get("queued"), out
    res = wave.start("s3", [_task("b1", brief="done", provider="B")],
                     str(waves["repo"]), wait=False)
    assert res["started"] == ["b1"], \
        f"A's queued resume blocked a start on B: {res}"
    wave.stop("s2", "live")


def test_the_drain_skips_a_capped_provider_and_launches_the_next_one(waves):
    """Queue head: provider A at its cap; behind it: provider B with room.
    The drain launches B's entry this tick and leaves A's at the head --
    A's cap is A's fact. On the base the head's no-room stopped the whole
    drain and B waited on A's provider forever. Control inside: with BOTH
    caps full the drain launches neither (ordering behind the head still
    holds)."""
    _plant(waves, "dA", ["a1"], brief="done", provider="A", stages_on=False)
    _plant(waves, "dB", ["b1"], brief="done", provider="B", stages_on=False)
    _keeper(waves, "dL", "liveA", "A")
    _keeper(waves, "dM", "liveB", "B")
    _set_cfg(waves, provider_caps={"A": 1, "B": 1})
    assert json.loads(M.h_resume("dA", "a1", "first")).get("queued")
    assert json.loads(M.h_resume("dB", "b1", "second")).get("queued")
    assert [e["id"] for e in wave.resume_queue()] == ["a1", "b1"], wave.resume_queue()
    did_both = guard.tick()
    assert [e for e in did_both.get("resumes", []) if e.get("resumed")] == [], \
        "with both providers at their caps the drain must launch neither"
    _set_cfg(waves, provider_caps={"A": 1})              # B's room comes back
    did = guard.tick()
    launched = [(e["run"], e["id"]) for e in did.get("resumes", []) if e.get("resumed")]
    assert launched == [("dB", "b1")], did.get("resumes")
    assert [e["id"] for e in wave.resume_queue()] == ["a1"], \
        "A's entry must stay at the head of the queue"
    wave.stop("dL", "liveA")
    wave.stop("dM", "liveB")


# -- S2: the error path honours the hold and the quota's own reset -----------

def test_a_mass_failure_hold_does_not_spend_error_resumes(waves):
    """Two members on a mass failure, quiet past the error-resume pause:
    the stage must NOT consume one of their three error resumes into the
    outage -- the tick already called the model down. It says 'held' and
    leaves the counter alone; the hold expires on its own. On the base each
    member burned a resume per 15 min during the hold (probe D)."""
    _plant(waves, "h1", ["m1", "m2"], model="modelZ")
    did = guard.tick()
    assert did["model_holds"].get("modelZ", {}).get("kind") == "mass-failure"
    for tid in ("m1", "m2"):
        _age("h1", tid, 1000)                        # quiet past 15 min
    did2 = guard.tick()
    assert not any(x.startswith("resumed") for x in _dids(did2, "h1")), \
        f"the stage resumed members on a held model: {_dids(did2, 'h1')}"
    assert any(x == "held" for x in _dids(did2, "h1")), _dids(did2, "h1")
    for tid in ("m1", "m2"):
        p = wave.run_dir("h1") / f"{tid}.error_resumes"
        n = p.read_text() if p.exists() else "0"
        assert n == "0", f"{tid}'s error resume was spent during the hold ({n})"
    assert not wave.alive(wave.load_state("h1")["agents"]["m1"]["pid"])


def test_a_quota_error_that_names_its_reset_waits_for_the_reset(waves):
    """A 429 that states its daily-quota reset at +6 h: the stage waits for
    THAT, not the flat quarter hour -- a retry every 15 min into a quota
    that returns in six hours spends all three error resumes inside the
    outage. The counter stays at zero and the tick says what it waits for.
    On the base the member was resumed (and its counter spent) after 15
    min regardless of the stated reset."""
    reset = (datetime.now(timezone.utc) + timedelta(hours=6)).strftime("%Y-%m-%d %H:%M")
    err = _QUOTA_ERR.format(stamp=reset)
    parse = getattr(stages, "_quota_reset_wait_s", None)
    assert callable(parse), "the stage has no quota-reset parser at all"
    q = parse(err, log_age_s=1000.0)
    assert q is not None and 5.5 * 3600 < q < 6.1 * 3600, q
    # the product path: a member whose log carries exactly that error
    _plant(waves, "z1", ["m1"])                       # brief error -> 400 first
    log = Path(wave.load_state("z1")["agents"]["m1"]["log"])
    line = json.dumps({"type": "result", "stop_reason": "error",
                       "session_id": "quota", "tool_calls": [], "text": "",
                       "resumed_from": "", "error": err})
    log.write_text(line + "\n")
    _age("z1", "m1", 1000)
    did = guard.tick()
    assert any(x == "held for the quota reset" for x in _dids(did, "z1")), \
        _dids(did, "z1")
    p = wave.run_dir("z1") / "m1.error_resumes"
    assert (not p.exists()) or p.read_text() == "0", "the quota retries burned a resume"


def test_a_plain_endpoint_error_still_gets_its_error_resume(waves):
    """Control, green on BOTH sides: an ordinary aged endpoint error with
    no hold and no stated reset gets its error resume as always."""
    _plant(waves, "c1", ["m1"])
    _age("c1", "m1", 1000)
    did = guard.tick()
    assert any(x.startswith("resumed after an endpoint error") for x in _dids(did, "c1")), \
        _dids(did, "c1")
    assert (wave.run_dir("c1") / "m1.error_resumes").read_text() == "1"
    _wait_ended("c1", "m1")


# -- S5: a queued error resume is not a performed one -------------------------

def test_an_error_resume_the_caps_queued_costs_no_error_resume(waves):
    """The error resume launches through the same caps; with the provider
    full the resume is QUEUED, not performed -- and the counter must roll
    back, the way the WaitTimeout branch already does. The tick's drain
    launches it without spending a second resume on it. On the base the
    counter stayed incremented (the ask path checks this, the error path
    did not)."""
    _plant(waves, "e1", ["m1"], provider="prov")
    _keeper(waves, "e2", "live", "prov")
    _set_cfg(waves, provider_caps={"prov": 1})
    _age("e1", "m1", 1000)
    did = guard.tick()
    assert any(x == "error resume queued" for x in _dids(did, "e1")), _dids(did, "e1")
    assert (wave.run_dir("e1") / "m1.error_resumes").read_text() == "0", \
        "a queued resume was counted as performed"
    assert wave.resume_queued("e1", "m1")
    wave.stop("e2", "live")


# -- S6: a broken queue entry cannot freeze the queue ------------------------

def test_a_resume_whose_launch_raises_leaves_the_queue(waves, monkeypatch):
    """A queue entry whose launch raises is dropped WITH the reason: kept at
    the head it stopped every later resume forever. On the base the raise
    escaped the drain (the tick said so as an error row) and the entry stayed
    in the queue for good."""
    _plant(waves, "f1", ["m1"], provider="prov", stages_on=False)
    _keeper(waves, "f2", "live", "prov")
    _set_cfg(waves, provider_caps={"prov": 1})
    assert json.loads(M.h_resume("f1", "m1", "go on", after_stop=True)).get("queued")
    _set_cfg(waves, provider_caps={})                   # room comes back...
    real = wave._launch_resume

    def exploding(run, tid, **kw):
        if tid == "m1":
            raise wave.WaveError("the worktree is gone")
        return real(run, tid, **kw)

    monkeypatch.setattr(wave, "_launch_resume", exploding)
    did = guard.tick()
    assert wave.resume_queue() == [], \
        f"a broken entry stayed at the head of the queue: {wave.resume_queue()}"
    kinds = [e.get("kind") for e in _events("f1")]
    assert "resume_launch_failed" in kinds, kinds
    monkeypatch.setattr(wave, "_launch_resume", real)
    wave.stop("f2", "live")


# -- S4: wait_max_s <= 0 means the ceiling is off -----------------------------

def test_a_wait_ceiling_of_zero_means_no_ceiling(waves):
    """Documented meaning of ``wait_max_s: 0`` (wave._DEFAULTS note): the
    ceiling is off. With the room gate closed the resume must keep waiting
    -- and launch the moment room returns -- not give up at once. On the
    base every bounded wait raised WaitTimeout immediately."""
    _plant(waves, "w1", ["m1"], brief="done", stages_on=False)
    _set_cfg(waves, wait_max_s=0.0)
    gate = {"open": False}
    waves["monkey"].setattr(wave, "_room",
                            lambda cfg: (True, "") if gate["open"] else (False, "load test"))
    box: dict = {}

    def go():
        try:
            box["out"] = wave.resume("w1", "m1", "go", poll_s=0.05)
        except BaseException as exc:                    # noqa: BLE001 -- report it
            box["err"] = repr(exc)[:200]

    t = threading.Thread(target=go, daemon=True)
    t.start()
    time.sleep(1.0)                                     # way past 'at once'
    assert box.get("err") is None, f"a ceiling of 0 gave up immediately: {box['err']}"
    gate["open"] = True
    t.join(timeout=10.0)
    assert not t.is_alive(), "the wait never noticed the room"
    assert box["out"].get("resumed"), box


def test_a_bounded_wait_still_gives_up_and_says_so(waves):
    """Control, green on BOTH sides: a POSITIVE ceiling is still a ceiling:
    with the gate shut the resume gives up inside it and names it."""
    _plant(waves, "w2", ["m1"], brief="done", stages_on=False)
    _set_cfg(waves, wait_max_s=0.3)
    waves["monkey"].setattr(wave, "_room", lambda cfg: (False, "load test"))
    with pytest.raises(wave.WaitTimeout) as exc:
        wave.resume("w2", "m1", "go", poll_s=0.05)
    assert "wait_max_s" in str(exc.value)


# -- B3: a real run whose read-resume had no room is not final ----------------

def test_the_real_run_member_is_not_final_when_its_read_resume_had_no_room(waves, monkeypatch):
    """The probes ran (the real-run step produced its result), but the
    resume that lets the member READ them never happened -- no room. The
    next advance must NOT mark the member final 'after its real run': the
    verdict never reached the model that ran the probes. The stage rolls the
    final marker back and retries the delivery; the member goes final only
    once a session has actually received the note (review probe B3). On the
    base the WaitTimeout escaped the real-run thread and the next advance
    finalised the member."""
    _plant(waves, "p1", ["m1"], brief="done")
    wt = Path(wave.load_state("p1")["agents"]["m1"]["worktree"])
    member_files.mkdir(wt, "scratch")
    member_files.write_bytes(wt, "scratch/realrun.json",
                             json.dumps([{"name": "probe", "prompt": "hi",
                                          "files": []}]).encode())
    monkeypatch.setattr(stages.realrun, "run", lambda run, tid: {"sides": 1})
    _set_cfg(waves, wait_max_s=1.0)
    waves["monkey"].setattr(wave, "_room", lambda cfg: (False, "load test"))
    busy: set = set()
    stages.advance("p1", busy)                           # starts the real run
    deadline = time.time() + 30
    while busy and time.time() < deadline:
        time.sleep(0.05)
    d = wave.run_dir("p1")
    assert (d / "m1.realrun_read_pending").exists(), \
        "the owed read-resume is not recorded as pending"
    assert not (d / "m1.realrun").exists(), \
        "the realrun marker stands although the read-resume never happened"
    did = stages.advance("p1", busy)                     # retry: still no room
    assert not any(row.get("did") == "final" for row in did), \
        f"the member was finalised without its verdict reaching it: {did}"
    # the room returns: the delivery is retried and reaches the session
    waves["monkey"].setattr(wave, "_room", lambda cfg: (True, ""))
    did2 = stages.advance("p1", busy)
    assert any(row.get("did") == "real run read delivered" for row in did2), did2
    assert not any(row.get("did") == "final" for row in did2), \
        "final must wait for the session that read the note to end"
    _wait_ended("p1", "m1")
    did3 = stages.advance("p1", busy)
    assert any(row.get("did") == "final" for row in did3), did3
    assert "after its real run" in json.dumps(did3)


# -- M1: the tick reads each member log at most twice -------------------------

def test_one_tick_parses_each_member_log_at_most_twice(waves, monkeypatch):
    """``_holds`` read every log twice per tick (once for the failures, once
    again per model); with several failing models a tick cost ~10 s. One
    tick now reads each member log at most twice: once for the hold
    computation (ONE scan, whatever the number of models) and once for the
    run's events. On the base a member's log was parsed three times."""
    _plant(waves, "m1r", ["a", "b"], model="modelW", stages_on=False)
    _plant(waves, "m2r", ["c"], model="modelV", stages_on=False)
    counts: dict = {}
    real = wave._last_result

    def counting(log):
        counts[str(log)] = counts.get(str(log), 0) + 1
        return real(log)

    monkeypatch.setattr(wave, "_last_result", counting)
    did = guard.tick()
    assert did.get("model_holds") is not None            # the tick ran
    over = {k.split("/")[-1]: v for k, v in counts.items() if v > 2}
    assert not over, f"one tick parsed these logs more than twice: {over}"
