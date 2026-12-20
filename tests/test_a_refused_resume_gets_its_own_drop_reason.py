"""A resume the rules refused gets its own drop reason, end to end.

PACKAGE rrd. The defect: when the rules refuse to resume a member -- a person's
stop, a member already running, a stop the caller did not lift -- the answer
carries a sentence and ``events.jsonl`` carries NOTHING, and the tick's drain
drops a queue entry with the generic word ``"launched"``. A person reading
``wave status`` or the event log therefore could not tell a refused resume from
one that launched, one that is merely queued, or a member that finished or
failed: four different facts, one silence.

What is driven, and why that entry point: the verb people and orchestrators
actually type -- ``delfin-agent swarm wave resume``, i.e.
``cli_swarm.main(["wave", "resume", ...])``, which is the same code path the MCP
``wave_resume`` tool runs (``M.h_resume``) -- and ``M.h_status`` / the tick's
own ``guard.tick()`` for the reading side. No case calls the classifier or the
recorder directly: those are helpers, and a test of a helper proves the helper
exists, not that a refusal reaches it.

The refusal driven here is a PERSON'S STOP, because it is the one refusal a
test can set up deterministically with no model, no network and no timing: the
member is stopped by a person, so ``wave.resume`` refuses it by the rule it
keeps in one place. The member is the stand-in the sibling suites use -- a real
Python process writing real stream-json, launched by the product's own
``wave.start`` into a real git worktree.

RED on the base for the reason it names: there the refusal records no event, so
``events.jsonl`` holds no ``resume_refused`` line and ``wave status`` holds no
``resume_refusals`` key -- ``test_a_refused_resume_is_its_own_event`` and
``test_a_refused_resume_is_visible_in_wave_status`` fail on ``KeyError``/
empty-list assertions there. The two controls pass on BOTH sides and are what
keeps the change honest: a resume that really launches must NOT be reported as
a refusal, and one that is merely queued for room must not either.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, wave
from delfin.agent.swarm import mcp_server as M

#: The one drop reason, as a LITERAL on purpose. This file must fail on the base
#: for the BEHAVIOUR it names (no event is recorded), never for an import the
#: base cannot satisfy: a collection error would "prove" nothing about the
#: defect. ``test_the_constant_is_the_shipped_one`` pins this literal to the
#: product's own constant, so it cannot drift away from it.
RESUME_REFUSED = "refused: not resumed"

_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}], "text": "ok"}), flush=True)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repo with main, and members that are the stand-in.

    Nothing here reads this machine: the envelope, the login-node refusal and
    the systemd calls are answered quiet, and the member is a Python script
    instead of a model session.
    """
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
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg}


def _task(tid, brief="sleep:0.05 done"):
    return {"id": tid, "brief": brief, "base": "main"}


def _start(waves, run, tid):
    """Start one member through the product's own start and wait for it to
    end, so the run holds a real worktree, branch and log."""
    out = M.h_start(run, [_task(tid)], str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    deadline = time.time() + 30
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _events(run, kind):
    path = wave.run_dir(run) / "events.jsonl"
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return []
    return [e for e in (json.loads(x) for x in lines if x.strip())
            if e.get("kind") == kind]


def _verb(*argv):
    """The verb a person types, through the product's entry point."""
    return cli_swarm.main(["wave", *argv])


# -- the change: a refusal is its own event ----------------------------------

def test_a_refused_resume_is_its_own_event(waves, capsys):
    """A person stops the member, then asks the verb to resume it without
    lifting the stop. The rules refuse -- and the refusal is recorded as
    ``resume_refused`` carrying the one constant, with the answer's own
    sentence beside it, instead of leaving no trace at all.

    RED on the base: ``wave.resume`` returns the sentence and records nothing,
    so the run's log holds no event of this kind (measured: 0).
    """
    _start(waves, "rrd", "a")
    wave.stop("rrd", "a")                     # a person's stop mark
    assert wave.stopped_by_a_person("rrd", "a"), "the case's premise: the stop holds"

    rc = _verb("resume", "rrd", "a", "--note", "go on")
    answer = json.loads(capsys.readouterr().out)
    assert rc == 0, rc
    assert answer["resumed"] is False, answer
    assert answer["why"] == "stopped by a person", answer

    recorded = _events("rrd", "resume_refused")
    assert len(recorded) == 1, f"{len(recorded)} resume_refused events: {recorded}"
    ev = recorded[0]
    assert ev["id"] == "a", ev
    assert ev["reason"] == RESUME_REFUSED, ev
    # The answer's own word, not a paraphrase: "stopped by a person" is what
    # tells this refusal apart from a member that is merely still running.
    assert ev["why"] == "stopped by a person", ev
    # And the answer names what was recorded, so the caller can see it landed.
    assert answer["refusal"]["recorded"] is True, answer


def test_a_refused_resume_is_visible_in_wave_status(waves, capsys):
    """``wave status`` reports the refusal: the key is always there, and after
    a refusal it names the member, the constant and the sentence.

    RED on the base: ``wave.status`` has no such key (measured: KeyError), so
    the verb a person reads their run with could not tell them a resume had
    been refused.
    """
    _start(waves, "rrd2", "a")
    before = json.loads(M.h_status("rrd2"))
    assert before.get("resume_refusals") == [], before.get("resume_refusals")

    wave.stop("rrd2", "a")
    _verb("resume", "rrd2", "a")
    capsys.readouterr()

    status = json.loads(M.h_status("rrd2"))
    assert "resume_refusals" in status, sorted(status)
    rows = status["resume_refusals"]
    assert [r["id"] for r in rows] == ["a"], rows
    assert rows[0]["reason"] == RESUME_REFUSED, rows
    assert rows[0]["why"] == "stopped by a person", rows


def test_the_constant_is_the_shipped_one(waves, capsys):
    """The literal this file asserts against is the product's own constant, and
    a refusal the verb records carries it.

    Why both halves: the literal above is what lets this file fail on the base
    for the BEHAVIOUR (no event) instead of for an import, so something has to
    tie it to the shipped string -- otherwise the two could drift and these
    cases would pass while the product wrote a different reason. The import is
    inside the test for the same reason: a module-level one made the whole file
    a collection error on the base, which proves nothing.

    RED on the base: the module is not there at all.
    """
    from delfin.agent.swarm import resume_refusal

    assert resume_refusal.RESUME_REFUSED == RESUME_REFUSED
    _start(waves, "rrd4", "a")
    wave.stop("rrd4", "a")
    _verb("resume", "rrd4", "a")
    capsys.readouterr()
    assert [e["reason"] for e in _events("rrd4", "resume_refused")] == [
        resume_refusal.RESUME_REFUSED]


def test_the_refusal_is_recorded_once_not_once_per_ask(waves, capsys):
    """Asking again is not a second refusal: a person retypes the verb and a
    stage retries, and neither is new evidence. The record says one refusal,
    the way ``roster.refuse_start`` records a start refusal once."""
    _start(waves, "rrd3", "a")
    wave.stop("rrd3", "a")
    for _ in range(3):
        _verb("resume", "rrd3", "a")
        capsys.readouterr()
    assert len(_events("rrd3", "resume_refused")) == 1


def test_a_refusal_repeated_after_a_launch_is_a_second_event(waves, capsys):
    """Refused "still running", then launched, then refused again: 2 events.

    RED on the base: the module is absent there and no ``resume_refused`` event
    is written at all. RED on the old dedup: it suppressed a refusal whose
    member and reason matched ANY earlier refusal -- so the refusal after the
    launch was dropped and the run reported one refusal where two facts had
    happened. What is suppressed is only the same sentence still standing as
    the newest thing said about the member (the retype case above).
    """
    out = M.h_start("rrd5", [_task("a", "sleep:2 done")], str(waves["repo"]),
                    stages_on=False)
    assert '"error"' not in out, out
    # Refused while the member is still running: the first refusal.
    _verb("resume", "rrd5", "a")
    first = json.loads(capsys.readouterr().out)
    assert first["resumed"] is False and first["why"] == "still running", first
    assert len(_events("rrd5", "resume_refused")) == 1

    # The member ends on its own, then a resume LAUNCHES it: the ``resumed``
    # event in between is what makes the next refusal a new fact.
    deadline = time.time() + 30
    while time.time() < deadline:
        a = wave.load_state("rrd5")["agents"].get("a")
        if a and not wave.alive(a["pid"]):
            break
        time.sleep(0.05)
    else:
        raise AssertionError("rrd5/a did not end")
    _verb("resume", "rrd5", "a", "--note", "sleep:30 go on")
    launched = json.loads(capsys.readouterr().out)
    assert launched["resumed"] is True, launched
    assert len(_events("rrd5", "resumed")) == 1

    # Running again: the SAME sentence comes back, and it is a second event.
    deadline = time.time() + 30
    while time.time() < deadline:
        a = wave.load_state("rrd5")["agents"].get("a")
        if a and wave.member_alive(a):
            break
        time.sleep(0.05)
    _verb("resume", "rrd5", "a")
    second = json.loads(capsys.readouterr().out)
    assert second["resumed"] is False and second["why"] == "still running", second
    evs = _events("rrd5", "resume_refused")
    assert len(evs) == 2, f"{len(evs)} resume_refused events: {evs}"
    assert [e["why"] for e in evs] == ["still running", "still running"]
    wave.stop("rrd5", "a")


# -- controls: green on BOTH sides, and they are what makes the change honest -

def test_a_resume_that_launches_is_not_a_refusal(waves, capsys):
    """CONTROL (passes on the base too): a member that ended by itself is
    resumed normally. The launch is not a refusal, so the verb records none --
    otherwise every ordinary resume would be reported as one and the new
    reason would mean nothing."""
    _start(waves, "ok1", "a")
    rc = _verb("resume", "ok1", "a", "--note", "sleep:60 go on")
    answer = json.loads(capsys.readouterr().out)
    assert rc == 0, answer
    assert answer["resumed"] is True, answer
    assert _events("ok1", "resume_refused") == []
    # ``.get``, not ``[...]``: a CONTROL must pass on BOTH sides, and the base
    # has no such key at all. An absence is the right reading here -- no refusal
    # was recorded, so no row reports one.
    assert not json.loads(M.h_status("ok1")).get("resume_refusals"), \
        json.loads(M.h_status("ok1"))
    wave.stop("ok1", "a")


def test_a_resume_queued_for_room_is_not_a_refusal(waves, capsys, monkeypatch):
    """CONTROL (passes on the base too): with the provider at its cap the
    resume is QUEUED -- it has not been refused, it is waiting for a place,
    and the tick launches it. Reporting it as a refusal would send a person
    looking for a decision nobody made."""
    _start(waves, "q1", "a")
    out = M.h_start("q2", [_task("live", "sleep:60 done")],
                    str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    deadline = time.time() + 30
    while time.time() < deadline:
        a = wave.load_state("q2")["agents"].get("live")
        if a and wave.alive(a["pid"]):
            break
        time.sleep(0.05)
    cfg = dict(waves["cfg"], provider_caps={"": 1})
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))

    rc = _verb("resume", "q1", "a", "--note", "go on")
    answer = json.loads(capsys.readouterr().out)
    assert rc == 0, answer
    assert answer.get("queued") is True, answer
    assert _events("q1", "resume_refused") == []
    # ``.get``: this is a CONTROL, so it must read the same on a tree that has
    # no such key -- a queued resume reports no refusal either way.
    assert not json.loads(M.h_status("q1")).get("resume_refusals"), \
        json.loads(M.h_status("q1"))
    wave.stop("q2", "live")


@pytest.mark.parametrize("answer", [
    None,
    "refused",
    {"error": "wave is locked"},
])
def test_only_a_plain_refusal_answer_is_classified_as_one(answer):
    """Each guard the classifier states, exercised on the shipped classifier.

    The lander's mutation run left two of these lines surviving, because no
    added test drove them: a non-dict answer, and an answer carrying an
    ``error`` (the call did not run, so nothing refused it). ``is_refusal`` is
    what ``mcp_server.h_resume`` calls before recording, and a wrong answer
    here either records a refusal that never happened or hides a real one.
    """
    from delfin.agent.swarm import resume_refusal

    assert resume_refusal.is_refusal(answer) is False
