"""The steering-note verb a person types reaches one member, and no other.

``tests/test_a_steering_note_reaches_the_member_it_names.py`` measures the
service method, the lead tool and the MCP handler. None of those is the line
a person types: the verb is ``delfin-agent swarm wave note RUN MEMBER TEXT``,
and its dispatch in ``cli_swarm._cmd_wave`` is the only place the argument
order, the ``--fresh``/``--after-stop`` flags and the exit code are decided.
A resolver that is correct behind a verb that passes the wrong argument still
delivers to the wrong member, so this file drives ``cli.main`` itself.

MEASURED on ``origin/main`` 0b423a7f (the base this package names): the verb
does not exist, so argparse answers ``invalid choice: 'note'``, exit 2, and
nothing is delivered -- there is no route to steer a member by its full
``(run, member)`` pair from the command line at all. The control on the base
is the sibling verb: ``swarm wave resume RUN MEMBER --note TEXT`` DOES exist
there, and it resolves the pair exactly (``wave.resume`` -> ``state[agents]``),
so the base is not uniformly broken -- what it lacks is the verb whose target
cannot be a bare member id.

The member processes are the sibling suites' stand-ins: real child processes
writing the same stream-json into the same ``<tid>.log``, no model and no
network (``tests/test_holds_and_queued_resumes_recover_under_the_tick.py``).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent import cli
from delfin.agent.swarm import guard, wave
from delfin.agent.swarm import mcp_server as M

#: A stand-in member: writes its brief (so a note that reached it is on
#: disk), then one result line, then ends.
_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
print(json.dumps({"type": "session", "session_id": "s" + str(os.getpid())}))
print("BRIEF:" + brief.replace("\n", " | "))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [], "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a throw-away repo and a stand-in member process.

    Every child this fixture starts -- and the members the wave starts from
    it -- gets ``child_env(tmp_path)``, the suite's own answer for a child
    that inherits none of the in-process ``~/.delfin`` redirects: without it
    a member script started here would resolve the real home.
    """
    env = child_env(tmp_path)
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True, env=env)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True, env=env)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True,
                   env=env)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = {"cfg": dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                       max_load_per_core=1e9,
                       slice=f"delfin-test-{os.getpid()}.slice")}
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg["cfg"]))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg, "monkey": monkeypatch,
            "env": env}


def _task(tid, brief="do the work"):
    return {"id": tid, "brief": brief, "provider": "", "model": "",
            "base": "main"}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _planted(waves, run, tids):
    """A run whose listed members have each run once and ended."""
    out = M.h_start(run, [_task(t) for t in tids], str(waves["repo"]),
                    stages_on=False)
    assert '"error"' not in out, out
    for tid in tids:
        _wait_ended(run, tid)
    return out


def _log_of(run, tid) -> str:
    a = wave.load_state(run)["agents"][tid]
    return Path(a["log"]).read_text(errors="replace")


def _main(argv):
    return cli.main(argv)


# -- the verb a person types ------------------------------------------------

def test_the_note_verb_delivers_to_the_named_member_and_no_sibling(
        waves, capsys):
    """``swarm wave note RUN A2 TEXT``: the named member's log holds it, its
    sibling's log does not, and the verb exits 0 with a receipt naming the
    pair.

    On the base this test is red twice over: argparse rejects ``note``
    (exit 2, so the text reaches nobody), which is the missing verb this
    package adds.
    """
    _planted(waves, "runCLI", ["a2", "tl-a2"])
    before_tl = _log_of("runCLI", "tl-a2")

    rc = _main(["swarm", "wave", "note", "runCLI", "a2",
                "CLI-NOTE-FOR-RUNCLI-A2"])
    out = capsys.readouterr().out
    assert rc == 0, out
    receipt = json.loads(out)
    assert receipt.get("run") == "runCLI" and receipt.get("id") == "a2", receipt
    assert receipt.get("sent") is True, receipt

    _wait_ended("runCLI", "a2")
    assert "CLI-NOTE-FOR-RUNCLI-A2" in _log_of("runCLI", "a2"), (
        "the verb's note never reached the member it named; its log ends: "
        + _log_of("runCLI", "a2")[-400:])
    assert _log_of("runCLI", "tl-a2") == before_tl, (
        "the note addressed to runCLI/a2 also grew runCLI/tl-a2's log")


def test_the_suffix_sibling_gets_nothing(waves, capsys):
    """The incident shape: ``tl-a2`` and ``do-a2`` are different members of
    one run, and one id is a suffix of nothing but reads like the other.

    A note to ``tl-a2`` must leave ``do-a2``'s log byte-identical. This is
    the assertion a suffix/prefix/containment match fails.
    """
    _planted(waves, "runSUF", ["tl-a2", "do-a2"])
    before_do = _log_of("runSUF", "do-a2")

    rc = _main(["swarm", "wave", "note", "runSUF", "tl-a2",
                "CLI-NOTE-FOR-TL-A2"])
    out = capsys.readouterr().out
    assert rc == 0, out
    _wait_ended("runSUF", "tl-a2")
    assert "CLI-NOTE-FOR-TL-A2" in _log_of("runSUF", "tl-a2")
    assert _log_of("runSUF", "do-a2") == before_do, (
        "a note to tl-a2 reached do-a2: the two members were not told apart")


def test_the_same_member_id_in_two_runs_is_two_addresses(waves, capsys):
    """``a2`` exists in both runs; the verb's run argument is what separates
    them. The note for one run's ``a2`` must not appear in the other's."""
    _planted(waves, "runX2", ["a2"])
    _planted(waves, "runY2", ["a2"])
    before_y = _log_of("runY2", "a2")

    rc = _main(["swarm", "wave", "note", "runX2", "a2", "CLI-NOTE-FOR-RUNX2"])
    out = capsys.readouterr().out
    assert rc == 0, out
    _wait_ended("runX2", "a2")
    assert "CLI-NOTE-FOR-RUNX2" in _log_of("runX2", "a2")
    assert _log_of("runY2", "a2") == before_y, (
        "the note for runX2/a2 was also written into runY2/a2's log")


# -- the refusals, through the same verb ------------------------------------

def test_the_verb_refuses_an_unresolvable_member_and_exits_nonzero(
        waves, capsys):
    """A member the run never started is refused with the reason, exit 1, and
    no member's log grows -- the near miss ``a`` must not become ``a2``."""
    _planted(waves, "runBAD", ["a2"])
    before = _log_of("runBAD", "a2")

    rc = _main(["swarm", "wave", "note", "runBAD", "a", "INTENDED-FOR-NOBODY"])
    out = capsys.readouterr().out
    assert rc == 1, out
    answer = json.loads(out)
    assert "error" in answer, answer
    assert "a2" in answer["error"], (
        "the refusal does not list the members the run has: " + answer["error"])
    assert _log_of("runBAD", "a2") == before, (
        "the refused note reached runBAD's a2")


def test_the_verb_refuses_a_run_that_does_not_exist(waves, capsys):
    """An unknown run is refused BY NAME and exits 1."""
    _planted(waves, "runOK", ["a2"])
    rc = _main(["swarm", "wave", "note", "nosuchrun", "a2", "x"])
    out = capsys.readouterr().out
    assert rc == 1, out
    answer = json.loads(out)
    assert "nosuchrun" in answer.get("error", ""), answer
