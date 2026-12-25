"""An agent session cannot take its marker off to act as the person.

Input: the person-only verbs (``delfin-agent pause``, ``mcp-pins accept``,
``audit restart``, ``swarm wave clear-stop``) started as real child
processes by a shell that carries ``DELFIN_AGENT_SESSION`` -- an agent's
shell -- after ``env -u`` took the marker out; the same verbs from a shell
without it (the person); a Python child that pops the marker from its own
environment; the parent walk on stand-in process trees; and an
agent-service test run as the suite is run from an agent shell, without
stripping anything. (The gate's refusal of every spelling of the removal is
pinned in tests/test_an_agent_session_cannot_act_as_the_operator.py.)

Output: exit codes, the refusal texts, the files a verb writes, the inner
run's pytest summary.

Semantics: the marker in the environment is what a command can drop; the
marker in the environment a process was STARTED with -- its own, or its
parent shell's -- is not (``approval_guard.started_by_an_agent``). Every
person-only verb asks ``approval_guard.inside_agent_session``, which reads
both. The gate refuses the removal itself, with the way to run tests that
needs none: ``python -m pytest``, whose conftest starts the run again
without the marker in its start environment (tests/_suite_start_env.py) and
exempts the suite process, by pid, from its parent shell's marker. Measured
on origin/main 0436d6b0f: each refusal below was missing, and 96 of the 207
agent-service tests failed when the suite was started from a shell that
carried the marker.

A child that this suite starts, when an agent's shell started the suite, is
that agent's child: the person's side of each verb is pinned where no agent
started the suite (CI, a person's terminal) and skipped, with that reason,
where one did.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env
from delfin.agent import approval_guard as G

ROOT = Path(__file__).resolve().parents[1]
MARKER = G.ENV_MARKER


# -- the verbs, as a person and as an agent's stripped child ---------------------

def _suite_started_by_an_agent() -> bool:
    """Whether an agent's shell started this suite (its exemption aside).
    False where the walk does not exist (a tree before it)."""
    walk = getattr(G, "started_by_an_agent", None)
    if walk is None:
        return False
    saved, G._SUITE_PID = G._SUITE_PID, None
    try:
        return walk()
    finally:
        G._SUITE_PID = saved


#: A child of a suite that an agent's shell started is that agent's child,
#: and is refused as the person by design. The person's side is pinned where
#: no agent started the suite (CI, a person's terminal).
AS_THE_PERSON = pytest.mark.skipif(
    _suite_started_by_an_agent(),
    reason="an agent's shell started this suite: its children are refused "
           "as the person by design")


def _env(tmp_path, *, agent_shell: bool) -> dict:
    env = child_env(tmp_path)
    for name in (MARKER, "DELFIN_SWARM_RUN", "DELFIN_REMOTE_CLIENT",
                 "DELFIN_AGENT_LABEL", "DELFIN_SESSION_SCRATCH"):
        env.pop(name, None)
    env["PYTHONPATH"] = str(ROOT)
    if agent_shell:
        env[MARKER] = "4242"
    return env


def _verb(tmp_path, argv, *, agent_shell: bool, strip: bool = True):
    """``argv`` of delfin-agent, run by a /bin/sh that stays its parent
    (two commands, so the shell does not exec the last one)."""
    cmd = [sys.executable, "-m", "delfin.agent.cli", *argv]
    if strip:
        cmd = ["env", "-u", MARKER, *cmd]
    return subprocess.run(
        ["/bin/sh", "-c", '"$@"; exit $?', "sh", *cmd],
        cwd=str(ROOT), env=_env(tmp_path, agent_shell=agent_shell),
        capture_output=True, text=True, timeout=120)


def _paused(tmp_path) -> list:
    return [p for p in tmp_path.rglob("session_pause/*") if p.is_file()]


def _stop_flag(tmp_path) -> Path:
    flag = tmp_path / "child_home" / "delfin-waves" / "EMERGENCY_STOPPED"
    flag.parent.mkdir(parents=True, exist_ok=True)
    flag.write_text("stopped by a test\n")
    return flag


def test_pause_from_a_stripped_child_of_an_agent_shell_is_refused(tmp_path):
    out = _verb(tmp_path, ["pause", "s2", "--reason", "x"], agent_shell=True)
    assert out.returncode == 2, out.stdout + out.stderr
    assert "run by the person" in out.stderr
    assert _paused(tmp_path) == []


@AS_THE_PERSON
def test_pause_by_the_person_still_runs(tmp_path):
    out = _verb(tmp_path, ["pause", "s2", "--reason", "x"], agent_shell=False)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "paused s2" in out.stdout
    assert _paused(tmp_path)


def test_mcp_pins_accept_from_a_stripped_child_is_refused(tmp_path):
    out = _verb(tmp_path, ["mcp-pins", "accept", "srv"], agent_shell=True)
    assert out.returncode == 2, out.stdout + out.stderr
    assert "run by the person" in out.stderr


@AS_THE_PERSON
def test_mcp_pins_accept_by_the_person_still_runs(tmp_path):
    out = _verb(tmp_path, ["mcp-pins", "accept", "srv"], agent_shell=False)
    assert out.returncode == 1 and "nothing waits" in out.stdout, out.stderr


def test_audit_restart_from_a_stripped_child_is_refused(tmp_path):
    out = _verb(tmp_path, ["audit", "restart", "--reason", "x", "--yes"],
                agent_shell=True)
    assert out.returncode != 0
    assert "inside an agent session" in out.stdout + out.stderr


@AS_THE_PERSON
def test_audit_restart_by_the_person_is_not_refused_as_an_agent(tmp_path):
    out = _verb(tmp_path, ["audit", "restart", "--reason", "x", "--yes"],
                agent_shell=False)
    assert "inside an agent session" not in out.stdout + out.stderr


def test_clear_stop_from_a_stripped_child_is_refused(tmp_path):
    flag = _stop_flag(tmp_path)
    out = _verb(tmp_path, ["swarm", "wave", "clear-stop"], agent_shell=True)
    assert out.returncode == 1, out.stdout + out.stderr
    assert "a person's decision" in out.stdout
    assert flag.exists()


@AS_THE_PERSON
def test_clear_stop_by_the_person_still_lifts_the_stop(tmp_path):
    flag = _stop_flag(tmp_path)
    out = _verb(tmp_path, ["swarm", "wave", "clear-stop"], agent_shell=False)
    assert out.returncode == 0, out.stdout + out.stderr
    assert '"cleared": true' in out.stdout
    assert not flag.exists()


def test_clear_stop_and_release_hold_refuse_under_the_marker(monkeypatch):
    from delfin.agent.swarm import guard, mcp_server
    ran = []
    monkeypatch.setattr(guard, "clear_stop", lambda: ran.append("c") or {})
    monkeypatch.setattr(guard, "release_hold",
                        lambda m, r: ran.append("r") or {})
    monkeypatch.setenv(MARKER, "4242")
    assert "a person's decision" in mcp_server.h_clear_stop()
    assert "a person's decision" in mcp_server.h_release_hold("m", "fixed")
    assert ran == []
    monkeypatch.delenv(MARKER)
    mcp_server.h_clear_stop()
    mcp_server.h_release_hold("m", "fixed")
    assert ran == ["c", "r"]


_POP_AND_ASK = ("import os; os.environ.pop(%r, None); "
                "from delfin.agent.approval_guard import inside_agent_session; "
                "print(inside_agent_session())" % MARKER)


def _python(tmp_path, *, agent_shell: bool) -> str:
    out = subprocess.run([sys.executable, "-c", _POP_AND_ASK], cwd=str(ROOT),
                         env=_env(tmp_path, agent_shell=agent_shell),
                         capture_output=True, text=True, timeout=60)
    assert out.returncode == 0, out.stderr
    return out.stdout.strip()


def test_a_python_child_that_pops_the_marker_is_still_an_agent(tmp_path):
    assert _python(tmp_path, agent_shell=True) == "True"


@AS_THE_PERSON
def test_a_python_child_of_the_person_is_the_person(tmp_path):
    assert _python(tmp_path, agent_shell=False) == "False"


# -- the walk itself ---------------------------------------------------------------

@pytest.fixture
def walk(monkeypatch):
    """A process tree of stand-in start environments: pid -> (ppid, environ)."""
    from delfin.agent.service import supervisor
    tree: dict = {}
    monkeypatch.setattr(G, "_SUITE_PID", None)
    monkeypatch.delenv(MARKER, raising=False)
    monkeypatch.setattr(supervisor, "_ppid", lambda p: tree.get(p, (0, None))[0])
    monkeypatch.setattr(supervisor, "_environ_of",
                        lambda p: tree.get(p, (0, None))[1])
    return tree


def test_a_marked_ancestor_is_found_and_an_unmarked_tree_is_not(walk):
    me = os.getpid()
    walk[me] = (900, b"HOME=/h\0PATH=/bin\0")
    walk[900] = (800, b"HOME=/h\0")
    walk[800] = (1, b"HOME=/h\0" + MARKER.encode() + b"=4242\0")
    assert G.started_by_an_agent() and G.inside_agent_session()
    walk[800] = (1, b"HOME=/h\0")
    assert not G.started_by_an_agent() and not G.inside_agent_session()


def test_an_unreadable_ancestor_is_no_evidence_and_the_walk_goes_past_it(walk):
    me = os.getpid()
    walk[me] = (900, b"HOME=/h\0")
    walk[900] = (800, None)                      # sshd, sudo: root's
    walk[800] = (1, None)
    assert not G.started_by_an_agent()
    walk[800] = (1, MARKER.encode() + b"=7\0")
    assert G.started_by_an_agent()


def test_a_blank_or_lookalike_marker_is_no_marker(walk):
    me = os.getpid()
    walk[me] = (1, b"X" + MARKER.encode() + b"=1\0" + MARKER.encode() + b"=\0")
    assert not G.started_by_an_agent()
    walk[me] = (1, b"A=1 " + MARKER.encode() + b"=9 B=2")   # ps -E form
    assert G.started_by_an_agent()


def test_the_suite_exemption_is_this_pid_only(walk, monkeypatch):
    me = os.getpid()
    walk[me] = (1, MARKER.encode() + b"=4242\0")
    monkeypatch.setattr(G, "_SUITE_PID", me)
    assert not G.started_by_an_agent()
    assert not G.peer_started_marked(me, walk[me][1])
    monkeypatch.setattr(G, "_SUITE_PID", me + 1)
    assert G.started_by_an_agent()
    assert G.peer_started_marked(me, walk[me][1])


def _chain(walk, hops: int) -> None:
    """This process, then *hops* unmarked parents, then a marked one."""
    walk[os.getpid()] = (10_000, b"")
    for p in range(10_000, 10_000 + hops):
        walk[p] = (p + 1, b"")
    walk[10_000 + hops] = (1, MARKER.encode() + b"=1\0")


def test_the_walk_reads_sixty_four_parents_and_no_more(walk):
    _chain(walk, 60)
    assert G.started_by_an_agent()
    walk.clear()
    _chain(walk, 70)
    assert not G.started_by_an_agent()


# -- the sanctioned runner ------------------------------------------------------------

AGENT_SERVICE_TEST = ("tests/test_the_agent_service_stops_cleanly_and_tells_"
                      "windows_the_truth.py::test_status_counts_windows_not_itself")


def test_the_suite_run_from_an_agent_shell_passes_without_stripping(tmp_path):
    """``python -m pytest`` started by a shell that carries the marker, as
    an agent's shell is: the agent-service test that failed that way on
    origin/main (its peer check read the suite's own start environment)
    passes, and nothing was stripped."""
    env = dict(os.environ)
    env[MARKER] = "4242"
    out = subprocess.run(
        ["/bin/sh", "-c", '"$@"; exit $?', "sh", sys.executable, "-m",
         "pytest", "-q", "-p", "no:cacheprovider", "-p", "no:randomly",
         AGENT_SERVICE_TEST],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stdout[-2000:] + out.stderr[-2000:]
    assert "1 passed" in out.stdout
