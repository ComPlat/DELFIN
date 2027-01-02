"""An agent session cannot take its marker off to act as the person.

Input: the person-only verbs (``delfin-agent pause``, ``mcp-pins accept``,
``audit restart``, ``swarm wave clear-stop``) started as real child
processes by a shell that carries ``DELFIN_AGENT_SESSION`` -- an agent's
shell -- after ``env -u`` took the marker out; the same verbs from a shell
without it (the person); a Python child that pops the marker from its own
environment; the parent walk and the agent service's peer check on
stand-in process trees; an orphan inside the shell tool's own bubblewrap
cage and inside one built by hand; and the suite run from an agent's
shell, without stripping anything. (The gate's
refusal of every spelling of the removal is pinned in
tests/test_an_agent_session_cannot_act_as_the_operator.py.)

Output: exit codes, the refusal texts, the files a verb writes, the walk's
answers, the inner run's pytest summary.

Semantics: the marker in the environment is what a command can drop; the
marker in the environment a process was STARTED with -- its own, or its
parent shell's -- is not (``approval_guard.started_by_an_agent``). Every
person-only verb asks ``approval_guard.inside_agent_session``, which reads
both; the agent service's peer check reads the peer's parents too. The
suite process is exempt, by pid and in memory; a child it starts is not.
So where an agent's shell started the suite, a test whose child acts as the
person is ``person_side``: skipped with the reason there, a failure if that
ever happens in CI (tests/_person_side.py). Measured on origin/main
0436d6b0f: each refusal below was missing.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env, requires_a_working_sandbox
from delfin.agent import approval_guard as G

ROOT = Path(__file__).resolve().parents[1]
MARKER = G.ENV_MARKER


# -- the verbs, as a person and as an agent's stripped child ---------------------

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


@pytest.mark.person_side
def test_pause_by_the_person_still_runs(tmp_path):
    out = _verb(tmp_path, ["pause", "s2", "--reason", "x"], agent_shell=False)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "paused s2" in out.stdout
    assert _paused(tmp_path)


def test_mcp_pins_accept_from_a_stripped_child_is_refused(tmp_path):
    out = _verb(tmp_path, ["mcp-pins", "accept", "srv"], agent_shell=True)
    assert out.returncode == 2, out.stdout + out.stderr
    assert "run by the person" in out.stderr


@pytest.mark.person_side
def test_mcp_pins_accept_by_the_person_still_runs(tmp_path):
    out = _verb(tmp_path, ["mcp-pins", "accept", "srv"], agent_shell=False)
    assert out.returncode == 1 and "nothing waits" in out.stdout, out.stderr


def test_audit_restart_from_a_stripped_child_is_refused(tmp_path):
    out = _verb(tmp_path, ["audit", "restart", "--reason", "x", "--yes"],
                agent_shell=True)
    assert out.returncode != 0
    assert "inside an agent session" in out.stdout + out.stderr


@pytest.mark.person_side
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


@pytest.mark.person_side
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


@pytest.mark.person_side
def test_a_python_child_of_the_person_is_the_person(tmp_path):
    assert _python(tmp_path, agent_shell=False) == "False"


# -- the walk itself ---------------------------------------------------------------

@pytest.fixture
def walk(monkeypatch):
    """A process tree of stand-in start environments: pid -> (ppid, environ)."""
    from delfin.agent import proc_env
    tree: dict = {}
    monkeypatch.setattr(G, "_SUITE_PID", None)
    monkeypatch.setattr(G, "_MARKED_PIDS", set())
    monkeypatch.delenv(MARKER, raising=False)
    monkeypatch.setattr(proc_env, "ppid_of", lambda p: tree.get(p, (0, None))[0])
    monkeypatch.setattr(proc_env, "environ_of",
                        lambda p: tree.get(p, (0, None))[1])
    return tree


def test_a_marked_ancestor_is_found_and_an_unmarked_tree_is_not(walk):
    me = os.getpid()
    walk[me] = (900, b"HOME=/h\0PATH=/bin\0")
    walk[900] = (800, b"HOME=/h\0")
    walk[800] = (1, b"HOME=/h\0" + MARKER.encode() + b"=4242\0")
    assert G.started_by_an_agent() and G.inside_agent_session()
    G._MARKED_PIDS.clear()
    walk[800] = (1, b"HOME=/h\0")
    assert not G.started_by_an_agent() and not G.inside_agent_session()


def test_an_unreadable_ancestor_is_no_evidence_and_the_walk_goes_past_it(walk):
    me = os.getpid()
    walk[me] = (900, b"HOME=/h\0")
    walk[900] = (800, None)                      # sshd, sudo: root's
    walk[800] = (1, None)
    assert not G.started_by_an_agent()
    walk[800] = (1, MARKER.encode() + b"=7\0")         # False was not kept
    assert G.started_by_an_agent()


def test_a_blank_or_lookalike_marker_is_no_marker(walk):
    me = os.getpid()
    walk[me] = (1, b"X" + MARKER.encode() + b"=1\0" + MARKER.encode() + b"=\0")
    assert not G.started_by_an_agent()
    walk[me] = (1, b"A=1 " + MARKER.encode() + b"=9 B=2")   # ps -E form (False not kept)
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
    G._MARKED_PIDS.clear()
    _chain(walk, 70)
    assert not G.started_by_an_agent()


def test_a_true_answer_is_kept_for_this_process_and_a_false_one_is_not(walk):
    me = os.getpid()
    walk[me] = (1, b"")
    assert not G.started_by_an_agent()
    walk[me] = (1, MARKER.encode() + b"=1\0")
    assert G.started_by_an_agent()
    walk[me] = (1, b"")                       # re-parenting hid it: still True
    assert G.started_by_an_agent()
    assert not G.started_by_an_agent(4711)    # another pid is walked afresh


def test_a_reader_that_fails_is_not_the_person(walk, monkeypatch):
    from delfin.agent import proc_env

    def broken(pid):
        raise RuntimeError("no /proc here")
    monkeypatch.setattr(proc_env, "environ_of", broken)
    assert G.started_by_an_agent() and G.inside_agent_session()
    walk[5000] = (5001, b"")
    assert G.peer_started_marked(5000, b"")


def _answer_under_a_parent_named(tmp_path, name: str) -> str:
    """``inside_agent_session()`` of a Python child whose parent is a
    /bin/sh started under *name* (a link, so the kernel's command name is
    *name* cut to 15 bytes), nothing marked anywhere."""
    link = tmp_path / name
    link.symlink_to("/bin/sh")
    env = _env(tmp_path, agent_shell=False)
    code = ("from delfin.agent.approval_guard import inside_agent_session;"
            "print(inside_agent_session())")
    out = subprocess.run(
        [str(link), "-c", '"$@"; exit $?', "sh", sys.executable, "-c", code],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=120)
    return out.stdout.strip() or out.stderr[-500:]


@pytest.mark.person_side
def test_a_parent_whose_name_is_cut_inside_a_character_is_still_the_person(
        tmp_path):
    """14 ASCII bytes and an ``ö``: the kernel keeps 15 bytes, half of the
    ``ö``. Read as text that raised, and the walk answered True: a person
    locked out by a program's name. Measured True before this was fixed.
    Where no kernel cuts the name (macOS reads ``ps -E``), the answer is the
    same: the person stays the person."""
    name = "x" * 14 + "\u00f6"
    assert _answer_under_a_parent_named(tmp_path, name) == "False"


@pytest.mark.person_side
def test_a_parent_whose_name_is_cut_on_a_character_boundary_is_the_person(
        tmp_path):
    """The control: 13 ASCII bytes and an ``ö`` are exactly 15 bytes."""
    assert _answer_under_a_parent_named(tmp_path, "x" * 13 + "\u00f6") == "False"


def test_a_command_name_with_any_bytes_gives_the_parent(tmp_path, monkeypatch):
    from delfin.agent import proc_env
    stats = {7: b"7 (ab) c\xc3) S 42 7 7 0 -1",
             8: b"8 (\xff\xfe) S 43 8 8 0 -1",
             9: b"garbage"}

    class FakePath:
        def __init__(self, path):
            self.pid = int(str(path).split("/")[2])

        def read_bytes(self):
            return stats[self.pid]
    monkeypatch.setattr(proc_env, "Path", FakePath)
    monkeypatch.setattr(proc_env, "LINUX", True)
    assert proc_env.ppid_of(7) == 42
    assert proc_env.ppid_of(8) == 43
    assert proc_env.ppid_of(9) == 0


def test_the_service_peer_check_reads_the_peers_parents(walk, monkeypatch):
    """A peer that started again without the marker (``os.execve``, a suite
    restarting itself) still has the agent's shell above it."""
    peer = 5000
    walk[peer] = (5001, b"HOME=/h\0")
    walk[5001] = (1, MARKER.encode() + b"=4242\0")
    assert G.peer_started_marked(peer, walk[peer][1])
    walk[5001] = (1, b"HOME=/h\0")
    assert not G.peer_started_marked(peer, walk[peer][1])
    monkeypatch.setattr(G, "_SUITE_PID", peer)
    walk[5001] = (1, MARKER.encode() + b"=4242\0")
    assert not G.peer_started_marked(peer, walk[peer][1])


def test_the_supervisor_asks_the_peer_walk():
    import inspect
    from delfin.agent.service import supervisor
    src = inspect.getsource(supervisor.Supervisor._from_an_agent)
    assert "peer_started_marked(pid, environ, _ppid, _environ_of)" in src


def test_only_a_file_writer_drops_a_here_document():
    """The gate's here-document rule (pinned on whole commands in
    tests/test_an_agent_session_cannot_act_as_the_operator.py): which program
    before ``<<`` writes a file and nothing else."""
    w = G._written_file
    assert w("cat > run.sh ", "") == "run.sh"
    assert w("sudo -E cat >> f ", "") == "f"
    assert w("timeout 5 tee notes.md ", " >/dev/null") == "notes.md"
    assert w("cat ", " > f") == "f"
    assert w("cat ", "") == ""                     # to stdout: read
    assert w("cat other.txt > f ", "") == ""       # cat of another file
    assert w("cat > /dev/null ", "") == ""
    assert w("tee f ", " | bash") == ""            # piped on
    assert w('eval "$(cat ', "") == ""             # a substitution
    assert w("bash ", "") == "" and w("source /dev/stdin ", "") == ""
    assert G._runs_the_file("f", "; bash f") and G._runs_the_file("f", "\n. ./f")
    assert not G._runs_the_file("f", "\ngit add f")


# -- the cage --------------------------------------------------------------------------

_ORPHAN = """
import os, sys, time
if os.fork():
    os._exit(0)                              # the parent ends: re-parented
time.sleep(0.5)
env = {k: v for k, v in os.environ.items() if k != %r}
code = ("from delfin.agent.approval_guard import inside_agent_session;"
        "open(%r, 'w').write(str(inside_agent_session()))")
os.execve(sys.executable, [sys.executable, "-c", code], env)
"""


# Both cage tests below are bubblewrap's by nature: the orphan is re-parented
# to the cage's first process only where the cage has its own pid namespace,
# which is the process cage the shell tool builds with bubblewrap
# (``shell_sandbox._process_cage_options``). Under Landlock or the macOS
# seatbelt there is no such namespace and ``started_by_an_agent`` states the
# limit. ``requires_a_working_sandbox`` asks ``_bwrap_functional`` first, so it
# skips on a host without bubblewrap -- a macOS seatbelt host included -- and
# fails only where DELFIN_EXPECT_ISOLATION promises the bubblewrap cage (CI).
# The part every host checks is the last test of this section: the cage is
# started with the marker in its own environment.

def _orphan_script(tmp_path) -> tuple[Path, Path]:
    out = tmp_path / "answer"
    script = tmp_path / "orphan.py"
    script.write_text(_ORPHAN % (MARKER, str(out)))
    return script, out


@requires_a_working_sandbox
def test_an_orphan_in_the_cage_is_found_through_the_cages_first_process(
        tmp_path):
    """The shell tool's own cage, argv and environment as the tool builds
    them (``_bash_isolation_argv``, ``_scrubbed_bash_env``): a double fork
    re-parents the verb to the cage's pid 1, bubblewrap itself, which
    carries the marker in its OWN start environment. Control: the same run
    with the marker taken out of that environment answers False, so the
    True comes from the cage and not from this host's ancestry (which the
    pid namespace hides)."""
    from delfin.agent import api_client

    def answer(*, marked: bool) -> str:
        script, out = _orphan_script(tmp_path)
        out.unlink(missing_ok=True)
        perms = api_client.KitToolPermissions(mode="default",
                                              workspace=str(tmp_path))
        argv = api_client._bash_isolation_argv(
            f"{sys.executable} {script}; sleep 3", tmp_path, perms,
            mode="bwrap")
        assert argv[0] == "bwrap", argv[:3]
        env = api_client._scrubbed_bash_env()
        env["PYTHONPATH"] = str(ROOT)
        if not marked:
            env.pop(MARKER, None)
        subprocess.run(argv, cwd=str(tmp_path), env=env, timeout=60,
                       capture_output=True)
        return out.read_text() if out.exists() else "no answer"

    assert answer(marked=True) == "True"
    assert answer(marked=False) == "False"


@requires_a_working_sandbox
def test_a_marker_given_only_by_setenv_is_not_found_from_an_orphan(tmp_path):
    """Documents the hole, on a cage built by hand: with the marker passed
    as ``--setenv`` only, pid 1 does not carry it and the orphan passes for
    the person. The cage must keep the marker in bubblewrap's own
    environment (next test)."""
    script, out = _orphan_script(tmp_path)
    env = _env(tmp_path, agent_shell=False)
    argv = ["bwrap", "--unshare-pid", "--die-with-parent", "--ro-bind", "/",
            "/", "--dev", "/dev", "--proc", "/proc", "--bind", str(tmp_path),
            str(tmp_path), "--setenv", MARKER, "4242", "--", "/bin/sh", "-c",
            '"$@"; sleep 3', "sh", sys.executable, str(script)]
    subprocess.run(argv, cwd=str(ROOT), env=env, timeout=60)
    assert (out.read_text() if out.exists() else "no answer") == "False"


def test_the_cage_is_started_with_the_marker_in_its_own_environment():
    """``_scrubbed_bash_env`` is the environment the shell tool starts the
    cage with (the ``env=`` of the bwrap process), and it carries the
    marker; the marker is not handed over as ``--setenv``."""
    import inspect
    from delfin.agent import api_client
    assert MARKER in api_client._scrubbed_bash_env()
    argv_src = inspect.getsource(api_client._bash_isolation_argv)
    assert '"--setenv", ENV_MARKER' not in argv_src
    assert "DELFIN_AGENT_SESSION" not in argv_src


# -- the sanctioned runner ------------------------------------------------------------

AGENT_SERVICE_TEST = ("tests/test_the_agent_service_stops_cleanly_and_tells_"
                      "windows_the_truth.py::test_status_counts_windows_not_itself")
_HERE = "tests/test_the_agent_session_marker_cannot_be_stripped.py::"
WALK_TEST = _HERE + "test_the_walk_reads_sixty_four_parents_and_no_more"
PERSON_TEST = _HERE + "test_pause_by_the_person_still_runs"


def test_the_suite_run_from_an_agent_shell_skips_only_the_person_side(tmp_path):
    """``python -m pytest`` started by a shell that carries the marker, as
    an agent's shell is, nothing stripped: a subprocess-service test (its
    window is the suite) and a ``person_side`` test are skipped with the
    reason instead of failing, and the rest runs. On origin/main the
    service test failed."""
    import _person_side
    env = {k: v for k, v in os.environ.items() if k != "GITHUB_ACTIONS"}
    env[MARKER] = "4242"
    out = subprocess.run(
        ["/bin/sh", "-c", '"$@"; exit $?', "sh", sys.executable, "-m",
         "pytest", "-q", "-rs", "-p", "no:cacheprovider", "-p", "no:randomly",
         AGENT_SERVICE_TEST, WALK_TEST, PERSON_TEST],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stdout[-2000:] + out.stderr[-2000:]
    assert "1 passed, 2 skipped" in out.stdout, out.stdout[-2000:]
    assert _person_side.REASON[:40] in out.stdout


def test_in_ci_a_person_side_skip_is_a_failure(tmp_path):
    """The same run with GITHUB_ACTIONS=true: the skip becomes a failure,
    so coverage cannot disappear in CI without a red line."""
    env = dict(os.environ, GITHUB_ACTIONS="true")
    env[MARKER] = "4242"
    out = subprocess.run(
        ["/bin/sh", "-c", '"$@"; exit $?', "sh", sys.executable, "-m",
         "pytest", "-q", "-p", "no:cacheprovider", "-p", "no:randomly",
         AGENT_SERVICE_TEST],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode != 0
    assert "would be skipped in CI" in out.stdout


def test_the_person_side_decision():
    import _person_side as P
    assert P.decide(marked=False, ci=False) == "run"
    assert P.decide(marked=False, ci=True) == "run"
    assert P.decide(marked=True, ci=False) == "skip"
    assert P.decide(marked=True, ci=True) == "fail"
    assert P.in_ci({"GITHUB_ACTIONS": "true"})
    assert not P.in_ci({"CI": "1"}) and not P.in_ci({})
