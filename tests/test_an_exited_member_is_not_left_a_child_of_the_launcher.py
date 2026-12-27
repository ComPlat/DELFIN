"""A member that exits must stop being a child of the process that started it.

Measured 2026-12-11 (the zz-land wave's events, as reported in the task
brief): two members started through the MCP server's ``wave_resume``
exited and stayed zombies -- state ``Z``, parent the server process --
because the launch path (``swarm/wave.py:_launch``) drops its ``Popen``
handle and nothing on it ever called ``wait()`` on them (zero
``waitpid``/``WNOHANG`` there; verified on the base). The brief also
reported a resume wait repeating its timeout on such members; on the
current base the swarm's own ``alive`` already refuses state ``Z`` (since
2026-11-24), but the zombies themselves are real and unowned: a ``/proc``
entry that keeps its pid and start-time fingerprint forever, read as a
live process by every reader that does not re-check the state letter
(``proc_identity.process_start`` answers normally on a zombie). What this
file pins is the missing wait: an exited member must leave the process
table on the launcher's next pass, not sit in it for the server's life.

The fix is ``delfin.agent.child_reap``: ``_launch`` registers the member
it starts, and the passes a launcher repeatedly makes (``start``,
``resume``, ``observe`` -- which every ``wave_watch`` and every tick runs)
take one non-blocking ``waitpid(WNOHANG)`` over exactly those pids.

Since 2026-12-26 the member is started detached (``swarm/member_spawn.py``,
after a client restart ended about 32 members that were the MCP server's
children): it is no child of the launcher at all, so no zombie of it can be
the launcher's, and the product-path cases below assert exactly that. The
reaper stays for the launcher's other children and drops a member's pid.

These tests start REAL short-lived processes and watch their /proc entry:

* an exited member the server started through ``h_start`` / ``h_resume``
  leaves no zombie of the server's, with or without its next look;
* a child that exits without being registered leaves a zombie -- the
  mechanism the change closes (passes on both trees: it states what a
  zombie IS and controls for a platform that reaped by itself);
* a live child is not touched by the reaper (passes on both);
* a separate launcher process that registers its child, lets it exit, and
  runs one ``reap`` pass leaves no zombie behind (red on the base: no
  module to import, so the launcher itself fails).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import proc_identity
from delfin.agent.swarm import guard, wave
from delfin.agent.swarm import mcp_server as M


def _reaper():
    """The module's reaper, or a stand-in with no memory on a tree that
    predates it -- so the product tests below fail on the *behaviour*
    (the zombie outlives the pass) on the base, not on an ImportError."""
    try:
        from delfin.agent import child_reap
        return child_reap
    except ImportError:
        class _Shim:
            @staticmethod
            def remember(proc):
                return proc

            @staticmethod
            def reap():
                return []

            @staticmethod
            def pending():
                return ()
        return _Shim()


# Same stand-in the product's wave suite drives members with: a real process
# that writes the same stream-json a ``delfin-agent chat`` session emits.
_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
wt = args[args.index("--cwd") + 1]
session = args[args.index("--session") + 1] if "--session" in args else ""
os.chdir(wt)
for word in brief.split():
    if word.startswith("sleep:"):
        import time; time.sleep(float(word[6:]))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "sess-" + str(os.getpid()),
                  "text": "brief was: " + brief[:200], "resumed_from": session}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and members that are the stand-in.

    The host seams are pinned exactly as the shipped wave suite pins them
    (see test_a_wave_is_run_through_delfin.py): private waves root, load
    and memory ceilings off, private runtime dir for the daily-quota
    counter, no provider settings, no login-node refusal, no systemd.
    """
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
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    import delfin.agent.service.rundir as rundir
    monkeypatch.setattr(rundir, "ensure_runtime_dir", lambda *a, **k: rt)
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda *a, **k: {})
    monkeypatch.setattr(wave, "held_by_mass_failure", lambda model: None)
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def _stat_state(pid: int) -> str:
    """The process's state letter, or "" when no /proc entry exists."""
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0]
    except (OSError, IndexError):
        return ""


def _wait_entry_gone(pid: int, timeout_s: float = 15.0) -> bool:
    """Poll until the process leaves the process table entirely."""
    deadline = time.time() + timeout_s
    while time.time() < deadline:
        if _stat_state(pid) == "":
            return True
        time.sleep(0.05)
    return False


def _launch_real(waves, run: str, tid: str, brief: str = "hello") -> dict:
    """Start one member through the product's MCP handler, no waiting."""
    M.h_start(run, [{"id": tid, "brief": brief, "base": "main"}], str(waves["repo"]))
    return wave.load_state(run)["agents"][tid]


def _wait_zombie_or_gone(pid: int, timeout_s: float = 30.0) -> str:
    """Poll /proc only -- no subprocess call in this process, so CPython's
    incidental ``subprocess._cleanup`` cannot reap here and the ``Z`` read
    proves the process exited AND was left un-waited-on -- until the state
    is ``Z`` or the entry is gone. Returns the last state read."""
    deadline = time.time() + timeout_s
    state = ""
    while time.time() < deadline:
        state = _stat_state(pid)
        if state in ("", "Z"):
            return state
        time.sleep(0.05)
    return state


# -- the product path: a member the server started must not outlive it as a zombie --
#
# Since 2026-12-26 a member is started detached (``swarm/member_spawn.py``): it
# is no child of the server at all, so the server can hold no zombie of it --
# whoever adopted it (the user's service manager, or init) collects its exit.
# The three cases below pin that on the same product paths: the ended member
# is not an unwaited child of this process, a zombie of it (if its adopter has
# not collected it yet) belongs to another parent, and the server's passes
# keep nothing registered for it.

def _ppid(pid: int) -> int | None:
    try:
        return int(Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[1])
    except (OSError, IndexError, ValueError):
        return None


def _not_a_child_of_mine(pid: int) -> bool:
    """The kernel's own answer, without collecting anything (``WNOWAIT``)."""
    try:
        os.waitid(os.P_PID, pid, os.WEXITED | os.WNOWAIT | os.WNOHANG)
    except ChildProcessError:
        return True
    return False


def _ended_and_not_ours(pid: int) -> None:
    state = _wait_zombie_or_gone(pid)
    assert state in ("", "Z"), f"member {pid} never ended (state {state!r})"
    assert _not_a_child_of_mine(pid), (
        f"member {pid} is a child of the server that started it")
    if state == "Z":
        assert _ppid(pid) != os.getpid(), f"the zombie of member {pid} is the server's"
    assert wave.alive(pid) is False


def test_a_member_that_exited_leaves_no_zombie_of_the_server(waves):
    """Drive the REAL launch path: the member ends, and no zombie of it is
    the server's -- with or without a pass. The server's next look
    (``h_watch``, the tool the orchestrator loops on) runs over it cleanly."""
    a = _launch_real(waves, "rzn", "m1")
    pid = int(a["pid"])
    _ended_and_not_ours(pid)
    M.h_watch(["rzn"], timeout_s=10)          # the server's next look
    _ended_and_not_ours(pid)


def test_a_resumed_member_that_exited_leaves_no_zombie(waves):
    """The measured field path: the server starts a member, it ends, the
    orchestrator resumes it through ``h_resume``, and neither session leaves
    a zombie of the server's."""
    a = _launch_real(waves, "rzr", "m1")
    first = int(a["pid"])
    _ended_and_not_ours(first)
    got = json.loads(M.h_resume("rzr", "m1", note="continue"))
    assert got.get("resumed") is True, got
    second = int(wave.load_state("rzr")["agents"]["m1"]["pid"])
    assert second != first
    _ended_and_not_ours(second)
    M.h_watch(["rzr"], timeout_s=10)
    _ended_and_not_ours(second)


def test_the_reaper_keeps_nothing_for_a_detached_member(waves):
    """The launch still hands its member to the launch hook (``remember``);
    the member is nobody's child here, so the next pass drops the pid
    (ECHILD) and nothing stays pending."""
    reap = _reaper()
    a = _launch_real(waves, "rzp", "m1")
    pid = int(a["pid"])
    _ended_and_not_ours(pid)
    M.h_watch(["rzp"], timeout_s=10)
    assert pid not in reap.pending(), "the reaper kept a pid it cannot wait on"
    assert reap.reap() == [], "the reaper could still wait on the member"


# -- the mechanism, at the process level --

def test_an_exited_child_that_was_never_registered_is_a_zombie(tmp_path):
    """What a zombie IS, stated on the machine: a child that exits and is
    never waited on stays in the table as state Z (passes on both trees).
    If this ever fails to see a zombie, the platform reaps by itself and
    the tests above prove nothing -- so they would have to be rethought,
    not re-run."""
    ready = tmp_path / "ready"
    p = subprocess.Popen([sys.executable, "-c",
                          f"open({str(ready)!r},'w').write(str(__import__('os').getpid()));"
                          "raise SystemExit(0)"],
                         stdout=subprocess.DEVNULL)
    deadline = time.time() + 15
    while time.time() < deadline and not ready.exists():
        time.sleep(0.05)
    assert ready.exists(), "child never wrote its pid"
    pid = int(ready.read_text())
    assert pid == p.pid
    assert _wait_zombie_or_gone(pid) == "Z", f"child state {_stat_state(pid)!r}, expected Z"
    # clean up our own process: wait() removes the entry (reap, not reap())
    p.wait()


def test_a_live_child_survives_the_reaper_and_a_dead_one_does_not(tmp_path):
    """The reaper takes exactly its ended children: a live child is still
    there after a pass, its exited sibling is gone. The exit is watched
    through /proc only -- ``Popen.poll()`` would reap the child itself and
    the pass would prove nothing. Red on the base: no reaper to call."""
    reap = _reaper()
    live = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"],
                            stdout=subprocess.DEVNULL)
    dead = subprocess.Popen([sys.executable, "-c", "raise SystemExit(0)"],
                            stdout=subprocess.DEVNULL)
    reap.remember(live)
    reap.remember(dead)
    try:
        assert _wait_zombie_or_gone(dead.pid, timeout_s=15) == "Z", "child never exited"
        gone = reap.reap()
        assert dead.pid in gone, gone                          # the ended one
        assert dead.pid not in reap.pending()
        assert live.pid in reap.pending()
        assert _stat_state(live.pid) != "", "the live child was taken too"
        assert _stat_state(dead.pid) == "", "its entry outlived the reap"
    finally:
        live.terminate()
        live.wait(timeout=10)
        reap.reap()


def test_a_launcher_process_that_reaps_leaves_no_zombie_behind(tmp_path):
    """A separate, short-lived launcher: it registers its child, the child
    exits, the launcher runs one ``child_reap.reap()`` -- and the /proc
    entry is gone. Red on the base: ``delfin.agent.child_reap`` does not
    exist there, so the launcher itself fails to start."""
    from conftest import child_env
    script = r'''
import os, subprocess, sys, time
from delfin.agent import child_reap
ready = sys.argv[1]
p = child_reap.remember(subprocess.Popen(
    [sys.executable, "-c",
     "import os, sys; open(sys.argv[1],'w').write(str(os.getpid()));"
     "raise SystemExit(0)", ready], env=os.environ, start_new_session=True))
deadline = time.time() + 15
while time.time() < deadline and not os.path.exists(ready):
    time.sleep(0.05)
assert os.path.exists(ready), "child never wrote its pid"
pid = int(open(ready).read())
assert pid == p.pid
deadline = time.time() + 15
state = ""
while time.time() < deadline:
    try:
        state = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()[0]
    except OSError:
        state = ""
    if state == "Z":
        break
    time.sleep(0.05)
print("STATE", state, flush=True)
reaped = child_reap.reap()
print("REAPED", pid in reaped, flush=True)
time.sleep(0.3)
print("ENTRYGONE", not os.path.exists(f"/proc/{pid}/stat"), flush=True)
'''
    ready = str(tmp_path / "ready")
    env = dict(child_env(tmp_path), PYTHONPATH=str(Path(__file__).resolve().parents[1]))
    r = subprocess.run([sys.executable, "-c", script, ready], env=env,
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, f"launcher failed: {r.stderr[-600:]}"
    vals = {}
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] in ("STATE", "REAPED", "ENTRYGONE"):
            vals[parts[0]] = parts[1]
    assert vals.get("STATE") == "Z", r.stdout + r.stderr[-600:]
    assert vals.get("REAPED") == "True", r.stdout
    assert vals.get("ENTRYGONE") == "True", r.stdout


# -- the moved identity check --

def test_began_by_still_tells_a_later_holder_of_the_pid_from_the_recorded_one():
    """A process that began after the moment written down cannot be the one
    the record names -- and one that began before it is still it. The
    check moved to proc_identity (the one reader of the process start);
    wave's name still answers. Red on the base: proc_identity has no
    began_by there -- it lived in swarm/wave.py."""
    now = time.time()
    me = os.getpid()
    assert wave.began_by(me, now)                 # I began before now
    assert not wave.began_by(me, now - 3600.0)    # not "began an hour ago"
    assert proc_identity.began_by(me, now)
    assert wave.began_by(2 ** 30, now)            # unreadable start: keep pid check
