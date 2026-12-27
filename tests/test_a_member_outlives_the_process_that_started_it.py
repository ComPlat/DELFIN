"""A swarm member outlives the process that started it, and a stop still ends it.

MEASURED (2026-12-26): members started or resumed through the swarm's MCP
server were that server's children (member -> MCP server -> interactive
client -> shell -> tmux). About 32 of them ended within two minutes of each
other, twice, with no result line and no stop reason, when the client side
was restarted. They already led their own session and process group and
wrote to a log file, so neither a terminal hang-up nor a pipe reached them;
what still tied them to the client was the parent link itself, which a
shutdown walking the process tree by parent pid follows.

``member_spawn.spawn`` starts the member through a launcher that exits at
once, so the member is re-parented away from its starter. Proven here on
real processes, with stand-in members (no model, no network):

* ``test_a_detached_member_survives_a_tree_kill_of_its_starter`` -- a starter
  process launches a member through the real helper and is then killed the
  way a client tears down its tree (its process group, and every descendant
  by parent pid). The member keeps running, writes its result line after its
  starter is gone, and its end is detected (``wave._last_result``,
  ``wave.member_alive``).
* ``test_control_a_direct_child_dies_with_the_tree_kill`` -- the field shape:
  a member started as the starter's direct child (the old launch, with its
  own session) dies under the same kill. This is what the fix removes.
* ``test_a_member_started_by_the_product_is_no_child_and_stop_ends_it`` --
  through ``mcp_server.h_start`` (the ``wave_start`` tool): the member is no
  child of the starter, leads its own process group, and ``wave.stop`` ends
  it and records the stop.
* ``test_the_emergency_stop_reaches_a_detached_member`` -- ``guard.emergency_stop``
  ends a detached member, then the flag is cleared.
"""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent import proc_identity
from delfin.agent.swarm import guard, mcp_server as M, wave

#: The tree under test: the starter imports the helper from it, not from
#: whatever DELFIN the interpreter has installed.
ROOT = Path(__file__).resolve().parents[1]

#: The stand-in member: sleeps the seconds after ``SLEEP=`` in its brief (or
#: its first argument), then writes the closing stream-json a session ends with.
_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
if "-p" in args:
    brief = args[args.index("-p") + 1]
    os.chdir(args[args.index("--cwd") + 1])
else:
    brief = args[0]
words = {w.split("=", 1)[0]: w.split("=", 1)[1] for w in brief.split() if "=" in w}
time.sleep(float(words.get("SLEEP", 0)))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()), "text": "ok"}), flush=True)
'''

#: The starter: launches one member (detached through the product's helper,
#: or as its own direct child), prints the member's pid, and waits to be
#: killed -- the role the MCP server plays in the field.
_STARTER = r'''
import subprocess, sys, time
mode, member, log, sleep = sys.argv[1:5]
argv = [sys.executable, member, "SLEEP=" + sleep]
with open(log, "ab") as fh:
    if mode == "detached":
        from delfin.agent.swarm import member_spawn
        p = member_spawn.spawn(argv, cwd=".", env=None, stdout=fh,
                               stderr=subprocess.STDOUT)
    else:
        p = subprocess.Popen(argv, stdin=subprocess.DEVNULL, stdout=fh,
                             stderr=subprocess.STDOUT, start_new_session=True)
print(p.pid, flush=True)
time.sleep(120)
'''


def _ppid(pid: int) -> int | None:
    try:
        text = Path(f"/proc/{pid}/stat").read_text(encoding="ascii")
    except OSError:
        return None
    return int(text[text.rindex(")") + 1:].split()[1])


def _descendants(root: int) -> list[int]:
    """Every process below ``root`` by parent pid (what a tree kill walks)."""
    parent = {}
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            pp = _ppid(int(entry.name))
            if pp is not None:
                parent[int(entry.name)] = pp
    found, frontier = [], [root]
    while frontier:
        cur = frontier.pop()
        kids = [p for p, pp in parent.items() if pp == cur]
        found += kids
        frontier += kids
    return found


def _tree_kill(pid: int) -> None:
    """SIGKILL ``pid``'s process group and every descendant by parent pid."""
    victims = _descendants(pid)
    try:
        os.killpg(pid, signal.SIGKILL)
    except OSError:
        pass
    for p in victims:
        try:
            os.kill(p, signal.SIGKILL)
        except OSError:
            pass


def _unreaped_child_of_mine(pid: int) -> bool:
    try:
        os.waitid(os.P_PID, pid, os.WEXITED | os.WNOWAIT | os.WNOHANG)
    except ChildProcessError:
        return False
    return True


def _until(cond, timeout=10.0):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if cond():
            return True
        time.sleep(0.05)
    return cond()


@pytest.fixture
def mine():
    """The member pids a test started; any still running its stand-in is ended."""
    pids: list[tuple[int, Path]] = []
    yield pids
    for pid, script in pids:
        try:
            argv = Path(f"/proc/{pid}/cmdline").read_bytes()
        except OSError:
            continue
        if str(script).encode() in argv:
            try:
                os.killpg(pid, signal.SIGKILL)
            except OSError:
                pass


def _start_starter(tmp_path, mode, sleep):
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    starter = tmp_path / "starter.py"
    starter.write_text(_STARTER)
    log = tmp_path / f"{mode}.log"
    proc = subprocess.Popen(
        [sys.executable, str(starter), mode, str(member), str(log), str(sleep)],
        cwd=str(tmp_path), env={**child_env(tmp_path), "PYTHONPATH": str(ROOT)},
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE, text=True, start_new_session=True)
    line = proc.stdout.readline()
    assert line.strip().isdigit(), f"the starter reported no member pid: {line!r}"
    return proc, int(line), member, log


def test_a_detached_member_survives_a_tree_kill_of_its_starter(tmp_path, mine):
    starter, pid, member, log = _start_starter(tmp_path, "detached", 1.5)
    mine.append((pid, member))
    try:
        record = {"pid": pid, "proc_start": proc_identity.process_start(pid),
                  "started": time.time()}
        assert _ppid(pid) != starter.pid, "the member is still its starter's child"
        assert pid not in _descendants(starter.pid)
        assert os.getpgid(pid) == pid, "the member does not lead its own process group"
        _tree_kill(starter.pid)
        assert starter.wait(timeout=10) == -signal.SIGKILL
        time.sleep(0.2)
        assert wave.member_alive(record), "the member died with its starter"
        # The member finishes on its own, after its starter is gone, and the
        # end is what the swarm reads: no longer alive, its result line in
        # the log.
        assert _until(lambda: not wave.member_alive(record), timeout=20), \
            "the member never ended"
        assert wave._last_result(log).get("stop_reason") == "done", log.read_text()
    finally:
        if starter.poll() is None:
            starter.kill()
        starter.wait(timeout=10)
        starter.stdout.close()


def test_control_a_direct_child_dies_with_the_tree_kill(tmp_path, mine):
    starter, pid, member, log = _start_starter(tmp_path, "direct", 30)
    mine.append((pid, member))
    try:
        assert _ppid(pid) == starter.pid
        assert os.getpgid(pid) == pid, "the old launch already had its own group"
        _tree_kill(starter.pid)
        starter.wait(timeout=10)
        assert _until(lambda: not wave.alive(pid)), \
            "a direct child survived the tree kill: the control does not hold"
        assert wave._last_result(log) == {}, "the killed member wrote a result"
    finally:
        if starter.poll() is None:
            starter.kill()
        starter.wait(timeout=10)
        starter.stdout.close()


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository with main, and the stand-in member as
    the member's command. ``child_env``: the member inherits ``os.environ``."""
    env = child_env(tmp_path)
    for k in ("HOME", "DELFIN_SCRATCH_STATE", "PYTHON_KEYRING_BACKEND"):
        if k in env:
            monkeypatch.setenv(k, env[k])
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
    systemctl = []
    monkeypatch.setattr(guard, "_systemctl", lambda *a: systemctl.append(list(a))
                        or subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"repo": repo, "member": member, "systemctl": systemctl}


def _start(run, tid, waves, mine):
    out = json.loads(M.h_start(run, [{"id": tid, "brief": "SLEEP=30", "base": "main"}],
                               str(waves["repo"]), stages_on=False))
    assert "error" not in out, out
    pid = int(wave.load_state(run)["agents"][tid]["pid"])
    mine.append((pid, waves["member"]))
    return pid


def test_a_member_started_by_the_product_is_no_child_and_stop_ends_it(waves, mine):
    pid = _start("r1", "a", waves, mine)
    assert wave.alive(pid)
    assert _ppid(pid) != os.getpid() and not _unreaped_child_of_mine(pid), (
        "the member is a child of the process that started it")
    assert os.getpgid(pid) == pid, "a stop's killpg would not reach the member"
    out = wave.stop("r1", "a")
    assert out["stopped"] == ["a"], out
    assert _until(lambda: not wave.alive(pid), timeout=10), "wave.stop did not end the member"
    mark = wave.load_state("r1")["agents"]["a"]["stopped"]
    assert mark["was_running"] is True and pid in mark["pids"], mark
    assert wave.ended("r1/a") is False, "a person's stop was read as an ending"


def test_the_emergency_stop_reaches_a_detached_member(waves, mine):
    pid = _start("r2", "a", waves, mine)
    assert _ppid(pid) != os.getpid()
    try:
        out = guard.emergency_stop("test")
        assert out["stopped"] == {"r2": ["a"]}, out
        assert _until(lambda: not wave.alive(pid), timeout=10), \
            "the emergency stop did not end the detached member"
        assert waves["systemctl"] == [["stop", f"delfin-test-{os.getpid()}.slice"]]
    finally:
        guard.clear_stop()
