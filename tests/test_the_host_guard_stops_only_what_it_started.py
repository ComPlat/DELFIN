"""The host guard stops only what the swarm started, and only when it is the cause.

Measured 2026-12-06 01:44 UTC: the tick's host guard stopped the whole swarm on
"load 438 on 384 cores" while the CPUs were 24-46 % idle and the swarm used
about ten cores -- another account's job forking hundreds of short processes
had inflated the load average. Three defects showed:

  identity   ``wave.stop`` signalled the recorded pids of five members that had
             ended days before; the numbers had been handed to unrelated
             processes, and ``alive(pid)`` said yes for each.
  whose load the load stop threw away every running member's work although
             the swarm was a small part of the load.
  the mark   the emergency stop marked every member of every run as stopped by
             a person, the running and the long-ended alike, so after the
             stop was cleared every stage waited on a stop nobody would lift.

Every case uses a waves root in tmp_path, a slice named after the test process,
and real ``sleep`` children as the processes a record names; the host's load,
memory and CPU counters are faked at the guard's seams.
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

pytestmark = pytest.mark.skipif(
    not sys.platform.startswith("linux") or not Path("/proc/self/stat").exists(),
    reason="process start times are read from /proc")


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A waves root of its own, a host the test decides, and the children it
    spawns, ended when the case ends."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    own: dict = {}
    import delfin.user_settings as _us
    monkeypatch.setattr(_us, "load_settings", lambda: {"agent": {"swarm": own}})
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    seen: list = []
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail: seen.append((kind, title, detail)))
    # The tick's duties beside the envelope, which these cases do not judge.
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_honeytoken", lambda: {"ran": False})
    monkeypatch.setattr(guard, "_ledger", lambda lim: {})
    monkeypatch.setattr(guard, "_rework_wave_stagings", lambda: [])
    monkeypatch.setattr(wave, "_sweep_real_runs", lambda: [])
    host = {"load1": 1.0, "cores": 384, "avail_gb": 900.0, "total_gb": 1511.3}
    monkeypatch.setattr(guard, "host_readings",
                        lambda: (host["load1"], host["cores"], host["avail_gb"],
                                 host["total_gb"]))
    # The swarm's share of the busy CPU per tick: ``own`` of every 1000 busy
    # clock ticks went to the members.
    cpu = {"busy": 0, "spent": {}, "own": 900}

    def readings(trees):
        cpu["busy"] += 1000
        for k in trees:
            cpu["spent"][k] = cpu["spent"].get(k, 0) + cpu["own"] // max(1, len(trees))
        return cpu["busy"], {k: cpu["spent"][k] for k in trees}

    monkeypatch.setattr(guard, "cpu_readings", readings, raising=False)
    children: list = []

    def spawn() -> subprocess.Popen:
        child = subprocess.Popen(["sleep", "120"], start_new_session=True)
        children.append(child)
        return child

    yield {"root": root, "host": host, "cpu": cpu, "seen": seen, "spawn": spawn,
           "limits": own}
    for child in children:
        if child.poll() is None:
            child.kill()
        child.wait()


def _member(run: str, tid: str, pid: int, *, started: float,
            fingerprint: str | None = None) -> None:
    """One member record in ``run``'s state, as ``wave._launch`` writes it."""
    wave.run_dir(run).mkdir(parents=True, exist_ok=True)
    st = wave.load_state(run)
    entry = {"pid": pid, "branch": f"wave/{run}/{tid}",
             "worktree": str(wave.run_dir(run) / tid),
             "log": str(wave.run_dir(run) / f"{tid}.log"), "started": started,
             "task": {"id": tid, "brief": "work", "base": "main"}}
    if fingerprint is not None:
        entry["proc_start"] = fingerprint
    st.setdefault("agents", {})[tid] = entry
    wave._save_state(run, st)


def _ended_pid() -> int:
    """A pid whose process has ended and been reaped."""
    gone = subprocess.Popen(["true"])
    gone.wait()
    return gone.pid


# -- identity -------------------------------------------------------------------------

def test_a_pid_handed_to_another_process_is_not_the_member(swarm):
    """A record written an hour before its pid's current process began names
    a member that has ended: the number was handed out again. ``wave.stop``
    does not signal it, and ``ended`` says the member ended."""
    stranger = swarm["spawn"]()
    _member("w89", "a", stranger.pid, started=time.time() - 3600)
    wave.stop("w89")
    time.sleep(0.3)
    assert stranger.poll() is None, "the stop killed a process the swarm never started"
    assert wave.ended("w89/a") is False          # a person's stop is not an ending
    _member("w89", "b", stranger.pid, started=time.time() - 3600)
    assert wave.ended("w89/b") is True


def test_the_same_pid_with_its_own_start_is_the_member(swarm):
    """Control: the record written when the process began -- by wall clock, or
    by its process fingerprint -- is the member, and the stop ends it."""
    child = swarm["spawn"]()
    _member("w90", "a", child.pid, started=time.time())
    assert wave.member_alive(wave.load_state("w90")["agents"]["a"])
    assert wave.ended("w90/a") is False
    fp = proc_identity.process_start(child.pid)
    assert wave.member_alive({"pid": child.pid, "started": 0.0, "proc_start": fp})
    assert not wave.member_alive({"pid": child.pid, "started": time.time(),
                                  "proc_start": str(int(fp) + 1)})
    wave.stop("w90")
    child.wait(timeout=10)
    assert child.returncode is not None


def test_a_launch_records_the_start_it_is_judged_by(swarm, monkeypatch):
    """``_launch`` writes the process fingerprint beside the pid, so a record
    from now on is judged by the exact start and not by the wall clock."""
    repo = swarm["root"].parent / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None,
                        python=None: ["sleep", "30"])
    info = wave._launch("w91", {"id": "a", "brief": "x", "base": "main"}, repo)
    try:
        assert info["proc_start"] == proc_identity.process_start(info["pid"])
        assert wave.member_alive(info)
    finally:
        os.kill(info["pid"], 9)


# -- whose load ------------------------------------------------------------------------

def _running(swarm, run="r1", tid="a"):
    child = swarm["spawn"]()
    _member(run, tid, child.pid, started=time.time(),
            fingerprint=proc_identity.process_start(child.pid))
    return child


def test_a_load_that_is_other_peoples_work_does_not_stop_the_swarm(swarm):
    """Load 438 on 384 cores, the swarm one tenth of the busy CPU: nothing is
    stopped, no flag is written, and the inbox gets one item for the episode
    -- not one per tick."""
    child = _running(swarm)
    swarm["cpu"]["own"] = 100
    swarm["host"]["load1"] = 600.0
    for _ in range(4):
        assert guard.tick()["stopped"] is None
    assert not (swarm["root"] / "EMERGENCY_STOPPED").exists()
    assert child.poll() is None
    busy = [s for s in swarm["seen"] if "busy" in s[1]]
    assert len(busy) == 1, swarm["seen"]
    assert "10%" in busy[0][2]


def test_a_load_the_swarm_makes_still_stops_it(swarm):
    """Control: the same load with the swarm at nine tenths of the busy CPU
    stops on the second tick outside."""
    _running(swarm)
    swarm["cpu"]["own"] = 900
    swarm["host"]["load1"] = 600.0
    assert guard.tick()["stopped"] is None
    assert guard.tick()["stopped"]["stopped"] == {"r1": ["a"]}
    assert (swarm["root"] / "EMERGENCY_STOPPED").exists()


def test_memory_under_the_floor_stops_whoever_uses_it(swarm):
    """Memory is not weighed by whose it is: 3 GB free with the swarm at one
    tenth of the CPU, and loaded as well, still stops."""
    _running(swarm)
    swarm["cpu"]["own"] = 100
    swarm["host"].update(avail_gb=3.0, load1=600.0)
    assert guard.tick()["stopped"] is None
    out = guard.tick()["stopped"]
    assert out["stopped"] == {"r1": ["a"]} and "GB available" in out["why"]


# -- the mark and the way back ----------------------------------------------------------

def test_the_host_guard_marks_only_the_running_and_clearing_resumes_them(swarm, monkeypatch):
    """The envelope's stop marks the member it found running as the host
    guard's and leaves a member that had already ended unmarked. Clearing
    the stop queues the resume of the one it stopped, as a resume after a
    stop -- and nothing for the other."""
    _running(swarm, "r1", "a")
    _member("r1", "b", _ended_pid(), started=time.time() - 600)
    swarm["host"]["load1"] = 600.0
    guard.tick()
    assert guard.tick()["stopped"]["stopped"] == {"r1": ["a"]}
    agents = wave.load_state("r1")["agents"]
    assert agents["a"]["stopped"]["by"] == "the host guard"
    assert agents["a"]["stopped"]["was_running"] is True
    assert "stopped" not in agents["b"], "a member that had ended was marked stopped"
    assert wave.ended("r1/a") is False, "a stopped member must not read as ended"
    assert wave.ended("r1/b") is True
    calls: list = []
    monkeypatch.setattr(wave, "resume", lambda run, tid, note="", **kw:
                        calls.append((run, tid, note, kw)) or {"run": run, "id": tid,
                                                                "resumed": False,
                                                                "queued": True})
    out = guard.clear_stop()
    assert out["cleared"] is True
    assert [(c[0], c[1]) for c in calls] == [("r1", "a")]
    kw = calls[0][3]
    assert kw.get("after_stop") is True and not kw.get("ignore_caps")
    assert "host" in calls[0][2] and "not by a review" in calls[0][2]
    assert out["resumed"] == [{"run": "r1", "id": "a", "resumed": False, "queued": True}]


def test_clearing_puts_the_resume_on_the_queue_the_tick_drains(swarm, monkeypatch):
    """Through the real resume: the member stopped by the host guard goes on
    the resume queue as a resume after a stop, and the queue's drain launches
    it although its stop mark still stands."""
    child = _running(swarm, "r1", "a")
    swarm["host"]["load1"] = 600.0
    guard.tick()
    guard.tick()
    child.wait(timeout=10)
    out = guard.clear_stop()
    assert out["resumed"] and out["resumed"][0].get("queued") is True
    queue = wave.resume_queue()
    assert [(e["run"], e["id"], e["after_stop"]) for e in queue] == [("r1", "a", True)]
    launched: list = []
    monkeypatch.setattr(wave, "_launch_resume", lambda run, tid, **kw:
                        launched.append((run, tid, kw)) or {"run": run, "id": tid,
                                                            "resumed": True})
    wave.drain_resumes()
    assert [(r, t) for r, t, _ in launched] == [("r1", "a")]
    assert launched[0][2]["after_stop"] is True


def test_a_stop_someone_else_made_is_not_resumed_by_clearing(swarm, monkeypatch):
    """Control: an emergency stop by hand (a person's or the orchestrator's
    brake) holds its members after the flag is cleared; only the host
    guard's stop is the host's to lift."""
    child = _running(swarm, "r1", "a")
    guard.emergency_stop("by hand")
    child.wait(timeout=10)
    calls: list = []
    monkeypatch.setattr(wave, "resume", lambda *a, **kw: calls.append(a))
    out = guard.clear_stop()
    assert out["cleared"] is True and out["resumed"] == [] and calls == []
    assert wave.stopped_by_a_person("r1", "a") is True


def test_the_cli_prints_what_clearing_did(swarm):
    """``wave clear-stop`` answers with the cleared flag and the resumes."""
    from delfin.agent.swarm import mcp_server as M
    (swarm["root"] / "EMERGENCY_STOPPED").write_text("x\n")
    out = json.loads(M.h_clear_stop())
    assert out == {"cleared": True, "resumed": []}


# -- review 2026-12-06 of this change ------------------------------------------------

def _in_worktree(swarm, run, tid):
    wt = wave.run_dir(run) / tid
    wt.mkdir(parents=True, exist_ok=True)
    return subprocess.Popen(["sleep", "120"], cwd=str(wt), start_new_session=True)


def test_a_holder_of_the_worktree_does_not_make_a_stopped_member_the_guards(swarm):
    """A person stopped an ended member; a process sits in its worktree (a
    stage's git, a shell). The emergency stop ends that process but leaves
    the person's mark, and clearing the stop resumes nothing."""
    _member("r7", "a", _ended_pid(), started=time.time() - 60)
    wave.stop("r7", "a")                                   # a person's stop
    holder = _in_worktree(swarm, "r7", "a")
    try:
        guard.emergency_stop("test", by=wave.STOPPED_BY_THE_HOST_GUARD)
        holder.wait(timeout=10)                            # still ended
        mark = wave.load_state("r7")["agents"]["a"]["stopped"]
        assert mark["by"] == wave.STOPPED_BY_A_PERSON, mark
        assert guard.clear_stop()["resumed"] == []
    finally:
        if holder.poll() is None:
            holder.kill()


def test_clearing_the_stop_does_not_resume_a_finished_member(swarm, monkeypatch):
    """A member whose stage marked it final is not given a new session."""
    child = _running(swarm, "r8", "b")
    guard.emergency_stop("test", by=wave.STOPPED_BY_THE_HOST_GUARD)
    child.wait(timeout=10)
    (wave.run_dir("r8") / "b.final").write_text("")
    calls = []
    monkeypatch.setattr(wave, "resume", lambda *a, **k: calls.append(a) or {})
    assert guard.clear_stop()["resumed"] == [] and calls == []


def test_a_live_member_whose_time_cannot_be_read_is_not_a_share_of_zero(monkeypatch):
    """hidepid: the member is alive but /proc/<pid>/stat is unreadable. The
    share is unmeasured (None), which stops like the load alone; never 0."""
    monkeypatch.setattr(guard, "_slice_cpu_ticks", lambda: None)
    real_read = Path.read_text

    def read(self, *a, **k):
        if self.name == "stat" and self.parent.name == str(os.getpid()):
            raise PermissionError("hidepid")
        return real_read(self, *a, **k)
    monkeypatch.setattr(Path, "read_text", read)
    key = f"r9/a:{os.getpid()}"
    busy, own = guard.cpu_readings({key: {os.getpid()}})
    assert busy is not None and own is None
    st = {"cpu": {"busy": 1, "own": {key: 0}}}
    assert guard.own_cpu_share(st, {key: {os.getpid()}}) is None


def test_the_share_is_the_slices_where_there_is_one(monkeypatch):
    """With a slice cgroup the share is the slice's time -- members, their
    reparented children and the tick's real runs -- not the member trees."""
    ticks = {"slice": 1000, "busy": 50_000}
    monkeypatch.setattr(guard, "_slice_cpu_ticks", lambda: ticks["slice"])
    real_read = Path.read_text

    def read(self, *a, **k):
        if str(self) == "/proc/stat":
            return f"cpu  {ticks['busy']} 0 0 7000 0 0 0 0 0 0\n"
        return real_read(self, *a, **k)
    monkeypatch.setattr(Path, "read_text", read)
    st: dict = {}
    assert guard.own_cpu_share(st, {"r/a:1": {1}}) is None      # first sample
    ticks["slice"] += 600
    ticks["busy"] += 1000
    assert guard.own_cpu_share(st, {}) == pytest.approx(0.6)
