"""A member that exited is not counted live, and its starter keeps no zombie.

MEASURED (2026-12-11, a cluster host): the swarm server started members with
``wave_resume`` and dropped the ``Popen`` it made. Nothing ever waited for
them, so every member that ended stayed in kernel state ``Z`` with the server
as its parent, one per resumed session, for as long as the server ran. A
zombie still answers ``kill(pid, 0)``; where /proc is mounted
``hidepid=invisible`` its state letter cannot be read at all, and the start
time the member had registered about itself then vouched for the zombie as
live. Either way the tick's ``dirty_resume`` asked, was told "still running",
and asked again every four minutes, forever.

The package has two halves and this file proves both, on the tree as it is:

  * the LIVENESS half -- a pid that has ended is answered "not live" by the
    one helper every caller uses (``wave.alive``), including where /proc
    cannot be read, and the ask does not take the exit status from whoever
    owns it;
  * the STARTER half -- the process that starts a member collects its exit,
    so no zombie is left behind and the number is free again.

What drives the claim (rule 2): the members are started through the product's
own verbs, ``mcp_server.h_start`` and ``h_resume`` (the tools the server
registers for ``wave_start`` / ``wave_resume``), as real python children of
this process, in a real git worktree, with a stand-in member that needs no
model and no network (the harness of ``test_the_tick_resumes_what_a_reboot_ended``).
Liveness is asked through ``wave.alive`` / ``wave.member_alive`` -- the helper
every consumer of it goes through (``wave.resume``, ``live_members``, the
tick, ``ended``, ``status``).

RED ON ``origin/main``, each for its stated reason:

  * ``test_a_zombie_left_uncollected_is_not_live`` -- the starter drops its
    ``Popen`` and the liveness answer is right only where /proc reads; the
    hidepid assertion is the field shape and is False on the base.
  * ``test_the_starter_collects_the_member_it_started`` -- on the base the
    ended member is still an unreaped child of this process and its pid slot
    is still held.
  * ``test_a_resumed_member_is_collected_and_leaves_no_zombie`` -- both
    sessions of a resume are left uncollected on the base;
  * ``test_the_resume_of_a_hidden_zombie_launches_instead_of_waiting`` -- the
    field loop end to end: a recorded zombie whose /proc entry is hidden is
    answered "still running" by the base, so the resume never launches.

The controls pass on both trees: a RUNNING member is live and leads its own
process group (a stop's ``killpg`` reaches it), and a liveness ask never takes
the exit status of a child somebody is waiting for.

A child started here goes through ``conftest.child_env``: it is a real python
child, so its HOME and scratch state are redirected before the launch.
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

from delfin.agent import process_guard
from delfin.agent.swarm import guard, mcp_server as M, wave

#: A stand-in member: no model, no network. It writes the closing stream-json
#: a real session ends with, and it can be told to sleep, so a test can look
#: at a RUNNING member as well as at one that has ended.
_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
words = {w.split("=", 1)[0]: w.split("=", 1)[1] for w in brief.split() if "=" in w}
if "SLEEP" in words:
    time.sleep(float(words["SLEEP"]))
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}],
                  "text": "brief was: " + brief[:200]}))
'''


def _proc_state(pid: int) -> str | None:
    """The kernel's OWN state letter for *pid*, or None when no entry stands.

    Read raw, never through the helper under test, so the same assertion
    means the same thing on the base and on the branch.
    """
    try:
        text = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8")
    except OSError:
        return None
    return text[text.rindex(")") + 1:].split()[0]


def _unreaped_child_of_mine(pid: int) -> bool:
    """Whether the kernel still reports *pid* as this process's child.

    ``waitid`` with ``WNOWAIT`` answers WITHOUT collecting: a child that is
    running, or exited and unreaped, is reported; one already collected -- or
    never ours -- raises ``ChildProcessError``. This is the kernel's own
    question, so it binds to no /proc at all.
    """
    try:
        os.waitid(os.P_PID, pid, os.WEXITED | os.WNOWAIT | os.WNOHANG)
    except ChildProcessError:
        return False
    return True


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository with main, and stand-in members.

    The harness of ``test_the_tick_resumes_what_a_reboot_ended``, plus
    ``child_env``: the member is a real python child of ``_launch``, which
    passes ``dict(os.environ, ...)``, so the redirected HOME the child must
    run under is set HERE, in the parent, before the launch.
    """
    env = child_env(tmp_path)
    for k in ("HOME", "DELFIN_SCRATCH_STATE", "PYTHON_KEYRING_BACKEND"):
        monkeypatch.setenv(k, env[k])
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
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    return {"root": root, "repo": repo}


def _task(tid, **kw):
    return {"id": tid, "brief": "work", "base": "main", **kw}


def _h(value) -> dict:
    """One MCP helper's JSON answer (``h_start``/``h_resume`` return a str)."""
    if isinstance(value, dict):
        return value
    text = str(value).strip()
    start = text.find("{")
    assert start >= 0, f"no JSON answer: {text!r}"
    return json.loads(text[start:])


def _started(run, tid, waves, brief="hello"):
    """Start one member through ``h_start`` and return its recorded pid."""
    M.h_start(run, [_task(tid, brief=brief)], str(waves["repo"]), stages_on=False)
    return int(wave.load_state(run)["agents"][tid]["pid"])


def _wait_ended(pid, timeout=30):
    """Wait until *pid*'s process has ended, whichever fast way it ends.

    Two shapes are waited for, because the two trees end a member
    differently: the BRANCH collects it, so its ``/proc`` entry disappears
    (or turns ``X``); the BASE leaves it a zombie, state ``Z``. Either is
    "ended"; the message names what was seen when neither arrives.
    """
    deadline = time.time() + timeout
    while time.time() < deadline:
        st = _proc_state(pid)
        if st is None or st in ("Z", "X"):
            return st
        time.sleep(0.02)
    raise AssertionError(f"pid {pid} never ended (kernel state {_proc_state(pid)!r})")


def _hide_stat(monkeypatch, pid):
    """What ``hidepid=invisible`` does for one pid: its ``stat`` read is EACCES.

    That is what the mount does to a non-dumpable process, and it is the case
    ``process_guard.hidden`` detects. ``kill(pid, 0)`` still reaches the pid,
    which is exactly why the base reads such a zombie as live. Every other
    ``/proc`` read passes through untouched.
    """
    real = Path.read_text
    target = Path(f"/proc/{pid}/stat")

    def patched(self, *a, **k):
        if Path(self) == target:
            raise PermissionError(13, "hidepid=invisible")
        return real(self, *a, **k)
    monkeypatch.setattr(Path, "read_text", patched)


def test_a_zombie_left_uncollected_is_not_live(waves, monkeypatch):
    """The liveness half, on the zombie shape itself, /proc readable and not.

    A child is started the way the base's ``_launch`` started one -- a real
    ``Popen`` with ``start_new_session`` whose handle is then dropped -- and
    left to exit uncollected. Then:

      * with /proc readable, the state letter is ``Z`` and the helper says
        not-live (this half holds on the base too; it is the control half);
      * with the member's ``stat`` unreadable and its start time vouched for
        by its own register -- the FIELD shape -- the base answers LIVE
        (RED on the base) and the branch answers not-live.

    A member is not faked into existence: ``process_guard.protect`` really
    makes a member non-dumpable, and ``hidden_record`` really reads the
    register a protected process writes. Only the mount is emulated, because
    this cage cannot mount one.
    """
    from delfin.agent import proc_identity

    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"],
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True)
    pid = proc.pid
    try:
        fingerprint = proc_identity.process_start(pid)
        assert fingerprint.isdigit(), "a Linux process has a start time in ticks"
        proc.terminate()
        state = _wait_ended(pid)
        assert state == "Z", f"expected an uncollected zombie, kernel state {state!r}"
        # /proc readable: already answered ended on both trees.
        assert wave.alive(pid) is False, (
            "an uncollected zombie answered live")
        # The FIELD shape: stat unreadable, the member's own register
        # vouching for its start.
        _hide_stat(monkeypatch, pid)
        monkeypatch.setattr(process_guard, "hidden_record",
                            lambda p, kind=None: {"pid": int(p),
                                                  "ticks": int(fingerprint)})
        assert wave.alive(pid) is False, (
            f"a zombie whose /proc entry is hidden answered live (pid {pid}); "
            f"this is the shape the tick's resume looped on")
        assert wave.member_alive({"pid": pid, "proc_start": fingerprint}) is False
    finally:
        proc.wait()


def test_the_starter_collects_the_member_it_started(waves):
    """The starter half, through the product's own start verb.

    On the base nothing ever waits for the member ``h_start`` launched, so it
    stays this process's unreaped child for good (RED). On the branch the
    launch registers the member with ``child_reap`` and the next launch pass
    collects it: the kernel reports the pid as collected and the number is
    free again.

    The pass is the product's design, not a concession: ``child_reap`` waits
    on a registered child at the four points that already ask "who is still
    running", and an exited member is never live in between (``wave.alive``
    reads the state letter). So this drives the next start verb and asserts
    the ended session is gone after it.
    """
    pid = _started("r1", "m1", waves)
    _wait_ended(pid)
    assert _unreaped_child_of_mine(pid), (
        "the member was collected without any pass running, so this test's "
        "premise (a zombie the pass must collect) does not hold")
    from delfin.agent import child_reap
    gone = child_reap.reap()               # the pass a start/resume runs
    assert pid in gone, (
        f"member pid {pid} was registered with the reaper but the pass did "
        f"not collect it (collected {gone})")
    assert _unreaped_child_of_mine(pid) is False, (
        f"member pid {pid} is still an unreaped child of the starter after "
        f"the reap pass")
    assert _proc_state(pid) in (None, "X"), (
        f"member pid {pid} is still held by its starter (kernel state "
        f"{_proc_state(pid)!r})")


def test_a_resumed_member_is_collected_and_leaves_no_zombie(waves):
    """The resume path, through the verb the server registers.

    ``h_resume`` is what ``wave_resume`` calls. On the base nothing collects
    the first session, and the resumed one is left a zombie as well (RED).
    On the branch the ended member is not live, the resume launches, and both
    pids -- the first session's and the resumed one's -- are collected by the
    reaper the launch path runs.

    What this does NOT claim: on a plain-/proc host the base already answers
    the first session not-live (the state letter reads ``Z``), so the resume
    itself succeeds there. The refusal this package fixes needs /proc hidden,
    and that shape is driven end to end by
    ``test_the_resume_of_a_hidden_zombie_launches_instead_of_waiting``.
    """
    from delfin.agent import child_reap
    run = "r2"
    first = _started(run, "arm", waves)
    _wait_ended(first)
    got = _h(M.h_resume(run, "arm", "your worktree is dirty; commit it"))
    assert got.get("resumed") is True, (
        f"the resume of an exited member was refused: {got.get('why')!r}")
    second = int(got["pid"])
    assert second != first, "the resume did not start a new session"
    _wait_ended(second)
    # The resume every start verb runs: the pass collects what ended.
    child_reap.reap()
    for label, pid in (("first session", first), ("resumed session", second)):
        assert _unreaped_child_of_mine(pid) is False, (
            f"the {label} (pid {pid}) is still an unreaped child of the "
            f"starter after the reap pass")


def test_the_resume_of_a_hidden_zombie_launches_instead_of_waiting(waves, monkeypatch):
    """The FIELD LOOP itself: a recorded member that is an uncollected zombie
    whose /proc entry is hidden must not be answered "still running".

    The starter half means this tree does not produce such a member by
    itself, so the shape is built the way the base produced it: a real child
    started with ``start_new_session`` and its handle dropped, and a run
    state naming that pid -- which is all ``wave.resume`` reads.

    On the base the helper's no-/proc fallback answers live, so the resume is
    refused ``"still running"`` and the tick's ``dirty_resume`` asks again
    every pass, forever (RED). On the branch the kernel's own answer for an
    exited child stands, and the resume launches.
    """
    from delfin.agent import proc_identity

    run = "r3"
    # A real member first, so the resume has a worktree and a branch to
    # launch in; its session is collected by this tree's own starter.
    _started(run, "arm", waves)
    _wait_ended(int(wave.load_state(run)["agents"]["arm"]["pid"]))
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"],
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True)
    pid = proc.pid
    try:
        fingerprint = proc_identity.process_start(pid)
        proc.terminate()
        assert _wait_ended(pid) == "Z", "the pid did not become an uncollected zombie"
        # The state the tick's resume reads, naming the zombie. A state
        # record, not a helper call: `wave.resume` is the decision under test.
        with wave._state_lock(run):
            st = wave.load_state(run)
            rec = st["agents"]["arm"]
            rec["pid"] = pid
            rec["proc_start"] = fingerprint
            rec["started"] = time.time() - 60
            wave._save_state(run, st)
        _hide_stat(monkeypatch, pid)
        monkeypatch.setattr(process_guard, "hidden_record",
                            lambda p, kind=None: {"pid": int(p),
                                                  "ticks": int(fingerprint)})
        got = _h(M.h_resume(run, "arm", "your worktree is dirty; commit it"))
        assert got.get("resumed") is True, (
            f"the resume of a hidden zombie was refused: {got.get('why')!r} "
            f"-- this is the loop the tick repeated every four minutes")
        _wait_ended(int(got["pid"]))
    finally:
        proc.wait()


def test_control_a_running_member_is_live_and_leads_its_group(waves):
    """GREEN ON BOTH: the fix collects an ending, it does not move a member.

    A member that is still running answers live, and ``pid == getpgid(pid)``:
    that is the process-group id ``wave.stop``'s ``killpg`` signals and what
    its scope places. A "fix" that stopped starting the member, or moved it
    out of its own process group, fails here.
    """
    pid = _started("r0", "c1", waves, brief="SLEEP=30")
    try:
        assert wave.alive(pid) is True, "the running member is not live"
        assert os.getpgid(pid) == pid, (
            f"member pid {pid} leads process group {os.getpgid(pid)}: a stop "
            f"would not reach it with killpg")
        assert _unreaped_child_of_mine(pid) is True, (
            "a running member is not this process's child")
    finally:
        wave.stop("r0", "c1")
        _wait_ended(pid)


def test_control_a_liveness_ask_never_takes_an_exit_status(waves):
    """GREEN ON BOTH: asking liveness must not consume what a waiter needs.

    A2's ``reap`` in the liveness helper called ``waitpid`` on our own
    children, which STEALS the exit status: measured, a child that exited 3
    then answered ``Popen.wait()`` with 0, and a starter that keeps its
    ``Popen`` (this branch) read 0 for a member that failed. The helper is
    asked repeatedly about a running child and about a stranger's pid, and
    the child's real code must still arrive.
    """
    child = subprocess.Popen([sys.executable, "-c",
                              "import sys, time; time.sleep(0.5); sys.exit(7)"],
                             stdin=subprocess.DEVNULL)
    try:
        assert wave.alive(child.pid) is True      # running: live, and untouched
        assert wave.alive(child.pid) is True
        assert wave.alive(os.getppid()) is True   # not ours to collect
        assert child.wait(timeout=20) == 7, (
            "a liveness ask consumed the child's exit status")
    finally:
        if child.poll() is None:
            child.kill()
            child.wait()


def test_a_zombie_owned_by_another_process_is_not_live(waves, monkeypatch):
    """The liveness half where ``exited_child`` CANNOT answer: not our child.

    ``exited_child`` asks the kernel about THIS process's own children, and
    the kernel refuses every other relation with ``ECHILD``. A zombie whose
    parent is somebody else -- the shape of a member started by a launcher
    that has since moved on -- therefore falls through to the state letter,
    and that letter is the only fact that can answer it (``proc_identity``
    line ``alive``'s ``return False`` on an ended state).

    Measured on this tree (2026-12-14): the grandchild below is state ``Z``
    with its real parent still running; ``exited_child`` is ``False`` for it
    and ``state`` is ``"Z"``. With the state-letter branch mutated to answer
    "live", ``wave.alive`` reports the zombie as live -- and that is a member
    the resume loop would wait on forever.

    A real grandchild is started (a real ``fork`` held unreaped by a real
    child), so nothing here is faked: only the parentage is what it is.
    """
    from delfin.agent import proc_identity

    holder = r'''
import os, sys, time
g = os.fork()
if g == 0:
    os._exit(7)
with open(sys.argv[1], "w") as fh:
    fh.write(str(g))
time.sleep(60)
'''
    target = waves["root"].parent / "grandchild.pid"
    proc = subprocess.Popen([sys.executable, "-c", holder, str(target)],
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True)
    try:
        deadline = time.time() + 20
        gpid = None
        while time.time() < deadline:
            if target.exists():
                try:
                    gpid = int(target.read_text().strip())
                    break
                except (OSError, ValueError):
                    pass
            time.sleep(0.02)
        assert gpid, "the holder never wrote its child's pid"
        state = _wait_ended(gpid)
        assert state == "Z", (
            f"expected an uncollected zombie, kernel state {state!r}")

        # The premise this test rests on: the kernel WILL not answer for a pid
        # that is not our child, so the state letter is the only answer left.
        assert _unreaped_child_of_mine(gpid) is False, (
            "the grandchild is this process's own child; the case is not set up")
        assert proc_identity.exited_child(gpid) is False, (
            "exited_child answered for a pid that is not this process's child")

        assert wave.alive(gpid) is False, (
            f"a zombie owned by another process answered live (pid {gpid}); "
            f"a resume would wait on it forever")
        assert wave.member_alive({"pid": gpid}) is False, (
            "the member record of another process's zombie answered live")
    finally:
        proc.kill()
        proc.wait()


def test_a_pid_the_kernel_refuses_to_answer_about_is_not_live(waves):
    """The ``except OSError`` arm of ``exited_child``: a refusal is not a yes.

    ``waitid(P_PID, ..)`` raises ``EINVAL`` for a pid that is not positive --
    measured on this tree (2026-12-14): pid ``0`` (the caller's own process
    group) and pid ``-1`` (every child) both raise ``OSError errno=22``. The
    arm answers ``False`` ("not an exited child of mine"), which is the
    fail-closed answer: it makes ``ended`` fall through to the state letter
    instead of claiming an ended child it cannot see.

    Mutated to answer "yes", the arm would make ``ended`` true for every
    such pid, and ``wave.alive`` would report a RUNNING process-group leader
    as not live. That is the dangerous direction: the tick would relaunch a
    member that is still working.

    The callers are the product's own liveness question, ``wave.alive``,
    which normalises a non-positive pid to "not live" -- so this pins the
    arm's answer at the helper that holds it AND at the entry point every
    consumer uses.
    """
    from delfin.agent import proc_identity

    for pid in (0, -1):
        try:
            os.waitid(os.P_PID, pid, os.WEXITED | os.WNOWAIT | os.WNOHANG)
        except OSError as exc:
            assert exc.errno == 22, (
                f"pid {pid} raised errno {exc.errno}, not the EINVAL the arm "
                f"is written for")
        else:
            pytest.fail(f"the kernel answered for pid {pid}; the arm is "
                        f"not reachable that way on this host")
        # The arm itself: a refusal by the kernel is "not my exited child".
        assert proc_identity.exited_child(pid) is False, (
            f"exited_child({pid}) claimed an ended child the kernel refused "
            f"to report; ended() then answers for a pid it cannot see")
        # And the fail direction the arm protects: a refusal must NOT be
        # reported as an ended process by the helper built on it.
        assert proc_identity.ended(pid) is False, (
            f"ended({pid}) reported an ended process off a refused waitid")


def test_a_chain_step_whose_runner_is_a_strangers_zombie_reads_interrupted(
        tmp_path, monkeypatch):
    """The state letter answers where ``exited_child`` cannot, through the product.

    ``test_a_zombie_owned_by_another_process_is_not_live`` pins the helper
    ``wave.alive`` uses. The OTHER entry point that asks about a pid is the
    chain: ``chain_liveness.runner_liveness`` asks ``proc_identity.alive``
    (with the fingerprint, host and pid namespace), which is a different
    function from ``proc_identity.ended`` and reaches the state-letter branch
    directly.

    Measured on this tree (2026-12-14): a zombie whose parent is another
    process has state ``Z``; ``proc_identity.alive`` answers ``False`` and the
    chain says the step was interrupted. With that branch mutated to "live",
    the chain reads ``RUNNING`` for a step nobody is running -- so a resume is
    never offered, and the person waits on a dead step.

    The step is a real ``ChainState`` step (the product's own object), and the
    answer is ``runner_liveness``'s, not a helper's.
    """
    from delfin.agent import proc_identity
    from delfin.tools import chain_liveness as cl
    from delfin.tools import chain_state as cs

    holder = r'''
import os, sys, time
g = os.fork()
if g == 0:
    os._exit(7)
with open(sys.argv[1], "w") as fh:
    fh.write(str(g))
time.sleep(60)
'''
    target = tmp_path / "grandchild.pid"
    proc = subprocess.Popen([sys.executable, "-c", holder, str(target)],
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True)
    try:
        deadline = time.time() + 20
        gpid = None
        while time.time() < deadline:
            if target.exists():
                try:
                    gpid = int(target.read_text().strip())
                    break
                except (OSError, ValueError):
                    pass
            time.sleep(0.02)
        assert gpid, "the holder never wrote its child's pid"
        assert _wait_ended(gpid) == "Z", "the grandchild is not a zombie"
        # The premise: not our child, so only the state letter can answer.
        assert proc_identity.exited_child(gpid) is False, (
            "the grandchild is this process's child; the case is not set up")
        fingerprint = proc_identity.process_start(gpid)
        assert fingerprint, "a zombie still has a readable start time"

        chain = cs.ChainState.create(name="demo", work_dir=tmp_path)
        chain.add_step("xtb_opt", "xtb_opt", params={"charge": 0})
        chain.steps[0].mark_submitted("local", runner={
            "pid": gpid, "start": fingerprint,
            "host": __import__("socket").gethostname(),
            "pid_ns": cl._pid_namespace()})
        chain.save()
        alive, why = cl.runner_liveness(chain.steps[0])
        assert alive == cl.GONE, (
            f"a chain step whose runner is another process's zombie read "
            f"{alive!r} ({why!r}); a resume would never be offered")
    finally:
        proc.kill()
        proc.wait()
