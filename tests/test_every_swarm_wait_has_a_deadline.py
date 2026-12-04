"""Every wait in the swarm has a deadline and a logged give-up.

Field case (2026-12-01): a helper loop of the shape
``until ssh host test -f X; do sleep 60; done`` ran 19 hours and logged
into a shared account every minute, because the file it waited for never
came. Swarm code carried the same shape: ``wave.resume``'s room-gate
waited for room forever (the exact field-case loop), ``wave.start``'s
queue wait slept forever when a task's ``after`` never ended,
``stages.serve`` advanced forever when a member never reached final, and
``job.run_in_job`` held its SLURM allocation forever when tmux never
reported the member windows dead.

This file is the ratchet and the proof:

* the AST scan (item 2) walks every module of ``delfin/agent/swarm/``
  and refuses a ``while`` loop that sleeps without a time-bound in
  sight. It is RED on origin/main naming the four unbounded loops
  (``guard.loop`` is the one named exemption, with its reason pinned);
  GREEN on the branch.
* the behaviour tests (item 1) drive the product entry points --
  ``cli.main(["swarm","wave","tick"])`` (the tick whose stage resumes
  members through the room-gate), ``job.run_in_job`` (the SLURM job
  body) and ``stages.serve`` -- against a wait that never comes. On the
  base they block (the alarm fails them); on the branch every one comes
  back inside its deadline and names the deadline in its answer, its
  event log, or its exit. Control cases (the wait is met, the member
  finishes) pass on both sides.

The budgets are settings -- ``agent.swarm.wait_max_s`` and
``agent.swarm.job_hold_max_s`` -- not compiled constants.
"""
from __future__ import annotations

import ast
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, job, stages, wave


# -- the scanner (item 2) -----------------------------------------------------------

_SWARM_DIR = Path(wave.__file__).parent

#: Loops this scan accepts unbounded, by (file stem, function), each with
#: the reason it is not a wait that can rot. An exemption without a reason
#: here is how an unbounded wait comes back.
EXEMPT_LOOPS = {
    ("guard", "loop"): "the tick service: systemd Restart=on-failure bounds "
                       "it by invocation (its `ticks` parameter exits after "
                       "n passes), and the loop is the part that must not end",
}

#: A while-loop that sleeps is bounded when its test or body mentions one
#: of these: a clock read, a deadline the code keeps, or a counted budget.
_BOUND_TOKENS = ("monotonic", "time.time", "deadline", "wait_max",
                 "GATE_WAIT", "_WAIT_S")


def _sleeps(node: ast.AST) -> bool:
    """Whether this subtree calls ``sleep`` (bare or ``time.sleep``)."""
    for sub in ast.walk(node):
        if isinstance(sub, ast.Call):
            f = sub.func
            name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "")
            if name == "sleep":
                return True
    return False


def _looks_bounded(node: ast.AST) -> bool:
    dump = ast.dump(node)
    return any(tok in dump for tok in _BOUND_TOKENS)


def scan_unbounded_waits(tree: ast.AST) -> list[dict]:
    """while-loops that call sleep with no time-bound in their test or body."""
    parents: dict = {}
    for node in ast.walk(tree):
        for ch in ast.iter_child_nodes(node):
            parents[ch] = node
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.While) or not _sleeps(node):
            continue
        if _looks_bounded(node.test) or _looks_bounded(ast.Module(body=node.body,
                                                                  type_ignores=[])):
            continue
        fname, p = "", parents.get(node)
        while p is not None:
            if isinstance(p, (ast.FunctionDef, ast.AsyncFunctionDef)):
                fname = p.name
                break
            p = parents.get(p)
        out.append({"function": fname, "line": node.lineno})
    return out


def _scan_tree(root: Path) -> list[dict]:
    found = []
    for path in sorted(root.glob("*.py")):
        for hit in scan_unbounded_waits(ast.parse(path.read_text())):
            hit["file"] = path.stem
            found.append(hit)
    return found


def test_the_scanner_finds_an_unbounded_wait_and_skips_a_bounded_one():
    """Control for the ratchet (this passes on both sides): the scan cannot
    pass just because it never finds anything."""
    bad = ast.parse("import time\ndef f():\n    while True:\n        time.sleep(60)\n")
    assert scan_unbounded_waits(bad) == [{"function": "f", "line": 3}]
    good = ast.parse(
        "import time\ndef f(b):\n"
        "    deadline = time.monotonic() + b\n"
        "    while not b:\n        time.sleep(min(1, deadline - time.monotonic()))\n")
    assert scan_unbounded_waits(good) == []


def test_every_poll_loop_in_the_swarm_has_a_deadline():
    """The ratchet: no while-loop in delfin/agent/swarm/ sleeps without a
    time-bound, except the one service loop named above with its reason."""
    all_hits = _scan_tree(_SWARM_DIR)
    found = [h for h in all_hits if (h["file"], h["function"]) not in EXEMPT_LOOPS]
    assert not found, (
        "unbounded wait(s) -- a loop that sleeps with no deadline in sight "
        "(the field case: 19 hours of polls for a file that never came); "
        "bound it with agent.swarm.wait_max_s: "
        + ", ".join(f"{h['file']}.py:{h['line']} in {h['function']}()" for h in found))
    # Every exemption must name a loop the scan actually hits: a stale entry
    # would hide a re-bounded loop behind a reason that no longer applies.
    assert {(h["file"], h["function"]) for h in all_hits} >= set(EXEMPT_LOOPS), (
        f"stale exemption(s): {sorted(set(EXEMPT_LOOPS) - {(h['file'], h['function']) for h in all_hits})} "
        "no longer match a sleep-loop; remove them (the reason dies with the loop)")


# -- the waits give up (item 1), through the product entry points -------------------

class _Hang(Exception):
    pass


def _alarm(seconds: int):
    """Fail the test (not just time out the runner) when a wait that should
    give up does not: on the base the alarm fires inside its sleep."""
    def _fire(signum, frame):
        raise _Hang(f"still waiting after {seconds}s -- this wait has no deadline")
    signal.signal(signal.SIGALRM, _fire)
    signal.setitimer(signal.ITIMER_REAL, seconds)


def _no_alarm():
    signal.setitimer(signal.ITIMER_REAL, 0)


@pytest.fixture
def swarm_home(tmp_path, monkeypatch):
    """A waves root and a git repo with a main branch, like the other tick
    tests; the member launcher and the systemctl seams are stubbed."""
    root = tmp_path / "waves"
    root.mkdir()
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text("import json, os, sys\n"
                      "print(json.dumps({'type': 'result', 'stop_reason': 'done',\n"
                      "  'session_id': 's', 'text': 'x', 'tool_calls': []}), flush=True)\n")
    state = {"cfg": dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                         max_load_per_core=1e9, wait_max_s=3.0,
                         slice=f"delfin-test-{os.getpid()}.slice")}
    cfg = state["cfg"]
    monkeypatch.setattr(wave, "settings", lambda: dict(state["cfg"]))
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    return {"root": root, "repo": repo, "cfg": cfg, "tmp": tmp_path}


def _fabricate_ended_member(swarm_home, run="deadl", tid="m1"):
    """A run whose member ended with a clean result and asked for nothing:
    the tick's stage will try to resume it -- the field-case wait for room."""
    d = swarm_home["root"] / run
    d.mkdir(parents=True)
    task = {"id": tid, "brief": "do it", "base": "main"}
    (d / "tasks.json").write_text(json.dumps([task]))
    log = d / f"{tid}.log"
    log.write_text(json.dumps({"type": "result", "stop_reason": "done",
                               "session_id": "s1", "text": "done", "tool_calls": []}) + "\n")
    wt = d / tid
    subprocess.run(["git", "-C", str(swarm_home["repo"]), "worktree", "add", "-q",
                    "-b", f"wave/{run}/{tid}", str(wt), "main"], check=True)
    (d / "state.json").write_text(json.dumps({
        "driven": True, "stages": True, "repo": str(swarm_home["repo"]),
        "agents": {tid: {"pid": 99999999, "branch": f"wave/{run}/{tid}",
                         "worktree": str(wt), "log": str(log),
                         "started": time.time(), "task": task}}}))
    return d


def test_the_tick_that_cannot_get_room_gives_up_and_says_so(swarm_home):
    """The field case, in the product: the tick advances a stage whose
    resume waits for room that never comes. Drive cli.main -- the tick
    itself, not the helper. On the base the tick blocks in resume's
    unbounded room loop; on the branch it returns within the deadline,
    records the give-up event, and leaves the member unresumed (its ask
    marker rolled back) for the next tick to try again."""
    d = _fabricate_ended_member(swarm_home)
    swarm_home["cfg"]["min_available_gb"] = 1e9          # the room never opens
    from delfin.agent import cli
    _alarm(40)
    try:
        rc = cli.main(["swarm", "wave", "tick"])
    finally:
        _no_alarm()
    assert rc == 0
    assert not (d / "m1.asked").exists()                 # rolled back: retry next tick
    assert (d / "state.json").read_text().count("99999999") == 1   # not restarted
    assert "resume_wait_timeout" in (d / "events.jsonl").read_text()
    assert "wait_max_s" in (d / "state.json").read_text()          # said in the record


def test_the_tick_resumes_normally_when_there_is_room(swarm_home):
    """Control (green on both sides): the room is there, the tick resumes
    the ended member as it always did."""
    d = _fabricate_ended_member(swarm_home)
    from delfin.agent import cli
    _alarm(60)
    try:
        rc = cli.main(["swarm", "wave", "tick"])
    finally:
        _no_alarm()
    assert rc == 0
    st = json.loads((d / "state.json").read_text())
    assert st["agents"]["m1"]["pid"] != 99999999         # the member was restarted


def _job_env(tmp_path):
    return {"SLURM_JOB_ID": "17", "TMPDIR": str(tmp_path / "jt"), "PATH": "/usr/bin"}


def _job_repo(tmp_path, monkeypatch):
    from delfin.agent import lifeline
    monkeypatch.setenv(lifeline.ENV_PID, "1")      # inherited from the login node
    monkeypatch.setenv(lifeline.ENV_TICKS, "")
    r = tmp_path / "jrepo"
    r.mkdir()
    for args in (["init", "-q"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=r, check=True)
    (r / "README").write_text("x\n")
    subprocess.run(["git", "add", "."], cwd=r, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=r, check=True)
    (r / "spec.yaml").write_text(
        "goal: Ship the feature\nlimits:\n  max_sessions: 24\n  start_spacing_s: 0\n"
        "packages:\n  - name: p0\n    owned: [\"area0/**\"]\n    task: Build part 0\n")
    from delfin import scheduler_client
    scheduler_client.reset()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    return r


class _Windows:
    def __init__(self, stdout):
        self.returncode = 0
        self.stdout = stdout

    def __call__(self, *args, env=None):
        self.calls.append(args[0])
        return self

    calls: list = []


def test_the_job_hold_gives_up_instead_of_burning_the_wall_time(tmp_path, monkeypatch):
    """The SLURM job body holds until every member window dies; a tmux that
    never reports them dead used to hold the allocation for its whole wall
    time. The hold now stops at agent.swarm.job_hold_max_s: the job says
    the deadline, ends the session, and exits nonzero."""
    r = _job_repo(tmp_path, monkeypatch)
    stub = _Windows("hub 0\np0-builder 0\n")
    stub.calls = []
    monkeypatch.setattr(job, "_user_settings",
                        lambda: {"agent": {"swarm": {"job_hold_max_s": 0.2}}})
    _alarm(40)
    said = []
    try:
        rc = job.run_in_job(r / "spec.yaml", r, env=_job_env(tmp_path),
                            tmux=stub, sleep=time.sleep, poll_s=0.02,
                            start_members=lambda spec, **kw: None,
                            mem_gb=lambda: 100.0, say=said.append)
    finally:
        _no_alarm()
    assert rc == 1
    assert any("job_hold_max_s" in s for s in said), said
    assert "kill-session" in stub.calls


def test_the_job_hold_ends_normally_when_the_windows_die(tmp_path, monkeypatch):
    """Control (green on both sides): windows report dead, the job ends 0."""
    r = _job_repo(tmp_path, monkeypatch)
    stub = _Windows("hub 1\np0-builder 1\n")
    stub.calls = []
    monkeypatch.setattr(job, "_user_settings",
                        lambda: {"agent": {"swarm": {"job_hold_max_s": 0.2}}})
    _alarm(40)
    try:
        rc = job.run_in_job(r / "spec.yaml", r, env=_job_env(tmp_path),
                            tmux=stub, sleep=time.sleep, poll_s=0.02,
                            start_members=lambda spec, **kw: None,
                            mem_gb=lambda: 100.0, say=lambda t: None)
    finally:
        _no_alarm()
    assert rc == 0
    assert "kill-session" in stub.calls


def test_serve_gives_up_when_a_member_never_finishes(swarm_home, capsys):
    """stages.serve advanced forever for a run that never reached final.
    It now stops at agent.swarm.wait_max_s, says the deadline, and returns
    1 -- a stopped server, not a silent one."""
    _fabricate_ended_member(swarm_home, run="serv", tid="s1")
    swarm_home["cfg"]["min_available_gb"] = 1e9      # the ask-resume cannot get room
    swarm_home["cfg"]["wait_max_s"] = 0.3            # the serve bound itself
    _alarm(40)
    try:
        rc = stages.serve("serv", every_s=0.05)
    finally:
        _no_alarm()
    assert rc == 1
    assert "wait_max_s" in capsys.readouterr().out


def test_serve_returns_when_every_member_is_final(swarm_home):
    """Control (green on both sides)."""
    d = _fabricate_ended_member(swarm_home, run="serv0k", tid="f1")
    (d / "f1.final").write_text("")
    _alarm(40)
    try:
        rc = stages.serve("serv0k", every_s=0.05)
    finally:
        _no_alarm()
    assert rc == 0


def test_start_stops_waiting_when_no_task_can_launch(swarm_home):
    """wave.start(wait=True) with a task whose after: never ends slept
    forever. Here it returns once agent.swarm.wait_max_s passed without a
    launch, records start_wait_timeout for the waiting task, and says what
    is still waiting."""
    swarm_home["cfg"]["wait_max_s"] = 0.3
    _alarm(40)
    try:
        out = wave.start("stq", [{"id": "late", "brief": "b", "after": ["nosuch/never"]}],
                         swarm_home["repo"], wait=True, poll_s=0.05)
    finally:
        _no_alarm()
    assert out["started"] == []
    assert out["waiting"] == ["late"]
    ev = (swarm_home["root"] / "stq" / "events.jsonl").read_text()
    assert "start_wait_timeout" in ev


def test_start_launches_a_ready_task_and_returns(swarm_home):
    """Control (green on both sides): a ready task starts and the waiting
    start ends with it started."""
    _alarm(60)
    try:
        out = wave.start("stqok", [{"id": "now", "brief": "b", "base": "main"}],
                         swarm_home["repo"], wait=True, poll_s=0.05)
    finally:
        _no_alarm()
    assert out["started"] == ["now"] and out["waiting"] == []
