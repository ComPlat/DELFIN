"""A deploy under a running dashboard and agent service is noticed.

A deploy swaps the installed tree and writes DEPLOYED_VERSION; what was
running keeps its old modules, and ``__version__`` is the same on both
sides. Here: an install folder (a link to this checkout's package, with a
marker of its own), real processes started from it, then the marker of the
next deploy.

* ``delfin-voila status`` and the page say so, for a dashboard that recorded
  its build and for one from before that; nothing without a marker;
* ``delfin-voila restart`` replaces the launcher in place -- same pid, port
  and token, new build -- and refuses while a turn, a shell or a subagent
  runs, asked by the requester and by the launcher itself;
* an idle agent service moves over by itself, a busy one stays, one of
  another installation is left alone.
"""
from __future__ import annotations

import json
import os
import signal
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env
from delfin import build_marker, cli_voila
from delfin.agent import lifeline
from delfin.agent.service import launcher
from delfin.dashboard import server_record as SR
from delfin.dashboard import server_restart as RS
from delfin.dashboard import turn_record
from tui_service import ServiceProcess, turn

REPO = Path(__file__).resolve().parents[1]
OLD = "aaaa11111 deployed 2026-12-09T09:00:00+01:00"
NEW = "bbbb22222 deployed 2026-12-21T13:01:10+01:00"


@pytest.fixture
def install(tmp_path):
    folder = tmp_path / "inst"
    folder.mkdir()
    (folder / "delfin").symlink_to(REPO / "delfin")
    (folder / "DEPLOYED_VERSION").write_text(OLD + "\n")
    return folder


@pytest.fixture
def deployed(monkeypatch, tmp_path):
    """This process as one that started with OLD where NEW is installed."""
    (tmp_path / "DEPLOYED_VERSION").write_text(NEW + "\n")
    monkeypatch.setattr(build_marker, "root", lambda: str(tmp_path))
    monkeypatch.setattr(build_marker, "STARTED", OLD)
    monkeypatch.setattr(turn_record, "RECORD_DIR", str(tmp_path / "turns"))
    return tmp_path


def _record(**extra):
    rec = SR.own_record()
    rec.update({"port": 1, "ip": "127.0.0.1", "token": "k" * 43, "url": "/", "resume_path": "",
                "started_at": time.time() - 60, "build": OLD, "restart": True, **extra})
    return rec


# -- saying it -------------------------------------------------------------------

def test_the_status_names_both_builds_and_the_way_out(deployed, capsys):
    SR.write(_record())
    cli_voila.main(["status"])
    out = capsys.readouterr().out
    assert "aaaa11111, deployed 2026-12-09 09:00" in out and "bbbb22222" in out
    assert "delfin-voila restart" in out


def test_a_dashboard_from_before_the_record_is_older_and_is_never_signalled(deployed, capsys, monkeypatch):
    record = _record()
    del record["build"], record["restart"]
    SR.write(record)
    monkeypatch.setattr(os, "kill", lambda pid, sig: sig and pytest.fail("signalled"))
    cli_voila.main(["status"])
    out = capsys.readouterr().out
    assert "an earlier build" in out and "delfin-voila stop" in out
    assert cli_voila.main(["restart"]) == 1
    assert not RS.order(record)


def test_a_current_dashboard_says_so_and_no_marker_says_nothing(deployed):
    assert "the installed one" in RS.status_lines(_record(build=NEW))[0]
    (deployed / "DEPLOYED_VERSION").unlink()
    assert RS.status_lines(_record()) == []
    assert RS.page_state({"DELFIN_VOILA_PORT": "1"}) == (False, "")
    assert not launcher._other_build({"release": launcher._release()})


def test_the_page_judges_its_server_too(deployed, monkeypatch):
    monkeypatch.setattr(build_marker, "STARTED", NEW)          # a window opened after the deploy
    assert RS.page_state({"DELFIN_VOILA_PORT": "1", RS.BUILD_ENV: OLD})[0]
    assert RS.page_state({"DELFIN_VOILA_PORT": "1"})[0], "its launcher is from before the record"
    assert not RS.page_state({"DELFIN_VOILA_PORT": "1", RS.BUILD_ENV: NEW})[0]


def test_the_notice_restarts_only_when_nothing_runs(deployed, monkeypatch):
    SR.write(_record())
    sent, scripts = [], []
    monkeypatch.setattr(RS, "order", lambda record: sent.append(record) or True)
    monkeypatch.setattr(RS, "_new_code_loads", lambda: "")
    monkeypatch.setattr(RS, "NOT_RESTARTED_S", 3600)
    env = {"DELFIN_VOILA_PORT": "1", RS.BUILD_ENV: OLD, "DELFIN_DASHBOARD_URL_PATH": "/voila/render/d.ipynb"}
    notice = RS.Notice(scripts.append, env=env, poll=False)
    assert notice.box.layout.display == "" and "aaaa11111" in notice.text.value
    monkeypatch.setattr(RS, "blockers", lambda record: ["an agent turn runs"])
    notice.restart()
    assert not sent and not scripts and "an agent turn runs" in notice.text.value
    assert not notice.button.disabled
    monkeypatch.setattr(RS, "blockers", lambda record: [])
    notice.restart()
    assert len(sent) == 1 and "/voila/render/d.ipynb" in scripts[0]


def test_the_notice_is_hidden_on_current_code(deployed, monkeypatch):
    monkeypatch.setattr(build_marker, "STARTED", NEW)
    notice = RS.Notice(lambda js: None, env={}, poll=False)
    assert notice.box.layout.display == "none"


# -- what a restart would cut ---------------------------------------------------------

def test_a_turn_a_shell_and_a_subagent_each_hold_the_restart(deployed, monkeypatch):
    from delfin.agent import subagents
    record = _record()
    monkeypatch.setattr(subagents, "read_running", lambda **k: {})
    assert RS.blockers(record) == []
    turn_record.mark(True, kid="k1")
    try:
        monkeypatch.setattr(SR, "kernels", lambda r, timeout=5.0: [{"id": "k1"}])
        assert RS.blockers(record) == ["an agent turn runs"]
        monkeypatch.setattr(SR, "kernels", lambda r, timeout=5.0: None)
        assert RS.blockers(record) == ["an agent turn runs"], "a server that cannot say: assume its own"
        monkeypatch.setattr(SR, "kernels", lambda r, timeout=5.0: [{"id": "other"}])
        assert RS.blockers(record) == []
    finally:
        turn_record.mark(False, kid="k1")
    monkeypatch.setattr(subagents, "read_running", lambda **k: {"a": {"owner_pid": os.getpid()}})
    assert RS.blockers(record) == ["1 subagent runs"]
    monkeypatch.setattr(subagents, "read_running", lambda **k: {"a": {"owner_pid": os.getppid()}})
    assert RS.blockers(record) == []
    for name in (lifeline.ENV_PID, lifeline.ENV_TICKS):
        monkeypatch.setenv(name, "0")
    lifeline.claim_root()
    shell = subprocess.Popen(["sleep", "60"], start_new_session=True)
    try:
        lifeline.record_child(shell.pid, "shell")
        assert RS.blockers(record) == ["1 background shell of the agent runs"]
    finally:
        shell.kill()
        shell.wait()
    assert RS.blockers(record) == []


def test_what_cannot_be_counted_holds_the_restart(deployed, monkeypatch, tmp_path):
    """A shell ledger that exists but cannot be read, and a subagent whose
    owner is not recorded, each count as the dashboard's own: the restart
    waits instead of cutting what it could not count."""
    from delfin.agent import subagents
    record = _record()
    monkeypatch.setattr(subagents, "read_running", lambda **k: {})
    unreadable = tmp_path / "ledger-is-a-directory"
    unreadable.mkdir()
    monkeypatch.setattr(lifeline, "_ledger", lambda root: unreadable)
    assert RS.blockers(record) == ["background shells that could not be counted"]
    monkeypatch.setattr(lifeline, "_ledger", lambda root: tmp_path / "absent.jsonl")
    assert RS.blockers(record) == [], "no ledger: no shell was ever started"
    monkeypatch.setattr(subagents, "read_running", lambda **k: {"a": {"name": "x"}})
    assert RS.blockers(record) == ["a subagent whose owner cannot be read"]


def test_the_command_line_keeps_the_options_and_drops_the_token():
    argv = ["-c", "code", "--strict-port", "--port", "8866", "--token=s3cret", "--token", "s3cret",
            "--keep", "--open-browser", "--resume", "latest"]
    assert cli_voila._again_argv(argv, 8870) == [
        "-c", "code", "--strict-port", "--keep", "--resume", "latest", "--port", "8870", "--no-browser"]


# -- the real launcher -----------------------------------------------------------------

#: Stands for ``python -m jupyter server``: answers on --port, no kernels.
_JUPYTER = """
import http.server, sys
port = int(next(a.split('=', 1)[1] for a in sys.argv if a.startswith('--port=')))
class H(http.server.BaseHTTPRequestHandler):
    def do_GET(self):
        self.send_response(200); self.end_headers(); self.wfile.write(b'[]')
    def log_message(self, *a): pass
http.server.ThreadingHTTPServer(('127.0.0.1', port), H).serve_forever()
"""


def _wait(what, seconds=60.0):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        got = what()
        if got:
            return got
        time.sleep(0.1)
    return None


def test_restart_replaces_the_launcher_in_place(install, tmp_path):
    fakes = tmp_path / "fakes"
    (fakes / "voila").mkdir(parents=True)
    (fakes / "voila" / "__init__.py").write_text("")
    (fakes / "jupyter.py").write_text(_JUPYTER)
    env = child_env(tmp_path)
    for name in list(env):
        if name.startswith(("TMUX", "STY", "SLURM_", "DELFIN_PREVIEW", "DELFIN_VOILA", "DELFIN_LIFELINE")):
            del env[name]
    env["PYTHONPATH"] = f"{install}:{fakes}"
    work = tmp_path / "work"
    work.mkdir()
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    boot = "import sys; sys.path[:] = [p for p in sys.path if p not in ('', '.')]; "
    log = open(tmp_path / "log", "w+")
    proc = subprocess.Popen(
        [sys.executable, "-c", boot + "from delfin.cli_voila import main; raise SystemExit(main())",
         "--no-browser", "--strict-port", "--port", str(port)],
        env=env, cwd=work, stdin=subprocess.DEVNULL, stdout=log, stderr=log, start_new_session=True)

    def record():
        found = subprocess.run(
            [sys.executable, "-c", "import json; from delfin.dashboard import server_record as s; "
             "print(json.dumps(s.running()))"], env=env, cwd=work, capture_output=True, text=True)
        return json.loads(found.stdout or "null")

    def said():
        log.seek(0)
        return log.read()

    def restart():
        return subprocess.run(
            [sys.executable, "-c", boot + "from delfin.cli_voila import main; raise SystemExit(main())",
             "restart"], env=env, cwd=work, capture_output=True, text=True, timeout=120)
    try:
        before = _wait(record)
        assert before, said()
        assert before["build"] == OLD and before["restart"] is True and before["pid"] == proc.pid
        (install / "DEPLOYED_VERSION").write_text(NEW + "\n")

        # Busy: refused by the requester, and by the launcher when signalled anyway.
        turns = tmp_path / "turns"
        env["DELFIN_TURN_RECORD_DIR"] = str(turns)
        hold = subprocess.Popen(
            [sys.executable, "-c", "import sys; from delfin.agent import subagents as s; "
             "import json, os, time; s._RUNNING_DIR.mkdir(parents=True, exist_ok=True); "
             "(s._RUNNING_DIR / 'x.json').write_text(json.dumps({'owner_pid': int(sys.argv[1]), "
             "'started_at': time.time()}))", str(proc.pid)], env=env, cwd=work)
        assert hold.wait(60) == 0
        refused = restart()
        assert refused.returncode == 1 and "1 subagent runs" in refused.stderr, refused.stderr
        os.kill(proc.pid, signal.SIGUSR2)
        assert _wait(lambda: "Restart asked for and declined" in said()), said()
        assert record()["started_at"] == before["started_at"]
        assert subprocess.run([sys.executable, "-c", "from delfin.agent import subagents as s; "
                               "(s._RUNNING_DIR / 'x.json').unlink()"], env=env, cwd=work).returncode == 0

        done = restart()
        assert done.returncode == 0, done.stderr + said()
        after = record()
        assert after["build"] == NEW and after["started_at"] > before["started_at"]
        for same in ("pid", "proc_start", "port", "token"):
            assert after[same] == before[same], same
        assert after["server_pid"] != before["server_pid"]
        assert before["token"] not in Path(f"/proc/{proc.pid}/cmdline").read_text()
        assert os.readlink(f"/proc/{after['server_pid']}/cwd") == str(work.resolve())
        assert proc.poll() is None
    finally:
        proc.terminate()
        try:
            proc.wait(30)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
        log.close()


# -- the agent service --------------------------------------------------------------------

_LAUNCH = ("import json; from delfin.agent.service import launcher; "
           "print(json.dumps(launcher.ensure_service()['pid']))")


def _service(svc, install):
    env = child_env(svc.tmp)
    env.update(DELFIN_RUNTIME_DIR=svc.env["DELFIN_RUNTIME_DIR"],
               PYTHONPATH=os.pathsep.join([str(install), svc.env["PYTHONPATH"]]))
    svc.proc = subprocess.Popen([sys.executable, "-m", "delfin.agent.service.supervisor", "--idle-exit", "120"],
                                env=env, cwd=svc.tmp, start_new_session=True,
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    assert _wait(svc.socket.exists, 30)
    return env


def _launch(env, cwd):
    out = subprocess.run([sys.executable, "-c", _LAUNCH], env=env, cwd=cwd, capture_output=True,
                         text=True, timeout=120)
    return json.loads(out.stdout.strip().splitlines()[-1]), out.stderr


def test_an_idle_service_moves_over_to_the_deployed_build_and_keeps_its_session(install, tmp_path):
    svc = ServiceProcess(tmp_path, start=False)
    env = _service(svc, install)
    new = 0
    try:
        a = svc.client()
        assert a.hello["build"] == OLD
        sid = svc.session(a)
        turn(a, sid, "made before the deploy")
        a.request("session.detach", {"sessionId": sid})
        same, _ = _launch(env, tmp_path)
        assert same == svc.proc.pid, "the installed build: left alone"
        (install / "DEPLOYED_VERSION").write_text(NEW + "\n")
        old = svc.proc
        new, said = _launch(env, tmp_path)
        assert new != old.pid and "aaaa11111" in said and "bbbb22222" in said, said
        b = svc.client()
        assert b.hello["build"] == NEW
        assert next(s for s in b.hello["sessions"] if s["sessionId"] == sid)["state"] == "sleeping"
        assert _launch(env, tmp_path)[0] == new, "moved once, not in circles"
    finally:
        if new:
            os.kill(new, signal.SIGTERM)
        svc.stop()


def test_a_busy_service_keeps_its_turn_over_a_deploy(install, tmp_path):
    svc = ServiceProcess(tmp_path, start=False)
    env = _service(svc, install)
    try:
        a = svc.client()
        sid = svc.session(a, permissionMode="default")
        mark = len(a.events)
        a.request("session.prompt", {"sessionId": sid, "text": "please edit the parser"})
        a.wait_for(lambda e: e.get("type") == "permission.asked", after=mark, timeout=30)
        (install / "DEPLOYED_VERSION").write_text(NEW + "\n")
        got, said = _launch(env, tmp_path)
        assert got == svc.proc.pid and svc.proc.poll() is None
        assert "service restart" in said and "bbbb22222" in said
    finally:
        svc.stop()


def test_a_service_of_another_installation_is_left_alone(deployed):
    hello = {"release": launcher._release(), "build": "", "installRoot": "/somewhere/else"}
    assert not launcher._other_build(hello)
    assert launcher._other_build({**hello, "installRoot": build_marker.root()})
    assert launcher._other_build({"release": launcher._release()}), "from before builds were said"
    assert not launcher._other_build({**hello, "installRoot": build_marker.root(), "build": NEW})
