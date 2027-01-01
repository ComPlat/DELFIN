"""A statusLine command that outlives its time leaves nothing behind.

``render_status_line`` ran the user's statusLine ``command`` with
``subprocess.run(cmd, shell=True, timeout=…)``. The timeout kills only
the ``/bin/sh`` child -- every ``&`` job the command started keeps
running. The status line is re-rendered on every status refresh
(``repl._update_status``, the dashboard footer), so a statusLine command
like ``xsetroot -N "$(date)" & sleep 30`` orphaned a live process per
refresh, forever.

Expected after routing the launch through ``contained_run.run_shell``:
when the time is up, the command's WHOLE process group is ended, so
after ``render_status_line`` returns nothing of it is still alive. A
command that finishes inside its time still renders its stdout, stripped
and capped -- the old behaviour, pinned by the control test below, which
passes on both trees.

The probe prints ``$!`` of each backgrounded ``sleep`` so the test
watches exactly the processes the command started (``$$`` inside
``( … ) &`` stays the OUTER shell's pid, which dies on its own -- it
would record nothing worth watching), and writes them to a file so a
crash still shows what to clean up.
"""
from __future__ import annotations

import json
import os
import time

import pytest

from delfin.agent import status_line as S


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    try:
        with open(f"/proc/{pid}/stat") as fh:
            return fh.read().split(")")[-1].split()[0] != "Z"
    except OSError:
        return True


def _wait_dead(pid, s=8.0):
    end = time.monotonic() + s
    while time.monotonic() < end and _alive(pid):
        time.sleep(0.05)
    return not _alive(pid)


@pytest.fixture
def home(tmp_path, monkeypatch):
    h = tmp_path / "home"
    (h / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(S.Path, "home", classmethod(lambda cls: h))
    return h


def _user_spec(home, spec):
    (home / ".delfin" / "settings.json").write_text(
        json.dumps({"statusLine": spec}), encoding="utf-8")


def _ctx(tmp_path):
    return S.StatusContext(workspace=tmp_path, mode="default", branch="b")


def test_a_status_command_that_outlives_its_time_leaves_no_orphans(home, tmp_path):
    # 'sleep 60 >/dev/null & wait': the background sleep records its pid,
    # the shell then waits in the foreground so the timeout fires. The old
    # launch killed only /bin/sh; the sleep stayed alive -- one orphan per
    # status refresh, forever. (The sleeps write to /dev/null so the
    # captured pipes close with the shell: subprocess.run's post-timeout
    # second communicate() would otherwise sit on the orphan's pipe for
    # the whole sleep -- blocking every refresh, another face of the same
    # bug, kept out of this assertion so it fails on the orphan itself.)
    pidfile = tmp_path / "pids"
    _user_spec(home, {
        "command": f"sleep 60 >/dev/null 2>&1 & echo $! >> {pidfile}; wait",
        "timeout_s": 0.5,
    })
    started = time.monotonic()
    line = S.render_status_line(_ctx(tmp_path))
    elapsed = time.monotonic() - started
    assert line == ""            # the contract on a failing command
    assert elapsed < 15, f"render blocked for {elapsed:.1f}s"
    deadline = time.monotonic() + 3.0

    def _recorded():
        try:
            return pidfile.read_text().split()
        except OSError:
            return []

    pids: list[int] = []
    while time.monotonic() < deadline:
        pids = [int(p) for p in _recorded()]
        if pids:
            break
        time.sleep(0.05)
    assert pids, "the command never recorded the child it started"
    for pid in pids:
        assert _wait_dead(pid), f"statusLine child {pid} survived the render"


def test_a_fast_status_command_keeps_its_exact_output(home, tmp_path):
    # Control/pin for the move: stdout stripped, capped at 240 chars;
    # stderr and exit code ignored. Identical before and after routing
    # through the owner -- this passes on both trees.
    _user_spec(home, {"command": "printf '  %s  ' x; echo junk >&2",
                      "timeout_s": 10})
    assert S.render_status_line(_ctx(tmp_path)) == "x"
    _user_spec(home, {"command": "printf '%0250d' 7", "timeout_s": 10})
    assert len(S.render_status_line(_ctx(tmp_path))) == 240


def test_a_broken_workspace_path_still_renders_empty(home, tmp_path):
    # Pin: cwd gone -> FileNotFoundError -> "" (the OSError branch, which
    # exists precisely because the workspace path reaches the launch).
    gone = tmp_path / "gone"
    _user_spec(home, {"command": "echo hi", "timeout_s": 5})
    assert S.render_status_line(S.StatusContext(workspace=gone)) == ""
