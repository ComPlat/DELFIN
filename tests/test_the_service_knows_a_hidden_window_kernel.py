"""The agent service knows a dashboard kernel /proc does not show.

Where /proc is mounted ``hidepid=invisible`` (the cluster login nodes since
the December 2026 maintenance), every protected DELFIN process -- the
dashboard server, its kernels, the agent service -- is invisible under /proc
to the others. The service read that as:

* a window kernel that hosts a session has ended (``_same_process``), and
* a kernel that is not a dashboard kernel (``_a_dashboard_kernel``: no command
  line, no parent), so it may only watch, never host.

A second window could therefore not join a session the first one hosts; it
was refused with "held by a live session". The hidden entry is simulated
the way the kernel answers it (ENOENT on every /proc/<pid>/ read) around
real, live processes; their records are what protect() would have written.
"""

from __future__ import annotations

import builtins
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import proc_identity, process_guard
from delfin.agent.service import rundir
from delfin.agent.service import supervisor as sv


@pytest.fixture
def register(tmp_path, monkeypatch):
    monkeypatch.setattr(process_guard, "_DIR", tmp_path / "agent_processes")
    (tmp_path / "agent_processes").mkdir()

    def write(pid: int, kind: str, **extra) -> None:
        rec = {"pid": pid, "ticks": proc_identity.start_ticks(pid),
               "host": process_guard._host(), "uid": os.getuid(),
               "kind": kind, **extra}
        process_guard._record_path(pid).write_text(json.dumps(rec))
    return write


@pytest.fixture
def procs():
    started = []

    def start():
        p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
        started.append(p)
        return p
    yield start
    for p in started:
        p.kill()
        p.wait()


@pytest.fixture
def hide(monkeypatch):
    hidden: set[int] = set()

    def is_hidden(path) -> bool:
        parts = Path(str(path)).parts
        return len(parts) >= 3 and parts[1] == "proc" and parts[2].isdigit() \
            and int(parts[2]) in hidden

    real_text, real_bytes, real_open = Path.read_text, Path.read_bytes, builtins.open

    def read_text(self, *a, **k):
        if is_hidden(self):
            raise FileNotFoundError(2, "No such file or directory", str(self))
        return real_text(self, *a, **k)

    def read_bytes(self, *a, **k):
        if is_hidden(self):
            raise FileNotFoundError(2, "No such file or directory", str(self))
        return real_bytes(self, *a, **k)

    def fake_open(file, *a, **k):
        if isinstance(file, (str, os.PathLike)) and is_hidden(file):
            raise FileNotFoundError(2, "No such file or directory", str(file))
        return real_open(file, *a, **k)

    monkeypatch.setattr(Path, "read_text", read_text)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    monkeypatch.setattr(builtins, "open", fake_open)
    return hidden.add


def _window(register, procs, hide, port="28111", server_kind="dashboard server"):
    server, kernel = procs(), procs()
    register(server.pid, server_kind, voila_port=port)
    register(kernel.pid, "dashboard kernel", voila_port="28111",
             jpy_parent_pid=str(server.pid))
    hide(server.pid)
    hide(kernel.pid)
    return server, kernel


def test_a_hidden_window_kernel_that_hosts_is_not_ended(register, procs, hide):
    _, kernel = _window(register, procs, hide)
    ticks = proc_identity.start_ticks(kernel.pid)
    assert sv._same_process(kernel.pid, ticks) is True


def test_a_hidden_dashboard_kernel_may_host(register, procs, hide):
    _, kernel = _window(register, procs, hide)
    assert sv._a_dashboard_kernel(kernel.pid) is True


def test_a_kernel_of_another_dashboard_port_may_not(register, procs, hide):
    _, kernel = _window(register, procs, hide, port="29999")
    assert sv._a_dashboard_kernel(kernel.pid) is False


def test_a_kernel_whose_parent_is_no_dashboard_server_may_not(register, procs, hide):
    _, kernel = _window(register, procs, hide, server_kind="tui session")
    assert sv._a_dashboard_kernel(kernel.pid) is False


def test_a_hidden_process_without_a_record_may_not(register, procs, hide):
    p = procs()
    hide(p.pid)
    assert sv._a_dashboard_kernel(p.pid) is False
    assert sv._same_process(p.pid, None) is True       # alive, still


def test_a_visible_process_is_judged_by_proc_not_by_a_record(register, procs):
    """A record never speaks for a process /proc shows: a plain python
    process registered as a dashboard kernel is still no kernel."""
    server, kernel = procs(), procs()
    register(server.pid, "dashboard server", voila_port="28111")
    register(kernel.pid, "dashboard kernel", voila_port="28111",
             jpy_parent_pid=str(server.pid))
    assert sv._a_dashboard_kernel(kernel.pid) is False


def test_an_ended_window_kernel_is_ended(register, procs, hide):
    _, kernel = _window(register, procs, hide)
    ticks = proc_identity.start_ticks(kernel.pid)
    kernel.kill()
    kernel.wait()
    assert sv._same_process(kernel.pid, ticks) is False


def test_the_hidden_agent_service_is_recognised(register, procs, hide):
    svc = procs()
    register(svc.pid, "agent service")
    hide(svc.pid)
    assert sv._alive_service(svc.pid) is True
    assert rundir._looks_like_the_service(svc.pid) is True
    assert sv._alive_worker(svc.pid) is False


def test_a_hidden_worker_is_recognised_as_a_worker_only(register, procs, hide):
    worker = procs()
    register(worker.pid, "tui session")
    hide(worker.pid)
    assert sv._alive_worker(worker.pid) is True
    assert sv._alive_service(worker.pid) is False
    assert rundir._looks_like_the_service(worker.pid) is False
