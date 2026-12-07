"""A background job's Python output is not lost to buffering.

Field report, 2026-11-30, a lab user's session: a job wrote through a
shell redirect to a file, the file stayed empty because Python's stdout
was block-buffered, and the agent took the job for hung. That report is
the trigger for the polling defect beside this one -- an agent that sees
an empty output file polls, is braked for polling, and reports a stall
that was never there.

Three paths reach a child Python in DELFIN, and only two of them
unbuffered it:

* ``bash_jobs.start`` set ``PYTHONUNBUFFERED`` for its own children. It
  used ``setdefault``, so a caller's ``env`` carrying ``"0"`` -- which
  CPython reads as OFF, like an empty value -- defeated it.
* the foreground shell tool sets no such variable at all, because
  ``_scrubbed_bash_env`` does not, and
* a foreground command that reaches its timeout is ADOPTED into the
  background (BG2) with the environment it was started with, so it
  inherits that same hole. Measured on this tree: the adopted command's
  redirect file was still empty 2 s after the move, while the script had
  printed and flushed nothing to it.

The fix is one definition (``contained_run.python_unbuffered``) applied
where the child is actually started, and SET rather than defaulted:
CPython treats ``""`` and ``"0"`` as off (measured on 3.11:
``sys.stdout.write_through`` is False for both and True for ``"1"``).

Driven through ``_doc_executor.execute`` -- the tool dispatch a person's
session goes through -- not through the helpers underneath it.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from delfin.agent import bash_jobs
from delfin.agent.api_client import KitToolPermissions, _doc_executor


@pytest.fixture(autouse=True)
def _isolate_job_index(tmp_path, monkeypatch):
    """Keep a test run out of the user's real job index."""
    monkeypatch.setattr(bash_jobs, "_INDEX_PATH",
                        tmp_path / "bash_jobs_index.json")
    yield


@pytest.fixture
def workspace(tmp_path, monkeypatch) -> Path:
    """A workspace whose commands need no cage, and a plain user's env.

    The isolation layer is switched off through its own product switches,
    so the buffering question is measured on every machine instead of
    being skipped wherever a cage cannot be built. The layer itself is
    pinned by its own suites.

    ``PYTHONUNBUFFERED`` is removed from THIS process: the population is
    a user whose shell does not export it, which is nearly everyone, and
    an environment that happens to carry it (a CI harness, a Makefile)
    would otherwise hide the very thing measured here.
    """
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_BASH_ISOLATION_OVERRIDE", "off")
    monkeypatch.setenv("DELFIN_PROCESS_CAGE", "off")
    monkeypatch.delenv("PYTHONUNBUFFERED", raising=False)
    ws = tmp_path / "ws"
    ws.mkdir()
    return ws


#: Prints four lines half a second apart: long enough that a mid-run read
#: sees a partial file, and bounded so a hung host ends the test instead
#: of the job outliving it.
_WORKER = ("import time\n"
           "for i in range(4):\n"
           "    print('line', i)\n"
           "    time.sleep(0.5)\n")

#: Prints its first line at once, then sleeps well past the read window.
#: The live-output claim is about the file WHILE the job runs, so the
#: worker must outlive every read of it: a worker that exits around the
#: timeout proves nothing on either side -- the exit flush fills the file
#: anyway, and the start/stop race decides the result. (An earlier
#: version of this file used the 2 s worker for the adopted-command test
#: and was green on the unfixed base for exactly that reason.)
_WORKER_LIVES = ("import time\n"
                 "print('line 0')\n"
                 "time.sleep(8)\n"
                 "print('line 1')\n")


def _worker(ws: Path, name: str = "worker.py", *, lives: bool = False) -> str:
    (ws / name).write_text(_WORKER_LIVES if lives else _WORKER,
                           encoding="utf-8")
    return name


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def _seen_while_alive(ws: Path, name: str, job, *, deadline_s: float = 6.0):
    """Reads of ``name`` taken while ``job`` is still running.

    Polls until the file carries a line or the deadline passes; the last
    body read is returned together with whether the process was alive at
    that read. The caller asserts on both: a line that only appears when
    the process exits is exactly the field report's "hung job".
    """
    path = ws / name
    deadline = time.monotonic() + deadline_s
    body = ""
    while True:
        body = _read(path) if path.exists() else ""
        alive = job.proc.poll() is None
        if body or not alive or time.monotonic() > deadline:
            return body, alive
        time.sleep(0.1)


# ---------------------------------------------------------------------------
# The adopted command -- the shape the field report took
# ---------------------------------------------------------------------------

def test_a_demoted_command_writes_its_redirect_file_as_it_prints(workspace):
    """A command moved to the background at its timeout keeps writing
    lines to its own redirect file, which is read while it still runs.

    This is the path the report came in on: the shell tool starts
    ``python script.py > out.txt``, the script outlives the foreground
    ceiling, and the tool hands the LIVE process to the job registry. The
    process keeps the environment the foreground tool gave it -- the one
    that carried no unbuffering.

    The worker sleeps 8 s after its first line, far past the 2 s
    foreground ceiling, so at the timeout it is certainly still running
    (the adoption is not a race) and any line found in the file before
    it ends can only come from the write, never from an exit flush.
    """
    _worker(workspace, "adopted.py", lives=True)
    out = _doc_executor.execute("bash", {
        "command": "python3 adopted.py > out.txt",
        "description": "long run",
        "timeout_s": 2,
    }, KitToolPermissions(workspace=workspace, mode="default"))
    payload = json.loads(out)
    assert payload.get("job_id"), (
        "the command was expected to be adopted into the background; the "
        f"tool answered {payload!r}")

    perms = KitToolPermissions(workspace=workspace, mode="default")
    job = bash_jobs.get_registry().get(payload["job_id"], str(workspace))
    assert job is not None, payload["job_id"]
    try:
        body, alive = _seen_while_alive(workspace, "out.txt", job)
        assert "line 0" in body and alive, (
            "the adopted command's redirect file was "
            f"{body!r} while its python was "
            f"{'alive' if alive else 'gone'}: a buffered child writes "
            "nothing until it exits, which reads to an agent as a hang")
    finally:
        _doc_executor.execute("bash_kill", {"job_id": payload["job_id"]},
                              perms)


def test_the_control_case_still_reads_the_whole_file_when_it_ends(workspace):
    """The control: unbuffering changes WHEN the lines land, not what.

    Passes on both sides, so a red test above is about the buffering and
    not about "the redirect works at all". Its own script name, because
    the shell tool refuses to re-run a command that already ran into a
    foreground ceiling in the same turn -- a different redirect target
    alone does not distinguish it.
    """
    _worker(workspace, "whole.py")
    _doc_executor.execute("bash", {
        "command": "python3 whole.py > whole.txt",
        "description": "runs to the end",
        "timeout_s": 60,
    }, KitToolPermissions(workspace=workspace, mode="default"))

    body = _read(workspace / "whole.txt")
    for i in range(4):
        assert f"line {i}" in body, body


# ---------------------------------------------------------------------------
# The one definition, at the launcher every child path goes through
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("inherited", [None, "", "0"], ids=[
    "absent", "empty", "zero"])
def test_a_child_python_is_told_to_write_as_it_prints(inherited):
    """``""`` and ``"0"`` are OFF to CPython, so the value is set, not
    defaulted: a parent that exported ``PYTHONUNBUFFERED=0`` would
    otherwise keep every child buffered while looking like it had asked
    for the opposite."""
    from delfin.agent.contained_run import python_unbuffered

    env: dict = {"PATH": "/usr/bin"}          # a key that is not ours
    if inherited is not None:
        env["PYTHONUNBUFFERED"] = inherited

    out = python_unbuffered(env)

    assert out["PYTHONUNBUFFERED"] == "1"
    # The control for the same call: a key the caller set is untouched, so
    # this is about one variable and not about rewriting the environment.
    assert out["PATH"] == "/usr/bin"


def test_a_popen_environment_of_none_is_left_alone():
    """``env=None`` means "inherit DELFIN's own environment" to Popen: it
    is DELFIN's process, not a user's command, and not this to rewrite."""
    from delfin.agent.contained_run import python_unbuffered

    assert python_unbuffered(None) is None


def test_a_job_started_with_a_buffered_env_still_writes_live(workspace,
                                                             monkeypatch):
    """``bash_jobs.start`` applies the same definition AFTER the caller's
    ``env``, so a caller cannot leave a job buffered through it.

    The worker outlives the read window, so a line on disk can only come
    from the write, and the job's own ``proc.poll()`` pins that it was
    still running when the line was read.
    """
    monkeypatch.setenv("PYTHONUNBUFFERED", "")   # a parent that turned it off
    _worker(workspace, "worker.py", lives=True)
    job = bash_jobs.get_registry().start(
        command="python3 worker.py > job.txt", cwd=str(workspace),
        workspace=str(workspace), timeout_s=60,
        env={"PYTHONUNBUFFERED": "0"})
    try:
        body, alive = _seen_while_alive(workspace, "job.txt", job)
        assert "line 0" in body and alive, (
            "a job started with a buffered env wrote "
            f"{body!r} while its process was "
            f"{'alive' if alive else 'gone'}: the caller's \"0\" reached "
            "the child and CPython reads it as OFF")
    finally:
        bash_jobs.get_registry().kill(job.job_id)
