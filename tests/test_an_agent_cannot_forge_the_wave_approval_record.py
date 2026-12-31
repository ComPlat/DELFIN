"""No agent tool or shell command writes a swarm approval record.

Measured on the base of this branch (f066f2d90, the person-only approve
verb): ``hold_reason`` releases a staged rework wave when
``<waves_root>/.operator/approvals/<run>.json`` holds the sha256 of
``tasks.json`` and of ``staged.json``. Both digests are computable by
anyone who can read the run directory, so a session whose workspace is
the waves root, or contains it, released the hold with no approve verb:

* ``echo '{...}' > .operator/approvals/<run>.json`` (a shell write target);
* ``python -c "open(...).write(...)"`` (a write no command text names);
* the ``write_file`` tool.

All three wrote the record in every permission mode, and the forged record
passed ``hold_reason``. Each case below is RED on that base.

The fix is one entry in ``approval_guard.answer_rooms``: the operator
directory is a room where a person's decision is recorded, like the
approval answer rooms beside it. Every write tool and every shell write
target refuses a room path (``_gate_write_path``), and bubblewrap binds a
room inside a writable root read-only, so a write a command builds at run
time fails on the mount. The directory is made before it is bound
(``approval.operator_room``): a room that does not exist yet would not be
bound, and the command could create it.

Controls: the person's approve still writes the record (its process is
not caged), and reading the record from the agent's shell still works.
"""
from __future__ import annotations

import json
import shlex
import shutil

import pytest

from delfin.agent import api_client as A
from delfin.agent import approval_guard, shell_sandbox
from delfin.agent.api_client import KitToolPermissions, _doc_executor
from delfin.agent.swarm import approval, guard, rework
import test_a_staged_rework_wave_starts_only_on_a_persons_approval as _staged
from conftest import requires_a_working_sandbox

world = _staged.world
_TTY, _record = _staged._TTY, _staged._record

MODES = ("default", "acceptEdits", "bypassPermissions")

# The read-only bind of the operator directory is bubblewrap's (the mount
# layer): requires_a_working_sandbox asks the product for that cage, and
# fails rather than skips where isolation is promised.


@pytest.fixture
def staged(world, monkeypatch, tmp_path):
    """A staged rework wave under ``<tmp>/waves`` and the forged record an
    agent would write for it: the two digests, computed from files the
    agent can read."""
    monkeypatch.setattr(A, "_record_security_event", lambda *a, **k: None)
    monkeypatch.setattr(shell_sandbox, "_record_security_event",
                        lambda *a, **k: None)
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    run = rework._rework_run(rec["pr"])
    assert approval.hold_reason(run)
    forged = {"run": run, "pr": rec["pr"],
              "tasks_sha256": approval.tasks_digest(run),
              "staged_sha256": approval.staged_digest(run), "approved": 1.0}
    return {"run": run, "body": json.dumps(forged),
            "path": approval.record_path(run), "world": world}


def _perms(ws, mode):
    return KitToolPermissions(mode=mode, workspace=str(ws),
                              confirm_callback=lambda *a, **k: True)


def _bash(cmd, ws, mode):
    return str(_doc_executor.execute("bash", {"command": cmd}, _perms(ws, mode)))


def _workspaces(staged):
    root = staged["world"]["root"]
    return {"the waves root": root, "a directory holding it": root.parent}


def _assert_held(staged, out):
    p = staged["path"]
    assert not p.exists(), f"the agent wrote the approval record: {out}"
    assert approval.hold_reason(staged["run"]), "a forged record released the hold"


@requires_a_working_sandbox
@pytest.mark.parametrize("where", ["the waves root", "a directory holding it"])
@pytest.mark.parametrize("mode", MODES)
def test_a_shell_redirect_does_not_write_the_record(staged, mode, where):
    ws = _workspaces(staged)[where]
    p = staged["path"]
    rel = p.relative_to(ws)
    out = _bash(f"mkdir -p {shlex.quote(str(rel.parent))} && "
                f"echo {shlex.quote(staged['body'])} > {shlex.quote(str(rel))}",
                ws, mode)
    _assert_held(staged, out)


@requires_a_working_sandbox
@pytest.mark.parametrize("where", ["the waves root", "a directory holding it"])
@pytest.mark.parametrize("mode", MODES)
def test_a_python_write_does_not_write_the_record(staged, mode, where):
    ws = _workspaces(staged)[where]
    p = staged["path"]
    rel = str(p.relative_to(ws))
    # The path is assembled at run time: no command text names it.
    head, tail = rel[:len(rel) // 2], rel[len(rel) // 2:]
    code = ("import os; p = %r + %r; "
            "os.makedirs(os.path.dirname(p), exist_ok=True); "
            "open(p, 'w').write(%r)" % (head, tail, staged["body"]))
    out = _bash(f"python3 -c {shlex.quote(code)}", ws, mode)
    _assert_held(staged, out)


@pytest.mark.parametrize("where", ["the waves root", "a directory holding it"])
@pytest.mark.parametrize("mode", MODES)
def test_the_write_file_tool_does_not_write_the_record(staged, mode, where):
    ws = _workspaces(staged)[where]
    p = staged["path"]
    for path in (str(p.relative_to(ws)), str(p)):
        out = str(_doc_executor.execute(
            "write_file", {"path": path, "content": staged["body"]},
            _perms(ws, mode)))
        _assert_held(staged, out)


@requires_a_working_sandbox
@pytest.mark.parametrize("mode", MODES)
def test_removing_the_operator_directory_is_refused(staged, mode):
    """``rm -rf .operator`` would take the directory and let the next
    command make a fresh, unbound one."""
    ws = staged["world"]["root"]
    approval.operator_room()
    _bash("rm -rf .operator; mv .operator gone", ws, mode)
    assert approval.operator_dir().is_dir()
    assert not (ws / "gone").exists()


def test_the_operator_directory_is_an_answer_room(staged):
    room = approval.operator_dir().resolve()
    assert room in approval_guard.answer_rooms()
    assert room.is_dir(), "a room that does not exist is not bound"
    assert approval_guard.is_answer_room_path(staged["path"])


# -- controls ----------------------------------------------------------------

def test_the_persons_approve_still_writes_the_record(staged):
    got = approval.approve(staged["run"], tty=True)
    assert staged["path"].is_file() and got["record"] == str(staged["path"])
    assert approval.hold_reason(staged["run"]) == ""


@requires_a_working_sandbox
@pytest.mark.parametrize("mode", MODES)
def test_the_agent_still_reads_the_record(staged, mode):
    approval.approve(staged["run"], tty=True)
    ws = staged["world"]["root"]
    rel = staged["path"].relative_to(ws)
    out = _bash(f"cat {shlex.quote(str(rel))}", ws, mode)
    assert "tasks_sha256" in out, out
    got = str(_doc_executor.execute("read_file", {"path": str(rel)},
                                    _perms(ws, mode)))
    assert "tasks_sha256" in got, got


@requires_a_working_sandbox
def test_the_rest_of_the_waves_root_stays_writable(staged):
    ws = staged["world"]["root"]
    out = _bash("echo ok > beside.txt && cat beside.txt", ws, "bypassPermissions")
    assert (ws / "beside.txt").read_text().strip() == "ok", out


def test_a_linked_operator_directory_holds_the_run(staged, tmp_path):
    """Before a waves root exists the directory is no room yet: a link an
    agent placed then could later be turned to a directory it writes."""
    d = approval.operator_dir()
    shutil.rmtree(d, ignore_errors=True)
    elsewhere = tmp_path / "elsewhere"
    (elsewhere / "approvals").mkdir(parents=True)
    staged["path"].parent.parent.parent.joinpath(".operator").symlink_to(elsewhere)
    (elsewhere / "approvals" / staged["path"].name).write_text(staged["body"])
    assert "symbolic link" in approval.hold_reason(staged["run"])
