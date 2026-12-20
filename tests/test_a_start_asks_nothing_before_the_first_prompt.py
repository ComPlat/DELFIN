"""A start asks nothing before the first prompt, and says only what is true.

Measured on the terminal agent (pty, scripted model, a provider key in the
environment): before the first prompt the REPL asked "KIT_TOOLBOX_API_KEY
is exported in your environment. Move it ...? [Y/n]". The task the person
typed ahead became the answer to that question, and the task was gone.

Now a start prints one line naming the command that does the move
(``delfin-agent credentials take-exported``), and running that command is
the consent.

The same start printed, for a workspace under /tmp, that writes there "are
exempt from the path gate". ``_is_ephemeral_sink`` keeps full gating for a
workspace under a scratch root, so that sentence was false; the notice now
says what the gate does, and this file pins the sentence to the gate.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import credentials as cred
from delfin.agent import launch_guard as lg
from delfin.agent import process_guard as pg


class _Tty:
    """A terminal on stdin: the case where the question used to come."""

    def isatty(self):
        return True

    def readline(self, *a):
        raise AssertionError("a start read from the terminal")

    read = readline


@pytest.fixture
def terminal(monkeypatch):
    monkeypatch.setattr(sys, "stdin", _Tty())
    monkeypatch.setattr(sys.stderr, "isatty", lambda: True, raising=False)

    def no_question(*a, **k):
        raise AssertionError(f"a start asked: {a!r}")

    monkeypatch.setattr("builtins.input", no_question)


@pytest.fixture
def moved(monkeypatch):
    calls: list = []
    monkeypatch.setattr(cred, "secure_exported_keys",
                        lambda names, **k: calls.append(list(names)) or [])
    monkeypatch.setattr(cred, "keys_in_readable_shell_files",
                        lambda **k: [])
    return calls


# ------------------------------------------------- the exported key

def test_a_start_on_a_terminal_asks_nothing_and_moves_nothing(terminal,
                                                              moved):
    said = pg.put_exported_keys_away(["KIT_TOOLBOX_API_KEY"])
    assert moved == []
    assert said.startswith("Note: ")
    assert "\n" not in said and "[Y/n]" not in said
    assert pg.TAKE_COMMAND in said


def test_the_notice_names_a_command_that_exists(monkeypatch, moved, capsys):
    from delfin.agent import cli
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "not-a-real-key")
    argv = pg.TAKE_COMMAND.split()[1:]
    assert cli.main(argv) == 0
    assert moved == [["KIT_TOOLBOX_API_KEY"]]
    assert "not-a-real-key" not in capsys.readouterr().out


def test_the_command_reports_when_there_is_nothing_to_move(monkeypatch,
                                                           moved, capsys):
    for name in pg.PROVIDER_KEYS:
        monkeypatch.delenv(name, raising=False)
    assert pg.take_exported_keys() == 0
    assert moved == [[]] or moved == []
    assert capsys.readouterr().out.strip()


# ------------------------------------------------- the /tmp notice

@pytest.fixture
def scratch_ws(monkeypatch):
    if not os.access("/tmp", os.W_OK):
        pytest.skip("/tmp is not writable here")
    # $HOME outside /tmp, or /tmp is an ancestor of home and refused.
    monkeypatch.setattr(
        Path, "home", classmethod(lambda cls: Path("/nonexistent/home")))
    ws = Path(tempfile.mkdtemp(prefix="delfin-ephemeral-", dir="/tmp"))
    yield ws.resolve()
    shutil.rmtree(ws, ignore_errors=True)


def _notice(ws: Path) -> str:
    report = lg.inspect_launch_dir(ws, check_trust=False)
    found = [f.message for f in report.findings if f.code == "ephemeral_root"]
    assert found, [f.code for f in report.findings]
    return found[0]


def test_the_notice_does_not_claim_an_exemption(scratch_ws):
    text = _notice(scratch_ws)
    assert "exempt" not in text
    assert "gated" in text


def test_the_notice_says_what_the_gate_does(scratch_ws, tmp_path):
    """Inside the workspace and elsewhere in scratch: gated, not a sink."""
    assert not A._is_ephemeral_sink(scratch_ws / "out.txt", scratch_ws)
    other = Path("/tmp") / "delfin-other-scratch.txt"
    assert not A._is_ephemeral_sink(other, scratch_ws)
    # ... which a workspace elsewhere makes unasked, as the notice says.
    elsewhere = Path("/nonexistent/project")
    assert A._is_ephemeral_sink(other, elsewhere)


def test_a_write_in_a_scratch_workspace_is_put_to_the_person(scratch_ws):
    asked: list = []

    def confirm(tool, args, preview):
        asked.append(tool)
        return False

    perms = A.KitToolPermissions(workspace=scratch_ws, mode="default",
                                 confirm_callback=confirm)
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    out = ex.execute("write_file", {"path": str(scratch_ws / "out.txt"),
                                    "content": "x\n"}, perms)
    assert asked, out
    assert "error" in json.loads(out), out
    assert not (scratch_ws / "out.txt").exists()
