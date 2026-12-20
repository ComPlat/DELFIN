"""FX1 phase 3 (target 3, reopened by the operator's build message): the
approval dialog's "--code" line survives a process restart.

Evidence (request 1792774523-ff10a3a0): a published question showed NO
"from another terminal ... --code" line, neither in the pane nor in the
terminal log, while other dialogs of the same session showed it.

Verified skip path (file:line, unchanged code):
- outside_answer_line (terminal_confirm.py:298-315) returns "" when
  approval_code.code_for(rid) returns "" (line 311).
- code_for (approval_code.py:127-131) reads only the IN-PROCESS _ISSUED
  map, filled by issue() when publish_waiting ran (terminal_confirm.py:
  214-215). After a restart the published record survives on disk but the
  new process holds no code -> the line vanishes silently.
- The durable channel exists and is unused on this path: write_code_file
  (approval_code.py:189-204) writes the code to a 0600 file under
  ~/.delfin/approval_codes for the person's `delfin-agent approvals`
  run to read (read_code_file, 207-220).

Fix shape (delivered as .gate/px copies, terminal_confirm.py is
protected): publish_waiting writes the code file too, so the line can be
rebuilt after a restart from read_code_file.
"""

import json
import os
import sys

from delfin.agent import approval_code, terminal_confirm as tc

TASK_NOTE = ("fixture only; code lines and request ids are throwaway")


def _redirect_codes_dir(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(approval_code, "home_codes_dir",
                        lambda: home / ".delfin" / "approval_codes")
    return home


def test_publish_writes_a_durable_code_file(tmp_path, monkeypatch):
    home = _redirect_codes_dir(tmp_path, monkeypatch)
    path = tc.publish_waiting(surface="terminal", kind="ask",
                              tool="bash", command="ls",
                              payload={"text": "allow ls?"})
    assert path is not None
    rid = tc.request_id_of(path)
    code = approval_code.code_for(rid)
    assert code, "issue() ran on publish"
    # The durable file exists for the person's approvals run, 0600, at
    # the place DELFIN resolves it (the test env may redirect codes_dir).
    code_file = approval_code._code_path(rid)
    assert code_file is not None and code_file.is_file(), code_file
    assert oct(code_file.stat().st_mode & 0o777) == oct(0o600)
    assert approval_code.read_code_file(rid) == code


def test_code_line_survives_a_restart(tmp_path, monkeypatch):
    home = _redirect_codes_dir(tmp_path, monkeypatch)
    path = tc.publish_waiting(surface="terminal", kind="ask",
                              tool="bash", command="ls",
                              payload={"text": "allow ls?"})
    rid = tc.request_id_of(path)
    # Simulate the restart: a NEW process never issued this request, its
    # in-process map is empty -- exactly what a fresh pid sees.
    monkeypatch.setattr(approval_code, "_ISSUED", {})
    # The line the frame shows is rebuilt from the durable file.
    line = tc.outside_answer_line(path)
    assert "--code" in line, line
    assert rid in line, line


def test_line_still_withheld_for_an_agent_session_process(tmp_path, monkeypatch,
                                                          capsys):
    """No widening: a process an agent session started shows the code nowhere.

    The body of this test used to be ``pass`` -- a skip in everything but
    name, and the one place the "shown nowhere" rule could have been lost
    without a run noticing. It now drives the rule through the layer that
    holds it, ``file_confirm.show_code_on_terminal``, in both directions:

    * marker set -> nothing on the terminal, no durable code file, and a
      stderr note that names the request but never the code;
    * marker unset -> the same call DOES put the code on the terminal, which
      is the control: without it an assertion of "nothing" would pass in a
      build whose human channel was broken outright.
    """
    from delfin.agent import file_confirm
    from delfin.agent.approval_guard import ENV_MARKER

    home = _redirect_codes_dir(tmp_path, monkeypatch)
    tty = tmp_path / "tty.txt"
    monkeypatch.setattr(file_confirm, "_TTY", str(tty))

    rid = "1792774523-agent0"
    code = "ABCDEF"
    monkeypatch.setenv(ENV_MARKER, "4242")
    file_confirm.show_code_on_terminal(rid, code)

    shown = tty.read_text(encoding="utf-8") if tty.exists() else ""
    assert shown == "", f"the code reached the terminal: {shown!r}"
    codes = home / ".delfin" / "approval_codes"
    assert not codes.exists() or not list(codes.iterdir()), (
        "a code file was written for a process an agent session started")
    note = capsys.readouterr().err
    assert rid in note, note
    assert code not in note and "ABC-DEF" not in note, (
        f"the code was written to stderr: {note!r}")
    assert "agent session" in note, note

    # Control: the same call with the marker absent DOES show the code, so
    # the assertions above measure the rule and not a dead channel.
    monkeypatch.delenv(ENV_MARKER)
    tty.unlink(missing_ok=True)
    file_confirm.show_code_on_terminal(rid, code)
    shown = tty.read_text(encoding="utf-8") if tty.exists() else ""
    assert code in shown or "ABC-DEF" in shown, (
        f"the control case showed the code nowhere: {shown!r}")
