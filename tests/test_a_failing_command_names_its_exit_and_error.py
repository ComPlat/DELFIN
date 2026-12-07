"""A failing command names its exit code and its error field.

``_shell_output`` (``repl_render.py``) joins the shell envelope's two
halves and nothing else. Measured on the base through
``tool_result_line`` before this file:

* ``{"exit_code": 1, "stdout": "", "stderr": ""}`` (a bare ``false``, a
  ``grep`` with no match) draws ``(no output)`` -- the exit code, the
  only thing the command said, is dropped.
* the sandbox-failure payload carries an ``error`` field ("the sandbox
  could not be applied, so the command did not run ...",
  ``api_client.py`` ~27020). When both halves are blank the base shows
  ``(no output)`` and the reason the command never ran is nowhere.
* ``{"exit_code": 0, "stderr": "", "result": "42"}`` drew ``42`` on
  ``origin/main``; the base shows ``(no output)`` because the blank
  halves won before the carrying field was ever read.
* a payload's ``notes`` (IO2 warn findings) are dropped.

Nothing else marks the failure either: the engine's ``meta.ok`` stays
True for a non-zero exit, so the row is the only place a person learns
the command failed.

The fix follows ``TerminalAgent._shell_lines`` (``repl.py``), the
terminal's existing reader for the same envelope: a refusal names the
``error`` field first, a non-zero code appends ``(exit N)``, and when
the halves are blank but another carrying field holds content the old
unwrap answers. The control (a successful command with output) is
unchanged on every side.

Driven through ``repl_render.tool_result_line`` with the same meta the
engine's turn attaches to a bash result.
"""

import json

import pytest

from delfin.agent.repl_render import tool_result_line


def _plain(text: str) -> list[str]:
    import re
    return [re.sub(r"\x1b\[[0-9;]*m", "", ln)
            for ln in (text or "").splitlines() if ln.strip()]


def _screen(payload: dict, width: int = 100) -> list[str]:
    text = json.dumps(payload)
    return _plain(tool_result_line(
        "kit-coding:bash", text,
        meta={"ok": True, "chars": len(text)}, width=width))


def _envelope(**over) -> dict:
    base = {"exit_code": 1, "elapsed_s": 0.012, "stdout": "", "stderr": "",
            "command": "false", "description": "", "cwd": "."}
    base.update(over)
    return base


def test_a_command_that_wrote_nothing_shows_its_exit_code():
    """RED on the base: `(no output)`. Green after: the row carries
    `(exit 1)` -- the only fact the command produced. The input that
    falsifies the fix: a row that shows neither output nor exit code."""
    joined = "\n".join(_screen(_envelope()))
    assert "(exit 1)" in joined, joined
    assert '"exit_code"' not in joined, joined


def test_a_refused_command_names_the_refusal():
    """RED on the base: the sandbox-failure payload's `error` field is
    dropped and the row says `(no output)`. Green after: `refused:` and
    the reason, like the terminal's own `!cmd` reader does."""
    joined = "\n".join(_screen(_envelope(
        exit_code=126,
        error="the sandbox could not be applied, so the command did "
              "not run (Resource busy). It is not run without it.")))
    assert "refused:" in joined, joined
    assert "sandbox could not be applied" in joined, joined
    assert "(no output)" not in joined, joined


def test_a_payload_with_a_carrying_field_still_shows_it():
    """RED on the base: `(no output)` -- the blank halves won first,
    while origin/main drew 42. Green after: the old unwrap answers when
    another carrying field holds content."""
    joined = "\n".join(_screen(_envelope(exit_code=0, result="42")))
    assert "42" in joined, joined
    assert "(no output)" not in joined, joined


def test_warn_notes_reach_the_row():
    """RED on the base: the note is dropped. Green after: the IO2 warn
    finding rides in the row -- a warning that vanishes is silent."""
    joined = "\n".join(_screen(_envelope(
        exit_code=0, stdout="built ok\n",
        notes=["large output not read back"])))
    assert "built ok" in joined, joined
    assert "large output not read back" in joined, joined


def test_a_failing_command_with_stderr_still_names_its_code():
    """The ordinary failing command: stderr was joined before the fix,
    the exit code was not. Red on the base for the missing marker."""
    joined = "\n".join(_screen(_envelope(
        stderr="grep: no match\n")))
    assert "no match" in joined, joined
    assert "(exit 1)" in joined, joined


# ---------------------------------------------------------------------------
# Controls -- green on the base and after
# ---------------------------------------------------------------------------

def test_a_successful_command_shows_its_stdout_only():
    """CONTROL, green on every side: exit 0 with stdout shows the
    output, no exit marker, no envelope. If the fix marked success or
    hid the output, this fails."""
    joined = "\n".join(_screen(_envelope(exit_code=0, stdout="all good\n")))
    assert "all good" in joined, joined
    assert "exit" not in joined, joined
    assert '"exit_code"' not in joined, joined


def test_a_zero_exit_with_empty_output_is_still_honest():
    """CONTROL: `true` -- nothing wrote, nothing failed. `(no output)`
    is the truth here and must stay; only NON-zero codes get a marker."""
    joined = "\n".join(_screen(_envelope(exit_code=0)))
    assert "(no output)" in joined, joined
    assert "exit" not in joined, joined


def test_a_non_shell_json_object_is_untouched():
    """CONTROL, green on every side: data without exit_code keeps its
    own path -- the shape test stays 'a shell envelope'."""
    data = json.dumps({"matches": 3, "files": ["a.py", "b.py"]})
    joined = "\n".join(_plain(tool_result_line(
        "grep_file", data, meta={"ok": True, "chars": len(data)})))
    assert "line," in joined or "lines," in joined, joined
    assert "(exit" not in joined, joined
