"""``cli_approve._inline_args`` is reached through ``Confirm.callback``.

The review gap: ``_inline_args`` (cli_approve.py) had no test. It renders
the one-line ``command:`` frame above the body for every non-write tool,
so a carriage return or an invisible character in an argument reached the
screen raw and the cursor jumped to column 0. Its fix escapes the value
(``repl_render.visible_escapes``) and redacts it (``cli_approve.redact``).

The test drives the real entry: ``Confirm.callback`` -- the same bound
method the permission gate calls -- with a ``key_source`` that answers
``n`` and a ``stdout`` the frame is read back from. The assertions read
the line above the body, not a helper's return value.
"""

from __future__ import annotations

import io

from delfin.agent import cli_approve as ca


def _frame(tool: str, args: dict, preview: str) -> str:
    """Render the frame through the real entry and read what it printed."""
    out = io.StringIO()
    confirm = ca.Confirm(key_source=lambda _deadline: "n", stdout=out)
    confirm.callback(tool, args, preview)
    return out.getvalue()


def test_an_inline_argument_escapes_a_carriage_return():
    """A CR inside an argument is escaped, not run: the frame's command
    line stays one line and the cursor stays where it was."""
    frame = _frame("bash", {"path": "a\rb"}, "$ true")
    assert "\\r" in frame, frame
    assert "a\rb" not in frame, frame


def test_an_inline_argument_escapes_an_invisible_character():
    """A right-to-left override in a value is shown as its escape."""
    frame = _frame("bash", {"name": "exe\u202epng"}, "$ true")
    assert "\\u202E" in frame, frame


def test_a_credential_key_is_withheld_whole():
    """A credential-looking key is skipped, not rendered: the frame names
    neither the key nor its value, so the shape of a secret never reaches
    the screen (``_CRED_KEY`` -> ``continue``)."""
    frame = _frame("bash", {"token": "sk-live-1234"}, "$ true")
    assert "token" not in frame, frame
    assert "sk-live-1234" not in frame, frame
    assert "{}" in frame, frame  # the line stays whole: nothing hidden inside


def test_an_inline_argument_is_truncated_to_the_frame_width():
    """A long value follows the frame's own ``truncate_middle``: the line
    stays inside the frame's width and both ends survive -- the first
    character and the last, so a tail word is not lost to an ellipsis."""
    frame = _frame("bash", {"path": "start" + "x" * 400 + "finish"}, "$ true")
    command_line = next(ln for ln in frame.splitlines() if "command:" in ln)
    assert "start" in command_line, command_line
    assert "finish" in command_line, command_line
    assert len(command_line) <= 96 + len("│  command: "), command_line


def test_a_key_that_looks_like_a_credential_is_not_named():
    """The key itself is withheld beside its value: no ``token=`` on the
    line to tell a person the shape of what they are approving."""
    frame = _frame("bash", {"token": "x"}, "$ true")
    assert "token=" not in frame, frame
