"""A failing command shows its error, not the box it arrived in.

A shell tool returns a ONE-LINE JSON envelope. ``_CARRYING_FIELDS`` names
only ``stdout`` (``repl_render.py:300``), and a carrying field whose value
is blank is declined (``repl_render.py:331``). So a command that fails and
writes only to **stderr** -- the ordinary shape of a failing command --
matches neither unwrap guard and falls through to the generic path, which
draws ``truncate_middle`` of the envelope. The person at the terminal sees

    ⎿ 1+ line, 155 B
        {"exit_code": 2, "elapsed_s": 0.01, "stdout": "…it\": "", "cwd": "."}

and the model's own error message is nowhere on screen. The same happens
when the envelope was cut at the engine's 2000-character display slice.

The terminal already reads a shell result correctly in one place:
``TerminalAgent._shell_lines`` (``repl.py:2278``) joins ``stdout`` then
``stderr``, skips the empty one and appends ``(exit N)``. That is the
mechanism for the ``!cmd`` escape. The model's own ``bash`` result line
had no equivalent, so this fix extends the ONE unwrap guard rather than
adding a second reader.

Driven through ``repl.run_turn`` -- the engine's own turn, the same sink
the REPL uses -- into a real ``Transcript``, and read off the stream the
person would see.
"""

from __future__ import annotations

import io
import json
from unittest.mock import MagicMock, patch

import pytest

from delfin.agent import engine as E
from delfin.agent import repl, repl_render as rr
from delfin.agent.api_client import StreamEvent


@pytest.fixture
def eng(tmp_path):
    with patch("delfin.agent.engine.create_client", return_value=MagicMock()):
        return E.AgentEngine(
            repo_dir=tmp_path, backend="api", provider="kit",
            model="kit.qwen3.5-397b-A17b", mode="solo")


def _stream(*events):
    def _gen(**kwargs):
        for event in events:
            yield event
        yield StreamEvent(type="message_delta", input_tokens=5,
                          output_tokens=7, cost_usd=0.0)
    return _gen


def _draw(eng, output: str) -> str:
    """One turn with one shell result, as the transcript writes it."""
    eng.client.stream_message = _stream(
        StreamEvent(type="tool_result", tool_name="bash", tool_output=output),
        StreamEvent(type="text_delta", text="done"),
    )
    out, err = io.StringIO(), io.StringIO()
    transcript = repl.Transcript(out, err, theme=rr.Theme(enabled=False))
    repl.run_turn(eng, "go", sink=transcript.render)
    transcript.finish()
    return err.getvalue()


#: The shape a failing shell command returns: nothing on stdout, the
#: reason on stderr. ``api_client.py`` builds exactly this at ~27000.
FAILED = json.dumps({
    "exit_code": 2, "elapsed_s": 0.012, "stdout": "",
    "stderr": "cat: /nonexistent: No such file or directory\n",
    "command": "cat /nonexistent", "description": "", "cwd": ".",
})


def test_a_failing_command_shows_its_error_not_the_envelope(eng):
    drawn = _draw(eng, FAILED)
    assert "/nonexistent: No such file or directory" in drawn, drawn
    assert '"exit_code"' not in drawn, (
        "the envelope is packaging; the person needs the message:\n" + drawn)


def test_a_long_failing_command_shows_its_error_after_the_slice(eng):
    """The engine forwards a 2000-character head slice, so the envelope
    is no longer valid JSON. The cut guard declines it for the same
    reason and the cut packaging is drawn instead."""
    err = "cat: /nonexistent: No such file or directory\n" * 70
    full = json.dumps({"exit_code": 2, "elapsed_s": 0.012, "stdout": "",
                       "stderr": err, "command": "cat /nonexistent",
                       "description": "", "cwd": "."})
    drawn = _draw(eng, full[:2000])
    assert "/nonexistent: No such file or directory" in drawn, drawn
    assert '"exit_code"' not in drawn, drawn


def test_a_command_that_wrote_both_halves_shows_both(eng):
    """stdout and stderr are both the command's own words. Showing only
    stdout drops the warning or error half."""
    both = json.dumps({
        "exit_code": 1, "elapsed_s": 0.012,
        "stdout": "tests/test_a.py ..F\n", "stderr": "E   ZeroDivisionError\n",
        "command": "pytest", "description": "", "cwd": ".",
    })
    drawn = _draw(eng, both)
    assert "tests/test_a.py ..F" in drawn, drawn
    assert "ZeroDivisionError" in drawn, drawn
    assert '"exit_code"' not in drawn, drawn


# ---------------------------------------------------------------------------
# Control: the shapes that must not change
# ---------------------------------------------------------------------------

def test_a_successful_command_is_unchanged(eng):
    """The control case. It passes before and after the fix: a command
    with stdout keeps showing its stdout and no envelope."""
    ok = json.dumps({"exit_code": 0, "elapsed_s": 0.012,
                     "stdout": "all good\n", "stderr": "",
                     "command": "true", "description": "", "cwd": "."})
    drawn = _draw(eng, ok)
    assert "all good" in drawn, drawn
    assert '"exit_code"' not in drawn, drawn


def test_a_json_object_that_is_not_a_shell_is_untouched(eng):
    """The shape test stays 'a shell envelope', not 'any JSON'. A search
    result carries no output-like field and keeps the count line."""
    other = json.dumps({"matches": 3, "files": ["a.py", "b.py"]})
    out, err = io.StringIO(), io.StringIO()
    transcript = repl.Transcript(out, err, theme=rr.Theme(enabled=False))
    transcript.render(repl.RenderItem(
        "tool_result", name="grep_file", text=other,
        data={"ok": True, "chars": len(other)}))
    transcript.finish()
    drawn = err.getvalue()
    assert "1 line," in drawn or "lines," in drawn, drawn
    assert not any(ln.strip().startswith("matches") for ln in drawn.splitlines()), (
        drawn)
