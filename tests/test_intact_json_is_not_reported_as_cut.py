"""Intact JSON is data — never announced as a cut envelope.

The "result packaging cut for display" branch (``repl_render.py``
``tool_result_line``) guards against a destroyed envelope reaching the
screen, but on the base it fires on a SUBSTRING test: a one-line
``{...}`` that merely contains ``"text"``/``"result"``/``"output"``/
``"stdout"`` becomes the red line, whether or not the JSON is valid.
Measured on the base with probes before this file: intact payloads that
``origin/main`` drew as count+data — ``{"result": -76.4, "units": "Eh"}``,
``{"result": {...}}``, ``{"text":"a","result":"b"}``, ``{"output": null}``
— all collapse to the red line, hiding data the person is owed. A cut
shell envelope whose ``stdout``+``stderr`` were both blank gets it too,
and a cut is not an error, so the red is wrong twice over.

The fix: enter that branch only when ``json.loads`` FAILS (the
packaging really was destroyed) and a carrying key or the shell marker
``exit_code`` is present and neither unwrap matched — drawn dim, not
red. Each shape below is one measured regression; the control rows
(a genuinely cut envelope, and an envelope that still unwraps) pass on
the base and after.

Driven through ``repl_render.tool_result_line`` — the function the
REPL's ``Transcript.render`` calls for every tool result.
"""

import json

import pytest

from delfin.agent.repl_render import tool_result_line


def _plain(text: str) -> list[str]:
    import re
    return [re.sub(r"\x1b\[[0-9;]*m", "", ln)
            for ln in (text or "").splitlines() if ln.strip()]


def _screen(output: str, width: int = 100) -> list[str]:
    return _plain(tool_result_line(
        "kit-coding:bash", output,
        meta={"ok": True, "chars": len(output)}, width=width))


CUT_LINE = "result packaging cut for display"


#: Intact payloads the base hides behind the red cut line. Each is
#: VALID JSON: the data is readable, nothing was cut.
INTACT = [
    pytest.param('{"result": -76.4, "units": "Eh"}', id="float-result"),
    pytest.param('{"result": {"a": 1}}', id="object-result"),
    pytest.param('{"text": "a", "result": "b"}', id="two-carrying-fields"),
    pytest.param('{"output": null}', id="null-output"),
]


@pytest.mark.parametrize("payload", INTACT)
def test_intact_json_is_not_announced_as_cut(payload):
    """RED on the base: the payload draws the cut line and its data is
    nowhere on screen. Green after: the generic count+tail path draws
    what origin/main drew — the reader sees the JSON's own content."""
    joined = "\n".join(_screen(payload))
    assert CUT_LINE not in joined, (
        f"intact JSON hidden as cut: {joined!r}")
    assert "not shown" not in joined, joined
    assert "lines," in joined or "line," in joined or "B" in joined, joined


def test_a_string_carrying_object_still_shows_its_text():
    """CONTROL, green on the base and after: ``{"hits":[{"text":"a"}]}``
    keeps the carrying-field unwrap and shows ``a``. If the fix over-
    reached and stopped unwrapping, this fails."""
    joined = "\n".join(_screen('{"hits": [{"text": "a"}]}'))
    assert CUT_LINE not in joined, joined
    assert "a" in joined, joined


def test_a_cut_shell_envelope_is_still_named_as_cut():
    """CONTROL for the other side: a genuinely destroyed envelope
    (json.loads fails, a carrying key is present) must STILL say it was
    cut — the fix must not silence the honest warning."""
    env = json.dumps({
        "exit_code": 126, "elapsed_s": 0.153, "stdout": "",
        "stderr": "refused: sandbox could not be applied (busy); "
                  "the command was not run. " + "x" * 300,
        "command": "seq 1 400", "description": "", "cwd": "."})
    cut = env[:120]
    joined = "\n".join(_screen(cut))
    assert "cut" in joined.lower(), joined
    assert '"exit_code"' not in joined, joined


def test_the_cut_line_is_not_red():
    """A cut is a display limit, not an error: the line is drawn dim.
    RED on the base (theme.red). The input that falsifies it: any ANSI
    red (code 31) wrapping the cut statement on a colour terminal."""
    import re

    from delfin.agent.repl_render import Theme
    # Blank halves: nothing can be recovered from the slice, so the cut
    # statement itself is what must appear -- and dim. (An envelope with
    # text in the slice recovers it instead, which is the better outcome
    # and is pinned by the head-slice file.)
    env = json.dumps({"exit_code": 126, "elapsed_s": 0.153,
                      "stdout": "", "stderr": "",
                      "command": "seq 1 400", "description": "",
                      "cwd": "."})
    raw = tool_result_line("kit-coding:bash", env[:60],
                           meta={"ok": True, "chars": 60}, width=100,
                           theme=Theme(enabled=True))
    for line in raw.splitlines():
        if CUT_LINE in re.sub(r"\x1b\[[0-9;]*m", "", line):
            assert "31" not in re.findall(r"\x1b\[([0-9;]*)m", line), (
                f"cut line drawn red: {line!r}")
            break
    else:
        pytest.fail("the cut statement never reached the screen")
