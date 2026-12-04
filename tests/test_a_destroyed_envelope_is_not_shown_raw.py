"""A destroyed envelope is not shown as if it were the answer.

The engine forwards the first 2000 characters of a tool result to the
screen, so the input the renderer actually receives from a long or
refused shell call is ``json.dumps(envelope)[:N]`` -- a HEAD SLICE.

The previous version of this test fed back
``'{"exit_code": 126, …, "stdout"…": "seq 1 400", …}'`` -- a shape
containing the ellipsis character that the OLD renderer's own
``truncate_middle`` draws. No producer in the product ever sends that:
the engine slices, it does not middle-truncate. So the test measured a
phantom, and its "no raw packaging" assertion passed on the base only
because the (over-broad) cut branch happened to catch the phantom too.

Rebuilt here as real head slices of a real refusal envelope -- the shape
``landlock_exec`` produces when this host's cage refuses a command --
at several cut points: inside the key names, right after ``stdout``'s
literal opens, inside the ``stderr`` literal, and one character short
of whole. Every slice must either recover the command's own text or
name the cut -- never print raw packaging, and (a cut is not an error)
never in red. The healthy envelope control passes on the base and after.

Driven through ``repl_render.tool_result_line``, the function the
REPL's ``Transcript.render`` calls for every tool result.
"""

import json
import re

import pytest

from delfin.agent.repl_render import Theme, tool_result_line


def _plain(text: str) -> list[str]:
    return [re.sub(r"\x1b\[[0-9;]*m", "", ln)
            for ln in (text or "").splitlines() if ln.strip()]


def _screen(output: str, width: int = 100) -> list[str]:
    return _plain(tool_result_line(
        "kit-coding:bash", output,
        meta={"ok": True, "chars": len(output)}, width=width))


#: The refusal envelope the cage produces verbatim (measured on this
#: host: tests/test_the_terminal_on_a_real_pty.py failures quote it).
REFUSAL = {
    "exit_code": 126, "elapsed_s": 0.153, "stdout": "",
    "stderr": "refused: sandbox could not be applied ([Errno 11] "
              "Resource busy); the command was not run",
    "command": "seq 1 400", "description": "", "cwd": ".",
}
FULL = json.dumps(REFUSAL)


#: Cut points chosen by MEASURING the real string: inside the early
#: key names (no carrying key in the slice yet), just past
#: ``"stdout": `` (its empty literal cut mid-escape), inside the
#: stderr literal, and one char short of whole.
CUT_POINTS = [20, 40, 55, 70, 95, len(FULL) - 1]


@pytest.mark.parametrize("n", CUT_POINTS)
def test_a_head_slice_never_shows_raw_packaging(n):
    """RED on the base for the early cuts: the slice names no carrying
    key yet, so no unwrap matches, the cut branch's substring test
    misses, and the generic path draws the destroyed fragment -- with
    "exit_code" on the screen. Green after: every cut either recovers
    the command's text or says it was cut."""
    joined = "\n".join(_screen(FULL[:n]))
    assert '"exit_code"' not in joined, (
        f"raw packaging drawn for the cut at {n}: {joined!r}")
    assert '"elapsed_s"' not in joined, joined
    low = joined.lower()
    assert ("cut" in low) or ("refused" in low) or ("no output" in low), (
        f"the row at cut {n} says nothing about the result: {joined!r}")


@pytest.mark.parametrize("n", CUT_POINTS)
def test_a_head_slice_is_never_drawn_red(n):
    """A cut is a display limit, not an error: no cut slice may come
    back in ANSI red (code 31) from a colour terminal. RED on the base
    wherever the cut branch fires -- it wrapped the line in theme.red."""
    raw = tool_result_line("kit-coding:bash", FULL[:n],
                           meta={"ok": True, "chars": n}, width=100,
                           theme=Theme(enabled=True))
    for line in raw.splitlines():
        if re.sub(r"\x1b\[[0-9;]*m", "", line).strip():
            assert "31" not in re.findall(r"\x1b\[([0-9;]*)m", line), (
                f"cut drawn red at {n}: {line!r}")


def test_a_cut_shell_envelope_with_blank_halves_names_the_cut():
    """The case the phantom masked: a genuinely cut envelope whose
    stdout+stderr were both blank. It must say the packaging was cut
    (the payload is not in the slice) -- dim, without raw packaging.
    The input that makes this RED on the base: the base's cut branch
    wraps this exact line in theme.red, and a cut is not an error."""
    blank = json.dumps({"exit_code": 126, "elapsed_s": 0.153,
                        "stdout": "", "stderr": "",
                        "command": "seq 1 400", "description": "",
                        "cwd": "."})
    cut = blank[:60]
    joined = "\n".join(_screen(cut))
    assert "cut" in joined.lower(), joined
    assert '"exit_code"' not in joined, joined
    raw = tool_result_line("kit-coding:bash", cut,
                           meta={"ok": True, "chars": 60}, width=100,
                           theme=Theme(enabled=True))
    for line in raw.splitlines():
        if "cut" in re.sub(r"\x1b\[[0-9;]*m", "", line).lower():
            assert "31" not in re.findall(r"\x1b\[([0-9;]*)m", line), (
                f"blank-halves cut drawn red: {line!r}")


def test_a_healthy_envelope_still_unwraps():
    """CONTROL -- green on the base and after: a valid one-line envelope
    with a carrying field still shows the carrying field, never the
    packaging."""
    envelope = json.dumps({"exit_code": 0, "elapsed_s": 0.095,
                           "stdout": "136\n", "cwd": "."})
    joined = "\n".join(_screen(envelope))
    assert "136" in joined, joined
    assert '"exit_code"' not in joined, joined


def test_a_successful_command_shows_its_answer_not_its_warnings():
    """Exit 0, the answer on stdout, three warnings on stderr: the row keeps
    the last lines, and those must be the answer (review of #1009: the
    energy vanished behind three DeprecationWarnings)."""
    import json as _json
    payload = {"exit_code": 0, "elapsed_s": 0.4, "cwd": ".",
               "command": "python3 w.py",
               "stdout": "E(total) = -76.4123 Eh\n",
               "stderr": "w.py:1: DeprecationWarning: a\nw.py:2: DeprecationWarning: b\n"
                         "w.py:3: DeprecationWarning: c\n"}
    line = "\n".join(_screen(_json.dumps(payload)))
    assert "-76.4123" in line, line


def test_a_failing_command_still_ends_with_its_reason():
    """Control: on a non-zero exit the reason on stderr stays last."""
    import json as _json
    payload = {"exit_code": 2, "stdout": "partial\n",
               "stderr": "error: no such file\n", "cwd": "."}
    line = "\n".join(_screen(_json.dumps(payload)))
    assert "no such file" in line and "(exit 2)" in line, line


def test_the_envelopes_hint_reaches_the_row():
    import json as _json
    payload = {"exit_code": 128, "stdout": "", "stderr": "fatal: denied\n",
               "hint": "push failed: no credentials reachable", "cwd": "."}
    line = "\n".join(_screen(_json.dumps(payload)))
    assert "no credentials reachable" in line, line


def test_cut_data_json_keeps_its_size_and_fragment():
    """A cut search result is data, not a shell envelope: it keeps the
    count and size row instead of the packaging line."""
    import json as _json
    data = {"query": "x", "results": [{"title": f"t{i}", "text": "y" * 200}
                                      for i in range(25)]}
    cut = _json.dumps(data)[:2000]
    line = "\n".join(_plain(tool_result_line(
        "history_search", cut, meta={"ok": True, "chars": 5000,
                                     "truncated": True})))
    assert "packaging cut" not in line, line
