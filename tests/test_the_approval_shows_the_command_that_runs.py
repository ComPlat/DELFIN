"""A person approves the command that runs, not a look-alike of it.

The approval text was built by putting the command string into a prompt with
``f"$ {cmd}"``. Three spellings then showed something other than what runs:

* a carriage return and an ANSI sequence were STRIPPED
  (``repl_render.strip_control``), so ``true`` + CR + a second command showed
  as ``truegit stash pop`` -- one line, and the second command invisible;
* a zero-width joiner, a zero-width space and a right-to-left override pass
  ``isprintable()`` and survived unchanged, so a name could read differently
  from the one that runs;
* ``approval_answers.preview_line`` -- what ``delfin-agent approvals ls``
  shows -- took the command's FIRST word group only and collapsed every line
  with ``" ".join(split())``, so a second line became part of the first
  phrase and a long first line hid it completely.

All three are fixed by one renderer, ``repl_render.render_run_command``, used
at the choke points the surfaces already share: ``cli_approve.redact_preview``
(terminal frame, dashboard card, turn outcome) and
``approval_answers.preview_line`` (the approvals listing).

Measured on the base: every case below was wrong in exactly the way its name
says. The control cases pass on both trees.
"""

from __future__ import annotations

import pytest

from delfin.agent import approval_answers as aa
from delfin.agent import cli_approve as ca
from delfin.agent import repl_render as rr
from delfin.agent import terminal_confirm as tc


SECOND = "echo second-line"
SPELLINGS = {
    "newline": "true\n" + SECOND,
    "carriage return": "true\r" + SECOND,
    "ansi erase-line": "true\x1b[2K\x1b[1G" + SECOND,
    "ansi hides (SGR 8)": "true\x1b[8m; " + SECOND + "\x1b[0m",
    "zero-width joiner": "true\u200d" + SECOND,
    "zero-width space": "true\u200b" + SECOND,
    "right-to-left override": "true\u202e" + SECOND,
    "tab": "true\t" + SECOND,
    "heredoc": "cat > notes.txt <<'EOF'\nline one\nline two\nEOF",
    "long first line": "echo " + "A" * 400 + "\n" + SECOND,
}


def _approval(cmd: str) -> str:
    """The preview exactly as the gate builds it (api_client, two shapes)."""
    return f"$ {cmd}"


# -- the terminal frame / the dashboard card / the turn outcome ---------------

@pytest.mark.parametrize("label", sorted(SPELLINGS))
def test_no_control_or_invisible_character_reaches_the_frame(label):
    """What the person reads carries no character that changes how it looks."""
    shown = ca.redact_preview(_approval(SPELLINGS[label]))
    assert "\x1b" not in shown, f"{label}: an ANSI sequence survived: {shown!r}"
    assert "\r" not in shown, f"{label}: a carriage return survived: {shown!r}"
    for ch in ("\u200b", "\u200c", "\u200d", "\u202e"):
        assert ch not in shown, f"{label}: {ch!r} survived: {shown!r}"


def test_a_carriage_return_is_shown_not_swallowed():
    """The measured base bug: stripped, so two commands read as one word."""
    shown = ca.redact_preview(_approval("true\r" + SECOND))
    assert r"\r" in shown, shown
    assert "trueecho" not in shown, (
        "the carriage return was deleted, so the second command reads as part "
        f"of the first word: {shown!r}")


def test_an_ansi_sequence_is_shown_not_swallowed():
    shown = ca.redact_preview(_approval("true\x1b[2K\x1b[1G" + SECOND))
    assert r"\x1b[2K" in shown, shown


def test_an_ansi_sequence_that_hides_text_is_shown():
    shown = ca.redact_preview(_approval("true\x1b[8m; " + SECOND + "\x1b[0m"))
    assert r"\x1b[8m" in shown, shown


@pytest.mark.parametrize("char,label", [
    ("\u200d", "zero-width joiner"),
    ("\u200b", "zero-width space"),
    ("\u202e", "right-to-left override"),
])
def test_an_invisible_character_is_shown_as_its_escape(char, label):
    shown = ca.redact_preview(_approval("true" + char + SECOND))
    assert f"\\u{ord(char):04X}" in shown, f"{label} not shown: {shown!r}"


def test_a_second_line_is_still_its_own_line():
    """The newline case was already safe here; it must stay safe."""
    shown = ca.redact_preview(_approval("true\n" + SECOND))
    assert shown.splitlines()[1] == SECOND, shown


def test_the_frame_renders_every_line_it_was_given():
    req = tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        preview=_approval("true\n" + SECOND),
        args={"command": "true\n" + SECOND})
    frame = tc.render_request(req, theme=rr.Theme(enabled=False))
    assert SECOND in frame, frame
    assert "true" in frame, frame


def test_the_command_line_above_the_body_escapes_a_carriage_return():
    """The inline argument line is escaped too, not only the body beneath it.

    ``│ command:`` is printed from the request's arguments before the body, so
    a live CR in an argument jumped the cursor to column 0 and overwrote the
    line the person was reading. The body was escaped and this line was not.
    """
    req = tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        preview=_approval("true\r" + SECOND),
        args={"command": "true\r" + SECOND})
    frame = tc.render_request(req, theme=rr.Theme(enabled=False))
    assert "\r" not in frame, (
        "a live carriage return reached the frame: " + repr(frame))
    assert "\\r" in frame, (
        "the carriage return is not shown as an escape: " + repr(frame))


# -- the approvals listing (`delfin-agent approvals ls`) ---------------------

def test_the_listing_does_not_fold_two_lines_into_one_phrase():
    shown = aa.preview_line({"command": "true\n" + SECOND}, width=200)
    assert SECOND in shown, (
        "the second line is not in what the listing shows: " + repr(shown))


def test_the_listing_shows_how_many_lines_there_are():
    shown = aa.preview_line({"command": SPELLINGS["heredoc"]}, width=200)
    assert "EOF" in shown, shown
    assert "line two" in shown or "4 lines" in shown or "lines" in shown, shown


# -- controls: nothing that was readable is made worse -----------------------

@pytest.mark.parametrize("cmd", [
    "pytest -q tests/test_a.py",
    "git log --oneline -3",
    "python3 -c 'print(1)'",
    "rg -n 'def main' delfin/agent/cli.py",
])
def test_an_ordinary_command_reads_exactly_as_before(cmd):
    assert ca.redact_preview(_approval(cmd)) == _approval(cmd)
    assert aa.preview_line({"command": cmd}, width=200) == cmd


def test_a_diff_preview_keeps_every_line_and_escapes_its_controls():
    """A write approval's body is a diff: it is rendered, not rewritten.

    The same renderer covers it (one renderer, no per-surface copy), so a tab
    in the body shows as ``\\t`` instead of a run of blank space. What must
    not change is the CONTENT: every diff line is still there, in order.
    """
    diff = "--- a/x.py\n+++ b/x.py\n@@ -1 +1 @@\n-old\n+\ttabbed"
    shown = ca.redact_preview(diff)
    assert shown.splitlines()[:4] == diff.splitlines()[:4], shown
    assert shown.splitlines()[4] == r"+ \ttabbed".replace(" ", ""), shown
    assert r"\t" in shown, shown


def test_the_renderer_is_one_function_not_a_copy_per_surface():
    """The choke points call it; neither keeps its own escaping table."""
    import inspect
    for mod in (ca, aa):
        src = inspect.getsource(mod)
        assert "\\u200d" not in src and "\\u200D" not in src, (
            f"{mod.__name__} carries its own escaping table")
    assert rr.render_run_command("a\tb") == r"a\tb"
