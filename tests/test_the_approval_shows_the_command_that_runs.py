"""A person approves the command that runs, not a look-alike of it.

The approval text was built by putting the command string into a prompt with
``f"$ {cmd}"``. Three spellings then showed something other than what runs:

* a carriage return and an ANSI sequence were STRIPPED
  (``repl_render.strip_control``), so ``true`` + CR + a second command showed
  as ``truegit stash pop`` -- one line, and the second command invisible;
* a zero-width joiner, a zero-width space and a right-to-left override are
  each escaped (``isprintable()`` says False for every one -- measured), so
  a name can no longer read differently from the one that runs;
* ``approval_answers.preview_line`` -- what ``delfin-agent approvals ls``
  shows -- took the command's FIRST word group only and collapsed every line
  with ``" ".join(split())``, so a second line became part of the first
  phrase and a long first line hid it completely.

All three are fixed by one renderer, ``repl_render.render_run_command``, used
at the choke point the terminal frame, the dashboard card and the turn outcome
already share: ``cli_approve.redact_preview``. The listing surface
(``approval_answers.preview_line``) is NOT covered here: its fix is
``scratch/approval_answers.py.patch``, and that file is on the
self-modification guard, so it is a person's patch and its tests ship beside
it rather than in this file.

Measured on the base: every proof case below was wrong in exactly the way its
name says, and the control cases pass on both trees -- they are marked as
controls, with the mutation each one would catch named beside it. A control
that could not fail (a bare substring test) was rewritten to fail when a line
is folded.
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
    """A newline is a line break, not a space, in the body.

    This case could not go wrong on the base -- the base kept the newline --
    so it is a control, not the proof: it pins that the renderer which
    escapes the other spellings did not start folding this one.
    """
    shown = ca.redact_preview(_approval("true\n" + SECOND))
    assert shown.splitlines()[1] == SECOND, shown


def test_the_frame_renders_every_line_it_was_given():
    """Control: the frame shows two lines as two lines.

    Deliberately not the proof of anything -- the frame already carried a
    newline on the base. It is written to FAIL if a line is folded into the
    one above it: a substring test (``SECOND in frame``) survives folding and
    would pass against a renderer that joined the lines, which is how this
    test used to be written.
    """
    req = tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        preview=_approval("true\n" + SECOND),
        args={"command": "true\n" + SECOND})
    frame = tc.render_request(req, theme=rr.Theme(enabled=False))

    lines = [line for line in frame.splitlines()]
    assert any(line.strip().endswith("true") for line in lines), (
        "the first command is not alone on its line: " + repr(frame))
    assert any(SECOND in line for line in lines), (
        "the second line is not in the frame: " + repr(frame))
    assert not any("true " + SECOND in line for line in lines), (
        "the two lines were folded into one: " + repr(frame))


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
#
# NOT HERE. ``approval_answers.preview_line`` folds every line with
# ``" ".join(split())``, so a second line becomes part of the first phrase.
# Its fix is ``scratch/approval_answers.py.patch``: that file is on the
# self-modification guard, so this stage cannot apply it. The two tests that
# would prove it live beside the patch instead of here, because a test that
# passes on both trees measures nothing and must not land as proof.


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


def test_the_same_control_has_one_spelling_whichever_renderer_draws_it():
    """Two renderers that escape the same character must agree on how.

    The bundle and main each grew one, and the merge left both: a carriage
    return came out ``\r`` from one and ``\x0d`` from the other, so the same
    command read as two different commands depending on the surface. The
    failure this catches is a second escaping table, not a wrong string --
    with one table the two calls cannot disagree.
    """
    for raw in ("a\rb", "a\tb", "a\u200bb", "a\u202eb", "a\x1b[31mb"):
        assert rr.visible_escapes(raw) == "".join(
            rr.visible_command(raw)), (raw, rr.visible_escapes(raw),
                                       rr.visible_command(raw))


def test_one_argument_row_cannot_start_a_row_of_its_own():
    """A newline in an argument stays on the row that carries it.

    ``_render`` prints the arguments as a single ``│  command: …`` row. The
    renderer keeps a line break as a line break -- right for a body, wrong
    here: ``command=true`` plus a newline put the next word at column 0,
    outside the frame, so a second command showed as if it were not part of
    what was being approved.
    """
    row = ca._inline_args({"command": "true\nrm -r build"})
    assert "\n" not in row, row
    assert "true" in row and "rm -r build" in row



def test_a_failed_masking_still_escapes_never_strips(monkeypatch):
    """When the masking raises, both fallbacks -- the approvals service's
    preview and the terminal frame -- show the text ESCAPED. They used
    ``strip_control``, which deletes the carriage return and so turns
    ``true`` + CR + a second command back into one harmless-looking word."""
    from delfin.agent.service import approvals

    def boom(_text):
        raise RuntimeError("masking failed")

    monkeypatch.setattr(ca, "redact_preview", boom)
    command = "true\rgit stash pop"
    req = tc.ConfirmRequest(kind=tc.CONFIRM, tool="bash",
                            args={"command": command},
                            preview="$ " + command)
    shown = approvals._preview(req)
    assert "\r" not in shown and "\\r" in shown, shown
    frame = tc.render_request(req, theme=rr.Theme(False), width=120)
    assert "\r" not in frame and "\\r" in frame, frame


def test_the_cli_frame_counts_the_lines_it_does_not_show():
    """The plain CLI frame shows 24 body lines. A command with more used to
    end there with nothing to say a 25th line exists; the frame now counts
    what it hides, as the terminal frame (``render_request``) already did."""
    said = []
    approver = ca.Confirm.__new__(ca.Confirm)
    approver.timeout_s = 0
    approver._say = said.append
    body = "\n".join(f"echo line{i}" for i in range(30))
    approver._render("bash", {"command": body}, body)
    frame = said[0]
    assert "echo line23" in frame and "echo line24" not in frame
    assert "6 more lines" in frame, frame


def test_a_value_repr_already_escaped_is_not_escaped_twice():
    """``repr`` spells a newline in a list as backslash-n; escaping that
    again showed a literal backslash plus ``n`` -- by the renderer's own
    rule a different value. What repr leaves raw (a printable zero-width
    filler) is still escaped."""
    line = ca._inline_args({"edits": [{"old": "a\nb"}], "n": ["\u3164x"]})
    assert "'a\\nb'" in line, line
    assert "\\\\n" not in line, line
    assert "\u3164" not in line and "\\u3164" in line, line


def test_the_dashboard_dialog_shows_the_escaped_preview():
    """The KIT dialog is an approval surface too: it printed the raw preview
    into HTML, where a right-to-left override reorders the line as it does
    on a terminal. It uses the one renderer now."""
    import ipywidgets as widgets

    from delfin.agent.kit_confirm import KitConfirmBroker, _ConfirmRequest

    broker = KitConfirmBroker(default_timeout_s=1.0,
                              persist_callback=lambda kind, pat: (True, pat))
    command = "cat notes\u202etxt.sh"
    row = broker._build_request_row(
        _ConfirmRequest(seq=1, tool_name="bash", args={"command": command},
                        preview="$ " + command), widgets)

    def walk(box):
        for child in getattr(box, "children", ()):
            yield child
            yield from walk(child)

    html = "".join(c.value for c in walk(row) if isinstance(c, widgets.HTML))
    assert chr(0x202E) not in html, html
    assert "\\u202E" in html[html.index("<pre"):], html
