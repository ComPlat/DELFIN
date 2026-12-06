"""``approvals ls`` must not hide a later line of the command it lists.

``delfin-agent approvals ls`` shows one subject per pending request, built by
``approval_answers.preview_line``. On the base it collapsed the command with
``" ".join(subject.split())`` and then cut it at 80 characters, so:

* ``true`` + newline + a second command showed as ``true echo second-line``
  -- the line break gone, the second command read as part of the first;
* a 400-character first line pushed the second command out of view entirely
  (measured: the shown text ended in an ellipsis and the second line was not
  in it);
* a carriage return was swallowed, so two commands read as one word.

THE FIX IS PATCHED IN REVIEW, NOT IN THIS COMMIT.
``delfin/agent/approval_answers.py`` is on the self-modification guard, so an
agent session may not edit it -- not by hand and not through ``git apply``.
The change ships as ``scratch/approval_answers.py.patch``; a person applies it
with ``git apply scratch/approval_answers.py.patch``.

So these tests are RED on the base branch and RED on this branch until the
patch is applied, and GREEN once it is. They measure the product's behaviour
(the rendered subject for a pending request), so nothing weakens when the
patch lands -- there is no skip, no import-time probe and no generated-cap
fallback. Until the patch is in, ``test_the_patch_is_what_this_file_measures``
is the one that fails first and says so in one line.
"""

from __future__ import annotations

import inspect

import pytest

from delfin.agent import approval_answers as aa


SECOND = "echo second-line"


def _patched() -> bool:
    """True when the reviewed patch is applied (the docstring names it)."""
    return "render_run_command" in inspect.getsource(aa.preview_line)


def test_the_patch_is_what_this_file_measures():
    """Names the missing step in one line instead of failing obscurely."""
    assert _patched(), (
        "scratch/approval_answers.py.patch is not applied: run "
        "`git apply scratch/approval_answers.py.patch` (a person applies it "
        "in review; an agent session may not edit this module)")


@pytest.mark.parametrize("label,cmd", [
    ("newline", "true\n" + SECOND),
    ("carriage return", "true\r" + SECOND),
    ("ANSI erase-line", "true\x1b[2K\x1b[1G" + SECOND),
    ("zero-width joiner", "true\u200d" + SECOND),
    ("right-to-left override", "true\u202e" + SECOND),
    ("heredoc", "cat > notes.txt <<'EOF'\nline one\nline two\nEOF"),
    ("long first line", "echo " + "A" * 400 + "\n" + SECOND),
])
def test_no_hidden_character_or_later_line_disappears(label, cmd):
    """The claim: nothing about the command is silently lost.

    Either the later lines are shown, or the listing says how many there are.
    Both are honest; folding them into one phrase and cutting the end is not.
    """
    shown = aa.preview_line({"command": cmd}, width=80)
    if "\n" in cmd:
        last = cmd.splitlines()[-1]
        assert last in shown or "more line" in shown, (
            f"{label}: the last line is neither shown nor counted: {shown!r}")
        assert "\u23ce" in shown or "more line" in shown, (
            f"{label}: two lines read as one phrase: {shown!r}")
    if "\r" in cmd:
        assert r"\r" in shown, f"{label}: carriage return swallowed: {shown!r}"
    if "\x1b" in cmd:
        assert r"\x1b" in shown, f"{label}: ANSI sequence swallowed: {shown!r}"
    if "\u200d" in cmd:
        assert r"\u200D" in shown, f"{label}: joiner swallowed: {shown!r}"
    if "\u202e" in cmd:
        assert r"\u202E" in shown, f"{label}: override swallowed: {shown!r}"


def test_a_long_first_line_still_names_the_number_of_lines():
    """The measured base failure: the second command was simply absent."""
    shown = aa.preview_line({"command": "echo " + "A" * 400 + "\n" + SECOND},
                            width=80)
    assert "more line" in shown, (
        "a 400-character first line hid the second command: " + repr(shown))
    assert SECOND in shown or len(shown) <= 80, shown


@pytest.mark.parametrize("cmd", [
    "pytest -q tests/test_a.py",
    "git log --oneline -3",
    "rg -n 'def main' delfin/agent/cli.py",
])
def test_an_ordinary_command_reads_exactly_as_before(cmd):
    """Control: the patch does not rewrite what was already right."""
    assert aa.preview_line({"command": cmd}, width=200) == cmd
