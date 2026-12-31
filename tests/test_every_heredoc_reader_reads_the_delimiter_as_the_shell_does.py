"""Every here-document reader takes the delimiter as bash takes it.

bash accepts ``<<\\EOF``, ``<<'E F'``, ``<<$'EOF'``, ``<<E@F`` and
``<<E"OF"``. ``_HEREDOC_START_RE`` read none of them whole: the first three
were no here-document at all, so the body stayed in the line and one
apostrophe in its prose opened a quote that joined every later command into
one; the last two ended the delimiter early (``E``), so the body ran past the
real terminator and swallowed the commands after it. Each reader had its own
blind spot. They now all read the token through
``shell_words._heredoc_delimiter`` (one place), and each test below hides a
payload behind each form from one reader: red on the base, seen now.
"""
from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_reach as R
from delfin.agent import shell_words as W

#: (operator, terminator line, a line equal to the delimiter as misread, the
#: body's prose).
FORMS = {
    "backslash": ("<<\\EOF", "EOF", None, "it's prose"),
    "quoted blank": ("<<'E F'", "E F", None, "it's prose"),
    "ansi-c": ("<<$'EOF'", "EOF", None, "it's prose"),
    "at sign": ("<<E@F", "E@F", "E", "it's prose"),
    "mixed quotes": ('<<E"OF"', "EOF", "E", "it's prose"),
    "ansi-c escape": ("<<$'E\\x41'", "EA", None, "it's prose"),
    "escaped double quote": ('<<"E\\"F"', 'E"F', None, "it's prose"),
    "trailing blank": ("<<'EOF '", "EOF ", "EOF", "it's prose"),
    "quoted body ending in a backslash": ("<<\\EOF", "EOF", None, "it's \\"),
}


def _behind(form: str, payload: str, prog: str = "cat", prose: str = "") -> str:
    op, term, misread, own = FORMS[form]
    return (f"{prog} {op}\n{prose or own}\n{term}\n{payload}\n"
            + (f"{misread}\n" if misread else ""))


@pytest.fixture
def perms(tmp_path):
    return A.KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions",
                                confirm_callback=None)


@pytest.mark.parametrize("form", FORMS)
def test_the_deny_views_see_the_command_after_the_body(form, perms):
    """``_deny_views`` (``_shell_data_blanked``): an anchored pattern."""
    assert perms.matches_bash_deny(_behind(form, "reboot"))


@pytest.mark.parametrize("form", FORMS)
def test_a_body_a_shell_reads_is_that_body_alone(form):
    """``_shell_read_heredoc_bodies``: the body bash runs up to its
    terminator line, no more, no less."""
    op, term = FORMS[form][:2]
    cmd = f"bash {op}\nreboot\n{term}\necho after\n"
    assert A._shell_read_heredoc_bodies(cmd) == [f"reboot\n{term}"]


@pytest.mark.parametrize("form", FORMS)
def test_the_write_scan_sees_the_redirection_after_the_body(form, tmp_path):
    """``_quoted_text_spans``: the ``>`` after the body is a redirection."""
    target = str(tmp_path / "outside_p")
    assert target in [str(t) for t in
                      A._bash_write_targets(_behind(form, f"echo a > {target}"))]


@pytest.mark.parametrize("form", FORMS)
def test_the_continuation_after_the_body_is_joined(form):
    """``shell_reach.joined_lines``: ``..\\<newline>/x`` after the body is
    the ``../x`` bash runs."""
    assert "cat ../x" in R.joined_lines(_behind(form, "cat ..\\\n/x"))


@pytest.mark.parametrize("form", FORMS)
def test_the_read_scan_sees_the_file_after_the_body(form):
    """``_strip_heredoc_bodies`` and the read scan behind it."""
    assert "/etc/shadow" in A._bash_read_targets(_behind(form, "cat /etc/shadow"))


@pytest.mark.parametrize("form", FORMS)
def test_the_segment_walks_cut_at_the_command_after_the_body(form):
    """``_consume_heredoc`` (the auto-allow split) and ``_terminated_body``
    (the walks that read a body as literal lines)."""
    cmd = _behind(form, "rm -rf x")
    assert "rm -rf x" in [s.strip() for s in W._split_shell_segments(cmd)]
    assert "rm -rf x" in [s.strip() for s in W._shell_segments(cmd)]
    assert "rm -rf x" in W._strip_heredoc_bodies(cmd)


@pytest.mark.parametrize("form", FORMS)
def test_the_body_is_still_data(form):
    """The other half: what IS the body is read as data by every reader, so
    a body line is no command of the line (no new false refusal)."""
    op, term = FORMS[form][:2]
    cmd = f"cat {op}\nreboot > /etc/x\n{term}\necho done\n"
    assert "reboot" not in W._strip_heredoc_bodies(cmd)
    assert [s.strip() for s in W._split_shell_segments(cmd)][-1] == "echo done"
    assert not any(w[:1] == ["reboot"] and "<<" not in wr
                   for w, wr in W._command_words_wrapped(cmd))


@pytest.mark.parametrize("form", FORMS)
def test_bash_runs_the_command_after_the_body(form):
    """The forms are real: bash ends each body where the readers now do,
    runs the command after it and prints the body as data."""
    import subprocess
    run = subprocess.run(["bash", "-c", _behind(form, "echo RAN-AFTER")],
                         capture_output=True, text=True, timeout=30)
    lines = run.stdout.splitlines()
    assert "RAN-AFTER" in lines and lines[0] == FORMS[form][3], run.stdout


#: Here-documents no line closes, as bash 5.2 reads them: the rest of the
#: input is the body ("delimited by end-of-file"), so the line after the
#: almost-terminator is no command. Each is checked against bash below.
UNCLOSED = {
    "carriage return": "cat <<EOF\nx\nEOF\r\necho AFTER\n",
    "joined terminator": "cat <<EOF\nfoo \\\nEOF\necho AFTER\n",
    "trailing words": "cat <<EOF\nx\nEOF ; echo AFTER\n",
    "dollar tag": "cat <<$TAG\nx\nTAG\necho AFTER\n",
    "no body line": "cat <<EOF",
}


@pytest.mark.parametrize("name", UNCLOSED)
def test_a_body_no_line_closes_is_not_allowed_unattended(name, perms):
    """The readers take the rest of the input as the body, as bash does;
    the unattended allow then refuses the line rather than allow what an
    almost-terminator would have made a command."""
    import subprocess
    cmd = UNCLOSED[name]
    run = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True,
                         timeout=30)
    assert "AFTER" not in run.stdout.splitlines(), run.stdout
    assert not perms.matches_bash_auto_allow(cmd)
    assert W._heredoc_unclosed(cmd)


def test_a_closed_body_is_still_allowed_unattended(perms):
    for cmd in ("cat <<EOF\nx\nEOF\n", "cat <<'E F'\nfoo \\\nE F\necho ok\n",
                "cat <<<x"):
        assert perms.matches_bash_auto_allow(cmd), cmd
        assert not W._heredoc_unclosed(cmd), cmd
    assert not W._heredoc_unclosed("cat <<A <<B\na\nA\nb\nB\n")
