r"""ANSI-C ``$'...'`` quoting is a quote kind of its own for the one scanner.

Inside ``$'...'`` bash takes a backslash as an escape, so ``$'a\'b'`` is ONE
word (``a'b``) and the ``;`` after it runs the next command. The shared walk
first read it as ``'a\'`` (backslash verbatim, as in plain ``'...'``) followed
by an OPEN quote, which swallowed the rest of the line: the batch gate then
allowed ``echo $'a\'b' ; sbatch <<EOF`` -- refused on the base, allowed by the
merged walk although bash runs both commands.

Every policy the walk serves is checked here, not only the gate's: the class
is "a quote state that differs from bash's hides a command", and the auto-allow,
read-only and argv readers ride the same walk.
"""
from __future__ import annotations

import pytest

from delfin import hpc_io_check
from delfin.agent import readonly_pipeline, shell_words as W

ENV = {"HOME": "/home/x"}
HEREDOC = "sbatch <<EOF\nls\nEOF\n"

#: ANSI-C words whose quote state the walk must read as bash does.
ANSI = {
    "escaped-quote": r"$'a\'b'",
    "backslash-then-escaped-quote": r"$'a\\\'b'",
    "only-escaped-quote": r"$'\''",
}

OPS = [";", "&&", "|", "&", "\n"]


@pytest.mark.parametrize("word", list(ANSI.values()), ids=list(ANSI))
@pytest.mark.parametrize("op", OPS, ids=["semi", "and", "pipe", "bg", "nl"])
def test_the_batch_gate_sees_the_submit_after_an_ansi_c_word(word, op):
    cmd = f"echo {word} {op} {HEREDOC}"
    verdict, _text, may_run = hpc_io_check.sbatch_gate(cmd, env=dict(ENV))
    assert verdict == "refuse" and may_run is False, (cmd, verdict)


def test_the_measured_case_is_refused():
    cmd = "echo $'a\\'b' ; sbatch <<EOF\nls\nEOF\n"
    assert hpc_io_check.sbatch_gate(cmd, env=dict(ENV))[0] == "refuse"
    assert hpc_io_check._split_gate_segments(cmd) == [
        "echo $'a\\'b' ", " sbatch <<EOF\nls\nEOF", ""]


def test_an_ansi_c_word_inside_a_heredoc_body_is_data():
    """A body line is never scanned for quotes: the body is consumed whole,
    so a stray quote in it neither opens a quote nor hides the next command."""
    cmd = "cat <<X\necho $'a\\'b\nX\n" + HEREDOC
    assert hpc_io_check.sbatch_gate(cmd, env=dict(ENV))[0] == "refuse"
    segs = hpc_io_check._split_gate_segments(cmd)
    assert segs[0] == "cat <<X\necho $'a\\'b\nX"
    assert any(s.strip().startswith("sbatch") for s in segs)
    # and a body that itself holds a complete ANSI-C word is one segment
    body = "sbatch <<EOF\necho $'a\\'b' ; ls\nEOF\n"
    assert hpc_io_check.sbatch_gate(body, env=dict(ENV))[0] == "refuse"


@pytest.mark.parametrize("word", list(ANSI.values()), ids=list(ANSI))
@pytest.mark.parametrize("op", [";", "&&", "|", "||", "\n"])
def test_every_policy_splits_after_an_ansi_c_word(word, op):
    cmd = f"echo {word} {op} rm -rf x"
    for policy in (W.AUTO_ALLOW, W.GATE, W.READONLY, W.SHELL_ARGV):
        segs = [s.strip() for s in W._scan_segments(cmd, policy) if s.strip()]
        assert segs[-1] == "rm -rf x", (policy, cmd, segs)
    assert W._split_shell_segments(cmd)[-1] == "rm -rf x"
    assert W._shell_segments(cmd)[-1].strip() == "rm -rf x"
    assert readonly_pipeline.is_safe(cmd) is False


def test_a_backslash_in_plain_single_quotes_stays_verbatim():
    """The other half: in '...' bash keeps the backslash, so ``'a\'`` closes
    and the ``;`` after it separates (the base gate read it as an escape and
    hid the submit)."""
    cmd = "echo 'a\\' ; " + HEREDOC
    assert hpc_io_check.sbatch_gate(cmd, env=dict(ENV))[0] == "refuse"
    assert W._split_shell_segments("grep 'a\\' f | rm x") == [
        "grep 'a\\' f", "rm x"]


def test_a_dollar_inside_double_quotes_or_escaped_is_no_ansi_c_quote():
    # "$'" inside "..." is a literal $ and a literal ' -- no quote opens
    assert W._split_shell_segments('echo "$\'" ; ls') == ['echo "$\'"', "ls"]
    # \$' is an escaped $ followed by an ordinary single quote
    assert W._split_shell_segments("echo \\$'a\\' ; ls") == [
        "echo \\$'a\\'", "ls"]


def test_the_two_named_splitters_are_the_walk():
    """``_split_shell_segments`` and ``_shell_segments_ops`` walk no
    characters of their own: each is one call of the scanner."""
    import ast
    import inspect
    import textwrap
    for fn, policy in ((W._split_shell_segments, "AUTO_ALLOW"),
                       (W._shell_segments_ops, "SHELL_ARGV")):
        tree = ast.parse(textwrap.dedent(inspect.getsource(fn)))
        loops = [n for n in ast.walk(tree)
                 if isinstance(n, (ast.For, ast.While, ast.comprehension))]
        assert not loops, fn.__name__
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        assert policy in names, fn.__name__
    assert W._shell_segments_ops("a |& b ;\n c && d") == [
        ("a ", "|&"), (" b ", ";\n"), (" c ", "&&"), (" d", "")]
    # a leading `&` has no `<`/`>` before it: it separates, as on the base
    assert W._shell_segments("&ls") == ["ls"]


@pytest.mark.parametrize("cmd", [
    "sort $'\\x2do' out f",       # bash decodes it to `sort -o out f`
    "sort $'-o' out f",
    "cat f | sort $'\\055o' out",
    "echo $'a\\'b'\ngrep 'a|b' f",
])
def test_the_read_only_reader_does_not_judge_an_ansi_c_word(cmd):
    """The read-only test reads flags by their literal text; an ANSI-C word
    is decoded by bash first, so a line holding one is never read-only. Both
    sort lines passed as read-only on the base although they write ``out``."""
    assert readonly_pipeline.is_safe(cmd) is False


@pytest.mark.parametrize("cmd", [
    "grep 'x$' f", "grep \"a$'\" f", "echo \\$'a'", "sort f", "grep -c '$' f"])
def test_a_dollar_quote_that_is_no_ansi_c_word_is_still_judged(cmd):
    assert W._has_ansi_c_quote(cmd) is False
    assert readonly_pipeline.is_safe(cmd) is True
