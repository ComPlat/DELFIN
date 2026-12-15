"""One shell-text scanner: every reader that was a copy of it answers the same.

The rule (one solution, one place) was broken in three measured families: 21
here-document readers, 19 quote-state scanners and 12 segment splitters, all
of them variants of one character walk over a command line. The walk now
lives once, in ``delfin.agent.shell_words`` -- the package's stdlib-only leaf
-- and each reader is a policy value on it.

What this file proves, and why it is written this way:

* each pair of call sites is driven through the REAL module function, not
  through a copy of the walk in this file. A test that re-implemented the
  loop would measure the test;
* the shared walk answers exactly what the member answered before the merge,
  over the recorded attack corpus plus the quote/heredoc shapes that broke
  earlier attempts (nested quotes, ``<<-``, ``<<'EOF'``, an unterminated
  quote, ``$'...'``). "At least as strict" is not enough for a deny rule, so
  the assertion is equality;
* the LEAF property is kept: a fresh interpreter that imports
  ``shell_words`` must not pull ``api_client`` in, which is why the scanner
  lives there at all.

**Which part is red on the base, and why.** The behaviour rows are NOT the
red part, and that is the point of a behaviour-preserving merge: the base
already answers them, and a row that changed would be a regression. The red
is the MECHANISM: there is no shared ``_scan_segments`` on the base, so
``hpc_io_check`` cannot be reading through it, and there is no shared
``split_json_path`` for the two browsers. Those are the two claims that make
this one solution in one place instead of copies that happen to agree today.

Every corpus row asserts a DOCUMENTED outcome rather than "no exception":
the expected segment list is written out, so a walk that silently returned
one big segment would fail this file.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from conftest import child_env

from delfin import hpc_io_check as gate
from delfin.agent import shell_words as W

ROOT = Path(__file__).resolve().parents[1]

#: ``(input, expectation)`` for the auto-allow reader. The auto-allow reader
#: keeps a redirect whole, consumes a here-document body, and splits on
#: ``&&``/``||``/``;``/``|``/newline but not on a lone ``&``.
AUTO_ALLOW_CASES = [
    # a quoted operator is one argument, not a separator
    ("grep 'a|b' file", ["grep 'a|b' file"]),
    ('grep "a;b" file', ['grep "a;b" file']),
    # an escaped quote does not close the quote
    ('grep "not\\":\\|x" f', ['grep "not\\":\\|x" f']),
    # the redirect's & is not a separator, and the word stays whole
    ("ls 2>&1", ["ls 2>&1"]),
    ("ls &>file", ["ls &>file"]),
    # real separators
    ("a && b || c", ["a", "b", "c"]),
    ("a; b | c", ["a", "b", "c"]),
    ("a\nb", ["a", "b"]),
    # a lone & is NOT a separator here: only && splits
    ("a & b", ["a & b"]),
    # a here-document body belongs to its command
    ("cat <<'EOF'\nbody one\nbody two\nEOF\necho done",
     ["cat <<'EOF'\nbody one\nbody two\nEOF", "echo done"]),
    # <<- strips leading tabs from the terminator
    ("cat <<-EOF\n\tbody\n\tEOF\nafter",
     ["cat <<-EOF\n\tbody\n\tEOF", "after"]),
    # an unterminated here-document runs to the end (what the shell reads)
    ("cat <<EOF\nbody with no end", ["cat <<EOF\nbody with no end"]),
    # an unterminated quote is one segment, never a split at the quote
    ("echo 'unterminated", ["echo 'unterminated"]),
    # a here-string is stepped over whole, not as a here-document
    ("sh <<< 'echo hi'", ["sh <<< 'echo hi'"]),
    ("", []),
]

#: The batch gate's reader: a lone ``&`` backgrounds, operators are dropped
#: from the segment text, a CRLF ending is one separator.
GATE_CASES = [
    ("a & b", ["a ", " b"]),
    ("a && b", ["a ", " b"]),
    # a LONE CR is not a separator (bash does not split on one); only CRLF is
    ("echo x\rsbatch y", ["echo x\rsbatch y"]),
    ("echo start\nsbatch walk.sh", ["echo start", "sbatch walk.sh"]),
    # the here-document stays with the command that reads it
    ("sbatch <<EOF\n#SBATCH -n 2\n./walk.sh\nEOF\nnext",
     ["sbatch <<EOF\n#SBATCH -n 2\n./walk.sh\nEOF", "next"]),
]

#: Two ``<<`` token shapes. ``<<$TAG`` IS a here-document to bash, so the gate
#: must read it; the narrower ``[\\w.-]+`` pattern must not, and keeping that
#: difference is what stops a shared walk from being weaker than the gate.
HEREDOC_PATTERNS = [
    ("<<'EOF'\nx\nEOF", True),
    # `<<$TAG` IS a here-document to bash, and the gate reads it
    ("<<$TAG\nx\n$TAG", True),
    # a here-STRING needs no terminator; neither reader takes it as a heredoc
    ("<<<\nnot a heredoc", False),
    # the delimiter may sit on the next line, which is what the shell reads
    ("<<\nno delimiter", True),
]


def test_the_auto_allow_reader_answers_each_documented_case():
    """Every row states the answer; a one-segment walk fails all but two."""
    for text, expected in AUTO_ALLOW_CASES:
        assert W._split_shell_segments(text) == expected, text


def test_the_batch_gate_reader_answers_each_documented_case():
    for text, expected in GATE_CASES:
        assert gate._split_gate_segments(text) == expected, text


def test_both_heredoc_token_shapes_are_read_as_documented():
    """The gate reads ``<<$TAG``; the plain pattern must not.

    The difference is deliberate and is the reason the gate keeps its own
    pattern. Asserting BOTH directions is what makes this a test of the
    pattern rather than of one call.
    """
    for text, wide_reads in HEREDOC_PATTERNS:
        wide = gate._consume_gate_heredoc(text, text.index("<<"))
        narrow = W._consume_heredoc(text, text.index("<<"))
        assert (wide is not None) is wide_reads, (text, "gate")
        if text.startswith("<<$TAG"):
            # The gate's pattern is WIDER on purpose -- `$TAG` is a delimiter
            # bash expands, so the gate must read it, and a narrower reader is
            # the fail-open direction there. The plain pattern must NOT.
            assert narrow is None, (text, "the plain pattern must not read $TAG")


def test_the_gate_and_the_auto_allow_reader_share_one_walk():
    """Both readers ARE the shared function, not copies of its shape.

    A behaviour test cannot tell "one walk with two policies" from "two walks
    that agree today". This asserts the mechanism: the two call through the
    same object, so a change to the walk reaches both and a divergence is a
    policy edit, not a forgotten copy.
    """
    assert gate._scan_segments is W._scan_segments
    assert W._split_shell_segments.__module__ == "delfin.agent.shell_words"


def test_the_dashboard_splitter_is_one_function_for_both_browsers():
    """The two browsers' closures both answer with the shared splitter.

    Both tabs build a JSON-path reader inside ``create_tab`` -- a widget table
    column resolves a path like ``a[0].c`` against the file it shows -- and each
    carried its own identical copy of the dot-splitter. This asserts the
    MECHANISM, not a behaviour: the two rows above would pass on the base too,
    because the copies answered the same. What is red on the base is that no
    shared splitter exists and neither tab reads through one.

    Each tab is read as source for the same reason the transfer-panel suite
    reads it: an import is not a caller. A tab that imported the function and
    kept its own body would satisfy an import test and still be two copies.

    Imported here rather than at module scope so the RED on the base names
    this claim ("the shared splitter does not exist") instead of failing
    collection for the whole file.
    """
    import inspect

    from delfin.dashboard import tab_calculations_browser as browser
    from delfin.dashboard import tab_remote_archive as remote
    from delfin.dashboard.calc_table import split_json_path

    assert split_json_path("a.b") == ["a", "b"]
    assert split_json_path("a[0].c") == ["a[0]", "c"]
    # a dot inside a bracket expression is part of the key
    assert split_json_path("a['b.c'].d") == ["a['b.c']", "d"]
    # an escaped quote inside brackets does not close the run
    assert split_json_path('a["b\\"c"]') == ['a["b\\"c"]']
    assert split_json_path("") == []

    for module in (browser, remote):
        source = inspect.getsource(module.create_tab)
        # the tab calls the shared splitter ...
        assert "split_json_path(path)" in source, module.__name__
        # ... and the copy's body is gone, so the two cannot drift
        assert "bracket_depth" not in source, module.__name__


def test_the_two_tabs_answer_a_json_path_exactly_as_their_own_copies_did():
    """The de-duplication changed no answer the tabs give a table column.

    Both tabs resolve a selected file's JSON path (``a[0].c``) through the
    shared splitter now instead of their own copy. Extracting code is only safe
    if it is a no-op, so this drives the splitter over the shapes a table column
    can hold -- including the ones that broke earlier readers -- and pins the
    answers the two copies gave.

    The expected values are the copies' own output on main, computed from
    ``origin/main`` and identical for both: the two differed in quote style and
    a docstring only (``calculations_browser`` writes ``'\\''``, ``remote_archive``
    ``"\\""``). Nothing here reads git: the values are literal, so the test passes
    on any machine.
    """
    from delfin.dashboard.calc_table import split_json_path

    cases = {
        "a.b": ["a", "b"],
        "a[0].c": ["a[0]", "c"],
        "a['b.c'].d": ["a['b.c']", "d"],
        'a["b\\"c"]': ['a["b\\"c"]'],     # an escaped quote does not close
        "a[0][1].b": ["a[0][1]", "b"],
        "x[']'].y": ["x[']']", "y"],      # a bracket inside quotes is a key
        "['a.b']": ["['a.b']"],           # the dot is inside the bracket
        "a..b": ["a", "b"],               # empty parts are dropped
        ".a.b.": ["a", "b"],
        "": [],                           # nothing to resolve
        "plain": ["plain"],
        "a.b[0].c[1].d": ["a", "b[0]", "c[1]", "d"],
        "a[0]b.c": ["a[0]b", "c"],
        "a['x": ["a['x"],                 # unterminated quote: still one part
    }
    for path, want in cases.items():
        assert split_json_path(path) == want, path


def test_the_deny_reader_sees_the_quoted_pipe_the_scanner_keeps_whole():
    """The one family that must NOT adopt the quote-aware walk.

    ``permission_rules._segments`` decides refusals, so the quoting is the
    attacker's choice and not the shell's: ``grep 'a|b' f`` has to reach the
    rule as two commands. The shared word walk is quote-aware by design and
    keeps it one, which would make the deny reader see FEWER commands -- the
    fail-open direction. This pins both sides of that divergence so a later
    "one scanner everywhere" sweep cannot quietly merge them.
    """
    from delfin.agent.permission_rules import _segments as deny_segments

    assert deny_segments("grep 'a|b' f") == [["grep", "a"], ["b", "f"]]
    assert W._scan_word_segments("grep 'a|b' f") == [["grep", "a|b", "f"]]


def test_the_read_classifier_answers_none_where_a_shared_walk_would_answer():
    """``tool_output_hygiene._segments`` keeps STAGES and refuses to describe.

    It returns ``None`` for ``a &`` and ``a > b`` because ``None`` is what the
    caller acts on -- a segment list there would turn a refusal into a
    reading. A shared walk that returned a list for those inputs would be a
    behaviour change in the permissive direction, so this pins the ``None``.
    """
    from delfin.agent.tool_output_hygiene import _segments as read_segments

    assert read_segments("a &") is None
    assert read_segments("a > b") is None
    # stages stay apart -- the reason it is not a member of that merge
    assert read_segments("a | b") == [[["a"], ["b"]]]
    assert read_segments("ls") == [[["ls"]]]


def test_importing_the_scanner_still_does_not_pull_api_client(tmp_path):
    """The scanner's home is the stdlib-only leaf, and must stay one.

    ``api_client`` is 40k lines and a dozen guard modules import
    ``shell_words`` precisely to avoid it. A new helper that imported a
    sibling from ``delfin.agent`` would re-inflate every one of them, and no
    behaviour test would notice.
    """
    code = (
        "import sys;"
        "import delfin.agent.shell_words as W;"
        "assert W._scan_segments('a; b') == ['a', 'b'];"
        "assert W._split_shell_segments('ls 2>&1') == ['ls 2>&1'];"
        "assert W._strip_redirections(['git', 'apply', 'a.diff', '2>&1'])[0]"
        " == ['git', 'apply', 'a.diff'];"
        "assert 'delfin.agent.api_client' not in sys.modules, "
        "'api_client imported by the scanner leaf'"
    )
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(ROOT) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONNOUSERSITE"] = "1"
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, cwd=str(ROOT), env=env)
    assert proc.returncode == 0, proc.stderr


def test_each_policy_switch_changes_the_answer_the_readers_give():
    """Every policy switch is load-bearing: flipping it moves a real reader's answer.

    The stage's mutation gate changed these lines one at a time and the suite did
    not notice (nine survivors in ``shell_words.py`` and ``patch_targets.py``).
    A switch no test can observe is a switch whose value is guesswork -- and
    these decide how a command is SPLIT, which is the input to every deny rule
    in the package.

    Each block names the input where one switch makes the difference, and the
    answer the reader gives on this tree (measured by driving the reader, not by
    re-implementing the walk). A negated return, a flipped comparison or a
    swapped operator turns one of these red.
    """
    from delfin import hpc_io_check as gate
    from delfin.agent import shell_words as W

    # splits_backslash -- every policy the product defines uses
    # "unquoted+double": an escape works unquoted and inside "...", and is
    # verbatim inside '...' (reading an escaped quote in single quotes as a
    # close split a grep pattern into a pseudo-command, 2026-09-25).
    for policy in (W.AUTO_ALLOW, W.GATE, W.READONLY, W.SHELL_ARGV):
        assert policy.backslash == "unquoted+double"
        assert policy.splits_backslash('"') is True
        assert policy.splits_backslash("") is True
        assert policy.splits_backslash("'") is False
    # the other settings exist and mean something different, so the comparison
    # above is not the only possible answer
    assert W.ScanPolicy(backslash="unquoted").splits_backslash('"') is False
    assert W.ScanPolicy(backslash="").splits_backslash('"') is False
    # and it reaches the walk: the escaped quote does not close the string
    assert W._scan_segments('echo "a\\"b"') == ['echo "a\\"b"']
    assert W._scan_segments("echo a\\ b") == ["echo a\\ b"]

    # herestring -- `<<<` is stepped over WHOLE. Taking its first two `<` as a
    # here-document truncated `sbatch <<< 'text'` to `sbatch <` (a measured bug).
    assert W.AUTO_ALLOW.herestring == "keep"
    assert W._scan_segments("sbatch <<< 'text'") == ["sbatch <<< 'text'"]
    assert gate._split_gate_segments("sbatch <<< 'x'") == ["sbatch <<< 'x'"]

    # lone_ampersand -- the batch gate backgrounds on a bare `&`; the auto-allow
    # reader does not, which is what keeps `2>&1` and `&>f` in one word.
    assert W.GATE.lone_ampersand is True
    assert W.AUTO_ALLOW.lone_ampersand is False
    assert gate._split_gate_segments("a & b") == ["a ", " b"]
    assert W._scan_segments("a & b") == ["a & b"]

    # redirect_ampersand -- a redirect's `&` is a word character, never a split.
    assert W.AUTO_ALLOW.redirect_ampersand is True
    assert W._scan_segments("cmd 2>&1 | tee f") == ["cmd 2>&1", "tee f"]
    # the SHELL_ARGV reader carries the SAME guard with a different separators
    # set (its `&` IS a separator), so `2>&1` stays one word only because that
    # guard fires: flipping its condition split `2>&1` into `2>` and `1`.
    assert W.SHELL_ARGV.lone_ampersand is False
    assert W.SHELL_ARGV.redirect_ampersand is True
    assert W._scan_segments("cmd 2>&1 | tee f", W.SHELL_ARGV) == [
        "cmd 2>&1 ", " tee f"]


def test_the_two_patch_readers_share_one_reader_and_keep_their_answers(tmp_path):
    """``git apply`` and GNU ``patch`` read a patch through ONE function now.

    The census recorded the two readers as a 62-node clone pair; they are now
    ``_targets_from_file`` with ``strip_full`` as the only difference. What is
    red on the base is that no shared reader exists; the answers below are the
    copies' own (identical) answers, so a change that moved one would fail.

    A mutant that negated the unreadable guard returned UNKNOWABLE for a
    readable patch, and one that negated the prefix guard crashed on the usual
    ``prefix=None`` call -- both are caught by the two calls below.
    """
    import inspect

    from delfin.agent.patch_targets import (UNKNOWABLE, targets,
                                            _targets_from_gnupatch,
                                            _targets_from_patch)

    # the mechanism: both readers are the shared function
    assert inspect.getsource(_targets_from_patch).count("_targets_from_file") == 1
    assert inspect.getsource(_targets_from_gnupatch).count("_targets_from_file") == 1

    p = tmp_path / "changes.diff"
    p.write_text("diff --git a/x/y.py b/x/y.py\n"
                 "--- a/x/y.py\n+++ b/x/y.py\n"
                 "@@ -1 +1 @@\n-old\n+new\n", encoding="utf-8")

    # a readable patch: `prefix` is None here, which is the common call
    assert targets(f"git apply {p}", cwd=str(tmp_path)) == [
        f"{tmp_path}/x/y.py"]
    # ... and the readable path is NOT reported UNKNOWABLE
    assert targets(f"git apply {p}", cwd=str(tmp_path)) is not UNKNOWABLE
    # an unreadable patch is UNKNOWABLE, not an exception
    assert targets(f"git apply {tmp_path}/missing.diff",
                   cwd=str(tmp_path)) is UNKNOWABLE
    # the prefix option still applies
    assert targets(f"git apply --directory=sub/dir {p}",
                   cwd=str(tmp_path)) == [f"{tmp_path}/sub/dir/x/y.py"]

