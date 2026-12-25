"""A shell comment, a here-document body or a word shlex cannot read hides
no command from the shell-text gates.

Three holes in the one scanner (``shell_words._scan_segments_ops``) and the
word reader on top of it, each measured on the base:

* a ``#`` comment: bash ends it at the newline and reads nothing inside it,
  but the scanner opened a quote there (``true # '``), took a backslash as an
  escaped newline (``true # \\``) or started a here-document (``true #
  <<EOF``), so the command on the NEXT line sat inside the comment's segment
  -- the batch gate allowed a here-document submit after it, and the
  read-only test called ``rm -rf x`` read-only;
* a segment shlex cannot read (``$'a\\'b'`` is one word to bash, an error to
  shlex) was dropped, so a delete in it was never seen;
* a policy that does not consume a here-document read the body's quotes, so
  ``$'a\\'b`` in a body swallowed the command after the terminator.
"""
from __future__ import annotations

import pytest

from delfin import hpc_io_check
from delfin.agent import irreversible as IR
from delfin.agent import readonly_pipeline, unrestorable
from delfin.agent.shell_words import (AUTO_ALLOW, GATE, READONLY, SHELL_ARGV,
                                      _scan_segments, _shell_segments_ops)

_SUBMIT = "sbatch <<EOF\n#!/bin/bash\necho hi\nEOF"


def _gate(cmd: str) -> str:
    return hpc_io_check.sbatch_gate(cmd, env={"HOME": "/home/x"})[0]


def test_a_here_document_submit_is_refused_on_its_own():
    # The baseline the bypasses below are measured against.
    assert _gate(_SUBMIT) == "refuse"


@pytest.mark.parametrize("comment", [
    "cat f # $'",        # an ANSI-C opener inside the comment
    "true # '",          # a single quote
    'true # "',          # a double quote
    "true # it's done",  # an apostrophe in prose
    "true # \\",         # a backslash before the newline
    "# it's",            # a comment as the first word of the line
    "true\t# '",          # after a tab
    "(true)#'",          # right after a `)`, a metacharacter
])
def test_a_comment_does_not_hide_the_submit_on_the_next_line(comment):
    assert _gate(comment + "\n" + _SUBMIT) == "refuse"


def test_a_here_document_inside_a_comment_swallows_no_line():
    # bash reads `<<EOF` in a comment as comment text: the submit runs.
    cmd = "true # <<EOF\nsbatch <<X\necho hi\nX\nEOF"
    assert _gate(cmd) == "refuse"


@pytest.mark.parametrize("policy", [GATE, AUTO_ALLOW, READONLY, SHELL_ARGV])
def test_every_policy_ends_a_comment_at_the_newline(policy):
    segments = [s.strip() for s in _scan_segments("ls # it's\nrm -rf x",
                                                  policy)]
    assert "rm -rf x" in segments


def test_the_read_only_test_sees_the_command_after_a_comment():
    assert readonly_pipeline.is_safe("ls # '\nrm -rf x") is False
    assert readonly_pipeline.is_safe("ls # it's a listing\ncat f") is True


def test_a_separator_inside_a_comment_still_splits():
    # bash would not run it, so the extra segment only makes a gate stricter
    # -- and the submit after it stays refused, as on the base.
    assert _gate("true # ; " + _SUBMIT) == "refuse"


@pytest.mark.parametrize("cmd, n", [
    ("echo a#b 'x;y'", 1),        # `#` inside a word is no comment
    ("echo ${#x} ; ls", 2),       # nor in a parameter length
    ("echo \"x\"#'y;z'", 1),      # nor right after a closing quote
    ("echo a\\ #'b;c'", 1),       # nor after an escaped blank
    ("echo \\ #'b;c'", 1),        # an escaped blank begins no word
    ("ls;#'x\ncat f", 3),         # but after `;` it is one
])
def test_only_a_hash_that_begins_a_word_starts_a_comment(cmd, n):
    assert len(_scan_segments(cmd, AUTO_ALLOW)) == n


@pytest.fixture
def big(tmp_path):
    (tmp_path / "big.dat").write_bytes(b"a" * (2 << 20))
    return tmp_path


def test_a_delete_in_a_segment_shlex_cannot_read_is_irreversible(big):
    cmd = "rm big.dat $'a\\'b'"
    assert IR.classify("bash", {"command": cmd}, cwd=big).level \
        == IR.IRREVERSIBLE


def test_the_unrestorable_reader_sees_an_unreadable_segment(big):
    found = unrestorable.destroyed("rm big.dat $'a\\'b'", big)
    assert [(v, p.name) for v, p, _ in found] == [("rm", "big.dat")]
    over = unrestorable.destroyed("echo x > big.dat $'a\\'b'", big)
    assert [(v, p.name) for v, p, _ in over] == [("overwrite", "big.dat")]


def test_a_quote_in_a_here_document_body_swallows_nothing():
    cmd = "cat <<EOF > out.txt\nbody $'a\\'b\nEOF\nrm -rf x"
    assert ("rm -rf x", "") in _shell_segments_ops(cmd)
    assert "rm -rf x" in _scan_segments(cmd, READONLY)


def test_an_unterminated_body_is_still_read_as_commands():
    # No terminator: the ordinary walk keeps reading it, the stricter way.
    segments = [s.strip() for s in _scan_segments("cat <<EOF\nrm -rf x",
                                                  READONLY)]
    assert "rm -rf x" in segments
