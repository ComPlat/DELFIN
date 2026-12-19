"""Boundaries of the article reader and the passage splitter, on the edge.

Each case sits exactly on a threshold of the new code and fails when the
comparison is moved by one (``>=`` to ``>``, ``<`` to ``<=``, ``>`` to
``>=``) -- the mutation gate measures those, and a threshold nobody tests is
a decision nobody made on purpose.

* ``html_text`` reports a child stopped by a limit as too expensive, and an
  answer with no text row as the child's own error (or "answered nothing").
* ``density_text`` keeps a paragraph of exactly the minimum length, keeps the
  total of exactly the minimum kept length, keeps one short heading between
  two paragraphs, and stops at three short lines in a row.
* ``split_passages`` packs two chunks whose packed length is exactly the cap
  into ONE passage, and a passage that starts at position 0 keeps position 0
  after a second chunk is packed into it.

The modules import inside the tests: on the base tree ``page_text`` has no
``html_text`` / ``density_text`` and ``web_passages`` does not exist, so a
module-level import would turn the file into a collection error (pytest exit
4) instead of a red test.
"""
from __future__ import annotations

import json
import sys

import pytest


class _Child:
    """A recorded parser child that already answered (its stdout is the rows)."""

    stdin = None
    stdout = None
    pid = 4242

    def __init__(self, rows: list[dict], returncode: int = 0):
        self._out = b"".join(json.dumps(r).encode() + b"\n" for r in rows)
        self.returncode = returncode
        self.fed: list[bytes] = []
        self.killed = False

    def communicate(self, body=None, timeout=None):
        if body:
            self.fed.append(body)
        return (self._out, b"")

    def kill(self):
        self.killed = True


@pytest.fixture
def child(monkeypatch):
    """A trafilatura module stands in, the child answers what a test asks."""
    from delfin.agent import page_text as pt

    monkeypatch.setitem(sys.modules, "trafilatura", object())
    made: dict = {}

    def install(rows, returncode=0):
        made["kid"] = _Child(rows, returncode)
        monkeypatch.setattr(pt, "_spawn", lambda argv, **kw: made["kid"])
        monkeypatch.setattr(pt, "_limits_set", lambda *a: True)
        return made["kid"]

    return install


def test_a_child_stopped_by_a_limit_is_reported_as_too_expensive(child):
    from delfin.agent import page_text as pt

    kid = child([{"text": "partial article"}], returncode=1)
    text, error = pt.html_text(b"<html><body><p>x</p></body></html>")
    assert text == "", text
    assert "too expensive to parse" in error, error
    assert kid.fed == [b"<html><body><p>x</p></body></html>"]


def test_an_answer_with_an_error_row_reports_that_error(child):
    from delfin.agent import page_text as pt

    child([{"error": "ParserError"}], returncode=0)
    text, error = pt.html_text(b"<html><body><p>x</p></body></html>")
    assert text == "", text
    assert error == "ParserError", error


def test_an_answer_with_no_text_and_no_error_says_nothing_was_answered(child):
    from delfin.agent import page_text as pt

    child([], returncode=0)
    text, error = pt.html_text(b"<html><body><p>x</p></body></html>")
    assert text == "", text
    assert "answered nothing" in error, error


def test_a_paragraph_of_exactly_the_minimum_length_is_kept():
    from delfin.agent import page_text as pt

    line = "a" * pt._DENSITY_MIN_PARA
    body = ("<html><body>" + "".join(f"<p>{line}</p>" for _ in range(5))
            + "</body></html>").encode()
    out = pt.density_text(body)
    assert out, "the paragraph exactly at the minimum was dropped"
    assert line in out


def test_a_total_of_exactly_the_minimum_kept_length_is_an_article():
    from delfin.agent import page_text as pt

    # 120 + 120 + 130 + 130 = 500 == _DENSITY_MIN_KEEP exactly.
    sizes = [120, 120, 130, 130]
    assert sum(sizes) == pt._DENSITY_MIN_KEEP
    body = ("<html><body>"
            + "".join(f"<p>{'x' * n}</p>" for n in sizes)
            + "</body></html>").encode()
    out = pt.density_text(body)
    assert out, "the article exactly at the kept minimum was dropped"
    assert out.count("\n\n") == len(sizes) - 1


def test_a_heading_between_paragraphs_does_not_end_the_article():
    from delfin.agent import page_text as pt

    first = "A" * 300
    heading = "Methods"
    second = "B" * 300
    body = (f"<html><body><p>{first}</p><h2>{heading}</h2>"
            f"<p>{second}</p></body></html>").encode()
    out = pt.density_text(body)
    # One short heading line is a run of one, not three: the article goes on.
    assert first in out and second in out, out[:200]


def test_three_short_lines_in_a_row_end_the_article_and_two_do_not():
    from delfin.agent import page_text as pt

    first = "A" * 600  # >= _DENSITY_MIN_KEEP alone, so the break result is kept
    tail = "C" * 300
    stop = ("<html><body><p>" + first + "</p><p>one</p><p>two</p>"
            "<p>three</p><p>" + tail + "</p></body></html>").encode()
    out = pt.density_text(stop)
    assert first in out, out[:200]
    assert tail not in out, "a paragraph after three short lines survived"

    keep = ("<html><body><p>" + first + "</p><p>one</p><p>two</p>"
            "<p>" + tail + "</p></body></html>").encode()
    out2 = pt.density_text(keep)
    assert first in out2 and tail in out2, out2[:200]


def test_two_chunks_at_exactly_the_cap_pack_into_one_passage():
    from delfin.agent import web_passages as P

    # 9 + newline + 10 = 20 == max_chars: still one passage, not two.
    text = "a" * 9 + "\n\n" + "b" * 10
    passages = P.split_passages(text, max_chars=20)
    assert len(passages) == 1, passages
    assert passages[0][0] == 0
    assert passages[0][1].startswith("a" * 9) and passages[0][1].endswith("b" * 10)


def test_a_passage_starting_at_zero_keeps_its_zero_position_after_packing():
    from delfin.agent import web_passages as P

    text = "title line\n\nsecond chunk of the same passage"
    passages = P.split_passages(text, max_chars=200)
    assert len(passages) == 1, passages
    assert passages[0][0] == 0, passages
    assert "title line" in passages[0][1] and "second chunk" in passages[0][1]
