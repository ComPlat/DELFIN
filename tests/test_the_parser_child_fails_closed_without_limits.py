"""A parser child that cannot be limited is refused, not started unbounded.

The child's CPU and address-space limits are the control against a page or
PDF that demands minutes of CPU and gigabytes from a few kilobytes of input.
The base set them with ``_limit``, which swallowed every failure (``except
... : pass``) and ran the child anyway -- on a host without
``resource.prlimit`` the base parsed web bytes with no CPU or memory bound
at all, only the wall time.

wsearch2 item 1b (the #1262 review follow-up): where the limits cannot be
set, the parse is refused with a clear error. These tests drive the real
``pdf_text`` / ``html_text`` through the ``_spawn`` seam and say so -- the
recorder must show the child was killed UNFED (never given the body), and
the answer must be the refusal, never a parse.
"""
from __future__ import annotations

import sys
import types

import pytest

from delfin.agent import page_text as pt


class _Child:
    pid = 4242
    returncode = -9

    def __init__(self):
        self.fed: list[bytes] = []
        self.killed = False
        self.stdin = self.stdout = None

    def communicate(self, body=None, timeout=None):
        if body:
            self.fed.append(body)
        return (b"", b"")

    def kill(self):
        self.killed = True


@pytest.fixture
def child(monkeypatch):
    """A recorded child plus a resource module whose prlimit fails, so the
    real _read_in_child takes its no-limits branch on every machine. A dummy
    pypdf stands in so pdf_text reaches the spawn without the host's copy."""
    kid = _Child()
    monkeypatch.setattr(pt, "_spawn", lambda argv, **kw: kid)
    monkeypatch.setitem(sys.modules, "pypdf", types.ModuleType("pypdf"))
    monkeypatch.setitem(sys.modules, "trafilatura", types.ModuleType("trafilatura"))
    def failing_prlimit(*a):
        raise OSError("prlimit not permitted here")
    monkeypatch.setitem(sys.modules, "resource", types.SimpleNamespace(
        RLIMIT_CPU="cpu", RLIMIT_AS="as", prlimit=failing_prlimit))
    return kid


def test_pdf_text_refuses_when_the_limits_cannot_be_set(child):
    """Red on the base: ``_limit`` swallowed the OSError and parsed anyway.
    Here the child is killed unfed and the caller is told why."""
    text, error = pt.pdf_text(b"%PDF-1.4 junk")
    assert text == ""
    assert "limits could not be set" in error
    assert child.killed is True
    assert child.fed == [], "the unlimitable child was given the page anyway"


def test_html_text_refuses_when_the_limits_cannot_be_set(child):
    """Same refusal through the HTML path (the new tier must not be the one
    that slips an unbounded parse through)."""
    text, error = pt.html_text(b"<html><body><p>x</p></body></html>")
    assert text == ""
    assert "limits could not be set" in error
    assert child.killed is True
    assert child.fed == []


def test_main_text_falls_back_when_the_child_is_refused(child, monkeypatch):
    """The caller of the fetch path loses no answer: a refused child parse
    falls to the density reader, which is pure stdlib -- the refusal never
    turns a web_fetch into an error, and nothing unbounded parsed.

    A dummy module stands in for trafilatura so the real spawn path runs on
    every machine (the import check passes; the child then meets the
    failing prlimit the fixture installed)."""
    monkeypatch.setitem(sys.modules, "trafilatura", types.ModuleType("trafilatura"))
    body = ("<html><body><nav>Home Sign in</nav><p>" + "a" * 600 +
            "</p></body></html>").encode()
    out = pt.main_text(body)
    assert "aaaa" in out          # the stdlib tier answered
    assert child.killed is True   # and the limit-less child never parsed
    assert child.fed == []


def test_no_resource_module_at_all_is_a_refusal(child, monkeypatch):
    """ImportError is the same branch as OSError: no limits, no parse."""
    monkeypatch.setitem(sys.modules, "resource", None)
    text, error = pt.pdf_text(b"%PDF-1.4 junk")
    assert text == ""
    assert "limits could not be set" in error
    assert child.fed == []
