"""A local documentation hit names a relative file, and an anchor is an id.

Two leaks measured 2026-12-06 on main:

* ``local_docs_search`` returned ``file:///home/<account>/.../docs/
  USER_MANUAL.md#resource-settings``. The hit is handed to the MODEL as a tool
  result, so every DELFIN question about its own documentation published the
  home directory and the account name of whoever ran it. A path relative to
  the checkout says the same thing to a person and to ``read_file``, and names
  nobody.

* ``_section_start`` looked for the literal ``id="{frag}"``, which is also the
  tail of ``data-id="{frag}"``. On a page that repeats a slug on a wrapper
  element -- just-the-docs and Sphinx pages do -- the section was cut at the
  WRAPPER, so ``web_fetch`` of a section link returned the page above the
  section the link named.

RED on the base: the first test fails on the absolute path, the second on the
``data-id`` decoy. Both are green after.
"""

from __future__ import annotations

import os
import pickle
import re
import signal
import tempfile
import time

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w


# -- 1. a local hit publishes no home directory and no account name -----------

def test_a_local_hit_names_a_path_relative_to_the_checkout():
    """RED on the base: the URL began ``file:///home/<account>/``."""
    finished, hits = _bounded(5, ss.local_docs_search,
                               "CONTROL key for the number of cores")
    assert finished, _HANG
    assert hits, "the local checkout documents this"
    for hit in hits:
        url = str(hit["url"])
        assert not url.startswith("file://"), url
        assert "/home/" not in url and "~" not in url, url
        assert url.startswith("docs:delfin/"), url


#: What a bounded call reports when the product loops: a RED with its reason.
_HANG = ("the product call did not return within its deadline: it reaches "
         "_section_start, which loops for ever with the attribute boundary "
         "negated, and a run that never returns reports no verdict at all")


def _bounded(seconds: float, call, *args, **kwargs):
    """``(finished, value)`` for a product call that may never return.

    The land stage's mutation gate negates the attribute boundary at
    ``web_tools.py:637``. Negated, the ``while`` there is true whenever the
    needle is ABSENT (``at`` is ``-1``, and ``find(needle, 0)`` returns ``-1``),
    so ``_section_start`` loops for ever on a page that does not carry the
    anchor -- and every product call that reaches it, ``local_docs_search`` and
    ``_from_section`` included, then loops with it. A run that loops for ever is
    not a run that fails a test: it takes the whole gate's budget, and the gate
    reports NO VERDICT instead of a killed mutant.

    So the call runs in a forked child with a deadline and is KILLED when the
    deadline passes -- a thread was the first attempt and a spinning thread
    keeps the interpreter's lock, so every later test in the file crawled. The
    value comes back through a temporary file, never through a queue, because a
    ``get()`` on a queue whose writer was killed is itself a wait with no
    deadline. A loop therefore becomes a recorded RED with its reason, which is
    what a test has to be able to report. Nothing here depends on what the host
    has installed.
    """
    handle, path = tempfile.mkstemp(prefix="delfin-bounded-")
    os.close(handle)

    def run() -> None:
        try:
            with open(path, "wb") as out:
                pickle.dump((True, call(*args, **kwargs)), out)
        except BaseException as exc:              # a raised error is not a hang
            with open(path, "wb") as out:
                pickle.dump((False, repr(exc)), out)

    child = os.fork()
    if child == 0:                                # pragma: no cover - child
        try:
            run()
        finally:
            os._exit(0)
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        done, _status = os.waitpid(child, os.WNOHANG)
        if done == child:
            break
        time.sleep(0.01)
    else:
        os.kill(child, signal.SIGKILL)
        os.waitpid(child, 0)
        os.unlink(path)
        return False, None
    try:
        with open(path, "rb") as got:
            answer = pickle.load(got)
    except (OSError, EOFError, pickle.UnpicklingError):
        return False, None
    finally:
        try:
            os.unlink(path)
        except OSError:
            pass
    return answer


def _section_start_within(page: str, frag: str, seconds: float = 2.0):
    """``_section_start``'s answer, or ``None`` if it never returns."""
    finished, value = _bounded(seconds, w._section_start, page, frag)
    return value if finished else None


def test_an_absent_anchor_returns_instead_of_looping_for_ever():
    """An ordinary page with no such anchor must come back ``-1``, not hang.

    Failing input: the needle absent from the page at all -- here a page whose
    only ``keyword-list`` sits inside ``data-id=``, so there is no real
    attribute and no match to walk to. The boundary must reject that and stop.

    RED on the base for a different reason than the others: the base returns
    the decoy's offset (a wrong section, not a loop). RED under the mutation of
    ``web_tools.py:637`` because it never returns. Both are failures; only one
    of them lets the run continue.
    """
    page = "<p>Preface</p><div data-id='keyword-list'>DECOY</div><p>end</p>"
    answer = _section_start_within(page, "keyword-list")
    assert answer is not None, (
        "_section_start did not return within 10 s: with the attribute boundary "
        "negated its `while` runs for ever when the anchor is absent, and a run "
        "that never returns reports no verdict at all")
    assert answer == -1, f"the decoy stood in for the anchor at {answer}"


def test_no_local_hit_carries_the_checkout_path_anywhere():
    """The whole hit -- title and snippet as well -- is what the model reads."""
    root = ss._repo_root()
    assert root, "these tests run from a checkout"
    finished, hits = _bounded(5, ss.local_docs_search, "OCCUPIER CONTROL key", 5)
    assert finished, _HANG
    assert hits, "the local checkout documents this"
    joined = " ".join(f"{h.get('title')} {h.get('url')} {h.get('snippet')}"
                      for h in hits)
    assert root not in joined, joined
    assert "/home/" not in joined, joined


def test_a_local_hit_still_names_the_file_and_the_heading():
    """Relative, but not less useful: the file and the section anchor stay, so
    the model can still cite and read the right place."""
    finished, hits = _bounded(5, ss.local_docs_search,
                               "CONTROL key for the number of cores")
    assert finished, _HANG
    assert hits
    url = str(hits[0]["url"])
    assert re.match(r"^docs:delfin/[A-Za-z_]+\.md#[-a-z0-9]+$", url), url


# -- 2. an id attribute is matched as an attribute, not as a suffix -----------

_DECOY_PAGE = (
    "<html><body>"
    "<div data-id='keyword-list'>DECOY decoyword</div>"
    "<h2 id='keyword-list'>Keyword list</h2><p>nroots maxdim</p>"
    "</body></html>"
)


def test_a_data_id_does_not_stand_in_for_the_id():
    """RED on the base: the cut landed on the ``data-id`` div, so the text
    began with the decoy instead of the section the link names."""
    finished, got = _bounded(5, w._from_section, _DECOY_PAGE.encode(), "keyword-list")
    assert finished, _HANG
    text, found = got
    assert found is True
    body = text.decode()
    assert "nroots" in body, body
    assert "DECOY" not in body, body


def test_the_section_starts_at_the_real_heading():
    """``_section_start`` is the decision; the cut above is its consequence."""
    at = _section_start_within(_DECOY_PAGE, "keyword-list")
    assert at is not None, "_section_start did not return within its 2 s deadline"
    assert at != -1
    assert _DECOY_PAGE[at:].startswith("id='keyword-list'"), _DECOY_PAGE[at:at + 40]


@pytest.mark.parametrize("attribute, matched", [
    ("id='keyword-list'", True),                    # the attribute itself
    ("class='x' id='keyword-list'", True),          # a later attribute
    ("data-id='keyword-list'", False),              # a decoy, same slug
    ("my-id='keyword-list'", False),                # another attribute ending in id
    ("data-name='keyword-list'", False),            # the name= form likewise
])
def test_the_anchor_boundary_is_an_attribute_boundary(attribute, matched):
    """Each page carries exactly one attribute, so the answer is about the
    boundary and not about which of two attributes comes first."""
    page = f"<h2 {attribute}>Keyword list</h2>"
    at = _section_start_within(page, "keyword-list")
    assert at is not None, "_section_start did not return within its 2 s deadline"
    assert (at != -1) is matched, page


def test_a_decoy_before_the_real_id_does_not_hide_it():
    """The case that a plain ``find`` cannot see: a decoy attribute comes
    first, and the real anchor is further down the page."""
    page = ("<div data-id='keyword-list'>DECOY</div>"
            "<h2 id='keyword-list'>Keyword list</h2>")
    at = _section_start_within(page, "keyword-list")
    assert at is not None, "_section_start did not return within its 2 s deadline"
    assert at != -1
    assert page[at:].startswith("id='keyword-list'"), page[at:at + 40]


def test_a_leading_slug_still_finds_its_section():
    """The boundary must not break the anchors that worked: a plain id, a
    hyphenated slug, a dotted id, and an id on a <section> element."""
    page = ("<html><body><p>Preface</p>"
            "<section id='tddft-and-related-methods'><h2>TDDFT</h2></section>"
            "<h2 id='sec.2'>Dotted</h2><p>ghost</p>"
            "<h2 id='id57'>x57</h2><p>triplets</p></body></html>")
    for frag in ("tddft-and-related-methods", "sec.2", "id57"):
        at = _section_start_within(page, frag)
        assert at is not None, f"_section_start did not return within 10 s on {frag}"
        assert at != -1, frag
