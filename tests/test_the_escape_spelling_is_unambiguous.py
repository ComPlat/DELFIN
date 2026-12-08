"""A command's spelling is unambiguous, and nothing invisible passes.

``visible_escapes`` escaped every character that is not visibly itself --
but not the backslash of an escape spelling, not a character above the
BMP, and not the invisible characters that ``isprintable()`` passes:

* ``a\\t`` (two characters: backslash, ``t``) and ``a<TAB>`` both rendered
  as ``a\\t`` -- the spelling of one reads as the spelling of the other;
* U+1F9D1 (astral) is ``isprintable()`` and was shown raw, and its escape
  would have been ``\\u1f9d1`` -- a ``\\u`` spelling with five digits is
  not an escape a person can read back; ``\\U0001xxxx`` is the spelling
  that round-trips;
* U+3164 (HANGUL FILLER), U+115F (HANGUL CHOSEONG FILLER), U+2800
  (BRAILLE PATTERN BLANK) and U+0301 (COMBINING ACUTE) are ``Lo``/``So``/
  ``Mn`` -- ``isprintable()`` says True -- so they passed the filter and
  were shown raw: occupy no width, steer what is read.
"""

from __future__ import annotations

import pytest

from delfin.agent import repl_render as rr


def test_a_literal_backslash_t_reads_different_from_a_tab():
    """The spelling of an escape must not read as the escape itself."""
    literal = rr.visible_escapes("a\\tb")     # backslash, 't'
    real = rr.visible_escapes("a\tb")         # one TAB
    assert literal != real, (literal, real)
    assert literal == "a\\\\tb", literal       # the backslash is its own escape


def test_a_character_above_the_bmp_is_shown_as_its_U_spelling():
    """U+E0001 (BEGINNING OF TEXT, Cf) is invisible and astral: its escape
    is ``\\U000e0001`` -- ``\\u000e0001`` would be a ``\\u`` spelling with
    eight digits, which no one reads back. A visible astral character
    (an emoji) is shown as itself: ``isprintable()`` is True and it is
    visible, so the escape never reaches it."""
    shown = rr.visible_escapes("x\u0001y")
    assert "U" not in shown or shown == "x\\u0001y", shown  # control shape
    emoji = rr.visible_escapes("x\U0001f9d1y")
    assert emoji == "x\U0001f9d1y", emoji           # visible: shown raw
    invisible_astral = chr(0xE0001)
    shown = rr.visible_escapes("x" + invisible_astral + "y")
    assert shown == "x\\U000e0001y", shown


def test_hangul_choseong_filler_is_escaped():
    shown = rr.visible_escapes("a\u115fb")
    assert shown == "a\\u115Fb", shown  # table spelling, as the base writes it


def test_a_combining_mark_is_escaped():
    shown = rr.visible_escapes("a\u0301b")
    assert shown == "a\\u0301b", shown


def test_every_combining_mark_is_escaped():
    """The Mn branch, not a per-code entry: every combining mark escapes."""
    for cp in (0x0301, 0x0327, 0x0345):
        shown = rr.visible_escapes("a" + chr(cp) + "b")
        assert f"\\u{cp:04x}" in shown, (hex(cp), shown)


def test_the_false_isprintable_claim_is_gone():
    """The comment over ``_INVISIBLE`` claimed U+202E reports True from
    ``str.isprintable()`` -- measured on every one of the 18 entries, that
    is False, and the comment's example was the claim's own refutation:
    the character is escaped precisely because ``isprintable()`` says
    False. The comment now says what a measurement says.

    The anchor is ``"reports True"``, not the whole clause. The base wraps
    the sentence across two comment lines (``U+202E reports True -- so
    they are`` / ``named``), so the longer needle matched neither tree and
    the assertion could not fail. Measured: 1 occurrence on the base, 0 on
    the branch.
    """
    import inspect
    source = inspect.getsource(rr)
    assert "reports True" not in source, (
        "the false isprintable() claim is still in repl_render.py")


def test_the_U_spelling_is_used_exactly_above_the_bmp():
    """The boundary of ``code > 0xFFFF``, both sides.

    U+FFFF is the last BMP code point (Cn, not printable) and U+1D173 the
    first non-printable one above it (Cf, MUSICAL SYMBOL BEGIN BEAM) -- a
    printable astral character such as U+10000 never reaches this branch,
    because ``isprintable()`` shows it raw. An invisible one at each side is
    escaped with its own spelling: ``\\u`` with four hex digits below the
    boundary, ``\\U`` with eight above. The land duty's ``swap_operator``
    mutant at that line survived because no test sat on the boundary, so an
    off-by-one would have shipped a five-digit ``\\u`` spelling that does
    not read back.
    """
    below = rr.visible_escapes("x" + chr(0xFFFF) + "y")
    above = rr.visible_escapes("x" + chr(0x1D173) + "y")
    assert below == "x\\uffffy", below
    assert above == "x\\U0001d173y", above


@pytest.mark.parametrize("code", [0x1160, 0xFFA0, 0x20DD, 0x0488])
def test_a_blank_filler_or_enclosing_mark_is_escaped(code):
    """``isprintable()`` passes each of these and each shows as blank or
    draws over its neighbour: HANGUL JUNGSEONG FILLER, HALFWIDTH HANGUL
    FILLER, and the enclosing marks (category Me) U+20DD and U+0488."""
    shown = rr.visible_escapes("a" + chr(code) + "b")
    assert chr(code) not in shown, hex(code)
    assert shown.lower() == f"a\\u{code:04x}b", shown
