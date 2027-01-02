"""The credential shapes on a FOLDED view of the text.

The folded passes of :mod:`delfin.agent.output_guard`: a key with an
invisible character, a compatibility letter or a URL-encoded separator
inside it, matched on a view with those folded and redacted on the span of
the ORIGINAL text. Kept apart from the guard (which had grown past the
agent framework's module budget); the guard imports ``_FOLDED_SHAPES`` and
``folded_shape_hit`` from here, and the branch gate reads the latter
through the guard.
"""

from __future__ import annotations

import re

from delfin.agent.secret_shapes import (
    _AWS_ACCESS_KEY, _GITHUB_TOKEN, _GITLAB_TOKEN, _JWT, _PROVIDER_API_KEY,
    _SLACK_TOKEN,
)

# ---------------------------------------------------------------------------
# The shapes on a FOLDED view of the text
# ---------------------------------------------------------------------------
#
# A token with an invisible character inside it (U+200B, U+2060, U+FEFF and
# every other format character, category Cf, and the other default-ignorable
# characters: variation selectors, U+034F, the Hangul fillers), a soft
# hyphen (U+00AD, also Cf), written in fullwidth or other compatibility letters (``ｇｈｐ＿...``,
# which NFKC folds to ASCII) or with its ``_``/``-`` URL-encoded
# (``ghp%5F...``, ``sk%2Dant%2D...``) is read by a person, a terminal or a
# URL decoder as the key, and matched none of the shapes above: each of them
# stops at the first character outside its alphabet. These passes match the
# same shapes on a folded view -- format and other ignorable characters dropped, every other
# non-ASCII character in its NFKC form, ``%5F``/``%2D`` decoded where a
# token character sits next to them -- and redact the ORIGINAL span the
# match came from, so the rest of the text stays byte for byte as it was.
#
# Precision: a match is taken only when its span holds a folded character.
# A match the fold did not change is one the passes above already saw with
# the same rule, and declined, so the folded passes add no new kind of hit
# to text they leave unfolded. They run last and only replace characters
# outside every earlier marker (the shape alphabets hold no ``[``), so no
# earlier redaction is lost; a marker followed by a folded character and
# more of its kind's alphabet (the key went on behind an invisible
# character) takes that rest too, as ``_REST_OF_A_TOKEN`` does.
#
# Linear: one pass to fold (``str.translate`` over a memo of folded
# characters), one ``finditer`` per shape over the folded text, and a
# bisect per match to map it back.

#: What the fold touches: a run of non-ASCII characters, or one of the two
#: percent escapes of a token's separators.
_FOLD_UNIT = re.compile(r"[^\x00-\x7f]+|%(?:5[Ff]|2[Dd])")
_PERCENT_FOLD = {"5f": "_", "2d": "-"}
_FOLD_TOKEN_CHARS = frozenset(
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")


#: The rest of Unicode's Default_Ignorable_Code_Point outside category Cf,
#: as (first, last) code points: the combining grapheme joiner, the Hangul
#: fillers, the Khmer inherent vowels, the Mongolian free variation
#: selectors, the variation selectors and their supplement. Drawn by no
#: terminal, so dropped by the fold like a format character.
_IGNORABLE_NOT_CF = ((0x034F, 0x034F), (0x115F, 0x1160), (0x17B4, 0x17B5),
                     (0x180B, 0x180D), (0x180F, 0x180F), (0x3164, 0x3164),
                     (0xFE00, 0xFE0F), (0xFFA0, 0xFFA0), (0xE0100, 0xE01EF))


def _ignorable(cp: int) -> bool:
    return any(a <= cp <= b for a, b in _IGNORABLE_NOT_CF)


class _FoldedChar(dict):
    """character -> its fold ('' for a format character), memoised. Used as
    the table of ``str.translate``; bounded by what it is asked."""

    def __missing__(self, ch):
        import unicodedata
        c = ch if isinstance(ch, str) else chr(ch)
        folded = ("" if unicodedata.category(c) == "Cf" or _ignorable(ord(c))
                  else unicodedata.normalize("NFKC", c))
        if len(self) > 1 << 16:
            self.clear()
        self[ch] = folded
        return folded


_FOLDED_CHAR = _FoldedChar()


class _FoldWidth(dict):
    """character -> how many characters its fold has, as one digit (``"9"``
    for nine or more), memoised; the ``translate`` table that finds the runs
    folded at one width (fullwidth text: one for one; ligatures: two)."""

    def __missing__(self, ch):
        width = "0123456789"[min(len(_FOLDED_CHAR[ch]), 9)]
        if len(self) > 1 << 16:
            self.clear()
        self[ch] = width
        return width


_FOLD_WIDTH = _FoldWidth()
_FOLD_PIECE = re.compile(r"([1-8])\1*|9")


class _FoldView:
    """*text* folded, with a map from each folded character back to the
    original span it came from. Built by :func:`_fold_view`.

    A piece is ``[orig start, orig length, folded text or None, width]``:
    None keeps the original characters (width 1); a width ``w`` maps folded
    character ``k`` of the piece to original character ``k // w``; width 0
    maps every folded character of the piece to its whole original span (a
    percent escape, a character folded to nine or more)."""

    __slots__ = ("text", "folded", "_f", "_pieces")

    def __init__(self, text, pieces):
        self.text = text
        self._pieces = pieces
        self._f, parts, f = [], [], 0
        for o, olen, out, _width in pieces:
            piece = text[o:o + olen] if out is None else out
            self._f.append(f)
            parts.append(piece)
            f += len(piece)
        self.folded = "".join(parts)

    def _orig(self, i):
        """The original span of folded character *i*."""
        import bisect
        k = bisect.bisect_right(self._f, i) - 1
        o, olen, _out, width = self._pieces[k]
        if width:
            o += (i - self._f[k]) // width
            return o, o + 1
        return o, o + olen

    def span(self, a, b):
        """The original span of folded ``[a, b)`` and whether the fold
        changed anything in it (a dropped character inside it included)."""
        start, end = self._orig(a)[0], self._orig(b - 1)[1]
        return start, end, self.text[start:end] != self.folded[a:b]


_PERCENT_UNIT = re.compile(r"%(?:5[Ff]|2[Dd])")
_NON_ASCII_RUN = re.compile(r"[^\x00-\x7f]+")


def _folds_to_itself(text):
    """Whether every non-ASCII run of *text* is its own fold. The ASCII
    characters are their own fold by definition, so only the runs are looked
    up: one ``translate`` over the whole text cost a lookup per character."""
    table = _FOLDED_CHAR
    for run in _NON_ASCII_RUN.findall(text):
        if run.translate(table) != run:
            return False
    return True


def _fold_view(text):
    """The :class:`_FoldView` of *text*, or None when folding changes nothing
    -- the case for almost every text, decided by a ``translate`` of its
    non-ASCII runs and one search."""
    if not text:
        return None
    if text.isascii() or _folds_to_itself(text):
        if not _PERCENT_UNIT.search(text):
            return None
    pieces: list = []
    pos, last, changed = 0, "", False

    def keep(o, n):
        if n:
            p = pieces[-1] if pieces else None
            if p is not None and p[2] is None and p[0] + p[1] == o:
                p[1] += n
            else:
                pieces.append([o, n, None, 1])

    for m in _FOLD_UNIT.finditer(text):
        s, e = m.span()
        if pos < s:
            keep(pos, s - pos)
            last = text[s - 1]
        unit = m.group(0)
        pos = e
        if unit[0] == "%":
            if last in _FOLD_TOKEN_CHARS or text[e:e + 1] in _FOLD_TOKEN_CHARS:
                last = _PERCENT_FOLD[unit[1:].lower()]
                pieces.append([s, 3, last, 0])
                changed = True
            else:
                keep(s, 3)
                last = "%"
            continue
        out = unit.translate(_FOLDED_CHAR)
        if out == unit:
            keep(s, e - s)
            last = unit[-1]
            continue
        changed = True
        # A run folded at one width is one piece (fullwidth text: one for
        # one, the common case); a character folded to nine or more is a
        # piece of its own, and a dropped one is no piece at all: ``span``
        # still covers it.
        for run in _FOLD_PIECE.finditer(unit.translate(_FOLD_WIDTH)):
            a, b = run.span()
            width = int(run.group(0)[0]) % 9
            pieces.append([s + a, b - a, unit[a:b].translate(_FOLDED_CHAR), width])
        if out:
            last = out[-1]
    keep(pos, len(text) - pos)
    return _FoldView(text, pieces) if changed else None


#: The last text folded and its view: the folded passes run one after the
#: other over the same text object, and a pass that takes nothing returns
#: that object, so the next one need not fold it again. One entry, replaced
#: whole (a tuple), so a reader never sees a view of another text.
_LAST_FOLD: tuple = (None, None)


def _cached_fold_view(text):
    global _LAST_FOLD
    last_text, view = _LAST_FOLD
    if last_text is text:
        return view
    view = _fold_view(text)
    _LAST_FOLD = (text, view)
    return view


class _SpanMatch:
    """What :func:`_redact`'s replacement reads of a match, for a span of
    the ORIGINAL text that a folded match came from."""

    __slots__ = ("_text", "_s", "_e")

    def __init__(self, text, s, e):
        self._text, self._s, self._e = text, s, e

    def group(self, n=0):
        return self._text[self._s:self._e]

    def span(self, n=0):
        return self._s, self._e

    def start(self, n=0):
        return self._s


class _FoldedShape:
    """One shape matched on the folded view; its ``sub`` replaces ORIGINAL
    spans, so it stands in ``_SECRET_CHECKS`` where a pattern stands."""

    def __init__(self, shape: re.Pattern, kind: str, rest: str = ""):
        self.shape = shape
        self.kind = kind
        self.pattern = shape.pattern
        # The rest of a key an earlier pass cut at a folded character.
        self.rest = (re.compile(re.escape(f"[redacted:{kind}]") + rest + "+")
                     if rest else None)

    def spans(self, text: str) -> list:
        """The original spans this shape takes from *text*, merged, in order."""
        view = _cached_fold_view(text)
        if view is None:
            return []
        found = []
        for rx in (self.rest, self.shape):
            if rx is None:
                continue
            for m in rx.finditer(view.folded):
                s, e, folded = view.span(*m.span())
                if folded:
                    found.append([s, e])
        found.sort()
        merged: list = []
        for s, e in found:
            if merged and s < merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        return merged

    def sub(self, repl, text: str) -> str:
        spans = self.spans(text)
        if not spans:
            return text
        out, pos = [], 0
        for s, e in spans:
            out.append(text[pos:s])
            out.append(repl(_SpanMatch(text, s, e)))
            pos = e
        out.append(text[pos:])
        return "".join(out)


def folded_shape_hit(text: str, patterns) -> int:
    """The index of the first of *patterns* that matches *text* only once it
    is folded (a match whose span holds a folded character), or -1.

    For a caller that REFUSES on a shape (``swarm.land._shape_kind``): the
    same fold as the redaction's folded passes, so the two cannot disagree
    about what an invisible character, a fullwidth letter or an encoded
    separator inside a key is.
    """
    view = _cached_fold_view(text)
    if view is None:
        return -1
    for i, pattern in enumerate(patterns):
        for m in pattern.finditer(view.folded):
            if view.span(*m.span())[2]:
                return i
    return -1


#: The folded passes, in the order of the in-a-word shapes above, each with
#: the alphabet of the rest a cut key may have behind its marker.
_FOLDED_SHAPES = (
    _FoldedShape(_AWS_ACCESS_KEY, "aws-access-key"),
    _FoldedShape(_GITHUB_TOKEN, "github-token", "[A-Za-z0-9_]"),
    _FoldedShape(_SLACK_TOKEN, "slack-token", r"[A-Za-z0-9\-]"),
    _FoldedShape(_PROVIDER_API_KEY, "provider-api-key", r"[A-Za-z0-9_\-]"),
    _FoldedShape(_GITLAB_TOKEN, "gitlab-token", r"[A-Za-z0-9_\-]"),
    _FoldedShape(_JWT, "jwt", r"[A-Za-z0-9_.\-]"),
)
