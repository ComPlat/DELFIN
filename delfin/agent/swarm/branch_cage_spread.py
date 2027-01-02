"""The spread-out-secret search of the branch cage's forwarder.

Split out of :mod:`delfin.agent.swarm.branch_cage` (its module budget) and
used there alone, as ``branch_cage._Spread``: a response that carries an
injected credential back is not relayed, and this finds a value spread
with separators across the relayed stream. The forwarder's two readings of
a compressed body (``_compressed_start``, ``_RawInflate``) moved here from
the same module for the same budget, unchanged.
"""
from __future__ import annotations

from typing import Sequence

from delfin.agent.output_guard import SEPARATOR_CHARS


class Spread:
    """The spellings of a value, sought in the whole stream relayed so far
    with every separator ``realrun.secret_in`` tolerates taken out
    (whitespace, ``-_.,/:``, NUL, ``\\n \\r \\t`` and the invisible
    U+200B-U+200D, U+FEFF, U+00AD), case ignored. A value
    spread with separator runs wider than the held-back window is in no
    window; here it is found before its last character goes out. Keeps
    only a tail of the stripped stream: the longest spelling and a margin."""

    # The scrub's own set (``output_guard.SEPARATOR_CHARS``), not a copy of
    # it: the stream strip and the scrub's fold must drop the same
    # characters, or a spelling one of them finds is invisible to the other.
    _DROPPED = SEPARATOR_CHARS

    def __init__(self, spellings: Sequence[str]) -> None:
        import codecs
        self._decoder = codecs.getincrementaldecoder("utf-8")
        self.targets = [t for t in {self._strip(s.lower(), False)[0] for s in spellings} if t]
        self._width = max((len(t) for t in self.targets), default=0) + 64
        self._tail = ""
        self._rest = b""
        self._escape = False

    @classmethod
    def _strip(cls, text: str, escape: bool) -> tuple[str, bool]:
        """``(text without separators, whether it ends in a lone \\)``;
        ``escape``: the text before it ended in one."""
        out = []
        i = 0
        if escape and text:
            if text[0] in "nrt":
                i = 1
            else:
                out.append("\\")
        escape = False
        while i < len(text):
            c = text[i]
            if c == "\\":
                if i + 1 == len(text):
                    escape = True
                elif text[i + 1] in "nrt":
                    i += 1
                else:
                    out.append(c)
            elif not (c.isspace() or c in cls._DROPPED):
                out.append(c)
            i += 1
        return "".join(out), escape

    def _text(self, data: bytes, final: bool) -> tuple[str, bytes]:
        dec = self._decoder("replace")
        text = dec.decode(self._rest + data, final)
        return text, (b"" if final else dec.getstate()[0])

    def seen(self, pending: bytes) -> bool:
        """Whether a spelling is whole in what was relayed plus ``pending``."""
        if not self.targets:
            return False
        stripped = self._strip(self._text(pending, True)[0], self._escape)[0]
        hay = (self._tail + stripped).lower()
        return any(t in hay for t in self.targets)

    def relayed(self, sent: bytes) -> None:
        """``sent`` went out: it joins the stripped tail."""
        if not self.targets:
            return
        text, self._rest = self._text(sent, False)
        stripped, self._escape = self._strip(text, self._escape)
        self._tail = (self._tail + stripped.lower())[-self._width:]


def _compressed_start(data: bytes) -> bool:
    """Whether ``data`` begins the way a gzip or a zlib stream does: such a
    body is compressed whatever its ``Content-Encoding`` says, and no scan
    reads through it."""
    return data[:2] == b"\x1f\x8b" or (
        data[:1] == b"\x78" and data[1:2] in (b"\x01", b"\x5e", b"\x9c", b"\xda"))


class _RawInflate:
    """A body read as a raw deflate stream as it arrives -- the compression
    with no header and no first bytes to know it by -- so that what it
    inflates to is scanned like the body. Text that is not deflate fails
    within its first bytes (measured: 4 to 17 on JSON and event-stream
    text) and is read no further; ``over`` once the inflated size passes
    ``limit``."""

    _PIECE = 64

    def __init__(self, limit: int) -> None:
        import zlib
        self._d = zlib.decompressobj(-15)
        self.live = True
        self.over = False
        self.size = 0
        self.limit = limit

    def feed(self, data: bytes) -> bytes:
        import zlib
        out = []
        while self.live and data:
            # In pieces: zlib raises at the first bad byte and drops what
            # that one call inflated, so one piece is all an error can hide.
            piece, data = data[:self._PIECE], data[self._PIECE:]
            try:
                got = self._d.decompress(piece)
            except zlib.error:
                self.live = False
                break
            self.size += len(got)
            out.append(got)
            if self.size > self.limit:
                self.over, self.live = True, False
                break
            if self._d.eof:
                # A second stream may follow the first.
                data = self._d.unused_data + data
                self._d = zlib.decompressobj(-15)
        return b"".join(out)
