"""The spread-out-secret search of the branch cage's forwarder.

Split out of :mod:`delfin.agent.swarm.branch_cage` (its module budget) and
used there alone, as ``branch_cage._Spread``: a response that carries an
injected credential back is not relayed, and this finds a value spread
with separators across the relayed stream.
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
