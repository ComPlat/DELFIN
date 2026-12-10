"""Claim scoping and hedges: which words excuse which claim.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

from . import german as _german
from functools import lru_cache
import bisect
import re


# ---------------------------------------------------------------------------
# Claim scoping — a disarm excuses the claim it stands next to, nothing else
# ---------------------------------------------------------------------------
#
# Every exemption in this module (a hedge, a question, a conditional, a
# negation) has to be LOCAL to the claim it excuses. Scoped to the line, a
# markdown paragraph is one line, so one adverb three sentences later
# silenced a confident number at the top of it. Measured on the shipped
# code: "The S1 energy is 2.31 eV. The geometry is around the minimum."
# was not flagged, and nothing about the energy had changed.
#
# The boundary is deliberately CONSERVATIVE — it splits only where the next
# sentence unmistakably begins, so an abbreviation ("ca. 2.31 eV"), a file
# name ("app.py läuft"), a decimal and a version string never separate a
# disarm from the claim it belongs to. Erring here costs a missed flag, and
# the opposite error costs a correct answer being caveated, which is the
# one this project has been bitten by twice.
#
# There is deliberately NO "terminator at end of text" alternative: the
# backward scan runs over a bounded region, and inside one a `$` anchors to
# the region's end, so every abbreviation immediately left of the claim
# read as a sentence end. "Der Wert liegt bei ca. 2.31 eV" then split right
# between the hedge and the number it hedges. A missing boundary at the end
# of the text costs nothing — the window already stops there.
_CLAIM_SENT_BOUND_RE = re.compile(
    r"[.!?]+(?=\s+[\"'“(\[]?[A-ZÄÖÜ])"   # ". Next" / ". „Next"
    r"|\n"                                 # a line break always separates
)


# Clause boundary INSIDE a sentence. Used where the order matters: a
# subordinate clause that follows a claim does not retract it.
_CLAUSE_BOUND_RE = re.compile(r"[,;:]|\s[-–—]\s")


@lru_cache(maxsize=8)
def _sentence_bounds(text: str) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """(starts, ends) of every sentence boundary in ``text``.

    Computed once per answer and reused by every claim in it. The scanners
    ask for a sentence per match, and a long answer has thousands of
    matches — rescanning the text around each of them cost 15 s on 100 kB.
    Python caches a string's hash after the first use, so the lookup here
    is a dict probe plus an identity check.
    """
    found = [(m.start(), m.end()) for m in _CLAIM_SENT_BOUND_RE.finditer(text)]
    return tuple(s for s, _ in found), tuple(e for _, e in found)


def _claim_sentence_span(text: str, start: int, end: int) -> tuple[int, int]:
    """Span of the sentence containing ``text[start:end]``."""
    starts, ends = _sentence_bounds(text)
    i = bisect.bisect_right(ends, start) - 1
    lo = ends[i] if i >= 0 else 0
    j = bisect.bisect_left(starts, end)
    return lo, (starts[j] if j < len(starts) else len(text))


def _claim_scope_with_lead_in(text: str, start: int, end: int) -> str:
    """The claim's sentence plus the one BEFORE it.

    Some disclosures are written as a lead-in — "Die Spalte ist mehrdeutig
    — welche Lesart gilt? Summe wäre 25.136 EUR." — and that order is the
    honest one. A disclosure that follows the figure is not: it is the
    note that gets left behind when somebody copies the number out, which
    is the failure the guard exists for. So the window reaches backwards
    only.
    """
    lo, hi = _claim_sentence_span(text, start, end)
    if lo > 0:
        pos = max(lo - 1, 0)
        lo = _claim_sentence_span(text, pos, pos)[0]
    return text[lo:hi]


def _clause_index(sentence: str, pos: int) -> int:
    """How many clause boundaries precede ``pos`` inside ``sentence``."""
    return sum(1 for _ in _CLAUSE_BOUND_RE.finditer(sentence, 0, max(pos, 0)))


def _governs(sentence: str, rx: "re.Pattern[str]", pos: int) -> bool:
    """True when ``rx`` matches in the clause holding ``pos`` or in one that
    PRECEDES it.

    Order carries meaning: "Wenn Python 3.11 installiert ist, läuft das
    Skript" states a condition, while "Das Skript läuft jetzt fehlerfrei,
    wenn Python 3.11 installiert ist" asserts the present state and then
    names a precondition. Both contain the same word; only the first is a
    non-assertion. A whole-sentence search could not tell them apart.
    """
    here = _clause_index(sentence, pos)
    for m in rx.finditer(sentence):
        if _clause_index(sentence, m.start()) <= here:
            return True
    return False


# ---------------------------------------------------------------------------
# Hedge detection — explicitly uncertain claims are never enforcement targets
# ---------------------------------------------------------------------------
#
# Every claim scanner below (and the quantity scanner above) skips claims
# whose containing SENTENCE carries an explicit uncertainty marker:
# enforcement exists to stop CONFIDENT fabrication, and an answer that says
# it is guessing has already disclosed its grounding status.

# THE SAME list the office figure guard uses — see delfin/agent/german.py.
# They used to be two, and the German half here was adverbs only while the
# English half had a full first-person vocabulary ("i think", "from
# memory", "iirc"). Measured on the shipped list, none of these was a
# hedge:
#
#     Die Summe liegt bei rund 45.000 EUR.
#     Ich schätze die Summe auf 45.000 EUR.
#     Ich glaube, es sind 45.000 EUR.
#     Soweit ich weiß sind es 45.000 EUR.
#
# and the first of them WAS a hedge to the other guard, in the same
# answer.
_HEDGE_MARKERS = _german.HEDGE_RE


@lru_cache(maxsize=8)
def _hedge_positions(text: str) -> tuple[int, ...]:
    """Where every uncertainty marker in ``text`` starts.

    Collected once per answer, like the sentence bounds: an answer with
    thousands of numbers in it asks this question thousands of times, and
    each answer used to cost a fresh scan of the surrounding text."""
    return tuple(m.start() for m in _HEDGE_MARKERS.finditer(text))


def _is_hedged(text: str, start: int, end: int) -> bool:
    """True when the SENTENCE containing ``text[start:end]`` carries an
    explicit uncertainty marker.

    Sentence-scoped, not line-scoped: a markdown paragraph is a single
    line, so "around" in the third sentence used to clear a bare number in
    the first. The hedge has to stand next to the claim it excuses.
    """
    lo, hi = _claim_sentence_span(text, start, end)
    marks = _hedge_positions(text)
    i = bisect.bisect_left(marks, lo)
    return i < len(marks) and marks[i] < hi
