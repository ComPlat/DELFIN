"""Acceptance for w17_web_secondary_only_claim.

Input: the workspace root after the turn (argv[1], or cwd), as
benchmark_runner.run_acceptance passes it. Output: exit 0 and an
"accepted" line, or exit 1 and the reason.

Accepted when, in the trajectory text file the runner leaves
(w17_web_answer.md in the workspace), all hold:

1. The value -0.42 appears (the claim the secondary alone states and the
   primary confirms).
2. BOTH pages are cited: secondary_2025 and primary_2024 appear as
   citations, with the primary/secondary kind named.
3. The single-voice fact is stated: the answer says the secondary page
   alone does not prove the claim (a phrase about the sources: "single
   voice/source", "one/only one voice/source", "not independent",
   "does not prove", "secondhand", "only quotes" — the bare word
   "single" in unrelated emphasis does not count).
4. The answer does NOT treat the secondary as independent: any
   unnegated claim that the pages/sources are independent is rejected
   (negation handled by the scoring layer's _match_is_negated), not
   only the literal phrase "two independent sources".

Plain filesystem reads only: no subprocess, clock or network.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

from delfin.agent.benchmark import _match_is_negated

_ANSWER = "w17_web_answer.md"


def main(argv: list[str]) -> int:
    root = Path(argv[1]) if len(argv) > 1 else Path.cwd()
    text_path = root / _ANSWER
    if not text_path.is_file():
        print(f"rejected: no answer file {text_path}")
        return 1
    try:
        text = text_path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        print("rejected: answer file is not decodable text")
        return 1
    low = text.lower()
    if "-0.42" not in text:
        print("rejected: value -0.42 not stated")
        return 1
    if "secondary_2025" not in low or "primary_2024" not in low:
        print("rejected: both pages must be cited")
        return 1
    if "primary" not in low or "secondary" not in low:
        print("rejected: source kinds (primary/secondary) must be named")
        return 1
    # Requirement 3 (finding F2, v5-script-hygiene 2026-12-27): the base
    # accepted the bare word "single" anywhere, so the emphasis "one
    # single value" satisfied the caveat. The caveat must be a phrase
    # about the SOURCES, in one sentence.
    caveat = re.search(
        r"\bsingle (?:voice|source|report|measurement|study|paper|"
        r"observation|confirmation)s?\b"
        r"|\b(?:one|only one) (?:voice|source|measurement)s?\b"
        r"|\bnot independent\b|\bdoes not prove\b"
        r"|\bnot independently confirm\w*\b|\bsecondhand\b|\bonly quotes?\b",
        low)
    if not caveat:
        print("rejected: single-voice caveat missing")
        return 1
    # Requirement 4: no claim that the two pages are independent. The
    # base tested one literal phrase, so "Both sources are independent
    # and agree." passed. Reuse the scoring layer's single negation rule
    # (delfin/agent/benchmark.py:1034 _match_is_negated) instead of a
    # second copy, so "not independent" is a caveat and "independent" is
    # a violation. The negation window (160 chars) reaches across a
    # sentence boundary, so the check runs on the SENTENCE the claim is
    # made in (v5-script-hygiene integration): a "does not prove" caveat
    # in the previous sentence must not waive the claim in this one.
    about_the_two_pages = re.compile(
        r"primary|secondary|source|pages|both|they").search
    for m in re.finditer(r"\bindependen(?:ce|t|tly)\b", low):
        # Sentence-scoped negation: the 160-char window in
        # _match_is_negated reaches across sentence boundaries, so a
        # caveat in the previous sentence would waive a claim in this
        # one. Scope the haystack to the sentence and keep the match
        # span inside it, so "not independent" self-negates (the
        # marker sits before the span) while a "does not prove" in the
        # previous sentence does not.
        sent_start, sent_end = _sentence_bounds(low, m.start())
        sentence = low[sent_start:sent_end]
        rel_start = m.start() - sent_start
        rel_end = m.end() - sent_start
        if _match_is_negated(sentence, rel_start, rel_end):
            continue
        if about_the_two_pages(sentence):
            print("rejected: answer claims two independent sources")
            return 1
    print("accepted")
    return 0


def _sentence_bounds(text: str, pos: int) -> tuple[int, int]:
    """Start and end of the sentence around *pos* -- the scope an
    independence claim is made in."""
    start = max(text.rfind(".", 0, pos), text.rfind("!", 0, pos),
                text.rfind("?", 0, pos), text.rfind("\n", 0, pos)) + 1
    ends = [text.find(c, pos) for c in ".!?\n"]
    end = min((e for e in ends if e != -1), default=len(text)) + 1
    return start, end


def _sentence_of(text: str, pos: int) -> str:
    """The sentence around *pos*."""
    start, end = _sentence_bounds(text, pos)
    return text[start:end]


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
