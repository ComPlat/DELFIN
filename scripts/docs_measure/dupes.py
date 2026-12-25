"""M4: duplicated statements across README, manual, website and docs/.

A pair is two sentences in two different files, each at least
:data:`MIN_WORDS` words long after normalising, whose word 5-gram sets
overlap by at least :data:`THRESHOLD` (intersection over the smaller set).
Text inside generated ``<!-- claim:ID -->`` blocks is the allowed way to
repeat a fact and does not count.

Paraphrasing a duplicate defeats this count by design; M3 (contradictions)
is the guard that catches a paraphrase that drifted.
"""
from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

from . import mdtext, webtext

MIN_WORDS = 12
THRESHOLD = 0.8
N = 5


def normalise(s: str) -> list[str]:
    s = re.sub(r"`+", "", s.lower())
    return re.findall(r"[a-z0-9][a-z0-9_\-./]*", s)


def grams(words: list[str]) -> frozenset:
    return frozenset(tuple(words[i:i + N]) for i in range(len(words) - N + 1))


def corpus(root: Path) -> list[tuple[str, str]]:
    """``(where, sentence)`` for every sentence of the document set."""
    out: list[tuple[str, str]] = []
    files = ["README.md"] + sorted(
        p.relative_to(root).as_posix() for p in (root / "docs").rglob("*.md"))
    for rel in files:
        text = (root / rel).read_text(encoding="utf-8", errors="replace")
        out += [(f"{rel}:{no}", s) for no, s in mdtext.sentences(text)]
    for f, no, t in webtext.site_texts(root):
        out += [(f"{f}:{no}", s) for s in re.split(r"(?<=[.!?])\s+", t) if s]
    return out


def _document(where: str) -> str:
    """The document a sentence belongs to; the site is one document (its
    content script and its no-script fallback are one page's two copies)."""
    f = where.rsplit(":", 1)[0]
    return "website" if f.startswith("website/") else f


def pairs(units: list[tuple[str, str]]) -> list[tuple[str, str, float]]:
    """Duplicate pairs across files, ``(where_a, where_b, overlap)``."""
    items = []
    for where, s in units:
        w = normalise(s)
        if len(w) >= MIN_WORDS:
            items.append((where, _document(where), grams(w)))
    index: dict[tuple, list[int]] = defaultdict(list)
    for i, (_, _, g) in enumerate(items):
        for gram in g:
            index[gram].append(i)
    shared: dict[tuple[int, int], int] = defaultdict(int)
    for members in index.values():
        if len(members) > 50:      # boilerplate 5-gram; too common to pair on
            continue
        for a_pos, a in enumerate(members):
            for b in members[a_pos + 1:]:
                if a != b and items[a][1] != items[b][1]:
                    shared[(a, b) if a < b else (b, a)] += 1
    out = []
    for (a, b), n in shared.items():
        ov = n / min(len(items[a][2]), len(items[b][2]))
        if ov >= THRESHOLD:
            out.append((items[a][0], items[b][0], round(ov, 3)))
    return sorted(out)


def measure(root: Path) -> dict:
    found = pairs(corpus(root))
    return {"M4": len(found), "M4_rows": [f"{a} ~ {b} ({o})" for a, b, o in found]}
