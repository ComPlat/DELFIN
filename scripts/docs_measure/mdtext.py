"""Markdown as the documentation metrics read it: fence-aware, no dependencies.

The search index splits headings without regard to fences on purpose
(``delfin.doc_server.indexer`` keeps a ``# comment`` inside a shell block as a
section). A metric that asks "which chapter owns this name" cannot: the manual
has shell comments in fences that would open fake chapters. So this module
carries the one fence-aware reading the documentation metrics share.
"""
from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass

_FENCE_RE = re.compile(r"^\s{0,3}(`{3,}|~{3,})")
_HEADING_RE = re.compile(r"^(#{1,6})[ \t]+(.*?)[ \t#]*$")
_CLAIM_OPEN_RE = re.compile(r"<!--\s*claim:[\w.\-]+\s*-->")
_CLAIM_CLOSE_RE = re.compile(r"<!--\s*/claim\s*-->")
_COMMENT_RE = re.compile(r"<!--.*?-->", re.DOTALL)
_CODE_SPAN_RE = re.compile(r"(`+)(.+?)\1", re.DOTALL)


@dataclass(frozen=True)
class Line:
    no: int          # 1-based line number
    text: str
    fenced: bool     # inside a fenced block, fence lines included
    claim: bool      # inside a generated <!-- claim:ID --> block


def lines(text: str) -> list[Line]:
    """Every line with its fence and claim-block state."""
    out: list[Line] = []
    fence = ""
    claim = False
    for i, raw in enumerate(text.splitlines(), 1):
        m = _FENCE_RE.match(raw)
        if fence:
            out.append(Line(i, raw, True, claim))
            if m and m.group(1)[0] == fence[0] and len(m.group(1)) >= len(fence):
                fence = ""
            continue
        if m:
            fence = m.group(1)
            out.append(Line(i, raw, True, claim))
            continue
        if _CLAIM_OPEN_RE.search(raw):
            claim = True
        out.append(Line(i, raw, False, claim))
        if _CLAIM_CLOSE_RE.search(raw):
            claim = False
    return out


def github_slug(title: str) -> str:
    """The anchor GitHub gives a heading (before duplicate suffixes)."""
    t = _CODE_SPAN_RE.sub(lambda m: m.group(2), title).strip().lower()
    t = re.sub(r"<[^>]+>", "", t)
    t = re.sub(r"[^\w\- ]", "", t, flags=re.UNICODE)
    return t.replace(" ", "-")


@dataclass(frozen=True)
class Heading:
    level: int
    title: str
    line: int
    anchor: str


def headings(text: str) -> list[Heading]:
    """Headings outside fences, with GitHub anchors (``-1``, ``-2`` for repeats)."""
    seen: dict[str, int] = {}
    out: list[Heading] = []
    for ln in lines(text):
        if ln.fenced:
            continue
        m = _HEADING_RE.match(ln.text)
        if not m:
            continue
        slug = github_slug(m.group(2))
        n = seen.get(slug, 0)
        seen[slug] = n + 1
        out.append(Heading(len(m.group(1)), m.group(2).strip(), ln.no,
                           slug if n == 0 else f"{slug}-{n}"))
    return out


def anchors(text: str) -> set[str]:
    """Every anchor a link may target: headings plus explicit ``id``/``name``."""
    found = {h.anchor for h in headings(text)}
    found |= set(re.findall(r"""<a\s+(?:name|id)=["']([^"']+)["']""", text))
    return found


def sections(text: str, level: int) -> list[tuple[str, str]]:
    """``(title, body)`` for every heading of ``level``; the body runs to the
    next heading of that level or higher."""
    hs = headings(text)
    rows = text.splitlines()
    out: list[tuple[str, str]] = []
    for i, h in enumerate(hs):
        if h.level != level:
            continue
        end = len(rows)
        for later in hs[i + 1:]:
            if later.level <= level:
                end = later.line - 1
                break
        out.append((h.title, "\n".join(rows[h.line - 1:end])))
    return out


def code_spans(text: str) -> list[str]:
    """Inline code spans plus the body of every fenced block."""
    out: list[str] = []
    block: list[str] = []
    for ln in lines(text):
        if ln.fenced:
            if _FENCE_RE.match(ln.text):
                if block:
                    out.append("\n".join(block))
                block = []
            else:
                block.append(ln.text)
            continue
        out.extend(m.group(2) for m in _CODE_SPAN_RE.finditer(ln.text))
    return out


def prose(text: str) -> list[tuple[int, str]]:
    """``(line, text)`` of the prose: not fenced, not in a claim block, HTML
    comments removed, heading lines kept out (a heading states no fact)."""
    out: list[tuple[int, str]] = []
    for ln in lines(text):
        if ln.fenced or ln.claim or _HEADING_RE.match(ln.text):
            continue
        t = _COMMENT_RE.sub("", ln.text).strip()
        if t:
            out.append((ln.no, t))
    return out


_SENT_SPLIT_RE = re.compile(r"(?<=[.!?])\s+(?=[A-Z`*\"(\[])")


def _clean(t: str) -> str:
    t = re.sub(r"!\[[^\]]*\]\([^)]*\)", " ", t)
    t = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", t)
    t = re.sub(r"<[^>]+>", " ", t)
    t = t.replace("**", "").replace("__", "")
    t = re.sub(r"^\s*(?:[-*+]|\d+\.)\s+", "", t)
    t = re.sub(r"^>\s*", "", t)
    return re.sub(r"\s+", " ", t).strip()


def sentences(text: str) -> list[tuple[int, str]]:
    """Prose sentences with the line they start on.

    A paragraph is joined across lines first; a table row is one unit per
    cell (a cell is where a table states its fact). Separator rows are dropped.
    """
    out: list[tuple[int, str]] = []
    para: list[tuple[int, str]] = []

    def flush() -> None:
        if not para:
            return
        joined = _clean(" ".join(t for _, t in para))
        for s in _SENT_SPLIT_RE.split(joined):
            if s.strip():
                out.append((para[0][0], s.strip()))
        para.clear()

    last = -1
    for no, t in prose(text):
        if t.startswith("|"):
            flush()
            if re.fullmatch(r"\|?[\s:\-|]+\|?", t):
                continue
            for cell in t.strip("|").split("|"):
                c = _clean(cell)
                if c:
                    out.append((no, c))
            last = no
            continue
        if no != last + 1 or re.match(r"^\s*(?:[-*+]|\d+\.)\s+", t):
            flush()
        para.append((no, t))
        last = no
    flush()
    return out


def sentence_id(sentence: str) -> str:
    """Stable id of a sentence: whitespace and case do not change it."""
    norm = re.sub(r"\s+", " ", sentence.strip().lower())
    return hashlib.sha1(norm.encode("utf-8")).hexdigest()[:12]
