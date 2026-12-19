"""Passages, not whole pages: what a search returns once a page is read.

``web_search`` answers with engine snippets and ``web_fetch`` answers with a
whole page; neither answers with *the part of the page that addresses the
question*. This module holds that step:

* :func:`split_passages` cuts extracted page text into passages (heading
  ``[N]`` markers from the article reader keep the document structure, and a
  passage never exceeds :data:`PASSAGE_CHARS`);
* :func:`rank_passages` orders them against the question with the BM25
  already in DELFIN (:func:`memory_store.bm25_scores` -- the one
  implementation episodes, history search and knowledge recall use; no new
  dependency), keeping URL and character position with each;
* :func:`reformulations` gives the deeper-search step up to
  :data:`MAX_REFORMULATIONS` shorter public queries to ask beside the first;
* :func:`deepen` is the executor-side option on ``web_search``: when the
  person's \"Deeper search\" setting is on, it asks the reformulations too,
  merges and de-duplicates the hits, reads the top pages with the product's
  own ``web_fetch``, and returns the ranked passages with their sources --
  within :data:`PASSAGES_TOTAL_CHARS`, so the answer stays at a search's
  budget, not a page's.

Every query that leaves the machine is the redacted public text
(:func:`search_sources.public_query`); ranking happens locally against the
full question, which never travels. The model-visible schema does not change:
this is the executor's behaviour under an existing setting, not a parameter.
"""

from __future__ import annotations

import functools
import urllib.parse

from . import search_backends as _backends
from .memory_store import bm25_scores

#: One passage is at most this many characters: long enough for a paragraph
#: with its number, short enough that ten of them still read as a search
#: result rather than as a fetched page.
PASSAGE_CHARS = 900

#: How much passage text the deep answer carries in total. A search result
#: is read for the passage that answers, not for the page: this is near what
#: the same number of engine snippets cost, so the token budget of a search
#: does not change when the passages replace their guesses.
PASSAGES_TOTAL_CHARS = 6000

#: Passages from how many pages at most, and pages read at most, per search.
MAX_PASSAGE_PAGES = 3
#: Reformulated queries the deeper search adds beside the first one.
MAX_REFORMULATIONS = 3

import re as _re

#: The article reader's heading markers (``[3] Title``) start a new passage.
_HEADING = _re.compile(r"^\[\d+\] \w", _re.MULTILINE)
_PARA = _re.compile(r"\n\s*\n")


def split_passages(text: str, max_chars: int = PASSAGE_CHARS) -> list[tuple[int, str]]:
    """``[(character position, passage)]`` covering *text*'s paragraphs.

    Paragraphs (blank-line separated; the article reader's heading markers
    start a new passage) are packed up to *max_chars*, and a paragraph longer
    than that is cut into consecutive pieces. Position is the index of the
    passage's first character in the original text, so a caller can point a
    reader at it. Empty runs are dropped; whitespace-only text gives none.
    """
    if not text or not text.strip():
        return []
    bounds = sorted({0, len(text),
                     *(m.start() for m in _HEADING.finditer(text)),
                     *(m.start() for m in _PARA.finditer(text))})
    chunks: list[tuple[int, str]] = []  # (offset, stripped chunk)
    prev = 0
    for b in bounds[1:]:  # bounds ends at len(text): the tail is covered too
        if b <= prev:
            continue
        raw = text[prev:b]
        chunk = raw.strip()
        if chunk:
            at = prev + raw.index(chunk[0])
            pieces = [chunk[i:i + max_chars]
                      for i in range(0, len(chunk), max_chars)]
            for piece in pieces:
                chunks.append((at, piece))
                at += max_chars
        prev = b
    passages: list[tuple[int, str]] = []
    cur_pos = -1
    cur = ""
    for pos, chunk in chunks:
        # A heading opens a new section: packing stops at it, so a passage is
        # one section's prose, not whatever fit in the character budget.
        if cur and (chunk.startswith("[") and _HEADING.match(chunk)
                    or len(cur) + 1 + len(chunk) > max_chars):
            passages.append((cur_pos, cur))
            cur, cur_pos = "", -1
        if cur_pos < 0:
            cur_pos = pos
        cur = (cur + "\n" + chunk) if cur else chunk
    if cur:
        passages.append((cur_pos, cur))
    return passages


def rank_passages(query: str, passages: list[tuple[int, str]],
                  ) -> list[tuple[int, str, float]]:
    """Passages against *query*, best first: ``[(position, text, score)]``.

    BM25 over the question's tokens (:func:`memory_store.bm25_scores`); ties
    keep document order, so the ranking is deterministic. A query with no
    scoreable token leaves the order untouched -- an unrankable question
    must not reorder evidence at random.
    """
    scored = bm25_scores(query, [p[1] for p in passages])
    order = sorted(range(len(passages)),
                   key=lambda i: (-scored[i], passages[i][0]))
    return [(passages[i][0], passages[i][1], scored[i]) for i in order]


def merge_hits(lists: list[list[dict]], ) -> list[dict]:
    """Hit lists in search order, de-duplicated by URL.

    The first sighting of a URL wins (the better-placed search answers
    first); its ``snippet`` is joined with the others' so a later search's
    description is not lost.
    """
    merged: dict[str, dict] = {}
    for hits in lists:
        for hit in hits or []:
            url = str(hit.get("url") or "")
            if not url:
                continue
            keep = merged.get(url)
            if keep is None:
                merged[url] = dict(hit)
                continue
            snippet = str(hit.get("snippet") or "")
            if snippet and snippet not in str(keep.get("snippet") or ""):
                keep["snippet"] = (str(keep.get("snippet") or "") + " " + snippet).strip()
    return list(merged.values())


def reformulations(query: str, limit: int = MAX_REFORMULATIONS) -> list[str]:
    """Up to *limit* shorter PUBLIC queries to ask beside *query*.

    Built from the redacted text only (:func:`search_sources.public_query`
    -- a reformulation of the question would otherwise carry the private
    shapes the redaction had just removed). The angles are deliberately
    different from the empty-engine fallback's word-truncation, which keeps
    only the leading content words and so answers a long trailing question
    with its first two words: here the window slides -- the first words, the
    LAST words, and the middle of the sentence -- because the part a search
    engine needs is often what the person wrote at the END. Duplicates of
    each other and of the public query itself drop out. Raises what
    ``public_query`` raises; the caller refuses then.
    """
    from . import search_sources as _ss
    public = _ss.public_query(query)
    words = public.split()
    out: list[str] = []

    def offer(cand: list[str]) -> None:
        text = " ".join(cand).strip(" ?.!")
        low = text.lower()
        if (text and len(words) > 3 and len(out) < limit
                and low != public.strip().lower()
                and low not in [o.lower() for o in out]):
            out.append(text)

    if len(words) > 6:
        offer(words[:4])
        offer(words[-4:])
        mid = max(0, (len(words) - 4) // 2)
        offer(words[mid:mid + 4])
    else:
        offer(words[:-1])
        offer(words[1:])
    return out[:limit]


def passages_for(url: str, text: str, query: str) -> list[dict]:
    """This page's passages for *query*, best first, with source and position."""
    ranked = rank_passages(query, split_passages(text))
    room = PASSAGES_TOTAL_CHARS
    out: list[dict] = []
    for position, passage, score in ranked:
        if score <= 0.0 or room <= 0:
            break
        out.append({"url": url, "position": position,
                    "text": passage, "score": round(score, 3)})
        room -= len(passage)
    return out


def deepen(search):
    """Executor-side option on ``web_search`` (the person's setting, no schema change).

    With the \"Deeper search\" setting on, after the ordinary search: ask up
    to :data:`MAX_REFORMULATIONS` reformulated public queries, merge and
    de-duplicate all hits, read the top pages with ``web_fetch`` (every
    address check and redirect decision included), and add ``passages`` --
    the ranked main-text passages that address the question, each with its
    URL and position. Every outbound request carries only redacted public
    text; ranking against the full question happens locally. Without the
    setting, or when the search itself errored, the answer is exactly the
    one the undecorated search gives. Within the search's one time limit:
    when the budget is spent, what was reached so far is returned and the
    note says so. A page whose fetch fails is skipped and named in
    ``passages_skipped`` -- the enrichment reports what it could not do.
    """
    @functools.wraps(search)
    def run(query, **kwargs):
        out = search(query, **kwargs)
        try:
            return _enrich(search, out, query, kwargs)
        except Exception as exc:  # the base answer stands; the addition is refused
            if isinstance(out, dict):
                out["passages_error"] = f"passage reader failed: {type(exc).__name__}"
            return out
    return run


def _enrich(search, out: dict, query: str, kwargs: dict) -> dict:
    """The deep part; called by :func:`deepen`. Returns *out* unchanged when off.

    A cached search answer IS enriched: the cache holds the pre-enrichment
    result (the search body caches before the decorator sees it), so skipping
    cached hits would answer a repeated question WITHOUT passages while its
    first asking had them -- an answer that changes by timing alone.
    """
    if not isinstance(out, dict) or out.get("error"):
        return out
    if not _backends.options().get("deep"):
        return out
    from . import web_tools as _wt
    from . import search_sources as _ss

    lists = [list(out.get("results") or [])]
    public = _ss.public_query(query)
    asked = [public]
    if out.get("cached"):
        # A repeat query was answered from the search cache and asks the
        # engine nothing -- but the cache holds no passages (it stores the
        # pre-enrichment result), so the pages below are still read.
        extra: list[str] = []
    else:
        extra = reformulations(query)
    for rq in extra:
        left = _wt._request_timeout(kwargs.get("timeout_s", _wt._DEFAULT_TIMEOUT_S))
        if left is None:
            out["note"] = (out.get("note", "") + " Deeper search stopped at its"
                           " time limit before every reformulated query was asked."
                           ).strip()
            break
        # The one redaction again, here at the exit: this exact text is what
        # goes out, and a public_query that ever stops being idempotent
        # cannot smuggle a private shape past this line.
        why = _wt.outbound_secret_reason(rq) or _ss.public_query(rq) != rq
        if why:
            continue
        more = search(rq, **{**kwargs, "timeout_s": max(1, int(left))})
        if isinstance(more, dict) and not more.get("error"):
            lists.append(more.get("results") or [])
        asked.append(rq)
    opts = _backends.options()
    hits = _backends.within(merge_hits(lists), opts["include"], opts["exclude"])

    passages: list[dict] = []
    skipped: list[str] = []
    fetched = 0
    for hit in hits:
        if fetched >= MAX_PASSAGE_PAGES:
            break
        room = PASSAGES_TOTAL_CHARS - sum(len(p["text"]) for p in passages)
        if room <= 0:
            break
        left = _wt._request_timeout(kwargs.get("timeout_s", _wt._DEFAULT_TIMEOUT_S))
        if left is None:
            out["note"] = (out.get("note", "") + " Deeper search stopped at its"
                           " time limit before reading every top page.").strip()
            break
        got = _wt.web_fetch(str(hit.get("url") or ""), timeout_s=max(1, int(left)))
        if not isinstance(got, dict) or got.get("error") or not got.get("text"):
            skipped.append(str(hit.get("url") or "?"))
            continue
        fetched += 1
        passages.extend(passages_for(str(got.get("url") or hit.get("url") or ""),
                                     str(got.get("text")), query))
    out["deep_queries"] = asked
    if passages:
        total = 0
        kept = []
        for p in sorted(passages, key=lambda p: -p["score"]):
            if total + len(p["text"]) > PASSAGES_TOTAL_CHARS:
                continue
            kept.append(p)
            total += len(p["text"])
        out["passages"] = kept
        out["passages_total_chars"] = total
    if skipped:
        out["passages_skipped"] = skipped
    return out
