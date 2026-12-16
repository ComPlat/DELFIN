"""What ``web_fetch`` makes of a page beyond HTML: PDFs, and a question.

* A PDF -- a paper, its supporting information, a manual -- is read to text
  with ``pypdf`` where it is installed (the ``office`` extra brings it).
  Without it the PDF is refused as before, and the reason says how to get it.
* A ``question`` keeps the passages of a long page that answer it, in the
  page's order, instead of its first 50,000 characters: the way an agent
  that searches well reads (search, then read the best pages for the
  question, then answer with the sources).
"""

from __future__ import annotations

import io
import re

#: A PDF may be this large; a paper with its SI often passes 1 MB, and a
#: PDF cut short cannot be read at all (its index stands at the end).
PDF_MAX_BYTES = 25_000_000

#: Pages read from one PDF.
PDF_MAX_PAGES = 80

#: What a question keeps of a page.
FOCUS_CHARS = 12_000

_PASSAGE_CHARS = 900


def is_pdf(content_type: str, body: bytes = b"") -> bool:
    return "application/pdf" in (content_type or "").lower() or body[:5] == b"%PDF-"


def pdf_text(body: bytes) -> tuple[str, str]:
    """``(text, error)`` -- one of the two is empty."""
    try:
        from pypdf import PdfReader
    except Exception:
        return "", ("this is a PDF and the PDF reader (pypdf) is not installed here: "
                    'pip install "delfin-complat[office]" adds it')
    try:
        reader = PdfReader(io.BytesIO(body))
        pages = []
        for number, page in enumerate(reader.pages[:PDF_MAX_PAGES], start=1):
            words = (page.extract_text() or "").strip()
            if words:
                pages.append(f"[page {number}]\n{words}")
    except Exception as exc:
        return "", f"the PDF could not be read: {type(exc).__name__}"
    if not pages:
        return "", "the PDF holds no text layer (a scan): nothing could be read"
    note = (f"\n[... read the first {PDF_MAX_PAGES} of {len(reader.pages)} pages]"
            if len(reader.pages) > PDF_MAX_PAGES else "")
    return "\n\n".join(pages) + note, ""


def _words(text: str) -> set[str]:
    from . import search_sources as _sources
    return {w.lower() for w in _sources.terms(text)}


def _passages(text: str) -> list[str]:
    """The page in pieces of about a paragraph, none longer than a screen."""
    pieces: list[str] = []
    for block in re.split(r"\n\s*\n", text):
        block = block.strip()
        while len(block) > _PASSAGE_CHARS:
            cut = block.rfind(". ", 0, _PASSAGE_CHARS)
            cut = cut + 1 if cut > _PASSAGE_CHARS // 3 else _PASSAGE_CHARS
            pieces.append(block[:cut].strip())
            block = block[cut:].strip()
        if block:
            pieces.append(block)
    return pieces


def focus(text: str, question: str, limit: int = FOCUS_CHARS) -> tuple[str, dict]:
    """The passages of *text* that share the most words with *question*,
    in the page's order, up to *limit* characters; and what was done."""
    asked = _words(question)
    pieces = _passages(text)
    if not asked or not pieces:
        return text[:limit], {"passages": 0, "of": len(pieces)}
    scored = []
    for i, piece in enumerate(pieces):
        have = _words(piece)
        shared = len(asked & have)
        if shared:
            scored.append((shared / len(asked) + min(len(have), 200) / 20000, i))
    if not scored:
        return text[:limit], {"passages": 0, "of": len(pieces), "matched": False}
    keep: list[int] = []
    used = 0
    for _score, i in sorted(scored, reverse=True):
        if used + len(pieces[i]) > limit and keep:
            continue
        keep.append(i)
        used += len(pieces[i]) + 6
    keep.sort()
    out, last = [], None
    for i in keep:
        if last is not None and i != last + 1:
            out.append("[...]")
        out.append(pieces[i])
        last = i
    return "\n\n".join(out)[:limit], {"passages": len(keep), "of": len(pieces),
                                       "matched": True}


#: What ``web_fetch`` returns of a page at most.
TEXT_CHARS = 50_000


def answer(out: dict, question: str = "") -> dict:
    """``web_fetch``'s result, its text narrowed to *question* when one is
    asked and cut at :data:`TEXT_CHARS` either way."""
    text = out.get("text") or ""
    if (question or "").strip():
        text, out["focus"] = focus(text, question)
        out["question"] = question.strip()[:300]
    if len(text) > TEXT_CHARS:
        text = text[:TEXT_CHARS]
        out["truncated"] = True
    out["text"] = text
    return out


def pdf_result(url: str, body: bytes, content_type: str, question: str = "") -> dict:
    """``web_fetch``'s answer for a PDF: its text, or why there is none."""
    if len(body) > PDF_MAX_BYTES:
        return {"error": (f"the PDF is larger than {PDF_MAX_BYTES // 1_000_000} MB "
                          "and is not read; look for an HTML version of it"),
                "url": url, "content_type": content_type}
    text, error = pdf_text(body)
    if error:
        return {"error": error, "url": url, "content_type": content_type}
    return answer({"url": url, "status": "ok", "content_type": content_type,
                   "text": text, "truncated": False, "bytes": len(body),
                   "pdf": True}, question)
