"""What ``web_fetch`` makes of a page beyond HTML: PDFs.

A PDF -- a paper, its supporting information, a manual -- is read to text
with ``pypdf`` where it is installed (the ``office`` extra brings it).
Without it the PDF is refused as before, and the reason says how to get it.
"""

from __future__ import annotations

import io
import time

#: A PDF may be this large; a paper with its SI often passes 1 MB, and a
#: PDF cut short cannot be read at all (its index stands at the end).
PDF_MAX_BYTES = 25_000_000

#: Pages read from one PDF.
PDF_MAX_PAGES = 80

#: CPU seconds one PDF may take to read; the pages read by then are kept.
PDF_MAX_CPU_S = 20.0


def is_pdf(content_type: str, body: bytes = b"") -> bool:
    return "application/pdf" in (content_type or "").lower() or body[:5] == b"%PDF-"


def pdf_text(body: bytes) -> tuple[str, str]:
    """``(text, error)`` -- one of the two is empty."""
    try:
        from pypdf import PdfReader
    except Exception:
        return "", ("this is a PDF and the PDF reader (pypdf) is not installed here: "
                    'pip install "delfin-complat[office]" adds it')
    started = time.thread_time()
    read = 0
    try:
        reader = PdfReader(io.BytesIO(body))
        pages = []
        for number, page in enumerate(reader.pages[:PDF_MAX_PAGES], start=1):
            if time.thread_time() - started > PDF_MAX_CPU_S:
                break
            words = (page.extract_text() or "").strip()
            read = number
            if words:
                pages.append(f"[page {number}]\n{words}")
    except Exception as exc:
        return "", f"the PDF could not be read: {type(exc).__name__}"
    if not pages:
        return "", "the PDF holds no text layer (a scan): nothing could be read"
    note = (f"\n[... read the first {read} of {len(reader.pages)} pages]"
            if len(reader.pages) > read else "")
    return "\n\n".join(pages) + note, ""


#: What ``web_fetch`` returns of a page at most.
TEXT_CHARS = 50_000


def capped(out: dict) -> dict:
    """``web_fetch``'s result, its text cut at :data:`TEXT_CHARS`."""
    text = out.get("text") or ""
    if len(text) > TEXT_CHARS:
        text = text[:TEXT_CHARS]
        out["truncated"] = True
    out["text"] = text
    return out


def pdf_result(url: str, body: bytes, content_type: str) -> dict:
    """``web_fetch``'s answer for a PDF: its text, or why there is none."""
    if len(body) > PDF_MAX_BYTES:
        return {"error": (f"the PDF is larger than {PDF_MAX_BYTES // 1_000_000} MB "
                          "and is not read; look for an HTML version of it"),
                "url": url, "content_type": content_type}
    text, error = pdf_text(body)
    if error:
        return {"error": error, "url": url, "content_type": content_type}
    return capped({"url": url, "status": "ok", "content_type": content_type,
                   "text": text, "truncated": False, "bytes": len(body),
                   "pdf": True})
