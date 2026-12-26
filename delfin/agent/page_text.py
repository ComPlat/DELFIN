"""What ``web_fetch`` makes of a page beyond HTML: PDFs.

A PDF -- a paper, its supporting information, a manual -- is read to text
with ``pypdf`` where it is installed (the ``office`` extra brings it).
Without it the PDF is refused as before, and the reason says how to get it.

The PDF comes from the web, and a few kilobytes of it can name streams that
take minutes and gigabytes to decode; pypdf bounds neither one page's work
nor repeated references to one stream. So it is read in a child process with
hard limits -- CPU seconds and address space set on the child, and a wall
time after which it is killed. The pages read before a limit was reached are
kept, and the result says the rest was too expensive to read.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

#: A PDF may be this large; a paper with its SI often passes 1 MB, and a
#: PDF cut short cannot be read at all (its index stands at the end).
PDF_MAX_BYTES = 25_000_000

#: Pages read from one PDF.
PDF_MAX_PAGES = 80

#: What reading one PDF may take: CPU seconds and address space of the
#: child (Linux), and the wall time after which it is killed (everywhere).
PDF_MAX_CPU_S = 20
PDF_MAX_MEMORY_MB = 512
PDF_MAX_WALL_S = 30.0

#: The child: reads the PDF from stdin and writes one JSON line per page as
#: soon as it is read, so the pages before a limit survive the kill.
#:
#: argv[1] is the page cap, argv[2] (optional) the directory the PARENT found
#: pypdf in. ``-I`` drops PYTHONPATH, the user site and the cwd, so a pypdf
#: the parent could import from one of those was invisible to the child: the
#: child died on import and pdf_text reported "too expensive to read"
#: (finding F4, x2-14). The parent passes the location explicitly, and a
#: child that still cannot import it says ``no_pypdf`` so the parent can
#: point at the install hint instead of the cost message.
_READER = """
import io, json, sys
if len(sys.argv) > 2 and sys.argv[2]:
    sys.path.insert(0, sys.argv[2])
out = sys.stdout
def say(**row):
    out.write(json.dumps(row) + "\\n")
    out.flush()
try:
    from pypdf import PdfReader
except ImportError:
    say(error="no_pypdf")
    sys.exit(0)
try:
    reader = PdfReader(io.BytesIO(sys.stdin.buffer.read()))
    say(pages=len(reader.pages))
    for number, page in enumerate(reader.pages[:int(sys.argv[1])], start=1):
        say(page=number, text=(page.extract_text() or "").strip())
except MemoryError:
    say(error="MemoryError")
except Exception as exc:
    say(error=type(exc).__name__)
"""


def _pypdf_location(pypdf_module) -> str:
    """The sys.path entry that holds the parent's pypdf, or "".

    ``pypdf.__file__`` is ``<site-packages>/pypdf/__init__.py``; the entry
    to hand the child is the directory above the package.
    """
    path = getattr(pypdf_module, "__file__", None) or ""
    if not path:
        return ""
    try:
        return os.path.dirname(os.path.dirname(os.path.abspath(path)))
    except (OSError, ValueError):
        return ""


def is_pdf(content_type: str, body: bytes = b"") -> bool:
    return "application/pdf" in (content_type or "").lower() or body[:5] == b"%PDF-"


def _limit(pid: int) -> None:
    """CPU and address-space limits on the child, before it reads the PDF."""
    try:
        import resource
        resource.prlimit(pid, resource.RLIMIT_CPU, (PDF_MAX_CPU_S, PDF_MAX_CPU_S))
        memory = PDF_MAX_MEMORY_MB * 1024 * 1024
        resource.prlimit(pid, resource.RLIMIT_AS, (memory, memory))
    except (ImportError, AttributeError, OSError, ValueError):
        pass  # no prlimit here: the wall time still ends the child


def _read_in_child(body: bytes, pypdf_path: str = "") -> tuple[list[dict], bool]:
    """The rows the child wrote, and whether it was stopped by a limit."""
    cmd = [sys.executable, "-I", "-c", _READER, str(PDF_MAX_PAGES)]
    if pypdf_path:
        cmd.append(pypdf_path)
    proc = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        start_new_session=os.name == "posix")
    # The child blocks on stdin until it gets the PDF, so the limits are in
    # place before the first byte is parsed.
    _limit(proc.pid)
    try:
        output, _ = proc.communicate(body, timeout=PDF_MAX_WALL_S)
        stopped = proc.returncode != 0
    except subprocess.TimeoutExpired:
        proc.kill()
        output, _ = proc.communicate()
        stopped = True
    rows = []
    for line in output.decode("utf-8", errors="replace").splitlines():
        try:
            rows.append(json.loads(line))
        except ValueError:
            break  # the line the child was writing when it was stopped
    if any(row.get("error") == "MemoryError" for row in rows):
        stopped = True
    return rows, stopped


def pdf_text(body: bytes) -> tuple[str, str]:
    """``(text, error)`` -- one of the two is empty."""
    missing = ("this is a PDF and the PDF reader (pypdf) is not installed here: "
               'pip install "delfin-complat[office]" adds it')
    try:
        import pypdf  # read in the child; here only: is it there, and where
    except Exception:
        return "", missing
    rows, stopped = _read_in_child(body, _pypdf_location(pypdf))
    if any(row.get("error") == "no_pypdf" for row in rows):
        # The parent imported pypdf, the child could not: report the reader
        # as missing, not as a PDF too expensive to read.
        return "", missing
    total = next((row["pages"] for row in rows if "pages" in row), 0)
    read = [row for row in rows if "page" in row]
    pages = [f"[page {row['page']}]\n{row['text']}" for row in read if row.get("text")]
    too_much = (f"more than {PDF_MAX_CPU_S} s CPU, {PDF_MAX_MEMORY_MB} MB of memory "
                f"or {PDF_MAX_WALL_S:.0f} s")
    if not pages:
        if stopped:
            return "", (f"the PDF is too expensive to read ({too_much}); "
                        "look for an HTML version of it")
        failed = next((row["error"] for row in rows if "error" in row), "")
        if failed or not total:
            return "", f"the PDF could not be read: {failed or 'no pages'}"
        return "", "the PDF holds no text layer (a scan): nothing could be read"
    if stopped:
        note = (f"\n[... read {len(read)} of {total} pages; the rest is too "
                f"expensive to read ({too_much})]")
    elif total > len(read):
        note = f"\n[... read the first {len(read)} of {total} pages]"
    else:
        note = ""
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
