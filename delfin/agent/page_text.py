"""What ``web_fetch`` makes of a page beyond raw HTML: the article, and PDFs.

A PDF is read to text with ``pypdf`` where it is installed (the ``office``
extra brings it); an HTML page is reduced to its main text with
``trafilatura`` where it is installed (the ``agent`` extra brings it), and to
the built-in density reader when trafilatura is not installed or yields
nothing, and to the plain tag-strip extractor when that finds nothing either.
Without a reader the format is refused or fallen back from as before, and the
reason says how to get it.

Both parsers come from the web's bytes, and a few kilobytes can name streams
that take minutes and gigabytes to decode; neither library bounds the work an
input can demand. So both run in the SAME kind of child process with hard
limits -- CPU seconds and address space set on the child, and a wall time
after which it is killed. The limits are the control: where they cannot be
set (no ``resource.prlimit``, a foreign platform) the child is NOT started
and the parse is refused with a clear error -- a parser running unbounded is
exactly what this module exists to prevent. The child also runs with a
minimal environment (PATH and locale, written out literally): a page is
never parsed by a process that could carry the user's credentials.

For a PDF the pages read before a limit was reached are kept, and the result
says the rest was too expensive to read.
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

#: What parsing one HTML page may take. A page arrives at most _MAX_BYTES
#: (1 MB) deep from web_fetch, so these bound the parser well clear of what
#: a real page needs: trafilatura reads a full page in a fraction of a
#: second and far below one gigabyte.
HTML_MAX_CPU_S = 10
HTML_MAX_MEMORY_MB = 512
HTML_MAX_WALL_S = 15.0

#: The parser child's entire environment, written out rather than filtered
#: from ``os.environ``: an allow-list of names that exist HERE AND NOWHERE
#: ELSE. A value read from the parent environment is a value the credential
#: flow scan (delfin/agent/credflow.py) must review, and it is right to ask:
#: a parser of web bytes has no use for any of it. ``python -I`` locates its
#: own site-packages through the interpreter, not the environment, so the
#: reader libraries import fine on this minimal set (verified on the CI
#: interpreter and a conda env alike).
PARSER_ENV: dict[str, str] = {"PATH": "/usr/bin:/bin",
                              "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8"}

#: The child: reads the PDF from stdin and writes one JSON line per page as
#: soon as it is read, so the pages before a limit survive the kill.
_PDF_READER = """
import io, json, sys
from pypdf import PdfReader
out = sys.stdout
def say(**row):
    out.write(json.dumps(row) + "\\n")
    out.flush()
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

#: The HTML reader: main text with trafilatura, no fallback mode (an empty
#: answer then means the caller's density reader takes over).
_HTML_READER = """
import json, sys
import trafilatura
out = sys.stdout
def say(**row):
    out.write(json.dumps(row) + "\\n")
    out.flush()
try:
    text = trafilatura.extract(sys.stdin.buffer.read().decode("utf-8", "replace"),
                               include_comments=False, include_tables=True,
                               no_fallback=True)
    say(text=text or "")
except MemoryError:
    say(error="MemoryError")
except Exception as exc:
    say(error=type(exc).__name__)
"""


def is_pdf(content_type: str, body: bytes = b"") -> bool:
    return "application/pdf" in (content_type or "").lower() or body[:5] == b"%PDF-"


def _limits_set(pid: int, cpu_s: int, memory_mb: int) -> bool:
    """Put CPU and address-space limits on the child; True when they are on."""
    try:
        import resource
        resource.prlimit(pid, resource.RLIMIT_CPU, (cpu_s, cpu_s))
        memory = memory_mb * 1024 * 1024
        resource.prlimit(pid, resource.RLIMIT_AS, (memory, memory))
        return True
    except (ImportError, AttributeError, OSError, ValueError):
        return False  # no prlimit here: the caller refuses the parse unbounded


#: What the child answers when it was stopped without its limits in place.
_LIMITS_REFUSAL = ("the page was not parsed: the parser child's CPU and memory "
                   "limits could not be set here, and parsing an unbounded page "
                   "from the web is refused rather than risked")

#: The spawn callable and the limit setter, as module-level seams: tests
#: replace them and still drive the real ``pdf_text`` / ``html_text``.
_spawn = subprocess.Popen


def _read_in_child(body: bytes, script: str, argv: list[str],
                   cpu_s: int, memory_mb: int, wall_s: float,
                   ) -> tuple[list[dict], bool, str]:
    """The rows the child wrote, whether a limit stopped it, and a refusal.

    *script* runs in a fresh interpreter with :data:`PARSER_ENV` as its
    entire environment, and CPU/memory limits go on its pid before its first
    byte is parsed (it blocks on stdin until ``communicate`` feeds it *body*).
    Where the limits cannot be put on, it is killed unfed and the third
    element is the refusal -- it never parses unbounded.
    """
    proc = _spawn(
        [sys.executable, "-I", "-c", script, *argv],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        env=dict(PARSER_ENV), start_new_session=os.name == "posix")
    try:
        if not _limits_set(proc.pid, cpu_s, memory_mb):
            try:
                proc.kill()
            except OSError:
                pass
            try:
                proc.communicate(timeout=wall_s)
            except Exception:
                pass
            return [], False, _LIMITS_REFUSAL
        try:
            output, _ = proc.communicate(body, timeout=wall_s)
            stopped = proc.returncode != 0
        except subprocess.TimeoutExpired:
            proc.kill()
            output, _ = proc.communicate()
            stopped = True
    finally:
        for handle in (proc.stdin, proc.stdout):
            try:
                if handle:
                    handle.close()
            except OSError:
                pass
    rows = []
    for line in output.decode("utf-8", errors="replace").splitlines():
        try:
            rows.append(json.loads(line))
        except ValueError:
            break  # the line the child was writing when it was stopped
    if any(row.get("error") == "MemoryError" for row in rows):
        stopped = True
    return rows, stopped, ""


def pdf_text(body: bytes) -> tuple[str, str]:
    """``(text, error)`` -- one of the two is empty."""
    try:
        import pypdf  # noqa: F401  (read in the child; here only: is it there)
    except Exception:
        return "", ("this is a PDF and the PDF reader (pypdf) is not installed here: "
                    'pip install "delfin-complat[office]" adds it')
    rows, stopped, refused = _read_in_child(
        body, _PDF_READER, [str(PDF_MAX_PAGES)],
        PDF_MAX_CPU_S, PDF_MAX_MEMORY_MB, PDF_MAX_WALL_S)
    if refused:
        return "", refused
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


def html_text(body: bytes) -> tuple[str, str]:
    """``(main text, error)`` of an HTML page, via trafilatura in the child.

    An empty text with no error means trafilatura found no main text: the
    caller falls back to the built-in density reader, which is how the answer
    is never worse than it was before trafilatura existed.
    """
    try:
        import trafilatura  # noqa: F401  (read in the child; here only: is it there)
    except Exception:
        return "", ("the main-text reader (trafilatura) is not installed here: "
                    'pip install "delfin-complat[agent]" adds it')
    rows, stopped, refused = _read_in_child(
        body, _HTML_READER, [],
        HTML_MAX_CPU_S, HTML_MAX_MEMORY_MB, HTML_MAX_WALL_S)
    if refused:
        return "", refused
    if stopped:
        return "", (f"the page was too expensive to parse (more than "
                    f"{HTML_MAX_CPU_S} s CPU, {HTML_MAX_MEMORY_MB} MB of memory "
                    f"or {HTML_MAX_WALL_S:.0f} s)")
    row = next((r for r in rows if "text" in r), None)
    if row is None:
        failed = next((r["error"] for r in rows if "error" in r), "")
        return "", (failed or "the HTML parser answered nothing")
    return row["text"], ""


#: A paragraph of an article is at least this long: nav labels, cookie
#: buttons and footer link lists are short one-liners; an article is made of
#: sentences. Nothing is returned unless at least this much long text was
#: found -- a page without such paragraphs has no article to extract, and
#: the caller keeps the whole page rather than a guess.
_DENSITY_MIN_PARA = 120
_DENSITY_MIN_KEEP = 500

#: The built-in reader under trafilatura: keep the long paragraphs (the
#: article), drop the short chrome lines before it, and stop where the
#: boilerplate tail begins.
def density_text(body: bytes) -> str:
    """Main text of an HTML page with no parser library, "" when none found.

    Deliberately crude: trafilatura (in the child above) is the reader, and
    this is the tier under it that still beats the whole page. Newlines in
    the markup are whitespace (as a browser reads them), so each text node
    becomes ONE line: an article paragraph is then a long line and nav,
    buttons and link lists are short ones. Short lines before the first long
    one are not kept; after it, three short lines in a row end the article
    (that run is where "Read next" and the footer start), so a heading --
    one short line between paragraphs -- survives. Script, style and
    noscript bodies never reach the text.
    """
    import html as _html
    import re as _re
    try:
        markup = body.decode("utf-8", errors="replace")
    except Exception:
        return ""
    text = _re.sub(r"<(script|style|noscript)[^>]*>.*?(?:</\1\s*>|\Z)", " ",
                   markup, flags=_re.DOTALL | _re.IGNORECASE)
    text = _re.sub(r"<[^>]+>", "\x00", text)
    text = _html.unescape(text)
    # One line per text node between tags, its internal whitespace collapsed
    # (a browser joins a paragraph written over several source lines).
    lines = [" ".join(seg.split()) for seg in text.split("\x00")]
    lines = [ln for ln in lines if ln]
    out: list[str] = []
    short_run = 0
    for ln in lines:
        if len(ln) >= _DENSITY_MIN_PARA:
            out.append(ln)
            short_run = 0
        elif out:
            short_run += 1
            if short_run >= 3:
                break
    if sum(len(ln) for ln in out) < _DENSITY_MIN_KEEP:
        return ""
    return "\n\n".join(out)


def main_text(body: bytes) -> str:
    """The article of an HTML page: trafilatura, else the density reader.

    ``""`` when neither finds an article -- the caller then keeps its own
    whole-page text, which is never worse than a wrong guess. A page from
    the web is untrusted input, so the parse runs in the limited child
    (:func:`_read_in_child`); a refused or failed child parse falls to the
    density reader, which is pure stdlib and cannot be blown up by the
    page.
    """
    text, _why = html_text(body)
    if text.strip():
        return text
    return density_text(body)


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
