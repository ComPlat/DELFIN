"""Document indexer — parses PDFs, Markdown, and text into a searchable JSON index."""

from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from delfin.common.paths import is_within

from . import bibliography as _bibliography


# ---------------------------------------------------------------------------
# PDF extraction
# ---------------------------------------------------------------------------

def _pdf_metadata(path: Path) -> dict:
    """The PDF's own metadata dictionary, or {}. Never raises.

    Separate from the text extraction because the two fail apart: a
    scanned PDF yields no text and still names itself, and a file with a
    damaged trailer yields text and no metadata.
    """
    try:
        from pypdf import PdfReader  # type: ignore
        return dict((PdfReader(str(path)).metadata or {}))
    except Exception:
        return {}


def _extract_pdf_text(
    path: Path, quiet: bool = False, report: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Extract text from a PDF file, one entry per page.

    Returns a list of ``{"page": int, "text": str}`` dicts. When nothing
    could be extracted, *report* (if given) is filled with ``reason`` — the
    caller needs to tell "no pypdf" from "scanned or DRM-protected PDF"
    apart, because both produce the same empty list and neither is a
    document.
    """
    try:
        from pypdf import PdfReader  # type: ignore
    except ImportError:
        if not quiet:
            print(f"  [skip] pypdf not installed — cannot index {path.name}", file=sys.stderr)
        if report is not None:
            report["reason"] = (
                "pypdf is not installed, so no text could be read from this "
                "PDF (pip install pypdf)"
            )
        return []

    try:
        reader = PdfReader(str(path))
        page_count = len(reader.pages)
    except Exception as exc:            # unreadable / encrypted / corrupt
        if report is not None:
            report["reason"] = f"PDF could not be opened: {type(exc).__name__}: {exc}"
        return []

    pages: list[dict[str, Any]] = []
    for i, page in enumerate(reader.pages):
        try:
            text = (page.extract_text() or "").strip()
        except Exception:
            text = ""
        if text:
            pages.append({"page": i + 1, "text": text})
    if not pages and report is not None:
        report["reason"] = (
            f"no text on any of the {page_count} page(s) — a scanned or "
            "image-only PDF needs OCR before it can be searched"
        )
    return pages


#: How long an indexed section may be. Taken from the corpus rather than
#: picked: the ORCA manual's own numbered sections have a median of about
#: 1500 characters and retrieve well, so a window of that order keeps a
#: paper's parts comparable to a manual's instead of competing with them
#: as one large blob.
_SECTION_TARGET = 2000


def _windows(text, target=_SECTION_TARGET):
    """Split *text* into parts of roughly *target* characters. Keeps all of it.

    Input: a run of text. Output: the same text, in order, in pieces.

    Split on paragraph boundaries and never inside one, so a part is
    something a reader can read. A single paragraph longer than the target
    is emitted whole rather than cut: an over-long part costs ranking,
    a cut sentence costs meaning.
    """
    parts = []
    buf = []
    size = 0
    for para in re.split(r"\n\s*\n", text):
        para = para.strip()
        if not para:
            continue
        if buf and size + len(para) > target:
            parts.append("\n\n".join(buf))
            buf, size = [], 0
        buf.append(para)
        size += len(para) + 2
    if buf:
        parts.append("\n\n".join(buf))
    return parts or ([text.strip()] if text.strip() else [])


def _chunk_pdf_into_sections(pages: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Split extracted PDF pages into sections based on numbered headings.

    Detects patterns like ``1 Introduction``, ``9.3.2 DFT Grids``,
    ``A.1 Appendix``, etc.
    """
    # Heading pattern: start of line, optional number(s), title text
    heading_re = re.compile(
        r"^(\d+(?:\.\d+)*(?:\.\d+)?|[A-Z](?:\.\d+)*)\s+"  # number like 9.3.2 or A.1
        r"([A-Z][A-Za-z0-9\s\-\/:,()&]+)$",                # title in mixed case
        re.MULTILINE,
    )

    if not pages:
        # No pages with text is NOT a one-section document with an empty
        # body. It used to be: the chunker emitted ``full_document`` with
        # ``text=""``, the document reported ``section_count: 1``, the "is
        # the manual indexed" check passed on the title alone, and every
        # search against it returned nothing, forever. The caller records
        # this as an indexing failure instead.
        return []

    full_text = "\n\n".join(
        f"--- PAGE {p['page']} ---\n{p['text']}" for p in pages
    )

    # Find all heading positions
    matches = list(heading_re.finditer(full_text))

    if not matches:
        # No headings found. This kept the first 12000 characters and
        # dropped the rest without saying so. The corpus measured here has
        # headings in every PDF, so this branch carried the fault unseen --
        # it was a test written for it, not a document, that found it.
        clean_text = re.sub(r"--- PAGE \d+ ---\n", "", full_text)
        return [
            {"section_id": f"part_{i + 1:03d}",
             "title": f"Part {i + 1}",
             "level": 0,
             "text": part}
            for i, part in enumerate(_windows(clean_text))
        ]

    sections: list[dict[str, Any]] = []

    # Everything before the first heading. It was dropped entirely, and in
    # a paper that is the title, the abstract and the introduction -- the
    # part most searches are aimed at.
    preamble = re.sub(r"--- PAGE \d+ ---\n?", "",
                      full_text[:matches[0].start()]).strip()
    for i, part in enumerate(_windows(preamble)):
        sections.append({
            "section_id": f"front_{i + 1:03d}",
            "title": "Front matter" if i == 0 else f"Front matter {i + 1}",
            "level": 0,
            "text": part,
        })

    for i, match in enumerate(matches):
        number = match.group(1)
        title = match.group(2).strip()
        level = number.count(".") + 1

        start = match.start()
        end = matches[i + 1].start() if i + 1 < len(matches) else len(full_text)
        section_text = full_text[start:end].strip()

        # Remove page markers
        section_text = re.sub(r"--- PAGE \d+ ---\n?", "", section_text)

        # Generate a clean section ID
        section_id = re.sub(r"[^a-z0-9]+", "_", f"ch{number}_{title}".lower()).strip("_")
        section_id = section_id[:80]

        # Split rather than truncate. The cap used to cut at 12000 and
        # append a "[... truncated]" marker, which is honest and still
        # unsearchable.
        for n, part in enumerate(_windows(section_text)):
            sections.append({
                "section_id": section_id if n == 0 else f"{section_id}_{n + 1}",
                "title": (f"{number} {title}" if n == 0
                          else f"{number} {title} ({n + 1})"),
                "level": level,
                "text": part,
            })

    return sections


# ---------------------------------------------------------------------------
# Markdown / text extraction
# ---------------------------------------------------------------------------

#: One Markdown heading: one to six hashes at the start of a line, then
#: whitespace and the title. Six is CommonMark's bound and also the shape
#: ``dashboard/chat_markdown.py`` renders (``_HEADING``), which is why it is
#: six and not the four this module used to accept.
#:
#: What this rule deliberately does NOT decide: block context, and indenting.
#: Both old rules read column 0 only, and neither gave a fenced code block,
#: an indented code block, a list item or an HTML block precedence over a
#: heading. Widening either would move text between sections on the corpus
#: this repository already searches -- ``^ {0,3}#`` adds README's 8 indented
#: ``# ── ...`` lines inside a shell snippet as headings, and dropping
#: fenced lines removes 7 sections from ``docs/USER_MANUAL.md``. Un-indexing
#: quoted text is a visible change to what the index stores, not a
#: deduplication, so it is left out of this one.
_MD_HEADING_RE = re.compile(r"^(#{1,6})[ \t]+(.*?)[ \t]*$", re.MULTILINE)


def _markdown_headings(text: str) -> list[tuple[int, int, str, int]]:
    """``(level, start, title, body_start)`` for each Markdown heading, in order.

    *start* is the offset of the heading line itself, so a caller that quotes
    the section with its heading can cut at *start*; *body_start* is the
    offset just past that line, for a caller that wants the body alone.

    One rule, two readers: ``_extract_markdown_sections`` here (what the
    search index stores) and ``agent.search_sources._markdown_sections``
    (what a question about DELFIN's own docs is answered from). They used to
    carry two rules -- one to four hashes with a required space, against any
    number of hashes and no space needed. On the 52 real Markdown files this
    repository searches the two found the same 815 headings, because 0 of
    those files has a fifth-level heading and 0 has a ``#`` with no space; so
    the split was invisible in the corpus and nobody could see it disagree.
    On a document that has one it disagrees twice: the index folded a fifth-
    or sixth-level heading into its parent (a passage under it could only be
    cited at the parent heading, and the id, title and anchor all named the
    parent), while the doc search minted ``#NotAHeading`` -- a paragraph in
    Markdown -- into a section and a ``file://...#notaheading`` anchor.
    """
    headings: list[tuple[int, int, str, int]] = []
    offset = 0
    for line in text.splitlines(keepends=True):
        heading = _MD_HEADING_RE.match(line)
        if heading:
            headings.append((len(heading.group(1)), offset,
                             heading.group(2).strip(), offset + len(line)))
        offset += len(line)
    return headings


def _extract_markdown_sections(path: Path) -> list[dict[str, Any]]:
    """Split a Markdown file into sections based on ``#`` headings."""
    text = path.read_text(encoding="utf-8", errors="replace")
    headings = _markdown_headings(text)

    if not headings:
        return [{
            "section_id": "full_document",
            "title": path.stem,
            "level": 0,
            "text": text[:12000],
        }]

    sections: list[dict[str, Any]] = []
    for i, (level, start, title, _body) in enumerate(headings):
        end = headings[i + 1][1] if i + 1 < len(headings) else len(text)
        section_text = text[start:end].strip()

        section_id = re.sub(r"[^a-z0-9]+", "_", title.lower()).strip("_")
        section_id = section_id[:80]

        if len(section_text) > 12000:
            section_text = section_text[:12000] + "\n[... truncated]"

        sections.append({
            "section_id": section_id,
            "title": title,
            "level": level,
            "text": section_text,
        })

    return sections


def _extract_text_sections(path: Path) -> list[dict[str, Any]]:
    """Read a plain text or RST file as a single section."""
    text = path.read_text(encoding="utf-8", errors="replace")
    if len(text) > 12000:
        text = text[:12000] + "\n[... truncated]"
    return [{
        "section_id": "full_document",
        "title": path.stem,
        "level": 0,
        "text": text,
    }]


# ---------------------------------------------------------------------------
# Index builder
# ---------------------------------------------------------------------------

_SUPPORTED_EXTENSIONS = {
    ".pdf": "pdf",
    ".md": "markdown",
    ".txt": "text",
    ".rst": "text",
}


def _discover_documents(literature_dir: Path) -> list[dict[str, str]]:
    """Discover indexable documents in the literature directory."""
    docs: list[dict[str, str]] = []
    for ext, doc_type in _SUPPORTED_EXTENSIONS.items():
        for path in sorted(literature_dir.rglob(f"*{ext}")):
            if path.name.startswith("."):
                continue
            # Generate doc_id from relative path
            rel = path.relative_to(literature_dir)
            doc_id = re.sub(r"[^a-z0-9]+", "_", str(rel.with_suffix("")).lower()).strip("_")
            docs.append({
                "path": str(path),
                "doc_id": doc_id,
                "title": path.stem.replace("_", " ").replace("-", " "),
                "type": doc_type,
            })
    return docs


def _discover_repo_docs(literature_dir: Path) -> list[dict[str, str]]:
    """Auto-discover DELFIN's own docs/ folder relative to the literature dir."""
    docs_dir = literature_dir.parent / "docs"
    if not docs_dir.is_dir():
        return []
    extra: list[dict[str, str]] = []
    for path in sorted(docs_dir.glob("*.md")):
        if path.name.startswith("."):
            continue
        doc_id = f"delfin_{path.stem}"
        extra.append({
            "path": str(path),
            "doc_id": doc_id,
            "title": f"DELFIN: {path.stem.replace('_', ' ')}",
            "type": "markdown",
        })
    return extra


def build_index(
    literature_dir: Path,
    extra_paths: list[dict[str, str]] | None = None,
    quiet: bool = False,
) -> dict:
    """Build the search index from documents in the literature directory.

    Automatically includes DELFIN's own ``docs/`` folder as well.

    Parameters
    ----------
    literature_dir : Path
        Root of the literature folder (e.g., ``DELFIN/literature/``).
    extra_paths : list, optional
        Additional documents outside the literature folder.
        Each entry: ``{"path": ..., "doc_id": ..., "title": ...}``.
    quiet : bool
        Suppress progress output (used when called from the dashboard).

    Returns
    -------
    dict
        The complete index structure.
    """
    doc_specs = _discover_documents(literature_dir)

    # Auto-include DELFIN's own docs/ folder
    doc_specs.extend(_discover_repo_docs(literature_dir))

    if extra_paths:
        for spec in extra_paths:
            p = Path(spec["path"]).expanduser()
            ext = p.suffix.lower()
            doc_type = _SUPPORTED_EXTENSIONS.get(ext, "text")
            doc_specs.append({
                "path": str(p),
                "doc_id": spec.get("doc_id", p.stem),
                "title": spec.get("title", p.stem),
                "type": doc_type,
            })

    documents: dict[str, Any] = {}
    failed: list[dict[str, Any]] = []

    def _fail(spec: dict, path: Path, reason: str) -> None:
        failed.append({
            "doc_id": spec.get("doc_id", ""),
            "title": spec.get("title", ""),
            "source_path": str(path),
            "reason": reason,
        })
        if not quiet:
            print(f"  [fail] {path.name}: {reason}", file=sys.stderr)

    for spec in doc_specs:
        path = Path(spec["path"])
        if not path.exists():
            if not quiet:
                print(f"  [skip] not found: {path}", file=sys.stderr)
            _fail(spec, path, "file not found")
            continue

        doc_type = spec.get("type", _SUPPORTED_EXTENSIONS.get(path.suffix.lower(), "text"))
        if not quiet:
            print(f"  indexing: {path.name} ({doc_type})", file=sys.stderr)

        report: dict[str, Any] = {}
        bib: dict[str, str] = {}
        if doc_type == "pdf":
            pages = _extract_pdf_text(path, quiet=quiet, report=report)
            sections_list = _chunk_pdf_into_sections(pages)
            # What the document says it is. A search result that cannot be
            # traced to a source is an assertion; with this it is a
            # citation the reader can check.
            bib = _bibliography.describe(
                _pdf_metadata(path),
                (pages[0].get("text", "") if pages else ""),
                spec["title"])
        elif doc_type == "markdown":
            sections_list = _extract_markdown_sections(path)
        else:
            sections_list = _extract_text_sections(path)

        # Deduplicate section IDs
        seen_ids: set[str] = set()
        for s in sections_list:
            base_id = s["section_id"]
            sid = base_id
            counter = 2
            while sid in seen_ids:
                sid = f"{base_id}_{counter}"
                counter += 1
            s["section_id"] = sid
            seen_ids.add(sid)

        sections = {s["section_id"]: s for s in sections_list}
        total_chars = sum(len(s["text"]) for s in sections.values())

        # Zero extracted characters is an indexing FAILURE, not a document
        # with nothing in it. Recorded WITH the reason, and kept out of
        # ``documents`` so nothing downstream can report it as present:
        # a present-and-empty entry answered "yes, indexed" to the manual
        # check and returned nothing to every search, permanently.
        if total_chars == 0:
            _fail(spec, path, report.get("reason")
                  or "no text could be extracted from this file")
            continue

        reference = _bibliography.reference(bib) if bib else ""
        documents[spec["doc_id"]] = {
            # The document's own title when it states one. What stood here
            # was the filename with its punctuation replaced, which is how
            # a paper came to be called "1 s2.0 S0021979724009044 main".
            "title": (bib.get("title") or spec["title"]),
            "bibliography": bib,
            "reference": reference,
            "source_path": str(path),
            "source_type": doc_type,
            "section_count": len(sections),
            "total_chars": total_chars,
            "source_mtime": _mtime(path),
            "sections": sections,
        }

    return {
        "version": 1,
        "built_at": datetime.now(timezone.utc).isoformat(),
        "document_count": len(documents),
        "documents": documents,
        # Named, with the reason. A file that produced nothing has to be
        # visible somewhere or the only symptom is a search that never
        # matches.
        "failed_documents": failed,
    }


def _mtime(path: Path) -> float:
    """Source mtime, or 0.0 when it cannot be read."""
    try:
        return float(path.stat().st_mtime)
    except OSError:
        return 0.0


def stale_documents(index: dict) -> list[dict[str, Any]]:
    """Indexed documents whose source changed or vanished since the build.

    ``built_at`` was written by both indexers and compared to nothing, so
    an answer from a section deleted from the source last month was
    byte-identical to a fresh hit. Every consumer that hands index content
    to a reader stamps this alongside it.
    """
    out: list[dict[str, Any]] = []
    for doc_id, doc in (index or {}).get("documents", {}).items():
        if not isinstance(doc, dict):
            continue
        src = doc.get("source_path") or ""
        if not src:
            continue
        path = Path(src)
        if not path.exists():
            out.append({"doc_id": doc_id, "source_path": src,
                        "reason": "source file no longer exists"})
            continue
        recorded = doc.get("source_mtime")
        if not recorded:
            # Indexed before mtimes were recorded — unknowable, not stale.
            continue
        current = _mtime(path)
        if current > float(recorded) + 1.0:
            out.append({"doc_id": doc_id, "source_path": src,
                        "reason": "source file changed after the index was built"})
    return out


def index_provenance(index: dict) -> dict[str, Any]:
    """What the caller needs to judge an answer from this index.

    Carried on every search and listing payload, INCLUDING an empty one:
    "nothing matched" and "there is nothing to match against" are the same
    sentence otherwise.
    """
    index = index or {}
    docs = index.get("documents", {}) or {}
    failures = [f for f in (index.get("failed_documents", []) or [])
                if isinstance(f, dict)]
    return {
        "built_at": index.get("built_at", ""),
        "document_count": len(docs),
        "section_count": sum(
            len((d or {}).get("sections", {}) or {}) for d in docs.values()
            if isinstance(d, dict)),
        "failed_documents": [
            {"doc_id": f.get("doc_id", ""), "reason": f.get("reason", "")}
            for f in failures
        ],
        "stale_documents": stale_documents(index),
    }


def get_default_index_path() -> Path:
    """Return the default index file path: ``~/.delfin/doc_index.json``."""
    return Path.home() / ".delfin" / "doc_index.json"


def shared_index_reason(path: Path, home: Path | None = None) -> str:
    """Why the index at *path* must not be written from this home, or "".

    People mode links each person's ``~/.delfin/doc_index.json`` to the
    account owner's index (remote_bootstrap.sh), so every person searches
    the same manuals. Written through that link, one person's agent would
    rewrite what every other person's agent reads. A link that leads out
    of the home is therefore read-only here; the owner's own file, or a
    person's own copy, is not a link out and stays writable.
    """
    try:
        if not path.is_symlink():
            return ""
        base = (home if home is not None else Path.home()).resolve()
        target = path.resolve()
    except (OSError, RuntimeError):
        return f"{path} could not be resolved, so it is not written"
    if is_within(path, base):
        return ""
    return (f"{path} is the shared literature index ({target}); it is "
            "read-only for this account. The account owner adds documents to it.")


def get_default_literature_dir() -> Path | None:
    """Try to find the literature/ directory relative to the DELFIN repo."""
    # Walk up from this file to find the repo root
    current = Path(__file__).resolve()
    for parent in current.parents:
        candidate = parent / "literature"
        if candidate.is_dir():
            return candidate
    return None


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> None:
    """CLI entry point: ``delfin-docs-index``."""
    parser = argparse.ArgumentParser(
        prog="delfin-docs-index",
        description="Build the DELFIN documentation search index from the literature/ folder.",
    )
    parser.add_argument(
        "--path",
        type=str,
        default=None,
        help="Path to the literature directory (default: auto-detect from repo).",
    )
    parser.add_argument(
        "--output", "-o",
        type=str,
        default=None,
        help="Output path for the index JSON (default: ~/.delfin/doc_index.json).",
    )
    parser.add_argument(
        "--extra",
        type=str,
        nargs="*",
        default=[],
        help="Additional file paths to index (e.g., ~/my_papers/review.pdf).",
    )
    args = parser.parse_args(argv)

    # Resolve literature directory
    if args.path:
        lit_dir = Path(args.path).expanduser().resolve()
    else:
        lit_dir = get_default_literature_dir()
        if lit_dir is None:
            print("Error: Could not find literature/ directory. Use --path to specify.", file=sys.stderr)
            sys.exit(1)

    if not lit_dir.is_dir():
        print(f"Error: {lit_dir} is not a directory.", file=sys.stderr)
        sys.exit(1)

    # Resolve output path
    output_path = Path(args.output).expanduser() if args.output else get_default_index_path()
    refused = shared_index_reason(output_path)
    if refused:
        print(f"Not written: {refused}", file=sys.stderr)
        sys.exit(1)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Extra paths
    extra = [{"path": p, "doc_id": Path(p).stem, "title": Path(p).stem} for p in (args.extra or [])]

    print(f"Indexing documents from: {lit_dir}", file=sys.stderr)
    index = build_index(lit_dir, extra_paths=extra or None)

    output_path.write_text(json.dumps(index, indent=2, ensure_ascii=False), encoding="utf-8")
    doc_count = index["document_count"]
    total_sections = sum(d["section_count"] for d in index["documents"].values())
    print(f"Index written to: {output_path}", file=sys.stderr)
    print(f"  {doc_count} document(s), {total_sections} section(s)", file=sys.stderr)
    for entry in index.get("failed_documents", []):
        print(f"  NOT indexed: {entry['source_path']} — {entry['reason']}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
