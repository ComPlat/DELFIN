"""Office file kinds, reading backends, paths and format refusals.

What a document is (by suffix and by its bytes), which library reads
it, the one error type every office operation raises, and the
refusals that name the conversion when a format has no reader here.

Moved unchanged out of ``delfin/agent/office.py``, which re-exports
every name, so ``from delfin.agent.office import X`` keeps working.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional


# Reading caps. A spreadsheet can be a million rows; the point of the
# read path is to let the model see the shape and the region it asked
# for, not to pour the file into the context window.
DEFAULT_MAX_ROWS = 200
DEFAULT_MAX_COLS = 40
MAX_TEXT_CHARS = 20000

SPREADSHEET_SUFFIXES = frozenset({".xlsx", ".xlsm", ".xltx", ".xltm"})
CSV_SUFFIXES = frozenset({".csv", ".tsv"})
PDF_SUFFIXES = frozenset({".pdf"})
WORD_SUFFIXES = frozenset({".docx"})
# OpenDocument. LibreOffice is the office suite of a great many public
# authorities and universities, so .ods and .odt arrive as ordinary
# attachments rather than as exotica. Reading only: see
# _CONVERSION_ROUTES for why writing them is refused instead of faked.
ODS_SUFFIXES = frozenset({".ods"})
ODT_SUFFIXES = frozenset({".odt"})

DOCUMENT_SUFFIXES = (
    SPREADSHEET_SUFFIXES | CSV_SUFFIXES | PDF_SUFFIXES | WORD_SUFFIXES
    | ODS_SUFFIXES | ODT_SUFFIXES
)

# Formats there is no reader for, mapped to the format a conversion has
# to produce. Deliberately NOT readers: every one of these has a parser
# somewhere that will return rows for most files and mangle the rest,
# and a wrong table out of an administrative file is worse than no
# table, because nothing about it looks wrong afterwards.
_CONVERSION_ROUTES: dict[str, tuple[str, str]] = {
    ".xls": ("legacy Excel workbook (BIFF, Excel 97-2003)", "xlsx"),
    ".xlt": ("legacy Excel template (BIFF, Excel 97-2003)", "xlsx"),
    ".doc": ("legacy Word document (Word 97-2003)", "docx"),
}

#: The one install line for every document backend. The [office] extra
#: carries all of them; [agent] carries openpyxl, pypdf, python-docx and
#: reportlab but not formulas or odfpy (EUPL / GPL, kept out of an agent
#: install), so a missing backend always points here. The distribution is
#: ``delfin-complat``: ``pip install delfin[office]`` installs an unrelated
#: project from the package index.
OFFICE_INSTALL_COMMAND = 'pip install "delfin-complat[office]"'

# Suffix -> (import name, distribution name). The distribution name is
# what the user has to install, and it differs from the import name for
# python-docx, which is the classic reason a "just pip install docx"
# hint sends someone to an unrelated package.
_BACKENDS: dict[str, tuple[str, str]] = {
    "spreadsheet": ("openpyxl", "openpyxl"),
    "pdf": ("pypdf", "pypdf"),
    "word": ("docx", "python-docx"),
    "csv": ("csv", ""),  # standard library
    # Reading a PDF and producing one are different libraries: pypdf
    # takes existing pages apart and puts them together, but it does not
    # lay out text. Writing a page needs reportlab.
    "pdf_write": ("reportlab", "reportlab"),
    # OpenDocument (.ods/.odt). The import name is 'odf' and the package
    # is 'odfpy' — the same trap python-docx sits in, which is why the
    # distribution name is carried separately.
    "opendocument": ("odf", "odfpy"),
}


class OfficeError(RuntimeError):
    """A document operation failed for a reason worth reporting verbatim."""


# ---------------------------------------------------------------------------
# Backends and file kinds
# ---------------------------------------------------------------------------


def _pymupdf():
    """PyMuPDF under its own name, falling back to the historical ``fitz``.

    1.28 deprecates ``import fitz`` with a warning on every import and will
    remove it; asking for ``pymupdf`` first keeps both working. The
    interpreter's C++ runtime is mapped first (``native_libs``), so the
    wheel cannot load an older one from ``LD_LIBRARY_PATH`` for the
    whole process.
    """
    from ..native_libs import prefer_own_libstdcxx
    prefer_own_libstdcxx()
    try:
        import pymupdf
        return pymupdf
    except ImportError:
        import fitz
        return fitz

def document_kind(path: Any) -> Optional[str]:
    """The handling family of *path*, or None if there is no reader.

    ``spreadsheet`` / ``csv`` / ``pdf`` / ``word`` /
    ``opendocument_sheet`` / ``opendocument_text``. The OpenDocument
    kinds are separate from ``spreadsheet`` and ``word`` on purpose:
    they can be read but not written, and letting them share a kind
    would send an .ods into openpyxl, which fails with a message about
    a broken ZIP rather than about the format.
    """
    suffix = Path(str(path)).suffix.lower()
    if suffix in SPREADSHEET_SUFFIXES:
        return "spreadsheet"
    if suffix in CSV_SUFFIXES:
        return "csv"
    if suffix in PDF_SUFFIXES:
        return "pdf"
    if suffix in WORD_SUFFIXES:
        return "word"
    if suffix in ODS_SUFFIXES:
        return "opendocument_sheet"
    if suffix in ODT_SUFFIXES:
        return "opendocument_text"
    return None


def backend_available(kind: str) -> bool:
    """True if the library backing *kind* can be imported right now."""
    entry = _BACKENDS.get(kind)
    if entry is None:
        return False
    import importlib
    try:
        importlib.import_module(entry[0])
        return True
    except Exception:
        return False


def available_backends() -> dict[str, bool]:
    """Availability of every backend, for diagnostics and tool gating."""
    return {kind: backend_available(kind) for kind in _BACKENDS}


def have_office_support() -> bool:
    """True if at least one non-stdlib document backend is importable.

    The tool surface is gated on this: advertising a spreadsheet tool on
    a machine without ``openpyxl`` only buys a tool call that fails.
    """
    return any(
        backend_available(kind)
        for kind in ("spreadsheet", "pdf", "word", "opendocument")
    )


def _require(kind: str) -> Any:
    """Import the backend for *kind* or raise a fixable error."""
    entry = _BACKENDS.get(kind)
    if entry is None:
        raise OfficeError(f"unknown document kind {kind!r}")
    import importlib
    try:
        return importlib.import_module(entry[0])
    except Exception as exc:
        dist = entry[1] or entry[0]
        raise OfficeError(
            f"{kind} support needs the '{dist}' package, which is not "
            f"installed ({exc}). Install it with "
            f"{OFFICE_INSTALL_COMMAND} or 'pip install {dist}'."
        ) from exc


def _near_miss(p: Path) -> str:
    """Names in the same folder that differ from ``p`` only slightly.

    A miss that is only a matter of case cost a real session a whole
    round: the agent asked for ``kostenstellen.xlsx``, the folder held
    ``Kostenstellen.xlsx``, and the answer repeated the path back without
    mentioning the file sitting beside it. On a backend where the first
    token takes tens of seconds, re-listing the directory is expensive.

    Naming it is not the same as opening it. The caller still gets an
    error and still has to ask again with the right name -- on someone's
    real records the difference between two similar filenames can be last
    year's ledger and this one, so the correction stays theirs to make.
    """
    try:
        siblings = [c.name for c in p.parent.iterdir() if c.is_file()]
    except OSError:
        return ""
    want = p.name.lower()
    exact_case = [n for n in siblings if n.lower() == want]
    if exact_case:
        return exact_case[0]
    import difflib
    close = difflib.get_close_matches(want, [n.lower() for n in siblings],
                                      n=1, cutoff=0.75)
    if not close:
        return ""
    return next(n for n in siblings if n.lower() == close[0])


def _resolve(path: Any, *, must_exist: bool = True) -> Path:
    p = Path(str(path)).expanduser()
    if must_exist and not p.exists():
        hint = _near_miss(p)
        if hint:
            raise OfficeError(
                f"file not found: {p} — the folder does have {hint!r}. "
                f"Ask again with that exact name if you meant it.")
        raise OfficeError(f"file not found: {p}")
    if must_exist and p.is_dir():
        raise OfficeError(f"{p} is a directory, not a document")
    return p


# ---------------------------------------------------------------------------
# What a file really is, and what to do when it is not readable here
# ---------------------------------------------------------------------------
#
# A suffix is a claim, not evidence. Two cases turn up constantly in
# administrative mail and both end in a wrong table rather than an
# error: a report exported by a web system arrives as an HTML table
# named ``.xls``, and a workbook someone "saved as .ods" is an .xlsx
# underneath. Parsers meet those with a best effort — a row count, some
# plausible values — so the refusals below name what the bytes actually
# are instead of what the name says.

_CONTAINER_LABELS: dict[str, str] = {
    "ole2": "a legacy Microsoft Office document (OLE2/BIFF)",
    "xlsx": "an .xlsx workbook (Office Open XML)",
    "docx": "a .docx document (Office Open XML)",
    "ods": "an OpenDocument spreadsheet",
    "odt": "an OpenDocument text document",
    "odf": "an OpenDocument file",
    "zip": "a ZIP archive",
    "pdf": "a PDF",
    "html": "an HTML page or table",
    "xml": "an XML file",
    "text": "plain text",
}


def _zip_container_kind(path: Path) -> str:
    """Which OOXML/OpenDocument flavour a ZIP holds, or ``"zip"``."""
    import zipfile
    try:
        with zipfile.ZipFile(path) as archive:
            names = set(archive.namelist())
            if "mimetype" in names:
                try:
                    mime = archive.read("mimetype").decode("ascii", "replace")
                except Exception:
                    mime = ""
                if mime.endswith("spreadsheet"):
                    return "ods"
                if mime.endswith("text"):
                    return "odt"
                if "opendocument" in mime:
                    return "odf"
            if any(n.startswith("xl/") for n in names):
                return "xlsx"
            if any(n.startswith("word/") for n in names):
                return "docx"
    except Exception:
        return "zip"
    return "zip"


def container_kind(path: Any) -> str:
    """What *path* holds, judged by its bytes. ``""`` when undecidable.

    Cheap on purpose: the first few kilobytes decide, because this runs
    on the refusal path where the alternative is a wrong answer, not on
    a hot loop.
    """
    p = Path(str(path))
    try:
        with open(p, "rb") as fh:
            head = fh.read(4096)
    except OSError:
        return ""
    # Four bytes, not the full eight of the OLE2 signature: a file that
    # was truncated in transit still has to be named for what it was,
    # rather than falling through to "plain text".
    if head.startswith(b"\xd0\xcf\x11\xe0"):
        return "ole2"
    if head.startswith(b"%PDF"):
        return "pdf"
    if head.startswith(b"PK\x03\x04"):
        return _zip_container_kind(p)
    probe = head.lstrip()[:512].lower()
    if (probe.startswith(b"<!doctype html") or probe.startswith(b"<html")
            or b"<table" in probe):
        return "html"
    if probe.startswith(b"<?xml"):
        return "xml"
    if b"\x00" in head:
        return ""
    return "text" if head else ""


_LIBREOFFICE_HINT = (
    "libreoffice --headless --convert-to {target} --outdir <directory> "
    "\"{name}\"")


def _mismatch_note(path: Path, expected: tuple[str, ...]) -> str:
    """A sentence naming the real format when it is not the expected one.

    Empty when the bytes match the suffix or cannot be judged, so a
    caller can append it unconditionally.
    """
    found = container_kind(path)
    if not found or found in expected:
        return ""
    label = _CONTAINER_LABELS.get(found, f"a {found} file")
    return (
        f" Note that {path.name} does not hold what its name claims: the "
        f"bytes are {label}. Exports from web systems are routinely named "
        "for a format they are not, so convert or rename it to match what "
        "it really is before reading it.")


def _refuse_unreadable_format(path: Path) -> None:
    """Raise for a format with no reader, naming the conversion route.

    Reached before any parser sees the file. The message has to carry
    the whole way out, because the caller cannot look the command up:
    which format to convert to, and one command that does it.
    """
    suffix = path.suffix.lower()
    entry = _CONVERSION_ROUTES.get(suffix)
    if entry is None:
        return
    label, target = entry
    expected = ("ole2",) if suffix in (".xls", ".xlt", ".doc") else ()
    raise OfficeError(
        f"{path.name} is a {label}. There is no reader for it here, and "
        "nothing guesses at the bytes: a legacy Office file taken apart by "
        "the wrong parser gives back content that looks right and is not. "
        f"Convert it to .{target} once and read the result — "
        + _LIBREOFFICE_HINT.format(target=target, name=path.name)
        + f" — or open it and use 'Save as' with the .{target} format."
        + _mismatch_note(path, expected))


def _refuse_unwritable_format(path: Path, *, what: str) -> None:
    """Raise for a format this module reads but cannot write."""
    suffix = path.suffix.lower()
    if suffix in _CONVERSION_ROUTES:
        label, target = _CONVERSION_ROUTES[suffix]
        raise OfficeError(
            f"{path.name} is a {label}, which is neither read nor written "
            f"here. Work in .{target} instead: convert the original once — "
            + _LIBREOFFICE_HINT.format(target=target, name=path.name)
            + f" — and produce a .{target} as the result.")
    kind = document_kind(path)
    if kind == "opendocument_sheet":
        raise OfficeError(
            f"{path.name} is an OpenDocument spreadsheet. It can be read "
            f"here but not written, so {what} would either fail or produce "
            "a file that is no longer an .ods. Convert it to .xlsx first — "
            + _LIBREOFFICE_HINT.format(target="xlsx", name=path.name)
            + " — change that, and convert back if the .ods is what has to "
            "be delivered.")
    if kind == "opendocument_text":
        raise OfficeError(
            f"{path.name} is an OpenDocument text document. It can be read "
            f"here but not written, so {what} is not possible. Convert it "
            "to .docx first — "
            + _LIBREOFFICE_HINT.format(target="docx", name=path.name)
            + " — and work on that.")
    _refuse_unreadable_format(path)
