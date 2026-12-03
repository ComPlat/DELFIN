"""Read and write the user's text files without changing what they are.

Every write tool used ``Path.read_text`` and ``Path.write_text``. Both
are convenience wrappers with two behaviours that are wrong for a file
somebody else owns:

* ``read_text`` opens in universal-newline mode, so a CRLF file arrives
  as LF and is written back as LF. Editing one word in a Windows-authored
  ``.csv`` rewrote **every line ending in the file**, and the diff shown
  to the user was the one line that was meant to change.
* ``errors="replace"`` turns any byte that is not UTF-8 into U+FFFD, and
  the next write makes that permanent. ``café`` in a LaTeX file became
  ``caf<?>`` — on a line the diff displayed as unchanged context.

Both reproduced exactly as described.

And ``write_text`` truncates before it writes. A 2000-byte file whose
write raised partway through was left at **zero bytes**, with the
pre-image still only in memory and discarded by the error return — so
the undo journal had nothing either. That is the one case where the
journal is the last copy, and it is the case it does not cover.

The internal stores in this project already know all of this: the change
journal writes through a temporary file and ``os.replace``, with
``newline=""``. This module gives the user's own files the same
treatment, and adds the part the journal does not need — remembering how
the file was encoded and terminated so it can be put back that way.

The text handed out is always normalised to ``\\n`` with no BOM, because
that is what the model matches its edit strings against. The convention
travels alongside it and is re-applied on write.
"""

from __future__ import annotations

import dataclasses
import os
import tempfile
import threading
from pathlib import Path

# Tried in order. utf-8 first and strictly: a file that decodes as utf-8
# is utf-8, and guessing further would be worse than the guess it fixes.
# cp1252 before latin-1 because it is the Windows default the users of
# these files actually have, and it decodes the same byte range plus the
# printable 0x80-0x9F block that latin-1 turns into control characters.
_ENCODINGS: tuple[str, ...] = ("utf-8", "cp1252", "latin-1")

_BOM = "﻿"

#: Suffix -> the library that opens it, for the refusal's "do this instead".
_BINARY_ROUTES: dict[str, str] = {
    ".xlsx": "openpyxl", ".xlsm": "openpyxl", ".xltx": "openpyxl",
    ".xltm": "openpyxl",
    ".docx": "python-docx", ".pdf": "pypdf",
    ".ods": "odfpy", ".odt": "odfpy", ".pptx": "python-pptx",
    ".sqlite": "sqlite3", ".db": "sqlite3",
}


class BinaryWriteRefused(ValueError):
    """A text write was asked to replace a file that is not text.

    Raised by :func:`write_text_file` for an EXISTING container. The file
    is left untouched: the checks run before anything is created, so no
    temporary file and no truncation happen. ``kind`` names what was
    found and ``route`` the library that can change it, so a caller can
    pass both to the model instead of guessing.
    """

    def __init__(self, path: Path | str, kind: str) -> None:
        self.path = Path(path)
        self.kind = kind
        self.route = _BINARY_ROUTES.get(self.path.suffix.lower(), "")
        super().__init__(self.explain())

    def explain(self) -> str:
        """The sentence a model reads: what it hit, and what to do."""
        route = (f"open it with {self.route} in a script (through bash) and "
                 f"change it there" if self.route else
                 "open it with the library that owns the format in a script "
                 "(through bash) and change it there")
        return (
            f"refusing to overwrite '{self.path.name}' with text: it is a "
            f"{self.kind}, not a text file. Writing text over it would make "
            f"it unreadable by the program that owns the format. To change "
            f"it, {route}; to produce a text export, write a NEW file name "
            f"(for example '{self.path.stem}.csv') and leave this one intact."
        )


# A byte sequence that identifies a format which is NOT text, whatever it
# decodes to. latin-1 decodes every possible byte, so "it decodes" is no
# evidence at all: an `.xlsx` decodes to 5 KB of text that re-encodes to
# the same bytes, and the round trip therefore looks safe right up to the
# moment a writer replaces its content.
_MAGIC: tuple[tuple[bytes, str], ...] = (
    (b"PK\x03\x04", "zip container (Office document, ODF, .zip)"),
    (b"PK\x05\x06", "empty zip container"),
    (b"PK\x07\x08", "spanned zip container"),
    (b"%PDF-", "PDF"),
    (b"\x89PNG\r\n\x1a\n", "PNG image"),
    (b"\xff\xd8\xff", "JPEG image"),
    (b"GIF87a", "GIF image"),
    (b"GIF89a", "GIF image"),
    (b"RIFF", "RIFF container (WAV/AVI/WebP)"),
    (b"SQLite format 3\x00", "SQLite database"),
    (b"\x89HDF\r\n\x1a\n", "HDF5 file"),
    (b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1", "OLE2 container (.xls/.doc/.ppt)"),
    (b"\x1f\x8b", "gzip archive"),
    (b"BZh", "bzip2 archive"),
    (b"\xfd7zXZ\x00", "xz archive"),
    (b"7z\xbc\xaf\x27\x1c", "7z archive"),
    (b"Rar!\x1a\x07", "RAR archive"),
    (b"\x7fELF", "ELF executable"),
    (b"MZ\x90\x00", "Windows executable"),
)

# How much of the head is examined: the same 8 KiB grep and rg look at.
_HEAD_BYTES = 8192

# The bytes read_text_file last returned for a path, so the undo journal
# can record a byte-exact pre-image WITHOUT the writer having to pass
# anything through four call sites. The journal runs in the same call
# stack right after the write, and asks for the pre-image of the file the
# writer just read; before the write the answer is these bytes, after it
# they are deliberately dropped (see write_text_file), so a stale shape can
# never be used as a post-image. Keyed by the resolved path.
_PRE_READ: "dict[str, bytes]" = {}
_PRE_READ_LOCK = threading.Lock()
_PRE_READ_MAX = 256

# Pre-images staged by a writer for the journal to consume exactly once.
# Separate from ``_PRE_READ`` because the two answer different questions:
# ``_PRE_READ`` is "what the last read saw" (may go stale), ``_PENDING`` is
# "the bytes this write replaced" (valid only until someone records it).
_PENDING: "dict[str, bytes]" = {}


def _remember_read(path: Path | str, data: bytes) -> None:
    """Keep ``data`` as ``path``'s pre-image for the next journalled write."""
    try:
        key = str(Path(path).resolve())
    except OSError:
        key = str(path)
    with _PRE_READ_LOCK:
        if len(_PRE_READ) >= _PRE_READ_MAX and key not in _PRE_READ:
            _PRE_READ.clear()
        _PRE_READ[key] = bytes(data)


def last_read_bytes(path: Path | str) -> bytes:
    """The bytes ``read_text_file`` last returned for ``path``, or ``b""``.

    The writer read the file moments ago and the journal records the change
    moments later; between those two points this is the only copy of the
    pre-image. Empty when the file was not read through this module, in
    which case the journal falls back to re-encoding the text as before.
    """
    try:
        key = str(Path(path).resolve())
    except OSError:
        key = str(path)
    with _PRE_READ_LOCK:
        return _PRE_READ.get(key, b"")


def _forget_read(path: Path | str) -> None:
    try:
        key = str(Path(path).resolve())
    except OSError:
        key = str(path)
    with _PRE_READ_LOCK:
        _PRE_READ.pop(key, None)


def pre_write_bytes(path: Path | str) -> bytes:
    """The pre-image of a write that has just landed, for the journal.

    Consumed ONCE: the journal asks immediately after the write, and a
    second call for the same path gets ``b""`` rather than a pre-image
    from an earlier generation of the file. This is what makes an undo
    byte-exact for every writer without threading a new argument through
    each call site — and it is why the answer cannot simply be
    ``last_read_bytes``: that one is allowed to go stale, this one is not.
    """
    try:
        key = str(Path(path).resolve())
    except OSError:
        key = str(path)
    with _PRE_READ_LOCK:
        return _PENDING.pop(key, b"")


def _stage_pre_image(path: Path | str, data: bytes) -> None:
    """Publish ``data`` as ``path``'s pre-image until the journal takes it."""
    if not data:
        return
    try:
        key = str(Path(path).resolve())
    except OSError:
        key = str(path)
    with _PRE_READ_LOCK:
        if len(_PENDING) >= _PRE_READ_MAX and key not in _PENDING:
            _PENDING.clear()
        _PENDING[key] = bytes(data)


def binary_kind(data: bytes) -> str | None:
    """What makes ``data`` not text, or ``None`` when it may be text.

    Two independent signals, because either alone misses real files:

    * a KNOWN MAGIC NUMBER — an `.xlsx` starts with ``PK\\x03\\x04`` and
      contains no NUL in its first bytes from openpyxl, so a NUL-only test
      waved it through;
    * a NUL byte in the head, which is grep's rule and catches every
      binary format nobody listed above.

    The answer is a phrase naming the format where the magic number is
    known ("a zip container (Office document, ODF, .zip)") and "binary
    data (NUL bytes)" otherwise, so the refusal can name what it found.
    """
    head = data[:_HEAD_BYTES]
    if not head and not data:
        return None
    for magic, kind in _MAGIC:
        if head.startswith(magic):
            return kind
    if b"\x00" in head:
        return "binary data (NUL bytes)"
    return None


def binary_file_kind(path: Path | str) -> str | None:
    """``binary_kind`` of a file's head; ``None`` if unreadable or text."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(_HEAD_BYTES)
    except OSError:
        return None
    return binary_kind(head)


@dataclasses.dataclass(frozen=True)
class TextFile:
    """A file's content plus the three things a naive write destroys."""

    text: str
    """Normalised: LF line endings, no BOM. What edit strings match."""

    encoding: str
    newline: str
    """The file's own line ending: ``\\n``, ``\\r\\n`` or ``\\r``."""

    bom: bool

    #: The bytes this shape was READ from. Not part of the convention and
    #: not printed; kept so a writer can hand the undo journal a pre-image
    #: that is byte-exact, instead of one re-encoded in the convention of
    #: the file as it looks AFTER the write. Those differ: a cp1252 file
    #: whose new text needs UTF-8 comes back with every accented byte
    #: doubled by an undo, and a container replaced by text comes back as
    #: text. Both measured. ``repr=False`` keeps it out of logs and diffs.
    raw_bytes: bytes = dataclasses.field(default=b"", repr=False, compare=False)

    #: False → ``restore(self.text)`` does NOT reproduce ``raw_bytes``
    #: (a byte the encoding maps to U+FFFD, or mixed line endings). The
    #: text is still handed out — an edit may legitimately fix such a
    #: file — but a caller about to write it back unchanged is changing
    #: bytes nobody asked to change, and the journal must store the raw
    #: pre-image rather than the re-encoded text.
    lossless: bool = True

    def restore(self, text: str) -> str:
        """Put ``text`` back into this file's own convention."""
        out = text
        if self.newline != "\n":
            out = out.replace("\n", self.newline)
        if self.bom:
            out = _BOM + out
        return out


def _detect_newline(raw: str) -> str:
    """The dominant terminator, deciding ties towards the first one seen.

    A mixed file is a real thing (a patch applied to a CRLF file, a
    generator that forgot). Rewriting it wholesale to the majority is
    still a change nobody asked for, but it is the smaller one, and the
    alternative — tracking per line — is not worth its complexity here.
    """
    crlf = raw.count("\r\n")
    cr = raw.count("\r") - crlf
    lf = raw.count("\n") - crlf
    if crlf and crlf >= lf and crlf >= cr:
        return "\r\n"
    if cr and cr > lf:
        return "\r"
    return "\n"


def read_text_file(path: Path | str) -> TextFile:
    """Decode ``path`` without losing a byte and without translating.

    Raises ``UnicodeDecodeError`` only if no candidate encoding fits,
    which for the last candidate cannot happen — latin-1 maps every
    byte. A caller that wants to refuse binary content should check the
    content, not rely on a decode failure.
    """
    raw_bytes = Path(path).read_bytes()
    text = ""
    encoding = _ENCODINGS[-1]
    for candidate in _ENCODINGS:
        try:
            text = raw_bytes.decode(candidate)
            encoding = candidate
            break
        except UnicodeDecodeError:
            continue
    bom = text.startswith(_BOM)
    if bom:
        text = text[len(_BOM):]
    newline = _detect_newline(text)
    if newline != "\n":
        text = text.replace(newline, "\n")
    else:
        # A file that is mostly LF can still hold a stray CR.
        text = text.replace("\r\n", "\n")
    # Whether the normalised text can be put back byte-for-byte. latin-1
    # decodes ANY byte sequence, so a successful decode proves nothing
    # about the content — a `.xlsx` decodes, and writing that text back
    # destroys it. The round trip itself is the test with no exceptions:
    # bytes the encoding cannot represent come back as U+FFFD and do not
    # re-encode to the same bytes, and a file with mixed line endings
    # keeps only the dominant one. Both are real losses, and both used to
    # be discovered by the caller AFTER the write.
    shape = TextFile(text=text, encoding=encoding, newline=newline, bom=bom,
                     raw_bytes=raw_bytes)
    _remember_read(path, raw_bytes)
    if shape.restore(text).encode(encoding, errors="replace") == raw_bytes:
        return shape
    return dataclasses.replace(shape, lossless=False)


def write_text_file(
    path: Path | str, text: str, *, like: TextFile | None = None,
    allow_binary: bool = False,
) -> list[str]:
    """Write ``text`` atomically, in ``like``'s convention if given.

    Returns notes for anything the caller should pass on — currently one
    case: the new text could not be encoded the way the file was, so it
    was written as UTF-8. Changing a file's encoding is a real change
    and saying nothing about it is how the old code lost data.

    A file that is a CONTAINER (zip/Office, PDF, image, SQLite — see
    :func:`binary_kind`) is refused with :class:`BinaryWriteRefused`
    unless ``allow_binary`` is set. Every text writer in the agent comes
    through here, so the refusal holds for all of them at once and cannot
    be forgotten by a new caller. Measured 2026-11-30: `write_file` on the
    user's `namen.xlsx` announced "File overwritten" and the workbook was
    gone; the text round trip had looked exact because latin-1 decodes
    anything, so nothing downstream noticed.

    Atomic because a failed write must leave the previous content
    intact. The temporary file is created in the target's own directory
    so ``os.replace`` stays within one filesystem, and the original
    file's permission bits are carried over — a mode-0600 file must not
    come back readable by the whole group.
    """
    target = Path(path)
    notes: list[str] = []
    if not allow_binary and target.is_file():
        kind = binary_file_kind(target)
        if kind is not None:
            raise BinaryWriteRefused(target, kind)
    payload = like.restore(text) if like is not None else text
    encoding = like.encoding if like is not None else "utf-8"
    try:
        data = payload.encode(encoding)
    except UnicodeEncodeError:
        if encoding != "utf-8":
            data = payload.encode("utf-8")
            notes.append(
                f"{target.name} was {encoding} and the new text cannot be "
                f"written in it; the file is now UTF-8.")
        else:
            raise

    target.parent.mkdir(parents=True, exist_ok=True)
    mode: int | None = None
    try:
        mode = target.stat().st_mode & 0o7777
    except OSError:
        mode = None

    fd, tmp = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp",
                               dir=str(target.parent))
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        if mode is not None:
            os.chmod(tmp, mode)
        os.replace(tmp, target)
    except BaseException:
        # Including KeyboardInterrupt: a half-written temporary file left
        # beside the user's file is litter, and the point of the whole
        # exercise is that the original is still there.
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise
    # Hand the journal the bytes this write replaced: it records the change
    # immediately after this returns and consumes them exactly once. The
    # convention it would otherwise infer belongs to the NEW content, which
    # is how a cp1252 file came back from undo in UTF-8 and how a replaced
    # .xlsx came back as text. ``_forget_read`` keeps a stale read from
    # being mistaken for a later write's pre-image.
    _stage_pre_image(target, last_read_bytes(target))
    _forget_read(target)
    return notes


__all__ = ["BinaryWriteRefused", "TextFile", "binary_file_kind", "binary_kind",
           "last_read_bytes", "pre_write_bytes", "read_text_file",
           "write_text_file"]
