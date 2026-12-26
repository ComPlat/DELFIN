"""A pypdf the parent can import must also be visible to the PDF child.

Finding F4 (x2-14): ``_read_in_child`` starts the child with ``-I``, which
drops PYTHONPATH, the user site and the cwd. A pypdf reachable ONLY through
one of those (the parent imports it fine) was invisible to the child: on a
host without pypdf in site-packages the child exited on ImportError and
``pdf_text`` reported "the PDF is too expensive to read" — telling the user
to look for an HTML version of a perfectly ordinary PDF. On a host that DOES
have a site-packages pypdf the child read the PDF with that other pypdf
instead of the one the parent imported.

The test builds a minimal pypdf package under tmp_path (no real pypdf
needed), makes it importable in the parent through sys.path only — the
exact shape -I hides — and calls ``page_text.pdf_text`` on a small valid PDF.

RED on origin/main: the child does not see the parent's pypdf — it reports
the "too expensive to read" error where no site pypdf exists, or the other
pypdf's text where one does.
GREEN after: the child imports the package the parent found (its path is
passed as argv[2]) and returns its text.
CONTROL (passes on both): when the parent cannot import pypdf either,
pdf_text still says pypdf is not installed.
"""

from __future__ import annotations

import sys
from pathlib import Path

from delfin.agent import page_text


_FAKE_PYPDF = '''
"""Minimal stand-in for pypdf: one page whose text is fixed."""
class _Page:
    def extract_text(self):
        return "The fake pypdf reader saw the page."


class PdfReader:
    def __init__(self, stream):
        self.pages = [_Page()]
'''

_FAKE_TEXT = "The fake pypdf reader saw the page."


def _pdf() -> bytes:
    """A valid one-page PDF, the same shape the web-search test builds."""
    import zlib
    content = zlib.compress(b"BT /F1 12 Tf 72 720 Td (hello) Tj ET\n", 9)
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [5 0 R] /Count 1 >>",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
        (b"<< /Length %d /Filter /FlateDecode >>\nstream\n" % len(content)
         + content + b"\nendstream"),
        (b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
         b"/Contents 4 0 R /Resources << /Font << /F1 3 0 R >> >> >>"),
    ]
    out = b"%PDF-1.4\n"
    offsets = []
    for number, body in enumerate(objects, start=1):
        offsets.append(len(out))
        out += f"{number} 0 obj\n".encode() + body + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objects) + 1}\n0000000000 65535 f \n".encode()
    out += b"".join(f"{o:010d} 00000 n \n".encode() for o in offsets)
    out += (f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref}\n%%EOF\n").encode()
    return out


def _fake_package(root: Path) -> Path:
    pkg = root / "pypdf"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text(_FAKE_PYPDF, encoding="utf-8")
    return root


def test_the_child_imports_the_pypdf_the_parent_found_only_on_pythonpath(
        tmp_path, monkeypatch):
    """The fake pypdf sits ONLY at the front of sys.path, not in any site
    directory: a child started with -I does not see it unless the parent
    passes its location through."""
    monkeypatch.delitem(sys.modules, "pypdf", raising=False)
    site = _fake_package(tmp_path / "extra_site")
    monkeypatch.syspath_prepend(str(site))

    import pypdf  # resolves to the fake package under site
    assert Path(pypdf.__file__).resolve().is_relative_to(site.resolve())

    text, error = page_text.pdf_text(_pdf())
    assert not error, f"child could not read the PDF: {error!r}"
    assert _FAKE_TEXT in text, (
        "the child did not use the pypdf the parent imported: " + repr(text))


def test_no_pypdf_anywhere_still_says_it_is_not_installed(monkeypatch):
    """Control: when the parent cannot import pypdf either, the message is
    still the install hint, not the cost message."""
    monkeypatch.setitem(sys.modules, "pypdf", None)
    text, error = page_text.pdf_text(b"%PDF-1.4 ...")
    assert not text
    assert "pypdf" in error and "pip install" in error, error
