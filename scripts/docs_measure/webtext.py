"""The website as text: what a visitor reads, including alt, aria and SVG text.

A claim hidden in an image's alt text or in an SVG ``<text>`` is still a claim
(MEASURE W1 gaming route), so attribute text counts as page text here.
"""
from __future__ import annotations

import html.parser
import re
from pathlib import Path

from . import mdtext

_ATTRS = ("alt", "aria-label", "title", "content")
_SKIP = {"script", "style"}
_BLOCK = {"p", "h1", "h2", "h3", "h4", "li", "div", "section", "figure",
          "figcaption", "td", "th", "span", "a", "b", "code", "text", "button"}


class _Text(html.parser.HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.rows: list[tuple[int, str]] = []
        self._skip = 0
        self._buf: list[str] = []
        self._line = 1
        self.stack: list[tuple[str, dict]] = []

    def _flush(self) -> None:
        t = re.sub(r"\s+", " ", "".join(self._buf)).strip()
        if t:
            self.rows.append((self._line, t))
        self._buf = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.stack.append((tag, a))
        if tag in _SKIP:
            self._skip += 1
            return
        if tag == "meta" and a.get("name") not in ("description",) and \
                a.get("property") not in ("og:description", "og:title"):
            a = {}
        for key in _ATTRS:
            v = (a.get(key) or "").strip()
            if v and (key != "content" or tag == "meta"):
                self.rows.append((self.getpos()[0], v))
        if tag in _BLOCK or tag == "br":
            self._flush()
            self._line = self.getpos()[0]

    def handle_endtag(self, tag):
        if self.stack:
            self.stack.pop()
        if tag in _SKIP:
            self._skip = max(0, self._skip - 1)
            return
        if tag in _BLOCK:
            self._flush()
            self._line = self.getpos()[0]

    def handle_data(self, data):
        if not self._skip:
            if not "".join(self._buf).strip():
                self._line = self.getpos()[0]
            self._buf.append(data)


def html_text(text: str) -> list[tuple[int, str]]:
    """``(line, text)`` blocks a visitor can read on one HTML page."""
    p = _Text()
    p.feed(text)
    p._flush()
    return p.rows


_JS_STR_RE = re.compile(r"""'((?:[^'\\\n]|\\.)*)'|"((?:[^"\\\n]|\\.)*)"|`((?:[^`\\]|\\.)*)`""")


def js_strings(text: str, min_words: int = 3) -> list[tuple[int, str]]:
    """String literals of a script that read as text (``min_words`` or more)."""
    out: list[tuple[int, str]] = []
    for m in _JS_STR_RE.finditer(text):
        s = next(g for g in m.groups() if g is not None)
        s = re.sub(r"<[^>]+>", " ", s.replace("\\'", "'").replace('\\"', '"'))
        s = re.sub(r"\s+", " ", s).strip()
        if len(s.split()) >= min_words:
            out.append((text.count("\n", 0, m.start()) + 1, s))
    return out


def site_texts(root: Path) -> list[tuple[str, int, str]]:
    """``(file, line, text)`` over the published pages and their content script.

    Text inside a claim region of a page (the ledger's generated text) is left
    out, as it is in Markdown."""
    web = root / "website"
    out: list[tuple[str, int, str]] = []
    for name in ("index.html", "framework.html"):
        p = web / name
        if p.exists():
            page = mdtext.unclaimed(p.read_text(encoding="utf-8"))
            out += [(f"website/{name}", no, t) for no, t in html_text(page)]
    p = web / "content.js"
    if p.exists():
        out += [("website/content.js", no, t)
                for no, t in js_strings(p.read_text(encoding="utf-8"))]
    return out


def _section_html(page: str, start_pat: str) -> str:
    m = re.search(start_pat, page)
    if not m:
        return ""
    end = page.find("</section>", m.end())
    return page[m.start(): end if end >= 0 else len(page)]


def first_screen(root: Path) -> str:
    """W2's reader input: the hero and the first section, as a visitor reads them.

    The workflow cards of the first section are filled by content.js at load,
    so their strings are part of what the visitor sees there.
    """
    page = (root / "website" / "index.html").read_text(encoding="utf-8")
    parts = [_section_html(page, r'<section class="hero'),
             _section_html(page, r'<section[^>]*id="science"')]
    lines = [t for part in parts for _, t in html_text(part)]
    js = (root / "website" / "content.js").read_text(encoding="utf-8")
    m = re.search(r"workflow\s*:\s*\[", js)
    if m:
        end = js.find("],", m.end())
        lines += [t for _, t in js_strings(js[m.end():end], min_words=2)]
    seen: set[str] = set()
    uniq = [t for t in lines if not (t in seen or seen.add(t))]
    return "\n".join(uniq)


def first_load(root: Path, page: str = "index.html") -> dict:
    """W4 (static part): bytes of the page and the local files its tags load,
    and the number of loads from another origin (scripts, styles, images,
    fonts). Assets fetched by a script at run time are not seen here; the
    headless browser run is the full measure."""
    web = root / "website"
    text = (web / page).read_text(encoding="utf-8")
    loads = re.findall(r"""<(?:script|img|source|video|audio|iframe)\b[^>]*\bsrc=["']([^"']+)["']""", text)
    loads += re.findall(r"""<link\b[^>]*\bhref=["']([^"']+)["']""", text)
    external = sorted({u for u in loads if u.startswith(("http://", "https://", "//"))})
    # An asset is one count: a CDN URL with a cache-busting ?query is
    # external, and stripping the query would otherwise leave it in `local`
    # too (subtracting the unstripped `external` can never remove it).
    local = sorted({u.split("#", 1)[0].split("?", 1)[0]
                    for u in loads if not u.startswith(("http://", "https://", "//"))})
    size = len(text.encode("utf-8")) + sum(
        (web / u).stat().st_size for u in local if (web / u).is_file())
    return {"bytes": size, "local_files": len(local) + 1, "external_loads": len(external),
            "external": external}
