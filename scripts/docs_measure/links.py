"""R5 / W3: broken links and anchors in the docs, and links that die on PyPI.

Three counts, each a list of named rows so a failure says where:

* ``broken`` -- a repository-relative link (Markdown or HTML ``href``/``src``)
  whose file does not exist, or whose ``#anchor`` is no heading of the file;
  a same-file ``#anchor`` that is no heading; a ``github.com/ComPlat/DELFIN``
  link (``#anchor``, ``blob/main/<file>#anchor``) whose file or heading is not
  in this tree. Pinned links (``blob/<sha>/``) are website/check_pages.py's.
* ``pypi_dead`` -- README.md is the PyPI long description (pyproject
  ``readme``). PyPI renders it with no base URL, so every repository-relative
  link and image in it is dead there.
* ``website_readme_anchors`` -- website links into README headings that do
  not resolve (W3 "0 README anchors unresolved").
"""
from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import unquote

from . import mdtext

_MD_LINK_RE = re.compile(r"(!?)\[(?:[^\[\]]|\[[^\]]*\])*\]\(\s*<?([^)\s>]+)>?(?:\s+\"[^\"]*\")?\s*\)")
_HTML_LINK_RE = re.compile(r"""\b(?:href|src)\s*=\s*["']([^"']+)["']""")
_CODE_SPAN_RE = re.compile(r"(`+).+?\1")
_REPO_URL_RE = re.compile(
    r"^https?://github\.com/ComPlat/DELFIN(?:/(?:blob|tree)/main/([^#?]*))?/?(?:#(.*))?$")
_EXTERNAL = ("http://", "https://", "mailto:", "data:", "ftp://")


def links_of(text: str) -> list[tuple[int, str]]:
    """``(line, target)`` of every Markdown and HTML link outside code."""
    out: list[tuple[int, str]] = []
    for ln in mdtext.lines(text):
        if ln.fenced:
            continue
        t = _CODE_SPAN_RE.sub("", ln.text)
        out += [(ln.no, m.group(2)) for m in _MD_LINK_RE.finditer(t)]
        out += [(ln.no, m.group(1)) for m in _HTML_LINK_RE.finditer(t)]
    return out


def _is_relative(target: str) -> bool:
    return not target.startswith(_EXTERNAL) and not target.startswith("#")


def _anchor_ok(root: Path, rel: str, anchor: str, cache: dict) -> bool:
    if not anchor or not rel.lower().endswith((".md", ".markdown")):
        return True
    if rel not in cache:
        p = root / rel
        cache[rel] = mdtext.anchors(p.read_text(encoding="utf-8", errors="replace"))
    return unquote(anchor).lower() in {a.lower() for a in cache[rel]}


def check_file(root: Path, rel: str, cache: dict | None = None) -> list[str]:
    """Broken links of one Markdown file, as ``rel:line: target (why)`` rows."""
    cache = {} if cache is None else cache
    path = root / rel
    text = path.read_text(encoding="utf-8", errors="replace")
    bad: list[str] = []
    for no, target in links_of(text):
        where = f"{rel}:{no}: {target}"
        repo = _REPO_URL_RE.match(target)
        if repo:
            file_rel, anchor = repo.group(1) or "README.md", repo.group(2) or ""
            if not (root / file_rel).exists():
                bad.append(f"{where} (no such file on this tree)")
            elif not _anchor_ok(root, file_rel, anchor, cache):
                bad.append(f"{where} (no heading #{anchor} in {file_rel})")
            continue
        if target.startswith("#"):
            if not _anchor_ok(root, rel, target[1:], cache):
                bad.append(f"{where} (no heading in this file)")
            continue
        if not _is_relative(target):
            continue
        file_part, _, anchor = target.partition("#")
        file_part = file_part.split("?", 1)[0]
        dest = (path.parent / unquote(file_part)).resolve()
        try:
            dest_rel = dest.relative_to(root.resolve()).as_posix()
        except ValueError:
            bad.append(f"{where} (leaves the repository)")
            continue
        if not dest.exists():
            bad.append(f"{where} (no such file)")
        elif dest.is_file() and not _anchor_ok(root, dest_rel, anchor, cache):
            bad.append(f"{where} (no heading #{anchor} in {dest_rel})")
    return bad


def pypi_dead(root: Path, readme: str = "README.md") -> list[str]:
    """Links of the PyPI long description that need a repository to resolve."""
    text = (root / readme).read_text(encoding="utf-8", errors="replace")
    return [f"{readme}:{no}: {t}" for no, t in links_of(text) if _is_relative(t)]


def doc_files(root: Path) -> list[str]:
    """The Markdown set R5 checks: README, every docs/ page, package READMEs."""
    out = ["README.md"]
    out += sorted(p.relative_to(root).as_posix() for p in (root / "docs").rglob("*.md"))
    out += sorted(p.relative_to(root).as_posix()
                  for p in (root / "delfin").rglob("README.md"))
    return out


def website_readme_anchors(root: Path) -> list[str]:
    """Website links into this repository's Markdown whose heading is gone."""
    bad: list[str] = []
    cache: dict = {}
    for page in sorted((root / "website").glob("*.html")) + sorted(
            (root / "website").glob("*.js")):
        text = page.read_text(encoding="utf-8", errors="replace")
        for m in re.finditer(r"""https?://github\.com/ComPlat/DELFIN[^"'\s)<>]*""", text):
            repo = _REPO_URL_RE.match(m.group(0))
            if not repo or not repo.group(2):
                continue
            file_rel = repo.group(1) or "README.md"
            if not (root / file_rel).exists() or not _anchor_ok(
                    root, file_rel, repo.group(2), cache):
                no = text.count("\n", 0, m.start()) + 1
                bad.append(f"website/{page.name}:{no}: {m.group(0)}")
    return bad


def measure(root: Path) -> dict:
    """All three counts with their rows."""
    cache: dict = {}
    broken: list[str] = []
    for rel in doc_files(root):
        broken += check_file(root, rel, cache)
    dead = pypi_dead(root)
    web = website_readme_anchors(root)
    return {"broken": len(broken), "broken_rows": broken,
            "pypi_dead": len(dead), "pypi_dead_rows": dead,
            "website_readme_anchors": len(web), "website_readme_anchor_rows": web}


_PIN_RE = re.compile(r"https?://github\.com/ComPlat/DELFIN/(?:blob|tree)/([0-9a-f]{7,40})/([^\"'#?\s<>)]*)")


def pins(root: Path) -> dict:
    """W3: pinned website source links -- age of each pin (days, commit date
    to the tree's HEAD date) and pinned paths that no longer exist here."""
    import subprocess

    def date(rev: str) -> int:
        """HEAD or pin commit date as unix seconds.

        A pin whose date cannot be read is a measurement failure, never
        age 0: 0 would report the pin as brand new (the opposite of what
        a pin measures).  The digit check is stricter than an emptiness
        check -- git printing garbage is as unreadable as printing
        nothing (coverage.py's child-failure rule: raise with the reason).
        """
        res = subprocess.run(["git", "-C", str(root), "show", "-s", "--format=%ct", rev],
                             capture_output=True, text=True)
        out = res.stdout.strip()
        if res.returncode != 0 or not out.isdigit():
            raise RuntimeError(
                "pin age unreadable for %s: git exited %d, stderr: %s"
                % (rev, res.returncode, (res.stderr or "").strip()[-300:]))
        return int(out)

    # Collect the pins first: a tree with no pin has no age to measure and
    # is not required to be a git repository (the deterministic verb's own
    # control test drives it on plain trees).  With a pin, both the pin's
    # and HEAD's dates are read and either failure is a named error.
    found = [(page.name, sha, path)
             for page in sorted((root / "website").glob("*.html"))
             for sha, path in _PIN_RE.findall(page.read_text(encoding="utf-8"))]
    if not found:
        return {"pin_age_days": 0, "pins": {},
                "pinned_paths_missing_on_this_tree": []}
    head = date("HEAD")
    shas: dict[str, int] = {}
    gone: list[str] = []
    for page_name, sha, path in found:
        if sha not in shas:
            shas[sha] = round((head - date(sha)) / 86400)
        if path and not (root / path.rstrip("/")).exists():
            gone.append(f"website/{page_name}: {path} (pinned at {sha[:9]})")
    return {"pin_age_days": max(shas.values()), "pins": shas,
            "pinned_paths_missing_on_this_tree": sorted(set(gone))}
