"""M1: how much of the product the manual names; R4: nothing lost in a move.

M1 -- a name counts as covered when it appears in a code span (inline or
fenced) of the manual chapter that owns its family (:data:`OWNERS`, matched
against level-2 headings). Tab titles are written as words, not code, so a
tab counts when its title appears anywhere in the owning chapter.
A generated reference table counts for M1 like hand-written text; M2 (the
lookup quiz) is the guard that the names are also explained.

R4 -- every distinctive token of the OLD README (code spans, ``--flags``,
``DELFIN_*`` variables, ``key=`` CONTROL lines, repository paths, URLs) must
still be found in README, the manual or a Markdown file the README links,
at the NEW revision. Run over two git revisions; the files are read with
``git show``, so the working tree is never touched.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

from . import links, mdtext, product

#: family -> regex over the manual's level-2 chapter titles ("" = whole manual).
OWNERS = {
    "cli": r"\bCLI\b",
    "control": r"CONTROL\.txt",
    "tabs": r"\bDashboard\b",
    "settings": r"\bSettings\b",
    "env": r"",
    "slash": r"\bAI Agents?\b|\bThe agent\b",
}
MANUAL = "docs/USER_MANUAL.md"


def chapter_text(manual: str, pattern: str) -> str:
    if not pattern:
        return manual
    return "\n".join(body for title, body in mdtext.sections(manual, 2)
                     if re.search(pattern, title, re.I))


def _covered(family: str, name: str, spans: list[str], text: str) -> bool:
    if family == "tabs":
        return re.search(r"(?<!\w)" + re.escape(name) + r"(?!\w)", text, re.I) is not None
    if family == "cli":
        parts = name.split(" ")
        flag = parts[-1] if parts[-1].startswith("--") else ""
        cmd = parts[:-1] if flag else parts
        # A flag by its token; a subcommand by its last two words in order
        # ("delfin doctor", "wave start"); a program by its name.
        needle = flag or " ".join(cmd[-2:])
        pat = re.compile(r"(?<![\w\-])" + re.escape(needle).replace(r"\ ", r"\s+")
                         + r"(?![\w\-])")
        return any(pat.search(s) for s in spans)
    if family == "settings":
        leaf = name.rsplit(".", 1)[-1]
        pat = re.compile(r"(?<![\w.])(?:[\w.]*\.)?" + re.escape(leaf) + r"(?!\w)")
        return any(pat.search(s) for s in spans)
    pat = re.compile(r"(?<![\w/])" + re.escape(name) + r"(?![\w\-])")
    return any(pat.search(s) for s in spans)


def m1(root: Path, names: dict[str, list[str]] | None = None) -> dict:
    """Per family: covered, total, percent, and the missing names.

    A family that enumerated no names is an error, never a 100%: an empty
    list means the product enumeration found nothing (a broken walker, a
    moved source file), and scoring it as perfectly covered would hide
    exactly the shrinkage M1 exists to catch.
    """
    names = names if names is not None else product.families(root)
    manual = (root / MANUAL).read_text(encoding="utf-8")
    out: dict = {}
    for family, items in names.items():
        if not items:
            raise RuntimeError(f"M1 family {family!r} enumerated no names")
        text = chapter_text(manual, OWNERS[family])
        spans = mdtext.code_spans(text)
        missing = [n for n in items if not _covered(family, n, spans, text)]
        total = len(items)
        out[family] = {"covered": total - len(missing), "total": total,
                       "percent": round(100.0 * (total - len(missing)) / total, 1),
                       "missing": missing}
    return out


_TOKEN_RES = (
    re.compile(r"(?<![\w\-])--[a-z][\w\-]+"),
    re.compile(r"\bDELFIN_[A-Z0-9_]+\b"),
    re.compile(r"^\s*([A-Za-z_][\w\-]*)\s*=", re.M),
    re.compile(r"(?<![\w/.])(?:[\w\-]+/)+[\w\-.]+\.(?:py|md|txt|json|ya?ml|toml|sh|lock|cff|ipynb)\b"),
    re.compile(r"https?://[^\s)\]>\"'`]+"),
)


def tokens(text: str) -> set[str]:
    """Distinctive tokens of a document (R4's unit of "not lost")."""
    found: set[str] = set()
    for span in mdtext.code_spans(text):
        s = span.strip()
        if s and "\n" not in s and len(s) <= 80:
            found.add(s)
    for rx in _TOKEN_RES:
        for m in rx.finditer(text):
            found.add((m.group(1) if m.groups() else m.group(0)).rstrip(".,;:"))
    return {t for t in found if len(t) >= 3}


def _show(repo: Path, rev: str, rel: str, required: bool = False) -> str:
    """``git show rev:rel``. A failed read of a ``required`` file (a revision
    the caller named) raises — scoring it as empty text would report
    "nothing lost" for a move whose old file was never read."""
    res = subprocess.run(["git", "-C", str(repo), "show", f"{rev}:{rel}"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        if required:
            raise RuntimeError(f"git show {rev}:{rel} failed: "
                               + (res.stderr or "").strip()[-300:])
        return ""
    return res.stdout


def r4(repo: Path, old: str, new: str) -> dict:
    """Tokens of README at ``old`` not found in the doc set at ``new``.

    The files the call names (both READMEs, the manual at ``new``) must be
    readable: an unreachable revision is an error, never a 100%. A linked
    corpus file missing at ``new`` is not — R5 scores broken links, and
    R4's verdict stays conservative (tokens found in fewer sources can
    only be reported lost more often).
    """
    old_readme = _show(repo, old, "README.md", required=True)
    new_readme = _show(repo, new, "README.md", required=True)
    corpus = [new_readme, _show(repo, new, MANUAL, required=True)]
    for _, target in links.links_of(new_readme):
        rel = target.split("#", 1)[0]
        if rel.endswith(".md") and not rel.startswith(("http://", "https://")):
            corpus.append(_show(repo, new, rel.lstrip("./")))
    hay = "\n".join(corpus)
    want = sorted(tokens(old_readme))
    lost = [t for t in want if t not in hay]
    return {"tokens": len(want), "found": len(want) - len(lost),
            "percent": round(100.0 * (len(want) - len(lost)) / len(want), 1) if want else 100.0,
            "lost": lost}
