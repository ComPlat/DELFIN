"""``delfin-dev dead-symbols``: top-level definitions with no product reference.

``python -m delfin.dev_cli dead-symbols [paths] [--json]`` prints every
top-level ``def`` / ``async def`` / ``class`` of the scanned trees with one
of four classes:

- ``own_use``   -- no reference outside its own file;
- ``test_only`` -- referenced from ``tests/`` but never from other product code;
- ``docs_only`` -- named in ``docs/`` but never referenced in code;
- ``referenced`` -- referenced from product code in another file.

Read-only, no network, no writes. Budget: under 60 s on this repository
(measured on the arms' probe: ~11 s reference scan + ~3 s docs word-scan,
serial).

Reference rules (what counts):

1. identifier tokens in ``.py`` files, comments stripped, strings KEPT --
   ``from .m import f`` binds ``f`` where it is imported;
2. ``__all__ = [...]`` entries are identifier tokens of the exporting
   file and count as references from it;
3. ``pyproject.toml`` entry-point strings are kept because strings count,
   so ``delfin.dev_cli:main`` references ``main``;
4. registry decorators and ``getattr`` strings are string content and
   therefore count.

Definitions come from column-0 ``def`` / ``async def`` / ``class`` lines
read in the same pass (decorators live on their own line, so decorated
definitions are found; methods are indented and are not top-level). AST is
used only for the fixture tests' expectations, never over the whole tree --
a full-tree ``ast.parse`` measured 52 s against the 60 s budget.

Known bound: a ``#`` inside a one-line string truncates the string tail
after it; fixture tests avoid ``#`` inside string literals.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

DEF_RE = re.compile(r"^(?:async\s+def|def|class)\s+([A-Za-z_]\w*)")
NAME_RE = re.compile(r"[A-Za-z_]\w*")  # \w* so one-letter names like `f` bind
TRIPLE_RE = re.compile(r'"""|\'\'\'')
TEXT_SUFFIXES = {"md", "rst", "txt"}  # suffixes without the dot, from rsplit
SKIP_DIRS = {".git", "__pycache__", ".venv", "node_modules"}

CLASS_ORDER = ("own_use", "test_only", "docs_only", "referenced")

MAX_FILE_BYTES = 2_000_000  # bound: skip hostile/heavy files, counted in the report


def strip_comments(text: str) -> str:
    """Remove ``#`` comments outside strings; keep string content.

    Triple-quoted blocks toggle on ``TRIPLE_RE`` delimiters; a ``#`` inside
    a triple-quoted block is string content and stays.
    """
    out: list[str] = []
    in_triple = False
    for line in text.splitlines():
        if in_triple:
            out.append(line)
            if TRIPLE_RE.search(line):
                in_triple = False
            continue
        if "#" in line:
            line = _cut_comment_quote_line(line)
        if TRIPLE_RE.search(line):
            # an odd number of delimiters on the line means a block opens
            # here and keeps going; a matched pair opens and closes inline.
            in_triple = len(TRIPLE_RE.findall(line)) % 2 == 1
        out.append(line)
    return "\n".join(out)


def _cut_comment_quote_line(line: str) -> str:
    """Cut at ``#`` on a line that also carries quotes.

    Walks the line tracking single/double quotes: a ``#`` inside a one-line
    string is kept, a ``#`` outside one still cuts.
    """
    quote = ""
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = ""
        elif ch in ('"', "'"):
            quote = ch
        elif ch == "#":
            return line[:i]
    return line


def category_of(rel_path: str) -> str:
    """product / test / docs bucket of one file, by its path."""
    parts = rel_path.replace("\\", "/").split("/")
    if "tests" in parts:
        return "test"
    if "docs" in parts:
        return "docs"
    return "product"


def iter_files(roots: list[str]):
    """Yield ``(path, rel_to_root, root_category)`` for every scanned file.

    ``rel_to_root`` is the path inside the scanned tree -- what the
    definition rows record, so a fixture package scanned as one root keeps
    its own layout. ``root_category`` is the category of the root itself
    ("test" for ``tests/``, "docs" for ``docs/``): the paths inside a
    scanned root carry no ``tests/`` segment, so the root's own name is
    what tells product references from test and docs references.
    """
    for root in roots:
        if os.path.isfile(root):
            yield root, root, "product"
            continue
        root_cat = category_of(root.replace("\\", "/"))
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
            for fname in filenames:
                full = os.path.join(dirpath, fname)
                yield full, os.path.relpath(full, root), root_cat


def scan(paths: list[str]):
    """One pass over the trees: definitions and per-file reference sets.

    Returns ``(definitions, product_files, test_count, docs_count, exported,
    skipped)``: ``definitions`` is a list of ``{name, file, line}`` for every
    top-level ``def``/``class``; ``product_files[name]`` is the set of product
    files whose text references ``name``; ``test_count``/``docs_count`` the
    number of test / docs files that name it; ``exported`` the names named in
    a ``__all__`` (public API rule); ``skipped`` the unreadable files.
    """
    definitions: list[dict] = []
    product_files: dict[str, set[str]] = {}
    test_count: dict[str, int] = {}
    docs_count: dict[str, int] = {}
    exported: set[str] = set()
    skipped: list[str] = []
    for path, rel, root_cat in iter_files(paths):
        if os.path.getsize(path) > MAX_FILE_BYTES:
            skipped.append(path)
            continue
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
        except OSError:
            skipped.append(path)
            continue
        # per-subdir category first; a bare rel (no directory part) under a
        # tests/ or docs/ root inherits the root's category -- the relpath
        # of ``tests/test_x.py`` under root ``tests/`` carries no ``tests/``
        # segment of its own. A rel WITH a directory part keeps its own
        # category, so a fixture package nested under tests/ keeps its
        # internal delfin/ as product.
        cat = category_of(rel.replace("\\", "/"))
        if cat == "product" and root_cat != "product" and "/" not in rel:
            cat = root_cat
        if path.endswith(".py"):
            clean = strip_comments(text)
            names_in_file: set[str] = set()
            for lineno, line in enumerate(clean.splitlines(), 1):
                m = DEF_RE.match(line)
                if m:
                    definitions.append(
                        {"name": m.group(1), "file": rel, "line": lineno}
                    )
                names_in_file.update(NAME_RE.findall(line))
            # rule B2: an ``__all__`` entry in a product file is a public
            # reference -- recorded on the definition itself, not as a
            # cross-file reference.
            if cat == "product":
                for line in clean.splitlines():
                    if line.startswith("__all__"):
                        exported.update(NAME_RE.findall(line))
            for name in names_in_file:
                if cat == "test":
                    test_count[name] = test_count.get(name, 0) + 1
                elif cat == "docs":
                    docs_count[name] = docs_count.get(name, 0) + 1
                else:
                    product_files.setdefault(name, set()).add(rel)
        elif path.rsplit(".", 1)[-1] in TEXT_SUFFIXES:
            for name in NAME_RE.findall(text):
                if cat == "docs":
                    docs_count[name] = docs_count.get(name, 0) + 1
                elif cat == "test":
                    test_count[name] = test_count.get(name, 0) + 1
    return definitions, product_files, test_count, docs_count, exported, skipped


def classify(defs, product_files, test_count, docs_count, exported=None):
    """Assign one of the four classes to each definition.

    ``exported`` holds names declared in ``__all__`` (rule B2): a public-API
    declaration in the own file is a reference, so ``exported`` lifts the
    definition out of ``own_use`` into ``referenced``.
    """
    exported = exported or set()
    out = []
    for d in defs:
        own_file = d["file"]
        others = product_files.get(d["name"], set()) - {own_file}
        if others or d["name"] in exported:
            cls = "referenced"
        elif test_count.get(d["name"], 0) > 0:
            cls = "test_only"
        elif docs_count.get(d["name"], 0) > 0:
            cls = "docs_only"
        else:
            cls = "own_use"
        out.append({**d, "class": cls})
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin-dev dead-symbols",
        description="Top-level definitions with no product reference.",
    )
    parser.add_argument(
        "paths",
        nargs="*",
        default=["delfin", "scripts", "tests", "docs", "pyproject.toml"],
        help="trees to scan (default: delfin scripts tests docs pyproject.toml)",
    )
    parser.add_argument(
        "--json", action="store_true", help="emit the report as JSON",
    )
    args = parser.parse_args(argv)
    defs, product_files, test_count, docs_count, exported, skipped = scan(
        args.paths
    )
    rows = classify(defs, product_files, test_count, docs_count, exported)
    rows.sort(key=lambda r: (CLASS_ORDER.index(r["class"]), r["file"], r["line"]))
    if args.json:
        print(json.dumps({"symbols": rows, "skipped": skipped}))
        return 0
    for r in rows:
        print(f"{r['class']:>10}  {r['file']}:{r['line']}  {r['name']}")
    counts = {c: sum(1 for r in rows if r["class"] == c) for c in CLASS_ORDER}
    print(
        f"{len(rows)} top-level definitions: "
        + ", ".join(f"{n} {c}" for c, n in counts.items())
    )
    if skipped:
        print(f"skipped (over {MAX_FILE_BYTES} bytes or unreadable): {len(skipped)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
