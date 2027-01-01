"""The environment-flag census: every ``DELFIN_*``/``WEDDELL_*``/``LOOP_*`` read.

The credential reads in ``delfin/`` are counted by :mod:`delfin.agent.dup_census`
(the ``credential_read`` family); the other environment flags are not counted
anywhere. This module is that count: one walk of the production tree listing
every literal first argument of ``os.environ.get`` / ``os.getenv`` /
``os.environ[...]`` whose name matches :data:`FLAG_PREFIXES`, as
``flag -> [(path, line), ...]``.

The CI check (``.github/ci/prior_art_check.py``) reads two questions from it:

* a flag NO file read before the range, whose name shares at least two rare
  parts with an existing flag, is a likely TWIN of that flag and fails --
  the second reader of one setting under a second name;
* a NEW read of an EXISTING flag in a new module is a second reader and is
  reported as INFO, never failed.

The frozen census is the list of flags read in MORE THAN ONE MODULE
(:func:`multi_module`), recorded in
``tests/fixtures/env_flag_census.txt`` and ratcheted by
``tests/test_the_env_flag_census_freezes_its_number.py`` in the shape the
clone census uses: the row count may only go down, a new multi-module flag
fails, and a row whose flag fell back to one module fails as stale.

Prior art of this module: ``dup_census.facts_of`` records the same call
shapes (``os.environ.get`` / ``os.getenv`` with a literal first argument) but
only to spot credential READS per function, and its ``_dotted`` names the
dotted call; this module reuses that name shape through its own walk because
the question here is per FILE, not per function body.
"""
from __future__ import annotations

import ast
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Mapping

from . import dup_census
from .dup_census import CensusError

#: The flag-name prefixes the census counts.
FLAG_PREFIXES: tuple[str, ...] = ("DELFIN_", "WEDDELL_", "LOOP_")

#: A flag name, as the product reads it: the prefix, then the rest of the
#: identifier. Anchored, so a flag-like WORD in prose is not a read.
FLAG_NAME = re.compile(r"^(?:" + "|".join(re.escape(p) for p in FLAG_PREFIXES)
                       + r")[A-Z0-9_]+$")

#: The dotted-call shapes that are an environment read. ``os.environ[...]``
#: is a Subscript, the other two are Calls; ``environ.get`` (the bare import)
#: is the same read as ``os.environ.get`` and is counted too.
_READ_CALLS = frozenset({"os.environ.get", "environ.get", "os.getenv",
                         "getenv"})


def _dotted(node: ast.AST) -> str:
    """``os.environ.get`` for the call it names, else "" (dup_census's shape:
    a copy of ``dup_census._dotted`` is NOT written -- that one is private to
    the census module; the shape is three lines and the question differs)."""
    parts: list[str] = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
        return ".".join(reversed(parts))
    return ""


def _subscript_key(node: ast.AST) -> str | None:
    """The literal key of ``os.environ["KEY"]`` / ``environ["KEY"]``, else
    None. A non-literal key (a computed name) is not a flag read this census
    can name, and is left out rather than guessed."""
    if not isinstance(node, ast.Subscript):
        return None
    if _dotted(node.value) not in {"os.environ", "environ"}:
        return None
    sl = node.slice
    if isinstance(sl, ast.Constant) and isinstance(sl.value, str):
        return sl.value
    return None


def flag_reads(path: str, source: str) -> list[tuple[str, int]]:
    """``(flag, line)`` of every flag read in ``source``, in file order.

    A file that does not parse raises: a hole in the census would report a
    flag as new when its first read sits in the unparsed file (the same fail
    closed rule ``dup_census._parse`` follows).
    """
    try:
        tree = ast.parse(source, filename=path)
    except (SyntaxError, ValueError) as exc:
        raise CensusError(f"{path} does not parse, so it cannot be censused: {exc}") from exc
    return flag_reads_tree(path, tree)


def flag_reads_tree(path: str, tree: ast.AST) -> list[tuple[str, int]]:
    """The reads of :func:`flag_reads` for an ALREADY-PARSED ``tree``.

    The parse is the caller's: the CI check needs the definitions AND the flag
    reads of each file, and parses each file once to ask both.
    """
    out: list[tuple[str, int]] = []
    for node in ast.walk(tree):
        key: str | None = None
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if _dotted(node.func) in _READ_CALLS and node.args:
                first = node.args[0]
                if isinstance(first, ast.Constant) and isinstance(first.value, str):
                    key = first.value
        elif isinstance(node, ast.Subscript):
            key = _subscript_key(node)
        if key is not None and FLAG_NAME.match(key):
            out.append((key, node.lineno))
    return out


def census(root: Path | str) -> dict[str, list[tuple[str, int]]]:
    """``{flag: [(repo-relative path, line), ...]}`` over the production tree.

    The walk is :func:`delfin.dup_census.package_files`, the one list of what
    the production tree is, so the census and the clone census cannot disagree
    about which files exist.
    """
    base = Path(root)
    out: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for path in dup_census.package_files(base):
        rel = path.relative_to(base).as_posix()
        try:
            source = path.read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            raise CensusError(f"{rel} cannot be read: {exc}") from exc
        for flag, line in flag_reads(rel, source):
            out[flag].append((rel, line))
    return dict(out)


def rare_flag_parts(name: str) -> frozenset[str]:
    """The meaningful words of a flag name: ``exists_first.words``, minus the
    prefix, minus one-letter words. ``DELFIN_FFFREE_PUCKER_TRACE`` ->
    ``{fff, free, pucker, trace}``; the parts a twin check compares."""
    from .exists_first import words

    core = name
    for prefix in FLAG_PREFIXES:
        if core.startswith(prefix):
            core = core[len(prefix):]
            break
    return frozenset(w for w in words(core) if len(w) > 1)


#: A flag-name part is RARE when at most this many existing flags carry it.
#: ``trace``, ``dir``, ``mode`` or ``timeout`` sit in many flags that do
#: different jobs, so sharing them says nothing; a part only a few flags
#: carry (``pucker``, ``ttl``) is what a second name for one setting keeps.
RARE_FLAG_PARTS = 3


def twin_of(flag: str, known: Mapping[str, Iterable]) -> str:
    """The existing flag *flag* most resembles, as a short clause, or "".

    Two or more RARE name parts (:data:`RARE_FLAG_PARTS`, counted over the
    existing flags in *known*) shared with one existing flag: the name is
    what a second reader of one setting under a second name most often
    differs in. Common parts never count, and a single shared rare part is
    not a twin. The clause names the existing flag AND the shared parts, so a
    reviewer sees which setting the new one duplicates.
    """
    mine = rare_flag_parts(flag)
    if not mine:
        return ""
    parts_of = {other: rare_flag_parts(other) for other in known if other != flag}
    df: dict[str, int] = {}
    for parts in parts_of.values():
        for part in parts:
            df[part] = df.get(part, 0) + 1
    rare = {p for p in mine if df.get(p, 0) <= RARE_FLAG_PARTS}
    best, best_name, best_shared = "", "", 0
    for other in sorted(parts_of):
        shared = rare & parts_of[other]
        if len(shared) >= 2 and len(shared) > best_shared:
            best, best_name, best_shared = ", ".join(sorted(shared)), other, len(shared)
    return f"{best_name} (shares {best})" if best else ""


# ---------------------------------------------------------------------------
# The frozen census: the flags read in more than one module
# ---------------------------------------------------------------------------

def multi_module(c: Mapping[str, list[tuple[str, int]]]
                 ) -> dict[str, list[tuple[str, int]]]:
    """The flags of *c* read in MORE THAN ONE module, sorted by name.

    A flag one module reads is one reader and is not duplication; the same
    setting read in two modules is the second-reader situation the CI check
    INFO-reports, and freezing the count of them is the ratchet: the list
    may only shrink, and a flag that grows a second module fails until its
    row is reviewed.
    """
    return {flag: sorted(reads) for flag, reads in sorted(c.items())
            if len({path for path, _ in reads}) > 1}


_HEADER = """\
# Environment flags read in more than one module of delfin/, as the census
# measured them.
#
# Written by delfin/agent/env_flags.py (``delfin-dev envflags --write``) and
# ratcheted by tests/test_the_env_flag_census_freezes_its_number.py, in the
# shape of the clone census (tests/fixtures/duplication_census.txt): the
# number may only go DOWN. A flag one module reads is not a row; a flag that
# grows a second module fails until the second reader is merged into the
# first or the row is reviewed. A row whose flag fell back to one module
# fails as stale -- without that direction the fixture would outlive its
# findings.
#
# One TAB-separated row per flag:  flag<TAB>module|module ...  (every reader
# module; lines are left out so an unrelated edit does not move a row).
"""


def render(c: Mapping[str, list[tuple[str, int]]]) -> str:
    """The fixture text for *c*, in a stable order (one row per flag).

    A row names the MODULES that read the flag, not their lines: a line
    number moves with every unrelated edit of the file, and a ratchet that
    fails on that measures the editor, not a second reader.
    """
    lines = [_HEADER]
    for flag, reads in multi_module(c).items():
        lines.append(flag + "\t" + "|".join(sorted({p for p, _ in reads})))
    return "\n".join(lines) + "\n"


def parse(text: str) -> dict[str, set[str]]:
    """Read the fixture text back as ``{flag: {module, ...}}``; a malformed
    row raises, never skips.

    Fail closed like :func:`dup_census.parse`: a row this cannot read is a
    census with a hole, and a ratchet measuring a hole reports clean.
    """
    out: dict[str, set[str]] = {}
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 2:
            raise CensusError(f"flag row {number} is not two TAB fields: {line!r}")
        flag, readers = parts
        if not FLAG_NAME.match(flag):
            raise CensusError(f"flag row {number} names no {FLAG_PREFIXES} flag: "
                              f"{flag!r}")
        if flag in out:
            raise CensusError(f"the same flag is recorded twice: {flag!r}")
        paths = {chunk for chunk in readers.split("|") if chunk}
        if len(paths) < 2 or any(not c.endswith(".py") for c in paths):
            raise CensusError(
                f"flag row {number} does not name two or more .py modules: "
                f"{readers!r}")
        out[flag] = paths
    return out


def modules_of(c: Mapping[str, list[tuple[str, int]]]) -> dict[str, set[str]]:
    """``{flag: {module, ...}}`` of the multi-module flags of a census: the
    shape :func:`parse` reads back, so the two compare directly."""
    return {flag: {p for p, _ in reads} for flag, reads in multi_module(c).items()}


def load_fixture(path: Path | str) -> dict[str, set[str]]:
    """Read the recorded fixture; absent or empty is an error (the ratchet
    compares against nothing otherwise and reports clean -- the same rule
    ``dup_census.load`` follows)."""
    file = Path(path)
    try:
        text = file.read_text(encoding="utf-8")
    except OSError as exc:
        raise CensusError(f"the recorded flag census {file} cannot be read: {exc}") from exc
    if not text.strip():
        raise CensusError(f"the recorded flag census {file} is empty")
    return parse(text)


def main(argv: list[str] | None = None) -> int:
    """``delfin-dev envflags [--root DIR] [--write] [--json]``.

    Exit codes, the same three as ``delfin-dev dup``:

    * 0 -- the census ran (and printed, or re-recorded);
    * 1 -- ``--write`` would RAISE the frozen multi-module count;
    * 2 -- the census could not run (no package, a file that will not parse).
      Never 0: an answer that could not be measured must not look clean.
    """
    import argparse
    import json
    import sys
    from pathlib import Path as _P

    parser = argparse.ArgumentParser(
        prog="delfin-dev envflags",
        description="Environment-flag census over the delfin/ package: every "
                    "DELFIN_*/WEDDELL_*/LOOP_* read, and the frozen count of "
                    "the flags read in more than one module.")
    parser.add_argument("--root", default=".",
                        help="repository root or the package directory itself")
    parser.add_argument("--fixture", default=None,
                        help="the recorded census (default: the repository's "
                             "tests/fixtures/env_flag_census.txt)")
    parser.add_argument("--write", action="store_true",
                        help="re-record the fixture from this tree")
    parser.add_argument("--json", action="store_true",
                        help="print the census as JSON instead of a summary")
    args = parser.parse_args(argv)

    root = _P(args.root).resolve()
    fixture = _P(args.fixture) if args.fixture else (
        root / "tests" / "fixtures" / "env_flag_census.txt")
    try:
        now = census(root)
    except CensusError as exc:
        print(f"envflags: {exc}", file=sys.stderr)
        return 2

    if args.write:
        # The same guard as `delfin-dev dup --write`: the frozen number may
        # only go DOWN, and the person who adds a second reader is the person
        # who runs this command.
        if fixture.exists():
            try:
                was = load_fixture(fixture)
            except CensusError as exc:
                print(f"envflags: {exc}", file=sys.stderr)
                return 2
            grew = sorted(set(multi_module(now)) - set(was))
            if grew:
                print("envflags: refusing to record: the multi-module flag "
                      f"census ROSE against {fixture} -- the number may only "
                      "go down.\n  new: " + ", ".join(grew)
                      + "\nA second reader of one setting is a defect to "
                        "merge, not a row to add. If the new reader IS the "
                        "merge, say so under '## Prior art' in the pull "
                        "request instead of silencing the ratchet.",
                      file=sys.stderr)
                return 1
        fixture.write_text(render(now), encoding="utf-8")
        print(f"recorded {fixture}")
        return 0

    if args.json:
        print(json.dumps({flag: [[p, n] for p, n in reads]
                          for flag, reads in sorted(now.items())},
                         indent=1, sort_keys=True))
        return 0

    multi = multi_module(now)
    reads = sum(len(v) for v in now.values())
    print(f"flags    {len(now)} ({reads} reads)")
    print(f"multi    {len(multi)} flags read in more than one module")
    for flag, readers in multi.items():
        where = ", ".join(f"{p}:{n}" for p, n in readers)
        print(f"  {flag}: {where}")
    return 0


__all__ = ["FLAG_NAME", "FLAG_PREFIXES", "RARE_FLAG_PARTS", "CensusError", "census", "flag_reads",
           "load_fixture", "main", "modules_of", "multi_module", "parse", "rare_flag_parts",
           "render", "twin_of"]