#!/usr/bin/env python3
"""The test files a pull request can affect, or the verdict "run everything".

Input
    A git repository, two revisions (BASE, HEAD) and the shard count N of
    the fast suite. The changed paths are ``git diff --name-only
    --no-renames BASE HEAD`` (a rename is its old and its new path); every
    source is read from HEAD's tree through git, so the answer is a function
    of the two commits alone, whatever the working tree holds.

Output
    A JSON document (``selection.json``)::

        {"mode": "selected" | "full", "reason": str,
         "base": sha, "head": sha, "shards": N, "active": M,
         "changed": [path, ...], "files": [test file, ...],
         "seconds": float, "suite_seconds": float}

    ``files`` are the test files to run (``mode == "selected"``); ``active``
    is how many of the N shards carry them (1..N): the fewest whose
    slowest planned shard fits ``SHARD_TARGET_SECONDS``, never more than
    ``MAX_ACTIVE``; shards M+1..N have nothing to run and say so
    (``ci_shards.py idle``). In full mode
    ``files`` is empty, ``active`` is N and the shards run the suite as on
    main.

Semantics
    The graph has one node per tracked file; a Python file points at

    - every module it imports (``import``/``from``, relative ones resolved,
      inside functions too), and the ``__init__`` of every package on the
      way, which an import executes;
    - every ``delfin.x.y`` dotted name and every tracked path that appears
      in its text (``mock.patch("delfin.x.f")``, ``python -m delfin.cli``,
      ``ROOT / "docs/X.md"``);
    - for a module inside ``delfin/`` below the top level that loads
      modules by a name built at run time (``import_module(``,
      ``iter_modules``, ...): every file in its own directory tree.

    Module-level imports are kept apart: they are what LOADING a file
    executes. A test file is selected when

    - it changed;
    - loading it, or loading anything it points at (its own imports
      anywhere in the file, the files it names), executes a changed file
      through module-level imports (``Graph.tests_reaching``);
    - it is always-run: a pattern in ``always-run.txt`` (security, guards,
      ledgers, size budgets, anything marked must-run); a test that walks
      the repository's tree itself (``git ls-files``, ``rglob``,
      ``os.walk`` next to a repository-root reference); a test that
      reaches a package module reading the package's own sources
      (``SOURCE_SCAN``).

    A function-level import INSIDE the package is not followed. Followed,
    one changed module selected 97 % of the suite (measured 2026-12-22):
    the package imports lazily, and every module reaches nearly every
    other that way. This is the selection's one stated blind spot; the
    full run on main after the merge covers it.

    A changed ``PACKAGING_FILES`` file (MANIFEST.in), or a pyproject.toml
    changed only in its package-data tables, is reached by the Python files
    that name it and by the tests that build a distribution.

    A non-Python file is reached by the Python files whose string literals
    name it: its path, a path suffix, its basename or the name of a
    directory above it (``tests`` and ``delfin`` excepted); a data file
    inside ``delfin/`` also by every module of its own directory.

    Full suite instead, whenever the selection cannot be trusted:

    - a changed path matches ``FULL_SUITE_PATTERNS`` (conftest.py, the
      build and dependency files, the workflow that runs the suite and
      .github/ci/), or is a .github/ file that workflow names;
    - a changed file is executed when a conftest.py loads, or a changed
      non-Python file is named by one (every test loads it);
    - a changed non-Python file no Python file names;
    - a changed path that is gone from HEAD's tree (deleted, or the old
      side of a rename): HEAD's graph has no node for it, so the tests
      that used it cannot be found;
    - the selection would carry ``FULL_ABOVE`` or more of the suite's
      measured seconds anyway;
    - any error while selecting (the command writes a full verdict and
      exits 0, so an error never becomes a smaller run).

Commands
    select --base REV --head REV --shards N [--shard K] [--out FILE]
        writes the JSON (stdout without --out); with --shard and
        $GITHUB_OUTPUT set, appends ``idle=true|false`` for shard K.
    explain --base REV --head REV
        the same selection, as text: why each test file was chosen.

Standard library only (and ci_shards.py beside it, for the durations and
their unmeasured weight): CI runs the BASE commit's copy of both on the
runner's python3, so a pull request cannot loosen the rule it is judged by.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path, PurePosixPath

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import ci_shards  # noqa: E402

#: The workflow whose shards run the suite: a change to it, or to a file
#: it names (a reusable workflow, a script), runs the whole suite.
SUITE_WORKFLOW = ".github/workflows/ci.yml"

#: A changed path matching one of these runs the whole suite (fnmatch on
#: the repository-relative path; ``*`` crosses ``/``).
#:
#: Not here since 2026-12-24 (replayed over 180 pull-request heads, every
#: test that failed on them still selected; the pull request that narrowed
#: them has the table): MANIFEST.in and package-data-only pyproject.toml
#: changes (``PACKAGING_FILES``), a .github/ file other than the workflow
#: that runs the suite, its files and .github/ci/, and tests/support/.
#: They are mapped like any other file; a file nothing names still runs
#: everything.
FULL_SUITE_PATTERNS = (
    ("conftest.py", "a conftest.py changed"),
    ("*/conftest.py", "a conftest.py changed"),
    (SUITE_WORKFLOW, "the workflow that runs the suite changed"),
    (".github/ci/*", "the CI tools that run the suite changed"),
    (".github/actions/*", "a local action changed"),
    ("pyproject.toml", "the build or dependency definition changed"),
    ("setup.py", "the build or dependency definition changed"),
    ("setup.cfg", "the build or dependency definition changed"),
    ("pytest.ini", "the pytest configuration changed"),
    ("tox.ini", "the pytest configuration changed"),
    ("*requirements*.txt", "a requirements or constraints file changed"),
    ("*constraints*.txt", "a requirements or constraints file changed"),
    ("*.lock", "a lock file changed"),
    ("env/*", "the reference environment changed"),
)

#: Files that decide only what a built distribution carries. The suite
#: runs on an editable install, which imports from the checkout whatever
#: they say, so a change reaches the tests that name the file and the
#: tests that build a distribution (``DIST_BUILD``), not the rest.
PACKAGING_FILES = frozenset({"MANIFEST.in"})
#: pyproject.toml tables of the same kind: a change confined to them (and
#: to comments) is mapped like MANIFEST.in, any other change runs
#: everything (``packaging_only_change``).
PACKAGING_TABLES = ("package-data", "exclude-package-data")
DIST_BUILD = re.compile(r"""sdist|bdist_wheel|build_meta|egg_info|"""
                        r"""["']wheel["']|-m build\b|["']-m["'],\s*["']build["']""")

#: A selection carrying this share of the suite's seconds runs the suite.
FULL_ABOVE = 0.6

#: The planned seconds of tests one shard of a selection may carry. 20 min:
#: a selected shard spends about 4 min more on checkout, install and
#: collection (#1706, 2026-12-31: 31.3 min wall for 27.3 min of tests), so
#: the slowest shard stays near 24 min of wall time against the job's
#: 40-minute limit, the 1.3x margin for a slow runner included. The rule it
#: replaced (one full-run shard's share of the suite per active shard) put
#: #1706's 1788 files on 3 shards at 29-33 min of tests each, and one was
#: cancelled at the limit.
SHARD_TARGET_SECONDS = 1200.0

#: The most shards a selection is spread over. Not more: the organisation
#: shares 20 runners. Not fewer: a selection just under ``FULL_ABOVE`` of the
#: measured suite (10016 s on 2026-12-31) carries about 6010 s, which needs
#: six shards at ``SHARD_TARGET_SECONDS``; anything heavier runs the full
#: suite on every shard of the matrix.
MAX_ACTIVE = 6

#: Directory names too general to count as naming the files below them.
GENERIC_DIRS = frozenset({"tests", "delfin", ""})

#: Calls that load modules by a name computed at run time.
DYNAMIC_IMPORT = re.compile(
    r"import_module\(|__import__\(|iter_modules|walk_packages|"
    r"entry_points\(|spec_from_file_location|run_module\(|runpy\.")

#: A test that reads the repository's own tree rather than what it imports.
TREE_SCAN = re.compile(r"ls-files|\.rglob\(|os\.walk\(|walk_packages|"
                       r"iter_modules|\.glob\(\s*[\"']\*\*")
#: A module of the package that reads the package's own Python sources (a
#: map or a census rendered from them, found next to ``__file__``): every
#: test that uses it depends on every file. Measured 2026-12-22: six modules,
#: 5.6 % of the suite's seconds.
SOURCE_SCAN = re.compile(r"""rglob\(\s*['"]\*\.py|glob\(\s*['"]\*\*/\*\.py""")
REPO_ROOT_REF = re.compile(r"parents\[\d\]|parent\.parent|\bREPO\w*\b|"
                           r"\bROOT\w*\b|rev-parse|\bPROJECT\w*\b")

DOTTED = re.compile(r"\bdelfin(?:\.[A-Za-z_][A-Za-z0-9_]*)+")
LITERAL = re.compile(r"""(?:"([^"\\\n]{1,300})"|'([^'\\\n]{1,300})')""")
PATHLIKE = re.compile(r"[A-Za-z0-9_.\-]+(?:/[A-Za-z0-9_.\-]+)+")


def is_test_file(path: str) -> bool:
    name = PurePosixPath(path).name
    return path.endswith(".py") and (name.startswith("test_")
                                     or name.endswith("_test.py"))


def _match(path: str, pattern: str) -> bool:
    return fnmatch.fnmatchcase(path, pattern)


def always_run_patterns(text: str) -> list[str]:
    return [l.strip() for l in text.splitlines()
            if l.strip() and not l.lstrip().startswith("#")]


# --------------------------------------------------------------------------
# reading a commit
# --------------------------------------------------------------------------

def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True).stdout


def changed_paths(repo: Path, base: str, head: str) -> list[str]:
    out = _git(repo, "diff", "--name-only", "--no-renames", "-z", base, head)
    return sorted(p for p in out.split("\0") if p)


def tracked_files(repo: Path, rev: str) -> list[str]:
    out = _git(repo, "ls-tree", "-r", "-z", "--name-only", rev)
    return sorted(p for p in out.split("\0") if p)


def read_blobs(repo: Path, rev: str, paths: list[str]) -> dict[str, str]:
    """The text of ``paths`` at ``rev``, through one ``git cat-file``."""
    if not paths:
        return {}
    req = "".join(f"{rev}:{p}\n" for p in paths).encode("utf-8")
    raw = subprocess.run(["git", "-C", str(repo), "cat-file", "--batch"],
                         input=req, check=True, capture_output=True).stdout
    out: dict[str, str] = {}
    pos = 0
    for p in paths:
        nl = raw.index(b"\n", pos)
        header = raw[pos:nl].split()
        pos = nl + 1
        if len(header) < 3 or header[1] != b"blob":
            continue
        size = int(header[2])
        out[p] = raw[pos:pos + size].decode("utf-8", errors="replace")
        pos += size + 1
    return out


# --------------------------------------------------------------------------
# the graph
# --------------------------------------------------------------------------

def module_names(path: str) -> list[str]:
    """The names an import may reach ``path`` by.

    ``delfin/a/b.py`` only as ``delfin.a.b``. A file outside the package is
    imported through whatever directory a test put on sys.path (``tests/``
    is on it through the root conftest), so every dotted suffix counts:
    ``tests/x/y.py`` is ``tests.x.y``, ``x.y`` and ``y``.
    """
    parts = list(PurePosixPath(path).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts = parts[:-1]
    if not parts:
        return []
    if parts[0] == "delfin":
        return [".".join(parts)]
    return [".".join(parts[i:]) for i in range(len(parts))]


def _package_of(path: str) -> list[str]:
    parts = list(PurePosixPath(path).parts[:-1])
    return parts


IMPORT_LINE = re.compile(
    r"^([ \t]*)(?:from[ \t]+(\.*)([\w.]*)[ \t]+import[ \t]+(\([^)]*\)|[^\n#;]+)"
    r"|import[ \t]+([^\n#;]+))", re.M)


def _imports(path: str, text: str) -> tuple[set[str], set[str]]:
    """Dotted names ``path`` imports: (all of them, the module-level ones).

    ``from X import a`` counts as X and X.a (a may be a submodule); a
    relative import is resolved against the package ``path`` sits in.
    Read by pattern rather than by parsing: a file that does not parse
    still has its imports read, and the whole tree is read in seconds.
    Imports inside strings count too, which only ever adds an edge.
    """
    pkg = _package_of(path)
    every: set[str] = set()
    top: set[str] = set()
    for m in IMPORT_LINE.finditer(text):
        indent, dots, module, names, plain = m.groups()
        found: set[str] = set()
        if plain is not None:
            for part in plain.split(","):
                name = part.strip().split(" as ")[0].strip()
                if re.fullmatch(r"[A-Za-z_][\w.]*", name):
                    found.add(name)
        else:
            level = len(dots)
            if level:
                if level - 1 > len(pkg):
                    continue
                up = pkg[:len(pkg) - (level - 1)]
                base = ".".join(up + ([module] if module else []))
            else:
                base = module
            if base:
                found.add(base)
            for part in names.strip("()").replace("\\\n", " ").split(","):
                name = part.strip().split(" as ")[0].strip()
                if re.fullmatch(r"[A-Za-z_]\w*", name):
                    found.add(f"{base}.{name}" if base else name)
        every |= found
        if not indent:
            top |= found
    return every, top


class Graph:
    """Who depends on whom, over one commit's tracked files."""

    def __init__(self, files: list[str], texts: dict[str, str]):
        self.files = set(files)
        self.texts = texts
        self.by_name: dict[str, set[str]] = defaultdict(set)
        for f in files:
            if f.endswith(".py"):
                for n in module_names(f):
                    self.by_name[n].add(f)
        self.dirs = {str(PurePosixPath(f).parent) for f in files}
        self.literals: dict[str, set[str]] = {}
        self.deps: dict[str, set[str]] = {}
        #: per file, what its module-level imports reach directly: what
        #: loading the file executes, as opposed to what a function in it
        #: may import later.
        self.top_deps: dict[str, set[str]] = {}
        for f, text in texts.items():
            self.literals[f] = {a or b for a, b in LITERAL.findall(text)}
            self.deps[f], self.top_deps[f] = self._deps_of(f, text)
        self.rdeps: dict[str, set[str]] = defaultdict(set)
        self.top_rdeps: dict[str, set[str]] = defaultdict(set)
        for f, ds in self.deps.items():
            for d in ds:
                self.rdeps[d].add(f)
        for f, ds in self.top_deps.items():
            for d in ds:
                self.top_rdeps[d].add(f)

    def _resolve(self, name: str) -> set[str]:
        """Files for a dotted name: the module itself if it exists, else
        the longest existing prefix (an attribute of a module), plus the
        __init__ of every package on the way."""
        parts = name.split(".")
        out: set[str] = set()
        for i in range(1, len(parts) + 1):
            hit = self.by_name.get(".".join(parts[:i]))
            if hit:
                out |= hit
        return out

    def _deps_of(self, f: str, text: str) -> tuple[set[str], set[str]]:
        deps: set[str] = set()
        every, top = _imports(f, text)
        top_deps: set[str] = set()
        for name in top:
            top_deps |= self._resolve(name)
        for name in every:
            deps |= self._resolve(name)
        for name in DOTTED.findall(text):
            deps |= self._resolve(name)
        for literal in self.literals[f]:
            for token in PATHLIKE.findall(literal):
                token = token.lstrip("./")
                if token in self.files:
                    deps.add(token)
                elif token.endswith(".py"):
                    deps |= self._resolve(token[:-3].replace("/", "."))
        if f.startswith("delfin/") and DYNAMIC_IMPORT.search(text):
            # A registry inside the package that loads its neighbours by a
            # computed name. Outside the package the loaded names are a
            # test's own business, and its imports are read above.
            here = str(PurePosixPath(f).parent)
            if here != "delfin":
                deps |= {g for g in self.files if g.endswith(".py")
                         and g.startswith(here + "/")}
        deps.discard(f)
        top_deps.discard(f)
        return deps, top_deps

    def namers_of(self, path: str, by_directory: bool = True) -> set[str]:
        """Python files whose string literals name the non-Python ``path``
        (``by_directory``: or a directory above it)."""
        p = PurePosixPath(path)
        keys = {path, p.name}
        keys |= {"/".join(p.parts[i:]) for i in range(1, len(p.parts))}
        for parent in list(p.parents)[:-1] if by_directory else ():
            s = str(parent)
            if parent.name not in GENERIC_DIRS:
                keys.add(parent.name)
                keys.add(s)
                keys |= {"/".join(parent.parts[i:])
                         for i in range(1, len(parent.parts))}
        keys.discard("")
        out = {f for f, lits in self.literals.items() if lits & keys}
        if by_directory and path.startswith("delfin/"):
            here = str(p.parent)
            out |= {g for g in self.texts if str(PurePosixPath(g).parent) == here}
        return out

    @staticmethod
    def _walk(start: set[str], edges: dict[str, set[str]]) -> set[str]:
        seen = set(start)
        stack = list(start)
        while stack:
            for g in edges.get(stack.pop(), ()):
                if g not in seen:
                    seen.add(g)
                    stack.append(g)
        return seen

    def tests_reaching(self, start: set[str], tests: set[str]) -> set[str]:
        """The test files that depend on ``start``: those whose loading
        executes a file of it, or that reach one through anything they
        import or name themselves (at module level or inside a test) and
        what loading that executes.

        Deliberately not further: a function-level import inside the
        package is not followed. Followed, nearly every module reaches
        nearly every other (measured: one changed module selected 97 % of
        the suite), and the selection would be the suite.
        """
        loaded = self.reach(start, 0)
        return {t for t in tests
                if t in loaded or self.deps.get(t, set()) & loaded}

    def reach(self, start: set[str], hops: int) -> set[str]:
        """What reaches ``start`` through module-level imports, with at
        most ``hops`` other edges (a function-level import, a named file,
        a dotted string) on the way; each such edge may be followed by any
        number of module-level imports again."""
        reached = self._walk(start, self.top_rdeps)
        for _ in range(hops):
            step = set()
            for f in reached:
                step |= self.rdeps.get(f, set())
            new = self._walk(step - reached, self.top_rdeps) - reached
            if not new:
                break
            reached |= new
        return reached

    def loaded_by(self, start: set[str]) -> set[str]:
        """What importing ``start`` executes: their module-level imports,
        followed transitively (``start`` included)."""
        seen = set(start)
        stack = list(start)
        while stack:
            for g in self.top_deps.get(stack.pop(), ()):
                if g not in seen:
                    seen.add(g)
                    stack.append(g)
        return seen


# --------------------------------------------------------------------------
# the selection
# --------------------------------------------------------------------------

def _full(reason: str, **extra) -> dict:
    return {"mode": "full", "reason": reason, "files": [], **extra}


def active_shards(chosen: list[str], durations: dict[str, float],
                  shards: int) -> int:
    """How many shards carry the ``chosen`` files: the fewest k whose plan
    (``ci_shards.plan``, weighted as the shards weight it) leaves no shard
    above ``SHARD_TARGET_SECONDS``; ``min(shards, MAX_ACTIVE)`` when none
    does. Never more shards than files, and at least one."""
    cap = max(1, min(shards, MAX_ACTIVE, len(chosen) or 1))
    default = ci_shards.unmeasured_weight(chosen, durations)
    for k in range(1, cap):
        assignment = ci_shards.plan(chosen, durations, k)
        load = [0.0] * k
        for f, shard in assignment.items():
            load[shard - 1] += durations.get(f, default)
        if max(load) <= SHARD_TARGET_SECONDS:
            return k
    return cap


def select(changed: list[str], files: list[str], texts: dict[str, str],
           durations: dict[str, float], shards: int,
           always_run: list[str], suite_workflow: str = "",
           packaging_only: frozenset[str] = frozenset()) -> dict:
    """The selection for ``changed`` over one commit's tracked ``files``.

    ``texts`` holds the text of every tracked Python file,
    ``suite_workflow`` the text of ``SUITE_WORKFLOW``, ``packaging_only``
    the changed pyproject.toml whose change is confined to
    ``PACKAGING_TABLES`` (``packaging_only_change``). Pure: everything
    git-shaped happens in the caller.
    """
    common = {"changed": changed, "shards": shards, "active": shards}
    if not changed:
        return _full("no changed file was found", **common)
    for path in changed:
        if path in packaging_only:
            continue
        for pattern, why in FULL_SUITE_PATTERNS:
            if _match(path, pattern):
                return _full(f"{why} ({path})", **common)

    graph = Graph(files, texts)
    # What every test depends on through a conftest.py: what loading it
    # executes (its module-level imports, transitively). What its fixtures
    # import inside a function is followed by the graph like any other
    # edge: counting it would make every change to the agent's client a
    # full run (the root conftest resets state in some sixty modules).
    conftests = {f for f in texts if PurePosixPath(f).name == "conftest.py"}
    under_conftest = graph.loaded_by(conftests)

    start: set[str] = set()
    tracked = set(files)
    packaging: set[str] = set()
    for path in changed:
        if path not in tracked:
            # Deleted, or the old side of a rename: HEAD's graph has no
            # node for it, so no edge leads from it to the tests that used
            # it (a test importing it inside a function stays green).
            return _full(f"{path} is gone from HEAD's tree", **common)
        if path in under_conftest:
            return _full(f"{path} is loaded by a conftest.py", **common)
        if path.startswith(".github/") and path in suite_workflow:
            return _full(f"{path} is named by {SUITE_WORKFLOW}", **common)
        if path.endswith(".py"):
            start.add(path)
            continue
        if path in PACKAGING_FILES or path in packaging_only:
            packaging.add(path)
            start |= graph.namers_of(path, by_directory=False)
            if graph.namers_of(path, by_directory=False) & conftests:
                return _full(f"{path} is named by a conftest.py", **common)
            continue
        namers = graph.namers_of(path)
        if not namers:
            return _full(f"no Python file names {path}", **common)
        start |= namers
        if graph.namers_of(path, by_directory=False) & conftests:
            return _full(f"{path} is named by a conftest.py", **common)

    tests = {f for f in texts if is_test_file(f)}
    reached = graph.tests_reaching(start, tests)
    pinned = {f for f in tests
              if any(_match(f, p) for p in always_run)}
    scanners = {f for f in tests if TREE_SCAN.search(texts[f])
                and REPO_ROOT_REF.search(texts[f])}
    source_readers = {f for f in texts if f.startswith("delfin/")
                      and SOURCE_SCAN.search(texts[f])
                      and "__file__" in texts[f]}
    scanners |= graph.tests_reaching(source_readers, tests)
    builders = ({f for f in tests if DIST_BUILD.search(texts[f])}
                if packaging else set())
    reached |= builders
    chosen = sorted(reached | pinned | scanners)

    suite = sorted(tests)
    weight_default = ci_shards.unmeasured_weight(suite, durations)
    seconds = sum(durations.get(f, weight_default) for f in chosen)
    suite_seconds = sum(durations.get(f, weight_default) for f in suite)
    stats = {"seconds": round(seconds, 1),
             "suite_seconds": round(suite_seconds, 1),
             "reached": len(reached), "always_run": len(pinned | scanners)}
    if suite_seconds and seconds >= FULL_ABOVE * suite_seconds:
        return _full(f"the selection carries {seconds / suite_seconds:.0%} "
                     "of the suite", **common, **stats)
    active = active_shards(chosen, durations, shards)
    return {"mode": "selected",
            "reason": f"{len(reached)} test files reach the "
                      f"{len(changed)} changed files; "
                      f"{len(pinned | scanners)} always run",
            "files": chosen, **common, "active": active, **stats}


def packaging_only_change(before: str | None, after: str | None) -> bool:
    """Whether two pyproject.toml texts differ only in
    ``[tool.setuptools.<PACKAGING_TABLES>]`` and comments: both parse, and
    they are equal with those tables removed. Anything else (a file added
    or removed, one that does not parse, a dependency, an option, the build
    system) is False."""
    if before is None or after is None:
        return False
    try:
        import tomllib
        docs = [tomllib.loads(before), tomllib.loads(after)]
    except Exception:  # noqa: BLE001 -- unreadable: not provably packaging
        return False
    for doc in docs:
        tool = doc.get("tool", {}).get("setuptools", {})
        for table in PACKAGING_TABLES:
            tool.pop(table, None)
    return docs[0] == docs[1]


def select_commits(repo: Path, base: str, head: str, shards: int,
                   always_run: list[str] | None = None) -> dict:
    """The selection for two commits. ``always_run`` replaces the patterns
    of HEAD's always-run.txt (for replaying old commits under today's
    list)."""
    head_sha = _git(repo, "rev-parse", head).strip()
    base_sha = _git(repo, "rev-parse", base).strip()
    changed = changed_paths(repo, base_sha, head_sha)
    files = tracked_files(repo, head_sha)
    texts = read_blobs(repo, head_sha, [f for f in files if f.endswith(".py")])
    always = always_run if always_run is not None else always_run_patterns(
        read_blobs(repo, head_sha, [".github/ci/always-run.txt"]).get(
            ".github/ci/always-run.txt", ""))
    durations = json.loads(read_blobs(
        repo, head_sha, [".github/ci/test-durations.json"])[
            ".github/ci/test-durations.json"])["files"]
    workflow = read_blobs(repo, head_sha, [SUITE_WORKFLOW]).get(
        SUITE_WORKFLOW, "")
    packaging_only = frozenset(
        p for p in changed if p == "pyproject.toml" and packaging_only_change(
            read_blobs(repo, base_sha, [p]).get(p),
            read_blobs(repo, head_sha, [p]).get(p)))
    out = select(changed, files, texts, durations, shards, always, workflow,
                 packaging_only)
    out.update(base=base_sha, head=head_sha)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("select", "explain"):
        p = sub.add_parser(name)
        p.add_argument("--repo", default=".")
        p.add_argument("--base", required=True)
        p.add_argument("--head", default="HEAD")
        p.add_argument("--shards", type=int, default=7)
        if name == "select":
            p.add_argument("--shard", type=int, default=None)
            p.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    try:
        result = select_commits(Path(a.repo), a.base, a.head, a.shards)
    except Exception as exc:  # noqa: BLE001 -- any error means: run it all
        result = _full(f"the selection failed: {exc!r}"[:300],
                       shards=a.shards, active=a.shards, changed=[])
    if a.cmd == "explain":
        print(f"{result['mode']}: {result['reason']}")
        for f in result["files"]:
            print(f"  {f}")
        return 0
    text = json.dumps(result, indent=1, sort_keys=True) + "\n"
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    gh_out = os.environ.get("GITHUB_OUTPUT")
    if a.shard is not None and gh_out:
        idle = result["mode"] == "selected" and a.shard > result["active"]
        with open(gh_out, "a", encoding="utf-8") as fh:
            fh.write(f"idle={'true' if idle else 'false'}\n")
    print(f"{result['mode']}: {result['reason']}; "
          f"{len(result['files'])} test files, active shards "
          f"{result['active']} of {result['shards']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
