"""What the land check measures on the BASE commit, and how its children run.

Three parts, kept out of :mod:`delfin.agent.swarm.landcheck` and
:mod:`delfin.agent.swarm.land` (both at their size ceilings):

* :func:`control` -- the base control run of a duty, with the whole-tree
  guard floor (about 300 files, 1900-3300 s per duty, measured 2026-12-21)
  answered from a cache keyed by the base commit. The floor's base run is a
  function of the base tree, the guard file set, the interpreter and the
  harness's own pytest configuration; every bundle measured against the same
  base commit asked it again before this.
* :func:`absent_on_base` -- a NEW test file that cannot be collected on the
  base because the module (or the name) it imports is one the bundle adds.
  That collection error IS the red-on-base answer for its tests; before, the
  whole file was recorded as "not measured" (pytest exit 4), and every
  "measured" in the report counted as unbacked (cd-w1, 2026-12-21).
* :func:`pinned` -- the thread limits of every process the land check
  starts. An unpinned test child sized its BLAS/OpenMP pools to the host
  (384 threads on a 384-core shared host, measured).
* :func:`ignored_by_base_tree` -- whether the ADDED paths of a branch are
  refused by the BASE revision's ignore rules, not the branch's own (a
  branch that edits ``.gitignore`` would otherwise un-refuse its own
  paths). Extracted from ``land._added_or_nested_refusal`` so ``land``
  stays within its size budget.
"""

from __future__ import annotations

import ast
import fcntl
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import tempfile
import time
from pathlib import Path

#: Threads each land-check child may use per pool. Two, as for a member.
THREADS = "2"
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "NUMEXPR_NUM_THREADS")


def pinned(env=None) -> dict:
    """``env`` with the thread limits added; a value the caller names wins."""
    out = {name: THREADS for name in THREAD_VARS}
    out.update(env or {})
    return out


# -- the guard floor's base run, cached per base commit -----------------------

#: Bumped when an entry's meaning changes: an older entry is then not read.
SCHEMA = 1
#: The cache directory, below the waves root (``wave.root()``).
CACHE_DIR = ".land-floor"
#: An entry larger than this is not one the harness wrote.
_MAX_ENTRY = 32 * 1024 * 1024
_COMMIT = re.compile(r"^[0-9a-f]{40}(?:[0-9a-f]{24})?$")
_STATES = frozenset({"ok", "fail", "skip"})
#: Seconds between two tries of a lock another duty holds.
_LOCK_POLL_S = 5.0


def cache_root() -> Path:
    from . import wave
    return wave.root() / CACHE_DIR


def floor_files(base_dir) -> list[str]:
    """The guard floor of the base tree: the whole-tree guards
    (``pre_pr_check.whole_tree_guard_tests``) and the ``test_every_*``
    enumerators -- the two sets ``land.consuming_tests`` adds to every
    selection -- derived from the BASE tree alone, so every bundle on that
    base gets the same set."""
    import fnmatch

    from delfin.agent import pre_pr_check

    from . import land
    root = Path(base_dir)
    listing = land.git(["ls-files", "--", "tests/"], root).stdout.split()
    enum = {t for t in listing if t.endswith(".py")
            and fnmatch.fnmatchcase(t, land.ENUMERATOR_GLOB)}
    found = set(pre_pr_check.whole_tree_guard_tests(str(root), listing=listing)) | enum
    return sorted(t for t in found if (root / t).is_file())


def interpreter_id(python: str) -> dict:
    """What identifies the test interpreter: its resolved path and file, and
    each ``site-packages`` directory of both prefixes (an install or removal of a package changes that directory).
    Raises OSError when it cannot be read.

    Both prefixes, because a venv's ``bin/python`` is a link to its base
    interpreter: the prefix of the RESOLVED path is the base environment,
    while pytest and the tests' imports live in the venv's own
    ``site-packages``, under the prefix of the path as named. Read from the
    resolved path alone, two venvs on one base shared one key and an install
    into either changed nothing the key watched."""
    named = os.path.abspath(python)
    real = os.path.realpath(python)
    st = os.stat(real)
    prefixes = dict.fromkeys([Path(named).parent.parent, Path(real).parent.parent])
    sites = [[str(s), s.stat().st_mtime_ns]
             for prefix in prefixes
             for s in sorted(prefix.glob("lib/python3*/site-packages"))]
    return {"path": real, "size": st.st_size, "mtime_ns": st.st_mtime_ns,
            "site": sites}


def cache_key(base_sha: str, files, python: str, cage: dict) -> str:
    """One hash over every input of the floor's base run."""
    from . import landcheck
    blob = json.dumps({"schema": SCHEMA, "base": base_sha, "files": sorted(files),
                       "python": interpreter_id(python), "cage": cage,
                       "args": list(landcheck.OVERRIDE_ARGS),
                       "ini": landcheck.HARNESS_PYTEST_INI, "threads": pinned()},
                      sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def _digest(files, cases: dict) -> str:
    blob = json.dumps({"files": sorted(files), "cases": cases}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()


def entry_path(root, base_sha: str, key: str) -> Path:
    return Path(root) / base_sha / f"{key}.json"


def read_entry(path, base_sha: str, key: str, files) -> dict | None:
    """The cached floor run at ``path``, or None -- for a missing, linked,
    oversized, unparsable, partial or foreign entry alike (fail closed: an
    entry that is not exactly what this duty asks for is never a verdict)."""
    try:
        fd = os.open(str(path), os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
    except OSError:
        return None
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode) or st.st_size > _MAX_ENTRY:
            return None
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            entry = json.loads(fh.read().decode("utf-8"))
    except (OSError, ValueError):
        return None
    finally:
        if fd >= 0:
            os.close(fd)
    if not isinstance(entry, dict):
        return None
    cases = entry.get("cases")
    if (entry.get("schema") != SCHEMA or entry.get("base") != base_sha
            or entry.get("key") != key or entry.get("complete") is not True
            or entry.get("files") != sorted(files) or not isinstance(cases, dict)
            or not cases
            or not all(isinstance(k, str) and v in _STATES for k, v in cases.items())
            or entry.get("digest") != _digest(files, cases)):
        return None
    return entry


def write_entry(path, base_sha: str, key: str, files, cases: dict,
                seconds: float) -> bool:
    from ..state_file import write_json_atomic
    entry = {"schema": SCHEMA, "base": base_sha, "key": key, "files": sorted(files),
             "cases": dict(cases), "seconds": round(float(seconds), 1),
             "complete": True, "digest": _digest(files, cases)}
    try:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        write_json_atomic(path, entry, ensure_ascii=True, indent=0, sort_keys=True)
        return True
    except OSError:
        return False


class _Lock:
    """An exclusive lock on the entry while it is measured, so a second duty
    on the same base waits for the first one's run instead of repeating it.
    Polled, so the wait never outlasts the duty's own budget."""

    def __init__(self, path: Path, wait_s: float):
        self.path, self.wait_s, self.fh = path, wait_s, None

    def __enter__(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fh = open(self.path, "a")
        end = time.monotonic() + self.wait_s
        while True:
            try:
                fcntl.flock(self.fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return self
            except BlockingIOError:
                if time.monotonic() >= end:
                    self.fh.close()
                    raise RuntimeError(
                        "base: another duty is measuring this base's guard floor "
                        "for longer than this duty's budget -- NOT measured")
                time.sleep(_LOCK_POLL_S)

    def __exit__(self, *exc):
        self.fh.close()
        return False


def control(wt, run: str, base_sha: str, base_dir, present, pytest_dir, *,
            limit: float, result: dict, root=None) -> dict[str, str]:
    """The base control of ``present``, ``{case: state}``, as one run gave it.

    The files of the base's guard floor (:func:`floor_files`) come from the
    cache entry of ``(base_sha, floor files, interpreter, cage settings,
    harness configuration)`` when one is there, and are run ALONE on the base
    and stored when not; the rest of ``present`` is run as before. The floor
    is run by itself so a cached answer depends on nothing but its key.

    Every path that cannot use the cache -- no commit, the floor or the key
    cannot be derived, the directory cannot be written -- runs ``present`` in
    one run, exactly as the duty did before. ``result["floor_cache"]`` says
    which happened, and on a hit the seconds the first run took.
    """
    started = time.monotonic()
    tree = Path(base_dir)
    files: list[str] = []
    try:
        from . import land
        if not _COMMIT.match(str(base_sha or "")):
            raise ValueError("the base is not a commit id")
        files = floor_files(tree)
        key = cache_key(base_sha, files, land.test_python(wt, run),
                        land.test_cage(wt, run))
        path = entry_path(root or cache_root(), base_sha, key)
    except Exception as exc:  # any cause: no cache, the old single run
        files = []
        result["floor_cache"] = {"used": False,
                                 "why": f"{type(exc).__name__}: {str(exc)[:200]}"}
    floor = set(files) & set(present)
    if not floor:
        result.setdefault("floor_cache", {"used": False, "why": "no guard file selected"})
        return pytest_dir(tree, list(present), "base", limit=limit)
    with _Lock(path.with_suffix(".lock"), max(0.0, limit)):
        entry = read_entry(path, base_sha, key, files)
        hit = entry is not None
        if not hit:
            t = time.monotonic()
            cases = pytest_dir(tree, files, "base-floor", limit=limit)
            seconds = time.monotonic() - t
            stored = write_entry(path, base_sha, key, files, cases, seconds)
            entry = {"cases": cases, "seconds": seconds}
    on_base = dict(entry["cases"])
    rest = [t for t in present if t not in floor]
    if rest:
        left = limit - (time.monotonic() - started)
        if left <= 0:
            raise RuntimeError("base: no time left for the selection outside the "
                               "guard floor -- NOT measured, not green")
        on_base.update(pytest_dir(tree, rest, "base", limit=left))
    result["floor_cache"] = {"used": True, "hit": hit, "key": key[:16],
                             "files": len(files),
                             "floor_seconds": round(float(entry["seconds"]), 1),
                             "stored": True if hit else stored,
                             "seconds": round(time.monotonic() - started, 1)}
    return on_base


# -- a new test file whose import target the base does not have ---------------

#: The reason recorded for such a file's tests (the caller's vocabulary).
MODULE_ABSENT = "collection: module absent on base"
NAME_ABSENT = "collection: name absent on base"
_NO_MODULE = re.compile(r"ModuleNotFoundError: No module named '([\w.]+)'")
_NO_NAME = re.compile(r"ImportError: cannot import name '(\w+)' from '([\w.]+)'")


def _tracked(wt, rev: str, module: str) -> bool:
    """Whether ``module`` (dotted) is a file or a package at ``rev``."""
    from . import landcheck
    rel = module.replace(".", "/")
    got = landcheck._git(["ls-tree", "-r", "--name-only", rev, "--",
                          f"{rel}.py", f"{rel}/"], wt)
    if got.returncode != 0:
        raise RuntimeError(f"git ls-tree {rev} refused")
    return bool((got.stdout or "").strip())


def _top_names(source: str) -> set[str] | None:
    """The names a module binds at top level, or None when it can bind names
    a reading cannot see (a star import, a module ``__getattr__``)."""
    names: set[str] = set()
    for node in ast.parse(source).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name == "__getattr__":
                return None
            names.add(node.name)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            for a in node.names:
                if a.name == "*":
                    return None
                names.add(a.asname or a.name.split(".")[0])
        elif isinstance(node, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
            for t in (node.targets if isinstance(node, ast.Assign) else [node.target]):
                names.update(n.id for n in ast.walk(t) if isinstance(n, ast.Name))
        elif isinstance(node, (ast.If, ast.Try, ast.With, ast.For, ast.While)):
            return None
    return names


def _bindings(source: str, module: str, name: str = "") -> set[str]:
    """The local names the test file binds from ``module`` (or from
    ``module``'s ``name``), whatever the spelling of its import."""
    out: set[str] = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import) and not name:
            for a in node.names:
                if a.name == module or a.name.startswith(module + "."):
                    out.add(a.asname or a.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            for a in node.names:
                full = f"{node.module}.{a.name}"
                if name:
                    hit = node.module == module and a.name == name
                else:
                    hit = (node.module == module or node.module.startswith(module + ".")
                           or full == module or full.startswith(module + "."))
                if hit:
                    out.add(a.asname or a.name)
    return out


def _used(source: str, names: set[str]) -> bool:
    """Whether any of ``names`` is READ in the file (an import alone that no
    test touches would make every test of the file red on the base for free)."""
    return any(isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load) and n.id in names
               for n in ast.walk(ast.parse(source)))


def absent_on_base(wt, base_sha: str, rel: str, exc) -> dict | None:
    """``{"test", "reason", "target"}`` when the base run of test file ``rel``
    failed to COLLECT because what it imports is the bundle's own; else None.

    All of these must hold, or the file stays "not measured" as before:

    * ``rel`` is a file the bundle ADDS;
    * the run's error carries the collection failure of exactly that file
      (``junit_cases.NoVerdict.collection``), and its first error is a
      ``No module named 'M'`` or ``cannot import name 'N' from 'P'``;
    * the module (``M``, or ``P.N`` when that is a module) is in the repository
      at HEAD and not at the base -- or, for a name lifted into a module both
      have, ``N`` is bound at the top of ``P`` at HEAD and not at the base,
      with no star import or ``__getattr__`` that could bind it unseen;
    * the file imports that target and READS the name it binds.

    Any other collection error -- a syntax error, a missing third-party
    package, a helper the base has -- is a broken run, not a red one.
    """
    from . import landcheck
    collection = getattr(exc, "collection", None)
    if not isinstance(collection, dict) or not collection:
        return None
    try:
        if rel not in landcheck._new_paths(wt, base_sha):
            return None
        dotted = rel[:-3].replace("/", ".")
        texts = [t for k, t in collection.items() if k.lstrip(".") == dotted]
        if len(texts) != 1:
            return None
        source = landcheck._source(wt, rel).decode("utf-8")
        text = texts[0]
        m, n = _NO_MODULE.search(text), _NO_NAME.search(text)
        first = min((x for x in (m, n) if x), key=lambda x: x.start(), default=None)
        if first is None:
            return None
        if first is m:
            module, name = m.group(1), ""
        else:
            module, name = f"{n.group(2)}.{n.group(1)}", ""
            if not _tracked(wt, "HEAD", module):
                module, name = n.group(2), n.group(1)
        if not name:
            if _tracked(wt, base_sha, module) or not _tracked(wt, "HEAD", module):
                return None
            bound, reason = _bindings(source, module), MODULE_ABSENT
        else:
            stem = module.replace(".", "/")
            path = next(p for p in (f"{stem}.py", f"{stem}/__init__.py")
                        if landcheck._git(["cat-file", "-e", f"HEAD:{p}"], wt).returncode == 0)
            head = _top_names(landcheck._show(wt, "HEAD", path))
            base = _top_names(landcheck._show(wt, base_sha, path))
            if head is None or base is None or name not in head or name in base:
                return None
            bound, reason = _bindings(source, module, name), NAME_ABSENT
        if not bound or not _used(source, bound):
            return None
        return {"test": rel, "reason": reason,
                "target": f"{module}:{name}" if name else module}
    except Exception:  # any doubt: not red, the file stays "not measured"
        return None


def ignored_by_base_tree(wt: Path, base: str, added: list[str],
                         archive_tree, git) -> tuple[set[str], str]:
    """The added paths the BASE revision's ignore rules refuse, or why not.

    ``check-ignore --no-index`` reads the ``.gitignore`` files of the
    directory it runs in -- in the member's worktree those are the
    BRANCH's, so a branch that edits ``.gitignore`` would un-refuse its
    own paths (measured: emptying the ignore file flips ``check-ignore``
    from rc 0 to rc 1 for paths it refused before). The rules have to BE
    the base's: the base revision is extracted with ``archive_tree`` (the
    caller's own tree extractor -- the same one the base control uses, no
    second one) and the check runs there.

    ``check-ignore --no-index`` still needs a REPOSITORY (it reads
    ``.git/info/exclude`` and ``core.excludesFile`` from one), and the
    extracted tree is a plain directory: without ``git init`` it answers
    "not a git repository", fail-closed but blind. The init is
    bare-minimum -- no commit, no index -- so the rules it reads are the
    base's ``.gitignore`` files plus the operator repo's ``info/exclude``
    copied in.

    Fail closed: ``archive_tree`` failing, or git answering with a code
    outside its own {0, 1} (1 is git's own "none of them is ignored"),
    returns ``why`` -- never an empty set that would read as clean.

    ``archive_tree`` and ``git`` are the caller's own bindings
    (``land._archive_tree`` and ``land.git``), passed in so this module
    does not import ``land`` -- ``land`` imports this module, and a
    second extractor here would be the twin the reuse rule refuses.

    Output: ``(ignored, "")`` when git answered -- ``ignored`` holds the
    paths the base's rules refuse -- or ``(set(), why)`` with ``why``
    naming why the answer is NOT known.
    """
    base_tree = Path(tempfile.mkdtemp(prefix="land-base-ignore-"))
    try:
        archive_tree(wt, base, base_tree)
        git(["init", "-q"], base_tree)
        # ``info/exclude`` lives in the COMMON dir: a member's worktree is a
        # linked worktree whose ``.git`` is a file, so ``wt/.git/info`` is
        # never there (the cage binds the common ``info`` read-only).
        common = git(["rev-parse", "--path-format=absolute",
                      "--git-common-dir"], wt)
        if common.returncode != 0:
            raise RuntimeError(f"git rev-parse --git-common-dir failed "
                               f"({common.returncode})")
        excludes = Path((common.stdout or "").strip()) / "info" / "exclude"
        if excludes.is_file():
            (base_tree / ".git" / "info").mkdir(parents=True, exist_ok=True)
            shutil.copy2(excludes, base_tree / ".git" / "info" / "exclude")
        check = git(["check-ignore", "--no-index", "-z", "--stdin"],
                    base_tree,
                    input="\0".join(added) + "\0")
    except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
        return set(), (f"the base's ignore rules could not be read ({exc}), so "
                       "whether the branch adds an ignored path is NOT known")
    finally:
        shutil.rmtree(base_tree, ignore_errors=True)
    if check.returncode not in (0, 1):
        # Fail closed: a git that cannot answer is not a tree with
        # nothing to answer for. (1 is "none of them is ignored", git's
        # own no.)
        return set(), (f"git check-ignore could not answer ({check.returncode}: "
                       f"{(check.stderr or '').strip()[:120]}), so whether the "
                       "branch adds an ignored path is NOT known")
    # `-z` without `-v`: the answer is the ignored paths themselves, one
    # per NUL. With `-v` it would be four NUL-separated fields per match,
    # and a path containing a tab would be split by that parsing instead.
    return {p for p in (check.stdout or "").split("\0") if p.strip()}, ""


def added_or_nested_refusal(wt: Path, base: str, git, archive_tree,
                            gitlinks_in) -> str:
    """Why the branch ADDS a path `.gitignore` covers or a nested repository.

    The whole judge of the smuggled paths, extracted from ``land`` (this
    module is where ``land``'s size budget lets code live): ``git``,
    ``archive_tree`` and ``gitlinks_in`` are the caller's own bindings
    (``land.git``, ``land._archive_tree``, ``land._gitlinks_in``), so no
    second extractor or git runner lives here.

    Input: the member's worktree and its base. Output: one refusal
    sentence naming EVERY such path, or "".

    Two field cases, one mechanism (2026-12-07). A member committed
    ``scratch/PR.md`` and ``realrun.json`` although ``scratch/`` is in
    ``.gitignore`` -- a force-add -- and another created full repository
    copies inside its worktree, which arrive either as a gitlink
    (``git add`` of a directory that holds a ``.git``) or as an ordinary
    directory whose ``.git`` came along.

    Asked of git, not of the paths: ``check-ignore --no-index`` answers
    what the ignore rules say about a path that is ALREADY tracked (a
    plain ``check-ignore`` answers nothing for one), so a force-added
    file is still named. A gitlink is the ``160000`` mode in the raw
    diff -- the entry git records for a nested repository -- and it is
    what the tree carries whether the inner ``.git`` was committed or
    not.

    Only ADDED paths: a file already on main is not this branch's to
    answer for, and DELFIN's own tree has tracked files under ignored
    directories.
    """
    diff = git(["diff", "--name-only", "--diff-filter=A", "-z",
                f"{base}...HEAD"], wt)
    # A nested repository is a `160000` gitlink in the tree git records --
    # read from `ls-tree`, NOT from a diff: `safe_git` appends
    # `--ignore-submodules=all` to every `diff`, so a diff here shows neither
    # the gitlink nor the path (measured on the base: the gitlink was absent
    # from `git diff --name-only` while `ls-tree` listed
    # `160000 commit <sha>\t<path>`). The two trees are compared instead of
    # the diff, so a repository copy that was ALREADY on main is not this
    # branch's to answer for.
    def _links(rev: str) -> set[str]:
        tree = git(["ls-tree", "-r", "-z", "--full-tree", rev], wt)
        if tree.returncode != 0:
            raise RuntimeError(
                f"git ls-tree {rev} failed ({tree.returncode}: "
                f"{(tree.stderr or '').strip()[:120]})")
        return gitlinks_in(tree.stdout or "", rev)

    try:
        links = _links("HEAD") - _links(base)
    except RuntimeError as exc:
        # Fail closed: a tree that cannot be read is not a tree without a
        # nested repository.
        return (f"{exc}, so whether the branch carries a nested repository "
                "is NOT known")
    if diff.returncode != 0:
        # Fail closed: a list git could not give is not an empty list.
        return (f"git diff {base}...HEAD could not list the added paths "
                f"({diff.returncode}: {(diff.stderr or '').strip()[:120]}), so "
                "whether the branch adds an ignored path is NOT known")
    added = [p for p in (diff.stdout or "").split("\0") if p.strip()]
    if added:
        # The BASE's ignore rules, never the branch's own: ``check-ignore
        # --no-index`` reads the ``.gitignore`` files of the directory it
        # runs in, and this worktree's are the branch's -- a branch that
        # edits ``.gitignore`` would un-refuse its own paths. The judging
        # lives in ``ignored_by_base_tree`` above; it fails closed -- a
        # base whose rules cannot be read is not a tree whose added paths
        # are clean.
        ignored, why = ignored_by_base_tree(wt, base, added,
                                            archive_tree, git)
        if why:
            return why
    else:
        ignored = set()
    named: list[str] = []
    # A gitlink is invisible to the diff (see above), so the paths the TREE
    # comparison found are judged beside the ones the diff lists.
    for path in list(dict.fromkeys(added + sorted(links))):
        why = []
        if path in ignored:
            why.append("is ignored by the base's .gitignore")
        if path in links:
            why.append("is a nested repository (a gitlink, not its files)")
        if why:
            named.append(f"{path} ({', '.join(why)})")
    if not named:
        return ""
    # A branch that edits ignore rules is named IN the refusal: the rules
    # it is judged by are the base's (the check above ran in the base's
    # tree), and the reader must see which files of the branch touch them.
    edited = [p for p in git(["diff", "--name-only", f"{base}...HEAD"],
                             wt).stdout.split() if p.endswith(".gitignore")]
    tail = (" -- un-ignore and commit the real files, or drop the copy; "
            "a person lands a branch that changes .gitignore, not a member")
    if edited:
        return ("adds paths that cannot be reviewed as ordinary files: "
                + "; ".join(named)
                + " -- the branch also edits ignore rules: "
                + ", ".join(edited) + tail)
    return ("adds paths that cannot be reviewed as ordinary files: "
            + "; ".join(named) + tail)
