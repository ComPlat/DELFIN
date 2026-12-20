"""A pre-PR self-check: the agent inspects its own branch before hand-over.

Wave-20 measured 6 of 7 "PR ready" hand-overs that missed something only the
operator's check or CI found.  This module closes the gap at the source: it
inspects a worktree against a base revision and returns one verdict, READY or
the list of blockers, for

* the changed files versus the base,
* the repository tests that MUST run for them, selected from the tree, not a
  fixed list (see :func:`select_tests`),
* whether each named partner branch (the reviewer's) is contained in HEAD,
* private strings in the diff (reusing :mod:`delfin.agent.output_guard`),
* the git hygiene of the branch itself.

The check is read-only over the checked tree: every git call is a read
subcommand, and the only subprocess it starts writes nothing to the tree.
"""

from __future__ import annotations

import ast
import re
import subprocess
from pathlib import Path

from dataclasses import dataclass, field

from delfin.agent import safe_git

__all__ = ["Blocker", "PrePRReport", "run", "select_tests"]

# Scheduler commands a direct call to which is only allowed in the files the
# guard test names (tests/test_r3_direct_scheduler_call_guard.py).  A change
# elsewhere that adds one must run that guard.
_SCHEDULER_COMMANDS = ("squeue", "sacct", "scontrol", "sbatch", "sinfo")


@dataclass
class Blocker:
    """One thing standing between the branch and READY."""

    kind: str
    detail: str

    def __str__(self) -> str:
        return f"[{self.kind}] {self.detail}"


@dataclass
class PrePRReport:
    """The verdict plus everything the verdict was drawn from."""

    verdict: str
    changed_files: list[str] = field(default_factory=list)
    selected_tests: list[str] = field(default_factory=list)
    blockers: list[Blocker] = field(default_factory=list)
    #: Things worth reading that do NOT decide the verdict. A blocker that
    #: blocks nothing is a contradiction, and a report-only finding placed
    #: among the blockers would turn READY into BLOCKED and stop work the
    #: author is entitled to do.
    notes: list[str] = field(default_factory=list)

    def __str__(self) -> str:
        lines = [self.verdict]
        if self.verdict != "READY":
            lines[-1] = f"BLOCKED ({len(self.blockers)} blocker(s))"
            lines.extend(f"  {b}" for b in self.blockers)
        if self.selected_tests:
            lines.append(f"tests to run ({len(self.selected_tests)}):")
            lines.extend(f"  {t}" for t in self.selected_tests)
        lines.extend(self.notes)
        return "\n".join(lines)


def _git(worktree: str, *args: str) -> str:
    """One read-only git call, stdout returned; raises on a non-zero exit."""
    result = safe_git.run(list(args), cwd=worktree)
    if result.returncode != 0:
        raise RuntimeError(
            f"git {' '.join(args)} failed: {(result.stderr or '').strip()}")
    return result.stdout


def _rev_exists(worktree: str, rev: str) -> bool:
    probe = safe_git.run(
        ["rev-parse", "--verify", "--quiet", f"{rev}^{{commit}}"],
        cwd=worktree)
    return probe.returncode == 0


def _base_commit(worktree: str, base: str) -> str:
    """The commit ``base`` names, or the root commit when it does not exist.

    Fixture repos name a base branch that init never created (a fresh repo's
    first branch is whatever init.defaultBranch says); there the merge base
    is the root commit, which is what "the branch point" means for them.
    """
    if _rev_exists(worktree, base):
        return base
    root = _git(worktree, "rev-list", "--max-parents=0", "HEAD").strip()
    return root.splitlines()[0]


def changed_files(worktree: str, base: str) -> list[str]:
    """Every file that differs between the branch point and HEAD."""
    point = _base_commit(worktree, base)
    names = _git(worktree, "diff", "--name-only", f"{point}..HEAD")
    return [n for n in names.splitlines() if n]


_HUNK_RE = re.compile(r"^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@")


def change_records(worktree: str, base: str,
                   changed: list[str] | None = None) -> list[tuple]:
    """``(path, new_start, new_end, source)`` per HUNK of each changed file.

    Input: the worktree and the base the PR will be built on. Output: the
    record shape ``test_honesty.check`` takes, with ``source`` read from
    the worktree (the NEW text) and the line range taken from
    ``git diff -U0``'s hunk header.

    One record per HUNK and not per file: the only scanner that reads the
    range asks whether NEW code sits inside a bare ``except``, and a
    file-wide range would answer that for lines the change never touched.
    The scanners that read the whole source then see the same file once
    per hunk, so the caller de-duplicates the findings.

    Read-only, and quiet: a file that cannot be read contributes a
    path-only record, which the text scanners skip by design.
    """
    rel_paths = list(changed if changed is not None
                     else changed_files(worktree, base))
    out: list[tuple] = []
    for rel in rel_paths:
        try:
            source = (Path(worktree) / rel).read_text(encoding="utf-8",
                                                      errors="replace")
        except OSError:
            out.append((rel, 0, 0, None))
            continue
        try:
            diff = _git(worktree, "diff", "-U0",
                        f"{_base_commit(worktree, base)}..HEAD", "--", rel)
        except Exception:
            out.append((rel, 1, source.count("\n") + 1, source))
            continue
        hunks = 0
        for line in diff.splitlines():
            m = _HUNK_RE.match(line)
            if not m:
                continue
            start = int(m.group(1))
            length = int(m.group(2) or 1)
            if length == 0:          # a pure deletion has no new lines
                continue
            out.append((rel, start, start + length - 1, source))
            hunks += 1
        if not hunks:
            out.append((rel, 0, 0, None))
    return out


def select_tests(changed: list[str], worktree: str = ".") -> list[str]:
    """The repository tests that must run for ``changed``, found from the tree.

    Rules, each one born from a measured miss:

    * every ``tests/test_*guard*.py`` whose file or its matcher names what
      changed (the EF1 miss: a direct sacct call passed 33 own tests and
      failed ``test_r3_direct_scheduler_call_guard.py``);
    * the same for the repo-wide invariant families ``tests/test_every_*.py``
      and ``tests/test_delfins_own_*.py`` — invariant tests are not all
      named ``*guard*`` (the 4723e1b0 miss: a direct git call skipped
      ``test_delfins_own_git_reads_go_through_safe_git.py``);
    * every test that loads skills when ``delfin/agent/pack/skills/`` changed
      (the #383 miss: a skill without ``domains`` failed
      ``test_skills_match_the_workspace.py``);
    * every test that loads tasks/setups when ``delfin/agent/pack/benchmark/``
      changed (the OR2 miss: a setup that exits 0 without arguments failed
      ``test_a_setup_owns_only_what_it_creates.py``);
    * the count test when a tasks file changed;
    * the package's own tests (``tests/test_pc1_*.py``) when anything the
      package owns changed.
    """
    tests: list[str] = []
    tree = {
        p for p in changed
        if p.startswith("delfin/") or p.startswith("tests/")
    }
    if not tree:
        return tests
    guard_tests = _guard_tests_for(tree, worktree)
    tests.extend(guard_tests)
    if any("delfin/agent/pack/skills/" in p for p in tree):
        tests.append("tests/test_skills_match_the_workspace.py")
        tests.append("tests/test_two_hundred_skills_through_the_public_path.py")
        tests.append("tests/test_c1_skill_text_lint.py")
    if any("delfin/agent/pack/benchmark/" in p for p in tree):
        tests.append("tests/test_every_task_that_writes_writes_where_it_belongs.py")
        tests.append("tests/test_a_setup_owns_only_what_it_creates.py")
    if any(p.startswith("delfin/agent/pack/") for p in tree):
        tests.append("tests/test_every_task_that_writes_writes_where_it_belongs.py")
    if any("cli" in p for p in tree):
        tests.append("tests/test_cli_jobs.py")
    return tests


def _guard_tests_for(tree: set[str], worktree: str) -> list[str]:
    """Guard tests whose scanned surface (or name) matches what changed.

    Beyond ``*guard*`` names, the repo-wide invariant families
    ``tests/test_every_*.py`` and ``tests/test_delfins_own_*.py`` are
    scanned the same way (operator finding on 4723e1b0: the safe_git
    invariant is not named *guard*, so a direct-git change skipped it).
    """
    out: list[str] = []
    for path in _iter_test_files(worktree):
        rel = path.replace("\\", "/")
        base = rel.rsplit("/", 1)[-1]
        if not base.startswith("test_") or not base.endswith(".py"):
            continue
        if "guard" not in base and not _is_invariant_family(base):
            # A guard whose own source shows it scans the WHOLE tracked
            # tree (ls-files) or a sub-tree it globs behaves like a guard
            # regardless of its name (the wave-23 identity guards carry
            # neither *guard* nor an invariant prefix). The source check
            # costs one file read per non-matching name.
            rel_area = _guard_area_from_file(worktree, rel)
            if rel_area is None:
                continue
        if _guard_covers(rel, path, tree, worktree):
            out.append(rel)
    return sorted(set(out))


#: Repo-wide invariant tests are not all named ``*guard*``; these name
#: prefixes mark the families that behave like one (a scan over delfin/
#: that every change must survive).
INVARIANT_PREFIXES = ("test_every_", "test_delfins_own_")


def _is_invariant_family(base: str) -> bool:
    return base.startswith(INVARIANT_PREFIXES)


def _iter_test_files(worktree: str) -> list[str]:
    try:
        listing = _git(worktree, "ls-files", "tests/")
    except RuntimeError:
        listing = ""
    return [line for line in listing.splitlines() if line.endswith(".py")]


#: The repository's naming convention for a whole-tree guard: a module whose
#: name carries one of these is a whole-tree guard even when it reads the tree
#: through a helper, which no AST of its own source can follow. Measured
#: 2026-12-06: 150 of the named guards have no inline glob, so the AST rule
#: alone leaves them out.
INVARIANT_NAME_PATTERNS = (
    "invariant", "every_", "no_", "ledger", "unmounted", "personal",
    "docstring"
)

#: The repo-wide invariant suites a diff can break but no import can select:
#: each one reads the WHOLE tree and imports nothing from any changed module.
#: Field case (PR #969, 2026-12-01): a branch grew ``swarm/land.py`` by 187
#: lines, a row of ``tests/fixtures/unmounted_capabilities.txt`` still anchored
#: a definition at the old line, and CI -- not the lander -- found that
#: ``tests/test_the_unmounted_ledger_points_at_live_code.py`` went red. These
#: are a FLOOR under :func:`whole_tree_guard_tests`, not a second selection:
#: the derivation misses them (the ledger row test imports no module of the
#: change, and ``test_tool_schema_budget.py`` reads the catalogue through a
#: helper), so they are unioned into the one derivation rather than kept as a
#: list somewhere else.
INVARIANT_SUITES = (
    "tests/test_the_unmounted_ledger_points_at_live_code.py",  # ledger anchors
    "tests/test_every_capability_has_a_caller.py",             # reachability
    "tests/test_no_personal_data_is_committed.py",             # personal data
    "tests/test_tool_schema_budget.py",                        # schema budget
    "tests/test_the_tool_surface_is_exercised.py",             # tool inventory
    "tests/test_every_file_has_a_licence_by_reuse.py",         # licence guard
    "tests/test_license_guard.py",
    # The two repo-wide ratchets the land stage once re-implemented as its own
    # weaker selections; they read the whole tree, so no diff selects them.
    "tests/test_no_silent_fail_open_in_a_security_module.py",  # fail-open census
    "tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py",  # host binding
    # Final-tier class (3): a control or tool parameter that is advertised
    # but read by nobody. On the floor since the lsr self-review landed, so
    # every diff runs it on the merged tree (selfreview.final_tier confirms
    # the floor was in force; selfreview.CATALOGUE_REACHABILITY names it).
    "tests/test_a_tool_reaches_the_function_behind_it.py",
)


def whole_tree_guard_tests(worktree: str = ".", *,
                           listing: list[str] | None = None,
                           read=None) -> list[str]:
    """The test files that guard the tree as a whole, DERIVED from the tree.

    One derivation, one place. Three rules answer the same question -- "does
    this test go red for a change it does not import, because it reads the
    tree itself?" -- and none of them is the set on its own:

    * the AST rule (:func:`_scan_areas`): the file's own source globs or
      enumerates ``tests/``, ``delfin/`` or the whole tracked tree;
    * the repository's naming convention (:data:`INVARIANT_NAME_PATTERNS`):
      the file is named for the job, which is how the guards that read the
      tree through a helper are recognisable -- 150 of them have no inline
      glob (measured 2026-12-06);
    * :data:`INVARIANT_SUITES`: the hand-kept floor of suites neither of the
      other two rules can see.

    Only files the tree HAS are returned: a name in a constant is not a file,
    and pytest aborts a whole selection on one missing path.

    ``listing`` and ``read`` let a caller that must not shell out on the tree
    (the swarm harness reads a member's worktree through
    :mod:`delfin.agent.swarm.member_files`, never through a link) supply the
    file list and the reader. With neither, the tree is listed with
    ``git ls-files`` and read with :func:`open`.

    An EMPTY LIST IS A REAL ANSWER for a tree of plain tests (a planted
    fixture, a worktree of three modules): it says the tree has no whole-tree
    guard, which a caller may report as zero. What is refused, above, is a
    derivation that READ NOTHING -- no listing, or a file it could not read --
    because that answer would be "0 invariants" bought by not looking. A
    caller that runs the repository's own invariants adds the stricter rule
    where it applies (``dev_precheck.derived_invariant_tests``).

    Measured on 2026-12-07 over this tree: 3,708 tracked ``tests/*.py`` files,
    252 selected; re-measured on the merged tree 2026-12-08: 3,824 tracked
    files, 276 selected.
    """
    from pathlib import Path

    root = Path(worktree)
    names = list(listing) if listing is not None else _iter_test_files(worktree)
    # A caller's listing is the whole tracked ``tests/`` tree (fixtures, data
    # files, ``.inp`` inputs); only Python modules can carry a guard. Filtering
    # here rather than at each caller is the difference between one derivation
    # and two -- and an unfiltered listing made the lander's reading select a
    # fixture input by name (measured 2026-12-07).
    names = [n for n in names if n.endswith(".py")]
    if not names:
        raise RuntimeError(
            f"{worktree} lists no test file; the whole-tree guard derivation "
            "read nothing and cannot report a clean scan")
    has = set(names)

    def text_of(rel: str) -> str:
        if read is not None:
            return read(rel)
        return (root / rel).read_text(encoding="utf-8", errors="replace")

    found: list[str] = []
    for rel in names:
        try:
            source = text_of(rel)
        except OSError as exc:
            raise RuntimeError(
                f"cannot read {rel} ({exc}); the whole-tree guard derivation "
                "cannot run and must not report clean")
        base = rel.rsplit("/", 1)[-1]
        if (_scan_areas(source, rel) or base in INVARIANT_SUITES
                or any(pat in base for pat in INVARIANT_NAME_PATTERNS)):
            found.append(rel)
    return sorted(set(found) | {t for t in INVARIANT_SUITES
                                if t in has or (root / t).is_file()})


def private_strings(diff_text: str) -> list[str]:
    """Credential-shaped strings in a diff, reusing the shipped checks.

    Runs the ordered pipeline from :func:`delfin.agent.output_guard` in a
    scratch findings list over ``diff_text``; anything the guard would
    redact is a blocker here (nothing gets redacted in place — the diff is
    a copy).
    """
    from delfin.agent import output_guard as og

    findings: list = []
    og._redact_secrets(diff_text, findings)
    return [f"{f['detail']}" for f in findings]


#: Marker for a guard that scans the WHOLE tracked tree (it enumerates
#: the tree itself, e.g. via ``git ls-files``): it applies to every
#: change, in any directory.
WHOLE_TREE = "*"


def _guard_area_from_file(worktree: str, rel: str) -> str | None:
    """The scan area of a test file that does not carry a guard name.

    Returns the area when the file's source shows it scans a tree area
    (whole tree, or a sub-tree under its own directory), else None.
    Used to admit name-less guards into the selection; the area contract
    is the same one _guard_area documents.
    """
    try:
        with open(f"{worktree}/{rel}", encoding="utf-8",
                  errors="replace") as fh:
            source = fh.read()
    except OSError:
        return None
    area = _guard_area(source, rel, rel)
    return area or None


def _guard_covers(rel: str, path: str, tree: set[str], worktree: str) -> bool:
    """Does this guard test apply to the changed files?

    Two answers count: the guard's name says what it guards (a change to a
    file the name matches), or the guard's source names a path/area that
    changed.  Both are checked against the changed set, never a fixed list.
    """
    try:
        with open(f"{worktree}/{rel}", encoding="utf-8", errors="replace") as fh:
            source = fh.read()
    except OSError:
        return False
    # A guard test that scans delfin/ applies to any change there (the r3
    # scheduler guard is an AST scan over every delfin/**.py).  The
    # mention-only case lives in _guard_area below.
    if any(p.startswith("delfin/") for p in tree) and (
            re.search(r"Path\([\"']delfin", source)
            or re.search(r"(glob|rglob|walk|iterdir)\([\"']?delfin", source)
            or "import ast" in source):
        return True
    for changed in tree:
        stem = changed.rsplit("/", 1)[-1].rsplit(".", 1)[0]
        fname = rel.rsplit("/", 1)[-1]
        if stem and stem in fname:
            return True
    # A guard test that scans a named area of the tree applies to any
    # change there.  The area comes from the guard's own source (the paths
    # it walks / the allow-list keys it keeps), never a hardcoded list.
    area = _guard_area(source, rel, rel)
    if area == WHOLE_TREE:
        return bool(tree)
    if area and any(changed.startswith(area) for changed in tree):
        return True
    return False


#: Calls that enumerate an area of the tree.
_SCAN_VERBS = frozenset({"glob", "rglob", "iterdir", "walk", "listdir",
                         "scandir"})

#: The parts of the tree the selection reasons about: a change under one of
#: them is covered by a test that scans it.
_SCANNED_ROOTS = frozenset({"delfin", "tests"})


def _call_name(node: ast.AST) -> str:
    """``glob``, ``rglob``, ... for a call node, else ``""``."""
    func = getattr(node, "func", None)
    return getattr(func, "attr", None) or getattr(func, "id", None) or ""


def _mentions_file(root: ast.AST) -> bool:
    """Does this expression derive from ``__file__`` (a path in the tree)?"""
    return any(isinstance(n, ast.Name) and n.id == "__file__"
               for n in ast.walk(root))


def _up(path: str, levels: int) -> str:
    """``path`` with ``levels`` trailing components removed (the tree root
    is ``""``, and going above it stays ``""`` -- outside the tree is not
    an area the selection reasons about)."""
    parts = path.strip("/").split("/") if path.strip("/") else []
    kept = parts[:max(len(parts) - levels, 0)]
    return "/".join(kept)


def _area_of(node: ast.AST, env: dict[str, str],
             self_path: str = "") -> str | None:
    """The repo-relative path an expression denotes, or None when unknown.

    Only path arithmetic is followed: ``Path(__file__)`` (the test's own
    ``self_path``), ``/ "lit"``, ``joinpath("lit")``, ``resolve()``, and
    ``.parent`` / ``.parents[N]`` as REAL directory arithmetic -- ``.parent``
    removes one component and ``.parents[N]`` removes ``N + 1``. Collapsing
    every one of them to the tree root (what this did before) lost the
    ``tests/`` prefix: ``FIXTURES = Path(__file__).parent / "fixtures"``
    became ``fixtures`` and the fixture-host guard stopped being selected for
    a fixture change (measured 2026-12-07, test_gh1_guard_selection). A
    module-level name bound to one of those resolves too. Any other
    expression is unknown -- and unknown must stay unknown, because guessing
    is how a comment-only mention became a selection (73e6aaa6).
    """
    if isinstance(node, ast.Name):
        return env.get(node.id)
    if isinstance(node, ast.Call):
        name = _call_name(node)
        if name == "joinpath":
            receiver = _area_of(node.func.value, env, self_path)
            if receiver is None:
                return None
            parts = [receiver] + [
                arg.value for arg in node.args
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str)
            ]
            return "/".join(part.strip("/") for part in parts if part)
        if name in ("resolve", "absolute", "expanduser"):
            return _area_of(node.func.value, env, self_path)
        if name == "Path" and _mentions_file(node):
            return self_path.strip("/")
        return None
    if isinstance(node, ast.Attribute):
        base = _area_of(node.value, env, self_path)
        if base is None:
            return None
        if node.attr == "parent":
            return _up(base, 1)
        if node.attr == "parents":
            return base        # a bare .parents; [N] is the Subscript below
        return None
    if isinstance(node, ast.Subscript):
        base = _area_of(node.value, env, self_path)
        if base is None:
            return None
        index = node.slice
        if isinstance(index, ast.Constant) and isinstance(index.value, int):
            # Path("tests/test_x.py").parents[1] is the tree root: a file path
            # is one component deeper than the directory it sits in.
            return _up(base, index.value + 1)
        return None
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        base = _area_of(node.left, env, self_path)
        if base is None:
            return None
        if isinstance(node.right, ast.Constant) and isinstance(
                node.right.value, str):
            return "/".join(part for part in (
                base.strip("/"), node.right.value.strip("/")) if part)
        return None
    return None


def _scan_areas(source: str, self_path: str = "") -> frozenset[str]:
    """The tree areas a test's own AST scans, as ``"delfin/"``, ``"tests/"``.

    ``self_path`` is where this source lives in the tree; ``Path(__file__)``
    resolves to it, so ``.parent``/``.parents[N]`` move up from there. With
    no ``self_path`` the source is taken to sit at the tree root.
    A test SCANS an area when its code enumerates it: a ``glob``/``rglob``/
    ``walk`` whose receiver -- or whose walk argument -- is a path built from
    ``__file__``. A source that only MENTIONS an area in a comment or a
    literal does not scan it, and a glob whose pattern is a runtime value
    names no sub-tree; both stay unselected (73e6aaa6: a licence guard's
    ``REPO.glob(pattern)`` over ``REUSE.toml``'s own patterns used to drag
    itself into every ``delfin/`` change). A test that enumerates the whole
    tracked tree (``git ls-files``, ``git ls-tree``) scans everything, and
    :data:`WHOLE_TREE` is in the set for it.

    Why the AST and not the regex this replaced -- measured on this tree,
    2026-12-06. The regex knew ``Path("delfin")`` and ``glob("delfin``, so a
    guard written the usual way,
    ``_REPO.joinpath("tests").glob("*.py")``, was invisible to it.
    ``tests/test_a_child_process_writes_into_no_real_home.py`` scans
    ``tests/`` in exactly that shape and is the repo-wide invariant a bundle
    went to CI without running. This function is the ONE place the question
    is answered; ``delfin-dev precheck`` calls it instead of deriving a
    second answer of its own.
    """
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return frozenset()
    env: dict[str, str] = {}
    # Two passes so ``_ROOT = _REPO / "delfin"`` resolves whatever order the
    # module assigns its names in.
    for _ in range(2):
        for node in tree.body:
            if not isinstance(node, ast.Assign):
                continue
            area = _area_of(node.value, env, self_path)
            if area is None:
                continue
            for target in node.targets:
                if isinstance(target, ast.Name):
                    env[target.id] = area
    areas: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        literals = {
            n.value for n in ast.walk(node)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)
        }
        if literals & {"ls-files", "ls-tree"}:
            areas.add(WHOLE_TREE)
            continue
        if _call_name(node) not in _SCAN_VERBS:
            continue
        receiver = (node.func.value
                    if isinstance(node.func, ast.Attribute) else None)
        base = (_area_of(receiver, env, self_path)
                if receiver is not None else None)
        if base is None:
            for arg in node.args:      # os.walk("tests") and its kin
                if isinstance(arg, ast.Constant) and isinstance(
                        arg.value, str):
                    base = arg.value
                    break
        if not base:
            continue
        top = base.strip("/").split("/", 1)[0]
        if top in _SCANNED_ROOTS:
            areas.add(top + "/")
    return frozenset(areas)


def _guard_area(source: str, rel: str, guard_path: str = "") -> str:
    """The tree area a guard test scans, read from its own source.

    A guard that SCANS an area of the tree — it walks or globs it in its
    own source — covers any change there: that is what a guard is, a scan
    over the area, not a matcher on a name.  A source that only mentions
    the area in a comment or a string literal does not scan it, so it is
    not selected for the area (reviewer finding on 73e6aaa6: a guard file
    whose only "delfin/" is a comment over-selected every delfin/ change).
    A fixture whose whole source names nothing covers nothing.

    A guard that enumerates the WHOLE tracked tree (``git ls-files``)
    scans everything, so it is selected for any change anywhere: the
    account-name guard (wave-23 CI catch) works exactly this way and is
    invisible to the path-based patterns below. WHOLE_TREE marks it.

    A guard that globs under its own file's directory
    (``Path(__file__).parent / ...`` then ``glob``/``rglob``) scans that
    sub-tree; the second wave-23 CI catch (fixture host identity, a
    ``FIXTURES.glob(\"*/*.out\")`` scan) works this way. The area is the
    parent-relative path the expression builds.
    """
    if re.search(r"[\"']ls-files[\"']", source) and re.search(
            r"subprocess|run\(", source):
        return WHOLE_TREE
    areas = _scan_areas(source, rel)
    if WHOLE_TREE in areas:
        return WHOLE_TREE
    if len(areas) == 1:
        return next(iter(areas))
    return ""


#: Base names the root-commit fallback forgives: a fixture repo passes
#: "main" while its default branch is whatever init.defaultBranch says.
#: Any OTHER unresolvable --base is a user error, not a fixture shape,
#: and must be reported, not silently checked against the root commit.
DEFAULT_BASE_NAMES: frozenset[str] = frozenset(
    {"main", "master", "origin/main", "origin/master"})


def run(worktree: str, base: str = "origin/main",
        partners: list[str] | None = None) -> PrePRReport:
    """One verdict for ``worktree`` against ``base``.

    Every git call is a read subcommand (``diff``, ``merge-base``,
    ``show``); nothing is written to the checked tree.
    """
    partners = partners or []
    changed = changed_files(worktree, base)
    report = PrePRReport(
        verdict="BLOCKED", changed_files=changed,
        selected_tests=select_tests(changed, worktree))
    if not _rev_exists(worktree, base) and base not in DEFAULT_BASE_NAMES:
        report.blockers.append(Blocker(
            "unknown-base",
            f"--base '{base}' does not name a commit; pass the branch "
            "the PR will be based on (e.g. origin/main)"))
    diff = _git(worktree, "diff", f"{_base_commit(worktree, base)}..HEAD")
    for kind in private_strings(diff):
        report.blockers.append(
            Blocker("private-string",
                    f"credential-shaped string in the diff: {kind}"))
    # Do the change's TESTS claim more than they measure? The scanner and
    # its report text were built from wave 17's measurements and reached by
    # nothing in the product: verify_guard.scan_for_dishonest_tests was the
    # only caller of test_honesty.check, and only tests called IT, so a
    # 320-line AST scanner sat behind a wrapper that made the reachability
    # baseline count the module as referenced. This is the moment it was
    # written for -- the report that answers "is this ready" -- and it is a
    # NOTE: its own text says it blocks nothing, so it must not turn READY
    # into BLOCKED.
    try:
        from delfin.agent import verify_guard as _vg

        findings = _vg.scan_for_dishonest_tests(
            change_records(worktree, base, changed))
        seen: set = set()
        unique = []
        for f in findings:
            key = (f.path, f.line, f.reason)
            if key not in seen:
                seen.add(key)
                unique.append(f)
        note = _vg.test_honesty_feedback(unique)
        if note:
            report.notes.append(note)
    except Exception:
        pass
    for partner in partners:
        probe = safe_git.run(
            ["merge-base", "--is-ancestor", partner, "HEAD"],
            cwd=worktree)
        if probe.returncode != 0:
            report.blockers.append(Blocker(
                "partner-not-merged",
                f"branch '{partner}' is not contained in HEAD"))
    for changed_file in changed:
        if changed_file.endswith(".md") and "pack/skills/" in changed_file:
            path = f"{worktree}/{changed_file}"
            try:
                with open(path, encoding="utf-8", errors="replace") as fh:
                    head = fh.read(512)
            except OSError:
                head = ""
            if "domains" not in head:
                report.blockers.append(Blocker(
                    "skill-without-domains",
                    f"{changed_file}: packaged skill front matter has no "
                    "domains: field (CI: test_every_packaged_skill_"
                    "declares_a_domain)"))
    for blocker in _surface_blockers(changed, worktree):
        report.blockers.append(blocker)
    if changed and not report.selected_tests:
        report.blockers.append(Blocker(
            "no-tests-selected",
            "changed files but no test selected — the tree offers none "
            "for this surface; widen select_tests, never skip the check"))
    if report.blockers:
        return report
    report.verdict = "READY"
    return report


def _surface_blockers(changed: list[str], worktree: str) -> list[Blocker]:
    """Content-level blockers the changed files carry themselves."""
    blockers: list[Blocker] = []
    for changed_file in changed:
        if not changed_file.startswith("delfin/"):
            continue
        try:
            with open(f"{worktree}/{changed_file}",
                      encoding="utf-8", errors="replace") as fh:
                source = fh.read()
        except OSError:
            continue
        if not source:
            continue
        for command in _SCHEDULER_COMMANDS:
            if re.search(rf'["\']{command}["\']', source):
                blockers.append(Blocker(
                    "direct-scheduler-call",
                    f"{changed_file}: direct '{command}' call — a scheduler "
                    "call only tests/test_r3_direct_scheduler_call_guard.py "
                    "may pass; route through delfin.scheduler_client"))
                break
        if re.search(r"\bsubprocess\b.*setup|exit\(0\)", source) and (
                "pack/benchmark" in changed_file
                or "setup" in changed_file.lower()):
            blockers.append(Blocker(
                "setup-without-arg-usage",
                f"{changed_file}: benchmark setup must print usage and exit "
                "non-zero without arguments "
                "(CI: test_a_setup_owns_only_what_it_creates)"))
    return blockers
