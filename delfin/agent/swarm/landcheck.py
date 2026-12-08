"""The lander's self-check, as code the land stage runs -- not advice in a brief.

On 2026-12-03 both landed waves failed their independent deep review for
reasons a lander's own test duty could have measured mechanically:

* w62 (PR #1011): a deterministic failure (``bool()`` of a new dict subclass
  raised) and a checked report that went red against CURRENT main were hidden,
  because the comparison ran on a STALE base in batches. A serial run on the
  bundle MERGED WITH CURRENT origin/main shows both.
* w67 (PR #1009): a new pty test had never been red (it passes on origin/main),
  and a test's input was the old renderer's own drawing, a shape the product
  never produces.
* PR #1016: 4 of 11 hand-made mutants survived the tests the bundle added, and
  a path import instead of executing checked bytes was caught only by a test
  added afterwards.
* PR #1015: one blank line inserted at the top of ``api_client.py`` gave 17
  failures -- a test pinned the file's line numbers and would break the next
  unrelated PR.

This module holds the four checks that measure those, as selections the land
stage makes from the diff (deterministic, no model judgement), and the request
file a member writes to ask for them:

1. :func:`merged_tree` -- current ``origin/main`` merged into a temporary copy
   of the bundle's HEAD (``git merge-tree``, which writes only objects), so the
   consuming suites run on what will actually be on main. A conflict is a
   finding with its files, never a silent stale base.
2. :func:`added_tests` -- the test functions the bundle ADDS, by node id, for
   the run on the base with the base's product code: a new test that passes
   there measured nothing.
3. :func:`mutants` -- at most :data:`MAX_MUTANTS` one-line mutations of the
   decisive changed lines of the product files, chosen deterministically.
4. :func:`drift_files` -- the files one blank line is inserted into, to find a
   test that pins line numbers.

The selections run nothing themselves: every test run goes through
:func:`run_caged`, which calls ``land.run_branch_code`` (the cage). A host that
cannot build the cage therefore reports that it could not measure these, and
never measures them uncaged -- which is why w131 stopped instead of weakening
the cage.

The base is fetched in the OPERATOR's repository (:func:`refresh_base`), never
through the member's worktree, and resolved to one commit before anything else
runs: every later git call of the duty is handed that commit, not the ref name.
"""
from __future__ import annotations

import ast
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

from ..state_file import write_json_atomic

#: The request a member writes to ask the land stage for the duty. The whole
#: content is one optional key: the selection is the stage's, not the member's.
REQUEST_REL = "scratch/landtest.json"

#: Where the result is COPIED for the member to read, next to the lander's
#: other evidence. The gate never reads this copy: a member can write its own
#: worktree (it is the member's), so a result read from there is the member's
#: word and not the harness's measurement.
RESULT_REL = "scratch/landtest/result.json"

#: The harness's own record of the last measurement, under the RUN's directory
#: (``wave.run_dir(run)``), keyed by the HEAD it measured. Written by the
#: stage's process, in the run's tree -- which no member's cage can write. The
#: member's ``RESULT_REL`` copy is for reading, never for the gate.
RECORD_REL_TMPL = "{tid}.landtest_result.json"

#: The characters a base ref may hold before it reaches a git argv
#: (:func:`check_base`). The base is always the HARNESS's (the run's task
#: base); a member's request cannot name one, because a member that could
#: choose the base could choose one its own commit is a descendant of, and
#: measure nothing.
BASE_REF = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._/@{}-]*$")

#: Files that let a tree rewrite the RESULT of a test run: a test hook
#: (``conftest.py`` at ANY depth), pytest's own configuration (which can carry
#: ``addopts``), and Python's start-up hooks. A bundle that ships one of these
#: decides how its own failures are read, so it is a finding for a person --
#: never a measured pass (P6, measured: a conftest rewriting 'failed' to
#: 'passed' for the merged and drift trees turned a red bundle clean).
#: pytest 9 also reads ``.pytest.ini``, ``pytest.toml`` and ``.pytest.toml``
#: (measured 2026-12-06: ``python_functions = nope_*`` in any of the three made
#: the bundle's red tests uncollected and the bundle measured clean).
CONFIG_NAMES = frozenset({"conftest.py", "pytest.ini", ".pytest.ini",
                          "pytest.toml", ".pytest.toml", "tox.ini",
                          "setup.cfg", "pyproject.toml"})
CONFIG_SUFFIXES = (".pth",)
CONFIG_DIRS = frozenset({"sitecustomize"})
#: Files read by a person on a screen: the dashboard (which builds its pages
#: in Python -- components and injected JavaScript -- so a panel's module is
#: as much a UI path as a static asset), the terminal UI, and the page-check
#: driver that measures either. A change under one of these is a change to
#: what somebody sees, which is why a claim about it needs a test that drives
#: a page and not only one that builds the object (item 7, 2026-12-07).
UI_PATHS = ("delfin/dashboard/", "delfin/voila_assets/", "tui/",
            "scripts/page_check.py")

#: The words a report uses when it claims what a PERSON sees or does. Taken
#: from this repository's own page tests, which say "measured in the real
#: page", name "the agent tab"/"the sidebar"/"the button", and check what
#: "the terminal" shows. Matched as whole words, so "day" is not "page".
UI_WORDS = ("page", "pages", "browser", "tab", "tabs", "sidebar", "button",
            "menu", "widget", "dashboard", "click", "clicks", "screen",
            "terminal", "panel", "dialog", "window")

#: How a test drives a page or a TUI rather than calling the code behind it:
#: the repository's own driver, a browser automation library, or the terminal
#: session's own channel. A test that imports a dashboard module and builds a
#: widget matches none of these, which is exactly the gap: the object exists,
#: and nothing paints it.
PAGE_DRIVERS = (r"page_check", r"\bplaywright\b", r"\bselenium\b",
                r"\bchromium\b", r"\badbrowser\b", r"pyppeteer",
                r"\bpty\b", r"\bpexpect\b", r"tmux", r"\bxdotool\b")

#: Every run also gets these, so the tree's own ``addopts`` cannot narrow the
#: selection. ``--continue-on-collection-errors``: without it one file that
#: cannot be collected stops pytest before any other test runs (exit 2), and
#: the rest of the selection had no case at all in the report.
OVERRIDE_ARGS = ("-o", "addopts=", "--continue-on-collection-errors")

#: The pytest configuration every caged run is given (``-c``), instead of
#: whatever the tree carries. Empty on purpose: this repository has no
#: ``[tool.pytest.ini_options]``, ``pytest.ini``, ``setup.cfg`` or ``tox.ini``
#: pytest section, so pinning a run to this file changes nothing it relies
#: on, while a tree's ``.pytest.ini`` with ``addopts = --deselect ...`` (or a
#: name a later pytest learns to read) no longer reaches it. Measured on
#: pytest 9.1.1: the tree's conftests still load.
HARNESS_PYTEST_INI = ("# the land gate's own pytest configuration "
                      "(delfin/agent/swarm/landcheck.py)\n[pytest]\n")


def is_config_path(path: str) -> bool:
    """Whether *path* (repository-relative, ``/``-separated) is a route that
    decides what a test run REPORTS: a name of :data:`CONFIG_NAMES` at any
    depth, a :data:`CONFIG_SUFFIXES` file, or a file inside a
    :data:`CONFIG_DIRS` package.

    The one answer to that question for the land gate (``land.check``) and
    for this self-check (:func:`config_paths`): the two kept their own lists
    until 2026-12-06, and the gate's lacked ``.pth`` and ``sitecustomize``.
    """
    parts = str(path).split("/")
    name = parts[-1]
    return (name in CONFIG_NAMES or name.endswith(CONFIG_SUFFIXES)
            or any(p in CONFIG_DIRS for p in parts[:-1]))


def harness_pytest_args(scratch, tree) -> list[str]:
    """The arguments that keep a caged pytest run from reading the tree's own
    configuration -- the one override every run path of the land stage uses
    (``land._pytest_run``, ``land.test_duty``, :func:`run_caged`).

    ``scratch`` is a directory of the harness's the run may read (the report
    directory: bound into the cage, removed afterwards); the harness's ini
    file is written there. ``tree`` is the directory pytest runs in.

    * ``-c=<harness ini>`` -- pytest reads that file and none of the tree's
      (``.pytest.ini``, ``pytest.toml``, ``pyproject.toml``, ...).
    * ``--rootdir=<tree>`` -- ``-c`` alone moves the rootdir to the ini's
      directory, outside the tree, and every JUnit ``classname`` then came out
      EMPTY (measured on pytest 9.1.1), so two files' ``test_same`` were one
      case to every comparison keyed by ``classname.name``.
    * :data:`OVERRIDE_ARGS` -- ``addopts`` emptied even if a ``-c`` file were
      ever to carry one, and collection errors do not end the run.
    """
    ini = Path(scratch) / "harness.ini"
    ini.write_text(HARNESS_PYTEST_INI)
    return [f"-c={ini}", f"--rootdir={tree}", *OVERRIDE_ARGS]


#: At most this many mutants per bundle, chosen by (file, line, column) so two
#: runs report the same ones. A mutation gate that grows without bound stops
#: being run at all.
MAX_MUTANTS = 25

#: The wall-clock cap of one duty, mutations and drift included. Reaching it
#: truncates the report and says so; it never reports "no survivor" over a
#: window it did not finish. Measured 2026-12-06 on the operator host: with
#: 900 s the merged run got about 350 s and a 93-file selection did not
#: finish in the cage under load, so every lander got "no verdict" and could
#: not reach final; the same selections take 15-50 minutes in the operator's
#: own runs. ``agent.swarm.land_check_budget_s`` overrides it per host.
BUDGET_S = 5400.0


def configured_budget() -> float:
    """``agent.swarm.land_check_budget_s``, or :data:`BUDGET_S`.

    A value that is not a positive number is the default, never 0 (which
    would make every duty report "not measured")."""
    from . import land
    try:
        value = float(land._swarm_settings().get("land_check_budget_s"))
    except (TypeError, ValueError):
        return BUDGET_S
    return value if value > 0 else BUDGET_S

#: How often the stage resumes a lander over the same blocking result before it
#: holds the member for a person instead (as the stage's other resumes do).
MAX_RESUMES = 3

#: The five core files: a blank line at the top of any of them must not break
#: the tests a bundle adds. Measured on PR #1015 (17 failures from one line).
CORE_FILES = (
    "delfin/agent/api_client.py",
    "delfin/agent/engine.py",
    "delfin/agent/cli.py",
    "delfin/agent/repl.py",
    "delfin/agent/subagents.py",
)

#: Fixtures that ARE line anchors by design: a blank line at the top of
#: ``unmounted_capabilities.txt`` shifts the line every row cites, and the test
#: that reads it is meant to fail then. Exempt by name, never by pattern, so
#: the exemption cannot quietly grow -- ``tests/`` pins this tuple.
LEDGER_ANCHORS = (
    "tests/fixtures/unmounted_capabilities.txt",
)

#: Where a surviving mutant BLOCKS the landing: a path check, a permission or
#: gate decision, key or secret handling, or a cage argument. Comparable, not
#: identical, to ``swarm.spec.PROTECTED_GLOBS``: that list is the write-scope
#: frame (a spec may not claim those files), this one is "a test must notice a
#: change here", which also covers the cage and the secret redaction. A path
#: ending in ``/`` covers the package.
SECURITY_RELEVANT_MODULES: tuple[str, ...] = (
    "delfin/agent/sandbox.py",              # the path allow/deny decisions
    "delfin/agent/permission_rules.py",     # the permission decisions
    "delfin/agent/approval_guard.py",       # the approval gates
    "delfin/agent/api_client.py",           # the self-modification guard, keys
    "delfin/agent/scrub.py",                # child env and tool-result redaction
    "delfin/agent/web_tools.py",            # egress, the untrusted text path
    "delfin/agent/swarm/branch_cage.py",    # the cage's arguments and env
    "delfin/agent/swarm/member_files.py",   # the walk that refuses links
    "delfin/agent/swarm/realrun.py",        # secret redaction of the logs
    "delfin/agent/swarm/guard.py",          # the guard's load and memory caps
    "delfin/agent/swarm/policy.py",         # the deny patterns
    "delfin/agent/swarm/spec.py",           # the protected globs
    "delfin/agent/swarm/land.py",           # the land gate's own refusals
    # Which model a role is ALLOWED to run on, and the table it reads: a row
    # that admits the wrong model is a permission decision, and PR #1016's
    # hand-made mutants of exactly this module survived its own tests.
    "delfin/agent/swarm/admission.py",
)

_TEST_DEF = (ast.FunctionDef, ast.AsyncFunctionDef)


def _git(args, wt, *, timeout: int = 600, text: bool = True):
    """git on the bundle's worktree, through the land gate's own ``git``."""
    from . import land
    return land.git(list(args), Path(wt), timeout=timeout, text=text)


def _show(wt, rev: str, path: str) -> str:
    """A file's content at ``rev`` -- HEAD's truth, not the worktree's."""
    r = _git(["show", f"{rev}:{path}"], wt)
    if r.returncode != 0:
        raise RuntimeError(f"{rev}:{path} cannot be read: {r.stderr[-200:]!r}")
    return r.stdout or ""


def changed_paths(wt, base: str, rev: str = "HEAD") -> list[str]:
    """Every path the bundle changes against ``base``, sorted.

    ``rev`` is the bundle's tip: ``HEAD`` for the member's own worktree, another
    ref for a replay of a landed branch (which is how the real branches the deep
    review refused are measured without checking them out).
    """
    # ``-z``: a path with a space, a tab or a non-ASCII letter (which git
    # quotes otherwise) is still one path. A diff git refused is not "the
    # bundle changes nothing": every selection built on it would be empty.
    got = _git(["diff", "--name-only", "-z", f"{base}...{rev}"], wt)
    if got.returncode != 0:
        raise RuntimeError(f"git diff {base}...{rev} failed: "
                           f"{(got.stderr or '')[-200:]!r}")
    return sorted(p for p in (got.stdout or "").split("\0") if p)


def product_files(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The ``.py`` files the bundle changes that are not tests: what it ships."""
    return [f for f in changed_paths(wt, base, rev)
            if f.endswith(".py") and not f.startswith("tests/")]


def _sources_at(wt, rev: str, paths=None) -> dict[str, str]:
    """``{path: source}`` of the product ``.py`` files under ``delfin/`` at ``rev``.

    Read through :func:`delfin.agent.quality.rev_blobs`, the one reader of a
    revision's files. ``paths`` narrows the set; a path that does not exist at
    ``rev`` is simply absent.
    """
    from delfin.agent.quality import rev_blobs
    want = None if paths is None else set(paths)
    keep = lambda p: (p.startswith("delfin/") and p.endswith(".py")
                      and "/tests/" not in p and (want is None or p in want))
    return {p: data.decode("utf-8", "replace") for p, data in rev_blobs(wt, rev, keep)}


def prior_art(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """The definitions main already has that the bundle's new ones resemble.

    See :mod:`delfin.agent.swarm.prior_art`. A definition the bundle removes
    from main is a move, not prior art for the one it adds.
    """
    from . import prior_art as pa
    changed = [p for p in product_files(wt, base, rev) if p.startswith("delfin/")]
    if not changed:
        return []
    before = _sources_at(wt, base)
    after = _sources_at(wt, rev, changed)
    existing: dict[str, dict] = {}
    for path, src in before.items():
        for q, d in pa.definitions(path, src).items():
            existing[f"{path}::{q}"] = d
    added: dict[str, dict] = {}
    gone: set[str] = set()
    for path in changed:
        now = pa.definitions(path, after.get(path, ""))
        was = pa.definitions(path, before.get(path, ""))
        added.update({f"{path}::{q}": d for q, d in now.items() if q not in was})
        gone.update(f"{path}::{q}" for q in was if q not in now)
    # A definition the bundle deletes is not one it could have reused: a
    # name that leaves one module and arrives in another moved, and one
    # renamed in place was renamed.
    return pa.candidates(added, existing, frozenset(gone))


def added_or_changed_tests(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The test files the bundle adds or changes: the selection the gate runs."""
    return [f for f in changed_paths(wt, base, rev)
            if f.startswith("tests/") and f.endswith(".py")]


def config_paths(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The run-configuration files the bundle adds or changes, sorted (P6).

    A ``conftest.py`` at any depth, ``pytest.ini``/``.pytest.ini``/
    ``pytest.toml``/``.pytest.toml``/``tox.ini``/``setup.cfg``/
    ``pyproject.toml`` (``addopts`` lives there), a ``.pth`` file and a
    ``sitecustomize`` module can change what a test run REPORTS -- a hook that
    rewrites 'failed' to 'passed' turned a red bundle into a measured pass.

    Read from the DIFF, never from the worktree: what ships is what the merged
    and drift trees run, and the diff is what the commit carries.
    """
    return sorted(p for p in changed_paths(wt, base, rev) if is_config_path(p))


def check_base(base) -> str:
    """``base`` as git may be handed it, or ``ValueError`` (P1b).

    The ref reaches a git ARGV, so a value that starts with ``-`` is an option
    and not a ref (``--exec=...``), and anything outside a ref's own character
    set is not one either. A member's request cannot select the base at all;
    this validates the ref the HARNESS chose before it is used.
    """
    ref = str(base or "")
    if not ref or ref.startswith("-") or not BASE_REF.match(ref):
        raise ValueError(f"not a git ref: {ref!r}")
    return ref


def record_path(run: str, tid: str):
    """The harness's own result file for ``tid`` in ``run`` (or None).

    ``None`` when the run does not resolve (a terminal verb called with a run
    name that names no directory): the caller then measures without persisting,
    which is still a measurement -- it is just not one a final mark can read.
    """
    if not (run and tid):
        return None
    try:
        from . import wave
        return wave.run_dir(run) / RECORD_REL_TMPL.format(tid=tid)
    except Exception:
        return None


def write_record(run: str, tid: str, result: dict) -> bool:
    """Persist the result in the RUN's tree, keyed by the HEAD it measured."""
    path = record_path(run, tid)
    if path is None:
        return False
    try:
        write_json_atomic(path, result, ensure_ascii=True, indent=1, sort_keys=True,
                          newline=True)
        return True
    except OSError:
        return False


def read_record(run: str, tid: str) -> dict | None:
    """The harness's last result for ``tid``, or None -- NEVER the member's copy.

    This is the only read the gate's verdict may take (P1/P2). A result the
    member wrote in its own worktree is the member's word: the stage wrote a
    copy there for it to READ, and a member that overwrites it (P2: ``{"findings":
    []}`` after "2 blocking findings") must not change the verdict.
    """
    path = record_path(run, tid)
    if path is None:
        return None
    try:
        got = json.loads(path.read_text())
    except (OSError, ValueError):
        return None
    return got if isinstance(got, dict) else None


_HUNK = re.compile(r"^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@")


def added_lines(wt, base: str, rev: str = "HEAD") -> dict[str, set[int]]:
    """The line numbers the bundle ADDS, per path, on the branch's side.

    Input: the worktree and its base. Output: ``{path: {line, ...}}`` from
    ``git diff -U0``, so the numbers are the branch's own. A file the diff
    shows as new carries every line it has (``-U0`` plus the whole file).
    """
    out: dict[str, set[int]] = {}
    cur = ""
    nxt = 0
    for line in (_git(["diff", "-U0", f"{base}...{rev}"], wt).stdout or "").splitlines():
        if line.startswith("+++ b/"):
            cur = line[6:]
            out.setdefault(cur, set())
            continue
        m = _HUNK.match(line)
        if m:
            nxt = int(m.group(1))
            continue
        if line.startswith("+") and not line.startswith("+++"):
            out.setdefault(cur, set()).add(nxt)
            nxt += 1
    return out


def added_tests(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The test FUNCTIONS the bundle adds, as pytest node ids, sorted.

    A function counts as added when its ``def`` line or any line of its body is
    a line the diff adds -- the unit whose "red on the base" is meaningful. A
    test that changes its body in place is included too: the body is what
    measures.
    """
    added = added_lines(wt, base, rev)
    whole = _new_paths(wt, base, rev)
    out: list[str] = []
    for path in added_or_changed_tests(wt, base, rev):
        try:
            src = _show(wt, rev, path)
            tree = ast.parse(src)
        except (RuntimeError, SyntaxError):
            continue
        once = added.get(path) or set()
        for cls, node in _test_defs(tree):
            span = range(node.lineno, (node.end_lineno or node.lineno) + 1)
            if path in whole or any(n in once for n in span):
                out.append(f"{path}::{cls}{node.name}")
    return sorted(set(out))


def _test_defs(tree: ast.AST):
    """``(class prefix, node)`` for every test function, module and class level."""
    for node in tree.body:
        if isinstance(node, _TEST_DEF) and node.name.startswith("test"):
            yield "", node
        elif isinstance(node, ast.ClassDef) and node.name.startswith("Test"):
            for inner in node.body:
                if isinstance(inner, _TEST_DEF) and inner.name.startswith("test"):
                    yield f"{node.name}::", inner


def _new_paths(wt, base: str, rev: str = "HEAD") -> frozenset[str]:
    """The paths the bundle creates (``A`` in ``--diff-filter``)."""
    got = _git(["diff", "--name-only", "--diff-filter=A", f"{base}...{rev}"], wt)
    return frozenset((got.stdout or "").split())


def operator_repo(run: str, wt) -> Path:
    """The repository the HARNESS owns for ``run``: ``state["repo"]``.

    Never derived from the member's worktree: its ``.git`` file and its
    ``config.worktree`` are the member's to write (``wave._launch`` turns on
    ``extensions.worktreeConfig``, and the member's gitdir is writable in its
    cage). A caller that names no run (a person's own checkout, a test) gets
    ``wt`` itself, which is then that person's repository.
    """
    if run:
        try:
            from . import wave
            repo = (wave.load_state(run) or {}).get("repo")
        except Exception:
            repo = None
        if repo:
            return Path(str(repo)).expanduser()
    return Path(wt)


def _operator_git(args, repo, *, timeout: int = 120):
    """git on the operator's repository, with no worktree's configuration.

    ``GIT_DIR`` is the repository's COMMON directory, so git reads the
    repository's own ``config`` (and the main worktree's ``config.worktree``)
    and never a linked worktree's ``worktrees/<id>/config.worktree``. Measured
    2026-12-06: a member that wrote ``url.<its own>.insteadOf <origin's url>``
    into its ``config.worktree`` had the per-land fetch, run in its worktree,
    fetch ITS "main" and fast-forward the shared ``refs/remotes/origin/main``
    to the bundle's commit; the bundle then measured clean against itself.
    """
    from delfin.agent import safe_git
    got = safe_git.run(["rev-parse", "--path-format=absolute", "--git-common-dir"],
                       str(repo), timeout=timeout)
    common = (got.stdout or "").strip() if got.returncode == 0 else ""
    if not common:
        said = " ".join((got.stderr or "").split())[:200]
        return subprocess.CompletedProcess(
            list(args), got.returncode or 1, "",
            f"{repo} is not a git repository the harness can read ({said})")
    return safe_git.run(list(args), common, timeout=timeout, env={"GIT_DIR": common})


def refresh_base(repo, base: str = "origin/main", *, timeout: int = 120) -> dict:
    """Bring ``base`` up to date with its remote, and say whether it worked.

    Input: the OPERATOR's repository (:func:`operator_repo`, never a member's
    worktree) and the ref to merge in (``origin/main``). Output: ``{"ok",
    "ref", "remote", "before", "after", "sha", "why"}`` -- ``sha`` the commit
    the base resolves to after the fetch (or as it stood, when the fetch
    failed), which is what every later git call of the duty is handed.

    ``origin/main`` is a remote-tracking ref: it names main as of the last
    ``git fetch``, not as it is now. The wave fetches once when it starts
    (``wave.refresh_harness``), so a lander that runs the next day compares
    against an old base -- the stale-base comparison w62 was refused for, in
    the very check meant to replace it. The ref is therefore fetched here,
    per land, before it is merged: a ref copied by hand (a test, a bundle with
    no remote) keeps its value and is reported as not refreshed, never as
    current.

    Only the remote's own refspec is fetched -- no ``--tags``, no refspec the
    caller names -- and a failure to reach the remote is a RESULT, not an
    exception: the merge still runs, on the ref as it stands, and
    ``refreshed["ok"] is False`` says so. The fetch runs in the operator's
    repository through :func:`_operator_git`, so no member's configuration
    chooses where "main" comes from.
    """
    out = {"ok": False, "ref": base, "remote": "", "before": "", "after": "",
           "sha": "", "why": ""}

    def resolve() -> str:
        return base_commit(repo, base)

    out["before"] = resolve()
    remote, _, branch = base.partition("/")
    if not branch:
        out["why"] = f"{base} names no remote-tracking branch to refresh"
        out["sha"] = out["before"]
        return out
    out["remote"] = remote
    r = _operator_git(["fetch", "--quiet", "--no-tags", remote,
                       f"refs/heads/{branch}:refs/remotes/{base}"], repo, timeout=timeout)
    if r.returncode != 0:
        said = " ".join(((r.stderr or "") or (r.stdout or "")).split())[:200]
        out["why"] = (f"the base could not be refreshed from {remote}"
                      + (f" ({said})" if said else "")
                      + "; it is the ref as of the last fetch")
        out["after"] = out["sha"] = out["before"]
        return out
    out["after"] = out["sha"] = resolve()
    out["ok"] = bool(out["after"])
    if not out["ok"]:
        out["why"] = f"{remote} answered but {base} still does not resolve"
    return out


def base_commit(repo, base: str) -> str:
    """The commit ``base`` names in the operator's repository, or ``""``.

    As of the last fetch -- nothing is fetched here. Through
    :func:`_operator_git`, so no worktree's configuration decides it.
    """
    got = _operator_git(["rev-parse", "--verify", "-q", f"{base}^{{commit}}"], repo)
    return (got.stdout or "").strip() if got.returncode == 0 else ""


def merged_tree(wt, base: str = "origin/main", rev: str = "HEAD", *,
                repo=None, refreshed: dict | None = None) -> dict:
    """Current ``base`` merged into the bundle's HEAD, as a tree object.

    Input: the worktree, the ref to merge in (``origin/main``), and either the
    :func:`refresh_base` result the caller already has or the operator's
    repository to refresh it in (``repo``; ``wt`` when neither is given -- a
    caller that names no run). Output: ``{"ok", "tree", "conflicts", "why",
    "refreshed", "base_sha"}`` -- ``tree`` the oid of the merged tree,
    ``conflicts`` the files git could not merge, ``why`` a sentence when there
    is no usable tree, ``base_sha`` the commit that was merged.

    ``git merge-tree --write-tree`` merges two commits in the object database:
    it writes blobs and a tree and touches neither the index nor the worktree,
    so the branch itself is never modified (the defect this replaces: the
    comparison ran on a stale base, and a report that was red against current
    main passed).

    "CURRENT" is the point: the ref is refreshed from its remote first
    (:func:`refresh_base`). Without that, ``origin/main`` is main as of the
    LAST fetch -- the wave's start -- and a main that moved during the wave is
    exactly the stale base w62 was refused for. A ref that cannot be refreshed
    (no remote, no network) is reported in ``refreshed`` so the sentence
    "merged with current main" is never claimed for a ref nobody refreshed.
    The merge is handed the refreshed COMMIT, never the ref name again.
    """
    if refreshed is None:
        refreshed = refresh_base(repo if repo is not None else wt, base)
    sha = str(refreshed.get("sha") or "")
    if not sha:
        return {"ok": False, "tree": "", "conflicts": [], "refreshed": refreshed,
                "base_sha": "",
                "why": (f"{base} does not resolve to a commit in the operator's "
                        f"repository; nothing was merged")}
    head = (_git(["rev-parse", rev], wt).stdout or "").strip()
    if not head:
        return {"ok": False, "tree": "", "conflicts": [], "refreshed": refreshed,
                "base_sha": sha, "why": "the branch has no HEAD to merge"}
    r = _git(["merge-tree", "--write-tree", "--name-only", sha, rev], wt)
    lines = (r.stdout or "").splitlines()
    tree = lines[0].strip() if lines else ""
    conflicts: list[str] = []
    if r.returncode != 0:
        for line in lines[1:]:
            if not line.strip():
                break
            if line.strip() and not line.startswith(("Auto-merging", "CONFLICT",
                                                     "warning:", "error:")):
                conflicts.append(line.strip())
        return {"ok": False, "tree": tree, "conflicts": sorted(set(conflicts)),
                "refreshed": refreshed, "base_sha": sha,
                "why": (f"{base} no longer merges into this bundle "
                        f"({len(set(conflicts))} file(s))")}
    if not tree:
        said = " ".join((r.stderr or "").split())[:200]
        return {"ok": False, "tree": "", "conflicts": [], "refreshed": refreshed,
                "base_sha": sha,
                "why": ("git merge-tree wrote no tree"
                        + (f": {said}" if said else ""))}
    return {"ok": True, "tree": tree, "conflicts": [], "why": "",
            "refreshed": refreshed, "base_sha": sha}


def worktree_of_ref(repo, ref: str, dest) -> None:
    """``ref`` as a real git WORKTREE at ``dest`` (detached), not an archive.

    Why a worktree and not ``git archive``: an archive carries no ``.git``, and
    the repository's own invariants then behave differently from CI. Measured
    on the first replay of origin/land/w112: ``git ls-files`` came back empty in
    the archive, so tests/test_no_personal_data_is_committed.py's "this guard is
    blind" test failed -- on BOTH sides, but the base side had been seeded
    differently, and the difference was reported as a failure only the bundle
    has. That is a finding about the harness, not about the bundle, and it is
    the one direction this gate must never get wrong.

    A detached worktree shares the repository's object store and leaves its
    checkout, index and HEAD alone; ``drop_worktree`` removes it again.
    """
    from delfin.agent import safe_git
    dest = Path(dest)
    if dest.exists():
        dest.rmdir()
    r = safe_git.run(["worktree", "add", "--detach", str(dest), ref],
                     str(repo), text=True, timeout=600)
    if r.returncode != 0:
        raise RuntimeError(f"git worktree add {ref} failed: "
                           f"{(r.stderr or '')[-200:]!r}")


def worktree_of_tree(repo, tree: str, dest, parents=()) -> None:
    """The MERGED tree as a real worktree: a commit object, then a checkout.

    ``git merge-tree --write-tree`` produces a tree, and a worktree is checked
    out from a COMMIT. A commit made here is a throwaway object (no ref, no
    branch, no reflog entry that a person reads); it exists so both sides of the
    comparison are trees a test can call git in.

    ``parents`` (main's commit and the bundle's HEAD) make it the merge commit
    the bundle becomes on main, history included. Without them the commit was
    a root: a test that reads the history saw one commit, failed on the merged
    side only, and held 29 landers in one night (2026-12-07).
    """
    from delfin.agent import safe_git
    ident = {"GIT_AUTHOR_NAME": "delfin land-test", "GIT_AUTHOR_EMAIL": "land-test@invalid",
             "GIT_COMMITTER_NAME": "delfin land-test",
             "GIT_COMMITTER_EMAIL": "land-test@invalid"}
    linked = [arg for sha in parents if sha for arg in ("-p", sha)]
    made = safe_git.run(["commit-tree", tree, *linked, "-m",
                         "the bundle merged with current main (land-test)"],
                        repo, timeout=120, env=ident)
    if made.returncode != 0:
        raise RuntimeError(f"git commit-tree failed: {(made.stderr or '')[-200:]!r}")
    worktree_of_ref(repo, made.stdout.strip(), dest)


def _merged_parents(result: dict) -> tuple:
    """Main's commit and the bundle's HEAD: the parents of the merged tree."""
    return ((result.get("merged") or {}).get("base_sha") or result.get("base_sha") or "",
            result.get("head") or "")


def drop_worktree(repo, dest) -> None:
    """Remove a worktree ``worktree_of_ref``/``worktree_of_tree`` made.

    Never raises: a cleanup that failed would turn a finished measurement into
    an exception at the end of it. ``git worktree prune`` afterwards drops the
    registration of any worktree whose directory is already gone, which is what
    a run ended halfway leaves behind.
    """
    from delfin.agent import safe_git
    for args in (["worktree", "remove", "--force", str(dest)],
                 ["worktree", "prune"]):
        try:
            safe_git.run(args, repo, timeout=120)
        except (OSError, subprocess.SubprocessError):
            pass


# -- the mutation gate -------------------------------------------------------
#
# One mutation per decisive changed line, applied to a temporary COPY of the
# branch tree and run against the tests the bundle adds. The mutants are chosen
# from the AST -- never from a model's judgement -- so two runs on the same
# branch choose the same ones, and the budget is a constant
# (:data:`MAX_MUTANTS`), not a negotiation.
#
# The span arithmetic below is the whole mechanism: a mutation carries the byte
# offsets it replaces, so applying it is one slice, and a span that no longer
# holds what it was chosen from raises instead of quietly mutating something
# else. Measured while building this: recording a node's (line, column) and
# re-deriving offsets there replaced a `<=` INSIDE the wrong operand of a
# longer comparison, which is a different mutant than the one reported.


def _source(wt, path: str, rev: str = "HEAD") -> bytes:
    """The file's bytes at ``rev``: the bundle's committed code."""
    return _show(wt, rev, path).encode("utf-8")


def _line_starts(data: bytes) -> list[int]:
    starts = [0]
    for i, b in enumerate(data):
        if b == 0x0A:
            starts.append(i + 1)
    return starts


def _span(data: bytes, node) -> tuple[int, int]:
    """The byte range an AST node occupies: ``[start, end)``."""
    starts = _line_starts(data)
    lo = starts[node.lineno - 1] + node.col_offset
    end_line = node.end_lineno or node.lineno
    hi = starts[end_line - 1] + (node.end_col_offset or node.col_offset)
    return lo, hi


def _operator_span(data: bytes, cmp_node) -> tuple[int, int]:
    """The byte range of the OPERATOR between a comparison's two operands.

    ``a <= b`` holds three nodes and the operator is not one of them: it sits
    between ``left.end`` and ``comparators[0].start``. That gap is where the
    swap happens, and reading it from the two operands is the only way to be
    sure it is `<=` and not the `<=` of a nested comparison inside ``left``.
    """
    _, left_end = _span(data, cmp_node.left)
    right_start, _ = _span(data, cmp_node.comparators[0])
    # Trim the whitespace around the token, so the swap replaces `<=` and not
    # ` <= ` (a mutant that also moved the spacing is not the mutant reported).
    while left_end < right_start and data[left_end:left_end + 1].isspace():
        left_end += 1
    while right_start > left_end and data[right_start - 1:right_start].isspace():
        right_start -= 1
    return left_end, right_start


_SWAP_SPELLING = {"Lt": (b"<", b"<="), "LtE": (b"<=", b"<"),
                  "Gt": (b">", b">="), "GtE": (b">=", b">")}


def mutants(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """At most :data:`MAX_MUTANTS` one-line mutations of decisive changed lines.

    Input: the worktree and its base. Output: a list of dicts ``{file, line,
    column, kind, old, new, start, end, blocking}``, sorted by ``(file, line,
    column, kind)`` so two runs choose the same mutants, truncated to
    :data:`MAX_MUTANTS`.

    A decisive line is one whose change alters a decision: an ``if``/``elif``/
    ``while`` condition, a ``return`` of a bool or of a comparison, a ``raise``,
    a comparison operator, and an element of a membership constant (a set,
    tuple or list literal with two or more constant elements -- the
    ``SKIP_DIRS``/``MIN_LINE`` shape, of which two of eleven hand-made mutants
    survived PR #1016's tests).

    ``blocking`` is True for a mutation in a module of
    :data:`SECURITY_RELEVANT_MODULES`: a test that does not notice a changed
    path check or a changed cage argument is the one that has to stop a landing.
    """
    added = added_lines(wt, base, rev)
    out: list[dict] = []
    for path in product_files(wt, base, rev):
        try:
            data = _source(wt, path, rev)
            tree = ast.parse(data.decode("utf-8", "replace"))
        except (RuntimeError, SyntaxError, ValueError):
            continue
        once = added.get(path) or set()
        blocking = _security_relevant(path)
        for node in ast.walk(tree):
            if not (getattr(node, "lineno", None) in once):
                continue
            if isinstance(node, (ast.If, ast.While)):
                lo, hi = _span(data, node.test)
                out.append(_mut(data, path, node, "negate_condition",
                                (lo, hi), b"not (" + data[lo:hi] + b")", blocking))
                for cmp_node in ast.walk(node.test):
                    if isinstance(cmp_node, ast.Compare):
                        for op in cmp_node.ops:
                            old, new = _SWAP_SPELLING.get(type(op).__name__,
                                                          (b"", b""))
                            if not old:
                                continue
                            olo, ohi = _operator_span(data, cmp_node)
                            if data[olo:ohi].strip() != old:
                                continue
                            out.append(_mut(data, path, cmp_node, "swap_operator",
                                            (olo, ohi), new, blocking))
            elif isinstance(node, ast.Return) and node.value is not None:
                lo, hi = _span(data, node.value)
                if isinstance(node.value, ast.Constant):
                    if not isinstance(node.value.value, bool):
                        continue
                    new = b"False" if node.value.value else b"True"
                    out.append(_mut(data, path, node.value, "flip_return",
                                    (lo, hi), new, blocking))
                elif isinstance(node.value, ast.Compare):
                    out.append(_mut(data, path, node.value, "negate_return",
                                    (lo, hi), b"not (" + data[lo:hi] + b")",
                                    blocking))
            elif isinstance(node, ast.Raise):
                lo, hi = _span(data, node)
                out.append(_mut(data, path, node, "drop_raise", (lo, hi),
                                b"pass", blocking))
            elif isinstance(node, ast.Assign):
                el = _droppable(node.value)
                if el is None:
                    continue
                lo, hi = _span(data, el)
                out.append(_mut(data, path, el, "drop_constant_element",
                                (lo, hi), b"", blocking))
    out.sort(key=lambda m: (m["file"], m["line"], m["column"], m["kind"]))
    # Truncation drops whole files last-first by keeping the sorted head: the
    # order is the same on every run, which is what makes the count comparable.
    return out[:MAX_MUTANTS]


def _mut(data: bytes, path: str, node, kind: str, span: tuple[int, int],
         new: bytes, blocking: bool) -> dict:
    lo, hi = span
    old = data[lo:hi]
    # The full text on both sides: `apply_mutation` compares `old` against the
    # bytes at the range byte for byte, and a truncated copy would silently
    # accept a range whose text had changed (the merged tree may differ from
    # HEAD where main touched the same line).
    return {"file": path, "line": int(node.lineno), "column": int(node.col_offset),
            "kind": kind, "old": old.decode("utf-8", "replace"),
            "new": new.decode("utf-8", "replace"),
            "start": lo, "end": hi, "blocking": bool(blocking)}


def _droppable(value):
    """The last element of a constant set/tuple/list with two or more, or None."""
    if not isinstance(value, (ast.Set, ast.Tuple, ast.List)):
        return None
    elts = value.elts
    if len(elts) < 2 or not all(isinstance(e, ast.Constant) for e in elts):
        return None
    return elts[-1]


def _security_relevant(path: str) -> bool:
    return any(path == e or (e.endswith("/") and path.startswith(e))
               for e in SECURITY_RELEVANT_MODULES)


def apply_mutation(data: bytes, mutation: dict) -> bytes:
    """``data`` with ``mutation`` applied: one byte range replaced.

    Input: the file's bytes and one mutant of :func:`mutants`. Output: the
    mutated bytes. Raises ``ValueError`` when the range no longer holds what the
    mutation was chosen from -- reported as a mutant that could not be applied,
    never as one that survived.
    """
    lo, hi = int(mutation["start"]), int(mutation["end"])
    old = str(mutation["old"]).encode("utf-8", "surrogateescape")
    if hi > len(data) or lo < 0 or lo > hi:
        raise ValueError(f"{mutation['file']}:{mutation['line']} is beyond the file")
    if data[lo:hi] != old:
        raise ValueError(f"{mutation['file']}:{mutation['line']} no longer holds "
                         f"{mutation['kind']}'s text")
    return data[:lo] + str(mutation["new"]).encode("utf-8", "surrogateescape") + data[hi:]


# -- the drift check ---------------------------------------------------------


def drift_files(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The files one blank line is inserted at the top of, sorted.

    The bundle's changed product files plus :data:`CORE_FILES`, minus
    :data:`LEDGER_ANCHORS` -- the one fixture that IS a line anchor. A file the
    bundle deletes is not in the list: there is nothing to shift.
    """
    seen: list[str] = []
    for f in list(product_files(wt, base, rev)) + list(CORE_FILES):
        if f in LEDGER_ANCHORS or f in seen:
            continue
        try:
            if _git(["cat-file", "-e", f"{rev}:{f}"], wt).returncode != 0:
                continue
        except Exception:
            continue
        seen.append(f)
    return sorted(seen)


def drift(clean: bytes) -> bytes:
    """``clean`` with one blank line inserted at the top."""
    return b"\n" + clean


# -- the member's request and the result -------------------------------------


def read_request(worktree) -> dict:
    """The member's ``scratch/landtest.json``: ``{}``, or ``{"base": ref}``.

    Read through ``swarm.member_files``: the request lives in a member's
    worktree, and the harness reads those through the walk that refuses links.
    An unreadable or non-object request is a ``ValueError`` a person sees,
    never a silently skipped duty.
    """
    from . import member_files, wave
    try:
        text = member_files.read_text(worktree, REQUEST_REL, limit=1 << 16)
    except OSError as exc:
        raise wave.WaveError(f"{REQUEST_REL} cannot be read ({exc})")
    try:
        got = json.loads(text or "{}")
    except ValueError as exc:
        raise wave.WaveError(f"{REQUEST_REL} is not JSON ({exc})")
    if not isinstance(got, dict):
        raise wave.WaveError(f"{REQUEST_REL} must hold a JSON object")
    return got


def write_result(worktree, result: dict) -> str:
    """Write the duty's result into the member's worktree; return its path.

    Through ``member_files``, like every other harness write of a member's
    tree: the walk is what keeps a planted link from redirecting the write.
    """
    from . import member_files
    body = json.dumps(result, indent=1, sort_keys=True) + "\n"
    member_files.write_text(worktree, RESULT_REL, body, make_dirs=True)
    return RESULT_REL


def not_red_reasons(worktree, nodes) -> dict[str, str]:
    """The one-line reasons the lander wrote in ``scratch/PR.md``, by test id.

    Item 2 allows a test that is green on the base only with a stated reason
    (a pin of existing behaviour, say). The reason is read from the lander's
    own pull-request text, through ``swarm.member_files`` -- the same walk every
    other harness read of a member's worktree takes -- and it must NAME the
    test: a blanket sentence about all new tests explains nothing about any
    one of them.

    A line qualifies when it contains the node id and, after it, a separator
    and at least four characters of text. Nothing here judges whether the
    reason is a good one; it records that the lander said something specific,
    and puts it in front of the person reading the report.
    """
    from . import member_files
    try:
        text = member_files.read_text(worktree, "scratch/PR.md", limit=1 << 20)
    except OSError:
        return {}
    got: dict[str, str] = {}
    for node in nodes:
        for line in text.splitlines():
            at = line.find(node)
            if at < 0:
                continue
            said = line[at + len(node):].lstrip(" \t:—-–,;")
            if len(said.strip()) >= 4:
                got[node] = " ".join(said.split())[:200]
                break
    return got


def _head(wt) -> str:
    """The commit the measurement is about: the bundle's HEAD, or ""."""
    try:
        return (_git(["rev-parse", "HEAD"], wt).stdout or "").strip()
    except Exception:
        return ""


def removed_invariants(wt, base: str, rev: str = "HEAD") -> list[str]:
    """The repo-wide invariant suites the bundle DELETES (item 11).

    ``land.consuming_tests`` takes its own lists from the BRANCH's ``tests/``
    listing and existence-guards each name, which is right for an older base
    that lacks a suite -- and silently drops one the bundle removes. So the
    base's listing is what the harness compares against: a suite main HAS and
    the branch does not is a removal, and a removal is a person's decision.
    """
    from . import land
    try:
        got = _git(["diff", "--name-status", f"{base}...{rev}"], wt).stdout.splitlines()
    except Exception:
        return []
    out = []
    for line in got:
        parts = line.split("\t")
        if len(parts) < 2 or not parts[0].startswith("D"):
            continue
        path = parts[-1].strip()
        if path in land.INVARIANT_SUITES or (
                path.startswith("tests/test_every_") and path.endswith(".py")):
            out.append(path)
    return sorted(out)


def blocking_findings(result: dict) -> list[str]:
    """The findings that stop a landing, each as one line a member can act on.

    Input: a duty result. Output: ``[]`` when nothing blocks, otherwise one
    sentence per finding: a failure only the merged bundle has (``yours``), an
    added test that passes on the base and carries no reason (``not red on the
    base``), a surviving mutant on a security-relevant line, a test that fails
    only because a line was inserted (``pins lines``), a merge conflict (which
    leaves the merged run unmeasured, so nothing about main is known), a run
    that did not finish (``truncated``: the window it did not reach is not a
    window with no survivor), a tree that ships its own pytest configuration
    (P6), a test run that gave no verdict, a base that could not be refreshed (a STALE base is not current main),
    and an invariant suite the bundle deletes. Every one of them is a person's to
    settle; none of them can be a measured pass.
    """
    out: list[str] = []
    merged = result.get("merged") or {}
    if merged and not merged.get("ok") and not merged.get("conflicts"):
        # No tree and no named conflict: git itself refused, and the sentence
        # says which failure it was rather than an empty list of files.
        out.append(merged.get("why") or "the bundle could not be merged with "
                                        "current main, and git named no file")
    for c in merged.get("conflicts") or []:
        line = f"{merged.get('why') or 'merge conflict'}: {c}"
        if line not in out:
            out.append(line)
    for node in result.get("own") or []:
        out.append(f"fails only once merged with current main: {node}")
    for node in result.get("not_red") or []:
        if not node.get("reason"):
            if node.get("state") == "skip":
                out.append(f"not red on the base: {node['test']} (it is SKIPPED "
                           f"there, so it never ran on the base either)")
            else:
                out.append(f"not red on the base: {node['test']}")
    for m in result.get("survived") or []:
        if m.get("blocking"):
            out.append(f"a security-relevant mutant survived: {m['file']}:"
                       f"{m['line']} {m['kind']}")
    # "0 survived" is only good news when mutants were actually TRIED. A bundle
    # that changes a product file and adds no test function leaves the gate with
    # nothing to judge it by, and reporting the empty survivor list reads as
    # "every mutant was killed" -- the opposite of what happened.
    if (result.get("mutants_chosen") and not result.get("mutants_applied")
            and result.get("added_tests") == []):
        out.append("the mutation gate measured nothing: the bundle adds no test "
                   "function, so no mutant could be judged (not a pass)")
    for p in result.get("pins_lines") or []:
        out.append(f"pins lines: {p['test']} (fails when a line is inserted "
                   f"above the file it reads)")
    if not result.get("tests"):
        # F1: an empty selection is "measured nothing" whether or not the
        # cage could have run. The cage's availability says the selection
        # COULD have been made, not that it was -- so it changes the sentence,
        # never whether the empty duty blocks. A docs-only bundle whose
        # selection is empty for that reason is still measured (the
        # repo-wide invariant suites are existence-guarded onto every
        # non-empty diff), and a docs-only diff in a tree with no invariant
        # suite is blocked here -- decided explicitly, not silently passed.
        cage = (result.get("cage") or {}).get("available", True)
        if cage:
            out.append("the duty measured nothing: the consuming selection "
                       "was empty, so no test ran against it (not a pass)")
        else:
            why = (result.get("cage") or {}).get("why") or "the selection was empty"
            out.append(f"the duty measured nothing: {why}")
    # P6: a tree that ships its own run configuration decides what a test
    # reports. It cannot be a measured pass, whatever the run then said.
    for path in result.get("config_files") or []:
        out.append(f"the bundle ships test-run configuration ({path}): it decides "
                   f"how its own failures are reported, so a person reads it")
    # P7: a window the budget never reached is NOT a window with no failure.
    # Reporting "no survivor"/"no pin" over a run that stopped early is the
    # silent pass this whole gate exists to refuse.
    if result.get("truncated"):
        out.append("the duty ran out of budget before it finished: "
                   + ("truncated: " + ", ".join(result.get("skipped_steps") or [])
                      if result.get("skipped_steps") else
                      "the measurements after it are NOT MADE, not green"))
    for step in result.get("skipped_steps") or []:
        line = f"the duty skipped a step (no budget left): {step} -- NOT measured"
        if line not in out:
            out.append(line)
    if result.get("not_measured"):
        out.append(f"the duty's test run gave no verdict: {result['not_measured']} "
                   f"-- NOT measured, not green")
    # Item 10: a base nobody could refresh is not "current main". The merge ran
    # on the ref as it stood, so the comparison is against a base of unknown age
    # and the sentence must not claim otherwise.
    refreshed = merged.get("refreshed") or {}
    if merged.get("ok") and refreshed and refreshed.get("ok") is False:
        out.append(f"stale base: {refreshed.get('why') or refreshed.get('ref') or 'the base'} -- "
                   f"the bundle was compared against a ref as of the last fetch, "
                   f"not against current main")
    # Rule L: a close match on main the PR does not answer is a possible
    # second copy of a mechanism -- the commonest rework reason (2026-12-07).
    for c in result.get("prior_art_unexplained") or []:
        out.append(f"possible duplicate: new {c['new']} resembles existing "
                   f"{c['existing']} ({c['why']}); name it under '## Prior art' "
                   f"in scratch/PR.md with why it is not reused")
    if result.get("prior_art_error"):
        out.append(f"the prior-art search could not run: {result['prior_art_error']} "
                   f"-- NOT measured, not 'nothing resembles it'")
    # Item 7: a UI behaviour the report CLAIMS and no test drives. The case it
    # comes from: a lander answered "SHOULD LAND: YES" while central functions
    # of a dashboard feature were missing, because every test it ran covered
    # the Python side alone.
    for line in result.get("ui_unproven") or []:
        out.append(line)
    if result.get("ui_error"):
        out.append(f"the UI claim could not be judged: {result['ui_error']} "
                   f"-- NOT measured, not 'no claim to check'")
    # Item 11: an invariant suite the bundle DELETES is measured by nothing --
    # the selection is existence-guarded, so a removal would silently drop it.
    for path in result.get("removed_invariants") or []:
        out.append(f"the bundle removes a repo-wide invariant suite: {path} "
                   f"(a removal is a person's decision, not a passing run)")
    return out


def run(wt, base: str = "origin/main", *, run: str = "", tid: str = "",
        timeout: int = 7200, budget_s: float | None = None,
        caged_pytest=None, cage=None, repo=None) -> dict:
    """The lander's self-check on the bundle at ``wt``, against current ``base``.

    Input: the member's worktree, the ref to compare with (``origin/main``),
    and the run/member it belongs to for the event log. Output: the result
    dict -- ``{"ok", "base", "merged", "tests", "own", "pre_existing",
    "not_red", "pins_lines", "survived", "cage", "seconds", "findings"}`` --
    which :func:`delfin.agent.swarm.stages` writes into the member's worktree
    (``scratch/landtest/result.json``) and resumes the lander with.

    Four measurements, in this order, each on a temporary tree so the bundle's
    own worktree is never edited:

    1. the branch's HEAD merged with the CURRENT base (``git merge-tree``, which
       writes objects only). A conflict is reported with its files and the run
       stops there: nothing about "will this be green on main" is known while
       the bundle does not merge into main.
    2. the consuming tests and the repo-wide invariants -- the same selection
       ``land.consuming_tests`` makes -- on the MERGED tree and on the base
       (control), serial, deterministic (``-p no:randomly``, never xdist). A
       failure the merged tree has and the base does not is ``own``: "yours".
    3. every test FUNCTION the bundle adds, run on the BASE with the base's
       product code and the bundle's test files: one that passes there is
       ``not_red`` -- it measured nothing, and needs a reason in PR.md or a
       rewrite.
    4. the mutants of :func:`mutants` (killed/survived) and the drift check
       (:func:`drift_files`, tests that fail only because one line was
       inserted).

    Every execution goes through ``land.run_branch_code`` -- the cage. When the
    cage cannot be built here, the result says so (``cage.available`` is False,
    ``why`` the sentence) and NOTHING is run uncaged: a stage that measured
    nothing must not read as a stage that found nothing (w131's finding, and the
    reason two 2026-12-03 landers ran hand-picked selections that missed
    failures CI then showed).

    ``base`` is validated (:func:`check_base`) before it reaches a git argv, and
    the result carries the ``head`` it measured: a result without that key is not
    a result for any HEAD, which is what lets the stage refuse "some result
    exists" as "this HEAD passed" (P2/P4).

    The base is fetched in the OPERATOR's repository (``repo``, default
    :func:`operator_repo`: the run's ``state["repo"]``) and resolved to one
    commit, ``base_sha`` in the result, before anything else: every later git
    call is handed that commit, so nothing a member's worktree configures or a
    sibling moves between two calls changes what "the base" is mid-duty.
    """
    import time
    base = check_base(base)
    started = time.monotonic()
    cap = configured_budget() if budget_s is None else float(budget_s)
    refreshed = refresh_base(operator_repo(run, wt) if repo is None else Path(repo), base)
    # The commit every later call is handed. An unresolvable base leaves the
    # name in place only for the sentences; the merge below then refuses.
    base_sha = str(refreshed.get("sha") or "")
    at = base_sha or base
    result: dict = {"ok": True, "base": base, "base_sha": base_sha,
                    "merged": {}, "tests": [],
                    "own": [], "pre_existing": [], "not_red": [],
                    "pins_lines": [], "survived": [], "killed": [],
                    "mutants_applied": 0, "mutants_chosen": 0,
                    "cage": {"available": True, "why": ""}, "seconds": 0.0,
                    "truncated": False, "skipped_steps": [], "findings": [],
                    "head": _head(wt), "config_files": config_paths(wt, at),
                    "removed_invariants": removed_invariants(wt, at),
                    "duty_failures": 0}
    # Item 7: does the report CLAIM a UI behaviour nothing drives? It is a
    # reading of the diff and of PR.md, so it needs no cage and is measured
    # here -- before the cage gate -- because a host that cannot build a cage
    # still owes the answer, and a bundle refused for its claim must say why.
    try:
        result["ui_unproven"], result["ui_error"] = ui_findings(wt, at)
    except (RuntimeError, OSError, ValueError) as exc:
        result["ui_unproven"] = []
        result["ui_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    if cage is None:
        from . import branch_cage
        cage = branch_cage.available()
    ok, why = cage
    # P6: a tree that ships its own pytest configuration is a person's to read
    # BEFORE any budget is spent on it: the run would otherwise measure what the
    # bundle made it report. Its finding is already in ``config_files`` and
    # ``blocking_findings``; the run still proceeds so the report is complete.
    if not ok:
        result["cage"] = {"available": False, "why": why}
        result["ok"] = False
        result["findings"] = blocking_findings(result)
        result["seconds"] = round(time.monotonic() - started, 1)
        _record(run, tid, result)
        write_record(run, tid, result)
        return result
    result["merged"] = merged_tree(wt, base, refreshed=refreshed)
    if not result["merged"].get("ok"):
        result["ok"] = False
        result["findings"] = blocking_findings(result)
        result["seconds"] = round(time.monotonic() - started, 1)
        _record(run, tid, result)
        write_record(run, tid, result)
        return result
    # Rule L: what main already has. Measured on the base commit, read against
    # PR.md at the end (the lander answers after it is told). A search that
    # could not run says so; it never reads as "nothing resembles it".
    try:
        result["prior_art"] = prior_art(wt, base_sha or base)
    except (RuntimeError, OSError, ValueError, IndexError) as exc:
        result["prior_art_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    try:
        _measure(wt, base_sha, result, timeout=timeout, cap=cap, started=started,
                 caged_pytest=caged_pytest)
    except RuntimeError as exc:
        # A run that left no verdict (no JUnit report, a report that is not
        # one, the cage gone mid-duty) is a measurement NOT MADE, and the
        # findings already known -- the shipped configuration above all --
        # still reach the lander. A bundle whose ``pytest.ini`` has no
        # section header stops pytest before it writes a report (measured
        # 2026-12-06), and raising here dropped the P6 finding with it.
        result["not_measured"] = f"{type(exc).__name__}: {str(exc)[:300]}"
        from .branch_cage import CageUnavailable
        if isinstance(exc, CageUnavailable):
            # The cage went away mid-duty: say it where the CLI's "NOT MADE
            # (cage)" line and the event log read it, not only as text.
            result["cage"] = {"available": False, "why": str(exc)[:300]}
    finally:
        # ``_dirs`` holds each mkdtemp PARENT (item 13): the worktree inside it
        # is unregistered first, then the parent itself goes -- a parent left
        # behind is 37 empty /tmp/delfin-lsc-* directories per day, measured.
        for d in result.pop("_dirs", []) or []:
            drop_worktree(Path(wt), Path(d) / "wt")
            _remove_tree(d)
    result["seconds"] = round(time.monotonic() - started, 1)
    # Only NOW: a reason is the lander's, and the lander writes PR.md after it
    # is told what to explain. Reading it here (not inside _measure) means the
    # same code path reads it for the stage and for the terminal verb.
    reasons = not_red_reasons(wt, [n["test"] for n in result.get("not_red") or []])
    for node in result.get("not_red") or []:
        node["reason"] = reasons.get(node["test"], "")
    if result.get("prior_art"):
        from . import member_files, prior_art as pa
        try:
            text = member_files.read_text(wt, "scratch/PR.md", limit=1 << 20)
        except OSError:
            text = ""
        result["prior_art_unexplained"] = pa.unexplained(result["prior_art"], text)
    result["ok"] = not blocking_findings(result)
    result["findings"] = blocking_findings(result)
    _record(run, tid, result)
    write_record(run, tid, result)
    return result


def ui_claims(text: str) -> list[str]:
    """The UI behaviours a ``scratch/PR.md`` claims, one phrase each.

    Input: the text of PR.md. Output: the sentences that say what a PERSON
    SEES or DOES on a dashboard page or in the terminal UI -- the words this
    repository's own page tests use for that claim ("on the page", "in the
    real page", "the agent tab", "the button", "the sidebar", "the terminal").
    A sentence with no such word is not a UI claim and is not returned.

    Why a text rule and not a diff rule: whether a change reaches a page is
    measured by DRIVING the page, and only the branch's own report says what
    it claims about one. A lander answered "SHOULD LAND: YES" for a bundle
    whose central functions were missing while every test it ran passed on
    the Python side alone (2026-12-07); the claim was in the report and no
    test drove it.
    """
    out: list[str] = []
    for sentence in re.split(r"(?<=[.!?])\s+|\n{1,}", text or ""):
        s = sentence.strip(" \t*-#>|")
        if len(s) < 12:
            continue
        if any(re.search(rf"(?<!\w){re.escape(w)}(?!\w)", s, re.I) for w in UI_WORDS):
            out.append(s)
    return out


def drives_a_page(text: str) -> bool:
    """Whether the source of a test file drives a page or a TUI, not just code.

    Input: the text of one test file. Output: True when it names the driver
    this repository measures UI behaviour with (``scripts/page_check.py`` or a
    browser automation library) or a terminal session's own channel. A test
    that only imports the module builds the widget and never paints it, which
    is the gap this check exists for.
    """
    return any(re.search(p, text or "", re.I) for p in PAGE_DRIVERS)


def ui_findings(wt, base: str, *, rev: str = "HEAD") -> tuple[list[str], str]:
    """The UI claims this bundle's PR.md makes and no test drives.

    Input: the member's worktree, its base. Output: ``(lines, why)`` where
    ``lines`` is one sentence per claim nothing drives (the sentence itself,
    so a person can see what was claimed) and ``why`` is "" or the reason the
    question could not be answered -- in which case ``lines`` is empty and the
    caller reports the failed measurement, never a clean answer.

    Nothing is claimed when the bundle changes no UI path: the claim needs a
    change behind it, and a bundle that only writes prose owes no page. A
    bundle that changes a UI path AND claims a UI behaviour must ship a test
    that drives one -- the text of every test the bundle adds or changes is
    searched, because that is where such a test would live.
    """
    from . import land, member_files
    try:
        changed = changed_paths(wt, base, rev)
    except RuntimeError as exc:
        return [], f"the bundle's changed paths cannot be read ({exc})"
    ui_paths = [p for p in changed if is_ui_path(p)]
    if not ui_paths:
        return [], ""
    try:
        text = member_files.read_text(wt, "scratch/PR.md", limit=1 << 20)
    except OSError as exc:
        return [], f"scratch/PR.md cannot be read ({exc})"
    claims = ui_claims(text)
    if not claims:
        return [], ""
    tests = [p for p in changed
             if p.startswith("tests/") and p.endswith(".py")]
    for path in tests:
        try:
            if drives_a_page(member_files.read_text(wt, path, limit=1 << 22)):
                return [], ""
        except OSError as exc:
            return [], f"{path} cannot be read ({exc})"
    return [f"PR.md claims a UI behaviour and no test drives it: "
            f"{claim!r} -- the bundle changes {', '.join(ui_paths[:3])}"
            for claim in claims], ""


def is_ui_path(path: str) -> bool:
    """Whether *path* (repository-relative) is read by a person on a screen.

    Input: a path. Output: True for a file of the dashboard, the terminal UI
    or the page-check driver -- the places a UI behaviour would be changed.
    The Python modules of the dashboard are UI paths as much as its static
    assets: this dashboard builds its pages in Python (``h``/``vuetify``
    components and injected JavaScript), so a change to a panel's module is a
    change to what a person sees.
    """
    return any(path == p or path.startswith(p) for p in UI_PATHS)


def cases(report) -> dict[str, str]:
    """A JUnit report as ``{classname.name: "ok" | "fail" | "skip"}``.

    A case with a ``failure`` OR an ``error`` child is ``fail``: a test that
    ERRORS at import on the base -- a name main does not have -- is red, which
    is exactly what "this test needed the change" means.

    ``skip`` is its own state, not ``ok``: a skipped test did NOT pass, it did
    not run (a module-level guard is a shape 12+ test files here use). Folding
    it into ``ok`` made the red-on-base check report a test that never executed
    as evidence that the change was not needed.

    The REPORT is opened the way :func:`delfin.agent.swarm.land._junit_counts`
    opens one -- ``O_NOFOLLOW``, a regular file, a size bound -- because the
    tree that writes it is the bundle's: a report replaced by a link to a file
    of the harness's, or by a report whose ``tests`` count does not match the
    cases it lists, is not a verdict and raises here instead of being read as
    one (item 13). The count check IS ``land._junit_counts``, called first.
    """
    import errno
    import stat
    import xml.etree.ElementTree as ET
    from . import land
    counts, why = land._junit_counts(Path(report))
    if counts is None:
        raise RuntimeError(why)
    try:
        fd = os.open(str(report), os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
    except FileNotFoundError:
        raise RuntimeError(f"no JUnit report at {report}")
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise RuntimeError("the JUnit report is a symbolic link, not a file the run wrote")
        raise
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise RuntimeError("the JUnit report is not a regular file")
        if st.st_size > 16 * 1024 * 1024:
            raise RuntimeError("the JUnit report is too large to be one")
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            root = ET.parse(fh).getroot()
    except ET.ParseError as exc:
        raise RuntimeError(f"the JUnit report cannot be read ({exc})")
    finally:
        if fd >= 0:
            os.close(fd)
    got: dict[str, str] = {}
    for tc in root.iter("testcase"):
        if tc.find("failure") is not None or tc.find("error") is not None:
            state = "fail"
        elif tc.find("skipped") is not None:
            # A skip is not a pass: the test did not run. Kept distinct so the
            # red-on-base check can say "skipped on the base" instead of
            # treating the absence of an execution as evidence.
            state = "skip"
        else:
            state = "ok"
        got[f"{tc.get('classname', '')}.{tc.get('name', '')}"] = state
    return got


def _file_of(case: str) -> str:
    """The test FILE a JUnit ``classname.name`` case belongs to.

    A classname is the module path with dots (``tests.dir.test_x``); this turns
    it back into the path reading order uses (``tests/dir/test_x.py``) so it can
    be compared with a diff's file names.
    """
    module, _, _name = case.rpartition(".")
    return module.lstrip(".").replace(".", "/") + ".py"


def subtree_case(got: dict[str, str], node: str) -> str:
    """The JUnit state of pytest node id ``node`` in ``got``, or "".

    A node id is ``tests/dir/test_x.py::TestC::test_y``; the JUnit case is
    ``classname.name``, where the classname is the file as a dotted module plus
    the class. Matching on the bare function NAME would collide across files,
    so the whole dotted path is reconstructed and compared with the module the
    node id names.

    Two shapes the report actually uses, both measured on real pytest output:

    * a function: classname ``tests.test_new``, name ``test_y`` (and
      ``test_y[1]`` for a parametrized case -- the bracket suffix is part of the
      NAME, so it is stripped before comparing);
    * a COLLECTION-time outcome (a module-level ``raise`` or ``pytest.skip``):
      pytest records ONE case for the file, and its classname is the package
      (``.tests`` -- with a leading dot) while its name is the module
      (``test_new``). No function-level case exists in that report, so the
      function the node id names was never collected: the module's own state is
      what happened to every test in it.

    Before this, a parametrized case never matched (its name kept the bracket)
    and a module-level skip matched nothing at all, so a skipped test was
    invisible rather than reported as skipped.
    """
    file_part, _, rest = node.strip().partition("::")
    wanted = file_part.replace("/", ".").removesuffix(".py").lstrip(".")
    if not rest:
        return ""
    func = rest.rsplit("::", 1)[-1].split("[")[0]
    state = ""
    for key, value in got.items():
        full = key.lstrip(".")
        if full == wanted or full == ".".join(wanted.split(".")[-2:]):
            # A whole-file, collection-time outcome: classname is the package
            # (".tests") and name is the module ("test_old"), so the key is the
            # file's dotted path WITHOUT leading directories
            # ("tests.test_old" -> "test_old" loses the package, so the last two
            # segments are what a top-level tests/ file gives).
            if value == "fail":
                return "fail"
            state = state or value
            continue
        if not full.startswith(wanted + "."):
            continue
        tail = full[len(wanted) + 1:]
        if tail.rsplit(".", 1)[-1].split("[")[0] != func:
            continue
        if value == "fail":
            return "fail"
        state = value
    return state


def run_caged(python: str, tree, tests, *, tag: str, limit: float,
              **_) -> dict[str, str]:
    """Run ``tests`` in ``tree`` through the cage; ``{case: ok|fail|skip}``.

    The only execution path in the product: ``land.run_branch_code`` is the
    cage, and its ``CageUnavailable`` propagates to :func:`run`, which reports
    the measurement as NOT MADE. There is no uncaged fallback here either --
    that is the property w131 stopped for.

    The report is a verdict only when it agrees with the run that wrote it
    (:func:`report_verdict`): pytest's exit code and the report's cases must
    tell the same story, and a non-empty selection must leave at least one
    case. Anything else raises ``RuntimeError`` -- NOT MADE, never "red on the
    base" and never "survived".
    """
    from . import land
    report_dir = tempfile.mkdtemp(prefix=f"delfin-lsc-{tag}-")
    try:
        report = Path(report_dir) / "report.xml"
        try:
            done = land.run_branch_code(
                # The harness's override first: the tree's own configuration
                # may narrow the selection, and this run is the harness's
                # question, not the tree's (P6). ``-p no:cacheprovider`` so
                # nothing is written into it.
                [python, "-m", "pytest", "-q",
                 *harness_pytest_args(report_dir, tree),
                 "-p", "no:cacheprovider", "-p", "no:randomly",
                 f"--junitxml={report}",
                 *[str(t) for t in tests]],
                tree, timeout=max(30, int(min(limit, 7200))), write=[report_dir])
        except subprocess.TimeoutExpired:
            raise RuntimeError(f"{tag}: the run did not finish within its "
                               f"{max(30, int(min(limit, 7200)))} s")
        if not report.is_file():
            raise RuntimeError(f"{tag}: the run wrote no JUnit report")
        return report_verdict(cases(report), getattr(done, "returncode", None),
                              tests, tag=tag)
    finally:
        _remove_tree(report_dir)


#: pytest's exit codes that come with a complete report: 0 all passed, 1 some
#: test failed or errored. 2 (interrupted), 3 (internal error), 4 (usage) and 5
#: (nothing collected) leave the selection unmeasured.
_PYTEST_COMPLETE = frozenset({0, 1})


def report_verdict(got: dict[str, str], returncode, tests, *,
                   tag: str = "run") -> dict[str, str]:
    """``got`` when the report and pytest's exit code agree, else RuntimeError.

    Three disagreements, each measured or shown possible on 2026-12-06:

    * a NON-EMPTY selection with no case at all (``python_functions =
      nope_*`` in a ``.pytest.ini``: pytest exits 5 and the report is empty,
      and an empty report read as "nothing failed");
    * an exit code other than 0 or 1 (interrupted, internal error, usage);
    * an exit code that contradicts the cases: 0 with a failing case, or 1
      with none -- one of the two is not what happened.

    A test module that rewrites the report from inside the same process
    (pytest's own junitxml hooks) and keeps the exit code consistent is NOT
    caught here; that needs a report written outside the run's process.
    """
    if tests and not got:
        raise RuntimeError(f"{tag}: the report has no test case for a selection "
                           f"of {len(list(tests))} (exit {returncode}); nothing "
                           f"was measured")
    if returncode is None:
        return got
    if returncode not in _PYTEST_COMPLETE:
        raise RuntimeError(f"{tag}: pytest exited {returncode}, which is not a "
                           f"finished run; its report is not a verdict")
    failing = any(state == "fail" for state in got.values())
    if failing != (returncode == 1):
        raise RuntimeError(f"{tag}: pytest exited {returncode} but its report "
                           f"lists {'a' if failing else 'no'} failing case; the two "
                           f"disagree, so neither is a verdict")
    return got


def _record(run: str, tid: str, result: dict) -> None:
    """The duty's numbers in the run's event log, as the old duty recorded its
    own: written by the stage, not retyped by the lander."""
    if not (run and tid):
        return
    try:
        from . import wave
        wave.record(run, "land_selfcheck", tid, seconds=result.get("seconds"),
                    tests=len(result.get("tests") or []),
                    own=len(result.get("own") or []),
                    not_red=len(result.get("not_red") or []),
                    survived=len(result.get("survived") or []),
                    pins_lines=len(result.get("pins_lines") or []),
                    cage=(result.get("cage") or {}).get("available"),
                    findings=len(result.get("findings") or []))
    except Exception:
        pass


def _measure(wt, base: str, result: dict, *, timeout: int, cap: float,
             started: float, caged_pytest=None) -> None:
    """Fill ``result`` in place; the temporary trees are removed by the caller.

    ``base`` is the base COMMIT :func:`run` resolved once, never a ref name.
    """
    import time
    from . import land
    if caged_pytest is None:
        caged_pytest = run_caged
    dirs: list[str] = result.setdefault("_dirs", [])

    def left() -> float:
        return cap - (time.monotonic() - started)

    # The base's own tree (the control side), as a real worktree: an archive
    # has no .git and the repository's own guards then answer differently from
    # CI (see worktree_of_ref).
    base_home = Path(tempfile.mkdtemp(prefix="delfin-lsc-base-"))
    base_dir = base_home / "wt"
    dirs.append(str(base_home))
    worktree_of_ref(Path(wt), base, base_dir)

    def pytest_dir(tree: Path, tests, tag: str, *, limit: float,
                   expect=()) -> dict[str, str]:
        """Run ``tests`` in ``tree`` caged; return {case: ok|fail}.

        An EMPTY selection answers ``{}`` without running: pytest with no path
        collects the whole tree, which is neither the question asked nor
        affordable.

        ``expect`` are node ids that must each have a case in the report. One
        that has none was never run, and reading its absence as "red on the
        base" or "killed nothing" is a verdict nobody measured, so the run is
        NOT MADE instead (measured 2026-12-06: a ``python_functions`` pattern
        left the added tests uncollected and the step read them as red).

        ``caged_pytest`` is the injectable seam: production always reaches
        ``land.run_branch_code`` (the cage), and ``CageUnavailable`` propagates
        rather than falling back. A test replaces it with a REAL pytest run on
        an unshared host so the COMPARISON can be shown red-first -- those runs
        never happen in the product, and a test that replaced the cage with a
        fake would prove only that a fake returns what it was told.
        """
        if not tests:
            return {}
        got = caged_pytest(land.PYCI, Path(tree), list(tests), tag=tag,
                           limit=limit)
        missing = [n for n in expect if not subtree_case(got, n)]
        if missing:
            raise RuntimeError(
                f"{tag}: {len(missing)} test(s) of the selection have no case in "
                f"the report, so they did not run: {', '.join(missing[:5])}")
        return got

    tests, why = land.consuming_tests(Path(wt), base)
    if why:
        result["ok"] = False
        result["tests"] = []
        raise RuntimeError(why)
    result["tests"] = list(tests)

    # (2) the merged tree against current main, and the base as control.
    merged_home = Path(tempfile.mkdtemp(prefix="delfin-lsc-merged-"))
    merged_dir = merged_home / "wt"
    dirs.append(str(merged_home))
    worktree_of_tree(Path(wt), result["merged"]["tree"], merged_dir, _merged_parents(result))
    if left() <= 0:
        _skip(result, "the merged tree against current main")
        raise RuntimeError("no budget for the merged run")
    on_merged = pytest_dir(Path(merged_dir), tests, "merged", limit=left() * 0.4)
    # The CONTROL runs the same selection on the base -- but only the files
    # the base actually has. Passing a test file the bundle ADDS makes
    # pytest exit on "file not found" before running anything, and the empty
    # report then turned every merged-side failure into "yours" (measured on
    # the first w67 replay: a network-only failure of an existing suite was
    # reported as the bundle's). The added tests are measured on the base by
    # (3) below, against the base's PRODUCT code, which is a different and
    # stronger question.
    present = [t for t in tests if (Path(base_dir) / t).is_file()]
    on_base = pytest_dir(Path(base_dir), present, "base", limit=left() * 0.4)
    result["control_tests"] = present
    result["control_missing"] = sorted(set(tests) - set(present))
    # A test is "yours" when it fails only on the merged tree AND the base
    # could have measured it. Two ways the base cannot:
    #  * main cannot COLLECT the file (a module-level error, an import main
    #    lacks): there is no case at all, and reading that absence as "did
    #    not fail on the base" turned main's own breakage into a blocking
    #    finding against a bundle that touched nothing in it -- the
    #    false-blame direction this gate must never get wrong;
    #  * the case was SKIPPED there, so no verdict exists either.
    # A test file the bundle ADDS is different: the base does not have the
    # file, and a failure in it is the bundle's -- that is w62, the case this
    # whole check exists for.
    added_files = (set(added_or_changed_tests(wt, base))
                   - set(result["control_tests"]))
    result["unmeasured_on_base"] = sorted(
        n for n, s in on_merged.items()
        if s == "fail" and on_base.get(n) not in ("ok", "fail")
        and _file_of(n) not in added_files)
    result["own"] = sorted(
        n for n, s in on_merged.items()
        if s == "fail" and (on_base.get(n) == "ok"
                            or _file_of(n) in added_files))
    result["pre_existing"] = sorted(n for n, s in on_merged.items()
                                    if s == "fail" and on_base.get(n) == "fail")

    # (3) the added tests on the base, with the base's product code and the
    # bundle's own test files: a new test that is GREEN there measured
    # nothing. An ERROR at import (a name main does not have) is red.
    added = added_tests(Path(wt), base)
    result["added_tests"] = added
    if added and left() > 0:
        mixture = _base_with_branch_tests(wt, base, dirs)
        got = pytest_dir(Path(mixture), added, "notred", limit=left() * 0.3,
                         expect=added)
        for node in added:
            state = subtree_case(got, node)
            if state == "skip":
                result["not_red"].append({
                    "test": node, "reason": "", "state": "skip"})
            elif state in ("ok", "pass"):
                result["not_red"].append({"test": node, "reason": "",
                                          "state": "pass"})
    elif added:
        # P7: no budget answers nothing. Saying so is what keeps a skipped
        # step from reading like a clean one. Only a step that HAD work is
        # skipped: a bundle that adds no test function has nothing for this
        # step, and calling that "out of budget" blocked every such bundle
        # (measured 2026-12-06, the same shape as the mutation gate below).
        _skip(result, "the added tests on the base")

    # (4a) the mutation gate, on the tests the bundle adds. No decisive changed
    # line (a constant, a docstring) is no mutant to run, not a budget miss.
    chosen = mutants(Path(wt), base)
    result["mutants_chosen"] = len(chosen)
    if chosen and left() > 0:
        _mutate(wt, base, result, chosen, pytest_dir, dirs, left)
    elif chosen:
        _skip(result, "the mutation gate")

    # (4b) the drift check: one blank line at the top of each file, judged by
    # the added tests -- no added test, nothing to judge.
    if added and left() > 0:
        _drift(wt, base, result, pytest_dir, dirs, left)
    elif added:
        _skip(result, "the drift check")
    return None


def _skip(result: dict, step: str) -> None:
    """Record a step the budget did not reach (P7).

    ``truncated`` is what ``blocking_findings`` reads, and ``skipped_steps`` is
    what it names: a duty that stopped early measured NOTHING after that point,
    and reporting that as "no survivor, no pin" is the silent pass this gate
    exists to refuse.
    """
    result["truncated"] = True
    steps = result.setdefault("skipped_steps", [])
    if step not in steps:
        steps.append(step)


def _base_with_branch_tests(wt, base: str, dirs: list[str]) -> str:
    """A tree of the BASE's product code with the BUNDLE's test files.

    This is the tree item 3's measurement needs: the new test must run against
    main's product, or it measures the branch again.

    Item 12: the bytes are taken from the COMMIT (``git show HEAD:rel``) and
    written into the BASE worktree -- never copied from ``Path(wt) / rel``. The
    working tree is the member's to shape: a bundle that replaces an added test
    with a link made this copy read a file outside its worktree into a tree the
    cage can read (and a failure text can carry what it read back out).
    """
    mix_home = Path(tempfile.mkdtemp(prefix="delfin-lsc-notred-"))
    mix = mix_home / "wt"
    dirs.append(str(mix_home))
    worktree_of_ref(Path(wt), base, mix)
    for rel in added_or_changed_tests(wt, base):
        add = _git(["ls-tree", "--name-only", "HEAD", "--", rel], wt)
        if add.returncode != 0 or not (add.stdout or "").strip():
            # The path the diff names is not IN the commit (a worktree-only
            # change): there is nothing the commit says about it, so nothing is
            # copied -- a staged/unstaged file is not what a landing ships.
            continue
        try:
            data = _source(wt, rel)
        except (OSError, RuntimeError, UnicodeDecodeError):
            continue
        dst = mix / rel
        # A LINK in the base tree would be followed by a write too: remove it
        # first, so the copy lands in the worktree and nowhere else.
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)
    return str(mix)


def _mutate(wt, base: str, result: dict, chosen: list[dict],
            pytest_dir, dirs: list[str], left) -> None:
    """Apply each mutant to ONE merged worktree and run the bundle's tests.

    The MERGED tree, so a mutant is judged by the tests as they will run on
    main -- not on the stale base that hid w62's failure.

    One worktree for all mutants, with the file restored byte for byte after
    each. A worktree per mutant was the first design; it registers in the
    repository's own .git, so a run cut short leaves each one behind (measured:
    one killed replay left 5 stale registrations, listed by ``git worktree
    list`` until pruned). Restoring the file is also what makes the next mutant
    start from the bytes the previous one started from -- and one checkout is
    what the wall-clock budget can afford.
    """
    tests = added_tests(Path(wt), base)
    if not tests:
        return
    tree_home = Path(tempfile.mkdtemp(prefix="delfin-lsc-mutants-"))
    tree = tree_home / "wt"
    dirs.append(str(tree_home))
    worktree_of_tree(Path(wt), result["merged"]["tree"], tree, _merged_parents(result))
    for mutation in chosen:
        if left() <= 0:
            result["truncated"] = True
            break
        target = Path(tree) / mutation["file"]
        try:
            data = target.read_bytes()
            mutated = apply_mutation(data, mutation)
        except (OSError, ValueError) as exc:
            result.setdefault("unapplied", []).append(
                {"file": mutation["file"], "line": mutation["line"],
                 "kind": mutation["kind"], "why": str(exc)[:200]})
            continue
        try:
            target.write_bytes(mutated)
            result["mutants_applied"] = result.get("mutants_applied", 0) + 1
            got = pytest_dir(tree, tests, "mutant", limit=min(left(), 300),
                             expect=tests)
        finally:
            target.write_bytes(data)
        entry = {k: mutation[k] for k in ("file", "line", "kind", "blocking")}
        if any(state == "fail" for state in got.values()):
            result["killed"].append(entry)
        else:
            result["survived"].append(entry)


def _drift(wt, base: str, result: dict, pytest_dir, dirs: list[str], left) -> None:
    """Insert one blank line at the top of each file and run the added tests."""
    tests = added_tests(Path(wt), base)
    if not tests:
        return
    if left() <= 0:
        result["truncated"] = True
        return
    tree_home = Path(tempfile.mkdtemp(prefix="delfin-lsc-drift-"))
    tree = tree_home / "wt"
    dirs.append(str(tree_home))
    worktree_of_tree(Path(wt), result["merged"]["tree"], tree, _merged_parents(result))
    for path in drift_files(Path(wt), base):
        if left() <= 0:
            result["truncated"] = True
            break
        target = Path(tree) / path
        try:
            data = target.read_bytes()
        except OSError:
            continue
        try:
            target.write_bytes(drift(data))
            got = pytest_dir(tree, tests, "drift", limit=min(left(), 300),
                             expect=tests)
        finally:
            target.write_bytes(data)
        for name, state in sorted(got.items()):
            if state == "fail":
                result["pins_lines"].append({"test": name, "file": path})


def _remove_tree(path) -> None:
    from .branch_cage import remove_tree
    remove_tree(path)


# -- the detached duty (P8) ---------------------------------------------------

#: The duty as its own process runs it. The stage's tick must not spend 15+
#: minutes inside ``stages.advance``: while it does, load and memory caps and
#: stall detection are not evaluated, which is the guard's whole job. The tick
#: starts this script detached and TRACKS its pid; the next tick polls the
#: result, which is the record under the run's directory.
DUTY_ARGV_HEAD = ("-c", "from delfin.agent.swarm.landcheck import main; raise SystemExit(main())")


def duty_lock(run: str):
    """The lock the duty holds for its whole run (item 13).

    Two duties on one run would each register temporary worktrees in the
    repository's own ``.git`` and read each other's budget; the lock (the
    existing ``wave._flock``, on a file of the RUN's) serialises them the way
    the suite lock serialises the benchmark fixtures.
    """
    from . import wave
    return wave._flock(wave.run_dir(run) / ".landtest.lock")


def main(argv=None) -> int:
    """``python -m``-style entry a detached duty process runs (P8).

    ``--run RUN --tid TID --worktree WT --base REF``: the harness's own
    arguments, resolved by the stage. It writes the result under the run's
    directory (``write_record``) and a copy into the member's worktree; its
    exit code says whether the measurement itself completed (0) or raised (1),
    never whether the bundle passed -- ``findings`` is the verdict, and a
    process that exits 0 with findings is a measured refusal, not a pass.
    """
    import argparse
    import sys
    ap = argparse.ArgumentParser(prog="landcheck", add_help=True)
    ap.add_argument("--run", default="")
    ap.add_argument("--tid", default="")
    ap.add_argument("--worktree", required=True)
    ap.add_argument("--base", default="origin/main")
    args = ap.parse_args(sys.argv[1:] if argv is None else list(argv))
    wt = Path(args.worktree)
    try:
        base = check_base(args.base)
        with duty_lock(args.run) if args.run else _nullctx():
            result = run(wt, base, run=args.run, tid=args.tid)
        try:
            write_result(wt, result)
        except Exception:
            pass
        return 0 if result.get("findings") is not None else 1
    except Exception as exc:                       # a duty that raised is not a pass
        if args.run and args.tid:
            _record(args.run, args.tid, {"seconds": 0.0, "findings": [str(exc)],
                                        "cage": {"available": False}})
        print(f"land-test raised: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


class _nullctx:
    def __enter__(self):
        return False

    def __exit__(self, *exc):
        return False

