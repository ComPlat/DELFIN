"""Shared test fixtures.

Redirect the subagent state files (live registry, telemetry, finished
sessions, outstanding background reports) away from the real
``~/.delfin`` so test runs never leave artifacts that show up in the
user's dashboard (live panel, ``/agents`` listing, stats) or get pushed
into a real session's next turn.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

# The shipped swarm slice is the live one: ``systemctl --user stop`` on it ends
# every member running on the host. Set before any test module is imported
# (collection included) and inherited by every child a test starts, so
# ``swarm.guard_install._systemctl`` refuses a stop, kill or restart of any
# unit that is not a test's own (``delfin-test-*``). Measured 2026-12-27: the
# live slice was stopped five times by suite runs.
os.environ["DELFIN_UNDER_TEST_SUITE"] = "1"

# The suite runs every test in one process, and a process maps one C++
# runtime: the first library that needs it decides for all later ones.
# Test files import PyMuPDF directly (importorskip), past the product's
# own preload in office._pymupdf, and on a host whose LD_LIBRARY_PATH
# names an older runtime (an ORCA install) that import mapped it and every
# later `import sqlite3` failed -- three manual tests failed after
# tests/test_doctor.py and passed alone. The interpreter's runtime is
# mapped here, before any test module is imported.
from delfin.agent.native_libs import prefer_own_libstdcxx  # noqa: E402

prefer_own_libstdcxx()


# ---------------------------------------------------------------------------
# The checkout itself is a sink, and it was invisible
# ---------------------------------------------------------------------------
# The user-home guard above covers ``~/.delfin``. It does not cover the
# other half of the same incident: a mock standing in for a workspace
# yields the RELATIVE path ``MagicMock/<attribute>/<id>``, so every store
# built from one wrote under the process CWD -- the repository checkout.
# An ordinary run left 3.1 MB in 560 files there, and
# ``git status --untracked-files=all`` reported nothing, because the
# ``.delfin/`` ignore rule structurally covers exactly those paths.
#
# ``TaskStore`` now refuses a non-absolute base directory, which stops
# that particular class at the source. This fixture is the other half:
# it does not know what the next leak will be, only that the checkout
# must look the same after a run as before it.
_CHECKOUT_ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]

# Directories the PRODUCT or the suite populates on purpose. Each is a
# declared output location, not test spill, and each is named here with
# the reason -- an entry may not be added on the grounds that git ignores
# it, because catching a gitignored write is exactly what this guard is
# for. The incident it was built for hid under the `.delfin/` rule.
#
# Enumerated from two CI failures rather than guessed a third time: this
# guard cannot fail on a machine where the toolchain is already installed
# and the fixtures already built, and a fresh clone -- which is what CI
# is -- creates every one of them. Roots, not leaf names, so the next
# file the installer adds does not need a third round.
_GENERATED_ROOTS = (
    # The chemistry toolchain, installed on demand by runtime_setup.
    "delfin/qm_tools",
    # The benchmark workbooks, materialised from a reviewable spec before
    # every run -- see delfin/agent/benchmark_fixtures.py.
    "tests/fixtures/office_workspace",
    # The other three fixture workspaces the benchmark guard
    # (_PristineWorkspace) snapshots and restores PER ATTEMPT: tracked
    # files can be away for the length of an attempt and back after it.
    # The same race that produced the office entry (SLURM 7188718)
    # booked tracked files here as "appeared" in runs 7199892, 7210626,
    # 7214159 and 7225552 -- a parallel pytest process walked the tree
    # inside a neighbour's mid-attempt window. Inside these roots git's
    # ignore rules decide, as inside the two above; nothing in them is
    # generated wholesale, so the rules here are simply "tracked is
    # expected, everything else is a finding".
    "tests/fixtures/behavior_workspace",
    "tests/fixtures/user_project_workspace",
    "tests/fixtures/science_workspace",
)

# Build noise: byte-code caches and tool caches created by running at all,
# plus the worktrees parallel agents check out under `.claude`, which are
# separate working copies with their own runs going on in them.
# Not ".hypothesis": the property-based tests' cache goes to a directory of
# the session's own (pytest_configure), so one in the checkout is a leak.
_CHECKOUT_NOISE = ("__pycache__", ".pytest_cache", ".git", ".mypy_cache",
                   ".ruff_cache",
                   ".claude", ".venv", "node_modules",
                   # The gate/coordination directory the operator and the
                   # swarm workers write their controls, control runs and
                   # SLURM log archives into -- WHILE tests are running
                   # (reproduced by s13, 2026-09-26: new logs under
                   # .gate/rot/logs/ arrived mid-run and the guard booked
                   # them as a checkout leak). None of it is a suite
                   # process's output, and the directory is gitignored
                   # either way.
                   ".gate")


def _checkout_entries() -> frozenset:
    """Every path under the checkout, minus build noise and declared
    output locations."""
    import os
    roots = tuple(str(_CHECKOUT_ROOT / r) for r in _GENERATED_ROOTS)

    def _is_generated(path: str) -> bool:
        # Containment, not a string prefix. Comparing the raw strings would
        # exempt a sibling whose name merely begins with a declared root --
        # `qm_tools_backup` under `qm_tools` -- and an exemption this guard
        # never announces is the one place it must not be generous.
        return any(path == r or path.startswith(r + os.sep) for r in roots)

    out = set()
    for dirpath, dirnames, filenames in os.walk(_CHECKOUT_ROOT):
        dirnames[:] = [d for d in dirnames if d not in _CHECKOUT_NOISE]
        if _is_generated(dirpath):
            dirnames[:] = []
            continue
        for name in dirnames + filenames:
            if name.endswith(".pyc") or name in _CHECKOUT_NOISE:
                continue
            full = os.path.join(dirpath, name)
            if _is_generated(full):
                continue
            out.add(full)
    return frozenset(out)


def _unexpected_under_a_generated_root() -> frozenset:
    """What appeared inside a declared output location that its own ignore
    rules do not describe.

    Exempting the two roots wholesale would have cost real coverage: both
    hold tracked source -- the installer scripts and the CSV fixtures --
    and one of them is where the office benchmark writes. A leak there
    would have been the one place this guard stayed quiet.

    Git already carries the distinction, written by hand and reviewed:
    ``.gitignore`` names the seven directories the installer fills and the
    workbook patterns the generator writes, under the heading that says to
    keep the scripts and ignore the local install. So the rule inside a
    declared root is git's answer, not a second list here that would drift
    from the first. ``docs`` is created empty and never filled, and an
    empty directory does not exist as far as git is concerned.

    No git, or a checkout that is not a repository: the roots stay exempt,
    which is where this stood before. Reporting nothing beats failing a
    run over a missing tool.
    """
    import subprocess
    try:
        done = subprocess.run(
            # --no-optional-locks: this is a pure read of the real
            # checkout, and `git status` otherwise opportunistically
            # refreshes its index under index.lock. A suite process
            # killed mid-refresh (the OOM killer did, twice on
            # 2026-09-22) leaves that lock behind and blocks every
            # later `git add` in the worktree.
            ["git", "--no-optional-locks", "-C", str(_CHECKOUT_ROOT),
             "status", "--porcelain", "-z",
             "--", *_GENERATED_ROOTS],
            capture_output=True, text=True, timeout=60, check=False)
    except (OSError, subprocess.SubprocessError):
        return frozenset()
    if done.returncode != 0:
        return frozenset()
    # `XY <path>` per entry, NUL-separated; a rename adds its source as a
    # second entry, which is a path either way.
    return frozenset(
        entry[3:] for entry in done.stdout.split("\0") if entry[3:])


# Rescan gaps for the confirmation below, growing so a short neighbour
# window is waited out cheaply and only a persistent change pays the
# full ~2 s. Stopping at the first clean rescan keeps the common case
# (a real, lasting finding) at the full cost and the transient case at
# the gap that outlived the neighbour.
#
# Up to ~15 s: the first parallel run with the ~2 s window (SLURM 7199892,
# 16 workers per tree on Lustre) still booked a neighbour's restore as a
# leak in 20 files -- rmtree+copytree under that load outlives 2 s. A
# real leak pays the full wait once, at the end of the test that made it.
_CONFIRM_GAPS_S = (0.05, 0.2, 0.5, 1.25, 3.0, 5.0, 5.0)


def _confirmed_under_a_generated_root() -> frozenset:
    """What the scan still says once a neighbour has had time to pass.

    A neighbouring suite process that holds a fixture workspace
    mid-restore (the benchmark guard removes
    tests/fixtures/office_workspace and copies a snapshot back) makes
    tracked files vanish for exactly the moment our scan runs. Eleven
    files in the parallel suite run of 2026-09-25 (SLURM job 7188718)
    failed their teardown that way -- "N passed, 1 error", every error
    a deletion booked as an appearance, the same files green when run
    alone.

    The confirmation does not decide what counts as a finding: a
    deletion or a modification of a tracked file is real damage and
    stays one. It only waits out the neighbour's window -- rescans
    with growing gaps, stopping as soon as one comes back clean, so
    the suite pays this only when a scan saw something. A change
    still there after the last rescan is not a race and is reported
    exactly as before.
    """
    first = _unexpected_under_a_generated_root()
    if not first:
        return first
    import time
    now = first
    for gap in _CONFIRM_GAPS_S:
        time.sleep(gap)
        now = _unexpected_under_a_generated_root()
        if not now:
            return now
    return now


def _teardown_new_paths(before: frozenset,
                        before_generated: frozenset) -> list:
    """What the session teardown reports as new in the checkout.

    Confirmed, not raw. The raw tree diff is re-walked with growing
    gaps, exactly like the generated-root scan beside it, because the
    raw version booked two kinds of parallel neighbour as a leak:

    * a neighbour restoring a fixture workspace makes tracked files
      vanish for the instant of this walk and return after it (SLURM
      7188718, eleven false "1 error" teardowns -- the reason the
      generated-root half grew its confirmation);
    * a transient entry another process creates and removes in its
      own finally (.delfin_leak_probe, SLURM 7214160: a probe
      directory that lives between two statements of a neighbouring
      test's teardown) exists for one walk and is gone for the next.

    Both are waited out rather than trusted: a change that is still
    there after the last rescan is not a race and is reported exactly
    as the raw diff would have.
    """
    import time
    new: set = set(_checkout_entries() - before)
    for gap in _CONFIRM_GAPS_S:
        time.sleep(gap)
        # Anything the raw diff saw that a neighbour's window owned is
        # gone by now; a change that is still here is not a race.
        new = set(_checkout_entries() - before)
        if not new:
            break
    confirmed = sorted(p for p in new)
    confirmed += sorted(
        str(_CHECKOUT_ROOT / p)
        for p in _confirmed_under_a_generated_root() - before_generated)
    return confirmed


_LIFELINE_NAMES = ("DELFIN_LIFELINE_PID", "DELFIN_LIFELINE_TICKS")
_LIFELINE_SAVED: dict = {}

#: Variables a DELFIN agent session exports to everything it starts, and
#: which a suite run from one therefore inherits. Each is read by the
#: product as a state of the RUNNING process, so a test that does not unset
#: it measures the shell instead of the code:
#:
#: * ``DELFIN_AGENT_SESSION`` (``approval_guard.ENV_MARKER``): the mark
#:   every agent child carries. ``knowledge_share`` refuses to share or
#:   curate, the trust store refuses a write, ``file_confirm`` answers as
#:   the person, and ``_classifier_settings`` ignores
#:   ``DELFIN_CLASSIFIER=off`` when it is set.
#: * ``DELFIN_SESSION_SCRATCH``: the cage's session scratch directory, read
#:   by ``orca`` (for a caged run) and exported by the bash tool. A test of
#:   ``_scrubbed_bash_env`` asserts it is NOT exported when no scratch can
#:   be made -- true on CI, false in a shell that already carries one.
AGENT_SESSION_MARKER = "DELFIN_AGENT_SESSION"
_CAGE_SESSION_VARS = (AGENT_SESSION_MARKER, "DELFIN_SESSION_SCRATCH")

#: Credential variables (a provider's key, a forge token, any secret): the
#: rule of tui/spike/check_tmux.py's is_credential, held to the same
#: answer by tests/test_the_tui_e2e_harness_passes_no_credentials.py.
CREDENTIAL_PARTS = ("API_KEY", "_TOKEN", "_SECRET", "_PASSWORD", "_CREDENTIALS",
                    "_PRIVATE_KEY", "_ACCESS_KEY")
CREDENTIAL_PREFIXES = ("KIT_", "OPENAI_", "ANTHROPIC_")
CREDENTIAL_NAMES = frozenset({"TOKEN", "NETRC", "PGPASSWORD"})


def is_credential(name: str) -> bool:
    upper = name.upper()
    return (upper in CREDENTIAL_NAMES or upper.startswith(CREDENTIAL_PREFIXES)
            or any(part in upper for part in CREDENTIAL_PARTS))


@pytest.fixture()
def workspace_skills_trusted(monkeypatch):
    """Read ``<ws>/.delfin/skills`` as if the user had trusted its content.

    For tests about what a skill DOES once it loads -- parsing, patching,
    proposals, the skill tool -- which build their skills in a fixture
    workspace and edit them in place. The trust gate itself (untrusted by
    default, digest-bound, no override of a built-in) is pinned in
    tests/test_a_repository_skill_needs_trust.py, which does not use this.
    The no-override rule and the link-out-of-workspace refusal still
    apply under this fixture; only the trust lookup is answered "yes".
    """
    from delfin.agent import skills as _skills

    def _trusted(workspace):
        d = Path(workspace) / ".delfin" / "skills"
        return d if d.is_dir() else None

    monkeypatch.setattr(_skills, "_project_skill_dir", _trusted)
    yield


@pytest.fixture
def truthful_peer(monkeypatch):
    """``SO_PEERCRED`` answers with the connecting process, as a kernel that
    names its peers does.

    Input: none. Output: none. Semantics: a test that needs a pairing door
    or a bridge check to ADMIT a peer must first be given the kernel's
    answer that CI's kernel gives. On a workstation inside a nested pid
    namespace the option reports the sandbox supervisor's pid -- an
    ancestor whose environ is unreadable -- instead of the peer's, so
    ``_from_an_agent`` judges the peer an agent and the check refuses for a
    reason that has nothing to do with the code being tested. Measured
    2026-11-20: the accepted socket answered pid 2 while the caller was pid
    7, and one test read "the asking window is gone" for a door of its own
    process. Tests of the REFUSAL need nothing: they pass without this.

    The alternative rejected: a ``skipif`` for the namespace. It would
    leave the admission path unasserted on exactly the hosts that fail it,
    and the hand-over is the promise those tests exist for.
    """
    from delfin.agent.service import supervisor
    monkeypatch.setattr(supervisor, "_peer_pid", lambda sock: os.getpid())


def child_env(tmp_path) -> dict:
    """An environment for a child process a test starts, so that the
    child -- which inherits none of the suite's in-memory redirects --
    still resolves every ``~/.delfin`` sink of its own outside the real
    home.

    The suite redirects its sinks by swapping module attributes in the
    TEST process (``_isolate_user_state``, from the product's one table
    in delfin/agent/state_paths.py). That redirect stops at the process
    boundary. A child a test starts -- a voila server, an agent script,
    any ``sys.executable -c`` importing delfin -- resolves its sinks at
    import time against whatever HOME and the environment say: measured
    2026-09-22, nine confirmation requests from suite children landed
    in the operator's real ``~/.delfin/terminal_confirmations``.

    Two variables, each doing its half. ``HOME`` is what every
    ``Path.home()`` sink follows (``terminal_confirm._PENDING_DIR``
    among them), so a private HOME alone already moves the child's
    whole user state. ``DELFIN_SCRATCH_STATE`` carries the same for
    children that honour it through the product's environment route
    (delfin.agent.cli applies it before any sink import); for the rest
    it is inert. The directories exist before the child starts, so a
    first write does not have to race a ``mkdir``.

    No credentials (is_credential): DELFIN copies a provider key it finds
    in its environment into ``$HOME/.delfin/credentials.json`` -- under
    this HOME a copy of the developer's real key in the test's tmp_path.
    A child that needs a key is given a fake one after this.
    """
    import os
    home = tmp_path / "child_home"
    scratch = tmp_path / "child_scratch"
    home.mkdir(exist_ok=True)
    (scratch / ".delfin").mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not is_credential(k)}
    env["HOME"] = str(home)
    env["DELFIN_SCRATCH_STATE"] = str(scratch)
    # The OS keyring does not follow HOME (it is a D-Bus service or the
    # login keychain): keyring's own override selects its null backend,
    # which DELFIN refuses as a store.
    env["PYTHON_KEYRING_BACKEND"] = "keyring.backends.null.Keyring"
    # Jupyter's runtime directory (kernel keys, sockets, the dashboard's
    # login store) does not follow HOME when JUPYTER_RUNTIME_DIR is set,
    # and under a pytest HOME it is too long for a socket, so the launcher
    # moves it to $XDG_RUNTIME_DIR or to the user's real
    # /tmp/delfin-k-<uid> (measured 2026-10-22: two server tests left
    # login stores there). A short private one of the child's own:
    env.pop("JUPYTER_RUNTIME_DIR", None)
    env["XDG_RUNTIME_DIR"] = _child_runtime_dir()
    # The child loads the same interpreter's extension modules, and
    # LD_LIBRARY_PATH decides which libstdc++ they find. A chemistry
    # workstation puts the QM programs' own libraries there: measured on one
    # with ORCA, /opt/orca/lib comes first, its libstdc++ is older than the
    # interpreter's, and `import sqlite3` in the child dies with
    # "CXXABI_1.3.15 not found" while the parent process is fine -- a suite
    # green on CI and red on the machine DELFIN is built for. The
    # interpreter's own lib directory goes first so a child resolves its own
    # libraries; nothing is removed, so a program that needs the host's
    # entries still finds them behind it.
    import sys
    own_lib = os.path.join(sys.prefix, "lib")
    if os.path.isdir(own_lib):
        rest = [q for q in env.get("LD_LIBRARY_PATH", "").split(os.pathsep)
                if q and q != own_lib]
        env["LD_LIBRARY_PATH"] = os.pathsep.join([own_lib, *rest])
    return env


@pytest.fixture
def clean_env(monkeypatch, tmp_path):
    """A COPY of os.environ without any crystal-table variable, HOME moved into
    tmp (no ~/.delfin/crystal_tables). The register functions take ``environ``
    as an argument, so a test never writes os.environ itself (the suite's leak
    check would flag that)."""
    from delfin.crystaltables import SLOTS, WEDDELL_DIR_ENV, ROOT_ENV
    for v in [s.env for s in SLOTS if s.env] + [WEDDELL_DIR_ENV, ROOT_ENV]:
        monkeypatch.delenv(v, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    return dict(os.environ)


#: Runtime directories handed to children, removed when the session ends.
_CHILD_RUNTIMES: list = []


def _child_runtime_dir() -> str:
    import atexit
    import os
    import shutil
    import tempfile
    root = "/tmp" if os.path.isdir("/tmp") else tempfile.gettempdir()
    made = tempfile.mkdtemp(prefix="dx", dir=root)       # 0700, ours
    if not _CHILD_RUNTIMES:
        atexit.register(lambda: [shutil.rmtree(d, ignore_errors=True)
                                 for d in _CHILD_RUNTIMES])
    _CHILD_RUNTIMES.append(made)
    return made


@pytest.fixture(scope="session", autouse=True)
def _the_suite_lives_under_no_lifeline():
    """A suite started from a delfin-voila terminal inherits its lifeline;
    a test that then built a dashboard tab would put a watcher on that
    process, and end the test run when the dashboard stops.

    The strip itself happens in pytest_configure, before the first test's
    DELFIN_* snapshot. Done here, during the first test's setup, it came
    AFTER that snapshot: the first test was reported for "leaving" the
    lifeline behind, and the teardown restore put the lifeline back for
    every later test (seen from a dashboard shell, 2026-09-16)."""
    yield



@pytest.fixture()
def a_path_others_can_walk(tmp_path):
    """Make *tmp_path* genuinely reachable from the root, and put it back.

    pytest's own base directory is 0700, so nothing underneath it can be
    read by another account — correctly, and that is the trouble: a test
    about a file "others can read" cannot state its premise there. Before
    reachability was checked at all, the mode bits of the file alone made
    the premise true by fiat; now the premise has to be real.

    Only directories under pytest's base are touched, and each is put
    back the way it was.
    """
    import os as _os

    changed = []
    node = tmp_path.resolve()
    while True:
        try:
            mode = node.stat().st_mode & 0o7777
        except OSError:
            break
        if not (mode & 0o001) or not (mode & 0o010):
            changed.append((node, mode))
            _os.chmod(node, mode | 0o011)
        if node.parent == node or str(node) == "/tmp":
            break
        node = node.parent
    try:
        yield tmp_path
    finally:
        for node, mode in reversed(changed):
            try:
                _os.chmod(node, mode)
            except OSError:
                pass

@pytest.fixture()
def gone_pid():
    """A pid whose process has ended and been reaped.

    Not a large constant. ``/proc/sys/kernel/pid_max`` on this machine is
    2**22 and the counter wraps -- measured within one session, a pid of
    4110221 was followed by one of 1455746 -- so 2**22 - 1 is an ordinary
    number the system hands out, and a test resting on it passes until
    the day it does not. Worse, if that pid belongs to another user the
    aliveness check answers "running" on the permission error, which is
    the opposite of what such a test wants to assert.

    A child we started and reaped is gone by construction, and Linux
    allocates pids upward, so the number is not handed straight back out.
    """
    import subprocess
    import sys
    proc = subprocess.Popen([sys.executable, "-c", ""])
    proc.wait(timeout=60)
    return proc.pid


@pytest.fixture(scope="session", autouse=True)
def _the_suite_leaves_no_scratch_behind(tmp_path_factory):
    """Bare ``mkdtemp`` in a test goes under pytest's own root.

    105 calls across 65 test files make a scratch directory with
    ``tempfile.mkdtemp`` rather than the ``tmp_path`` fixture, and none of
    them removes it. Measured on the login node: 20836 entries in /tmp,
    among them 1827 ``ws_*``, 427 ``office_*``, 295 ``planmode_*``, 233
    ``askuser_*`` -- every one of them named after the test that made it.

    Rewriting the call sites would fix the ones that exist and none of the
    ones written next week. Pointing ``tempfile.tempdir`` at the base
    directory pytest already manages covers both: pytest keeps the last
    three runs and removes what is older, so the growth is bounded by the
    suite rather than by the calendar.

    It is not a cleanup that could delete somebody's work -- nothing is
    removed here. Only the place new scratch is made moves, and it moves
    inside the run's own directory.
    """
    import tempfile
    # The base directory ITSELF, not a subdirectory of it. A subdirectory
    # moved the answer to "is this repository under the temp directory?",
    # which is how worktree._default_parent decides whether a throwaway
    # repo's worktree goes beside it or into temp. A fixture repo under
    # tmp_path is under the base but not under base/scratch, so that
    # protection switched off and the worktree landed in temp again --
    # the very thing it was written to stop after 2532 orphaned
    # directories were counted here. Using the base keeps every tmp_path
    # inside gettempdir(), so the product sees what it saw before.
    room = tmp_path_factory.getbasetemp()
    previous = tempfile.tempdir
    tempfile.tempdir = str(room)
    try:
        yield
    finally:
        tempfile.tempdir = previous


try:  # pytest >= 7.3: the per-phase pass/fail record the retention policy reads
    from _pytest.tmpdir import tmppath_result_key as _TMPPATH_RESULT_KEY
except ImportError:  # pragma: no cover - older pytest has no retention policy
    _TMPPATH_RESULT_KEY = None
from _pytest.pathlib import make_numbered_dir as _make_numbered_dir  # noqa: E402

_TMP_SHARDS = pytest.StashKey[dict]()


@pytest.fixture
def tmp_path(request, tmp_path_factory):
    """pytest's ``tmp_path``, created in one numbered directory per test module.

    Input: the requesting test. Output: a new, empty directory
    ``<basetemp>/t<k>/<test name as pytest truncates it><n>``. ``t<k>`` is
    made once per module and session; the inner name and numbering are
    pytest's own (``_pytest.tmpdir._mk_tmp``). The retention policy is
    applied as pytest applies it: under ``tmp_path_retention_policy =
    "failed"`` the directory of a passing test is removed at teardown,
    ``"all"`` (the default) and ``"none"`` keep it, and the per-run cleanup
    of whole ``pytest-<N>`` base directories is untouched.
    ``tmp_path_factory`` and ``getbasetemp()`` are unchanged, and every
    ``tmp_path`` stays under ``gettempdir()``
    (``test_the_suite_leaves_no_scratch_behind``).

    Why: ``make_numbered_dir`` lists its parent to find the next free
    number. In pytest's flat layout the parent is the base directory, which
    holds one entry per test run so far, plus the ``-settings`` and
    ``-approval-codes`` siblings of each and every bare ``mkdtemp``. Test
    *k* scans ~1.3*k entries, so the run is O(N^2): ~420 s of a 36 min CI
    run at 29 300 tests, the per-test p10 rising linearly from 3 ms to
    28 ms over a local run (2026-10-15). Here the base holds one entry per
    module (~1800) and a shard at most its own module's tests (largest
    ~970). Measured on two paired local full runs: -405 s and -447 s, the
    per-test p10 flat at 1 ms, the identical pass set.

    Rejected: a ``mkdtemp`` shard named after the module -- paths grew by
    the module name and two tests that measure path-length budgets went
    red (5018 > 5000 characters). An unnumbered ``mkdtemp`` per test loses
    pytest's ``<name><n>`` naming that failure output shows. The shard
    here costs 4-6 characters of path.
    """
    store = request.config.stash.setdefault(_TMP_SHARDS, {})
    base = tmp_path_factory.getbasetemp()
    key = (str(base), request.node.nodeid.split("::", 1)[0])
    shard = store.get(key)
    if shard is None or not shard.is_dir():
        shard = store[key] = _make_numbered_dir(root=base, prefix="t")
    name = re.sub(r"[\W]", "_", request.node.name)[:30]
    path = _make_numbered_dir(root=shard, prefix=name, mode=0o700)
    yield path

    if _TMPPATH_RESULT_KEY is None:
        return
    result = request.node.stash.get(_TMPPATH_RESULT_KEY, {})
    policy = getattr(tmp_path_factory, "_retention_policy", "all")
    if policy == "failed" and result.get("call", True):
        import shutil
        shutil.rmtree(path, ignore_errors=True)
        # pytest removes dead ``<name>current`` links in the base only.
        link = shard / f"{name}current"
        if link.is_symlink() and not link.exists():
            link.unlink(missing_ok=True)
    try:
        del request.node.stash[_TMPPATH_RESULT_KEY]
    except KeyError:
        pass


@pytest.fixture(scope="session", autouse=True)
def _the_suite_opens_no_browser():
    """No test reaches the developer's browser.

    delfin-voila opens the dashboard by itself when it believes it runs in a
    VS Code terminal (TERM_PROGRAM, VSCODE_IPC_HOOK_CLI, a BROWSER helper),
    and a suite started there inherits exactly those variables: on
    2026-09-15 a test that launched a real server opened dashboard tabs on
    the developer's machine. CI never has them, which is why it went unseen.
    """
    import os
    hooks = ("VSCODE_IPC_HOOK_CLI", "BROWSER")
    saved = {name: os.environ.pop(name) for name in hooks if name in os.environ}
    term = os.environ.get("TERM_PROGRAM")
    if term == "vscode":
        os.environ.pop("TERM_PROGRAM")
    yield
    os.environ.update(saved)
    if term == "vscode":
        os.environ["TERM_PROGRAM"] = term


@pytest.fixture(autouse=True)
def _each_test_starts_with_a_cold_query_cache():
    """web_search's query cache is module state: without a reset the
    answer one test records is served to every later test that asks the
    same query, and a suite then measured a hit that belonged to another
    test's mock."""
    try:
        from delfin.agent import web_tools as _w
    except Exception:
        yield
        return
    _w._QUERY_CACHE.clear()
    yield
    _w._QUERY_CACHE.clear()


@pytest.fixture(autouse=True)
def _each_test_starts_as_a_headless_process():
    """The endpoint gate's session kind is a process-wide flag that an
    attended session start sets (endpoint_gate.set_process_interactive).
    Many tests start sessions in-process; without a reset the flag of one
    leaks into every later test, and a gate test then measured an
    interactive process where it built a headless one."""
    try:
        from delfin.agent import endpoint_gate
    except Exception:
        yield
        return
    endpoint_gate.set_process_interactive(False)
    yield
    endpoint_gate.set_process_interactive(False)


@pytest.fixture(scope="session", autouse=True)
def _the_suite_does_not_write_into_the_checkout():
    """Fail the run when new paths appeared in the checkout.

    Known limit, stated rather than implied: this compares the SET of
    paths, not their contents. A leak that already ran once in this
    checkout writes the same paths again and is not re-reported until the
    tree is cleaned. On a fresh clone -- which is what CI is -- every leak
    is a new path, so nothing escapes there. Comparing contents instead
    would mean hashing the tree twice per run, and would false-fail on
    every file the package legitimately rewrites.

    That limit is no longer hypothetical, and the instance says how to
    read it. ``censo.log`` had sat in one developer's checkout since June,
    matched ``.gitignore``'s ``*.log``, and was therefore invisible to
    both this guard and ``git status`` on that machine -- for months,
    while the same run reported it on a checkout that did not have it yet.
    Two people looking at one leak saw different things, and the one who
    had lived with it longest saw nothing.

    So: a checkout that has run the suite before is a WEAKER instrument
    than a fresh one. When this guard is silent and something still looks
    wrong, clean the tree (``git clean -xdn`` first, to read before
    deleting) rather than trusting the silence.
    """
    before = _checkout_entries()
    before_generated = _unexpected_under_a_generated_root()
    yield
    new = _teardown_new_paths(before, before_generated)
    # The last test of the run has nothing after it, so no later setup ever
    # sees what it left -- and the leak this was written for was exactly
    # that: the last test in its file. One more comparison here closes the
    # gap the per-start check cannot.
    if _CHECKOUT_TOP_LAST is not None:
        for name in _checkout_top() - _CHECKOUT_TOP_LAST:
            _CHECKOUT_TOP_BLAME.setdefault(name, _CHECKOUT_TOP_LAST_NODE)

    def _named(path) -> str:
        import os
        who = _CHECKOUT_TOP_BLAME.get(os.path.basename(str(path).rstrip("/")))
        return f"{path} (after {who})" if who else str(path)

    assert not new, (
        f"{len(new)} path(s) appeared in the checkout during the run; "
        "a git ignore rule may make them invisible to `git status`: "
        + ", ".join(_named(p) for p in new[:20])
    )


_CWD_BEFORE_TEST: dict[str, str] = {}

# nodeid -> the DELFIN_* environment as it was when the test started.
_DELFIN_ENV_BEFORE_TEST: dict[str, dict[str, str]] = {}

# Tests that changed a DELFIN_* variable and did not put it back, collected
# so the session can name them once instead of failing them one at a time.
_DELFIN_ENV_LEAKS: list[tuple[str, str, str, str]] = []

# Tests after which ``os.environ`` was another object: each fails, and the
# session names them once more at the end. OPI's Runner.run is wrapped in the
# product (delfin/opi_environ.py); this catches anything else.
_ENVIRON_REBOUND: list[str] = []


def _delfin_env() -> dict:
    import os
    return {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}


# name -> the nodeid of the first test after which it appeared at the top
# of the checkout. Attribution only; the session guard below still decides.
_CHECKOUT_TOP_BLAME: dict[str, str] = {}

# The checkout's top-level names as of the last test start, and whose start
# that was. A name that is new at the next start belongs to the test in
# between.
_CHECKOUT_TOP_LAST: frozenset | None = None
_CHECKOUT_TOP_LAST_NODE: str = "(before the first test)"


def _checkout_top() -> frozenset:
    """The direct children of the checkout root. Shallow on purpose.

    Measured: the full walk the session guard uses costs 7.0 ms, which is
    250 s over a suite this size once before and once after every test;
    this listing costs 0.016 ms, or 0.6 s. So every test can afford this
    one and none can afford that one.

    The limit that buys: a path created DEEPER in the tree is not
    attributed here. The session guard still reports it -- it walks
    everything -- it just cannot say who. Most leaks land at the top,
    because a child process writes them relative to its working
    directory, and that is the case this names.
    """
    import os
    try:
        return frozenset(os.listdir(_CHECKOUT_ROOT))
    except OSError:
        return frozenset()


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_setup(item):
    import os
    _CWD_BEFORE_TEST[item.nodeid] = os.getcwd()
    _DELFIN_ENV_BEFORE_TEST[item.nodeid] = _delfin_env()
    # ---- who put that there ------------------------------------------
    # Compared HERE and blamed on the test that ran BEFORE this one, not
    # in teardown. Measured, after the teardown version recorded nothing:
    # setup runs for every test, and this file's teardown hook is skipped
    # for some of them -- including the one that was leaking. A guard that
    # depends on a hook it cannot show running is not a guard.
    #
    # Recorded, never failed: the session-wide check is what decides, on
    # the whole tree. This only answers the question that check could not,
    # which is WHICH test -- a leak reported with no name cost an
    # afternoon of bisecting a suite to find a single argument.
    global _CHECKOUT_TOP_LAST, _CHECKOUT_TOP_LAST_NODE
    top = _checkout_top()
    if _CHECKOUT_TOP_LAST is not None:
        for name in top - _CHECKOUT_TOP_LAST:
            _CHECKOUT_TOP_BLAME.setdefault(name, _CHECKOUT_TOP_LAST_NODE)
    _CHECKOUT_TOP_LAST = top
    _CHECKOUT_TOP_LAST_NODE = item.nodeid


@pytest.hookimpl(trylast=True)
def pytest_runtest_teardown(item, nextitem):
    """A test may not leave the process somewhere else.

    The process CWD is shared by every test that follows, so one chdir
    that is not undone turns every later relative path into a different
    file -- and the failure then lands on whoever wrote the relative path
    rather than on whoever moved the ground under it. Observed on both
    sides of that: a file of mine that passes alone and fails eleven
    times inside the full run, and a test named for launch-directory
    independence failing only in the big block.

    A hook and not an autouse fixture, which is where the first attempt
    was wrong: fixture teardown runs BEFORE ``monkeypatch`` undoes its
    own chdir, so the guard accused a test that had done exactly the
    right thing. ``trylast`` puts this after every finalizer, so what it
    sees is what the next test will get. A guard that blames correct work
    is one somebody switches off.

    Restored as well as reported: a run that stops dead at the first
    polluter tells you less than one that names it and carries on.
    """
    import os

    # ---- os.environ itself -------------------------------------------
    # Rebound to another object (OPI's ORCA runner did this before delfin
    # wrapped it, delfin/opi_environ.py), every later setenv would stop
    # reaching child processes. With OPI wrapped, a rebind left behind is a
    # bug of the test or of the code it ran: reconnected here, so the
    # DELFIN_* comparison below and the next test see the real environment,
    # and the test fails at the end of this hook.
    from delfin.opi_environ import reconnect

    rebound = reconnect()
    if rebound:
        _ENVIRON_REBOUND.append(item.nodeid)

    # ---- DELFIN_* environment ----------------------------------------
    # Same shape of problem as the CWD below, and the one that actually
    # bites: the build flags are read from os.environ at call time, so a
    # DELFIN_UFF_SOFT_DONORS or DELFIN_FFFREE_BACKBONE_REEMBED left behind
    # changes the geometry every later test builds. Dozens of tests set
    # these with a plain assignment rather than monkeypatch, and the ones
    # that restore by hand only restore when they reach the end.
    #
    # That is what made this suite unreadable: five of the ten failures in
    # the 2026-08-14 nightly run pass on their own, the set of red names
    # moves between runs, and a fix cannot be told apart from a shift in
    # ordering. Restored here so a test sees what it set up, and collected
    # rather than raised so the session names the offenders once instead of
    # failing whoever came after them.
    env_before = _DELFIN_ENV_BEFORE_TEST.pop(item.nodeid, None)
    if env_before is not None:
        env_after = _delfin_env()
        if env_after != env_before:
            for key in set(env_after) | set(env_before):
                was, now = env_before.get(key), env_after.get(key)
                if was == now:
                    continue
                _DELFIN_ENV_LEAKS.append(
                    (item.nodeid, key, "<unset>" if was is None else was,
                     "<unset>" if now is None else now))
                if was is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = was

    before = _CWD_BEFORE_TEST.pop(item.nodeid, None)
    after = os.getcwd()
    if before is not None and after != before:
        os.chdir(before)
        raise AssertionError(
            f"this test left the process in {after} instead of {before}; "
            "a chdir from a test must be undone (monkeypatch.chdir, or a "
            "try/finally), or every later relative path reads a "
            "different file")
    if rebound:
        raise AssertionError(
            f"{item.nodeid} left os.environ bound to another object; every "
            "later setenv would miss child processes (use monkeypatch.setattr "
            "for a private mapping, or wrap the call like delfin/opi_environ.py)")


#: Module singletons that accumulate across a process and are read back
#: by tests as if they were their own. One entry per (module, singleton,
#: list attribute). Adding one is a deliberate act: it says this state is
#: shared, so no test may inherit another's.
_SHARED_LEDGERS = (
    ("delfin.agent.api_client", "_doc_executor", "_calc_evidence"),
)


@pytest.fixture(autouse=True)
def _each_test_starts_outside_a_recalc(monkeypatch):
    """spin_parity's record of a recalc run (mark_this_run_a_recalc) is a
    process-wide flag that cli.main sets; a test that runs a recalc in-process
    would otherwise leave every later test reading CONTROLs as a recalc."""
    try:
        from delfin.common import spin_parity as _sp
        monkeypatch.setattr(_sp, "_RUN_IS_A_RECALC", [False])
    except Exception:
        pass
    yield


@pytest.fixture(autouse=True)
def _each_test_starts_its_own_network_mode(monkeypatch):
    """``egress_proxy.network_mode`` keeps the first answer of a process
    as its ceiling (a session cannot loosen it). In the suite one process
    runs every test, so the ceiling is reset per test."""
    try:
        from delfin.agent import egress_proxy as _ep
        monkeypatch.setattr(_ep, "_MODE_AT_START", None)
    except Exception:
        pass
    yield


@pytest.fixture(autouse=True)
def _each_test_starts_with_no_repository_mapping(monkeypatch):
    """The land gate's per-repository settings (``agent.swarm.test_python_by_repo``
    and ``test_env_by_repo``) are read from the person's settings file when
    ``land`` is imported. Set there, every land test whose fake run names no
    repository was refused (the resolver never falls back to the member's
    worktree), so the suite depended on the host. CI sets neither; a test that
    needs a mapping sets its own."""
    import sys
    land = sys.modules.get("delfin.agent.swarm.land")
    if land is not None:
        for key in ("test_python_by_repo", "test_env_by_repo"):
            monkeypatch.setitem(land._S, key, {})
    yield


@pytest.fixture(autouse=True)
def _each_test_starts_with_no_failed_wrap(monkeypatch):
    """``api_client._BWRAP_RUNTIME_FAILURE`` withdraws the caged admission
    for the rest of a process once a wrap failed at run time; reset per
    test so one test's failed wrap does not change another's verdicts."""
    try:
        from delfin.agent import api_client as _ac
        monkeypatch.setattr(_ac, "_BWRAP_RUNTIME_FAILURE", None)
    except Exception:
        pass
    yield


#: Module-level markers that make something happen ONCE per process --
#: a notice said once, an event recorded once, a measurement window the
#: whole process feeds. In production that is the point: a person is not
#: told the same thing on every request. In the suite one process runs
#: every test, so the first test to trip one silences it for the rest,
#: and a test that asserts the notice passes alone and fails behind a
#: neighbour.
#:
#: Measured 2026-11-19, two of these in one evening:
#:
#: * ``_ENDPOINT_TTFT_S`` is fed by every completed stream round. Under
#:   three samples the watcher's wait is the default; from three it is
#:   computed and clamped to a 5 s floor. Stubbed rounds leaving 0.0006 s
#:   behind were enough -- the floor decides -- and a classifier test
#:   expecting a 0.4 s verdict to be late failed on CI as ``assert 0 ==
#:   1`` in a shard, on a branch that does not touch the classifier.
#: * ``_MCP_WITHHELD_REPORTED`` records a withheld tool description once
#:   per tool. Running the test that asserts that event twice in one
#:   process fails the second time: ``assert 'mcp_description_withheld'
#:   in ['mcp_pinned']``. Latent rather than firing -- no current
#:   neighbour withholds the same tool -- but two files already share the
#:   tool name it is keyed by.
#:
#: Each entry is (module, attribute). Emptied, not replaced, so a
#: reference taken at import time keeps pointing at the live object.
#: test_a_report_once_marker_is_isolated.py asserts this list still
#: covers what the package declares.
_REPORT_ONCE_MARKERS: tuple[tuple[str, str], ...] = (
    ("delfin.agent.attention", "_MESSENGER_CONFLICTS_SAID"),
    ("delfin.agent.api_client", "_OVERLAY_SAID"),
    ("delfin.agent.api_client", "_OVERLAY_UNSAID"),
    ("delfin.agent.api_client", "_MCP_WITHHELD_REPORTED"),
    ("delfin.agent.api_client", "_SLOW_TEST_WS"),
    ("delfin.agent.api_client", "_ENDPOINT_TTFT_S"),
    ("delfin.agent.egress_proxy", "_SSH_REMOTE_NOTED"),
    ("delfin.agent.bash_jobs", "_IN_USE_NOTED"),
    ("delfin.agent.bash_jobs", "_IN_USE_NOTES"),
    ("delfin.agent.bash_jobs", "_LOCK_TIMEOUTS"),
    ("delfin.agent.mcp_client", "_PIN_NOTED"),
    ("delfin.agent.notify", "_WITHHELD_WARNED"),
    ("delfin.agent.context_guard", "_NOTED"),
    ("delfin.agent.container_exec", "_ANNOUNCED"),
    ("delfin.agent.exchange", "_ANNOUNCED"),
    ("delfin.agent.workspace_trust", "_ANNOUNCED"),
    ("delfin.agent.shell_changes", "_SAID"),
    ("delfin.agent.egress_proxy", "_SENT"),
    ("delfin.esd_module", "_WARNED"),
    ("delfin.messenger.store", "_REFUSED_SEEN"),
    ("delfin.config", "_SEQUENCE_NOTES_GIVEN"),
    ("delfin.common.control_validator", "_LOGGED_NOTES"),
    ("delfin.utils", "_RELATIVITY_NOTES_LOGGED"),
    ("delfin.utils", "_METAL_BASIS_WARNED"),
    ("delfin.dashboard.gfn_optimize", "_AUTO_TRIED"),
    ("delfin.dashboard.tool_install", "_PRESENT"),
    ("delfin.weddell.cod_recal_switch", "_WARNED"),
    ("delfin.weddell.detectors.cod_coord_likelihood", "_WARNED_BAD"),
    ("delfin.weddell.detectors.cod_fine", "_WARNED_FAILED"),
    ("delfin.common.control_validator", "_CANDIDATES_WARNED"),
    ("delfin.common.control_validator", "_INITIAL_BS_WARNED"),
    ("delfin.occupier_dcount_source", "_NOTED"),
    ("delfin.occupier_sequences", "_LADDER_WARNED"),
)


@pytest.fixture(autouse=True)
def _a_report_once_marker_does_not_leak():
    """Empty the once-per-process markers before each test.

    Emptied in place rather than reassigned: a module that bound the
    object at import time (or a test holding a reference) keeps seeing
    the same container.

    Modules are taken from ``sys.modules`` and never imported here. A
    marker in a module this test never loaded cannot have been tripped,
    and importing one to empty it would pull the dashboard (and its
    widget stack) into every test in the suite to protect nothing.
    """
    import sys

    for module_name, attr in _REPORT_ONCE_MARKERS:
        module = sys.modules.get(module_name)
        if module is None:
            continue
        try:
            getattr(module, attr).clear()
        except Exception:
            continue
    yield


@pytest.fixture(autouse=True)
def _isolate_shared_ledgers():
    """Each test gets its own copy of the shared evidence ledgers.

    `api_client._doc_executor` is a module singleton, so
    `_calc_evidence` holds whatever the whole process has recorded. A
    test that appends one entry and asserts the list equals exactly that
    entry passes alone and fails in a full run --
    test_the_calc_ledger_reaches_the_completion_check.py did, in two
    consecutive 20 000-test runs on two branches, with a real
    observation from this machine's own calc directory in the list.

    Isolated rather than leak-reported, which is the difference from the
    CWD and DELFIN_* guards in the teardown hook above. Those watch state
    a test may legitimately set; this is state a test has no business
    inheriting at all, and the fixtures beside this one
    (_reset_workspace_trust_caches, _isolate_subagent_state) treat
    process-global state the same way.

    Restored and not cleared: entries belong to whoever recorded them,
    and discarding them would move the surprise to the next reader.
    """
    import importlib

    saved = []
    for module_name, holder, attr in _SHARED_LEDGERS:
        try:
            holder_obj = getattr(importlib.import_module(module_name), holder)
            value = getattr(holder_obj, attr)
        except Exception:
            continue           # not importable here: nothing to isolate
        if not isinstance(value, list):
            continue
        saved.append((value, list(value)))
        value.clear()
    yield
    for value, before in saved:
        value[:] = before


@pytest.fixture(autouse=True)
def _isolate_the_figure_ledger():
    """Each test starts with no office figures and no figure scope.

    `office._LEDGERS` holds the figures office tools returned, per scope,
    and `office._LEDGER_SCOPE` names the scope this thread reads. Both
    span the process. A test that ran a turn leaves its scope set and its
    figures behind, and an engine built later without a turn of its own
    reads them: the ledger is no longer empty, so the money-only reading
    no longer applies and a plain "25 % faster" is flagged as a figure no
    tool produced. Measured on CI shard 1 of 6 (2026-11-29):
    test_the_engine_appends_it_at_its_exit failed behind
    test_agent_software_build_e2e.py and passed alone.

    Taken from ``sys.modules`` and never imported: a test that never
    loaded office cannot have written to its ledger. Restored, not
    discarded, as in `_isolate_shared_ledgers`.
    """
    import sys

    office = sys.modules.get("delfin.agent.office")
    if office is None:
        yield
        return
    with office._LEDGER_LOCK:
        before = dict(office._LEDGERS)
        office._LEDGERS.clear()
    session_before = None
    sessions = getattr(office, "_SESSION_LEDGERS", None)
    if sessions is not None:
        with office._LEDGER_LOCK:
            session_before = dict(sessions)
            sessions.clear()
    scope = office._LEDGER_SCOPE.set("")
    yield
    try:
        office._LEDGER_SCOPE.reset(scope)
    except (ValueError, RuntimeError):
        office._LEDGER_SCOPE.set("")
    with office._LEDGER_LOCK:
        office._LEDGERS.clear()
        office._LEDGERS.update(before)
        if sessions is not None and session_before is not None:
            sessions.clear()
            sessions.update(session_before)


#: The stand-in used when the machine has no xtb. Shipped with the suite,
#: so "universal" does not mean "whoever runs this installs xtb first".
_XTB_STUB_DIR = Path(__file__).resolve().parent / "stubs"


#: Process-wide as well as per test (the fixture below): a worker thread a
#: test started can outlive it, and a per-test monkeypatch is undone at
#: teardown. Measured 2026-10-15, test_gfn_methods_in_the_viewer.py alone
#: with no xtb reachable and the per-test setting only: structure-editor
#: worker threads of one test reached ensure_binary while the next test
#: was in setup, and wrote xtb 6.7.1 into delfin/qm_tools/.mamba_env of the
#: checkout 5 s into the run (test_the_switch_holds_between_tests_as_well).
os.environ["DELFIN_AUTO_INSTALL_QM_TOOLS"] = "0"
# Transient-retry backoff waits minutes in production; tests keep the old count
# and do not sleep (delfin/agent/api_client.py _transient_retry_delay).
os.environ.setdefault("DELFIN_STREAM_RETRY_MAX", "3")
os.environ.setdefault("DELFIN_STREAM_RETRY_DELAY_SCALE", "0")


@pytest.fixture(autouse=True)
def _no_test_installs_a_tool(monkeypatch):
    """DELFIN_AUTO_INSTALL_QM_TOOLS=0 for every test.

    Input: none. Output: ensure_binary (gfn_optimize) and
    qm_health.ensure_tool refuse with "Automatic installation is switched
    off" instead of running install_qm_tools.sh.

    The default is on, and a test that reached optimize_with_gfn with no
    usable xtb started a conda install into the tool root: the checkout's
    delfin/qm_tools on CI, the user's ~/.delfin/qm_tools elsewhere. Every
    later test in the process then resolved that real xtb before the
    stand-in, so tests that read xtb's results passed only after the
    download and failed when run alone or in another CI shard (PR #278).
    A test that needs a real xtb asks for ``real_xtb`` and skips without
    one; tests of the install path delete the variable and replace
    ``install_xtb`` themselves.
    """
    monkeypatch.setenv("DELFIN_AUTO_INSTALL_QM_TOOLS", "0")


@pytest.fixture
def xtb_on_path(monkeypatch):
    """Supply xtb for a test instead of skipping the test.

    The rule this implements is in
    tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py: supply the
    binary, or record its output; skip last. These tests were skipping.

    Measured 2026-10-05 over the 37 files that gate on xtb: 904 tests,
    782 pass with no xtb and 122 skip. With a stub that exists and
    computes nothing, 892 pass -- so 110 of the 122 never used xtb at
    all. They gate on its presence and then exercise a command line, a
    parse, a guard, an error path. Those are DELFIN's logic, and they
    were running on exactly the machines that happen to have a
    quantum-chemistry program installed.

    A real xtb is left alone: when one is on PATH this fixture does
    nothing, so a developer's run still exercises the real thing and the
    stub is only what CI and a bare machine get.

    The five tests that genuinely consume xtb OUTPUT keep their skip. A
    recorded energy replayed back to a test about that energy is not a
    check, and pretending otherwise would be worse than the skip.
    """
    import shutil

    if shutil.which("xtb"):
        yield None                     # the real one: change nothing
        return
    monkeypatch.setenv(
        "PATH", f"{_XTB_STUB_DIR}{os.pathsep}{os.environ.get('PATH', '')}")
    yield _XTB_STUB_DIR / "xtb"


@pytest.fixture
def real_xtb(xtb_on_path):
    """A working xtb, or a named skip -- for a test that checks xtb's RESULTS.

    The stand-in from ``xtb_on_path`` serves tests that only need xtb to be
    there; it computes nothing. A test that reads a geometry, an energy or a
    path out of a real run cannot be served by it. Measured 2026-10-09: the
    nightly slow-tests run on main failed 47 tests in four files with "xtb
    stopped without writing a geometry" -- every one of them had been given
    the stand-in since 9478fc2a, whose measurement covered the fast suite
    only. In CI they now get a real xtb (slow-tests.yml); on a machine with
    none they skip with the reason instead of failing.

    Found the way the code under test finds it (``find_xtb``: PATH, DELFIN's
    tool directories, XTBHOME), and the stand-in is ruled out by its path:
    it answers ``--version`` like the real program, on purpose.
    """
    from delfin.dashboard.gfn_optimize import find_xtb, judge_xtb

    where = find_xtb()
    stub = str(_XTB_STUB_DIR)
    if (not where or str(Path(where).resolve()).startswith(stub)
            or not judge_xtb(where).get("ok")):
        pytest.skip("needs a working xtb: this test checks xtb's results, "
                    "which the test stand-in cannot give")
    return where


@pytest.fixture(autouse=True)
def _a_tab_built_in_a_test_is_closed_after_it():
    """Every Agent tab a test built is closed when the test ends.

    A tab starts a watcher thread and, once an engine is wired, timer
    chains; in a kernel they end at exit. In the suite they never ended:
    8 watcher threads were alive after 37 tests of four files, each
    looping for the rest of the run, and one of them was counted by a
    neighbouring test that patches time.sleep (CI on PR #138). Looked up
    in sys.modules so a test that never builds a tab pays nothing.
    """
    yield
    import sys as _sys
    tab_agent = _sys.modules.get("delfin.dashboard.tab_agent")
    if tab_agent is not None and hasattr(tab_agent, "close_open_tabs"):
        tab_agent.close_open_tabs()


@pytest.fixture(autouse=True)
def _a_pipeline_run_in_a_test_is_taken_down_after_it():
    """What ``delfin.cli.main`` sets up for the process ends with the test.

    A CONTROL run creates the global job manager, which replaces the SIGINT
    and SIGTERM handlers and starts a watchdog thread, and attaches its
    ``delfin_run.log`` to the root logger. In a run they end at exit; in the
    suite they stayed. Measured 2026-12-22: the watchdog left by
    test_a_control_reaches_every_module_it_switches_on.py polled with
    time.sleep, test_a_session_rewinds_to_a_step_with_its_files.py replaces
    time.sleep with a no-op, and the thread then called it about 500,000
    times a second. The rewind file took 252-621 s in CI instead of 32 s,
    and its shard reached the job limit. Looked up in sys.modules so a test
    that never runs a pipeline pays nothing.
    """
    yield
    import logging as _logging
    import sys as _sys
    manager = _sys.modules.get("delfin.workflows.scheduling.manager")
    if manager is not None and manager.GlobalJobManager._instance is not None:
        manager.GlobalJobManager.reset()
    run_logs = _sys.modules.get("delfin.common.logging")
    if run_logs is not None:
        for path, handler in list(run_logs._FILE_HANDLERS.items()):
            _logging.getLogger().removeHandler(handler)
            handler.close()
            del run_logs._FILE_HANDLERS[path]


@pytest.fixture(autouse=True)
def _recalc_wrappers_do_not_outlive_their_test():
    """The ORCA/xTB bindings recalc mode swaps are put back after each test.

    ``cli._enter_recalc_mode`` replaces ``run_orca``, ``XTB`` and their
    siblings in nine modules (``cli_recalc.patch_modules_for_recalc``) for
    the rest of the process: right for a run, a leak in a suite. A test that
    drove ``cli.main --recalc`` left ``orca.run_orca`` as the wrapper, and a
    later test of the real function then measured the wrapper instead
    (test_orca_auto_nmr, red only when a recalc test ran before it in the
    same process). Only modules already imported are snapshotted, so a test
    that never touches them pays nothing.
    """
    import sys as _sys
    names = ("run_orca", "XTB", "XTB_GOAT", "run_crest_workflow",
             "XTB_SOLVATOR")
    mods = ("delfin.orca", "delfin.occupier", "delfin.cli",
            "delfin.xtb_crest", "delfin.guppy_sampling", "delfin.pipeline",
            "delfin.parallel_classic_manually", "delfin.parallel_occupier",
            "delfin.esd_module")
    saved = [(m, n, getattr(m, n)) for m in
             (_sys.modules.get(x) for x in mods) if m is not None
             for n in names if hasattr(m, n)]
    yield
    for mod, name, value in saved:
        setattr(mod, name, value)


@pytest.fixture(autouse=True)
def _reset_workspace_trust_caches():
    """Trust state is process-global: a parsed store and a record of which
    refusals have already been reported. Both would otherwise leak from one
    test's tmp workspace into the next one's assertions."""
    from delfin.agent import workspace_trust as wt
    from delfin.agent import mcp_client as _mcp
    wt.reset_announcements()
    # The MCP pins live in each test's trust store; the answers and the
    # withheld tools of one test are its process state, not the next's.
    _mcp.forget_pin_decisions()
    yield
    wt.reset_announcements()
    _mcp.forget_pin_decisions()


@pytest.fixture(autouse=True)
def _a_test_stops_the_mcp_servers_it_started():
    """MCP registries are cached per workspace for the life of the process
    (``mcp_client._REGISTRIES``), each holding live ``delfin.tools.mcp_server``
    and ``delfin.ops_server`` children. Every test that builds a real client
    in its own tmp workspace added a pair that ran until pytest exited (36 in
    one chunk of the suite, 62 under another long run). Registries created
    during the test are stopped after it; ones that existed before are kept."""
    from delfin.agent import mcp_client as _mcp
    with _mcp._REGISTRY_LOCK:  # read here, not in the product: test-only
        before = frozenset(_mcp._REGISTRIES)
    yield
    _mcp.stop_registries(lambda key: key not in before)


@pytest.fixture(autouse=True)
def _no_host_settings_defaults(monkeypatch):
    """DELFIN_SETTINGS_DEFAULTS unset for every test.

    The Windows launcher's people mode exports it (the account's settings
    file read under the person's own); a suite started from such a shell
    would otherwise load and write every settings test against that file.
    Tests of the layer set their own."""
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)


@pytest.fixture(autouse=True)
def _no_host_managed_policy(monkeypatch):
    """The host's managed policy (/etc/delfin/managed_policy.json, the
    package-side copy, DELFIN_MANAGED_POLICY) is shadowed, not read: a
    policy an administrator installed would otherwise change what every
    gate test decides on that machine and on no other. Tests of the
    policy inject their own path."""
    from delfin.agent import managed_policy as mp
    monkeypatch.setattr(mp, "_PATHS_OVERRIDE", ())
    monkeypatch.delenv(mp.ENV_VAR, raising=False)
    mp.clear_cache()
    yield
    mp.clear_cache()


@pytest.fixture(autouse=True)
def _the_branch_list_does_not_ask_gh(monkeypatch):
    """The dashboard's branch list asks an installed ``gh`` for pull
    requests, which is a network call. A test that builds the dashboard
    must not make it; the tests of that path hand in a stand-in gh."""
    monkeypatch.setenv("DELFIN_BRANCH_LIST_GH", "off")


@pytest.fixture(autouse=True)
def _isolate_subagent_state(tmp_path, monkeypatch):
    from delfin.agent import subagents as sa
    monkeypatch.setattr(sa, "_RUNNING_DIR",
                        tmp_path / "subagent_running")
    monkeypatch.setattr(sa, "_TELEMETRY_PATH",
                        tmp_path / "subagent_telemetry.jsonl")
    monkeypatch.setattr(sa, "_SESSIONS_DIR",
                        tmp_path / "subagent_sessions")
    # Reserving a background id records a report the parent is owed; the
    # engine drains those into the next turn, so a test that spawned one
    # would otherwise announce itself in a real session.
    monkeypatch.setattr(sa, "_PENDING_DIR",
                        tmp_path / "subagent_pending")
    # The preset registry is module state: a test that reloads it under a
    # settings file of its own (packs switched off) left the next test with
    # three fewer specialists, and the tool catalogue pin failed in whichever
    # CI shard ran after it (2026-12-07, bundle O1). Put back what was there.
    before = dict(sa.SUBAGENT_PRESETS)
    yield
    # The catalogue's subagent enum must follow too: a test that put the
    # registry back with a bare clear()/update() left the enum with its
    # fixture preset (two tokens over the schema budget, 2026-12-07).
    if sa.SUBAGENT_PRESETS != before or _subagent_enum() != list(before):
        sa._install_registry(before)


def _subagent_enum() -> list:
    """The ``subagent_type`` enum the tool catalogue offers right now."""
    from delfin.agent.tool_catalog import _DOC_TOOLS_OPENAI
    for tool in _DOC_TOOLS_OPENAI:
        fn = tool.get("function") or {}
        if fn.get("name") == "subagent":
            props = (fn.get("parameters") or {}).get("properties") or {}
            return list((props.get("subagent_type") or {}).get("enum") or [])
    return []


@pytest.fixture(autouse=True)
def _a_test_leaves_no_application_behind():
    """The application registry (``_application._APP_REGISTRY``) is module
    state, and the platform's workflow list is read from it. A test that
    saved or registered an application of its own (``plain-name_1``,
    ``saved_demo_app``, ``rt_app`` ...) left it there for the rest of the
    process, and ``test_every_capability_is_measured`` then counted it as
    a workflow nothing measures, in whichever CI shard ran it later
    (2026-12-26). The built-in applications are registered first, so the
    snapshot holds them; what a test adds is taken out after it, and the
    discovery flag is put back so a user directory read under a test's
    own ``DELFIN_APPLICATIONS_DIR`` is read again later."""
    import delfin.tools.applications  # noqa: F401 -- the built-ins first
    from delfin.tools import _application as _app
    before = dict(_app._APP_REGISTRY)
    discovered = _app._APP_DISCOVERED
    yield
    if _app._APP_REGISTRY != before:
        _app._APP_REGISTRY.clear()
        _app._APP_REGISTRY.update(before)
    _app._APP_DISCOVERED = discovered


@pytest.fixture(autouse=True)
def _isolate_user_wide_memory(tmp_path, monkeypatch):
    """Keep the user-scoped stores out of the real ``~/.delfin``.

    ``tmp_path`` bounds the PROJECT store, because that one is derived from
    the repo root a test passes in. The two USER-scoped stores are not: they
    resolve through ``Path.home()`` and ignore whatever root the test used.

    Both were observed writing into the real home directory during an
    ordinary run. The office registry had collected 178 entries, 176 of them
    reprs of mock objects a test had passed where a path was expected — and
    that registry is one of the carriers of the folder lock, so its contents
    decide which directory counts as an office workspace. The repository
    checkout itself was among them, which made a full-suite run treat DELFIN
    as an office folder and fail one memory test that passed in isolation.

    The redirect steps aside for a test that has pointed ``Path.home`` at a
    directory of its own: those tests were already isolated, by the more
    direct route, and silently overriding them would move the store out from
    under their assertions.
    """
    import pathlib

    from delfin.agent import memory_store as ms
    real_home = pathlib.Path.home()
    home = tmp_path / "user_home_delfin"

    def _redirected(name: str) -> pathlib.Path:
        current = pathlib.Path.home()
        if current != real_home:
            return current / ".delfin" / name
        return home / name

    monkeypatch.setattr(
        ms, "_delfin_global_memory_dir", lambda: _redirected("memory"))
    monkeypatch.setattr(
        ms, "_office_ws_file",
        lambda: _redirected("office_workspaces.json"))
    # The registry caches its parsed contents in a module global, so a stale
    # cache from an earlier test would outlive the redirect.
    monkeypatch.setattr(ms, "_office_ws_cache", None)
    yield
    monkeypatch.setattr(ms, "_office_ws_cache", None)


# Every module-level sink under the user's ~/.delfin that a test can write to.
# These are resolved at IMPORT time, so a test pointing Path.home elsewhere
# never redirected them -- which is why an ordinary run left 203 job records,
# 141 of them naming pytest tmp directories, in the user's real locator index.
#
# The table is the product's, not the suite's: a benchmark attempt redirects
# the same sinks for the same reason (delfin/agent/state_paths.py), and two
# copies of it drifted -- the suite covered the failure log, the bench did
# not, or the other way round. One table, read here.
from delfin.agent.state_paths import (  # noqa: E402
    PROJECT_LEAVES as _PROJECT_LEAF,
    USER_STATE_RESOLVERS as _PRODUCT_RESOLVERS,
    USER_STATE_SINKS as _USER_STATE_SINKS,
)

# The user-wide memory store has its own fixture above (it steps aside for
# a test that moved Path.home itself, and resets the office registry cache
# with it), so the generic redirect leaves that resolver alone.
_USER_STATE_RESOLVERS: tuple[tuple[str, str, str], ...] = tuple(
    entry for entry in _PRODUCT_RESOLVERS
    if entry[1] != "_delfin_global_memory_dir")


@pytest.fixture(scope="session")
def _user_state_targets():
    """The sink table's module NAMES, checked once. A module that cannot be
    imported (an optional dependency is missing) simply drops out.

    Names, not module objects: ``_run_pipeline`` in
    ``test_welle5l_t3b_daqiwaz_pyridine_coverage.py`` deletes every
    ``delfin*`` module from ``sys.modules`` and imports again, so a cached
    module OBJECT is stale from then on -- the redirect went on patching
    objects nobody used any more and the product wrote into the operator's
    real home (measured on this base: 5 audit records from the victim
    file after that helper ran first; 6 including the mcp-shell test,
    none with the victim file alone). Looking the name up
    per test is a ``sys.modules`` dict lookup for a module that is already
    imported; resolving the whole table PER TEST was measured to import 52
    modules each time and break the allowlist tests, so the importability
    check still happens once here.
    """
    import importlib
    out = []
    for mod_name, attr, rel in _USER_STATE_SINKS:
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        if hasattr(mod, attr):
            out.append((mod_name, attr, rel))
    return tuple(out)


# Redirecting these one by one, rather than swapping Path.home for the whole
# suite: that was measured, and it breaks 357 tests that legitimately read the
# real home.
#
# There is no second copy of the table here. A literal one stood at this spot
# and SHADOWED the import above, so the product's table was read and thrown
# away on the next statement -- the two copies happened to agree, so nothing
# failed, and an entry added to the product table would simply not have
# reached the suite. The redirect is asserted from the product table in
# test_a_note_is_not_left_by_a_test.py.


@pytest.fixture(scope="session")
def _user_state_resolvers():
    """The per-call table's module NAMES, for the reason the sink table
    gives: a reimported module makes a cached object stale."""
    import importlib
    out = []
    for mod_name, attr, rel in _USER_STATE_RESOLVERS:
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        if callable(getattr(mod, attr, None)):
            out.append((mod_name, attr, rel))
    return tuple(out)


try:
    from delfin.agent import lifeline as _lifeline
    _REAL_LIFELINE_WATCH = _lifeline.watch
except Exception:                                   # pragma: no cover
    _lifeline = None
    _REAL_LIFELINE_WATCH = None


@pytest.fixture(autouse=True)
def _no_watcher_ends_the_test_run(monkeypatch):
    """``lifeline.watch`` ends the process it runs in -- a dashboard kernel,
    a daemon, a terminal agent -- when its lifeline goes or an emergency
    stop is given. In a test run that process is pytest. A watcher left
    running by one test (building the agent tab, running the chat command)
    ended the whole run the moment a later test gave a stop into its own
    directory: silently, at 29 %, with exit code 0 -- which CI reads as
    green. Nothing is watched here unless a test asks for the real watch
    (``real_lifeline_watch``)."""
    if _lifeline is not None:
        monkeypatch.setattr(_lifeline, "watch", lambda on_gone, **kw: None)


@pytest.fixture(autouse=True)
def _no_session_list_outlives_its_test():
    """A session list (``agent_sessions.create_tab``) starts a refresh loop
    that announces its sessions every few seconds into
    ``session_presence._DIR`` and rewrites ``_OPEN_SESSIONS_PATH`` -- both
    redirected into each test's own home. Left running, the loop of one
    test wrote into the home of every later one. Stopped (and its running
    tick waited for) when the test ends, before the next test's redirect.
    Only if the module was imported: this must not import the dashboard."""
    yield
    import sys
    mod = sys.modules.get("delfin.dashboard.agent_sessions")
    if mod is not None and hasattr(mod, "stop_refresh_loops"):
        mod.stop_refresh_loops()


@pytest.fixture
def real_lifeline_watch(monkeypatch):
    """The real ``lifeline.watch``, for a test that checks the watch itself
    and gives it a callback that cannot end the run."""
    monkeypatch.setattr(_lifeline, "watch", _REAL_LIFELINE_WATCH)
    return _REAL_LIFELINE_WATCH


@pytest.fixture(autouse=True)
def _the_test_run_stays_debuggable(monkeypatch):
    """process_guard makes an agent process non-dumpable and registers it.
    A test building the agent tab or running the chat command would do that
    to pytest itself; the guard's own tests turn it on in a child."""
    monkeypatch.setenv("DELFIN_PROCESS_GUARD", "off")


@pytest.fixture(autouse=True)
def _the_test_run_is_nobody_s_unattended_run(monkeypatch):
    """A test run must not inherit the markers of the process that started it.

    ``swarm/wave.py:_launch`` sets ``DELFIN_SWARM_RUN``/``DELFIN_AGENT_LABEL``
    on a member and ``remote_gate.start_task`` sets ``DELFIN_REMOTE_CLIENT``
    on a door task. Those say "nobody is at this terminal", and
    ``security_posture`` -- correctly -- refuses an unattended start that
    asks for bypassPermissions on a host with no filesystem cage, and counts
    an unattended run's failure to write its audit log.

    Measured: with the whole suite run inside a swarm member, an existing
    test that starts a headless bypass run on a simulated cageless host got
    exit 2 instead of 0. The product was right and the test was reading the
    harness. A test that wants those markers sets them itself; its
    ``setenv`` runs after this fixture's ``delenv`` and wins.
    """
    for var in ("DELFIN_SWARM_RUN", "DELFIN_AGENT_LABEL",
                "DELFIN_REMOTE_CLIENT"):
        monkeypatch.delenv(var, raising=False)


@pytest.fixture(autouse=True)
def _no_test_names_the_live_swarm_slice(monkeypatch):
    """Every test's swarm settings name a slice of its own.

    ``wave._DEFAULTS["slice"]`` is the live swarm's slice, and a test that
    builds its settings from the defaults (``dict(wave._DEFAULTS, ...)``) and
    reaches ``guard.emergency_stop`` ran ``systemctl --user stop`` on it:
    ``tests/_swarm_misuse.Rig`` drove ``swarm wave emergency-stop`` twice and
    stopped every running member on the host (2026-12-27). The refusal in
    ``guard_install._systemctl`` is the second line: it raises on a stop of
    any non-test unit while the suite runs, child processes included."""
    try:
        from delfin.agent.swarm import wave
    except Exception:
        return
    monkeypatch.setitem(wave._DEFAULTS, "slice",
                        "delfin-test-%d.slice" % os.getpid())


@pytest.fixture(autouse=True)
def _emergency_stop_reaches_no_real_process(monkeypatch):
    """The emergency stop ends this user's agent processes on the machine it
    is given from, found by command line and environment. From a test that
    would be the user's real dashboards: nothing may match here unless a
    test names its own marker."""
    try:
        from delfin.agent import stop_all
    except Exception:
        return
    import os
    never = "delfin-test-marker-that-matches-no-process-%d" % os.getpid()
    monkeypatch.setattr(stop_all, "_COMMAND_MARKERS", (never,))
    monkeypatch.setattr(stop_all, "_DASHBOARD_ENV", (never + "=",))
    monkeypatch.setattr(stop_all, "_STARTED_AT", None)
    monkeypatch.setattr(stop_all, "_cache", None)


@pytest.fixture(autouse=True)
def neutral_push_readiness(monkeypatch):
    """The push/pr readiness probe reads the REAL host (git config, PATH,
    network) -- exactly like GitHub CI with no user identity. That must not
    leak into tests: neutralise the gate's row source to [] (nothing
    non-PASS) for every test, so no existing test depends on the machine
    the run happens on. The push/pr gate tests override the same hook with
    exact fake rows via monkeypatch.setattr(api_client, ...)."""
    from delfin.agent import api_client as ac
    monkeypatch.setattr(ac, "_push_readiness_rows", lambda *a, **k: [])


@pytest.fixture(autouse=True)
def _isolate_user_state(tmp_path, monkeypatch, _user_state_targets,
                        _user_state_resolvers):
    """Point every writable user-state sink into the test's own directory.

    The per-project memory store belongs here too, and is the one that was
    least obvious: its path is ``~/.delfin/projects/<slug>/memory``, where
    the slug is derived from the repo root. Passing ``tmp_path`` as the repo
    root therefore did NOT bound it -- it only changed the slug, and every
    test that saved a memory left a directory named after itself in the
    user's real home.

    A test that patches one of these itself still wins: its ``setattr`` runs
    after this fixture's."""
    import pathlib

    real_home = pathlib.Path.home()
    fallback = tmp_path / "user_home"

    def _already_isolated() -> bool:
        """A test that has pointed ``Path.home`` somewhere of its own.

        Those were isolated by the more direct route, many of them assert on
        the resulting path, and some rely on side effects of the original
        resolver (the legacy-store migration). For them the fixture steps
        aside entirely and calls the original.
        """
        return pathlib.Path.home() != real_home

    # Each name is looked up AT PATCH TIME, not cached: a test that
    # reimports delfin mid-session (the cause named in _user_state_targets)
    # swaps the live module object, and patching the old one would leave
    # the product -- and every later test -- writing the real home.
    import importlib

    for mod_name, attr, rel in _user_state_targets:
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        monkeypatch.setattr(mod, attr, fallback / ".delfin" / rel)

    for mod_name, attr, rel in _user_state_resolvers:
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        original = getattr(mod, attr)
        leaf = _PROJECT_LEAF.get(attr)
        if leaf is not None:
            def _resolve(repo_root, _o=original, _leaf=leaf):
                if _already_isolated():
                    return _o(repo_root)
                from delfin.agent.memory_store import _project_slug
                return (fallback / ".delfin" / "projects"
                        / _project_slug(repo_root) / _leaf)
        else:
            def _resolve(_o=original, _rel=rel):
                if _already_isolated():
                    return _o()
                return fallback / ".delfin" / _rel
        monkeypatch.setattr(mod, attr, _resolve)

    # The settings file is ``~/.delfin_settings.json``, beside ``~/.delfin``
    # rather than in it, so neither list above reached it. On 2026-09-15 a
    # run wrote the real file: save_settings merges every missing default
    # into what it writes, and a new default (agent.git_role) appeared in
    # the user's own settings, where it would have refused their pushes.
    # An explicit path, or a test that moved Path.home itself, is left alone.
    from delfin import user_settings as _user_settings
    _original_settings_path = _user_settings.get_settings_path
    # Beside tmp_path, not in it: merely reading settings creates this
    # directory, and tests that list their tmp_path (test_bug_report's
    # report listing) must not find an extra entry there.
    settings_home = tmp_path.parent / f"{tmp_path.name}-settings"

    def _settings_path(base_path=None, _o=_original_settings_path):
        if base_path or _already_isolated():
            return _o(base_path)
        # The real home always exists; save_settings creates no parents.
        settings_home.mkdir(parents=True, exist_ok=True)
        return settings_home / _user_settings.SETTINGS_FILE_NAME

    monkeypatch.setattr(_user_settings, "get_settings_path", _settings_path)
    # The gate reads the same file by its own path (``gate_ratchet.person_file``,
    # not through user_settings), so it is redirected to the same place; a
    # test that moved Path.home runs the gate's own function. Where the swarm
    # package cannot be imported (the container job installs no PyYAML), no
    # test can reach the gate either, so there is nothing to redirect -- the
    # same rule the two loops above apply to every other module.
    try:
        from delfin.agent.swarm import gate_ratchet as _gate_ratchet
    except ImportError:
        _gate_ratchet = None

    if _gate_ratchet is not None:
        def _person_file(_o=_gate_ratchet.person_file):
            return _o() if _already_isolated() else _settings_path()

        monkeypatch.setattr(_gate_ratchet, "person_file", _person_file)

    # The approval-code directory: beside tmp_path, as ~/.delfin lies
    # beside a workspace in real use, not in it (the generic redirect above
    # puts it under tmp_path, and a Landlock cage keeps no hide inside a
    # write root). A test that moved Path.home gets that home's.
    # tests/test_a_hidden_code_dir_keeps_its_root_writable.py puts it
    # inside a workspace on purpose.
    from delfin.agent import approval_code as _approval_code
    codes_home = tmp_path.parent / f"{tmp_path.name}-approval-codes"

    def _codes_dir():
        if _already_isolated():
            return pathlib.Path.home() / ".delfin" / "approval_codes"
        return codes_home

    monkeypatch.setattr(_approval_code, "codes_dir", _codes_dir)

    # The account key store, beside tmp_path for the same reason. Unlike
    # the code directory its Landlock hide is kept inside a write root
    # (api_client._landlock_hide_paths), which costs that root the right
    # to create files at its top: with the store under tmp_path, every
    # test whose workspace is tmp_path could no longer create a file
    # there on a host without bubblewrap (the CI runners).
    from delfin.agent import trust_store as _trust_store
    store_home = tmp_path.parent / f"{tmp_path.name}-trust-store"

    def _store_dir():
        if _already_isolated():
            return pathlib.Path.home() / ".delfin" / "trust_store"
        return store_home

    monkeypatch.setattr(_trust_store, "store_dir", _store_dir)


@pytest.fixture(autouse=True)
def _the_host_qm_tools_root_stays_out_of_the_test(request, tmp_path, monkeypatch):
    """Point DELFIN's user QM tool root at the test's own directory.

    ``qm_runtime.get_user_qm_tools_root()`` answers ``~/.delfin/qm_tools``
    -- the copy the dashboard's install buttons write into -- and the
    resolver asks it on every lookup: ``get_qm_tools_root`` prefers it as
    soon as its ``bin`` holds anything (qm_runtime.py:179), and
    ``iter_qm_tools_bin_dirs`` searches it for every tool
    (qm_runtime.py:196). Measured 2026-12-12 on ``0b423a7f`` with a
    probe plugin over the 37 suites that consume tool resolution: 1054
    tests asked the getter and 42 of them were handed the host's real
    home path -- on a machine whose user had installed xtb there those
    tests resolved that binary, on CI and a bare checkout they resolved
    the PATH copy, and both runs were green without either saying which
    tool it had measured. The general ``_isolate_user_state`` redirect
    above covers the writable ``~/.delfin`` sinks; the tool root is read
    during resolution, not written, and is not in that table.

    Input: none (autouse). Output: inside the test,
    ``get_user_qm_tools_root()`` answers ``<tmp_path>/qm_tools_root``,
    which does not exist unless the test creates it -- so
    ``get_qm_tools_root()`` falls back to the packaged copy, the same
    answer on every host. ``runtime_setup.get_user_qm_tools_dir()``, the
    second spelling of the same path, answers the same directory: it is
    what ``stage_packaged_qm_tools()`` calls (runtime_setup.py:1193), so
    the Prepare button's copy now lands in the test's own root. The
    settings tab's ``Installs into ...`` line is NOT redirected and still
    shows the host's path: ``tab_settings`` imports the getter by name
    (tab_settings.py:26), so patching ``runtime_setup`` does not reach it.
    That is display only, and no test asserts on it. A test that needs tools asks for
    the named ``qm_tools_root`` fixture (its ``bin/`` ready for stubs); a
    test that genuinely wants the host's copy says so with
    ``@pytest.mark.real_qm_tools_root``. A test that moves
    ``Path.home()`` itself keeps its own home (the same step-aside as
    ``_isolate_user_state``), and a test that patches either getter or
    sets ``DELFIN_QM_TOOLS_ROOT`` itself still wins -- its patch lands
    after this fixture's.

    The two root variables are removed from the environment for every
    test: the installer's ``delfin_env.sh`` exports
    ``DELFIN_QM_TOOLS_ROOT`` into every login shell on a workstation that
    installed tools, and a suite started from such a shell would hand it
    to every test -- the same shape of host leak the session-level
    marker purge in ``pytest_configure`` removes.

    The resolver cache is cleared around the test: it keys on the
    environment (``_resolver_env_key``), and a per-test root changes the
    lookup inputs without changing any environment variable -- the case
    ``clear_resolver_cache``'s own docstring names.
    """
    import pathlib

    # Fail CLOSED: an isolation guard that silently steps aside when it
    # cannot run is the failure, not the fallback. The import below is of
    # the suite's own product; if it breaks, the run is already broken and
    # every test would otherwise be handed the host's tool root unannounced.
    from delfin import qm_runtime
    from delfin import runtime_setup

    # Before the marker, not after: an exported DELFIN_QM_TOOLS_ROOT is
    # read FIRST by get_qm_tools_root(), ahead of Path.home(), so a marked
    # test that kept it would answer neither the host's home nor the temp
    # root -- it would answer the shell that started the suite. Found by a
    # real run on this branch, not by the suite, which is green either way
    # unless the shell exports the variable.
    monkeypatch.delenv("DELFIN_QM_TOOLS_ROOT", raising=False)
    monkeypatch.delenv("DELFIN_QM_ROOT", raising=False)

    if request.node.get_closest_marker("real_qm_tools_root"):
        yield None
        return

    real_home = pathlib.Path.home()
    test_root = tmp_path / "qm_tools_root"
    original = qm_runtime.get_user_qm_tools_root
    # The same formula exists a second time, in the installer route:
    # runtime_setup.get_user_qm_tools_dir() (runtime_setup.py:500) is what
    # stage_packaged_qm_tools() calls (runtime_setup.py:1193), which the
    # Prepare button reaches (tab_settings.py:2170). Redirecting only the
    # resolver left that spelling pointing at the user's real copy. The
    # settings tab's "Installs into ..." line (tab_settings.py:4345) reads
    # its own by-name import (tab_settings.py:26) and is NOT redirected;
    # it is a display string no test asserts on.
    original_dir = runtime_setup.get_user_qm_tools_dir

    def _user_root(_o=original):
        # A test that moved Path.home asked for a home of its own; that
        # home's qm_tools is what it means, so the original resolver wins.
        if pathlib.Path.home() != real_home:
            return _o()
        return test_root

    def _user_dir(target_dir=None, _o=original_dir):
        # An explicit target still wins -- the installer tests all pass
        # one, and they must keep landing where they say they do.
        if target_dir or pathlib.Path.home() != real_home:
            return _o(target_dir)
        return test_root

    monkeypatch.setattr(qm_runtime, "get_user_qm_tools_root", _user_root)
    monkeypatch.setattr(runtime_setup, "get_user_qm_tools_dir", _user_dir)
    qm_runtime.clear_resolver_cache()
    yield test_root
    qm_runtime.clear_resolver_cache()


@pytest.fixture
def qm_tools_root(tmp_path, _the_host_qm_tools_root_stays_out_of_the_test):
    """The test's own QM tool root, ``bin/`` created, for stub binaries.

    The resolver searches this directory before PATH for every tool it
    prefers from qm_tools (xtb, crest, ...), so a stub placed here is
    what ``resolve_tool`` finds, whatever the host has installed.
    """
    root = tmp_path / "qm_tools_root"
    (root / "bin").mkdir(parents=True, exist_ok=True)
    return root


# ---------------------------------------------------------------------------
# The sandbox-escape gate
# ---------------------------------------------------------------------------
# The only tests that put a real command inside a real sandbox and check
# that it cannot get out were ``skipif``-gated on a functional bwrap. CI
# runs on a plain ubuntu runner with no bubblewrap installed and no apt
# step to add it, so the gate evaporates exactly where nobody is
# watching: the tests report as skipped, the run is green, and no
# assertion about confinement has been made in months. Everything else in
# those files inspects an argv LIST -- it asserts what the wrap would be
# asked to do, never that anything was confined.
#
# Skipping is still right on a developer laptop without bwrap. It is not
# right on a machine that is supposed to have it. ``DELFIN_EXPECT_ISOLATION=1``
# is the difference: with it set, an unusable sandbox FAILS instead of
# skipping, so an environment that loses bubblewrap says so.
_ISOLATION_EXPECTED_ENV = "DELFIN_EXPECT_ISOLATION"


def isolation_is_expected() -> bool:
    """Whether this environment promises a working sandbox."""
    import os
    return str(os.environ.get(_ISOLATION_EXPECTED_ENV, "")).strip().lower() in (
        "1", "true", "yes")


#: Where a directory OUTSIDE /tmp may live, in the order a real lockbox
#: does: the system temporary root for long-lived files, then the user's own
#: home. ``tempfile.gettempdir()`` is deliberately not a candidate -- on most
#: systems it IS /tmp, which the caller must not get.
_OUTSIDE_TMP_CANDIDATES = (
    Path("/var/tmp"),
    Path.home(),
)


def outside_tmp() -> "Path | None":
    """A writable directory that is not under /tmp, or None.

    Input: nothing. Output: a ``Path`` the caller may create files under, or
    None where this host offers none. Semantics: each candidate is checked
    by CREATING a directory in it and removing it again -- the create is the
    measurement -- and a candidate that resolves into /tmp is rejected
    whatever its name, because a cage mounts a fresh tmpfs there and a
    lockbox beneath it would be invisible for the wrong reason.

    Rejected: ``os.access(path, os.W_OK)`` alone, which the sibling fixture
    in ``test_a_caged_command_runs_without_asking.py`` uses. It answers the
    permission bit, not whether the mount accepts writes: a path whose MODE
    looks writable on a read-only mount answers True, and the fixture then
    failed in setup with ``OSError: [Errno 30]`` instead of saying what it
    needed.
    """
    import tempfile as _tempfile
    for base in _OUTSIDE_TMP_CANDIDATES:
        try:
            if not base.is_dir():
                continue
            if str(base.resolve()).startswith(("/tmp/", "/private/tmp/")):
                continue
            made = _tempfile.mkdtemp(prefix="dx-outside-", dir=str(base))
        except OSError:
            continue
        try:
            if not str(Path(made).resolve()).startswith(
                    ("/tmp/", "/private/tmp/")):
                return base
        finally:
            try:
                Path(made).rmdir()
            except OSError:
                pass
    return None


def sandbox_is_functional() -> bool:
    """Whether the wrap these tests drive a command through can run here.

    Production's own probe first, not a second one: a private copy in the
    test file probed the MINIMAL wrap (``bwrap --ro-bind / / true``) while
    the real wrap also asks for ``--dev /dev --proc /proc --tmpfs /tmp``. On
    a host where the minimal probe passes and the full one does not, the
    gate opened for a wrap that cannot be built.

    ``_bwrap_functional`` is necessary and not sufficient, measured
    2026-11-20: on a workstation that is already inside a seccomp filter,
    bwrap builds its cage (so ``_bwrap_functional`` is True) and the caged
    command still cannot run, because the layers that hold its network both
    fail there -- a listener filter gets EBUSY
    (``SECCOMP_SET_MODE_FILTER | NEW_LISTENER``), and
    ``bwrap --unshare-net`` dies on ``loopback: Failed RTM_NEWADDR:
    Permission denied``. Eleven tests in the two caged-command files then
    failed on "refused: sandbox could not be applied" while passing on CI,
    where the runner is not filtered.

    So the question is asked where the tests put it: a command is driven
    through the product's own executor, in the mode these tests use, and
    the answer is whether it came back refused BY THE CAGE. Asking the
    product rather than re-deriving its decision means a new layer that
    cannot run here skips these tests with a reason instead of failing
    them.
    """
    try:
        from delfin.agent.shell_sandbox import _bwrap_functional
        if not bool(_bwrap_functional()):
            return False
    except Exception:
        return False
    return _a_caged_command_can_run()


def _probe_user_state():
    """A throwaway user state for a probe that runs OUTSIDE any test.

    ``sandbox_is_functional`` answers a decorator and
    ``sandbox_refusal_reason`` a ``skipif``, both evaluated when a test
    module is IMPORTED -- during collection, before the autouse
    ``_isolate_user_state`` fixture exists. Driving the product's executor
    there recorded the probe call into the operator's real
    ``~/.delfin/audit.log``: measured on this base, one collection of two
    such modules left a 3936-byte audit log plus its lock, ``.head`` and
    two ``trust_store`` files in the home.

    The redirect is the product's own, not a second one:
    ``state_paths.RedirectedUserState`` over the same sink table the
    fixture and the benchmark runner read. Nothing on disk is touched; the
    probe's ANSWER cannot change -- same command, same executor, same
    stderr -- only where its record lands.
    """
    import contextlib
    import tempfile
    from delfin.agent.state_paths import RedirectedUserState

    @contextlib.contextmanager
    def _redirected():
        with tempfile.TemporaryDirectory(prefix="dx-probe-home-") as home:
            with RedirectedUserState(home):
                yield

    return _redirected()


def _drive_a_probe_command() -> "str | None":
    """Run ``bash true`` through the product's executor; return its stderr,
    or ``None`` when the probe itself could not run.

    ``None`` is a different answer from a refusal BY THE CAGE, and the two
    callers keep them apart (one skips with a reason, one reports the
    refusing layer). Inside ``_probe_user_state``, so the audit record of
    the probe call lands in a directory this measurement throws away.
    """
    import json
    import tempfile
    try:
        from delfin.agent.api_client import KitToolPermissions, _doc_executor
        with tempfile.TemporaryDirectory(prefix="dx-probe-") as tmp:
            with _probe_user_state():
                perms = KitToolPermissions(mode="default", workspace=tmp)
                out = json.loads(_doc_executor.execute(
                    "bash", {"command": "true", "description": "probe"},
                    perms))
    except Exception:
        return None
    return str(out.get("stderr", ""))


def _a_caged_command_can_run() -> bool:
    """Drive ``true`` through the executor; False when the cage refused it.

    The refusal is the product's own wording ("refused: sandbox could not
    be applied"), which is what the caged tests would otherwise fail on.
    A host where the command runs, prints, and is not refused is functional
    whether or not a cage was involved: those are the tests' own
    preconditions, and they assert the confinement separately.
    """
    stderr = _drive_a_probe_command()
    if stderr is None:
        return False
    return "refused: sandbox could not be applied" not in stderr


def requires_a_working_sandbox(fn):
    """Skip without a usable sandbox -- unless one was promised."""
    import functools

    if sandbox_is_functional():
        return fn
    if isolation_is_expected():
        @functools.wraps(fn)
        def _fail(*args, **kwargs):
            pytest.fail(
                f"{_ISOLATION_EXPECTED_ENV} is set, so this environment "
                "promises a working sandbox, but a caged command was "
                f"refused here: {sandbox_refusal_reason()}. Confinement is "
                "NOT being tested here."
            )
        return _fail
    return pytest.mark.skip(
        reason=(f"a caged command is refused here ({sandbox_refusal_reason()}); "
                f"set {_ISOLATION_EXPECTED_ENV}=1 to make this a failure")
    )(fn)


def requires_a_cage_layer(available: bool, layer: str):
    """``requires_a_working_sandbox`` for a claim about ONE layer.

    A test whose claim is about Landlock alone (bubblewrap reported
    non-functional on purpose) cannot use the whole-sandbox probe: that
    asks whether bubblewrap runs. *available* is the layer's own probe,
    evaluated by the caller; *layer* names it in the message. Without the
    layer the test skips -- unless the environment promised a cage
    (``DELFIN_EXPECT_ISOLATION``), where it fails, as the whole-sandbox
    decorator does, instead of turning into a skip under a green check.
    """
    import functools

    def mark(fn):
        if available:
            return fn
        if isolation_is_expected():
            @functools.wraps(fn)
            def _fail(*args, **kwargs):
                pytest.fail(
                    f"{_ISOLATION_EXPECTED_ENV} is set, so this environment "
                    f"promises a working cage, but {layer} is not functional "
                    "here. This claim is NOT being tested here.")
            return _fail
        return pytest.mark.skip(
            reason=(f"{layer} is not functional here; set "
                    f"{_ISOLATION_EXPECTED_ENV}=1 to make this a failure"))(fn)
    return mark


def the_filesystem_is_walled(argv) -> bool:
    """Whether this argv confines the command's filesystem to its grants.

    Not the same question as "does the word bwrap appear", nor as "does
    ``--ro-bind`` appear". bwrap builds two different things: the WALL
    (``--ro-bind / /`` plus the workspace bound writable) and the process
    CAGE (``--dev-bind / /``, which unshares the pid namespace and masks
    the session doors, a door that is a file with ``--ro-bind /dev/null
    <file>``, and leaves the filesystem as it is). ``agent.bash_isolation``
    switches the first, DELFIN_PROCESS_CAGE the second. The Landlock
    wrapper walls with ``--fs <n>``; ``--fs 0`` is no wall.
    """
    parts = [str(p) for p in argv]
    if any(parts[i:i + 3] == ["--ro-bind", "/", "/"] for i in range(len(parts))):
        return True
    if "--fs" in parts:
        i = parts.index("--fs")
        return i + 1 < len(parts) and parts[i + 1] != "0"
    return False


def sandbox_refusal_reason() -> str:
    """Why :func:`sandbox_is_functional` said no, in the product's words.

    Names the layer that actually refused, so the skip line is read for what
    it is. On the workstation measured 2026-11-20 bwrap itself was fine and
    the network layers were not (a listener seccomp filter got EBUSY, and
    ``bwrap --unshare-net`` could not bring its loopback up), so a fixed
    "no functional bwrap" message sent the reader after the wrong thing.
    """
    try:
        from delfin.agent.shell_sandbox import _bwrap_functional
        if not bool(_bwrap_functional()):
            return "bwrap cannot build the wrap the agent uses"
    except Exception as exc:                          # noqa: BLE001 - report it
        return f"the probe could not run ({exc})"
    stderr = _drive_a_probe_command()
    if stderr is None:
        return "the probe could not run"
    if "refused: sandbox could not be applied" in stderr:
        first = stderr.strip().splitlines()[0] if stderr.strip() else ""
        return first.replace("refused: sandbox could not be applied ", "")[:200]
    return "the probe command did not run"


# ---------------------------------------------------------------------------
# No external agent CLI, no remote model endpoint
# ---------------------------------------------------------------------------
# On 2026-11-03 a dashboard agent-tab test found an external agent CLI on
# PATH, listed that provider first, and sent 13 prompts to it; the CLI
# then ran commands in the pytest temp folders. The mechanism (discovery,
# spawn and connect tripwires, the session environment strip) lives in
# tests/external_agent_guard.py and is installed in pytest_configure; this
# fixture turns what it recorded during a test into that test's failure.
import external_agent_guard as _external_agent_guard  # noqa: E402


#: (next test's nodeid, refusal) recorded while no test ran.
_AGENT_TRIPS_OUTSIDE_TESTS: list = []


@pytest.fixture()
def fake_agent_cli(tmp_path_factory, monkeypatch):
    """Stub ``claude``/``codex`` first on PATH; returns the stub directory.

    Each stub appends ``"$0 $*"`` to ``<dir>/calls.log`` and exits 0. The
    real binaries and non-loopback connections remain refused."""
    stub = _external_agent_guard.make_stub_dir(
        str(tmp_path_factory.mktemp("fake-agent-cli")))
    monkeypatch.setenv("PATH", stub + os.pathsep + os.environ.get("PATH", ""))
    return Path(stub)


@pytest.fixture(autouse=True)
def _no_external_agent_is_reached(request):
    """Fail the test that resolved or spawned a host agent CLI, or opened a
    non-loopback connection; the refusal itself raised in place already."""
    # Recorded while no test ran: a module-level probe at collection (a
    # "is the network reachable?" skipif, which the guard answers "no") or
    # a thread an earlier test left running. Not this test's doing, so it
    # is named in the terminal summary instead of failing this test.
    _AGENT_TRIPS_OUTSIDE_TESTS.extend(
        (request.node.nodeid, t) for t in _external_agent_guard.take_trips())
    if request.node.get_closest_marker(_external_agent_guard.MARKER):
        request.getfixturevalue("fake_agent_cli")
    yield
    trips = _external_agent_guard.take_trips()
    if trips:
        pytest.fail(
            "external agent tripwire: this test tried to reach an external "
            "agent CLI or a remote endpoint (use a fake, or "
            "@pytest.mark.fake_agent_cli for a stub CLI):\n  "
            + "\n  ".join(trips[:20]), pytrace=False)


# ---------------------------------------------------------------------------
# No test installs a package into a real environment
# ---------------------------------------------------------------------------
# Finding A2-F01 (2026-12-23): one defect in installer.switch_env made a
# test run the real AI-tools installer, which pip-installed 108 packages
# into the shared environment running the suite; two of them shipped a
# top-level ``tests`` package and broke collection for every session on
# that environment. The mechanism (spawn refusal, offline package
# managers for every child, the site-packages comparison) lives in
# tests/hermetic_install_guard.py and is installed in pytest_configure;
# this fixture turns what it recorded during a test into that test's
# failure.
import hermetic_install_guard as _hermetic_install_guard  # noqa: E402


@pytest.fixture(autouse=True)
def _no_test_installs_into_a_real_environment():
    """Fail the test that started a package install outside tmp, or that
    changed the suite interpreter's site-packages or conda-meta."""
    _hermetic_install_guard.take_trips()
    _hermetic_install_guard.changes()
    yield
    _hermetic_install_guard.end_of_test()
    trips = _hermetic_install_guard.take_trips()
    changed = _hermetic_install_guard.changes()
    if trips or changed:
        pytest.fail(
            "hermetic install guard: this test tried to install into a real "
            "environment (use a stand-in installer, or a target under "
            "tmp_path):\n  " + "\n  ".join(
                trips[:20] + [f"the suite interpreter's environment changed "
                              f"during this test: {c}" for c in changed]),
            pytrace=False)


@pytest.fixture(autouse=True)
def _model_lists_are_offline(monkeypatch):
    """A provider's model list on a non-loopback host answers as an
    unreachable host would: ``urllib.request.urlopen`` of a URL whose path
    ends in ``/models``, ``/api/tags`` or ``/api/show`` raises URLError.

    Measured 2026-11-03: building the dashboard agent tab with a test key
    (tab_agent ``_fetch_models``), engine construction and the KIT fallback
    model (model_capabilities ``resolve``/``kit_models_served``) connected
    to ki-toolbox.scc.kit.edu:443 from 26 test files on every run. A list
    is a read, never a prompt, so it is answered here instead of failing
    those tests; any other non-loopback request (a prompt, a classifier
    call) still meets the tripwire. A loopback server (a local Ollama
    stand-in) is still asked, and a test that patches urlopen itself wins."""
    import urllib.error
    import urllib.parse
    import urllib.request

    original = urllib.request.urlopen

    def _urlopen(url, *a, **k):
        full = getattr(url, "full_url", url)
        parts = urllib.parse.urlsplit(str(full))
        path = parts.path.rstrip("/")
        if (path.endswith(("/models", "/api/tags", "/api/show"))
                and not _external_agent_guard._is_loopback(parts.hostname or "")):
            raise urllib.error.URLError(
                "model list offline in the test suite (conftest)")
        return original(url, *a, **k)

    monkeypatch.setattr(urllib.request, "urlopen", _urlopen)
    # The credentialed send opens through an opener of its own, which no
    # process-wide patch reaches (RT-47). In the suite it opens through
    # ``urllib.request.urlopen`` as looked up at call time, so this guard and
    # a test's own urlopen stand-in still answer; RT-47 restores the opener.
    from delfin.agent import credentialed_http

    class _SuiteOpener:
        @staticmethod
        def open(req, timeout=None):
            return urllib.request.urlopen(req, timeout=timeout)
    monkeypatch.setattr(credentialed_http, "_guarded_opener", _SuiteOpener)
    yield


# Secret API keys delfin resolves, each from the env OR ~/.delfin/credentials.json.
_SECRET_KEY_VARS = ("KIT_TOOLBOX_API_KEY", "OPENAI_API_KEY", "ANTHROPIC_API_KEY")


@pytest.fixture(autouse=True)
def _ci_parity_no_secrets(tmp_path, monkeypatch):
    """Make the local test environment match CI's: NO API key reachable from
    either the environment or the ``~/.delfin/credentials.json`` store.

    CI runs key-free and fully mocked (see ``.github/workflows/ci.yml`` —
    "no secrets are required"). A test that quietly relies on an ambient key
    therefore passes on a developer box that has one, but fails in CI — the
    exact "lokal grün, CI rot" trap. Stripping the keys here surfaces that
    whole class of failure on the developer's own machine, before the push.

    A test that genuinely needs a key still sets it itself (this autouse
    fixture runs first; the test's own ``monkeypatch.setenv`` then wins).
    """
    for var in _SECRET_KEY_VARS:
        monkeypatch.delenv(var, raising=False)
    try:
        from delfin.agent import credentials as _cred
        monkeypatch.setattr(_cred, "_DEFAULT_PATH",
                            tmp_path / "no_credentials.json")
        # The OS keyring is the user's, on a desktop host reachable from
        # this process: no test reads or writes it. Tests of the keyring
        # path install a fake backend behind the real factory themselves.
        if hasattr(_cred, "_disabled_keyring_factory"):
            monkeypatch.setattr(_cred, "_keyring_factory",
                                _cred._disabled_keyring_factory)
            _cred.reset_keyring_state()
    except Exception:
        pass
    yield
    try:
        from delfin.agent import credentials as _cred
        if hasattr(_cred, "reset_keyring_state"):
            _cred.reset_keyring_state()
    except Exception:
        pass


# ---------------------------------------------------------------------------
# CI tiering (2026-06-27). The fast gate (`pytest -m "not slow"`) is the merge
# check and must stay ~minutes. Two kinds of test are auto-marked `slow` and
# moved to the non-blocking slow-tests workflow (.github/workflows/slow-tests.yml):
#   (a) heavy MANTA build/integration tests (construct full complexes; the
#       slowest single test is ~130s — together they push the suite >60 min),
#   (b) ORDER-DEPENDENT tests that only pass in the full serial context (they
#       rely on module-level state another test sets up — sys.modules-driven
#       scans, runtime-mutated registries); in any subset they false-fail.
# Real fix for (b) = test isolation (tracked debt); until then they run in the
# (non-blocking) slow job so they neither block nor false-fail the gate.
# Add new build-heavy / order-dependent test files to this set.
# ---------------------------------------------------------------------------
_SLOW_TEST_FILES = frozenset({
    # (a) build/integration
    "test_all_features_contracts.py", "test_classify_and_router.py",
    "test_crest_censo.py", "test_decompose_kekulize_split.py",
    "test_embed_determinism.py", "test_equatorial_square_kappa4.py",
    "test_eta_ring_hydrogens.py", "test_fffree_backbone_reembed.py",
    "test_fffree_chelate_backbone.py", "test_fffree_conformer_complete.py",
    "test_fffree_conformer_coverage.py", "test_fffree_conformer_seating.py",
    "test_fffree_diatomic_orient.py", "test_fffree_hapto_recall.py",
    "test_fffree_interlig_vdw_gate.py", "test_fffree_joint_declash.py",
    "test_fffree_metalloid_donor.py", "test_fffree_nhc_carbene.py",
    "test_highcn_coverage.py", "test_isomer_benchmark.py",
    "test_isomer_enum_determinism.py", "test_ligand_rigid_seating.py",
    "test_metal_isomer_determinism.py", "test_multihapto_patches.py",
    "test_multi_sigma_path_v2.py", "test_platform.py",
    "test_ring_bounds_embed.py", "test_smiles_converter_regressions.py",
    # test_tool_contracts.py is deliberately absent: its 32 contract
    # consistency guards finish in ~1.2 s and pass in any subset, so it is
    # a fast-gate file, not a slow-bucket one. The 2026-06-27 tiering sweep
    # (7174b3e0a) put it here as part of a "heavy" bulk, which left all 32
    # tests outside the merge gate and kept a red contract invisible.
    "test_uff_soft_determinism.py",
    # test_user_smiles_suite.py is deliberately absent: it marks itself per
    # ENTRY instead. Twelve SMILES sat behind one file-level mark, and the
    # spread between them is 1.2 s to 702 s — so the whole SMILES contract
    # waited for a nightly run because one case in it takes twelve minutes.
    # The five cheap entries now run on every push; see _BUILD_SECONDS there.
    "test_welle5l_t3b_daqiwaz_pyridine_coverage.py",
    # (b) order-dependent (pass only in the full serial context)
    "test_no_regression_undefined_names.py", "test_post_optimizer.py",
    "test_theorem_d_asymmetric.py",
})


_HYPOTHESIS_STORE: dict[str, str | None] = {}


def _hypothesis_store_outside_the_checkout() -> None:
    """Point hypothesis's storage at a directory of this session.

    hypothesis writes ``<cwd>/.hypothesis`` (the unicode table it caches
    for text strategies, the constants it collects from the code under
    test) even with ``database=None``: one run of the parser property
    tests from the checkout root left ``.hypothesis/`` beside
    pyproject.toml. The variable reaches every process a test starts; the
    directory is created only when hypothesis writes, and removed at the
    end of the session.

    Rejected: a ``settings`` profile -- it sets the example database, not
    the storage directory the unicode table and constants go to.
    """
    import os
    import tempfile
    where = os.path.join(tempfile.gettempdir(), f"delfin-hypothesis-{os.getpid()}")
    _HYPOTHESIS_STORE["dir"] = where
    _HYPOTHESIS_STORE["was"] = os.environ.get("HYPOTHESIS_STORAGE_DIRECTORY")
    os.environ["HYPOTHESIS_STORAGE_DIRECTORY"] = where
    try:  # already imported by its pytest plugin; the location is read once
        from hypothesis.configuration import set_hypothesis_home_dir
    except ImportError:
        return
    set_hypothesis_home_dir(where)


def _hypothesis_store_removed() -> None:
    import os
    import shutil
    where = _HYPOTHESIS_STORE.pop("dir", None)
    was = _HYPOTHESIS_STORE.pop("was", None)
    if was is None:
        os.environ.pop("HYPOTHESIS_STORAGE_DIRECTORY", None)
    else:
        os.environ["HYPOTHESIS_STORAGE_DIRECTORY"] = was
    if where:
        shutil.rmtree(where, ignore_errors=True)


def pytest_configure(config):
    import _person_side
    _person_side.install(config)
    # On a shared cluster login node only a small run (account suspension
    # 2026-11-10, issue #640; proportional since 16.12.): named test files,
    # at most hpc_guard.LOGIN_TEST_FILES, no parallel workers, the slow
    # tests left out unless -m says otherwise, one thread, lowest priority,
    # a time cap and the load watcher. The whole suite runs on a compute
    # node: `delfin-agent test-on-slurm`.
    from delfin import hpc_guard
    if hpc_guard.on_login_node():
        # numprocesses: a -n from PYTEST_ADDOPTS is not in the invocation args.
        why = hpc_guard.login_test_refusal(
            config.invocation_params.args,
            getattr(config.option, "numprocesses", None))
        if why:
            pytest.exit(why, returncode=2)
        if not config.option.markexpr:
            config.option.markexpr = "not slow"
        hpc_guard.keep_a_test_run_small()
    config.addinivalue_line(
        "markers",
        "slow: heavy or order-dependent test, excluded from the fast CI gate",
    )
    config.addinivalue_line(
        "markers",
        "private_fixtures: needs the private store of real ORCA output "
        "(DELFIN_PRIVATE_FIXTURES); select locally with "
        "`pytest -m private_fixtures`, excluded in CI by SKIP behaviour",
    )
    config.addinivalue_line(
        "markers",
        "fake_agent_cli: discovery of an external agent CLI by name finds a "
        "stub (argv logged to <stub dir>/calls.log, exit 0); the real binaries "
        "and non-loopback connections stay refused (tests/external_agent_guard.py)",
    )
    config.addinivalue_line(
        "markers",
        "person_side: a child of this test acts as the person; skipped where "
        "an agent's shell started the suite, a failure if that happens in CI "
        "(the hook and the count: tests/TAXONOMY.md)",
    )
    config.addinivalue_line(
        "markers",
        "real_qm_tools_root: keep the host's ~/.delfin/qm_tools as the user "
        "QM tool root for this test, instead of the per-test directory the "
        "autouse fixture _the_host_qm_tools_root_stays_out_of_the_test "
        "points it at. For the few tests that must see the host's copy; "
        "they may not ASSERT host state, only tolerate it.",
    )
    import os
    for name in _LIFELINE_NAMES:
        if name in os.environ:
            _LIFELINE_SAVED[name] = os.environ.pop(name)
    # The suite measures the code, not the shell it was started from: a
    # DELFIN agent session exports its marker to everything it starts, so a
    # suite run from one would ask "am I inside an agent session" everywhere
    # the product asks it. Measured 2026-11-20 on a workstation whose shell
    # carried DELFIN_AGENT_SESSION=985466 and DELFIN_SESSION_SCRATCH, on the
    # commit CI runs green: test_zz_u12_second_opinion failed on the
    # classifier switch (a nested agent ignores DELFIN_CLASSIFIER=off by
    # design), test_knowledge_agent_surface failed on sharing ("this runs
    # inside an agent session"), and test_sx2_session_scratch_export failed
    # on an exported scratch directory -- all three passing under `env -u`.
    # Removed for the session and handed back in pytest_unconfigure, like
    # the lifeline variables above -- not per test, because a test may call
    # monkeypatch.undo() (the classifier test does), which would put the
    # host's copy back mid-test. The tests that measure what happens INSIDE
    # an agent session set the marker themselves and are unaffected.
    for name in _CAGE_SESSION_VARS:
        if name in os.environ:
            _LIFELINE_SAVED[name] = os.environ.pop(name)
    # The marker also stays in this process's START environment (and its
    # parent shell's), which approval_guard.started_by_an_agent reads: the
    # suite process is exempted by pid, in memory; its children are not
    # (tests/_person_side.py skips the tests whose child acts as the person).
    from delfin.agent import approval_guard as _approval_guard
    _approval_guard._SUITE_PID = os.getpid()
    # A dashboard built by a test (a voila server, a create_tab without a
    # stand-in build) keeps its sessions in its kernel: it must never reach
    # the user's agent service, nor start one under /tmp. The tests of the
    # service-backed dashboard give it a private service explicitly.
    if "DELFIN_DASHBOARD_SESSIONS" in os.environ:
        _LIFELINE_SAVED["DELFIN_DASHBOARD_SESSIONS"] = os.environ["DELFIN_DASHBOARD_SESSIONS"]
    os.environ["DELFIN_DASHBOARD_SESSIONS"] = "kernel"
    # A launcher a test drives stays in the foreground, also in a run with
    # -s from a terminal (stdin is then a terminal, and delfin-voila typed
    # at one starts its server detached). The tests of the detached start
    # remove this themselves.
    if "DELFIN_VOILA_FOREGROUND" in os.environ:
        _LIFELINE_SAVED["DELFIN_VOILA_FOREGROUND"] = os.environ["DELFIN_VOILA_FOREGROUND"]
    os.environ["DELFIN_VOILA_FOREGROUND"] = "1"
    _external_agent_guard.install(is_credential)
    _hermetic_install_guard.install()
    _hypothesis_store_outside_the_checkout()
    _private_tmp_of_the_suite()


def pytest_unconfigure(config):
    import os
    _hermetic_install_guard.uninstall()
    _external_agent_guard.uninstall()
    os.environ.pop("DELFIN_DASHBOARD_SESSIONS", None)
    os.environ.pop("DELFIN_VOILA_FOREGROUND", None)
    os.environ.update(_LIFELINE_SAVED)
    _LIFELINE_SAVED.clear()
    _hypothesis_store_removed()
    _private_tmp_removed()


_HELPER_USE_RE = None


def _uses_private_fixtures(module) -> bool:
    """True when a test module reads the private ORCA fixture store."""
    global _HELPER_USE_RE
    import inspect
    import re

    if _HELPER_USE_RE is None:
        _HELPER_USE_RE = re.compile(
            r"private_fixtures_or_skip|private_fixtures_path|lc1_fixture_dir"
        )
    try:
        source = inspect.getsource(module)
    except (OSError, TypeError):
        return False
    return bool(_HELPER_USE_RE.search(source))


#: The suite's stand-in for /tmp as the base of the launcher's private
#: runtime directories (delfin.cli_voila.PRIVATE_TMP_ENV). Set before the
#: first test, so every child inherits it: a test server whose runtime
#: path is too long for a socket otherwise moved its kernels and login
#: store into the user's real /tmp/delfin-k-<uid> (measured 2026-10-22,
#: four test files). Short, and the suite's own (0700).
_PRIVATE_TMP: list = []


def _private_tmp_of_the_suite():
    import os
    import tempfile
    root = "/tmp" if os.path.isdir("/tmp") else tempfile.gettempdir()
    made = tempfile.mkdtemp(prefix="dp", dir=root)
    _PRIVATE_TMP.append((made, os.environ.get("DELFIN_PRIVATE_TMP")))
    os.environ["DELFIN_PRIVATE_TMP"] = made


def _private_tmp_removed():
    import os
    import shutil
    while _PRIVATE_TMP:
        made, before = _PRIVATE_TMP.pop()
        shutil.rmtree(made, ignore_errors=True)
        if before is None:
            os.environ.pop("DELFIN_PRIVATE_TMP", None)
        else:
            os.environ["DELFIN_PRIVATE_TMP"] = before


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    """Name the tests that left a build flag behind.

    Reported here rather than raised per test, because the test that leaks
    is almost never the one that fails: the value sits in os.environ until
    something later reads it, and the failure lands on whoever came after.
    Failing the leaker directly would be the right place to complain but
    would turn dozens of passing tests red in one commit; naming them lets
    the list be worked down while the restore above already stops the harm.
    """
    outside = _AGENT_TRIPS_OUTSIDE_TESTS + [
        ("(after the last test)", t) for t in _external_agent_guard.take_trips()]
    if outside:
        terminalreporter.write_sep(
            "=", f"{len(outside)} external-agent tripwire refusal(s) outside a test")
        terminalreporter.write_line(
            "Refused while no test ran (collection-time probes, threads left "
            "running); listed with the test that ran next:")
        for nodeid, trip in outside[:40]:
            terminalreporter.write_line(f"  before {nodeid}: {trip}")
    if _ENVIRON_REBOUND:
        terminalreporter.write_sep(
            "=", f"{len(_ENVIRON_REBOUND)} test(s) left os.environ rebound to another object")
        terminalreporter.write_line(
            "Each failed and was reconnected to the process environment; a dict "
            "in its place stops setenv reaching child processes:")
        for nodeid in _ENVIRON_REBOUND[:40]:
            terminalreporter.write_line(f"  {nodeid}")
    if not _DELFIN_ENV_LEAKS:
        return
    by_test: dict[str, list[str]] = {}
    for nodeid, key, was, now in _DELFIN_ENV_LEAKS:
        by_test.setdefault(nodeid, []).append(f"{key}: {was} -> {now}")

    terminalreporter.write_sep(
        "=", f"{len(by_test)} test(s) left a DELFIN_* flag behind")
    terminalreporter.write_line(
        "Restored automatically, so the run is unaffected. These are the "
        "tests to convert to monkeypatch.setenv:")
    for nodeid in sorted(by_test):
        terminalreporter.write_line(f"  {nodeid}")
        for change in by_test[nodeid][:4]:
            terminalreporter.write_line(f"      {change}")


def pytest_collection_modifyitems(config, items):
    seen: dict[str, bool] = {}
    for item in items:
        fname = item.nodeid.split("::", 1)[0].rsplit("/", 1)[-1]
        if fname in _SLOW_TEST_FILES:
            item.add_marker(pytest.mark.slow)
        module = getattr(item, "module", None)
        if module is None:
            continue
        if module.__name__ not in seen:
            seen[module.__name__] = _uses_private_fixtures(module)
        if seen[module.__name__]:
            item.add_marker(pytest.mark.private_fixtures)


_PACKAGE_AST_LAST: list = []


def pytest_collection_finish(session):
    """Name the last test of the run whose module uses ``_package_ast``.

    After the final deselection (``-m``, ``-k``), so the name is one that
    runs. ``pytest_runtest_logfinish`` drops the shared trees (~740 MB)
    once that test is through; without a consumer nothing is held.
    """
    import _package_ast
    _PACKAGE_AST_LAST.clear()
    for item in session.items:
        module = getattr(item, "module", None)
        if module is not None and any(
                value is _package_ast for value in vars(module).values()):
            _PACKAGE_AST_LAST[:] = [item.nodeid]


def pytest_runtest_logfinish(nodeid, location):
    if _PACKAGE_AST_LAST and nodeid == _PACKAGE_AST_LAST[0]:
        import _package_ast
        _package_ast.release()


@pytest.fixture(autouse=True)
def _mute_out_of_band_notifications(monkeypatch):
    """No test may reach the user's desktop or the network.

    The attention inbox itself is redirected to tmp above, but its
    delivery fan-out is not a file: it shells out to ``notify-send`` and
    POSTs to the configured webhook. Any test that emits an attention
    event — a confirm timing out, a scheduled run failing, and now a
    containment block — would pop a real notification on the developer's
    screen. Tests that assert on the transports patch these themselves,
    after this fixture.
    """
    from delfin.agent import notify as _n
    monkeypatch.setattr(_n, "send_notification", lambda *a, **k: False)
    monkeypatch.setattr(
        _n, "send_remote_trigger",
        lambda *a, **k: _n.TriggerResult(sent=False, error="muted in tests"))


@pytest.fixture(autouse=True)
def _isolate_agent_telemetry(monkeypatch, tmp_path):
    """Redirect the agent's per-user telemetry sinks into the test tmp dir.

    Engine fixtures with mocked clients still execute the real
    turn-metrics/tool-trace/failure-log writers at turn end; without this
    every test run leaves mock records in the user's real ~/.delfin and
    pollutes the eval loop's health statistics. Tests that monkeypatch
    these constants themselves simply override this baseline."""
    from delfin.agent import failure_log as _fl
    from delfin.agent import tool_trace as _tt
    from delfin.agent import turn_metrics as _tm
    monkeypatch.setattr(_tm, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(_tt, "_DIR", tmp_path / "tool_trace")
    monkeypatch.setattr(_fl, "_LOG_PATH", tmp_path / "failure_log.jsonl")


@pytest.fixture(autouse=True)
def _state_maintenance_runs_once_per_test(monkeypatch):
    """Keep the one-shot state sweep from leaking across tests.

    ``run_startup_maintenance`` latches a module global so it costs nothing
    after the first session write. Left alone in a suite, whichever test
    ran first would consume the latch and every later test would silently
    skip the sweep — including the tests that assert it happens.
    """
    from delfin.agent import state_paths as _sp
    monkeypatch.setattr(_sp, "_MAINTENANCE_DONE", False)
    yield


# ---------------------------------------------------------------------------
# OPI-dependent tests skip where OPI (delfin[orca]) is not installed -- which
# is every interpreter of the main CI jobs (they pin numpy<2, OPI needs
# numpy>=2.2.6). The CI "OPI tests" job sets DELFIN_OPI_REQUIRED=1: there a
# skip for a missing OPI is a FAILURE, so the job cannot pass by not having
# OPI (the pattern of DELFIN_TOOLCHAIN_REQUIRED).
# ---------------------------------------------------------------------------
_OPI_SKIP_MARKERS = ("could not import 'opi'", "no module named 'opi'",
                     "opi (delfin[orca]) not installed", "opi not installed")


# ---------------------------------------------------------------------------
# Private fixture store (LC1): real ORCA output lives outside the repo.
#
# DELFIN_PRIVATE_FIXTURES points at the operator-managed store root, which
# mirrors the repository paths (e.g. <root>/tests/fixtures/orca611/...).
# Tests that genuinely need real program output (exact pinned energies,
# format-drift coverage) read from there and SKIP when the variable is
# absent -- they never fail in CI. See LICENSE_GUARD.md, rule family 2.
# The helpers live in tests/test_lc1_fixtures_helper.py (an importable
# module under tests/ -- conftest is not importable as `tests.conftest`
# without a package __init__); re-exported here for anyone importing
# conftest.
# ---------------------------------------------------------------------------

from test_lc1_fixtures_helper import (  # noqa: E402, F401  (tests/ is on sys.path while pytest loads conftest; the package name `tests` is not)
    PRIVATE_FIXTURES_ENV,
    lc1_fixture_dir,
    private_fixtures_or_skip,
    private_fixtures_path,
)


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    if os.environ.get("DELFIN_OPI_REQUIRED") != "1":
        return
    rep = outcome.get_result()
    if not rep.skipped:
        return
    reason = str(rep.longrepr[-1] if isinstance(rep.longrepr, tuple) else rep.longrepr).lower()
    if any(m in reason for m in _OPI_SKIP_MARKERS):
        rep.outcome = "failed"
        rep.longrepr = f"DELFIN_OPI_REQUIRED=1 but the test skipped for a missing OPI: {reason[:200]}"


def offered_tool_names(tools) -> list:
    """Every tool name a request OFFERS: the schemas it carries plus the
    deferred tools named in describe_native_tool's description.

    A deferred tool is offered without its schema -- it stays executable
    and its name rides in that description -- so a test asking "is X
    offered" must read both. This lives here ONCE because two test files
    grew their own copy of the request reader, and the first change to
    the surface broke the one nobody updated.
    """
    names = []
    for t in tools or []:
        fn = t.get("function") or {}
        name = fn.get("name")
        if name:
            names.append(name)
        if name == "describe_native_tool":
            desc = str(fn.get("description") or "")
            if "Deferred tools:" in desc:
                line = desc.split("Deferred tools:", 1)[1]
                line = line.split("Call describe_native_tool", 1)[0]
                names.extend(w.strip().rstrip(".")
                             for w in line.split(",") if w.strip())
    return names


@pytest.fixture(autouse=True)
def _every_test_gets_its_own_runtime_dir(tmp_path_factory, monkeypatch):
    """A private ``DELFIN_RUNTIME_DIR`` per test.

    ``rundir.runtime_dir()`` resolves to ``$DELFIN_RUNTIME_DIR/delfin-<uid>``
    or, when that variable is unset, ``/tmp/delfin-<uid>``.  The endpoint
    gate keeps its adaptive state there (``endpoint_gates/<key>/state.json``),
    shared by every DELFIN process of the user -- so a test that scripts a
    429 without setting its own runtime dir wrote into the host's shared
    state and leaked into whichever test ran later in the same CI shard
    (issue #1323 failed that way).

    A private empty directory cannot be shared: a test's 429 stays in its
    own directory under pytest's base temp and is removed with it.
    ``monkeypatch`` restores the variable after the test.

    A sibling of the test's ``tmp_path``, not inside it: tests that list
    their ``tmp_path`` (an atomic write leaves no temp file, a refused write
    leaves nothing) would otherwise find this directory there.
    """
    runtime = tmp_path_factory.mktemp("runtime")
    runtime.chmod(0o700)
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(runtime))


@pytest.fixture(autouse=True)
def _no_live_web_metasearch(monkeypatch):
    """The web metasearch (ddgs, the optional ``web`` extra) reaches the
    large search engines directly, not through a patchable fetch. No test
    may: it is switched off by its setting, which imports nothing."""
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
