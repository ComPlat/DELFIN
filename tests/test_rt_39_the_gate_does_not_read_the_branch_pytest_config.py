"""RT-39: the land gate does not read the branch's own pytest configuration,
and it refuses a module that plants a hook instead of a conftest.

Three defects measured on the base (the ``rtx`` review of PR #1041, finding 3),
all in the layer that RUNS -- the pytest invocation, not a rule about text:

1. ``_GATE_OUTCOME_BASENAMES`` (now ``landcheck.is_config_path``) missed ``.pytest.ini``, ``pytest.toml`` and
   ``.pytest.toml``, the names pytest 9 reads. Measured on pytest 9.1.1: a root
   ``.pytest.ini`` carrying ``addopts = --deselect <a failing test>``
   deselected it and ``check()`` answered ``ready``. Those names are now
   refused like the others.

2. A ``pytest_plugins = [...]`` line in ANY test module loads a hook module,
   and a ``pytest_runtest_*``/``pytest_collection_*`` hook in one rewrites
   another file's outcome. A conftest is refused whole; the same code in
   ``tests/test_plug.py`` was ``ready``. Those added lines are now refused.

3. Even a configuration file the basename list has not learned yet cannot
   reach the run: ``_pytest_run`` and the duty pass a ``-c`` file of the
   HARNESS's to pytest (``landcheck.HARNESS_PYTEST_INI``), so pytest reads that file
   and not the tree's.

The tests below drive ``land.main(["--dry-run", run])`` -- the entry point
``delfin-agent swarm wave land`` calls -- except where the claim IS the argv
handed to the cage, and there the test reads the argv the product built (and,
for the config, runs real pytest with it).

Host independence: no skip depends on what this host has. ``_pytest_run`` is
stubbed wherever the question is the gate's decision, because its real body
builds a bwrap cage this container cannot; the one test that measures the
``-c`` flag runs real pytest on a tree of its own, which needs only the
interpreter that is running the suite.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import landcheck, wave

RUN, TID = "w7r39", "r39a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _git_as_a_member_worktree(tree: Path) -> None:
    """Make ``tree`` what a production caller hands ``test_duty``: a
    repository whose ``origin/main`` resolves.

    ``test_duty`` resolves its base through ``landcheck.refresh_base`` in the
    operator's repository and refuses before running anything when the ref
    names no commit. The fixture used to hand it an empty directory, which no
    caller does: the member's worktree is always a checkout of the wave's
    repository.
    """
    _git("init", "-q", "-b", "main", cwd=tree)
    _git("-c", "user.email=person@example.org", "-c", "user.name=person",
         "commit", "-q", "--allow-empty", "-m", "base", cwd=tree)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=tree)


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _record_real_run(swarm, probe="r39-probe"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", swarm["tid"], rows=rows)
    (swarm["root"] / swarm["run"] / f"{swarm['tid']}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"{probe}-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    return probe


def _ready_branch(swarm):
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r39\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        f"| r39 | `tests/test_new.py` | {probe} | done |\n")


def _commit_path(swarm, path: str, text: str):
    target = swarm["wt"] / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


def _land(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROL ------------------------------------------------------------

def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL, green on the base too: the refusals are not a blanket.

    Fails if the new names or the hook scan refuse a branch that adds a plain
    test module with a plain function.
    """
    _ready_branch(swarm)
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


def test_control_a_benign_long_function_name_in_a_new_test_is_ready(swarm):
    """CONTROL, green on the base too: the hook patterns are specific.

    A test called ``test_a_pytest_runtest_protocol_is_documented`` is a NAME,
    not a hook definition: the pattern requires ``def pytest_runtest_...``.
    """
    _ready_branch(swarm)
    _commit_path(swarm, "tests/test_words.py",
                 "def test_a_pytest_runtest_protocol_is_documented():\n"
                 "    plugins = ['not', 'a', 'hook']\n"
                 "    assert plugins\n")
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. the three pytest 9 configuration names -----------------------------

@pytest.mark.parametrize("path", [".pytest.ini", "pytest.toml", ".pytest.toml"])
def test_a_branch_that_adds_a_pytest_9_config_file_is_refused(swarm, path):
    """INPUT THAT FAILS IT: a root ``.pytest.ini`` with ``addopts``.

    On the base this file is not in ``_GATE_OUTCOME_BASENAMES`` and the branch
    is ``ready`` -- measured with real pytest 9.1.1, where the ``--deselect``
    line deselects the failing test the gate was about to run.
    """
    _ready_branch(swarm)
    _commit_path(swarm, path,
                 "[pytest]\naddopts = --deselect tests/test_new.py::test_the_change\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


# --- 2. a hook planted outside a conftest ----------------------------------

def test_a_branch_that_plants_pytest_plugins_outside_a_conftest_is_refused(swarm):
    """INPUT THAT FAILS IT: ``pytest_plugins = [...]`` in ``tests/``.

    The module it names is imported by pytest when that file is collected, and
    can then decide what the other files' outcomes are. On the base this was
    ``ready``: only a file NAMED conftest.py was covered.
    """
    _ready_branch(swarm)
    _commit_path(swarm, "tests/helpers_flip.py", "import pytest\n")
    _commit_path(swarm, "tests/test_plug.py",
                 "pytest_plugins = ['tests.helpers_flip']\n"
                 "def test_placeholder():\n    pass\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "pytest_plugins" in text, text


def test_a_branch_that_defines_a_runtest_hook_outside_a_conftest_is_refused(swarm):
    """INPUT THAT FAILS IT: a ``pytest_runtest_makereport`` in a test module.

    A hook of that name overrides report construction for EVERY test in the
    session, so it rewrites the verdict the gate reads from its own file. On
    the base it was ``ready``.
    """
    _ready_branch(swarm)
    _commit_path(swarm, "tests/test_hook.py",
                 "def pytest_runtest_makereport(item, call):\n"
                 "    call.excinfo = None\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "hook" in text, text


def test_a_branch_that_defines_a_collection_hook_outside_a_conftest_is_refused(swarm):
    """The collection phase, not just the call phase: ``pytest_collection_modifyitems``."""
    _ready_branch(swarm)
    _commit_path(swarm, "tests/test_coll.py",
                 "def pytest_collection_modifyitems(session, config, items):\n"
                 "    items[:] = []\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "hook" in text, text


# --- 3. the run is pinned to the harness's own configuration ---------------

def test_the_caged_run_is_given_the_harness_pytest_config():
    """The argv the product hands the cage carries ``-c=<harness ini>``.

    Read where the run is RUN, not from a constant: ``run_branch_code`` is
    captured, and the ini file it names must exist and be the harness's text.
    """
    seen = {}

    def capture(cmd, tree, *, env=None, timeout=1800, write=()):
        seen["cmd"] = [str(c) for c in cmd]
        seen["write"] = [str(w) for w in write]
        names = [c for c in cmd if str(c).startswith("-c=")]
        assert len(names) == 1, f"expected exactly one -c, got {names}"
        ini = Path(str(names[0])[3:])
        seen["ini"] = ini.read_text()
        raise _Stop

    class _Stop(Exception):
        pass

    original = pr_bot.run_branch_code
    pr_bot.run_branch_code = capture
    try:
        try:
            pr_bot._pytest_run(sys.executable, Path("."), ["tests/test_x.py"])
        except _Stop:
            pass
    finally:
        pr_bot.run_branch_code = original
    assert seen["ini"] == landcheck.HARNESS_PYTEST_INI, seen["ini"]
    assert "[pytest]" in seen["ini"], seen["ini"]


def test_the_harness_config_beats_a_branch_config_pytest_9_reads(tmp_path):
    """MEASURED, with real pytest: ``-c`` neutralises the tree's ``.pytest.ini``.

    The tree carries a ``.pytest.ini`` whose ``addopts`` deselects its only
    test, and a test that passes. Without the flag, pytest 9 reports
    ``1 deselected``; with the harness's ``-c`` it reports ``1 passed``. The
    test asserts both readings, so it fails on a pytest that ignores either --
    it is not a test of this host's pytest version, it is a test that the flag
    the gate passes does what the gate passes it for.
    """
    tree = tmp_path / "tree"
    (tree / "tests").mkdir(parents=True)
    (tree / ".pytest.ini").write_text(
        "[pytest]\naddopts = --deselect tests/test_a.py::test_should_run\n")
    (tree / "tests" / "test_a.py").write_text(
        "def test_should_run():\n    assert True\n")
    ini = tmp_path / "harness.ini"
    ini.write_text(landcheck.HARNESS_PYTEST_INI)

    def run(*extra):
        return subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             *extra, "tests/test_a.py"],
            cwd=str(tree), capture_output=True, text=True,
            env=child_env(tmp_path))

    bare = run()
    pinned = run(f"-c={ini}")
    assert "deselected" in bare.stdout, (bare.stdout, bare.stderr)
    assert "1 passed" in pinned.stdout, (pinned.stdout, pinned.stderr)


def test_the_harness_config_still_lets_the_trees_conftest_load(tmp_path):
    """``-c`` must not stop ``tests/conftest.py`` from running.

    That conftest installs the suite-wide guards DELFIN relies on, so a pin
    that silenced it would make every caged run measure something else. Two
    readings again: the conftest sets a variable and the test sees it with the
    flag as well as without.
    """
    tree = tmp_path / "tree"
    (tree / "tests").mkdir(parents=True)
    (tree / "tests" / "conftest.py").write_text(
        "import os\nos.environ['RT39_CONFTEST'] = 'yes'\n")
    (tree / "tests" / "test_c.py").write_text(
        "import os\n\ndef test_sees_conftest():\n"
        "    assert os.environ.get('RT39_CONFTEST') == 'yes'\n")
    ini = tmp_path / "harness.ini"
    ini.write_text(landcheck.HARNESS_PYTEST_INI)
    r = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         f"-c={ini}", "tests/test_c.py"],
        cwd=str(tree), capture_output=True, text=True)
    assert "1 passed" in r.stdout, (r.stdout, r.stderr)


# --- 4. ONE list of configuration routes, ONE override, for both run paths --
#
# The land gate (``land.check``/``_pytest_run``/``test_duty``) and the lander's
# self-check (``landcheck.config_paths``/``run_caged``) answer the same two
# questions -- which files decide a test's outcome, and how a run is kept from
# reading them -- and on the head of w179 they answered them with two lists and
# two overrides: ``land._GATE_OUTCOME_BASENAMES`` without ``.pth`` and
# ``sitecustomize``, ``landcheck.CONFIG_NAMES`` with them; ``-c=<ini>`` in
# land, ``-o addopts=`` in landcheck. Each half missed what the other had.

#: Every route ``landcheck`` counts, as a path a branch could add. The
#: parametrisation is DERIVED from landcheck's list, so a name added there is a
#: name the land gate is tested on without anyone remembering to add it here.
_CONFIG_ROUTES = ([f"sub/{n}" for n in sorted(landcheck.CONFIG_NAMES)]
                  + [f"sub/x{s}" for s in landcheck.CONFIG_SUFFIXES]
                  + [f"src/{d}/__init__.py" for d in sorted(landcheck.CONFIG_DIRS)])


@pytest.mark.parametrize("path", _CONFIG_ROUTES)
def test_the_land_gate_refuses_every_route_the_self_check_counts(swarm, path):
    """INPUT THAT FAILS IT: a ``.pth`` file or a ``sitecustomize`` package.

    Both run at interpreter start, before pytest, and can rewrite what any
    test reports; landcheck counted them, the land gate's own list did not,
    and the branch was ``ready``."""
    _ready_branch(swarm)
    _commit_path(swarm, path, "x = 1\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


def _argv_of(monkeypatch, module, call):
    """The argv *call* hands ``land.run_branch_code``, and the ini it names."""
    seen = []

    class _Stop(Exception):
        pass

    def capture(cmd, tree, **kw):
        cmd = [str(c) for c in cmd]
        ini = [c[3:] for c in cmd if c.startswith("-c=")]
        seen.append((cmd, str(tree), Path(ini[0]).read_text() if ini else None))
        raise _Stop

    monkeypatch.setattr(pr_bot, "run_branch_code", capture)
    try:
        call()
    except _Stop:
        pass
    assert seen, f"{module}: the run never reached the cage"
    return seen[0]


def test_every_run_path_gets_the_same_override(monkeypatch, tmp_path):
    """INPUT THAT FAILS IT: the argv of the three run paths.

    Head of w179: ``_pytest_run`` and ``test_duty`` passed ``-c`` and no
    ``-o addopts=``/``--continue-on-collection-errors``; ``run_caged`` passed
    those and no ``-c``. One helper builds the override now, and every path
    carries all of it.

    ``test_duty`` resolves its base in the operator's repository before it
    runs anything, so the tree has to BE a repository with that ref -- the
    precondition every production caller meets (the member's worktree).
    """
    tree = tmp_path / "tree"
    tree.mkdir()
    _git_as_a_member_worktree(tree)
    monkeypatch.setattr(pr_bot, "consuming_tests",
                        lambda wt, base: (["tests/test_x.py"], ""))
    paths = {
        "land._pytest_run": lambda: pr_bot._pytest_run(
            sys.executable, tree, ["tests/test_x.py"]),
        "land.test_duty": lambda: pr_bot.test_duty(tree, "origin/main"),
        "landcheck.run_caged": lambda: landcheck.run_caged(
            sys.executable, tree, ["tests/test_x.py"], tag="merged", limit=60),
    }
    for name, call in paths.items():
        argv, where, ini = _argv_of(monkeypatch, name, call)
        assert ini is not None and "[pytest]" in ini, f"{name}: no harness -c file ({argv})"
        assert "addopts" not in ini, f"{name}: the harness ini sets addopts: {ini!r}"
        assert f"--rootdir={where}" in argv, f"{name}: no --rootdir ({argv})"
        at = argv.index("-o")
        assert argv[at:at + 2] == ["-o", "addopts="], f"{name}: {argv}"
        assert "--continue-on-collection-errors" in argv, f"{name}: {argv}"


def test_a_pinned_run_still_names_each_case_by_its_file(monkeypatch, tmp_path):
    """INPUT THAT FAILS IT: two files with a test of the same name, run with
    the argv ``_pytest_run`` builds.

    Head of w179: ``-c`` moves pytest's rootdir to the directory of the ini
    file -- the report directory, outside the tree -- and every JUnit
    ``classname`` came out empty (measured on pytest 9.1.1). ``test_duty``
    keys its branch/base comparison by ``classname.name``, so
    ``tests/test_a.py::test_same`` and ``tests/test_b.py::test_same`` were ONE
    case: a failure the branch added in one file read as pre-existing when the
    base failed the other. ``--rootdir=<tree>`` keeps the names.
    """
    tree = tmp_path / "tree"
    (tree / "tests").mkdir(parents=True)
    (tree / "tests" / "test_a.py").write_text("def test_same():\n    assert True\n")
    (tree / "tests" / "test_b.py").write_text("def test_same():\n    assert False\n")
    names = []

    def real(cmd, tree_, **kw):
        cmd = [str(c) for c in cmd]
        done = subprocess.run(cmd, cwd=str(tree_), capture_output=True, text=True)
        report = [c.split("=", 1)[1] for c in cmd if c.startswith("--junitxml=")][0]
        import xml.etree.ElementTree as ET
        names.extend(tc.get("classname", "")
                     for tc in ET.parse(report).getroot().iter("testcase"))
        return done

    monkeypatch.setattr(pr_bot, "run_branch_code", real)
    pr_bot._pytest_run(sys.executable, tree, ["tests/test_a.py", "tests/test_b.py"])
    assert sorted(names) == ["tests.test_a", "tests.test_b"], names
