"""RT-39: the land gate does not read the branch's own pytest configuration,
and it refuses a module that plants a hook instead of a conftest.

Three defects measured on the base (the ``rtx`` review of PR #1041, finding 3),
all in the layer that RUNS -- the pytest invocation, not a rule about text:

1. ``_GATE_OUTCOME_BASENAMES`` missed ``.pytest.ini``, ``pytest.toml`` and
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
   HARNESS's to pytest (``_HARNESS_PYTEST_INI``), so pytest reads that file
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

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r39", "r39a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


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
    assert seen["ini"] == pr_bot._HARNESS_PYTEST_INI, seen["ini"]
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
    ini.write_text(pr_bot._HARNESS_PYTEST_INI)

    def run(*extra):
        return subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             *extra, "tests/test_a.py"],
            cwd=str(tree), capture_output=True, text=True)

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
    ini.write_text(pr_bot._HARNESS_PYTEST_INI)
    r = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         f"-c={ini}", "tests/test_c.py"],
        cwd=str(tree), capture_output=True, text=True)
    assert "1 passed" in r.stdout, (r.stdout, r.stderr)
