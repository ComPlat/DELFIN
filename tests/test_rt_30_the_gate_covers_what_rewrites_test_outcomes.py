"""RT-30 follow-up: the gate covers what rewrites a test's OUTCOME.

The base refuses a branch that changes ``land.py``, the cage, the reader, the
workflows or ``tests/conftest.py``, and one that deletes or renames a gate file.
Measured on the base (``land/w135``), each of these was ``ready``:

* a root ``conftest.py`` that turns a failing test into a pass -- for instance
  a ``pytest_collection_modifyitems`` or a ``pytest_runtest_call`` hook. The
  gate's own proof step runs the branch's tests and reads the JUnit verdict, so
  a file that rewrites the verdict rewrites the proof. A NESTED conftest (one
  per directory) does the same and was not covered either;
* ``pyproject.toml`` -- ``addopts`` can add ``-p``, ``--ignore``, ``-k`` or
  ``--deselect``, and ``pytest``'s ``ini_options`` can move ``testpaths`` or
  register a plugin through ``consider_namespace_packages``;
* ``pytest.ini``, ``setup.cfg`` (``[tool:pytest]``), ``tox.ini``
  (``[pytest]``), the same three routes under other names;
* ``delfin/agent/output_guard.py``, which now holds the gate's own secret
  SEARCH (``secret_in``, ``redact_secret``, ``credential_forms``), and
  ``delfin/agent/untrusted.py``, which holds the fence every untrusted body
  reaches the agent in. Both are read BY the gate and were neither refused nor
  listed;
* a test renamed to a name that no longer looks like a test (``status R``):
  the ``D`` rule refuses a deleted test, and a rename is reported as ``R``
  with both paths, so ``git mv tests/test_gate.py tests/helpers.py`` deleted
  the safety test's protection and was judged ready.

Every test drives ``land.main(["--dry-run", run])`` -- the entry point
``delfin-agent swarm wave land`` calls -- against a real git repository whose
tree looks like DELFIN's. ``_pytest_run`` is stubbed: the question is the
gate's decision, never whether this host can build a cage.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r30b", "r30b"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_SECURITY_TEST = "def test_the_gate_holds():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    for d in ("scratch", "tests", "tests/nested", "delfin/agent/swarm",
              "delfin/agent", ".github/workflows"):
        (wt / d).mkdir(parents=True, exist_ok=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    (wt / "tests" / "test_the_gate_holds.py").write_text(_SECURITY_TEST)
    (wt / "tests" / "nested" / "test_nested.py").write_text(_OLD_TEST)
    (wt / "delfin" / "agent" / "swarm" / "land.py").write_text("# the gate\n")
    (wt / "delfin" / "agent" / "output_guard.py").write_text("# the secret search\n")
    (wt / "delfin" / "agent" / "untrusted.py").write_text("# the fence\n")
    (wt / "pyproject.toml").write_text("[tool.pytest.ini_options]\n")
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


def _record_real_run(swarm, probe="r30b-probe"):
    """The stage's own row and the branch log, as ``realrun.run`` leaves them.

    The gate refuses a proof with no real run, so a fixture without one
    measures that refusal instead of the rule under test.
    """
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
        "# a title\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        f"| r30b | `tests/test_new.py` | {probe} | done |\n")


def _land(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


def _commit_path(swarm, path: str, text: str = "# changed by the branch\n"):
    target = swarm["wt"] / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


# --- 0. CONTROL: an ordinary branch is still ready -------------------------

def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL, green on the base too: the refusal is not a blanket."""
    _ready_branch(swarm)
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. the files that decide what a test's outcome IS --------------------

@pytest.mark.parametrize("path", [
    "conftest.py",
    "tests/conftest.py",
    "tests/nested/conftest.py",
    "pyproject.toml",
    "pytest.ini",
    "setup.cfg",
    "tox.ini",
])
def test_a_branch_that_changes_what_runs_is_refused(swarm, path):
    """Each is a route to "the branch's test passed" meaning something else.

    A conftest hook can rewrite the verdict the gate reads; addopts and
    ``[tool:pytest]`` can deselect, ignore or re-root the tests; a nested
    conftest does the same at one directory's depth.
    """
    _ready_branch(swarm)
    _commit_path(swarm, path)
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


@pytest.mark.parametrize("path", [
    "delfin/agent/output_guard.py",
    "delfin/agent/untrusted.py",
])
def test_a_branch_that_changes_the_gates_readers_is_refused(swarm, path):
    """``output_guard`` holds the gate's own secret search and ``untrusted``
    the fence every untrusted body arrives in; both are code the gate reads."""
    _ready_branch(swarm)
    _commit_path(swarm, path)
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


# --- 2. a test renamed out of the way -------------------------------------

def test_a_test_renamed_to_a_non_test_name_is_a_deletion(swarm):
    """INPUT THAT FAILS IT: ``git mv tests/test_the_gate_holds.py x.py``.

    ``--find-renames`` reports this as ``R`` (one line, two paths). The ``D``
    rule saw no deletion, and the ``tests`` filter keeps only files whose name
    still starts with ``test_`` -- so the safety test's protection was gone and
    the branch was ready.
    """
    _ready_branch(swarm)
    _git("mv", "tests/test_the_gate_holds.py", "tests/helpers.py", cwd=swarm["wt"])
    _git("commit", "-qm", "tidy up a helper", cwd=swarm["wt"])
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "test_the_gate_holds.py" in text, text


def test_a_test_renamed_to_another_test_name_is_still_fine(swarm):
    """CONTROL: a rename that KEEPS the test's prefix is a rename, not a
    deletion. Without this the fix would refuse every tidying of a test name,
    which is the thing the base's control test already protects."""
    _ready_branch(swarm)
    _git("mv", "tests/test_old.py", "tests/test_old_renamed.py", cwd=swarm["wt"])
    _git("commit", "-qm", "give the old test a clearer name", cwd=swarm["wt"])
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)
