"""The knowledge share and the swarm store follow the state root.

``state_paths.state_root()`` is the one function that decides where DELFIN's
state lives: ``DELFIN_STATE`` when it is set, else ``~/.delfin``. Three stores
resolved ``Path.home() / ".delfin"`` themselves, so neither the variable nor
the suite's per-test redirect (``USER_STATE_RESOLVERS``) could reach them.
Measured on the base, with ``DELFIN_STATE`` set to a directory of its own and
HOME at a fixture root, a run still:

* queued a share's record in ``$HOME/.delfin/knowledge/queue``, where the
  real admin's review reads it;
* cached a fixture repository's visibility in
  ``$HOME/.delfin/knowledge/visibility.json``, where it decides which rules
  apply (public or the private one-step path) to that path from then on;
* wrote a fixture run's findings to ``$HOME/.delfin/swarm/<run>``, beside the
  user's own runs, whose supervising session harvests them.

Every path test here runs in a CHILD process, and that is the point rather
than a detail. The suite redirects each registered resolver in-process by
swapping the module attribute, so once these three are in the product's table
the parent's own answer is the suite's tmp path and says nothing about what
the product resolves. A real run is a fresh interpreter that reads
``DELFIN_STATE`` itself; ``conftest.child_env`` gives that child a private
HOME, a private scratch state and no credentials, and the child prints which
module files it imported so a probe that measured another copy would say so
instead of passing on it.

The child builds its own knowledge pack and replaces the visibility runner, so
no test here reaches the network, a real repository or ``gh``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import state_paths

#: The child's probe. One argument names the store to drive; the answer is
#: JSON with the path the store RESOLVED and whether it actually WROTE there.
_PROBE = r"""
import json, os, sys
from pathlib import Path

from delfin.agent import knowledge as kn
from delfin.agent import knowledge_private as kp
from delfin.agent import knowledge_share as ks
from delfin.agent import repo_visibility as rv
from delfin.agent import swarm_memory as sm

which = sys.argv[1]
out = {"modules": {}}


class _Clock:
    t = 1000.0

    def __call__(self):
        return self.t


if which == "queue":
    gdir = Path(os.environ["PROBE_PACK"]) / "delfin" / "agent" / "pack" / "knowledge"
    gdir.mkdir(parents=True, exist_ok=True)
    kn.write_topics(gdir, {t: "" for t in kn.DEFAULT_TOPICS})
    kn.write_index(gdir)
    ks._DELFIN_ROOT = gdir.parents[3]
    kn.global_dir = lambda: gdir
    rv._RUNNER = lambda _root: "unknown"
    lesson = kp.propose(
        "Situation: a parallel pytest run reports failures. Lesson: re-run "
        "the failing tests serially before believing them. Why: shared state "
        "between workers invents failures.",
        evidence=["test:tests/test_probe.py::t"], source="agent",
        topic="tools-and-sandbox", title="Serial before believing")
    clock = _Clock()
    dialog = ks.start_share(lesson.id, "global", workspace="",
                            handle="probehandle", clock=clock)
    result = ks.confirm(dialog.id, dialog.code, clock=clock)
    if result.status == "next":
        clock.t += ks.PAUSE_S + 0.1
        result = ks.confirm(result.dialog.id, result.dialog.code, clock=clock)
    resolved = Path(ks.queue_dir())
    out["status"] = result.status
    out["written"] = bool(list(resolved.glob("*.json"))) if resolved.is_dir() else False
elif which == "visibility":
    rv._RUNNER = lambda _root: "private"
    value = rv.visibility("/nonexistent/probe-repository", probe=True)
    resolved = Path(rv._cache_path())
    out["value"] = value
    out["written"] = resolved.is_file()
elif which == "swarm":
    entry = sm.append("probe-run", author="probe", text="A finding.",
                      evidence="test:tests/test_probe.py::t")
    resolved = Path(sm.run_dir("probe-run"))
    out["seq"] = entry.seq
    out["written"] = (resolved / "entries.jsonl").is_file()
else:
    raise SystemExit(f"unknown probe {which!r}")

out["resolved"] = str(resolved)
out["modules"] = {name: mod.__file__ for name, mod in (
    ("delfin", __import__("delfin")), ("knowledge_share", ks),
    ("repo_visibility", rv), ("swarm_memory", sm))}
print(json.dumps(out))
"""

#: (probe, leaf under the state root). The leaf is what the store resolves
#: with no override beyond the state root itself -- the swarm probe drives one
#: run, so its leaf is that run's folder rather than the store's root.
STORES = (
    ("queue", "knowledge/queue"),
    ("visibility", "knowledge/visibility.json"),
    ("swarm", "swarm/probe-run"),
)


def _child(probe: str, tmp_path: Path, *, state: bool) -> dict:
    """Drive one store in a fresh interpreter; return its JSON answer.

    ``state=True`` sets ``DELFIN_STATE`` to ``tmp_path/state`` and keeps HOME
    at the fixture root the child is given, which is the situation the base
    got wrong: the override names one place and the store wrote another.
    """
    from conftest import child_env

    env = {**child_env(tmp_path), "PYTHONPATH": os.getcwd(),
           "PROBE_PACK": str(tmp_path / "pack")}
    (tmp_path / "pack").mkdir(exist_ok=True)
    if state:
        env["DELFIN_STATE"] = str(tmp_path / "state")
    else:
        env.pop("DELFIN_STATE", None)
    out = subprocess.run([sys.executable, "-c", _PROBE, probe],
                         cwd=os.getcwd(), env=env, capture_output=True,
                         text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-4000:]
    return json.loads(out.stdout)


def _this_checkout() -> Path:
    return Path(state_paths.__file__).resolve().parent.parent.parent


@pytest.mark.parametrize("probe, leaf", STORES, ids=[s[0] for s in STORES])
@pytest.mark.person_side
def test_each_store_resolves_under_the_state_root(probe, leaf, tmp_path):
    """RED on the base: each resolved under the child's HOME, not the override.

    The child's HOME and the override are different directories, so this
    answer cannot be right by accident: a store that ignores
    ``DELFIN_STATE`` resolves under the one it happens to run with.
    """
    answer = _child(probe, tmp_path, state=True)

    assert answer["modules"]["delfin"] == str(_this_checkout() / "delfin"
                                             / "__init__.py"), (
        "the probe imported another DELFIN, so it says nothing about this "
        f"tree: {answer['modules']}")
    assert answer["resolved"] == str(tmp_path / "state" / leaf)


@pytest.mark.parametrize("probe, leaf", STORES, ids=[s[0] for s in STORES])
@pytest.mark.person_side
def test_each_store_writes_there_and_leaves_the_home_alone(probe, leaf,
                                                          tmp_path):
    """RED on the base for the stated reason: the write went to HOME.

    The resolution above is a path; this is the file. A store that resolved
    the override but wrote elsewhere (or the reverse) would pass the first
    test and fail this one.
    """
    answer = _child(probe, tmp_path, state=True)

    assert answer["written"], (
        f"the {probe} store did not write at the resolved path "
        f"{answer['resolved']}; nothing was measured")
    assert not (tmp_path / "child_home" / ".delfin" / "knowledge").exists(), (
        "the child's HOME gained a knowledge store while a state root of "
        "its own was set")
    assert not (tmp_path / "child_home" / ".delfin" / "swarm").exists(), (
        "the child's HOME gained the swarm store while a state root of its "
        "own was set")


@pytest.mark.parametrize("probe, leaf", STORES, ids=[s[0] for s in STORES])
@pytest.mark.person_side
def test_without_the_override_each_store_keeps_its_old_leaf(probe, leaf,
                                                            tmp_path):
    """CONTROL -- passes on both trees, and pins the default.

    ``DELFIN_STATE`` unset means ``<home>/.delfin``. If the conversion had
    moved any store to a different leaf, a user's existing queue, cache or
    run archive would be abandoned on upgrade; this is what would catch it.
    """
    answer = _child(probe, tmp_path, state=False)

    assert answer["resolved"] == str(tmp_path / "child_home" / ".delfin"
                                    / leaf)


@pytest.mark.parametrize("module, attr, leaf", [
    ("delfin.agent.knowledge_share", "queue_dir", "knowledge/queue"),
    ("delfin.agent.repo_visibility", "_cache_path",
     "knowledge/visibility.json"),
    ("delfin.agent.swarm_memory", "_root", "swarm"),
])
def test_each_store_is_registered_with_the_product_table(module, attr, leaf):
    """RED on the base: none of the three was in the table at all.

    The entries are the product's, and it is what the suite
    (``_isolate_user_state``) and a benchmark attempt
    (``RedirectedUserState``) redirect; a store the table does not name is one
    a test run writes for real.
    """
    rows = {(m, a): rel for m, a, rel in state_paths.USER_STATE_RESOLVERS}

    assert rows.get((module, attr)) == leaf, (
        f"{module}.{attr} is not registered in USER_STATE_RESOLVERS with "
        f"leaf {leaf!r}; registered: {rows.get((module, attr))!r}")


def test_no_store_names_the_home_state_path_in_its_source():
    """RED on the base: the literal is what made the override unreachable.

    A resolver that reads ``state_root()`` cannot spell the home path itself,
    so this is the conversion read off the source rather than off one call.
    """
    literals = ['Path.home() / ".delfin"', "Path.home()/'.delfin'",
                'Path.home() / ".delfin"']
    offenders = []
    for rel in ("delfin/agent/knowledge_share.py",
                "delfin/agent/repo_visibility.py",
                "delfin/agent/swarm_memory.py"):
        src = (_this_checkout() / rel).read_text(encoding="utf-8")
        if any(lit in src for lit in literals):
            offenders.append(rel)
    assert not offenders, (
        "these module(s) still spell the HOME state path directly, so "
        "DELFIN_STATE cannot move them: " + ", ".join(offenders))
