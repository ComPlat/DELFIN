"""Module-level state is classified by kind, not counted as one number.

Red on the base: the base mapper reported every container literal and every
module assignment as one `mutable literal` figure, so a ContextVar, a lock
and a dict were indistinguishable. These tests pin each state kind named as
itself, and a constant table that nothing writes distinguished from a dict a
function fills, on a fixture a person can read in one screen.

The census lives in `state.entries` of the mapper's JSON; `mutable_state`
is the flat selection of the non-constant kinds kept for the markdown
renderer. Both are checked here, because a reader of either must not be
able to silently miss a kind.
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "dev" / "map_agent_core.py"

#: The fixture is the population: each shape the census has to tell apart,
#: written so the classification can be read from the file itself.
STATE_FIXTURE = '''\
import contextvars
import threading

_FLAG = contextvars.ContextVar("flag", default=False)
_LOCAL = threading.local()
_LOCK = threading.Lock()
_TABLE = {"a": 1, "b": 2}
_CACHE = {}


class _Thing:
    pass


_SINGLETON = _Thing()
_REACHED = _Thing()


def bump():
    global _CACHE
    _CACHE["x"] = 1


def read():
    return _REACHED.x
'''


def _run(repo: Path, rel: str) -> dict:
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--repo", str(repo),
         "--files", rel, "--no-git", "--scan-dirs", "pkg",
         "--json", "-"],
        capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr
    return json.loads(res.stdout)


@pytest.fixture()
def census_repo(tmp_path: Path) -> Path:
    pkg = tmp_path / "pkg"
    pkg.mkdir(parents=True)
    (pkg / "state.py").write_text(STATE_FIXTURE, encoding="utf-8")
    return tmp_path


def _entries(rep: dict) -> dict:
    """name -> every kind the census gives it, and the flat list beside it.

    A name can carry two entries honestly: `_CACHE` is a mutable-container
    (the dict itself) AND a global-stmt (the `global _CACHE` rebinding in
    `bump()`). Keeping both is the measurement; deduplicating would hide
    the rebinding, which is the write an extraction has to preserve.
    """
    rec = rep["files"][0]
    entries = rec["state"]["entries"]
    kinds = {}
    for e in entries:
        kinds.setdefault(e["name"], []).append(e["kind"])
    flat = {e["name"]: e["kind"] for e in rec["mutable_state"]}
    return kinds, flat


def test_module_level_state_is_counted_by_kind(census_repo: Path):
    """Each state kind in the fixture is named as itself.

    Red on the base: it counted every one of these as a mutable literal
    (or missed it), so a ContextVar, a lock and a dict were one number.
    """
    kinds, _ = _entries(_run(census_repo, "pkg/state.py"))
    assert kinds["_FLAG"] == ["contextvar"], kinds
    assert kinds["_LOCAL"] == ["thread-local"], kinds
    assert kinds["_LOCK"] == ["lock"], kinds


def test_a_mutated_container_is_state_and_a_constant_table_is_not(census_repo: Path):
    """`_CACHE` is written by `bump()`, `_TABLE` by nothing.

    Red on the base, which reported them identically: a lookup table and a
    cache were one number, and the plan moved them as one.
    """
    rep = _run(census_repo, "pkg/state.py")
    kinds, flat = _entries(rep)
    assert kinds["_CACHE"] == ["mutable-container", "global-stmt"], kinds
    assert kinds["_TABLE"] == ["constant-table"], kinds
    # The flat selection keeps the runtime state and drops the constants.
    assert "_CACHE" in flat
    assert "_TABLE" not in flat
    cache_write = [e for e in rep["files"][0]["state"]["entries"]
                   if e["name"] == "_CACHE"][0]["mutated_at"]
    assert cache_write, "a mutated container needs the write that proves it"


def test_a_singleton_is_named_when_code_reaches_it(census_repo: Path):
    """`_REACHED` is read by `read()`, so the census calls it a singleton;
    `_SINGLETON` nothing reaches, so it stays a plain instance constant.

    Red on the base: both were one `assignment` figure.
    """
    kinds, _ = _entries(_run(census_repo, "pkg/state.py"))
    assert kinds["_REACHED"] == ["singleton"], kinds
    assert kinds["_SINGLETON"] == ["instance-constant"], kinds


def test_the_control_is_green_on_both_sides(census_repo: Path):
    """Control: an ordinary dict the code fills is runtime state.

    On the branch this passes because the census exists and says
    `mutable-container`. On the base this test is red with
    `KeyError: 'state'` -- the base mapper published no census at all,
    which is the same reason every test in this file is red there: not a
    classification difference but a missing measurement. Asserting the
    branch behaviour here keeps the green case one a person can re-read
    after the reds above, without claiming the base agreed.
    """
    kinds, flat = _entries(_run(census_repo, "pkg/state.py"))
    assert "mutable-container" in kinds["_CACHE"], kinds
    assert "_CACHE" in flat, flat
