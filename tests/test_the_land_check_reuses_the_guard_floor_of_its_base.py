"""The base run of the whole-tree guard floor is measured once per base commit.

Measured 2026-12-21: about 300 guard files ride on every land duty, and the
base control ran them again for every bundle on the same base commit --
1900-3300 s of a 5100-6500 s duty, with an identical answer each time. The
duty now keeps that answer under the waves root, keyed by the base commit,
the guard file set, the interpreter and the harness's pytest configuration
(``land_base.control``), and a second duty on that base reads it.

The bundles below run through the product's ``landcheck.run`` with REAL
pytest on a planted repository (the self-check suite's seam). Every call is
recorded with its tag and selection, so "the floor did not run again" is read
from what ran, not from a flag the product sets about itself.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    Repo,
    _git,
    _real_pytest,
)

from delfin.agent.swarm import land_base, landcheck  # noqa: E402

GUARD = "tests/test_every_limit_is_positive.py"
GUARD_TEXT = ("from delfin.safe import LIMIT\n\n\n"
              "def test_every_limit_is_positive():\n    assert LIMIT > 0\n")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    r = Repo(tmp_path, monkeypatch)
    r.advance_main(GUARD, GUARD_TEXT)
    _git("merge", "-q", "--no-edit", "origin/main", cwd=r.wt)
    return r


class Calls:
    """The seam, recording each run's tag and selection."""

    def __init__(self):
        self.seen: list[tuple[str, list[str]]] = []

    def __call__(self, python, tree, tests, *, tag, limit, **kw):
        self.seen.append((tag, [str(t) for t in tests]))
        return _real_pytest(python, tree, tests, tag=tag, limit=limit, **kw)

    def base_runs_of(self, rel: str) -> int:
        return sum(1 for tag, tests in self.seen
                   if tag.startswith("base") and rel in tests)


def _duty(repo, calls) -> dict:
    return landcheck.run(repo.wt, repo.base, caged_pytest=calls, cage=(True, ""))


def _bundle(repo, limit: str = "2") -> None:
    repo.change("delfin/safe.py", f"LIMIT = {limit}\n")
    repo.commit()


def _entries(repo) -> list[Path]:
    return sorted((repo.root / land_base.CACHE_DIR).glob("*/*.json"))


def test_a_second_duty_on_the_same_base_does_not_run_the_floor_again(repo):
    """Red on main: the second duty ran the guard file on the base again."""
    _bundle(repo)
    first, second = Calls(), Calls()
    one = _duty(repo, first)
    two = _duty(repo, second)
    assert first.base_runs_of(GUARD) == 1, first.seen
    assert second.base_runs_of(GUARD) == 0, second.seen
    assert one["floor_cache"]["hit"] is False and two["floor_cache"]["hit"] is True
    assert two["floor_cache"]["floor_seconds"] >= 0
    # The answer is the same answer.
    for key in ("own", "pre_existing", "unmeasured_on_base", "tests_run"):
        assert one[key] == two[key], key
    # The merged side is the bundle's and is never cached.
    assert any(tag == "merged" and GUARD in tests for tag, tests in second.seen)
    assert len(_entries(repo)) == 1


def test_a_cached_floor_still_names_the_bundles_own_guard_failure(repo):
    """The bundle breaks the guard: the base (cached) says ok, the merged tree
    fails, so the failure is the bundle's in both duties."""
    _bundle(repo, "0")
    first, second = Calls(), Calls()
    one = _duty(repo, first)
    two = _duty(repo, second)
    node = [n for n in one["own"] if "test_every_limit_is_positive" in n]
    assert node, one["own"]
    assert two["own"] == one["own"]
    assert second.base_runs_of(GUARD) == 0


def test_a_new_base_commit_is_never_answered_from_the_old_one(repo):
    _bundle(repo)
    first, second = Calls(), Calls()
    _duty(repo, first)
    repo.advance_main("delfin/other.py", "X = 1\n")
    _git("merge", "-q", "--no-edit", "origin/main", cwd=repo.wt)
    two = _duty(repo, second)
    assert second.base_runs_of(GUARD) == 1, second.seen
    assert two["floor_cache"]["hit"] is False
    assert len({p.parent.name for p in _entries(repo)}) == 2


def _tamper(path: Path, how: str) -> None:
    entry = json.loads(path.read_text())
    if how == "truncated":
        path.write_text(path.read_text()[: len(path.read_text()) // 2])
        return
    if how == "flipped":
        # A base verdict changed without its digest: the guard "fails on the
        # base", which would turn the bundle's failure into a pre-existing one.
        entry["cases"] = {k: "fail" for k in entry["cases"]}
    elif how == "partial":
        entry["complete"] = False
    elif how == "other_base":
        entry["base"] = "0" * 40
    elif how == "empty":
        entry["cases"], entry["digest"] = {}, land_base._digest(entry["files"], {})
    elif how == "link":
        real = path.with_name("real.json")
        real.write_text(json.dumps(entry))
        path.unlink()
        os.symlink(real, path)
        return
    path.write_text(json.dumps(entry))


@pytest.mark.parametrize("how", ["truncated", "flipped", "partial", "other_base",
                                 "empty", "link"])
def test_a_corrupt_or_partial_entry_is_ignored(repo, how):
    _bundle(repo, "0")
    first, second = Calls(), Calls()
    one = _duty(repo, first)
    [path] = _entries(repo)
    _tamper(path, how)
    two = _duty(repo, second)
    assert second.base_runs_of(GUARD) == 1, (how, second.seen)
    assert two["floor_cache"]["hit"] is False
    assert two["own"] == one["own"] and one["own"], how


def test_the_key_changes_with_every_input(tmp_path):
    py = Path(sys.executable)
    files = [GUARD]
    sha = "a" * 40
    key = land_base.cache_key(sha, files, str(py), {})
    assert key == land_base.cache_key(sha, list(files), str(py), {})
    other_py = tmp_path / "python"
    other_py.write_bytes(b"#!/bin/sh\n")
    assert key != land_base.cache_key("b" * 40, files, str(py), {})
    assert key != land_base.cache_key(sha, files + ["tests/test_every_x.py"], str(py), {})
    assert key != land_base.cache_key(sha, files, str(other_py), {})
    assert key != land_base.cache_key(sha, files, str(py), {"setenv": {"SQC_X": "1"}})


def test_no_commit_or_no_guard_runs_the_selection_as_before(tmp_path):
    seen = []

    def run(tree, tests, tag, *, limit):
        seen.append((tag, list(tests)))
        return {"tests.test_a.test_x": "ok"}

    result: dict = {}
    got = land_base.control(tmp_path, "", "origin/main", tmp_path, ["tests/test_a.py"],
                            run, limit=60, result=result, root=tmp_path / "c")
    assert got == {"tests.test_a.test_x": "ok"}
    assert seen == [("base", ["tests/test_a.py"])]
    assert result["floor_cache"]["used"] is False
    assert not (tmp_path / "c").exists()


def test_a_base_that_is_not_a_commit_id_never_reaches_the_cache(tmp_path, monkeypatch):
    """The base names a directory of the cache: only a commit id may."""
    monkeypatch.setattr(land_base, "floor_files", lambda tree: ["tests/test_every_a.py"])
    seen = []

    def run(tree, tests, tag, *, limit):
        seen.append(tag)
        return {"tests.test_every_a.test_x": "ok"}

    result: dict = {}
    land_base.control(tmp_path, "", "../../elsewhere", tmp_path, ["tests/test_every_a.py"],
                      run, limit=60, result=result, root=tmp_path / "c")
    assert seen == ["base"] and result["floor_cache"]["used"] is False
    assert not (tmp_path / "c").exists() and not (tmp_path / "elsewhere").exists()
