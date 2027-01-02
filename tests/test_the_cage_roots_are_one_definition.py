"""The data roots every cage hides come from one place (``cage_roots``).

Input: a fixture home with the default data roots, a person's settings file
that adds one root (and entries that must add nothing), and a tree with
paths to keep. Output: :func:`cage_roots.hidden_roots` lists the defaults and
the person's absolute entries, never ``/``, never a relative entry, and never
writes the settings file; :func:`cage_roots.complement` masks everything
under a root except the kept paths and the way to them; the branch cage's
tmpfs list and the launcher's member hide list are built from it.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from delfin.agent import cage_roots


@pytest.fixture
def home(tmp_path, monkeypatch):
    h = Path(os.path.realpath(tmp_path / "home"))
    h.mkdir()
    monkeypatch.setenv("HOME", str(h))
    for rel in ("sqc_data", ".sqc", "draft_SQC", "sqc-xc", "extra"):
        (h / rel).mkdir()
    return h


def _settings(home: Path, swarm: dict) -> Path:
    f = home / ".delfin_settings.json"
    f.write_text(json.dumps({"agent": {"swarm": swarm}}))
    return f


def test_the_defaults_and_the_persons_roots_are_hidden(home):
    f = _settings(home, {"hidden_roots": [str(home / "extra"), "relative/x", 3, "/"]})
    before = f.read_bytes()
    got = cage_roots.hidden_roots()
    for rel in ("sqc_data", ".sqc", "draft_SQC", "sqc-xc", "extra"):
        assert str(home / rel) in got
    assert "/" not in got and not any(not os.path.isabs(p) for p in got)
    assert f.read_bytes() == before             # read, never written


def test_a_setting_that_is_no_list_adds_nothing_and_removes_nothing(home):
    _settings(home, {"hidden_roots": "~/extra"})
    got = cage_roots.hidden_roots()
    assert str(home / "extra") not in got and str(home / "sqc_data") in got


def test_the_complement_keeps_only_the_kept_path_and_its_way(tmp_path):
    root = tmp_path / "r"
    for rel in ("run/a/src", "run/b", "other", "run/a-log"):
        (root / rel).mkdir(parents=True)
    (root / "file.txt").write_text("x")
    got = set(cage_roots.complement([str(root)], [str(root / "run" / "a")]))
    real = os.path.realpath
    assert got == {real(root / "run" / "b"), real(root / "other"),
                   real(root / "run" / "a-log"), real(root / "file.txt")}


def test_a_root_holding_no_kept_path_is_one_entry(tmp_path):
    (tmp_path / "r" / "x").mkdir(parents=True)
    assert cage_roots.complement([str(tmp_path / "r")], [str(tmp_path / "k")]) == [
        os.path.realpath(tmp_path / "r")]


def test_past_the_limit_the_rest_is_hidden_whole(tmp_path):
    """Fails closed: the kept path is hidden with the rest, nothing opens."""
    root = tmp_path / "r"
    for i in range(10):
        (root / f"d{i}").mkdir(parents=True)
    (root / "d0" / "keep").mkdir()
    got = cage_roots.complement([str(root)], [str(root / "d0" / "keep")], limit=3)
    assert got == [os.path.realpath(root)]          # one mask, within the limit


def test_the_data_roots_outside_the_homes_are_trees_of_their_own(home, tmp_path):
    outside = Path(os.path.realpath(tmp_path / "outside"))
    outside.mkdir()
    _settings(home, {"hidden_roots": [str(outside)]})
    trees = cage_roots.deny_roots([str(home)])
    assert str(home) in trees and str(outside) in trees
    assert str(home / "sqc_data") not in trees        # under the home's tmpfs
    assert str(home / "sqc_data") in cage_roots.nested_roots(trees, [str(home)])
    assert str(outside) not in cage_roots.nested_roots(trees, [str(home)])


def test_the_member_hide_list_masks_the_run_siblings_and_the_data_roots(home, monkeypatch):
    from delfin.agent.swarm import launch, wave
    waves = home / "waves"
    for tid in ("a", "b"):
        (waves / "r1" / tid).mkdir(parents=True)
    _settings(home, {"waves_root": str(waves)})
    got = launch.data_root_hides({"id": "a"}, "r1", wave.settings(), home / "repo")
    assert str(waves / "r1" / "b") in got
    assert str(waves / "r1" / "a") not in got
    for rel in ("sqc_data", ".sqc", "draft_SQC", "sqc-xc"):
        assert str(home / rel) in got


def test_the_shell_cage_default_deny_is_a_members_alone(home, monkeypatch):
    monkeypatch.delenv(cage_roots.MEMBER_ENV, raising=False)
    assert cage_roots.bwrap_deny([]) == ([], [])
    monkeypatch.setenv(cage_roots.MEMBER_ENV, "r1")
    (home / ".gitconfig").write_text("[user]\n\tname = x\n")
    head, tail = cage_roots.bwrap_deny([str(home / "sqc_data")])
    tmpfs = [head[i + 1] for i, a in enumerate(head) if a == "--tmpfs"]
    bound = [head[i + 1] for i, a in enumerate(head) if a == "--ro-bind"]
    assert tmpfs == [t for t in cage_roots.deny_roots(cage_roots.account_homes())
                     if not t.startswith("/tmp/")]
    assert ["--remount-ro", tmpfs[0]] == tail[:2]
    if not str(home).startswith("/tmp/"):
        assert str(home / ".gitconfig") in bound and str(home / "sqc_data") in bound


def test_the_complement_never_returns_more_than_its_limit(tmp_path):
    """A root with more entries than the limit is one mask, not one per
    entry: the list travels in one environment string (128 KiB per string)."""
    root = tmp_path / "r"
    (root / "keep" / "me").mkdir(parents=True)
    for i in range(30):
        (root / f"d{i}").mkdir()
    got = cage_roots.complement([str(root)], [str(root / "keep" / "me")], limit=10)
    assert len(got) <= 10 and got == [os.path.realpath(root)]


def test_the_user_prefix_is_bound_back_as_programs_only(home, monkeypatch):
    monkeypatch.setenv(cage_roots.MEMBER_ENV, "r1")
    for part in ("bin", "lib", "share/app", "state"):
        (home / ".local" / part).mkdir(parents=True)
    head, _ = cage_roots.bwrap_deny([str(home / ".local")])
    bound = [head[i + 1] for i, a in enumerate(head) if a == "--ro-bind"]
    if not str(home).startswith("/tmp/"):
        assert str(home / ".local" / "bin") in bound and str(home / ".local" / "lib") in bound
        assert not any(b in (str(home / ".local"), str(home / ".local" / "share"),
                             str(home / ".local" / "state")) for b in bound)


def test_the_user_prefix_is_kept_as_its_programs_alone(home):
    """``~/.local`` (granted whole by ``~/.local/bin`` on PATH) is kept as
    ``bin``, ``lib`` and ``lib64``: its ``share`` and ``state`` are other
    applications' stores."""
    got = cage_roots._programs_only([str(home / ".local"), str(home / "repo")], [str(home)])
    assert got == [str(home / ".local" / p) for p in cage_roots.USER_PREFIX_PARTS] + [
        str(home / "repo")]


def test_the_operator_directories_come_from_their_one_definition(home, monkeypatch):
    from delfin.agent.swarm import launch, wave
    waves = home / "elsewhere"
    _settings(home, {"waves_root": str(waves)})
    ops = [str(p) for p in launch.operator_paths(wave.settings())]
    for p in ops:
        os.makedirs(p, exist_ok=True)
    got = cage_roots.hidden_roots()
    assert all(os.path.realpath(p) in got for p in ops) and len(ops) >= 3
    _settings(home, {"waves_root": str(waves), "hide_ops": False})
    assert cage_roots.operator_roots() == []


def test_each_home_has_its_copy_hidden_without_a_fixed_name(home, tmp_path):
    base = tmp_path / "replica"
    (base / home.name).mkdir(parents=True)
    _settings(home, {"home_copies": [str(base)]})
    got = cage_roots.home_copies()
    assert str(base / home.name) in got
    assert all(p.startswith(cage_roots.DEFAULT_HOME_COPIES[0] + "/") or
               p.startswith(str(base) + "/") for p in got)
    assert os.path.realpath(base / home.name) in cage_roots.hidden_roots()
