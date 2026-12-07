"""A wave keeps working while its members' cages hold ``.git/config``.

Field case 2026-12-07 (run gibbs, bwUniCluster login node, Lustre):

* every caged member command read-only-binds a stand-in over the
  repository's ``.git/config``; while one runs, the host's ``git config``
  write fails with "Device or resource busy". ``_launch`` rewrote
  ``extensions.worktreeConfig`` on EVERY start, so queued members could
  not start for 40 minutes while one member sat in a caged ``sleep``;
* a ``wave start <run> <one-task.json>`` on that running run replaced its
  ``tasks.json`` with the one task, and ``status`` showed 1 of 6 members;
* the tick loop printed through a block buffer, so behind ``| tee`` a live
  tick looked hung for an hour;
* ``test-on-slurm .`` rendered the relative repository into the job, which
  failed on the node before any test ran, and without ``--run-dir`` every
  job left its files in the caller's worktree root.
"""
from __future__ import annotations

import argparse
import json
import subprocess

import pytest

from delfin.agent import slurm_tests
from delfin.agent.swarm import guard, wave
from test_a_wave_is_run_through_delfin import _task, _wait_ended, waves  # noqa: F401


def _busy(cmd):
    return subprocess.CalledProcessError(
        255, cmd, "", "error: could not write config file .git/config: "
                      "Device or resource busy\n")


# -- the configuration write -------------------------------------------------------

def test_a_value_already_set_is_not_written_again(monkeypatch, tmp_path):
    calls = []

    def fake_git(repo, *args, cwd=None):
        calls.append(args)
        if "--get" in args:
            return "true"
        raise AssertionError("a write was attempted for a value already set")

    monkeypatch.setattr(wave, "_git", fake_git)
    wave._git_config_set(tmp_path, "extensions.worktreeConfig", "true")
    assert calls == [("config", "--get", "extensions.worktreeConfig")]


def test_a_busy_config_is_tried_again_until_it_is_free(monkeypatch, tmp_path):
    writes = []
    pauses = []

    def fake_git(repo, *args, cwd=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")   # unset
        writes.append(args)
        if len(writes) < 3:
            raise _busy(args)
        return ""

    monkeypatch.setattr(wave, "_git", fake_git)
    wave._git_config_set(tmp_path, "extensions.worktreeConfig", "true",
                         sleep=pauses.append)
    assert len(writes) == 3
    assert pauses == [wave._CONFIG_BUSY_PAUSE_S] * 2


def test_a_config_that_stays_busy_still_raises(monkeypatch, tmp_path):
    def fake_git(repo, *args, cwd=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        raise _busy(args)

    monkeypatch.setattr(wave, "_git", fake_git)
    with pytest.raises(subprocess.CalledProcessError):
        wave._git_config_set(tmp_path, "k.v", "x", sleep=lambda s: None)


def test_any_other_config_failure_raises_at_once(monkeypatch, tmp_path):
    writes = []

    def fake_git(repo, *args, cwd=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        writes.append(args)
        raise subprocess.CalledProcessError(3, args, "", "error: invalid key\n")

    monkeypatch.setattr(wave, "_git", fake_git)
    with pytest.raises(subprocess.CalledProcessError):
        wave._git_config_set(tmp_path, "k.v", "x", sleep=lambda s: None)
    assert len(writes) == 1


def test_a_worktree_key_is_read_and_written_in_the_worktree_scope(monkeypatch, tmp_path):
    calls = []

    def fake_git(repo, *args, cwd=None):
        calls.append((args, cwd))
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        return ""

    monkeypatch.setattr(wave, "_git", fake_git)
    wt = tmp_path / "wt"
    wave._git_config_set(tmp_path, "remote.origin.pushurl", "nowhere", cwd=wt, worktree=True)
    assert calls == [(("config", "--worktree", "--get", "remote.origin.pushurl"), wt),
                     (("config", "--worktree", "remote.origin.pushurl", "nowhere"), wt)]


# -- the run's task list -------------------------------------------------------------

def _ids(run):
    return [t["id"] for t in json.loads((wave.run_dir(run) / "tasks.json").read_text())]


def test_a_start_with_one_new_task_keeps_the_runs_other_tasks(waves):  # noqa: F811
    wave.start("k1", [_task("a", "prmd"), _task("b", "prmd")], waves["repo"], wait=False)
    _wait_ended("k1", "a")
    _wait_ended("k1", "b")
    wave.start("k1", [_task("c", "prmd")], waves["repo"], wait=False)
    assert _ids("k1") == ["a", "b", "c"]
    _wait_ended("k1", "c")
    assert {m["id"] for m in wave.status("k1")["members"]} == {"a", "b", "c"}


def test_a_started_task_keeps_the_brief_it_was_started_with(waves):  # noqa: F811
    wave.start("k2", [_task("a", "prmd")], waves["repo"], wait=False)
    _wait_ended("k2", "a")
    wave.start("k2", [_task("a", "prmd changed")], waves["repo"], wait=False)
    tasks = json.loads((wave.run_dir("k2") / "tasks.json").read_text())
    assert [t["brief"] for t in tasks] == ["prmd"]


def test_an_unstarted_task_takes_the_new_definition(tmp_path):
    d = tmp_path
    (d / "tasks.json").write_text(json.dumps([{"id": "a", "brief": "old"},
                                              {"id": "b", "brief": "old"}]))
    merged = wave._merged_task_list(d, [{"id": "b", "brief": "new"}], agents={"a": {}})
    assert merged == [{"id": "a", "brief": "old"}, {"id": "b", "brief": "new"}]


def test_a_new_run_writes_the_given_list(tmp_path):
    assert wave._merged_task_list(tmp_path, [{"id": "a", "brief": "x"}], agents={}) \
        == [{"id": "a", "brief": "x"}]


def test_a_member_start_does_not_rewrite_a_set_worktree_config(waves, monkeypatch):  # noqa: F811
    wave.start("k3", [_task("a", "prmd")], waves["repo"], wait=False)
    _wait_ended("k3", "a")
    real = wave._git
    writes = []

    def counting(repo, *args, cwd=None):
        if args[:1] == ("config",) and "--get" not in args:
            writes.append(args)
        return real(repo, *args, cwd=cwd)

    monkeypatch.setattr(wave, "_git", counting)
    wave.start("k3", [_task("b", "prmd")], waves["repo"], wait=False)
    _wait_ended("k3", "b")
    # The repository-wide key was set by the first member; the second start
    # writes only its own worktree's push URL, never the shared .git/config.
    assert all("--worktree" in w for w in writes), writes


# -- the tick's output ---------------------------------------------------------------

def test_the_tick_loop_flushes_every_line(monkeypatch):
    seen = []
    monkeypatch.setattr(guard, "tick", lambda: {"runs": {}})
    monkeypatch.setattr("builtins.print", lambda *a, **k: seen.append(k))
    guard.loop(1, ticks=1, sleep=lambda s: None)
    assert seen and all(k.get("flush") is True for k in seen)


# -- test-on-slurm -------------------------------------------------------------------

def _slurm(monkeypatch, repo, run_dir):
    captured = {}

    def fake_submit(job_text, run_dir, **kw):
        captured["text"], captured["run_dir"] = job_text, run_dir
        return "4242"

    monkeypatch.setattr(slurm_tests, "submit", fake_submit)
    args = argparse.Namespace(repo=repo, ref="main", partition="cpu", minutes=10,
                              tests=["tests/test_x.py"], run_dir=run_dir)
    assert slurm_tests.cmd_test_on_slurm(args) == 0
    return captured


def test_a_relative_repository_is_rendered_as_an_absolute_path(monkeypatch, tmp_path):
    repo = tmp_path / "repo"
    (repo / "tests").mkdir(parents=True)
    monkeypatch.chdir(repo)
    got = _slurm(monkeypatch, ".", str(repo / "run"))
    assert str(repo.resolve()) in got["text"]


def test_without_a_run_dir_the_job_files_go_under_the_ignored_delfin_dir(monkeypatch, tmp_path):
    repo = tmp_path / "repo"
    (repo / "tests").mkdir(parents=True)
    monkeypatch.chdir(repo)
    got = _slurm(monkeypatch, str(repo), None)
    run_dir = got["run_dir"].resolve()
    assert run_dir.parent == (repo / ".delfin" / "hpc_tests").resolve()
    assert run_dir.name.startswith("main-")
