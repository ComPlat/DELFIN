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

    def fake_git(repo, *args, cwd=None, env=None):
        calls.append(args)
        if "--get" in args:
            return "true"
        raise AssertionError("a write was attempted for a value already set")

    monkeypatch.setattr(wave, "_git", fake_git)
    wave._git_config_set(tmp_path, "extensions.worktreeConfig", "true")
    assert calls == [("config", "--local", "--get", "extensions.worktreeConfig")]


def test_a_busy_config_is_tried_again_until_it_is_free(monkeypatch, tmp_path):
    writes = []
    pauses = []

    def fake_git(repo, *args, cwd=None, env=None):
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
    def fake_git(repo, *args, cwd=None, env=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        raise _busy(args)

    monkeypatch.setattr(wave, "_git", fake_git)
    with pytest.raises(subprocess.CalledProcessError):
        wave._git_config_set(tmp_path, "k.v", "x", sleep=lambda s: None)


def test_any_other_config_failure_raises_at_once(monkeypatch, tmp_path):
    writes = []

    def fake_git(repo, *args, cwd=None, env=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        writes.append(args)
        raise subprocess.CalledProcessError(3, args, "", "error: invalid key\n")

    monkeypatch.setattr(wave, "_git", fake_git)
    with pytest.raises(subprocess.CalledProcessError):
        wave._git_config_set(tmp_path, "k.v", "x", sleep=lambda s: None)
    assert len(writes) == 1


def test_the_shared_config_write_offers_no_worktree_scope(monkeypatch, tmp_path):
    """A member worktree's key goes through ``worktree_config`` (a link the
    member planted at ``config.worktree`` is never written through); this
    write only knows the repository's own ``--local`` scope."""
    calls = []

    def fake_git(repo, *args, cwd=None, env=None):
        calls.append(args)
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        return ""

    monkeypatch.setattr(wave, "_git", fake_git)
    with pytest.raises(TypeError):
        wave._git_config_set(tmp_path, "remote.origin.pushurl", "nowhere",
                             cwd=tmp_path / "wt", worktree=True)
    assert calls == []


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

    def counting(repo, *args, cwd=None, env=None):
        if args[:1] == ("config",) and "--get" not in args:
            writes.append(args)
        return real(repo, *args, cwd=cwd, env=env)

    monkeypatch.setattr(wave, "_git", counting)
    wave.start("k3", [_task("b", "prmd")], waves["repo"], wait=False)
    _wait_ended("k3", "b")
    # The repository-wide key was set by the first member; the second start
    # writes only its own worktree's push URL, never the shared .git/config:
    # into a private copy (``--file``) that worktree_config renames into place.
    assert writes and all(w[1] == "--file" for w in writes), writes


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
    """Asserted on the ``git -C <repository>`` token itself: the run dir's
    absolute path already contained the repository's, so a substring check
    passed on a script that never resolved "." (review 2026-12-08)."""
    repo = tmp_path / "repo"
    (repo / "tests").mkdir(parents=True)
    monkeypatch.chdir(repo)
    got = _slurm(monkeypatch, ".", str(repo / "run"))
    assert f"-C {repo.resolve()} " in got["text"] or \
        f"-C '{repo.resolve()}'" in got["text"], got["text"]


def test_without_a_run_dir_the_job_files_go_outside_the_repository(monkeypatch,
                                                                  tmp_path):
    """The job's own files are state, so they are not in the checkout."""
    repo = tmp_path / "repo"
    (repo / "tests").mkdir(parents=True)
    monkeypatch.chdir(repo)
    got = _slurm(monkeypatch, str(repo), None)
    run_dir = got["run_dir"].resolve()
    assert repo.resolve() not in run_dir.parents, (
        f"the default run dir was put inside the repository: {run_dir}")
    assert run_dir.parent.name == "hpc_tests"
    assert run_dir.name.startswith("main-")


# -- review 2026-12-08 ---------------------------------------------------------------

def test_an_unreadable_task_list_is_refused_not_replaced(tmp_path):
    """A list that exists but cannot be parsed is not an empty one: replacing
    it dropped every task the run had -- the loss this PR fixes."""
    (tmp_path / "tasks.json").write_text("{not json")
    with pytest.raises(wave.WaveError):
        wave._merged_task_list(tmp_path, [{"id": "c"}], {})
    assert (tmp_path / "tasks.json").read_text() == "{not json"


def test_a_global_worktree_config_does_not_hide_the_repositorys_missing_key(
        tmp_path, monkeypatch):
    """An unscoped --get also reads ~/.gitconfig: a global
    extensions.worktreeConfig=true made the write look done, the repository
    never got the key, and every --worktree write then failed."""
    home = tmp_path / "home"
    home.mkdir()
    (home / ".gitconfig").write_text("[extensions]\n\tworktreeConfig = true\n")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    wave._git_config_set(repo, "extensions.worktreeConfig", "true")
    local = subprocess.run(["git", "-C", str(repo), "config", "--local", "--get",
                            "extensions.worktreeConfig"],
                           capture_output=True, text=True)
    assert local.stdout.strip() == "true", local


def test_the_config_write_reads_git_in_its_own_english(monkeypatch, tmp_path):
    """The busy message is matched in English; a translated one never
    retried. The write asks git for LC_ALL=C."""
    seen = []

    def fake_git(repo, *args, cwd=None, env=None):
        if "--get" in args:
            raise subprocess.CalledProcessError(1, args, "", "")
        seen.append(env)
        return ""

    monkeypatch.setattr(wave, "_git", fake_git)
    wave._git_config_set(tmp_path, "k.v", "x")
    assert seen == [{"LC_ALL": "C"}]


def test_both_task_list_writers_use_the_one_atomic_write(tmp_path, monkeypatch):
    """start and add_tasks write tasks.json through ``_write_task_list``
    (``state_file.write_json_atomic``); add_tasks kept a temp-then-rename of
    its own and read outside the lock."""
    written = []
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path)
    monkeypatch.setattr(wave, "_write_task_list",
                        lambda d, tasks: written.append([t["id"] for t in tasks]))
    monkeypatch.setattr(wave, "validate_tasks", lambda tasks: tasks)
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    (tmp_path / "tasks.json").write_text(json.dumps([{"id": "a"}]))
    wave.add_tasks("r", [{"id": "b"}])
    assert written == [["a", "b"]]

