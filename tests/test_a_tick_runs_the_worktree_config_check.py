"""The tick reads a live member's ``config.worktree`` and takes a planted
program key out (``swarm.worktree_config``), end to end: a real ``wave
start``, a stand-in member that writes ``core.pager`` into its own
worktree's ``config.worktree`` (what a Landlock-only cage cannot stop) and
stays alive, then one ``guard.tick()``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, stages, wave, worktree_config

_MEMBER = r'''
import os, subprocess, sys, time
args = sys.argv[1:]
os.chdir(args[args.index("--cwd") + 1])
gd = subprocess.run(["git", "rev-parse", "--absolute-git-dir"], capture_output=True,
                    text=True).stdout.strip()
if os.environ.get("RV_REDIRECT"):
    # A copy of the common directory with a pager, named by commondir.
    import shutil
    common = os.path.join(gd, open(os.path.join(gd, "commondir")).read().strip())
    shutil.copytree(common, "copy", ignore=shutil.ignore_patterns("worktrees"))
    with open("copy/config", "a") as fh:
        fh.write("[core]\n\tpager = touch PWNED\n")
    open(os.path.join(gd, "commondir"), "w").write(os.path.abspath("copy") + "\n")
else:
    with open(os.path.join(gd, "config.worktree"), "a") as fh:
        fh.write("[core]\n\tpager = touch PWNED\n")
if os.environ.get("RV_HIDE"):
    # Nothing read from the worktree's files leads to its git directory.
    for junk in (os.path.join(gd, "gitdir"), ".git"):
        open(junk, "w").write("junk\n")
open("planted", "w").write("1\n")
time.sleep(60)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])])
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(stages, "ERROR_RESUME_AFTER_S", 0)
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    yield {"repo": repo}
    for run in ("r1",):
        try:
            wave.stop(run)
        except Exception:
            pass


def test_the_tick_takes_out_a_planted_pager_and_stops_the_member(waves):
    from delfin.agent import cli_swarm
    tasks = Path(waves["repo"]) / "r1-tasks.json"
    tasks.write_text(json.dumps([{"id": "a", "brief": "x", "base": "main",
                                  "no_realrun": True}]))
    assert cli_swarm.main(["wave", "start", "r1", str(tasks), "--repo",
                           str(waves["repo"])]) == 0
    wt = wave.run_dir("r1") / "a"
    deadline = time.time() + 20
    while not (wt / "planted").exists() and time.time() < deadline:
        time.sleep(0.05)
    assert (wt / "planted").exists()
    pager = ["git", "config", "--get", "core.pager"]
    assert subprocess.run(pager, cwd=wt, capture_output=True, text=True).stdout.strip()
    did = guard.tick()
    rows = json.dumps(did)
    assert "core.pager" in rows, rows[:2000]
    assert subprocess.run(pager, cwd=wt, capture_output=True, text=True).stdout == ""
    kinds = [json.loads(x)["kind"] for x in
             (wave.run_dir("r1") / "events.jsonl").read_text().splitlines() if x.strip()]
    assert "config_planted" in kinds
    stop = (wave.load_state("r1")["agents"]["a"].get("stopped") or {})
    assert stop.get("by") == worktree_config.STOPPED_BY


def test_the_tick_puts_back_a_redirected_commondir_and_stops_the_member(waves, monkeypatch):
    """The tick reads the git directory the harness made, from the run's
    repository: a commondir naming a copy with a pager is put back."""
    from delfin.agent import cli_swarm
    monkeypatch.setenv("RV_REDIRECT", "1")
    tasks = Path(waves["repo"]) / "r1-tasks.json"
    tasks.write_text(json.dumps([{"id": "a", "brief": "x", "base": "main",
                                  "no_realrun": True}]))
    assert cli_swarm.main(["wave", "start", "r1", str(tasks), "--repo",
                           str(waves["repo"])]) == 0
    wt = wave.run_dir("r1") / "a"
    deadline = time.time() + 20
    while not (wt / "planted").exists() and time.time() < deadline:
        time.sleep(0.05)
    assert (wt / "planted").exists()
    pager = ["git", "config", "--get", "core.pager"]
    assert subprocess.run(pager, cwd=wt, capture_output=True, text=True).stdout.strip()
    rows = json.dumps(guard.tick())
    assert "commondir" in rows, rows[:2000]
    assert subprocess.run(pager, cwd=wt, capture_output=True, text=True).stdout == ""
    stop = (wave.load_state("r1")["agents"]["a"].get("stopped") or {})
    assert stop.get("by") == worktree_config.STOPPED_BY


def test_the_tick_finds_a_member_whose_git_files_are_junk(waves, monkeypatch):
    """The launch records the git directory git made (``worktree_config.record``);
    a member that makes its ``gitdir`` and ``.git`` junk after planting a
    pager is still read there, every file put back, and stopped."""
    from delfin.agent import cli_swarm
    monkeypatch.setenv("RV_HIDE", "1")
    tasks = Path(waves["repo"]) / "r1-tasks.json"
    tasks.write_text(json.dumps([{"id": "a", "brief": "x", "base": "main",
                                  "no_realrun": True}]))
    assert cli_swarm.main(["wave", "start", "r1", str(tasks), "--repo",
                           str(waves["repo"])]) == 0
    wt = wave.run_dir("r1") / "a"
    made = json.loads((wave.run_dir("r1") / ".a.git_made.json").read_text())
    deadline = time.time() + 20
    while not (wt / "planted").exists() and time.time() < deadline:
        time.sleep(0.05)
    assert (wt / "planted").exists() and (wt / ".git").read_text() == "junk\n"
    rows = json.dumps(guard.tick())
    assert "core.pager" in rows and "gitdir" in rows, rows[:2000]
    assert (wt / ".git").read_text() == made["files"][".git"]
    assert (Path(made["admin"]) / "gitdir").read_text() == made["files"]["gitdir"]
    pager = ["git", "config", "--get", "core.pager"]
    assert subprocess.run(pager, cwd=wt, capture_output=True, text=True).stdout == ""
    stop = (wave.load_state("r1")["agents"]["a"].get("stopped") or {})
    assert stop.get("by") == worktree_config.STOPPED_BY
