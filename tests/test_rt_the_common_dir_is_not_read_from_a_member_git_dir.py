"""A run's repository path may lie in a member's worktree. The harness's
common git directory for it comes from git (pinned by ``git_env``), never
from a ``.git`` directory the member put in place of its ``.git`` file;
and a NUL byte in a registration's ``gitdir`` reads as no registration."""
import json
import subprocess

from delfin.agent.swarm import ref_guard


def _sh(cwd, *a):
    return subprocess.run(["git", *a], cwd=cwd, check=True,
                          capture_output=True, text=True).stdout


def test_a_planted_git_directory_is_not_the_common_dir(tmp_path):
    origin = tmp_path / "origin"
    origin.mkdir()
    _sh(origin, "init", "-q", "-b", "main")
    _sh(origin, "-c", "user.name=a", "-c", "user.email=a@b",
        "commit", "-q", "--allow-empty", "-m", "x")
    run = tmp_path / "runs" / "A"
    run.mkdir(parents=True)
    wt = run / "t1"
    _sh(origin, "worktree", "add", "-q", "-b", "wave/A/t1", str(wt))
    (run / "state.json").write_text(json.dumps(
        {"repo": str(origin), "agents": {"t1": {"worktree": str(wt)}}}))
    real = (origin / ".git").resolve()
    assert ref_guard._common(str(wt)) == real
    (wt / ".git").unlink()                     # the member's own .git directory
    planted = wt / ".git"
    (planted / "refs" / "heads").mkdir(parents=True)
    (planted / "objects").mkdir()
    (planted / "HEAD").write_text("ref: refs/heads/main\n")
    assert ref_guard._common(str(wt)) != planted.resolve()


def test_a_nul_byte_in_a_gitdir_reads_as_no_registration(tmp_path):
    d = tmp_path / "worktrees" / "t1"
    d.mkdir(parents=True)
    (d / "gitdir").write_bytes(b"/x/\x00/.git\n")
    assert ref_guard._names(d) is None
