"""The defect corpus's own git read goes through safe_git.

``review_defects.missing_commits`` runs ``git cat-file`` against a checkout --
the repository ``rebuild_archive`` regenerates the shipped diffs from, which
on a person's machine is their own checkout. That is the case ``delfin/agent/safe_git.py`` exists for: git
run plainly executes whatever the repository's local configuration and
attributes name (fsmonitor, hooks, clean/smudge filters, textconv, an ssh
command, a credential helper) with the person's rights and outside every
cage. ``subprocess.run(["git", ...])`` is exactly the shape
``tests/test_delfins_own_git_reads_go_through_safe_git.py`` refuses.

This file drives the FUNCTION, because that module-wide invariant cannot see
a ``subprocess.run`` the corpus is never asked to execute. Both cases below
run the real ``missing_commits`` against a real temporary repository.
"""
import subprocess
import threading

from delfin.agent.swarm import review_defects


def _repo_with_one_commit(tmp_path):
    """A real git repository with exactly one commit; returns (path, sha)."""
    repo = tmp_path / "checkout"
    repo.mkdir()

    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=repo, capture_output=True, check=True, text=True,
            env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@e",
                 "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@e",
                 "HOME": str(tmp_path), "PATH": "/usr/bin:/bin"})

    git("init", "-q", ".")
    (repo / "f.txt").write_text("one\n")
    git("add", "f.txt")
    git("commit", "-q", "-m", "one")
    return repo, git("rev-parse", "HEAD").stdout.strip()


def test_the_commit_check_asks_safe_git_not_a_plain_subprocess(tmp_path, monkeypatch):
    """Every commit check is a safe_git call, and none is a bare ``subprocess``.

    Fails on the base: the commit check (then ``unresolved``) called
    ``subprocess.run(["git", "cat-file", "-e", ...])`` directly, so no
    safe_git call was recorded at all -- the repository's own configuration
    would have been honoured, including anything it names to run.
    """
    from delfin.agent import safe_git

    repo, sha = _repo_with_one_commit(tmp_path)
    asked = []
    real_run = safe_git.run
    # Only this thread's calls: a thread an earlier test of the same process
    # left running may call safe_git too (CI recorded a
    # ``rev-parse --git-dir`` on the checkout itself), and that call says
    # nothing about the commit check measured here.
    me = threading.get_ident()

    def recording_run(args, cwd, **kw):
        if threading.get_ident() == me:
            asked.append((list(args), str(cwd)))
        return real_run(args, cwd, **kw)

    monkeypatch.setattr(safe_git, "run", recording_run)
    monkeypatch.setattr(review_defects, "commits", lambda: [sha])

    assert review_defects.missing_commits(repo) == []
    assert asked == [(["cat-file", "-e", f"{sha}^{{commit}}"], str(repo))], asked


def test_a_commit_the_checkout_cannot_show_is_still_named(tmp_path, monkeypatch):
    """The answer is unchanged: a missing commit is named, never swallowed.

    The control for the case above -- it holds on the base and after, so a
    rerouted git that answered "everything is fine" would fail here rather
    than pass quietly.
    """
    repo, sha = _repo_with_one_commit(tmp_path)
    missing = "0" * 40
    monkeypatch.setattr(review_defects, "commits", lambda: [sha, missing])

    assert review_defects.missing_commits(repo) == [missing]
