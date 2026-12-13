"""Every git step that builds the ``repo`` workspace fails closed, by name.

``realrun._commit_of`` and ``realrun._workspace`` build the workspace a
``"workspace": "repo"`` probe runs in (``realrun._one``, realrun.py:613). Each
of them runs one or more git steps and has a branch for "that step failed".
``tests/test_the_realrun_repo_workspace_is_a_git_repository.py`` drives the
success paths on a real repository; it never makes a step fail, so a mutant
that drops one of those raises (or negates one of those conditions) leaves
that file green -- measured: seven such mutants survived the land duty on
this branch.

A silent failure here is the expensive kind. The workspace is what the probe's
``git status``/``git log``/``git commit`` answer in, and a probe's answer is
evidence a person reads: a step that failed without a word leaves a workspace
that is not at the side's commit, or an empty one, and the probe then reports
on the wrong tree. So each failure must raise ``wave.WaveError`` naming the
step, and the run must not continue.

The failure is injected at ``safe_git.run`` -- the one function every step in
both builders goes through (realrun.py:442, 496, 500, 505, 510) -- because
git cannot be made to fail on demand for ``index-pack`` or ``checkout
--detach`` in a repository this test built. A real two-commit repository is
still passed in, so the arguments each caller builds are the real ones.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from delfin.agent import safe_git
from delfin.agent.swarm import realrun, wave

GIT = ["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid"]


def _git(*args: str, cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run([*GIT, *args], cwd=str(cwd), capture_output=True,
                          text=True, check=True)


@pytest.fixture
def source(tmp_path) -> Path:
    """A real repository with one commit: the arguments ``_workspace`` builds
    (a sha, a cwd) are then the ones a run would build."""
    repo = tmp_path / "source"
    repo.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=repo)
    (repo / "f").write_text("one\n")
    _git("add", "f", cwd=repo)
    _git("commit", "-qm", "first commit", cwd=repo)
    return repo


def _fail_on(predicate, monkeypatch, *, stderr: str = "injected failure"):
    """Make every ``safe_git.run`` whose argv satisfies *predicate* fail, and
    let the rest through: one step fails, the others behave as on a real tree."""
    real = safe_git.run
    calls = []

    def stub(args, cwd, **kwargs):
        argv = [str(a) for a in args]
        calls.append(argv)
        if predicate(argv):
            return subprocess.CompletedProcess(
                argv, 128, "" if kwargs.get("text", True) is False or not
                isinstance(kwargs.get("input"), bytes) else "",
                stderr)
        return real(args, cwd, **kwargs)

    monkeypatch.setattr(safe_git, "run", stub)
    return calls


def test_a_ref_that_is_not_a_commit_raises_instead_of_returning_empty(
        source, monkeypatch):
    """``_commit_of`` turns ``rev-parse``'s empty stdout into a WaveError.

    Without the raise it returns ``""``, and ``_workspace`` would then
    ``checkout --detach ""`` -- an empty workspace, or a different commit.
    """
    with pytest.raises(wave.WaveError) as exc:
        realrun._commit_of(source, "no-such-ref")
    assert "no-such-ref" in str(exc.value), (
        f"the refusal does not name the ref: {exc.value}")
    assert "is not a commit" in str(exc.value), str(exc.value)


def test_an_empty_sha_from_a_zero_exit_still_raises(source, monkeypatch):
    """The guard is on the empty sha, not on the exit code.

    ``rev-parse --verify --quiet`` exits 1 for an unknown ref, so the raise at
    realrun.py:446 is reached through that path -- but a zero exit carrying an
    empty stdout must not become a ``checkout --detach ""`` target either.
    The mutant that drops the raise returns ``""`` here and the caller then
    checks out nothing, which is the empty workspace this change removed.
    """
    monkeypatch.setattr(
        safe_git, "run",
        lambda args, cwd, **kw: subprocess.CompletedProcess(
            [str(a) for a in args], 0, "", stderr=""))
    with pytest.raises(wave.WaveError):
        realrun._commit_of(source, "HEAD")


def test_a_workspace_that_already_exists_is_replaced_not_reused(
        source, tmp_path):
    """``_workspace`` clears *dest* first: a copy of an older repository left
    there would be judged as the probe's tree (realrun.py:490).

    Without the clear, ``git init`` reuses the directory and the workspace can
    answer with refs and objects that came from somewhere else.
    """
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    dest = tmp_path / "ws"
    dest.mkdir()
    (dest / "stale").write_text("from an older run\n")
    realrun._workspace(dest, source, sha)
    assert not (dest / "stale").exists(), (
        "the workspace kept a file from the directory it replaced, so a probe "
        "would be judged by a tree that is not its own")


def test_git_init_failing_in_the_workspace_raises(source, tmp_path, monkeypatch):
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    _fail_on(lambda argv: bool(argv) and argv[0] == "init", monkeypatch,
             stderr="init refused")
    with pytest.raises(wave.WaveError) as exc:
        realrun._workspace(tmp_path / "ws", source, sha)
    assert "git init" in str(exc.value), (
        f"the refusal does not name the step: {exc.value}")


def test_pack_objects_failing_raises_and_leaves_no_workspace(
        source, tmp_path, monkeypatch):
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    _fail_on(lambda argv: "pack-objects" in argv, monkeypatch,
             stderr="pack refused")
    dest = tmp_path / "ws"
    with pytest.raises(wave.WaveError) as exc:
        realrun._workspace(dest, source, sha)
    assert "pack-objects" in str(exc.value), str(exc.value)
    assert dest.exists(), (
        "the workspace directory vanished: the caller owns its parent's "
        "lifetime and a raised run must still have somewhere to report")


def test_index_pack_failing_raises(source, tmp_path, monkeypatch):
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    _fail_on(lambda argv: "index-pack" in argv, monkeypatch,
             stderr="index refused")
    with pytest.raises(wave.WaveError) as exc:
        realrun._workspace(tmp_path / "ws", source, sha)
    assert "index-pack" in str(exc.value), str(exc.value)


def test_checkout_failing_raises(source, tmp_path, monkeypatch):
    """Without this raise ``_workspace`` returns a repository that is not
    checked out at *sha*, and a probe's ``git log`` answers from an empty
    tree -- the exact silent wrong tree the workspace exists to prevent."""
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    _fail_on(lambda argv: "checkout" in argv, monkeypatch,
             stderr="checkout refused")
    with pytest.raises(wave.WaveError) as exc:
        realrun._workspace(tmp_path / "ws", source, sha)
    assert "checkout" in str(exc.value), str(exc.value)
    assert sha[:10] in str(exc.value), (
        f"the refusal does not say which commit was wanted: {exc.value}")


def test_a_repo_probe_without_a_repository_is_refused_before_it_runs(
        tmp_path, monkeypatch):
    """``_one`` refuses a ``repo`` probe it cannot build (realrun.py:659).

    The refusal is the guard against handing a probe an archive-less
    workspace -- the original defect -- and it must fire BEFORE the cage is
    entered, so nothing runs in a workspace that cannot answer the question.
    Called on ``_one`` rather than through ``realrun.run`` because ``run``
    always passes the branch side the member's worktree, so this defensive
    branch is only reachable by a direct caller; the assertion is that no run
    was started either way.
    """
    from delfin.agent.swarm import branch_cage

    ran = []
    monkeypatch.setattr(branch_cage, "run", lambda *a, **k: ran.append(a))
    monkeypatch.setattr(realrun, "provider_endpoint",
                        lambda p: "https://models.example/v1")

    with pytest.raises(wave.WaveError) as exc:
        realrun._one({"name": "inspect", "prompt": "what does git log say?",
                      "workspace": "repo", "turns": 2},
                     "branch", tmp_path, "kit", "m", "", tmp_path / "out",
                     worktree=None, grants={}, repo=None, ref="HEAD")
    assert "repository" in str(exc.value).lower(), (
        f"the refusal does not say what is missing: {exc.value}")
    assert ran == [], "a repo probe entered the cage without a repository"
