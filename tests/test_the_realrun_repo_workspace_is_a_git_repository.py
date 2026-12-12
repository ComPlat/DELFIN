"""A probe's ``repo`` workspace is a real git repository at the member's commit.

``scratch/realrun.json`` lets a probe ask for ``"workspace": "repo"``: the
member's change is then run where the repository is (``realrun._one``,
realrun.py:566). That workspace was a ``git archive`` unpacked into a plain
directory, and an archive carries no ``.git`` -- so a probe whose task is
about the repository itself ("what does ``git log -1`` say", "is the tree
dirty", "commit your fix") failed there for a reason that has nothing to do
with the member's change. Measured on 0b423a7f by running the two commands in
a ``git archive`` copy: ``git status`` and ``git log -1`` both exit 128 with
``fatal: not a git repository`` while the same commands succeed in a checkout.

What this pins:

* the workspace the probe gets is a repository at the side's own commit --
  ``git status``, ``git log -1``, ``git rev-parse HEAD`` all answer, and the
  commit the probes' code copy was cut from is HEAD there;
* it is ISOLATED from the member's repository: the base side is built from
  the main checkout, the branch side from the member's tree, and neither
  build gives it a remote, a ref, or an object store the member's repository
  shares. A ref update inside it (the normal commit path) leaves every
  branch and tag of the source exactly where it was;
* it can be copied (``cp -a``) to where a probe runs, and still answers --
  an absolute path recorded in it would make the copy point at the original.

The claim is about what ``_workspace`` builds, so the test drives
``realrun._workspace`` (the function ``_one`` calls) on a real two-commit
repository, then runs the commands in the result. It is not about the cage,
so it needs no ``bwrap``: no host is asked what it has installed.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import realrun

GIT = ["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid"]


def _git(*args: str, cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run([*GIT, *args], cwd=str(cwd), capture_output=True,
                          text=True, check=True)


@pytest.fixture
def source(tmp_path) -> Path:
    """A repository with two commits on ``main`` and a second branch, the
    shape a member's tree has: the branch side is fetched from a worktree-ish
    path, the base side from the checkout itself."""
    repo = tmp_path / "source"
    repo.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=repo)
    (repo / "f").write_text("one\n")
    _git("add", "f", cwd=repo)
    _git("commit", "-qm", "first commit", cwd=repo)
    (repo / "g").write_text("two\n")
    _git("add", "g", cwd=repo)
    _git("commit", "-qm", "second commit", cwd=repo)
    return repo


def _state(repo: Path) -> dict:
    """Every ref and tag of *repo*, plus HEAD -- what a fetch could move."""
    refs = _git("for-each-ref", "--format=%(refname) %(objectname)", cwd=repo)
    return {"refs": refs.stdout, "head": _git("rev-parse", "HEAD", cwd=repo).stdout}


def test_the_repo_workspace_answers_git_status_and_log(source, tmp_path):
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    ws = tmp_path / "ws"
    realrun._workspace(ws, source, sha)

    status = subprocess.run(["git", "status", "--porcelain"], cwd=str(ws),
                            capture_output=True, text=True)
    assert status.returncode == 0, (
        f"git status failed in the repo workspace ({status.returncode}): "
        f"{status.stderr.strip()[:300]}")
    assert status.stdout == "", f"the fresh checkout is not clean: {status.stdout!r}"

    log = subprocess.run(["git", "log", "-1", "--format=%s"], cwd=str(ws),
                         capture_output=True, text=True)
    assert log.returncode == 0, (
        f"git log -1 failed in the repo workspace ({log.returncode}): "
        f"{log.stderr.strip()[:300]}")
    assert log.stdout.strip() == "second commit", log.stdout

    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(ws),
                          capture_output=True, text=True)
    assert head.stdout.strip() == sha, (
        "the workspace is not at the commit the probe's code was cut from")


def test_the_repo_workspace_keeps_the_whole_history(source, tmp_path):
    """A probe may ask about history ("how many commits touched x"), and a
    one-commit repository would answer a different question."""
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    ws = tmp_path / "ws"
    realrun._workspace(ws, source, sha)
    count = subprocess.run(["git", "rev-list", "--count", "HEAD"], cwd=str(ws),
                           capture_output=True, text=True)
    assert count.stdout.strip() == "2", (
        f"the workspace history is {count.stdout.strip()!r} commits, "
        "not the source's 2")


def test_the_repo_workspace_is_isolated_from_the_members_repository(source, tmp_path):
    """The control: a ref update inside the workspace must not reach the
    member's repository. Anything a probe commits (the normal commit path the
    task asks for) stays in its own object store."""
    before = _state(source)
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    ws = tmp_path / "ws"
    realrun._workspace(ws, source, sha)

    remotes = subprocess.run(["git", "remote"], cwd=str(ws), capture_output=True,
                             text=True)
    assert remotes.returncode == 0 and remotes.stdout.strip() == "", (
        f"the workspace has a remote ({remotes.stdout.strip()!r}): a push "
        "from inside it could reach a repository outside")
    refs = subprocess.run(["git", "for-each-ref"], cwd=str(ws), capture_output=True,
                          text=True)
    assert refs.stdout.strip() == "", (
        "the workspace carries refs of its own (a push destination, or the "
        f"source's branches): {refs.stdout.strip()[:200]}")

    # The normal commit path, inside the workspace: a branch and a commit.
    _git("checkout", "-q", "-b", "probe-work", cwd=ws)
    (ws / "answer.txt").write_text("the probe's work\n")
    _git("add", "answer.txt", cwd=ws)
    _git("commit", "-qm", "the probe's commit", cwd=ws)

    after = _state(source)
    assert after == before, (
        "a commit in the probe's workspace moved the member's repository: "
        f"{before!r} -> {after!r}")


def test_the_repo_workspace_survives_being_copied_where_the_probe_runs(source, tmp_path):
    """``_one`` builds the code copy under a temporary directory and copies it
    (``cp -a``) into the probe's workspace. A repository whose object store or
    gitdir is recorded as an absolute path elsewhere would still answer in
    place and break in the copy, so the copy is what is checked."""
    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    built = tmp_path / "built"
    realrun._workspace(built, source, sha)
    copied = tmp_path / "copied"
    subprocess.run(["cp", "-a", f"{built}/.", str(copied)], check=True)

    log = subprocess.run(["git", "log", "-1", "--format=%s"], cwd=str(copied),
                         capture_output=True, text=True)
    assert log.returncode == 0, (
        f"the copied workspace is not a repository ({log.returncode}): "
        f"{log.stderr.strip()[:300]}")
    assert log.stdout.strip() == "second commit", log.stdout


def test_a_repo_probe_is_handed_a_workspace_git_answers_in(source, tmp_path, monkeypatch):
    """The entry point, not just the builder: ``realrun.run`` is what the stage
    calls. The cage is replaced by a recorder that plays the probe's part --
    it runs the two commands in the workspace it was handed -- so this needs
    no ``bwrap`` and asks no host what it has installed.

    Both sides are checked: the base side from the operator's checkout, the
    branch side from the member's tree, each at its own commit.
    """
    import json

    from delfin.agent.swarm import branch_cage, wave

    main = tmp_path / "main"
    member = tmp_path / "member"
    for d in (main, member):
        d.mkdir()
        _git("init", "-q", "--template=", "-b", "main", cwd=d)
        (d / "f").write_text("one\n")
        _git("add", "f", cwd=d)
        _git("commit", "-qm", "the base commit", cwd=d)
    (member / "g").write_text("two\n")
    _git("add", "g", cwd=member)
    _git("commit", "-qm", "the member's commit", cwd=member)
    base_sha = _git("rev-parse", "HEAD", cwd=main).stdout.strip()
    head_sha = _git("rev-parse", "HEAD", cwd=member).stdout.strip()

    (member / "scratch").mkdir()
    (member / "scratch" / "realrun.json").write_text(json.dumps({"probes": [
        {"name": "git-answer", "prompt": "what does git log -1 say",
         "workspace": "repo"}]}))
    state = {"agents": {"m1": {"worktree": str(member),
                               "task": {"model": "m", "provider": "kit",
                                        "base": "main"}}},
             "repo": str(main)}
    seen: list[dict] = []

    def fake_archive(repo, ref, dest):
        # The code copy itself is not what this test judges: give it a package
        # so the "import from there" check has something to read.
        (dest / "delfin").mkdir(parents=True)
        (dest / "delfin" / "__init__.py").write_text("")

    def cage(cmd, **kw):
        ws = Path(kw["worktree"])
        if any("delfin.__file__" in str(c) for c in cmd):
            code = kw["base_env"]["PYTHONPATH"]
            return subprocess.CompletedProcess(
                cmd, 0, str(Path(code) / "delfin" / "__init__.py"), "")
        # The chat call is the probe itself: it plays the part of a member
        # asking git about the repository it was given.
        seen.append({
            "ws": str(ws),
            "status": subprocess.run(["git", "status", "--porcelain"], cwd=ws,
                                     capture_output=True, text=True),
            "log": subprocess.run(["git", "log", "-1", "--format=%s"], cwd=ws,
                                  capture_output=True, text=True),
            "head": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ws,
                                   capture_output=True, text=True),
        })
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(wave, "load_state", lambda name: state)
    monkeypatch.setattr(wave, "settings", lambda: {"realrun_grants": {}})
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    monkeypatch.setattr(realrun, "_archive", fake_archive)
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: "https://models.example/v1")
    monkeypatch.setattr(branch_cage, "run", cage)

    realrun.run("w-rrg", "m1")

    assert len(seen) == 2, "one probe on the base, one on the branch"
    for got in seen:
        assert got["status"].returncode == 0, (
            f"git status failed in the workspace the probe was given "
            f"({got['status'].returncode}): {got['status'].stderr.strip()[:300]}")
        assert got["log"].returncode == 0, (
            f"git log -1 failed in the workspace the probe was given "
            f"({got['log'].returncode}): {got['log'].stderr.strip()[:300]}")
        assert got["ws"].endswith("/ws"), got["ws"]
    assert [g["head"].stdout.strip() for g in seen] == [base_sha, head_sha], (
        "the base probe must see the base commit and the branch probe the "
        f"member's: {[g['head'].stdout.strip() for g in seen]}")
    assert [g["log"].stdout.strip() for g in seen] == ["the base commit",
                                                       "the member's commit"]
