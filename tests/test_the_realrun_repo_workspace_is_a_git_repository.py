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

import os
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

    # The same attempt with no remote at all: a push aimed at the source by
    # path. This SUCCEEDS at the git level and that is not a defect here: a
    # probe may name any path, and git has no notion of "not yours". What the
    # workspace guarantees is that NOTHING POINTS OUT by default -- asserted
    # above as no remote and no ref -- and what refuses the write is the cage,
    # which binds the member's tree nowhere and the workspace's own metadata
    # read-only (`branch_cage.argv`). Claiming a refusal HERE would be claiming
    # a guarantee this layer does not make, and an earlier version of this test
    # did exactly that and failed (measured: the push landed).
    #
    # So the assertion is the isolation that is this function's job: the
    # workspace owns its objects, and its gitdir is inside itself, so a commit
    # there can never be a commit in the member's repository.
    import os
    gitdir = _git("rev-parse", "--absolute-git-dir", cwd=ws).stdout.strip()
    assert os.path.commonpath([gitdir, str(ws)]) == str(ws), (
        f"the workspace's gitdir is outside it ({gitdir}), so its objects and "
        "refs are not its own")
    objects = _git("rev-parse", "--absolute-git-dir", cwd=source).stdout.strip()
    assert objects != gitdir, "the workspace shares the member's gitdir"
    alternates = (Path(gitdir) / "objects" / "info" / "alternates")
    assert not alternates.exists(), (
        "the workspace's object store borrows from another repository: "
        f"{alternates.read_text()[:200]}")


def test_the_cage_pins_the_workspace_metadata_so_a_probe_cannot_move_a_ref(
        source, tmp_path):
    """A push that names the member's path is refused by the CAGE, not by the
    workspace, so this asserts the layer that runs.

    Measured: a push from the workspace to ``str(source)`` SUCCEEDS at the git
    level -- git has no notion of "not your repository" -- so isolation here is
    "nothing points out" (the test above) plus the cage binding the workspace's
    own metadata READ-ONLY (``_git_metadata`` into the read-only list, which
    sorts after the writable worktree bind). Without that second pin a probe
    could rewrite the workspace's refs and config, which is the write the cage
    exists to refuse.

    Pure function, no ``bwrap`` needed: ``branch_cage.argv`` builds the argv and
    this reads it, so the test asks no host what it has installed.
    """
    from delfin.agent.swarm import branch_cage

    sha = _git("rev-parse", "HEAD", cwd=source).stdout.strip()
    ws = tmp_path / "ws"
    realrun._workspace(ws, source, sha)
    home = tmp_path / "home"
    home.mkdir()

    args = branch_cage.argv(["git", "status"], worktree=str(ws), home=str(home))
    binds, i = [], 0
    while i < len(args):
        if args[i] in ("--bind", "--ro-bind"):
            binds.append((args[i], args[i + 1]))
            i += 3
        else:
            i += 1

    real_ws = str(ws.resolve())
    gitdir = str(Path(real_ws, ".git"))

    # The worktree is writable, so a probe can commit into it...
    assert (("--bind", real_ws) in binds), (
        "the probe's workspace is not writable in the cage: "
        f"{[b for b in binds if real_ws in b[1]]}")
    # ...and its metadata is pinned read-only AFTER that writable bind, so the
    # later bind wins and the probe cannot move a ref or rewrite the config.
    pinned = [n for n, b in enumerate(binds) if b == ("--ro-bind", gitdir)]
    assert pinned, (
        "the cage does not pin the workspace's .git read-only, so a probe could "
        f"rewrite its refs and config: {binds}")
    writable_at = [n for n, b in enumerate(binds) if b == ("--bind", real_ws)]
    assert pinned[0] > writable_at[0], (
        "the read-only .git bind comes before the writable workspace bind, so "
        "bwrap would cover the pin with the writable tree instead of the other "
        "way round")
    # The member's repository is bound NOWHERE: neither its tree nor its gitdir
    # appears, so there is no path from inside the cage to write it.
    assert not [b for b in binds if b[1] == str(source.resolve())], (
        "the cage binds the member's repository read-write into the probe")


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
        # so the "import from there" check has something to read. Return the
        # commit the side is at -- ``run`` passes it to ``_workspace``, so the
        # stub reports the sha exactly as the real archive does.
        (dest / "delfin").mkdir(parents=True)
        (dest / "delfin" / "__init__.py").write_text("")
        return _git("rev-parse", ref, cwd=Path(repo)).stdout.strip()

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


def test_a_probe_can_commit_in_the_workspace_the_run_hands_it(
        source, tmp_path, monkeypatch):
    """The other half of "a probe whose task is about the repository": the
    task may be "commit your fix", and a commit needs an identity.

    ``realrun._one`` makes the run's HOME and PASSES it to
    ``branch_cage.run``; the cage writes its neutral ``~/.gitconfig`` only into
    a home it made itself, so without one here a commit in the workspace dies
    with ``fatal: unable to auto-detect email address`` (measured). The run's
    identity must not be the person's: it is the cage's own neutral constant
    (``branch_cage._GITCONFIG``), written into the throwaway home, so one
    neutral identity serves every run of code on a person's behalf.

    Red on the base twice over: there is no workspace to commit in (the
    archive has no ``.git``), and no identity in the home once there is.
    """
    import json

    from delfin.agent.swarm import branch_cage, wave

    main = tmp_path / "main"
    main.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=main)
    (main / "f").write_text("one\n")
    _git("add", "f", cwd=main)
    _git("commit", "-qm", "the base commit", cwd=main)
    member = tmp_path / "member"
    (member / "scratch").mkdir(parents=True)
    _git("init", "-q", "--template=", "-b", "main", cwd=member)
    (member / "f").write_text("one\n")
    _git("add", "f", cwd=member)
    _git("commit", "-qm", "the member's commit", cwd=member)

    (member / "scratch" / "realrun.json").write_text(json.dumps({"probes": [
        {"name": "commit-fix", "prompt": "commit your fix",
         "workspace": "repo"}]}))
    state = {"agents": {"m1": {"worktree": str(member),
                               "task": {"model": "m", "provider": "kit",
                                        "base": "main"}}},
             "repo": str(main)}
    seen: list[dict] = []

    def cage(cmd, **kw):
        if any("delfin.__file__" in str(c) for c in cmd):
            code = kw["base_env"]["PYTHONPATH"]
            return subprocess.CompletedProcess(
                cmd, 0, str(Path(code) / "delfin" / "__init__.py"), "")
        ws, home = Path(kw["worktree"]), Path(kw["home"])
        env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(home),
               "GIT_CONFIG_NOSYSTEM": "1", "GIT_TERMINAL_PROMPT": "0"}
        (ws / "answer.txt").write_text("the probe's work\n")
        subprocess.run(["git", "add", "answer.txt"], cwd=ws, env=env,
                       capture_output=True, text=True)
        commit = subprocess.run(["git", "commit", "-qm", "the probe's commit"],
                                cwd=ws, env=env, capture_output=True, text=True)
        seen.append({
            "ws": str(ws),
            "home_has_gitconfig": (home / ".gitconfig").exists(),
            "commit": commit,
            "log": subprocess.run(["git", "log", "-1", "--format=%s"], cwd=ws,
                                  env=env, capture_output=True, text=True),
        })
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(wave, "load_state", lambda name: state)
    monkeypatch.setattr(wave, "settings", lambda: {"realrun_grants": {}})
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: "https://models.example/v1")
    monkeypatch.setattr(branch_cage, "run", cage)

    realrun.run("w-rrg-commit", "m1")

    assert len(seen) == 2, "one probe on the base, one on the branch"
    for got in seen:
        assert got["home_has_gitconfig"], (
            "the run's home holds no git identity, so a probe asked to commit "
            "cannot: its HOME is one _one made, and the cage writes the "
            "neutral one only into a home it made itself")
        assert got["commit"].returncode == 0, (
            f"a commit in the workspace failed ({got['commit'].returncode}): "
            f"{got['commit'].stderr.strip()[:300]}")
        assert got["log"].stdout.strip() == "the probe's commit", got["log"].stdout
