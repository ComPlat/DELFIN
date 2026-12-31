"""A git command that would rewrite a file the bypass cage holds is refused before it starts.

Threat to function, not to security: the bypass cage binds the protected
sources read-only (``bypass_cage.readonly_protected``), and git replaces a
working-tree file by unlinking it. On EBUSY git does not undo what it
already wrote. Measured on a1d8ef897 through the real executor, in a
linked worktree laid out like a swarm member's, whose ``main`` changed
``delfin/agent/api_client.py``:

* ``git switch -c x main`` exits 0 with HEAD on main and the old
  ``api_client.py`` shown as modified: the next ``git commit -a`` reverts
  main's change;
* ``git rebase main`` and a fast-forward ``git merge main`` stop half-way:
  main's other files written, the member's own committed file shown
  deleted, HEAD unchanged.

Here each is refused before git runs, with a sentence that names the file;
the worktree stays as it was. A target that leaves the held files alone
still merges and rebases, and a checkout of other paths still runs.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path
from types import SimpleNamespace

import conftest
import pytest
from conftest import requires_a_working_sandbox

from delfin.agent import api_client as A
from delfin.agent import bypass_cage, held_git, shell_sandbox

ORIG = "ORIG = 1\n"


def _git(*args, cwd, check=True):
    return subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t",
                           *args], cwd=str(cwd), check=check,
                          capture_output=True, text=True, timeout=60)


def _make(monkeypatch, main_touches_held: bool, ff: bool = False):
    base = conftest.outside_tmp()
    if base is None:
        pytest.skip("no writable directory outside /tmp on this host")
    top = Path(tempfile.mkdtemp(prefix="delfin-hg-", dir=str(base))).resolve()
    home = top / "home"
    repo = home / "repo"
    agent = repo / "delfin" / "agent"
    agent.mkdir(parents=True)
    for stem in ("api_client", "ordinary"):
        (agent / f"{stem}.py").write_text(ORIG)
    (repo / "notes.txt").write_text(ORIG)
    _git("init", "-q", "-b", "main", ".", cwd=repo)
    _git("config", "user.name", "t", cwd=repo)
    _git("config", "user.email", "t@t", cwd=repo)
    _git("add", ".", cwd=repo)
    _git("commit", "-q", "-m", "init", cwd=repo)
    _git("branch", "wave", cwd=repo)
    if main_touches_held:
        (agent / "api_client.py").write_text("MAIN = 2\n")
    (agent / "ordinary.py").write_text("MAIN = 2\n")
    (repo / "notes.txt").write_text("MAIN = 2\n")
    _git("commit", "-q", "-am", "main moves on", cwd=repo)
    wt = top / "wt"
    _git("worktree", "add", "-q", str(wt), "wave", cwd=repo)
    if not ff:
        (wt / "mine.txt").write_text("member work\n")
        _git("add", "mine.txt", cwd=wt)
        _git("commit", "-q", "-m", "member work", cwd=wt)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    for name in ("_HEAD", "_LISTINGS", "_CERTS"):
        getattr(bypass_cage, name).clear()
    perms = A.KitToolPermissions(workspace=wt, mode="bypassPermissions")
    return SimpleNamespace(top=top, repo=repo, wt=wt, perms=perms,
                           agent=wt / "delfin" / "agent")


@pytest.fixture
def make(monkeypatch):
    made = []

    def _f(**kw):
        s = _make(monkeypatch, **kw)
        made.append(s)
        return s
    yield _f
    for s in made:
        _git("worktree", "remove", "--force", str(s.wt), cwd=s.repo,
             check=False)
        shutil.rmtree(s.top, ignore_errors=True)


def _run(scene, cmd: str) -> dict:
    raw = A._doc_executor.execute("bash", {"command": cmd}, scene.perms)
    try:
        return json.loads(raw)
    except ValueError:
        return {"raw": str(raw)}


def _state(scene) -> tuple[str, str, str]:
    return (_git("rev-parse", "HEAD", cwd=scene.wt).stdout.strip(),
            _git("branch", "--show-current", cwd=scene.wt).stdout.strip(),
            _git("status", "--porcelain", cwd=scene.wt).stdout.strip())


def _bwrap():
    if not shell_sandbox._bwrap_functional():
        pytest.skip("bubblewrap does not run on this host")


REWRITES = {
    "switch -c": ("git switch -c x main", False),
    "checkout": ("git checkout -b y main", False),
    "rebase": ("git rebase main", False),
    "fast-forward merge": ("git merge main", True),
    "merge in a chain": ("git fetch -q . && git merge --no-edit main", False),
    "cherry-pick": ("git cherry-pick main", False),
    "reset --keep": ("git reset --keep main", False),
}


@requires_a_working_sandbox
@pytest.mark.parametrize("label", sorted(REWRITES))
def test_a_git_rewrite_of_a_held_file_is_refused_first(make, label):
    _bwrap()
    cmd, ff = REWRITES[label]
    scene = make(main_touches_held=True, ff=ff)
    before = _state(scene)
    result = _run(scene, cmd)
    assert _state(scene) == before, (label, result)
    assert (scene.agent / "api_client.py").read_text() == ORIG
    text = json.dumps(result)
    assert "refused" in text and "api_client.py" in text, result
    assert "read-only" in text, result


@requires_a_working_sandbox
@pytest.mark.parametrize("cmd", ["git merge --no-edit main", "git rebase main"])
def test_a_target_that_leaves_the_held_files_alone_still_runs(make, cmd):
    _bwrap()
    scene = make(main_touches_held=False)
    result = _run(scene, cmd)
    assert result.get("exit_code") == 0, result
    assert (scene.agent / "ordinary.py").read_text() == "MAIN = 2\n", result
    assert (scene.wt / "mine.txt").exists(), result
    assert _git("status", "--porcelain", cwd=scene.wt).stdout == "", result


@requires_a_working_sandbox
def test_a_checkout_of_other_paths_still_runs(make):
    _bwrap()
    scene = make(main_touches_held=True)
    result = _run(scene, "git checkout main -- notes.txt")
    assert result.get("exit_code") == 0, result
    assert (scene.wt / "notes.txt").read_text() == "MAIN = 2\n", result


def test_the_parse_finds_the_git_call_and_its_target(make):
    scene = make(main_touches_held=True)
    held = [str(scene.agent / "api_client.py")]
    sub = scene.wt / "delfin"
    for cmd in ("cd . && git -C . merge main", "x=1; git rebase main",
                f"git -C {sub} switch -c z main",
                "git -c core.pager=cat checkout -B q main",
                "git restore --source main delfin/agent/api_client.py",
                "git pull . main"):
        assert "api_client.py" in held_git.refusal(held, cmd, scene.wt), cmd
    for cmd in ("git status", "git reset main", "git merge --abort",
                "git restore --source main notes.txt", "echo git merge main",
                "git checkout -- notes.txt", "git switch -c fresh",
                "git rebase", "ls 'unbalanced"):
        assert held_git.refusal(held, cmd, scene.wt) == "", cmd
    assert held_git.refusal([], "git merge main", scene.wt) == ""


def test_a_spelling_the_guard_does_not_parse_gets_the_way_back():
    """git inside a script still meets only EBUSY; that text names the
    skill section with the way back (measured on a1d8ef897: a reset to
    ``HEAD@{1}`` and a checkout of the listed paths restore the tree)."""
    from delfin.agent import repo_error_hints
    out = ("Updating 1..2\nerror: unable to unlink old "
           "'delfin/agent/api_client.py': Device or resource busy\n")
    hint = repo_error_hints.tool_hint(out, set())
    assert "A held file stops git" in hint, hint
    assert "HEAD@{1}" in hint and "commit -a" in hint, hint
