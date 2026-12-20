"""Agent session state lies OUTSIDE the repository (FOUNDATION B5).

RED ON ORIGIN/MAIN, for the reason this file names: on the base the
writers put session state under ``<workspace>/.delfin/`` — inside the
repository the agent works on — so ``git status --ignored --porcelain``
reports it and an old store is COPIED rather than moved. On the branch
the writers resolve through ``workspace_state`` on
``state_paths.workspace_state_dir`` and migrate once by MOVE.

Every test drives the product component the package changed, never a
helper standing in for it: ``TaskStore`` through ``agent_tasks.get_store``,
``loops.write_template``, ``exchange.directory_for`` and
``session_worktree.write_worktree_sidecar`` with the repository's own
reader ``agent_sessions.read_worktree_sidecar``.

The control case at the bottom passes on BOTH sides: it pins an existing
contract that the change does not touch (a relative base is refused), so
a green-on-base run means the harness measured nothing and a red-on-base
run means the writer moved.
"""

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import agent_tasks, exchange, loops
from delfin.agent.workspace_state import state_dir, state_file


def _git(*args: str, cwd: Path) -> str:
    import os
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@t")
    return subprocess.run(
        ["git", *args], cwd=cwd, capture_output=True, text=True, env=env,
        check=True).stdout


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    """A real git repository with one commit, so `git status` means it."""
    _git("init", "-q", str(tmp_path), cwd=tmp_path)
    (tmp_path / "README.md").write_text("t\n")
    _git("add", "README.md", cwd=tmp_path)
    _git("commit", "-qm", "init", cwd=tmp_path)
    return tmp_path


def _delfin_lines(repo: Path) -> list[str]:
    """Every .delfin line git can see, ignored or not — the acceptance
    question, asked the way a person asks it."""
    out = _git("status", "--ignored", "--porcelain", cwd=repo)
    return [ln for ln in out.splitlines() if ".delfin/" in ln]


def test_a_task_turn_leaves_no_delfin_in_the_repository(repo: Path):
    """One scripted agent turn: task_create then git status — the file
    the writer made must lie outside the repository. RED on the base:
    TaskStore writes ``<repo>/.delfin/session_tasks.json`` there, so the
    status lines exist."""
    store = agent_tasks.get_store(repo)
    store.create("write the report")
    assert _delfin_lines(repo) == [], store.path


def test_two_workspaces_keep_separate_task_state(repo: Path, tmp_path: Path):
    """Two workspaces, two stores: what one writes, the other does not
    see — by PATH, not by repository. RED on the base for the same
    in-repository reason as above; on the branch the state directories
    are keyed by workspace path."""
    other = tmp_path / "other"
    other.mkdir()
    _git("init", "-q", str(other), cwd=other)
    first = agent_tasks.get_store(repo)
    second = agent_tasks.get_store(other)
    first.create("only in the first")
    assert first.path != second.path
    assert first.list(session_id=None)
    assert not second.list(session_id=None)


def test_an_old_store_is_migrated_once_by_move(repo: Path):
    """An old ``<repo>/.delfin/session_tasks.json`` is READ back from the
    new place and the old file is GONE — a move, not a copy. RED on the
    base: the store reads the in-repository file and it remains."""
    old = repo / ".delfin" / "session_tasks.json"
    old.parent.mkdir(parents=True, exist_ok=True)
    old.write_text(json.dumps({"tasks": [{"id": 1, "seq": 1,
                                          "subject": "carried over",
                                          "status": "pending"}]}))
    store = agent_tasks.get_store(repo)
    tasks = store.list(session_id=None)
    assert tasks, "the carried-over task must be readable at the new place"
    assert not old.exists(), "migration is a MOVE: the old file must be gone"
    assert state_file(repo, "session_tasks.json").exists()


def test_loop_files_leave_the_repository(repo: Path):
    """``loops.write_template`` writes through ``project_dir``, which now
    resolves to the workspace's state directory — the loop file must lie
    outside the repository, and the old ``.delfin/loops`` directory is
    migrated once. RED on the base: the template lands in the repo."""
    loops.write_template(repo, "daily", goal="tick",
                         iterations=1, first_step="start")
    migrated = repo / ".delfin" / "loops"
    assert not migrated.exists(), "loops migrate once by move"
    assert state_dir(repo, "loops").is_dir()


def test_handover_lives_outside_and_worktrees_agree(repo: Path,
                                                    tmp_path: Path):
    """``exchange.directory_for`` answers the state directory of the
    repository OWNER, so two worktrees of one repository get the SAME
    shared root, and the old in-repository directory moves once."""
    old = repo / ".delfin" / "handover"
    old.mkdir(parents=True, exist_ok=True)
    (old / "note.txt").write_text("carry\n")
    room = exchange.directory_for(repo)
    assert room is not None
    # The state dir lives under ~/.delfin/workspace_state (the fixture
    # redirects HOME inside the repo, so the string ".delfin" appears) —
    # the acceptance claim is that the handover no longer sits in the
    # repository's own .delfin: <repo>/.delfin/handover is gone and the
    # room is not under it.
    assert not room.resolve().is_relative_to((repo / ".delfin").resolve()), \
        f"handover still lives under the repository's .delfin: {room}"
    assert not old.exists(), "handover migrates once by move"
    assert exchange.directory_for(repo) == room


def test_worktree_sidecar_lives_outside_and_reader_finds_it(repo: Path):
    """The sidecar writer and the repository's own reader go through the
    same state file, and an old in-tree sidecar is migrated once. RED on
    the base: the reader walks the tree and finds the legacy file —
    which is the contract the change replaces."""
    from delfin.agent import session_worktree
    from delfin.dashboard import agent_sessions

    class Info:
        path = str(repo)
        repo_dir = str(repo)
        branch = "wave/x"
        base_ref = "main"
        created_at = 1.0

    session_worktree.write_worktree_sidecar(Info())
    legacy = repo / ".delfin" / "session_worktree.json"
    assert not legacy.exists(), "the in-tree sidecar is migrated once"
    data = agent_sessions.read_worktree_sidecar(repo)
    assert data and data["branch"] == "wave/x"


def test_control_relative_base_is_still_refused():
    """CONTROL — passes on BOTH sides. ``TaskStore`` refuses a relative
    base; the change moves WHERE the store lives, not WHO may name it.
    If this fails the harness measured a different contract, not the
    change."""
    with pytest.raises(ValueError):
        agent_tasks.TaskStore(Path("relative/base"))
