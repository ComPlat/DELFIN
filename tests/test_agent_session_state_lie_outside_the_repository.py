"""Agent session state lies OUTSIDE the repository (FOUNDATION B5).

RED ON ORIGIN/MAIN, for the reason each test names: on the base the
writers put session state under ``<workspace>/.delfin/`` — inside the
repository the agent works on — so ``git status --ignored --porcelain``
reports it, an old store stays in the repository (copied, not moved),
and the handover/loop/sidecar files sit in the checkout. On the branch
the writers resolve through ``delfin.agent.workspace_state`` on
``state_paths.workspace_state_dir`` and migrate once by MOVE.

Every test drives the product component the package changed, never a
helper standing in for it: ``TaskStore`` through
``agent_tasks.get_store``, ``loops.write_template``, the repository's
own reader ``agent_sessions.read_worktree_sidecar``, and the writers'
public path answers (``loops.project_dir``, ``exchange.directory_for``,
``TaskStore.path``). No test imports ``workspace_state`` at module
level, so the file collects on the base and every case runs there and
fails on the WRITER'S BEHAVIOR, not on a missing import.

The control case at the bottom passes on BOTH sides: it pins an
existing contract that the change does not touch (a relative base is
refused), so a green-on-base run means the harness measured nothing.
"""

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import agent_tasks, exchange, loops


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
    ``TaskStore.path`` is ``<repo>/.delfin/session_tasks.json``, so the
    status lines exist after a real create."""
    store = agent_tasks.get_store(repo)
    store.create("write the report")
    assert store.path != repo / ".delfin" / "session_tasks.json", (
        "RED ON BASE: the store lives inside the repository")
    assert _delfin_lines(repo) == [], (
        "RED ON BASE: git status --ignored --porcelain reports .delfin/")


def test_two_workspaces_keep_separate_state_and_clean_status(
        repo: Path, tmp_path: Path):
    """Two workspaces, two stores: what one writes, the other does not
    see — and neither repository shows a .delfin line. RED on the base:
    both stores write inside their repositories, so both statuses are
    dirty."""
    other = tmp_path / "other"
    other.mkdir()
    _git("init", "-q", str(other), cwd=other)
    first = agent_tasks.get_store(repo)
    second = agent_tasks.get_store(other)
    first.create("only in the first")
    assert first.path != second.path
    assert first.list(session_id=None)
    assert not second.list(session_id=None)
    assert _delfin_lines(repo) == [] and _delfin_lines(other) == [], (
        "RED ON BASE: both repositories are dirty with .delfin state")


def test_an_old_store_is_migrated_once_by_move(repo: Path):
    """An old ``<repo>/.delfin/session_tasks.json`` is READ back through
    ``get_store`` and the old file is GONE — a move, not a copy. RED on
    the base: the store reads the in-repository file and it remains."""
    old = repo / ".delfin" / "session_tasks.json"
    old.parent.mkdir(parents=True, exist_ok=True)
    old.write_text(json.dumps({"tasks": [{"id": 1, "seq": 1,
                                          "subject": "carried over",
                                          "status": "pending"}]}))
    store = agent_tasks.get_store(repo)
    tasks = store.list(session_id=None)
    assert tasks, "the carried-over task must be readable through the store"
    assert not old.exists(), (
        "RED ON BASE: the old store stays in the repository (copied, "
        "never moved)")
    assert _delfin_lines(repo) == []


def test_loop_files_leave_the_repository(repo: Path):
    """``loops.write_template`` writes through ``project_dir``, which
    must resolve OUTSIDE the repository, and the old ``.delfin/loops``
    directory moves once. RED on the base: ``project_dir`` answers
    ``<repo>/.delfin/loops`` and the template lands there."""
    loops.write_template(repo, "daily", goal="tick",
                         iterations=1, first_step="start")
    folder = loops.project_dir(repo)
    assert not folder.resolve().is_relative_to(
        (repo / ".delfin").resolve()), (
        "RED ON BASE: the loops folder lives under the repository's "
        ".delfin")
    assert not (repo / ".delfin" / "loops").exists(), (
        "RED ON BASE: loops stay in the repository")
    assert _delfin_lines(repo) == []


def test_handover_leaves_the_repository(repo: Path):
    """``exchange.directory_for`` answers the shared root OUTSIDE the
    checkout, and the old ``<repo>/.delfin/handover`` moves once. RED on
    the base: the answer is ``<repo>/.delfin/handover`` and the old
    directory stays."""
    old = repo / ".delfin" / "handover"
    old.mkdir(parents=True, exist_ok=True)
    (old / "note.txt").write_text("carry\n")
    room = exchange.directory_for(repo, create=False)
    assert room is not None
    assert not room.resolve().is_relative_to(
        (repo / ".delfin").resolve()), (
        "RED ON BASE: the handover lives under the repository's .delfin")
    assert not old.exists(), (
        "RED ON BASE: the old handover directory stays in the repository")


def test_worktree_sidecar_leaves_the_repository(repo: Path):
    """``write_worktree_sidecar`` records the session OUTSIDE the
    worktree, and the repository's own reader finds it there; an old
    in-tree sidecar is migrated once. RED on the base: the sidecar is
    written into ``<repo>/.delfin/`` and stays there."""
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
    assert not legacy.exists(), (
        "RED ON BASE: the sidecar is written into the repository and "
        "never migrated")
    data = agent_sessions.read_worktree_sidecar(repo)
    assert data and data["branch"] == "wave/x"


def test_control_relative_base_is_still_refused():
    """CONTROL — passes on BOTH sides. ``TaskStore`` refuses a relative
    base; the change moves WHERE the store lives, not WHO may name it.
    If this fails the harness measured a different contract, not the
    change."""
    with pytest.raises(ValueError):
        agent_tasks.TaskStore(Path("relative/base"))
