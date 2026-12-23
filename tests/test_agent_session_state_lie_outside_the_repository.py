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
public path answers (``loops.project_dir``, ``TaskStore.path``). No test imports ``workspace_state`` at module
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

from delfin.agent import agent_tasks, loops
from delfin.dashboard import agent_sessions as AS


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


def test_export_surface_is_exactly_the_three_helpers():
    """MUTANT KILL for workspace_state.py:31 (drop_constant_element on
    ``__all__``). Dropping a name from ``__all__`` changes the module's
    public surface; a caller doing ``from workspace_state import *``
    loses it. The exact set is asserted so ANY dropped element fails."""
    from delfin.agent import workspace_state
    assert sorted(workspace_state.__all__) == [
        "migrate_once", "state_dir", "state_file"]
    for name in workspace_state.__all__:
        assert callable(getattr(workspace_state, name)), name


def test_legacy_sidecar_walk_returns_the_record(tmp_path):
    """MUTANT KILL for workspace_state.py:100 (negate_condition on the
    legacy walk's ``if side.is_file()``). When no state-dir sidecar
    exists, the reader must answer the LEGACY record with its exact
    content; negating the guard skips every legacy candidate and returns
    None, which would drop a worktree's release record."""
    from delfin.agent.workspace_state import read_sidecar
    repo = tmp_path / "repo"
    (repo / ".delfin" / "worktrees" / "wt-deep").mkdir(parents=True)
    legacy = repo / ".delfin" / "session_worktree.json"
    legacy.write_text('{"branch": "wave/legacy-1", "pid": 4242}',
                      encoding="utf-8")
    deep = repo / ".delfin" / "worktrees" / "wt-deep"
    data = read_sidecar(deep)
    assert data == {"branch": "wave/legacy-1", "pid": 4242}
    # And the state-dir answer wins when it exists: write the sidecar
    # through the writer's own resolver, not a guessed path.
    from delfin.agent.workspace_state import state_file
    planted = state_file(deep, "session_worktree.json")
    planted.parent.mkdir(parents=True, exist_ok=True)
    planted.write_text('{"branch": "wave/state-1"}', encoding="utf-8")
    assert read_sidecar(deep) == {"branch": "wave/state-1"}


def test_referring_tree_exists_answers_false_for_a_record_that_is_not_a_mapping():
    """MUTANT KILL for session_worktree.py:95 (flip_return on the
    ``except AttributeError: return False`` guard of
    ``referring_tree_exists``). The guard exists for a record that is
    not a mapping — an int or a list has no ``.get``, and ``side.get``
    raises ``AttributeError``. Feeding such a record and asserting the
    EXACT ``False`` kills the mutation: flipped, the guard returns
    ``True`` and ``release_session_worktree`` would treat a malformed
    record as a referable tree and try to tear it down."""
    from delfin.agent.session_worktree import referring_tree_exists

    assert referring_tree_exists(42) is False
    assert referring_tree_exists(["/tmp/not-a-tree"]) is False
    assert referring_tree_exists("bare-string-record") is False
    # Control on the same line: a real mapping whose path is a real
    # directory answers True, so the guard's positive branch is not
    # what the assertions above pin.
    assert referring_tree_exists({"path": str(Path(__file__).parent)}) is True


def test_session_worktree_all_exports_are_pinned():
    """MUTANT KILL for session_worktree.py:290 (drop_constant_element on
    ``__all__``). The bundle added ``sidecar_path``,
    ``referring_tree_exists`` and ``discard_sidecar`` to the module's
    export list — the sidecar readers ``delfin.dashboard.agent_sessions``
    reaches through ``_sw``. Dropping any element changes the public
    surface of the module this bundle extended, so the EXACT list is
    asserted: any removed name fails."""
    from delfin.agent import session_worktree
    assert sorted(session_worktree.__all__) == [
        "BRANCH_PREFIX", "LEGACY_SIDECAR", "NeedsLocalProject",
        "WORKTREE_SIDECAR", "create", "discard_sidecar",
        "exclude_locally", "listing", "merge", "referring_tree_exists",
        "sidecar_path", "start", "write_worktree_sidecar"]
    # Constants are pinned by VALUE, functions by being callable: any
    # dropped or replaced element fails either assertion.
    assert session_worktree.BRANCH_PREFIX == "session"
    assert session_worktree.WORKTREE_SIDECAR == ".delfin/session_worktree.json"
    assert session_worktree.LEGACY_SIDECAR == session_worktree.WORKTREE_SIDECAR
    assert callable(session_worktree.NeedsLocalProject)
    for name in ("create", "start", "merge", "listing", "exclude_locally",
                 "write_worktree_sidecar", "sidecar_path",
                 "referring_tree_exists", "discard_sidecar"):
        assert callable(getattr(session_worktree, name)), name


def test_release_discards_the_sidecar_record_when_the_tree_is_gone(repo, tmp_path):
    """MUTANT KILL for agent_sessions.py:943 (negate_condition on the
    ``if done.cleaned_up:`` that calls ``discard_sidecar`` on release).
    RED on the base for the bundle's absence: on main the sidecar lives
    INSIDE the worktree and ``session_worktree.sidecar_path`` — the
    resolver for the state-dir record — does not exist, so the test
    errors at ``_sw.sidecar_path`` and cannot even name the record; the
    base has no state-dir sidecar to discard. On the bundle the record
    lives OUTSIDE the tree (``workspace_state.state_file``), so a
    release that tears the tree down must ALSO remove the record;
    negating the guard leaves it behind and a second release reads a
    record naming a tree that is gone."""
    from delfin.agent import session_worktree as _sw

    ws = Path(AS.session_worktree(str(repo)))
    side = AS.read_worktree_sidecar(ws)
    assert side and side.get("branch"), "the release test needs a record"
    record_file = _sw.sidecar_path(str(ws))
    assert record_file.exists(), (
        "the record lives outside the tree in the bundle")

    out = AS.release_session_worktree(ws)
    assert out == {"released": True, "kept": ""}
    assert not ws.exists()
    # The exact-value assertion that kills the mutant: the record file
    # is GONE after a release. Negating ``if done.cleaned_up`` leaves it.
    assert not record_file.exists(), (
        "RED ON BASE: the sidecar record stays after a release — a "
        "negated guard on agent_sessions.py:943 leaves a record naming "
        "a tree that is gone")


def test_measure_skips_the_agents_own_state_files(tmp_path):
    """MUTANT KILL for auto_mode.py:1081 (negate_condition on
    ``if path.startswith(".delfin/"): continue`` in ``_changes``). The
    measure must SKIP the agent's own ``.delfin/`` state paths (moved
    out of the measure by FOUNDATION B5) and still report a normal
    path; negating the guard either drops the normal path or adds the
    state path, and both break the iteration's report."""
    from delfin.agent.auto_mode import AutoController, _Iteration
    repo = tmp_path / "repo"
    (repo / ".delfin").mkdir(parents=True)
    _git("init", cwd=repo)
    (repo / "results.txt").write_text("base", encoding="utf-8")
    (repo / ".gitignore").write_text(".delfin/\n", encoding="utf-8")
    _git("add", "results.txt", ".gitignore", cwd=repo)
    _git("commit", "-m", "base", cwd=repo)
    (repo / ".delfin" / "session_tasks.json").write_text("{}", encoding="utf-8")
    (repo / "results.txt").write_text("ok", encoding="utf-8")
    ctrl = AutoController(repo, session_id="t")
    it = _Iteration(n=1, started_at=0.0, head=ctrl.git.head(), before={})
    out = ctrl._changes(it)
    assert "results.txt" in out, out
    assert not any(p.startswith(".delfin/") for p in out), sorted(out)


def test_a_record_whose_tree_was_removed_otherwise_answers_nothing(tmp_path):
    """A tree removed without the release (``git worktree remove``,
    ``exit_worktree``, branch clean-up) leaves its state-dir record; the
    reader must not answer it, nor for a plain folder made later at the
    same path. RED before the fix: the stale record was returned."""
    from delfin.agent.workspace_state import read_sidecar, state_file
    tree = tmp_path / "wt-gone"
    tree.mkdir()
    (tree / ".git").write_text("gitdir: /nowhere\n", encoding="utf-8")
    rec = state_file(tree, "session_worktree.json")
    rec.parent.mkdir(parents=True, exist_ok=True)
    rec.write_text(json.dumps({"path": str(tree), "branch": "session/x"}),
                   encoding="utf-8")
    assert read_sidecar(tree) == {"path": str(tree), "branch": "session/x"}
    (tree / ".git").unlink()
    assert read_sidecar(tree) is None          # a plain folder at the path
    tree.rmdir()
    assert AS.read_worktree_sidecar(tree) is None   # the tree is gone
    assert rec.is_file()                       # the reader deletes nothing


def test_a_stale_record_below_a_live_tree_lets_the_live_one_answer(tmp_path):
    """The walk skips a stale record and goes on upwards: the live tree
    around it still answers."""
    from delfin.agent.workspace_state import read_sidecar, state_file
    outer = tmp_path / "outer"
    inner = outer / "inner"
    inner.mkdir(parents=True)
    (outer / ".git").write_text("gitdir: /nowhere\n", encoding="utf-8")
    for tree, branch in ((outer, "session/outer"), (inner, "session/inner")):
        rec = state_file(tree, "session_worktree.json")
        rec.parent.mkdir(parents=True, exist_ok=True)
        rec.write_text(json.dumps({"path": str(tree), "branch": branch}),
                       encoding="utf-8")
    assert read_sidecar(inner)["branch"] == "session/outer"
