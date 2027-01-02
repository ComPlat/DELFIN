"""Gates where INSIDE REFUSES answer through ``is_within_or_unknown``.

Each gate below refuses something to a path inside a root (a grant that
holds the workspace, a program in a directory the agent writes, a merge
while a session works in the tree, a write into an undo store or the
repository, a reclaim of a tree a session holds). They decided by
``os.path.realpath`` / ``Path.resolve``, which keep two things where they
sit: a link loop, and a component past PATH_MAX (the kernel follows a
shorter spelling of the same name). Such a path read as OUTSIDE and the
refusal did not stand. A path whose place cannot be told may lie inside,
so here it is refused (tests/_containment_rig.py builds both shapes).

The granting gates converted with these (``acceptance_path``,
``setup_path``, ``is_own_trash``, the folder browser's typed-hidden rule)
are pinned the other way at the end: there unknown is outside.
"""
from __future__ import annotations

import ast
import os
import types
from pathlib import Path

import pytest

from _containment_rig import link_out_past_path_max, loop, short_name_back_in


def _mk(p: Path) -> Path:
    p.mkdir(parents=True, exist_ok=True)
    return p


def _exe(p: Path) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("#!/bin/sh\n", encoding="utf-8")
    p.chmod(0o755)
    return p


# ---------------------------------------------------------------------------
# launch_guard._check_grant: an --add-dir that holds the workspace
# ---------------------------------------------------------------------------

class TestLaunchGrant:
    def _check(self, raw, ws):
        from delfin.agent.launch_guard import _check_grant
        return _check_grant(str(raw), Path(ws), writable=True)

    def test_plain_answers_hold(self, tmp_path):
        grant, ws = _mk(tmp_path / "g"), _mk(tmp_path / "g" / "ws")
        path, bad = self._check(grant, ws)
        assert path is None and "contains the workspace" in bad.message
        side = _mk(tmp_path / "side")
        assert self._check(side, ws) == (side.resolve(), None)

    def test_a_workspace_reached_past_path_max_is_held(self, tmp_path):
        grant = _mk(tmp_path / "g")
        with short_name_back_in(tmp_path, _mk(grant / "ws")) as ws:
            path, bad = self._check(grant, ws)
        assert path is None and "contains the workspace" in bad.message

    def test_a_looping_workspace_is_held(self, tmp_path):
        grant = _mk(tmp_path / "g")
        path, bad = self._check(grant, loop(tmp_path / "loop"))
        assert path is None and "contains the workspace" in bad.message


# ---------------------------------------------------------------------------
# calc_policy.trusted_program: a program in a directory the agent writes
# ---------------------------------------------------------------------------

class TestTrustedProgram:
    @pytest.fixture(autouse=True)
    def _no_temp_dirs(self, monkeypatch):
        # tmp_path lies under /tmp, which counts as untrusted itself.
        from delfin.agent import calc_policy
        monkeypatch.setattr(calc_policy, "_writable_temp_dirs", lambda: ())

    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.calc_policy import trusted_program
        prog = _exe(tmp_path / "opt" / "xtb")
        ws = _mk(tmp_path / "ws")
        assert trusted_program("xtb", path=str(prog.parent),
                               untrusted=(ws,)) == str(prog.resolve())
        planted = _exe(ws / "bin" / "xtb")
        assert trusted_program("xtb", path=str(planted.parent),
                               untrusted=(ws,)) is None

    def test_a_program_reached_past_path_max_is_untrusted(self, tmp_path):
        from delfin.agent.calc_policy import trusted_program
        ws = _mk(tmp_path / "ws")
        _exe(ws / "bin" / "xtb")
        with short_name_back_in(tmp_path, ws / "bin") as entry:
            assert trusted_program("xtb", path=entry, untrusted=(ws,)) is None

    def test_a_looping_untrusted_dir_may_hold_it(self, tmp_path):
        from delfin.agent.calc_policy import trusted_program
        prog = _exe(tmp_path / "opt" / "xtb")
        assert trusted_program("xtb", path=str(prog.parent),
                               untrusted=(loop(tmp_path / "loop"),)) is None


# ---------------------------------------------------------------------------
# supervisor._sessions_in: the busy check before a merge
# ---------------------------------------------------------------------------

class TestSessionsIn:
    def _ids(self, tree, cwd):
        from delfin.agent.service.supervisor import Supervisor
        me = types.SimpleNamespace(
            sessions={"s1": types.SimpleNamespace(settings={"cwd": str(cwd)})},
            starting=[], dormant={})
        return Supervisor._sessions_in(me, Path(tree).resolve())

    def test_plain_answers_hold(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        assert self._ids(tree, _mk(tree / "sub")) == ["s1"]
        assert self._ids(tree, _mk(tmp_path / "other")) == []

    def test_a_session_reached_past_path_max_is_busy(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        with short_name_back_in(tmp_path, _mk(tree / "sub")) as cwd:
            assert self._ids(tree, cwd) == ["s1"]

    def test_a_looping_session_folder_is_busy(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        assert self._ids(tree, loop(tmp_path / "loop")) == ["s1"]


# ---------------------------------------------------------------------------
# benchmark_runner._learning_home_checked: the user's own ~/.delfin
# ---------------------------------------------------------------------------

class TestLearningHome:
    @pytest.fixture
    def home(self, monkeypatch, tmp_path):
        import pwd
        home = _mk(tmp_path / "home")
        _mk(home / ".delfin")
        monkeypatch.setenv("HOME", str(home))
        monkeypatch.setattr(pwd, "getpwuid",
                            lambda uid: types.SimpleNamespace(pw_dir=str(home)))
        return home

    def test_plain_answers_hold(self, home, tmp_path):
        from delfin.agent.benchmark_runner import _learning_home_checked as f
        scratch = _mk(tmp_path / "scratch")
        assert f(scratch) == scratch.resolve()
        for bad in (home, home / ".delfin", home / ".delfin" / "x"):
            with pytest.raises(ValueError, match="own state"):
                f(bad)

    def test_a_state_reached_past_path_max_is_refused(self, home, tmp_path):
        from delfin.agent.benchmark_runner import _learning_home_checked as f
        with short_name_back_in(tmp_path, home / ".delfin") as name:
            with pytest.raises(ValueError, match="own state"):
                f(name)

    def test_a_looping_home_is_refused(self, home, tmp_path):
        from delfin.agent.benchmark_runner import _learning_home_checked as f
        with pytest.raises(ValueError, match="own state"):
            f(loop(tmp_path / "loop"))


# ---------------------------------------------------------------------------
# mcp_launch_line._local_runner: a runner file inside the working directory
# ---------------------------------------------------------------------------

class TestLocalRunner:
    @pytest.fixture(autouse=True)
    def _home(self, monkeypatch, tmp_path):
        from delfin.agent import mcp_project_config
        monkeypatch.setattr(mcp_project_config, "home_dir",
                            lambda: str(_mk(tmp_path / "home")))

    def _why(self, entry, cwd):
        from delfin.agent.mcp_launch_line import _Ctx, _local_runner
        return _local_runner("srv", _Ctx(path=str(entry), cwd=str(cwd)))

    def test_plain_answers_hold(self, tmp_path):
        cwd = _mk(tmp_path / "proj")
        _exe(cwd / "bin" / "srv")
        assert self._why(cwd / "bin", cwd) == "a file inside the working directory"
        _exe(tmp_path / "opt" / "srv")
        assert self._why(tmp_path / "opt", cwd) == ""

    def test_a_runner_reached_past_path_max_is_local(self, tmp_path):
        cwd = _mk(tmp_path / "proj")
        _exe(cwd / "bin" / "srv")
        with short_name_back_in(tmp_path, cwd / "bin") as entry:
            assert self._why(entry, cwd) == "a file inside the working directory"

    def test_a_looping_working_directory_may_hold_it(self, tmp_path):
        _exe(tmp_path / "opt" / "srv")
        assert self._why(tmp_path / "opt", loop(tmp_path / "loop")) \
            == "a file inside the working directory"


# ---------------------------------------------------------------------------
# trash_paths: the undo store (_kind -> is_protected) and exposed()
# ---------------------------------------------------------------------------

@pytest.fixture
def state(monkeypatch, tmp_path):
    from delfin.agent import trash_paths
    st = _mk(tmp_path / "state")
    monkeypatch.setattr(trash_paths._sp, "workspace_state_root", lambda: st)
    return st


class TestUndoStore:
    def test_plain_answers_hold(self, state, tmp_path):
        from delfin.agent.trash_paths import _kind, is_protected
        assert _kind(_mk(state / "ws1" / "undo") / "f") == "undo"
        assert _kind(_mk(state / "ws1" / "trash") / "f") == "trash"
        assert _kind(state / "ws1" / "notes" / "f") == ""
        assert is_protected(_mk(tmp_path / "work") / "f") is False

    def test_a_store_reached_past_path_max_is_protected(self, state, tmp_path):
        from delfin.agent.trash_paths import is_protected
        with short_name_back_in(tmp_path, _mk(state / "ws1" / "undo")) as name:
            assert is_protected(name + "/f") is True

    def test_a_looping_path_may_be_the_store(self, state, tmp_path):
        from delfin.agent.trash_paths import is_protected
        assert is_protected(loop(_mk(tmp_path / "work") / "loop")) is True


class TestExposed:
    def _perms(self, *roots):
        return types.SimpleNamespace(all_workspace_roots=lambda: list(roots))

    def test_plain_answers_hold(self, state, tmp_path, monkeypatch):
        from delfin.agent import trash_paths
        assert trash_paths.exposed(self._perms(_mk(tmp_path / "ws"))) == ""
        assert trash_paths.exposed(self._perms(tmp_path)) == str(state.resolve())
        inner = _mk(state / "ws9")
        assert trash_paths.exposed(self._perms(inner)) == str(state.resolve())

    def test_a_state_root_reached_past_path_max_is_exposed(self, monkeypatch,
                                                           tmp_path):
        from delfin.agent import trash_paths
        ws = _mk(tmp_path / "ws")
        with short_name_back_in(tmp_path, _mk(ws / "st")) as name:
            monkeypatch.setattr(trash_paths._sp, "workspace_state_root",
                                lambda: Path(name))
            assert trash_paths.exposed(self._perms(ws)) != ""

    def test_a_root_that_is_the_state_by_identity_is_exposed(
            self, state, tmp_path, monkeypatch):
        # A case-folding file system, simulated as in the owner's own test:
        # the root reads outside the state root by its text, is inside it
        # by identity (the second question: a root that lies in the state).
        from delfin.agent import trash_paths
        from delfin.common import paths
        _mk(state / "ws")
        real_stat, cut = os.stat, len(str(tmp_path))

        def folding_stat(p, *a, **k):
            text = os.fspath(p)
            if text.startswith(str(tmp_path)):
                text = text[:cut] + text[cut:].lower()
            return real_stat(text, *a, **k)
        monkeypatch.setattr(paths.os, "stat", folding_stat)
        variant = tmp_path / "STATE" / "ws"
        assert trash_paths.exposed(self._perms(variant)) == str(state.resolve())

    def test_a_root_that_holds_the_state_by_identity_is_exposed(
            self, tmp_path, monkeypatch):
        # The first question: the state root lies in a root that reads
        # outside it by its text (a case-folding file system, simulated).
        from delfin.agent import trash_paths
        from delfin.common import paths
        st = _mk(tmp_path / "ws" / "st")
        monkeypatch.setattr(trash_paths._sp, "workspace_state_root", lambda: st)
        real_stat, cut = os.stat, len(str(tmp_path))

        def folding_stat(p, *a, **k):
            text = os.fspath(p)
            if text.startswith(str(tmp_path)):
                text = text[:cut] + text[cut:].lower()
            return real_stat(text, *a, **k)
        monkeypatch.setattr(paths.os, "stat", folding_stat)
        assert trash_paths.exposed(self._perms(tmp_path / "WS")) \
            == str(st.resolve())

    def test_a_looping_state_root_is_exposed(self, monkeypatch, tmp_path):
        from delfin.agent import trash_paths
        st = loop(tmp_path / "loop")
        monkeypatch.setattr(trash_paths._sp, "workspace_state_root", lambda: st)
        assert trash_paths.exposed(self._perms(_mk(tmp_path / "ws"))) != ""


# ---------------------------------------------------------------------------
# cage_binds.mount_pins: a read-only path under a writable mount root
# ---------------------------------------------------------------------------

class TestMountPins:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.cage_binds import mount_pins
        root = _mk(tmp_path / "root")
        ro = _mk(root / "a" / "b") / "ro"
        r = str(root.resolve())
        assert mount_pins([ro], [root]) == ([f"{r}/a", f"{r}/a/b"], [])
        assert mount_pins([_mk(tmp_path / "x") / "ro"], [root]) == ([], [])

    def test_a_path_reached_past_path_max_is_unpinned(self, tmp_path):
        from delfin.agent.cage_binds import mount_pins
        root = _mk(tmp_path / "root")
        with short_name_back_in(tmp_path, _mk(root / "a" / "b")) as name:
            assert mount_pins([name + "/ro"], [root]) == ([], [name + "/ro"])

    def test_a_looping_path_is_unpinned(self, tmp_path):
        from delfin.agent.cage_binds import mount_pins
        root = _mk(tmp_path / "root")
        lp = loop(tmp_path / "loop")
        assert mount_pins([lp], [root]) == ([], [str(lp)])
        inner = loop(root / "loop")
        assert mount_pins([inner], [root]) == ([], [str(inner)])


# ---------------------------------------------------------------------------
# bench_ab.run: never remove a tree that holds the repository
# ---------------------------------------------------------------------------

class TestBenchAbKeepsTheRepository:
    def _run(self, monkeypatch, tmp_path, side):
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import test_bench_ab as T
        from delfin.agent import worktree
        removed = []
        monkeypatch.setattr(worktree, "exit_worktree",
                            lambda info, **k: removed.append(str(info.path)))

        made = []

        def make(repo, commit, *, parent=None, prefix="ab"):
            # One side, then stop: the run goes straight to its cleanup and
            # nothing is run in (or written to) the side's tree.
            if made:
                raise RuntimeError("second side refused by the test")
            made.append(T._FakeWorktree(Path(side)))
            return made[-1]
        with pytest.raises(RuntimeError, match="second side"):
            T._run(tmp_path, {"t1": ([True] * 3, [True] * 3)},
                   worktree_factory=make)
        return removed

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        side = _mk(tmp_path / "side")
        assert self._run(monkeypatch, tmp_path, side) == [str(side)]
        repo = Path(__file__).resolve().parents[1]
        assert self._run(monkeypatch, tmp_path, repo) == []

    def test_a_looping_tree_is_kept(self, monkeypatch, tmp_path):
        lp = loop(tmp_path / "loop")
        assert self._run(monkeypatch, tmp_path, lp) == []

    def test_a_tree_reached_past_path_max_is_kept(self, monkeypatch, tmp_path):
        repo = Path(__file__).resolve().parents[1]
        with short_name_back_in(tmp_path, repo.parent) as name:
            assert self._run(monkeypatch, tmp_path, name) == []


# ---------------------------------------------------------------------------
# crystaltables: no output inside the repository or a git work tree
# ---------------------------------------------------------------------------

class TestCrystalTablesRepo:
    @pytest.fixture
    def repo(self, monkeypatch, tmp_path):
        from delfin.agent import safe_git
        from delfin.crystaltables import cli
        r = _mk(tmp_path / "repo")
        monkeypatch.setattr(cli, "_REPO", r)
        monkeypatch.setattr(safe_git, "is_checkout", lambda p: True)
        return r

    def test_plain_answers_hold(self, repo, tmp_path):
        from delfin.crystaltables.cli import _ct_inside_repo
        assert _ct_inside_repo(repo / "tables") is True
        assert _ct_inside_repo(_mk(tmp_path / "out")) is False

    def test_a_path_reached_past_path_max_is_inside(self, repo, tmp_path):
        from delfin.crystaltables.cli import _ct_inside_repo
        with short_name_back_in(tmp_path, _mk(repo / "sub")) as name:
            assert _ct_inside_repo(Path(name)) is True

    def test_a_looping_path_is_inside(self, repo, tmp_path):
        from delfin.crystaltables.cli import _ct_inside_repo
        assert _ct_inside_repo(loop(tmp_path / "loop")) is True


class TestGitWorkTree:
    @pytest.fixture
    def wt(self, monkeypatch, tmp_path):
        from delfin.crystaltables.generators import weddell_embedded as W
        monkeypatch.setattr(W, "_git_says_work_tree", lambda d: False)
        w = _mk(tmp_path / "wt")
        monkeypatch.setenv("GIT_WORK_TREE", str(w))
        return w

    def test_plain_answers_hold(self, wt, tmp_path):
        from delfin.crystaltables.generators.weddell_embedded import \
            _in_git_work_tree
        assert _in_git_work_tree(str(wt / "t.tsv")) is True
        assert _in_git_work_tree(str(_mk(tmp_path / "out") / "t.tsv")) is False

    def test_a_path_reached_past_path_max_is_inside(self, wt, tmp_path):
        from delfin.crystaltables.generators.weddell_embedded import \
            _in_git_work_tree
        with short_name_back_in(tmp_path, _mk(wt / "sub")) as name:
            assert _in_git_work_tree(name + "/t.tsv") is True

    def test_a_looping_path_is_inside(self, wt, tmp_path):
        from delfin.crystaltables.generators.weddell_embedded import \
            _in_git_work_tree
        assert _in_git_work_tree(str(loop(tmp_path / "loop"))) is True


# ---------------------------------------------------------------------------
# agent_sessions: a tree a live or saved session holds is not reclaimed
# ---------------------------------------------------------------------------

class TestLiveSessionIn:
    def _holder(self, tree, ws):
        from delfin.dashboard.agent_sessions import _live_session_in
        return _live_session_in(tree, rows=[{"workspace": str(ws),
                                             "title": "t1"}], inside=True)

    def test_plain_answers_hold(self, tmp_path):
        from delfin.dashboard.agent_sessions import _live_session_in
        tree = _mk(tmp_path / "tree")
        assert self._holder(tree, _mk(tree / "sub")) == "t1"
        assert self._holder(tree, _mk(tmp_path / "other")) == ""
        rows = [{"workspace": str(tree / "sub"), "title": "t1"}]
        assert _live_session_in(tree, rows=rows) == ""
        assert _live_session_in(tree / "sub", rows=rows) == "t1"

    def test_a_session_reached_past_path_max_holds_it(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        with short_name_back_in(tmp_path, _mk(tree / "sub")) as ws:
            assert self._holder(tree, ws) == "t1"

    def test_a_looping_session_folder_holds_it(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        assert self._holder(tree, loop(tmp_path / "loop")) == "t1"


class TestWorktreeOrphaned:
    @pytest.fixture(autouse=True)
    def _alone(self, monkeypatch):
        from delfin.dashboard import agent_sessions as AS
        monkeypatch.setattr(AS, "_worktree_owner_alive", lambda side: False)
        monkeypatch.setattr(AS, "_live_session_in", lambda *a, **k: "")

    def _why(self, tree, saved):
        import socket
        from delfin.dashboard.agent_sessions import _worktree_is_orphaned
        side = {"path": str(tree), "host": socket.gethostname()}
        return _worktree_is_orphaned(side, saved_workspaces=[str(saved)])

    def test_plain_answers_hold(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        assert self._why(tree, tree / "sub") == \
            "a saved session would be reopened into it"
        assert self._why(tree, tmp_path / "other") == ""

    def test_a_saved_folder_reached_past_path_max_holds_it(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        with short_name_back_in(tmp_path, _mk(tree / "sub")) as ws:
            assert self._why(tree, ws) == \
                "a saved session would be reopened into it"

    def test_a_looping_saved_folder_holds_it(self, tmp_path):
        tree = _mk(tmp_path / "tree")
        assert self._why(tree, loop(tmp_path / "loop")) == \
            "a saved session would be reopened into it"


# ---------------------------------------------------------------------------
# the granting gates converted with these: unknown is outside
# ---------------------------------------------------------------------------

class TestScriptNames:
    @pytest.mark.parametrize("fn,sub", [("acceptance_path", None),
                                        ("setup_path", None)])
    def test_plain_answers_hold(self, tmp_path, fn, sub):
        from delfin.agent import benchmark_runner as BR
        f = getattr(BR, fn)
        base = tmp_path / (BR._ACCEPTANCE_DIR if fn == "acceptance_path"
                           else BR._SETUP_DIR)
        _mk(base)
        assert f("a.sh", root=tmp_path) == (base / "a.sh").resolve()
        for bad in ("../a.sh", "", "/etc/passwd"):
            with pytest.raises(ValueError, match="is outside"):
                f(bad, root=tmp_path)

    @pytest.mark.parametrize("fn", ["acceptance_path", "setup_path"])
    def test_a_looping_name_is_outside(self, tmp_path, fn):
        from delfin.agent import benchmark_runner as BR
        base = _mk(tmp_path / (BR._ACCEPTANCE_DIR if fn == "acceptance_path"
                               else BR._SETUP_DIR))
        loop(base / "a.sh")
        with pytest.raises(ValueError, match="is outside"):
            getattr(BR, fn)("a.sh", root=tmp_path)

    @pytest.mark.parametrize("fn", ["acceptance_path", "setup_path"])
    def test_a_link_out_past_path_max_is_outside(self, tmp_path, fn):
        from delfin.agent import benchmark_runner as BR
        base = _mk(tmp_path / (BR._ACCEPTANCE_DIR if fn == "acceptance_path"
                               else BR._SETUP_DIR))
        _exe(tmp_path / "elsewhere" / "a.sh")
        with link_out_past_path_max(base, tmp_path / "elsewhere",
                                    "a.sh") as name:
            with pytest.raises(ValueError, match="is outside"):
                getattr(BR, fn)(name, root=tmp_path)


class TestOwnTrash:
    @pytest.fixture
    def trash(self, monkeypatch, tmp_path):
        from delfin.agent import trash_paths
        t = _mk(tmp_path / "trash")
        monkeypatch.setattr(trash_paths, "of",
                            lambda perms: [Path(os.path.realpath(t))])
        return t

    def test_plain_answers_hold(self, trash, tmp_path):
        from delfin.agent.trash_paths import is_own_trash
        assert is_own_trash(trash / "f", None) is True
        assert is_own_trash(trash, None) is True
        assert is_own_trash(tmp_path / "f", None) is False

    def test_a_loop_in_the_trash_is_not_it(self, trash):
        from delfin.agent.trash_paths import is_own_trash
        assert is_own_trash(loop(trash / "loop"), None) is False

    def test_a_link_out_past_path_max_is_not_it(self, trash, tmp_path):
        from delfin.agent.trash_paths import is_own_trash
        with link_out_past_path_max(trash, _mk(tmp_path / "out")) as name:
            assert is_own_trash(name, None) is False


class TestTypedHiddenFolder:
    """The folder browser shows a hidden folder of the home only below the
    one the person typed (``_browse``'s ``typed``, nested in create_tab):
    the statements that compute it are run from the module's source."""

    @staticmethod
    def _typed(path, top):
        import delfin.dashboard.agent_sessions as AS
        from delfin.common.paths import is_within
        tree = ast.parse(Path(AS.__file__).read_text(encoding="utf-8"))
        fn = next(n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)
                  and n.name == "_browse")
        body = [s for s in fn.body if isinstance(s, ast.Assign)
                and isinstance(s.targets[0], ast.Name)
                and s.targets[0].id in ("top", "real", "typed")]
        ns = {"os": os, "is_within": is_within, "path": str(path),
              "folder_view": {"typed": top}}
        exec(compile(ast.Module(body=body, type_ignores=[]), "<_browse>",
                     "exec"), ns)
        return ns["typed"]

    def test_plain_answers_hold(self, tmp_path):
        top = str(_mk(tmp_path / ".hidden").resolve())
        assert self._typed(_mk(tmp_path / ".hidden" / "a"), top) is True
        assert self._typed(top, top) is True
        assert self._typed(_mk(tmp_path / "other"), top) is False
        assert self._typed(tmp_path, None) is False

    def test_a_loop_below_is_not_typed(self, tmp_path):
        top = str(_mk(tmp_path / ".hidden").resolve())
        assert self._typed(loop(Path(top) / "loop"), top) is False

    def test_a_link_out_past_path_max_is_not_typed(self, tmp_path):
        top = _mk(tmp_path / ".hidden").resolve()
        with link_out_past_path_max(top, _mk(tmp_path / "out"), "") as name:
            assert self._typed(name, str(top)) is False
