"""The protected inline containment gates answer what ``delfin.common.paths``
answers.

Fifteen gates in the protected files (``sandbox``, ``shell_sandbox``,
``api``, ``api_client``) decided inside/outside with ``os.path.realpath`` or
``Path.resolve``. Both keep a symlink loop where it sits from Python 3.13 on
(3.10-3.12 ``Path.resolve`` raises ``RuntimeError`` instead), and both keep a
component whose expanded name passes PATH_MAX where it sits on every Python,
while the kernel, given a name shorter than PATH_MAX, follows it. Each gate
now asks the owner, with the face its direction needs:

* where inside GRANTS (a read, an rm, an exemption, a pending change, an
  unhidden path), a path the owner cannot place is outside -- ``is_within``;
* where inside REFUSES (a masked dir, a forbidden or locked workspace, a
  tree-walk root, the home a workspace may not be), it is inside --
  ``is_within_or_unknown``.

The shapes are those of ``test_an_inline_path_gate_answers_as_the_owner_does``:
a self-loop, and a short name whose ``realpath`` gives up past PATH_MAX while
its last link leads elsewhere. Where neither shape reaches the containment
call (the link was already resolved strictly), a second name for the root is
simulated by ``os.stat`` -- the identity the refusing face follows -- so a
swapped face is still seen.
"""
from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from tests.test_an_inline_path_gate_answers_as_the_owner_does import (
    _short_name_back_in,
)


def _loop(at: Path) -> Path:
    os.symlink(str(at), str(at))
    return at


@pytest.fixture
def alias(monkeypatch):
    """``alias(name, real)``: ``os.stat(name)`` answers ``real``'s identity,
    as a bind mount of ``real`` at ``name`` would. Only that exact name."""
    real_stat = os.stat

    def make(name: Path, real: Path) -> None:
        def stat(p, *a, **k):
            if not isinstance(p, int) and os.fspath(p) == str(name):
                return real_stat(str(real), *a, **k)
            return real_stat(p, *a, **k)
        monkeypatch.setattr(os, "stat", stat)
    return make


# ---------------------------------------------------------------------------
# sandbox._in_workspace (grants: a workspace venv tool is auto-allowed)
# ---------------------------------------------------------------------------

class TestSandboxInWorkspace:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.sandbox import _in_workspace
        ws = tmp_path / "ws"
        (ws / ".venv" / "bin").mkdir(parents=True)
        assert _in_workspace(str(ws / ".venv/bin/pip"), str(ws)) is True
        assert _in_workspace(".venv/bin/pip", str(ws)) is True
        assert _in_workspace(str(tmp_path / "x/pip"), str(ws)) is False
        assert _in_workspace("pip", str(ws)) is False

    def test_a_looping_dir_is_not_the_workspace(self, tmp_path):
        from delfin.agent.sandbox import _in_workspace
        ws = tmp_path / "ws"
        ws.mkdir()
        _loop(ws / "loop")
        assert _in_workspace(str(ws / "loop" / "pip"), str(ws)) is False

    def test_a_tool_reached_out_past_path_max_is_not_the_workspace(
            self, tmp_path):
        from delfin.agent.sandbox import _in_workspace
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        with _short_name_back_in(ws, out) as name:
            assert _in_workspace(name + "/pip", str(ws)) is False


# ---------------------------------------------------------------------------
# sandbox._is_tree_walk_root (refuses: a walk over HOME or above it)
# ---------------------------------------------------------------------------

class TestTreeWalkRoot:
    @pytest.fixture
    def home(self, monkeypatch, tmp_path):
        h = tmp_path / "home"
        (h / "proj").mkdir(parents=True)
        monkeypatch.setattr(Path, "home", lambda: h)
        return h

    def test_plain_answers_hold(self, home, tmp_path):
        from delfin.agent.sandbox import _is_tree_walk_root, tree_walk_refusal
        assert _is_tree_walk_root(home) is True
        assert _is_tree_walk_root(tmp_path) is True
        assert _is_tree_walk_root(home / "proj") is False
        assert tree_walk_refusal(f"find {home}") is not None
        assert tree_walk_refusal(f"find {home / 'proj'}") is None

    def test_home_reached_past_path_max_is_a_walk_root(self, home, tmp_path):
        from delfin.agent.sandbox import _is_tree_walk_root, tree_walk_refusal
        with _short_name_back_in(tmp_path, home) as name:
            assert _is_tree_walk_root(Path(name)) is True
            assert tree_walk_refusal(f"find {name} -name x") is not None

    def test_a_looping_root_may_hold_home(self, home, tmp_path):
        from delfin.agent.sandbox import _is_tree_walk_root, tree_walk_refusal
        loop = _loop(tmp_path / "loop")
        assert _is_tree_walk_root(loop) is True
        assert tree_walk_refusal(f"du -sh {loop}") is not None


# ---------------------------------------------------------------------------
# shell_sandbox._landlock_hide_paths' _inside (grants: a hide is dropped)
# ---------------------------------------------------------------------------

class TestLandlockHides:
    @pytest.fixture
    def codes_at(self, monkeypatch):
        from delfin.agent import approval_code

        def make(d):
            monkeypatch.setattr(approval_code, "codes_dir", lambda: Path(d))
        return make

    def test_plain_answers_hold(self, tmp_path, codes_at):
        from delfin.agent.shell_sandbox import _landlock_hide_paths
        ws = tmp_path / "ws"
        ws.mkdir()
        codes_at(ws / "approval_codes")
        code = str((ws / "approval_codes").resolve())
        assert code not in _landlock_hide_paths([str(ws)])
        assert code in _landlock_hide_paths([str(tmp_path / "elsewhere")])

    def test_a_code_dir_reached_out_past_path_max_stays_hidden(
            self, tmp_path, codes_at):
        from delfin.agent.shell_sandbox import _landlock_hide_paths
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        (out / "codes").mkdir(parents=True)
        with _short_name_back_in(ws, out / "codes") as name:
            codes_at(name)
            hides = _landlock_hide_paths([str(ws)])
            assert str(Path(name).resolve()) in hides

    def test_a_code_dir_under_a_looping_root_stays_hidden(
            self, tmp_path, codes_at):
        from delfin.agent.shell_sandbox import _landlock_hide_paths
        codes = tmp_path / "codes"
        codes_at(codes)
        loop = _loop(tmp_path / "loop")
        code = str(codes.resolve())
        assert code in _landlock_hide_paths([str(loop)])

    def test_a_second_name_for_the_root_is_not_the_root(
            self, tmp_path, codes_at, alias):
        from delfin.agent.shell_sandbox import _landlock_hide_paths
        ws, other = tmp_path / "ws", tmp_path / "other"
        ws.mkdir()
        other.mkdir()
        codes_at(other / "approval_codes")
        alias(other, ws)
        code = str((other / "approval_codes").resolve())
        assert code in _landlock_hide_paths([str(ws)])


# ---------------------------------------------------------------------------
# api._resolve_within_roots (grants: a folder operation)
# ---------------------------------------------------------------------------

class TestResolveWithinRoots:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.api import _resolve_within_roots
        root = tmp_path / "calc"
        (root / "a").mkdir(parents=True)
        assert _resolve_within_roots(str(root / "a"), [str(root)]) \
            == (root / "a").resolve()
        assert _resolve_within_roots(str(root), [str(root)]) == root.resolve()
        with pytest.raises(ValueError, match="outside allowed roots"):
            _resolve_within_roots(str(tmp_path), [str(root)])

    def test_a_looping_path_is_outside(self, tmp_path):
        from delfin.api import _resolve_within_roots
        root = tmp_path / "calc"
        root.mkdir()
        loop = _loop(root / "loop")
        with pytest.raises(ValueError):
            _resolve_within_roots(str(loop), [str(root)])

    def test_a_folder_reached_out_past_path_max_is_outside(self, tmp_path):
        from delfin.api import _resolve_within_roots
        root, out = tmp_path / "calc", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        with _short_name_back_in(root, out) as name:
            with pytest.raises(ValueError):
                _resolve_within_roots(name, [str(root)])

    def test_a_second_name_for_the_root_is_not_the_root(self, tmp_path,
                                                        alias):
        from delfin.api import _resolve_within_roots
        root, other = tmp_path / "calc", tmp_path / "other"
        root.mkdir()
        other.mkdir()
        alias(other, root)
        with pytest.raises(ValueError):
            _resolve_within_roots(str(other / "x"), [str(root)])


# ---------------------------------------------------------------------------
# api_client._bash_symlink_escapes (grants: a token is not reported)
# ---------------------------------------------------------------------------

class TestBashSymlinkEscapes:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.api_client import _bash_symlink_escapes
        ws, out = tmp_path / "ws", tmp_path / "out"
        (ws / "d").mkdir(parents=True)
        out.mkdir()
        (ws / "d" / "f.txt").write_text("x")
        (out / "s.txt").write_text("x")
        os.symlink(str(out / "s.txt"), str(ws / "d" / "s.txt"))
        assert _bash_symlink_escapes("cat d/f.txt", ws) == []
        got = _bash_symlink_escapes("cat d/s.txt", ws)
        assert len(got) == 1 and got[0].startswith("d/s.txt -> ")

    def test_a_looping_token_is_reported(self, tmp_path):
        from delfin.agent.api_client import _bash_symlink_escapes
        ws = tmp_path / "ws"
        (ws / "d").mkdir(parents=True)
        _loop(ws / "d" / "loop")
        assert len(_bash_symlink_escapes("cat d/loop", ws)) == 1

    def test_a_token_leading_out_past_path_max_is_reported(self, tmp_path):
        from delfin.agent.api_client import _bash_symlink_escapes
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (out / "s.txt").write_text("x")
        with _short_name_back_in(ws, out / "s.txt") as name:
            rel = os.path.relpath(name, str(ws))
            assert len(_bash_symlink_escapes(f"cat {rel}", ws)) == 1

    def test_a_second_name_for_the_workspace_is_not_it(self, tmp_path,
                                                       alias):
        from delfin.agent.api_client import _bash_symlink_escapes
        ws, other = tmp_path / "ws", tmp_path / "other"
        (ws / "d").mkdir(parents=True)
        other.mkdir()
        (other / "s.txt").write_text("x")
        os.symlink(str(other / "s.txt"), str(ws / "d" / "s.txt"))
        alias(other, ws)
        assert len(_bash_symlink_escapes("cat d/s.txt", ws)) == 1


# ---------------------------------------------------------------------------
# api_client.bind_agent_workspace (refuses: home or an ancestor of it)
# ---------------------------------------------------------------------------

class TestBindAgentWorkspace:
    @pytest.fixture
    def home(self, monkeypatch, tmp_path):
        h = tmp_path / "home"
        h.mkdir()
        monkeypatch.setattr(Path, "home", lambda: h)
        return h

    @staticmethod
    def _perms(*roots):
        return SimpleNamespace(all_workspace_roots=lambda: list(roots),
                               agent_workspace_dir=None)

    def test_plain_answers_hold(self, home, tmp_path):
        from delfin.agent.api_client import bind_agent_workspace
        aw = home / "aw"
        aw.mkdir()
        perms = self._perms(aw, home, tmp_path)
        assert bind_agent_workspace(perms, str(home)) is None
        assert bind_agent_workspace(perms, str(tmp_path)) is None
        assert bind_agent_workspace(perms, str(aw)) == aw.resolve()

    def test_home_reached_past_path_max_is_not_bound(self, home, tmp_path):
        from delfin.agent.api_client import bind_agent_workspace
        with _short_name_back_in(tmp_path, home) as name:
            perms = self._perms(name)
            assert bind_agent_workspace(perms, name) is None
            assert perms.agent_workspace_dir is None


# ---------------------------------------------------------------------------
# api_client._execute_grep_file (grants: a link's target is read)
# ---------------------------------------------------------------------------

class TestGrepFileLinks:
    @staticmethod
    def _grep(ws):
        from delfin.agent import api_client as A
        perms = A.KitToolPermissions(workspace=str(ws))
        out = A._DocToolExecutor()._execute_grep_file(
            {"pattern": "NEEDLE", "path": "."}, perms)
        return out

    def test_plain_answers_hold(self, tmp_path):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (ws / "in.txt").write_text("NEEDLE in\n")
        (out / "o.txt").write_text("NEEDLE out\n")
        os.symlink(str(ws / "in.txt"), str(ws / "lin.txt"))
        os.symlink(str(out / "o.txt"), str(ws / "lout.txt"))
        got = self._grep(ws)
        assert "NEEDLE in" in got and "NEEDLE out" not in got

    def test_a_looping_link_reads_nothing(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "in.txt").write_text("NEEDLE in\n")
        _loop(ws / "loop.txt")
        assert "NEEDLE in" in self._grep(ws)

    def test_a_link_into_a_second_name_is_not_read(self, tmp_path, alias):
        ws, other = tmp_path / "ws", tmp_path / "other"
        ws.mkdir()
        other.mkdir()
        (other / "o.txt").write_text("NEEDLE out\n")
        os.symlink(str(other / "o.txt"), str(ws / "lout.txt"))
        alias(other, ws)
        assert "NEEDLE out" not in self._grep(ws)


# ---------------------------------------------------------------------------
# api_client._in_runtime_masked_dir (refuses: a masked dir is not read)
# ---------------------------------------------------------------------------

class TestRuntimeMaskedDir:
    @pytest.fixture
    def masked(self, monkeypatch, tmp_path):
        from delfin.agent import sandbox
        d = tmp_path / "masked"
        d.mkdir()
        monkeypatch.setattr(sandbox, "runtime_masked_dirs",
                            lambda: [str(d.resolve())])
        return d

    def test_plain_answers_hold(self, masked, tmp_path):
        from delfin.agent.api_client import _in_runtime_masked_dir
        assert _in_runtime_masked_dir(masked / "k") is True
        assert _in_runtime_masked_dir(masked) is True
        assert _in_runtime_masked_dir(tmp_path / "k") is False
        os.symlink(str(masked), str(tmp_path / "via"))
        assert _in_runtime_masked_dir(tmp_path / "via" / "k") is True

    def test_a_masked_dir_reached_past_path_max_is_masked(self, masked,
                                                          tmp_path):
        from delfin.agent.api_client import _in_runtime_masked_dir
        with _short_name_back_in(tmp_path, masked) as name:
            assert _in_runtime_masked_dir(name) is True

    def test_a_looping_path_may_be_masked(self, masked, tmp_path):
        from delfin.agent.api_client import _in_runtime_masked_dir
        assert _in_runtime_masked_dir(_loop(tmp_path / "loop")) is True


# ---------------------------------------------------------------------------
# api_client._is_ancestor_of_workspace (a hint: names the checkout above)
# ---------------------------------------------------------------------------

class TestAncestorOfWorkspace:
    def _f(self, *a):
        from delfin.agent.api_client import _DocToolExecutor
        return _DocToolExecutor._is_ancestor_of_workspace(*a)

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "repo" / "fixtures" / "ws"
        ws.mkdir(parents=True)
        assert self._f(str(tmp_path / "repo"), ws) is True
        assert self._f(str(ws), ws) is False
        assert self._f(str(ws / "sub"), ws) is False
        assert self._f("repo", ws) is False

    def test_a_looping_path_names_no_ancestor(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        assert self._f(str(_loop(tmp_path / "loop")), ws) is False

    def test_an_ancestor_reached_past_path_max_is_not_named(self, tmp_path):
        ws = tmp_path / "repo" / "ws"
        ws.mkdir(parents=True)
        with _short_name_back_in(tmp_path, tmp_path / "repo") as name:
            assert self._f(name, ws) is False


# ---------------------------------------------------------------------------
# api_client._is_forbidden_workspace_root (refuses: home or above)
# ---------------------------------------------------------------------------

class TestForbiddenWorkspaceRoot:
    @pytest.fixture
    def home(self, monkeypatch, tmp_path):
        h = tmp_path / "home"
        (h / "proj").mkdir(parents=True)
        monkeypatch.setattr(Path, "home", lambda: h)
        return h

    def test_plain_answers_hold(self, home, tmp_path):
        from delfin.agent.api_client import _is_forbidden_workspace_root
        assert _is_forbidden_workspace_root(home) is True
        assert _is_forbidden_workspace_root(tmp_path) is True
        assert _is_forbidden_workspace_root(home / "proj") is False
        assert _is_forbidden_workspace_root("/etc") is True
        assert _is_forbidden_workspace_root(None) is True

    def test_home_reached_past_path_max_is_forbidden(self, home, tmp_path):
        from delfin.agent.api_client import _is_forbidden_workspace_root
        with _short_name_back_in(tmp_path, home) as name:
            assert _is_forbidden_workspace_root(name) is True

    def test_a_looping_root_is_forbidden(self, home, tmp_path):
        from delfin.agent.api_client import _is_forbidden_workspace_root
        assert _is_forbidden_workspace_root(_loop(tmp_path / "loop")) is True


# ---------------------------------------------------------------------------
# api_client._DocToolExecutor._keep_unapproved_change (grants: kept pending)
# ---------------------------------------------------------------------------

class TestKeepUnapprovedChange:
    @pytest.fixture
    def staged(self, monkeypatch):
        from delfin.agent import pending_changes
        seen = []

        def stage(*a, **k):
            seen.append(k)
            return {"id": "c1"}
        monkeypatch.setattr(pending_changes, "stage", stage)
        return seen

    @staticmethod
    def _keep(ws, target):
        from delfin.agent import api_client as A
        perms = A.KitToolPermissions(workspace=str(ws))
        return A._DocToolExecutor()._keep_unapproved_change(
            "write_file", {"path": str(target), "content": "new\n"},
            Path(target), perms)

    def test_plain_answers_hold(self, tmp_path, staged):
        ws = tmp_path / "ws"
        ws.mkdir()
        assert "pending change c1" in self._keep(ws, ws / "f.txt")
        assert self._keep(ws, tmp_path / "f.txt") == ""
        assert len(staged) == 1

    def test_a_target_reached_out_past_path_max_is_not_kept(self, tmp_path,
                                                            staged):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (out / "f.txt").write_text("old\n")
        with _short_name_back_in(ws, out / "f.txt") as name:
            assert self._keep(ws, name) == ""
        assert staged == []

    def test_a_target_in_a_second_name_is_not_kept(self, tmp_path, staged,
                                                   alias):
        ws, other = tmp_path / "ws", tmp_path / "other"
        ws.mkdir()
        other.mkdir()
        alias(other, ws)
        assert self._keep(ws, other / "f.txt") == ""
        assert staged == []


# ---------------------------------------------------------------------------
# api_client._own_scratch_target (grants: rm -rf of own scratch)
# ---------------------------------------------------------------------------

class TestOwnScratchTarget:
    @staticmethod
    def _own(ws, target, made):
        from delfin.agent.api_client import _own_scratch_target
        return _own_scratch_target(SimpleNamespace(workspace=str(ws)),
                                   target, ws, {}, made)

    @staticmethod
    def _made(ws, target):
        lexical = Path(os.path.normpath(str(ws / target)))
        return {str(Path(os.path.realpath(str(lexical.parent)))
                    / lexical.name)}

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        assert self._own(ws, "build", self._made(ws, "build")) is True
        assert self._own(ws, "build", set()) is False
        assert self._own(ws, "../x", self._made(ws, "../x")) is False
        assert self._own(ws, ".", self._made(ws, ".")) is False

    def test_a_target_under_a_loop_is_not_own_scratch(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        _loop(ws / "loop")
        assert self._own(ws, "loop/x", self._made(ws, "loop/x")) is False

    def test_a_target_reached_out_past_path_max_is_not_own_scratch(
            self, tmp_path):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        with _short_name_back_in(ws, out) as name:
            rel = os.path.relpath(name, str(ws)) + "/x"
            assert self._own(ws, rel, self._made(ws, rel)) is False


# ---------------------------------------------------------------------------
# api_client._canonical_patch_arguments' _read (grants: a file is read)
# ---------------------------------------------------------------------------

class TestPatchEnvelopeRead:
    @staticmethod
    def _apply(ws, rel):
        from delfin.agent import api_client as A
        perms = A.KitToolPermissions(workspace=str(ws))
        args = {"diff": ("*** Begin Patch\n"
                         f"*** Update File: {rel}\n"
                         "@@\n-old\n+new\n"
                         "*** End Patch\n")}
        return A._canonical_patch_arguments(args, perms), args

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "f.txt").write_text("old\n")
        err, args = self._apply(ws, "f.txt")
        assert err is None and "+new" in args["diff"]
        err, _ = self._apply(ws, "../f.txt")
        assert err is not None and "outside the workspace" in err

    def test_a_looping_file_is_outside(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        _loop(ws / "loop.txt")
        err, _ = self._apply(ws, "loop.txt")
        assert err is not None and "outside the workspace" in err

    def test_a_file_reached_out_past_path_max_is_outside(self, tmp_path):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (out / "f.txt").write_text("old\n")
        with _short_name_back_in(ws, out / "f.txt") as name:
            err, _ = self._apply(ws, os.path.relpath(name, str(ws)))
            assert err is not None and "outside the workspace" in err


# ---------------------------------------------------------------------------
# api_client._scoped_test_dir (grants: the verify run is narrowed)
# ---------------------------------------------------------------------------

class TestScopedTestDir:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.api_client import _scoped_test_dir
        ws = tmp_path / "ws"
        (ws / "pkg" / "tests").mkdir(parents=True)
        (ws / "pkg" / "tests" / "test_a.py").write_text("")
        (ws / "pkg" / "m.py").write_text("")
        assert _scoped_test_dir([str(ws / "pkg" / "m.py")], ws) \
            == (ws / "pkg").resolve()
        (tmp_path / "o.py").write_text("")
        assert _scoped_test_dir([str(tmp_path / "o.py")], ws) is None

    def test_an_edit_in_a_second_name_is_not_scoped(self, tmp_path, alias):
        from delfin.agent.api_client import _scoped_test_dir
        ws, other = tmp_path / "ws", tmp_path / "other"
        ws.mkdir()
        other.mkdir()
        (other / "conftest.py").write_text("")
        (other / "m.py").write_text("")
        alias(other, ws)
        assert _scoped_test_dir([str(other / "m.py")], ws) is None

    def test_an_edit_under_a_loop_is_not_scoped_outside(self, tmp_path):
        from delfin.agent.api_client import _scoped_test_dir
        ws, other = tmp_path / "ws", tmp_path / "other"
        ws.mkdir()
        other.mkdir()
        (other / "conftest.py").write_text("")
        _loop(other / "loop")
        assert _scoped_test_dir([str(other / "loop" / "m.py")], ws) is None


# ---------------------------------------------------------------------------
# api_client._workspace_is_locked (refuses: an office folder is locked)
# ---------------------------------------------------------------------------

class TestWorkspaceIsLocked:
    @pytest.fixture
    def office(self, monkeypatch, tmp_path):
        from delfin.agent import api_client as A
        d = tmp_path / "office"
        d.mkdir()
        monkeypatch.setattr(A, "_LOCKED_ROOTS_CACHE", (d.resolve(),))
        return d

    def test_plain_answers_hold(self, office, tmp_path):
        from delfin.agent.api_client import _workspace_is_locked
        assert _workspace_is_locked(office) is True
        assert _workspace_is_locked(office / "2026") is True
        assert _workspace_is_locked(tmp_path / "src") is False
        assert _workspace_is_locked(None) is False

    def test_an_office_reached_past_path_max_is_locked(self, office,
                                                       tmp_path):
        from delfin.agent.api_client import _workspace_is_locked
        with _short_name_back_in(tmp_path, office) as name:
            assert _workspace_is_locked(name) is True

    def test_a_looping_workspace_may_be_an_office(self, office, tmp_path):
        from delfin.agent.api_client import _workspace_is_locked
        assert _workspace_is_locked(_loop(tmp_path / "loop")) is True

