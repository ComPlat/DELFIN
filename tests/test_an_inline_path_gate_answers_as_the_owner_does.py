"""The inline containment gates answer what ``delfin.common.paths`` answers.

Four gates decided inside/outside on their own with ``os.path.realpath``,
which keeps two things where they sit, on every Python: a symlink loop, and
a component whose absolute name passes PATH_MAX (``lstat`` fails with
ENAMETOOLONG, the walk goes on lexically). A process standing deeper in the
tree, or the kernel resolving a short name through a link, still follows
such a component. Pinned per gate, red on the base:

* where inside GRANTS (``bypass_scope.in_scratch``: write freely), a loop
  and a link past PATH_MAX that points out read as inside;
* where inside REFUSES (``overlay_exec._overlay``: a layer beneath its own
  root; ``member_tools.tool_dirs``: a PATH entry in the hidden state tree;
  ``audit_ownership._inside``: a log in the account's tree;
  ``memory_store.is_office_workspace``: a folder in an office tree), a short name
  whose realpath expansion passes PATH_MAX and whose last link points back
  in read as outside.
"""
from __future__ import annotations

import os
import shutil
import sys
from contextlib import contextmanager
from pathlib import Path

import pytest

import conftest

SEG = "d" * 200

#: A user namespace that may bind: the real-mount half of the identity rule.
#: Through the census decorator (``conftest.requires_a_cage_layer``), so an
#: environment that promised a cage fails here instead of skipping.
needs_unshare = conftest.requires_a_cage_layer(
    sys.platform.startswith("linux") and shutil.which("unshare") is not None,
    "Linux unshare")


@contextmanager
def _deep(base: Path, depth: int):
    """``base/SEG/SEG/...`` (``depth`` levels) made through dir fds, so its
    absolute name may pass PATH_MAX; yields the fd of the deepest level and
    removes the chain (by fd, as no name reaches it) afterwards. Links made
    at the bottom go in ``made`` for the cleanup."""
    fds = [os.open(str(base), os.O_RDONLY)]
    made: list[str] = []
    try:
        for _ in range(depth):
            os.mkdir(SEG, dir_fd=fds[-1])
            fds.append(os.open(SEG, os.O_RDONLY, dir_fd=fds[-1]))
        yield fds[-1], made
    finally:
        for name in made:
            try:
                os.unlink(name, dir_fd=fds[-1])
            except OSError:
                pass
        for i in range(len(fds) - 1, 0, -1):
            os.close(fds[i])
            os.rmdir(SEG, dir_fd=fds[i - 1])
        os.close(fds[0])


def _chain(n: int) -> str:
    return "/".join([SEG] * n)


@contextmanager
def _short_name_back_in(tmp_path: Path, target: Path):
    """A name under ``tmp_path/o`` shorter than PATH_MAX that the kernel
    resolves to ``target``, while ``realpath`` gives up past PATH_MAX and
    reads it outside: ``o/A`` -> ``o/SEG^11``, then eleven more SEG levels
    (expanded: past PATH_MAX), then a link ``L`` -> ``target``."""
    outside = tmp_path / "o"
    outside.mkdir()
    with _deep(outside, 22) as (fd, made):
        os.symlink(str(target), "L", dir_fd=fd)
        made.append("L")
        os.symlink(str(outside / _chain(11)), str(outside / "A"))
        name = f"{outside}/A/{_chain(11)}/L"
        assert len(name) < 4096 and len(os.fsencode(
            str(outside / _chain(22)))) > 4096
        # the kernel follows it in; realpath reads it outside
        assert os.stat(name).st_ino == os.stat(str(target)).st_ino
        assert not os.path.realpath(name).startswith(str(target))
        yield name


# ---------------------------------------------------------------------------
# the owner's refusing face
# ---------------------------------------------------------------------------

class TestIsWithinOrUnknown:
    def test_answerable_paths_get_is_within_s_answer(self, tmp_path):
        from delfin.common.paths import is_within_or_unknown
        (tmp_path / "in").mkdir()
        assert is_within_or_unknown(tmp_path / "in" / "x", tmp_path) is True
        assert is_within_or_unknown(tmp_path, tmp_path / "in") is False
        assert is_within_or_unknown(tmp_path, tmp_path) is True
        assert is_within_or_unknown(tmp_path, tmp_path,
                                    include_root=False) is False

    def test_an_unanswerable_path_may_be_inside(self, tmp_path):
        from delfin.common.paths import is_within_or_unknown
        loop = tmp_path / "loop"
        os.symlink(str(loop), str(loop))
        other = tmp_path / "other"
        other.mkdir()
        assert is_within_or_unknown(loop / "x", other) is True
        assert is_within_or_unknown(other, loop) is True
        assert is_within_or_unknown(f"{other}/a\0b", other) is True
        assert is_within_or_unknown("", other) is True
        assert is_within_or_unknown(other, "") is True


    def test_a_case_variant_on_a_folding_file_system_is_inside(
            self, tmp_path, monkeypatch):
        # Measured by simulation: this host's file systems are
        # case-sensitive, so stat() is made to fold case below tmp_path the
        # way APFS/NTFS do. The text reads ``HIDDEN`` outside ``hidden``;
        # the identity check finds the same directory.
        from delfin.common import paths
        root = tmp_path / "hidden"
        (root / "bin").mkdir(parents=True)
        real_stat = os.stat
        cut = len(str(tmp_path))

        def folding_stat(p, *a, **k):
            text = os.fspath(p)
            if text.startswith(str(tmp_path)):
                text = text[:cut] + text[cut:].lower()
            return real_stat(text, *a, **k)

        monkeypatch.setattr(paths.os, "stat", folding_stat)
        variant = tmp_path / "HIDDEN" / "Bin"
        assert paths.is_within(variant, root) is False  # the text answer
        assert paths.is_within_or_unknown(variant, root) is True
        assert paths.is_within_or_unknown(tmp_path / "HIDDEN", root) is True
        assert paths.is_within_or_unknown(tmp_path / "HIDDEN", root,
                                          include_root=False) is False
        assert paths.is_within_or_unknown(tmp_path / "Other", root) is False

    @needs_unshare
    def test_a_bind_mount_of_the_root_is_inside(self, tmp_path):
        # The same identity rule, measured for real where a user namespace
        # may bind (skipped where unprivileged namespaces are off).
        import subprocess
        root, alias = tmp_path / "hidden", tmp_path / "alias"
        (root / "bin").mkdir(parents=True)
        alias.mkdir()
        probe = ("import sys; from delfin.common.paths import "
                 "is_within_or_unknown as f; "
                 "print(f(sys.argv[1], sys.argv[2]), f(sys.argv[3], "
                 "sys.argv[2]))")
        cmd = ["unshare", "-rm", "sh", "-c",
               'mount --bind "$1" "$2" && exec "$3" -c "$4" "$5" "$1" "$6"',
               "sh", str(root), str(alias), sys.executable, probe,
               str(alias / "bin"), str(tmp_path / "elsewhere")]
        env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve()
                                              .parent.parent))
        res = subprocess.run(cmd, capture_output=True, text=True, env=env,
                             timeout=60)
        if res.returncode != 0 and not res.stdout.strip():
            pytest.skip(f"no bind mount here: {res.stderr.strip()[:120]}")
        assert res.stdout.split() == ["True", "False"], res.stderr


# ---------------------------------------------------------------------------
# inside grants: bypass_scope.in_scratch
# ---------------------------------------------------------------------------

class TestInScratch:
    @pytest.fixture
    def scratch(self, tmp_path, monkeypatch):
        from delfin.agent import bypass_scope
        root = tmp_path / "scratch"
        root.mkdir()
        monkeypatch.setattr(bypass_scope, "scratch_root",
                            lambda: os.path.realpath(str(root)))
        return root

    def test_plain_answers_hold(self, scratch, tmp_path):
        from delfin.agent.bypass_scope import in_scratch
        assert in_scratch(scratch / "f") is True
        assert in_scratch(scratch) is False
        assert in_scratch(tmp_path / "f") is False
        os.symlink(str(tmp_path), str(scratch / "out"))
        assert in_scratch(scratch / "out" / "f") is False

    def test_a_link_loop_is_not_scratch(self, scratch):
        from delfin.agent.bypass_scope import in_scratch
        loop = scratch / "loop"
        os.symlink(str(loop), str(loop))
        assert in_scratch(loop) is False
        assert in_scratch(loop / "f") is False

    def test_a_link_out_past_path_max_is_not_scratch(self, scratch,
                                                     tmp_path):
        from delfin.agent.bypass_scope import in_scratch
        out = tmp_path / "outside"
        out.mkdir()
        with _deep(scratch, 22) as (fd, made):
            os.symlink(str(out), "out", dir_fd=fd)
            made.append("out")
            far = f"{scratch}/{_chain(22)}/out/f"
            assert in_scratch(far) is False


# ---------------------------------------------------------------------------
# inside refuses: overlay_exec, member_tools, audit_ownership
# ---------------------------------------------------------------------------

class TestOverlayLayer:
    @pytest.fixture
    def mounts(self, monkeypatch):
        from delfin.agent import overlay_exec
        seen = []
        monkeypatch.setattr(overlay_exec, "_mount",
                            lambda *a, **k: seen.append(a))
        return seen

    def test_plain_answers_hold(self, tmp_path, mounts):
        from delfin.agent.overlay_exec import _overlay
        root, upper, work = (tmp_path / n for n in ("root", "up", "work"))
        for d in (root, upper, work, root / "in"):
            d.mkdir()
        _overlay(str(root), str(upper), str(work))
        assert len(mounts) == 1
        with pytest.raises(OSError, match="beneath"):
            _overlay(str(root), str(root / "in"), str(work))
        os.symlink(str(root / "in"), str(tmp_path / "alias"))
        with pytest.raises(OSError, match="beneath"):
            _overlay(str(root), str(tmp_path / "alias"), str(work))
        assert len(mounts) == 1

    def test_a_layer_reached_past_path_max_is_beneath(self, tmp_path,
                                                      mounts):
        from delfin.agent.overlay_exec import _overlay
        root, work = tmp_path / "root", tmp_path / "work"
        (root / "in").mkdir(parents=True)
        work.mkdir()
        with _short_name_back_in(tmp_path, root / "in") as upper:
            with pytest.raises(OSError, match="beneath"):
                _overlay(str(root), upper, str(work))
        assert mounts == []

    def test_a_layer_that_cannot_be_opened_is_refused(self, tmp_path,
                                                      mounts):
        from delfin.agent.overlay_exec import _overlay
        root, work = tmp_path / "root", tmp_path / "work"
        root.mkdir()
        work.mkdir()
        loop = tmp_path / "loop"
        os.symlink(str(loop), str(loop))
        with pytest.raises(OSError):
            _overlay(str(root), str(loop), str(work))
        assert mounts == []


class TestMemberToolDirs:
    def _dirs(self, monkeypatch, tmp_path, tc):
        from delfin.agent import benchmark_runner
        from delfin.agent.swarm import member_tools, repo_python
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
        monkeypatch.setattr(benchmark_runner, "toolchain_bin",
                            lambda: Path(tc))
        monkeypatch.setattr(repo_python, "env_prefixes", lambda name: [])
        return member_tools.tool_dirs()

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        hidden = tmp_path / "home" / ".delfin" / "bin"
        hidden.mkdir(parents=True)
        free = tmp_path / "tools"
        free.mkdir()
        assert self._dirs(monkeypatch, tmp_path, free) == [str(free)]
        assert self._dirs(monkeypatch, tmp_path, hidden) == []
        os.symlink(str(hidden), str(tmp_path / "alias"))
        assert self._dirs(monkeypatch, tmp_path, tmp_path / "alias") == []

    def test_a_hidden_dir_reached_past_path_max_is_left_out(
            self, monkeypatch, tmp_path):
        hidden = tmp_path / "home" / ".delfin" / "bin"
        hidden.mkdir(parents=True)
        with _short_name_back_in(tmp_path, hidden) as name:
            assert self._dirs(monkeypatch, tmp_path, name) == []

    def test_a_looping_dir_is_left_out(self, monkeypatch, tmp_path):
        (tmp_path / "home").mkdir()
        loop = tmp_path / "loop"
        os.symlink(str(loop), str(loop))
        assert self._dirs(monkeypatch, tmp_path, loop) == []


class TestAuditLogOwnership:
    def test_a_log_reached_past_path_max_is_inside(self, tmp_path):
        from delfin.agent import audit_ownership as AO
        tree = tmp_path / "account"
        tree.mkdir()
        with _short_name_back_in(tmp_path, tree) as name:
            assert AO._inside(Path(name) / "audit.log", tree) is True

    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent import audit_ownership as AO
        (tmp_path / "account").mkdir()
        assert AO._inside(tmp_path / "account" / "a.log",
                          tmp_path / "account") is True
        assert AO._inside(tmp_path / "a.log", tmp_path / "account") is False


class TestOfficeWorkspace:
    """``memory_store.is_office_workspace`` is a refusing gate: inside a
    registered office folder, a checkout's hooks are ineligible
    (``hooks``) and a memory is filed in the office domain whatever the
    write asked for. A workspace whose place cannot be told may lie in an
    office folder, so it is one."""

    @pytest.fixture
    def office(self, monkeypatch, tmp_path):
        from delfin.agent import memory_store as ms
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
        monkeypatch.setattr(ms, "_office_ws_cache", None, raising=False)
        (tmp_path / "home").mkdir()
        d = tmp_path / "office"
        d.mkdir()
        ms.register_office_workspace(d)
        return ms, d

    def test_plain_answers_hold(self, office, tmp_path):
        ms, d = office
        assert ms.is_office_workspace(d) is True
        assert ms.is_office_workspace(d / "2026" / "invoices") is True
        (tmp_path / "src").mkdir()
        assert ms.is_office_workspace(tmp_path / "src") is False

    def test_a_folder_reached_past_path_max_is_office(self, office,
                                                       tmp_path):
        ms, d = office
        with _short_name_back_in(tmp_path, d) as name:
            assert ms.is_office_workspace(name) is True

    def test_a_looping_folder_inside_is_office(self, office):
        ms, d = office
        loop = d / "loop"
        os.symlink(str(loop), str(loop))
        assert ms.is_office_workspace(loop / "x") is True

    def test_an_unreachable_registered_folder_claims_nothing_else(
            self, office, tmp_path):
        ms, d = office
        locked = tmp_path / "locked"
        (locked / "office2").mkdir(parents=True)
        ms.register_office_workspace(locked / "office2")
        (tmp_path / "src").mkdir()
        locked.chmod(0)
        try:
            if os.access(str(locked), os.R_OK | os.X_OK):
                pytest.skip("permissions are not enforced for this user")
            assert ms.is_office_workspace(tmp_path / "src") is False
            assert ms.is_office_workspace(d / "x") is True
        finally:
            locked.chmod(0o700)


# ---------------------------------------------------------------------------
# granting gates: a path whose place cannot be told is outside
# ---------------------------------------------------------------------------
#
# Each of these gates grants something to a path inside its root (a read,
# a write, a restore). A link loop is a path ``is_within`` cannot answer,
# so it is refused by the containment check itself -- not left to fail
# later at the open. Each case is red when the gate is given the refusing
# face (``is_within_or_unknown``) instead.


def _loop(at: Path) -> Path:
    os.symlink(str(at), str(at))
    return at


class TestGrantingGatesRefuseALoop:
    @pytest.fixture
    def home(self, monkeypatch, tmp_path):
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
        (tmp_path / "home").mkdir()
        return tmp_path / "home"

    def test_skill_files_in_leaves_a_looping_skill_out(self, tmp_path):
        from delfin.agent.skills import skill_files_in
        d = tmp_path / "skills"
        d.mkdir()
        (d / "real.md").write_text("x", encoding="utf-8")
        _loop(d / "loop.md")
        assert skill_files_in(d, root=d) == [d / "real.md"]

    def test_command_files_in_leaves_a_looping_command_out(self, tmp_path):
        from delfin.agent.slash_commands import command_files_in
        d = tmp_path / "commands"
        d.mkdir()
        (d / "real.md").write_text("x", encoding="utf-8")
        _loop(d / "loop.md")
        assert command_files_in(d, root=d) == [d / "real.md"]

    def test_chat_media_refuses_a_looping_path(self, tmp_path):
        from delfin.agent import chat_media
        loop = _loop(tmp_path / "loop.xyz")
        with pytest.raises(ValueError, match="outside the workspace"):
            chat_media._load_path(str(loop), str(tmp_path))

    def test_approve_refuses_a_looping_target(self, home, tmp_path):
        from delfin.agent import pending_changes as pc
        ws = tmp_path / "ws"
        ws.mkdir()
        p = ws / "a.txt"
        p.write_text("v1\n", encoding="utf-8")
        assert "error" not in pc.stage("s1", tool="edit_file", path=p,
                                       old_text="v1\n", new_text="v2\n")
        p.unlink()
        _loop(p)
        res = pc.approve("s1", "1", workspace=ws)
        assert res["status"] == "conflict"
        assert "outside the workspace" in res["reason"]

    def test_revert_skips_a_looping_target(self, home, tmp_path):
        from delfin.agent import change_journal as cj
        ws = tmp_path / "ws"
        ws.mkdir()
        p = ws / "x.txt"
        p.write_text("v2", encoding="utf-8")
        cj.record_change("s1", tool="write_file", path=p,
                         old_text="v1", new_text="v2")
        p.unlink()
        _loop(p)
        res = cj.revert("s1", scope="last", workspace=ws)
        assert res["reverted"] == []
        assert res["skipped"] == [{"reason": "outside workspace"}]
