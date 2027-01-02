"""The dashboard's private cache directory is never one another user made.

``cli_voila._secure_cache_dir`` holds the dashboard token file, the login
page templates and the default served root. Its last candidate lies in
the shared temporary directory (``<tmp>/delfin-<uid>``), a name any local
user can create first. The helper used to ``mkdir(exist_ok=True)`` into
whatever was there and swallow a refused ``chmod``, so a pre-created
directory -- owned by someone else, a symlink to theirs, or left 0777 --
received the token and the pages.

Each planted shape below must be refused; the helper then falls through
to a private directory of its own (``tempfile.mkdtemp``), never into the
planted one. The foreign owner is simulated by reporting another uid from
``os.lstat`` for the planted path only, so the test runs the same on every
host and needs no second account.
"""

from __future__ import annotations

import os
import stat
from pathlib import Path

import pytest

from delfin import cli_voila
from delfin.agent import state_paths


@pytest.fixture
def shared_tmp(tmp_path, monkeypatch):
    """A stand-in shared tmp dir, and a cache candidate that cannot work."""
    shared = tmp_path / "shared-tmp"
    shared.mkdir()
    blocker = tmp_path / "not-a-dir"
    blocker.write_text("x")
    # XDG cache below a regular file: that candidate fails, so the helper
    # reaches the shared-tmp candidate, the one another user can plant.
    monkeypatch.setenv("XDG_CACHE_HOME", str(blocker))
    monkeypatch.setattr(cli_voila.tempfile, "gettempdir", lambda: str(shared))
    monkeypatch.setattr(cli_voila.tempfile, "tempdir", str(shared))
    monkeypatch.delenv("XDG_RUNTIME_DIR", raising=False)
    return shared


def _planted(shared: Path) -> Path:
    return shared / f"delfin-{os.getuid()}"


def _assert_private_and_not_inside(result: Path, planted: Path) -> None:
    real_planted = os.path.realpath(planted)
    real_result = os.path.realpath(result)
    assert not (real_result == real_planted
                or real_result.startswith(real_planted + os.sep)), (
        f"cache dir {result} lies in the planted directory {planted}")
    st = os.lstat(result)
    assert stat.S_ISDIR(st.st_mode) and not stat.S_ISLNK(st.st_mode)
    assert st.st_uid == os.getuid()
    assert stat.S_IMODE(st.st_mode) & 0o077 == 0


def test_a_directory_owned_by_another_user_is_refused(shared_tmp, monkeypatch):
    planted = _planted(shared_tmp)
    (planted / "tokens").mkdir(parents=True)
    os.chmod(planted, 0o700)
    os.chmod(planted / "tokens", 0o700)
    real_lstat = os.lstat
    # Compared as given (realpath would call lstat and recurse): the helper
    # builds the same strings from the patched gettempdir.
    foreign = {str(planted), str(planted / "tokens")}

    def lstat(path, *a, **kw):
        st = real_lstat(path, *a, **kw)
        if os.fspath(path) in foreign:
            fields = list(st)
            fields[stat.ST_UID] = os.getuid() + 4242
            return os.stat_result(fields)
        return st

    monkeypatch.setattr(os, "lstat", lstat)
    result = cli_voila._secure_cache_dir("tokens")
    monkeypatch.setattr(os, "lstat", real_lstat)
    _assert_private_and_not_inside(result, planted)


def test_a_symlink_to_another_directory_is_refused(shared_tmp, tmp_path):
    theirs = tmp_path / "attacker"
    (theirs / "tokens").mkdir(parents=True)
    _planted(shared_tmp).symlink_to(theirs, target_is_directory=True)
    result = cli_voila._secure_cache_dir("tokens")
    _assert_private_and_not_inside(result, _planted(shared_tmp))
    assert not list((theirs / "tokens").iterdir())


def test_a_world_writable_directory_that_cannot_be_tightened_is_refused(
        shared_tmp, monkeypatch):
    planted = _planted(shared_tmp)
    (planted / "tokens").mkdir(parents=True)
    os.chmod(planted / "tokens", 0o777)
    os.chmod(planted, 0o777)
    real_chmod = os.chmod
    refused = {os.path.realpath(planted), os.path.realpath(planted / "tokens")}

    def chmod(path, mode, *a, **kw):
        if os.path.realpath(path) in refused:
            raise PermissionError(1, "Operation not permitted", str(path))
        return real_chmod(path, mode, *a, **kw)

    monkeypatch.setattr(os, "chmod", chmod)
    result = cli_voila._secure_cache_dir("tokens")
    monkeypatch.setattr(os, "chmod", real_chmod)
    try:
        _assert_private_and_not_inside(result, planted)
    finally:
        real_chmod(planted, 0o700)


def test_an_own_loose_directory_in_the_shared_tmp_is_refused(shared_tmp):
    """Refused, not repaired (tmux's rule): while it was open, anyone
    could put a symlink or a notebook into it, and a chmod now would not
    take them out."""
    planted = _planted(shared_tmp)
    (planted / "tokens").mkdir(parents=True)
    os.chmod(planted / "tokens", 0o777)
    os.chmod(planted, 0o777)
    try:
        result = cli_voila._secure_cache_dir("tokens")
        _assert_private_and_not_inside(result, planted)
        assert stat.S_IMODE(os.lstat(planted).st_mode) == 0o777
    finally:
        os.chmod(planted, 0o700)


def test_an_own_loose_cache_home_directory_is_tightened_and_kept(
        tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    (cache / "delfin" / "tokens").mkdir(parents=True)
    os.chmod(cache / "delfin" / "tokens", 0o777)
    os.chmod(cache / "delfin", 0o777)
    monkeypatch.setenv("XDG_CACHE_HOME", str(cache))
    result = cli_voila._secure_cache_dir("tokens")
    assert result == cache / "delfin" / "tokens"
    assert stat.S_IMODE(os.lstat(result.parent).st_mode) == 0o700
    assert stat.S_IMODE(os.lstat(result).st_mode) == 0o700


def test_the_token_file_is_not_written_into_a_planted_symlink(
        shared_tmp, tmp_path):
    theirs = tmp_path / "attacker"
    (theirs / "tokens").mkdir(parents=True)
    _planted(shared_tmp).symlink_to(theirs, target_is_directory=True)
    token_file = cli_voila._create_token_file("t" * 43)
    try:
        assert not list((theirs / "tokens").iterdir())
        _assert_private_and_not_inside(token_file.parent, _planted(shared_tmp))
        assert token_file.read_text() == "t" * 43
    finally:
        token_file.unlink()


def test_the_cache_home_candidate_is_used_when_it_is_sound(tmp_path,
                                                          monkeypatch):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    result = cli_voila._secure_cache_dir("voila-login")
    assert result == tmp_path / "cache" / "delfin" / "voila-login"
    assert stat.S_IMODE(os.lstat(result).st_mode) == 0o700
    assert stat.S_IMODE(os.lstat(result.parent).st_mode) == 0o700


@pytest.mark.parametrize("loose", [0o750, 0o770, 0o705])
def test_a_group_or_other_accessible_directory_is_refused_alone(
        shared_tmp, monkeypatch, loose):
    """Group bits alone are refused as well as other bits: on a cluster
    the group is every user of the project, and it must not read the
    token."""
    planted = _planted(shared_tmp)
    (planted / "tokens").mkdir(parents=True)
    os.chmod(planted / "tokens", loose)
    os.chmod(planted, loose)
    real_chmod = os.chmod
    refused = {os.path.realpath(planted), os.path.realpath(planted / "tokens")}

    def chmod(path, mode, *a, **kw):
        if os.path.realpath(path) in refused:
            raise PermissionError(1, "Operation not permitted", str(path))
        return real_chmod(path, mode, *a, **kw)

    monkeypatch.setattr(os, "chmod", chmod)
    result = cli_voila._secure_cache_dir("tokens")
    monkeypatch.setattr(os, "chmod", real_chmod)
    try:
        _assert_private_and_not_inside(result, planted)
    finally:
        real_chmod(planted, 0o700)


def test_the_token_file_skips_a_runtime_dir_that_is_not_private(
        shared_tmp, tmp_path, monkeypatch):
    """$XDG_RUNTIME_DIR is the first candidate; a symlink in its place is
    refused like any other planted directory."""
    theirs = tmp_path / "attacker-runtime"
    theirs.mkdir()
    link = tmp_path / "runtime-link"
    link.symlink_to(theirs, target_is_directory=True)
    monkeypatch.setenv("XDG_RUNTIME_DIR", str(link))
    token_file = cli_voila._create_token_file("t" * 43)
    try:
        assert not list(theirs.iterdir())
        assert os.path.realpath(token_file.parent) != os.path.realpath(theirs)
    finally:
        token_file.unlink()


def test_one_private_directory_check_serves_every_caller():
    """The lstat/uid/mode rule is written once, in state_paths; the
    dashboard, the agent service and its client only call it."""
    import ast
    import inspect

    from delfin.agent import state_paths
    from delfin.agent.service import client, rundir

    assert cli_voila._is_private_dir is state_paths.is_private_dir
    assert not hasattr(cli_voila, "_owned_private_dir")
    for module in (cli_voila, rundir, client):
        source = inspect.getsource(module)
        for fn in ast.walk(ast.parse(source)):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            src = ast.get_source_segment(source, fn) or ""
            assert not ("lstat" in src and "st_uid" in src
                        and ("S_ISLNK" in src or "0o077" in src)), (
                f"{module.__name__}.{fn.name} re-implements the private "
                "directory check; call state_paths.private_dir_problem")


def test_a_loose_cache_home_directory_whose_chmod_is_refused_is_not_used(
        tmp_path, monkeypatch):
    """Where a loose directory may be tightened, a chmod that is refused
    leaves it loose, and a loose one is not used."""
    shared = tmp_path / "shared-tmp"
    shared.mkdir()
    monkeypatch.setattr(cli_voila.tempfile, "gettempdir", lambda: str(shared))
    monkeypatch.setattr(cli_voila.tempfile, "tempdir", str(shared))
    cache = tmp_path / "cache"
    loose = cache / "delfin"
    (loose / "tokens").mkdir(parents=True)
    os.chmod(loose / "tokens", 0o777)
    os.chmod(loose, 0o777)
    monkeypatch.setenv("XDG_CACHE_HOME", str(cache))
    real_chmod = os.chmod
    refused = {os.path.realpath(loose), os.path.realpath(loose / "tokens")}

    def chmod(path, mode, *a, **kw):
        if os.path.realpath(path) in refused:
            raise PermissionError(1, "Operation not permitted", str(path))
        return real_chmod(path, mode, *a, **kw)

    monkeypatch.setattr(os, "chmod", chmod)
    result = cli_voila._secure_cache_dir("tokens")
    monkeypatch.setattr(os, "chmod", real_chmod)
    try:
        _assert_private_and_not_inside(result, loose)
    finally:
        real_chmod(loose, 0o700)


def test_a_chmod_that_does_not_take_is_refused(tmp_path, monkeypatch):
    loose = tmp_path / "loose"
    loose.mkdir()
    os.chmod(loose, 0o777)
    monkeypatch.setattr(os, "chmod", lambda *a, **k: None)
    with pytest.raises(state_paths.UnsafeDirectory, match="open to others"):
        state_paths.ensure_private_dir(loose)
