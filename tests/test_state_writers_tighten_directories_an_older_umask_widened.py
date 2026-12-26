"""A state writer tightens the directory it writes into — even an old one.

Every recorder moved onto ``state_paths.ensure_dir`` used to create its
directory with ``mkdir(mode=0o700)`` (and sometimes a chmod that swallowed
errors). Two defects measured on the base tree (scratch/probe_main.py
output, kept with this change's PR notes):

1. ``mode=`` applies only to a FRESH directory. A directory an older
   DELFIN or a wider umask left at 0775 stayed 0775 forever — group
   members could list (and in a writable case replace) the records below
   it: windowless-kernel marks, turn records, kept-session arm records,
   benchmark run files, the trash store.
2. Nothing tightened ``~/.delfin`` itself from these writers, so on the
   cluster's umask 002 the shared root stayed group-readable and every
   level below it inherited reachability.

The owner (:func:`delfin.agent.state_paths.ensure_dir`) fixes both:
unconditional chmod plus the tightening of the levels above inside
``~/.delfin``. These tests drive the REAL product entry points
(``window_state.mark``, ``turn_record.mark``, ``kept_agent_sessions.arm``,
``trash_paths.make``, ``benchmark.write_run``) and assert the documented
outcome; the error contracts (make raises, mark never does) are pinned in
the same file so a future move cannot quietly change them.
"""

from __future__ import annotations

import os
import stat
from pathlib import Path

import pytest


@pytest.fixture()
def group_umask():
    old = os.umask(0o002)
    try:
        yield
    finally:
        os.umask(old)


@pytest.fixture()
def fresh_home(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    (home / ".delfin").mkdir()
    os.chmod(home / ".delfin", 0o775)   # the shared-machine state we start from
    return home


def _mode(path) -> int:
    return stat.S_IMODE(os.stat(str(path)).st_mode)


# ---------------- controls (green on main AND on the branch) --------------

def test_the_umask_really_is_group_writable(group_umask, tmp_path):
    # Without the mechanism under test, a plain mkdir lands at 0775 here.
    d = tmp_path / "plain"
    d.mkdir(parents=True)
    assert _mode(d) == 0o775
    # RED ON MAIN: the branch repairs such a directory through the owner's
    # strict variant (new on the branch); origin/main has no
    # ensure_dir_strict, so this AttributeError there — and on main the
    # chmod that the sites kept swallowing never re-modes d either.
    from delfin.agent import state_paths
    got = state_paths.ensure_dir_strict(d)
    assert _mode(got) == 0o700


def test_the_owner_never_raises_on_a_refused_directory(fresh_home):
    # The contract ensure_dir has always had, and keeps after the split
    # into ensure_dir / ensure_dir_strict.
    from delfin.agent import state_paths
    blocker = fresh_home / "blocker"
    blocker.write_text("I am a file, not a directory")
    got = state_paths.ensure_dir(blocker / "sub")
    assert got == blocker / "sub" and not got.exists()
    # RED ON MAIN: the strict variant exists only on the branch. There the
    # wrapper's swallow is a deliberate step-over to a directory that was
    # NOT created, while strict raises — two behaviours, one owner. On
    # origin/main neither name exists, so the AttributeError fails here.
    with pytest.raises(OSError):
        state_paths.ensure_dir_strict(blocker / "strict-sub")


def test_make_still_raises_when_its_directory_cannot_be_made(
        group_umask, fresh_home, tmp_path, monkeypatch):
    # trash_paths.make's error contract, on main AND on the branch: a
    # refused creation reaches the caller as OSError.
    from delfin.agent import trash_paths as TP
    from delfin.agent import state_paths
    ws = tmp_path / "ws"
    ws.mkdir()
    # Block the workspace-state key's parent by putting a FILE where the
    # state root must be created.
    (fresh_home / ".delfin" / "workspace_state").write_text("blocker")
    # RED ON MAIN: on the branch the OSError trash_paths.make raises is
    # the OWNER's strict raise, routed through its call — prove the
    # sentinel fires, which cannot happen on origin/main where make's
    # mkdir never reaches state_paths.
    fired = []
    real_strict = state_paths.ensure_dir_strict

    def _sentinel(path, *args, **kwargs):
        fired.append(Path(path))
        return real_strict(path, *args, **kwargs)

    monkeypatch.setattr(state_paths, "ensure_dir_strict", _sentinel)
    with pytest.raises(OSError):
        TP.make(ws)
    assert fired, "make's refusal never reached the owner's strict variant"


# ---------------- red on main, green after the move ----------------------

def test_mark_tightens_an_existing_widened_windowless_dir(
        group_umask, fresh_home):
    from delfin.dashboard import window_state as WS
    d = fresh_home / ".delfin" / "windowless_kernels"
    d.mkdir()
    os.chmod(d, 0o775)
    WS.mark("abc123", True, root=str(d))
    assert _mode(d) == 0o700, (
        "mark() left a group-readable windowless dir: mkdir(mode=) "
        "never re-modes an existing directory")
    assert _mode(fresh_home / ".delfin") == 0o700, (
        "the shared ~/.delfin root stayed 0775 below the writer")


def test_mark_tightens_the_root_below_a_fresh_windowless_dir(
        group_umask, fresh_home):
    from delfin.dashboard import window_state as WS
    d = fresh_home / ".delfin" / "windowless_kernels"
    WS.mark("def456", True, root=str(d))
    assert _mode(d) == 0o700
    assert _mode(fresh_home / ".delfin") == 0o700, (
        "a fresh state write under a group-readable ~/.delfin left the "
        "root group-readable (bug hunt 11.11.2026 #7, same class)")


def test_turn_record_tightens_an_existing_widened_dir(group_umask, fresh_home):
    from delfin.dashboard import turn_record as TR
    d = fresh_home / ".delfin" / "turn_records"
    d.mkdir()
    os.chmod(d, 0o775)
    path = TR.mark(True, kid="kid1", root=str(d))
    try:
        assert path, "the record was not written"
        assert _mode(d) == 0o700
        assert _mode(fresh_home / ".delfin") == 0o700
    finally:
        TR.mark(False, kid="kid1", root=str(d))


def test_a_kept_session_arm_tightens_an_existing_widened_dir(
        group_umask, fresh_home, monkeypatch):
    from delfin.dashboard import kept_agent_sessions as KS
    d = fresh_home / ".delfin" / "kept_agent_sessions"
    d.mkdir()
    os.chmod(d, 0o775)
    monkeypatch.setenv(KS.DIR_ENV, str(d))
    path = KS.arm("sess-1", str(fresh_home), pid=999999)
    assert path.exists()
    assert _mode(d) == 0o700, (
        "arm() left a group-readable kept-session dir; its records name "
        "which sessions run where")
    assert _mode(fresh_home / ".delfin") == 0o700


def test_the_trash_state_dir_is_tightened_like_its_subdirs(
        group_umask, fresh_home, tmp_path):
    # make() used to chmod the three subdirs but skip the state dir
    # itself; an existing widened state dir then stayed 0775 while its
    # children were tightened around it.
    from delfin.agent import trash_paths as TP
    ws = tmp_path / "ws"
    ws.mkdir()
    state = Path(TP._state(ws))
    state.mkdir(parents=True)
    os.chmod(state, 0o775)
    os.chmod(fresh_home / ".delfin" / "workspace_state", 0o775)
    TP.make(ws)
    assert _mode(state) == 0o700, "the trash's state dir stayed group-wide"
    assert _mode(fresh_home / ".delfin") == 0o700


def test_a_failing_chmod_does_not_break_the_trash_store(
        group_umask, fresh_home, tmp_path, monkeypatch):
    # make() chmod'd bare and outside any guard: a filesystem that
    # rejects chmod (some NFS/CIFS mounts) turned housekeeping into a
    # crash. The owner swallows chmod failures by design.
    from delfin.agent import trash_paths as TP
    ws = tmp_path / "ws"
    ws.mkdir()
    real_chmod = os.chmod

    def _chmod_denied(path, mode, *a, **k):
        raise OSError(1, "Operation not permitted")

    monkeypatch.setattr(TP.os, "chmod", _chmod_denied)
    try:
        TP.make(ws)                     # must not raise
    finally:
        monkeypatch.setattr(TP.os, "chmod", real_chmod)
    assert Path(TP.trash_dir(ws)).is_dir()


def test_benchmark_run_tightens_the_root_below_it(
        group_umask, fresh_home, monkeypatch):
    from delfin.agent import benchmark as B
    monkeypatch.delenv("DELFIN_SCRATCH_STATE", raising=False)
    runs = fresh_home / ".delfin" / "benchmark_runs"
    monkeypatch.setattr(B, "_DEFAULT_RUNS_DIR", runs)
    out = B.write_run([], model="m")
    assert out.exists()
    assert _mode(runs) == 0o700, (
        "benchmark run files (prompts + model text) sat in a 0775 dir "
        "under umask 002")
    assert _mode(fresh_home / ".delfin") == 0o700


# ---------------- the owner's split: never-raise vs raise ----------------

def test_the_strict_variant_reports_a_refused_directory(fresh_home):
    # WHY the sites needed a second entry point: trash_paths.make must
    # let a refusal reach its caller; the old code did that by hand.
    from delfin.agent import state_paths
    blocker = fresh_home / "blocker"
    blocker.write_text("I am a file, not a directory")
    with pytest.raises(OSError):
        state_paths.ensure_dir_strict(blocker / "sub")


def test_trash_make_refuses_a_directory_it_cannot_narrow(
        group_umask, fresh_home, tmp_path, monkeypatch):
    # A trash dir left 0777 (another owner, an old umask) on which chmod is
    # refused: originals must not be moved into a directory others can
    # read. main's bare chmod raised here; the strict owner checks the
    # result and raises too, where a swallowed chmod returned OK.
    from delfin.agent import trash_paths as TP
    ws = tmp_path / "ws"
    ws.mkdir()
    for d in (TP.trash_dir(ws), TP.undo_dir(ws), TP.layers_dir(ws)):
        os.makedirs(d, exist_ok=True)
        os.chmod(d, 0o777)
    real_chmod = os.chmod

    def _chmod_denied(path, mode, *a, **k):
        raise PermissionError(1, "Operation not permitted", str(path))

    monkeypatch.setattr(TP.os, "chmod", _chmod_denied)
    try:
        with pytest.raises(PermissionError):
            TP.make(ws)
    finally:
        monkeypatch.setattr(TP.os, "chmod", real_chmod)
    assert _mode(TP.trash_dir(ws)) == 0o777   # left as found, not used


def test_the_strict_variant_refuses_a_directory_owned_by_another_user(
        fresh_home, monkeypatch):
    from delfin.agent import state_paths
    d = fresh_home / "theirs"
    d.mkdir(mode=0o700)
    monkeypatch.setattr(state_paths.os, "geteuid", lambda: os.stat(d).st_uid + 1)
    with pytest.raises(PermissionError):
        state_paths.ensure_dir_strict(d)
    # the never-raising wrapper still answers (its callers step over)
    assert state_paths.ensure_dir(d) == d


def test_a_kept_session_record_is_written_with_a_warning_on_a_chmod_ignoring_share(
        group_umask, fresh_home, tmp_path, monkeypatch, capsys):
    # A group share at 0770 whose filesystem ignores chmod: the kept-session
    # record (no originals) is still written, with a warning; the trash
    # store on such a directory keeps refusing (test above).
    from delfin.dashboard import kept_agent_sessions as K
    share = tmp_path / "share"
    share.mkdir()
    os.chmod(share, 0o770)
    real_chmod = os.chmod

    def _ignored(path, mode, *a, **k):
        return None          # the filesystem accepts the call, changes nothing

    monkeypatch.setattr(K.os, "chmod", _ignored)
    try:
        K._write(share / "s1.json", {"session_id": "s1"})
    finally:
        monkeypatch.setattr(K.os, "chmod", real_chmod)
    assert (share / "s1.json").is_file()
    assert "stays wider than 0700" in capsys.readouterr().err
    assert _mode(share) == 0o770


def test_a_kept_session_record_still_refuses_another_users_directory(
        fresh_home, tmp_path, monkeypatch):
    from delfin.agent import state_paths
    from delfin.dashboard import kept_agent_sessions as K
    d = tmp_path / "theirs"
    d.mkdir(mode=0o700)
    monkeypatch.setattr(state_paths.os, "geteuid", lambda: os.stat(d).st_uid + 1)
    with pytest.raises(PermissionError):
        K._write(d / "s1.json", {"session_id": "s1"})
    assert not (d / "s1.json").exists()
