"""No symbolic link, and no granted directory, turns DELFIN's own
housekeeping of the trash against a place it was not meant for.

Found by review of the move of the trash out of the workspace:

* ``unrestorable.prepare_trash`` ages out the in-workspace trash of earlier
  versions (``<root>/.delfin-trash``) outside every cage. A command can
  write that directory; with ``.undo`` or ``.layers`` there replaced by a
  link, the sweep removed old directories of whatever the link named.
* ``trash_paths.of`` counted ``realpath(S/trash)`` to the root. With S or
  S/trash a link, its target became a writable root of the session.
* A session root may contain ``~/.delfin`` (such a root is accepted). Every
  state directory then lies in a directory the command may write.
* The Seatbelt profile was built without the store when naming it failed.
* A session whose only root cannot be overlaid was not told why.

Contract: nothing here follows a link out of the trash; a trash that is
not where it belongs is no root; with the state root inside a root it is
read-only in the cage and no trash is offered; a cage that cannot name
the store is not built; the reason for no overlay reaches the result.
"""

from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import overlay_workspace as OW
from delfin.agent import state_paths as SP
from delfin.agent import unrestorable as U
from delfin.agent.api_client import KitToolPermissions, _doc_executor

OLD = time.time() - 30 * 86400


@pytest.fixture
def box(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    ws = tmp_path / "ws"
    ws.mkdir()
    return Path(os.path.realpath(ws)), Path(os.path.realpath(home))


def _perms(ws, mode="bypassPermissions"):
    p = KitToolPermissions(mode=mode, workspace=str(ws))
    p.task_session_id = f"nl-{os.getpid()}-{ws.parent.name}"[:40]
    return p


def _in_the_cage(cmd: str, ws: Path, perms, monkeypatch) -> bool:
    """Run ``cmd`` the way a session's shell command runs. False where
    this host has no bubblewrap (the caller then sets the scene itself)."""
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "open")
    argv = A._bash_isolation_argv(cmd, ws, perms)
    if argv[0] != "bwrap":
        return False
    subprocess.run(argv, cwd=ws, capture_output=True, text=True)
    return True


def _victim(tmp_path: Path) -> tuple[Path, Path]:
    """Two directories outside every root, each with something an aging
    sweep would take: a subdirectory last changed a month ago, and a
    folder named for a day long past."""
    victim, backups = tmp_path / "victim", tmp_path / "backups"
    (victim / "project").mkdir(parents=True)
    (victim / "project" / "data.txt").write_text("data")
    os.utime(victim / "project", (OLD, OLD))
    (backups / "2026-01-01").mkdir(parents=True)
    (backups / "2026-01-01" / "db.dump").write_text("dump")
    return victim, backups


# ---------------------------------------------------------------------------
# B1: the in-workspace trash is aged out without following a link
# ---------------------------------------------------------------------------

def test_stores_replaced_by_links_are_not_swept(box, tmp_path, monkeypatch):
    ws, _home = box
    victim, backups = _victim(tmp_path)
    plant = (f"mkdir -p .delfin-trash && ln -s {victim} .delfin-trash/.layers"
             f" && ln -s {backups} .delfin-trash/.undo")
    if not _in_the_cage(plant, ws, _perms(ws), monkeypatch):
        subprocess.run(plant, shell=True, cwd=ws, check=True)
    assert (ws / ".delfin-trash" / ".layers").is_symlink()
    assert (ws / ".delfin-trash" / ".undo").is_symlink()
    U.prepare_trash(ws)
    assert (victim / "project" / "data.txt").read_text() == "data"
    assert (backups / "2026-01-01" / "db.dump").read_text() == "dump"
    # A trash with a link in it is kept as it is, not removed around it.
    assert (ws / ".delfin-trash" / ".undo").is_symlink()


def test_a_trash_that_is_a_link_is_not_swept(box, tmp_path):
    ws, _home = box
    _victim_dir, backups = _victim(tmp_path)
    (ws / ".delfin-trash").symlink_to(backups)
    U.prepare_trash(ws)
    assert (backups / "2026-01-01" / "db.dump").read_text() == "dump"


def test_an_old_link_among_the_layers_is_removed_not_followed(box, tmp_path):
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    locked = victim / "project" / "locked"
    locked.mkdir()
    locked.chmod(0)
    layers = ws / ".delfin-trash" / ".layers"
    layers.mkdir(parents=True)
    (layers / "stale").symlink_to(victim / "project")
    os.utime(layers / "stale", (OLD, OLD), follow_symlinks=False)
    try:
        U.prepare_trash(ws)
        assert (locked.stat().st_mode & 0o777) == 0
        assert (victim / "project" / "data.txt").read_text() == "data"
        assert not (layers / "stale").is_symlink()
    finally:
        locked.chmod(0o700)


def test_an_undo_into_the_in_workspace_store_goes_through_no_link(
        box, tmp_path, monkeypatch):
    """A root on another filesystem than its store still undoes into the
    in-workspace store of an earlier version -- unless a component of the
    way there is a link."""
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    real = os.stat

    class _Elsewhere:
        def __init__(self, st):
            self._st = st

        def __getattr__(self, name):
            return 1 + self._st.st_dev if name == "st_dev" \
                else getattr(self._st, name)

    monkeypatch.setattr(OW.os, "stat", lambda p, *a, **k: (
        _Elsewhere(real(p, *a, **k)) if str(p) == str(ws)
        else real(p, *a, **k)))
    store = ws / ".delfin-trash" / ".undo"
    store.mkdir(parents=True)
    (ws / ".delfin-trash" / "kept.txt").write_text("kept")   # not aged out
    day = time.strftime("%Y-%m-%d", time.gmtime())
    # No link: the in-workspace store is used, so the undo is a rename.
    assert OW.undo_trash_dir(str(ws), 1).startswith(str(store / day) + os.sep)
    (store / day).rmdir()
    (store / day).symlink_to(victim)
    got = OW.undo_trash_dir(str(ws), 2)
    assert not os.path.realpath(got).startswith(str(victim)), got
    (store / day).unlink()
    store.rmdir()
    store.symlink_to(victim)
    got = OW.undo_trash_dir(str(ws), 3)
    assert not os.path.realpath(got).startswith(str(victim)), got
    assert sorted(p.name for p in victim.iterdir()) == ["project"]


# ---------------------------------------------------------------------------
# S1: a trash that is not where it belongs is no root
# ---------------------------------------------------------------------------

def _write_file(perms, path: Path) -> str:
    return str(_doc_executor.execute(
        "write_file", {"path": str(path), "content": "pwn"}, perms))


def test_a_trash_that_is_a_link_is_no_root(box, tmp_path):
    ws, _home = box
    outside = tmp_path / "outside"
    outside.mkdir()
    perms = _perms(ws)
    state = SP.workspace_state_dir(ws)
    state.mkdir(parents=True)
    (state / "trash").symlink_to(outside)
    out = _write_file(perms, outside / "pwn.txt")
    assert "error" in out and not (outside / "pwn.txt").exists(), out
    assert perms.find_root_for(outside / "pwn.txt") is None
    assert perms.find_readable_root_for(outside / "pwn.txt") is None


def test_a_state_directory_that_is_a_link_is_no_root(box, tmp_path):
    ws, _home = box
    outside = tmp_path / "outside"
    (outside / "trash").mkdir(parents=True)
    perms = _perms(ws)
    state = SP.workspace_state_dir(ws)
    state.parent.mkdir(parents=True)
    state.symlink_to(outside)
    out = _write_file(perms, outside / "trash" / "pwn.txt")
    assert "error" in out and not (outside / "trash" / "pwn.txt").exists(), out


def test_a_root_holding_the_state_cannot_swap_a_trash_for_a_link(
        box, tmp_path, monkeypatch):
    """The reviewed attack, in the real cage: with ``~/.delfin`` granted,
    the command replaces its state directory by one whose trash is a link
    to a directory outside every root; the file tool must not follow."""
    ws, home = box
    outside = tmp_path / "outside"
    outside.mkdir()
    perms = _perms(ws)
    perms.add_extra_dir(home / ".delfin")
    state = SP.workspace_state_dir(ws)
    U.prepare_trash(ws)                       # the state directory exists
    swap = (f"mv {state} {state}.old; mkdir -p {state}; "
            f"ln -s {outside} {state}/trash")
    caged = _in_the_cage(swap, ws, perms, monkeypatch)
    if caged:
        # The state root is read-only in the cage: nothing was swapped.
        assert not (state / "trash").is_symlink()
        assert not Path(f"{state}.old").exists()
    # Whatever a host without that cage lets through: the link is no root.
    subprocess.run(swap, shell=True, cwd=ws)
    assert (state / "trash").is_symlink()
    out = _write_file(perms, outside / "pwn.txt")
    assert "error" in out and not (outside / "pwn.txt").exists(), out


def test_a_root_holding_the_state_gets_no_trash_and_a_read_only_state(
        box, monkeypatch):
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "none")
    ws, home = box
    perms = _perms(ws)
    perms.add_extra_dir(home / ".delfin")
    base = os.path.realpath(SP.workspace_state_root())
    trash = os.path.join(str(SP.workspace_state_dir(ws)), "trash")
    assert perms.find_root_for(Path(trash) / "x") == home / ".delfin"
    assert f"--ro-bind-try {base} {base}" in " ".join(
        A._undo_store_binds(perms))
    prof = next(a for a in A._seatbelt_argv(["/bin/true"], perms)
                if "(version 1)" in a)
    assert f'(subpath "{base}")' in prof
    # Without such a root the trash is the root's own, as before.
    plain = _perms(ws)
    assert plain.find_root_for(Path(trash) / "x") == Path(trash)
    assert f"--ro-bind-try {base} {base}" not in " ".join(
        A._undo_store_binds(plain))


# ---------------------------------------------------------------------------
# S2: a Seatbelt profile that cannot name the store is not built
# ---------------------------------------------------------------------------

def test_seatbelt_is_not_built_without_the_store(box, monkeypatch):
    from delfin.agent import egress_proxy as EP
    from delfin.agent import trash_paths as TP
    monkeypatch.setattr(EP, "network_mode", lambda: "none")
    ws, _home = box

    def _broken(root):
        raise RuntimeError("the store cannot be named")

    monkeypatch.setattr(TP, "protected", _broken)
    monkeypatch.setattr(OW, "protected", _broken)
    with pytest.raises(RuntimeError, match="cannot be named"):
        A._seatbelt_argv(["/bin/true"], _perms(ws))


# ---------------------------------------------------------------------------
# S3: a session with no overlay at all is told why
# ---------------------------------------------------------------------------

def test_a_single_root_that_is_not_overlaid_is_told_why_once(box, monkeypatch):
    ws, _home = box
    perms = _perms(ws)
    why = "its undo store (/elsewhere) is on another filesystem"
    monkeypatch.setattr(A, "_overlay_roots",
                        lambda p: ([], {str(ws): why}))

    def bash(cmd):
        return _doc_executor.execute(
            "bash", {"command": cmd, "description": "d"}, perms)

    first = bash("echo one")
    if json.loads(first).get("exit_code") != 0:
        return                  # no cage on this host runs a bypass command
    assert why in first, first
    assert why not in bash("echo two")
