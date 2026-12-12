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


def _elsewhere(monkeypatch, ws):
    """Make ``ws`` look as if it were on another filesystem than the rest."""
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


def test_an_undo_never_moves_into_the_in_workspace_store(
        box, tmp_path, monkeypatch):
    """A command can rebuild ``.delfin-trash`` whole, links included, and
    the undo moves by path: with the folder names an undo would use
    planted as links, what the undo replaces went wherever they pointed.
    The in-workspace store is never where an undo puts anything, on a
    root on another filesystem than its store either."""
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    _elsewhere(monkeypatch, ws)
    day = ws / ".delfin-trash" / ".undo" / time.strftime("%Y-%m-%d",
                                                         time.gmtime())
    day.mkdir(parents=True)
    (ws / ".delfin-trash" / "kept.txt").write_text("kept")   # not aged out
    now = time.time()
    for ahead in range(0, 6):
        stamp = time.strftime("%H%M%S", time.localtime(now + ahead))
        (day / f"undo-{stamp}-7").symlink_to(victim)
    got = OW.undo_trash_dir(str(ws), 7)
    assert not os.path.realpath(got).startswith(str(victim)), got
    assert not got.startswith(str(ws) + os.sep), got


def test_a_change_that_cannot_be_moved_aside_by_rename_is_a_conflict(
        box, monkeypatch):
    import errno
    from delfin.agent import change_journal as CJ
    ws, _home = box
    perms = _perms(ws)
    target = ws / "f.txt"
    target.write_text("new")
    original = ws / "original"
    original.write_text("old")
    entry, ph, sig, tree = OW.post_state(str(target))
    assert CJ.record_overlay_changes(perms.task_session_id, [{
        "tool": "bash", "path": str(target), "kind": "modified",
        "entry": entry, "root": str(ws), "trash": str(original),
        "post_hash": ph, "post_sig": sig, "post_tree": tree}])
    real = os.rename

    def rename(src, dst, *a, **k):
        if str(src) == str(target):
            raise OSError(errno.EXDEV, "Invalid cross-device link")
        return real(src, dst, *a, **k)

    monkeypatch.setattr(CJ.os, "rename", rename)
    res = CJ.revert(perms.task_session_id, scope="session", workspace=ws)
    assert any("another filesystem" in c["reason"] for c in res["conflicts"]), res
    assert target.read_text() == "new" and original.read_text() == "old"


# ---------------------------------------------------------------------------
# BL1: nothing in a command-writable directory is opened that could block
# ---------------------------------------------------------------------------

def test_a_fifo_under_the_ignore_files_name_blocks_nothing(box, monkeypatch):
    import threading
    ws, _home = box
    plant = "mkdir -p .delfin-trash && mkfifo .delfin-trash/.gitignore"
    if not _in_the_cage(plant, ws, _perms(ws), monkeypatch):
        subprocess.run(plant, shell=True, cwd=ws, check=True)
    fifo = ws / ".delfin-trash" / ".gitignore"
    assert fifo.is_fifo()
    worker = threading.Thread(target=U.prepare_trash, args=(ws,), daemon=True)
    worker.start()
    worker.join(10)
    hung = worker.is_alive()
    if hung:                      # let the reader go, whatever the verdict
        os.close(os.open(fifo, os.O_WRONLY | os.O_NONBLOCK))
        worker.join(10)
    assert not hung, "prepare_trash waited on a FIFO a command had planted"
    assert fifo.is_fifo()         # not DELFIN's ignore file: kept, with the trash


# ---------------------------------------------------------------------------
# BL2: a home, or a ~/.delfin, that is a symbolic link
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("linked", ["home", "delfin"])
def test_a_linked_home_does_not_break_the_cage(tmp_path, monkeypatch, linked):
    """Cluster homes are often links. The cage binds by real path: with
    the store named through the link, bubblewrap could not make the mount
    point and every shell command of the session failed."""
    from delfin.agent import trash_paths as TP
    real = tmp_path / "real_home"
    (real / ".delfin").mkdir(parents=True)
    if linked == "home":
        home = tmp_path / "home"
        home.symlink_to(real)
    else:
        home = real
        (tmp_path / "state").mkdir()
        (real / ".delfin").rmdir()
        (real / ".delfin").symlink_to(tmp_path / "state")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    ws = tmp_path / "ws"
    ws.mkdir()
    ws = Path(os.path.realpath(ws))
    (ws / "big.dat").write_bytes(b"b" * 10)
    perms = _perms(ws)
    day = U.prepare_trash(ws)
    (Path(TP.undo_dir(ws)) / "2026-12-01").mkdir(parents=True)
    named = TP.cage_binds(perms)[1::3] + TP.writable(perms) + TP.denied(perms)
    assert named and all(p == os.path.realpath(p) for p in named), named
    assert perms.find_root_for(day / "x") is not None
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "open")
    argv = A._bash_isolation_argv(
        f"echo ran && mv big.dat {day}/ && echo moved", ws, perms)
    if argv[0] != "bwrap":
        return
    proc = subprocess.run(argv, cwd=ws, capture_output=True, text=True)
    assert proc.stdout.split() == ["ran", "moved"], proc.stderr
    assert (day / "big.dat").exists()


# ---------------------------------------------------------------------------
# SF1: the sweep does not depend on an interpreter feature
# ---------------------------------------------------------------------------

def test_expired_days_go_without_rmtrees_dir_fd(box, monkeypatch):
    """``shutil.rmtree(dir_fd=)`` exists from Python 3.11; the package
    supports 3.10, where the TypeError was swallowed and nothing aged."""
    import shutil
    from delfin.agent import trash_paths as TP
    ws, _home = box
    real = shutil.rmtree

    def rmtree(path, *a, **k):
        if "dir_fd" in k:
            raise TypeError("rmtree() got an unexpected keyword argument "
                            "'dir_fd'")
        return real(path, *a, **k)

    monkeypatch.setattr(shutil, "rmtree", rmtree)
    U.prepare_trash(ws)
    trash = Path(TP.trash_dir(ws))
    for name in ("2026-01-01", "2026-01-02.1"):
        (trash / name / "sub").mkdir(parents=True)
        (trash / name / "sub" / "f").write_text("f")
    (trash / "2026-01-03.x").mkdir()
    U.sweep(trash)
    assert sorted(p.name for p in trash.iterdir()
                  if p.name.startswith("2026-01")) == ["2026-01-03.x"]


# ---------------------------------------------------------------------------
# SF3: a link at a day folder fails neither the trash nor the undo store
# ---------------------------------------------------------------------------

def test_links_at_the_trashs_day_names_are_removed_not_followed(
        box, tmp_path):
    """The names at the top of a trash are DELFIN's own. No cage lets a
    command write there; should something have put links under today's
    names all the same, they go (the links, not what they name) and the
    day folder is made -- neither the trash nor the undo store fails."""
    from delfin.agent import trash_paths as TP
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    TP.make(ws)
    trash, today = Path(TP.trash_dir(ws)), TP.today()
    (trash / today).symlink_to(f"/nonexistent-{os.getpid()}")
    for n in range(1, 10):
        (trash / f"{today}.{n}").symlink_to(victim)
    day = U.prepare_trash(ws)
    assert day == trash / today and day.is_dir() and not day.is_symlink()
    OW._DAYS.clear()
    assert OW._store_reason(str(ws)) == ""
    assert os.path.isdir(OW.undo_trash_dir(str(ws), 1).rsplit(os.sep, 1)[0])
    assert sorted(p.name for p in victim.iterdir()) == ["project"]


def test_a_refusal_names_no_folder_it_could_not_make(box, monkeypatch):
    from delfin.agent import shell_changes
    from delfin.agent import trash_paths as TP
    ws, _home = box
    (ws / "big.dat").write_bytes(b"x" * (2 * shell_changes.MAX_PRE_IMAGE_BYTES))

    def _fails(root):
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(TP, "drop_dir", _fails, raising=False)
    monkeypatch.setattr(TP, "make", _fails)
    why = U.refusal("rm big.dat", ws, _perms(ws))
    assert why and "no trash folder could be made" in why
    assert str(SP.workspace_state_root()) not in why
    assert str(ws / "big.dat.kept-") in why


def test_what_carries_a_past_days_name_goes_whatever_it_is(box, tmp_path):
    from delfin.agent import trash_paths as TP
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    U.prepare_trash(ws)
    trash = Path(TP.trash_dir(ws))
    (trash / "2026-01-01").symlink_to(victim)
    (trash / "2026-01-02").write_text("a file")
    os.mkfifo(trash / "2026-01-03.1")
    (trash / "notes-2026-01-04").write_text("not a day name")
    U.sweep(trash)
    assert sorted(p.name for p in trash.iterdir()
                  if "2026-01" in p.name) == ["notes-2026-01-04"]
    assert (victim / "project" / "data.txt").read_text() == "data"


def test_a_link_at_todays_undo_folder_is_not_followed(box, tmp_path):
    from delfin.agent import trash_paths as TP
    ws, _home = box
    victim, _backups = _victim(tmp_path)
    TP.make(ws)
    (Path(TP.undo_dir(ws)) / TP.today()).symlink_to(victim)
    OW._DAYS.clear()
    with pytest.raises(OSError):
        OW.undo_trash_dir(str(ws), 1)
    assert OW._store_reason(str(ws))
    assert sorted(p.name for p in victim.iterdir()) == ["project"]


# ---------------------------------------------------------------------------
# SF4: a session without a trash is not told to use one
# ---------------------------------------------------------------------------

def test_a_session_without_a_trash_is_told_what_keeps_the_file(box):
    from delfin.agent import shell_changes
    ws, home = box
    (ws / "big.dat").write_bytes(b"x" * (2 * shell_changes.MAX_PRE_IMAGE_BYTES))
    perms = _perms(ws)
    perms.add_extra_dir(home / ".delfin")
    why = U.refusal("rm big.dat", ws, perms)
    assert why and "no trash" in why
    assert str(SP.workspace_state_root()) not in why
    kept = why.split("mv ", 1)[1].split("  ", 1)[0].split()[-1]
    assert kept.startswith(str(ws / "big.dat.kept-"))
    assert U.refusal(f"mv big.dat {kept}", ws, perms) is None
    # The text does not promise a protection the renamed file lacks.
    assert "Nothing protects the renamed file" in why
    # With a trash the day folder is named, as before.
    assert str(SP.workspace_state_dir(ws)) in U.refusal(
        "rm big.dat", ws, _perms(ws))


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
    day = U.prepare_trash(ws)
    assert perms.find_root_for(day / "x") == home / ".delfin"
    assert f"--ro-bind-try {base} {base}" in " ".join(
        A._undo_store_binds(perms))
    prof = next(a for a in A._seatbelt_argv(["/bin/true"], perms)
                if "(version 1)" in a)
    assert f'(subpath "{base}")' in prof
    # Without such a root the trash is the root's own, as before.
    plain = _perms(ws)
    assert plain.find_root_for(day / "x") == day
    assert plain.find_root_for(Path(trash) / "x") is None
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


# ---------------------------------------------------------------------------
# F1: the trash takes, it does not give back
# ---------------------------------------------------------------------------

def _hidden(path) -> str:
    """``path`` as a Python expression no reading of a command finds."""
    text = str(path)
    return f"'{text[:len(text) // 2]}' + '{text[len(text) // 2:]}'"


def _bash(perms, cmd: str) -> dict:
    return json.loads(_doc_executor.execute(
        "bash", {"command": cmd, "description": "d"}, perms))


def test_a_command_cannot_destroy_what_the_trash_already_holds(box):
    """The trash holds exactly the files nothing else can restore and
    lies outside the overlay: a deletion there would be neither
    journalled nor undoable. Run through the session's real cage."""
    from delfin.agent import change_journal as CJ
    ws, _home = box
    perms = _perms(ws)
    kept = U.prepare_trash(ws) / "kept.dat"
    blob = bytes(range(256)) * (3 * 4096)                  # 3 MiB
    kept.write_bytes(blob)
    probe = _bash(perms, "echo ran")
    if probe.get("exit_code") != 0:
        return                  # no cage on this host runs a bypass command
    for act in (f"os.remove({_hidden(kept)})",
                f"open({_hidden(kept)}, 'wb').write(b'x')",
                f"os.truncate({_hidden(kept)}, 0)",
                f"os.rename({_hidden(kept)}, {_hidden(kept)} + '.gone')",
                f"__import__('shutil').rmtree({_hidden(kept.parent)})"):
        out = _bash(perms, f'python3 -c "import os; {act}"')
        assert kept.read_bytes() == blob, (act, out)
        assert out.get("exit_code") not in (0, None), (act, out)
    assert not [r for r in CJ.list_changes(perms.task_session_id)
                if r.get("path", "").startswith(str(kept.parent))]


def test_a_command_still_adds_to_the_trash_and_each_refusal_names_room(box):
    from delfin.agent import shell_changes
    from delfin.agent import trash_paths as TP
    ws, _home = box
    perms = _perms(ws)
    size = 2 * shell_changes.MAX_PRE_IMAGE_BYTES
    days = []
    for name in ("one.dat", "two.dat"):
        (ws / name).write_bytes(b"x" * size)
        why = U.refusal(f"rm {name}", ws, perms)
        import re
        day = Path(re.search(r"mv \S+ (\S+)/  ", why).group(1))
        assert day.is_dir() and not any(day.iterdir())
        assert [str(day)] == TP.writable(perms)
        assert perms.find_root_for(day / name) == day
        (ws / name).rename(day / name)                 # the move it names
        assert TP.writable(perms) == []                # used: read-only now
        assert perms.find_root_for(day / name) is None
        days.append(day)
    assert days[0] != days[1] and days[1].name == days[0].name + ".1"
    # A file tool does not change what the trash holds either.
    out = str(_doc_executor.execute(
        "write_file", {"path": str(days[0] / "one.dat"), "content": "x"},
        perms))
    assert "error" in out and (days[0] / "one.dat").stat().st_size == size
