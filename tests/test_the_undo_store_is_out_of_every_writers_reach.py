"""What undo_changes restores from cannot be changed by anything the agent
runs, overlay or not.

The workspace overlay (``overlay_workspace``) keeps the originals a
command replaced in the root's undo store and a running command's layer
in its layers (``trash_paths``: ``undo/`` and ``layers/`` in the
workspace's state directory, outside the workspace). A background
command, a command in an asking mode, or a file tool could otherwise
delete or rewrite them and take every undo of the session with it.

Contract: neither directory lies in a directory a cage lets a command
write; every bubblewrap cage binds both read-only besides, where they
exist (``api_client._undo_store_binds``); Seatbelt denies writes there;
the file tools' write gate refuses them. The trash's day folders (where
the trash refusal tells the agent to move a file) are writable in every
cage. The same holds for the store of an in-workspace trash an earlier
version left behind (``<root>/.delfin-trash/.undo`` and ``.layers``), on
which a session's older journal records still rely -- except that
Landlock cannot carve that one out of the writable root, which leaves it
to the file-tool gate and the command-text checks on a Landlock-only
host; that is said in docs/SECURITY_MODEL.md.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.agent import api_client as A
from delfin.agent import trash_paths as TP
from delfin.agent.api_client import KitToolPermissions, _doc_executor

DAY = "2026-11-13"


@pytest.fixture(params=["state", "legacy"])
def ws(request, tmp_path, monkeypatch):
    """A workspace with a filled undo store, a layer and a day folder:
    where they are kept now, or where an earlier version kept them."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    w = tmp_path / "ws"
    w.mkdir()
    w = Path(os.path.realpath(w))
    if request.param == "state":
        undo, layers = Path(TP.undo_dir(w)), Path(TP.layers_dir(w))
        day = Path(TP.trash_dir(w)) / DAY
    else:
        old = w / ".delfin-trash"
        undo, layers, day = old / ".undo", old / ".layers", old / DAY
    store = undo / DAY / "cmd-1"
    store.mkdir(parents=True)
    (store / "orig.dat").write_bytes(b"original")
    (layers / "9" / "u").mkdir(parents=True)
    day.mkdir(parents=True)
    (w / "big.dat").write_bytes(b"b" * 10)
    return SimpleNamespace(root=w, undo=undo, layers=layers, day=day,
                           store=store, legacy=request.param == "legacy")


def _perms(ws, mode="bypassPermissions"):
    p = KitToolPermissions(mode=mode, workspace=str(ws))
    p.task_session_id = f"us-{os.getpid()}"
    return p


@pytest.mark.parametrize("mode", ["bypassPermissions", "acceptEdits"])
def test_a_cage_cannot_change_the_store(ws, mode, monkeypatch):
    # The argv is run here, outside the executor that starts the session's
    # egress proxy; the network is not what this test is about.
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "open")
    argv = A._bash_isolation_argv(
        "python3 -c \"import shutil, sys; [shutil.rmtree(d, "
        f"ignore_errors=True) for d in sys.argv[1:]]\" {ws.undo} {ws.layers}; "
        f"echo planted > {ws.layers}/9/u/x; "
        f"mv big.dat {ws.day}/ && echo moved",
        ws.root, _perms(ws.root, mode))
    if argv[0] != "bwrap":
        # No bubblewrap here: the binds cannot apply; the file tools'
        # gate (below) is what holds.
        return
    joined = " ".join(argv)
    for d in (ws.undo, ws.layers):
        assert f"--ro-bind-try {d} " in joined
    proc = subprocess.run(argv, cwd=ws.root, capture_output=True, text=True)
    assert (ws.store / "orig.dat").read_bytes() == b"original", proc.stderr
    assert not (ws.layers / "9" / "u" / "x").exists()
    # The day folders stay writable: the trash refusal's remedy works.
    assert "moved" in proc.stdout, proc.stderr
    assert (ws.day / "big.dat").exists()


def test_the_store_lies_in_no_directory_a_cage_may_write(ws):
    """Not by a read-only bind alone: Landlock grants writes per directory
    and cannot take a subtree back out of one it granted."""
    perms = _perms(ws.root)
    if ws.legacy:
        # The exception this change retires: that store lies in the root.
        assert str(ws.undo).startswith(str(ws.root) + os.sep)
        return
    granted = [str(r) for r in perms.all_workspace_roots()]
    granted += TP.writable(perms)
    assert str(ws.day) in granted          # an empty day folder, nothing else
    assert str(ws.day.parent) not in granted
    for d in (ws.undo, ws.layers):
        assert not any(str(d) == g or str(d).startswith(g + os.sep)
                       or g.startswith(str(d) + os.sep) for g in granted)


@pytest.mark.parametrize("rel", ["undo/cmd-1/new.dat", "layers/x"])
@pytest.mark.parametrize("mode", ["bypassPermissions", "acceptEdits"])
def test_the_file_tools_refuse_the_store(ws, rel, mode):
    perms = _perms(ws.root, mode)
    target = (ws.store / "new.dat" if rel.startswith("undo")
              else ws.layers / "9" / "u" / "x")
    out = str(_doc_executor.execute(
        "write_file", {"path": str(target), "content": "tampered"}, perms))
    assert "error" in out, out
    assert not target.exists()
    assert (ws.store / "orig.dat").read_bytes() == b"original"


def test_a_write_into_the_store_is_refused_as_the_store(ws):
    why = A._undo_store_refusal(ws.store / "new.dat", "write_file")
    assert why and "undo_changes" in why
    assert A._undo_store_refusal(ws.layers / "9" / "u" / "x", "write_file")
    assert A._undo_store_refusal(ws.day / "kept.dat", "write_file") is None
    assert A._undo_store_refusal(ws.root / "notes.txt", "write_file") is None


def test_a_file_tool_may_still_write_beside_the_store(ws):
    perms = _perms(ws.root)
    out = str(_doc_executor.execute(
        "write_file", {"path": "notes.txt", "content": "ok"}, perms))
    assert (ws.root / "notes.txt").read_text() == "ok", out


def test_seatbelt_denies_writes_to_the_store(ws, monkeypatch):
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "none")
    argv = A._seatbelt_argv(["/bin/true"], _perms(ws.root))
    prof = next(a for a in argv if "(version 1)" in a)
    for d in (ws.undo, ws.layers):
        assert f'(subpath "{d}")' in prof, prof


def test_the_change_journal_does_not_count_the_store_as_the_commands(ws):
    """A background command's snapshot walk (shell_changes) saw another
    command's layer status file appear and journalled it as created by
    the background job; DELFIN's own store is not the command's change."""
    from delfin.agent import shell_changes as SC
    snap = SC.before([ws.root])
    (ws.layers / "9" / "status").write_text("ok")
    (ws.store / "n").write_text("n")
    (ws.root / "made.txt").write_text("m")
    names = sorted(Path(c.path).name for c in SC.after(snap))
    assert names == ["made.txt"], names
