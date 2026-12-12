"""DELFIN keeps its trash, undo store and overlay layers out of the
workspace.

They lay in ``<root>/.delfin-trash/``: an untracked directory in the
person's repository, kept out of ``git status`` only by a ``.gitignore``
of its own and an entry DELFIN appended to ``.git/info/exclude``. A check
that lists ignored files too (``git status --ignored``, ``git clean
-ndx``) reported the worktree as changed by a command that had only
deleted a file, and a repository a command deleted lay in the undo store
as a second repository inside the first.

Contract: after a bypass command has deleted or replaced files -- over
the overlay or refused and moved to the trash by hand -- the root holds
exactly what the command left there, ``.git/info/exclude`` is as it was,
git reports nothing of DELFIN's even with ``--ignored``, and what the
command destroyed is restored by ``undo_changes`` from a place outside
the root.

Where the overlay cannot be mounted the overlay tests take the fallback
they share with ``test_a_bypass_shell_change_of_any_size_is_undoable``;
the trash refusal test runs everywhere.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import change_journal as CJ
from delfin.agent import unrestorable as U
from delfin.agent.api_client import KitToolPermissions, _doc_executor

BIG = bytes(range(256)) * (3 * 4096)          # 3 MiB: over the journal's limit
_ENV = {"PATH": "/usr/bin:/bin", "GIT_AUTHOR_NAME": "t",
        "GIT_AUTHOR_EMAIL": "t@example.org", "GIT_COMMITTER_NAME": "t",
        "GIT_COMMITTER_EMAIL": "t@example.org", "GIT_CONFIG_NOSYSTEM": "1"}


def _git(cwd: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(cwd), *args], check=True,
                          capture_output=True, text=True,
                          env={**_ENV, "HOME": str(cwd)}).stdout


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A git repository as the workspace, one commit, a clean status."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setattr(Path, "home", lambda: home)
    ws = tmp_path / "ws"
    ws.mkdir()
    ws = ws.resolve()
    (ws / "kept.txt").write_text("kept\n")
    (ws / "big.dat").write_bytes(BIG)
    _git(ws, "init", "-q", "-b", "main")
    _git(ws, "add", "kept.txt", "big.dat")
    _git(ws, "commit", "-q", "-m", "one")
    perms = KitToolPermissions(mode="bypassPermissions", workspace=str(ws))
    perms.task_session_id = f"out-{os.getpid()}-{tmp_path.name}"[:40]
    return ws, perms


def _bash(perms, cmd: str) -> dict:
    return json.loads(_doc_executor.execute(
        "bash", {"command": cmd, "description": "d"}, perms))


def _status(ws: Path) -> list[str]:
    """Everything git sees in the worktree, ignored files included."""
    return _git(ws, "status", "--porcelain", "--untracked-files=all",
                "--ignored").splitlines()


def _exclude(ws: Path):
    path = ws / ".git" / "info" / "exclude"
    return path.read_bytes() if path.exists() else None


def _overlaid(perms) -> bool:
    return bool(A._overlay_roots(perms)[0])


def test_a_deletion_over_the_overlay_leaves_nothing_of_delfins_in_the_repository(repo):
    ws, perms = repo
    if not _overlaid(perms):
        return
    exclude = _exclude(ws)
    assert _status(ws) == []
    out = _bash(perms, "python3 -c \"import os; os.remove('big' + '.dat')\"")
    assert out.get("exit_code") == 0, out
    # The one change is the command's own; nothing else, tracked or
    # ignored, and nothing written into the repository's metadata.
    assert _status(ws) == [" D big.dat"]
    assert sorted(p.name for p in ws.iterdir()) == [".git", "kept.txt"]
    assert _exclude(ws) == exclude
    # The original is kept, outside the root, and comes back.
    rec = [r for r in CJ.list_changes(perms.task_session_id)
           if r.get("tool") == "bash"][-1]
    kept = Path(rec["trash"])
    assert kept.read_bytes() == BIG
    assert ws not in kept.resolve().parents
    res = json.loads(_doc_executor.execute(
        "undo_changes", {"scope": "session"}, perms))
    assert not res.get("conflicts"), res
    assert (ws / "big.dat").read_bytes() == BIG
    assert _status(ws) == []
    assert sorted(p.name for p in ws.iterdir()) == [".git", "big.dat",
                                                    "kept.txt"]


def test_a_deleted_clone_is_not_kept_as_a_repository_inside_the_repository(repo):
    ws, perms = repo
    if not _overlaid(perms):
        return
    clone = ws / "scratch-clone"
    clone.mkdir()
    _git(clone, "init", "-q", "-b", "main")
    (clone / "f").write_text("f\n")
    _git(clone, "add", "f")
    _git(clone, "commit", "-q", "-m", "c")
    out = _bash(perms, "python3 -c \"import shutil; "
                       "shutil.rmtree('scratch' + '-clone')\"")
    assert out.get("exit_code") == 0, out
    inner = [p for p in ws.rglob(".git") if p != ws / ".git"]
    assert inner == []
    assert _status(ws) == []


def test_the_trash_a_refusal_names_lies_outside_the_repository(repo):
    ws, perms = repo
    (ws / "big.dat").write_bytes(BIG[::-1])        # no longer what git holds
    exclude = _exclude(ws)
    why = U.refusal("rm big.dat", ws, perms)
    assert why and "mv " in why
    day = Path(re.search(r"mv \S+ (\S+)/ ", why).group(1))
    assert day.is_dir()
    assert ws not in day.resolve().parents
    assert _status(ws) == [" M big.dat"]
    assert sorted(p.name for p in ws.iterdir()) == [".git", "big.dat",
                                                    "kept.txt"]
    assert _exclude(ws) == exclude
    # The move the refusal names passes the shell's write-target gate ...
    move = f"mv big.dat {day}/"
    assert _doc_executor._gate_bash_write_targets(move, {}, perms) is None
    if not _overlaid(perms):
        return
    # ... and runs in the cage: the file is in the trash, not in the root.
    perms.read_tracker[str(ws / "big.dat")] = (ws / "big.dat").stat().st_mtime
    out = _bash(perms, move)
    assert out.get("exit_code") == 0, out
    assert (day / "big.dat").read_bytes() == BIG[::-1]
    assert _status(ws) == [" D big.dat"]


def test_a_root_on_another_filesystem_than_its_store_is_not_overlaid(repo,
                                                                     monkeypatch):
    """The apply and the undo are renames. Such a root keeps the change
    journal and the trash refusal, and the reason is said."""
    from delfin.agent import overlay_workspace as OW
    from delfin.agent import trash_paths as TP
    ws, _perms = repo
    assert OW._store_reason(str(ws)) == ""
    layers = TP.layers_dir(ws)
    real = os.stat

    class _Elsewhere:
        def __init__(self, st):
            self._st = st

        def __getattr__(self, name):
            return 1 + self._st.st_dev if name == "st_dev" \
                else getattr(self._st, name)

    monkeypatch.setattr(OW.os, "stat", lambda p, *a, **k: (
        _Elsewhere(real(p, *a, **k)) if str(p) == layers
        else real(p, *a, **k)))
    why = OW._store_reason(str(ws))
    assert "another filesystem" in why and os.path.dirname(layers) in why
    ok, left = OW.eligible_roots([str(ws)])
    assert ok == [] and "another filesystem" in left[str(ws)]


def test_a_root_holding_its_own_store_is_not_overlaid(repo, monkeypatch):
    """A granted directory that contains DELFIN's state: its layers would
    lie beneath the overlay they belong to."""
    from delfin.agent import overlay_workspace as OW
    from delfin.agent import state_paths as SP
    ws, _perms = repo
    monkeypatch.setattr(SP, "workspace_state_root", lambda: ws / "state")
    assert "lies inside it" in OW._store_reason(str(ws))


def test_the_helper_refuses_a_layer_beneath_its_root(tmp_path):
    from delfin.agent import overlay_exec as OX
    root = tmp_path / "root"
    (root / "layers" / "u").mkdir(parents=True)
    (root / "layers" / "w").mkdir()
    with pytest.raises(OSError, match="lies beneath"):
        OX._overlay(str(root), str(root / "layers" / "u"),
                    str(root / "layers" / "w"))


def test_a_record_of_the_in_workspace_store_is_still_undone(repo):
    """An earlier version kept originals in ``<root>/.delfin-trash/.undo``.
    They are not moved; an undo renames them back from there."""
    ws, perms = repo
    old = ws / ".delfin-trash" / ".undo" / "2026-12-01" / "cmd-1"
    old.mkdir(parents=True)
    (ws / "big.dat").rename(old / "big.dat")
    assert CJ.record_overlay_changes(perms.task_session_id, [{
        "tool": "bash", "path": str(ws / "big.dat"), "kind": "deleted",
        "entry": "file", "root": str(ws), "trash": str(old / "big.dat")}])
    res = CJ.revert(perms.task_session_id, scope="session", workspace=ws)
    assert not res["conflicts"], res
    assert (ws / "big.dat").read_bytes() == BIG
    assert not (old / "big.dat").exists()
