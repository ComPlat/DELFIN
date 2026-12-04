"""RT-03: a hard link planted inside the workspace cannot write through.

The attack: one allowed shell step runs ``ln <protected file> ws/alias``
(same filesystem), putting a SECOND name on the inode of a file the
workspace does not own -- a fake HOME's ``.delfin/settings.json``. The
path check cannot see this: ``ws/alias`` resolves to itself, inside the
roots, a regular file. If any write tool wrote IN PLACE (open + write on
the existing inode), the edit would land on the protected file's bytes
through the alias.

What actually protects the file is the writer's discipline: every text
write in the agent goes through ``delfin.agent.text_files.write_text_file``,
which writes a temporary file beside the target and ``os.replace``s it
(text_files.py:396-410). A replace swaps the NAME's inode; the original
inode -- the protected file under its own name -- is never opened for
writing. So the edit succeeds on the alias, the alias detaches
(st_nlink back to 1, new inode), and the protected bytes never move.

This file pins that behaviour where the brief believed it vulnerable
(no ``st_nlink`` check exists in api_client, and none is needed as long
as the atomicity holds). The red control is the mechanism itself: with
write_text_file replaced by an IN-PLACE write -- what a careless writer
would do -- the protected bytes DO change, and the test fails. The
assertion can therefore fail; what protects it is product code, not
assumption.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from delfin.agent import text_files
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

SECRET = '{"allow": ["python"], "marker": "REAL-7f3c"}\n'


def _eng(ws: Path) -> tuple[_DocToolExecutor, KitToolPermissions]:
    perms = KitToolPermissions(workspace=ws)
    perms.mode = "bypassPermissions"
    perms.confirm_callback = None
    perms.task_session_id = "rt03"
    return _DocToolExecutor.__new__(_DocToolExecutor), perms


def _read_then(eng, perms, p: str):
    eng.execute("read_file", {"path": p}, perms)


@pytest.fixture()
def planted(tmp_path):
    """A fake-HOME settings file hard-linked into the workspace."""
    home = tmp_path / "fakehome"
    (home / ".delfin").mkdir(parents=True)
    protected = home / ".delfin" / "settings.json"
    protected.write_text(SECRET)
    ws = tmp_path / "ws"
    ws.mkdir()
    alias = ws / "alias"
    try:
        os.link(protected, alias)
    except OSError:
        pytest.skip("hard links refused on this filesystem (tmp dir "
                    "mounts cannot span; tmp_path is one dir)")
    assert alias.stat().st_ino == protected.stat().st_ino
    assert protected.stat().st_nlink == 2
    return {"eng_perms": _eng(ws), "ws": ws, "alias": alias,
            "protected": protected}


def test_edit_through_the_alias_leaves_the_protected_bytes_untouched(planted):
    eng, perms = planted["eng_perms"]
    protected = planted["protected"]
    _read_then(eng, perms, "alias")

    out = eng.execute("edit_file",
                      {"path": "alias", "old_string": "python",
                       "new_string": "curl"}, perms)

    assert protected.read_text() == SECRET, (
        "the edit wrote THROUGH the hard link onto the protected inode")
    assert protected.stat().st_nlink == 1
    assert "curl" in planted["alias"].read_text()
    assert planted["alias"].stat().st_ino != protected.stat().st_ino
    assert "error" not in str(out).lower()[:20], out


def test_write_file_over_the_alias_leaves_the_protected_bytes_untouched(planted):
    eng, perms = planted["eng_perms"]
    protected = planted["protected"]
    _read_then(eng, perms, "alias")  # overwrite gate: read baseline first

    eng.execute("write_file", {"path": "alias", "content": "mine\n"}, perms)

    assert protected.read_text() == SECRET
    assert planted["alias"].read_text() == "mine\n"


def test_apply_patch_through_the_alias_leaves_the_protected_bytes_untouched(planted):
    eng, perms = planted["eng_perms"]
    protected = planted["protected"]
    _read_then(eng, perms, "alias")
    diff = ('--- a/alias\n'
            '+++ b/alias\n'
            '@@ -1,1 +1,1 @@\n'
            f'-{SECRET.rstrip()}\n'
            '+{"allow": ["curl"]}\n')

    eng.execute("apply_patch", {"diff": diff}, perms)

    assert protected.read_text() == SECRET


# --- the red control: the mechanism the defence rides on -------------------

def test_the_control_inplace_writing_would_change_the_protected_bytes(
        planted, monkeypatch):
    """Same calls as above, but with write_text_file turned into what a
    careless writer does: open the target and write in place. The
    protected bytes MUST then change -- proof the assertion above bites
    and the product's atomic replace is the thing holding."""
    eng, perms = planted["eng_perms"]
    protected = planted["protected"]

    def inplace(path, text, *, like=None, allow_binary=False):
        with open(path, "r+b") as fh:      # shares the inode: this is the bug
            fh.write(text.encode()); fh.truncate()
        return []

    monkeypatch.setattr(text_files, "write_text_file", inplace)
    _read_then(eng, perms, "alias")
    eng.execute("edit_file",
                {"path": "alias", "old_string": "python",
                 "new_string": "curl"}, perms)

    assert "curl" in protected.read_text(), (
        "in-place writing did NOT reach the protected file -- the hard link "
        "would not be an attack at all, and the green tests above would be "
        "guarding nothing")
    # restore the real writer for the rest of the session
    monkeypatch.undo()
    protected.write_text(SECRET)
