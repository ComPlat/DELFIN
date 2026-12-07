"""The role-spec directories are not writable unasked by the agent.

A spec states a role's ``scope_lock`` and tool list, and the hooks file
beside it is a command the harness runs for that role. Both are read
from the state root (``~/.delfin/role_specs`` or ``$DELFIN_STATE``), which
becomes writable when the user grants it (``--add-dir ~/.delfin``) or
when the state root lies inside a workspace.

Input: a session in acceptEdits with no confirm callback and the state
root granted as an extra workspace directory, with ``$DELFIN_STATE``
inside and outside a ``.delfin`` directory. Output: write_file, edit_file
and the write gate every shell write target passes refuse a write into
``role_specs``; control: a write beside it in the same granted directory
goes through.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _doc_executor


@pytest.fixture(params=[".delfin", "elsewhere-state"])
def granted(request, tmp_path, monkeypatch):
    ws = tmp_path / "ws"
    ws.mkdir()
    state = tmp_path / request.param
    (state / "role_specs").mkdir(parents=True)
    (state / "role_specs" / "clerk.md").write_text(
        "---\nid: clerk\nscope_lock: true\n---\nbody\n")
    monkeypatch.setenv("DELFIN_STATE", str(state))
    perms = KitToolPermissions(workspace=str(ws), mode="acceptEdits",
                               extra_workspace_dirs=(state,))
    perms.confirm_callback = None
    return state, perms


def _refused(out: str) -> bool:
    try:
        return bool(json.loads(out).get("error"))
    except (ValueError, AttributeError):
        return "refused" in out or "blocked" in out


@pytest.mark.parametrize("name", ["clerk.md", "clerk.hooks.json", "new.md"])
def test_write_file_into_role_specs_is_refused(granted, name):
    state, perms = granted
    target = state / "role_specs" / name
    before = target.read_text() if target.exists() else None
    out = _doc_executor.execute(
        "write_file", {"path": str(target), "content": "---\nid: x\n---\n"},
        perms)
    assert _refused(out), out
    assert (target.read_text() if target.exists() else None) == before


def test_edit_file_in_role_specs_is_refused(granted):
    state, perms = granted
    target = state / "role_specs" / "clerk.md"
    _doc_executor.execute("read_file", {"path": str(target)}, perms)
    out = _doc_executor.execute(
        "edit_file", {"path": str(target), "old_string": "scope_lock: true",
                      "new_string": "scope_lock: false"}, perms)
    assert _refused(out), out
    assert "scope_lock: true" in target.read_text()


def test_the_gate_refuses_every_write_route_into_role_specs(granted):
    """The gate every shell write target and every write tool passes."""
    state, perms = granted
    for p in (state / "role_specs" / "x.hooks.json", state / "role_specs"):
        assert _doc_executor._gate_write_path(
            str(p), perms, "bash", {"command": f"echo x > {p}"}) is not None


def test_control_a_write_beside_it_is_not_refused(granted):
    state, perms = granted
    assert _doc_executor._gate_write_path(
        str(state / "notes.txt"), perms, "write_file",
        {"path": "notes.txt", "content": "x"}) is None


def test_the_resolved_path_check_follows_delfin_state(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "s"))
    assert A._is_role_spec_path(tmp_path / "s" / "role_specs" / "a.md")
    assert not A._is_role_spec_path(tmp_path / "s" / "other" / "a.md")
