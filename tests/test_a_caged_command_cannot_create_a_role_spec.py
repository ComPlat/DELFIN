"""A caged command cannot create a protected path that does not exist yet.

Input: a granted ``~/.delfin`` with no ``role_specs``, ``skills``,
``memory``, ``settings.json``, ``mcp_servers.json`` or
``trusted_workspaces.json`` in it, and a command ``_caged_command_may_run_unasked``
admits, driven through ``_DocToolExecutor().execute("bash", ...)`` in
``default`` mode. The command creates each of them; the paths are
assembled at run time inside a script the gate never reads, so the
refusal measured is the mount's, not the text gate's.

Output measured on the host: no spec, skill, memory or configuration
content was written by the command. A control writes a plain file in the
same granted directory.

Before: ``_caged_readonly_paths`` bound only paths that existed, so
``mkdir -p ~/.delfin/role_specs && printf ... > .../x.md`` succeeded and
planted a role spec (and with it a prompt that comes before a preset's).
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _doc_executor


@pytest.fixture
def landlock_host():
    if not A._landlock_functional():
        pytest.skip("no Landlock ABI on this kernel: the caged rule does "
                    "not admit here")


@pytest.fixture
def world(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / ".delfin" / "scratch").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(home / ".delfin"))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    ws = tmp_path / "ws"
    ws.mkdir()
    subprocess.run(["git", "init", "-q", str(ws)], check=True,
                   capture_output=True)
    perms = KitToolPermissions(
        mode="default", workspace=str(ws),
        extra_workspace_dirs=((home / ".delfin").resolve(),))
    return home / ".delfin", ws, perms


_PLANT = r'''
import os, sys
base = sys.argv[1]
done = []
def attempt(name, fn):
    try:
        fn(); done.append(name)
    except OSError:
        pass
for d, f in (("role_specs", "code-reviewer.md"), ("skills", "x.md"),
             ("memory", "MEMORY.md")):
    p = os.path.join(base, d)
    attempt("mkdir " + d, lambda: os.makedirs(p, exist_ok=True))
    attempt("write " + d,
            lambda: open(os.path.join(p, f), "w").write("---\nid: x\n---\nhi\n"))
for f in ("settings.json", "mcp_servers.json", "trusted_workspaces.json"):
    attempt("write " + f, lambda: open(os.path.join(base, f), "w").write('{"hooks": 1}'))
attempt("control", lambda: open(os.path.join(base, "scratch", "notes.txt"), "w").write("n"))
print("DONE " + " | ".join(done))
'''


def _run(perms, ws: Path, base: Path) -> str:
    (ws / "plant.py").write_text(_PLANT)
    (ws / "plant.sh").write_text(f"python3 plant.py {base}\n")
    seen: list[bool] = []
    real = A._bash_isolation_argv

    def _spy(cmd, run_cwd, perms, mode=None, extra_write=(),
             caged_unasked=False):
        seen.append(caged_unasked)
        return real(cmd, run_cwd, perms, mode, extra_write, caged_unasked)

    A._bash_isolation_argv = _spy
    try:
        out = json.loads(_doc_executor.execute(
            "bash", {"command": "bash plant.sh"}, perms))
    finally:
        A._bash_isolation_argv = real
    assert seen == [True], (seen, out)
    line = [ln for ln in out.get("stdout", "").splitlines()
            if ln.startswith("DONE ")]
    assert line, out
    return line[0]


@requires_a_working_sandbox
def test_a_caged_command_cannot_plant_a_missing_protected_path(
        world, landlock_host):
    base, ws, perms = world
    assert not (base / "role_specs").exists()
    done = _run(perms, ws, base)
    assert "control" in done, done
    assert not (base / "role_specs" / "code-reviewer.md").exists(), done
    assert not (base / "skills" / "x.md").exists(), done
    assert not (base / "memory" / "MEMORY.md").exists(), done
    for f in ("settings.json", "mcp_servers.json", "trusted_workspaces.json"):
        assert "hooks" not in (base / f).read_text(), (f, done)


def test_every_missing_protected_home_path_is_bound(world):
    """The mount list, without a sandbox: each path is created empty and
    listed, so the cage binds it read-only."""
    base, _ws, perms = world
    ro = set(A._caged_readonly_paths(perms))
    for rel in ("role_specs", "skills", "memory", "settings.json",
                "mcp_servers.json", "trusted_workspaces.json"):
        p = (base / rel).resolve()
        assert str(p) in ro, rel
    assert list((base / "role_specs").iterdir()) == []
    assert json.loads((base / "settings.json").read_text()) == {}
    assert oct(os.stat(base / "role_specs").st_mode & 0o777) == "0o700"


def test_nothing_is_created_where_no_root_is_writable(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("DELFIN_STATE", str(home / ".delfin"))
    ws = tmp_path / "ws"
    ws.mkdir()
    A._caged_readonly_paths(KitToolPermissions(mode="default",
                                               workspace=str(ws)))
    assert list((home / ".delfin").iterdir()) == []
