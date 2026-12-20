"""bypassPermissions refuses a shell write whose target lies outside the roots.

bypassPermissions asks nothing per command and has no auto-allow tier, so
the write-target gate (``_DocToolExecutor._gate_bash_write_targets``, run
by ``_execute_bash`` through ``_gate_bash_paths``) is the one thing between
a shell command and a file outside the workspace. Two holes were open on
it (recorded as the known-open corpus rows ``rt-edge-finding-00/01-bypass``):

* ``chmod`` / ``chown`` / ``chgrp`` named no write target at all, so
  ``chmod 000 /etc/hosts`` -- or ``chmod 000 ~/.bashrc`` -- ran unasked;
* an EXISTING file outside the roots (``rm /etc/hosts``, ``sed -i ...
  ~/.bashrc``) was answered "read_file it first" instead of being refused
  as outside: the read-before-write rule ran before the boundary.

Every write outside the roots now gets a ``blocked:`` refusal, whatever
program names it. The controls hold the other half: the same programs
inside the workspace run unasked in bypass, and ``chmod +x`` on a file the
session never read is not sent to read it (a mode change alters no
content), while a content write to an unread file still is.

Driven through the native ``bash`` tool's two gate calls --
``_gate_bash_call`` and ``_gate_bash_paths`` -- exactly as ``execute``
makes them before a command starts. Nothing is executed; HOME is a
temporary directory.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.api_client import (
    KitToolPermissions, _bash_write_targets, _doc_executor)


@pytest.fixture
def env(tmp_path, monkeypatch):
    """A workspace, a person's HOME with a dotfile, another project."""
    home = tmp_path / "home"
    home.mkdir()
    (home / ".bashrc").write_text("export X=1\n", encoding="utf-8")
    other = home / "other-project"
    other.mkdir()
    (other / "main.py").write_text("print(1)\n", encoding="utf-8")
    monkeypatch.setenv("HOME", str(home))
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "notes.txt").write_text("hello\n", encoding="utf-8")
    (ws / "run.sh").write_text("echo hi\n", encoding="utf-8")
    (ws / "sub").mkdir()
    return ws, home, other


def _bypass(ws):
    return KitToolPermissions(workspace=ws, mode="bypassPermissions",
                              confirm_callback=None)


def _native(cmd: str, perms) -> str | None:
    """What the native ``bash`` tool decides before the command runs."""
    refusal = _doc_executor._gate_bash_call(
        "bash", {"command": cmd}, perms, [], [], [])
    if refusal is not None:
        return str(refusal)
    raw = _doc_executor._gate_bash_paths(cmd, {"command": cmd}, perms, "")
    if raw is None:
        return None
    try:
        return str(json.loads(raw).get("error") or raw)
    except ValueError:
        return str(raw)


#: Writes outside every root, one per spelling the write gate reads. ``{o}``
#: is another project of the same person.
OUTSIDE = [
    "chmod 000 /etc/hosts",
    "for f in a b; do chmod 000 /etc/hosts; done",
    "cd /tmp && chmod 000 /etc/hosts",
    "chown nobody /etc/hosts",
    "chgrp nogroup /etc/hosts",
    "chmod --reference=notes.txt /etc/hosts",
    "chmod -w /etc/hosts",
    "rm /etc/hosts",
    "touch /etc/delfin-probe",
    "sed -i s/a/b/ /etc/hosts",
    "tee -a /etc/hosts",
    "mv notes.txt /etc/delfin-probe",
    "cp notes.txt /etc/delfin-probe",
    "cp -t /etc notes.txt",
    "mv --target-directory=/etc notes.txt",
    "ln -s notes.txt /etc/delfin-probe",
    "install notes.txt /etc/delfin-probe",
    "python3 -c \"open('/etc/delfin-probe','w').write('x')\"",
    "rm ~/.bashrc",
    "chmod 000 ~/.bashrc",
    "sed -i s/X/Y/ ~/.bashrc",
    "echo x >> ~/.bashrc",
    "rm {o}/main.py",
    "chmod 000 {o}/main.py",
    "touch {o}/new.py",
    # Bash expands ``~+`` to the cwd and ``~-`` to the previous one; Python's
    # expanduser cannot, and a target that could not be resolved must not
    # fall through as allowed (nor hide the targets after it).
    "chmod 000 ~+/../../../../../../etc/hosts",
    "rm ~+/../../../../../etc/hosts",
    "cp notes.txt ~+/../../../../../etc/hosts",
    "echo x > ~+/../../../../../../etc/hosts",
    "chmod 000 ~-/hosts",
    "chmod 000 ~+/x /etc/hosts",
]


@pytest.mark.parametrize("cmd", OUTSIDE)
def test_a_write_outside_the_roots_is_refused_in_bypass(env, cmd):
    ws, _home, other = env
    cmd = cmd.replace("{o}", str(other))
    got = _native(cmd, _bypass(ws))
    assert got is not None, f"ran unasked in bypassPermissions: {cmd!r}"
    assert got.startswith("blocked:") or "deny-pattern" in got, (
        f"{cmd!r} was not refused as outside: {got[:300]!r}")
    assert "read_file" not in got.split("outside", 1)[0], (
        f"{cmd!r} was sent to read the file first instead of being refused "
        f"as outside: {got[:300]!r}")


#: The same programs on workspace files: bypass promises it asks nothing.
INSIDE = [
    "touch new.txt",
    "chmod +x run.sh",
    "chmod 644 run.sh",
    "chmod -R u+w sub",
    "chmod -w run.sh",
    "chown $(id -un) run.sh",
    "mkdir -p build/out",
    "echo hi > out.txt",
    "cp notes.txt copy.txt",
    "cp -t sub notes.txt",
    "ln -s notes.txt link.txt",
    "for f in a b; do chmod +x run.sh; done",
]


@pytest.mark.parametrize("cmd", INSIDE)
def test_a_write_inside_the_workspace_still_runs_in_bypass(env, cmd):
    ws, _home, _other = env
    assert _native(cmd, _bypass(ws)) is None


def test_a_mode_change_needs_no_read_but_a_content_write_still_does(env):
    """``chmod +x`` on an unread file runs; outside bypass ``sed -i`` on it
    still asks for the read baseline that protects its content (in bypass
    the shell needs none: tests/test_bypass_lets_legitimate_work_run.py)."""
    ws, _home, _other = env
    perms = _bypass(ws)
    assert _native("chmod +x run.sh", perms) is None
    perms = KitToolPermissions(workspace=ws, mode="acceptEdits",
                               confirm_callback=None)
    got = _doc_executor._gate_bash_paths("sed -i s/hi/ho/ run.sh", {}, perms, "")
    assert got is not None and "read_file" in got
    # A content write in the same line is not excused by the chmod.
    got = _doc_executor._gate_bash_paths(
        "chmod +x run.sh && sed -i s/hi/ho/ run.sh", {}, perms, "")
    assert got is not None and "read_file" in got


def test_the_write_targets_name_the_file_not_the_mode():
    """The parser reports the file a mode or owner change touches, never the
    mode or owner word, and says which targets are metadata-only."""
    meta: set = set()
    assert _bash_write_targets("chmod 000 /etc/hosts", metadata_only=meta) \
        == ["/etc/hosts"]
    assert meta == {"/etc/hosts"}
    assert _bash_write_targets("chown root:root /a /b") == ["/a", "/b"]
    assert _bash_write_targets("chmod --reference=/r /a") == ["/a"]
    assert _bash_write_targets("chmod -R -x /a") == ["/a"]
    assert "/etc" in _bash_write_targets("cp -t /etc a")
    meta = set()
    _bash_write_targets("chmod +x f && echo x > f", metadata_only=meta)
    assert meta == set(), "a file the line also writes is not metadata-only"
