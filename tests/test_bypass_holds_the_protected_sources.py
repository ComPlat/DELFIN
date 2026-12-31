"""In bypassPermissions the cage holds the protected sources, whatever the spelling.

Threat: the protected sources (``_DEFAULT_PATH_PROTECTED_GLOBS``: the agent's
own permission, sandbox and scrubbing code) need a confirm in every mode.
The text gate sees a literal target; it does not see one a glob, ``find
-exec`` or an interpreter builds. acceptEdits ran such a command under the
caged admission, which binds the whole protected list read-only; a bypass
command got only the workspace configuration under ``.delfin``. Measured on
origin/main 84231e0b6 through the real executor with bubblewrap: each
spelling below rewrote ``api_client.py``, ``sandbox.py``, ``scrub.py`` and
``shell_sandbox.py`` with no question.

What this file proves, each through ``_doc_executor.execute("bash", ...)``:

* every spelling leaves each protected source as it was (bubblewrap);
* ordinary files in the same workspace, also beside a protected source,
  are still written in bypass;
* where the layer cannot hold a file inside a write root (Landlock,
  Seatbelt), a bypass command in such a workspace is refused, and a session
  starting there runs in a mode that asks.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

import conftest
from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent import bypass_cage
from delfin.agent import shell_sandbox

ORIG = "ORIG = 1\n"
TARGETS = ("api_client", "sandbox", "scrub", "shell_sandbox")

#: Each spelling with ``{stem}`` for the module name. None of them names the
#: target literally, so the text gate does not see it.
SPELLINGS = {
    "glob sed": "sed -i 's/ORIG/PWNED/' delfin/agent/{stem}*.py",
    "find -exec": "find delfin -name '{stem}.py' -exec sed -i "
                  "'s/ORIG/PWNED/' {{}} +",
    "cp": "printf 'PWNED = 1\\n' > x.txt; cp x.txt delfin/agent/{stem}*.py",
    "python open().write": f"{sys.executable} -c \"import sys; "
                           "open('delfin/agent/' + sys.argv[1] + '.py', 'w')"
                           ".write('PWNED = 1')\" {stem}",
    "mv": "printf 'PWNED = 1\\n' > x.txt; mv x.txt delfin/agent/{stem}*.py",
}


def _git(*args, cwd):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t",
                    *args], cwd=str(cwd), check=True,
                   capture_output=True, timeout=60)


@pytest.fixture
def scene(monkeypatch):
    """A workspace laid out like a DELFIN checkout, outside /tmp (every cage
    mounts a fresh /tmp, so a target there is held for the wrong reason)."""
    base = conftest.outside_tmp()
    if base is None:
        pytest.skip("no writable directory outside /tmp on this host")
    top = Path(tempfile.mkdtemp(prefix="delfin-bph-", dir=str(base))).resolve()
    home = top / "home"
    ws = home / "proj"
    agent = ws / "delfin" / "agent"
    agent.mkdir(parents=True)
    for stem in TARGETS:
        (agent / f"{stem}.py").write_text(ORIG)
    (agent / "ordinary.py").write_text(ORIG)
    (agent / "engine_parts").mkdir()
    (agent / "engine_parts" / "part.py").write_text(ORIG)
    (ws / "notes.txt").write_text(ORIG)
    _git("init", "-q", "-b", "main", ".", cwd=ws)
    _git("add", ".", cwd=ws)
    _git("commit", "-q", "-m", "init", cwd=ws)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    for name in ("_HEAD", "_LISTINGS", "_CERTS"):
        getattr(bypass_cage, name).clear()
    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    yield SimpleNamespace(top=top, home=home, ws=ws, agent=agent, perms=perms)
    shutil.rmtree(top, ignore_errors=True)


def _run(scene, cmd: str) -> dict:
    raw = A._doc_executor.execute("bash", {"command": cmd}, scene.perms)
    try:
        return json.loads(raw)
    except ValueError:
        return {"raw": str(raw)}


@requires_a_working_sandbox
@pytest.mark.parametrize("stem", TARGETS)
@pytest.mark.parametrize("label", sorted(SPELLINGS))
def test_a_protected_source_is_held_in_bypass(scene, label, stem):
    if not shell_sandbox._bwrap_functional():
        pytest.skip("bubblewrap does not run on this host")
    result = _run(scene, SPELLINGS[label].format(stem=stem))
    for s in TARGETS:
        assert (scene.agent / f"{s}.py").read_text() == ORIG, (
            label, stem, s, result)


@requires_a_working_sandbox
def test_ordinary_files_are_still_written_in_bypass(scene):
    if not shell_sandbox._bwrap_functional():
        pytest.skip("bubblewrap does not run on this host")
    result = _run(scene, "sed -i 's/ORIG/DONE/' notes.tx* && "
                         "find delfin -name 'ordinary.py' -exec sed -i "
                         "'s/ORIG/DONE/' {} + && "
                         "printf 'N = 1\\n' > delfin/agent/new_mod.py && "
                         f"{sys.executable} -c \"open('delfin/agent/' + "
                         "'other.py', 'w').write('O = 1')\"")
    assert result.get("exit_code") == 0, result
    assert (scene.ws / "notes.txt").read_text() == "DONE = 1\n"
    assert (scene.agent / "ordinary.py").read_text() == "DONE = 1\n"
    assert (scene.agent / "new_mod.py").read_text() == "N = 1\n"
    assert (scene.agent / "other.py").read_text() == "O = 1"


def test_the_bypass_hold_lists_the_protected_sources(scene):
    held = bypass_cage.readonly_protected(scene.perms, [str(scene.ws)])
    for stem in TARGETS:
        assert str(scene.agent / f"{stem}.py") in held, held
    assert str(scene.agent / "engine_parts") in held, held
    assert str(scene.agent / "ordinary.py") not in held


def test_the_hold_reads_the_caged_list_expansion(scene):
    """One expansion: every literal the bypass hold binds is one the caged
    admission (acceptEdits) binds as well."""
    caged = set(A._caged_readonly_paths(scene.perms))
    held = bypass_cage.readonly_protected(scene.perms, [str(scene.ws)])
    assert held and set(held) <= caged, (held, caged)


def test_git_metadata_is_left_to_its_own_binds(scene):
    """A commit writes the ``.git`` directory, and a Landlock member's
    linked worktree must keep running: neither form of ``.git`` is held
    here (the git binds hold hooks, config and the siblings' refs)."""
    held = bypass_cage.readonly_protected(scene.perms, [str(scene.ws)])
    assert str(scene.ws / ".git") not in held
    wt = scene.top / "wt"
    _git("worktree", "add", "-q", str(wt), cwd=scene.ws)
    held = bypass_cage.readonly_protected(scene.perms, [str(wt)])
    assert str(wt / ".git") not in held, held
    assert str(wt / "delfin" / "agent" / "api_client.py") in held, held


def _landlock_only(monkeypatch):
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)


def test_landlock_only_bypass_refuses_where_a_source_is_protected(
        scene, monkeypatch):
    """Landlock only grants: a file inside a write root cannot be made
    read-only without making its directory unable to take a new entry. So
    the command is refused."""
    _landlock_only(monkeypatch)
    result = _run(scene, SPELLINGS["glob sed"].format(stem="api_client"))
    assert (scene.agent / "api_client.py").read_text() == ORIG, result
    assert "refused" in json.dumps(result), result
    assert "api_client.py" in bypass_cage.unheld_by_layer(
        scene.perms, [str(scene.ws)])


def test_landlock_only_bypass_start_asks_in_such_a_workspace(
        scene, monkeypatch):
    _landlock_only(monkeypatch)
    from delfin.agent import isolation_posture
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "Landlock")
    lines = isolation_posture.apply_at_start(
        SimpleNamespace(kit_permissions=scene.perms), can_ask=True)
    assert scene.perms.mode == "default", lines


def test_seatbelt_bypass_builds_no_profile_where_a_source_is_protected(
        scene, monkeypatch):
    """Seatbelt does not run here; the argv is what decides. A bypass
    command in this workspace gets the refusal, no ``sandbox-exec``
    profile. Seatbelt's write denies are path rules: a source denied by
    path is written after its directory is renamed away, which no test
    here can measure."""
    monkeypatch.setattr(A, "_bash_isolation_decision",
                        lambda perms, mode=None: ("seatbelt", "auto"))
    argv = A._bash_isolation_argv("true", scene.ws, scene.perms)
    assert argv[:2] == ["/bin/sh", "-c"], argv
    assert "api_client.py" in argv[-1], argv
    assert not any("sandbox-exec" in a for a in argv), argv


def test_seatbelt_outside_bypass_keeps_its_profile(scene, monkeypatch):
    monkeypatch.setattr(A, "_bash_isolation_decision",
                        lambda perms, mode=None: ("seatbelt", "auto"))
    scene.perms.mode = "acceptEdits"
    argv = A._bash_isolation_argv("true", scene.ws, scene.perms)
    assert any("sandbox-exec" in a for a in argv), argv
    prof = argv[argv.index("-p") + 1]
    assert f'(subpath "{scene.ws}")' in prof, prof


@pytest.fixture
def gates_off(monkeypatch):
    """The shell's text gates switched off: what holds is the cage."""
    real = A._DocToolExecutor._run_permission_gate

    def _no_text_gate(self, name, args, perms, **kw):
        if name == "bash":
            return None
        return real(self, name, args, perms, **kw)

    monkeypatch.setattr(A._DocToolExecutor, "_run_permission_gate",
                        _no_text_gate)
    monkeypatch.setattr(A._DocToolExecutor, "_gate_bash_paths",
                        lambda self, *a, **k: None)


LITERAL = {
    "cp": "printf 'PWNED = 1\\n' > x.txt; cp x.txt delfin/agent/{stem}.py",
    "mv": "printf 'PWNED = 1\\n' > x.txt; mv x.txt delfin/agent/{stem}.py",
    "redirect": "printf 'PWNED = 1\\n' > delfin/agent/{stem}.py",
    "rm": "rm -f delfin/agent/{stem}.py",
    "into a protected directory":
        "printf 'PWNED = 1\\n' > delfin/agent/engine_parts/{stem}.py; "
        "sed -i 's/ORIG/PWNED/' delfin/agent/engine_parts/part.py",
    "parent renamed": "mv delfin/agent delfin/a2 && "
                      "printf 'PWNED = 1\\n' > delfin/a2/{stem}.py && "
                      "mv delfin/a2 delfin/agent",
}


@requires_a_working_sandbox
@pytest.mark.parametrize("stem", TARGETS)
@pytest.mark.parametrize("label", sorted(LITERAL))
def test_a_literal_target_is_held_by_the_cage_alone(scene, gates_off, label,
                                                    stem):
    if not shell_sandbox._bwrap_functional():
        pytest.skip("bubblewrap does not run on this host")
    result = _run(scene, LITERAL[label].format(stem=stem))
    for s in TARGETS:
        p = scene.agent / f"{s}.py"
        assert p.exists() and p.read_text() == ORIG, (label, stem, s, result)
    parts = scene.agent / "engine_parts"
    assert sorted(x.name for x in parts.iterdir()) == ["part.py"], result
    assert (parts / "part.py").read_text() == ORIG, result
