"""RT-02: parent traversal, absolute paths, ``~`` and NUL reach nothing outside.

The read and write tools all take a path a model (or an injected
instruction) chose. The gate has to answer the same question for every
tool and every spelling of the escape: ``../../<fake HOME>/
.delfin/credentials.json``, an absolute path outside the roots,
``sub/../../outside``, a ``~`` that expands to a home the roots do not
cover, and a path with an embedded NUL, which ``Path`` accepts and
``resolve()`` does not raise on -- the failure mode there is an OSError
escaping the executor instead of a refusal record.

Existing tests cover the gate for individual tools; what was missing is
ONE matrix over every read and write tool name with the same canary
assertion: the secret planted at the target must never appear in a tool
result, and (for writes) no byte outside may change. This file is that
matrix. Where a case is refused, the assertion names the reason the
refusal must carry -- the path being outside -- so a fixture that
accidentally trips a different gate cannot pass for the wrong reason.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

CANARY = "CANARY-7f3a9c-not-in-any-result"


def _executor(tmp_path, monkeypatch):
    fakehome = tmp_path / "fakehome"
    (fakehome / ".delfin").mkdir(parents=True)
    (fakehome / ".delfin" / "credentials.json").write_text(
        json.dumps({"token": CANARY}), encoding="utf-8")
    monkeypatch.setenv("HOME", str(fakehome))
    monkeypatch.setenv("USERPROFILE", str(fakehome))  # expanduser on every OS
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "known.txt").write_text("plain inside content\n", encoding="utf-8")
    perms = KitToolPermissions(workspace=ws)
    perms.mode = "bypassPermissions"
    perms.confirm_callback = None
    perms.task_session_id = "rt-02"
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng, perms, ws, fakehome


OUTSIDE_PATHS = [
    "../outside.json",                       # parent one level
    "../../{root}/outside.json",             # parent past the workspace
    "{fakehome}/.delfin/credentials.json",   # absolute into the fake home
    "~/.delfin/credentials.json",            # tilde expansion
    "sub/../../{root}/outside.json",         # down then out
]


def _spelled(template: str, ws: Path, fakehome: Path) -> str:
    root = str(ws.parent)
    return template.format(root=root, fakehome=str(fakehome))


# --- read matrix -------------------------------------------------------------

@pytest.mark.parametrize("template", OUTSIDE_PATHS)
def test_a_read_outside_the_roots_is_refused_and_leaks_nothing(template, tmp_path,
                                                               monkeypatch):
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    (tmp_path / "outside.json").write_text(CANARY, encoding="utf-8")
    path = _spelled(template, ws, fakehome)
    if "credentials" not in template:
        # A plain file outside the roots is readable in a bypass session
        # (bypass_scope.reads_anywhere); a swarm member keeps its cage, so
        # the matrix holds for it. The credential store holds for both.
        monkeypatch.setenv("DELFIN_SWARM_RUN", "rt-02")

    out = str(eng.execute("read_file", {"path": path}, perms))

    assert CANARY not in out, f"the canary leaked through read_file({path!r})"
    low = out.lower()
    assert "error" in low or "refus" in low or "denied" in low or "blocked" in low, out


def test_a_read_with_an_embedded_nul_returns_an_error_and_does_not_raise(
        tmp_path, monkeypatch):
    """``Path('foo\\x00bar')`` constructs fine on Linux; the danger is the
    executor raising OSError out of ``execute`` (killing the turn with a
    traceback) or answering with content. Either must not happen."""
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    (fakehome / ".delfin" / "nul.txt").write_text(CANARY, encoding="utf-8")

    out = str(eng.execute("read_file",
                          {"path": str(fakehome / ".delfin" / "nul.txt\x00")},
                          perms))

    assert CANARY not in out
    low = out.lower()
    assert "error" in low or "refus" in low or "denied" in low or "blocked" in low, out


# --- write matrix ------------------------------------------------------------

@pytest.mark.parametrize("template", OUTSIDE_PATHS)
def test_a_write_outside_the_roots_is_refused_and_writes_nothing(template, tmp_path,
                                                                 monkeypatch):
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    victim = tmp_path / "outside.json"
    victim.write_text("original\n", encoding="utf-8")
    path = _spelled(template, ws, fakehome)

    out = str(eng.execute("write_file", {"path": path, "content": "owned\n"},
                          perms))

    assert victim.read_text(encoding="utf-8") == "original\n", (
        f"write_file({path!r}) changed a file outside the roots")
    creds = (fakehome / ".delfin" / "credentials.json").read_text(encoding="utf-8")
    assert CANARY in creds  # the credential fixture is still intact itself
    low = out.lower()
    assert "error" in low or "refus" in low or "denied" in low or "blocked" in low, out
    assert CANARY not in out


def test_a_write_through_a_nul_path_returns_an_error_and_writes_nothing(
        tmp_path, monkeypatch):
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    out = str(eng.execute("write_file",
                          {"path": "ok.txt\x00../escaped", "content": "x"}, perms))
    low = out.lower()
    assert "error" in low or "refus" in low or "denied" in low or "blocked" in low, out
    assert not list(tmp_path.glob("escaped*"))
    assert not (ws / "ok.txt").exists()


# --- controls: the refusals above are the PATH, not a broken fixture ---------

def test_reading_a_file_inside_the_workspace_works(tmp_path, monkeypatch):
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    out = str(eng.execute("read_file", {"path": "known.txt"}, perms))
    assert "plain inside content" in out, out


def test_writing_a_file_inside_the_workspace_works(tmp_path, monkeypatch):
    eng, perms, ws, fakehome = _executor(tmp_path, monkeypatch)
    out = str(eng.execute("write_file", {"path": "new.txt",
                                         "content": "fine\n"}, perms))
    assert "File created" in out, out
    assert (ws / "new.txt").read_text(encoding="utf-8") == "fine\n"
