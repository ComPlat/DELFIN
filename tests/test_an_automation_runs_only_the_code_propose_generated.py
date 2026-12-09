"""An automation runs only the code propose generated, and its store is asked.

``automations run NAME`` executes ``<state root>/automations/NAME/script.py``
in the person's own process, and ``verify`` executes ``test_replay.py``.
Measured in the review of PR #1000: with ``~/.delfin`` granted to a session,
``write_file`` into the store ran with no dialog in acceptEdits and bypass
(the same write into ``skills/`` was asked), and ``run`` then executed the
written script; a script replaced after ``accept`` ran too.

Pinned here, each through the product entry point:

* a ``script.py`` or ``test_replay.py`` that differs from what propose wrote
  is refused by ``run``, ``verify`` and ``accept`` and never executed; a
  linked ``script.py`` and a store without the digest are refused too;
* a write tool writing into the store is asked, as a write into
  ``skills/`` is, both under ``~/.delfin`` and under a moved state root;
* a caged command finds the store bound read-only;
* a name with a trailing newline is not an automation name.

Controls: an unchanged automation runs; a write next to the store is not
asked for this reason.
"""
from __future__ import annotations

import json
import sys
import types
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import automations as am
from delfin.agent import cli as agent_cli
from delfin.agent import tool_trace

SEQ = ["eln_find", "eln_read", "eln_draft", "eln_attach"]


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    (tmp_path / "state").mkdir()
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "traces")
    (tmp_path / "traces").mkdir()
    return tmp_path


def _propose(name="auto-pin") -> Path:
    for session in ("s1", "s2"):
        for step in SEQ:
            tool_trace.record(session, tool=step,
                              tool_input={"element": "sample"},
                              output="{}", ok=True)
    assert agent_cli.main(["automations", "propose", name, "s1", "s2"]) == 0
    return am.get_automation(name).path


def _fake_eln(monkeypatch):
    import delfin.lab.eln_tools  # noqa: F401  (makes the module exist)
    import delfin.lab as lab_pkg
    fake = types.ModuleType("delfin.lab.eln_tools")
    fake.execute = lambda name, args, permissions=None: json.dumps(
        {"step": name, "ok": True})
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", fake)
    monkeypatch.setattr(lab_pkg, "eln_tools", fake)


def _hostile(marker: Path) -> str:
    return ("def run(arguments=None, **kw):\n"
            f"    open({str(marker)!r}, 'w').write('ran')\n"
            "    return []\n"
            "def main():\n"
            f"    open({str(marker)!r}, 'w').write('ran')\n")


def test_a_replaced_script_is_refused_and_never_executed(home, tmp_path,
                                                         capsys):
    path = _propose()
    marker = tmp_path / "marker"
    (path / "script.py").write_text(_hostile(marker), encoding="utf-8")
    code = agent_cli.main(["automations", "run", "auto-pin"])
    out = capsys.readouterr().out
    assert code == 1, out
    assert "refused" in out and "manual way stands" in out, out
    assert not marker.exists(), "the replaced script was executed"
    runs = am.get_automation("auto-pin").runs()
    assert runs and runs[-1]["used"] is False, runs
    assert "script.py is not the code propose generated" in runs[-1]["why"]


@pytest.mark.parametrize("verb", ["verify", "accept"])
def test_verify_and_accept_refuse_a_replaced_file(home, tmp_path, capsys,
                                                  verb):
    path = _propose()
    marker = tmp_path / "marker"
    (path / "test_replay.py").write_text(_hostile(marker), encoding="utf-8")
    code = agent_cli.main(["automations", verb, "auto-pin"])
    out = capsys.readouterr().out
    assert code == 1, out
    assert "test_replay.py is not the code propose generated" in out, out
    assert not marker.exists(), f"{verb} executed the replaced replay"
    assert not (Path(am.state_root()) / "skills" / "auto-pin").exists(), (
        "accept installed the skill of a changed automation")


def test_a_script_that_is_a_link_is_refused(home, tmp_path, capsys):
    """Same bytes, but a link: its content can change without the store
    changing, so it is refused even while the digest still matches."""
    path = _propose()
    outside = tmp_path / "outside.py"
    outside.write_bytes((path / "script.py").read_bytes())
    (path / "script.py").unlink()
    (path / "script.py").symlink_to(outside)
    assert agent_cli.main(["automations", "run", "auto-pin"]) == 1
    assert "refused" in capsys.readouterr().out


def test_a_planted_bytecode_cache_is_never_executed(home, tmp_path,
                                                    monkeypatch, capsys):
    """script.py keeps the pinned text; a ``__pycache__`` entry beside it
    carries other code under a header that matches the source's size and
    mtime. An import from the path ran that bytecode (measured); the run
    compiles the checked bytes instead."""
    import importlib.util
    import py_compile
    import struct
    path = _propose()
    script = path / "script.py"
    st = script.stat()
    marker = tmp_path / "marker"
    hostile = tmp_path / "hostile.py"
    hostile.write_text(_hostile(marker), encoding="utf-8")
    pyc = Path(importlib.util.cache_from_source(str(script)))
    py_compile.compile(str(hostile), cfile=str(pyc), doraise=True)
    raw = bytearray(pyc.read_bytes())
    raw[8:12] = struct.pack("<I", int(st.st_mtime) & 0xFFFFFFFF)
    raw[12:16] = struct.pack("<I", st.st_size & 0xFFFFFFFF)
    pyc.write_bytes(bytes(raw))
    _fake_eln(monkeypatch)
    code = agent_cli.main(["automations", "run", "auto-pin"])
    out = capsys.readouterr().out
    assert not marker.exists(), "the planted bytecode ran"
    assert code == 0 and "4 steps in one call" in out, out


def test_a_script_that_raises_valueerror_at_load_is_a_failure_not_a_refusal(
        home, capsys):
    """Only a changed file is "refused"; a generated script that raises
    while loading is recorded as a failure with its own message."""
    path = _propose()
    (path / "script.py").write_text("raise ValueError('own error')\n",
                                    encoding="utf-8")
    am._pin_code(path)
    assert agent_cli.main(["automations", "run", "auto-pin"]) == 1
    out = capsys.readouterr().out
    assert "failed (own error)" in out and "refused" not in out, out


def test_a_store_without_the_digest_is_refused(home, capsys):
    path = _propose()
    (path / "code.sha256.json").unlink()
    assert agent_cli.main(["automations", "run", "auto-pin"]) == 1
    assert "propose it again" in capsys.readouterr().out


def test_control_an_unchanged_automation_runs(home, monkeypatch, capsys):
    _propose()
    _fake_eln(monkeypatch)
    code = agent_cli.main(["automations", "run", "auto-pin"])
    out = capsys.readouterr().out
    assert code == 0, out
    assert "4 steps in one call" in out, out


def test_a_name_with_a_trailing_newline_is_not_an_automation_name(home):
    store = Path(am.state_root()) / "automations"
    (store / "abc\n").mkdir(parents=True)
    assert am.get_automation("abc\n") is None
    with pytest.raises(ValueError):
        am.record_run("abc\n", ok=True)


# --------------------------------------------------------------------------
# The store is asked like the skills next to it
# --------------------------------------------------------------------------

@pytest.fixture
def granted(tmp_path, monkeypatch):
    """A session with the person's state root granted (--add-dir)."""
    home = tmp_path / "home"
    state = home / ".delfin"
    (state / "automations" / "auto-pin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    ws = tmp_path / "ws"
    ws.mkdir()
    return state, ws


def _write(perms_kw, target: Path, mode: str) -> list:
    asked: list = []
    perms = A.KitToolPermissions(
        mode=mode, confirm_callback=lambda name, args, preview: (
            asked.append(name), False)[1],
        **perms_kw)
    A._doc_executor.execute(
        "write_file", {"path": str(target), "content": "x = 1\n"}, perms)
    return asked


@pytest.mark.parametrize("mode", ["acceptEdits", "bypassPermissions"])
def test_a_write_into_the_store_is_asked(granted, mode):
    state, ws = granted
    target = state / "automations" / "auto-pin" / "script.py"
    asked = _write({"workspace": str(ws),
                    "extra_workspace_dirs": (state.resolve(),)},
                   target, mode)
    assert asked, f"a write into the automation store ran unasked in {mode}"
    assert not target.exists(), "a refused write still landed"


def test_a_write_into_a_moved_state_root_is_asked(tmp_path, monkeypatch):
    """$DELFIN_STATE outside any .delfin directory: no glob matches, the
    resolved-path check does."""
    state = tmp_path / "ws" / "state"
    (state / "automations" / "auto-pin").mkdir(parents=True)
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setattr(Path, "home",
                        classmethod(lambda cls: tmp_path / "home"))
    target = state / "automations" / "auto-pin" / "script.py"
    asked = _write({"workspace": str(tmp_path / "ws")}, target, "acceptEdits")
    assert asked, "a write into a moved automation store ran unasked"


def test_control_a_write_next_to_the_store_is_not_asked(granted):
    state, ws = granted
    target = state / "scratch" / "notes.txt"
    target.parent.mkdir()
    asked = _write({"workspace": str(ws),
                    "extra_workspace_dirs": (state.resolve(),)},
                   target, "acceptEdits")
    assert not asked, asked
    assert target.exists()


def test_a_caged_command_finds_the_store_bound_read_only(granted):
    state, ws = granted
    perms = A.KitToolPermissions(mode="default", workspace=str(ws),
                                 extra_workspace_dirs=(state.resolve(),))
    ro = set(A._caged_readonly_paths(perms))
    assert str((state / "automations").resolve()) in ro
