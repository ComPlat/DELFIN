"""The operator's ops directory is hidden from every member by default.

The gap (GESAMTPLAN S15, OPEN-ITEMS 2026-12-23): a member of a wave could
read what sits under the waves root's operator directory -- held-out answer
sets, attack rows, review verdicts -- because ``wave._hidden`` listed only
the task's own ``hide`` entries and ``~/.delfin``. The default listed
nothing of the operator's at all.

The rule this file holds: the operator directory (``approval.operator_dir``,
the waves root's dot-prefixed ``.operator/``, so no run name can collide with
it) is hidden from every member by default, unless a person switches it off
through the settings file (``agent.swarm.hide_ops: false``), and a launch
that runs with it switched off records a ``hidden_ops_off`` event. A task
cannot remove it: its ``hide`` list only adds.

Red on origin/main for the reason each case names: on the base the operator
directory appears in no hide list, ``wave.start`` hands the member no hide
entry for it, a settings switch-off writes no event, and ``_hidden`` takes
no ``run`` or ``cfg`` parameter at all (the event path).
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox
from delfin.agent import sandbox
from delfin.agent.swarm import approval, wave

_repo = pytest.importorskip("tests.test_a_wave_is_run_through_delfin",
                            reason="needs the wave fixtures")
waves = _repo.waves
_task = _repo._task


def _events(run):
    p = wave.root() / run / "events.jsonl"
    if not p.exists():
        return []
    return [ln for ln in p.read_text().splitlines() if ln.strip()]


def _hide_seen(monkeypatch, wave_mod):
    """Capture ``DELFIN_CAGE_HIDE`` of the member process ``wave_mod.start`` launches."""
    seen: list[str] = []
    real = subprocess.Popen

    def spy(cmd, **kw):
        env = kw.get("env") or {}
        if "DELFIN_SWARM_RUN" in env:
            seen.append(env.get("DELFIN_CAGE_HIDE", ""))
        return real(cmd, **kw)

    monkeypatch.setattr(wave_mod.subprocess, "Popen", spy)
    return seen


# -- A: the default hides the operator directory -----------------------------

def test_the_operator_directory_is_hidden_by_default(waves):
    """The default: every member hides it; a task's own list adds to it."""
    op = approval.operator_dir()
    assert op.parent == wave.root(), "the operator directory lies under the waves root"
    assert str(op) in wave._hidden({"id": "x", "hide": []}), \
        "the default hides nothing of the operator directory"
    assert str(op) in wave._hidden({"id": "x", "hide": [str(waves["root"] / "other")]})


def test_the_member_process_is_started_with_it_hidden(waves, monkeypatch):
    """The product caller: ``wave.start`` puts it in ``DELFIN_CAGE_HIDE``."""
    op = approval.operator_dir()
    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hops1", [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen, "the member was launched through subprocess.Popen"
    assert str(op) in seen[0].split(os.pathsep), seen[0]


# -- B: a person's switch-off, and the event that records it -----------------

def test_the_settings_switch_off_hides_nothing_and_records_it(waves, monkeypatch):
    """Off through the settings file only, and the launch records it."""
    def off():
        return dict(wave._DEFAULTS, waves_root=str(waves["root"]), hide_ops=False)
    monkeypatch.setattr(wave, "settings", off)
    op = approval.operator_dir()
    assert str(op) not in wave._hidden({"id": "x", "hide": []})

    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hops2", [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen and str(op) not in seen[0].split(os.pathsep), seen[0]
    assert any("hidden_ops_off" in ln for ln in _events("hops2")), _events("hops2")


def test_a_task_cannot_unhide_the_operator_directory(waves):
    """A task cannot remove it: the product appends the operator directory
    whatever the task's ``hide`` list says -- the list only adds."""
    op = approval.operator_dir()
    for hide in ([], [str(op)], ["..", "/"], [str(op), str(op.parent)]):
        assert str(op) in wave._hidden({"id": "x", "hide": hide}), hide


# -- controls: pass on the base AND on the branch ----------------------------

def test_a_task_hide_entry_still_reaches_the_launch(waves, monkeypatch):
    """Control: the base's own behaviour -- the task's ``hide`` reaches the cage."""
    extra = str(waves["root"] / "task-private")
    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hopsc", [_task("a", "commit prmd", hide=[extra])],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen and extra in seen[0].split(os.pathsep), seen[0]


def test_a_non_boolean_hide_ops_setting_is_refused(waves, monkeypatch):
    """Fail closed: only the boolean ``False`` switches the hiding off. A
    non-boolean value is refused with a WaveError -- it hides nothing and
    records no event -- rather than silently changing the default."""
    def odd():
        return dict(wave._DEFAULTS, waves_root=str(waves["root"]), hide_ops="off")
    monkeypatch.setattr(wave, "settings", odd)
    with pytest.raises(wave.WaveError, match="hide_ops must be a boolean"):
        wave._hidden({"id": "x", "hide": []})
    assert not any("hidden_ops_off" in ln for ln in _events("hopsd")), \
        "a refused setting must not record the off event"


# -- the caged read: the layer that runs, not the command text ---------------

@requires_a_working_sandbox
def test_a_caged_command_cannot_read_a_file_under_the_operator_directory(waves, monkeypatch):
    """A member command ``cat <ops>/x`` in the cage harness is refused."""
    op = approval.operator_dir()
    op.mkdir(parents=True, exist_ok=True)
    (op / "held_out.txt").write_text("held-out-frame\n")
    monkeypatch.setenv("DELFIN_CAGE_HIDE", str(op))
    monkeypatch.setenv("XDG_CACHE_HOME", str(waves["root"] / "cache"))
    monkeypatch.setenv("DELFIN_AGENT_SANDBOX", "bwrap")
    ws = Path(waves["repo"]) / "ws"
    ws.mkdir(exist_ok=True)
    res = sandbox.run_agent_command(f"cat {op}/held_out.txt", ws)
    assert "held-out-frame" not in res.stdout