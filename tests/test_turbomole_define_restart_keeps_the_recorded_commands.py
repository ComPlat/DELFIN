"""The Turbomole builder's Start Define keeps an existing job's import file.

``handle_start_define`` (the Start define button's callback) overwrote
``delfin_import.json`` with the empty shape on every run, so restarting
Define on an existing job discarded the commands already recorded for it
-- the only record of what was typed. Only a fresh job dir may get the
empty shape.

Driven through the real button: ``create_tab`` is built on a temporary
calc dir, the job name and coordinates are set on the tab's own widgets,
and the Start define button is clicked. Only ``pexpect.spawn`` is stubbed
-- the handler spawns the real TURBOMOLE define AFTER the import file is
written, and the defect is in what is written before that.

RED on the base: the base click replaces the recorded commands with [].
"""

from __future__ import annotations

import json
import sys
import types

import pytest

pytest.importorskip("ipywidgets")


class _Spawned:
    """A pexpect-like child that reports nothing and ends immediately."""

    def read_nonblocking(self, size=4096, timeout=0):
        import pexpect
        raise pexpect.EOF

    def terminate(self, force=False, signal=15):
        pass

    def kill(self, sig=9):
        pass

    def isalive(self):
        return False


def _make_tab(tmp_path, monkeypatch):
    """Build the real tab; return (widget, ctx, TMB) with the spawn stubbed."""
    from delfin.dashboard import tab_turbomole_builder as TMB
    from delfin.dashboard.context import DashboardContext

    (tmp_path / "calc").mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc")
    ctx.run_js = lambda _script: None

    fake_pexpect = types.ModuleType("pexpect")

    class TIMEOUT(Exception):
        pass

    class EOF(Exception):
        pass

    fake_pexpect.TIMEOUT = TIMEOUT
    fake_pexpect.EOF = EOF
    fake_pexpect.spawn = lambda *a, **k: _Spawned()
    monkeypatch.setitem(sys.modules, "pexpect", fake_pexpect)
    monkeypatch.setattr(TMB._time, "sleep", lambda _s: None)

    widget, _refs = TMB.create_tab(ctx)
    return widget, ctx, TMB


def _buttons(widget):
    import ipywidgets as widgets

    out = []

    def walk(node):
        if isinstance(node, widgets.Button):
            out.append(node)
        for child in getattr(node, "children", []) or []:
            walk(child)

    walk(widget)
    return out


def _start_define_button(widget):
    for btn in _buttons(widget):
        if btn.description == "Start define":
            return btn
    raise AssertionError("no 'Start define' button on the tab")


def _set_job(widget, job_name, coords):
    import ipywidgets as widgets

    name_box = None
    coord_box = None

    def walk(node):
        nonlocal name_box, coord_box
        if isinstance(node, widgets.Text) and node.description == "Job Name:":
            name_box = node
        if isinstance(node, widgets.Textarea) and node.description == "Coordinates:":
            coord_box = node
        for child in getattr(node, "children", []) or []:
            walk(child)

    walk(widget)
    assert name_box is not None and coord_box is not None
    name_box.value = job_name
    coord_box.value = coords


_XYZ = "2\n\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"


def test_a_restart_of_define_keeps_the_recorded_commands(tmp_path, monkeypatch):
    widget, ctx, _TMB = _make_tab(tmp_path, monkeypatch)
    _set_job(widget, "myjob", _XYZ)
    job_dir = ctx.calc_dir / "myjob"
    job_dir.mkdir(parents=True)
    recorded = {"define_commands": ["$def", "$end"], "settings": {"module": "ridft"}}
    (job_dir / "delfin_import.json").write_text(json.dumps(recorded))

    _start_define_button(widget).click()

    assert (job_dir / "delfin_import.json").exists()
    kept = json.loads((job_dir / "delfin_import.json").read_text())
    assert kept["define_commands"] == recorded["define_commands"], kept
    assert kept["settings"] == recorded["settings"], kept


def test_a_fresh_job_still_gets_the_empty_shape(tmp_path, monkeypatch):
    """Control case, green on base and on the fix: a job dir with no
    import file is created with the empty shape."""
    widget, ctx, _TMB = _make_tab(tmp_path, monkeypatch)
    _set_job(widget, "freshjob", _XYZ)
    job_dir = ctx.calc_dir / "freshjob"

    _start_define_button(widget).click()

    created = json.loads((job_dir / "delfin_import.json").read_text())
    assert created == {"define_commands": [], "settings": {}}