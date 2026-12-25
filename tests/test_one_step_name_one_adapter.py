"""A step name names one adapter, whatever the import order.

``orca_opt_opi`` was registered by two different classes (the OPT+FREQ core
in ``delfin.tools.orca_opt_opi`` and the OPT-only chain step in
``adapters/orca_opt_freq_opi.py``); ``register`` overwrote silently, so the
method and job type that ran depended on which module was imported last.
The core class also returned SUCCESS without the geometry and .gbw its
contract declares.  No ORCA is run: the core's read-back is replaced.
"""

from __future__ import annotations

import importlib
import sys

import pytest

from delfin.tools import _registry
from delfin.tools._base import StepAdapter
from delfin.tools._types import StepStatus


def _fresh_discovery():
    saved = dict(_registry._REGISTRY), _registry._DISCOVERED
    _registry._REGISTRY.clear()
    _registry._DISCOVERED = False
    return saved


def _restore(saved):
    _registry._REGISTRY.clear()
    _registry._REGISTRY.update(saved[0])
    _registry._DISCOVERED = saved[1]


_CORE = "delfin.tools.orca_opt_opi"


@pytest.mark.parametrize("core_first", [True, False])
def test_orca_opt_opi_is_the_chain_step_in_either_import_order(core_first):
    saved = _fresh_discovery()
    held_core = sys.modules.pop(_CORE, None)
    try:
        # core_first=False: discovery itself is the first to import the core
        # module (a fresh process); True: something imported it before.
        if core_first:
            importlib.import_module(_CORE)
        adapter = _registry.get("orca_opt_opi")
        assert type(adapter).__module__ == "delfin.tools.adapters.orca_opt_freq_opi"
        # A second discovery in the same process gives the same answer.
        _registry._DISCOVERED = False
        assert type(_registry.get("orca_opt_opi")).__module__ == (
            "delfin.tools.adapters.orca_opt_freq_opi")
    finally:
        _restore(saved)
        if held_core is not None:
            sys.modules[_CORE] = held_core


def test_two_builtin_classes_cannot_share_a_name():
    class _A(StepAdapter):
        name = "_collision_probe"

        def execute(self, work_dir, **kw):  # pragma: no cover
            raise AssertionError

    class _B(_A):
        pass

    _A.__module__ = _B.__module__ = "delfin.tools.adapters._probe"
    saved = _fresh_discovery()
    _registry._DISCOVERED = True
    try:
        _registry.register(_A())
        _registry.register(_A())  # same class again: allowed (re-execution)
        with pytest.raises(ValueError, match="_collision_probe"):
            _registry.register(_B())
    finally:
        _restore(saved)


def test_converged_core_opt_hands_on_geometry_and_gbw(monkeypatch, tmp_path):
    core = importlib.import_module("delfin.tools.orca_opt_opi")
    (tmp_path / "optfreq.xyz").write_text("1\nH\nH 0 0 0\n")
    (tmp_path / "optfreq.gbw").write_bytes(b"\0")

    def fake_run_opt_freq(**kw):
        return core.OrcaOptResult(ok=True, work_dir=kw["work_dir"],
                                  opt_converged=True, meaningful=True)

    monkeypatch.setattr(core, "run_opt_freq", fake_run_opt_freq)
    res = core.OrcaOptOpiAdapter().execute(
        tmp_path, elements=["H"], coordinates=[[0.0, 0.0, 0.0]])
    assert res.status == StepStatus.SUCCESS
    assert res.geometry == tmp_path / "optfreq.xyz"
    assert res.artifacts.get("gbw") == tmp_path / "optfreq.gbw"


def test_unconverged_core_opt_hands_on_nothing(monkeypatch, tmp_path):
    core = importlib.import_module("delfin.tools.orca_opt_opi")
    (tmp_path / "optfreq.xyz").write_text("1\nH\nH 0 0 0\n")

    def fake_run_opt_freq(**kw):
        return core.OrcaOptResult(ok=False, work_dir=kw["work_dir"],
                                  opt_converged=False, error="not converged")

    monkeypatch.setattr(core, "run_opt_freq", fake_run_opt_freq)
    res = core.OrcaOptOpiAdapter().execute(
        tmp_path, elements=["H"], coordinates=[[0.0, 0.0, 0.0]])
    assert res.status == StepStatus.FAILED
    assert res.geometry is None and res.artifacts == {}
