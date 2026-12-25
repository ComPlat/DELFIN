"""After OPI starts an ORCA program, os.environ is the process environment again.

OPI 2.0.0's ``Runner.run`` ends with ``os.environ = <dict copy>``; a variable
set afterwards then never reaches a child started without ``env``. DELFIN
wraps ``Runner.run`` once (delfin/opi_environ.py). Input: a stand-in Runner
that rebinds like OPI's, the import hook on a stand-in ``opi`` package, and,
where OPI is installed, a real DELFIN read through OPI. Output: the object
behind ``os.environ`` and what a child process sees.
"""

from __future__ import annotations

import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

from delfin import opi_environ

PROBE = "DELFIN_OPI_ENVIRON_PROBE"


def _child_sees(name: str) -> bool:
    out = subprocess.run(
        [sys.executable, "-c", f"import os; print({name!r} in os.environ)"],
        capture_output=True, text=True, check=True)
    return out.stdout.strip() == "True"


def _rebinding_runner(fail: bool = False):
    """A Runner whose run() does what OPI's _orca_environment does."""

    class Runner:
        def run(self, *args, **kwargs):
            org_env = os.environ.copy()
            try:
                os.environ["PATH"] = "/orca/bin:" + os.environ.get("PATH", "")
                if fail:
                    raise RuntimeError("ORCA binary not found")
                return "ran"
            finally:
                os.environ = org_env  # type: ignore[assignment]

    return Runner


@pytest.mark.parametrize("fail", [False, True])
def test_a_wrapped_run_leaves_the_process_environment_behind_os_environ(monkeypatch, fail):
    real = os.environ
    path_before = real.get("PATH")
    module = types.SimpleNamespace(Runner=_rebinding_runner(fail))
    assert opi_environ.install(module) is True
    assert opi_environ.install(module) is True  # once is enough; no double wrap
    runner = module.Runner()
    if fail:
        with pytest.raises(RuntimeError):
            runner.run()
    else:
        assert runner.run() == "ran"
    assert os.environ is real
    assert os.environ.get("PATH") == path_before, "the ORCA prefix stays in OPI's call"
    monkeypatch.setenv(PROBE, "1")
    assert _child_sees(PROBE)


def test_without_the_wrapper_the_child_misses_the_variable(monkeypatch):
    """The failure the wrapper exists for, shown on the stand-in."""
    real = os.environ
    try:
        _rebinding_runner()().run()
        assert os.environ is not real
        os.environ[PROBE] = "1"
        assert not _child_sees(PROBE)
    finally:
        os.environ = real
    assert not _child_sees(PROBE)


def test_the_hook_wraps_runner_run_when_opi_is_imported(tmp_path, monkeypatch):
    pkg = tmp_path / "opi"
    (pkg / "execution").mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "execution" / "__init__.py").write_text("")
    (pkg / "execution" / "core.py").write_text(
        "import os\n"
        "class Runner:\n"
        "    def run(self):\n"
        "        org_env = os.environ.copy()\n"
        "        try:\n"
        "            return 'ran'\n"
        "        finally:\n"
        "            os.environ = org_env\n")
    for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(sys, "meta_path", [f for f in sys.meta_path
                                           if not isinstance(f, opi_environ._OpiRunnerHook)])
    real = os.environ
    try:
        opi_environ.install_hook()
        import opi.execution.core as core

        assert Path(core.__file__).parent.parent == pkg
        assert core.Runner().run() == "ran"
        assert os.environ is real
        monkeypatch.setenv(PROBE, "1")
        assert _child_sees(PROBE)
    finally:
        # monkeypatch puts the real OPI modules back but does not remove
        # the stand-in ones this import added.
        for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
            del sys.modules[name]


def test_a_delfin_read_through_opi_keeps_the_process_environment(tmp_path, monkeypatch):
    core = pytest.importorskip("opi.execution.core")
    from delfin.tools.adapters.orca_casscf_opi import read_casscf_output

    assert getattr(core.Runner.run, opi_environ._MARK, False), "importing delfin wrapped it"

    (tmp_path / "calc.out").write_text("****ORCA TERMINATED NORMALLY****\n")
    real = os.environ
    try:
        read_casscf_output(tmp_path, "calc")
    except Exception:  # noqa: BLE001 - a failed read must leave the env too
        pass
    assert os.environ is real
    monkeypatch.setenv(PROBE, "1")
    assert _child_sees(PROBE)


def test_a_private_mapping_a_caller_set_is_given_back(monkeypatch):
    """A caller's own mapping in os.environ comes back; the process env is not written."""
    private = {"ONLY_HERE": "1"}
    monkeypatch.setattr(os, "environ", private)
    module = types.SimpleNamespace(Runner=_rebinding_runner())
    opi_environ.install(module)
    module.Runner().run()
    assert os.environ is private
    assert private == {"ONLY_HERE": "1"}
