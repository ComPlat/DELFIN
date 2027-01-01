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


def _orca_environment(runner):
    """OPI 2.x's decorator by name and by what it does to os.environ."""

    def wrapper(self, *args, **kwargs):
        org_env = os.environ.copy()
        try:
            os.environ["PATH"] = "/orca/bin:" + os.environ.get("PATH", "")
            return runner(self, *args, **kwargs)
        finally:
            os.environ = org_env  # type: ignore[assignment]

    return wrapper


def _rebinding_runner(fail: bool = False):
    """A Runner whose run() is wrapped like OPI 2.x's."""

    class Runner:
        @_orca_environment
        def run(self, *args, **kwargs):
            if fail:
                raise RuntimeError("ORCA binary not found")
            return "ran"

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
        "def _orca_environment(runner):\n"
        "    def wrapper(self):\n"
        "        org_env = os.environ.copy()\n"
        "        try:\n"
        "            return runner(self)\n"
        "        finally:\n"
        "            os.environ = org_env\n"
        "    return wrapper\n"
        "class Runner:\n"
        "    @_orca_environment\n"
        "    def run(self):\n"
        "        return 'ran'\n")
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

    from importlib.metadata import version

    if int(version("orca-pi").split(".")[0]) < 3:
        # OPI >= 3.0 is left unwrapped on purpose (it no longer rebinds);
        # the checks below hold on every version.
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


# ------------------------------------------------- concurrent calls (round 1)

PREFIX = "/opt/STANDIN_ORCA"


def _opi_like(body):
    """OPI 2.0.0's ``_orca_environment``, step for step: a dict snapshot on
    entry, PATH/LD_LIBRARY_PATH prefixed in place, ``os.environ = snapshot``
    at the end (opi/execution/core.py)."""

    def wrapper(*args, **kwargs):
        org_env = os.environ.copy()
        try:
            for key, folder in (("PATH", "bin"), ("LD_LIBRARY_PATH", "lib")):
                old = os.environ.get(key)
                os.environ[key] = f"{PREFIX}/{folder}" + (f":{old}" if old else "")
            return body(*args, **kwargs)
        finally:
            os.environ = org_env  # type: ignore[assignment]

    return wrapper


def _child_library_path() -> str:
    return subprocess.run(["sh", "-c", 'printf %s "$LD_LIBRARY_PATH"'],
                          capture_output=True, text=True, check=True).stdout


def _wrapped(body):
    """The real OPI decorator when OPI is installed, else the stand-in, inside
    DELFIN's wrapper -- what ``Runner.run`` is after ``install``."""
    try:
        from opi.execution.core import _orca_environment

        def real(self, *args, **kwargs):
            return body(*args, **kwargs)

        decorated = _orca_environment(real)
        runner = types.SimpleNamespace(_orca_bin_folder=f"{PREFIX}/bin",
                                       _orca_lib_folder=f"{PREFIX}/lib",
                                       _open_mpi_path=None)
        guarded = opi_environ._guarded(decorated)
        return lambda *a, **k: guarded(runner, *a, **k)
    except ImportError:
        return opi_environ._guarded(_opi_like(body))


def test_a_variable_removed_during_a_call_stays_removed(monkeypatch):
    import threading
    import time

    real = os.environ
    monkeypatch.setenv(PROBE, "scrubbed")
    started = threading.Event()

    def body():
        started.set()
        time.sleep(0.4)
        return "ran"

    run = _wrapped(body)
    other = threading.Thread(target=run)
    other.start()
    started.wait(5)
    second = threading.Thread(target=run)  # overlaps the first
    second.start()
    os.environ.pop(PROBE)                  # removed while both are in flight
    other.join()
    second.join()
    assert os.environ is real
    assert PROBE not in os.environ
    assert not _child_sees(PROBE), "the snapshot must not put a removed variable back"
    assert PREFIX not in _child_library_path(), "the last call out restores LD_LIBRARY_PATH"


def test_every_program_of_overlapping_calls_starts_with_the_orca_prefix():
    import threading

    real = os.environ
    before = (real.get("PATH"), real.get("LD_LIBRARY_PATH"))
    missing = []
    run = _wrapped(_child_library_path)

    def worker():
        for _ in range(100):
            if PREFIX not in run():
                missing.append(1)

    threads = [threading.Thread(target=worker) for _ in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert len(missing) == 0, f"{len(missing)}/800 ORCA programs started without ORCA's prefix"
    assert os.environ is real
    assert (real.get("PATH"), real.get("LD_LIBRARY_PATH")) == before
    assert PREFIX not in _child_library_path()


def test_the_wrapper_never_replaces_the_result_of_the_call(monkeypatch):
    def broken(*args, **kwargs):
        raise RuntimeError("restore failed")

    monkeypatch.setattr(opi_environ, "_put_back", broken)
    run = opi_environ._guarded(_opi_like(lambda: "orca result"))
    assert run() == "orca result"
    failing = opi_environ._guarded(_opi_like(lambda: (_ for _ in ()).throw(ValueError("orca"))))
    with pytest.raises(ValueError, match="orca"):
        failing()


def test_a_failure_to_wrap_never_fails_the_import(tmp_path, monkeypatch):
    pkg = tmp_path / "opi"
    (pkg / "execution").mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "execution" / "__init__.py").write_text("")
    (pkg / "execution" / "core.py").write_text(
        "def _orca_environment(runner):\n"
        "    def wrapper(self):\n"
        "        return runner(self)\n"
        "    return wrapper\n"
        "class Runner:\n"
        "    @_orca_environment\n"
        "    def run(self):\n"
        "        return 'ran'\n")
    for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(sys, "meta_path", [f for f in sys.meta_path
                                           if not isinstance(f, opi_environ._OpiRunnerHook)])

    def broken(module=None):
        raise RuntimeError("cannot wrap")

    try:
        opi_environ.install_hook()       # nothing loaded yet: only the hook goes in
        monkeypatch.setattr(opi_environ, "install", broken)
        import opi.execution.core as core

        assert core.Runner().run() == "ran"
    finally:
        for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
            del sys.modules[name]


# ------------------------------------------------- OPI 3.x: nothing to do

def _opi3_package(root: Path) -> Path:
    """A stand-in for OPI >= 3.0: the child gets a copy of the environment
    (execution/base.py ``_build_env``) and ``os.environ`` is never touched."""
    pkg = root / "opi"
    (pkg / "execution").mkdir(parents=True)
    (pkg / "__init__.py").write_text("__version__ = '3.0.0'\n")
    (pkg / "execution" / "__init__.py").write_text("")
    (pkg / "execution" / "base.py").write_text(
        "import os\n"
        "def _build_env(prefix):\n"
        "    env = dict(os.environ)\n"
        "    env['PATH'] = prefix + os.pathsep + env.get('PATH', '')\n"
        "    return env\n")
    (pkg / "execution" / "core.py").write_text(
        "import subprocess, sys\n"
        "from opi.execution.base import _build_env\n"
        "class Runner:\n"
        "    def run(self):\n"
        "        return subprocess.run([sys.executable, '-c', 'print(1)'],\n"
        "                              env=_build_env('/opt/orca/bin'),\n"
        "                              capture_output=True, text=True).stdout.strip()\n")
    return pkg


def test_on_opi_3_the_runner_is_left_as_it_is(tmp_path, monkeypatch):
    _opi3_package(tmp_path)
    for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(sys, "meta_path", [f for f in sys.meta_path
                                           if not isinstance(f, opi_environ._OpiRunnerHook)])
    real = os.environ
    try:
        opi_environ.install_hook()           # through the import hook
        import opi.execution.core as core

        plain = core.Runner.__dict__["run"]
        assert not getattr(plain, opi_environ._MARK, False), "3.x needs no wrapper"
        assert opi_environ.install(core) is False   # and not when asked directly
        assert core.Runner.__dict__["run"] is plain
        assert core.Runner().run() == "1"
        assert os.environ is real
        opi_environ.install_hook()           # already loaded: still nothing
        assert core.Runner.__dict__["run"] is plain
    finally:
        for name in [m for m in sys.modules if m == "opi" or m.startswith("opi.")]:
            del sys.modules[name]


# --- No empty or relative entry reaches the ORCA child (OPI 2.x #344) -------

_OPI2_CORE = '''
import os


def add_to_env(variable, value, /, *, prepend=False, env=None):
    # orca-pi 2.0.0 opi/utils/misc.py, step for step: an unset variable
    # splits to [""], so the value is written with a trailing separator.
    if env is None:
        env = os.environ
    current_values = env.get(variable, "").split(os.pathsep)
    desired_pos = 0 if prepend else -1
    try:
        do_add = current_values[desired_pos] != value
    except IndexError:
        do_add = True
    if do_add:
        current_values.insert(0 if prepend else len(current_values), value)
        env[variable] = os.pathsep.join(current_values)


def _orca_environment(runner):
    def wrapper(self, *args, **kwargs):
        org_env = os.environ.copy()
        try:
            add_to_env("PATH", self._orca_bin_folder, prepend=True)
            add_to_env("LD_LIBRARY_PATH", self._orca_lib_folder, prepend=True)
            return runner(self, *args, **kwargs)
        finally:
            os.environ = org_env
    return wrapper


class Runner:
    _orca_bin_folder = "/opt/STANDIN_ORCA/bin"
    _orca_lib_folder = "/opt/STANDIN_ORCA/lib"

    @_orca_environment
    def run(self, probe):
        return probe()
'''


def _child_search_paths() -> tuple[str, str]:
    out = subprocess.run(
        ["/bin/sh", "-c", 'printf "%s\\n%s" "$PATH" "$LD_LIBRARY_PATH"'],
        capture_output=True, text=True, check=True).stdout
    path, _, lib = out.partition("\n")
    return path, lib


def _unsafe(value: str) -> list[str]:
    return [e for e in value.split(os.pathsep) if not e or not os.path.isabs(e)]


@pytest.mark.parametrize("own, inherited, expected", [
    (("/opt/orca/lib",), "", "/opt/orca/lib"),
    (("/opt/orca/lib",), None, "/opt/orca/lib"),
    ((), "/opt/orca/lib:", "/opt/orca/lib"),
    (("/a",), "::/b:.:bin:./x:/a:/c", "/a:/b:/c"),
    ((None, ""), "", ""),
])
def test_a_search_path_keeps_absolute_inherited_entries_in_order_and_nothing_else(
        own, inherited, expected):
    from delfin.common.paths import search_path

    assert search_path(*own, inherited=inherited) == expected


def test_an_own_relative_folder_is_made_absolute_not_dropped(tmp_path, monkeypatch):
    from delfin.common.paths import search_path

    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    got = search_path("orca", "~/xtb/bin", inherited="bin:/usr/bin")
    assert got.split(os.pathsep) == [str(tmp_path / "orca"),
                                     str(tmp_path / "home" / "xtb" / "bin"), "/usr/bin"]


def test_an_unset_library_path_gives_the_orca_child_no_empty_entry(monkeypatch):
    """OPI 2.x writes ``<orca lib>:`` for an unset LD_LIBRARY_PATH; the child
    would load libraries from its working directory. On the stand-in core."""
    core = types.ModuleType("opi_two_standin_core")
    exec(compile(_OPI2_CORE, "opi_two_standin_core", "exec"), core.__dict__)
    monkeypatch.delenv("LD_LIBRARY_PATH", raising=False)
    monkeypatch.setenv("PATH", f"{os.environ['PATH']}{os.pathsep}{os.pathsep}.{os.pathsep}bin")

    real, path_before = os.environ, os.environ["PATH"]
    try:
        raw = core.Runner().run(_child_search_paths)
    finally:
        # Unwrapped, the run rebinds os.environ and leaves its prefixes in
        # the process environment.
        os.environ = real
        real["PATH"] = path_before
        real.pop("LD_LIBRARY_PATH", None)
    assert _unsafe(raw[1]) == [""], "the stand-in reproduces OPI 2.x"

    assert opi_environ.install(core) is True
    path, lib = core.Runner().run(_child_search_paths)
    assert lib == "/opt/STANDIN_ORCA/lib"
    assert path.split(os.pathsep)[0] == "/opt/STANDIN_ORCA/bin"
    assert _unsafe(path) == [] and _unsafe(lib) == []
    assert os.environ is real and os.environ["PATH"] == path_before
    assert "LD_LIBRARY_PATH" not in os.environ, "the caller's environment is as it was"


def test_through_the_installed_opi_the_child_gets_no_empty_entry(monkeypatch):
    """The same on OPI's own ``_orca_environment`` and ``add_to_env`` (2.x)."""
    core = pytest.importorskip("opi.execution.core")
    if not opi_environ._rebinds_os_environ(core.Runner.run):
        pytest.skip("OPI >= 3.0 builds the child environment itself")
    assert getattr(core.add_to_env, opi_environ._MARK, False), "importing delfin wrapped it"
    monkeypatch.delenv("LD_LIBRARY_PATH", raising=False)
    run = opi_environ._guarded(core._orca_environment(lambda self: _child_search_paths()))
    runner = types.SimpleNamespace(_orca_bin_folder="/opt/STANDIN_ORCA/bin",
                                   _orca_lib_folder="/opt/STANDIN_ORCA/lib",
                                   _open_mpi_path=None)
    path, lib = run(runner)
    assert lib == "/opt/STANDIN_ORCA/lib"
    assert path.split(os.pathsep)[0] == "/opt/STANDIN_ORCA/bin"
    assert _unsafe(lib) == []
    assert "LD_LIBRARY_PATH" not in os.environ

