"""Every ORCA program OPI starts leaves ``os.environ`` as DELFIN found it.

OPI (orca-pi 2.0.0, ``opi.execution.core``) runs each ORCA binary through
``Runner.run``, whose ``_orca_environment`` wrapper prepends ORCA's bin and
lib folders to PATH/LD_LIBRARY_PATH and then "restores" the environment with
``os.environ = org_env`` -- a plain-dict copy taken on entry. From that
moment the process has two environments: the dict that Python code reads and
writes, and the C environment (``environ``/putenv) that every child started
without an explicit ``env`` inherits. A variable set afterwards never
reaches such a child, a variable removed afterwards is still inherited, and
ORCA's prefixes stay on the inherited PATH and LD_LIBRARY_PATH. Each OPI
read reaches ``Runner.run``: ``Output.parse`` starts ``orca_2json``,
``Calculator`` with a version check starts ``orca --version``.

OPI 3.0.0 fixed this upstream (a thread-safe runner environment that
updates nothing in place and hands the child a copy). The wrapper below is
for 2.x installs only and does nothing on 3.x: it wraps ``Runner.run`` only
while that is still 2.x's ``_orca_environment`` wrapper.

One wrapper, at the one place every such call passes: ``Runner.run``.
:func:`install` wraps it once; :mod:`delfin` installs it when
``opi.execution.core`` is imported (:class:`_OpiRunnerHook`), so no call site
has to remember it and a new adapter is covered without a change.

What the wrapper restores, and nothing else:

* the object: ``os.environ`` is the object it was before the call. OPI's
  dict is a snapshot from the call's start, so its content is NOT copied
  back -- a variable another thread set or removed during the call stays as
  that thread left it;
* the two keys OPI's decorator changes, PATH and LD_LIBRARY_PATH, to the
  values they had when the first of the overlapping calls started. Calls
  run concurrently (subagent fan-out, the orchestration pool), so this
  happens under a lock when the last in-flight call finishes: a call still
  running keeps ORCA's prefixes for the programs it starts.

A plain dict seen behind ``os.environ`` on entry while another call is in
flight is OPI's leftover from that call's end (the moment between its
``os.environ = org_env`` and this wrapper's rebind), not a caller's own
mapping: the process environment is handed back instead.

On 2.x the wrapper also cleans what OPI's ``add_to_env`` writes: with
LD_LIBRARY_PATH unset or empty it produced ``<orca lib>:``, an empty entry
the loader reads as the working directory (upstream #344).

The wrapper never raises on its own: ORCA's result or exception is what the
caller sees.
"""

from __future__ import annotations

import functools
import os
import sys
import threading
from typing import Optional

#: The process environment as this module found it, or None when
#: ``os.environ`` was already rebound at import (then nothing is reconnected).
_PROCESS_ENVIRON = os.environ if isinstance(os.environ, os._Environ) else None

#: What OPI's ``_orca_environment`` changes (add_to_env, prepend=True).
_OPI_KEYS = ("PATH", "LD_LIBRARY_PATH")

_MODULE = "opi.execution.core"
_MARK = "_delfin_keeps_process_environ"

_LOCK = threading.Lock()
_IN_FLIGHT = 0
#: PATH/LD_LIBRARY_PATH (None: unset) when the first in-flight call started.
_SAVED: dict[str, Optional[str]] = {}


def _snapshot(env) -> dict:
    return {key: env.get(key) for key in _OPI_KEYS}


def _put_back(env, saved: dict) -> None:
    for key, value in saved.items():
        if value is None:
            env.pop(key, None)
        elif env.get(key) != value:
            env[key] = value


def reconnect() -> bool:
    """Put ``os._Environ`` back behind ``os.environ``; True when it was rebound.

    For a test harness between tests, where no other thread runs: the
    rebound object's content is copied into the process environment, keys
    it lacks are unset. The OPI wrapper does not use this (see the module
    docstring).
    """
    real = _PROCESS_ENVIRON
    current = os.environ
    if real is None or current is real:
        return False
    os.environ = real
    try:
        wanted = dict(current)
        for key in [k for k in real if k not in wanted]:
            del real[key]
        for key, value in wanted.items():
            if isinstance(key, str) and isinstance(value, str) and real.get(key) != value:
                real[key] = value
    except Exception:  # noqa: BLE001 - the object is back; content is best effort
        pass
    return True


def _enter():
    """The object to give back after this call, and the keys it must restore
    itself (a caller's private mapping) or None (the shared process env)."""
    global _IN_FLIGHT
    with _LOCK:
        before = os.environ
        if (_IN_FLIGHT and _PROCESS_ENVIRON is not None
                and not isinstance(before, os._Environ)):
            before = _PROCESS_ENVIRON  # OPI's leftover from a call ending
        own = None
        if before is _PROCESS_ENVIRON:
            if _IN_FLIGHT == 0:
                _SAVED.clear()
                _SAVED.update(_snapshot(before))
            _IN_FLIGHT += 1
        else:
            own = _snapshot(before)
        return before, own


def _leave(before, own) -> None:
    global _IN_FLIGHT
    with _LOCK:
        os.environ = before
        try:
            if own is not None:
                _put_back(before, own)
            else:
                _IN_FLIGHT -= 1
                if _IN_FLIGHT == 0:
                    _put_back(before, _SAVED)
        except Exception:  # noqa: BLE001 - never replaces ORCA's result
            pass


def _guarded(run):
    @functools.wraps(run)
    def run_keeping_environ(*args, **kwargs):
        before, own = _enter()
        try:
            return run(*args, **kwargs)
        finally:
            try:
                _leave(before, own)
            except Exception:  # noqa: BLE001 - never replaces ORCA's result
                pass

    setattr(run_keeping_environ, _MARK, True)
    return run_keeping_environ


def _rebinds_os_environ(run) -> bool:
    """Whether ``run`` is OPI 2.x's ``_orca_environment`` wrapper.

    Decided by what the function is, not by a version string: OPI 3.0.0
    builds the child's environment as a copy (``execution/base.py``
    ``_build_env``) and leaves ``os.environ`` alone, and its ``Runner.run``
    is no longer that wrapper.
    """
    return str(getattr(run, "__qualname__", "")).startswith("_orca_environment.")


def _without_empty_entries(add_to_env):
    """OPI 2.x's ``add_to_env`` (imported into ``opi.execution.core``), then
    PATH/LD_LIBRARY_PATH cleaned of empty and relative entries.

    With LD_LIBRARY_PATH unset or empty, 2.x writes ``<orca lib>:`` -- an
    empty entry the loader reads as the working directory, where ORCA runs
    (fixed upstream in OPI 3.0). ORCA's own folder is absolute and stays in
    front; only the unsafe entries go (delfin.common.paths.search_path).
    """

    @functools.wraps(add_to_env)
    def add_to_env_without_empty_entries(variable, value, /, *args, **kwargs):
        result = add_to_env(variable, value, *args, **kwargs)
        try:
            if variable in _OPI_KEYS:
                from delfin.common.paths import search_path

                env = kwargs.get("env")
                target = os.environ if env is None else env
                if variable in target:
                    target[variable] = search_path(inherited=target[variable])
        except Exception:  # noqa: BLE001 - never fails OPI's call
            pass
        return result

    setattr(add_to_env_without_empty_entries, _MARK, True)
    return add_to_env_without_empty_entries


def install(module=None) -> bool:
    """Wrap ``opi.execution.core.Runner.run``; True when it is wrapped.

    Idempotent. ``module`` is the loaded ``opi.execution.core`` (the import
    hook passes it); without it the one in ``sys.modules`` is used, and
    nothing is imported here. Only OPI 2.x's rebinding runner is wrapped: a
    ``Runner.run`` that is not ``_orca_environment``'s wrapper (OPI >= 3.0,
    another layout) or a module without one is left alone.
    """
    module = module if module is not None else sys.modules.get(_MODULE)
    runner = getattr(module, "Runner", None)
    run = getattr(runner, "run", None)
    if run is None:
        return False
    if getattr(run, _MARK, False):
        return True
    if not _rebinds_os_environ(run):
        return False
    add = getattr(module, "add_to_env", None)
    if callable(add) and not getattr(add, _MARK, False):
        module.add_to_env = _without_empty_entries(add)
    runner.run = _guarded(run)
    return True


class _OpiRunnerHook:
    """Meta-path finder: wraps ``Runner.run`` as ``opi.execution.core`` loads.

    It finds nothing itself; for that one module it asks the finders after
    it and wraps the loader's ``exec_module``. Every other import passes
    through untouched, and a failure to wrap never fails the import.
    """

    def find_spec(self, fullname, path=None, target=None):
        if fullname != _MODULE:
            return None
        for finder in sys.meta_path:
            if finder is self or not hasattr(finder, "find_spec"):
                continue
            spec = finder.find_spec(fullname, path, target)
            if spec is None:
                continue
            loader = spec.loader
            exec_module = getattr(loader, "exec_module", None)
            if exec_module is None:
                return spec

            class _Loader:
                def __getattr__(self, name):
                    return getattr(loader, name)

                def create_module(self, spec):
                    return loader.create_module(spec)

                def exec_module(self, module):
                    exec_module(module)
                    try:
                        install(module)
                    except Exception:  # noqa: BLE001 - OPI imports unwrapped
                        pass

            spec.loader = _Loader()
            return spec
        return None


def install_hook() -> None:
    """Wrap now when OPI is already loaded, else when it is imported."""
    if _MODULE in sys.modules:
        install()
        return
    if not any(isinstance(f, _OpiRunnerHook) for f in sys.meta_path):
        sys.meta_path.insert(0, _OpiRunnerHook())
