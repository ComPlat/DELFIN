"""Every ORCA program OPI starts leaves ``os.environ`` as DELFIN found it.

OPI (orca-pi 2.0.0, ``opi.execution.core``) runs each ORCA binary through
``Runner.run``, whose ``_orca_environment`` wrapper prepends ORCA's bin and
lib folders to PATH/LD_LIBRARY_PATH and then "restores" the environment with
``os.environ = org_env`` -- a plain-dict copy. From that moment the process
has two environments: the dict that Python code reads and writes, and the C
environment (``environ``/putenv) that every child started without an
explicit ``env`` inherits. A variable set afterwards never reaches such a
child, a variable removed afterwards is still inherited, and ORCA's prefixes
stay on the inherited PATH and LD_LIBRARY_PATH. Each OPI read reaches
``Runner.run``: ``Output.parse`` starts ``orca_2json``, ``Calculator`` with a
version check starts ``orca --version``.

One wrapper, at the one place every such call passes: ``Runner.run``.
:func:`install` wraps it once; :mod:`delfin` installs it when
``opi.execution.core`` is imported (:class:`_OpiRunnerHook`), so no call site
has to remember it and a new adapter is covered without a change.

Input: none. Output: after any ``Runner.run`` -- returned or raised --
``os.environ`` is the object it was before the call (the process's
``os._Environ``) and holds what OPI's dict holds (the environment as it was before the call, plus whatever the
call itself set); putenv/unsetenv bring the C environment to the same
content, which removes OPI's PATH/LD_LIBRARY_PATH prefixes there.
"""

from __future__ import annotations

import contextlib
import functools
import os
import sys
from typing import Iterator

#: The process environment as this module found it.
_PROCESS_ENVIRON = os.environ

_MODULE = "opi.execution.core"
_MARK = "_delfin_keeps_process_environ"


def _rebind(target) -> bool:
    """Make *target* ``os.environ`` again, holding what the current one holds.

    True when ``os.environ`` was another object. Keys the current object
    lacks are removed from *target*, keys it holds are set (through putenv
    and unsetenv when *target* is ``os._Environ``). Values that are not
    strings, which no environment can hold, are skipped.
    """
    current = os.environ
    if current is target:
        return False
    os.environ = target
    try:
        wanted = dict(current)
    except Exception:  # noqa: BLE001 - not a mapping: keep target as it is
        return True
    for key in [k for k in target if k not in wanted]:
        del target[key]
    for key, value in wanted.items():
        if isinstance(key, str) and isinstance(value, str) and target.get(key) != value:
            target[key] = value
    return True


def reconnect() -> bool:
    """Put ``os._Environ`` back behind ``os.environ``; True when it was rebound."""
    return _rebind(_PROCESS_ENVIRON)


@contextlib.contextmanager
def keeps_process_environ() -> Iterator[None]:
    """Run the block; afterwards ``os.environ`` is the object it was before.

    The object from before, not always ``os._Environ``: a caller (a test)
    that put a private mapping there gets that mapping back, and the
    process environment is not written from it.
    """
    before = os.environ
    try:
        yield
    finally:
        _rebind(before)


def _guarded(run):
    @functools.wraps(run)
    def run_keeping_environ(*args, **kwargs):
        with keeps_process_environ():
            return run(*args, **kwargs)

    setattr(run_keeping_environ, _MARK, True)
    return run_keeping_environ


def install(module=None) -> bool:
    """Wrap ``opi.execution.core.Runner.run``; True when it is wrapped.

    Idempotent. ``module`` is the loaded ``opi.execution.core`` (the import
    hook passes it); without it the one in ``sys.modules`` is used, and
    nothing is imported here. A module without ``Runner.run`` (another OPI
    layout) is left alone.
    """
    module = module if module is not None else sys.modules.get(_MODULE)
    runner = getattr(module, "Runner", None)
    run = getattr(runner, "run", None)
    if run is None:
        return False
    if not getattr(run, _MARK, False):
        runner.run = _guarded(run)
    return True


class _OpiRunnerHook:
    """Meta-path finder: wraps ``Runner.run`` as ``opi.execution.core`` loads.

    It finds nothing itself; for that one module it asks the finders after
    it and wraps the loader's ``exec_module``. Every other import passes
    through untouched.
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
                    install(module)

            spec.loader = _Loader()
            return spec
        return None


def install_hook() -> None:
    """Wrap now when OPI is already loaded, else when it is imported."""
    if install():
        return
    if not any(isinstance(f, _OpiRunnerHook) for f in sys.meta_path):
        sys.meta_path.insert(0, _OpiRunnerHook())
