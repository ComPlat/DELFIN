"""One set of process-spawn hooks, shared by the suite's guards.

Input: checks registered by name (``tests/external_agent_guard.py``,
``tests/hermetic_install_guard.py``), each a callable taking a
:class:`Spawn`.

Output: while at least one check is registered, ``subprocess.Popen.
_execute_child`` (every ``subprocess`` and ``asyncio`` child),
``os.execv``/``os.execve``, ``os.posix_spawn``/``os.posix_spawnp`` and
``os.system`` run every registered check, in registration order, before
the real call. A check refuses by raising; the first refusal wins and the
child is not started. The last ``remove`` restores the originals.

Why one place: two guards that each replaced ``_execute_child`` stacked in
the order ``pytest_configure`` happened to install them, so the identity
each guard's own test pinned held for only one of them, and an uninstall
out of order would have put back the other guard's wrapper as the
"original". Here the patch exists once; a guard is a registered check.
"""

from __future__ import annotations

import os
import subprocess
from typing import Callable, NamedTuple


class Spawn(NamedTuple):
    via: str            # "popen", "execv", "execve", "posix_spawn", "posix_spawnp", "system"
    args: object        # argv list, or the command string (shell / os.system)
    executable: object  # Popen's executable=, else None
    cwd: object
    env: object
    shell: bool


_CHECKS: dict[str, Callable[[Spawn], None]] = {}
_ORIGINALS: dict = {}
_OS_KEYS = ("execv", "execve", "posix_spawn", "posix_spawnp", "system")


def _run(spawn: Spawn) -> None:
    for check in list(_CHECKS.values()):
        check(spawn)


def _execute_child(self, args, executable, *rest, **kw):
    # positional order (3.11-3.13): preexec_fn, close_fds, pass_fds, cwd,
    # env, startupinfo, creationflags, shell, ...
    cwd = rest[3] if len(rest) > 3 else kw.get("cwd")
    env = rest[4] if len(rest) > 4 else kw.get("env")
    shell = rest[7] if len(rest) > 7 else kw.get("shell", False)
    _run(Spawn("popen", args, executable, cwd, env, bool(shell)))
    return _ORIGINALS["_execute_child"](self, args, executable, *rest, **kw)


def _wrap_os(key):
    original = _ORIGINALS[key]

    if key == "system":
        def wrapper(command):
            _run(Spawn("system", os.fsdecode(command), None, None, None, True))
            return original(command)
    else:
        def wrapper(path, args, *rest, **kw):
            env = rest[0] if (key != "execv" and rest) else kw.get("env")
            argv = [path] + list(args or [])[1:]
            _run(Spawn(key, argv, None, None, env, False))
            return original(path, args, *rest, **kw)
    wrapper.__name__ = getattr(original, "__name__", key)
    wrapper.__qualname__ = wrapper.__name__
    return wrapper


def _install() -> None:
    if _ORIGINALS:
        return
    _ORIGINALS["_execute_child"] = subprocess.Popen._execute_child
    subprocess.Popen._execute_child = _execute_child
    for key in _OS_KEYS:
        if hasattr(os, key):
            _ORIGINALS[key] = getattr(os, key)
            setattr(os, key, _wrap_os(key))


def _uninstall() -> None:
    if not _ORIGINALS:
        return
    subprocess.Popen._execute_child = _ORIGINALS.pop("_execute_child")
    for key in _OS_KEYS:
        if key in _ORIGINALS:
            setattr(os, key, _ORIGINALS.pop(key))


def add(name: str, check: Callable[[Spawn], None]) -> None:
    """Register ``check`` under ``name`` (re-adding replaces it in place)."""
    _CHECKS[name] = check
    _install()


def remove(name: str) -> None:
    _CHECKS.pop(name, None)
    if not _CHECKS:
        _uninstall()


def checks() -> tuple:
    """Names of the checks in force, in the order they run."""
    return tuple(_CHECKS)


def is_hooked() -> bool:
    """Every spawn entry point is the shared hook."""
    return bool(_ORIGINALS) and subprocess.Popen._execute_child is _execute_child and all(
        getattr(os, k).__module__ == __name__ for k in _OS_KEYS if hasattr(os, k))
