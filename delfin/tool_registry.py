"""One place to find an external program, say where it was looked for,
and let a test hide it or stand one in.

Every program DELFIN starts -- a quantum-chemistry code, a cluster
command, a runtime such as node or git -- is located through
:func:`find_tool`. There are two scopes, and each caller names its own:

``"registry"``
    The ToolSpec order of :func:`delfin.qm_runtime.resolve_tool`: DELFIN's
    tool directories, the ``*_BINARY`` overrides, the interpreter's own bin
    directory, PATH, a locator command, system directories and cluster
    modules. For programs DELFIN installs or that live outside PATH.

``"path"``
    PATH only, the answer ``shutil.which`` gives. For programs that are
    found on PATH by nature (git, gh, sbatch, node), and for callers that
    have always asked PATH only. A caller in this scope that names a
    program the registry also knows sees a different binary whenever the
    two disagree; the scope makes that choice visible in the code instead
    of leaving it as an unmarked ``shutil.which``.

The ToolSpec table itself still lives in :mod:`delfin.qm_runtime`, beside
the qm_tools/csp_tools/mlp_tools roots it walks; this module is its
domain-neutral front door. Moving the table here is the follow-up step;
``qm_runtime``'s names stay importable either way.

The shadow is the one test seam for every lookup: a program hidden with
:func:`shadow` is "not found" in both scopes, a stand-in is the answer in
both scopes, whatever the host has installed. It is empty in production;
``tests/conftest.py``'s ``tool_shadow`` fixture is its only writer.
Sandbox primitives (bwrap, firejail, sandbox-exec) are deliberately not
asked through here: a seam that can replace them is a seam that can
replace the cage.
"""
from __future__ import annotations

import shutil
from typing import Optional

SCOPE_REGISTRY = "registry"
SCOPE_PATH = "path"
_SCOPES = (SCOPE_REGISTRY, SCOPE_PATH)

#: Test seam: tool name -> stand-in path, or ``None`` for "hidden".
_SHADOW: dict[str, Optional[str]] = {}


def _key(name: str) -> str:
    """The name a shadow entry is kept under: canonical when registered."""
    text = str(name or "").strip()
    if not text:
        return text
    from delfin.qm_runtime import canonical_tool_name

    return canonical_tool_name(text)


def shadow(name: str, stand_in: Optional[str] = None) -> None:
    """Hide *name* (``stand_in`` None) or answer it with *stand_in*."""
    _SHADOW[_key(name)] = None if stand_in is None else str(stand_in)


def unshadow(name: str) -> None:
    _SHADOW.pop(_key(name), None)


def shadowed(name: str) -> tuple[bool, Optional[str]]:
    """``(True, stand-in or None)`` when *name* is shadowed, else ``(False, None)``."""
    if not _SHADOW:
        return False, None
    key = _key(name)
    if key in _SHADOW:
        return True, _SHADOW[key]
    return False, None


def find_tool(name: str, *, scope: str = SCOPE_REGISTRY,
              path: Optional[str] = None) -> Optional[str]:
    """The executable for *name* in *scope*, or ``None``.

    ``path`` replaces PATH for the ``"path"`` scope, as in ``shutil.which``.
    """
    if scope not in _SCOPES:
        raise ValueError(f"unknown tool scope {scope!r}; one of {_SCOPES}")
    hit, stand_in = shadowed(name)
    if hit:
        return stand_in
    if scope == SCOPE_PATH:
        # Without a ``path`` the call is the bare one-argument form, so a
        # one-argument stand-in for ``shutil.which`` keeps working.
        if path is None:
            return shutil.which(name)
        return shutil.which(name, path=path)
    from delfin.qm_runtime import find_tool_executable

    return find_tool_executable(name)


def where_tool_is_looked_for(name: str, *, scope: str = SCOPE_REGISTRY) -> list[str]:
    """The places :func:`find_tool` tries for *name*, in order; nothing is probed."""
    if scope not in _SCOPES:
        raise ValueError(f"unknown tool scope {scope!r}; one of {_SCOPES}")
    if scope == SCOPE_PATH:
        return ["PATH"]
    from delfin.qm_runtime import where_tool_is_looked_for as _places

    return _places(name)


def tool_not_found_message(name: str, *, scope: str = SCOPE_REGISTRY) -> str:
    """``"<name> not found ..."`` naming the places that were searched."""
    places = where_tool_is_looked_for(name, scope=scope)
    if places == ["PATH"]:
        return f"{name} not found on PATH"
    return f"{name} not found; looked in: " + ", ".join(places)
