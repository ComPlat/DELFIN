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

A version can be asked for: ``find_tool("orca", min_version=7)`` or
``find_tool("orca>=7")`` answers the first install whose version, read
from the binary, meets it (:mod:`delfin.tool_versions`: the installs the
registry walk finds, then ``runtime.orca_base`` and the unpacked
``orca_*`` directories under ~/software and ~, ``runtime.tool_roots`` and
``$DELFIN_TOOL_ROOTS``). Without a version nothing of that runs and
the answer is the one above. :func:`tool_installs` lists every install
with its version.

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


def _versioned(name: str, scope: str, min_version):
    """``(tool, requirement)``; the requirement is ``None`` for a plain name."""
    if min_version is None and not any(ch in str(name or "") for ch in "<>="):
        return name, None
    from delfin.tool_versions import split_requirement

    tool, requirement = split_requirement(name, min_version)
    if scope != SCOPE_REGISTRY:
        raise ValueError("a version requirement is asked in the registry scope only")
    return tool, requirement


def find_tool(name: str, *, scope: str = SCOPE_REGISTRY,
              path: Optional[str] = None, min_version=None) -> Optional[str]:
    """The executable for *name* in *scope*, or ``None``.

    ``path`` replaces PATH for the ``"path"`` scope, as in ``shutil.which``.
    ``min_version`` (``7``, ``"7.0"``, ``(7, 0)``) or a requirement in the
    name (``"orca>=7"``, ``"orca==6.1"``, ``"orca<7"``) asks for the first
    install whose version meets it; an install whose version cannot be
    read never does.
    """
    if scope not in _SCOPES:
        raise ValueError(f"unknown tool scope {scope!r}; one of {_SCOPES}")
    name, requirement = _versioned(name, scope, min_version)
    if requirement is not None:
        from delfin.tool_versions import find_install

        install = find_install(name, requirement)
        return install.path if install else None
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


def where_tool_is_looked_for(name: str, *, scope: str = SCOPE_REGISTRY,
                             min_version=None) -> list[str]:
    """The places :func:`find_tool` tries for *name*, in order; nothing is probed.

    With a version requirement the extra roots a versioned lookup also
    reads are named after the registry's places.
    """
    if scope not in _SCOPES:
        raise ValueError(f"unknown tool scope {scope!r}; one of {_SCOPES}")
    name, requirement = _versioned(name, scope, min_version)
    if scope == SCOPE_PATH:
        return ["PATH"]
    from delfin.qm_runtime import where_tool_is_looked_for as _places

    places = _places(name)
    if requirement is not None:
        from delfin.tool_versions import extra_root_places

        places += extra_root_places(name)
    return places


def tool_installs(name: str):
    """Every install of *name* with its version (:class:`tool_versions.ToolInstall`)."""
    from delfin.tool_versions import tool_installs as _installs

    return _installs(name)


def tool_not_found_message(name: str, *, scope: str = SCOPE_REGISTRY,
                           min_version=None) -> str:
    """``"<name> not found ..."`` naming the places that were searched.

    With a version requirement it also names every install found and its
    version: ``"orca>=7 not found; found: /opt/orca_6_1_1/orca (6.1.1,
    PATH); looked in: ..."``.
    """
    places = where_tool_is_looked_for(name, scope=scope, min_version=min_version)
    tool, requirement = _versioned(name, scope, min_version)
    if requirement is not None:
        from delfin.tool_versions import not_met_message

        return not_met_message(tool, requirement, places)
    if places == ["PATH"]:
        return f"{name} not found on PATH"
    return f"{name} not found; looked in: " + ", ".join(places)
