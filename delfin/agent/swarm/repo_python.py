"""Which interpreter a repository's tests run on by SHIPPED DEFAULT.

Input: a repository path (or its name) and, optionally, the settings and the
environment to read. Output: the interpreter the repository's tests run on on
THIS host, or ``""`` when nothing resolves -- the caller then keeps its own
fallback.

Why a module of its own. ``agent.swarm.test_python_by_repo`` (land_routes)
maps an ABSOLUTE repository path to an interpreter, so it ships empty: a
default written as a path is one host's home directory committed as another
person's configuration. But the repositories DELFIN lands and probes are known
by NAME -- the checkout's directory name -- and the environment each one runs
in is known by its NAME too (``sqc``, ``delfin-ci``). So the shipped table
(:data:`DEFAULT_ENV_BY_REPO`) names an ENVIRONMENT, never a path, and the path
is resolved here from this host's own conda/mamba layout, in this order:

1. the ACTIVE environment, when ``CONDA_PREFIX``'s last component is the name
   asked for (an operator who has the environment switched on needs no layout
   variable at all);
2. every directory on ``CONDA_ENVS_PATH`` (``os.pathsep``-separated), as
   ``<dir>/<env>``;
3. ``MAMBA_ROOT_PREFIX/envs/<env>`` (what a micromamba install sets);
4. the active prefix's own ``envs`` directory (the active prefix is then a
   base install, and its environments live below it), and -- when the active
   prefix sits inside a directory called ``envs`` -- that directory, where
   every sibling environment of the active one lives (the layout of a running
   micromamba/conda environment with the root variables unset).

A candidate directory must hold an EXECUTABLE ``bin/python`` -- a half-installed environment whose interpreter is present
but not runnable is not a path to hand out: it falls through to the next
candidate and finally to ``""``, which keeps the caller's fallback. A missing
environment therefore costs nothing, and an environment installed tomorrow is
picked up with no setting written -- which is the point of shipping the entry.

Configurable without host paths. ``agent.swarm.test_python_env_by_repo``
(``{repository name: environment name}``, read by the caller from the same
``land._S``) overrides one name of the shipped table: a different environment
for a repository, or ``""`` to switch a shipped entry off for a host where the
name is wrong. Keys and values are matched case-insensitively by repository
NAME, never by path; a configured value that is not a plain environment name
(one holding a path separator, or a non-string) raises -- a misconfiguration
falls through to a guessed interpreter silently, so it refuses instead.

No prior art fits: :mod:`delfin.mlp_tools.guided_setup` builds environment
PREFIXES for the orca-mlips INSTALLER (from its conda-config dict, to plan
``micromamba create``), and :func:`delfin.qm_health._micromamba_present` finds
the PACKAGE MANAGER, not an environment. Neither answers "which interpreter
does this repository's tests run on", and neither reads a repository name.
"""
from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Any, Mapping, Optional

#: The shipped default: repository checkout NAME -> conda/mamba environment
#: NAME. No paths: a path here would be one host's configuration committed as
#: everybody else's. Keys are matched with ``str.casefold()`` of the checkout
#: directory's name; a repository named by neither entry is answered ``""``.
DEFAULT_ENV_BY_REPO = {
    "sqc": "sqc",            # the project's tests import its own environment
    "delfin": "delfin-ci",   # DELFIN's CI/test environment by that name
}

#: The setting that overrides :data:`DEFAULT_ENV_BY_REPO` per repository
#: (operator territory, like ``test_python_by_repo``).
ENV_BY_REPO_KEY = "test_python_env_by_repo"

#: A conda/mamba environment directory name: plain, no path, no dot-prefix.
_NAME_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]*$")


def env_name_for(repo_name: str, settings: Optional[Mapping] = None) -> str:
    """The environment name the repository called *repo_name* runs on, or "".

    The configured entry (:data:`ENV_BY_REPO_KEY`) wins per name; ``""`` as a
    configured value switches the shipped entry OFF for this host. Keys and
    values are looked up case-insensitively; a repository named by neither the
    configuration nor :data:`DEFAULT_ENV_BY_REPO` is ``""``.

    Raises ``ValueError`` for a setting that is not a mapping, or for a
    configured value that is not a plain environment name (a non-string, or
    one holding a path separator): a default that silently ignored a
    misconfiguration would keep running a repository on the wrong interpreter.
    """
    table = dict(DEFAULT_ENV_BY_REPO)
    configured = (settings or {}).get(ENV_BY_REPO_KEY)
    if configured is not None:
        if not isinstance(configured, Mapping):
            raise ValueError(f"agent.swarm.{ENV_BY_REPO_KEY} is not a mapping")
        for key, value in configured.items():
            if not isinstance(value, str):
                raise ValueError(f"the environment named for {key!r} in "
                                 f"agent.swarm.{ENV_BY_REPO_KEY} is not a string")
            table[str(key).casefold()] = value
    name = table.get(str(repo_name).casefold(), "")
    if name and not _NAME_OK.fullmatch(name):
        raise ValueError(f"agent.swarm.{ENV_BY_REPO_KEY} names {name!r} for "
                         f"{repo_name!r}: an environment name holds no path "
                         "separator and no leading dot")
    return name


def env_prefixes(name: str, environ: Optional[Mapping[str, str]] = None) -> list:
    """The directories on this host that environment *name* could live in.

    In the order stated in the module docstring; nothing is checked here --
    :func:`interpreter` is what decides which candidate holds a runnable
    interpreter. A layout variable that is unset simply contributes nothing.
    """
    env = os.environ if environ is None else environ
    out: list[Path] = []

    def add(prefix: str) -> None:
        if prefix:
            p = Path(str(prefix)).expanduser() / name
            if p not in out:
                out.append(p)

    active = str(env.get("CONDA_PREFIX") or "")
    if active and Path(active).name.casefold() == name.casefold():
        out.append(Path(active).expanduser())
    for root in str(env.get("CONDA_ENVS_PATH") or "").split(os.pathsep):
        add(root)
    add(str(env.get("MAMBA_ROOT_PREFIX") or "") and
        str(Path(str(env["MAMBA_ROOT_PREFIX"])).expanduser() / "envs"))
    if active:
        p = Path(active).expanduser()
        add(str(p / "envs"))               # active is a base install
        if p.parent.name.casefold() == "envs":
            add(str(p.parent))             # active is one env: siblings beside
    return out


def interpreter(prefix: Any) -> str:
    """The runnable interpreter under environment prefix *prefix*, or "".

    Only ``bin/python``: conda and mamba environments always carry that name,
    and accepting ``python3`` too would resolve a plain venv (which has only
    ``python3``) as if it were a configured environment. A candidate must be a
    file AND carry an execute bit -- a half-installed environment leaves the
    name in place without a program behind it, and handing that path to a
    caller turns its clean fallback into a launch failure.
    """
    cand = Path(str(prefix)) / "bin" / "python"
    try:
        if cand.is_file() and os.access(str(cand), os.X_OK):
            return str(cand)
    except OSError:
        pass
    return ""


def python_for_env(name: str, environ: Optional[Mapping[str, str]] = None) -> str:
    """The interpreter of environment *name* on this host, or ``""``.

    Empty when the name is empty or no candidate holds a runnable interpreter;
    the caller falls back rather than being handed a path that is not there.
    """
    if not name:
        return ""
    for prefix in env_prefixes(name, environ):
        found = interpreter(prefix)
        if found:
            return found
    return ""


def python_for_repo(repo_path: Any, *, settings: Optional[Mapping] = None,
                    environ: Optional[Mapping[str, str]] = None) -> str:
    """The interpreter for the repository at *repo_path*, or ``""``.

    The repository is named by its checkout directory (:attr:`Path.name`);
    the environment name comes from :func:`env_name_for` (configuration over
    the shipped table) and the path from :func:`python_for_env`. A repository
    no entry names, or one whose environment is not installed here, is "" --
    the caller's fallback unchanged.
    """
    try:
        repo = Path(str(repo_path)).expanduser()
    except (OSError, ValueError):
        return ""
    name = env_name_for(repo.name, settings)
    return python_for_env(name, environ) if name else ""
