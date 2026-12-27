"""The tool directories a swarm member's PATH starts with.

A member's caged command may read the prefixes its agent process's PATH
names and nothing else of the home directory (``api_client._caged_read_paths``:
a ``bin`` entry grants its parent prefix; the home and its ancestors are
never granted, credential paths are hidden on top). So a toolchain reaches
a member's commands the way every user toolchain reaches them: by being on
the PATH the member starts with -- not by a bind of its own.

Measured over every swarm run to 2026-12-27 (``swarm wave friction``): 24,213
refusals ``outside_ws <home>/.bun/bin`` -- members working on ``tui/``
(TypeScript, built and tested with Bun) looked for ``bun`` in Bun's own
install place, the bash gate refused each look, and the member looked again.
The PATH the tick handed them named neither that place nor the operator's
toolchain environment.

What goes first on the member's PATH, existing directories only:

* the operator's toolchain directory (``benchmark_runner.toolchain_bin``:
  ``$DELFIN_TOOLCHAIN_BIN``, else ``~/micromamba/envs/delfin-toolchains/bin``
  -- node, npm, cargo, go; bun when it is installed there);
* Bun's own install place, ``~/.bun/bin``, when a ``bun`` is in it. Its
  prefix ``~/.bun`` holds Bun's package cache and no credential (Bun's
  registry settings live in ``~/.bunfig.toml`` and ``~/.npmrc``, outside it).

Never a directory under ``~/.delfin`` (the window's own pinned Bun lives
there, in ``~/.delfin/tools``): every member's cage hides ``~/.delfin``, and
naming it on the PATH would only advertise a path the member cannot read.
"""
from __future__ import annotations

import os
from pathlib import Path


def _bun_home_bin() -> Path:
    return Path.home() / ".bun" / "bin"


def tool_dirs() -> list[str]:
    """The directories :func:`member_path` puts first, in that order."""
    from ..benchmark_runner import toolchain_bin
    out: list[str] = []
    tc = toolchain_bin()
    if tc is not None:
        out.append(str(tc))
    bun = _bun_home_bin()
    if (bun / "bun").is_file() and os.access(bun / "bun", os.X_OK):
        out.append(str(bun))
    hidden = str(Path.home() / ".delfin")
    return [d for d in out
            if not (os.path.realpath(d) + os.sep).startswith(
                os.path.realpath(hidden) + os.sep)]


def member_path(path: str | None) -> str:
    """``path`` (the tick's PATH) with :func:`tool_dirs` first, each entry
    once."""
    rest = [p for p in str(path or "").split(os.pathsep) if p]
    return os.pathsep.join(dict.fromkeys(tool_dirs() + rest))
