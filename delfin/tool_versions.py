"""Which version of a program an install is, and which install meets a need.

A host can hold several installs of one program -- ORCA 6.1.1 at
/opt/orca and ORCA 7.0 beside it -- and a calculation may need a given
version. This module lists the installs of a program, reads each one's
version from the binary, and picks the first that meets a requirement
such as ``"orca>=7"``. :func:`delfin.tool_registry.find_tool` is the door;
a plain ``find_tool("orca")`` never comes here and answers as before.

Candidates, in this order, nothing else (no filesystem-wide search):

1. every install the registry walk finds
   (:func:`delfin.qm_runtime.discover_tool_installations`), in its order,
   so a requirement the ordinary answer meets is answered by it;
2. for ORCA, the settings' ``runtime.orca_base`` (top level, local, slurm),
   then the unpacked ``orca_*`` directories under ~/software and ~ that
   :func:`delfin.qm_runtime.find_orca_dir` also looks in;
3. the settings' ``runtime.tool_roots``, a list of directories;
4. ``$DELFIN_TOOL_ROOTS``, directories separated by ``os.pathsep``.

A root is a directory that holds the program itself (``/opt/orca_7_0_0``)
or in its ``bin``. A test's shadow (:mod:`delfin.tool_registry`) replaces
the whole list.

Reading a version runs the program once, as the reader for that program
says, in a fresh empty directory with stdin closed and a timeout, and the
directory is removed afterwards. Only programs with a reader are run:
ORCA so far. The answer is kept per (realpath, size, mtime), so a
reinstall is read again. Output that does not parse is an unknown
version, which meets no requirement; nothing is ever assumed from a
directory name. A timeout or a failed start is not kept, so a loaded
host is asked again next time.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional, Sequence, Union

Version = tuple[int, ...]
VersionLike = Union[Version, int, str, None]

#: Seconds one version read may take. ORCA 6.1.1 answers in 0.02 s.
READ_TIMEOUT = 15.0
#: Characters of output kept for parsing (ORCA's banner is about 13 kB).
_OUTPUT_LIMIT = 200_000
TOOL_ROOTS_ENV = "DELFIN_TOOL_ROOTS"

_SPEC = re.compile(r"^\s*([^<>=!\s]+)\s*(>=|<=|==|>|<|=)\s*([0-9]+(?:\.[0-9]+)*)\s*$")


# --- versions and requirements -----------------------------------------------

def as_version(value: VersionLike) -> Optional[Version]:
    """``(7,)`` from ``7``, ``"7"``, ``"7.0"`` or ``(7, 0)``; ``None`` from ``None``."""
    if value is None:
        return None
    if isinstance(value, int):
        return (value,)
    if isinstance(value, str):
        if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", value.strip()):
            raise ValueError(f"not a version: {value!r}")
        return tuple(int(p) for p in value.strip().split("."))
    parts = tuple(int(p) for p in value)
    if not parts:
        raise ValueError("an empty version")
    return parts


def version_text(version: Optional[Version]) -> str:
    return ".".join(str(p) for p in version) if version else "unknown"


@dataclass(frozen=True)
class Requirement:
    """A version condition: ``op`` one of ``>= <= == > <`` and a version."""

    op: str
    version: Version

    def met_by(self, version: Optional[Version]) -> bool:
        """``False`` for an unknown version: a requirement is never assumed met."""
        if version is None:
            return False
        if self.op == "==":
            return tuple(version[:len(self.version)]) == self.version
        width = max(len(version), len(self.version))
        have = tuple(version) + (0,) * (width - len(version))
        want = self.version + (0,) * (width - len(self.version))
        return {">=": have >= want, "<=": have <= want,
                ">": have > want, "<": have < want}[self.op]

    def __str__(self) -> str:
        return f"{self.op}{version_text(self.version)}"


def split_requirement(name: str, min_version: VersionLike = None
                      ) -> tuple[str, Optional[Requirement]]:
    """``("orca", >=7)`` from ``"orca>=7"`` or from ``"orca", min_version=7``.

    A name without a condition and no ``min_version`` gives ``(name, None)``.
    Both at once is refused: one call states one requirement.
    """
    text = str(name or "")
    requirement = None
    if any(ch in text for ch in "<>="):
        match = _SPEC.match(text)
        if not match:
            raise ValueError(f"not a tool requirement: {text!r} (e.g. 'orca>=7')")
        text, op, ver = match.group(1), match.group(2), match.group(3)
        requirement = Requirement("==" if op == "=" else op, as_version(ver))
    if min_version is not None:
        if requirement is not None:
            raise ValueError("give the version in the name or as min_version, not both")
        requirement = Requirement(">=", as_version(min_version))
    return text, requirement


# --- reading the version from the binary -------------------------------------

def _parse_orca(output: str) -> Optional[Version]:
    """ORCA's banner line ``Program Version 6.1.1  -  RELEASE   -``.

    Also an output that is nothing but a version (``7.0.0``, ``ORCA 7.0.0``,
    ``version 7.0.0``), should a later ORCA answer ``--version`` itself. The
    banner also says ``built with support for libXC version: 7.0.0``; that
    is the library's version, and neither pattern reads it.
    """
    match = re.search(r"^[ \t]*Program Version[ \t]+([0-9]+(?:\.[0-9]+)+)\b", output, re.M)
    if not match:
        match = re.fullmatch(r"\s*(?:ORCA\s+)?(?:version\s+)?([0-9]+(?:\.[0-9]+)+)\s*",
                             output, re.I)
    return as_version(match.group(1)) if match else None


def _is_orca_install(path: str) -> bool:
    from delfin.qm_runtime import is_orca_dir

    return is_orca_dir(Path(path).parent)


@dataclass(frozen=True)
class _Reader:
    args: tuple[str, ...]
    parse: Callable[[str], Optional[Version]]
    # Run the program only when this holds: /usr/bin/orca is a screen
    # reader on many desktops, and it is not to be started.
    runnable: Callable[[str], bool] = lambda path: True


#: How each program says its version. ORCA (6.0.1 and 6.1.1 measured)
#: takes ``--version`` as the name of an input file: it prints its banner,
#: ``Program Version 6.1.1``, and stops with "Cannot open input file:
#: --version" (exit 2) -- in an empty directory that file cannot exist.
_READERS: dict[str, _Reader] = {
    "orca": _Reader(("--version",), _parse_orca, _is_orca_install),
}

#: (realpath, size, mtime_ns) -> version read (``None`` when it did not parse).
_VERSIONS: dict[tuple[str, int, int], Optional[Version]] = {}


def _file_key(path: str) -> Optional[tuple[str, int, int]]:
    try:
        real = os.path.realpath(path)
        st = os.stat(real)
    except OSError:
        return None
    return real, st.st_size, st.st_mtime_ns


def _run_for_output(argv: Sequence[str]) -> Optional[str]:
    """stdout+stderr of *argv* in a fresh empty directory, or ``None``.

    stdin is closed and the run is bounded by :data:`READ_TIMEOUT`; the
    directory and anything the program left in it are removed.
    """
    work = tempfile.mkdtemp(prefix="delfin-tool-version-")
    try:
        done = subprocess.run(list(argv), cwd=work, stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=READ_TIMEOUT, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return done.stdout[:_OUTPUT_LIMIT].decode("utf-8", errors="replace")


def read_version(path: str, tool: str) -> Optional[Version]:
    """The version of the *tool* install at *path*, or ``None`` when unknown."""
    from delfin.qm_runtime import canonical_tool_name

    reader = _READERS.get(canonical_tool_name(tool))
    key = _file_key(path)
    if reader is None or key is None:
        return None
    if key in _VERSIONS:
        return _VERSIONS[key]
    if not reader.runnable(key[0]):
        return None
    output = _run_for_output([key[0], *reader.args])
    if output is None:
        return None  # not kept: a timeout on a loaded host is asked again
    version = reader.parse(output)
    _VERSIONS[key] = version
    return version


def clear_version_cache() -> None:
    _VERSIONS.clear()


# --- the installs of one program ---------------------------------------------

@dataclass(frozen=True)
class ToolInstall:
    """One install: its realpath, where it was found, and its version."""

    path: str
    source: str
    version: Optional[Version]

    def describe(self) -> str:
        return f"{self.path} ({version_text(self.version)}, {self.source})"


def _split_roots(value) -> list[str]:
    if not value:
        return []
    if isinstance(value, str):
        return [p for p in value.split(os.pathsep) if p.strip()]
    if isinstance(value, (list, tuple)):
        return [str(p) for p in value if str(p).strip()]
    return []


def extra_roots(tool: str) -> list[tuple[str, str]]:
    """``(directory, source)`` for the roots named beyond the registry walk."""
    from delfin.qm_runtime import (canonical_tool_name, runtime_settings,
                                   settings_orca_bases, unpacked_orca_dirs)

    roots: list[tuple[str, str]] = []
    if canonical_tool_name(tool) == "orca":
        roots += [(base, "settings:runtime.orca_base") for base in settings_orca_bases()]
        roots += [(str(d), "unpacked") for d in unpacked_orca_dirs()]
    roots += [(r, "settings:runtime.tool_roots")
              for r in _split_roots(runtime_settings().get("tool_roots"))]
    roots += [(r, "env:" + TOOL_ROOTS_ENV)
              for r in _split_roots(os.environ.get(TOOL_ROOTS_ENV))]
    return roots


def extra_root_places(tool: str) -> list[str]:
    """The extra roots as :func:`where_tool_is_looked_for` names them."""
    from delfin.qm_runtime import canonical_tool_name

    places = []
    if canonical_tool_name(tool) == "orca":
        places += ["settings runtime.orca_base", "~/software/orca_*", "~/orca_*"]
    places += ["settings runtime.tool_roots", "$" + TOOL_ROOTS_ENV]
    return places


def _root_candidates(root: str, targets: Sequence[str]) -> list[str]:
    base = Path(root).expanduser()
    if base.is_file():
        return [str(base)]
    return [str(d / t) for d in (base, base / "bin") for t in targets]


def tool_installs(name: str) -> list[ToolInstall]:
    """Every install of *name* in the order above, each with its version."""
    from delfin import qm_runtime
    from delfin.tool_registry import shadowed

    tool = qm_runtime.canonical_tool_name(name)
    hit, stand_in = shadowed(tool)
    if hit:
        if stand_in is None:
            return []
        return [ToolInstall(stand_in, "stand-in", read_version(stand_in, tool))]

    spec = qm_runtime._SPEC_BY_CANONICAL.get(tool, qm_runtime._generic_tool_spec(tool))
    targets = spec.which_targets or (spec.name,)
    found: list[tuple[str, str]] = [(r.path, r.source)
                                    for r in qm_runtime.discover_tool_installations(tool)]
    for root, source in extra_roots(tool):
        for candidate in _root_candidates(root, targets):
            valid = qm_runtime._validate_candidate(candidate)
            if valid:
                found.append((valid, source))
    installs: list[ToolInstall] = []
    seen: set[str] = set()
    for path, source in found:
        if path in seen:
            continue
        seen.add(path)
        installs.append(ToolInstall(path, source, read_version(path, tool)))
    return installs


def find_install(name: str, requirement: Requirement) -> Optional[ToolInstall]:
    """The first install of *name* whose known version meets *requirement*."""
    for install in tool_installs(name):
        if requirement.met_by(install.version):
            return install
    return None


def not_met_message(name: str, requirement: Requirement, places: Sequence[str]) -> str:
    """``"orca>=7 not found; found: ...; looked in: ..."``."""
    from delfin.qm_runtime import canonical_tool_name

    installs = tool_installs(name)
    head = f"{name}{requirement} not found"
    if installs:
        head += "; found: " + "; ".join(i.describe() for i in installs)
    else:
        head += "; no install of any version"
    if canonical_tool_name(name) not in _READERS:
        head += f" (DELFIN cannot read a {name} version: none meets a requirement)"
    return head + "; looked in: " + ", ".join(places)
