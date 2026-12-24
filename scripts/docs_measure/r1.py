"""R1: a fresh user, given only the README, in a clean container.

The run needs a container runtime (a clean Debian image with network and no
ORCA). Where none is installed, :func:`runtime` says so and the metric is
reported as NOT MEASURED with that reason -- never estimated.

Acceptance reads files on disk, not the agent's words: each task names
``checks`` that :func:`check` evaluates inside the task's work directory
after the run.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

RUNTIMES = ("podman", "docker")

_SYMBOL_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def runtime() -> tuple[str, str]:
    """``(binary, "")`` for the first runtime found, or ``("", reason)``."""
    for name in RUNTIMES:
        path = shutil.which(name)
        if path:
            return path, ""
    return "", "no container runtime (" + ", ".join(RUNTIMES) + ") on this host"


def xyz_formula(path: Path) -> dict[str, int]:
    """Element counts of an XYZ file (with or without its two header lines)."""
    counts: dict[str, int] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 4 and re.fullmatch(r"[A-Z][a-z]?", parts[0]):
            try:
                [float(x) for x in parts[1:4]]
            except ValueError:
                continue
            counts[parts[0]] = counts.get(parts[0], 0) + 1
    return counts


def parse_formula(formula: str) -> dict[str, int]:
    return {el: int(n or 1) for el, n in _SYMBOL_RE.findall(formula)}


def check(workdir: Path, spec: dict) -> tuple[bool, str]:
    """One acceptance check of a task: ``xyz`` (glob + formula) or ``file`` (glob)."""
    hits = sorted(workdir.glob(spec["glob"]))
    if not hits:
        return False, f"no file matches {spec['glob']}"
    if spec["kind"] == "file":
        return True, str(hits[0].relative_to(workdir))
    if spec["kind"] == "xyz":
        want = parse_formula(spec["formula"])
        for h in hits:
            if xyz_formula(h) == want:
                return True, str(h.relative_to(workdir))
        return False, f"no XYZ with formula {spec['formula']}"
    return False, f"unknown check kind {spec['kind']}"
