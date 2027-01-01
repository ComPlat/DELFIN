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
    """Element counts shared by every frame of an XYZ file.

    Frames are read by the framework's one XYZ frame parser
    (:func:`delfin.common.weddell_judge.xyz_frames`): a text starting with
    an atom count is read block by block, a text of bare atom rows is one
    frame. A trajectory of the same molecule therefore keeps that
    molecule's formula instead of summing to k times it, and a final frame
    cut off by a killed job is not counted. Returns {} when the frames
    hold different molecules or the file has no atoms: such a file has no
    single formula.
    """
    # Deferred like every other delfin import in scripts/docs_measure
    # (keys.py, llm.py): a measurement script must keep working in a
    # subprocess whose tree has no delfin package -- the keys verb builds
    # one and runs the CLI there.
    from delfin.common.weddell_judge import xyz_frames
    frames = xyz_frames(path.read_text(encoding="utf-8", errors="replace"))
    if not frames:
        return {}

    def counts(rows: list[str]) -> dict[str, int]:
        symbols = [row.split()[0] for row in rows]
        return {s: symbols.count(s) for s in sorted(set(symbols))}

    first = counts(frames[0][1])
    if any(counts(rows) != first for _, rows in frames[1:]):
        return {}
    return first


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
