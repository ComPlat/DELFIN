"""Whether a wave verb may act on the run it names: one rule, both doors.

The CLI (``delfin-agent swarm wave ...``) and the MCP tools (``wave_status``,
``wave_add_tasks``, ...) reach the same ``mcp_server.h_*`` handlers, and the
CLI's boundary (``cli_swarm_guard``) asks the same two questions before a
handler takes the run's state lock. Both ask them HERE, so the two doors
cannot answer one misuse differently.

Kept out of ``wave.py``, which sits at its size ceiling; ``wave.run_dir``
and ``wave.land_closed`` stay the one source of the id grammar and of the
closed marker.
"""

from __future__ import annotations

from pathlib import Path

from . import wave

#: Files a run writes itself, or the operator's close marker. A run with any
#: of them was started; a closed run EXISTS (its verbs answer "closed").
STARTED_MARKS = ("state.json", "tasks.json", "zz-land.closed")


def require_started(run: str) -> Path:
    """The run's directory, or ``wave.WaveError`` when it was never started.

    ``wave.load_state`` reads a missing state as an empty run (right for a
    recovery path, wrong for a verb: ``wave status nosuchrun`` answered an
    empty run), and the state lock creates the directory. This reads
    existence with ``exists()`` only: no lock, nothing created. A malformed
    name raises ``run_dir``'s own grammar error.
    """
    d = wave.run_dir(run)
    if not any((d / name).exists() for name in STARTED_MARKS):
        raise wave.WaveError(
            f"no run {run!r} under {d}; `swarm wave runs` lists the runs "
            "that were started")
    return d


def refuse_add_to_closed(run: str) -> None:
    """``wave.WaveError`` when a person closed the run (``zz-land.closed``).

    Only a closed run refuses a new member: a run whose tasks are all final
    may still take a follow-up member (a fixer, a late lander).
    """
    if wave.land_closed(run):
        raise wave.WaveError(
            f"run {run!r} is closed (zz-land.closed): a person decided it "
            "ends, so `wave add` adds nothing to it")
