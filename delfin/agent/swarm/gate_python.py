"""The interpreter a run's tests run on: one choice, made where the run starts.

The gate used to run every repository's tests on ONE interpreter, the gate's
own. That is right for DELFIN and wrong for a repository a wave lands into it:
the private SQC repository's tests import pyarrow and torch from its own
environment, and on DELFIN's interpreter they die at collection. Measured
2026-12-11 on that repository: pytest exited 4, and the gate reported
``notred: pytest exited 4`` and ``fails only once merged with current main`` --
findings about the interpreter, laid at the branch's door, while the tests were
green in the right environment (18 and 59 passed).

So the interpreter belongs to the RUN. It is chosen once, where the run is
started (:func:`delfin.agent.swarm.mcp_server.h_start` records it as
``state["test_python"]``), and read here by every path that runs that run's
tests. A run that names none keeps the gate's own interpreter
(:data:`delfin.agent.swarm.land.PYCI`), so a DELFIN run behaves exactly as it
did before this module existed.

An interpreter that is not there, or that cannot import pytest, is NEVER
swapped for another one: :func:`refusal` names it, and every caller reports the
measurement as NOT MADE rather than as a branch that failed.
"""
from __future__ import annotations

import os
from delfin.tool_registry import find_tool
import subprocess


class InterpreterUnavailable(RuntimeError):
    """The run names an interpreter its tests cannot be run on."""


def for_run(run: str = "", wt=None) -> str:
    """The interpreter ``run``'s tests run on: the run's own, else the gate's.

    With a worktree ``wt`` the fallback is the per-repository answer
    (``land.test_python``: the operator's mapping, else ``land.PYCI``), so the
    interpreter a gate path checks is the one its run site then runs
    (``recorded(run) or test_python(wt, run)``). Without ``wt`` it is
    ``land.PYCI``.

    The default is READ FROM ``land`` at call time rather than bound here, so a
    caller that replaces ``land.PYCI`` or ``land.test_python`` still decides
    it -- every lander test does exactly that, and a module-level copy would
    have made those patches silently ineffective. A mapping that cannot be
    resolved raises ``branch_cage.CageUnavailable`` as ``land.test_python``
    does; the caller's "the tests were not run" channel takes it.

    ``run`` empty (a caller that names no run: a unit test, a replay) has no
    recorded choice and gets the default, which is today's behaviour.
    """
    own = _field(run, "test_python")
    if own or wt is None:
        return own or _default("PYCI")
    from . import land
    # Resolved with its cage, as at every run site: a cage setting that cannot
    # be resolved refuses here exactly as it would where the tests run.
    python, _cage = land.test_python(wt, run), land.test_cage(wt, run)
    return str(python)


def opi_for_run(run: str = "") -> str:
    """The interpreter a run's ``test_opi_*.py`` run on (OPI installed).

    That job is the one CI runs on py3.12 with OPI, and ``DELFIN_OPI_REQUIRED=1``
    turns a missing-OPI skip into a failure. A run that names no OPI
    interpreter keeps the gate's own, as before.
    """
    return _field(run, "opi_python") or _default("PYOPI")


def refusal(python: str) -> str:
    """Why ``python`` cannot run a repository's pytest suite, or "".

    Asked of THAT interpreter, in one short subprocess: ``import pytest`` must
    succeed. A value with a path separator must first exist and be executable,
    so "there is no such interpreter" is told apart from "it has no pytest".

    A probe that cannot be made is a refusal too, never a pass: telling those
    apart is what stops a broken interpreter from reading as a failing branch
    (the 2026-12-11 defect this module exists for).
    """
    if not python:
        return "the run names no test interpreter"
    if os.sep in python or (os.altsep and os.altsep in python):
        if not (os.path.isfile(python) and os.access(python, os.X_OK)):
            return f"the run's test interpreter {python} is not an executable file"
    elif find_tool(python, scope="path") is None:
        return f"the run's test interpreter {python} is not on PATH"
    try:
        done = subprocess.run([python, "-c", "import pytest"],
                              capture_output=True, text=True, timeout=300)
    except (OSError, subprocess.SubprocessError) as exc:
        return (f"the run's test interpreter {python} cannot be asked whether it "
                f"has pytest ({type(exc).__name__})")
    if done.returncode != 0:
        lines = (done.stderr or done.stdout or "").strip().splitlines()
        return (f"the run's test interpreter {python} cannot import pytest"
                + (f" ({lines[-1][:160]})" if lines else ""))
    return ""


def resolved(run: str = "", wt=None) -> tuple[str, str]:
    """``(interpreter, "")`` this run's tests may run on, or ``("", why)``.

    The one call a gate path makes: the choice comes from the run
    (:func:`for_run`), and an interpreter that is missing or cannot import
    pytest comes back with its sentence instead of being swapped for another.
    """
    python = for_run(run, wt)
    return python, refusal(python)


def recorded(run: str = "") -> str:
    """The interpreter ``run`` itself recorded, or ``""`` for none.

    The run sites compose it with the per-repository mapping
    (``recorded(run) or land.test_python(wt, run)``), which is exactly what
    :func:`for_run` answers with a worktree -- so the interpreter a path runs
    is the one :func:`resolved` checked.
    """
    return _field(run, "test_python")


def require(run: str = "", wt=None) -> str:
    """``for_run(run, wt)``, or raise :class:`InterpreterUnavailable` naming it.

    For callers whose NOT MEASURED channel is an exception (``landcheck.run``
    already reports any exception from the duty as "no verdict: ... -- NOT
    measured"): raising puts the interpreter's name in that sentence without a
    branch of its own.
    """
    python = for_run(run, wt)
    why = refusal(python)
    if why:
        raise InterpreterUnavailable(why)
    return python


def _default(name: str) -> str:
    """``land``'s configured interpreter for a run that records none."""
    from . import land
    return str(getattr(land, name))


def _field(run: str, key: str) -> str:
    """The choice ``run`` recorded for ``key``, or "" when it recorded none.

    ``wave.load_state`` answers ``{"agents": {}}`` for a state that is missing
    or unreadable, so an unreadable state reads as "no choice recorded" and
    takes the default. The land paths that reach here read the same state
    before they call this and refuse a run they cannot read, so no landing
    rests on that answer alone.
    """
    if not run:
        return ""
    from . import wave
    return str((wave.load_state(run) or {}).get(key) or "")
