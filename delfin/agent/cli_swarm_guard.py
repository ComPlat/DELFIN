"""The boundary checks of the ``delfin-agent swarm`` CLI (package r-w275).

Extracted from ``cli_swarm.py`` because that module sits at 1285 of its 1500
lines in ``tests/fixtures/module_size_budget.txt``: the ratchet says extract,
and this is the part that is a single concern -- what a swarm verb's ARGUMENTS
must look like before any verb handler is allowed to run, and how a refusal is
said.

Why the checks sit in front of the dispatch and not inside the handlers
(measured on the base, 2026-12-08 and re-measured 2026-12-23):

* ``wave.run_dir`` knows the id grammar but raises only after several verbs
  have taken the run's state lock -- and taking that lock CREATES the run
  directory. ``swarm wave priority ../evil 3`` left a directory named ``..``
  one level ABOVE the waves root; a well-formed name that names no run left a
  stray ``<run>/.state.lock`` behind. Refusing here touches no directory.
* ``wave.load_state`` reads a missing ``state.json`` as an empty run, which is
  right for a recovery path and wrong for a verb: ``wave status nosuchrun``
  and ``wave stop nosuchrun`` answered an empty run with exit 0, so a typo in
  a run name read as a run with nothing in it.
* the wave and weakness tails printed their ``{"error": ...}`` document on
  stdout only, so a caller piping the verb to a file saw an empty stderr and
  no reason, and a substring test on the first 40 characters called any answer
  whose JSON merely mentioned "error" a refusal.

There is deliberately ONE id rule here, applied once in front of the handler;
a per-verb copy of it was removed on the old branch for the reason its commit
message gives: a check behind the gate cannot answer, and two rules drift.

:func:`tests.test_every_swarm_verb_survives_misuse_at_the_cli_boundary` pins
:data:`ID` to ``swarm.wave._ID`` so the boundary and the library cannot
disagree.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys


#: What a run, member, task or weakness id may be -- the SAME grammar
#: ``swarm/wave.py`` applies in ``run_dir`` (pinned to it by a test), restated
#: here because the refusal must happen BEFORE the handler reaches that call.
ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$")

#: A PR number is an integer -- the rule ``rework._pr_number`` applies, asked
#: here so a non-integer never reaches the record reader.
PR = re.compile(r"^[0-9]+$")

#: Positional/option names that carry one of those ids, in both verb groups.
#: ``tid`` is ``wave land-check --tid``; a traversing one reached the run dir
#: as a worktree path segment.
ID_ARGS = ("run", "runs", "member", "tid", "id")


def refuse(why: str) -> int:
    """One ``ERROR:`` line on stderr, and exit 1.

    A person piping stdout to a file still sees what went wrong, and a script
    gets a non-zero exit. The channel and wording match what the handlers
    already answer for a bad input (``ERROR: <reason>`` on stderr); this was
    previously stdout-only or an empty success. The exit matches the
    ``land-test`` refusal that ``tests/test_a_bad_run_name_answers_error_and_not_a_traceback.py``
    pins, so the boundary refuses by the same contract the operator already
    reads.
    """
    print(f"ERROR: {why}", file=sys.stderr)
    return 1


def check_ids(args: argparse.Namespace) -> int | None:
    """Refuse an id or PR number that is not one, before any verb runs.

    Returns the refusal's exit code with the reason on stderr, or ``None``
    when every id-shaped argument is a shape this CLI may hand on.
    """
    for name in ID_ARGS:
        value = getattr(args, name, None)
        if value in (None, ""):
            continue
        values = value if isinstance(value, (list, tuple)) else [value]
        for v in values:
            if not ID.match(str(v)) or ".." in str(v):
                return refuse(
                    f"a run or member id is letters, digits, '.', '_' and '-' "
                    f"and holds no '..' (got {v!r}); nothing was created")
    pr = getattr(args, "pr", None)
    if pr not in (None, "") and not PR.match(str(pr)):
        return refuse(f"a PR number is an integer (got {pr!r})")
    return None


def run_or_refuse(run: str) -> int | None:
    """Refuse a run that was never started, before a verb answers about it.

    The shape of the check is deliberate: :func:`swarm.wave.run_dir` only
    BUILDS the path (it raises the grammar error, which is reused here), and
    existence is read with ``exists()`` -- no lock, no directory created. A
    run counts as started when it holds any of the files the run itself
    writes: ``state.json`` or ``tasks.json``, or the operator's
    ``zz-land.closed`` marker (a closed run EXISTS -- its verb must answer
    "closed", which the tests pin, not "no such run").
    """
    from .swarm import wave

    try:
        d = wave.run_dir(run)
    except wave.WaveError as exc:
        return refuse(str(exc))
    if not any((d / name).exists() for name in
               ("state.json", "tasks.json", "zz-land.closed")):
        return refuse(f"no run {run!r} under {d}; `swarm wave runs` lists the "
                      "runs that were started")
    return None


#: Verbs that ask a question about ONE run the caller names, and so must
#: refuse a run that was never started before any handler runs. ``runs``,
#: ``tick``, ``capacity``, ``clear-stop`` and ``start`` ask nothing of one
#: existing run (``start`` creates it). ``land`` names a LIST of them, and its
#: handler reads ``<run>/state.json`` directly (land.py:4268): a named run
#: that was never started crashed with a traceback (measured), so it refuses
#: here first -- an empty list still means "every run".
NEEDS_A_RUN = {
    "status", "stop", "review", "resume", "add", "priority", "watch",
    "land-test", "land-pcov", "land-check", "friction", "land",
}


def run_named_by_wave_verb(args: argparse.Namespace, verb: str) -> int | None:
    """The run a ``wave`` verb is asked about, refused when it is not there.

    ``friction``, ``watch`` and ``land`` declare a LIST of runs: the first
    named one is asked about, and an empty list ("every run") is not a
    misuse. ``land`` is one of them since its traceback was measured:
    land.main reads ``<run>/state.json`` directly (land.py:4268), so a named
    run that was never started crashed the verb instead of being refused.
    """
    if verb not in NEEDS_A_RUN:
        return None
    named = getattr(args, "run", "") or ""
    if not named:
        listed = getattr(args, "runs", None) or []
        named = str(listed[0]) if listed else ""
    if named:
        refused = run_or_refuse(str(named))
        if refused is not None:
            return refused
        if verb == "add":
            return finished_run_refuse(str(named))
    return None


def finished_run_refuse(run: str) -> int | None:
    """Refuse ``wave add`` to a run whose tasks every carry ``.final``.

    ``wave.add_tasks`` appends without asking whether the run is finished
    (wave.py:1731 -- the defect the misuse row ``add-finished`` measures), so
    the boundary asks it instead: the run's own task list says the run is
    finished when every task has its ``<tid>.final`` marker, and ``add`` is
    refused before the handler takes the lock. A run with no task list or an
    unreadable one is left to ``add_tasks`` (it owns that refusal).
    """
    from .swarm import wave

    d = wave.run_dir(run)
    tasks = d / "tasks.json"
    if not tasks.exists():
        return None
    try:
        listed = json.loads(tasks.read_text())
    except (OSError, ValueError):
        return None
    if not isinstance(listed, list) or not listed:
        return None
    if all((d / f"{t.get('id', '')}.final").exists() for t in listed
           if isinstance(t, dict)):
        return refuse(f"run {run!r} is finished: every task carries its "
                      "'.final' marker, so `wave add` would add to a run "
                      "that already ended")
    return None


def malformed_tasks(tasks) -> int | None:
    """Non-zero when a task list cannot start a run, after saying why.

    ``wave.start`` validates the list itself, but a malformed list must not
    reach it: the checks below are the narrow type set that
    ``wave.validate_tasks`` does not make (it requires ``id``/``brief`` and
    leaves the optional fields' TYPES to be discovered when they are used),
    and they run before the run's lock is taken. A list they cannot judge
    (empty, not a list) is left to ``wave.start``, which refuses it before it
    writes anything.
    """
    if not isinstance(tasks, list) or not tasks:
        return None                # wave.start refuses this before it writes
    for i, task in enumerate(tasks):
        if not isinstance(task, dict):
            continue
        for key in ("base", "provider", "model"):
            if key in task and not isinstance(task[key], (str, type(None))):
                print(f"ERROR: task {task.get('id') or i}: {key} must be a "
                      f"string (got {type(task[key]).__name__})",
                      file=sys.stderr)
                return 2
    return None


def error_reason(out: str) -> str:
    """The reason in a wave/weakness verb's JSON answer, or ``""``.

    Every such answer goes through ``mcp_server._answer`` or the weakness
    tail, which render a refusal as ``{"error": "<reason>"}``. PARSING it is
    what tells a refusal from a success whose JSON happens to mention error
    (a member's log can), which a substring test cannot.
    """
    try:
        doc = json.loads(out)
    except ValueError:
        return ""
    if isinstance(doc, dict) and doc.get("error"):
        return str(doc["error"])
    return ""


def answer_refusal(out: str) -> int:
    """Print a refusal document, mirror its reason to stderr, exit non-zero.

    The JSON stays on stdout because that is the answer an orchestrator
    reads; the reason goes to stderr because that is what a person reads.
    """
    print(out)
    print(f"ERROR: {error_reason(out)}", file=sys.stderr)
    return 1


def say_read_failure(where: str, exc: Exception) -> int:
    """An input file that could not be read: rc2, the reason on stderr.

    The old answer printed the reason to stdout and exited 2 -- a caller
    piping stdout to a file got an empty file and had to guess.
    """
    print(f"ERROR: cannot read {where}: {exc}", file=sys.stderr)
    return 2


def stdout_reaches_the_reader(verb) -> int:
    """Run *verb* (a zero-argument callable returning an exit code) and answer
    whether its stdout reached the caller.

    A verb piped into ``head`` writes into a pipe with no reader. Two things
    follow, and both were measured on the base: a large answer raises
    ``BrokenPipeError`` inside the handler's own ``print``, and a small one
    fails only at the interpreter's shutdown flush, where Python prints
    ``Exception ignored`` and still exits with the verb's status (exit 0,
    answer lost). Either way the caller was told the verb succeeded while
    receiving nothing.

    So the whole verb runs inside the guard, not only its final flush, and the
    loss is answered the way every other refusal here is: a reason on stderr
    and a non-zero exit.
    """
    try:
        rc = verb()
        sys.stdout.flush()
    except BrokenPipeError:
        _answer_went_nowhere()
        return 1
    return rc


def _answer_went_nowhere() -> None:
    """Say that stdout was closed, and stop the interpreter complaining twice.

    The stream is pointed at devnull before anything else is written: Python
    flushes ``sys.stdout`` again at shutdown, and without this that second
    flush prints a second ``Exception ignored`` for a loss already reported.
    stderr is still open -- the reader closed stdout, not this.
    """
    try:
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
        os.close(devnull)
    except (OSError, ValueError):
        pass
    print("ERROR: stdout was closed before the answer was written "
          "(a reader like `head` exited); the output was lost",
          file=sys.stderr)
