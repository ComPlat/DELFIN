"""Which runs of a jam are orphans -- the one place the orphan rule lives.

Measured 2026-12-27: 7 wave starts were refused (``wave_start.sh`` exit 6, "orphan
runs") because the jam report listed as ORPHAN runs whose remaining members were
only waiting for a slot behind the live cap, or sat on the resume queue. The tick
starts both the moment a slot frees; calling them orphans refused the wave for
work that was already going to happen.

The rule used to exist only as a Python heredoc inside the operator's
``jam_report.sh`` (outside this repository). This module is its home now:

* :func:`classify` answers one run: ``live``, ``waiting-slot``, ``orphan`` or
  ``skipped`` -- the prefix/marker/pid/age skips, the event walk (``ended``
  resets, ``land_selfcheck_held`` holds, ``resume_queued``), the two fixed
  rules of the heredoc (a queued resume; a last ``ended`` that is ``done`` and
  marker-free), and the two the heredoc lacked:

  1. a run whose waiting tasks (in ``tasks.json``, absent from ``state.json``
     agents) ``wave.ready`` would launch -- ``startable._ready_without_observation``
     True (all of ``after`` ended or ``after_min`` met, no proof hold), the
     pure half of ``ready`` without its ``moved_dependencies`` observation --
     is ``waiting-slot``: it waits on a cap, a provider's cap, a model's room
     or the host's room, and ``why_not``'s sentence names which. (The tick's
     cost filter uses the optimistic ``startable._could_start``; a jam gate
     must not, or a run waiting on a proof-held arm or an undelivered ref
     hides as waiting-slot while no tick will start it.)
  2. the queued flag comes from the resume queue FILE (``wave.resume_queue``),
     not from a ``resume_queued`` event the heredoc read: an event recorded
     before a later ``ended`` was lost, and the run was called orphan.

  A run whose waiting tasks all wait on refs that have not ended, with no
  live member and no queued resume, stays ``orphan`` -- the real orphan: no
  tick will ever start it.

  A run no member has started or ended yet is ``waiting-start`` while the
  tick drives it (``state.json`` ``driven``: it starts when a place frees)
  or for ``WAITING_START_S`` after its birth (an undriven run held by the
  host's quiet window or the size cap); after that it is classified as any
  other.

* :func:`main` prints exactly the lines ``wave_start.sh`` reads: stdout
  ``<run> ORPHAN`` per orphan plus the ``ORPHANS <n> (...)`` summary (its
  ``sed -n 's/^ORPHANS \\([0-9]*\\).*/\\1/p'`` keeps working), stderr
  ``<run> WAITING-SLOT <why>`` per waiting-slot run and ``<run>
  WAITING-START`` per waiting-start run.

Read-only by construction: it reads state, tasks, events, markers, the
resume queue and ``/proc`` pid existence, and writes, starts and signals
nothing.
"""
from __future__ import annotations

import argparse
import json
import sys
import threading
import time
from pathlib import Path

from . import startable, wave

#: Run names the jam rule never classifies: other packages' runs, and the
#: measured two-digit tails that were not waves (heredoc's prefix list).
SKIP_PREFIXES = ("sqc-", "manta", "m-", "weddell", "night-", "a-", "control-",
                 "funnel-", "dash-", "cd-", "vb-", "x-")
SKIP_SUFFIXES = ("-2112", "-1912")

#: A run born more than this many seconds ago is skipped (heredoc: 14 days).
MAX_AGE_S = 14 * 86400.0

#: A run no member has started yet that the tick does not drive waits this
#: long after its birth before it counts (the operator heredoc's rule,
#: 2026-12-30: a fresh run held by the host's quiet window blocked starts).
WAITING_START_S = 12 * 3600.0

#: Markers that turn a last ``ended`` member's ``done`` into an orphan instead
#: of a waiting-slot (the heredoc's marker list; distinct from
#: ``wave.HOLD_MARKERS``).
HOLD_MARKERS = ("final", "undelivered", "dirty", "endpoint_failed",
                "no_deliverable", "proof_held")

#: Guards the ``--root`` settings override in :func:`main` (see the comment
#: there): held from the capture of ``wave.settings`` through its restore.
_SETTINGS_LOCK = threading.Lock()


def _skipped(run: str, d: Path) -> str:
    """Why the heredoc skips this run entirely, or ``""`` when it does not."""
    if run.startswith(SKIP_PREFIXES) or run.endswith(SKIP_SUFFIXES):
        return "excluded name"
    if (d / "zz-land.final").exists() or wave.land_closed(run):
        return "land finished or closed"
    return ""


def _live_agents(st: dict) -> dict:
    """The run's state agents whose pid is still that member (heredoc: /proc)."""
    return {tid: a for tid, a in (st.get("agents") or {}).items()
            if wave.member_alive(a)}


def _land_selfcheck_held(events: list[dict]) -> bool:
    """The last ``land_selfcheck*`` event is ``land_selfcheck_started`` whose
    pid is still alive (heredoc's land-check skip)."""
    last = None
    for ev in events:
        kind = str(ev.get("kind") or "")
        if kind.startswith("land_selfcheck"):
            last = ev
    if not last or last.get("kind") != "land_selfcheck_started":
        return False
    try:
        return wave.alive(int(last.get("pid") or 0))
    except (TypeError, ValueError):
        return False


def _first_event(d: Path) -> tuple[bool, object]:
    """``(found, value)`` for the first non-blank ``events.jsonl`` line.

    ``found`` is False when there is no such line (the file is missing or
    empty): the age skip has nothing to read and does not fire. ``value`` is
    the parsed line when ``found`` -- a dict for a well-formed event, anything
    else (an int, a list) for a malformed one, which the caller answers as
    "malformed first event" exactly as the whole-parse path did. Reads only the
    first line: the age skip needs the birth timestamp and nothing else
    (FINAL REVIEW: parsing the whole history before the age skip wasted work on
    every old run)."""
    try:
        with (d / "events.jsonl").open() as fh:
            for line in fh:
                if line.strip():
                    try:
                        return True, json.loads(line)
                    except ValueError:
                        # A truncated/corrupt first line: the whole-parse path
                        # kept its good prefix (empty here) and answered no
                        # readable birth; the age skip likewise has none.
                        return False, None
    except OSError:
        pass
    return False, None


def _event_walk(events: list[dict]) -> tuple[dict | None, bool, bool]:
    """The heredoc's event walk: ``ended`` resets, ``land_selfcheck_held``
    sets held, ``resume_queued`` sets queued. Returns (last_ended, held,
    queued_from_events)."""
    last_ended = None
    held = queued = False
    for ev in events:
        kind = str(ev.get("kind") or "")
        if kind == "ended":
            last_ended, held, queued = ev, False, False
        elif kind == "land_selfcheck_held":
            held = True
        elif kind == "resume_queued":
            queued = True
    return last_ended, held, queued


def _waiting_tasks(run: str, st: dict) -> list[dict]:
    """The run's tasks that are not in ``state.json`` agents (the tick's
    definition of waiting), from ``tasks.json`` when it exists."""
    try:
        tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    except (OSError, ValueError):
        return []
    if not isinstance(tasks, list):
        return []
    agents = st.get("agents") or {}
    return [t for t in tasks if isinstance(t, dict) and t.get("id") not in agents]


def classify(run: str) -> dict:
    """``{"run", "verdict": "live"|"waiting-start"|"waiting-slot"|"orphan"|"skipped", "why"}``
    for one run under the configured waves root. A run whose name cannot
    name a directory is ``skipped`` -- the jam report never saw one, and
    ``h_runs`` calls ``classify`` directly, so a bad name answers instead
    of raising through the handler."""
    try:
        d = wave.run_dir(run)
    except wave.WaveError:
        return {"run": run, "verdict": "skipped", "why": "not a run name"}
    why = _skipped(run, d)
    if why:
        return {"run": run, "verdict": "skipped", "why": why}
    # FINAL REVIEW (measured defect): the age skip must not pay for the full
    # history. ``h_runs`` classifies every run dir under the waves root, and a
    # run born more than MAX_AGE_S ago is skipped whatever its history says,
    # so parsing all of it first is wasted on exactly the runs that need none
    # of it (the heredoc read only the first line for the age). Peek the first
    # non-blank line, answer the age from it, and skip BEFORE the full parse;
    # a run that is not old still gets the line-by-line good-prefix parse.
    first_found, first = _first_event(d)
    born = 0.0
    if first_found:
        if not isinstance(first, dict):
            # A scalar/list first line: the whole-parse path answered this via
            # ``events[0].get`` raising AttributeError; keep the same skip.
            return {"run": run, "verdict": "skipped",
                    "why": "malformed first event, no readable birth"}
        try:
            born = float(first.get("t") or 0)
        except (TypeError, ValueError, AttributeError):
            return {"run": run, "verdict": "skipped",
                    "why": "malformed first event, no readable birth"}
        if born and time.time() - born > MAX_AGE_S:
            return {"run": run, "verdict": "skipped",
                    "why": f"born more than {MAX_AGE_S / 86400:.0f} days ago"}
    events = []
    try:
        # Line-by-line, keeping the good prefix (wave._last_result reads a
        # log this way, wave.py:1755): a crash mid-append leaves a truncated
        # final line, and discarding the WHOLE history for it re-opened
        # defect 2 -- the queued resume was lost, and the run was called
        # orphan on a false answer.
        for line in (d / "events.jsonl").read_text().splitlines():
            if not line.strip():
                continue
            try:
                events.append(json.loads(line))
            except ValueError:
                break
    except OSError:
        pass
    st = wave.load_state(run)
    agents = st.get("agents") or {}
    live = _live_agents(st)
    if live:
        return {"run": run, "verdict": "live",
                "why": f"{len(live)} member(s) live"}
    # Not started yet (no member ever started or ended): a run the tick
    # drives is queued, it starts when a place frees; an undriven one waits
    # WAITING_START_S after its birth before it counts.
    if not any(str(ev.get("kind") or "") in ("started", "ended") for ev in events) \
            and (st.get("driven") is True
                 or (born and time.time() - born < WAITING_START_S)):
        return {"run": run, "verdict": "waiting-start",
                "why": "no member started yet"
                       + (" (the tick drives it)" if st.get("driven") is True else "")}
    if _land_selfcheck_held(events):
        return {"run": run, "verdict": "skipped",
                "why": "land selfcheck running"}
    last_ended, held, queued = _event_walk(events)
    # A land-selfcheck hold outranks everything but the skips: the duty is
    # the run's own, and while it holds, no resume and no start is wanted
    # (heredoc order: held -> orphan, before the queued check).
    if held:
        return {"run": run, "verdict": "orphan",
                "why": "held by the land selfcheck"}
    waiting = _waiting_tasks(run, st)
    # Defect 2: the queued flag comes from the resume queue FILE, so a queued
    # resume recorded before a later "ended" is not lost.
    queued = queued or any(str(e.get("run") or "") == run
                           for e in wave.resume_queue())
    if queued:
        return {"run": run, "verdict": "waiting-slot",
                "why": "a resume is on the queue"}
    # Defect 1: a waiting task the start could launch waits on a cap, not on
    # nothing -- ``why_not``'s sentence names which. The live sample is the
    # WHOLE swarm's (as the tick passes it: guard.py:1247 ``everyone``),
    # because the caps it checks are the swarm's.
    #
    # FINAL REVIEW (measured defect): this gate must NOT be optimistic. The
    # tick's cost filter uses ``startable._could_start`` -- deliberately
    # ``any(ended)`` and blind to a proof hold, because it must stay cheap
    # (startable.py:18-35). A jam gate that asked the same question hides a
    # run waiting on a proof-held arm or an undelivered ``.final`` as
    # ``waiting-slot`` while ``wave.ready`` is False and no tick will start
    # it, and ``wave_start.sh`` stops refusing for work that is not coming.
    # So the gate asks ``wave.ready``'s answer -- all of ``after`` ended (or
    # ``after_min`` met), no proof hold -- through the pure
    # ``_ready_without_observation`` (``ready``'s decision half without its
    # ``moved_dependencies`` event side effect: this module is read-only).
    could = [t for t in waiting if startable._ready_without_observation(t)]
    if could:
        cfg = wave.settings()
        try:
            run_parallel = int(st.get("parallel") or 0) or None
        except (TypeError, ValueError):
            run_parallel = None
        try:
            everyone = wave.live_members()
        except (wave.WaveError, OSError, ValueError):
            everyone = []
        why = startable.why_not(waiting, agents, everyone, cfg, run_parallel)
        return {"run": run, "verdict": "waiting-slot",
                "why": why or "a waiting task could start"}
    if last_ended is not None:
        tid = str(last_ended.get("id") or "")
        if (str(last_ended.get("stop_reason") or "") == "done"
                and not any((d / f"{tid}.{m}").exists() for m in HOLD_MARKERS)):
            return {"run": run, "verdict": "waiting-slot",
                    "why": "last member ended done, no hold marker"}
    return {"run": run, "verdict": "orphan",
            "why": "stopped, no final, nothing queued"}


def main(argv: list[str] | None = None) -> int:
    """``python -m delfin.agent.swarm.run_orphans [--root DIR]``. Prints the
    line format ``wave_start.sh`` reads; returns the orphan count."""
    ap = argparse.ArgumentParser(prog="run_orphans")
    ap.add_argument("--root", help="the waves root (default: agent.swarm.waves_root)")
    args = ap.parse_args(argv)
    root_arg = Path(args.root).expanduser() if args.root else None
    # The lock holds from the capture of the current settings through
    # the restore, so two ``main`` calls in one process cannot cross: a
    # second call cannot enter while the first one's ``--root`` override
    # is live, so its ``own_settings`` can never capture the override
    # lambda (review finding 2: the crossing re-installed the override
    # after the first call restored, and every later classification in
    # the process read the wrong waves root).
    with _SETTINGS_LOCK:
        own_settings = wave.settings
        if root_arg is not None:
            # ``wave.root()`` reads the setting; the flag overrides it the way the
            # operator's --root did, without touching the user's settings file.
            # Restored in ``finally``: two ``main`` calls in one process must not
            # stack the override lambda (a second call would wrap the first one).
            wave.settings = lambda: dict(own_settings(), waves_root=str(root_arg))
        try:
            orphans = []
            for run in wave.runs():
                try:
                    r = classify(run)
                except Exception as exc:
                    # A run whose classification raised is NOT an orphan: no
                    # verdict was reached, and calling it one would refuse the
                    # wave on a false answer. Named on stderr, off the count.
                    print(f"{run} UNCLASSIFIED {exc}", file=sys.stderr)
                    continue
                if r["verdict"] == "orphan":
                    orphans.append(run)
                elif r["verdict"] == "waiting-slot":
                    print(f"{run} WAITING-SLOT {r['why']}", file=sys.stderr)
                elif r["verdict"] == "waiting-start":
                    print(f"{run} WAITING-START", file=sys.stderr)
            for run in orphans:
                print(f"{run} ORPHAN")
            print(f"ORPHANS {len(orphans)} "
                  "(stopped, no final, not closed: resume, recut or close)")
        finally:
            wave.settings = own_settings
    # A report always exits 0: the count is on its stdout line (what
    # ``wave_start.sh`` reads), not in the exit status -- an orphan is a
    # finding to report, not a failure of the report.
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
