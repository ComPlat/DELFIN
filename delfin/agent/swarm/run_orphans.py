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
     agents) could be launched by ``wave.start`` -- ``startable._could_start``
     True -- is ``waiting-slot``: it waits on a cap, a provider's cap, a
     model's room or the host's room, and ``why_not``'s sentence names which;
  2. the queued flag comes from the resume queue FILE (``wave.resume_queue``),
     not from a ``resume_queued`` event the heredoc read: an event recorded
     before a later ``ended`` was lost, and the run was called orphan.

  A run whose waiting tasks all wait on refs that have not ended, with no
  live member and no queued resume, stays ``orphan`` -- the real orphan: no
  tick will ever start it.

* :func:`main` prints exactly the lines ``wave_start.sh`` reads: stdout
  ``<run> ORPHAN`` per orphan plus the ``ORPHANS <n> (...)`` summary (its
  ``sed -n 's/^ORPHANS \\([0-9]*\\).*/\\1/p'`` keeps working), stderr
  ``<run> WAITING-SLOT <why>`` per waiting-slot run.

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
    """``{"run", "verdict": "live"|"waiting-slot"|"orphan"|"skipped", "why"}``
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
    if events:
        try:
            born = float(events[0].get("t") or 0)
        except (TypeError, ValueError, AttributeError):
            return {"run": run, "verdict": "skipped",
                    "why": "malformed first event, no readable birth"}
        if born and time.time() - born > MAX_AGE_S:
            return {"run": run, "verdict": "skipped",
                    "why": f"born more than {MAX_AGE_S / 86400:.0f} days ago"}
    st = wave.load_state(run)
    agents = st.get("agents") or {}
    live = _live_agents(st)
    if live:
        return {"run": run, "verdict": "live",
                "why": f"{len(live)} member(s) live"}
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
    could = [t for t in waiting if startable._could_start(t)]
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