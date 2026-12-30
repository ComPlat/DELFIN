"""A faithful fixture copy of the orphan rule as jam_report.sh had it BEFORE
this wave -- NOT product code, never imported by the package.

Transcribed from the operator script's Python heredoc (the rule text the
package brief quotes verbatim in substance): the prefix/suffix skips, the
zz-land marker skips, the 14-day age skip, the live-pid skip, the
land_selfcheck_started-with-live-pid skip, and the event walk (``ended``
resets, ``land_selfcheck_held`` sets held, ``resume_queued`` sets queued;
queued-and-not-held -> waiting-slot; held -> orphan; a last ``ended`` done
with none of the markers -> waiting-slot; otherwise orphan).

It has NO startable/waiting-task rule (defect 1) and takes the queued flag
from EVENTS, not from the resume queue FILE (defect 2) -- that is exactly
what the new module fixes. The test file loads this through
``importlib.util.spec_from_file_location`` to show what main answered for
the same fake runs.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

SKIP_PREFIXES = ("sqc-", "manta", "m-", "weddell", "night-", "a-",
                 "control-", "funnel-", "dash-", "cd-", "vb-", "x-")
SKIP_SUFFIXES = ("-2112", "-1912")
MAX_AGE_S = 14 * 86400.0
MARKERS = ("final", "undelivered", "dirty", "endpoint_failed",
           "no_deliverable", "proof_held")


def _pid_alive(pid) -> bool:
    try:
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError, TypeError):
        return False


def classify(root, run):
    """main's verdict: "live" | "waiting-slot" | "orphan" | "skipped"."""
    d = Path(root) / run
    if run.startswith(SKIP_PREFIXES) or run.endswith(SKIP_SUFFIXES):
        return {"run": run, "verdict": "skipped", "why": "excluded name"}
    if (d / "zz-land.final").exists() or (d / "zz-land.closed").exists():
        return {"run": run, "verdict": "skipped", "why": "land finished or closed"}
    try:
        events = [json.loads(x) for x in
                  (d / "events.jsonl").read_text().splitlines() if x.strip()]
    except (OSError, ValueError):
        events = []
    if events:
        born = float(events[0].get("t") or 0)
        if born and time.time() - born > MAX_AGE_S:
            return {"run": run, "verdict": "skipped", "why": "too old"}
    try:
        st = json.loads((d / "state.json").read_text())
    except (OSError, ValueError):
        st = {"agents": {}}
    agents = st.get("agents") or {}
    # live pid skip (heredoc: any state.json agent with a /proc pid)
    for tid, a in agents.items():
        pid = a.get("pid")
        if pid and _pid_alive(pid):
            return {"run": run, "verdict": "live", "why": f"{tid} live"}
    # land_selfcheck_started with a live pid
    last_sc = None
    for ev in events:
        if str(ev.get("kind") or "").startswith("land_selfcheck"):
            last_sc = ev
    if last_sc and last_sc.get("kind") == "land_selfcheck_started":
        pid = last_sc.get("pid")
        if pid and _pid_alive(pid):
            return {"run": run, "verdict": "skipped", "why": "land selfcheck running"}
    # event walk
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
    if queued and not held:
        return {"run": run, "verdict": "waiting-slot", "why": "resume queued"}
    if held:
        return {"run": run, "verdict": "orphan", "why": "held"}
    if last_ended is not None:
        tid = str(last_ended.get("id") or "")
        if (str(last_ended.get("stop_reason") or "") == "done"
                and not any((d / f"{tid}.{m}").exists() for m in MARKERS)):
            return {"run": run, "verdict": "waiting-slot",
                    "why": "last ended done, no marker"}
    return {"run": run, "verdict": "orphan", "why": "stopped, no final"}
