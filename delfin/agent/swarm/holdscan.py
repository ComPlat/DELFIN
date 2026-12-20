"""The member scan behind the tick's model holds (extracted from ``guard.py``).

Three functions, one job: answer, from the members' own logs, WHICH endpoint
errors the swarm ran into -- normalised so the same outage groups, scanned ONCE
per tick so no log is parsed twice. ``guard._holds`` is the only caller; the
names stay importable from ``guard`` as well, which is where the tick and the
tests reach them from.

Extracted 2026-12-17 (package opsout) so the hold store gains a second writer
a person can call -- ``guard.release_hold`` -- without the module outgrowing
its size budget; the extraction moved code, it changed no behaviour.
"""
from __future__ import annotations

import re
from pathlib import Path

from . import wave


def _normalise_error(text: str) -> str:
    """The message two members' identical endpoint errors must share. Numbers
    and ids vary between responses of the same outage (a status code stays,
    a request id does not); digits are folded to ``N`` so the group is the
    outage, not one unlucky response."""
    return re.sub(r"\d+", "N", (text or "").strip().lower())[:300]


def _member_scan(now: float) -> list[dict]:
    """Every member of every run, scanned ONCE per tick: one log parse and
    one stat per member, shared by all of ``_holds``' passes. Before this
    ``_holds`` parsed every member log twice per tick (once for the endpoint
    failures, once again per model for the unhealthy window): 2 s per tick on
    a full root, ~10 s once several models were failing (2026-12-03 review).

    Row: ``run``, ``id``, ``model``, ``alive``, ``final``, ``mtime`` (None
    when the log could not be stat'ed) and ``res`` (its last result line,
    ``{}`` when there is none)."""
    rows = []
    for run in wave.runs():
        try:
            state = wave.load_state(run)
        except wave.WaveError:
            continue
        d = wave.run_dir(run)
        for tid, a in state["agents"].items():
            log = Path(a["log"])
            try:
                mtime = log.stat().st_mtime
            except OSError:
                mtime = None
            rows.append({"run": run, "id": tid,
                         "model": str((a.get("task") or {}).get("model") or ""),
                         "alive": wave.member_alive(a),
                         "final": (d / f"{tid}.final").exists(),
                         "mtime": mtime,
                         "res": wave._last_result(log)})
    return rows


def _endpoint_failures(now: float, rows: list[dict] | None = None,
                       releases: dict | None = None) -> list[dict]:
    """Every member of every run whose last result is an endpoint error, one
    row each: run, id, model, normalised message, when its log last grew.
    ``rows`` is the tick's single member scan (it is computed there when
    given, so no log is read twice in one tick).

    ``releases`` (``{model: epoch}``, the tick store's ``hold_releases``)
    deafens the scan to the failures a person has released: a failure at or
    before its model's release time is dropped, so a tick can neither
    re-raise the hold from the outage the operator fixed nor count it toward
    the unhealthy window. A failure NEWER than the release stays — the model
    re-earns its hold from its own new endings (``guard.release_hold``)."""
    out = []
    for r in rows if rows is not None else _member_scan(now):
        if r["alive"]:
            continue
        res = r["res"]
        if res.get("stop_reason") != "error":
            continue
        # A member that made tool calls before its error DID get answers
        # from the model: it is not the field case (the first request
        # dying) and its normal stage flow owns it. Only a member that
        # never received a single answer counts here.
        if res.get("tool_calls"):
            continue
        at = r["mtime"] if r["mtime"] is not None else now
        rel = (releases or {}).get(r["model"])
        if rel is not None and at <= float(rel):
            continue                       # released by a person: deaf to it
        out.append({"run": r["run"], "id": r["id"], "model": r["model"],
                    "error": (res.get("error") or "")[:300],
                    "norm": _normalise_error(res.get("error") or ""),
                    "at": at})
    return out
