"""The improvement proposals the members of a wave wrote, collected and
counted, so one verb answers what every member asked for without losing or
tripling any.

Measured 2026-12-29 over the 90 runs whose state changed in three days: the
operator's collector script dropped one file whose top level was an object
instead of a list, accepted kinds outside defect|friction|idea, and listed
the same proposal up to three times (two arms plus the integrator's copy).
This module reads every member's ``scratch/proposals.json`` through the wave
state -- never a recursive scan of any home or waves root -- and:

* accepts a list, or an object whose values are lists (flattened: the shape
  the dropped file had);
* keeps an unreadable file as a row of kind "unreadable" with the error, so
  a lost file is named, not silently gone;
* keeps a kind outside defect|friction|idea as "idea" with the original in
  ``kind_raw``, so a mislabelled item is not dropped;
* merges identical (file, line, what) rows with ``count`` and the members
  that reported them, so the same proposal from two arms reads as one;
* keeps ``evidence`` and ``why`` of every row.

``health`` is the pipeline-health number per run the operator watches:
members started, briefs that carried the PROPOSALS duty (rule P of
:mod:`delfin.agent.swarm.compose`), files written, unreadable, empty lists.

``swarm wave proposals [runs ...] [--days N] [--json]`` is the verb;
``report`` is what it prints. Read-only toward every member.
"""
from __future__ import annotations

import json
import sys
import time

from . import member_files, wave
from ..service.protocol import clean_line

#: The kinds a proposal may carry. A kind outside this set is kept as
#: "idea" with the original in ``kind_raw`` -- never dropped.
KINDS = ("defect", "friction", "idea")

#: Where a member writes its proposals, below its worktree.
FILE = "scratch/proposals.json"

#: The duty text of rule P, for counting briefs that carried it.
_DUTY = "PROPOSALS DUTY"

#: How much of one member's proposals.json is read. A member could make the
#: file as large as it likes; 1 MiB is far above any honest list and stops
#: the read from being the run's memory problem.
_LIMIT = 1024 * 1024

#: The longest text field kept of one row, so a member cannot fill a report
#: with megabytes of prose (the same shape friction._redact uses).
_TEXT = 400


def _clean(text) -> str:
    """One member's text for the report: control characters replaced,
    whitespace squeezed, capped. The report reaches a terminal, so control
    characters never pass through -- C0, DEL and C1 (ESC, BEL, CR, LF, the
    CSI/OSC introducers) all become plain spaces, so a member cannot forge a
    line or smuggle a clipboard escape into the operator's terminal. Format
    characters (bidi overrides, zero-width spaces) go too: they reorder or
    hide what the operator reads. This is the terminal protocol's own
    one-line cleaner (``service.protocol.clean_line``), not a second rule."""
    return clean_line(text, _TEXT).strip()


def _line(value):
    """A member's ``line`` field: an integer stays an integer, anything else
    is cleaned text (or None). It is printed and used as a merge key, so a
    member can neither smuggle a control character through it nor end the
    verb with an unhashable list or object."""
    if value is None or (isinstance(value, int) and not isinstance(value, bool)):
        return value
    return _clean(value) or None


def _rows_of(doc, member: str) -> list[dict]:
    """The raw rows of one proposals.json document, with the member named.

    A list is the shape the duty asks for; an object whose values are lists
    is flattened (the shape the collector dropped once: ``{"context": [...]}``).
    Anything else yields one row saying what the document was, so a malformed
    file is named rather than lost.
    """
    out: list[dict] = []
    items: list = doc if isinstance(doc, list) else []
    if isinstance(doc, dict):
        for value in doc.values():
            if isinstance(value, list):
                items.extend(value)
    for item in items:
        if not isinstance(item, dict):
            continue
        row = {"run": member["run"], "id": member["id"], "model": member["model"],
               "kind": "", "kind_raw": item.get("kind"),
               "file": _clean(item.get("file")), "line": _line(item.get("line")),
               "what": _clean(item.get("what")), "evidence": _clean(item.get("evidence")),
               "why": _clean(item.get("why"))}
        # The shape is recorded: a row from a wrapped document says so, so
        # the operator can see the file was not in the shape the duty asks
        # for (the triage's collector silently flattened it instead).
        row["shape"] = "object-wrapped" if isinstance(doc, dict) else "list"
        out.append(row)
    if not items and not isinstance(doc, list):
        # Only a NON-list document is malformed: an empty list is the
        # duty's own "nothing to say" answer (compose.py rule P), health
        # counts it under empty_lists, and a member who wrote one is not
        # unreadable -- measured on a real run 2026-12-30, where the
        # empty-list row read "proposals.json is a list, not a list".
        kind = type(doc).__name__
        out.append({"run": member["run"], "id": member["id"], "model": member["model"],
                    "kind": "unreadable", "kind_raw": None, "file": "", "line": None,
                    "what": f"proposals.json is a {kind}, not a list",
                    "evidence": FILE, "why": ""})
    return out


def _member_rows(run: str, tid: str, a: dict) -> list[dict]:
    """Every row of one member's proposals.json, or the unreadable row.

    The file is read through :mod:`member_files` -- the one safe way into a
    member's worktree (no link followed, size-capped). A member that never
    wrote the file gives nothing: not writing it is itself a measurement
    (``health`` counts it), not an error.
    """
    model = str((a.get("task") or {}).get("model") or "")
    member = {"run": run, "id": tid, "model": model}
    wt = a.get("worktree")
    if not wt:
        return []
    try:
        text = member_files.read_text(wt, FILE, limit=_LIMIT)
    except FileNotFoundError:
        # no file written: health counts it, it is not a broken file
        return []
    except OSError as exc:
        return [{"run": run, "id": tid, "model": model, "kind": "unreadable",
                 "kind_raw": None, "file": "", "line": None,
                 "what": f"proposals.json unreadable: {type(exc).__name__}",
                 "evidence": FILE, "why": ""}]
    try:
        doc = json.loads(text)
    except ValueError as exc:
        return [{"run": run, "id": tid, "model": model, "kind": "unreadable",
                 "kind_raw": None, "file": "", "line": None,
                 "what": f"proposals.json is not JSON: {exc}"[:_TEXT],
                 "evidence": FILE, "why": ""}]
    rows = _rows_of(doc, member)
    for row in rows:
        if row["kind"] == "unreadable":
            # _rows_of's malformed-document row is a per-member outcome,
            # not a proposal of unknown kind: relabelled "idea" it would
            # merge with another member's and hide one of them.
            continue
        raw = row.get("kind_raw")
        row["kind"] = raw if raw in KINDS else "idea"
        if raw not in KINDS and raw is not None:
            row["kind_raw"] = _clean(raw)
        else:
            row["kind_raw"] = None
    return rows


def _merge(rows: list[dict]) -> list[dict]:
    """Identical (file, line, what) rows become one, with ``count`` and the
    members that reported them -- the two arms and the integrator's copy of
    one proposal read as one, which is what the operator's collector got
    wrong (listed up to three times).

    ``unreadable`` and ``empty_list`` rows never merge: they are per-file
    outcomes, and folding two members' errors into one would hide one of
    them. A single row carries no merge fields: ``count`` and ``members``
    say a merge happened, and a row nobody duplicated was not merged."""
    groups: dict[tuple, list[dict]] = {}
    order: list[tuple] = []
    for r in rows:
        if r["kind"] in KINDS:
            # Kind is not part of the key: two members' copies of one
            # proposal merge even when one mislabels it, and the first
            # copy's kind stands.
            key = (r["file"], r["line"], r["what"])
        else:
            # Per-member: the row names the member's own outcome, so it is
            # keyed by the member, never folded with another's.
            key = (r["kind"], r["run"], r["id"], r["what"])
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(r)
    merged: list[dict] = []
    for key, rs in groups.items():
        first = dict(rs[0])
        # The key already separates known-kind proposals (merged, counted)
        # from per-member outcomes (never folded), so len(rs) > 1 is the
        # whole gate here: a known-kind group with one row carries no merge
        # fields, and no unreadable/empty group ever reaches this branch
        # with more than one row.
        if len(rs) > 1:
            first["count"] = len(rs)
            first["members"] = sorted({f"{r['run']}/{r['id']}" for r in rs})
            # The shape is recorded across a merge: when any copy came from
            # an object-wrapped file, the merged row says so -- the triage's
            # collector flattened in silence, and the operator watches for it.
            if any(r.get("shape") == "object-wrapped" for r in rs):
                first["shape"] = "object-wrapped"
            # A later copy that fills a field the first left empty wins that
            # field; the rest of the first copy stands.
            for other in rs[1:]:
                for field in ("evidence", "why"):
                    if not first.get(field) and other.get(field):
                        first[field] = other[field]
        merged.append(first)
    return merged


def collect(run_names: list[str] | None = None, days: int = 3) -> list[dict]:
    """Every proposal row of the runs, merged. ``None`` means every run;
    ``days`` bounds the window: a run whose members all started more than
    ``days`` days ago is left out (a run with no member yet is kept -- it
    was started recently or not at all, and the operator watches it)."""
    cutoff = time.time() - max(0, int(days)) * 86400.0
    rows: list[dict] = []
    for run in run_names if run_names is not None else wave.runs():
        state = wave.load_state(run)
        agents = state.get("agents") or {}
        began = [float(a["started"]) for a in agents.values()
                 if isinstance(a, dict) and a.get("started")]
        if run_names is None and began and max(began) < cutoff:
            continue
        for tid, a in agents.items():
            if not isinstance(a, dict):
                continue
            rows.extend(_member_rows(run, tid, a))
    return _merge(rows)


def health(run_names: list[str] | None = None, days: int = 3) -> list[dict]:
    """Pipeline health per run: members started, briefs that carried rule P,
    files written, unreadable, empty lists. The number the operator watches:
    the duty reached only 90 of 657 started members before rule P became
    data in ``compose``; this counts who was asked and who answered."""
    cutoff = time.time() - max(0, int(days)) * 86400.0
    out: list[dict] = []
    for run in run_names if run_names is not None else wave.runs():
        state = wave.load_state(run)
        tasks = _tasks_of(run)
        asked = {tid: bool((t.get("brief") or "").count(_DUTY) == 1)
                 for tid, t in tasks.items()}
        agents = state.get("agents") or {}
        began = [float(a["started"]) for a in agents.values()
                 if isinstance(a, dict) and a.get("started")]
        if run_names is None and began and max(began) < cutoff:
            continue
        written = unreadable = empty = 0
        for tid, a in agents.items():
            if not isinstance(a, dict):
                continue
            kind = _file_state(run, tid, a)
            if kind == "written":
                written += 1
            elif kind == "unreadable":
                unreadable += 1
            elif kind == "empty":
                empty += 1
        out.append({"run": run, "members": len(agents), "started": len(began),
                    "briefs_with_rule_P": sum(1 for v in asked.values() if v),
                    "briefs": len(asked), "files_written": written,
                    "unreadable": unreadable, "empty_lists": empty})
    return out


def _tasks_of(run: str) -> dict[str, dict]:
    """The run's task list as ``{id: task}``, empty when it cannot be read:
    a run whose tasks.json is gone still has its members' files to count."""
    try:
        tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    except (OSError, ValueError):
        return {}
    if not isinstance(tasks, list):
        return {}
    return {str(t.get("id")): t for t in tasks if isinstance(t, dict)}


def _file_state(run: str, tid: str, a: dict) -> str:
    """"written" | "unreadable" | "empty" | "absent" for one member."""
    wt = a.get("worktree")
    if not wt:
        return "absent"
    try:
        text = member_files.read_text(wt, FILE, limit=_LIMIT)
    except FileNotFoundError:
        return "absent"
    except OSError:
        return "unreadable"
    try:
        doc = json.loads(text)
    except ValueError:
        return "unreadable"
    if isinstance(doc, dict):
        doc = [v for value in doc.values() if isinstance(value, list) for v in value]
    if isinstance(doc, list) and not doc:
        return "empty"
    return "written" if isinstance(doc, list) and doc else "unreadable"


def report(run_names: list[str] | None = None, days: int = 3) -> dict:
    """What ``swarm wave proposals`` prints: the merged rows, then the
    pipeline health of the same runs. One answer, both questions."""
    return {"proposals": collect(run_names, days=days),
            "health": health(run_names, days=days)}


def main(argv: list[str] | None = None) -> int:
    """``delfin-agent swarm wave proposals [RUNS ...] [--days N] [--json]``.

    Read-only toward every member: it reads state and member files, writes
    nothing. A run name it cannot serve is refused (the caller gates named
    runs with ``run_gate.require_started`` before it gets here).
    """
    argv = list(argv if argv is not None else [])
    as_json = "--json" in argv
    days = 3
    runs: list[str] = []
    i = 0
    while i < len(argv):
        w = argv[i]
        if w == "--days":
            if i + 1 >= len(argv):
                print("ERROR: --days wants a value (integer days)",
                      file=sys.stderr)
                return 2
            try:
                days = int(argv[i + 1])
            except ValueError:
                print(f"ERROR: --days wants an integer (got {argv[i + 1]!r})",
                      file=sys.stderr)
                return 2
            i += 2
            continue
        if w == "--json":
            i += 1
            continue
        if w.startswith("--"):
            print(f"ERROR: unknown flag {w!r} for `swarm wave proposals`",
                  file=sys.stderr)
            return 2
        runs.append(w)
        i += 1
    try:
        rep = report(runs or None, days=days)
    except wave.WaveError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except OSError as exc:
        print(f"ERROR: proposals refused: {exc}", file=sys.stderr)
        return 1
    if as_json:
        print(json.dumps(rep, indent=1, default=str))
    else:
        print(format_report(rep))
    return 0


def format_report(rep: dict) -> str:
    """The human answer: one row per merged proposal, then health per run."""
    lines: list[str] = []
    rows = rep.get("proposals") or []
    if not rows:
        lines.append("no proposals written by the members of these runs")
    for r in rows:
        where = f"{r['file']}:{r['line']}" if r.get("file") else "(no file)"
        count = f" x{r['count']}" if r.get("count", 1) > 1 else ""
        lines.append(f"{r['kind']}{count} {where}: {r.get('what') or ''}"
                     f"  [{', '.join(r.get('members') or [])}]")
    lines.append("")
    lines.append("pipeline health (members started | rule P in brief | files"
                 " written | unreadable | empty):")
    for h in rep.get("health") or []:
        lines.append(f"  {h['run']}: {h['started']}/{h['members']} started |"
                     f" {h['briefs_with_rule_P']}/{h['briefs']} asked |"
                     f" {h['files_written']} written | {h['unreadable']} unreadable"
                     f" | {h['empty_lists']} empty")
    return "\n".join(lines)