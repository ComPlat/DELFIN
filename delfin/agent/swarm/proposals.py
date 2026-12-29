"""What the members proposed, collected and counted through the wave state.

Why a module and not lines in ``friction.py`` or ``wave.py``: both carry
size-budget rows, and this reads a different artifact --
``scratch/proposals.json``, which rule P (compose.py ``LANDING_RULES["P"]``)
asks every role to write -- so the collector lives beside the friction
collector instead of growing one.

2026-12-29 triage (ops/proposals/TRIAGE-20261229.md): the operator's
collector dropped one file whose top level was an object ``{"context":
[..]}`` instead of a list, accepted kinds outside defect|friction|idea, and
listed the same proposal up to three times (two arms plus the integrator's
copy). :func:`collect` keeps those shapes honest: an object flattens (the
shape is named in the row), an unknown kind stays as ``kind_raw``, and
:func:`merge` folds identical (file, line, what) rows into one with
``count`` and the members that reported them. A member that wrote nothing
is no row at all -- ``files_written`` tells that share -- while a file that
exists and cannot be read or parsed is one ``unreadable`` row with the
error, never dropped the way the triage's collector dropped one workspace.
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

from . import wave

#: The three kinds rule P names. Anything else is kept as ``idea`` with the
#: original in ``kind_raw`` -- the triage's collector counted ``proposal``
#: as if it were a kind, and the tally could not answer for it.
KINDS = ("defect", "friction", "idea")

#: Where rule P asks each member to write (compose.py ``LANDING_RULES["P"]``,
#: the same path in every role's brief).
PROPOSALS_REL = "scratch/proposals.json"

#: What a brief carries when rule P reached it: the marker line of the rule
#: text. Kept beside the rule so a change to one fails the health count
#: instead of silently counting a duty nobody was given (the triage's 553
#: members whose brief carried no PROPOSALS line).
P_MARKER = "EVERY ROLE WRITES ITS PROPOSALS"

#: A file that exists but cannot be read or parsed: one row per file, with
#: the error -- the triage's collector silently skipped one.
UNREADABLE = "unreadable"

#: A file that parses to an empty list: rule P says an empty list is fine,
#: and the health counts it rather than guessing nobody wrote.
EMPTY = "empty_list"

#: The event a launch records when a collected arm's scratch is missing
#: (wave._launch); the health counts it, so an unreachable arm's report is
#: visible in the same table as its proposals.
SCRATCH_EVENT = "arm_scratch_missing"


def _rows(raw: str, *, run: str, tid: str) -> list[dict]:
    """The proposals of one member, whatever shape its file is in.

    A list is rule P's own shape. An object means the member wrapped the
    list (the triage's ``{"context": [...]}``): every value that is a list
    flattens, and ``shape`` names the wrapper, so a count over the rows
    never silently drops the wrapper's share. Anything else is one
    ``unreadable`` row with the error.
    """
    try:
        data = json.loads(raw)
    except ValueError as exc:
        return [_unreadable(run, tid, f"not JSON: {exc}")]
    if isinstance(data, list):
        return [r for r in data if isinstance(r, dict)]
    if isinstance(data, dict):
        out = []
        for v in data.values():
            if isinstance(v, list):
                out += [{"shape": "object-wrapped", **r}
                        for r in v if isinstance(r, dict)]
        return out or [_unreadable(run, tid, "object with no list in it")]
    return [_unreadable(run, tid,
                        f"top level is {type(data).__name__}, not a list")]


def _unreadable(run: str, tid: str, error: str) -> dict:
    return {"run": run, "id": tid, "kind": UNREADABLE, "error": error}


def collect(run_names: list[str] | None = None, days: int = 3) -> list[dict]:
    """Every proposal of the runs (default: all, ``days`` back), read through
    the wave state -- ``load_state`` for the members, ``member_files`` for
    their worktrees. No recursive scan of any home or waves root: a member
    is one row of ``state["agents"]`` and its file one read.

    ``days`` filters on the run directory's own mtime, so an old run is not
    recounted after its proposals were merged once.
    """
    import time
    from . import member_files
    runs = wave.runs() if run_names is None else run_names
    cutoff = time.time() - days * 86400
    out = []
    for run in runs:
        d = wave.run_dir(run)
        if not d.is_dir() or d.stat().st_mtime < cutoff:
            continue
        for tid, a in wave.load_state(run)["agents"].items():
            wt = Path(str(a.get("worktree") or ""))
            # An absent file is "not written" -- no row; ``files_written``
            # tells that share. A file that exists and cannot be read is
            # an ``unreadable`` row with the error, never dropped.
            if not member_files.list_files(wt, "scratch", "proposals.json"):
                continue
            try:
                raw = member_files.read_text(wt, PROPOSALS_REL)
            except OSError as exc:
                out.append(_unreadable(run, tid, str(exc)[:200]))
                continue
            if not raw.strip():
                out.append({"run": run, "id": tid, "kind": EMPTY,
                            "empty": True})
                continue
            rows = _rows(raw, run=run, tid=tid)
            if not rows:
                # A file that parses to zero rows (an empty list, the
                # shape rule P calls fine): one row, so the health counts
                # it instead of silently reading nobody wrote.
                out.append({"run": run, "id": tid, "kind": EMPTY,
                            "empty": True})
                continue
            for r in rows:
                row = {"run": run, "id": tid,
                       "model": str((a.get("task") or {}).get("model") or "")}
                row.update(r)
                kind = str(row.get("kind") or "")
                # ``unreadable`` and ``empty_list`` are the file's own
                # outcome, not a proposal kind: they pass through untyped
                # rows untouched, and only a real proposal's kind is
                # normalized into the three rule P names.
                if kind not in KINDS and kind not in (UNREADABLE, EMPTY):
                    row["kind_raw"] = kind
                    row["kind"] = "idea"
                out.append(row)
    return out


def merge(rows: list[dict]) -> list[dict]:
    """Identical proposals (same kind, file, line and what) merged: ``count``
    and ``members`` name every arm and integrator that reported it -- the
    triage listed the OPI artifacts proposal three times without saying so.
    ``unreadable`` and ``empty_list`` rows never merge: they are per-file
    outcomes, and folding them would hide one member's error behind another's.
    """
    groups: dict = defaultdict(list)
    for r in rows:
        if r.get("kind") in KINDS:
            groups[(r.get("kind"), r.get("file"), r.get("line"),
                    r.get("what"))].append(r)
        else:
            groups[(r.get("kind"), r.get("run"), r.get("id"), r.get("error"))].append(r)
    merged = []
    for key, rs in groups.items():
        first = dict(rs[0])
        if len(rs) > 1 and key[0] in KINDS:
            first["count"] = len(rs)
            first["members"] = sorted({r["id"] for r in rs})
            first["runs"] = sorted({r["run"] for r in rs})
        merged.append(first)
    return merged


def report(run_names: list[str] | None = None, days: int = 3) -> dict:
    """The proposals merged, plus the pipeline health per run: the numbers
    the operator watches (the triage's table, computed the same way each
    time). ``briefs_with_P`` reads the state's stored task, so a duty the
    briefs never carried is visible as 0 instead of being guessed."""
    import time
    rows = collect(run_names, days=days)
    merged = merge(rows)
    runs = wave.runs() if run_names is None else run_names
    cutoff = time.time() - days * 86400
    per_run = {}
    for run in runs:
        d = wave.run_dir(run)
        if not d.is_dir() or d.stat().st_mtime < cutoff:
            continue
        agents = wave.load_state(run)["agents"]
        with_p = sum(1 for a in agents.values()
                     if P_MARKER in str((a.get("task") or {}).get("brief") or ""))
        written = sum(1 for a in agents.values()
                      if member_has_file(Path(str(a.get("worktree") or ""))))
        unreadable = sum(1 for r in rows
                         if r["run"] == run and r.get("kind") == UNREADABLE)
        empty = sum(1 for r in rows
                    if r["run"] == run and r.get("kind") == EMPTY)
        missing = sum(1 for e in wave.events(run)["events"]
                      if e.get("kind") == SCRATCH_EVENT)
        per_run[run] = {"started": len(agents), "briefs_with_P": with_p,
                        "files_written": written, "unreadable": unreadable,
                        "empty_lists": empty, "arm_scratch_missing": missing}
    return {"proposals": merged, "per_run": per_run, "kinds": _tally(rows)}


def member_has_file(wt: Path) -> bool:
    """Whether this member's worktree carries its proposals file (read
    through ``member_files``, like every read of a member's scratch)."""
    from . import member_files
    try:
        return bool(member_files.read_text(wt, PROPOSALS_REL).strip())
    except OSError:
        return False


def _tally(rows: list[dict]) -> dict:
    """Kind counts over the rows, ``unreadable`` and ``empty_list`` beside
    the three kinds -- the triage's collector folded unknown kinds into one,
    which hid them."""
    t: dict = defaultdict(int)
    for r in rows:
        t[r.get("kind") or "?"] += 1
    return dict(t)


def main(argv: list[str]) -> int:
    """``delfin-agent swarm wave proposals [runs ...] [--days N] [--json]``:
    the merged proposals and the per-run health, as JSON or as rows."""
    import argparse
    p = argparse.ArgumentParser(prog="swarm wave proposals")
    p.add_argument("runs", nargs="*")
    p.add_argument("--days", type=int, default=3)
    p.add_argument("--json", action="store_true")
    args = p.parse_args(argv)
    rep = report(args.runs or None, days=args.days)
    if args.json:
        print(json.dumps(rep, indent=1, default=str))
        return 0
    for run, h in rep["per_run"].items():
        print(f"{run}: started={h['started']} briefs_with_P={h['briefs_with_P']} "
              f"files_written={h['files_written']} unreadable={h['unreadable']} "
              f"empty={h['empty_lists']} arm_scratch_missing={h['arm_scratch_missing']}")
    for r in rep["proposals"]:
        who = (f" x{r['count']} ({', '.join(r['members'])})"
               if r.get("count", 1) > 1 else f" ({r.get('id', '?')})")
        print(f"{r.get('run', '?')}/{r.get('id', '?')} [{r.get('kind', '?')}] "
              f"{r.get('file', '-')}:{r.get('line', '-')} "
              f"{r.get('what', '')}{who}")
    return 0
