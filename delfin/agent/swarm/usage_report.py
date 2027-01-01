"""``delfin-agent swarm usage --since 24h``: usage per model and role, and
the cost per landed change.

Scaling the swarm to 500-1000 agents needs the per-agent-hour rate
(ops/notes/scale-sizing.md). The request ledger
(``delfin/agent/turn_metrics.py``) already carries one line per model
request, per member session; the usage ledger (``delfin/agent/usage.py``)
adds the refused-request rows and the per-session child-CPU row. This
module is the reader that turns those rows into the table the operator
reads, and the one consumer that makes those rows product, not trivia.

Two rules carried from the sibling reports (report_costs, scoreboard):

* Absent is not zero. A provider that reported no cached figure sums as
  None-styled "-" in the table, never as a measured zero cache share.
  Rows written before a field existed say "not recorded", not "no cost".
* The denominator is named. "Cost per landed change" divides by PRs
  OPENED by the wave's lander (its ``land_opened`` events — the only PR
  fact the product records: merging stays a person's action, see
  swarm/merge.py). The row says "per PR opened" on its face; a merged
  count would read as truth the store cannot support.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

#: Grouping of the usage rows: what spent the tokens (model) and who in
#: the wave (the member the attribution columns name).
ROLE_FIELDS = ("subagent_name", "agent_role")
UNATTRIBUTED = "(unattributed)"

#: The request-row purposes the usage ledger writes (delfin/agent/
#: usage.py). Listed here so the reader and the writer share one fact.
RETRY_KINDS = ("retry_rate_limited", "retry_timeout")
SESSION_END = "session_end"


def _int(row: dict, key: str) -> int:
    try:
        return int(row.get(key) or 0)
    except (TypeError, ValueError):
        return 0


def _ts(row: dict) -> float:
    try:
        return float(row.get("ts") or 0.0)
    except (TypeError, ValueError):
        return 0.0


def read_usage_rows(*, since_s: float,
                    requests_dir: Path | None = None) -> list[dict]:
    """Every request-ledger row at or after ``since_s`` (a cutoff ts).

    Reads the whole store — a member is a process of its own, so a wave's
    usage is one file per member session and no per-session reader can
    answer the wave question. Through the owner module so a redirected
    state root or a test's _DIR swap is honoured.
    """
    from delfin.agent import turn_metrics as _tm
    base = requests_dir or _tm.requests_dir()
    out: list[dict] = []
    try:
        files = sorted(Path(base).glob("*.requests.jsonl"))
    except OSError:
        return out
    for fp in files:
        try:
            # A file last written before the cutoff holds no row inside the
            # window (rows are appended in time order): skip it unread.
            if since_s and fp.stat().st_mtime < since_s:
                continue
            lines = fp.read_text(encoding="utf-8").splitlines()
        except OSError:
            continue
        for ln in lines:
            ln = ln.strip()
            if not ln.startswith("{"):
                continue
            try:
                row = json.loads(ln)
            except ValueError:
                continue
            if not isinstance(row, dict):
                continue
            t = _ts(row)
            if t and t < since_s:
                continue
            # The ledger row carries no session column: the file is the
            # session (turn_metrics.requests_path).
            row["_session"] = fp.name[:-len(".requests.jsonl")]
            out.append(row)
    out.sort(key=_ts)
    return out


def opened_prs(events_root: Path | None = None,
               *, since_s: float = 0.0) -> list[dict]:
    """The lander's ``land_opened`` events across every run's event log.

    One row per member whose PR the lander opened (url included); the
    denominator of the cost per landed change. The events files are the
    product's own record (``swarm/wave.py`` ``record``); no forge call is
    made here — the merged state is not tracked by anything on disk, and
    a report that claimed it would invent it.
    """
    root = Path(events_root)
    out: list[dict] = []
    try:
        run_dirs = sorted(p for p in root.iterdir() if p.is_dir())
    except OSError:
        return out
    for rd in run_dirs:
        try:
            lines = (rd / "events.jsonl").read_text(encoding="utf-8")
        except OSError:
            continue
        for ln in lines.splitlines():
            ln = ln.strip()
            if not ln.startswith("{"):
                continue
            try:
                ev = json.loads(ln)
            except ValueError:
                continue
            if not isinstance(ev, dict) or ev.get("kind") != "land_opened":
                continue
            try:
                t = float(ev.get("t") or 0.0)
            except (TypeError, ValueError):
                continue                 # a malformed event is not a PR
            if since_s and t < since_s:
                continue
            out.append({"run": str(ev.get("run") or ""),
                        "member": str(ev.get("id") or ""),
                        "url": str(ev.get("why") or "")})
    return out


def _run_names(events_root: Path | None) -> set[str]:
    """The wave runs under the waves root: one directory per run."""
    if events_root is None:
        return set()
    try:
        return {p.name for p in Path(events_root).iterdir() if p.is_dir()}
    except OSError:
        return set()


def _new_group() -> dict[str, Any]:
    return {"requests": 0, "input_tokens": 0, "output_tokens": 0,
            "cached_tokens": 0, "cached_reported": 0,
            "tool_calls": 0, "rate_limited": 0, "timeouts": 0,
            "child_cpu_s": 0.0, "child_cpu_rows": 0, "sessions": set()}


def collect(*, since_s: float, events_root: Path | None = None,
            requests_dir: Path | None = None) -> dict[str, Any]:
    """The window's usage, grouped by model and by role, plus the cost
    per landed change."""
    rows = read_usage_rows(since_s=since_s, requests_dir=requests_dir)
    # The cost per PR divides only what wave runs spent: a dashboard or
    # manager session has no workflow_id naming a run, and its tokens are
    # not the cost of a PR the lander opened.
    wave_runs = _run_names(events_root)
    wave_group = _new_group()
    by_model: dict[str, dict] = {}
    by_role: dict[str, dict] = {}

    def bump(group: dict, row: dict) -> None:
        purpose = str(row.get("purpose") or "")
        sid = str(row.get("_session") or "")
        if sid:
            group["sessions"].add(sid)
        if purpose in RETRY_KINDS:
            if purpose == "retry_rate_limited":
                group["rate_limited"] += 1
            else:
                group["timeouts"] += 1
            return
        if purpose == SESSION_END:
            cpu = row.get("child_cpu_s")
            if cpu is not None:
                try:
                    group["child_cpu_s"] += float(cpu)
                    group["child_cpu_rows"] += 1
                except (TypeError, ValueError):
                    pass
            return
        if purpose:
            return                       # classifier & friends: not the turn's
        group["requests"] += 1
        group["input_tokens"] += _int(row, "input_tokens")
        group["output_tokens"] += _int(row, "output_tokens")
        # record_request stores 0 when the provider reported no cache
        # figure, so only a positive figure counts as reported; a group
        # without one shows "-", not a measured zero.
        if _int(row, "cached_tokens") > 0:
            group["cached_tokens"] += _int(row, "cached_tokens")
            group["cached_reported"] += 1
        group["tool_calls"] += _int(row, "tool_calls")

    for row in rows:
        model = str(row.get("model") or "") or "(unknown)"
        role = UNATTRIBUTED
        for field in ROLE_FIELDS:
            val = str(row.get(field) or "").strip()
            if val:
                role = val
                break
        run = str(row.get("workflow_id") or "").strip()
        if run and role != UNATTRIBUTED:
            role = f"{run}/{role}"       # zz-land of 50 runs is 50 rows
        bump(by_model.setdefault(model, _new_group()), row)
        bump(by_role.setdefault(role, _new_group()), row)
        if run and run in wave_runs:
            bump(wave_group, row)

    def finish(g: dict) -> dict:
        g = dict(g)
        g["sessions"] = len(g.get("sessions") or ())
        if not g["cached_reported"]:
            g["cached_tokens"] = None    # not recorded by any row: not 0
        return g

    def spent(g: dict) -> bool:
        # A group of only classifier rows measured nothing this report shows.
        return bool(g["requests"] or g["rate_limited"] or g["timeouts"]
                    or g["child_cpu_rows"])

    models = {k: finish(v) for k, v in by_model.items() if spent(v)}
    roles = {k: finish(v) for k, v in by_role.items() if spent(v)}
    # The denominator covers the same window as the numerator: PRs opened
    # before the cutoff did not cost the tokens counted here.
    prs = (opened_prs(events_root, since_s=since_s)
           if events_root is not None else [])
    totals = finish(_new_group())
    for g in list(models.values()):
        for key in ("requests", "input_tokens", "output_tokens",
                    "tool_calls", "rate_limited", "timeouts"):
            totals[key] += g[key]
        if g["cached_tokens"] is not None:
            if totals["cached_tokens"] is None:
                totals["cached_tokens"] = 0
                totals["cached_reported"] = 0
            totals["cached_tokens"] += g["cached_tokens"]
            totals["cached_reported"] += g["cached_reported"]
        totals["child_cpu_s"] += g["child_cpu_s"]
        totals["child_cpu_rows"] += g["child_cpu_rows"]
    # Distinct sessions over the window, not a sum over models: a session
    # that used two models is one session.
    totals["sessions"] = len({str(r.get("_session") or "") for r in rows}
                             - {""})
    per_pr = None
    if prs:
        w = wave_group
        per_pr = {
            "numerator": "rows whose workflow_id is a wave run",
            "tokens_per_pr": round(
                (w["input_tokens"] + w["output_tokens"]) / len(prs)),
            "core_hours_per_pr": round(
                (w["child_cpu_s"] / 3600.0) / len(prs), 4),
            "model_requests_per_pr": round(w["requests"] / len(prs), 1),
        }
    return {"window_since_s": since_s, "n_rows": len(rows),
            "models": models, "roles": roles, "totals": totals,
            "prs_opened": len(prs), "pr_urls": [p["url"] for p in prs],
            "per_pr": per_pr}


def format_text(data: dict) -> str:
    """Render collect()'s output; every absence stated, none as a zero."""
    lines: list[str] = []
    if not data.get("n_rows"):
        return ("No usage ledger rows in the window. Either nothing ran "
                "since the cutoff, or the store is elsewhere (DELFIN_STATE).")
    totals = data["totals"]
    lines.append(f"Usage ledger, {data['n_rows']} rows since the cutoff "
                 f"({totals['sessions']} sessions).")

    def table(title: str, groups: dict, first_col: str) -> None:
        lines.append("")
        lines.append(title)
        # Widths fit a day of a 100-member swarm (ten-digit token sums);
        # a wider figure still gets one leading space, so two columns
        # never run together into one number.
        kw = min(60, max([26] + [len(k) + 1 for k in groups]))
        header = (f"{first_col:<{kw}}{'req':>7}{'in_tok':>14}{'out_tok':>12}"
                  f"{'cached':>14}{'tools':>7}{'429':>5}{'t/o':>5}"
                  f"{'childCPU_s':>11}")
        lines.append(header)
        lines.append("-" * len(header))
        ordered = sorted(groups.items(),
                         key=lambda kv: (kv[0] == UNATTRIBUTED,
                                         -kv[1]["requests"]))
        for key, g in ordered:
            cached = ("-" if g["cached_tokens"] is None
                      else str(g["cached_tokens"]))
            cpu = (f"{g['child_cpu_s']:.1f}" if g["child_cpu_rows"] else "-")
            lines.append(
                f"{key[:kw - 1]:<{kw}}{g['requests']:>7}"
                f"{' ' + str(g['input_tokens']):>14}"
                f"{' ' + str(g['output_tokens']):>12}{' ' + cached:>14}"
                f"{g['tool_calls']:>7}"
                f"{g['rate_limited']:>5}{g['timeouts']:>5}{cpu:>11}")

    table("Per model:", data["models"], "model")
    table("Per run/member (role when no run is named):", data["roles"],
          "run/member")
    lines.append("")
    lines.append("429/timeouts are failed requests the round retried or "
                 "skipped; childCPU_s is the sessions' waited-for children "
                 "('-' when no session_end row exists).")
    n_pr = data["prs_opened"]
    if n_pr and data.get("per_pr"):
        p = data["per_pr"]
        lines.append(f"Cost per landed change ({n_pr} PR(s) OPENED by the "
                     f"lander; merge is a person's act and not tracked; "
                     f"numerator: rows whose workflow_id is a wave run):")
        lines.append(f"  {p['tokens_per_pr']:,} tokens/PR · "
                     f"{p['core_hours_per_pr']:.4f} core-hours/PR · "
                     f"{p['model_requests_per_pr']} model requests/PR")
    elif not n_pr:
        lines.append("Cost per landed change: no PR opened by the lander in "
                     "the window, so no denominator (not: zero cost).")
    return "\n".join(lines)


def usage_main(*, since_spec: str = "24h", as_json: bool = False,
               events_root: Path | None = None,
               requests_dir: Path | None = None) -> int:
    """The ``swarm usage`` body. Read-only; prints and returns 0."""
    from delfin.agent.round_report import parse_since
    try:
        since_s = parse_since(since_spec or "24h")
    except ValueError as exc:
        print(f"swarm usage: {exc}", file=__import__("sys").stderr)
        return 2
    root = events_root
    if root is None:
        try:
            from . import wave as _wave
            root = _wave.root()
        except Exception as exc:                    # no waves root: no PRs
            print(f"swarm usage: the waves root is unreadable "
                  f"({type(exc).__name__}: {str(exc)[:120]}); PRs opened "
                  f"are unknown, the usage rows still count.",
                  file=__import__("sys").stderr)
            root = None
    data = collect(since_s=since_s, events_root=root,
                   requests_dir=requests_dir)
    if as_json:
        print(json.dumps(data, indent=1, sort_keys=True, default=str))
    else:
        print(format_text(data))
    return 0
