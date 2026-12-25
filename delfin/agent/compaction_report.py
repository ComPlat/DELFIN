"""What survives a compaction, measured over the records that already exist.

A read-only report over the compaction records given by path (``--logs``),
joined with the session records given by path (``--sessions``):

(a) per loss category, the share of facts LOST across all compactions, with a
    Wilson 95% interval.  Both vocabularies the writer already records are
    reported, and nothing is re-scored here: the records carry
    ``compaction_log.compare_loss``'s per-category counts under ``lost`` and
    ``compaction_quality.quality_report``'s keep-list under
    ``keep_list_loss`` (compaction_log.py:103-125), so this module only sums
    the counts the writer measured.
(b) the context budget at each compaction: ``tokens_before`` against the
    model's capped window (``context_window.capped_window``, the same number
    the engine budgets against), and compactions per task-hour, per model,
    where the task time is the sum of the session's recorded turn time.
(c) the share of turns that ended on a context-length error, per model, from
    the session records -- the engine's own classifier
    (``transport_retry._is_context_length_error``) applied to the error the
    turn record carries (and its recorded ``context_overflow`` label,
    engine.py:4546).

Read-only: it opens files and prints.  Every store is resolved from the path
the caller gave, never from ``~/.delfin`` unless that is what was passed.

Know what is NOT here: ``open tasks`` and ``numbers`` are named in the build
brief as loss categories, but no writer records a loss count for them.  The
compaction record keeps ``state_block_sections`` (heading -> line count)
only; there is no denominator to divide by, and a category invented here
would report a share over a number nobody measured.  The two vocabularies
that ARE measured are the ones printed.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable

#: Upper bound on one record file a scan will read (bytes).  A log this large
#: is skipped and named in the report, never read into memory unbounded.
_MAX_FILE_BYTES = 8 * 1024 * 1024
#: Upper bound on the number of files one scan will open.
_MAX_FILES = 2000
#: Upper bound on the compaction rows carried in the JSON report's list.
_MAX_BUDGET_ROWS = 1000

UNKNOWN_MODEL = "(unknown)"


# ---------------------------------------------------------------------------
# reading the records by path (bounded, fail closed)
# ---------------------------------------------------------------------------

def _jsonl(path: Path) -> tuple[list[dict], int]:
    """``(records, unreadable_lines)`` for one JSONL file.

    Reuses ``session_audit._read_jsonl_lines`` -- the one reader that skips a
    torn line and keeps the rest -- and counts what it skipped, so a damaged
    record is reported as a number rather than quietly vanishing.
    """
    try:
        if path.stat().st_size > _MAX_FILE_BYTES:
            return [], -1
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return [], -1
    from .session_audit import _read_jsonl_lines
    records = [rec for _, rec in _read_jsonl_lines(path)]
    nonblank = sum(1 for ln in text.splitlines() if ln.strip())
    return records, max(0, nonblank - len(records))


def _load_compactions(logs: str | Path) -> tuple[list[dict], dict]:
    """Every compaction record under ``logs`` (a dir of *.jsonl, or one file)."""
    info: dict[str, Any] = {"dir": str(logs), "files": 0, "records": 0,
                            "unreadable_lines": 0, "skipped": []}
    base = Path(logs).expanduser()
    if not base.exists():
        info["error"] = f"compaction logs path does not exist: {base}"
        return [], info
    if base.is_file():
        paths = [base]
    else:
        paths = []
        for p in sorted(base.rglob("*.jsonl")):
            if p.is_symlink() or not p.is_file():
                info["skipped"].append(str(p))
                continue
            paths.append(p)
            if len(paths) >= _MAX_FILES:
                info["skipped"].append("further files over the file cap")
                break
    records: list[dict] = []
    for p in paths:
        recs, bad = _jsonl(p)
        if bad < 0:
            info["skipped"].append(str(p))
            continue
        info["files"] += 1
        info["unreadable_lines"] += bad
        for rec in recs:
            if isinstance(rec, dict) and "ts" in rec:
                records.append(rec)
    records.sort(key=lambda r: float(r.get("ts") or 0.0))
    info["records"] = len(records)
    info["sessions"] = len({str(r.get("session") or "") for r in records})
    return records, info


# ---------------------------------------------------------------------------
# (a) per-category loss share with Wilson intervals
# ---------------------------------------------------------------------------

def _share(n_lost: int, total: int) -> dict:
    """``n_lost / total`` with the benchmark's Wilson 95% interval."""
    from .benchmark import wilson_interval
    if total <= 0:
        return {"n_lost": int(n_lost), "total": int(total), "share": None,
                "ci_low": None, "ci_high": None}
    lo, hi = wilson_interval(int(n_lost), int(total))
    return {"n_lost": int(n_lost), "total": int(total),
            "share": n_lost / total, "ci_low": lo, "ci_high": hi}


def _loss_shares(records: Iterable[dict]) -> dict:
    """Pool every record's measured loss counts, per category."""
    from .compaction_log import LOSS_CATEGORIES
    from .compaction_quality import category_names
    machine = {c: [0, 0] for c in LOSS_CATEGORIES}
    keep = {c: [0, 0, False] for c in category_names()}
    n_lost_rec = n_keep_rec = 0
    for rec in records:
        lost = rec.get("lost")
        if isinstance(lost, dict):
            n_lost_rec += 1
            for c in LOSS_CATEGORIES:
                e = lost.get(c)
                if not isinstance(e, dict):
                    continue
                total = e.get("total")
                total = total if isinstance(total, int) else 0
                nl = e.get("n_lost")
                if not isinstance(nl, int):
                    # A record written before n_lost existed: the name count
                    # is a floor (the writer truncates the list at ten).
                    nl = len([x for x in (e.get("lost") or [])
                              if isinstance(x, str)])
                machine[c][0] += max(0, nl)
                machine[c][1] += max(0, total)
        kl = rec.get("keep_list_loss")
        if isinstance(kl, dict):
            n_keep_rec += 1
            for c in keep:
                e = kl.get(c)
                if not isinstance(e, dict):
                    continue
                kept = e.get("kept")
                kept = kept if isinstance(kept, int) else 0
                lc = e.get("lost_count")
                if isinstance(lc, int):
                    nl = lc
                else:
                    nl = len([x for x in (e.get("lost") or [])
                              if isinstance(x, str)])
                    if nl >= 5:
                        # The writer keeps at most five lost names: the
                        # count is a floor, never a measured maximum.
                        keep[c][2] = True
                keep[c][0] += max(0, nl)
                keep[c][1] += max(0, kept) + max(0, nl)
    return {
        "machine": {c: _share(machine[c][0], machine[c][1])
                    for c in LOSS_CATEGORIES},
        "keep_list": {c: {**_share(keep[c][0], keep[c][1]),
                          "n_lost_is_floor": keep[c][2]}
                      for c in keep},
        "records_with_lost": n_lost_rec,
        "records_with_keep_list": n_keep_rec,
    }


# ---------------------------------------------------------------------------
# (b) budget and (c) overflow from the session records
# ---------------------------------------------------------------------------

def _session_model(sid: str, metrics: dict, sessions: dict,
                   events: dict) -> str:
    recs, _ = _jsonl(metrics[sid]) if sid in metrics else ([], 0)
    counts: dict[str, int] = {}
    for r in recs:
        m = str(r.get("model") or "").strip()
        if m:
            counts[m] = counts.get(m, 0) + 1
    if counts:
        return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
    if sid in sessions:
        try:
            doc = json.loads(sessions[sid].read_text(encoding="utf-8"))
            if isinstance(doc, dict):
                m = str(doc.get("model") or "").strip()
                if m:
                    return m
        except (OSError, ValueError):
            pass
    if sid in events:
        found = ""
        for _, ev in _safe_events(events[sid]):
            if ev.get("type") == "session.info":
                m = str(ev.get("model") or "").strip()
                if m:
                    found = m
        return found
    return ""


def _safe_events(path: Path) -> list[tuple[int, dict]]:
    try:
        if path.stat().st_size > _MAX_FILE_BYTES:
            return []
    except OSError:
        return []
    from .session_audit import _read_jsonl_lines
    return _read_jsonl_lines(path)


def _is_context_overflow(text: str) -> bool:
    """The engine's classifier, plus the label the engine recorded itself.

    ``engine.py:4546`` sets ``_etype = "context_overflow"`` and writes
    ``"context_overflow: <exc>"`` into the turn record; a record from before
    that label still carries the vendor message, which
    ``transport_retry._is_context_length_error`` recognises.
    """
    t = str(text or "").strip()
    if not t:
        return False
    if t.startswith("context_overflow"):
        return True
    from .transport_retry import _is_context_length_error
    return bool(_is_context_length_error(RuntimeError(t)))


def _collect_sessions(sessions_dir: str | Path) -> dict:
    """Model per session, turns (model, overflow) and task time per model.

    ``session_audit.discover`` classifies the store by content (turn metrics,
    saved sessions, service event logs), skips symlinks and caps file size --
    the same reader the behaviour watcher uses.
    """
    from .session_audit import discover
    base = Path(sessions_dir).expanduser()
    if not base.is_dir():
        return {"error": f"sessions path is not a directory: {base}"}
    store = discover(base)
    metrics = store.get("metrics") or {}
    sessions = store.get("sessions") or {}
    events = store.get("events") or {}

    session_models: dict[str, str] = {}
    turns: list[tuple[str, bool]] = []
    task_ms: dict[str, int] = {}
    sources = {"turn_metrics_rows": 0, "event_turn_ended": 0,
               "saved_session_spans": 0}

    for sid, path in sorted(metrics.items()):
        rows, _ = _jsonl(path)
        model = _session_model_quick(rows) or _saved_model(sessions, sid) \
            or _event_model(events, sid)
        session_models[sid] = model
        label = model or UNKNOWN_MODEL
        found_turn = False
        for r in rows:
            m = str(r.get("model") or "").strip() or label
            turns.append((m or UNKNOWN_MODEL, _is_context_overflow(r.get("error"))))
            sources["turn_metrics_rows"] += 1
            found_turn = True
            try:
                ms = int(r.get("total_ms") or 0)
            except (TypeError, ValueError):
                ms = 0
            if ms > 0:
                task_ms[m or UNKNOWN_MODEL] = task_ms.get(m or UNKNOWN_MODEL, 0) + ms
        if not found_turn:
            _add_session_span(sessions, sid, label, task_ms, sources)

    for sid in sorted(set(sessions) - set(metrics)):
        model = _saved_model(sessions, sid) or _event_model(events, sid)
        session_models[sid] = model
        label = model or UNKNOWN_MODEL
        if sid in events:
            ev_turns = _event_turns(events[sid])
            if ev_turns:
                for err in ev_turns:
                    turns.append((label, _is_context_overflow(err)))
                    sources["event_turn_ended"] += 1
                continue
        _add_session_span(sessions, sid, label, task_ms, sources)

    for sid in sorted(set(events) - set(metrics) - set(sessions)):
        model = _event_model(events, sid)
        session_models[sid] = model
        label = model or UNKNOWN_MODEL
        for err in _event_turns(events[sid]):
            turns.append((label, _is_context_overflow(err)))
            sources["event_turn_ended"] += 1

    return {"session_models": session_models, "turns": turns,
            "task_ms": task_ms, "sources": sources,
            "stores": {"metrics": len(metrics), "sessions": len(sessions),
                       "events": len(events),
                       "skipped": len(store.get("skipped") or [])}}


def _session_model_quick(rows: list[dict]) -> str:
    counts: dict[str, int] = {}
    for r in rows:
        m = str(r.get("model") or "").strip()
        if m:
            counts[m] = counts.get(m, 0) + 1
    if not counts:
        return ""
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def _saved_model(sessions: dict, sid: str) -> str:
    if sid not in sessions:
        return ""
    try:
        doc = json.loads(sessions[sid].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    if isinstance(doc, dict):
        return str(doc.get("model") or "").strip()
    return ""


def _event_model(events: dict, sid: str) -> str:
    if sid not in events:
        return ""
    found = ""
    for _, ev in _safe_events(events[sid]):
        if ev.get("type") == "session.info":
            m = str(ev.get("model") or "").strip()
            if m:
                found = m
    return found


def _event_turns(path: Path) -> list[str]:
    """The ``error`` of each ``turn.ended`` event (empty when it ended clean)."""
    out: list[str] = []
    for _, ev in _safe_events(path):
        if ev.get("type") == "turn.ended":
            out.append(str(ev.get("error") or ""))
    return out


def _add_session_span(sessions: dict, sid: str, label: str,
                      task_ms: dict[str, int], sources: dict) -> None:
    """A saved session with no turn rows: wall span as its task time."""
    if sid not in sessions:
        return
    try:
        doc = json.loads(sessions[sid].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return
    if not isinstance(doc, dict):
        return
    try:
        a = float(doc.get("created_at") or 0)
        b = float(doc.get("updated_at") or 0)
    except (TypeError, ValueError):
        return
    if a > 0 and b > a:
        task_ms[label] = task_ms.get(label, 0) + int((b - a) * 1000)
        sources["saved_session_spans"] += 1


def _windows(models: Iterable[str]) -> dict[str, int | None]:
    """Capped context window per model, from the product's own resolution."""
    from . import model_capabilities as _mc
    from .context_window import capped_window
    out: dict[str, int | None] = {}
    for m in models:
        if not m or m == UNKNOWN_MODEL:
            out[m] = None
            continue
        try:
            caps = _mc.resolve("", m, allow_live=False)
            raw = int(getattr(caps, "context_window", 0) or 0)
            out[m] = int(capped_window(raw)) if raw > 0 else None
        except Exception:
            out[m] = None
    return out


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    from statistics import median
    return float(median(values))


# ---------------------------------------------------------------------------
# collection
# ---------------------------------------------------------------------------

def collect(logs: str | Path, sessions: str | Path | None = None) -> dict:
    """Build the whole report dict.  ``logs`` is required; ``sessions`` optional."""
    records, log_info = _load_compactions(logs)
    data: dict[str, Any] = {
        "ok": not log_info.get("error"),
        "error": log_info.get("error", ""),
        "logs": log_info,
        "sessions": {},
        "loss": _loss_shares(records),
        "budget": {},
        "overflow": {},
        "warnings": [],
    }
    if not data["ok"]:
        return data
    if log_info.get("unreadable_lines"):
        data["warnings"].append(
            f"{log_info['unreadable_lines']} unreadable line(s) in the compaction "
            "logs were skipped")
    if log_info.get("skipped"):
        data["warnings"].append(
            f"{len(log_info['skipped'])} file(s) skipped (symlink, cap or "
            "unreadable)")

    sess: dict = {}
    if sessions:
        sess = _collect_sessions(sessions)
        if sess.get("error"):
            data["ok"] = False
            data["error"] = sess["error"]
            return data
    session_models = sess.get("session_models") or {}
    task_ms = sess.get("task_ms") or {}
    turns = sess.get("turns") or []
    data["sessions"] = {"dir": str(sessions) if sessions else "",
                        "error": "",
                        "sources": sess.get("sources") or {},
                        "stores": sess.get("stores") or {}}

    # -- (b) budget --------------------------------------------------------
    models_needed = set(session_models.values())
    models_needed |= {str(r.get("session") or "") for r in records
                      if False}
    models_needed.discard("")
    windows = _windows(models_needed)

    rows: list[dict] = []
    per_model: dict[str, dict] = {}

    def _pm(model: str) -> dict:
        return per_model.setdefault(model, {
            "compactions": 0, "n_budget": 0, "task_hours": 0.0,
            "compactions_per_hour": None, "median_ratio": None,
            "min_ratio": None, "max_ratio": None, "_ratios": []})

    for rec in records:
        sid = str(rec.get("session") or "")
        model = session_models.get(sid, "") if sessions else ""
        label = model or UNKNOWN_MODEL
        pm = _pm(label)
        pm["compactions"] += 1
        tb = rec.get("tokens_before")
        try:
            tb = int(tb) if tb is not None else None
        except (TypeError, ValueError):
            tb = None
        window = windows.get(model) if model else None
        ratio = (tb / window) if (tb is not None and window) else None
        pm["n_budget"] += 1 if tb is not None else 0
        if ratio is not None:
            pm["_ratios"].append(ratio)
        rows.append({"session": sid, "ts": rec.get("ts"), "model": label,
                     "tokens_before": tb, "window": window,
                     "ratio": ratio})

    if sessions:
        for m, ms in task_ms.items():
            label = m or UNKNOWN_MODEL
            _pm(label)["task_hours"] = ms / 3_600_000.0

    all_ratios: list[float] = []
    for label, pm in per_model.items():
        ratios = sorted(pm.pop("_ratios"))
        all_ratios.extend(ratios)
        pm["median_ratio"] = _median(ratios)
        pm["min_ratio"] = ratios[0] if ratios else None
        pm["max_ratio"] = ratios[-1] if ratios else None
        hours = pm["task_hours"]
        pm["compactions_per_hour"] = (
            (pm["compactions"] / hours) if hours > 0 else None)

    all_sorted = sorted(all_ratios)
    data["budget"] = {
        "n_compactions": len(records),
        "n_with_tokens_before": sum(1 for r in rows
                                    if r["tokens_before"] is not None),
        "n_with_ratio": len(all_sorted),
        "median_ratio": _median(all_sorted),
        "min_ratio": all_sorted[0] if all_sorted else None,
        "max_ratio": all_sorted[-1] if all_sorted else None,
        "per_model": per_model,
        "records": rows[:_MAX_BUDGET_ROWS],
        "records_truncated": len(rows) > _MAX_BUDGET_ROWS,
        "windows": windows,
    }

    # -- (c) context overflow ----------------------------------------------
    overflow_per: dict[str, dict] = {}
    total_turns = 0
    for model, is_ovf in turns:
        label = model or UNKNOWN_MODEL
        slot = overflow_per.setdefault(label, {"turns": 0, "context_overflow": 0})
        slot["turns"] += 1
        slot["context_overflow"] += 1 if is_ovf else 0
        total_turns += 1
    for label, slot in overflow_per.items():
        slot.update(_share(slot["context_overflow"], slot["turns"]))
    n_ovf = sum(1 for _, o in turns if o)
    data["overflow"] = {
        "turns": total_turns,
        "context_overflow": n_ovf,
        "share": _share(n_ovf, total_turns),
        "per_model": overflow_per,
        "measured": bool(sessions),
    }
    if not sessions:
        data["warnings"].append(
            "no --sessions directory: task-hours, per-model budget and the "
            "context-overflow share were not measured")
    return data


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------

def _fmt_share(d: dict) -> str:
    if d.get("share") is None:
        return f"{d.get('n_lost', 0):>4} / {d.get('total', 0):<4}   n/a"
    return (f"{d['n_lost']:>4} / {d['total']:<4}   "
            f"{d['share']:.3f}  [{d['ci_low']:.3f}, {d['ci_high']:.3f}]")


def format_table(data: dict) -> str:
    """One readable report from the dict :func:`collect` returns."""
    if not data.get("ok"):
        return f"compaction report: {data.get('error') or 'failed'}"
    lines: list[str] = []
    logs = data.get("logs") or {}
    lines.append("Compaction survival report")
    lines.append(
        "  logs:     {d}  ({f} file(s), {r} record(s), {s} session(s))".format(
            d=logs.get("dir", ""), f=logs.get("files", 0),
            r=logs.get("records", 0), s=logs.get("sessions", 0)))
    sess = data.get("sessions") or {}
    if sess.get("dir"):
        lines.append(f"  sessions: {sess.get('dir')}")
    else:
        lines.append("  sessions: (none given)")

    loss = data.get("loss") or {}
    lines.append("")
    lines.append("(a) facts lost per category, pooled over all compactions "
                 "(Wilson 95% CI)")
    lines.append("  machine categories (compaction_log.compare_loss):")
    for cat, d in (loss.get("machine") or {}).items():
        lines.append(f"    {cat:<14} {_fmt_share(d)}")
    lines.append("  keep-list categories (compaction_quality.quality_report):")
    for cat, d in (loss.get("keep_list") or {}).items():
        floor = " (floor)" if d.get("n_lost_is_floor") else ""
        lines.append(f"    {cat:<14} {_fmt_share(d)}{floor}")

    budget = data.get("budget") or {}
    lines.append("")
    lines.append("(b) context budget at each compaction: tokens_before / "
                 "capped window")
    if budget.get("median_ratio") is None:
        lines.append("    (no ratio measured)")
    else:
        lines.append(
            "    n={n}  median={m:.3f}  range={lo:.3f}..{hi:.3f}".format(
                n=budget.get("n_with_ratio", 0),
                m=budget["median_ratio"],
                lo=budget.get("min_ratio") or 0.0,
                hi=budget.get("max_ratio") or 0.0))
    per = budget.get("per_model") or {}
    if per:
        lines.append("    per model:")
        lines.append("      model                 compactions  "
                     "task_h  per_h   median_ratio")
        for model, pm in per.items():
            rate = pm.get("compactions_per_hour")
            med = pm.get("median_ratio")
            lines.append(
                "      {m:<22} {c:>10}  {h:>7.2f}  {r:<6}  {md}".format(
                    m=model, c=pm.get("compactions", 0),
                    h=float(pm.get("task_hours") or 0.0),
                    r="n/a" if rate is None else f"{rate:.2f}",
                    md="n/a" if med is None else f"{med:.3f}"))

    ovf = data.get("overflow") or {}
    lines.append("")
    lines.append("(c) turns ending on a context-length error, per model")
    if not ovf.get("measured"):
        lines.append("    (no sessions directory: not measured)")
    else:
        lines.append(
            f"    all turns: {ovf.get('context_overflow', 0)} / "
            f"{ovf.get('turns', 0)}  share="
            + (f"{ovf['share']['share']:.3f}"
               if ovf.get("share", {}).get("share") is not None else "n/a"))
        for model, d in (ovf.get("per_model") or {}).items():
            share = d.get("share")
            lines.append(
                f"    {model:<22} {d.get('context_overflow', 0):>4} / "
                f"{d.get('turns', 0):<4} "
                + (f"{share:.3f}  [{d['ci_low']:.3f}, {d['ci_high']:.3f}]"
                   if share is not None
                   else "n/a"))

    for w in data.get("warnings") or []:
        lines.append("")
        lines.append(f"note: {w}")
    return "\n".join(lines)


def render(logs: str | Path, sessions: str | Path | None = None,
           *, as_json: bool = False) -> tuple[int, str]:
    """``(exit_code, text)`` for the CLI; never raises on a missing path."""
    data = collect(logs, sessions)
    if not data.get("ok"):
        return 2, f"compaction report: {data.get('error')}"
    if as_json:
        return 0, json.dumps(data, indent=1, sort_keys=True)
    return 0, format_table(data)


# ---------------------------------------------------------------------------
# CLI wiring (called from cli.build_parser)
# ---------------------------------------------------------------------------

def configure_parser(sub: Any) -> Any:
    """Register ``compaction report`` on the agent parser's sub-parsers."""
    p = sub.add_parser(
        "compaction",
        help="Read-only: what survives a compaction, the context budget it "
             "ran against, and the turns a full context ended")
    psub = p.add_subparsers(dest="compaction_action", required=True)
    rep = psub.add_parser(
        "report",
        help="Per-category loss share (Wilson CI), tokens_before / capped "
             "window and compactions per task-hour, and the context-length "
             "error share per model, from the records at the given paths")
    rep.add_argument(
        "--logs", default="", metavar="DIR",
        help="Directory of compaction-log JSONL files "
             "(e.g. ~/.delfin/compaction_log)")
    rep.add_argument(
        "--sessions", default="", metavar="DIR",
        help="Directory of session records (turn metrics, saved sessions, "
             "service event logs); optional")
    rep.add_argument(
        "--json", action="store_true", dest="compaction_json",
        help="Print the report as JSON instead of a table")
    rep.set_defaults(func=handler)
    return p


def handler(args: Any) -> int:
    """The ``compaction report`` command body: print the report, return 0/2."""
    logs = str(getattr(args, "logs", "") or "").strip()
    if not logs:
        print("compaction report: --logs DIR is required", file=sys.stderr)
        return 2
    sessions = str(getattr(args, "sessions", "") or "").strip() or None
    code, text = render(logs, sessions,
                        as_json=bool(getattr(args, "compaction_json", False)))
    if code != 0:
        print(text, file=sys.stderr)
        return code
    print(text)
    return 0
