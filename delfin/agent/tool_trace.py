"""Per-session tool-call trace for the DELFIN agent.

Records every tool the agent calls — name, input, truncated output, duration,
ok/error — to ``~/.delfin/tool_traces/<session>.jsonl`` so a turn can be
replayed / audited, and so bug reports ship the exact sequence of actions the
agent took (the missing piece when diagnosing a failed session).

Best-effort and dependency-free: never raises, caps per-entry output and
per-file size, and silently no-ops on any IO error.
"""

from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path
from typing import Any

_DIR = Path.home() / ".delfin" / "tool_traces"
_OUT_CAP = 2000             # chars kept per input/output
# A delegate's report is kept whole: cut at 2000 chars, a bug report showed
# the start of the sub-agent's narration and none of its answer (report
# 20260915-110358).
_REPORT_OUT_CAP = 32_000
#: Tools whose OUTPUT is the thing a later reader needs whole. A test
#: run's result is a verdict with a failure list, and at the ordinary cap
#: about half of the recorded ones were cut mid-JSON and unreadable --
#: measured by the session that built the flake report on them
#: (2026-09-17), which had to count them as unusable rather than guess.
_REPORT_TOOLS = frozenset({"subagent", "subagent_result", "orchestrate",
                           "run_tests"})
_MAX_BYTES = 4 * 1024 * 1024   # trim the file when it grows past this
_KEEP_TAIL = 1500          # lines kept when trimming


def _safe(session: str) -> str:
    s = "".join(c if (c.isalnum() or c in "-_.") else "_"
                for c in (session or "default"))
    return s[:80] or "default"


def trace_path(session: str, *, root: "Path | str" = "") -> Path:
    return Path(root or _DIR) / f"{_safe(session)}.jsonl"


def sessions(*, root: "Path | str" = "") -> list[str]:
    """Every session id with a trace here, newest first.

    Without this a reader has to know the file layout to find the
    sessions, which is how three diagnostic tools ended up walking the
    directory and parsing the JSONL themselves (2026-09-17).
    """
    directory = Path(root or _DIR)
    try:
        files = [f for f in directory.iterdir() if f.suffix == ".jsonl"]
    except OSError:
        return []
    files.sort(key=lambda f: f.stat().st_mtime if f.exists() else 0.0,
               reverse=True)
    return [f.stem for f in files]


def _to_text(v: Any) -> str:
    if isinstance(v, (dict, list)):
        try:
            return json.dumps(v, ensure_ascii=False)
        except Exception:
            return str(v)
    return str(v if v is not None else "")


def record(
    session: str,
    *,
    tool: str,
    tool_input: Any = "",
    output: Any = "",
    duration_ms: int = 0,
    ok: bool = True,
    error: str = "",
    round: int = 0,
) -> None:
    """Append one tool-call entry to the session trace. Never raises."""
    p: "Path | None" = None
    try:
        from .state_paths import ensure_dir, open_append, secure_file
        from .state_paths import write_text as _write_secure
        ensure_dir(_DIR)
        p = trace_path(session)
        # Bound the file: when it gets big, keep only the recent tail.
        try:
            if p.exists() and p.stat().st_size > _MAX_BYTES:
                lines = p.read_text(encoding="utf-8").splitlines()[-_KEEP_TAIL:]
                _write_secure(p, "\n".join(lines) + "\n")
        except Exception:
            pass
        entry = {
            "ts": time.time(),
            "tool": str(tool),
            "input": _to_text(tool_input)[:_OUT_CAP],
            "output": _to_text(output)[:(
                _REPORT_OUT_CAP if str(tool).rsplit("__", 1)[-1] in _REPORT_TOOLS
                else _OUT_CAP)],
            "duration_ms": int(duration_ms),
            "ok": bool(ok),
            "error": str(error or "")[:300],
            "round": int(round),
        }
        # Created 0600 by ``open_append`` rather than chmod'ed afterwards:
        # a chmod after the first write leaves the file group-readable for
        # the length of that write. These files carry raw tool output,
        # commands and paths, and a bug report bundles them, adding
        # group-read on the way out.
        with open_append(p) as f:
            f.write(json.dumps(entry, ensure_ascii=False) + "\n")
        secure_file(p)          # tighten a file that already existed
    except Exception as exc:
        _note_write_failure(session, exc, p)


def _note_write_failure(session: str, exc: BaseException,
                        path: "Path | str | None" = None) -> None:
    """Name a trace file this process cannot write, once per (file, error).

    A trace write is a record of what the agent did; a session that cannot
    write one is a session whose actions are gone, and ``record``'s bare
    ``pass`` made that indistinguishable from a turn that called no tool.
    ``audit_log._note_write_failure`` is the doctrine this follows: a
    blocked ``security_events`` event, named ONCE per destination and error
    type through ``record_once`` (the once-key names what failed) so a full
    disk does not flood the panel it reports into. Never raises -- it
    reports a failure and must not become one.

    The key is the DESTINATION and the error type, as the audit log's is: two
    sessions whose trace directories are the same broken one are one problem,
    and a second, differently broken destination is still named. The detail
    also carries the session, because that is what ``/trace`` and a bug report
    look the record up by.
    """
    destination = str(path) if path is not None else str(trace_path(session))
    try:
        from . import security_events
        security_events.record_once(
            (destination, type(exc).__name__),
            "trace_write_failed", "tool_trace",
            f"the tool trace for session {str(session)[:80]} at {destination}: "
            f"{type(exc).__name__}: {exc}"[:300], blocked=True)
    except Exception:  # best-effort: a notification of a failed write; the tool call it reports on has already run
        pass


def read(session: str, *, last_n: int | None = None,
         root: "Path | str" = "") -> list[dict]:
    """Return the trace entries for ``session`` (optionally the last N).

    ``root`` reads a directory other than this machine's own store --
    another node's traces, a copy taken from an archive. Without it the
    only way to read a trace from anywhere else was to parse the JSONL
    by hand, which three diagnostic tools duly did.
    """
    try:
        lines = trace_path(session, root=root).read_text(
            encoding="utf-8").splitlines()
    except Exception:
        return []
    if last_n:
        lines = lines[-int(last_n):]
    out: list[dict] = []
    for ln in lines:
        try:
            out.append(json.loads(ln))
        except Exception:
            continue
    return out


def call_args(entry: dict) -> dict:
    """The arguments a recorded call was made with, as a mapping.

    An entry stores the call's input as the JSON it was invoked with, so
    every reader that wanted the command, the path or the target had to
    parse it again -- three diagnostic tools did exactly that within one
    afternoon, each in its own way (2026-09-17). The format is left
    alone; this is the reading of it.

    Always a dict: an input that is not a JSON object (a bare string
    from an older recorder) yields {}, and so does anything unreadable.
    """
    if not isinstance(entry, dict):
        return {}
    raw = entry.get("input")
    if isinstance(raw, dict):
        return raw
    if not isinstance(raw, str) or not raw.strip():
        return {}
    try:
        parsed = json.loads(raw)
    except (ValueError, TypeError):
        return {}
    return parsed if isinstance(parsed, dict) else {}


def command_of(entry: dict) -> str:
    """The shell command of a recorded bash-like call, or ""."""
    if not isinstance(entry, dict):
        return ""
    if "bash" not in str(entry.get("tool", "")).lower():
        return ""
    return str(call_args(entry).get("command") or "")


def clear(session: str) -> None:
    try:
        trace_path(session).unlink()
    except Exception:
        pass


def format_summary(entries: list[dict], *, limit: int = 30) -> str:
    """One line per call: ✓/✗ tool(args) → output… (Nms). For /trace + reports."""
    if not entries:
        return "(no tool calls recorded)"
    rows = []
    for e in entries[-limit:]:
        mark = "✓" if e.get("ok", True) else "✗"
        inp = (e.get("input") or "")[:60]
        out = (e.get("error") or e.get("output") or "")[:70].replace("\n", " ")
        dur = e.get("duration_ms", 0)
        rows.append(f"  {mark} {e.get('tool','?')}({inp}) → {out} ({dur}ms)")
    head = f"Tool trace — {len(entries)} call(s)" + (
        f", showing last {limit}" if len(entries) > limit else "")
    return head + ":\n" + "\n".join(rows)


def _percentile(sorted_vals: list[int], q: float) -> int:
    """Nearest-rank percentile of a pre-sorted list (stdlib only)."""
    if not sorted_vals:
        return 0
    k = int(round((q / 100.0) * (len(sorted_vals) - 1)))
    k = max(0, min(len(sorted_vals) - 1, k))
    return sorted_vals[k]


def aggregate_tools(*, dir_path: Path | None = None) -> list[dict]:
    """Per-tool stats across ALL session traces in ``~/.delfin/tool_traces``.

    Turns the rich per-call traces (used today only to diagnose a single
    session) into a cross-session view of where the agent struggles. Returns one
    dict per tool, sorted by call count (most-used first)::

        {tool, calls, errors, error_rate, p50_ms, p95_ms, max_ms, total_ms}

    Read-only + best-effort: never raises; a corrupt line/file is skipped.
    """
    base = Path(dir_path) if dir_path else _DIR
    by_tool: dict[str, dict] = {}
    try:
        files = sorted(base.glob("*.jsonl"))
    except Exception:
        return []
    for fp in files:
        try:
            lines = fp.read_text(encoding="utf-8").splitlines()
        except Exception:
            continue
        for ln in lines:
            try:
                e = json.loads(ln)
            except Exception:
                continue
            tool = str(e.get("tool", "") or "?")
            d = by_tool.setdefault(tool, {"calls": 0, "errors": 0, "durs": []})
            d["calls"] += 1
            if not e.get("ok", True):
                d["errors"] += 1
            try:
                d["durs"].append(int(e.get("duration_ms", 0)))
            except Exception:
                pass
    out: list[dict] = []
    for tool, d in by_tool.items():
        durs = sorted(d["durs"])
        calls = d["calls"] or 1
        out.append({
            "tool": tool,
            "calls": d["calls"],
            "errors": d["errors"],
            "error_rate": d["errors"] / calls,
            "p50_ms": _percentile(durs, 50),
            "p95_ms": _percentile(durs, 95),
            "max_ms": durs[-1] if durs else 0,
            "total_ms": sum(durs),
        })
    out.sort(key=lambda r: r["calls"], reverse=True)
    return out


def aggregate_tool_stats(
    window_days: float = 7,
    *,
    dir_path: Path | None = None,
    now: float | None = None,
    top_n_errors: int = 3,
) -> dict[str, dict]:
    """Windowed per-tool health stats across ALL session traces.

    The telemetry consumer the traces have been missing: answers "which
    tool fails most often, and how?" without hand-grepping JSONL. Returns
    ``{tool: {calls, errors, error_rate, avg_duration_ms,
    top_error_snippets}}`` where ``top_error_snippets`` lists the most
    frequent error texts (truncated) for that tool.

    Only entries whose ``ts`` falls inside the last ``window_days`` count
    (``window_days <= 0`` disables the window); entries without a
    parseable ``ts`` stay visible.  Best-effort: never raises — a corrupt
    line, non-object line, or unreadable file is skipped.
    """
    try:
        base = Path(dir_path) if dir_path else _DIR
        cutoff: float | None = None
        if window_days and float(window_days) > 0:
            cutoff = ((now if now is not None else time.time())
                      - float(window_days) * 86400.0)
        acc: dict[str, dict] = {}
        for fp in sorted(base.glob("*.jsonl")):
            try:
                lines = fp.read_text(encoding="utf-8").splitlines()
            except Exception:
                continue
            for ln in lines:
                try:
                    e = json.loads(ln)
                except Exception:
                    continue
                if not isinstance(e, dict):
                    continue
                if cutoff is not None:
                    try:
                        if float(e["ts"]) < cutoff:
                            continue
                    except (KeyError, TypeError, ValueError):
                        pass                    # no/bad ts → keep visible
                tool = str(e.get("tool") or "?")
                d = acc.setdefault(tool, {
                    "calls": 0, "errors": 0,
                    "dur_sum": 0, "dur_n": 0, "errs": Counter(),
                })
                d["calls"] += 1
                try:
                    d["dur_sum"] += int(e.get("duration_ms") or 0)
                    d["dur_n"] += 1
                except (TypeError, ValueError):
                    pass
                if not e.get("ok", True):
                    d["errors"] += 1
                    snip = str(e.get("error") or "").strip()[:120]
                    if snip:
                        d["errs"][snip] += 1
        out: dict[str, dict] = {}
        for tool, d in acc.items():
            calls = d["calls"]
            out[tool] = {
                "calls": calls,
                "errors": d["errors"],
                "error_rate": (d["errors"] / calls) if calls else 0.0,
                "avg_duration_ms": (int(round(d["dur_sum"] / d["dur_n"]))
                                    if d["dur_n"] else 0),
                "top_error_snippets": [s for s, _ in
                                       d["errs"].most_common(top_n_errors)],
            }
        return out
    except Exception:
        return {}


def format_tool_stats(rows: list[dict], *, limit: int = 40) -> str:
    """Human table for ``/agents tools``: tool | calls | err% | p50 | p95 | max."""
    if not rows:
        return ("(no tool traces recorded yet — run a few agent turns first; "
                "traces live in ~/.delfin/tool_traces/)")
    total_calls = sum(r["calls"] for r in rows)
    total_err = sum(r["errors"] for r in rows)
    pct = (total_err / total_calls * 100) if total_calls else 0.0
    lines = [
        f"Tool usage across all sessions — {total_calls} calls, "
        f"{total_err} errors ({pct:.0f}%):",
        "",
        f"  {'tool':<22}{'calls':>7}{'err%':>6}{'p50ms':>8}{'p95ms':>8}{'maxms':>9}",
    ]
    for r in rows[:limit]:
        # Strip the noisy ``mcp__<server>__`` prefix for display (the user finds
        # it too verbose) — aggregation still keys on the full name.
        name = r["tool"]
        if name.startswith("mcp__"):
            name = name.split("__")[-1]
        lines.append(
            f"  {name[:22]:<22}{r['calls']:>7}{r['error_rate']*100:>5.0f}%"
            f"{r['p50_ms']:>8}{r['p95_ms']:>8}{r['max_ms']:>9}")
    if len(rows) > limit:
        lines.append(f"  … and {len(rows) - limit} more tool(s)")
    return "\n".join(lines)


def format_panel_html(entries: list[dict], *, limit: int = 12) -> str:
    """Compact HTML feed of the most-recent tool calls for the dashboard's live
    tool-trace panel — newest first, ✓/✗ glyph, tool name, short input, dur.
    Empty string when there are no calls (panel hides itself)."""
    from html import escape as _esc
    if not entries:
        return ""
    rows = []
    for e in entries[-limit:][::-1]:          # newest first
        ok = bool(e.get("ok", True))
        glyph, colour = ("✓", "#2e7d32") if ok else ("✗", "#c62828")
        tool = _esc(str(e.get("tool", "?")))
        inp = _esc(_to_text(e.get("input", ""))[:48])
        dur = int(e.get("duration_ms") or 0)
        dur_s = f"{dur / 1000:.1f}s" if dur >= 1000 else f"{dur}ms"
        rows.append(
            "<div style='font-family:monospace;font-size:11px;white-space:nowrap;"
            "overflow:hidden;text-overflow:ellipsis;'>"
            f"<span style='color:{colour};'>{glyph}</span> "
            f"<b>{tool}</b> <span style='color:#888;'>{inp}</span> "
            f"<span style='color:#aaa;'>· {dur_s}</span></div>"
        )
    head = (f"<div style='font-size:11px;color:#546e7a;'>"
            f"<b>🔧 Tools</b> · {len(entries)} call(s)</div>")
    return (head + "<div style='max-height:118px;overflow-y:auto;"
            "border:1px solid #2a2a2a;border-radius:4px;padding:2px 6px;"
            "margin-top:2px;'>" + "".join(rows) + "</div>")


__all__ = ["record", "read", "clear", "trace_path", "format_summary",
           "format_panel_html", "aggregate_tools", "aggregate_tool_stats",
           "format_tool_stats"]
