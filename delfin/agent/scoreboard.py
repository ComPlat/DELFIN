"""Whether the base holds: one table of what the stores already recorded.

Three existing stores answer three different questions about the agent's
own turns, and nothing joined them per model:

``outcome_history.jsonl`` (:mod:`outcome_tracker`)
    One row per finished cycle, with ``model``, ``verdict`` and
    ``error_type``. This is the only store that carries ``empty_turn``
    (the engine writes it at ``engine.record_cycle_outcome(...,
    error_type="empty_turn")``) and the only one with a per-TURN failure
    verdict. Population: every mode that calls ``record_cycle_outcome`` --
    dashboard cycles, the CLI's session end, the scheduler daemon -- and
    the rows of a provider refusal are filtered out by
    ``outcome_tracker.is_task_outcome``. A turn that never reached that
    call is not in it.
``agent_metrics.jsonl`` (:mod:`agent_metrics`)
    The Dashboard's and the REPL's turn writer, with ``silent_exit``,
    ``cooperative_stop`` and the attribution columns
    (``agent_role``/``subagent_name``). Population: the surfaces that call
    ``record_turn``/``record_chat_turn`` -- NOT the same set as above. Its
    ``silent_exit`` means "a turn that ended without an answer" and, on the
    chat path, is computed by ``turn_outcome.ended_without_an_answer`` --
    the same function the benchmark's ``silent_end`` uses. The dashboard's
    footer writes the same column from what IT has (the two chunk lists, no
    error), so it is narrower: a comparison of these two writers' columns
    compares two rules, not one. Reported beside its own row count, never
    divided by the other store's turn count.
``session_reports/<sid>.manifest.json`` (:mod:`run_manifest`)
    One record per SESSION, whose ``run.termination`` is the engine's own
    ``last_turn_stop_reason`` -- the last turn's. This is the ONLY place
    ``no_progress_loop`` and ``consecutive_identical_errors`` survive:
    ``turn_outcome.classify`` folds both into the generic ``"error"``
    (``turn_outcome._ENGINE_STOP``), so every per-turn store records them
    as nothing more specific. They are therefore reported per SESSION, in
    a column named for it. Reading them as turn counts would be one
    session's last turn standing in for every turn it ran.

Rejected: adding a fourth store. The rows above are already written on
every turn; a scoreboard that needed a new writer would report only the
turns that ran after it shipped, and the question is about the turns that
already ran.

Counts only. No task text, no tool output, no message contents enter this
module: every field read is a count, an identifier of a model/role, or an
error class name.

Usage: ``delfin-agent scoreboard [--since 7d] [--json]``.
"""

from __future__ import annotations

import json
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable

from .outcome_tracker import is_task_outcome

#: The window the report covers when ``--since`` is not given. A week: long
#: enough to hold a working session's worth of turns on a quiet project,
#: short enough that a model's behaviour still describes the model.
DEFAULT_WINDOW_S = 7 * 86_400.0

#: The stop reasons the engine sets that a per-turn store does not keep,
#: mapped to the column name the report uses. Only the ones with a
#: dedicated counter are listed; every other termination is counted in
#: ``other_terminations`` so nothing silently disappears.
LOOP_STOP_REASONS: dict[str, str] = {
    "no_progress_loop": "no_progress_loop",
    "consecutive_identical_errors": "identical_rounds",
}

#: What a turn that ran as nobody in particular is counted as. The
#: attribution columns are null for the generalist, and a table cell
#: reading ``-`` would look like missing data instead of the answer.
GENERALIST = "(generalist)"


# ---------------------------------------------------------------------------
# Store paths -- read through their owning modules, never hard-coded
# ---------------------------------------------------------------------------

def _outcome_path() -> Path:
    from . import outcome_tracker
    return Path(outcome_tracker._DEFAULT_PATH)


def _metrics_path() -> Path:
    from . import agent_metrics
    return Path(agent_metrics._LOG_PATH)


def _manifests_dir() -> Path:
    from . import session_report
    return Path(session_report._report_dir())


def _under_root(path: Path) -> bool:
    """Whether ``path`` sits inside the state root the report reads.

    The three stores are resolved through the modules that own them, and one
    of those paths is fixed at import time: ``agent_metrics._LOG_PATH`` is
    bound to the home directory before any ``DELFIN_STATE`` is read, so a
    run under a redirected root has one store on another tree. Reading it
    anyway would mix another state root's rows into this table; refusing it
    silently would print a confident zero over a store nobody looked at.
    So the location decides, and the caller is told which store it left
    alone -- the report names it and its columns are 0 because nobody
    looked, which is then the truth.

    A path that cannot be resolved is treated as inside: an OSError about
    where a store would be says nothing about whether it may be read.
    """
    try:
        from .state_paths import state_root
        root = Path(state_root()).resolve()
        return str(Path(path).resolve()).startswith(str(root) + "/")
    except Exception:
        return True


def _outcome_ts(row: dict) -> float:
    """``CycleOutcome.timestamp`` is an ISO string, not an epoch.

    It is written by :func:`datetime.isoformat`, so ``float()`` on it
    raises. A row whose stamp cannot be read is placed OUTSIDE the window:
    counting it would be a turn attributed to a time nobody recorded.
    """
    raw = str(row.get("timestamp") or "").strip()
    if not raw:
        return 0.0
    try:
        return datetime.fromisoformat(raw).timestamp()
    except (TypeError, ValueError):
        return 0.0


def _float_ts(value: Any) -> float:
    try:
        return float(value or 0.0)
    except (TypeError, ValueError):
        return 0.0


def _jsonl(path: Path) -> Iterable[dict]:
    """Every readable JSON object in ``path``; a broken line is skipped."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return []
    out = []
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if isinstance(row, dict):
            out.append(row)
    return out


# ---------------------------------------------------------------------------
# Collection
# ---------------------------------------------------------------------------

def _new_model() -> dict[str, Any]:
    return {
        # -- outcome_history: per TURN, with a verdict and an error class
        "turns": 0,
        "passed": 0,
        "failed": 0,
        "error_types": {},
        # -- agent_metrics: per TURN, its own population
        "metric_rows": 0,
        "silent_ends": 0,
        "cooperative_stops": 0,
        # -- manifests: per SESSION, the last turn's termination
        "sessions": 0,
        "no_progress_loop": 0,
        "identical_rounds": 0,
        "other_terminations": 0,
        "unterminated_sessions": 0,
        # -- who the turns ran as
        "roles": {},
    }


def collect(*, since_s: float = DEFAULT_WINDOW_S) -> dict[str, Any]:
    """Aggregate the three stores over the window ending now.

    The stores are resolved through the modules that own them, so a test
    (or a run) that redirects ``agent_metrics._LOG_PATH`` or points
    ``DELFIN_STATE`` at another root is read, not overruled.

    Never raises on a missing, empty or corrupt store: an absent store
    yields zero rows and is NAMED in ``sources``, so an empty table says
    "nothing was recorded" instead of looking like a clean run.
    """
    cut = time.time() - float(since_s or DEFAULT_WINDOW_S)
    models: dict[str, dict[str, Any]] = {}
    sources: dict[str, int] = {"outcomes": 0, "metric_rows": 0, "manifests": 0}
    unreadable_stamps = 0
    # Which stores this report may read, decided before a row of any of
    # them is opened. See ``_under_root``: one path in this tree is fixed
    # at import time, so a run under a redirected state root would
    # otherwise count another root's rows while the note below says it
    # looked at nothing. Skipped here, named below -- one decision, so the
    # table and the warning cannot disagree.
    outside = [label for label, path in
               (("agent_metrics.jsonl", _metrics_path()),
                ("outcome_history.jsonl", _outcome_path()),
                ("session_reports", _manifests_dir()))
               if not _under_root(path)]
    read_outcomes = "outcome_history.jsonl" not in outside
    read_metrics = "agent_metrics.jsonl" not in outside
    read_manifests = "session_reports" not in outside

    def row(model: str) -> dict[str, Any]:
        key = str(model or "").strip() or "unknown"
        if key not in models:
            models[key] = _new_model()
        return models[key]

    # -- per turn: verdict + error class -----------------------------------
    for rec in (_jsonl(_outcome_path()) if read_outcomes else ()):
        ts = _outcome_ts(rec)
        if not ts:
            unreadable_stamps += 1
            continue
        if ts < cut:
            continue
        if not is_task_outcome(rec.get("error_type")):
            # A provider refusal before any work. outcome_tracker filters
            # these on load for the same reason: they say nothing about the
            # task, and counting them would report an expired key as a
            # failing model.
            continue
        r = row(rec.get("model"))
        r["turns"] += 1
        sources["outcomes"] += 1
        verdict = str(rec.get("verdict") or "").upper()
        if verdict == "PASS":
            r["passed"] += 1
        elif verdict in ("FAIL", "PARTIAL"):
            r["failed"] += 1
        etype = str(rec.get("error_type") or "").strip()
        if etype:
            r["error_types"][etype] = r["error_types"].get(etype, 0) + 1

    # -- per turn: silence and who it ran as -------------------------------
    for rec in (_jsonl(_metrics_path()) if read_metrics else ()):
        ts = _float_ts(rec.get("ts"))
        if ts < cut:
            continue
        r = row(rec.get("model"))
        r["metric_rows"] += 1
        sources["metric_rows"] += 1
        if rec.get("silent_exit"):
            r["silent_ends"] += 1
        if rec.get("cooperative_stop"):
            r["cooperative_stops"] += 1
        role = str(rec.get("agent_role") or rec.get("subagent_name")
                   or "").strip() or GENERALIST
        r["roles"][role] = r["roles"].get(role, 0) + 1

    # -- per session: the termination a per-turn store does not keep -------
    for path in (_manifest_files(_manifests_dir()) if read_manifests else ()):
        try:
            man = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(man, dict):
            continue
        if _float_ts(man.get("written_at")) < cut:
            continue
        run = man.get("run") if isinstance(man.get("run"), dict) else {}
        model = ""
        mdl = man.get("model") if isinstance(man.get("model"), dict) else {}
        if isinstance(mdl, dict):
            model = str(mdl.get("id") or "")
        r = row(model)
        r["sessions"] += 1
        sources["manifests"] += 1
        termination = str(run.get("termination") or "").strip()
        if not termination:
            r["unterminated_sessions"] += 1
        elif termination in LOOP_STOP_REASONS:
            r[LOOP_STOP_REASONS[termination]] += 1
        else:
            r["other_terminations"] += 1

    for r in models.values():
        r["failure_rate"] = (r["failed"] / r["turns"]) if r["turns"] else 0.0
        r["error_types"] = dict(sorted(r["error_types"].items(),
                                       key=lambda kv: (-kv[1], kv[0])))
        r["roles"] = dict(sorted(r["roles"].items(),
                                 key=lambda kv: (-kv[1], kv[0])))

    return {
        "since_s": float(since_s or DEFAULT_WINDOW_S),
        "generated_s": time.time(),
        "sources": sources,
        # The stores this report did NOT read, and the reason each is
        # empty: its path sits outside the state root the others honour.
        # Empty when all three agree, which is the normal case. This list
        # and the loops above come from ONE decision (``outside``), so the
        # table cannot show a store's rows while the note says the report
        # never looked at it.
        "stores_outside_root": outside,
        "unreadable_stamps": unreadable_stamps,
        "models": dict(sorted(models.items(),
                              key=lambda kv: (-kv[1]["turns"], kv[0]))),
    }


def _manifest_files(base: Path) -> list[Path]:
    try:
        return sorted(base.glob("*.manifest.json"))
    except OSError:
        return []


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _window_label(since_s: float) -> str:
    seconds = float(since_s or 0.0)
    if seconds >= 86_400 and seconds % 86_400 == 0:
        return f"last {int(seconds // 86_400)}d"
    if seconds >= 3_600 and seconds % 3_600 == 0:
        return f"last {int(seconds // 3_600)}h"
    return f"last {seconds:.0f}s"


def _pct(fraction: float) -> str:
    return f"{fraction * 100:.0f}%"


def _not_read_note(outside: list[str]) -> str:
    """The sentence for the stores ``collect`` skipped, or ``""``.

    One wording, used by both branches of the table, because the reader's
    question is the same whether or not other models had rows: which of the
    columns on this page were filled from a store the report never opened.
    """
    if not outside:
        return ""
    return ("NOT READ: " + ", ".join(outside) + " is outside the state root "
            "this report reads (a store whose path is fixed at import time). "
            "The columns it feeds are 0 because nobody looked, not because "
            "nothing was recorded.")


def format_table(data: dict[str, Any]) -> str:
    """The table a person reads, with the population of every column.

    The four counters do not share a denominator, so they are not put in
    one rate: ``turns`` and its ``fail`` rate come from the outcome log,
    ``silent`` divides by ``rows`` (the metric log's own count), and the
    two loop columns count SESSIONS. A report that printed one percentage
    over three populations would be the defect this table exists to
    expose.
    """
    models = data.get("models") or {}
    sources = data.get("sources") or {}
    outside = data.get("stores_outside_root") or []
    if not models:
        # The empty branch says what it counted, and it must not count a
        # store it never opened as a store holding nothing: ``0`` there
        # would be the confident zero this report exists to remove. The
        # note goes in both branches for that reason.
        return "\n".join(filter(None, [
            "No turn records in this window "
            f"({_window_label(data.get('since_s') or DEFAULT_WINDOW_S)}) "
            "from any of the three stores "
            f"(outcome_history {sources.get('outcomes', 0)}, "
            f"agent_metrics {sources.get('metric_rows', 0)}, "
            f"session manifests {sources.get('manifests', 0)}).",
            ("An empty table is not a clean run: nothing was recorded here."
             if not outside else
             "An empty table is not a clean run -- and it is not even a "
             "complete look: see below."),
            _not_read_note(outside),
        ]))

    header = (f"{'model':<30}{'turns':>6}{'fail':>6}{'rate':>6}"
              f"{'rows':>6}{'silent':>7}{'loop':>6}{'ident':>6}{'sess':>6}"
              f"  roles")
    lines = [f"Agent scoreboard ({_window_label(data.get('since_s') or 0)}, "
             f"counts only):", header, "-" * len(header)]
    for name, row in models.items():
        roles = ", ".join(f"{k} {v}" for k, v in
                          list((row.get("roles") or {}).items())[:3])
        lines.append(
            f"{name[:30]:<30}{row['turns']:>6}{row['failed']:>6}"
            f"{_pct(row['failure_rate']):>6}{row['metric_rows']:>6}"
            f"{row['silent_ends']:>7}{row['no_progress_loop']:>6}"
            f"{row['identical_rounds']:>6}{row['sessions']:>6}  {roles}"
        )
    lines.append("-" * len(header))
    lines.append(
        "turns/fail/rate  outcome_history.jsonl, per TURN (task outcomes only)\n"
        "rows/silent      agent_metrics.jsonl, per TURN (a different writer: "
        "not the same population)\n"
        "loop/ident/sess  session manifests, per SESSION -- the LAST turn's "
        "termination; no per-turn store keeps these reasons")
    outside = data.get("stores_outside_root") or []
    note = _not_read_note(outside)
    if note:
        lines.append("")
        lines.append(note)

    error_lines = []
    for name, row in models.items():
        if row.get("error_types"):
            error_lines.append(
                "  " + name[:30] + ": " + ", ".join(
                    f"{k} x{v}" for k, v in row["error_types"].items()))
    if error_lines:
        lines.append("")
        lines.append("failures by error_type:")
        lines.extend(error_lines)

    unterminated = sum(int(r.get("unterminated_sessions") or 0)
                       for r in models.values())
    if unterminated:
        lines.append("")
        lines.append(
            f"{unterminated} session(s) carry no termination: the record "
            "does not say how the turn ended, and this table does not "
            "guess one.")
    if data.get("unreadable_stamps"):
        lines.append(
            f"{int(data['unreadable_stamps'])} outcome row(s) carry no "
            "readable timestamp and are in no window.")
    return "\n".join(lines)


__all__ = ["DEFAULT_WINDOW_S", "GENERALIST", "LOOP_STOP_REASONS",
           "collect", "format_table"]
