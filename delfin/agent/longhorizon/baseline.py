"""baseline.py — the long-horizon baseline table, built from run artifacts.

Package C2 (R2): the table in ``docs/LONG_HORIZON_BENCH.md`` is the number
every compaction change must beat, and it was ``_pending_`` because nothing
turned the operator's live runs into a table. This module does that, and
only that — it changes no metric, no threshold, no compaction.

What it reads: run workspaces under a directory (the docs' contract: the
operator runs the F2 runner and drops the run directories into
``.gate/lh_live/``). Each workspace holds ``.longhorizon_metrics.json`` as
written by ``runner.py`` — metrics, thresholds, and the provenance block
(model ids from the run's own turn records, commit, date).

What it guarantees (fail closed — a baseline number is only as honest as
the run behind it):

* the verdict comes from the accept script itself
  (``pack/benchmark/accept/lh_metrics_accept.py``), the single "good enough
  to adopt" source — never a re-implementation;
* a run whose artifact is missing, unreadable, or names no model id is
  DROPPED with a named reason, never guessed into a row;
* a (task, model, commit) group needs ``--min-repeats`` (default 3, the
  docs' adoption rule) repeats to become a row at all; fewer repeats are
  reported as skipped — the same-arm noise interval does not exist below
  three observations;
* every row names model, commit and date, and medians (not means — one
  outlier run must not skew the yardstick) over exactly the runs counted.

Usage (the operator's command):

    python -m delfin.agent.longhorizon.baseline .gate/lh_live \
        --docs docs/LONG_HORIZON_BENCH.md [--json baseline.json]

prints the markdown table (always), fills the marked block in the docs
(with ``--docs``) and writes a machine-readable copy (``--json``). Exit 0
when at least one complete row was measured, 1 when no group had enough
repeats (the table stays pending and says why), 2 on a bad invocation.
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

# The runner's package dir sits one level up from this module:
# delfin/agent/longhorizon/baseline.py -> delfin/agent/pack/benchmark/.
_BENCHMARK_DIR = Path(__file__).resolve().parents[1] / "pack" / "benchmark"
_ACCEPT_SCRIPT = _BENCHMARK_DIR / "accept" / "lh_metrics_accept.py"

METRICS_FILE = ".longhorizon_metrics.json"
MARKER_START = "<!-- LH-BASELINE-TABLE:START -->"
MARKER_END = "<!-- LH-BASELINE-TABLE:END -->"

#: Columns of the rendered table, in order. A baseline is compared only
#: within one (task, model, commit); all three are named per row.
COLUMNS = ["task", "model", "commit", "date", "repeats", "success",
           "recall_late", "redone_work", "turns", "tokens", "wall_s",
           "compactions", "failure classes"]


def _grade_fn() -> Callable[[Path], Tuple[bool, str]]:
    """The accept script's ``grade`` — loaded from its file, the single
    source of truth for accept/reject (mirrors how the harness invokes it)."""
    spec = spec_from_file_location("lh_metrics_accept", _ACCEPT_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load accept script {_ACCEPT_SCRIPT}")
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.grade  # type: ignore[attr-defined,no-any-return]


def failure_classes(verdict: str) -> List[str]:
    """The reject reasons of an accept verdict, normalised to short class
    names: ``"REJECT recall_late=0.0 below min 1.0; turns=20 below min
    100"`` -> ``["recall_late", "turns"]``. A verdict that is not a graded
    REJECT (a missing or unreadable artifact) classifies as
    ``artifact_missing`` / ``artifact_unreadable`` / ``other`` — never an
    empty list on a failed run."""
    text = str(verdict or "")
    prefix = "REJECT "
    if text.startswith(prefix):
        classes: List[str] = []
        for clause in text[len(prefix):].split("; "):
            head = clause.split("=", 1)[0].split(" ")[0].strip()
            classes.append(head or "other")
        return classes or ["other"]
    if "not found" in text:
        return ["artifact_missing"]
    if "unreadable" in text or "not an object" in text:
        return ["artifact_unreadable"]
    return ["other"]


def collect_runs(runs_dir: Path,
                 grade: Optional[Callable[[Path], Tuple[bool, str]]] = None,
                 ) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """One entry per run workspace under ``runs_dir``, plus the skipped list.

    A kept run has: a readable ``.longhorizon_metrics.json``, a verdict from
    the real accept script, and a provenance block naming at least one model
    id. Everything else is skipped WITH A REASON (fail closed: an anonymous
    or broken run may not contribute a number to the baseline).
    """
    if not runs_dir.is_dir():
        raise NotADirectoryError(f"runs dir not found: {runs_dir}")
    grade = grade or _grade_fn()
    runs: List[Dict[str, Any]] = []
    skipped: List[Dict[str, Any]] = []
    for folder in sorted(p for p in runs_dir.iterdir() if p.is_dir()):
        metrics_file = folder / METRICS_FILE
        if not metrics_file.is_file():
            skipped.append({"folder": folder.name,
                            "reason": "artifact_missing",
                            "detail": f"no {METRICS_FILE}"})
            continue
        try:
            data = json.loads(metrics_file.read_text("utf-8"))
        except (OSError, ValueError) as exc:
            skipped.append({"folder": folder.name,
                            "reason": "artifact_unreadable",
                            "detail": str(exc)})
            continue
        accept, verdict = grade(folder)
        prov = data.get("provenance") if isinstance(data, dict) else None
        models = (prov or {}).get("models")
        if not isinstance(models, list) or not models:
            skipped.append({"folder": folder.name,
                            "reason": "model_unrecorded",
                            "detail": "provenance names no model id"})
            continue
        if not str((prov or {}).get("commit") or "").strip():
            skipped.append({"folder": folder.name,
                            "reason": "commit_unrecorded",
                            "detail": "provenance names no commit"})
            continue
        metrics = data.get("metrics") or {}
        runs.append({
            "folder": folder.name,
            "task_id": str(data.get("task_id") or ""),
            "model": ",".join(str(m) for m in models),
            "commit": str(prov["commit"]),
            "date": str((prov or {}).get("date") or "unknown"),
            "accept": bool(accept),
            "verdict": verdict,
            "metrics": metrics,
            "failure_classes": [] if accept else failure_classes(verdict),
        })
    return runs, skipped


def _median(values: List[Any]) -> Optional[float]:
    """Median of the values that exist; None when none do (never a 0)."""
    nums = [float(v) for v in values if isinstance(v, (int, float))]
    return statistics.median(nums) if nums else None


def aggregate_baseline(runs: List[Dict[str, Any]], *,
                       min_repeats: int = 3,
                       ) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Group runs by (task, model, commit) and build one row per group with
    at least ``min_repeats`` runs. Groups below it are returned as skipped
    with the count they had — three repeats is the docs' adoption rule and
    the smallest set that exposes the same-arm noise interval.

    Row medians are taken over exactly the runs in the group; ``success``
    counts only runs the accept script accepted; ``failure classes`` is the
    union over the rejected runs of that group.
    """
    groups: Dict[tuple, List[Dict[str, Any]]] = {}
    for run in runs:
        key = (run["task_id"], run["model"], run["commit"])
        groups.setdefault(key, []).append(run)

    rows: List[Dict[str, Any]] = []
    skipped: List[Dict[str, Any]] = []
    for (task, model, commit), grp in sorted(groups.items()):
        if len(grp) < min_repeats:
            skipped.append({"task": task, "model": model, "commit": commit,
                            "reason": f"only {len(grp)} of {min_repeats} "
                                      f"repeats"})
            continue
        metrics_list = [g["metrics"] for g in grp]
        n_ok = sum(1 for g in grp if g["accept"])
        turn_vals = [m.get("turns") for m in metrics_list]
        classes = sorted({c for g in grp for c in g["failure_classes"]})
        # recall_late is not a stored metric — derive it the way the accept
        # script and runner._recall do: exact-late over total, None (n/a)
        # when the records attest no facts at all. Never a silent 1.0.
        recalls = []
        for m in metrics_list:
            got, tot = m.get("facts_recalled_late"), m.get("facts_total")
            if (isinstance(got, int) and isinstance(tot, int) and tot > 0):
                recalls.append(got / tot)
        tok = [(int(m.get("input_tokens") or 0)
                + int(m.get("output_tokens") or 0))
               if m.get("input_tokens") is not None
               or m.get("output_tokens") is not None else None
               for m in metrics_list]
        rows.append({
            "task": task, "model": model, "commit": commit,
            "date": min((g["date"] for g in grp), default="unknown"),
            "repeats": len(grp),
            "accepted": n_ok,
            "success": f"{n_ok}/{len(grp)}",
            "recall_late": _median(recalls),
            "redone_work": _median([m.get("redone_work") for m in metrics_list]),
            "turns": _median(turn_vals),
            "tokens": _median(tok),
            "wall_s": _median([m.get("wall_time_s") for m in metrics_list]),
            "compactions": _median(
                [m.get("compactions") for m in metrics_list]),
            "failure_classes": classes,
        })
    return rows, skipped


def _fmt(value: Any) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def render_markdown(rows: List[Dict[str, Any]]) -> str:
    """The markdown table. No complete rows -> one ``_pending_`` row: the
    table never shows a number that no run measured, and stays visibly
    pending until the operator's repeats land."""
    lines = ["| " + " | ".join(COLUMNS) + " |",
             "|" + "---|" * len(COLUMNS)]
    if not rows:
        lines.append("| _pending_ |" + " |" * (len(COLUMNS) - 1) + " |")
        return "\n".join(lines)
    for r in rows:
        lines.append("| " + " | ".join([
            r["task"], r["model"], r["commit"][:12], r["date"],
            str(r["repeats"]), r["success"], _fmt(r["recall_late"]),
            _fmt(r["redone_work"]), _fmt(r["turns"]), _fmt(r["tokens"]),
            _fmt(r["wall_s"]), _fmt(r["compactions"]),
            ", ".join(r["failure_classes"]) or "-",
        ]) + " |")
    return "\n".join(lines)


def fill_docs(table: str, docs_path: Path) -> None:
    """Replace the marked block in ``docs_path`` with ``table``. Refuses
    (raises) when the markers are missing — it never guesses where the
    table goes and never rewrites the prose around it."""
    text = docs_path.read_text("utf-8")
    if MARKER_START not in text or MARKER_END not in text:
        raise ValueError(
            f"{docs_path} has no {MARKER_START} / {MARKER_END} markers; "
            "add them around the table once, by hand — filling refuses "
            "rather than guessing a position.")
    pre, rest = text.split(MARKER_START, 1)
    _, post = rest.split(MARKER_END, 1)
    docs_path.write_text(f"{pre}{MARKER_START}\n{table}\n{MARKER_END}{post}",
                         "utf-8")


def _report(skipped: List[Dict[str, Any]]) -> List[str]:
    out = []
    for s in skipped:
        name = s.get("folder") or f"{s.get('task')}/{s.get('model')}"
        line = f"  - {name}: {s.get('reason')}"
        if s.get("detail"):
            line += f" ({s['detail']})"
        out.append(line)
    return out


def main(argv: Optional[List[str]] = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(
        prog="python -m delfin.agent.longhorizon.baseline",
        description="Build the long-horizon baseline table from graded "
                    "run workspaces.")
    ap.add_argument("runs_dir", help="directory of graded run workspaces "
                    "(e.g. .gate/lh_live)")
    ap.add_argument("--docs", default="", help="docs file whose marked "
                    "table block to fill")
    ap.add_argument("--json", default="", dest="json_out",
                    help="also write the machine-readable table here")
    ap.add_argument("--min-repeats", type=int, default=3,
                    help="repeats per (task, model, commit) before a row "
                         "is a row (default 3, the docs' adoption rule)")
    try:
        opts = ap.parse_args(argv)
    except SystemExit:
        return 2
    try:
        runs, skipped = collect_runs(Path(opts.runs_dir))
    except (NotADirectoryError, RuntimeError) as exc:
        print(f"baseline: {exc}", file=sys.stderr)
        return 2
    rows, group_skips = aggregate_baseline(runs,
                                           min_repeats=opts.min_repeats)
    skipped = skipped + group_skips
    table = render_markdown(rows)
    print(table)
    if skipped:
        print("\nskipped (never counted into a row):")
        for line in _report(skipped):
            print(line)
    if opts.json_out:
        Path(opts.json_out).write_text(
            json.dumps({"rows": rows, "skipped": skipped}, indent=2,
                       default=str), "utf-8")
    if opts.docs:
        try:
            fill_docs(table, Path(opts.docs))
        except (OSError, ValueError) as exc:
            print(f"baseline: {exc}", file=sys.stderr)
            return 2
    if not rows:
        print("baseline: no (task, model, commit) group reached "
              f"{opts.min_repeats} usable repeats — the table stays "
              "_pending_.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
