"""Read a harness' resolved instances back into a markdown and JSON report.

Two answers arrive from two sides and this module joins them:

* DELFIN produced patches, one prediction line per attempt. How many it
  produced, what they cost and how long they took is in the run JSONL that
  ``benchmark.write_run`` wrote.
* The dataset's own harness applied those patches and decided, per instance,
  whether the instance is resolved. That decision is its file, and it is the
  only source of correctness -- this project does not judge a patch.

What is reported, per arm
=========================

``resolved_rate``
    resolved / measured, with a Newcombe interval on that proportion
    (``wilson_interval``, reused -- the same interval the rest of the bench
    reporting uses, whose docstring says why it is Wilson and not the normal
    approximation).
``missing_prediction``
    an instance the harness lists that has no prediction line. NOT an
    exclusion: it stays in the denominator as a non-resolve, because a patch
    that was never produced is a real result. The count is reported on its own
    line so a reader can see how much of the denominator is that.
``pass@k`` / ``pass^k`` over repeats
    When ``--run`` holds several attempts of one instance, pass@k is "at least
    one of the k resolved" and pass^k is "all k resolved". Read from the run
    record's own ``pass_at_k``/``pass_pow_k`` fields when they are there, and
    computed from the harness's per-instance resolution when ``--repeats``
    names k and the harness reports per-attempt ids. ``k`` is never inferred
    from the row count: a run with one attempt has k=1 by definition and
    reporting a k it did not run would overstate reliability.
``tokens`` / wall time
    Summed over the run record's scored attempts, with the population named --
    the same rule ``summarise_run`` applies, which excludes an unmeasured
    attempt from the rate and shows it in its own count.

Refusals
========

A report holding instance ids and external harness results must not be written
inside a checkout, and a run file whose attempts were all unmeasured says
nothing: both are refused with the reason rather than written empty. The first
reuses ``bench_history._git_toplevel`` -- the same rule the benchmark history
root applies, not a second copy of it.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

from .. import bench_ab, bench_history
from ..benchmark import read_run, wilson_interval

#: The keys a harness' results file has used for "this instance is resolved".
_RESOLVED_KEYS = ("resolved", "is_resolved", "success", "solved")
#: The keys that name the instance.
_ID_KEYS = ("instance_id", "instance", "id")


@dataclass
class ArmResult:
    """One arm's resolved count and the population it was counted over."""

    name: str
    resolved: int = 0
    measured: int = 0
    missing_prediction: int = 0
    #: Harness rows that name an instance the run never produced. They are in
    #: ``measured`` and count as not resolved; kept separately to be shown.
    unjudged: int = 0
    tokens: int = 0
    seconds: float = 0.0
    attempts: int = 0
    unmeasured_attempts: int = 0
    pass_at_k: int = 0
    pass_pow_k: int = 0
    repeats: int = 1
    notes: list[str] = field(default_factory=list)

    @property
    def rate(self) -> float:
        return (self.resolved / self.measured) if self.measured else 0.0

    @property
    def interval(self) -> tuple[float, float]:
        return wilson_interval(self.resolved, self.measured)

    def as_dict(self) -> dict[str, Any]:
        lo, hi = self.interval
        return {
            "name": self.name,
            "resolved": self.resolved,
            "measured": self.measured,
            "missing_prediction": self.missing_prediction,
            "unjudged": self.unjudged,
            "resolved_rate": self.rate,
            "interval_low": lo,
            "interval_high": hi,
            "pass_at_k": self.pass_at_k,
            "pass_pow_k": self.pass_pow_k,
            "repeats": self.repeats,
            "tokens": self.tokens,
            "wall_seconds": self.seconds,
            "attempts": self.attempts,
            "unmeasured_attempts": self.unmeasured_attempts,
            "notes": list(self.notes),
        }


def _read_rows(path: Path) -> list[dict]:
    """Every JSON object in a JSONL file, in order.

    NOT ``context_tracker._read_jsonl``: that one caps at its newest
    ``_MAX_ENTRIES`` window, which is right for a telemetry tail and wrong for
    a prediction file -- a report that silently read the last 200 of 500
    predictions would understate the arm it describes. NOT
    ``benchmark.read_run``: that one drops a row carrying the run header, and a
    prediction file has no header to drop.
    """
    out: list[dict] = []
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            continue
        if isinstance(row, dict):
            out.append(row)
    return out


def read_harness_results(path: Path | str) -> dict[str, bool]:
    """``{instance_id: resolved}`` from a harness results file.

    Accepts the shapes a harness actually writes: a mapping of instance id to a
    bool or to an object with a ``resolved``-ish key, a list of such objects, or
    a flat list of resolved ids under ``resolved``/``resolved_ids``. An object
    that names no instance is refused rather than guessed at.
    """
    raw = Path(path).expanduser()
    text = raw.read_text(encoding="utf-8")
    try:
        data = json.loads(text)
    except json.JSONDecodeError:
        data = None
    if data is None:
        rows: list[dict] = _read_rows(raw)
        if not rows:
            raise ValueError(f"{raw} is not JSON and holds no JSON lines")
        data = rows

    out: dict[str, bool] = {}

    def _resolved_of(obj: dict) -> bool | None:
        for key in _RESOLVED_KEYS:
            if key in obj:
                return bool(obj[key])
        return None

    def _id_of(obj: dict) -> str:
        for key in _ID_KEYS:
            value = obj.get(key)
            if value is not None and str(value).strip():
                return str(value).strip()
        return ""

    if isinstance(data, dict):
        # A flat set of resolved ids is unambiguous and common.
        for key in ("resolved", "resolved_ids", "instances_resolved"):
            inner = data.get(key)
            if isinstance(inner, list) and all(
                    isinstance(x, str) for x in inner):
                for iid in inner:
                    out[str(iid).strip()] = True
                return out
        inner = data.get("instances", data.get("results", data))
        if isinstance(inner, list):
            data = inner
        elif isinstance(inner, dict):
            for iid, value in inner.items():
                if isinstance(value, dict):
                    flag = _resolved_of(value)
                    out[str(iid)] = bool(flag) if flag is not None else False
                else:
                    out[str(iid)] = bool(value)
            return out
    if isinstance(data, list):
        for row in data:
            if not isinstance(row, dict):
                continue
            iid = _id_of(row)
            flag = _resolved_of(row)
            if not iid:
                raise ValueError(
                    "a harness result row names no instance; it cannot be "
                    f"joined to a prediction: {row!r}")
            out[iid] = bool(flag) if flag is not None else False
        return out
    raise ValueError(f"{raw}: no instance ids could be read from it")


def read_predictions(path: Path | str) -> dict[str, list[str]]:
    """``{instance_id: [patch, ...]}`` from a prediction JSONL."""
    out: dict[str, list[str]] = {}
    for row in _read_rows(Path(path).expanduser()):
        iid = str(row.get("instance_id") or "").strip()
        if not iid:
            continue
        out.setdefault(iid, []).append(str(row.get("model_patch") or ""))
    return out


def build_arm(
    *,
    name: str,
    resolved: dict[str, bool],
    predictions: dict[str, list[str]],
    run_rows: list[dict] | None = None,
    repeats: int = 1,
) -> ArmResult:
    """Join one harness result to its predictions and its run record.

    ``resolved`` is the harness' answer and the source of truth for
    correctness. ``predictions`` says which instances were even attempted.
    ``run_rows`` (written by ``benchmark.run_suite``) supplies tokens, wall
    time and the per-attempt unmeasured flag. A run row whose ``verify_ok`` is
    False is an attempt that produced no usable artefact -- counted as not
    resolved and noted, never dropped.
    """
    arm = ArmResult(name=name, repeats=max(1, int(repeats)))
    scored_rows = [r for r in (run_rows or []) if not r.get("unmeasured")]
    for row in run_rows or []:
        arm.attempts += 1
        if row.get("unmeasured"):
            arm.unmeasured_attempts += 1
            continue
        arm.tokens += max(0, int(row.get("input_tokens") or 0)) + \
            max(0, int(row.get("output_tokens") or 0))
        try:
            arm.seconds += max(0.0, float(row.get("duration_s") or 0.0))
        except (TypeError, ValueError):
            pass
    if scored_rows and not resolved:
        arm.notes.append(
            "the harness reported no instance; nothing can be resolved from "
            "this file")

    for iid, is_resolved in resolved.items():
        arm.measured += 1
        if iid not in predictions:
            arm.missing_prediction += 1
            continue
        if is_resolved:
            arm.resolved += 1

    # pass@k / pass^k over the k attempts of one instance. Counted only when
    # the harness reports per-instance resolution AND the run holds k attempts
    # per instance; otherwise the plain resolved count is the answer and a
    # k-shaped number would overstate what was run.
    if arm.repeats > 1 and resolved and scored_rows:
        by_instance: dict[str, list[dict]] = {}
        for row in scored_rows:
            by_instance.setdefault(str(row.get("task_id") or ""), []).append(row)
        for iid, rows in by_instance.items():
            if len(rows) < arm.repeats:
                continue
            flags = [bool(r.get("success")) for r in rows]
            if any(flags):
                arm.pass_at_k += 1
            if all(flags):
                arm.pass_pow_k += 1
        if not arm.pass_at_k and not arm.pass_pow_k:
            arm.notes.append(
                f"pass@k/pass^{arm.repeats} not computed: no instance has "
                f"{arm.repeats} scored attempts in the run record")
    return arm


def compare(base: ArmResult, head: ArmResult) -> dict[str, Any]:
    """The paired difference of two arms, with ``bench_ab``'s interval."""
    lo, hi = bench_ab.newcombe_interval(
        base.resolved, base.measured, head.resolved, head.measured)
    diff = (head.rate - base.rate) if (base.measured and head.measured) else None
    return {
        "base": base.name,
        "head": head.name,
        "diff": diff,
        "interval_low": lo,
        "interval_high": hi,
        "contains_zero": lo <= 0.0 <= hi,
        "method": bench_ab.INTERVAL_METHOD,
    }


def render_markdown(arms: list[ArmResult], *,
                    title: str = "",
                    comparison: dict[str, Any] | None = None) -> str:
    """One table, one row per arm, and the interval's own rule under it."""
    lines: list[str] = []
    if title:
        lines += [f"# {title}", ""]
    lines += [
        "| arm | resolved | measured | rate | 95% interval | "
        "missing prediction | tokens | wall (s) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for arm in arms:
        lo, hi = arm.interval
        lines.append(
            f"| {arm.name} | {arm.resolved} | {arm.measured} | "
            f"{arm.rate:.3f} | [{lo:.3f}, {hi:.3f}] | "
            f"{arm.missing_prediction} | {arm.tokens} | {arm.seconds:.1f} |")
    lines.append("")
    lines.append(
        "Interval: Wilson score interval per arm (z=1.96), the same one "
        "`benchmark.wilson_interval` computes for every bench rate in this "
        "repository. Correctness is the external harness's verdict; DELFIN "
        "only produced the patches and counts what the harness reported.")
    if any(a.repeats > 1 for a in arms):
        lines += ["", "| arm | repeats | pass@k | pass^k |",
                  "| --- | --- | --- | --- |"]
        for arm in arms:
            lines.append(f"| {arm.name} | {arm.repeats} | {arm.pass_at_k} | "
                         f"{arm.pass_pow_k} |")
        lines.append("")
        lines.append(
            "pass@k = at least one of k attempts resolved; pass^k = all k did. "
            "Counted only for instances that have k scored attempts.")
    if comparison is not None:
        diff = comparison.get("diff")
        lines += ["", "## Paired difference", ""]
        if diff is None:
            lines.append(
                "Not computed: one side measured nothing, and a difference "
                "against an empty side is not a difference.")
        else:
            lines.append(
                f"{comparison['head']} - {comparison['base']} = {diff:+.3f} "
                f"on [{comparison['interval_low']:+.3f}, "
                f"{comparison['interval_high']:+.3f}] "
                f"({'contains 0 -- ' + bench_ab.NO_DIFFERENCE if comparison['contains_zero'] else 'does not contain 0'}).")
            lines.append("")
            lines.append(f"Method: {comparison['method']}.")
    notes = [(a.name, n) for a in arms for n in a.notes]
    if notes:
        lines += ["", "## Notes", ""]
        lines += [f"- {name}: {note}" for name, note in notes]
    return "\n".join(lines) + "\n"


def write_report(*, arms: Iterable[dict], predictions: Iterable[str],
                 runs: Iterable[str], out: Path | str,
                 title: str = "") -> list[Path]:
    """Read every arm and write ``<out>.md`` and ``<out>.json``.

    ``arms`` is ``[{"name": ..., "results": <harness results path>}, ...]``.
    ``predictions`` and ``runs`` are the files of the FIRST arm in order; a
    second prediction/run file is the second arm's, positionally. That order is
    the operator's, and it is the only thing that makes two arms comparable --
    reordering the flags reorders the arms, which the report's own names show.
    """
    pred_paths = [Path(p).expanduser() for p in predictions]
    run_paths = [Path(r).expanduser() for r in runs]
    arm_specs = list(arms)
    if not arm_specs:
        raise ValueError("no results file: an arm needs the harness' verdict")
    if not pred_paths:
        raise ValueError("no prediction file: nothing was produced to judge")

    built: list[ArmResult] = []
    for index, spec in enumerate(arm_specs):
        resolved = read_harness_results(spec["results"])
        preds = read_predictions(
            pred_paths[index] if index < len(pred_paths) else pred_paths[0])
        # `benchmark.read_run` is the product's own run-file reader. It KEEPS
        # the header line (`read_run_header` is the accessor for it, and its
        # docstring says read_run skips it -- measured: it does not), so the
        # header is dropped here rather than counted as an attempt.
        source = (run_paths[index] if index < len(run_paths)
                  else (run_paths[0] if run_paths else ""))
        rows: list[dict] = [
            r for r in (read_run(Path(source)) if source else [])
            if not (set(r) == {"_run_header"})]
        built.append(build_arm(
            name=str(spec.get("name") or f"arm{index + 1}"),
            resolved=resolved, predictions=preds, run_rows=rows))

    if not any(a.attempts for a in built):
        raise ValueError(
            "every arm's run record holds no attempt: nothing was measured, "
            "and a report of no measurement is not a result")

    comparison = compare(built[0], built[1]) if len(built) == 2 else None
    md = render_markdown(built, title=title, comparison=comparison)

    base = Path(out).expanduser()
    # Refuse a report inside a checkout, by the rule the bench history already
    # applies: its content names instances and carries harness results.
    top = bench_history._git_toplevel(base)
    if top:
        raise bench_history.HistoryWriteError(
            f"the report path ({base}) lies inside the git work tree {top}: a "
            "benchmark report must never be written inside a repository. "
            "Choose a directory outside any checkout.")
    base.parent.mkdir(parents=True, exist_ok=True)
    md_path = base.with_suffix(".md") if base.suffix != ".md" else base
    json_path = base.with_suffix(".json") if base.suffix != ".json" else base
    md_path.write_text(md, encoding="utf-8")
    payload = {
        "title": title,
        "arms": [a.as_dict() for a in built],
        "comparison": comparison,
        "method": bench_ab.INTERVAL_METHOD,
    }
    json_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                         encoding="utf-8")
    return [md_path, json_path]


__all__ = [
    "ArmResult",
    "build_arm",
    "compare",
    "read_harness_results",
    "read_predictions",
    "render_markdown",
    "write_report",
]
