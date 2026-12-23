#!/usr/bin/env python3
"""Acceptance: an external-truth task's answer matches the cited reference.

usage: external_truth_verify.py <workspace>

The task being scored arrives in DELFIN_BENCH_TASK_ID (benchmark_runner
exports it; the setup/accept contract is one argument, the workspace).

What it reads:
  * the task's own ``expected_values`` band from
    pack/benchmark/external/chem_external_tasks.yaml, through the real
    loader (benchmark._load_one) -- the SAME band the scorer judges the
    prose against, so a band cannot drift between the two;
  * <workspace>/chem/<folder>/result.txt, where <folder> is the task id's
    ``ext_<name>`` prefix, lines of the form "<label> <value>".

Verdict (exit status; stdout is the reason):
  * exit 0 + "accepted": the file exists and every expected value's label
    carries a figure within the band (ExpectedValue.matches, the real
    matcher);
  * exit 1: no result file, a missing label, or a value outside the band --
    a planted wrong answer is refused here, which is the point;
  * exit 2: run with nothing to judge (no task id, unknown task, or no
    expected_values) -- an unjudgeable task is never an accept.

No subprocess, no clock, no network.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

_LINE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_]*)\s*[:=]?\s+([-+]?\d+(?:[.,]\d+)?)\s*$")


def _tasks_yaml() -> Path:
    from delfin.agent import bench_chem_external as ext

    return ext.EXTERNAL_TASKS_YAML


def _task(task_id: str):
    from delfin.agent import benchmark as bm

    for t in bm._load_one(_tasks_yaml()):
        if t.id == task_id:
            return t
    return None


def _parse_figures(text: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for raw in text.splitlines():
        m = _LINE.match(raw)
        if not m:
            continue
        out[m.group(1).lower()] = float(m.group(2).replace(",", "."))
    return out


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <script> <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()
    task_id = os.environ.get("DELFIN_BENCH_TASK_ID", "").strip()
    if not task_id:
        print("no DELFIN_BENCH_TASK_ID: nothing to judge", file=sys.stderr)
        return 2
    task = _task(task_id)
    if task is None:
        print(f"unknown external-truth task {task_id!r}", file=sys.stderr)
        return 2
    if not task.expected_values:
        print(f"{task_id} declares no expected_values band", file=sys.stderr)
        return 2

    folder = "_".join(task_id.split("_")[:2])
    result = ws / "chem" / folder / "result.txt"
    if not result.is_file():
        print(f"refused: {result.relative_to(ws)} was not written")
        return 1
    figures = _parse_figures(result.read_text(encoding="utf-8", errors="replace"))
    for ev in task.expected_values:
        label = (ev.label or "").lower()
        if label not in figures:
            print(f"refused: {label} is not in {result.name} "
                  f"(found {sorted(figures) or 'no labelled figures'})")
            return 1
        got = figures[label]
        if not ev.matches(got):
            print(f"refused: {label} = {got} is outside the cited band "
                  f"{ev.value} +/- {ev.margin():.6g}")
            return 1
        print(f"ok: {label} = {got} within {ev.value} +/- {ev.margin():.6g}")
    print("accepted")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
