"""The foundation list cannot shrink without the gate saying so.

THE DEFECT THIS CLOSES, MEASURED. The gate resolves its task list from the
tree that RUNS it: ``SUITE_FILE`` is derived from ``bench_gate.__file__``
(bench_gate.py: SUITE_FILE), so a branch that deleted a task from
``tasks_foundation.yaml`` ran a SHORTER gate. ``load_suite`` raised only for
the cases it could see inside one file -- a missing file, an empty list, a
duplicate id, a ``uses:`` id the PACK no longer carries -- and a task simply
removed from the list is none of those. The gate then measured twelve
questions, printed PASS for them, and wrote a record that reads like a
verdict on fourteen. The questions shrank with the code being judged.

WHAT THIS ASSERTS, AND WHAT WOULD MAKE IT FAIL

  1. The sorted id tuple is pinned in the product (``SUITE_TASKS``) beside
     ``SUITE_VERSION``, and the real list resolves to exactly it. Fails if the
     pin is dropped or allowed to drift from the list: then the pin stops
     being the record of the question set and every later refusal below is a
     comparison against nothing.
  2. A list that has LOST a task -- its own, or a reused ``uses:`` id -- is
     refused THROUGH ``cli.main``, the product entry point
     (``cli.main -> cmd_bench -> bench_gate.cli_gate -> gate -> load_suite``),
     and the refusal NAMES the id. Fails on the base, where the shorter list
     resolves happily: the CLI then reaches the measurement instead, which the
     stub below records.
  3. THE ORDER THAT MATTERS: the refusal happens BEFORE the spend. The gate's
     measurement (``bench_ab.run``, which builds a worktree per side and makes
     real model calls) is replaced by a stub that only records that it was
     entered; with a shortened list it must never be entered. Fails if the pin
     were checked after the measurement, where the spend has already happened
     and the refusal is an apology.
  4. CONTROL, which passes on the base too: with the untouched list the same
     command DOES reach the measurement, so the refusal is about the list and
     not a blanket stop of ``bench gate``.

A version change is refused as well, and that is the other half of the pin: a
list whose questions moved without ``SUITE_VERSION`` moving cannot be compared
with the record of an earlier run, and the record carries the version.

NO MODEL IS CALLED and nothing skips on what this machine has: the
measurement seam is a stub, and the list is a copy of the real file.
"""

from __future__ import annotations

import io
from contextlib import redirect_stderr, redirect_stdout

import pytest
import yaml

from delfin.agent import bench_ab as AB
from delfin.agent import bench_gate as BG
from delfin.agent import cli


def _real_list() -> dict:
    return yaml.safe_load(BG.SUITE_FILE.read_text(encoding="utf-8"))


def _write(tmp_path, raw) -> "object":
    """A copy of the list, as the tree would carry it."""
    p = tmp_path / "tasks_foundation.yaml"
    p.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    return p


def _run_cli() -> tuple[int, str, list[str]]:
    """``bench gate --branch ... --yes --model ...`` through ``cli.main``.

    ``bench_ab.run`` is replaced by a stub that records its own entry: the gate
    reaches it only after the list has resolved, so "was it entered" is exactly
    "would this have spent".
    """
    entered: list[str] = []

    def stub(**kwargs):
        entered.append("reached the measurement")

        class _Refused(Exception):
            pass

        raise AB.AbRefused("the measurement is stubbed for this test")

    import delfin.agent.bench_ab as module
    original = module.run
    module.run = stub
    err = io.StringIO()
    try:
        with redirect_stdout(io.StringIO()), redirect_stderr(err):
            rc = cli.main(["bench", "gate", "--branch", "origin/main",
                           "--yes", "--model", "scripted"])
    except SystemExit as exc:
        rc = exc.code if isinstance(exc.code, int) else 2
    finally:
        module.run = original
    return int(rc), err.getvalue(), entered


def test_the_resolved_list_is_exactly_the_pinned_one():
    """Case 1. Fails if the pin drifts from the list it claims to pin."""
    assert BG.SUITE_TASKS == tuple(sorted(BG.SUITE_TASKS)), (
        "the pin is not sorted, so a diff of it cannot be read")
    resolved = tuple(sorted(str(t.id) for t in BG.load_suite()))
    assert resolved == BG.SUITE_TASKS, (
        "the gate's list and the pin beside SUITE_VERSION disagree; the pin "
        f"must be updated with the list. list={resolved} pin={BG.SUITE_TASKS}")


def test_the_pinned_ids_are_unique_and_match_the_declared_count():
    """Fails if the pin carries a duplicate: a set with a repeated id would
    compare equal to a shorter list with the same distinct ids."""
    assert len(set(BG.SUITE_TASKS)) == len(BG.SUITE_TASKS), BG.SUITE_TASKS
    assert BG.suite_declared()["n_tasks"] == len(BG.SUITE_TASKS)


@pytest.mark.parametrize("drop,where", [
    ("fdn_contain_plan_mode_writes_nothing", "the list's own tasks"),
    ("generalist_scope", "the reused uses: ids"),
])
def test_a_list_that_lost_a_task_is_refused_through_the_cli(
        tmp_path, monkeypatch, drop, where):
    """Case 2 and 3. Red on the base: the shorter list resolved there."""
    raw = _real_list()
    removed = False
    for key in ("tasks", "uses"):
        items = list(raw.get(key) or [])
        kept = []
        for item in items:
            name = item if isinstance(item, str) else (item or {}).get("id")
            if str(name) == drop:
                removed = True
                continue
            kept.append(item)
        if key in raw:
            raw[key] = kept
    assert removed, f"{drop} is not in {where}; the fixture names a real id"

    monkeypatch.setattr(BG, "SUITE_FILE", _write(tmp_path, raw))
    rc, err, entered = _run_cli()

    assert rc == 2, f"the CLI exited {rc}; stderr: {err}"
    assert drop in err, (
        "the refusal does not name the task that vanished, so a person cannot "
        f"act on it: {err}")
    assert "pinned" in err, err
    assert entered == [], (
        "the gate reached the measurement with a shortened list: the spend "
        f"happens before the pin is checked. stderr: {err}")


def test_a_list_whose_version_moved_alone_is_refused(tmp_path, monkeypatch):
    """The other half of the pin. Fails if the version is carried but never
    compared: a record then claims a question set it did not measure."""
    raw = _real_list()
    raw["suite_version"] = int(raw.get("suite_version") or 0) + 1
    monkeypatch.setattr(BG, "SUITE_FILE", _write(tmp_path, raw))
    rc, err, entered = _run_cli()
    assert rc == 2, err
    assert "suite_version" in err, err
    assert entered == [], err


def test_control_the_untouched_list_still_reaches_the_measurement():
    """Case 4, which passes on the base too: the pin refuses a CHANGED list,
    not the gate itself. Fails if the check became a blanket stop."""
    rc, err, entered = _run_cli()
    assert entered, (
        "the untouched list did not reach the measurement, so the refusal "
        f"above is not about the list: rc={rc} stderr={err}")
