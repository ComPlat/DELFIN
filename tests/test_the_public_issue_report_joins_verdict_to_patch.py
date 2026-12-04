"""The issue-patch report joins the harness' verdict to what DELFIN produced.

Two sources, two questions, and the report must not confuse them: whether an
instance is resolved is the external harness' answer (its results file), and
what an attempt cost or produced is the run record's. This drives
``delfin-agent bench public-issue report`` -- the real verb -- over files
written here.

What each test pins by naming the input that would break it
----------------------------------------------------------

* A rate is resolved/measured over MORE instances than any display cap: 250
  rows. A report that rendered only its first N would print a different rate,
  which the assertion on the printed count catches.
* An instance the harness lists but the run never produced stays in the
  denominator and is counted as ``missing prediction``. Excluding it would let
  a run raise its own rate by producing less.
* The report is refused inside a git work tree -- the same rule the benchmark
  history root applies -- and written outside it.
* ``report`` never invents a difference: with one arm it emits no paired
  section, and with one side empty it says so rather than computing one.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import cli
from delfin.agent.bench_public import report as rp


def _harness(path, verdicts: dict) -> None:
    path.write_text(json.dumps(
        {"instances": {iid: {"resolved": bool(v)}
                       for iid, v in verdicts.items()}}), encoding="utf-8")


def _predictions(path, ids) -> None:
    path.write_text("\n".join(
        json.dumps({"instance_id": iid,
                    "model_patch": f"diff --git a/{iid} b/{iid}\n",
                    "model_name_or_path": "m"}) for iid in ids) + "\n",
        encoding="utf-8")


def _run(path, rows) -> None:
    lines = [json.dumps({"_run_header": {"model": "m"}})]
    for iid, ok, tokens, secs in rows:
        lines.append(json.dumps({
            "task_id": f"public_issue_{iid}", "unmeasured": False,
            "input_tokens": tokens, "output_tokens": 0,
            "duration_s": secs, "success": ok}))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write(out_dir, verdicts, ids, rows, name="arm"):
    res = out_dir / f"{name}_results.json"
    pred = out_dir / f"{name}_predictions.jsonl"
    run = out_dir / f"{name}_run.jsonl"
    _harness(res, verdicts)
    _predictions(pred, ids)
    _run(run, rows)
    return res, pred, run


def test_the_rate_is_printed_over_every_row_not_a_display_cap(tmp_path):
    """250 instances, 125 resolved. A capped table would print 125/other."""
    out_dir = tmp_path / "data"
    out_dir.mkdir()
    verdicts = {f"i{n:03d}": (n % 2 == 0) for n in range(250)}
    ids = list(verdicts)
    rows = [(iid, verdicts[iid], 10, 1.0) for iid in ids]
    res, pred, run = _write(out_dir, verdicts, ids, rows)

    out = tmp_path / "report"
    rc = cli.main(["bench", "public-issue", "report",
                   "--results", str(res), "--predictions", str(pred),
                   "--run", str(run), "--out", str(out)])
    assert rc == 0
    payload = json.loads((tmp_path / "report.json").read_text(encoding="utf-8"))
    arm = payload["arms"][0]
    assert arm["resolved"] == 125, arm
    assert arm["measured"] == 250, arm
    assert arm["resolved_rate"] == pytest.approx(0.5), arm
    # The printed rate must be the same number, not one computed over a slice.
    md = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "| 125 | 250 | 0.500 |" in md, md[:600]


def test_an_instance_the_run_never_produced_stays_in_the_denominator(tmp_path):
    """Resolved 1 of 2, one of them never attempted: 0.5, not 1.0."""
    out_dir = tmp_path / "data"
    out_dir.mkdir()
    verdicts = {"i1": True, "i2": True}
    res, pred, run = _write(out_dir, verdicts, ["i1"],
                            [("i1", True, 10, 1.0)])
    out = tmp_path / "report"
    rc = cli.main(["bench", "public-issue", "report",
                   "--results", str(res), "--predictions", str(pred),
                   "--run", str(run), "--out", str(out)])
    assert rc == 0
    arm = json.loads((tmp_path / "report.json").read_text(
        encoding="utf-8"))["arms"][0]
    assert arm["measured"] == 2, arm
    assert arm["resolved"] == 1, arm
    assert arm["missing_prediction"] == 1, arm
    assert arm["resolved_rate"] == pytest.approx(0.5), arm


def test_an_unmeasured_attempt_is_not_counted_as_a_cost(tmp_path):
    """Tokens and time are summed over the attempts that were measured."""
    out_dir = tmp_path / "data"
    out_dir.mkdir()
    res, pred, run = _write(out_dir, {"i1": True}, ["i1"], [("i1", True, 0, 0.0)])
    # REPLACE the run with one measured and one unmeasured row -- written, not
    # appended, so the helper's own row does not add a third attempt.
    run.write_text("\n".join([
        json.dumps({"_run_header": {"model": "m"}}),
        json.dumps({"task_id": "public_issue_i1", "unmeasured": False,
                    "input_tokens": 100, "output_tokens": 20,
                    "duration_s": 4.0, "success": True}),
        json.dumps({"task_id": "public_issue_i2", "unmeasured": True,
                    "input_tokens": 999, "output_tokens": 999,
                    "duration_s": 999.0, "success": False}),
    ]) + "\n", encoding="utf-8")
    out = tmp_path / "report"
    assert cli.main(["bench", "public-issue", "report",
                     "--results", str(res), "--predictions", str(pred),
                     "--run", str(run), "--out", str(out)]) == 0
    arm = json.loads((tmp_path / "report.json").read_text(
        encoding="utf-8"))["arms"][0]
    assert arm["tokens"] == 120, arm
    assert arm["wall_seconds"] == pytest.approx(4.0), arm
    assert arm["attempts"] == 2, arm
    assert arm["unmeasured_attempts"] == 1, arm


def test_one_arm_gets_no_paired_difference(tmp_path):
    """A difference needs two sides; one arm must not fabricate a comparison."""
    out_dir = tmp_path / "data"
    out_dir.mkdir()
    res, pred, run = _write(out_dir, {"i1": True}, ["i1"], [("i1", True, 5, 1.0)])
    out = tmp_path / "report"
    assert cli.main(["bench", "public-issue", "report",
                     "--results", str(res), "--predictions", str(pred),
                     "--run", str(run), "--out", str(out)]) == 0
    payload = json.loads((tmp_path / "report.json").read_text(encoding="utf-8"))
    assert payload["comparison"] is None, payload["comparison"]
    md = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "Paired difference" not in md, md


def test_two_arms_get_a_interval_that_is_named(tmp_path):
    out_dir = tmp_path / "data"
    out_dir.mkdir()
    ra, pa, rua = _write(out_dir, {"i1": True, "i2": False}, ["i1", "i2"],
                         [("i1", True, 5, 1.0), ("i2", False, 5, 1.0)], "base")
    rb, pb, rub = _write(out_dir, {"i1": True, "i2": True}, ["i1", "i2"],
                         [("i1", True, 5, 1.0), ("i2", True, 5, 1.0)], "head")
    out = tmp_path / "report"
    assert cli.main(["bench", "public-issue", "report",
                     "--results", str(ra), "--results", str(rb),
                     "--predictions", str(pa), "--predictions", str(pb),
                     "--run", str(rua), "--run", str(rub),
                     "--out", str(out)]) == 0
    payload = json.loads((tmp_path / "report.json").read_text(encoding="utf-8"))
    cmp_ = payload["comparison"]
    assert cmp_ is not None
    assert cmp_["diff"] == pytest.approx(0.5), cmp_
    assert "Newcombe" in cmp_["method"], cmp_
    md = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "Newcombe" in md, md[-400:]


def test_a_report_inside_a_git_work_tree_is_refused(tmp_path):
    """Same refusal as the history root: a report never lands in a checkout."""
    checkout = tmp_path / "checkout"
    (checkout / ".git").mkdir(parents=True)
    (checkout / ".git" / "HEAD").write_text("ref: refs/heads/main\n")
    data = tmp_path / "data"
    data.mkdir()
    res, pred, run = _write(data, {"i1": True}, ["i1"], [("i1", True, 5, 1.0)])
    out = checkout / "report"
    rc = cli.main(["bench", "public-issue", "report",
                   "--results", str(res), "--predictions", str(pred),
                   "--run", str(run), "--out", str(out)])
    assert rc == 2, rc
    assert not (checkout / "report.md").exists()


def test_the_harness_result_shapes_it_reads(tmp_path):
    """A mapping, a list of rows, and a flat resolved-id list all parse."""
    mapping = tmp_path / "m.json"
    mapping.write_text(json.dumps({"i1": True, "i2": False}))
    assert rp.read_harness_results(mapping) == {"i1": True, "i2": False}

    rows = tmp_path / "r.json"
    rows.write_text(json.dumps([{"instance_id": "i1", "resolved": True},
                                {"instance_id": "i2", "resolved": False}]))
    assert rp.read_harness_results(rows) == {"i1": True, "i2": False}

    flat = tmp_path / "f.json"
    flat.write_text(json.dumps({"resolved": ["i1"]}))
    assert rp.read_harness_results(flat) == {"i1": True}

    bad = tmp_path / "b.json"
    bad.write_text(json.dumps([{"resolved": True}]))
    with pytest.raises(ValueError, match="names no instance"):
        rp.read_harness_results(bad)
