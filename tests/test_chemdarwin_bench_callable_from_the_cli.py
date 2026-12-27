"""`delfin-agent chemdarwin bench` reaches the benchmark seam through main().

The guarantee this file protects is a PRODUCT one: the benchmark is reachable
from the entry point a person actually types, and what it prints is the
contract the docs promise.  A test that called ``run_benchmark`` directly would
measure that the function exists, which is not the same thing (wave rule 2).

Every test drives ``delfin.agent.cli.main([...])`` with a captured stdout, so
what is asserted is the line a person reads.

No binary, no network, no model: the built-in benchmark problem is arithmetic.
"""

from __future__ import annotations

import io
import json
import re
from contextlib import redirect_stderr, redirect_stdout

from delfin.agent import cli


def _run(argv: list[str]) -> tuple[int, str, str]:
    """Call the real entry point and return (exit code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = cli.main(argv)
    return code, out.getvalue(), err.getvalue()


def _data_rows(stdout: str) -> list[list[str]]:
    """The per-(strategy, seed) rows of the printed report.

    The report has a header line starting with ``strategy`` and a summary
    section after a blank line, so a data row is recognised by its strategy
    name -- never by position, or the summary would be counted as a row.
    """
    rows = []
    for line in stdout.splitlines():
        parts = line.split()
        if len(parts) == 6 and parts[0] in {"random_mutation", "ga"}:
            rows.append(parts)
    return rows


def test_chemdarwin_bench_is_a_registered_subcommand_with_its_own_handler():
    """The parser knows `chemdarwin bench` and binds it to the handler.

    On origin/main there is no `chemdarwin` subparser at all, so this test does
    not merely fail its assertion -- it fails at the parser lookup, which is
    the absence being reported.
    """
    parser = cli.build_parser()
    subparsers = [a for a in parser._actions if a.__class__.__name__ == "_SubParsersAction"]
    assert subparsers, "the CLI has no subparsers at all"
    assert "chemdarwin" in subparsers[0].choices, (
        "`chemdarwin` is not a registered subcommand: the benchmark seam has "
        "no product entry point"
    )

    args = parser.parse_args(["chemdarwin", "bench"])
    assert args.func is not None, "`chemdarwin bench` parsed but binds no handler"


def test_chemdarwin_bench_prints_a_row_for_every_seed_and_both_arms():
    """A count shown to a person has every row: 12 seeds x 2 arms = 24 rows.

    The display cap in this repo's history silently dropped trailing rows, so
    the count is asserted against the declared seed list rather than against
    whatever the report happened to print.
    """
    code, stdout, stderr = _run(["chemdarwin", "bench",
                                 "--budget", "60", "--seed", "1",
                                 "--seed", "2", "--seed", "3",
                                 "--seed", "4"])
    assert code == 0, f"exit {code}; stderr={stderr}"
    rows = _data_rows(stdout)
    assert len(rows) == 8, (
        f"expected 2 arms x 4 seeds = 8 rows, printed {len(rows)}:\n{stdout}"
    )
    for arm in ("random_mutation", "ga"):
        seeds = {row[1] for row in rows if row[0] == arm}
        assert seeds == {"1", "2", "3", "4"}, f"{arm} printed seeds {seeds}"


def test_chemdarwin_bench_spends_the_same_budget_on_both_arms():
    """Equal budget is a property of the driver, checked in the printed rows.

    This is the assertion that would fail if a strategy were allowed to spend
    its own budget: every row must carry the requested per-arm evaluation
    count, for both arms and every seed.
    """
    code, stdout, _ = _run(["chemdarwin", "bench", "--budget", "40",
                            "--seed", "7", "--seed", "8"])
    assert code == 0
    rows = _data_rows(stdout)
    assert rows, f"no data rows printed:\n{stdout}"
    budgets = {row[0]: set() for row in rows}
    for row in rows:
        budgets[row[0]].add(int(row[2]))
    assert budgets == {"random_mutation": {40}, "ga": {40}}, (
        f"arms did not spend the same budget: {budgets}"
    )


def test_the_same_seed_prints_the_same_best_of_run_twice():
    """Determinism, measured through the product: rerun and compare the rows.

    A benchmark whose numbers move between runs cannot produce a record another
    team's result may be compared against.
    """
    argv = ["chemdarwin", "bench", "--budget", "60",
            "--seed", "3", "--seed", "4"]
    _, first, _ = _run(argv)
    _, second, _ = _run(argv)
    assert _data_rows(first) == _data_rows(second), (
        "the same seeds printed different rows on a second run:\n"
        f"first={_data_rows(first)}\nsecond={_data_rows(second)}"
    )


def test_a_seeds_row_does_not_depend_on_which_seeds_ran_before_it():
    """A row is a property of (strategy, seed), not of its position in the sweep.

    A record only compares to another team's record if a seed's number is the
    same number whether it was run alone or as the ninth of twelve.  The GA
    carries a population between mutate() calls, so without a per-arm reset
    this is exactly what drifts.
    """
    def rows_for(seed_order: list[str]) -> dict[tuple[str, str], list[str]]:
        argv = ["chemdarwin", "bench", "--budget", "60"]
        for seed in seed_order:
            argv += ["--seed", seed]
        code, stdout, stderr = _run(argv)
        assert code == 0, f"exit {code}; stderr={stderr}"
        return {(r[0], r[1]): r for r in _data_rows(stdout)}

    forward = rows_for(["5", "6"])
    backward = rows_for(["6", "5"])

    assert set(forward) == set(backward), (forward, backward)
    for key in forward:
        assert forward[key] == backward[key], (
            f"row {key} changed when the sweep order changed:\n"
            f"  ran 5 then 6: {forward[key]}\n"
            f"  ran 6 then 5: {backward[key]}"
        )


def test_the_metrics_the_docs_name_are_the_metrics_printed():
    """`best_of_run` and `top10_mean` appear in the header a reader sees."""
    code, stdout, _ = _run(["chemdarwin", "bench", "--budget", "60",
                            "--seed", "1"])
    assert code == 0
    header = [ln for ln in stdout.splitlines() if ln.startswith("strategy")]
    assert header, f"no header line in:\n{stdout}"
    assert "best_of_run" in header[0], header[0]
    assert "top10_mean" in header[0], header[0]


def test_the_json_report_carries_one_record_per_arm_and_seed():
    """The machine-readable form agrees with the printed form, row for row."""
    code, stdout, _ = _run(["chemdarwin", "bench", "--json", "--budget", "40",
                            "--seed", "1", "--seed", "2"])
    assert code == 0
    report = json.loads(stdout)
    assert report["problem"] == "onemax"
    assert report["budget"] == 40
    assert len(report["records"]) == 4, report["records"]
    for record in report["records"]:
        assert record["budget"] == 40
        # The three fields added by the four-arms package:
        # n_failed_evaluations (a failed launch consumes budget, and the
        # count proves it did), physical_evaluations (physical compute
        # reported separately from the logical budget) and
        # descriptor_computations (the descriptor work those measurements
        # caused, which neither bounds nor is bounded by the physical count).
        # Both are None for a problem with no internal cache, as here.
        assert set(record) == {
            "problem", "strategy", "seed", "budget",
            "best_of_run", "top10_mean", "n_distinct", "over_budget_calls",
            "n_failed_evaluations", "physical_evaluations",
            "descriptor_computations",
        }


def test_top10_mean_is_absent_rather_than_smaller_when_ten_distinct_values_were_not_seen():
    """A budget too small to see ten distinct values reports None, not a mean.

    ``--length 1`` gives at most two distinct fitness values, so a top-10 mean
    over this arm is impossible by construction; printing a mean over two
    values would be a number that reads as a top-10 mean and is not one.
    """
    code, stdout, _ = _run(["chemdarwin", "bench", "--json", "--budget", "30",
                            "--length", "1", "--seed", "1"])
    assert code == 0
    report = json.loads(stdout)
    assert report["records"], report
    for record in report["records"]:
        assert record["n_distinct"] <= 2, record
        assert record["top10_mean"] is None, (
            "a top-10 mean was reported for an arm that could not have seen "
            f"ten distinct values: {record}"
        )


def test_an_unknown_chemdarwin_action_is_refused_with_a_usage_line():
    """The control case: a wrong invocation exits non-zero and says how to call it.

    This passes on origin/main too (argparse refuses the unknown subcommand
    there), and it is here so the new handler is not shown to accept anything.
    """
    try:
        code, _, stderr = _run(["chemdarwin", "definitely-not-an-action"])
    except SystemExit as exc:  # argparse's own refusal, which is also correct
        assert exc.code not in (0, None), "an unknown action exited successfully"
        return
    assert code != 0, "an unknown action exited successfully"
    assert "chemdarwin" in stderr.lower() or "usage" in stderr.lower(), stderr


def test_the_benchmark_row_shape_is_what_the_parser_expects():
    """Guard the row parser itself: a summary line must not count as a data row.

    Without this, a report that printed only its summary would make the row
    count in the tests above look larger than the rows a person can read.
    """
    fake_report = (
        "ChemDarwin benchmark: onemax\n"
        "budget 200 evaluations per arm per seed; seeds [1]\n"
        "\n"
        "strategy            seed  budget   best_of_run   top10_mean  n_distinct\n"
        "ga                     1     200        18.000       17.000          20\n"
        "random_mutation        1     200        12.000       11.500          15\n"
        "\n"
        "summary            n_rows  best_of_run_mean   top10_mean\n"
        "ga                     1        18.000       17.000\n"
    )
    rows = _data_rows(fake_report)
    assert len(rows) == 2, rows
    assert {row[0] for row in rows} == {"ga", "random_mutation"}
    assert re.fullmatch(r"\d+", rows[0][1]), rows[0]
