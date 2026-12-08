"""The GA keeps searching while the budget lasts, and says why it stopped.

Measured on the base (draft #1051) through the product entry point::

    delfin chemdarwin run --oracle qed --budget 100000 --seed 1 --out DIR

answered ``budget_used 5, generations 2, children_valid [1, 0],
rejected_children 11, stopped "no valid offspring", 0.00 s``. Five oracle
calls out of a hundred thousand: the first breeding generation bred nothing
the operators had not already scored, and ``Run.execute`` broke out of the
loop for good on that first empty generation.

WHAT THE POPULATION IS, because it bounds what any budget can buy. The two
shipped operators (``mutation:oh_to_nh2``, ``crossover:biaryl``) reach nine
distinct molecules in total from the four seeds the run route passes. Nine is
therefore the most a run of this foundation can spend, at any budget -- so a
test asserting "a budget of 100000 is spent" would assert something false.
This test asserts what the base actually got wrong: that the run kept
breeding past the first empty draw, and that the record says which of the two
reasons ended it.

The contract now: an empty generation is retried, up to
``RunConfig.breed_retries`` times, with parents re-selected each round, before
the run declares itself stuck; and the record carries a top-level ``stopped``
-- ``budget_exhausted`` when the budget ended it, ``no_valid_offspring`` when
the operators did. A person reading a run can tell those apart; the base
record could not.

Machine-independent: the built-in ``qed`` oracle is a pure-RDKit function;
no binary is invoked.
"""

from __future__ import annotations

import io
import json
from contextlib import redirect_stderr, redirect_stdout

from delfin.main import main as delfin_main

#: What the base spent at every budget from 5 upward (measured).
BASE_BUDGET_USED = 5
#: Molecules the two shipped operators reach from the route's four seeds.
REACHABLE = 9


def _run(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = delfin_main(argv)
        except SystemExit as exc:
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def _record(tmp_path, budget: int, seed: int = 1) -> dict:
    code, out, err = _run(
        ["chemdarwin", "run", "--oracle", "qed", "--budget", str(budget),
         "--seed", str(seed), "--out", str(tmp_path / "out")])
    assert code == 0, f"the run route exited {code}: out={out!r} err={err!r}"
    return json.loads((tmp_path / "out" / "run.json").read_text())


def test_the_run_keeps_breeding_past_the_first_empty_generation(tmp_path):
    """A budget of 12 is spent on more than the base's five oracle calls.

    Fails on the base: it spent exactly 5 and stopped, because the first
    breeding generation that repeated itself ended the loop.
    """
    record = _record(tmp_path, budget=12)

    assert record["budget_used"] > BASE_BUDGET_USED, (
        "the run stopped where the base stopped, after the first empty "
        f"generation: budget_used={record['budget_used']} of "
        f"{record['budget']}, generations="
        f"{[(g['index'], g['children_valid']) for g in record['generations']]}")
    assert record["budget_used"] <= REACHABLE, (
        "more was spent than the operators can reach, so the retry scored a "
        f"duplicate: budget_used={record['budget_used']} > {REACHABLE}")


def test_a_budget_that_runs_out_says_so(tmp_path):
    """A budget smaller than the seed list ends on the budget, and says it.

    Fails on the base with ``KeyError: 'stopped'``: the verdict lived only
    inside the last generation's dict, and with no generation at all -- which
    is the case for a budget of 3 -- there was no key to read anywhere.
    """
    record = _record(tmp_path, budget=3)

    assert record["stopped"] == "budget_exhausted", (
        f"stopped={record.get('stopped')!r}, budget_used={record['budget_used']}"
        f" of {record['budget']}")
    assert record["budget_used"] == 3


def test_running_dry_says_that_instead(tmp_path):
    """The other value: the operators ran out before the budget did.

    The pair of this test and the one above is the point of the field -- one
    input makes it fail if the verdict is hard-coded to either value.
    """
    record = _record(tmp_path, budget=12)

    assert record["stopped"] == "no_valid_offspring", (
        "the operators reach nine molecules and a budget of twelve was asked "
        f"for, so this run must report the operators, not the budget: "
        f"stopped={record.get('stopped')!r}, "
        f"budget_used={record['budget_used']}")


def test_the_same_seed_twice_is_the_same_record(tmp_path):
    """The control: determinism survives the retry.

    Passes on the base as well (sorted keys, no timestamp), and is here so a
    retry drawing from a second random source would fail.
    """
    first = _record(tmp_path / "a", budget=12, seed=7)
    second = _record(tmp_path / "b", budget=12, seed=7)

    assert first == second
