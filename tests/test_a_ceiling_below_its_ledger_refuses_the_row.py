"""The reachability row refuses a broken ratchet instead of blaming the tree.

``commit_metrics.reachability`` answers every caller (the quality report at
``delfin/agent/quality.py:250``, the commit row at ``commit_metrics.py``'s
own recorder) with ``within_ceiling``. Two instrument faults could make that
row lie, and both were open on origin/main:

* **a ledger beyond its ceiling.** The ratchet
  (``tests/test_every_capability_has_a_caller.py``) requires every ledger
  row to be a name that is *actually* unmounted, so the measured count is
  always at least the ledger's row count: while the ledger holds more rows
  than the ceiling, ``test_the_count_only_goes_down`` can never pass, no
  matter what anyone deletes. The honest answer is "the instrument
  contradicts itself" — the same kind of refusal the floor gives for an
  unscannable root ("not a count of zero"). On origin/main the row instead
  answers ``within_ceiling: false`` forever, and every caller reads an
  instrument fault as a dirty tree.

* **the ceiling drifting apart from the ratchet's.** The module carries its
  own copy of the number *so the row answers without reading the test file*
  (quality.py's docstring: "the report and the ratchet cannot drift on what
  'reachable' means"). Nothing on origin/main enforced that: the product
  copy can be edited apart from the ratchet's assertion, and a row then
  answers against a different number than the test enforces. This file pins
  the product copy to 13 — the number the 13-row ledger defends — and the
  real tree's row to measured-and-within.

Red on origin/main for the reason each test names: there, the
14-row-plant answers as a MEASURED row (no guard), and the real tree's row
says ``ceiling: 86``. The planted-at-the-ceiling test is the control that
passes on both trees — it is what makes the refusals prove a guard, not a
broken scan.

Every call goes through ``commit_metrics.reachability`` itself — the entry
the quality report calls — never a reimplementation of its scan.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import commit_metrics

ROOT = Path(__file__).resolve().parents[1]

#: Same filler shape the quality fixtures use: definitions reached through
#: one dispatch dict, clearing commit_metrics._MIN_DEFINITIONS (300) so the
#: plant is a MEASURABLE population, not a refused root.
FILLER_N = 320


def _plant(tmp_path: Path, ledger_rows: int, extras: int = 0) -> Path:
    """A tree of FILLER_N reached callables + `ledger_rows` ledger rows.

    The ledger names ``excused_i`` callables defined in excused.py and
    named nowhere else, so each row is a genuinely unmounted name: the
    measured count comes out exactly `ledger_rows`. `extras` adds further
    unmounted callables the ledger does NOT name (never.py), so the count
    can exceed the ledger's row count -- the shape that separates a
    comparison of ``<=`` from one of ``>=``.
    """
    root = tmp_path / "tree"
    (root / "delfin" / "agent").mkdir(parents=True)
    (root / "tests" / "fixtures").mkdir(parents=True)
    (root / "delfin" / "__init__.py").write_text("")
    (root / "delfin" / "agent" / "__init__.py").write_text("")
    lines = ['"""filler: reached through one dispatch dict"""', ""]
    for i in range(FILLER_N):
        lines += [f"def reached_{i}():", f"    return {i}", ""]
    lines.append("DISPATCH = {")
    for i in range(FILLER_N):
        lines.append(f'    "reached_{i}": reached_{i},')
    lines.append("}")
    (root / "delfin" / "agent" / "filler.py").write_text("\n".join(lines))
    excused = []
    ledger = []
    for i in range(ledger_rows):
        excused.append(f"def excused_{i}():\n    return {i}\n")
        ledger.append(f"test-only\texcused_{i}\tdelfin/agent/excused.py:{i}")
    (root / "delfin" / "agent" / "excused.py").write_text("\n".join(excused))
    if extras:
        (root / "delfin" / "agent" / "never.py").write_text(
            "\n".join(f"def extra_{i}():\n    return {i}"
                      for i in range(extras)))
    (root / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
        "\n".join(ledger) + ("\n" if ledger else ""))
    return root


def test_a_ledger_beyond_its_ceiling_refuses_the_row(tmp_path):
    """The failing input: a ledger with more rows than the ceiling.

    Red on origin/main: there this plant answers as a fully MEASURED row
    (numbers present, within_ceiling a plain bool) — the row never refuses
    the contradiction, it just reports about it. On the branch it must
    refuse: numbers absent, the contradiction named in ``error``.
    """
    rows = commit_metrics._REACHABILITY_CEILING + 1
    row = commit_metrics.reachability(_plant(tmp_path, rows))
    assert row["within_ceiling"] is None, row
    assert row["unmounted"] is None, row
    assert "ledger" in row["error"], row


def test_a_ledger_at_its_ceiling_still_measures(tmp_path):
    """The control: the boundary is *more than*, not *at least*.

    A ledger of exactly the ceiling is the real tree's shape (13 rows,
    ceiling 13) and must measure cleanly. Passes on base and branch alike —
    it is what proves the refusal above is a guard and not a scan that
    refuses everything.
    """
    row = commit_metrics.reachability(
        _plant(tmp_path, commit_metrics._REACHABILITY_CEILING))
    assert row.get("error") is None or row.get("error", "") == "", row
    assert row["unmounted"] == commit_metrics._REACHABILITY_CEILING, row
    assert row["within_ceiling"] is True, row
    # every unmounted name is in the ledger, so the baseline was really
    # read: a guard that reads it as empty here would list all 13 as new
    assert row["newly_unreachable"] == [], row


def test_the_product_ceiling_is_the_number_the_ledger_defends():
    """The two ceiling copies must be ONE number, and it is 13.

    Red on origin/main for the named reason: there the product copy is 86
    while the ratchet and the ledger hold the line at 13 — the row answers
    "within 86" about a tree the ratchet fails at 13, which is exactly the
    drift quality.py's docstring says cannot happen.
    """
    assert commit_metrics._REACHABILITY_CEILING == 13, (
        f"the row's ceiling is {commit_metrics._REACHABILITY_CEILING}, not "
        "the 13 the ledger defends — fix commit_metrics.py, do not move the "
        "ledger")


def test_the_real_tree_measures_within_the_ceiling():
    """The product's own tree answers measured, inside, with 13 unmounted.

    Drives ``reachability(ROOT)`` — the call the quality report makes — on
    the repository itself. Red on origin/main: the row answers ceiling 86
    there. It also pins that within_ceiling is the ANSWER True, not a None
    dressed up as safety: the ledger guard must not fire on a healthy 13/13
    tree, and the comparison must not be inverted.
    """
    row = commit_metrics.reachability(ROOT)
    assert row["ceiling"] == 13, row
    assert row["within_ceiling"] is True, row
    # At most the ceiling, not exactly it: wiring one of the 13 names in
    # (paying the ratchet down) must not turn this test red.
    assert isinstance(row["unmounted"], int) and row["unmounted"] <= 13, row
    assert row["newly_unreachable"] == [], row
    assert row["stale_in_baseline"] == [], row


def test_a_count_beyond_the_ceiling_measures_and_reads_outside(tmp_path):
    """More unmounted names than the ceiling: measured, and outside it.

    The ledger holds one row, the tree carries 14 unmounted callables, so
    the guard must NOT fire (the ledger is small; the TREE is dirty) and
    the comparison must answer False. This is what separates ``<=`` from
    ``>=``: an inverted comparison still calls a 13/13 tree inside, so
    without this row the inverted mutant survives.
    """
    row = commit_metrics.reachability(
        _plant(tmp_path, 1, extras=14))
    assert row.get("error") is None or row.get("error", "") == "", row
    assert row["unmounted"] == 15, row
    assert row["within_ceiling"] is False, row
