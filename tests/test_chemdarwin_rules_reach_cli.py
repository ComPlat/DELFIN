"""The ``--rules`` flag is reachable through ``delfin.cli.main`` itself.

RED ON ORIGIN/MAIN: ``build_parser`` there has no ``--rules`` argument, so
``parse_args`` exits 2 -- the flag does not exist. On the branch it parses,
and a run with ``--rules`` registers the file's operators (shown by the run
record's ``operators`` list, which a run writes in one fixed order -- sorted,
not the file's order; see test_chemdarwin_rules.py for that distinction).

The control case parses ``--oracle`` on both sides: it passes on the base,
showing a failure here is the missing flag, not the environment.
"""

from __future__ import annotations

import json

import pytest

from delfin.chemdarwin.cli import build_parser


def test_control_oracle_flag_parses_on_both():
    """--oracle exists on base and branch: passes on both."""
    parser = build_parser()
    args = parser.parse_args(["run", "--oracle", "qed", "--budget", "5",
                              "--seed", "1", "--out", "x"])
    assert args.oracle == "qed"


def test_rules_flag_parses_on_the_branch():
    """Fails on the base: no --rules argument (SystemExit 2 there)."""
    parser = build_parser()
    args = parser.parse_args(["run", "--oracle", "qed", "--budget", "5",
                              "--seed", "1", "--out", "x",
                              "--rules", "rules.txt"])
    assert args.rules == "rules.txt"


def test_a_run_with_rules_registers_the_file(tmp_path):
    """main() reaches the loader: the record names the registered operators.

    Drives ``delfin.cli.main`` -- the console script's own function -- not a
    helper: the call a person's terminal makes.
    """
    rule_file = tmp_path / "extra.txt"
    rule_file.write_text("[cH:1]>>[c:1]Cl # probe:cli_rules\n",
                        encoding="utf-8")
    from delfin.main import main
    out = tmp_path / "record"
    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "5",
               "--seed", "11", "--rules", str(rule_file),
               "--out", str(out)])
    assert rc == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert "probe:cli_rules" in record["operators"], (
        "the run record's operators list names what --rules registered, "
        "so the flag is wired to the run and not parsed and dropped")
    assert record["operators"] == sorted(record["operators"]), (
        "a run records its operators in one fixed order")
    from delfin.chemdarwin.registry import OPERATORS
    assert "probe:cli_rules" not in OPERATORS, (
        "the flag registers FOR THIS RUN: an operator left in the "
        "process-global registry would join every later run in it")
