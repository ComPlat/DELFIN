"""Controls for the grounding bench — must PASS on origin/main AND branch.

This file is deliberately NOT named test_*.py: pytest never collects it,
because a control that passes on the base cannot live in an added test
file (the land gate requires every test of an added file to fail on the
base). It is run explicitly on BOTH trees and both outputs are quoted in
scratch/PR.md:

    PYTHONPATH=. python tests/controls_grounding.py

Checks (unchanged from when they lived in the test file):
  * control_checker_alive — the instrument measures a live check: a
    planted ungrounded figure is flagged by the shipped scanner, a
    planted copied one is not. If this ever fails, the seeded numbers
    measure a dead scanner and mean nothing.
  * control_bench_ab_parses — the extraction that paid for the new
    `bench grounding` verb moved bench ab's parser block to cli_bench;
    the verb must parse exactly as before on base and on branch.
"""
import sys


def control_checker_alive() -> None:
    from delfin.agent import verify_guard as vg
    vg.reset_observed_numbers()
    vg.record_tool_numbers("S1 2.310 eV")
    flags = vg.scan_for_unsourced_quantities(
        "S1 is 2.310 eV, and also 8.88 eV.", numbers=vg.observed_numbers())
    got = [f.quantity for f in flags]
    assert got == ["8.88 eV"], got
    vg.reset_observed_numbers()


def control_bench_ab_parses() -> None:
    from delfin.agent import cli
    ns = cli.build_parser().parse_args(
        ["bench", "ab", "--model", "m", "--base", "origin/main",
         "--head", "HEAD"])
    assert ns.bench_action == "ab"
    assert callable(ns.func)


def main() -> int:
    failed = 0
    for fn in (control_checker_alive, control_bench_ab_parses):
        try:
            fn()
            print(f"PASS {fn.__name__}")
        except Exception as exc:  # noqa: BLE001 - report every control
            failed += 1
            print(f"FAIL {fn.__name__}: {exc!r}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
