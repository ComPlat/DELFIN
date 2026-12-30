"""The control case for the rules suite: passes on base and branch alike.

It imports nothing from ``delfin.chemdarwin.rules``, so it collects and
passes on origin/main too -- showing a failure in the rules suite is the
loader's absence, not the environment.
"""

from __future__ import annotations

import argparse


def test_cli_parser_still_parses():
    """argparse parses a --rules flag on any tree: base and branch alike."""
    parser = argparse.ArgumentParser(prog="probe")
    parser.add_argument("--rules")
    args = parser.parse_args(["--rules", "x.txt"])
    assert args.rules == "x.txt"
    with __import__("pytest").raises(SystemExit):
        parser.parse_args(["--nonsense"])
