"""The ``delfin-dev imports`` entry point is reached through ``main``.

The real runs for this package (scratch/realrun/) showed why a test at the
entry point matters: every probe that tried to show the map was blocked at
the bash gate on ``python -m delfin.dev_cli`` and never reached the
change. pytest is auto-allowed, so the reachability of the subcommand is
asserted here, at the layer a real run can drive without a blocked command:

* ``dev_cli.main(["imports", "--check"])`` dispatches through the same
  ``sub.add_parser("imports")`` arm the ``delfin-dev`` console script
  uses, and returns ``0`` with ``ratchet satisfied`` printed;

* a planted cycle (the same synthetic tree the ratchet tests use) turns
  ``--check`` into ``exit 1`` -- the entry point reaches the ratchet,
  not just the table printer.

Each case names the input that would make it fail. The dispatch arm is
delfin/dev_cli.py:37-59; the exit contract is import_map_cli.main's
``0`` / ``1`` documented in its module docstring.
"""
from __future__ import annotations

from delfin import dev_cli


def test_the_entry_point_dispatch_reaches_the_import_map(capsys):
    """``delfin-dev imports --check`` exits 0 and prints the verdict.

    RED on the base: ``imports`` is not a registered subcommand there, so
    ``main`` errors out (argparse exit 2) instead of printing the ratchet
    verdict. The input that would make this fail: a dispatch that returns
    0 without printing ``ratchet satisfied`` -- then the exit is reached
    but the verdict is not.
    """
    code = dev_cli.main(["imports", "--check"])
    printed = capsys.readouterr().out
    assert code == 0, f"entry point exited {code}"
    assert "ratchet satisfied" in printed, printed


def test_the_entry_point_check_refuses_a_new_cycle(tmp_path):
    """``--check`` through ``main`` exits 1 on a cycle the fixture lacks.

    The real ratchet flow, through the product dispatch: write the fixture
    from a clean tree, then plant an import-time cycle -- the entry point
    must refuse it, because the measured set may only shrink. The input
    that would make this fail: an ``--check`` that compares against
    nothing -- it would exit 0 here and the ratchet would only be
    reachable in tests that bypass ``main``.
    """
    pkg = tmp_path / "delfin"
    pkg.mkdir()
    (pkg / "__init__.py").write_text("")
    (pkg / "alpha.py").write_text("def use():\n    return 1\n")
    (pkg / "beta.py").write_text("def use():\n    return 2\n")
    fixture_dir = tmp_path / "tests" / "fixtures"
    fixture_dir.mkdir(parents=True)

    # step 1: pin the clean tree -- the fixture is written through the
    # same entry point, so the test never edits the fixture by hand.
    code = dev_cli.main(["imports", "--write-fixture", "--repo", str(tmp_path)])
    assert code == 0, "fixture write failed"

    # step 2: plant an IMPORT-TIME cycle (module-level, so the graph
    # measures it -- a function-level import is deferred and is not a
    # cycle, which is the control case the ratchet suite holds).
    (pkg / "alpha.py").write_text("from . import beta\n\ndef use():\n    return 1\n")
    (pkg / "beta.py").write_text("from . import alpha\n\ndef use():\n    return 2\n")

    code = dev_cli.main(["imports", "--check", "--repo", str(tmp_path)])
    assert code == 1, f"--check exited {code} on a planted cycle"
