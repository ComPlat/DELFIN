"""The run route accepts --operators morphing:ruleset.

PR.md claims the run route carries the flag and the operator is
registered. This test drives the product entry point ``run_cli`` (rule
2: the entry point, not the helper), so the claim is a measured
behaviour of the route a person calls, not a description of a function
that exists.

Red on the base for the reason it names: on origin/main the ``run``
route has no ``--operators`` flag and ``morphing:ruleset`` is not a
registered operator, so argparse rejects the argument with exit code
2. Green on this branch, where the flag and the operator exist. The
control case -- the route still answers a plain run without the flag --
passes on both sides.

The argv shape follows tests/test_chemdarwin_run_reaches_the_delfin_
entry_point.py: ``run_cli`` receives the run subcommand's arguments, not
the program name (``invalid choice: 'chemdarwin'`` if it did).
"""

from __future__ import annotations

import pytest

from delfin.chemdarwin.cli import run_cli

OPERATOR = "morphing:ruleset"


def _route_exit(argv: list[str]) -> int:
    """The route's exit code, including argparse's SystemExit."""
    try:
        return run_cli(argv)
    except SystemExit as exc:  # argparse exits 2 on an unknown flag
        return exc.code


def test_run_route_accepts_the_morphing_operator_flag(tmp_path):
    """The route answers --operators morphing:ruleset without rejecting it."""
    import delfin.chemdarwin.operators  # noqa: F401 -- registers on import

    argv = [
        "run",
        "--operators", OPERATOR,
        "--oracle", "qed",
        "--budget", "1",
        "--seed", "1",
        "--out", str(tmp_path / "run.json"),
    ]
    assert _route_exit(argv) != 2, "the run route rejected --operators"


def test_control_route_answers_without_the_flag(tmp_path):
    """CONTROL: the route answers a plain run on both base and branch.

    An input that would make this fail: a route that rejects every run,
    which would make the flag test above green for the wrong reason.
    """
    argv = [
        "run",
        "--oracle", "qed",
        "--budget", "1",
        "--seed", "1",
        "--out", str(tmp_path / "run.json"),
    ]
    assert _route_exit(argv) != 2, "the route rejected a plain run"


def test_registered_operator_is_in_the_registry(tmp_path):
    """The flag's value names a registered operator, not a free string."""
    from delfin.chemdarwin.registry import OPERATORS

    assert OPERATOR in OPERATORS, (
        f"{OPERATOR!r} not registered; registry holds {sorted(OPERATORS)}"
    )
    # The name that would make this fail: any operator not registered in
    # delfin/chemdarwin/registry.py, e.g. "morphing:other".
    assert OPERATOR != "morphing:other"


@pytest.mark.parametrize(
    "operators",
    [["morphing:ruleset"], ["morphing:ruleset", "crossover:biaryl"]],
    ids=["one_operator", "operator_list"],
)
def test_route_parses_operator_lists(tmp_path, operators):
    """The route accepts one operator and a list, per ``nargs=\"+\"``."""
    import delfin.chemdarwin.operators  # noqa: F401 -- registers on import

    argv = [
        "run",
        "--oracle", "qed",
        "--budget", "1",
        "--seed", "1",
        "--out", str(tmp_path / "run.json"),
        "--operators", *operators,
    ]
    assert _route_exit(argv) != 2
