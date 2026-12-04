"""The contract's goldens are regenerated through the CLI, not by hand.

``plugin_contract.write_golden_snapshots`` is the documented answer to a
loader change that moves the contract (docs/PLUGINS.md: "the golden
comparison goes red until the snapshot is re-derived, committed AND
CONTRACT_VERSION is bumped"). It had no caller: nothing in ``delfin/`` named
it, so the reachability census (tests/test_every_capability_has_a_caller.py)
reported it as a capability that cannot run. This test pins the caller.

RED on origin/main: ``plugins`` is not a subcommand there, so
``cli.main(["plugins", "snapshot"])`` exits 2 with argparse's "invalid
choice". GREEN here: the subcommand re-derives the goldens from SCHEMAS and
prints the contract version it wrote.
"""

import json

from delfin.agent.cli import main as cli_main
from delfin.agent.plugin_contract import (
    CONTRACT_VERSION,
    SCHEMAS,
    schema_snapshot_path,
    write_golden_snapshots,
)


def _run(argv):
    try:
        return cli_main(argv)
    except SystemExit as e:
        return e.code


def test_the_snapshot_subcommand_exists_and_is_reached_from_cli_main(capsys):
    """The caller that makes the capability reachable."""
    code = _run(["plugins", "snapshot"])
    out = capsys.readouterr().out
    assert code == 0, out
    assert f"contract version {CONTRACT_VERSION}" in out


def test_snapshot_rewrites_the_goldens_to_the_derived_schemas():
    """What it writes is what the drift test compares against.

    Writing is idempotent on a clean tree (derived == committed, so the
    bytes do not move); the call is the one the CLI makes.
    """
    write_golden_snapshots()
    snapdir = schema_snapshot_path()
    snapshot = json.loads(
        (snapdir / "contract.schema.json").read_text(encoding="utf-8"))
    assert snapshot["contract_version"] == CONTRACT_VERSION
    assert snapshot["schemas"] == SCHEMAS
    for kind, schema in SCHEMAS.items():
        assert json.loads(
            (snapdir / f"{kind}.schema.json").read_text(encoding="utf-8")) == schema


def test_an_unknown_action_names_the_three_that_exist(capsys):
    """The negative case: a typo does not silently succeed.

    argparse owns this refusal (exit 2, not ``main``'s 1), and its message
    names every action that does exist — so the failure tells the caller
    what to type instead.
    """
    code = _run(["plugins", "nonsense"])
    err = capsys.readouterr().err
    assert code == 2
    for action in ("validate", "list", "snapshot"):
        assert action in err
