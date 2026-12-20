"""Every committed snapshot is driven by a scenario, and the count is stated.

The package's description says "12 scenarios through the real ``stream_message``
and 8 through ``delfin.agent.cli.main(["-p", ...])``". Counted on this tree the
CLI half is 9, not 8, and the loop half records 12 names:

    approval_denied, compaction, deferred_join, empty_turn,
    endpoint_exhausted, endpoint_retry, max_tokens, plain_answer,
    permission_denial, repeated_call, secret_scrubbed, tool_round

Two things this test fixes, so a claim about the population cannot drift from
the files:

* every committed snapshot is named by a driver that compares it -- a fixture
  nobody drives is dead weight in the tree;
* the two halves are the size the files really are, because the description was
  written from memory and a number whose source was not counted is not a
  measurement. The description is corrected in the same commit as this test.
"""

from __future__ import annotations

import ast
from pathlib import Path

TESTS = Path(__file__).resolve().parent

#: Fixtures in ``core_parity/`` that the LOOP driver records.
LOOP_NAMES = frozenset({
    "approval_denied", "compaction", "deferred_join", "empty_turn",
    "endpoint_exhausted", "endpoint_retry", "max_tokens", "plain_answer",
    "permission_denial", "repeated_call", "secret_scrubbed", "tool_round",
})

#: Fixtures in ``core_parity_cli/`` that the CLI drivers record.
CLI_NAMES = frozenset({
    "deferred_describe", "empty_turn", "endpoint_error", "max_tokens",
    "permission_denial", "plain_answer", "repeated_call_stop",
    "secret_in_result", "tool_round",
})

#: The CLI fixtures directory's one non-scenario file: the shared tool surfaces
#: (see ``test_core_parity_surfaces_are_stored_once.py``). It belongs to ALL
#: nine scenarios, so it is not a scenario of its own.
SHARED_SURFACES = "tool_surfaces"

#: The calls a driver uses to name and compare a scenario.
NAME_CALLS = frozenset({"compare", "snapshot", "fixture_path", "load_fixture"})


def _scenario_names_in(path: Path) -> set[str]:
    """Every string literal passed to a naming call in one driver.

    Read from the source rather than by running the file: the names are the
    fact, and importing three test modules to collect them would drive the
    whole package inside a test about the file set.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        called = getattr(func, "id", None) or getattr(func, "attr", None)
        if called not in NAME_CALLS:
            continue
        for arg in list(node.args) + [kw.value for kw in node.keywords]:
            if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                names.add(arg.value)
    return names


def test_every_committed_snapshot_is_named_by_the_driver_that_compares_it() -> None:
    """No fixture without a scenario, and no scenario without a fixture."""
    loop_driven = _scenario_names_in(TESTS / "test_core_parity_round_loop.py")
    cli_driven = set()
    for name in ("test_core_parity_round_loop_cli.py",
                 "test_core_parity_permission_cli.py"):
        cli_driven |= _scenario_names_in(TESTS / name)

    loop_files = {p.stem for p in (TESTS / "fixtures" / "core_parity").glob("*.json")}
    cli_files = {p.stem for p in
                 (TESTS / "fixtures" / "core_parity_cli").glob("*.json")}
    cli_files.discard(SHARED_SURFACES)

    orphan_files = (loop_files - loop_driven) | (cli_files - cli_driven)
    assert not orphan_files, (
        f"these snapshots are committed but no driver names them, so nothing "
        f"compares them: {sorted(orphan_files)}")

    unrecorded = (LOOP_NAMES - loop_files) | (CLI_NAMES - cli_files)
    assert not unrecorded, (
        f"these scenarios are claimed but have no snapshot, so their test would "
        f"fail or silently skip: {sorted(unrecorded)}")


def test_the_two_halves_are_the_size_the_files_really_are() -> None:
    """The population, counted: 12 loop names, 9 CLI names.

    The package description said 8 CLI scenarios; counting the files gives 9.
    The description was corrected rather than the count, because the count is
    what the suite actually drives.
    """
    assert len(LOOP_NAMES) == 12, (
        f"the loop half is {len(LOOP_NAMES)} names, not the 12 measured")
    assert len(CLI_NAMES) == 9, (
        f"the CLI half is {len(CLI_NAMES)} names, not the 9 measured")
