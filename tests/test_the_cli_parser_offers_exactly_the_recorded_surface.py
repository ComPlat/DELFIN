"""The CLI parser offers exactly the recorded surface, verb for verb.

``tests/fixtures/cli_parser_surface.txt`` holds one row per argparse
action of ``cli.build_parser()`` — every subcommand in registration
order, each option's strings, dest, default, help, choices, nargs and
required flag, and each subparser's set_defaults — generated from
origin/main BEFORE the jobs/doctor/metrics leaves moved out of cli.py. A
parser move that changes one help string, drops one flag, or re-wires one
``func=`` default shows up as a diffed row, which is the proof a pure move
of a 170-parser CLI cannot give by reading the code. To regenerate, run the
``walk`` below against a ``git archive origin/main`` tree and write the rows
to the fixture.

On origin/main the fixture does not exist, so this test is red there
for the reason in its first assert; the golden it compares against was
generated from that same main tree, so the comparison measures the
move, not a fixture written after it.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "cli_parser_surface.txt"

#: The golden pins ONLY the moved verbs' surface. Rows outside these path
#: prefixes belong to the rest of the 170-parser CLI (bench, swarm, ...),
#: which moves independently: pinning them here would make every future
#: flag anywhere in delfin-agent regenerate this fixture (the jam the
#: FIX-SMALL review measured on `bench grounding`).
MOVE_PATHS = (
    "doctor",
    "jobs",
    "jobs/",
    "metrics",
    "metrics/",
)


def _moved(rows: list[str]) -> list[str]:
    """The golden rows for the moved verbs, in walk order."""
    kept = []
    for r in rows:
        path = r.split(" | ")[0]
        if path in MOVE_PATHS or path.startswith("<root>"):
            kept.append(r)
        elif any(path.startswith(p) for p in ("jobs/", "metrics/")):
            kept.append(r)
    return kept


def _val(v) -> str:
    if v is argparse.SUPPRESS:
        return "<SUPPRESS>"
    if isinstance(v, (str, int, float, bool)) or v is None:
        return repr(v)
    if isinstance(v, type):
        return f"<type {v.__module__}.{v.__qualname__}>"
    if callable(v):
        name = (getattr(v, "__qualname__", None)
                or getattr(v, "__name__", None) or type(v).__name__)
        return f"<callable {name}>"
    return f"<object {type(v).__module__}.{type(v).__qualname__}>"


def walk(parser: argparse.ArgumentParser, path: str,
         out: list[str]) -> None:
    """The fixture's own walk: the generator lives here, not in an
    untracked scratch script."""
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            # A subparsers action's choices are parser objects; their names
            # and order are already covered by the recursion below, and
            # `type` is argparse's own _get_parser_function. Record the
            # dispatch-relevant fields only (dest / nargs / required).
            out.append(f"{path or '<root>'} | _SubParsersAction | "
                       f"dest={action.dest} | nargs={_val(action.nargs)} | "
                       f"required={action.required} | "
                       f"metavar={_val(action.metavar)}")
            continue
        row = [
            path or "<root>",
            action.__class__.__name__,
            ",".join(action.option_strings),
            f"dest={action.dest}",
            f"nargs={_val(action.nargs)}",
            f"const={_val(action.const)}",
            f"default={_val(action.default)}",
            f"type={_val(action.type)}",
            f"choices={None if action.choices is None else ','.join(_val(c) for c in action.choices)}",
            f"required={action.required}",
            f"help={_val(action.help)}",
            f"metavar={_val(action.metavar)}",
        ]
        out.append(" | ".join(row))
    defaults = getattr(parser, "_defaults", {})
    if defaults:
        out.append(f"{path or '<root>'} | set_defaults | "
                   + ", ".join(f"{k}={_val(v)}"
                               for k, v in sorted(defaults.items())))
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for name, sub in action.choices.items():
                walk(sub, f"{path}/{name}" if path else name, out)


@pytest.fixture(scope="module")
def measured() -> list[str]:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from delfin.agent import cli
    rows: list[str] = []
    walk(cli.build_parser(), "", rows)
    return rows


def test_the_parser_surface_fixture_exists():
    """Red on origin/main: the golden was generated from main's parser
    but is landed with this change, so main's tree has no fixture."""
    assert FIXTURE.exists(), (
        f"{FIXTURE.relative_to(ROOT)} is missing: the parser-surface "
        "golden is what pins the leaf move")


def test_the_cli_parser_offers_exactly_the_recorded_surface(measured):
    recorded = _moved([ln for ln in FIXTURE.read_text().splitlines()
                       if ln and not ln.startswith("#")])
    measured_moved = _moved(measured)
    assert len(recorded) == len(measured_moved), (
        f"parser offers {len(measured_moved)} moved-verb actions, the "
        f"golden records {len(recorded)}")
    for i, (want, got) in enumerate(zip(recorded, measured_moved)):
        assert want == got, (
            f"parser surface row {i} differs (main vs this tree):\n"
            f"  golden: {want}\n  measured: {got}")


def test_the_moved_verbs_keep_their_handlers(measured):
    """A parser move must keep the func= wiring, not just the flags.

    Row-scoped (not positional) so the test names the verb that broke:
    these are the exact rows the leaf move had to preserve.
    """
    want = {
        "doctor | set_defaults | func=<callable cmd_doctor>",
        "jobs | set_defaults | func=<callable cmd_jobs>",
        "metrics | set_defaults | func=<callable cmd_metrics>, "
        "metrics_action=''",
        "metrics/record | set_defaults | func=<callable cmd_metrics>",
        "metrics/report | set_defaults | func=<callable cmd_quality>, "
        "quality_action='report'",
        "metrics/diff | set_defaults | func=<callable cmd_quality>, "
        "quality_action='diff'",
    }
    missing = want - set(measured)
    assert not missing, "handler wiring lost: " + "; ".join(sorted(missing))
