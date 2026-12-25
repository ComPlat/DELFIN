"""The counts README and manual state are the counts the code has.

A number in the documents ("Fourteen skills ship", "25 adapters") is true on
the day it is written and false after the next change that adds a skill or
an adapter; nobody rereads the sentence. A sweep of the texts on 2026-12-23
found such numbers off by a factor of five. Sentences that carry a claim
region are held by ``scripts/claims.py --check`` (evidence kind ``count``).
This file holds the numbers that cannot carry a region: the comments of the
README's package tree (a fenced block, where a marker would be shown) and
the manual's list of command-line programs. Each test reads the number from
the text and derives it from the code, so a change to either side that
makes them disagree fails here.

What makes each fail, so it is known to be able to fail: a skill or adapter
added without the number changed; a console script added to pyproject.toml
and not to the manual; a tree comment rewritten so that its number cannot be
found (the pattern says what it looks for).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text(encoding="utf-8")
MANUAL = (ROOT / "docs" / "USER_MANUAL.md").read_text(encoding="utf-8")


def _tree_number(pattern: str) -> int:
    """The one number ``pattern`` captures in the README, which must match once."""
    hits = re.findall(pattern, README)
    assert len(hits) == 1, (
        f"README: expected one line matching {pattern!r}, found {len(hits)}; "
        "if the sentence was reworded, update the pattern here with it")
    return int(hits[0])


def test_the_tree_states_the_registered_calculator_backends():
    from delfin.calculators import available_backends
    stated = _tree_number(r"calculators\.py\s+# unified ASE calculator factory \((\d+) backends\)")
    assert stated == len(available_backends())


def test_the_tree_states_the_registered_step_adapters():
    from delfin.tools import _registry
    # Only the package's own adapters: a person's ~/.delfin/adapters, or one
    # another test registered, is not what the package ships.
    shipped = [n for n, a in _registry.list_steps().items()
               if type(a).__module__.startswith("delfin.tools.")]
    stated = _tree_number(r"tools/\s+# step and pipeline system, (\d+) (?:step )?adapters")
    assert stated == len(shipped)


def test_the_tree_states_the_ai_tool_registry():
    import delfin.ai_tools as ai
    m = re.search(r"ai_tools/\s+# AI/ML tool registry \((\d+) tools across (\d+) categories\)",
                  README)
    assert m, "README: the ai_tools/ tree line no longer states its counts"
    assert int(m.group(1)) == len(ai._TOOL_REGISTRY)
    assert int(m.group(2)) == len({entry[1] for entry in ai._TOOL_REGISTRY})


def test_the_tree_states_the_manta_modules_within_a_tenth():
    stated = _tree_number(r"manta/\s+# the coordination-structure engine \(~(\d+) modules\)")
    actual = sum(1 for p in (ROOT / "delfin" / "manta").rglob("*.py")
                 if p.name != "__init__.py")
    assert abs(stated - actual) <= actual / 10, (stated, actual)


def _console_scripts() -> list[str]:
    if sys.version_info >= (3, 11):
        import tomllib
    else:                                           # pragma: no cover
        import tomli as tomllib
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    return sorted(data["project"]["scripts"])


def test_every_console_script_is_in_the_manual():
    scripts = _console_scripts()
    assert len(scripts) >= 10
    missing = [s for s in scripts if f"`{s}" not in MANUAL]
    assert not missing, f"docs/USER_MANUAL.md names no {missing}"
