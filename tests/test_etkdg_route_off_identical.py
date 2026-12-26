"""OFF-leg proof against main: with AUTO_ORGANIC_ROUTE absent, empty or no,
AUTO's plan (tools and notes, the rule-table stamp included) is the one main
produced for the same SMILES, installed tools and CONTROL.

tests/fixtures/etkdg_off_route_main.json was written by running main's
``funnel_plan`` with the installed tools fixed (so the fixture does not
depend on the machine): organic molecules, a salt and two metal complexes,
with and without AUTO_THOROUGH.  The frame-level proof (every frame's sha256
on main and on the PR head) is in the pull request.
"""
import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from delfin.common import auto_builder  # noqa: E402
from delfin.workflows.constructor_funnel import funnel_plan  # noqa: E402

FIXTURE = Path(__file__).parent / "fixtures" / "etkdg_off_route_main.json"
MAIN = json.loads(FIXTURE.read_text())
SWITCH_OFF = [{}, {"AUTO_ORGANIC_ROUTE": ""}, {"AUTO_ORGANIC_ROUTE": "no"}]


@pytest.mark.parametrize("key", sorted(MAIN))
@pytest.mark.parametrize("switch", SWITCH_OFF)
def test_off_leg_plan_is_mains(key, switch, monkeypatch):
    smiles, installed, config = key.split("|")
    monkeypatch.delenv("AUTO_ORGANIC_ROUTE", raising=False)
    monkeypatch.delenv("ETKDG_CONFORMERS", raising=False)
    monkeypatch.setattr(auto_builder, "installed_tools",
                        lambda *a, **k: installed.split(","))
    plan = funnel_plan(dict(json.loads(config), **switch), "AUTO", smiles)
    assert {"tools": plan.tools, "notes": plan.notes} == MAIN[key]
