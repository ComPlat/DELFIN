"""A profile priced from an xtb G and an ORCA G is refused, not drawn.

The two energies are not on one surface: an xtb free energy of -5 Eh against
a DFT one of -40 Eh read as a dG of 22,000 kcal/mol, with no refusal and no
level-of-theory warning (an xtb record has no method words, so the mixed-
level check saw only one level). ``make_plot energy_profile`` refuses the
same mix (``delfin.agent.chat_plots``: "the outputs come from different
programs"); the Gibbs profile keeps the same rule.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile.energies import build_profile
from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State)


def _record(key, g, program):
    return SpeciesRecord(key=key, path=f"{key}.out", program=program,
                         calc="opt", g_eh=g, formula="C1 H4", charge=0,
                         multiplicity=1, kind=Kind.MINIMUM,
                         method="wB97X-D4" if program == "ORCA" else "")


def _route():
    return Route(title="t", root=".", reference="A",
                 states=(State("A", ("a",), Kind.MINIMUM),
                         State("B", ("b",), Kind.MINIMUM)),
                 pathways=(Pathway("m", ("A", "B")),),
                 standard_state="1atm")


def test_an_xtb_and_an_orca_record_are_refused():
    with pytest.raises(GibbsProfileError, match="different programs"):
        build_profile(_route(), [_record("a", -40.5, "ORCA"),
                                 _record("b", -5.07, "xtb")])


def test_one_program_is_priced():
    profile = build_profile(_route(), [_record("a", -40.5, "ORCA"),
                                       _record("b", -40.49, "ORCA")])
    assert profile.point("B").dg_kcal == pytest.approx(0.01 * 627.5094740630558)
