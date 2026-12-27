"""A closed cycle keeps its reaction free energy through ``build_profile``.

``close_cycle`` used to append the reference to the pathway as its closing state.
That state is the first state again one turnover later, so its free energy is
``G(reference) + dG_r`` -- but the stored point of the reference is 0, and the
energetic span read it from there: ``dg_r`` came out 0 in every real closed
profile, and the wrap-around term of Kozuch & Shaik (Acc. Chem. Res. 2011,
44, 101-110) dropped out. An exergonic cycle then measured its saddles from
the low product state as if no turnover had been gained (span too high by up
to ``|dG_r|``); an endergonic one lost the rise that is reached the long way
round (span too low). Since 27.12.2026 the line ends on catalyst + product
(user decision): figure, table and JSON show one turnover, and the span still
closes the cycle through dG_r.

Every expected span below is worked out by hand from the Kozuch-Shaik
formula, over the intermediates of one turnover (A, B; C = catalyst +
product is A of the next turnover, at ``dG_r``):

    delta_E = T_i - I_j            when TS i comes after intermediate j
    delta_E = T_i - I_j + dG_r     when TS i comes before intermediate j

The records are synthetic (invented keys and energies, one composition), and
the profile is built by the real ``build_profile`` -- the analysis unit tests
build their profiles by hand and never saw the appended closing state.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.types import (
    HARTREE_TO_KCAL, Kind, Pathway, Profile, ProfilePoint, Route,
    SpeciesRecord, State)

ORDER = ("A", "TS1", "B", "TS2", "C")


def _cycle_record(name: str, dg_kcal: float) -> SpeciesRecord:
    saddle = name.startswith("TS")
    return SpeciesRecord(
        key=name, path=f"{name}/{name}.out",
        calc="optts" if saddle else "opt", method="wB97X-D4",
        basis="def2-SVP", g_eh=-1000.0 + dg_kcal / HARTREE_TO_KCAL,
        imag_cm=(-500.0,) if saddle else (), formula="C10 H12 N1 O2 Rh1",
        charge=0, multiplicity=1, temperature_k=298.15,
        entropy_model="qRRHO", kind=Kind.TS if saddle else Kind.MINIMUM)


def _closed_cycle_span(energies: dict, *, close_cycle: bool, line=ORDER):
    records = [_cycle_record(name, energies[name]) for name in ORDER]
    states = [State(name, (name,),
                    Kind.TS if name.startswith("TS") else Kind.MINIMUM)
              for name in ORDER]
    route = Route(title="cycle", root=".", reference="A",
                  states=tuple(states), pathways=(Pathway("cycle", line),),
                  standard_state="1atm", close_cycle=close_cycle)
    profile = gp_analysis.analyse(gp_energies.build_profile(route, records))
    assert len(profile.spans) == 1, profile.warnings
    return profile, profile.spans[0]


EXERGONIC = {"A": 0.0, "TS1": 12.0, "B": -8.0, "TS2": 14.0, "C": -20.0}
ENDERGONIC = {"A": 0.0, "TS1": 10.0, "B": 5.0, "TS2": 8.0, "C": 6.0}
THERMONEUTRAL = {"A": 0.0, "TS1": 10.0, "B": 5.0, "TS2": 8.0, "C": 0.0}


def test_a_closed_line_ends_on_catalyst_and_product():
    """No reference is appended: the line ends on C, at dG_r (27.12.2026)."""
    profile, _ = _closed_cycle_span(EXERGONIC, close_cycle=True)
    assert profile.route.pathways[0].states == ORDER


# --------------------------------------------------------------------------
# what a reader sees: figure, click spots, table, JSON -- one point per state

@pytest.mark.parametrize("close_cycle", [True, False])
def test_the_figure_ends_on_catalyst_and_product_at_dg_r(close_cycle):
    """The drawn line is A .. C with C at -20; nothing returns to 0."""
    from delfin.gibbs_profile import export as gp_export
    profile, _ = _closed_cycle_span(EXERGONIC, close_cycle=close_cycle)
    (line,) = gp_export.figure_pathways(profile)
    assert tuple(line.states) == ORDER
    assert line.values[-1] == pytest.approx(-20.0, abs=1e-6)
    assert tuple(line.values) == pytest.approx(
        tuple(EXERGONIC[name] for name in ORDER), abs=1e-6)


def test_every_click_spot_and_table_row_is_one_state_once():
    from delfin.gibbs_profile import export as gp_export
    profile, _ = _closed_cycle_span(EXERGONIC, close_cycle=True)
    spots = [spot["state"] for spot in gp_export.figure_spots(profile)]
    assert spots == list(ORDER)
    rows = gp_export.table(profile)["rows"]
    assert len(rows) == len(ORDER)


def test_the_json_export_carries_one_turnover(tmp_path):
    import json

    from delfin.gibbs_profile import export as gp_export
    profile, _ = _closed_cycle_span(EXERGONIC, close_cycle=True)
    data = json.loads(gp_export.to_json(profile, tmp_path / "p.json")
                      .read_text())
    assert data["route"]["pathways"][0]["states"] == list(ORDER)
    assert data["spans"][0]["dg_r"] == pytest.approx(-20.0, abs=1e-6)


def test_a_branch_ratio_is_the_same_closed_or_open():
    """Selectivities are read by name before the branch; the end of the line
    does not reach them."""
    names = ("A", "TS1", "B", "TS2a", "TS2b", "C")
    energies = {"A": 0.0, "TS1": 12.0, "B": -8.0, "TS2a": 14.0,
                "TS2b": 16.0, "C": -20.0}
    records = [_cycle_record(name, energies[name]) for name in names]
    states = [State(name, (name,),
                    Kind.TS if name.startswith("TS") else Kind.MINIMUM)
              for name in names]
    lines = (Pathway("a", ("A", "TS1", "B", "TS2a", "C")),
             Pathway("b", ("A", "TS1", "B", "TS2b", "C")))
    out = []
    for close_cycle in (True, False):
        route = Route(title="branch", root=".", reference="A",
                      states=tuple(states), pathways=lines,
                      standard_state="1atm", close_cycle=close_cycle)
        out.append(gp_analysis.analyse(
            gp_energies.build_profile(route, records)).selectivities)
    closed, opened = out
    assert closed == opened and len(closed) == 1
    assert closed[0].branch_point == "B"
    assert closed[0].states == ("TS2a", "TS2b")


def test_an_exergonic_cycle_reports_its_reaction_free_energy():
    """dG_r = G(C) - G(A) = -20, not the 0 of a repeated reference."""
    _, span = _closed_cycle_span(EXERGONIC, close_cycle=True)
    assert span.dg_r == pytest.approx(-20.0, abs=1e-6)


def test_an_exergonic_cycle_is_not_measured_from_its_product_state():
    """K&S by hand: TS2 - B = 14 - (-8) = 22, TDTS after TDI.

    With dg_r read as 0 the pair (TS2, C) came out 14 - (-20) + 0 = 34 and
    named the product state the TDI: the cycle looked 12 kcal/mol slower than
    it is, i.e. a TOF off by exp(12 / RT), some eight orders of magnitude.
    """
    _, span = _closed_cycle_span(EXERGONIC, close_cycle=True)
    assert span.delta_e == pytest.approx(22.0, abs=1e-6)
    assert (span.tdts, span.tdi) == ("TS2", "B")


def test_an_endergonic_cycle_finds_the_rise_reached_the_long_way_round():
    """K&S by hand: TS1 before B, so TS1 - B + dG_r = 10 - 5 + 6 = 11.

    The plain rises are TS1 - A = 10 and TS2 - B = 3; only the wrap-around
    term makes the uphill cycle slower than its tallest barrier. With dg_r
    read as 0 that term vanished and the span came out 10 (TS1, A).
    """
    _, span = _closed_cycle_span(ENDERGONIC, close_cycle=True)
    assert span.dg_r == pytest.approx(6.0, abs=1e-6)
    assert span.delta_e == pytest.approx(11.0, abs=1e-6)
    assert (span.tdts, span.tdi) == ("TS1", "B")


def test_a_thermoneutral_cycle_is_unchanged():
    """dG_r = 0 really: the span is the plain TS1 - A = 10, as before."""
    _, span = _closed_cycle_span(THERMONEUTRAL, close_cycle=True)
    assert span.dg_r == pytest.approx(0.0, abs=1e-6)
    assert span.delta_e == pytest.approx(10.0, abs=1e-6)
    assert (span.tdts, span.tdi) == ("TS1", "A")


@pytest.mark.parametrize("energies, delta_e, tdts, tdi, dg_r", [
    (EXERGONIC, 22.0, "TS2", "B", -20.0),
    (ENDERGONIC, 10.0, "TS1", "A", 6.0),
    (THERMONEUTRAL, 10.0, "TS1", "A", 0.0),
])
def test_an_open_profile_is_unchanged(energies, delta_e, tdts, tdi, dg_r):
    """Without close_cycle there is no wrap-around and nothing moves."""
    profile, span = _closed_cycle_span(energies, close_cycle=False)
    assert profile.route.pathways[0].states == ORDER
    assert span.delta_e == pytest.approx(delta_e, abs=1e-6)
    assert (span.tdts, span.tdi) == (tdts, tdi)
    assert span.dg_r == pytest.approx(dg_r, abs=1e-6)


def test_a_closing_state_written_by_hand_reads_the_same_as_an_appended_one():
    """``close_cycle`` turns the route into exactly the written closed line,
    so the two must agree: the result cannot depend on who typed the ``A``."""
    _, appended = _closed_cycle_span(EXERGONIC, close_cycle=True)
    _, written = _closed_cycle_span(EXERGONIC, close_cycle=True,
                                    line=ORDER + ("A",))
    assert written == appended


# --------------------------------------------------------------------------
# a reference right after a saddle IS the catalyst + product state (dG_r = 0)

def _built(energies: dict, line, *, close_cycle: bool = True):
    names = tuple(energies)
    records = [_cycle_record(name, energies[name]) for name in names]
    states = [State(name, (name,),
                    Kind.TS if name.startswith("TS") else Kind.MINIMUM)
              for name in names]
    route = Route(title="cycle", root=".", reference=names[0],
                  states=tuple(states), pathways=(Pathway("cycle", line),),
                  standard_state="1atm", close_cycle=close_cycle)
    return gp_analysis.analyse(gp_energies.build_profile(route, records))


DEGENERATE = {"A": 0.0, "TS1": 10.0, "B": -5.0, "TS2": 8.0}


def test_a_reference_right_after_a_saddle_closes_a_thermoneutral_cycle():
    """A, TS1, B, TS2, A: TS2 makes A itself, so dG_r = 0 and A stays.

    K&S for the cycle as written: TS1 before B, so TS1 - B + 0 = 15; the
    plain rises are TS1 - A = 10 and TS2 - B = 13. Cutting the A read dG_r
    from B (-5), reported 13 with TS2/B and left the line on a saddle.
    """
    profile = _built(DEGENERATE, ("A", "TS1", "B", "TS2", "A"))
    assert profile.route.pathways[0].states == ("A", "TS1", "B", "TS2", "A")
    (span,) = profile.spans
    assert span.dg_r == pytest.approx(0.0, abs=1e-6)
    assert span.delta_e == pytest.approx(15.0, abs=1e-6)
    assert (span.tdts, span.tdi) == ("TS1", "B")
    assert not [w for w in profile.warnings if "ends on the saddle" in w]


def test_a_closed_cycle_that_ends_on_a_saddle_is_warned_about():
    """No catalyst + product state after the last saddle: dG_r falls back to
    the last minimum, an intermediate -- the reader is told, and from where."""
    profile = _built(DEGENERATE, ("A", "TS1", "B", "TS2"))
    said = [w for w in profile.warnings if "ends on the saddle TS2" in w]
    assert said and "dg_r is read from B" in said[0], profile.warnings


def test_an_open_line_ending_on_a_saddle_is_not_warned_about():
    profile = _built(DEGENERATE, ("A", "TS1", "B", "TS2"), close_cycle=False)
    assert not [w for w in profile.warnings if "ends on the saddle" in w]


# --------------------------------------------------------------------------
# the analysis cuts a repeated reference itself (hand-made or old profiles)

def _hand_made(line, energies=EXERGONIC):
    """A closed profile built without ``build_profile``: nothing cut it."""
    names = tuple(energies)
    states = tuple(State(name, ("frag-" + name,),
                         Kind.TS if name.startswith("TS") else Kind.MINIMUM)
                   for name in names)
    points = tuple(ProfilePoint(name, state.kind, energies[name], None,
                                state.fragments)
                   for name, state in zip(names, states))
    route = Route(title="hand", root=".", reference=names[0], states=states,
                  pathways=(Pathway("cycle", tuple(line)),),
                  close_cycle=True)
    return Profile(route=route, points=points, records=())


def test_a_hand_made_profile_with_a_repeated_reference_reads_dg_r_to_c():
    span = gp_analysis.energetic_span(_hand_made(ORDER + ("A",)), "cycle")
    assert span.dg_r == pytest.approx(-20.0, abs=1e-6)
    assert span.delta_e == pytest.approx(22.0, abs=1e-6)
    assert (span.tdts, span.tdi) == ("TS2", "B")


def test_an_export_made_before_the_fix_is_analysed_right_again():
    """A JSON written while close_cycle still appended A keeps its stored
    spans (from_dict reads them as they are); ``analyse`` recomputes them."""
    old = _hand_made(ORDER + ("A",)).to_dict()
    old["spans"] = [{"pathway": "cycle", "tdts": "TS2", "tdi": "C",
                     "delta_e": 34.0, "dg_r": 0.0}]
    read = Profile.from_dict(old)
    assert read.spans[0].delta_e == pytest.approx(34.0)
    (span,) = gp_analysis.analyse(read).spans
    assert span.dg_r == pytest.approx(-20.0, abs=1e-6)
    assert span.delta_e == pytest.approx(22.0, abs=1e-6)


def test_a_hand_made_reference_after_a_saddle_is_not_cut():
    span = gp_analysis.energetic_span(
        _hand_made(("A", "TS1", "B", "TS2", "A"), DEGENERATE), "cycle")
    assert span.dg_r == pytest.approx(0.0, abs=1e-6)
    assert span.delta_e == pytest.approx(15.0, abs=1e-6)
