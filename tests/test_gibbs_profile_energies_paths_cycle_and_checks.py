"""What ``build_profile`` decides: where it reads, when it refuses, what closes.

Four behaviours, each one a silent wrong answer if it regresses:

* a composite energy resolves its output path against the route's root, not
  the directory the process was started in (the same route priced
  differently from a shell and from the dashboard);
* ``close_cycle`` draws one turnover, ending on catalyst + product: a
  reference repeated at the end would be drawn at 0 instead of at dG_r;
* a cation balanced against a neutral is an error, not a zero;
* records at another temperature, and records at another level of theory,
  are refused and warned about rather than averaged away.

All records are synthetic: invented keys, invented numbers, and files written
into ``tmp_path`` where a real read is the point.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State)


def _record(key: str, *, g: float = -100.0, method: str = "wB97X-D4",
            basis: str = "def2-SVP", formula: str = "C1 H4", charge: int = 0,
            temperature: float = 298.15, path: str = "") -> SpeciesRecord:
    """A priced record with a real composition, so the balance check runs."""
    return SpeciesRecord(
        key=key, path=path or f"{key}/{key}.out", calc="opt", method=method,
        basis=basis, g_eh=g, temperature_k=temperature, formula=formula,
        charge=charge, multiplicity=1)


def _route(states, pathways, *, reference="A", close_cycle=False,
           **kwargs) -> Route:
    return Route(title="t", root=".", reference=reference,
                 states=tuple(states), pathways=tuple(pathways),
                 close_cycle=close_cycle, standard_state="1atm", **kwargs)


# --------------------------------------------------------------------------
# C: a relative output path is relative to the route root
# --------------------------------------------------------------------------

def test_a_composite_path_is_read_relative_to_the_route_root(tmp_path):
    """The route's root decides where its outputs are, not the CWD.

    ``SpeciesRecord.path`` is documented as relative to the discovery root.
    Reading it against the CWD made the answer depend on where the process
    started: a run from the parent folder found the file, a run from
    anywhere else silently read nothing and reported the energy as absent.
    """
    root = tmp_path / "case"
    (root / "SM").mkdir(parents=True)
    (root / "SM" / "sm.out").write_text("TOTAL FREE ENERGY  -1.0 Eh\n")

    # The path alone does not resolve from here; with the root it does.
    assert gp_energies._text("SM/sm.out") == ""
    text = gp_energies._text("SM/sm.out", str(root))
    assert "TOTAL FREE ENERGY" in text, (
        "the relative path was not resolved against the route root")


def test_an_absolute_path_is_used_as_given(tmp_path):
    """A record that carries an absolute path is not prefixed with the root."""
    out = tmp_path / "somewhere" / "x.out"
    out.parent.mkdir(parents=True)
    out.write_text("Final Gibbs free energy   ...   -9.0 Eh\n")
    text = gp_energies._text(str(out), str(tmp_path / "other"))
    assert "Final Gibbs free energy" in text


def test_a_missing_file_is_empty_text_and_not_an_oserror(tmp_path):
    """The refusal must name the route, not raise out of the arithmetic."""
    assert gp_energies._text("nope/none.out", str(tmp_path)) == ""


# --------------------------------------------------------------------------
# B: close_cycle draws one turnover, ending on catalyst + product
# --------------------------------------------------------------------------

def test_close_cycle_leaves_a_pathway_ending_on_its_product_as_written():
    """A closed cycle ends on catalyst + product, at dG_r (decided 27.12.2026).

    The reference appended at the end could only be drawn at its own 0 --
    one name is one point -- which is a step uphill by ``|dG_r|`` that no
    reaction makes. ``analysis`` closes the cycle through ``dG_r`` itself.
    """
    records = [_record("A", g=-100.0), _record("B", g=-99.5)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))], close_cycle=True)
    profile = gp_energies.build_profile(route, records)
    assert profile.route.pathways[0].states == ("A", "B"), (
        "close_cycle appended the reference again; it would be drawn at 0")


def test_close_cycle_drops_a_reference_written_again_at_the_end():
    """A closing reference typed into the route is the same point at 0."""
    records = [_record("A", g=-100.0), _record("B", g=-99.5)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B", "A"))], close_cycle=True)
    profile = gp_energies.build_profile(route, records)
    assert profile.route.pathways[0].states == ("A", "B")


def test_close_cycle_keeps_a_pathway_that_only_ends_on_the_reference():
    """A line that reaches the reference without starting there keeps it:
    only a pathway that starts on the reference repeats it."""
    records = [_record("A", g=-100.0), _record("B", g=-99.5),
               _record("C", g=-99.8)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM),
              State("C", ("C",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("B", "A")),
                            Pathway("q", ("B", "C", "A"))], close_cycle=True)
    profile = gp_energies.build_profile(route, records)
    assert profile.route.pathways[0].states == ("B", "A")
    assert profile.route.pathways[1].states == ("B", "C", "A")


def test_close_cycle_off_leaves_the_pathway_exactly_as_written():
    """The default is unchanged: no closing state is invented."""
    records = [_record("A", g=-100.0), _record("B", g=-99.5)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    profile = gp_energies.build_profile(route, records)
    assert profile.route.pathways[0].states == ("A", "B")


# --------------------------------------------------------------------------
# F: the balance check -- a cation is not a neutral
# --------------------------------------------------------------------------

def test_a_cation_against_a_neutral_reference_is_refused():
    """Kills ``charge or 0`` -> ``0`` in the balance check.

    Same formula, different charge: with the charge forced to zero the two
    compositions compare equal and the profile is built. That is the silent
    error the check exists for -- a dG for a reaction that is not the one
    written, off by an electron.
    """
    records = [_record("A", g=-100.0, charge=0),
               _record("B", g=-99.5, charge=1)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    with pytest.raises(GibbsProfileError) as exc:
        gp_energies.build_profile(route, records)
    assert "composition" in str(exc.value)


def test_two_neutrals_of_the_same_formula_are_accepted():
    """The negative case: the check must not refuse an honest pair."""
    records = [_record("A", g=-100.0, charge=0),
               _record("B", g=-99.5, charge=0)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    profile = gp_energies.build_profile(route, records)
    assert len(profile.points) == 2


def test_two_different_formulas_are_refused():
    """The other half of the same check: elements, not just charge."""
    records = [_record("A", g=-100.0, formula="C1 H4"),
               _record("B", g=-99.5, formula="C1 H6")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    with pytest.raises(GibbsProfileError):
        gp_energies.build_profile(route, records)


# --------------------------------------------------------------------------
# F: the temperature tolerance
# --------------------------------------------------------------------------

def test_a_record_at_another_temperature_is_refused():
    """Kills the tolerance switched off (a huge TEMPERATURE_TOL_K).

    The thermal correction belongs to the temperature it was computed at, so
    a fragment at 298.15 K and a route at 310 K is a refusal -- the two
    numbers are not comparable and averaging them is not a profile.
    """
    records = [_record("A", g=-100.0, temperature=298.15),
               _record("B", g=-99.5, temperature=298.15)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))], temperature_k=310.0)
    with pytest.raises(GibbsProfileError) as exc:
        gp_energies.build_profile(route, records)
    assert "K" in str(exc.value) and "temperature" in str(exc.value).lower()


def test_a_record_within_the_tolerance_is_accepted():
    """A 0.2 K difference is the same temperature, printed two ways."""
    records = [_record("A", g=-100.0, temperature=298.15),
               _record("B", g=-99.5, temperature=298.15)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))], temperature_k=298.35)
    profile = gp_energies.build_profile(route, records)
    assert len(profile.points) == 2


# --------------------------------------------------------------------------
# F: level-of-theory warnings
# --------------------------------------------------------------------------

def test_a_mixed_method_is_warned_about():
    """Kills ``_level_warnings`` returning nothing.

    A dG from two functionals is not a dG. The profile is still built -- the
    numbers are each true -- but the warning is the only thing that tells a
    reader the comparison is not one.
    """
    records = [_record("A", g=-100.0, method="wB97X-D4"),
               _record("B", g=-99.5, method="PBE0")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    profile = gp_energies.build_profile(route, records)
    mixed = [w for w in profile.warnings if "mixed method" in w]
    assert mixed, f"no mixed-method warning in {profile.warnings}"
    assert "wB97X-D4" in mixed[0] and "PBE0" in mixed[0]


def test_a_mixed_basis_set_is_warned_about():
    """The same check on the basis, which fails independently."""
    records = [_record("A", g=-100.0, basis="def2-SVP"),
               _record("B", g=-99.5, basis="def2-TZVP")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    profile = gp_energies.build_profile(route, records)
    assert [w for w in profile.warnings if "mixed basis set" in w]


def test_one_level_of_theory_produces_no_such_warning():
    """The negative case: a clean profile stays quiet."""
    records = [_record("A", g=-100.0), _record("B", g=-99.5)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    route = _route(states, [Pathway("p", ("A", "B"))])
    profile = gp_energies.build_profile(route, records)
    assert not [w for w in profile.warnings
                if "mixed method" in w or "mixed basis set" in w]
