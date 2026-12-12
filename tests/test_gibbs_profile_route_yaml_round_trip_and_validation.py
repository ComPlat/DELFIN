"""``route.yaml``: what is dumped is what is loaded, and what is wrong is said.

A route is the one artefact a person edits by hand, so two things have to hold
or the file is a trap: the dump must load back as the same route (no field
quietly dropped, no tuple turned into a string), and ``validate_route`` must
name every problem the profile would refuse on -- including the ones that only
appear once you look at the records.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile import route as gp_route
from delfin.gibbs_profile.types import (
    SCHEMA, GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State,
)


def _records() -> list[SpeciesRecord]:
    return [
        SpeciesRecord(key="ind/H2/H2", path="H2/final/H2.out", calc="opt",
                      g_eh=-1.16, formula="H2", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True,
                      kind=Kind.MINIMUM),
        SpeciesRecord(key="ind/F2/F2", path="F2/final/F2.out", calc="opt",
                      g_eh=-199.39, formula="F2", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True,
                      kind=Kind.MINIMUM),
        SpeciesRecord(key="ind/TS-1/TS-1", path="TS-1/final/TS-1.out",
                      calc="optts", g_eh=-200.28, imag_cm=(-512.4,),
                      formula="F2 H2", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True, kind=Kind.TS),
        SpeciesRecord(key="ind/Int-1/Int-1", path="Int-1/final/Int-1.out",
                      calc="opt", g_eh=-200.38, formula="F2 H2", charge=0,
                      multiplicity=1, temperature_k=298.15, converged=True,
                      kind=Kind.MINIMUM),
        SpeciesRecord(key="ind/TS-2-E/TS-2-E", path="TS-2-E/final/TS-2-E.out",
                      calc="optts", g_eh=-200.34, imag_cm=(-388.2,),
                      formula="F2 H2", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True, kind=Kind.TS),
        SpeciesRecord(key="ind/TS-2-Z/TS-2-Z", path="TS-2-Z/final/TS-2-Z.out",
                      calc="optts", g_eh=-200.345, imag_cm=(-355.9,),
                      formula="F2 H2", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True, kind=Kind.TS),
        SpeciesRecord(key="ind/PROD/HF1", path="PROD/final/HF1.out", calc="opt",
                      g_eh=-100.43, formula="F1 H1", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True, kind=Kind.MINIMUM),
        SpeciesRecord(key="ind/PROD/HF2", path="PROD/final/HF2.out", calc="opt",
                      g_eh=-100.43, formula="F1 H1", charge=0, multiplicity=1,
                      temperature_k=298.15, converged=True, kind=Kind.MINIMUM),
    ]


def _route(**overrides) -> Route:
    fields = dict(
        title="H2 + F2 -> 2 HF", root=".", reference="SM",
        states=(State("SM", ("ind/H2/H2", "ind/F2/F2")),
                State("TS-1", ("ind/TS-1/TS-1",), Kind.TS),
                State("Int-1", ("ind/Int-1/Int-1",)),
                State("TS-2-E", ("ind/TS-2-E/TS-2-E",), Kind.TS),
                State("TS-2-Z", ("ind/TS-2-Z/TS-2-Z",), Kind.TS),
                State("PROD", ("ind/PROD/HF1", "ind/PROD/HF2"))),
        pathways=(Pathway("E", ("SM", "TS-1", "Int-1", "TS-2-E", "PROD")),
                  Pathway("Z", ("SM", "TS-1", "Int-1", "TS-2-Z", "PROD"))),
        temperature_k=298.15, standard_state="1atm", energy="gibbs",
        units="kcal/mol")
    fields.update(overrides)
    return Route(**fields)


def test_a_route_round_trips_through_its_yaml(tmp_path):
    route = _route()
    path = tmp_path / "route.yaml"
    gp_route.dump_route(route, path)
    loaded = gp_route.load_route(path)
    assert loaded.title == route.title
    assert loaded.reference == route.reference
    assert loaded.states == route.states
    assert loaded.pathways == route.pathways
    assert loaded.standard_state == route.standard_state
    assert loaded.temperature_k == route.temperature_k


def test_the_dumped_file_is_commented_and_reads_as_yaml(tmp_path):
    path = tmp_path / "route.yaml"
    gp_route.dump_route(_route(), path)
    text = path.read_text(encoding="utf-8")
    assert text.startswith("# A Gibbs profile of one reaction")
    assert f"schema: {SCHEMA}" in text
    # The order of the states is the column order, so it must be readable.
    assert text.index("SM") < text.index("TS-1") < text.index("PROD")


def test_the_root_travels_with_the_file(tmp_path):
    """A route written in a subfolder keeps a root relative to that folder."""
    outputs = tmp_path / "calc" / "run"
    outputs.mkdir(parents=True)
    route = _route(root=str(outputs))
    conventions = tmp_path / "calc" / "route.yaml"
    gp_route.dump_route(route, conventions)
    assert "root: run" in conventions.read_text(encoding="utf-8")
    assert gp_route.load_route(conventions).root == str(outputs)


def test_a_foreign_schema_is_refused_by_name(tmp_path):
    path = tmp_path / "route.yaml"
    path.write_text("schema: something/2\nroot: .\nreference: SM\n"
                    "states: []\npathways: []\n", encoding="utf-8")
    with pytest.raises(GibbsProfileError) as caught:
        gp_route.load_route(path)
    assert "schema" in str(caught.value)
    assert "route.yaml" in str(caught.value)


def test_a_file_that_is_not_yaml_is_refused_by_name(tmp_path):
    path = tmp_path / "route.yaml"
    path.write_text("states: [unclosed\n", encoding="utf-8")
    with pytest.raises(GibbsProfileError) as caught:
        gp_route.load_route(path)
    assert "YAML" in str(caught.value)


def test_a_route_with_a_state_no_record_backs_is_reported():
    """The commonest edit error: a fragment key that does not exist."""
    broken = _route(states=(State("SM", ("ind/H2/H2", "ind/F2/typo")),) +
                     _route().states[1:])
    problems = gp_route.validate_route(broken, _records())
    assert problems
    assert "ind/F2/typo" in problems[0]
    assert "SM" in problems[0]


def test_a_route_that_names_an_undefined_state_in_a_pathway_is_reported():
    broken = _route(pathways=(Pathway("main", ("SM", "TS-9", "PROD")),))
    problems = gp_route.validate_route(broken, _records())
    assert any("TS-9" in problem and "main" in problem for problem in problems)


def test_a_saddle_with_two_fragments_is_reported():
    """Two *saddles* in one ts state is what is wrong, not two molecules.

    The spec asks for "exactly one TS fragment": a bimolecular saddle is real
    (a spectator rides along on the cyclisation TS), so a ts state built from
    one saddle plus one minimum is legal and is checked by
    ``test_a_bimolecular_saddle_with_a_spectator_is_not_reported``.
    """
    broken = _route(states=_route().states + (
        State("TS-x", ("ind/TS-1/TS-1", "ind/TS-1/TS-1"), Kind.TS),))
    problems = gp_route.validate_route(broken, _records())
    assert any("TS-x" in problem and "saddle fragment" in problem
               for problem in problems)


def test_a_ts_state_without_a_saddle_fragment_is_reported():
    """A ts state made only of minima is a minimum with the wrong label."""
    broken = _route(states=_route().states + (
        State("TS-y", ("ind/H2/H2", "ind/F2/F2"), Kind.TS),))
    problems = gp_route.validate_route(broken, _records())
    assert any("TS-y" in problem and "saddle fragment" in problem
               for problem in problems)


def test_a_bimolecular_saddle_with_a_spectator_is_not_reported():
    """One saddle plus one spectator minimum is a legal ts state."""
    route = _route(states=_route().states + (
        State("TS-z", ("ind/TS-1/TS-1", "ind/H2/H2"), Kind.TS),))
    problems = gp_route.validate_route(route, _records())
    assert not any("TS-z" in problem for problem in problems), problems


def test_a_minimum_without_fragments_is_reported():
    """Only a transition state may be left uncomputed."""
    broken = _route(states=_route().states + (State("Int-9", ()),))
    problems = gp_route.validate_route(broken, _records())
    assert any("Int-9" in problem for problem in problems)


def test_concentrations_without_one_molar_are_reported():
    broken = _route(concentrations={"ind/F2/F2": 55.5})
    problems = gp_route.validate_route(broken, _records())
    assert any("concentration" in problem and "1 M" in problem
               for problem in problems)


def test_an_unknown_energy_mode_is_reported():
    problems = gp_route.validate_route(_route(energy="free_energy"), _records())
    assert any("free_energy" in problem for problem in problems)


def test_a_valid_route_has_no_problems():
    assert gp_route.validate_route(_route(), _records()) == []


def test_validate_and_build_agree_on_what_is_wrong():
    """One list of rules: what validate reports is what build refuses on."""
    broken = _route(states=_route().states + (State("Int-9", ()),))
    problems = gp_route.validate_route(broken, _records())
    with pytest.raises(GibbsProfileError) as caught:
        gp_energies.build_profile(broken, _records())
    assert str(caught.value) in problems


def test_a_proposed_route_survives_its_yaml(tmp_path):
    """The proposal itself round-trips: a person can save it and edit it."""
    proposed = gp_route.propose_route(_records(), title="proposed")
    path = tmp_path / "route.yaml"
    gp_route.dump_route(proposed, path)
    loaded = gp_route.load_route(path)
    assert loaded.states == proposed.states
    assert loaded.pathways == proposed.pathways
    assert gp_route.validate_route(loaded, _records()) == []
