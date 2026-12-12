"""``energies.build_profile`` against the indolizine case's shape.

This is the acceptance measurement of the package: 14 species, priced by the
route module from the energies a discovery reads out of them, checked against
hand-computed dG values.

**Two references exist, and which one runs is reported, never hidden.**

* the RECORDED case -- 14 real ORCA outputs of a wB97X-D4/def2-TZVP
  CPCM(DCM) indolizine + Rh carbene reaction, in the private fixture store
  (LGPL-outside-the-repository fixtures, LICENSE_GUARD.md rule family 2). Read
  through ``delfin.fixtures_store.private_fixtures_path``.
* the SYNTHETIC reference committed at
  ``tests/fixtures/gibbs_profile/reference/indolizine_reference.json`` -- the
  real case's SHAPE, invented numbers, hand-computed dG. It runs when the
  store is not configured, so CI measures the arithmetic instead of skipping.

The numbers compared against are recorded/hand-computed ones, not recomputed
ones with the same arithmetic: a test that recomputed them with the code under
test would agree with a wrong arithmetic. ``synthetic`` in the reference says
which case ran, and the tests that only make sense for one of them are marked
so.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State,
    standard_state_shift_kcal,
)

REFERENCE = "tests/fixtures/gibbs_profile/reference/indolizine_reference.json"


@pytest.fixture(scope="module")
def reference() -> dict:
    """The case to measure: the recorded one when available, else synthetic.

    Both carry the same keys, so every test below runs on either. The
    synthetic one is committed and always present; the private store's
    recorded numbers take precedence when the store is configured, because
    they are the measurement this package was built to reproduce.
    """
    from delfin.fixtures_store import private_fixtures_path
    try:
        path = private_fixtures_path(REFERENCE)
    except LookupError:                              # no store configured
        path = None
    if path is not None and path.is_file():
        data = json.loads(path.read_text(encoding="utf-8"))
        data.setdefault("synthetic", False)
        return data
    here = Path(__file__).parent.parent / REFERENCE
    data = json.loads(here.read_text(encoding="utf-8"))
    data["synthetic"] = True
    return data


def _is_saddle(reference: dict, name: str) -> bool:
    """Whether a species was optimised as a saddle, from its file stub.

    Not the imaginary count: ``rh_carbene`` has one imaginary mode (a soft
    mode of the minimum) but was written by a plain ``Opt_`` run, while every
    real saddle carries ``OptTS`` in its stub. The imaginary count alone
    would call the educt a transition state.
    """
    return "OptTS" in reference["species"][name]["file"].rsplit("/", 1)[-1]


def _records(reference: dict) -> list[SpeciesRecord]:
    """One record per species, from the numbers the reference records.

    The route module sees records a discovery produced; the values here are
    the reference's own ``G_Eh``, which is what makes this a check of the
    arithmetic rather than of the ORCA files (those have their own tests in
    the discovery package). ``kind`` follows the recorded imaginary count.
    """
    out = []
    for key, species in reference["species"].items():
        imag = int(species.get("imag") or 0)
        saddle = _is_saddle(reference, key)
        out.append(SpeciesRecord(
            key=key, path=species["file"], calc="optts" if saddle else "opt",
            g_eh=float(species["G_Eh"]), e_eh=float(species["G_Eh"]),
            imag_cm=(-22.4,) * imag if imag else (),
            formula=species["formula"], charge=int(species["charge"]),
            multiplicity=1, temperature_k=float(reference["temperature_K"]),
            converged=True,
            kind=Kind.TS if saddle else Kind.MINIMUM))
    return out


def _route(reference: dict, **overrides) -> Route:
    """The indolizine route: SM, the two intermediates, four TS-2, products."""
    states = []
    for name, fragments in reference["states"].items():
        # A state is a saddle when one of its molecules was optimised as one.
        # The imaginary count cannot say: the carbene carries a soft mode but
        # is a minimum. The EC saddles are bimolecular (TS + Rh2OAc4), so a
        # fragment count cannot say either.
        kind = (Kind.TS if any(_is_saddle(reference, f) for f in fragments)
                else Kind.MINIMUM)
        states.append(State(name=name, fragments=tuple(fragments), kind=kind))
    # TS-1 was never computed: a hump between SM and the first intermediate.
    states.insert(1, State(name="TS-1-like", fragments=(), kind=Kind.TS))
    states.insert(2, State(name="TS-1-unlike", fragments=(), kind=Kind.TS))
    pathways = (
        Pathway("like -> E", ("SM", "TS-1-like", "Int-1-like-face",
                              "TS-2-like-face-to-E", "E_Z_diene")),
        Pathway("like -> Z", ("SM", "TS-1-like", "Int-1-like-face",
                              "TS-2-like-face-to-Z", "Z_Z_diene")),
        Pathway("unlike -> E", ("SM", "TS-1-unlike", "Int-1-unlike-face",
                                "TS-2-unlike-face-to-E", "E_Z_diene")),
        Pathway("unlike -> Z", ("SM", "TS-1-unlike", "Int-1-unlike-face",
                                "TS-2-unlike-face-to-Z", "Z_Z_diene")),
        Pathway("EC from E", ("E_Z_diene", "EC_TS_EZ", "EC_Product")),
        Pathway("EC from Z", ("Z_Z_diene", "EC_TS_ZZ", "EC_Product")),
    )
    fields = dict(title="Indolizine + Rh carbene", root="indolizine",
                  reference="SM", states=tuple(states), pathways=pathways,
                  temperature_k=float(reference["temperature_K"]),
                  standard_state="1atm", energy="gibbs", units="kcal/mol")
    fields.update(overrides)
    return Route(**fields)


def test_the_profile_reproduces_every_recorded_dg_within_0_01_kcal(reference):
    """The acceptance number: all 12 recorded dG, at 1 atm, within 0.01."""
    profile = gp_energies.build_profile(_route(reference),
                                        _records(reference))
    expected = reference["dG_kcal"]
    assert len(profile.points) == len(reference["states"]) + 2
    for state, want in expected.items():
        got = profile.point(state).dg_kcal
        assert got == pytest.approx(want, abs=0.01), (
            f"{state}: {got} vs recorded {want} kcal/mol")


def test_the_two_uncomputed_ts_are_humps_and_not_missing(reference):
    """TS-1 was never computed: no column, no energy, and not a hole."""
    profile = gp_energies.build_profile(_route(reference),
                                        _records(reference))
    for name in ("TS-1-like", "TS-1-unlike"):
        point = profile.point(name)
        assert point.dg_kcal is None
        assert point.kind is Kind.TS
        assert point.fragments == ()
    assert profile.missing == ()


def test_the_reference_state_is_exactly_zero(reference):
    assert gp_energies.build_profile(
        _route(reference), _records(reference)).point("SM").dg_kcal == 0.0


def test_one_molar_moves_the_unimolecular_states_by_one_shift(reference):
    """1 M: the states with one molecule move by one shift, the rest by none.

    The reaction adds indolizine + Rh carbene -> a diene + Rh2OAc4, so its
    bimolecular states (SM, the products, the EC states) keep their dG and
    every unimolecular state moves by ``standard_state_shift_kcal``.
    """
    records = _records(reference)
    atm = gp_energies.build_profile(_route(reference), records)
    molar = gp_energies.build_profile(
        _route(reference, standard_state="1M"), records)
    shift = standard_state_shift_kcal(reference["temperature_K"])
    counts = {name: len(frags) for name, frags in reference["states"].items()}
    moved = 0
    for name, n_fragments in counts.items():
        delta = molar.point(name).dg_kcal - atm.point(name).dg_kcal
        if n_fragments == 2:
            assert delta == pytest.approx(0.0, abs=1e-12), name
        else:
            assert delta == pytest.approx(-shift, abs=1e-9), name
            moved += 1
    assert moved == 6, "six unimolecular states in this reaction"


def test_kj_per_mol_is_the_kcal_number_times_4_184(reference):
    records = _records(reference)
    kcal = gp_energies.build_profile(_route(reference), records)
    kj = gp_energies.build_profile(_route(reference, units="kJ/mol"), records)
    for point in kcal.points:
        other = kj.point(point.state)
        if point.dg_kcal is None:
            assert other.dg_kcal is None
            continue
        assert other.dg_kcal == pytest.approx(point.dg_kcal * 4.184, abs=1e-9)


def test_a_state_of_another_composition_is_refused_and_named(reference):
    """A diene whose Rh2OAc4 was forgotten is the classic silent error."""
    states = list(_route(reference).states)
    broken = [State(s.name, tuple(f for f in s.fragments if f != "Rh2OAc4"),
                    s.kind) if s.name == "E_Z_diene" else s for s in states]
    route = _route(reference, states=tuple(broken))
    with pytest.raises(GibbsProfileError) as caught:
        gp_energies.build_profile(route, _records(reference))
    assert "E_Z_diene" in str(caught.value)
    assert "Rh2OAc4" in str(caught.value) or "Rh" in str(caught.value)


def test_a_fragment_that_was_not_read_is_refused_and_named(reference):
    records = [r for r in _records(reference) if r.key != "rh_carbene"]
    with pytest.raises(GibbsProfileError) as caught:
        gp_energies.build_profile(_route(reference), records)
    assert "rh_carbene" in str(caught.value)
