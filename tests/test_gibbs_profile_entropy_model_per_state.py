"""Every G states its entropy treatment, and discover reads it from the output.

A dG computed with ORCA's quasi-RRHO and one computed with plain RRHO are
not comparable, so the record has to carry which treatment its thermal
correction used. The reader for that already exists in
:func:`delfin.orca_read.read_thermochemistry`; these tests pin that
``discover`` uses it (both wordings, and the "output does not say" case) and
that a profile built across treatments is refused at the grade of a mixed
level of theory.

The two ORCA-format fixtures are hand-written synthetic text with the
mandated first line; the numbers in them are invented and no real output.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.discover import discover, read_record
from delfin.gibbs_profile.types import (
    Kind, Pathway, Route, SpeciesRecord, State)

FIXTURES = (Path(__file__).parent / "fixtures" / "gibbs_profile"
            / "synthetic" / "entropy_model")


# --------------------------------------------------------------------------
# round trip: the field survives JSON, and a dict without it still loads
# --------------------------------------------------------------------------

def test_entropy_model_round_trips_through_a_dict():
    record = SpeciesRecord(key="SM/a", path="SM/a/a.out",
                           entropy_model="qRRHO", temperature_k=298.15)
    data = record.to_dict()
    assert data["entropy_model"] == "qRRHO"
    assert SpeciesRecord.from_dict(data).entropy_model == "qRRHO"


def test_a_legacy_dict_without_entropy_model_still_loads():
    """Profiles written before the field existed must keep loading."""
    record = SpeciesRecord(key="SM/a", path="SM/a/a.out")
    legacy = record.to_dict()
    legacy.pop("entropy_model")
    loaded = SpeciesRecord.from_dict(legacy)
    assert loaded.entropy_model is None
    assert loaded.key == "SM/a"


def test_the_default_is_none_not_a_guess():
    assert SpeciesRecord(key="k", path="p").entropy_model is None


# --------------------------------------------------------------------------
# discover: both wordings, read through delfin.orca_read
# --------------------------------------------------------------------------

@pytest.mark.parametrize("folder,expected", [("qrrho", "qRRHO"),
                                             ("rrho", "RRHO")])
def test_discover_reads_the_entropy_model_of_an_orca_output(folder, expected):
    record = discover(FIXTURES / folder)[0]
    assert record.entropy_model == expected
    assert record.temperature_k == pytest.approx(298.15)
    assert record.g_eh is not None, "the G line of a real output must read"


def test_an_output_that_does_not_state_the_model_reports_none(tmp_path):
    """Silence is not a value: no entropy line -> None, not "qRRHO"."""
    text = (FIXTURES / "qrrho" / "qrrho.out").read_text(encoding="utf-8")
    stripped = "\n".join(line for line in text.splitlines()
                         if "QRRHO of S. Grimme" not in line
                         and "RRHO" not in line)
    target = tmp_path / "silent" / "silent.out"
    target.parent.mkdir(parents=True)
    target.write_text(stripped, encoding="utf-8")
    record = read_record(target, tmp_path)
    assert record.entropy_model is None


def test_xtb_stays_none_because_its_output_does_not_say():
    """An xtb run has no entropy line; the record must not borrow ORCA's."""
    text = ("# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"
            "         program call               : xtb\n"
            "xtb version 6.6.1\n"
            "TOTAL FREE ENERGY     -12.34567890 Eh\n"
            "normal end of the xtb program\n")
    import tempfile
    with tempfile.TemporaryDirectory() as tmpdir:
        target = Path(tmpdir) / "run" / "run.out"
        target.parent.mkdir(parents=True)
        target.write_text(text, encoding="utf-8")
        record = read_record(target, Path(tmpdir))
    assert record.program == "xtb"
    assert record.entropy_model is None
    assert record.g_eh == pytest.approx(-12.34567890)


# --------------------------------------------------------------------------
# build_profile: mixing treatments is a refusal-grade warning
# --------------------------------------------------------------------------

def _record(key: str, g: float, model, temperature=298.15) -> SpeciesRecord:
    """A priced record with a real composition, so the balance check runs."""
    return SpeciesRecord(key=key, path=f"{key}/{key}.out", calc="opt",
                         method="wB97X-D4", basis="def2-SVP",
                         g_eh=g, temperature_k=temperature,
                         entropy_model=model, formula="C1 H4",
                         charge=0, multiplicity=1, kind=Kind.MINIMUM)


def _profile_of(records, states, pathways):
    route = Route(title="t", root=".", reference="A",
                  temperature_k=298.15, states=tuple(states),
                  pathways=tuple(pathways), standard_state="1atm")
    return gp_energies.build_profile(route, records)


def test_a_profile_that_mixes_the_two_models_is_warned_about():
    records = [_record("A", -100.0, "qRRHO"), _record("B", -99.9, "RRHO")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    mixed = [w for w in profile.warnings if "mixed entropy model" in w]
    assert mixed, f"no mixed-model warning in {profile.warnings}"
    assert "qRRHO" in mixed[0] and "RRHO" in mixed[0]
    assert "A" in mixed[0] and "B" in mixed[0]
    assert "one profile is one entropy treatment" in mixed[0]


def test_records_that_state_no_model_are_named():
    records = [_record("A", -100.0, None), _record("B", -99.9, None)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    unknown = [w for w in profile.warnings if "entropy model not stated" in w]
    assert unknown, f"no unknown-model warning in {profile.warnings}"
    assert "A" in unknown[0] and "B" in unknown[0]


def test_one_model_across_the_profile_raises_no_entropy_warning():
    records = [_record("A", -100.0, "qRRHO"), _record("B", -99.9, "qRRHO")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    assert not [w for w in profile.warnings if "entropy" in w.lower()]


# --------------------------------------------------------------------------
# the summary line: units, standard state, temperature, entropy model
# --------------------------------------------------------------------------

def test_the_summary_names_the_entropy_model_and_temperature():
    records = [_record("A", -100.0, "qRRHO"), _record("B", -99.9, "qRRHO")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    line = profile.summary()
    assert "1 atm" in line, line
    assert "298.15 K" in line, line
    assert "entropy qRRHO" in line, line
    assert "kcal/mol" in line, line


def test_the_summary_says_mixed_when_the_profile_mixes_models():
    records = [_record("A", -100.0, "qRRHO"), _record("B", -99.9, "RRHO")]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    line = profile.summary()
    assert "entropy mixed" in line, line
    assert "RRHO" in line and "qRRHO" in line


def test_the_summary_says_not_stated_rather_than_guessing():
    records = [_record("A", -100.0, None), _record("B", -99.9, None)]
    states = [State("A", ("A",), Kind.MINIMUM),
              State("B", ("B",), Kind.MINIMUM)]
    profile = _profile_of(records, states, [Pathway("p", ("A", "B"))])
    assert "not stated" in profile.summary()
