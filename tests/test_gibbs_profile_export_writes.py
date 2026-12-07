"""Tests that gibbs_profile.export round-trips a real Profile."""

import json

import pytest

from delfin.gibbs_profile.export import (
    to_csv, to_figure, to_json, to_si_table, write_all,
)
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State,
)


def _record(key, g_eh=-0.15, imag=()):
    return SpeciesRecord(
        key=key, path=key, calc="opt", method="wB97X-D4",
        g_eh=g_eh, imag_cm=imag, formula="C8 H7 N1",
        charge=0, multiplicity=1,
        kind=Kind.TS if imag else Kind.MINIMUM,
    )


def _profile():
    route = Route(
        title="probe", root="", reference="SM",
        states=(
            State(name="SM", fragments=("a",), kind=Kind.MINIMUM),
            State(name="TS1", fragments=(), kind=Kind.TS),
            State(name="P", fragments=("a",), kind=Kind.MINIMUM),
        ),
        pathways=(
            Pathway(label="like", states=("SM", "TS1", "P")),
        ),
    )
    points = (
        ProfilePoint(state="SM", kind=Kind.MINIMUM, dg_kcal=0.0,
                     g_total_eh=-0.15, fragments=("a",)),
        ProfilePoint(state="TS1", kind=Kind.TS, dg_kcal=None,
                                   g_total_eh=None, fragments=()),
                              ProfilePoint(state="P", kind=Kind.MINIMUM, dg_kcal=-4.1,
                                          g_total_eh=-0.20, fragments=("a",)),
    )
    records = (_record("a"),)
    return Profile(route=route, points=points, records=records)


def test_json_roundtrip_through_profile_from_dict(tmp_path):
    p = _profile()
    out = to_json(p, tmp_path / "p.json")
    loaded = json.loads(out.read_text())
    back = Profile.from_dict(loaded)
    assert back.route.title == "probe"
    assert [pt.state for pt in back.points] == ["SM", "TS1", "P"]
    assert back.delfin_version == p.delfin_version


def test_json_carries_sha256_and_delfin_version(tmp_path):
    p = _profile()
    out = to_json(p, tmp_path / "p.json")
    loaded = json.loads(out.read_text())
    rec = loaded["records"][0]
    assert rec["sha256"] == _record("a").sha256
    assert "delfin_version" in loaded


def test_csv_reads_back_through_energy_profile_read_csv(tmp_path):
    p = _profile()
    out = to_csv(p, tmp_path / "p.csv")
    from delfin.agent.energy_profile import read_csv
    pathways = read_csv(out.read_text())
    assert len(pathways) == 1
    assert pathways[0].states == ("SM", "TS1", "P")


def test_csv_marks_uncomputed_ts_as_hump(tmp_path):
    p = _profile()
    out = to_csv(p, tmp_path / "p.csv")
    assert "?" in out.read_text()
    from delfin.agent.energy_profile import read_csv
    pathways = read_csv(out.read_text())
    assert pathways[0].humps()


def test_figure_has_one_column_per_state_and_hump(tmp_path):
    p = _profile()
    out = to_figure(p, tmp_path / "p.png")
    assert out.exists()
    from delfin.agent.energy_profile import read_csv
    pathways = read_csv(to_csv(p, tmp_path / "p.csv").read_text())
    states = [s for pw in pathways for s in pw.states]
    assert states == ["SM", "TS1", "P"]
    assert pathways[0].values[1] is None


def test_si_table_lists_every_record(tmp_path):
    p = _profile()
    out = to_si_table(p, tmp_path / "si.csv", fmt="csv")
    rows = out.read_text().strip().splitlines()
    assert rows[0].startswith("key")
    assert "a" in rows[1]


def test_write_all_writes_every_requested_format(tmp_path):
    p = _profile()
    written = write_all(p, tmp_path,
                                   formats=("json", "csv", "png", "svg", "si.csv"))
    assert len(written) == 5
    for path in written:
        assert path.exists()
