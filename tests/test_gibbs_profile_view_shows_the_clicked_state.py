"""The 3D viewer shows the structure of the state that was clicked.

A route names its states (``SM``, ``TS-1``, ``P``) and prices them from
fragments whose records are keyed by output path (``SM/cat/cat``). The view
used to look a record up by the state's NAME, which only works when the two
happen to be equal -- as they are in the other view fixtures, and as they
never are in a real reaction folder. There the viewer stayed empty, Play was
never offered for a saddle, and a click on a bar changed nothing.

RED on the base for that reason: ``_record_for('TS-1')`` is None, the first
render shows nothing, and a ``select`` message renders nothing.
``test_an_uncomputed_ts_has_no_structure`` is the exception: it guards
behaviour the base already had (None for a state without fragments) so the
new lookup cannot start inventing a structure for a hump.
"""
import json

import pytest

import delfin.dashboard.molecule_viewer as molecule_viewer
from delfin.dashboard.gibbs_profile_view import ProfileView
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State)


def _xyz(tag: str, n_atoms: int) -> str:
    """An invented geometry whose comment line names it."""
    atoms = "".join(f"H {i:.3f} 0.000 0.000\n" for i in range(n_atoms))
    return f"{n_atoms}\n{tag}\n{atoms}"


RECORDS = (
    SpeciesRecord(key="SM/cat/cat", path="SM/cat/cat.out", xyz=_xyz("cat", 5)),
    SpeciesRecord(key="SM/sub/sub", path="SM/sub/sub.out", xyz=_xyz("sub", 2)),
    SpeciesRecord(key="TS-1/t/t", path="TS-1/t/t.out", xyz=_xyz("ts", 7),
                  imag_cm=(-450.0,), imag_mode=(0.1, 0.0, 0.0) * 7),
    SpeciesRecord(key="P/p/p", path="P/p/p.out", xyz=_xyz("prod", 7)),
)

STATES = (
    ("SM", ("SM/cat/cat", "SM/sub/sub"), Kind.MINIMUM, 0.0),
    ("TS-1", ("TS-1/t/t",), Kind.TS, 12.0),
    ("TS-2", (), Kind.TS, None),                 # nobody computed it
    ("P", ("P/p/p",), Kind.MINIMUM, -5.0),
)


def _profile() -> Profile:
    route = Route(title="t", root=".", reference="SM",
                  states=tuple(State(name=n, fragments=f, kind=k)
                               for n, f, k, _ in STATES),
                  pathways=(Pathway(label="A",
                                    states=tuple(n for n, *_ in STATES)),))
    points = tuple(ProfilePoint(state=n, kind=k, dg_kcal=dg, g_total_eh=None,
                                fragments=f) for n, f, k, dg in STATES)
    return Profile(route=route, points=points, records=RECORDS)


@pytest.fixture()
def rendered(monkeypatch):
    """The comment line of every geometry handed to the 3D viewer."""
    shown = []

    def fake_render(output_widget, xyz_text, **kwargs):
        shown.append(xyz_text.splitlines()[1])
        return "vid-%d" % len(shown)

    monkeypatch.setattr(molecule_viewer, "render_xyz_static_div", fake_render)
    return shown


def _view() -> ProfileView:
    view = ProfileView(run_js=lambda script: None)
    view.show(_profile())
    return view


def _click(view: ProfileView, state: str, seq: int) -> None:
    view.sync.value = "select:" + json.dumps({"seq": seq, "state": state})


def test_a_state_finds_its_structure_through_its_fragments():
    view = _view()
    assert view._record_for("TS-1").key == "TS-1/t/t"
    assert view._record_for("P").key == "P/p/p"


def test_a_two_fragment_state_shows_its_larger_fragment():
    assert _view()._record_for("SM").key == "SM/cat/cat"


def test_an_uncomputed_ts_has_no_structure():
    assert _view()._record_for("TS-2") is None


def test_the_first_render_shows_the_saddle_and_offers_play(rendered):
    view = _view()
    assert rendered == ["ts"], rendered
    assert view._has_mode is True


def test_a_click_shows_the_clicked_state(rendered):
    view = _view()
    _click(view, "P", 1)
    assert rendered[-1] == "prod", rendered
    _click(view, "SM", 2)
    assert rendered[-1] == "cat", rendered


def test_play_follows_the_clicked_state(rendered):
    view = _view()
    _click(view, "P", 1)
    assert view._has_mode is False       # a minimum has no mode to play
    _click(view, "TS-1", 2)
    assert view._has_mode is True


def test_a_click_on_an_uncomputed_ts_keeps_the_last_structure(rendered):
    view = _view()
    _click(view, "P", 1)
    _click(view, "TS-2", 2)
    assert rendered[-1] == "prod", rendered
