"""The profile figure is drawn by ``energy_profile``, the group's layout.

The tab first drew its own SVG: axis ticks at 13.6 / -4.7 / -23.1, value
labels running under the next bar, two pathways stacked in the same
columns. The figure now comes from ``energy_profile.draw`` -- the layout
``make_plot`` gives -- via ``export.figure_bytes``, and is an export format
(``png``, ``svg``) next to the tables. Synthetic profiles, no calculation.
"""
from __future__ import annotations

import math

import pytest

from delfin.gibbs_profile import export
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, State)


def _profile(values, *, units="kcal/mol", energy="gibbs", missing=()):
    """One pathway through ``values`` (name -> dG, None = no number)."""
    states = tuple(
        State(name=n, fragments=() if v is None and n.startswith("TS")
              else (n,),
              kind=Kind.TS if n.startswith("TS") else Kind.MINIMUM)
        for n, v in values.items())
    route = Route(title="t", root=".", reference=next(iter(values)),
                  states=states, units=units, energy=energy,
                  standard_state="1atm" if energy == "electronic" else "1M",
                  pathways=(Pathway("mechanism", tuple(values)),))
    points = tuple(ProfilePoint(state=s.name, kind=s.kind, dg_kcal=v,
                                g_total_eh=None, fragments=s.fragments)
                   for s, v in zip(states, values.values()))
    return Profile(route=route, points=points, records=(),
                   missing=tuple(missing))


CHAIN = {"TS1-educt": 0.0, "TS1": 9.41, "TS1-product": -7.53,
         "TS2-educt": -8.79, "TS2": 5.02, "TS2-product": -18.83}


def test_the_figure_is_a_png_and_an_svg():
    profile = _profile(CHAIN)
    assert export.figure_bytes(profile, "png")[:8] == b"\x89PNG\r\n\x1a\n"
    assert b"<svg" in export.figure_bytes(profile, "svg")[:400]


def test_an_uncomputed_ts_is_a_hump_and_a_missing_minimum_is_left_out():
    profile = _profile({"SM": 0.0, "TS-x": None, "INT": -3.0, "GONE": None,
                        "P": -9.0})
    (pathway,) = export.figure_pathways(profile)
    assert pathway.states == ("SM", "TS-x", "INT", "P")
    assert pathway.values == (0.0, None, -3.0, -9.0)


def test_the_y_ticks_are_round_numbers():
    ax = export.figure(_profile(CHAIN)).axes[0]
    ticks = [t for t in ax.get_yticks()
             if ax.get_ylim()[0] <= t <= ax.get_ylim()[1]]
    step = ticks[1] - ticks[0]
    mantissa = step / 10 ** math.floor(math.log10(step))
    assert round(mantissa, 6) in (1.0, 2.0, 2.5, 5.0), ticks
    assert all(abs(t / step - round(t / step)) < 1e-9 for t in ticks), ticks


def test_no_two_value_labels_overlap():
    fig = export.figure(_profile(CHAIN))
    renderer = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer) for t in fig.axes[0].texts]
    assert len(boxes) == len(CHAIN)
    for i, a in enumerate(boxes):
        for b in boxes[i + 1:]:
            assert not a.overlaps(b), (a, b)


def test_the_axis_names_the_quantity_and_the_unit():
    gibbs = export.figure(_profile(CHAIN)).axes[0].get_ylabel()
    assert "G" in gibbs and "kcal" in gibbs, gibbs
    electronic = export.figure(
        _profile(CHAIN, energy="electronic", units="kJ/mol")).axes[0]
    assert "E" in electronic.get_ylabel() and "kJ" in electronic.get_ylabel()
    assert "G" not in electronic.get_ylabel().replace("kJ", "")


def test_nothing_to_draw_is_refused_with_a_reason():
    from delfin.gibbs_profile.types import GibbsProfileError
    with pytest.raises(GibbsProfileError, match="nothing to draw"):
        export.figure_bytes(_profile({"SM": 0.0, "P": None}))


def test_each_bar_has_a_click_box_over_its_bar_and_its_value():
    profile = _profile(CHAIN)
    fig = export.figure(profile)
    spots = export.figure_spots(profile, fig)
    assert [s["state"] for s in spots] == list(CHAIN)
    width, height = fig.canvas.get_width_height()
    renderer = fig.canvas.get_renderer()
    labels = {t.get_text(): t.get_window_extent(renderer)
              for t in fig.axes[0].texts}
    to_px = fig.axes[0].transData.transform
    from delfin.agent.energy_profile import placed
    column = {s: c for pw in placed(export.figure_pathways(profile))
              for c, s, _ in pw.points()}
    for spot in spots:
        left, right = spot["left"] * width, \
            (spot["left"] + spot["width"]) * width
        top, bottom = (1 - spot["top"]) * height, \
            (1 - spot["top"] - spot["height"]) * height
        x, y = to_px((column[spot["state"]], CHAIN[spot["state"]]))
        assert left < x < right and bottom < y < top, spot
        box = labels[spot["value"]]
        assert left <= box.x0 + 1 and box.x1 - 1 <= right, (spot, box)
        assert bottom <= box.y0 + 1 and box.y1 - 1 <= top, (spot, box)
    for a, b in zip(spots, spots[1:]):
        assert a["left"] + a["width"] < b["left"], "columns never overlap"
