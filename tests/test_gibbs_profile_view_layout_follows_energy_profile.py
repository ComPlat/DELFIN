"""The view draws with the figure's layout, not a second one of its own.

``delfin.agent.energy_profile`` draws the static figure: tab10 colours, a hump
0.12 of the plot above its higher neighbour, numbers with a real minus sign
(U+2212). The view had its own five colours, a 0.10 hump and an ASCII minus,
and two close states in one column printed their labels on top of each other
(four TS-1 labels overlapped on a real route). Profiles are built in memory.
"""
from __future__ import annotations

import re
from collections import defaultdict

from matplotlib import colormaps
from matplotlib.colors import to_hex

from delfin.agent import energy_profile
from delfin.dashboard import gibbs_profile_view as view
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State)


def _branched(dgs=(0.0, -3.10, -3.05, -3.00, -2.95)) -> Profile:
    """A reference and four products of one step, all in one column."""
    names = ("ref", "Pa", "Pb", "Pc", "Pd")
    states = tuple(State(n, (f"r{i}",)) for i, n in enumerate(names))
    route = Route(title="t", root=".", reference="ref", states=states,
                  pathways=tuple(Pathway(n, ("ref", n)) for n in names[1:]))
    points = tuple(ProfilePoint(state=s.name, kind=Kind.MINIMUM, dg_kcal=dg,
                                g_total_eh=None, fragments=s.fragments)
                   for s, dg in zip(states, dgs))
    records = tuple(SpeciesRecord(key=f"r{i}", path=f"r{i}.out")
                    for i in range(len(names)))
    return Profile(route=route, points=points, records=records)


def _svg(profile: Profile) -> str:
    return view._svg_profile(profile, view._points_layout(profile))


def test_the_colours_are_the_figure_s_tab10():
    tab10 = tuple(to_hex(c) for c in colormaps["tab10"].colors)
    assert view.PATHWAY_COLOURS == tab10


def test_the_hump_rises_as_far_as_in_the_figure():
    assert view.HUMP_RISE == energy_profile._HUMP == 0.12


def test_a_negative_value_carries_a_real_minus_sign():
    svg = _svg(_branched())
    values = re.findall(r'<text class="gibbs-dg"[^>]*>([^<]*)</text>', svg)
    assert any(v.startswith("−3.10") for v in values), values
    assert not any(v.startswith("-") for v in values), values


def test_labels_in_one_column_do_not_overlap():
    svg = _svg(_branched())
    by_x = defaultdict(list)
    for x, y in re.findall(
            r'<text class="gibbs-(?:bar-label|dg)" x="([\d.]+)" y="([\d.]+)"',
            svg):
        by_x[x].append(float(y))
    crowded = [ys for ys in by_x.values() if len(ys) > 2]
    assert crowded, "the four products should share one column"
    for ys in crowded:
        ys.sort()
        gaps = [b - a for a, b in zip(ys, ys[1:])]
        assert min(gaps) >= view.LABEL_GAP, ys
