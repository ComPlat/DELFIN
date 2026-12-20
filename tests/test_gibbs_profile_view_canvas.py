"""The profile SVG carries negative dG, an axis label and one connector pair.

RED before this branch's view rework for the reason each test names: the
old ``_svg_profile`` had no ``viewBox``, clamped the y position at dG=100,
emitted no axis label and drew no connector, so every assertion below fails
on it. Green afterwards. Pure string assertions: no browser, no network, so
they run on every machine.
"""
import re

from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State)

from delfin.dashboard.gibbs_profile_view import (
    _points_layout, _svg_profile, _y_domain, _quantity_label,
    PLOT_BOTTOM, PLOT_TOP)


def make_profile(dgs, pathways=(), units='kcal/mol', energy='gibbs',
                 standard_state='1M', temperature_k=298.15):
    """A profile whose names are ``ref``, ``s1``, ``s2`` ... in route order."""
    names = ['ref'] + ['s%d' % i for i in range(1, len(dgs))]
    recs = tuple(SpeciesRecord(key='r%d' % i, path='r%d.out' % i)
                 for i in range(len(dgs)))
    route = Route(title='t', root='.', reference='ref', pathways=tuple(pathways),
                  states=tuple(State(name=n, fragments=('r%d' % i,))
                               for i, n in enumerate(names)),
                  units=units, energy=energy, standard_state=standard_state,
                  temperature_k=temperature_k)
    points = tuple(
        ProfilePoint(state=n, kind=Kind.TS if d is None else Kind.MINIMUM,
                     dg_kcal=d, g_total_eh=None, fragments=('r%d' % i,))
        for i, (n, d) in enumerate(zip(names, dgs)))
    return Profile(route=route, points=points, records=recs)


def svg_of(profile):
    return _svg_profile(profile, _points_layout(profile))


def bar_ys(svg):
    return [float(y) for y in
            re.findall(r'<rect class="gibbs-bar"[^>]* y="([-\d.]+)"', svg)]


def test_a_negative_dg_is_drawn_inside_the_view_box():
    """A downhill step below the reference used to be clipped away."""
    profile = make_profile([0.0, 12.5, -8.4, -15.2])
    svg = svg_of(profile)
    viewbox = re.search(r'viewBox="0 0 ([-\d.]+) ([-\d.]+)"', svg)
    assert viewbox, svg[:200]
    height = float(viewbox.group(2))
    ys = bar_ys(svg)
    assert len(ys) == 4, len(ys)
    lowest = max(ys)          # SVG y grows downward: the lowest dG is largest
    assert lowest <= height, (lowest, height)
    assert min(ys) >= 0.0, min(ys)
    # The two negative values sit BELOW the reference bar (larger y).
    assert ys[2] > ys[0] and ys[3] > ys[0], ys
    assert ys[2] < ys[3], ys   # -15.2 is lower than -8.4


def test_the_y_domain_spans_min_to_max_with_padding():
    low, high = _y_domain([0.0, 12.5, -8.4])
    assert low < -8.4, low
    assert high > 12.5, high
    assert low >= -8.4 - (12.5 + 8.4), low


def test_a_single_value_still_gets_a_finite_domain():
    low, high = _y_domain([5.0, 5.0])
    assert low < 5.0 < high, (low, high)


def test_the_axis_label_names_quantity_unit_state_and_temperature():
    svg = svg_of(make_profile([0.0, 3.0]))
    assert 'gibbs-y-label' in svg, svg[:300]
    assert 'kcal/mol' in svg
    assert '1M' in svg
    assert '298.15 K' in svg
    assert 'dG' in svg or '\u0394G' in svg


def test_an_electronic_profile_is_never_labelled_dg():
    label = _quantity_label(make_profile([0.0, 3.0], energy='electronic'))
    assert '\u0394G' not in label, label
    # the bars are relative to the reference: a difference, as the export
    # table writes it (dE)
    assert label.startswith('\u0394E ('), label


def test_a_composite_profile_is_labelled_dg():
    """Composite is E(single point) + (G - E)(freq): a Gibbs energy.

    RED before: the view drew ``ΔE`` on the axis of a composite profile while
    the export table of the same profile wrote ``dG``.
    """
    label = _quantity_label(make_profile([0.0, 3.0], energy='composite'))
    assert label.startswith('\u0394G ('), label


def test_one_connector_per_consecutive_pair_per_pathway():
    profile = make_profile(
        [0.0, 9.0, None, 4.0, 2.0],
        pathways=(Pathway(label='A', states=('ref', 's1', 's2')),
                  Pathway(label='B', states=('ref', 's3', 's4'))))
    svg = svg_of(profile)
    got = re.findall(r'class="gibbs-connector[^"]*" data-pathway="([^"]*)" '
                     r'data-from="([^"]*)" data-to="([^"]*)"', svg)
    assert ('A', 'ref', 's1') in got, got
    assert ('B', 'ref', 's3') in got, got
    assert ('B', 's3', 's4') in got, got
    # s1 and s2 are not both computed, so A contributes one connector only.
    assert sum(1 for g in got if g[0] == 'A') == 1, got


def test_the_connector_runs_from_the_right_end_to_the_left_end():
    profile = make_profile([0.0, 9.0],
                           pathways=(Pathway(label='A',
                                             states=('ref', 's1')),))
    svg = svg_of(profile)
    line = re.search(r'<line class="gibbs-connector"[^>]*x1="([-\d.]+)" '
                     r'y1="([-\d.]+)" x2="([-\d.]+)" y2="([-\d.]+)"', svg)
    assert line, svg
    x1, _y1, x2, _y2 = (float(v) for v in line.groups())
    assert x2 > x1, (x1, x2)
    bars = re.findall(r'<rect class="gibbs-bar"[^>]* x="([-\d.]+)"', svg)
    assert len(bars) == 2, bars
    left, right = float(bars[0]), float(bars[1])
    assert x1 >= left and x2 <= right + 1e-6, (x1, x2, left, right)


def test_an_uncomputed_ts_is_a_hump_with_no_number():
    profile = make_profile([0.0, None, 5.0])
    svg = svg_of(profile)
    assert 'class="gibbs-hump"' in svg, svg[:400]
    # No dG text for the hump: exactly two computed states, two values.
    values = re.findall(r'class="gibbs-dg"', svg)
    assert len(values) == 2, values


def test_the_svg_never_reaches_outside_the_dashboard_origin():
    svg = svg_of(make_profile([0.0, 3.0]))
    assert 'http://' not in svg and 'https://' not in svg
    assert '<script' not in svg


def test_a_hump_rises_from_its_neighbours_not_from_the_plot_floor():
    """The reference _hump(x0, y0, x1, y1, top) starts at y0 and ends at y1.

    Drawing the feet on the baseline instead made a barrier look like it rose
    out of nothing, unrelated to the two states it joins.
    """
    profile = make_profile(
        [0.0, 4.5, None, -3.0],
        pathways=[Pathway(label='A', states=('ref', 's1', 's2', 's3'))])
    svg = svg_of(profile)
    path = re.search(r'<path class="gibbs-hump"[^>]* d="([^"]+)"', svg)
    assert path, svg[:400]
    numbers = [float(v) for v in re.findall(r'[-\d.]+', path.group(1))]
    # M x0 y0 Q cx1 cy1 x y Q cx2 cy2 x1 y1
    y0, y1 = numbers[1], numbers[-1]
    apex = numbers[5]
    ys = sorted(bar_ys(svg))
    bar_centres = {round(y + 3, 2) for y in ys}
    for foot in (y0, y1):
        assert any(abs(foot - c) <= 3.5 for c in bar_centres), (
            'hump foot %.2f is not at a neighbour bar (%s)' % (foot, ys))
    # Apex above the higher (smaller y) of the two feet, by a visible rise.
    assert apex < min(y0, y1) - 1.0, (apex, y0, y1)
    # and inside the plot, never off the canvas.
    assert PLOT_TOP <= apex <= PLOT_BOTTOM, apex
