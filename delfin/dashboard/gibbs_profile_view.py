"""Interactive Gibbs profile view: SVG profile, drag-to-order, click-to-build
pathways, and ONE 3Dmol viewer reusing :mod:`delfin.dashboard.molecule_viewer`.

The Python side is the owner of the route: the browser only reports
gestures through the hidden-``Text`` sync pattern of ``molecule_viewer.py``
(property setter + ``input`` event into a ``display:none`` Text widget).
No foreign script and no network access: every number and name reaches the
page through ``escape_text`` / ``_attr`` / ``json.dumps``, never string assembly
of unescaped values.
"""
from __future__ import annotations

import html
import json
from dataclasses import replace
from typing import Any, Callable, Dict, List, Optional, Tuple

import ipywidgets as widgets

from matplotlib.colors import to_hex as _to_hex

from delfin.agent import energy_profile as _ep
from delfin.agent.energy_profile import Pathway as _LayoutPathway
from delfin.agent.energy_profile import placed as _placed
from delfin.dashboard import output_guard
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, State)

#: Label of a TS the user inserted but nobody computed. It says so in the
#: route data, so a file written from this view never reads as a barrier
#: somebody measured.
NOT_COMPUTED_LABEL = 'not computed'

#: Largest atom displacement in Angstrom the animation aims for.
DEFAULT_AMPLITUDE = 0.3

#: Frames for one sine period of the imaginary-mode animation.
N_FRAMES = 20

#: CSS class of the hidden Text the browser gestures are written into.
SYNC_CSS = 'gibbs-profile-sync'

#: Columns the SVG layout reserves for one state's bar.
BAR_W = 110.0
BAR_GAP = 16.0

#: Half the width of a drawn bar, in SVG units.
BAR_HALF = 40.0
#: Vertical canvas: plot area between these two y values, in SVG units.
SVG_W, SVG_H = 800.0, 300.0
PLOT_TOP, PLOT_BOTTOM = 56.0, 232.0
MARGIN_LEFT, MARGIN_RIGHT = 64.0, 24.0
#: Padding above the highest and below the lowest dG, as a fraction of the
#: span. Large enough that a hump (``HUMP_RISE``) still fits inside.
PAD_FRACTION = 0.15
#: An uncomputed TS rises this fraction of the plot height above the higher
#: of its two neighbours: the figure's own value (``energy_profile._HUMP``).
HUMP_RISE = _ep._HUMP
#: One colour per pathway, in the order the route lists them: the figure's
#: tab10 cycle (``energy_profile._colours``), as SVG hex colours.
PATHWAY_COLOURS = tuple(_to_hex(c) for c in _ep._colours(10))
#: Labels of one column closer than this (SVG units) are moved apart.
LABEL_GAP = 13.0


def _number(value: float, digits: int = 2) -> str:
    """A number as the figure writes it: real minus sign (U+2212), no -0."""
    if digits == 2:
        return _ep._value_text(value)
    text = f"{value:.{digits}f}"
    if float(text) == 0.0:
        text = text.lstrip("-")
    return text.replace("-", "\u2212")


class _Slots:
    """Vertical label positions taken per column: a label that would land
    within :data:`LABEL_GAP` of one already placed in its column moves down
    until it is clear. The figure (``energy_profile.draw``) moves a crowded
    value label to the other side of its bar; the SVG has two labels per
    bar, so it shifts instead."""

    def __init__(self) -> None:
        self._taken: Dict[Any, List[float]] = {}

    def place(self, column: Any, y: float) -> float:
        taken = self._taken.setdefault(column, [])
        while any(abs(y - other) < LABEL_GAP for other in taken):
            y += LABEL_GAP
        taken.append(y)
        return y


def _quantity_label(profile: Profile) -> str:
    """The y-axis label: quantity, unit, standard state and temperature.

    The symbol is the export table's (:func:`delfin.gibbs_profile.export.
    _quantity`): ``ΔG`` for a Gibbs or composite profile (composite is
    E(single point) + (G - E)(freq), a free energy), ``ΔE`` for an electronic
    one. The bars are relative to the reference, hence the Δ. One table for
    both, so the axis and the exported file cannot name one number twice.
    """
    from delfin.gibbs_profile.export import _quantity
    route = profile.route
    symbol = '\u0394' + _quantity(profile)
    unit = getattr(route, 'units', 'kcal/mol') or 'kcal/mol'
    state = getattr(route, 'standard_state', '1M') or '1M'
    temp = float(getattr(route, 'temperature_k', 298.15) or 298.15)
    return '%s (%s, %s, %.2f K)' % (symbol, unit, state, temp)


def _y_domain(values) -> Tuple[float, float]:
    """``(low, high)`` in data units: min..max of the drawn values, padded.

    The span runs from the LOWEST value to the highest, so a downhill step
    below the reference (a negative dG) keeps its place on the canvas
    instead of being clipped at zero.
    """
    vals = [float(v) for v in values if v is not None]
    if not vals:
        return -0.5, 1.0
    low, high = min(vals), max(vals)
    span = high - low
    if span <= 0.0:
        span = max(abs(high), 1.0) * 0.25
    pad = max(span * PAD_FRACTION, 0.25)
    return low - pad, high + pad


def _columns(profile: Profile, order: Optional[List[str]] = None,
             pathways: Optional[List[Pathway]] = None) -> Dict[str, int]:
    """``state -> column`` in the group's layout.

    The route's pathways go through :func:`delfin.agent.energy_profile.placed`,
    so a state shared by two pathways keeps ONE column and a branch lines up
    by its names. States no pathway mentions follow on the right, in route
    order: every state gets a column, so none is left undrawable.

    ``order`` (a state-name list the browser reported) and ``pathways``
    (the pathways the user built) replace the route's own, because Python
    owns the route: the browser only proposed the new arrangement.
    """
    values = {p.state: p.dg_kcal for p in profile.points}
    columns: Dict[str, int] = {}
    routes = tuple(pathways if pathways is not None
                   else (getattr(profile.route, 'pathways', ()) or ()))
    if routes:
        try:
            placed = _placed([_LayoutPathway(
                label=pw.label, states=tuple(pw.states),
                values=tuple(values.get(s) for s in pw.states))
                for pw in routes])
        except (TypeError, ValueError, KeyError):
            placed = []
        for pathway in placed:
            for column, state, _value in pathway.points():
                columns.setdefault(state, column)
    nxt = (max(columns.values()) + 1) if columns else 0
    for point in profile.points:
        if point.state not in columns:
            if point.dg_kcal is None:
                # An uncomputed state has no value, so it draws as a HUMP
                # between its neighbours -- it never gets a column. Giving it
                # one (the first draft did) drew the hump beside the pair it
                # joins instead of between them, and left an empty gap where
                # a bar would be.
                continue
            columns[point.state] = nxt
            nxt += 1
    if order:
        # A reported order wins: the states it names keep the relative order
        # the user dropped them in, and any state it omits stays on the right.
        for column, state in enumerate(str(s) for s in order):
            if state in columns:
                columns[state] = column
    return columns


def _y_for(value, low: float, high: float) -> float:
    """Data value -> SVG y, inside ``[PLOT_TOP, PLOT_BOTTOM]``."""
    if high <= low:
        return (PLOT_TOP + PLOT_BOTTOM) / 2.0
    frac = (float(value) - low) / (high - low)
    return PLOT_BOTTOM - frac * (PLOT_BOTTOM - PLOT_TOP)


def escape_text(value: str) -> str:
    """HTML-escape a state name for the SVG label, quotes included."""
    return html.escape(str(value), quote=True)


def _unit_label(profile: Profile) -> str:
    """The unit the profile's numbers are in, for a label or an axis.

    ``build_profile`` converts once, so every ``dg_kcal`` of the profile is
    in ``route.units`` -- the field's name is a legacy of the kcal/mol
    default and must not be read as its unit. A kJ/mol profile labelled
    kcal/mol understates every barrier by a factor of 4.184.
    """
    units = getattr(profile.route, "units", "kcal/mol")
    return units if units in ("kcal/mol", "kJ/mol") else "kcal/mol"


def _attr(value) -> str:
    """A complete, safe HTML attribute value: ``"escaped"``, quotes included.

    The SVG is markup, not JavaScript: ``js_string_literal`` backslash-escapes
    a quote, which the HTML parser does NOT treat as escaped -- it ends the
    attribute at that quote and the rest of the element becomes garbage. The
    HTML rule is what applies here, so ``&quot;`` is used and the attribute is
    returned with its own quotes to make the mistake impossible to repeat.
    """
    return '"%s"' % (escape_text(value).replace("'", '&#39;'))


def _column_x(column: int) -> float:
    """The x CENTRE of a column's bar in the group's layout."""
    return MARGIN_LEFT + BAR_HALF + column * (BAR_W + BAR_GAP)


def _hump_x(profile: Profile, state: str, x_by_state: Dict[str, float],
            routes) -> Optional[float]:
    """Where an UNCOMPUTED state's hump sits: between its two neighbours.

    ``energy_profile._hump(x0, y0, x1, y1, top)`` spans the gap between two
    computed states, so the hump belongs half way between their bar CENTRES.
    A state with no computed neighbour either side has no gap to sit in and
    returns ``None`` -- the caller then leaves it off rather than drawing it
    on top of a bar.
    """
    for pathway in tuple(routes or ()):
        names = [str(s) for s in pathway.states]
        if str(state) not in names:
            continue
        i = names.index(str(state))
        left = next((x_by_state[n] for n in reversed(names[:i])
                     if n in x_by_state), None)
        right = next((x_by_state[n] for n in names[i + 1:]
                      if n in x_by_state), None)
        if left is not None and right is not None:
            return (left + right) / 2.0
    return None


def _points_layout(profile: Profile, order: Optional[List[str]] = None,
                   pathways: Optional[List[Pathway]] = None) -> List[Dict[str, Any]]:
    """One entry per state: its column, its bar centre and its dG.

    ``x`` is the CENTRE of the state's bar in the group's column layout, so
    two states of one pathway line up and a connector can run from the
    right end of one bar to the left end of the next. An uncomputed state has
    NO column (it draws as a hump between its neighbours, as in
    :func:`delfin.agent.energy_profile.draw`) and its ``x`` is that gap's
    centre; ``x`` is ``None`` when the profile gives it no gap.
    """
    routes = tuple(pathways if pathways is not None
                   else (getattr(profile.route, 'pathways', ()) or ()))
    columns = _columns(profile, order=order, pathways=pathways)
    x_by_state = {name: _column_x(column)
                  for name, column in columns.items()
                  if any(p.state == name and p.dg_kcal is not None
                         for p in profile.points)}
    out = []
    for i, point in enumerate(profile.points):
        if point.dg_kcal is None:
            # A hump always has to be drawn: dropping one left the picture
            # empty at the state (and a pathway-less profile has no gap to
            # offer). Between two neighbours it sits in their gap; failing
            # that it keeps its own column, as before.
            x = _hump_x(profile, point.state, x_by_state, routes)
            out.append({'state': point.state, 'kind': point.kind,
                        'dg': None, 'column': None if x is not None else i,
                        'x': _column_x(i) if x is None else x})
            continue
        column = columns.get(point.state, i)
        out.append({'state': point.state, 'kind': point.kind,
                    'dg': point.dg_kcal, 'column': column,
                    'x': _column_x(column)})
    return out


def _connectors(profile: Profile, points: List[Dict[str, Any]],
                low: float, high: float,
                pathways: Optional[List[Pathway]] = None) -> List[str]:
    """Dashed lines, one per consecutive pair of computed states per pathway.

    Drawn from the RIGHT end of one state's bar to the LEFT end of the next,
    in the pathway's colour -- the placement of
    :func:`delfin.agent.energy_profile.draw`, so the browser view and the
    printed figure agree. An uncomputed TS between the two turns the line
    into a hump: it is a shape, never a value.
    """
    by_state = {pt['state']: pt for pt in points}
    values = {pt['state']: pt['dg'] for pt in points}
    routes = tuple(pathways if pathways is not None
                   else (getattr(profile.route, 'pathways', ()) or ()))
    parts: List[str] = []
    for index, pathway in enumerate(routes):
        colour = PATHWAY_COLOURS[index % len(PATHWAY_COLOURS)]
        names = [str(s) for s in pathway.states]
        # Walk the pathway in reading order; a pair of COMPUTED states that
        # are neighbours in the pathway (with only uncomputed states between)
        # gets one dashed line, because an uncomputed state has no column.
        known = [s for s in names if s in by_state and values.get(s) is not None]
        for left, right in zip(known, known[1:]):
            a, b = by_state[left], by_state[right]
            x0 = a['x'] + BAR_HALF if a['column'] <= b['column'] else a['x'] - BAR_HALF
            x1 = b['x'] - BAR_HALF if a['column'] <= b['column'] else b['x'] + BAR_HALF
            y0 = _y_for(values[left], low, high)
            y1 = _y_for(values[right], low, high)
            skipped = names[names.index(left) + 1:names.index(right)]
            if any(values.get(s) is None for s in skipped) or (
                    b['column'] - a['column']) > 1:
                top = min(y0, y1) - HUMP_RISE * (PLOT_BOTTOM - PLOT_TOP)
                parts.append(
                    '<path class="gibbs-connector gibbs-hump-connector" '
                    'data-pathway=%s data-from=%s data-to=%s '
                    'd="M %.2f %.2f Q %.2f %.2f %.2f %.2f" stroke=%s/>'
                    % (_attr(pathway.label),
                       _attr(left), _attr(right),
                       x0, y0, (x0 + x1) / 2.0, top, x1, y1,
                       _attr(colour)))
            else:
                parts.append(
                    '<line class="gibbs-connector" data-pathway=%s '
                    'data-from=%s data-to=%s x1="%.2f" y1="%.2f" '
                    'x2="%.2f" y2="%.2f" stroke=%s/>'
                    % (_attr(pathway.label),
                       _attr(left), _attr(right),
                       x0, y0, x1, y1, _attr(colour)))
    return parts


def _neighbour_values(profile: Profile, state: str,
                      by_state: Dict[str, Dict[str, Any]],
                      routes=None) -> List[float]:
    """The dG of the computed states either side of ``state`` in a pathway.

    A hump is only as tall as its surroundings allow, so the caller needs
    the neighbours' values, not the whole profile. ``routes`` (the editor's
    own pathway list) wins over the route's, so an edited hump rises from
    the states AROUND it in the picture on screen.
    """
    for pathway in tuple(routes if routes is not None
                         else (getattr(profile.route, 'pathways', ()) or ())):
        names = [str(s) for s in pathway.states]
        if state not in names:
            continue
        i = names.index(state)
        near: List[float] = []
        for j in (i - 1, i + 1):
            while 0 <= j < len(names):
                value = by_state.get(names[j], {}).get('dg')
                if value is not None:
                    near.append(float(value))
                    break
                j += 1 if j > i else -1
        if near:
            return near
    return []


def _adjacent_routes(pathways, a: str, b: str) -> List[int]:
    """Indices of the pathways in which ``a`` and ``b`` are NEIGHBOURS.

    Neighbours means consecutive entries of ``states``, either way round.
    Only these may receive an inserted TS: a pair the pathway does not join
    in reading order would make a hump between two states nothing crosses.
    """
    out: List[int] = []
    for index, pathway in enumerate(tuple(pathways or ())):
        names = [str(s) for s in pathway.states]
        for left, right in zip(names, names[1:]):
            if {left, right} == {str(a), str(b)}:
                out.append(index)
                break
    return out


def _inserted_state(name: str) -> State:
    """An uncomputed TS: NO fragments, and a label that says nobody ran it.

    It carries no energy of any kind. The view never asks for an estimate
    and never stores one, so the hump it draws can never be read as a
    barrier somebody computed or guessed at.
    """
    return State(name=name, fragments=(), kind=Kind.TS,
                 label=NOT_COMPUTED_LABEL)


def _inserted_point(name: str) -> ProfilePoint:
    """The profile point of an uncomputed TS: no dG, no G, no fragments."""
    return ProfilePoint(state=name, kind=Kind.TS, dg_kcal=None,
                        g_total_eh=None, fragments=())


def _with_inserted_profile(profile: Profile, name: str, a: str, b: str,
                           pathways: Optional[List[Pathway]] = None,
                           ) -> Tuple[Profile, List[Pathway]]:
    """``profile`` with an uncomputed TS named ``name`` between ``a``, ``b``.

    Both the route and EVERY pathway in which the two are adjacent get the
    new state inserted right after the earlier of the two, so the route the
    caller writes and the picture agree. ``pathways`` (the editor's own list)
    wins over the route's, as everywhere else in this module.
    """
    routes = list(pathways if pathways is not None
                  else (getattr(profile.route, 'pathways', ()) or ()))
    indices = _adjacent_routes(routes, a, b)
    for index in indices:
        names = [str(s) for s in routes[index].states]
        cut = names.index(str(a)) + 1
        if names.index(str(b)) < cut:
            cut = names.index(str(b)) + 1
        routes[index] = Pathway(label=routes[index].label,
                                states=tuple(names[:cut] + [name]
                                             + names[cut:]))
    state = _inserted_state(name)
    states = list(profile.route.states)
    # The new state follows its earlier neighbour in route order too, or a
    # reader of route.yaml would find it in a place the figure never shows.
    names = [s.name for s in states]
    cut = max(names.index(str(a)), names.index(str(b))) + 1
    states.insert(cut, state)
    route = replace(profile.route, states=tuple(states),
                    pathways=tuple(routes))
    points = list(profile.points)
    at = max(i for i, p in enumerate(points)
             if p.state in (str(a), str(b))) + 1
    points.insert(at, _inserted_point(name))
    return replace(profile, route=route, points=tuple(points)), routes


def _without_state(profile: Profile, name: str, pathways: List[Pathway],
                   ) -> Tuple[Profile, List[Pathway]]:
    """``profile`` with state ``name`` gone from the route and its pathways.

    The undo of an insert. A pathway left with fewer than two states cannot
    be drawn as a line and is dropped, the way the route loader refuses one.
    """
    routes = [Pathway(label=p.label,
                      states=tuple(s for s in p.states if str(s) != name))
              for p in (pathways or [])]
    routes = [p for p in routes if len(p.states) >= 2]
    states = tuple(s for s in profile.route.states if s.name != name)
    points = tuple(p for p in profile.points if p.state != name)
    route = replace(profile.route, states=states, pathways=tuple(routes))
    return replace(profile, route=route, points=points), routes


def _unique_name(profile: Profile, name: str) -> str:
    """``name``, with a trailing counter if a state already carries it.

    A name is a state's identity: reusing one would silently replace an
    existing point instead of adding a hump next to it.
    """
    taken = {p.state for p in profile.points}
    if name not in taken:
        return name
    i = 2
    while '%s-%d' % (name, i) in taken:
        i += 1
    return '%s-%d' % (name, i)


def _unique_ts_name(profile: Profile, a: str, b: str) -> str:
    """The default name ``TS(a-b)``, made unique against the whole profile."""
    return _unique_name(profile, 'TS(%s-%s)' % (a, b))


def _svg_profile(profile: Profile, points: List[Dict[str, Any]],
                 pathways: Optional[List[Pathway]] = None) -> str:
    """The profile as SVG: bars, dashed connectors, humps, values.

    The ``viewBox`` spans the whole plot, so nothing is drawn off the canvas
    and the browser can zoom and pan it. The y axis runs from the lowest to
    the highest dG -- a negative dG (a step below the reference) is inside
    the box like any other. An uncomputed TS has no value: it is drawn as a
    hump rising from the higher of its neighbours, never as a number.
    """
    values = [pt['dg'] for pt in points]
    low, high = _y_domain(values)
    unit = _unit_label(profile)
    routes = tuple(pathways if pathways is not None
                   else (getattr(profile.route, 'pathways', ()) or ()))
    cols = max([pt['column'] or 0 for pt in points], default=0) + 1
    width = max(SVG_W, MARGIN_LEFT + BAR_HALF + cols * (BAR_W + BAR_GAP)
                + MARGIN_RIGHT)
    parts = ['<svg class="gibbs-profile-svg" width="%.0f" height="%.0f" '
             'viewBox="0 0 %.0f %.0f" preserveAspectRatio="xMidYMid meet">'
             % (width, SVG_H, width, SVG_H),
             '<rect class="gibbs-plot" x="0" y="0" width="%.0f" height="%.0f" '
             'fill="none"/>' % (width, SVG_H)]
    # y axis: the label with quantity, unit, standard state and temperature,
    # then the ticks inside the plot.
    # Centred on the plot's middle and hung from the left edge: a label
    # that started at mid-height ran past the top of the canvas. The
    # hanging baseline puts the glyphs to the right of x=4 after the
    # rotation, whatever the font's ascent: with an alphabetic baseline at
    # x=14 a tall fallback font reached past the left edge.
    parts.append('<text class="gibbs-y-label" x="4" y="%.0f" '
                 'text-anchor="middle" dominant-baseline="hanging" '
                 'transform="rotate(-90 4 %.0f)">%s</text>'
                 % ((PLOT_TOP + PLOT_BOTTOM) / 2.0,
                    (PLOT_TOP + PLOT_BOTTOM) / 2.0,
                    escape_text(_quantity_label(profile))))
    for y_tick in (low, (low + high) / 2.0, high):
        ty = _y_for(y_tick, low, high)
        parts.append('<line class="gibbs-tick" x1="%.0f" y1="%.2f" '
                     'x2="%.0f" y2="%.2f" stroke="#c8c8c8" '
                     'stroke-dasharray="2 4"/>'
                     % (MARGIN_LEFT - 6, ty, width - MARGIN_RIGHT, ty))
        parts.append('<text class="gibbs-tick-label" x="%.0f" y="%.2f">'
                     '%s</text>'
                     % (MARGIN_LEFT - 10, ty + 4, _number(y_tick, 1)))
    parts.extend(_connectors(profile, points, low, high, pathways=pathways))
    by_state = {pt['state']: pt for pt in points}
    slots = _Slots()
    for index, pt in enumerate(points):
        x = pt['x']
        if pt['dg'] is None:
            # The hump of an uncomputed TS rises above the HIGHER of its two
            # neighbours ON ITS PATHWAY, and its FEET sit at those neighbours'
            # levels -- like energy_profile._hump(x0, y0, x1, y1, top). It
            # spans the GAP the two neighbours leave, never a column of its
            # own (a hump drawn on a bar hid the bar). Without neighbours it
            # sits at the top and rests on the baseline.
            near = _neighbour_values(profile, pt['state'], by_state, routes)
            if near:
                top = min(_y_for(v, low, high) for v in near)
                foot_l = _y_for(near[0], low, high)
                foot_r = _y_for(near[-1], low, high)
            else:
                top = _y_for(high, low, high)
                foot_l = foot_r = _y_for(low, low, high)
            top = max(PLOT_TOP, top - HUMP_RISE * (PLOT_BOTTOM - PLOT_TOP))
            x0, x1 = x - BAR_HALF / 2.0, x + BAR_HALF / 2.0
            parts.append('<path class="gibbs-hump" data-state=%s '
                         'd="M %.2f %.2f Q %.2f %.2f %.2f %.2f '
                         'Q %.2f %.2f %.2f %.2f" fill="none" '
                         'stroke=%s/>'
                         % (_attr(pt['state']),
                            x0, foot_l,
                            (x0 + x) / 2.0, top, x, top,
                            (x + x1) / 2.0, top, x1, foot_r,
                            _attr(PATHWAY_COLOURS[
                                index % len(PATHWAY_COLOURS)])))
            parts.append('<text class="gibbs-hump-label" x="%.2f" y="%.2f">%s'
                         '</text>' % (x - BAR_HALF,
                                      slots.place(pt['column'], top - 6),
                                      escape_text(pt['state'])))
        else:
            y = _y_for(pt['dg'], low, high)
            parts.append('<rect class="gibbs-bar" data-state=%s '
                         'data-dg="%.4f" data-column="%d" x="%.2f" y="%.2f" '
                         'width="%.0f" height="6" fill=%s/>'
                         % (_attr(pt['state']), float(pt['dg']),
                            pt['column'], x - BAR_HALF, y - 3,
                            2 * BAR_HALF,
                            _attr(PATHWAY_COLOURS[
                                index % len(PATHWAY_COLOURS)])))
            parts.append('<text class="gibbs-bar-label" x="%.2f" y="%.2f">%s'
                         '</text>' % (x - BAR_HALF,
                                      slots.place(pt['column'], y - 8),
                                      escape_text(pt['state'])))
            parts.append('<text class="gibbs-dg" x="%.2f" y="%.2f">%s</text>'
                         % (x - BAR_HALF,
                            slots.place(pt['column'], y + 20),
                            '%s %s' % (_number(pt['dg']), unit)))
    parts.append('</svg>')
    return ''.join(parts)


def imag_mode_frames(record_xyz: str, imag_mode: Tuple[float, ...],
                     amplitude: float = DEFAULT_AMPLITUDE,
                     frames: int = N_FRAMES) -> str:
    """Multi-frame XYZ for the animation: the geometry displaced along
    ``imag_mode`` over one sine period. ``imag_mode`` is ORCA's
    mass-weighted, normalised column -- a dimensionless direction, so only
    its shape is used: the scale is chosen so the LARGEST component moves
    ``amplitude`` Angstrom (a fixed display amplitude, 0.3 by default).
    Each frame is a full XYZ block (count line, comment, atoms) so
    ``ts_goat_viewer_frames_js`` can play them with ``setFrame``."""
    import math
    mode = list(imag_mode or ())
    lines = (record_xyz or '').strip().splitlines()
    if not mode or frames < 1 or len(lines) < 3:
        return record_xyz or ''
    n_atoms = len(mode) // 3
    if n_atoms < 1 or len(lines) - 2 < n_atoms:
        return record_xyz or ''
    biggest = max(abs(v) for v in mode) or 1.0
    scale = amplitude / biggest
    comment = lines[1]
    blocks = []
    for f in range(frames):
        s = scale * math.sin(2 * math.pi * f / frames)
        body = [str(n_atoms), comment]
        for a in range(n_atoms):
            tok = lines[2 + a].split()
            dx, dy, dz = (mode[a * 3] * s, mode[a * 3 + 1] * s,
                          mode[a * 3 + 2] * s)
            body.append('%s %.5f %.5f %.5f' % (
                tok[0], float(tok[1]) + dx, float(tok[2]) + dy,
                float(tok[3]) + dz))
        blocks.append('\n'.join(body))
    return '\n'.join(blocks)


def record_for(profile: Profile, state: str):
    """The record a 3D viewer shows for *state* of *profile*.

    A state is named by the route (``SM``, ``TS-1``) and priced from its
    fragments, whose records are keyed by their output path
    (``SM/cat/cat``): the lookup goes through the state's fragments, not
    through its name. Of several fragments the one with an imaginary mode
    is shown (the saddle's own motion), else the one with the most atoms.
    A state without fragments (an uncomputed TS) has no structure.
    """
    if profile is None:
        return None
    by_key = {rec.key: rec for rec in profile.records}
    point = next((p for p in profile.points if p.state == state), None)
    keys = tuple(point.fragments) if point is not None else ()
    found = [by_key[k] for k in keys if k in by_key and by_key[k].xyz]
    if not found:
        return by_key.get(state)
    with_mode = [rec for rec in found if rec.imag_mode]
    if with_mode:
        return with_mode[0]
    return max(found, key=lambda rec: len(rec.xyz.strip().splitlines()))


class ProfileView:
    """The dashboard's interactive profile: SVG left, ONE 3D viewer right.

    ``on_order`` / ``on_pathways`` / ``on_select`` / ``on_insert_ts`` are the
    callbacks the Python owner of the route gives the view; the browser
    reports gestures only. Everything arrives through ONE hidden ``Text``
    (the ``molecule_viewer`` sync pattern: property setter + ``input``
    event), as ``<kind>:<json>`` lines. A malformed or replayed message
    changes nothing — it is dropped, never guessed at.
    """

    def __init__(self, *, on_order: Optional[Callable] = None,
                 on_pathways: Optional[Callable] = None,
                 on_select: Optional[Callable] = None,
                 on_insert_ts: Optional[Callable] = None,
                 run_js: Optional[Callable] = None):
        self.on_order = on_order
        self.on_pathways = on_pathways
        self.on_select = on_select
        self.on_insert_ts = on_insert_ts
        self._run_js = run_js or (lambda script: None)
        self.sync = widgets.Text(value='', layout=widgets.Layout(display='none'))
        self.sync.add_class(SYNC_CSS)
        self.sync.observe(self._on_sync, names='value')
        self._seq = 0
        self._seen: Dict[str, int] = {}
        self._pathway_mode = False
        self._clicked: List[str] = []
        self._amplitude = DEFAULT_AMPLITUDE
        self._frames = N_FRAMES
        self._vid = None
        self.profile: Optional[Profile] = None
        self._order: Optional[List[str]] = None
        self._pathways: List[Pathway] = []
        self._selected: Optional[str] = None
        #: True while 'Insert TS' waits for its two clicks.
        self._insert_mode = False
        #: Names of the uncomputed TSs the user inserted here: the ones
        #: 'Remove TS' may delete. Nothing else is removable.
        self._inserted: List[str] = []
        self._svg = None
        self.widget = widgets.VBox()

    # --- gesture parsing -------------------------------------------------

    def _on_sync(self, change=None):
        """One message, exactly once: malformed or replayed -> dropped."""
        raw = (change or {}).get('new') or ''
        if not isinstance(raw, str) or ':' not in raw:
            return
        kind, payload = raw.split(':', 1)
        if kind not in ('order', 'pathway', 'select', 'insert'):
            return
        try:
            data = json.loads(payload)
        except (ValueError, TypeError):
            return
        if not isinstance(data, dict):
            return  # JSON that is not an object carries no gesture
        seq = data.get('seq')
        if isinstance(seq, bool) or not isinstance(seq, int):
            return  # the script always numbers its messages
        if seq <= self._seen.get(kind, 0):
            return  # replay: the same message changes nothing
        self._seen[kind] = seq
        known = {p.state for p in (self.profile.points if self.profile else ())}
        if kind == 'order' and isinstance(data.get('order'), list):
            names = [str(n) for n in data['order']]
            self._apply_order(names)
            self._refresh()
            if self.on_order:
                self.on_order(list(self._order or names))
        elif kind == 'select' and str(data.get('state') or '') in known:
            self._selected = str(data['state'])
            if getattr(self, '_viewer_out', None) is not None:
                self._render_state(self._selected)
            if self.on_select:
                self.on_select(str(data['state']))
        elif kind == 'pathway' and isinstance(data.get('states'), list):
            # Only states of this profile: a stale or forged page must not
            # write a name into the route its owner receives.
            states = [str(s) for s in data['states'] if str(s) in known]
            if not states:
                return
            label = str(data.get('label') or 'A')
            pathway = Pathway(label=label, states=tuple(states))
            self._pathways = [p for p in self._pathways if p.label != label]
            self._pathways.append(pathway)
            self._refresh()
            if self.on_pathways:
                self.on_pathways(list(self._pathways))
        elif kind == 'insert':
            self._on_insert_message(data)

    def _on_insert_message(self, data: Dict[str, Any]) -> None:
        """``insert:{"between": [a, b]}`` -- validated, named, then committed.

        Python owns the route, so the browser's pair is a PROPOSAL. Both
        states must exist, must be neighbours in a pathway of the route (or
        of the editor's own list), and neither may be an uncomputed TS -- a
        hump between two humps is not something the figure can draw and not
        something anybody computed. A pair that fails any of that changes
        nothing at all: no state, no redraw, no callback.

        An accepted pair gets the name in the ``ts_name`` box (default
        ``TS(a-b)``, made unique) and is inserted right away. The new state
        carries no energy: the viewer never asks for an estimate and never
        stores one.
        """
        pair = data.get('between')
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            return
        a, b = str(pair[0]), str(pair[1])
        if a == b or not self._may_join(a, b):
            return
        typed = (getattr(getattr(self, 'ts_name', None), 'value', '') or '')
        name = _unique_name(self.profile, typed.strip() or
                            _unique_ts_name(self.profile, a, b))
        self._insert_ts_state(name, a, b)

    def _may_join(self, a: str, b: str) -> bool:
        """True when ``a`` and ``b`` may receive an uncomputed TS between them."""
        if self.profile is None:
            return False
        by_state = {p.state: p for p in self.profile.points}
        if a not in by_state or b not in by_state:
            return False
        for state in (a, b):
            if by_state[state].kind is Kind.TS or by_state[state].dg_kcal is None:
                return False  # both ends must be computed states, not humps
        routes = self._pathways or list(
            getattr(self.profile.route, 'pathways', ()) or ())
        return bool(_adjacent_routes(routes, a, b))

    # --- state Python owns ------------------------------------------------

    def _apply_order(self, names: List[str]) -> None:
        """Keep the reported order, dropping names this profile does not have.

        The browser may report a stale list; a name the profile never had is
        ignored rather than invented into a column.
        """
        known = {p.state for p in (self.profile.points if self.profile else ())}
        kept = [n for n in names if n in known]
        if kept:
            self._order = kept

    def _refresh(self) -> None:
        """Redraw the SVG after a gesture Python accepted.

        Only the picture is rebuilt; the widget tree and the 3D viewer stay,
        so a drag does not restart the viewer or lose its camera. The
        pathway dropdown follows the list, or a deleted pathway could not be
        chosen -- and a choice of ``None`` would make Delete a no-op.
        """
        self._sync_choices()
        if self.profile is None or self._svg is None:
            return
        points = _points_layout(self.profile, order=self._order,
                                pathways=self._pathways or None)
        self._svg.value = _svg_profile(self.profile, points,
                                       pathways=self._pathways or None)
        self._push_js()

    def _sync_choices(self) -> None:
        """Keep the pathway dropdown in step with ``self._pathways``."""
        self._sync_inserted()
        if not hasattr(self, 'pathway_choice'):
            return
        labels = [p.label for p in self._pathways]
        self.pathway_choice.options = labels
        if labels and self.pathway_choice.value not in labels:
            self.pathway_choice.value = labels[0]

    def _chosen_pathway(self) -> Optional[str]:
        """The label the pathway buttons act on: the dropdown, else the first."""
        chosen = getattr(getattr(self, 'pathway_choice', None), 'value', None)
        if chosen in [p.label for p in self._pathways]:
            return chosen
        return self._pathways[0].label if self._pathways else None

    def _push_js(self) -> None:
        """Send the script that binds zoom/pan/drag/click handlers."""
        from delfin.dashboard.gibbs_profile_js import profile_js
        self._run_js(profile_js(
            SYNC_CSS, start_seq=max(self._seen.values(), default=0)))

    # --- order / pathway buttons ------------------------------------------

    def _on_new_pathway(self, _btn=None) -> None:
        """'New pathway' enters pathway mode: clicks append instead of select."""
        from delfin.dashboard.gibbs_profile_js import pathway_mode_js
        self._pathway_mode = True
        self._clicked = []
        label = chr(ord('A') + len(self._pathways))
        self.new_pathway.description = 'New pathway (%s)' % label
        self.done.disabled = False
        self._run_js(pathway_mode_js(True, label))

    def _on_done(self, _btn=None) -> None:
        """'Done' closes the pathway: the browser sends it, Python keeps it."""
        from delfin.dashboard.gibbs_profile_js import pathway_mode_js
        self._run_js(pathway_mode_js(False, ''))
        self._pathway_mode = False
        self.done.disabled = True
        self.new_pathway.description = 'New pathway'

    def _on_remove_pathway(self, _btn=None) -> None:
        """Delete the pathway chosen in the dropdown, then redraw."""
        label = self._chosen_pathway()
        if label is None:
            return
        self._pathways = [p for p in self._pathways if p.label != label]
        self._refresh()
        if self.on_pathways:
            self.on_pathways(list(self._pathways))

    def _on_rename_pathway(self, _btn=None) -> None:
        """Rename the chosen pathway to the text in ``rename``, then redraw."""
        old = self._chosen_pathway()
        if old is None:
            return
        new = (self.rename.value or '').strip()
        if not new or new == old:
            return
        self._pathways = [Pathway(label=new, states=p.states)
                          if p.label == old else p for p in self._pathways]
        self._refresh()
        if self.on_pathways:
            self.on_pathways(list(self._pathways))

    # --- insert / remove an uncomputed TS ----------------------------------

    def _on_insert_ts(self, _btn=None) -> None:
        """'Insert TS' enters insert mode: the next two clicks are the pair.

        The browser commits the pair itself once two states are picked, so
        this is only the entry -- and the exit, if it is pressed again while
        already in the mode.
        """
        from delfin.dashboard.gibbs_profile_js import insert_mode_js
        self._insert_mode = not self._insert_mode
        if hasattr(self, 'insert_ts'):
            self.insert_ts.description = (
                'Click two adjacent states' if self._insert_mode
                else 'Insert TS')
        self._run_js(insert_mode_js(self._insert_mode))

    def _insert_ts_state(self, name: str, a: str, b: str) -> None:
        """Add the uncomputed TS to the route and its pathways, then redraw."""
        from delfin.dashboard.gibbs_profile_js import insert_mode_js
        self.profile, self._pathways = _with_inserted_profile(
            self.profile, name, a, b, pathways=self._pathways)
        self._insert_mode = False
        self._inserted.append(name)
        if hasattr(self, 'ts_name'):
            self.ts_name.value = ''
            self.insert_ts.description = 'Insert TS'
            self.remove_ts.disabled = not self._inserted
        self._run_js(insert_mode_js(False))
        self._refresh()
        if self.on_insert_ts:
            self.on_insert_ts(name, a, b)

    def _on_remove_ts(self, _btn=None) -> None:
        """'Remove TS': undo an insert -- the chosen one, else the last.

        Only a state THIS view inserted is removable; a computed TS of the
        route is not touched by an undo button.
        """
        if not self._inserted:
            return
        chosen = getattr(getattr(self, 'inserted_choice', None), 'value', None)
        name = chosen if chosen in self._inserted else self._inserted[-1]
        self.profile, self._pathways = _without_state(
            self.profile, name, self._pathways)
        self._inserted = [n for n in self._inserted if n != name]
        self._selected = None if self._selected == name else self._selected
        if hasattr(self, 'remove_ts'):
            self.remove_ts.disabled = not self._inserted
        self._refresh()

    def _sync_inserted(self) -> None:
        """Keep the 'inserted TS' dropdown equal to ``self._inserted``."""
        if not hasattr(self, 'inserted_choice'):
            return
        self.inserted_choice.options = list(self._inserted)
        if self._inserted and self.inserted_choice.value not in self._inserted:
            self.inserted_choice.value = self._inserted[-1]

    # --- zoom buttons ------------------------------------------------------

    def _on_zoom(self, factor: float):
        from delfin.dashboard.gibbs_profile_js import zoom_js
        return lambda _btn=None: self._run_js(zoom_js(factor))

    def _on_reset(self, _btn=None) -> None:
        from delfin.dashboard.gibbs_profile_js import reset_js
        self._run_js(reset_js())

    # --- the route the view now shows --------------------------------------

    def edited_route(self):
        """The route as the view now shows it, for its owner to save.

        The states in the column order the user dragged them into, the
        uncomputed TSs inserted here (no fragments, label ``not computed``),
        and the pathways of the editor. ``None`` before a profile is shown.
        Everything else -- reference, temperature, standard state, units --
        is the route's own; the view never changes it.
        """
        if self.profile is None:
            return None
        route = self.profile.route
        states = list(route.states)
        if self._order:
            rank = {name: i for i, name in enumerate(self._order)}
            # Stable: a state the order does not name keeps its place
            # behind the ordered ones instead of vanishing.
            states.sort(key=lambda s: rank.get(s.name, len(rank)))
        return replace(route, states=tuple(states),
                       pathways=tuple(Pathway(label=p.label,
                                              states=tuple(p.states))
                                      for p in self._pathways))

    # --- assembly --------------------------------------------------------

    def show(self, profile: Profile) -> None:
        """Build the widget tree for ONE profile: SVG left, the 3D viewer
        right, Play/Pause + amplitude for a state's imaginary mode, and the
        order/pathway/zoom buttons the spec names."""
        self.profile = profile
        self._order = None
        self._insert_mode = False
        self._inserted = []
        self._pathways = [Pathway(label=p.label, states=tuple(p.states))
                          for p in (getattr(profile.route, 'pathways', ()) or ())]
        points = _points_layout(profile)
        svg = widgets.HTML(_svg_profile(profile, points))
        svg.add_class('gibbs-profile-svg-host')
        self._svg = svg
        self.play = widgets.Button(description='▶ Play', disabled=False)
        self.pause = widgets.Button(description='⏸ Pause', disabled=True)
        self.amplitude = widgets.FloatSlider(
            value=DEFAULT_AMPLITUDE, min=0.05, max=1.0, step=0.05,
            readout=False, tooltip='Displacement amplitude')
        self.play.on_click(self._on_play)
        self.pause.on_click(self._on_pause)
        self.amplitude.observe(self._on_amplitude, names='value')
        controls = widgets.HBox([self.play, self.pause, self.amplitude])
        # Zoom / pan buttons: they drive the SAME viewBox the wheel drives.
        self.zoom_in = widgets.Button(description='+', tooltip='Zoom in')
        self.zoom_out = widgets.Button(description='−', tooltip='Zoom out')
        self.zoom_reset = widgets.Button(description='reset', tooltip='Reset view')
        self.zoom_in.on_click(self._on_zoom(1.25))
        self.zoom_out.on_click(self._on_zoom(0.8))
        self.zoom_reset.on_click(self._on_reset)
        # Pathway editor: New pathway -> clicks append; Done -> on_pathways.
        self.new_pathway = widgets.Button(description='New pathway')
        self.done = widgets.Button(description='Done', disabled=True)
        self.pathway_choice = widgets.Dropdown(
            options=[p.label for p in self._pathways], description='Pathway')
        self.rename = widgets.Text(placeholder='new name')
        self.remove_pathway = widgets.Button(description='Delete')
        self.rename_pathway = widgets.Button(description='Rename')
        self.new_pathway.on_click(self._on_new_pathway)
        self.done.on_click(self._on_done)
        self.remove_pathway.on_click(self._on_remove_pathway)
        self.rename_pathway.on_click(self._on_rename_pathway)
        pathway_bar = widgets.HBox([
            self.new_pathway, self.done, self.pathway_choice,
            self.rename, self.rename_pathway, self.remove_pathway])
        # Insert an uncomputed TS between two clicked minima (spec: the hump
        # appears between them). It carries NO energy and no barrier: the
        # route only gains a state nobody computed, and 'Remove TS' undoes it.
        self.insert_ts = widgets.Button(
            description='Insert TS',
            tooltip='Click the two adjacent states the uncomputed TS is '
                    'between, then press again')
        self.ts_name = widgets.Text(placeholder='name, e.g. TS(ref-s1)')
        self.inserted_choice = widgets.Dropdown(options=[], description='Inserted')
        self.remove_ts = widgets.Button(description='Remove TS', disabled=True)
        self.insert_ts.on_click(self._on_insert_ts)
        self.remove_ts.on_click(self._on_remove_ts)
        insert_bar = widgets.HBox([
            self.insert_ts, self.ts_name, self.inserted_choice, self.remove_ts])
        # The states clicked so far, written by the script as they arrive:
        # "the pathway being built is shown live" (spec).
        self.live_pathway = widgets.HTML('<div class="gibbs-pathway-live">'
                                         '</div>')
        zoom_bar = widgets.HBox([self.zoom_out, self.zoom_in, self.zoom_reset])
        viewer_out = output_guard.guarded_output(layout=widgets.Layout(
            width='100%', height='420px', overflow='hidden'))
        viewer_out.add_class('gibbs-profile-viewer-output')
        # The dashes, cursors and the selection outline are CSS rules; an
        # ipywidgets.HTML <style> applies (the page CSP allows inline styles,
        # see web_security.py), unlike a <script> in the same place.
        from delfin.dashboard.gibbs_profile_js import profile_page_css
        style = widgets.HTML('<style>%s</style>' % profile_page_css())
        self.widget = widgets.VBox([
            style,
            widgets.HBox([svg, widgets.VBox(
                [zoom_bar, pathway_bar, insert_bar, self.live_pathway, controls,
                 viewer_out])]),
            self.sync])
        self._viewer_out = viewer_out
        self._push_js()
        self._render_state(self._state_for_viewer())

    # --- viewer + animation ----------------------------------------------

    def _state_for_viewer(self) -> Optional[str]:
        """The state the viewer shows: the first selected one, else the
        first TS with an imag_mode, else the first state."""
        if self.profile is None:
            return None
        points = self.profile.points
        if not points:
            return None
        if self._selected and any(p.state == self._selected for p in points):
            return self._selected
        for p in points:
            rec = self._record_for(p.state)
            if rec is not None and rec.imag_mode:
                return p.state
        return points[0].state

    def _record_for(self, state: str):
        """The record the viewer shows for *state* (:func:`record_for`)."""
        return record_for(self.profile, state)

    def _render_state(self, state: Optional[str]) -> None:
        """Render ONE state into the single 3D viewer, with animation
        frames only when the record carries ``imag_mode`` — without one,
        Play stays disabled (the spec: no Play is offered)."""
        from delfin.dashboard.molecule_viewer import (
            render_xyz_static_div, ts_goat_viewer_bootstrap_js)
        if state is None:
            return
        rec = self._record_for(state)
        if rec is None or not rec.xyz:
            return
        frames = imag_mode_frames(rec.xyz, rec.imag_mode, self._amplitude)
        vid = render_xyz_static_div(self._viewer_out, rec.xyz, frames=frames)
        if vid:
            self._vid = vid
            # Bootstrap runs through the run_js channel; no <script> tag is
            # written into the Output (page-CSP test stays green).
            self._run_js(ts_goat_viewer_bootstrap_js(
                vid, click_sync_css='.' + SYNC_CSS))

    def _on_play(self, _btn=None) -> None:
        from delfin.dashboard.molecule_viewer import ts_goat_viewer_frames_js
        if self._vid and self._has_mode:
            self._run_js(ts_goat_viewer_frames_js(self._vid, True))
        self.pause.disabled = False

    def _on_pause(self, _btn=None) -> None:
        from delfin.dashboard.molecule_viewer import ts_goat_viewer_frames_js
        if self._vid:
            self._run_js(ts_goat_viewer_frames_js(self._vid, 'pause'))
        self.pause.disabled = True

    def _on_amplitude(self, change=None) -> None:
        """New amplitude: re-render frames so the largest atom moves by it."""
        self._amplitude = float((change or {}).get('new') or DEFAULT_AMPLITUDE)
        state = self._state_for_viewer()
        if state:
            self._render_state(state)

    @property
    def _has_mode(self) -> bool:
        state = self._state_for_viewer()
        rec = self._record_for(state) if state else None
        return bool(rec is not None and rec.imag_mode)

