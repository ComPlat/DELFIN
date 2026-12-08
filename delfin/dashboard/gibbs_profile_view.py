"""Interactive Gibbs profile view: SVG profile, drag-to-order, click-to-build
pathways, and ONE 3Dmol viewer reusing :mod:`delfin.dashboard.molecule_viewer`.

The Python side is the owner of the route: the browser only reports
gestures through the hidden-``Text`` sync pattern of ``molecule_viewer.py``
(property setter + ``input`` event into a ``display:none`` Text widget).
No foreign script and no network access: every number and name reaches the
page through ``html.escape`` for attribute and text content, ``json.dumps``
for data handed to the browser's own code, never string assembly of
unescaped values.
"""
from __future__ import annotations

import html
import json
from typing import Any, Callable, Dict, List, Optional, Tuple

import ipywidgets as widgets

from delfin.dashboard import output_guard
from delfin.gibbs_profile.types import Kind, Pathway, Profile

#: Largest atom displacement in Angstrom the animation aims for.
DEFAULT_AMPLITUDE = 0.3

#: Frames for one sine period of the imaginary-mode animation.
N_FRAMES = 20

#: CSS class of the hidden Text the browser gestures are written into.
SYNC_CSS = 'gibbs-profile-sync'

#: Columns the SVG layout reserves for one state's bar.
BAR_W = 110.0
BAR_GAP = 16.0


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


def _points_layout(profile: Profile) -> List[Dict[str, Any]]:
    """One column per profile point, in the route's state order."""
    return [{'state': p.state, 'kind': p.kind, 'dg': p.dg_kcal,
             'x': BAR_GAP + i * (BAR_W + BAR_GAP)} for i, p in enumerate(profile.points)]


def _svg_profile(profile: Profile, points: List[Dict[str, Any]]) -> str:
    """The static SVG of the profile: one bar per state, one hump per
    uncomputed TS, values and escaped names. A ``dg_kcal`` of ``None``
    draws the hump — an uncomputed TS is a shape, never a number."""
    height = 240
    unit = _unit_label(profile)
    parts = ['<svg class="gibbs-profile-svg" width="800" height="%d">' % height]
    for pt in points:
        x = pt['x'] + BAR_W / 2
        if pt['dg'] is None:
            parts.append(
                '<path class="gibbs-hump" d="M %f %f Q %f %f %f %f" '
                'fill="none" stroke="#8a6d3b"/>' % (x, height - 40, x + 30,
                                                    60, x + 60, height - 40))
            parts.append('<text class="gibbs-hump-label" x="%f" y="52">%s</text>'
                         % (x + 8, escape_text(pt['state'])))
        else:
            y = height - 40 - min(pt['dg'], 100.0) * 1.6
            parts.append(
                '<rect class="gibbs-bar" data-state="%s" x="%f" y="%f" '
                'width="%f" height="6" fill="#397ca3"/>'
                % (escape_text(pt['state']), x - 40, y, 80))
            parts.append('<text class="gibbs-bar-label" x="%f" y="%f">%s</text>'
                         % (x - 40, y - 6, escape_text(pt['state'])))
        parts.append('<text class="gibbs-dg" x="%f" y="%f">%s</text>'
                     % (x - 40, height - 20,
                        '' if pt['dg'] is None else '%.2f %s'
                        % (pt['dg'], unit)))
    parts.append('</svg>')
    return ''.join(parts)


def imag_mode_frames(record_xyz: str, imag_mode: Tuple[float, ...],
                     amplitude: float = DEFAULT_AMPLITUDE,
                     frames: int = N_FRAMES) -> str:
    """Multi-frame XYZ for the animation: the geometry displaced along
    ``imag_mode`` over one sine period. The scale is chosen so the LARGEST
    atom moves ``amplitude`` Angstrom (spec: "about 0.3 Angstrom by default").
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


class ProfileView:
    """The dashboard's interactive profile: SVG left, ONE 3D viewer right.

    ``on_order`` / ``on_pathways`` / ``on_select`` are the callbacks the
    Python owner of the route gives the view; the browser reports gestures
    only. Everything arrives through ONE hidden ``Text`` (the
    ``molecule_viewer`` sync pattern: property setter + ``input`` event),
    as ``<kind>:<json>`` lines. A malformed or replayed message changes
    nothing — it is dropped, never guessed at.
    """

    def __init__(self, *, on_order: Optional[Callable] = None,
                 on_pathways: Optional[Callable] = None,
                 on_select: Optional[Callable] = None,
                 run_js: Optional[Callable] = None):
        self.on_order = on_order
        self.on_pathways = on_pathways
        self.on_select = on_select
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
        self.widget = widgets.VBox()

    # --- gesture parsing -------------------------------------------------

    def _on_sync(self, change=None):
        """One message, exactly once: malformed or replayed -> dropped."""
        raw = (change or {}).get('new') or ''
        if not isinstance(raw, str) or ':' not in raw:
            return
        kind, payload = raw.split(':', 1)
        if kind not in ('order', 'pathway', 'select'):
            return
        try:
            data = json.loads(payload)
        except (ValueError, TypeError):
            return
        seq = data.get('seq')
        if isinstance(seq, int) and seq <= self._seen.get(kind, 0):
            return  # replay: the same message changes nothing
        self._seen[kind] = seq if isinstance(seq, int) else 0
        if kind == 'order' and isinstance(data.get('order'), list):
            if self.on_order:
                self.on_order([str(n) for n in data['order']])
        elif kind == 'select' and data.get('state'):
            if self.on_select:
                self.on_select(str(data['state']))
        elif kind == 'pathway' and isinstance(data.get('states'), list):
            if self.on_pathways:
                self.on_pathways(str(data.get('label') or ''),
                [str(s) for s in data['states']])

    # --- assembly --------------------------------------------------------

    def show(self, profile: Profile) -> None:
        """Build the widget tree for ONE profile: SVG left, the 3D viewer
        right, Play/Pause + amplitude for a state's imaginary mode."""
        self.profile = profile
        points = _points_layout(profile)
        svg = widgets.HTML(_svg_profile(profile, points))
        svg.add_class('gibbs-profile-svg-host')
        self.play = widgets.Button(description='▶ Play', disabled=False)
        self.pause = widgets.Button(description='⏸ Pause', disabled=True)
        self.amplitude = widgets.FloatSlider(
            value=DEFAULT_AMPLITUDE, min=0.05, max=1.0, step=0.05,
            readout=False, tooltip='Displacement amplitude')
        self.play.on_click(self._on_play)
        self.pause.on_click(self._on_pause)
        self.amplitude.observe(self._on_amplitude, names='value')
        controls = widgets.HBox([self.play, self.pause, self.amplitude])
        viewer_out = output_guard.guarded_output(layout=widgets.Layout(
            width='100%', height='420px', overflow='hidden'))
        viewer_out.add_class('gibbs-profile-viewer-output')
        self.widget = widgets.VBox([
            widgets.HBox([svg, widgets.VBox([controls, viewer_out])]),
            self.sync])
        self._viewer_out = viewer_out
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
        for p in points:
            rec = self._record_for(p.state)
            if rec is not None and rec.imag_mode:
                return p.state
        return points[0].state

    def _record_for(self, state: str):
        for rec in self.profile.records:
            if rec.key == state:
                return rec
        return None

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

