"""Every normal mode of the structure on screen, its picture, and its IR spectrum.

"What is it?" takes a Hessian on the structure exactly as it stands, and what
xtb wrote beside it -- every frequency, the shape of every mode and its IR
intensity (:mod:`delfin.dashboard.normal_modes`) -- used to be read for the
count of imaginary modes and thrown away.  This panel is the rest of it: a list
of all the modes, a press that animates the chosen one, and the spectrum.

It is on screen only while the box holds the structure the Hessian was taken
on, under the method, charge, spin and solvent it was taken with: the
frequencies are a property of all of those, and a list beside a structure that
has since been edited would be a list about nothing on screen.

Animating is a picture and never a structure.  The frames go down the editor's
frame channel exactly as "Show the mode" sends them, with the structure itself
as the ``home`` frame, and nothing writes to the coordinate box or to the Undo
history.  The editor hands over what the panel acts on through :meth:`wire`,
as callables, because its build is at its size ceiling.
"""
from __future__ import annotations

import html
from typing import Any, Dict, List, Optional

import ipywidgets as widgets

from . import climb as _climb
from . import editor_saddle_press as _press
from . import gfn_optimize as _gfn
from . import normal_modes as _nm

#: Atoms may differ by this much, in Angstrom, and still be the structure the
#: Hessian was taken on: below the four decimals a geometry is written with.
SAME_STRUCTURE = 1e-4
#: And the frame the displacements of g98.out are given in may differ from the
#: box by this much before the shapes are refused: xtb writes it to six
#: decimals, so anything beyond is a reoriented frame, not rounding.
SAME_FRAME = 1e-3


def symbols_and_coordinates(xyz_text: str):
    """``(symbols, rows)`` of an XYZ text, rows in Angstrom."""
    symbols, rows = [], []
    for line in _gfn.atom_lines(xyz_text or ''):
        words = line.split()
        symbols.append(words[0])
        rows.append([float(one) for one in words[1:4]])
    return symbols, rows


def mode_shape(vib: Dict[str, Any], index: int, rows: List[List[float]]):
    """The Cartesian shape of mode *index*, scaled so the atom moving furthest
    moves exactly one Angstrom -- or None where it cannot be trusted: no
    shapes written, a different atom count, or a frame other than the box's."""
    ways = vib.get('ways')
    if not ways or index >= len(ways) or len(ways[index]) != len(rows):
        return None
    frame = vib.get('angstrom') or []
    if len(frame) != len(rows) or any(
            abs(a - b) > SAME_FRAME for p, q in zip(frame, rows)
            for a, b in zip(p, q)):
        return None
    flat = [float(one) for atom in ways[index] for one in atom]
    furthest = max((sum(v * v for v in flat[3 * k:3 * k + 3]) ** 0.5
                    for k in range(len(rows))), default=0.0)
    if furthest <= 1e-12:
        return None
    return [one / furthest for one in flat]


class ModesPanel:
    """The mode list, the Animate press and the spectrum, under the row."""

    def __init__(self):
        self.dd = widgets.Dropdown(
            options=[], description='Mode',
            tooltip=('Every normal mode of the last Hessian, softest first; an '
                     'imaginary mode is written negative and says so.'),
            layout=widgets.Layout(width='300px'))
        self.play = widgets.Button(
            description='Animate', icon='film',
            tooltip=('Draw the chosen mode moving, over and over until pressed '
                     'again. A picture only: the coordinates and the Undo '
                     'history do not change.'),
            layout=widgets.Layout(width='110px', height='30px'))
        self.fold = widgets.Button(
            description='Hide spectrum', icon='chart-area',
            layout=widgets.Layout(width='130px', height='30px'))
        self.plot = widgets.HTML()
        self.caption = widgets.HTML()
        # Every box in the toolbar may wrap (test_the_toolbar_stays_on_the_screen).
        self.body = widgets.VBox([self.plot, self.caption],
                                 layout=widgets.Layout(flex_flow='column wrap'))
        self.panel = widgets.VBox(
            [widgets.HBox([self.dd, self.play, self.fold],
                          layout=widgets.Layout(flex_flow='row wrap')), self.body],
            layout=widgets.Layout(width='100%', display='none',
                                  flex_flow='column wrap'))
        self.record: Optional[Dict[str, Any]] = None
        self.run: Optional[int] = None
        self.hooks: Dict[str, Any] = {}
        self.play.on_click(self.press)
        self.fold.on_click(self.toggle_body)
        self.dd.observe(self._picked, names='value')

    def wire(self, **hooks: Any) -> None:
        """*state*, *xyz*, *say*, *schedule*, *settings* (method, charge, uhf,
        solvent), *claim* (take a frame run number), *start* (make sure the
        page's player is there), *payload* and *current* (the frame channel's
        own write and guard), *channel* (the widget) and *stop* (the editor's
        own way of ending a mode picture)."""
        self.hooks = hooks

    # -- what is on screen ---------------------------------------------------

    def offer(self, xyz: str, found: Dict[str, Any]) -> List[str]:
        """Keep what the Hessian in *found* says, for the structure *xyz*.

        Returns the sentence that says the list is there, or nothing where
        the run wrote no modes -- then the panel is not on screen either."""
        self.stopped()
        vib = (found.get('thermo') or {}).get('vibrations') if found else None
        if not vib or not vib.get('cm') or not xyz:
            self.record = None
            self.panel.layout.display = 'none'
            return []
        settings = self.hooks['settings']() if self.hooks else None
        solvent = str(found.get('solvent') or '')
        model = str(found.get('solvation_model') or '')
        self.record = {
            'xyz': xyz, 'vib': vib, 'settings': settings,
            'method': str(found.get('hamiltonian') or found.get('method') or 'xtb'),
            'solvent': (f'{solvent} ({model.upper()})' if solvent and model
                        else solvent)}
        options = _nm.mode_options(vib)
        self.dd.options = options
        # Opened on what is most worth seeing: the imaginary mode where there
        # is one, else the strongest band of the spectrum.
        wrong = _nm.imaginary(vib['cm'])
        ir = list(vib.get('ir') or []) + [0.0] * len(options)
        self.dd.value = wrong[0] if wrong else max(
            range(len(options)), key=lambda n: ir[n])
        self._draw()
        self.refresh()
        return [f'All {len(options)} normal modes and the IR spectrum are '
                'under the row: pick one to animate it.']

    def holds(self) -> bool:
        """Whether the box still holds the structure the modes are about."""
        record, h = self.record, self.hooks
        if not record or not h:
            return False
        here = h['xyz']() or ''
        if len(_gfn.atom_lines(here)) != len(_gfn.atom_lines(record['xyz'])):
            return False
        if _gfn.largest_shift(record['xyz'], here) > SAME_STRUCTURE:
            return False
        return record.get('settings') is None or (
            h['settings']() == record['settings'])

    def refresh(self) -> None:
        """On screen exactly while the modes are about what is in the box.

        Kept rather than forgotten when the box moves on: Undo and Redo walk
        back onto the structure the Hessian was taken on, and the list comes
        back with it.  A new Hessian replaces it (:meth:`offer`)."""
        if self.holds():
            self.panel.layout.display = ''
            return
        if self.run is not None:
            self.hooks['stop'](quietly=True)
        self.panel.layout.display = 'none'

    def stopped(self) -> None:
        """The editor ended the picture (another run claimed the channel, a
        Stop, Undo): the press goes back to offering it."""
        self.run = None
        self.play.description = 'Animate'
        self.play.button_style = ''
        self.play.icon = 'film'

    def toggle_body(self, _button=None) -> None:
        showing = self.body.layout.display != 'none'
        self.body.layout.display = 'none' if showing else ''
        self.fold.description = 'Show spectrum' if showing else 'Hide spectrum'

    # -- drawing -------------------------------------------------------------

    def _draw(self) -> None:
        record = self.record
        if not record:
            return
        chosen = self.dd.value if self.dd.value is not None else None
        self.plot.value = _nm.spectrum_svg(record['vib'], chosen=chosen)
        self.caption.value = ('<div style="font-size:11px;max-width:640px">'
                              + html.escape(_nm.caption(
                                  record['vib'], record['method'],
                                  record['solvent'])) + '</div>')

    def _picked(self, _change=None) -> None:
        self._draw()
        if self.run is not None and self.record is not None:
            self.press(restart=True)

    def press(self, _button=None, restart: bool = False) -> None:
        """Animate the chosen mode, or stop the one that is animating."""
        h = self.hooks
        if not h:
            return
        state = h['state']
        if self.run is not None and not restart:
            h['stop']()
            return
        if not self.holds():
            self.refresh()
            h['say']('The structure in the box is not the one the modes were '
                     'computed on any more; press What is it? again.')
            return
        if (_press.busy(state) or state.get('mode_run')
                or state.get('down_run')):
            h['say']('Something is walking this structure, and the picture '
                     'belongs to it until it stops.')
            return
        index = int(self.dd.value or 0)
        vib = self.record['vib']
        symbols, rows = symbols_and_coordinates(self.record['xyz'])
        way = mode_shape(vib, index, rows)
        if way is None:
            h['say']('xtb wrote no shape for this mode that matches the '
                     'structure in the box, so it cannot be drawn.')
            return
        amplitude = _climb.amplitude_that_fits(symbols, rows, way)
        frames = _climb.mode_pictures(rows, way, amplitude=amplitude)
        run = h['claim']()
        h['start']()
        state['mode_showing'] = run
        self.run = run
        self.play.description, self.play.button_style = 'Stop', 'warning'
        self.play.icon = 'stop'
        text = h['payload'](run, pace=_climb.MODE_PACE_MS, **{
            'from': 0, 'frames': frames, 'final': 1, 'loop': 1,
            'home': frames[-1]})
        channel, current = h['channel'], h['current']
        h['schedule'](lambda: setattr(channel, 'value', text)
                      if current(run) else None)
        cm = float(vib['cm'][index])
        ir = list(vib.get('ir') or [])
        strength = (f', {float(ir[index]):.1f} km/mol' if index < len(ir)
                    and cm > 0 else '')
        h['say'](f'Animating mode {index + 1} at {cm:.1f} cm-1'
                 + (' (imaginary)' if cm < 0 else strength)
                 + f', {self.record["method"]}, drawn at {amplitude:.2f} A for '
                 'the atom that moves furthest.',
                 'A picture only -- the box and the Undo history do not '
                 'change. Press Stop to end it.')
