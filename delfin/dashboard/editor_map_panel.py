"""The editor's relaxed 2D map: a press beside the scan, and a grid to click.

When exactly two coordinates are armed for a walk of their values, the scan
row offers "Map the two": every pair of values on the two legs' own grids is
held while everything else relaxes (:func:`relaxed_map.relaxed_map`, walked
there and back), and the energies come back as a small heat map under the row.
A click on a cell puts the geometry that cell relaxed to into the box, as one
Undo step.  The same press stops a map that is running and keeps the cells it
had.

The widgets are made here and the editor hands over what they act on through
:meth:`MapPanel.wire` -- callables rather than the closure's names, because the
editor's build is at its size ceiling and this is a feature it can carry
without growing.  No new dependency: the grid is ipywidgets buttons, which is
also what makes a cell clickable without any JavaScript.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence

import ipywidgets as widgets

from . import editor_saddle_press as _press
from . import gfn_optimize as _gfn
from . import relaxed_map as _relaxed_map

#: Values per axis at most.  A cell is one constrained optimisation, and the
#: map is walked twice, so 9 x 9 is 162 of them -- about a minute and a half
#: on sixteen atoms under GFN2.  A leg armed with more steps is mapped on this
#: many evenly spaced values between the same two ends, and the line says so.
MAX_SIDE = 9

#: Sequential colours, low to high (viridis' anchors): dark is low.
_SCALE = ('#440154', '#3b528b', '#21918c', '#5ec962', '#fde725')


def colour(fraction: float) -> str:
    """The scale's colour at *fraction* in [0, 1], interpolated linearly."""
    f = min(1.0, max(0.0, float(fraction))) * (len(_SCALE) - 1)
    low = min(int(f), len(_SCALE) - 2)
    t = f - low
    a, b = (_SCALE[low], _SCALE[low + 1])
    mix = [round(int(a[k:k + 2], 16) * (1 - t) + int(b[k:k + 2], 16) * t)
           for k in (1, 3, 5)]
    return '#' + ''.join(f'{v:02x}' for v in mix)


def axis_values(leg: Dict[str, Any], most: int = MAX_SIDE) -> List[float]:
    """The values one leg is mapped at: its own steps, capped at *most*."""
    count = max(2, min(int(leg.get('steps') or 2) + 1, most))
    start, end = float(leg['from']), float(leg['to'])
    return [start + (end - start) * n / (count - 1) for n in range(count)]


def can_map(legs: Sequence[Dict[str, Any]], method: str, how: str) -> bool:
    """Exactly two coordinates armed for a walk of their values, under xtb.

    A push or a pull has no grid of values to hold, and one leg or three is
    not a map.
    """
    return (len(legs) == 2 and str(how) == 'hold'
            and _gfn.is_gfn_method(str(method))
            and all('from' in one and 'to' in one for one in legs))


def _named(leg: Dict[str, Any]) -> str:
    atoms = '-'.join(str(int(i) + 1) for i in leg.get('atoms') or ())
    unit = 'A' if leg.get('kind') == 'distance' else 'deg'
    return f"{leg.get('kind', 'distance')} {atoms} ({unit})"


class MapPanel:
    """The press, the grid, and what a run of the map holds."""

    def __init__(self, mapper: Optional[Callable[..., Dict[str, Any]]] = None):
        self.mapper = mapper
        self.button = widgets.Button(
            description='Map the two', icon='th', button_style='info',
            tooltip=('Hold the two armed coordinates on a grid of their values, '
                     'relax everything else at each, and draw the energies. '
                     'A click on a cell puts that geometry into the box.'),
            layout=widgets.Layout(width='130px', height='30px', display='none'))
        #: What the press needs and is one setting short of: two armed legs
        #: under xtb with the scan set to push or to ramp the arrows.  Said
        #: on the row, in place of the press, so the map is found without
        #: knowing the scan mode behind the cog decides it.
        self.hint = widgets.HTML(
            "<i>Two coordinates armed: set the scan (cog) to 'walk the value' "
            'to map them.</i>', layout=widgets.Layout(display='none'))
        self.caption = widgets.HTML()
        # The grid joins the panel when it has cells: an empty grid is no box
        # to the layout and would stand as a zero-size control at the row's end.
        self.grid = widgets.GridBox()
        self.holder = widgets.VBox([], layout=widgets.Layout(
            max_width='100%', overflow_x='auto', flex_flow='column wrap'))
        self.close = widgets.Button(description='Hide the map', icon='times',
                                    layout=widgets.Layout(width='120px'))
        self.panel = widgets.VBox(
            [widgets.HBox([self.caption, self.close],
                          layout=widgets.Layout(flex_flow='row wrap')), self.holder],
            layout=widgets.Layout(width='100%', display='none',
                                  flex_flow='column wrap'))
        self.cells: Dict[tuple, widgets.Button] = {}
        self.result: Optional[Dict[str, Any]] = None
        self.hooks: Dict[str, Any] = {}
        self.button.on_click(self.press)
        self.close.on_click(lambda _b: setattr(self.panel.layout, 'display',
                                               'none'))

    def wire(self, **hooks: Any) -> None:
        """What the map acts on, as callables: *state*, *legs*, *xyz*,
        *settings* (method, charge, uhf, solvent), *how*, *say*, *background*,
        *schedule*, *keep* (one Undo step and the box), and optionally
        *model* (the solvation model the editor runs xtb with)."""
        self.hooks = hooks

    def refresh(self) -> None:
        """The press is on the row only when a map can run, or is running."""
        h = self.hooks
        if not h:
            return
        state = h['state']
        running = bool(state.get('map_run'))
        legs, method, how = h['legs'](), h['settings']()[0], h['how']()
        shown = running or (can_map(legs, method, how) and bool(h['xyz']()))
        self.button.layout.display = '' if shown else 'none'
        # One setting short of a map: the same legs walked by their values.
        short = (not shown and str(how) != 'hold' and bool(h['xyz']())
                 and can_map(legs, method, 'hold'))
        self.hint.layout.display = '' if short else 'none'
        self.button.description = 'Stop' if running else 'Map the two'
        self.button.icon = 'stop' if running else 'th'

    def press(self, _button=None) -> None:
        h = self.hooks
        state = h['state']
        if state.get('map_run'):
            state['map_stop'] = True
            h['say']('Stopping the map after the cell that is running...',
                     spinner=True)
            return
        legs, xyz = h['legs'](), h['xyz']()
        method, charge, uhf, solvent = h['settings']()
        if not xyz or not can_map(legs, method, h['how']()):
            return
        if _press.busy(state):
            h['say']('Something is already running on this structure; let it '
                     'finish or stop it first.')
            return
        values = [axis_values(one) for one in legs]
        coords = [{'kind': one['kind'], 'atoms': list(one['atoms'])}
                  for one in legs]
        self.result = {'legs': [dict(one) for one in legs], 'values': values,
                       'xyz': xyz, 'energies': None, 'geometries': None}
        self._draw(values, None)
        state['map_run'], state['map_stop'] = True, False
        generation = state.get('gfn_generation')
        model = self.hooks.get('model', lambda: None)()
        self.refresh()
        capped = [one for one in legs if int(one.get('steps') or 0) + 1 > MAX_SIDE]
        h['say'](f'Mapping {len(values[0])} x {len(values[1])} cells, walked '
                 'there and back'
                 + (f' (legs of more than {MAX_SIDE} values are mapped at '
                    f'{MAX_SIDE})' if capped else '') + '. The press stops it.',
                 spinner=True)
        live: Dict[tuple, float] = {}

        def on_cell(cell):
            if cell.get('ok') and cell.get('energy') is not None:
                key = tuple(cell['cell'])
                live[key] = min(live.get(key, cell['energy']), cell['energy'])
                h['schedule'](self._paint_live, dict(live))
            h['schedule'](h['say'], f'Mapping: cell {cell["done"]} of '
                          f'{cell["total"]}.', spinner=True)

        def work():
            try:
                got = (self.mapper or _relaxed_map.relaxed_map)(
                    xyz, coords[0], coords[1], values[0], values[1], method,
                    charge, uhf, solvent,
                    should_stop=lambda: bool(state.get('map_stop')),
                    on_cell=on_cell, **({'solvation_model': model} if model
                                        else {}))
            except Exception as trouble:        # noqa: BLE001 - said, not lost
                # The press is given back and the line says why: the
                # editor's background guard clears map_run, not the button.
                got = {'status': f'the map stopped on an error: '
                                 f'{trouble.__class__.__name__}: {trouble}'}

            def done():
                state['map_run'], state['map_stop'] = False, False
                self.refresh()
                # A map finished after Undo (or an edit) belongs to the
                # structure that was replaced: nothing of it is kept.
                lines, kept = _press.unless_undone(
                    state, generation, self.summary(got), True)
                if not kept:
                    self.result, self.panel.layout.display = None, 'none'
                    return h['say'](*lines)
                self.result.update(energies=got.get('energies'),
                                   geometries=got.get('geometries'),
                                   not_run={tuple(one) for one in
                                            got.get('not_run') or ()})
                self._draw(values, got.get('energies'))
                h['say'](*lines)
            h['schedule'](done)

        h['background'](work, 'The relaxed map', guards={'map_run': False})

    def summary(self, got: Dict[str, Any]) -> List[str]:
        """The lines a finished map says."""
        legs, values = self.result['legs'], self.result['values']
        lines = [f'Relaxed map over {_named(legs[0])} (rows) and '
                 f'{_named(legs[1])} (columns): {got.get("status")}']
        low = got.get('lowest')
        if low is not None:
            lines.append(f'Lowest cell at {values[0][low[0]]:.3g}, '
                         f'{values[1][low[1]]:.3g}; energies are kcal/mol '
                         'above it.')
        energies = got.get('energies') or []
        top = _relaxed_map.lowest_pass(energies) if energies else {}
        if top.get('top') is not None:
            i, j = top['top']
            lines.append(f'The lowest pass between the two deepest minima tops '
                         f'out at {top["top_energy"]:.1f} kcal/mol, at '
                         f'{values[0][i]:.3g}, {values[1][j]:.3g} -- a held '
                         'cell, not a saddle: load it and press To the saddle '
                         'to converge one.')
        if got.get('energies') and any(e is not None for row in energies
                                        for e in row):
            lines.append('Click a cell to put its geometry into the box; Undo '
                         'takes it back.')
        return lines

    def _button(self, i: int, j: int) -> widgets.Button:
        cell = widgets.Button(description='', tooltip='not computed',
                              layout=widgets.Layout(width='54px', height='26px',
                                                    padding='0'))
        cell.on_click(lambda _b, i=i, j=j: self.load(i, j))
        return cell

    def _draw(self, values: List[List[float]], energies) -> None:
        heads = [widgets.HTML('')] + [
            widgets.HTML(f'<b>{v:.3g}</b>') for v in values[1]]
        children: List[Any] = list(heads)
        self.cells = {}
        for i, a in enumerate(values[0]):
            children.append(widgets.HTML(f'<b>{a:.3g}</b>'))
            for j in range(len(values[1])):
                self.cells[(i, j)] = self._button(i, j)
                children.append(self.cells[(i, j)])
        self.grid.children = children
        self.holder.children = [self.grid]
        self.grid.layout = widgets.Layout(
            grid_template_columns=f'60px repeat({len(values[1])}, 56px)',
            grid_gap='2px')
        legs = self.result['legs']
        self.caption.value = (f'<b>Relaxed map</b>: rows {_named(legs[0])}, '
                              f'columns {_named(legs[1])}, kcal/mol above '
                              'the lowest cell')
        self.panel.layout.display = ''
        if energies is not None:
            self._paint(energies)

    def _paint(self, energies) -> None:
        known = [e for row in energies for e in row if e is not None]
        span = (max(known) - min(known)) if known else 0.0
        floor = min(known) if known else 0.0
        values = self.result['values']
        never = self.result.get('not_run') or set()
        for (i, j), cell in self.cells.items():
            e = energies[i][j]
            where = f'{values[0][i]:.3g}, {values[1][j]:.3g}'
            if e is None:
                cell.description, cell.disabled = (
                    '' if (i, j) in never else 'x'), True
                cell.style.button_color = '#d0d0d0'
                cell.tooltip = (f'{where}: not computed, the map was stopped '
                                'first' if (i, j) in never else
                                f'{where}: no relaxed answer')
                continue
            fraction = (e - floor) / span if span > 0 else 0.0
            cell.description, cell.disabled = f'{e:.1f}', False
            cell.style.button_color = colour(fraction)
            cell.style.text_color = '#000000' if fraction > 0.55 else '#ffffff'
            cell.tooltip = f'{where}: {e:.2f} kcal/mol; click to load'

    def _paint_live(self, live: Dict[tuple, float]) -> None:
        """Cells as they land, in kcal/mol above the lowest so far."""
        if not self.result:
            return
        floor = min(live.values())
        rows, columns = (len(v) for v in self.result['values'])
        grid = [[None] * columns for _ in range(rows)]
        for (i, j), e in live.items():
            grid[i][j] = (e - floor) * _relaxed_map.HARTREE_TO_KCAL_MOL
        self._paint(grid)
        for cell in self.cells.values():
            cell.disabled = True      # geometries arrive with the finished map

    def load(self, i: int, j: int) -> None:
        """Put the geometry cell (i, j) relaxed to into the box, one Undo step."""
        h = self.hooks
        got = self.result or {}
        shapes = got.get('geometries') or []
        xyz = shapes[i][j] if i < len(shapes) and j < len(shapes[i]) else None
        if not xyz:
            return
        if _press.busy(h['state']):
            # A band or a climb would write its answer over this cell.
            h['say']('Something is already running on this structure; let it '
                     'finish or stop it first.')
            return
        here = h['xyz']() or ''
        if ([line.split()[0] for line in _gfn.atom_lines(here)]
                != [line.split()[0] for line in _gfn.atom_lines(xyz)]):
            h['say']('The map belongs to another molecule than the one in the '
                     'box, so its cells are not loaded into it.')
            return
        values = got['values']
        energy = got['energies'][i][j]
        where = f'{values[0][i]:.3g}, {values[1][j]:.3g}'
        h['keep']([line for line in xyz.splitlines()[2:] if line.strip()],
                  f'the map cell at {where}', f'From the relaxed map, cell {where}')
        h['say'](f'Loaded the map cell at {values[0][i]:.3g}, {values[1][j]:.3g} '
                 f'({energy:.1f} kcal/mol above the lowest). It was relaxed '
                 'with both coordinates held; Undo takes it back.')
