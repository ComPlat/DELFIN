"""Two armed coordinates, a relaxed map of them, and a cell to click.

When exactly two coordinates are armed to walk their values, the scan row
offers "Map the two": :func:`relaxed_map.relaxed_map` over the two legs'
own grids, drawn as a small heat map of clickable cells under the toolbar.
A click puts the geometry that cell relaxed to into the box as one Undo step;
the same press stops a map that is running.

No xtb: the map itself is a fake handed to the panel or patched in where
the panel reads it.
"""

import threading
import time

import pytest

from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import editor_map_panel as mp
from delfin.dashboard import relaxed_map


def _cell_xyz(i, j):
    return _COMPLEX.replace('relaxed apart', f'cell {i} {j}').replace(
        '3.689418492198', f'{3.0 + 0.1 * i + 0.01 * j:.12f}')


def _fake_map(calls, failed=((1, 1),)):
    def run(xyz, a, b, va, vb, method, charge, uhf, solvent, should_stop=None,
            on_cell=None, **kw):
        calls.append({'xyz': xyz, 'a': a, 'b': b, 'va': list(va),
                      'vb': list(vb), 'method': method, 'charge': charge})
        energies, shapes = [], []
        for i in range(len(va)):
            energies.append([None if (i, j) in failed else float(i + 2 * j)
                             for j in range(len(vb))])
            shapes.append([None if (i, j) in failed else _cell_xyz(i, j)
                           for j in range(len(vb))])
            if on_cell:
                on_cell({'cell': (i, 0), 'ok': True, 'energy': -10.0 + i,
                         'done': i + 1, 'total': len(va) * len(vb)})
        return {'ok': True, 'energies': energies, 'geometries': shapes,
                'lowest': (0, 0), 'status': '5 of 6 cells relaxed.'}
    return run


def _hooks(panel, state, legs, keep, said, how='hold', method='gfn2'):
    panel.wire(state=state, legs=lambda: legs, xyz=lambda: _COMPLEX,
               how=lambda: how, settings=lambda: (method, 0, 0, None),
               say=lambda *lines, **k: said.append(lines),
               background=lambda work, what, guards=None: work(),
               schedule=lambda call, *a, **k: call(*a, **k), keep=keep)


_LEGS = [{'kind': 'distance', 'atoms': [0, 10], 'from': 3.4, 'to': 2.2,
          'steps': 2},
         {'kind': 'distance', 'atoms': [3, 11], 'from': 3.4, 'to': 2.2,
          'steps': 1}]


def test_each_axis_is_the_legs_own_grid_capped_at_nine():
    assert mp.axis_values(_LEGS[0]) == pytest.approx([3.4, 2.8, 2.2])
    long = dict(_LEGS[0], steps=30)
    values = mp.axis_values(long)
    assert len(values) == mp.MAX_SIDE == 9
    assert values[0] == 3.4 and values[-1] == pytest.approx(2.2)


def test_a_map_is_offered_only_for_two_walked_legs_under_xtb():
    assert mp.can_map(_LEGS, 'gfn2', 'hold')
    assert not mp.can_map(_LEGS[:1], 'gfn2', 'hold')
    assert not mp.can_map(_LEGS + _LEGS[:1], 'gfn2', 'hold')
    assert not mp.can_map(_LEGS, 'gfn2', 'push')
    assert not mp.can_map(_LEGS, 'gfn2', 'load')
    assert not mp.can_map(_LEGS, 'pm6', 'hold')


def test_the_map_is_drawn_as_clickable_cells_and_a_click_is_one_step():
    pytest.importorskip('ipywidgets')
    calls, kept, said, state = [], [], [], {}
    panel = mp.MapPanel(mapper=_fake_map(calls))
    _hooks(panel, state, _LEGS, lambda *a: kept.append(a), said)
    panel.refresh()
    assert panel.button.layout.display == ''
    panel.button.click()
    assert calls[0]['va'] == pytest.approx([3.4, 2.8, 2.2])
    assert calls[0]['vb'] == pytest.approx([3.4, 2.2])
    assert calls[0]['a'] == {'kind': 'distance', 'atoms': [0, 10]}
    assert panel.panel.layout.display == ''
    assert len(panel.cells) == 6
    assert panel.cells[(0, 0)].description == '0.0'
    assert panel.cells[(2, 1)].description == '4.0'
    # Low dark, high light, a failed cell grey and not clickable.
    assert panel.cells[(0, 0)].style.button_color == '#440154'
    assert panel.cells[(2, 1)].style.button_color == '#fde725'
    assert panel.cells[(1, 1)].disabled and panel.cells[(1, 1)].description == 'x'
    final = ' '.join(said[-1])
    assert '5 of 6 cells relaxed' in final and 'Click a cell' in final
    panel.cells[(2, 0)].click()
    rows, what, comment = kept[-1]
    assert len(rows) == 16 and rows[10].split()[3] == '3.200000000000'
    assert '2.2, 3.4' in what and comment.startswith('From the relaxed map')
    assert 'Undo takes it back' in ' '.join(said[-1])
    assert not state.get('map_run')


def test_the_press_is_hidden_where_no_map_can_run():
    pytest.importorskip('ipywidgets')
    for legs, how, method in ((_LEGS[:1], 'hold', 'gfn2'),
                              (_LEGS, 'push', 'gfn2')):
        panel = mp.MapPanel(mapper=_fake_map([]))
        _hooks(panel, {}, legs, None, [], how=how, method=method)
        panel.refresh()
        assert panel.button.layout.display == 'none'


def test_the_same_press_stops_a_map_and_keeps_its_cells():
    pytest.importorskip('ipywidgets')
    state, said = {}, []
    started = threading.Event()

    def slow(xyz, a, b, va, vb, *args, should_stop=None, on_cell=None, **kw):
        started.set()
        began = time.time()
        while not should_stop() and time.time() - began < 10:
            time.sleep(0.01)
        return {'ok': True, 'energies': [[0.0, None], [None, None],
                                         [None, None]],
                'geometries': [[_cell_xyz(0, 0), None], [None, None],
                               [None, None]],
                'lowest': (0, 0), 'cancelled': True,
                'status': '1 of 6 cells relaxed, cancelled.'}

    panel = mp.MapPanel(mapper=slow)
    _hooks(panel, state, _LEGS, None, said)
    panel.wire(**dict(panel.hooks, background=lambda work, what, guards=None:
                      threading.Thread(target=work).start()))
    panel.button.click()
    assert started.wait(5)
    assert panel.button.description == 'Stop' and state['map_run']
    panel.button.click()
    began = time.time()
    while state.get('map_run') and time.time() - began < 10:
        time.sleep(0.02)
    assert not state.get('map_run')
    assert 'cancelled' in ' '.join(said[-1])
    assert panel.cells[(0, 0)].description == '0.0'
    assert panel.button.description == 'Map the two'


def _arm(part, atoms, here):
    part.submit_pick_sync.value = atoms
    part.submit_internal_value.value = here
    part.submit_scan_way.value = 'to'
    part.submit_scan_to.value = 2.2
    part.submit_scan_steps.value = 2
    part.submit_scan_add_btn.click()


def test_in_the_editor_two_armed_legs_offer_the_map_and_a_cell_loads(
        tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_scan_how.value = 'hold'
    assert part.submit_map.button.layout.display == 'none'
    _arm(part, '0,10', 3.4)
    assert part.submit_map.button.layout.display == 'none', 'one leg is no map'
    _arm(part, '3,11', 3.4)
    assert part.submit_map.button.layout.display == ''
    # A push has no grid of values: the press goes.
    part.submit_scan_how.value = 'push'
    assert part.submit_map.button.layout.display == 'none'
    part.submit_scan_how.value = 'hold'
    assert part.submit_map.button.layout.display == ''

    calls = []
    monkeypatch.setattr(relaxed_map, 'relaxed_map', _fake_map(calls))
    before = box.value
    part.submit_map.button.click()
    began = time.time()
    while (state.get('map_run') or not calls) and time.time() - began < 10:
        time.sleep(0.02)
    time.sleep(0.1)
    assert calls and calls[0]['method'] == 'gfn2'
    assert calls[0]['va'] == pytest.approx([3.4, 2.8, 2.2])
    part.submit_map.cells[(1, 0)].click()
    assert 'From the relaxed map' in box.value.splitlines()[1]
    assert box.value.splitlines()[12].split()[3].startswith('3.1')
    part.submit_manip_undo_btn.click()
    assert box.value.split('\n')[2:] == before.split('\n')[2:]
    assert part.submit_map.panel in part.submit_manip_toolbar.children
