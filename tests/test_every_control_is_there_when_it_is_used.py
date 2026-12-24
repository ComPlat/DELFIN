"""Every control is on screen while it is used, and named for one thing.

A reviewer's list of controls that were confusing, hidden or missing exactly
when they mattered:

* the temperature box was hidden while "What is it?", a scan priced with G
  and a band's free-energy line read it;
* "Show the mode" and "Follow it down" came after three searches that end on
  a saddle but not after "What is it?" or the NEB-TS band;
* "Map the two" needed two armed legs *and* the scan mode "walk the value",
  which sits behind the cog, with nothing saying so;
* "Pull" named five different controls;
* tooltips and lines named "Climb to TS", a switch that is never shown;
* marking the beginning or end of a path was outside Undo, and a marked
  structure could not be looked at again.

Nothing here runs xtb or ORCA: every expensive call is a fake.
"""

import time

import pytest

from test_the_editor_offers_the_band_after_a_push import (
    _FIRST, _SADDLE, _after_a_push, _thermo, _wait)
from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import editor_map_panel as mp
from delfin.dashboard import editor_marks as marks
from delfin.dashboard import editor_md as md_panel
from delfin.dashboard import editor_temperature as temperature
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import saddle
from delfin.dashboard import saddle_joins as joins


def _shown(widget):
    return widget.layout.display != 'none'


def _no_md(monkeypatch):
    """MD not offered (it reads T whenever it is): the cases below are about
    the other readers."""
    monkeypatch.setattr(md_panel, 'can_run', lambda method, xyz: False)


def _a_saddle_hessian(xyz, method, **kw):
    """A Hessian that finds one clear imaginary mode on anything 'saddle'."""
    top = '2.239418' in xyz             # the saddle's own C-C distance
    return {'ok': True, 'xyz': xyz, 'gradient': 1e-5, 'seconds': 0.1,
            'imaginary': ({'count': 1, 'modes': [-512.3, 40.0]} if top else
                          {'count': 0, 'modes': [40.0, 60.0]}),
            'thermo': (_thermo(-10.0, -9.98, kw.get('thermo_kelvin', 298.15))
                       if top else
                       _thermo(-10.03, -10.0, kw.get('thermo_kelvin', 298.15)))}


# -- (a) the temperature is on screen while something reads it ---------------

def test_the_temperature_is_shown_once_what_is_it_has_read_it(
        tmp_path, monkeypatch):
    """Offering "What is it?" is not reading T: the box stays away until the
    press has run, its line names the temperature, and from then on the box
    is there to change it -- until the structure moves on."""
    pytest.importorskip('ipywidgets')
    _no_md(monkeypatch)
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_hand_dd.value = 'move'          # a placing hand: no budget
    assert not _shown(part.submit_thermal_btn)
    assert _shown(part.submit_shape_btn)
    assert not _shown(part.submit_temperature), 'a box nothing reads'
    box.value = _COMPLEX
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _a_saddle_hessian)
    part.submit_shape_btn.click()
    _wait(state, 'shape_run')
    assert ' K.' in ' '.join(state.get('mol_status_lines') or ())
    assert _shown(part.submit_temperature)
    assert 'What is it?' in (part.submit_temperature.tooltip or '')
    # Another structure carries no free energy at that T: the box goes.
    box.value = _SADDLE
    part._show_the_temperature()
    assert not _shown(part.submit_temperature)


class _W:
    def __init__(self, value=None, display=''):
        self.value = value
        self.layout = type('L', (), {'display': display})()


def test_a_scan_priced_with_g_and_a_priced_saddle_read_the_temperature():
    hidden = _W(False, 'none')
    names = temperature.readers(budget=hidden, price=_W('G'),
                                scan_offered=True, priced=False)
    assert names == ['the scan priced with G']
    assert temperature.readers(budget=hidden, price=_W('E'),
                               scan_offered=True, priced=False) == []
    assert temperature.readers(budget=hidden, price=_W('G'),
                               scan_offered=False, priced=False) == []
    assert temperature.readers(budget=hidden, price=_W('E'),
                               scan_offered=False, priced=True) != []
    assert temperature.readers(budget=_W(True), price=_W('E'),
                               scan_offered=False, priced=False) == [
        'the thermal budget']
    assert temperature.readers(budget=hidden, price=_W('E'),
                               scan_offered=False, priced=False,
                               md_offered=True) == ['MD']


def test_the_temperature_is_on_screen_while_md_is_offered(tmp_path, monkeypatch):
    """MD starts at T, so T/K is there whenever the MD toggle is: offered,
    shown; refused (a step over the limit), both gone."""
    pytest.importorskip('ipywidgets')
    from test_md_runs_in_the_editor import _Clock, _springs
    from delfin.dashboard import climb
    monkeypatch.setattr(climb, 'have_fast_gradients',
                        lambda method='gfn2': str(method) in ('gfn2', 'gfn1'))
    part, state, box = _an_editor(tmp_path)
    part.submit_hand_dd.value = 'move'          # a placing hand: no budget
    part.submit_shape_btn.layout.display = 'none'   # nothing else reads T
    part.submit_ff_dd.value = 'gfn2'
    md = part.submit_md
    md.make_engine = _springs([])
    md.refresh()
    assert _shown(md.button) and _shown(part.submit_temperature)
    assert 'MD' in (part.submit_temperature.tooltip or '')
    md.clock = _Clock(0.18)                     # 60 ms a step: refused
    md.button.value = True
    assert not state.get('imd_run')
    assert not _shown(md.button)
    assert not _shown(part.submit_temperature), 'MD refused, nothing reads T'


def test_the_band_leaves_the_temperature_on_screen_with_its_free_energy(
        tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _band(tmp_path, monkeypatch)
    assert temperature.priced_here(state, part._current_xyz())
    # One box, not a second one, and it stays while the priced saddle is
    # on screen even under a method that offers nothing else reading it.
    part.submit_ff_dd.value = 'mmff94'
    assert _shown(part.submit_temperature)
    assert 'saddle on screen' in (part.submit_temperature.tooltip or '')


def test_a_running_walk_chain_or_band_reads_the_temperature():
    hidden = _W(False, 'none')
    for key in temperature.RUNNING:
        assert temperature.running({key: True})
    assert not temperature.running({'saddle_run': True})
    assert temperature.readers(budget=hidden, price=_W('E'),
                               scan_offered=False, priced=False,
                               running=True) == [
        'the calculation that is running']


def test_the_temperature_stays_on_screen_while_the_chain_uses_it(
        tmp_path, monkeypatch):
    """The chain reads T for its free-energy line after the path and the
    climb: the box is on screen from the press until the line is gone, and
    the saddle it priced keeps it there."""
    pytest.importorskip('ipywidgets')
    import threading

    _no_md(monkeypatch)
    part, state, _box = _after_a_push(tmp_path, crossed=False)
    part.submit_hand_dd.value = 'move'          # no budget
    part.submit_shape_btn.layout.display = 'none'   # nothing else reads T
    part._show_the_temperature()
    assert not _shown(part.submit_temperature)
    part.submit_saddle_how.value = 'orca'
    asked, go = threading.Event(), threading.Event()

    def path_to_saddle(*a, **k):
        asked.set()
        go.wait(10)
        return {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
                'status': 'Reached.', 'seconds': 1.0, 'barrier': 20.0,
                'path_seconds': 0.5}

    monkeypatch.setattr(saddle, 'path_to_saddle', path_to_saddle)
    monkeypatch.setattr(joins, 'connects', lambda *a, **k: {
        'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1})
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _a_saddle_hessian)
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    assert _shown(part.submit_temperature), 'the chain reads T unseen'
    assert 'running' in (part.submit_temperature.tooltip or '')
    go.set()
    _wait(state, 'chain_run')
    assert 'kcal/mol' in ' '.join(state.get('mol_status_lines') or ())
    assert temperature.priced_here(state, part._current_xyz())
    assert _shown(part.submit_temperature)
    assert 'saddle on screen' in (part.submit_temperature.tooltip or '')


# -- (b) every route to a saddle offers its mode ------------------------------

def _band(tmp_path, monkeypatch):
    part, state, box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'neb'
    monkeypatch.setattr(saddle, 'neb_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
        'status': 'NEB-TS converged on a saddle.'})
    monkeypatch.setattr(joins, 'connects', lambda *a, **k: {
        'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1})
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _a_saddle_hessian)
    part.submit_saddle_btn.click()
    _wait(state, 'band_run')
    assert 'From a band' in box.value.splitlines()[1]
    return part, state, box


def test_the_band_offers_show_the_mode_and_follow_it_down(tmp_path,
                                                         monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _band(tmp_path, monkeypatch)
    assert _shown(part.submit_mode_btn) and _shown(part.submit_ends_btn)
    assert 'Show the mode' in ' '.join(state.get('mol_status_lines') or ())


def test_what_is_it_on_a_saddle_offers_show_the_mode(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    box.value = _SADDLE
    assert not _shown(part.submit_mode_btn)
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _a_saddle_hessian)
    part.submit_shape_btn.click()
    _wait(state, 'shape_run')
    assert _shown(part.submit_mode_btn) and _shown(part.submit_ends_btn)
    assert 'Show the mode' in ' '.join(state.get('mol_status_lines') or ())
    # And a minimum offers nothing: no mode goes the wrong way there.
    box.value = _COMPLEX
    part.submit_shape_btn.click()
    _wait(state, 'shape_run')
    assert not _shown(part.submit_mode_btn)


# -- (c) the way to "Map the two" is said ------------------------------------

_LEGS = [{'kind': 'distance', 'atoms': [0, 10], 'from': 3.4, 'to': 2.2,
          'steps': 2},
         {'kind': 'distance', 'atoms': [3, 11], 'from': 3.4, 'to': 2.2,
          'steps': 1}]


def _panel(how, legs=_LEGS, method='gfn2'):
    panel = mp.MapPanel()
    panel.wire(state={}, legs=lambda: legs, xyz=lambda: _COMPLEX,
               how=lambda: how, settings=lambda: (method, 0, 0, None),
               say=lambda *a, **k: None, background=None, schedule=None,
               keep=None)
    panel.refresh()
    return panel


def test_two_armed_legs_under_a_push_say_how_to_map_them():
    pytest.importorskip('ipywidgets')
    pushed = _panel('push')
    assert not _shown(pushed.button)
    assert _shown(pushed.hint)
    assert 'walk the value' in pushed.hint.value
    walked = _panel('hold')
    assert _shown(walked.button) and not _shown(walked.hint)
    # Nothing to say where no map could run at all.
    assert not _shown(_panel('push', legs=_LEGS[:1]).hint)
    assert not _shown(_panel('push', method='pm6').hint)


def test_the_hint_stands_on_the_scan_row(tmp_path):
    pytest.importorskip('ipywidgets')
    part, _state, _box = _an_editor(tmp_path)
    assert part.submit_map.hint in part.submit_internal_group.children


# -- (d) each control has a name of its own -----------------------------------

def test_no_two_controls_are_called_pull(tmp_path):
    pytest.importorskip('ipywidgets')
    part, _state, _box = _an_editor(tmp_path)
    names = [
        part.submit_load_btn.description,
        part.submit_pull_slider.description,
        dict((v, k) for k, v in part.submit_hand_dd.options)['pull'],
        dict((v, k) for k, v in part.submit_hold_mode.options)['pull'],
        dict((v, k) for k, v in part.submit_scan_how.options)['load'],
    ]
    assert len({name.lower() for name in names}) == 5, names
    assert sum('pull' in name.lower() for name in names) <= 1, names


# -- (e) no visible text names a control that is never shown -----------------

def test_nothing_on_screen_names_climb_to_ts(tmp_path):
    pytest.importorskip('ipywidgets')
    part, _state, _box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    assert not _shown(part.submit_climb_btn)
    assert 'Climb to TS' not in part.submit_auto_btn.tooltip
    from editor_source import EDITOR_SOURCE
    for said in ("'Climb to TS is still down", 'Switch Climb to TS off',
                 "f'Climb to TS again", "or switch Climb '"):
        assert said not in EDITOR_SOURCE, said
    assert 'walks uphill' in part.submit_auto_btn.tooltip


# -- (f) marks are actions: Undo, Redo, and a way back to them ----------------

_OTHER = _COMPLEX.replace('3.689418492198', '3.489418492198').replace(
    'relaxed apart', 'the other end')


def test_undo_takes_a_mark_back_and_redo_puts_it_back(tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_path_from_btn.click()
    assert state.get('path_from')
    part.submit_manip_undo_btn.click()
    assert not state.get('path_from'), 'Undo left the mark standing'
    part.submit_manip_redo_btn.click()
    assert state.get('path_from'), 'Redo did not put the mark back'
    # The end, too, and with it the pair the saddle press searches between.
    part._remember('a test edit')
    box.value = _OTHER
    part.submit_path_from_btn.click()
    assert state.get('path_to')
    part.submit_manip_undo_btn.click()
    assert not state.get('path_to') and state.get('path_from')
    assert 'the other end' in box.value


def test_a_marked_structure_can_be_shown_again_as_one_step(tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    show = part.submit_mark_show_btn
    assert not _shown(show)
    part.submit_path_from_btn.click()
    assert not _shown(show), 'the beginning is what is on screen'
    part._remember('a test edit')
    box.value = _OTHER
    part._refresh_saddle_controls()
    assert _shown(show) and show.description == 'Show the beginning'
    show.click()
    assert 'The marked beginning' in box.value.splitlines()[1]
    assert gfn.largest_shift(box.value, state['path_from']) < 1e-4
    part.submit_manip_undo_btn.click()
    assert 'the other end' in box.value, 'showing a mark is one Undo step'
    part.submit_manip_redo_btn.click()
    assert 'The marked beginning' in box.value.splitlines()[1]


def test_with_both_marked_the_press_names_the_one_not_on_screen():
    state = {'path_from': _COMPLEX, 'path_to': _OTHER}
    assert marks.to_show(state, _COMPLEX)[0] == 'end'
    assert marks.to_show(state, _OTHER)[0] == 'beginning'
    assert marks.to_show({}, _COMPLEX) is None
