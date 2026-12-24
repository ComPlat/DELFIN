"""The mechanism strip: checked points, joined only by proof, and Undo.

Every minimum and first-order saddle a session reaches is collected; a saddle
is joined to two minima only when its own check named them (the joins check
said 'both', or stepping down its mode reached two distinct minima on the
reaction pointed at).  The strip is on screen only with a route of two minima
and a saddle; loading a level and removing a point are one Undo step each.

No xtb: energies come from a fake that reads the geometry.
"""

import json
import time

import pytest

from delfin.dashboard import editor_mechanism as mech
from delfin.dashboard import gfn_optimize as gfn

_R = '3\nHCN\nC 0.000 0.000 0.000\nN 0.000 0.000 1.156\nH 0.000 0.000 -1.065\n'
_P = '3\nHNC\nC 0.000 0.000 0.000\nN 0.000 0.000 1.170\nH 0.000 0.000 2.170\n'
_TS = '3\nTS\nC 0.000 0.000 0.000\nN 0.000 0.000 1.180\nH 1.150 0.000 0.700\n'
_Q = '3\nCNH apart\nC 0.000 0.000 0.000\nN 0.000 0.000 1.160\nH 0.000 3.000 0.000\n'
_SHAPE = {'count': 1, 'modes': [-1200.0, 600.0]}


def _both(a=_R, b=_P):
    return {'ok': True, 'joins': 'both', 'ends': [a, b], 'seconds': 1.0}


def _fake_energy(xyz, method, **kw):
    """E from where the hydrogen stands; G = E + 0.004 + T-dependence."""
    rows = [line.split() for line in gfn.atom_lines(xyz)]
    hx, hz = float(rows[2][1]), float(rows[2][3])
    energy = -5.0 + {(-1.065): 0.0, 2.17: 0.024}.get(round(hz, 3), 0.0) \
        + (0.06 if abs(hx) > 0.5 else 0.0)
    kelvin = float(kw.get('thermo_kelvin', 298.15))
    free = energy + 0.004 - 1e-5 * kelvin * (2.0 if abs(hx) > 0.5 else 1.0)
    return {'ok': True, 'xyz': xyz, 'energy': energy,
            'free_energy': free if kw.get('free_energy') else None}


# -- the data ------------------------------------------------------------------

@pytest.mark.parametrize('proof', [
    {'ok': True, 'joins': 'one', 'ends': [_R, _Q]},
    {'ok': True, 'joins': 'neither', 'ends': [_Q, _Q]},
    {'ok': False, 'joins': 'unknown', 'ends': []},
    {'ok': False, 'joins': 'both', 'ends': [_R, _P]},
    {'kind': 'same', 'ends': [_R, _R], 'elsewhere': True},
    {'kind': 'reaction', 'ends': [_R, _P], 'elsewhere': True},
    {'kind': 'unknown', 'ends': []},
    None, 'both'])
def test_no_edge_without_a_proof(proof):
    book = mech.with_saddle(mech.fresh(_R, {'method': 'gfn2'}), _TS, proof)
    assert book['edges'] == ()
    assert mech.route(book) == []
    assert [p['kind'] for p in book['points']] == ['saddle']


@pytest.mark.parametrize('proof', [
    _both(), {'kind': 'reaction', 'ends': [_R, _P], 'elsewhere': False}])
def test_a_proof_joins_exactly_the_two_minima_it_names(proof):
    book = mech.fresh(_R, {'method': 'gfn2'})
    book, first = mech.with_point(book, _R, 'minimum')
    book = mech.with_saddle(book, _TS, proof)
    assert [p['id'] for p in book['points']] == ['M1', 'TS1', 'M2']
    assert book['edges'][0]['between'] == ('M1', 'M2')
    assert mech.route(book) == ['M1', 'TS1', 'M2']
    # The same saddle and the same proof again change nothing.
    assert mech.with_saddle(book, _TS, proof) is book


def test_a_saddle_found_unproven_is_joined_when_a_proof_arrives():
    book = mech.with_saddle(mech.fresh(_R, {}), _TS, None)
    book = mech.with_saddle(book, _TS, _both())
    assert [p['id'] for p in book['points']] == ['TS1', 'M1', 'M2']
    assert len(book['edges']) == 1


def test_the_route_is_the_longest_and_reads_from_the_earlier_end():
    ts2 = _TS.replace('H 1.150 0.000 0.700', 'H 1.100 0.000 0.150')
    book = mech.fresh(_R, {})
    book = mech.with_saddle(book, _TS, _both(_P, _R))      # P first: M1 = P
    book = mech.with_saddle(book, ts2, _both(_P, _Q))
    assert mech.route(book) in (['M3', 'TS2', 'M1', 'TS1', 'M2'],
                                ['M2', 'TS1', 'M1', 'TS2', 'M3'])
    assert mech.route(book)[0] == 'M2'
    cut = mech.without(book, 'M1')
    assert cut['edges'] == () and mech.route(cut) == []


def test_export_holds_frames_and_energies_relative_to_the_first():
    book = mech.with_saddle(mech.fresh(_R, {'method': 'gfn2'}), _TS, _both())
    energies = {'E': {'M1': -5.0, 'TS1': -4.94, 'M2': -4.976}, 'G': {}}
    files = mech.export_files(book, energies, 298.15)
    doc = json.loads(files['json'])
    assert doc['route'] == ['M1', 'TS1', 'M2']
    by = {row['id']: row for row in doc['points']}
    assert by['TS1']['dE_kcal'] == pytest.approx(0.06 * 627.5094740630558)
    assert by['M2']['dG_kcal'] is None
    assert files['xyz'].count('\n3\n') + files['xyz'].startswith('3\n') == 3
    assert files['csv'].splitlines()[0].startswith('id,kind,on_route,E_Eh')
    assert doc['edges'][0]['proof'] == 'joins check: both marks'


# -- in the editor --------------------------------------------------------------

def _editor(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    from test_the_viewer_remembers_what_you_did import _an_editor
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _fake_energy)
    box.value = _R
    return part, state, box


def _settled(state, seconds=10.0, strip=None):
    """Until the pricing has ended and its last drawing is on the strip (the
    harness runs the scheduled redraw on the worker's thread)."""
    began = time.time()
    while time.time() - began < seconds and (
            state.get('mechanism_run') or (strip is not None and (
                'pricing' in strip.headline.value))):
        time.sleep(0.05)
    time.sleep(0.1)


def _shown(widget):
    return widget.layout.display != 'none'


def test_the_strip_waits_for_a_proof_then_draws_the_route(tmp_path, monkeypatch):
    part, state, box = _editor(tmp_path, monkeypatch)
    strip = part.submit_mech
    part._keep_a_point(_R, -5.0, 'minimum', 'optimisation')
    assert not _shown(strip.panel), 'one minimum is not a mechanism'
    part._note_the_saddle(_TS, _SHAPE, first_order=True,
                          proof={'ok': True, 'joins': 'one', 'ends': [_R, _Q]})
    assert not _shown(strip.panel), 'a saddle joining one side stays alone'
    part._note_the_saddle(_TS, _SHAPE, first_order=True, proof=_both())
    _settled(state, strip=part.submit_mech)
    assert _shown(strip.panel)
    assert mech.route(strip.shown()) == ['M1', 'TS1', 'M2']
    said = strip.headline.value
    assert '+37.7' in said and '+15.1' in said and 'GFN2-xTB' in said
    assert [b.description for b in strip.levels.children] == [
        'M1 +0.0', 'TS1 +37.7', 'M2 +15.1']
    assert not strip.export.disabled


def test_g_reads_the_temperature_box_and_shows_it(tmp_path, monkeypatch):
    part, state, box = _editor(tmp_path, monkeypatch)
    strip = part.submit_mech
    part._note_the_saddle(_TS, _SHAPE, first_order=True, proof=_both())
    _settled(state, strip=part.submit_mech)
    strip.quantity.value = 'G'
    _settled(state, strip=part.submit_mech)
    assert part.submit_temperature.layout.display != 'none'
    assert 'mechanism' in (part.submit_temperature.tooltip or '')
    g298 = strip.levels.children[1].description
    part.submit_temperature.value = 398.15
    _settled(state, strip=part.submit_mech)
    assert strip.levels.children[1].description != g298
    strip.quantity.value = 'E'
    assert not state.get('mechanism_reads_T')


def test_loading_and_removing_are_undo_steps(tmp_path, monkeypatch):
    part, state, box = _editor(tmp_path, monkeypatch)
    strip = part.submit_mech
    part._remember('the saddle search')
    part._note_the_saddle(_TS, _SHAPE, first_order=True, proof=_both())
    _settled(state, strip=part.submit_mech)
    before_text, book = box.value, state[mech.KEY]
    strip.levels.children[1].click()                 # TS1
    assert mech.on_screen(strip.shown(), box.value) == 'TS1'
    loaded = box.value
    part.submit_manip_undo_btn.click()
    assert box.value == before_text and state[mech.KEY] is book
    part.submit_manip_redo_btn.click()
    assert box.value == loaded
    assert _shown(strip.remove) and strip.remove.description == 'Remove TS1'
    strip.remove.click()
    assert not _shown(strip.panel), 'no saddle left: nothing to draw'
    part.submit_manip_undo_btn.click()
    assert state[mech.KEY] is book and _shown(strip.panel)
    part.submit_manip_redo_btn.click()
    assert mech.route(strip.shown()) == []
    # And Undo past the search takes the mechanism away with it.
    part.submit_manip_undo_btn.click()
    part.submit_manip_undo_btn.click()
    part.submit_manip_undo_btn.click()
    assert not state.get(mech.KEY) and not _shown(strip.panel)


def test_export_goes_through_the_download_script(tmp_path, monkeypatch):
    part, state, box = _editor(tmp_path, monkeypatch)
    strip = part.submit_mech
    sent = []
    part._note_the_saddle(_TS, _SHAPE, first_order=True, proof=_both())
    _settled(state, strip=part.submit_mech)
    strip.hooks['run_js'] = sent.append
    strip.export.click()
    assert len(sent) == 3
    assert all('delfin_mechanism_' in one for one in sent)
    assert ['.xyz' in sent[0], '.csv' in sent[1], '.json' in sent[2]] == [True] * 3


def test_a_held_value_or_a_force_field_files_nothing(tmp_path, monkeypatch):
    part, state, box = _editor(tmp_path, monkeypatch)
    part.submit_ff_dd.value = 'uff'
    part._note_the_saddle(_TS, _SHAPE, first_order=True, proof=_both())
    assert not state.get(mech.KEY)
    part.submit_ff_dd.value = 'gfn2'
    state['constraints'] = [{'kind': 'distance', 'atoms': [0, 2], 'value': 1.1}]
    part._keep_a_point(_R, -5.0, 'minimum', 'settle')
    assert not state.get(mech.KEY)
