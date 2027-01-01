"""The structure editor does what its controls and its lines say.

Each test here pins one defect a review found: a script that a structure's
own text could break out of, a control left hidden after the reason for
hiding it was gone, a line that said one thing while the state said another,
a number compared across two engines, and a button built and never shown.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

_WATER = 'O 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467'
#: A comment line that would end the script element the text is placed in.
_HOSTILE = (f'3\n</script><img src=x onerror=alert(1)>`${{document.cookie}}\n'
            f'{_WATER}')
_ROOT = Path(__file__).resolve().parents[1]
_EDITOR = (_ROOT / 'delfin' / 'dashboard' / 'structure_editor.py').read_text(
    encoding='utf-8')


class _AtOnce:
    """A thread that runs its target when started, so a press is finished
    by the time the click returns."""

    def __init__(self, target=None, daemon=None, **_kw):
        self._target = target

    def start(self):
        self._target()

    def is_alive(self):
        return False

    def join(self, *_a, **_k):
        return None


def _an_editor(tmp_path, monkeypatch=None):
    widgets = pytest.importorskip('ipywidgets')

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    if monkeypatch is not None:
        monkeypatch.setattr(structure_editor.threading, 'Thread', _AtOnce)
    for name in ('calc', 'archive', 'office'):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / 'calc',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    sent = []
    ctx.run_js = sent.append
    state = {'editor_host': 'Submit'}
    box = widgets.Textarea(value=f'3\nwater\n{_WATER}')
    state['current_xyz_for_copy'] = {'content': f'3\nwater\n{_WATER}'}
    part = structure_editor.build(
        ctx, state=state, coords_widget=box, viewer_height=400,
        schedule_ui_update=lambda call, *a, **k: call(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    sent.clear()           # what building the page itself sent is not ours
    return part, state, sent, box


def _put(state, box, xyz):
    """A structure on screen, the way the Submit tab shows one."""
    box.value = xyz
    state['current_xyz_for_copy'] = {'content': xyz}


def _the_literal_after(script, prefix):
    found = re.search(re.escape(prefix) + r'(".*?(?<!\\)")', script)
    assert found, script[:300]
    return found.group(1)


# -- 1. a structure's text stays a string inside the script ----------------

def test_copy_puts_a_hostile_comment_line_in_as_a_string(tmp_path):
    part, state, sent, _box = _an_editor(tmp_path)
    state['current_xyz_for_copy'] = {'content': _HOSTILE}
    part.xyz_copy_btn.disabled = False
    part.xyz_copy_btn.click()
    assert len(sent) == 1
    script = sent[0]
    assert '</script>' not in script and '<img' not in script
    literal = _the_literal_after(script, 'const text=')
    assert json.loads(literal) == _HOSTILE
    assert 'Copied to clipboard' in part.xyz_copy_status.value


def test_download_puts_a_hostile_comment_line_in_as_a_string(tmp_path):
    part, state, sent, _box = _an_editor(tmp_path)
    state['current_xyz_for_copy'] = {'content': _HOSTILE}
    part.xyz_copy_btn.disabled = False
    part.xyz_download_btn.click()
    assert '</script>' not in sent[0]
    assert json.loads(_the_literal_after(sent[0], 'const text=')) == _HOSTILE + '\n'


def test_the_model_swap_puts_a_hostile_comment_line_in_as_a_string(tmp_path):
    from delfin.dashboard.molecule_viewer import submit_manip_version

    part, state, _sent, _box = _an_editor(tmp_path)
    state['viewer_on_screen'] = True
    state['manip_seen_version'] = submit_manip_version()
    script = part._swap_the_model_js(_HOSTILE)
    assert script, 'a live viewer is swapped into, not replaced'
    assert '</script>' not in script and '<img' not in script
    assert json.loads(_the_literal_after(script, 'viewer.addModel(')) == _HOSTILE


# -- 2. the Hessian behind the mode presses runs under the chosen continuum --

def _a_wet_gfn2_editor(tmp_path, monkeypatch):
    from delfin.dashboard import structure_editor

    part, state, sent, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_gfn_solv_model.value = 'gbsa'
    part.submit_gfn_solvent.value = 'water'
    monkeypatch.setattr(structure_editor.threading, 'Thread', _AtOnce)
    return part, state, sent, box


def test_show_the_mode_takes_the_hessian_under_the_chosen_model(tmp_path, monkeypatch):
    from delfin.dashboard import structure_editor

    part, state, _sent, box = _a_wet_gfn2_editor(tmp_path, monkeypatch)
    asked = []
    monkeypatch.setattr(structure_editor._climb, 'modes_of',
                        lambda *a, **k: asked.append(k))
    state['saddle_found'] = {'xyz': box.value, 'order': 1}
    part.submit_mode_btn.click()
    assert asked, 'the press asked for the modes'
    assert asked[-1]['solvent'] == 'water'
    assert asked[-1]['solvation_model'] == 'gbsa'


def test_follow_it_down_takes_the_chosen_model_all_the_way(tmp_path, monkeypatch):
    from delfin.dashboard import structure_editor

    part, state, _sent, box = _a_wet_gfn2_editor(tmp_path, monkeypatch)
    asked, followed = [], []
    monkeypatch.setattr(structure_editor._climb, 'modes_of',
                        lambda *a, **k: asked.append(k))
    monkeypatch.setattr(
        structure_editor._climb, 'follow_the_mode_down',
        lambda *a, **k: followed.append(k) or {
            'ok': False, 'status': 'stand-in', 'lines': [], 'ends': []})
    state['saddle_found'] = {'xyz': box.value, 'order': 1}
    part.submit_ends_btn.click()
    assert asked[-1]['solvation_model'] == 'gbsa'
    assert followed[-1]['solvation_model'] == 'gbsa'


def test_modes_kept_under_one_model_do_not_answer_for_another(tmp_path, monkeypatch):
    from delfin.dashboard import structure_editor

    part, _state, _sent, box = _an_editor(tmp_path)
    asked = []
    monkeypatch.setattr(structure_editor._climb, 'modes_of',
                        lambda *a, **k: asked.append(k) or {'cm': [1.0]})
    part._modes_for(box.value, 'gfn2', 0, 0, 'water', 'alpb')
    part._modes_for(box.value, 'gfn2', 0, 0, 'water', 'alpb')
    assert len(asked) == 1, 'the same question is answered from the kept modes'
    part._modes_for(box.value, 'gfn2', 0, 0, 'water', 'gbsa')
    assert len(asked) == 2 and asked[-1]['solvation_model'] == 'gbsa'


# -- 3. the browser-field boxes come back with a browser method -------------

def test_the_hybridisation_box_comes_back_with_a_browser_method(tmp_path):
    part, _state, _sent, _box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'uff'
    part.submit_pick_sync.value = '0'
    assert part.submit_hyb_dd.layout.display == ''
    part.submit_ff_dd.value = 'gfn2'
    assert part.submit_hyb_dd.layout.display == 'none'
    assert part.submit_hyb_dd.disabled
    part.submit_ff_dd.value = 'uff'
    assert part.submit_hyb_dd.layout.display == ''
    assert not part.submit_hyb_dd.disabled


# -- 4. an edit during the anchor's measurement is said as it happened ------

def _measure_while(tmp_path, monkeypatch, meanwhile):
    from delfin.dashboard import structure_editor

    part, state, _sent, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    monkeypatch.setattr(structure_editor.threading, 'Thread', _AtOnce)
    pressed = box.value

    def _measured(xyz, *a, **k):
        _put(state, box, meanwhile(pressed))   # the user goes on meanwhile
        return {'ok': True, 'energy': -5.07, 'xyz': xyz, 'gap': 10.0}

    monkeypatch.setattr(structure_editor._gfn, 'optimize_with_gfn', _measured)
    monkeypatch.setattr(structure_editor._gfn, 'relax_steps',
                        lambda *a, **k: {'ok': False})
    part.submit_thermal_anchor_btn.click()
    return part, state, pressed, ' '.join(state.get('mol_status_lines') or ())


def test_an_edit_while_the_anchor_is_measured_is_priced_from_the_anchor(
        tmp_path, monkeypatch):
    part, state, pressed, said = _measure_while(
        tmp_path, monkeypatch,
        lambda xyz: xyz.replace('0.757 -0.467', '0.957 -0.467', 1))
    # The same molecule: the anchor stands, and what it agreed to is the
    # geometry it measured, not the edit.
    assert part._thermal_budget()[0] == pytest.approx(-5.07)
    assert state['thermal_good'] == pressed
    assert 'edited while its energy was being measured' in said
    assert 'no anchor' not in said and 'Press Set here' not in said


def test_another_molecule_while_the_anchor_is_measured_has_no_anchor(
        tmp_path, monkeypatch):
    part, _state, _pressed, said = _measure_while(
        tmp_path, monkeypatch, lambda xyz: xyz.replace('\nO ', '\nS ', 1))
    assert part._thermal_budget()[0] is None
    assert 'belongs to the older one' in said and 'Set here' in said


# -- 5. an auto-M scan belongs to the structure it was made on --------------

def test_a_new_structure_forgets_the_scanned_multiplicity(tmp_path):
    part, state, _sent, _box = _an_editor(tmp_path)
    part.submit_gfn_autospin.value = True
    state['gfn_scanned_uhf'] = 2
    assert part._gfn_uhf_now() == 2
    part.structure_changed()
    assert state['gfn_scanned_uhf'] is None
    assert part._gfn_uhf_now() == int(part.submit_gfn_mult.value or 1) - 1


# -- 6. the best's distance is quoted only between like and like ------------

def test_the_best_is_never_measured_against_another_questions_energy(tmp_path):
    part, state, _sent, box = _an_editor(tmp_path)
    there = box.value
    here = there.replace('0.757 -0.467', '0.767 -0.467', 1)
    part._keep_a_point(there, -10.0, 'minimum', 'settle')       # charge 0
    _put(state, box, here)
    part.submit_gfn_charge.value = 1
    part._keep_a_point(here, -9.0, 'minimum', 'settle')         # charge +1
    part.submit_gfn_charge.value = 0
    part._refresh_the_best()
    assert part.submit_best_btn.layout.display == ''
    assert 'from here' not in part.submit_best_btn.tooltip
    # Under the same question the distance is said.
    part._keep_a_point(here, -9.0, 'minimum', 'settle')         # charge 0
    part._refresh_the_best()
    assert 'kcal/mol from here' in part.submit_best_btn.tooltip


# -- 7. the ETKDG button is placed where the other constructors are ----------

def test_the_etkdg_button_sits_with_the_other_constructors():
    from delfin.dashboard import submit_form

    submit_tab = (_ROOT / 'delfin' / 'dashboard' / 'tab_submit.py').read_text(
        encoding='utf-8')
    row = submit_tab[submit_tab.index('builder_buttons = widgets.HBox('):]
    assert '_editor.etkdg_button' in row[:row.index('layout=')]
    orca_tab = (_ROOT / 'delfin' / 'dashboard' / 'tab_orca_builder.py').read_text(
        encoding='utf-8')
    row = orca_tab[orca_tab.index('orca_editor.convert_smiles_button'):]
    assert 'orca_editor.etkdg_button' in row[:row.index(']')]
    assert submit_form.build_button_name('ETKDG') == 'etkdg_button'
    assert submit_form.converter_for('ETKDG') == 'ETKDG'
    assert submit_form.preview_tool('ETKDG') == 'etkdg'


def test_the_etkdg_button_is_offered_only_where_it_can_build(tmp_path, monkeypatch):
    from delfin.common import etkdg_builder
    from delfin.dashboard import submit_form

    part, _state, _sent, _box = _an_editor(tmp_path)
    assert 'etkdg_button' in part.exported
    if etkdg_builder.can_run():
        assert 'ETKDG' in [row[1] for row in submit_form.build_methods()]
        assert part.etkdg_button.layout.display == ''
    monkeypatch.setattr(etkdg_builder, 'can_run', lambda: False)
    assert 'ETKDG' not in [row[1] for row in submit_form.build_methods()]
    from delfin.dashboard import structure_editor
    assert structure_editor._etkdg_button().layout.display == 'none'


# -- 8. the docstring names every tool that routes through it ---------------

def test_the_external_build_docstring_names_every_tool_it_builds():
    body = _EDITOR.split('    def _start_external_build(tool):')[1]
    doc = body.split('"""')[1].split('\n\n')[0]
    routed = set(re.findall(r"_start_external_build\('([a-z0-9]+)'\)", _EDITOR))
    assert len(routed) == 8, routed
    named = {word.lower() for word in re.findall(r'[A-Z][A-Z0-9]+', doc)}
    assert routed <= named, routed - named
