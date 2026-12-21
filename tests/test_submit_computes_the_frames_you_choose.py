"""SUBMIT computes what the row under step 4 says: the frame on screen, the
frames ticked, or the SMILES they were built from (user, 21.12.2026).

* 'Shown frame' is the default: the geometry in the box, edits and all.
* 'Selected frames' makes one job per ticked frame, <name>_<frame number>,
  each with that frame's own geometry; 'All' ticks every frame.
* 'Start SMILES' puts the SMILES into input.txt and the chosen build
  method's converter into the CONTROL.
* An edit of frame k (an optimisation, a drag) stays with frame k: step away
  and back and it is still there, marked '(edited)', and it is what is sent.
* 'Keep input after submit' (on) leaves the form filled; off clears it as
  before. 'New' clears it on demand.
"""

from __future__ import annotations

import types

import pytest

from delfin.config import set_control_value

#: Three frames of one water, each a little different.
_FRAMES = [
    ('O 0.000 0.000 0.000\nH 0.000 0.757 0.587\nH 0.000 -0.757 0.587', 3, 'isomer A'),
    ('O 0.000 0.000 0.000\nH 0.000 0.760 0.590\nH 0.000 -0.760 0.590', 3, 'isomer B'),
    ('O 0.000 0.000 0.000\nH 0.000 0.770 0.600\nH 0.000 -0.770 0.600', 3, 'isomer C'),
]


def _queue_that_accepts_everything():
    """The queue, as the other submit tests stand it in: every job accepted."""
    calls = []
    accepted = types.SimpleNamespace(returncode=0, stdout='Submitted batch job 4242',
                                     stderr='')
    return types.SimpleNamespace(
        calls=calls, submit_delfin=lambda **kw: (calls.append(kw), accepted)[1])


@pytest.fixture()
def tab(tmp_path):
    pytest.importorskip('ipywidgets')
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ('calc', 'archive', 'office'):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / 'calc', archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.backend = _queue_that_accepts_everything()
    _widget, refs = tab_submit.create_tab(ctx)
    text = refs['control_widget'].value
    for key, value in (('charge', '0'), ('solvent', 'water'), ('method', 'classic')):
        text = set_control_value(text, key, value)
    refs['control_widget'].value = text
    return refs, ctx


def _built(refs, smiles='O', name='w'):
    """What a BUILD leaves behind: the SMILES typed, the frames, frame 1 shown."""
    refs['coords_widget'].value = smiles
    state = refs['editor_state']
    state['converted_xyz_cache'] = {'smiles': smiles, 'xyz': _FRAMES[0][0]}
    refs['offer_isomers'](list(_FRAMES))
    if name:
        refs['job_name_widget'].value = name


def _viewer_edits_the_frame_on_screen(refs, body):
    """An edit of the structure on screen, written the way the editor writes one."""
    state = refs['editor_state']
    state['structure_edit_inflight'] = True
    try:
        refs['coords_widget'].value = f'3\nOptimised in DELFIN viewer\n{body}'
    finally:
        state['structure_edit_inflight'] = False


def _body(text):
    from delfin.dashboard import gfn_optimize as gfn
    return '\n'.join(' '.join(row.split()) for row in gfn.atom_lines(text))


def _out(refs, capsys):
    captured = ''.join(str(o.get('text', '')) for o in refs['output_area'].outputs)
    return captured + capsys.readouterr().out


def test_the_shown_frame_is_the_default(tab, capsys):
    refs, ctx = tab
    _built(refs)
    compute = refs['compute']
    assert compute.chosen == 'shown'
    refs['isomer_next_btn'].click()                     # frame 2 on screen
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    written = (ctx.calc_dir / 'w' / 'input.txt').read_text()
    assert _body(written) == _body(_FRAMES[1][0])


def test_selected_frames_make_one_job_each(tab, capsys):
    refs, ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    assert compute.chosen == 'frames'
    assert len(compute.frame_boxes) == 3
    assert 'isomer A' in compute.frame_boxes[0].description
    for box, on in zip(compute.frame_boxes, (True, False, True)):
        box.value = on
    assert 'w_1' in compute.plan.value and 'w_3' in compute.plan.value
    assert 'w_2' not in compute.plan.value
    refs['handle_submit'](object())
    assert [c['job_name'] for c in ctx.backend.calls] == ['w_1', 'w_3'], _out(refs, capsys)
    assert _body((ctx.calc_dir / 'w_1' / 'input.txt').read_text()) == _body(_FRAMES[0][0])
    assert _body((ctx.calc_dir / 'w_3' / 'input.txt').read_text()) == _body(_FRAMES[2][0])
    assert not (ctx.calc_dir / 'w_2').exists()
    for name in ('w_1', 'w_3'):
        assert 'charge=0' in (ctx.calc_dir / name / 'CONTROL.txt').read_text()


def test_all_ticks_every_frame_and_none_none(tab):
    refs, _ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    assert all(box.value for box in compute.frame_boxes)
    assert 'will submit 3 jobs' in compute.plan.value.lower()
    compute.none_button.click()
    assert not any(box.value for box in compute.frame_boxes)


def test_a_new_build_replaces_the_frame_list(tab):
    refs, _ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    refs['offer_isomers'](list(_FRAMES[:2]))
    assert len(compute.frame_boxes) == 2


def test_choices_with_nothing_to_choose_are_off_and_say_why(tab):
    refs, _ctx = tab
    refs['coords_widget'].value = '3\nwater\n' + _FRAMES[0][0]
    compute = refs['compute']
    assert compute.buttons['frames'].disabled and compute.buttons['frames'].tooltip
    assert compute.buttons['smiles'].disabled and compute.buttons['smiles'].tooltip


def test_the_start_smiles_goes_with_the_builders_converter(tab, capsys):
    refs, ctx = tab
    _built(refs)
    refs['build_method'].value = 'CONVERT'
    compute = refs['compute']
    compute.buttons['smiles'].value = True
    assert compute.chosen == 'smiles'
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert (ctx.calc_dir / 'w' / 'input.txt').read_text().strip() == 'O'
    control = (ctx.calc_dir / 'w' / 'CONTROL.txt').read_text()
    assert 'smiles_converter=NORMAL' in control
    # The CONTROL in the form is the user's: only the job's copy carries it.
    assert 'smiles_converter=NORMAL' not in refs['control_widget'].value


def test_an_edit_stays_with_its_frame_and_is_what_is_sent(tab, capsys):
    refs, ctx = tab
    _built(refs)
    refs['isomer_next_btn'].click()                     # frame 2
    edited = 'O 0.000 0.000 0.100\nH 0.000 0.800 0.700\nH 0.000 -0.800 0.700'
    _viewer_edits_the_frame_on_screen(refs, edited)
    state = refs['editor_state']
    assert len(state['isomers']) == 3, 'the edit threw the other frames away'
    assert '(edited)' in refs['isomer_label'].value
    refs['isomer_prev_btn'].click()                     # frame 1
    assert _body(refs['coords_widget'].value) == _body(_FRAMES[0][0])
    refs['isomer_next_btn'].click()                     # frame 2 again
    assert _body(refs['coords_widget'].value) == _body(edited)
    assert '(edited)' in refs['isomer_label'].value
    compute = refs['compute']
    assert '(edited)' in compute.frame_boxes[1].description
    compute.buttons['frames'].value = True
    compute.none_button.click()
    compute.frame_boxes[1].value = True
    refs['handle_submit'](object())
    assert [c['job_name'] for c in ctx.backend.calls] == ['w_2'], _out(refs, capsys)
    assert _body((ctx.calc_dir / 'w_2' / 'input.txt').read_text()) == _body(edited)


def test_keep_input_leaves_the_form_and_offers_a_free_name(tab, capsys):
    refs, ctx = tab
    _built(refs, name=None)                           # the name the tab suggests
    first = refs['job_name_widget'].value
    assert first
    refs['keep_input_checkbox'].value = True       # off by default (user, 21.12.2026)
    box = refs['coords_widget'].value
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert refs['coords_widget'].value == box
    assert len(refs['editor_state']['isomers']) == 3
    assert refs['job_name_widget'].value not in ('', first)
    assert not (ctx.calc_dir / refs['job_name_widget'].value).exists()


def test_a_name_of_the_users_stays_and_a_taken_one_is_refused(tab, capsys):
    refs, ctx = tab
    _built(refs)
    refs['keep_input_checkbox'].value = True
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert refs['job_name_widget'].value == 'w'
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1
    assert 'already exists' in _out(refs, capsys)


def test_keep_input_off_clears_the_form(tab, capsys):
    refs, ctx = tab
    _built(refs)
    assert refs['keep_input_checkbox'].value is False   # the default (user, 21.12.2026)
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert refs['coords_widget'].value == ''
    assert refs['editor_state']['isomers'] == []


def test_new_clears_the_form(tab):
    refs, _ctx = tab
    _built(refs)
    refs['new_button'].click()
    assert refs['coords_widget'].value == ''
    assert refs['job_name_widget'].value == ''
    assert refs['editor_state']['isomers'] == []
    assert refs['compute'].chosen == 'shown'


def test_validate_names_every_job_and_a_taken_folder(tab, capsys):
    refs, ctx = tab
    _built(refs)
    (ctx.calc_dir / 'w_2').mkdir()
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    refs['handle_validate_control'](object())
    text = _out(refs, capsys)       # VALIDATE reports where SUBMIT does
    assert 'w_1' in text and 'w_2' in text and 'already exists' in text
    refs['handle_submit'](object())
    assert ctx.backend.calls == []


def test_optimise_all_marks_the_frames_it_moved_and_keeps_the_ticks(tab):
    """Optimise all hands every frame back at once, as a new list."""
    refs, _ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    state = refs['editor_state']
    moved = 'O 0.000 0.000 0.000\nH 0.000 0.790 0.610\nH 0.000 -0.790 0.610'
    # What the optimise-all press leaves just before it hands the frames back.
    state['pre_optimize_frames'] = {'isomers': list(state['isomers']),
                                    'coords': refs['coords_widget'].value}
    refs['offer_isomers']([_FRAMES[0], (moved, 3, 'isomer B'), _FRAMES[2]])
    labels = [entry[2] for entry in state['isomers']]
    assert labels == ['isomer A', 'isomer B (edited)', 'isomer C'], labels
    assert all(box.value for box in compute.frame_boxes)
    assert '(edited)' in compute.frame_boxes[1].description
