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
    refs['build_method'].value = 'QUICK'
    compute = refs['compute']
    compute.buttons['smiles'].value = True
    assert compute.chosen == 'smiles'
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert (ctx.calc_dir / 'w' / 'input.txt').read_text().strip() == 'O'
    control = (ctx.calc_dir / 'w' / 'CONTROL.txt').read_text()
    assert 'smiles_converter=QUICK' in control
    # The CONTROL in the form is the user's: only the job's copy carries it.
    assert 'smiles_converter=QUICK' not in refs['control_widget'].value


@pytest.mark.parametrize('preview', ['CONVERT', 'UFF'])
def test_a_preview_with_the_start_smiles_sends_the_controls_builder(tab, capsys, preview):
    # Convert and Convert + UFF are previews only (31.12.2026): a job sent from
    # them with 'Start SMILES' builds with the CONTROL's own builder -- the
    # tab's template leaves the line open and PRESET=STANDARD fills AUTO --
    # never with NORMAL, which built something other than the preview.
    refs, ctx = tab
    _built(refs)
    refs['build_method'].value = preview
    compute = refs['compute']
    compute.buttons['smiles'].value = True
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert (ctx.calc_dir / 'w' / 'input.txt').read_text().strip() == 'O'
    control = (ctx.calc_dir / 'w' / 'CONTROL.txt').read_text()
    lines = [ln.strip() for ln in control.splitlines()
             if ln.strip().startswith('smiles_converter=')]
    assert lines == ['smiles_converter=AUTO'], lines
    assert 'smiles_converter=NORMAL' not in control


def test_a_preview_on_an_open_line_without_preset_is_refused_visibly(tab, capsys):
    # The edge case of an old or own template: no PRESET, the builder line a
    # choice list.  A preview writes nothing, and the CONTROL check refuses the
    # open line before anything is sent -- no silent NORMAL build.
    refs, ctx = tab
    text = refs['control_widget'].value
    text = '\n'.join(ln for ln in text.splitlines()
                     if not ln.strip().startswith(('PRESET=', 'SELECTION=')))
    text = set_control_value(text, 'smiles_converter', '[AUTO|BEST|MANTA]')
    refs['control_widget'].value = text
    _built(refs)
    refs['build_method'].value = 'CONVERT'
    refs['compute'].buttons['smiles'].value = True
    refs['handle_submit'](object())
    out = _out(refs, capsys)
    assert ctx.backend.calls == []
    assert 'SMILES_CONVERTER' in out and 'must be set' in out, out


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


def test_the_plan_line_names_every_job_and_a_taken_folder(tab, capsys):
    refs, ctx = tab
    _built(refs)
    (ctx.calc_dir / 'w_2').mkdir()
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    # No VALIDATE button (user, 24.12.2026): the plan line under Compute
    # names every job SUBMIT would create, a taken folder in red.
    plan = compute.plan.value
    assert 'w_1' in plan and 'w_2 (exists already)' in plan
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


# ---------------------------------------------------------------------------
# review 21.12.2026
# ---------------------------------------------------------------------------

_EDIT = 'O 0.000 0.000 0.100\nH 0.000 0.800 0.700\nH 0.000 -0.800 0.700'


def test_a_refused_job_keeps_the_form_and_can_be_sent_again(tab, capsys):
    """Frames 1-3, the queue refuses w_2: w_1 and w_3 go out, the form stays,
    w_2 leaves no folder, only frame 2 is still ticked, and SUBMIT again
    sends exactly w_2."""
    refs, ctx = tab
    refused = types.SimpleNamespace(returncode=1, stdout='', stderr='sbatch: no')
    accepted = types.SimpleNamespace(returncode=0, stdout='Submitted batch job 7', stderr='')
    calls, refuse = [], {'w_2'}
    ctx.backend = types.SimpleNamespace(calls=calls, submit_delfin=lambda **kw: (
        calls.append(kw), refused if kw['job_name'] in refuse else accepted)[1])
    _built(refs)
    assert refs['keep_input_checkbox'].value is False
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    refs['handle_submit'](object())
    out = _out(refs, capsys)
    assert 'Not submitted: w_2' in out and 'kept' in out, out
    assert refs['coords_widget'].value != ''
    assert len(refs['editor_state']['isomers']) == 3
    assert not (ctx.calc_dir / 'w_2').exists()
    assert (ctx.calc_dir / 'w_1').exists() and (ctx.calc_dir / 'w_3').exists()
    assert compute.checked() == [2]
    refuse.clear()
    refs['handle_submit'](object())
    assert [c['job_name'] for c in calls] == ['w_1', 'w_2', 'w_3', 'w_2'], _out(refs, capsys)
    assert refs['coords_widget'].value == ''            # all out: cleared (Keep off)


def test_a_folder_that_was_there_before_is_never_removed(tab, capsys):
    refs, ctx = tab
    ctx.backend = types.SimpleNamespace(calls=[], submit_delfin=lambda **kw: (
        types.SimpleNamespace(returncode=1, stdout='', stderr='no')))
    _built(refs)
    refs['handle_submit'](object())
    assert not (ctx.calc_dir / 'w').exists()            # made by this submit: gone
    (ctx.calc_dir / 'w').mkdir()
    (ctx.calc_dir / 'w' / 'keep.txt').write_text('mine')
    refs['handle_submit'](object())                     # refused as taken, untouched
    assert (ctx.calc_dir / 'w' / 'keep.txt').read_text() == 'mine'


def _optimiser_that_waits(release):
    def fake(xyz, method, **kw):
        from delfin.dashboard import gfn_optimize as gfn
        release.wait(20)
        rows = gfn.atom_lines(xyz)
        moved = '\n'.join('%s %.6f %s %s' % (r.split()[0], float(r.split()[1]) + 0.5,
                                            r.split()[2], r.split()[3]) for r in rows)
        return {'ok': True, 'xyz': '%d\n energy: -1.0\n%s\n' % (len(rows), moved),
                'energy': -1.0, 'converged': True, 'status': 'converged', 'frames': None}
    return fake


def test_an_optimisation_does_not_land_in_the_frame_stepped_to(tab, monkeypatch):
    """Optimise on frame 2, step to frame 3 while xtb runs: the step stops
    the run, and neither frame 3 nor frame 2 takes its answer."""
    import threading
    from delfin.dashboard import tab_submit
    refs, _ctx = tab
    release = threading.Event()
    monkeypatch.setattr(tab_submit._gfn, 'find_binary', lambda _m=None: '/x/xtb')
    monkeypatch.setattr(tab_submit._gfn, 'optimize_with_gfn', _optimiser_that_waits(release))
    _built(refs)
    state = refs['editor_state']
    refs['isomer_next_btn'].click()                     # frame 2
    refs['submit_ff_dd'].value = 'gfn2'
    refs['submit_optimize_btn'].value = True
    worker = state.get('optimize_thread')
    refs['isomer_next_btn'].click()                     # frame 3, xtb still running
    release.set()
    if worker is not None:
        worker.join(20)
    import time
    time.sleep(0.3)
    assert _body(state['isomers'][2][0]) == _body(_FRAMES[2][0])
    assert _body(state['isomers'][1][0]) == _body(_FRAMES[1][0])
    assert _body(refs['coords_widget'].value) == _body(_FRAMES[2][0])
    assert not any('(edited)' in entry[2] for entry in state['isomers'])


def test_reset_right_after_a_build_goes_back_to_frame_one(tab):
    refs, _ctx = tab
    _built(refs)
    state = refs['editor_state']
    _viewer_edits_the_frame_on_screen(refs, _EDIT)       # frame 1, no step first
    refs['submit_reset_btn'].click()
    assert len(state['isomers']) == 3
    assert _body(refs['coords_widget'].value) == _body(_FRAMES[0][0])
    assert _body(state['isomers'][0][0]) == _body(_FRAMES[0][0])
    assert '(edited)' not in state['isomers'][0][2]


def test_undo_to_the_bottom_right_after_a_build_keeps_the_frames(tab):
    refs, _ctx = tab
    _built(refs)
    state = refs['editor_state']
    _viewer_edits_the_frame_on_screen(refs, _EDIT)
    refs['submit_manip_undo_btn'].click()
    assert len(state['isomers']) == 3
    assert _body(state['isomers'][0][0]) == _body(_FRAMES[0][0])


def test_sort_frames_carries_the_ticks_with_their_frames(tab, capsys):
    refs, ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.none_button.click()
    compute.frame_boxes[1].value = True                 # isomer B
    compute.frame_boxes[2].value = True                 # isomer C
    state = refs['editor_state']
    iso = state['isomers']
    state['isomer_index'] = 1
    state['isomers'] = [iso[2], iso[0], iso[1]]         # what SORT FRAMES does
    refs['isomer_prev_btn'].click()                     # ... and _isomer_stepped_to(0)
    ticked = [box.description for box in compute.frame_boxes if box.value]
    assert sorted(ticked) == ['1. isomer C', '3. isomer B'], ticked
    refs['handle_submit'](object())
    assert sorted(c['job_name'] for c in ctx.backend.calls) == ['w_1', 'w_3'], _out(refs, capsys)
    assert _body((ctx.calc_dir / 'w_1' / 'input.txt').read_text()) == _body(_FRAMES[2][0])


def test_ticks_that_cannot_follow_are_taken_off_and_said(tab):
    refs, _ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    other = [(_EDIT, 3, entry[2]) if k == 0 else entry for k, entry in enumerate(_FRAMES)]
    refs['offer_isomers']([other[1], other[0], other[2]])
    assert not any(box.value for box in compute.frame_boxes)
    assert 'tick the frames' in compute.plan.value


def test_the_edited_mark_goes_when_the_geometry_is_back(tab):
    refs, _ctx = tab
    _built(refs)
    state = refs['editor_state']
    refs['isomer_next_btn'].click()
    _viewer_edits_the_frame_on_screen(refs, _EDIT)
    assert '(edited)' in state['isomers'][1][2]
    refs['submit_reset_btn'].click()
    assert '(edited)' not in state['isomers'][1][2]
    assert '(edited)' not in refs['isomer_label'].value
    # A write that changes nothing (spacing, a new comment line) is no edit.
    _viewer_edits_the_frame_on_screen(
        refs, _FRAMES[1][0].replace(' 0.760', '  0.7600'))
    assert '(edited)' not in state['isomers'][1][2]
    assert '(edited)' not in refs['compute'].frame_boxes[1].description


def test_an_index_from_a_longer_list_still_ticks_a_frame(tab):
    refs, _ctx = tab
    _built(refs)
    refs['isomer_next_btn'].click()
    refs['isomer_next_btn'].click()                     # frame 3
    compute = refs['compute']
    compute.buttons['frames'].value = True
    refs['offer_isomers'](list(_FRAMES[:2]))
    assert sum(box.value for box in compute.frame_boxes) == 1


def test_a_changed_molecule_no_longer_carries_the_build_smiles(tab, capsys):
    refs, ctx = tab
    _built(refs)
    state = refs['editor_state']
    # A pure geometry edit of frame 1 keeps SMILES=O.
    _viewer_edits_the_frame_on_screen(refs, _EDIT)
    # Frame 2 loses an atom: it is not the molecule of the SMILES any more.
    refs['isomer_next_btn'].click()
    state['structure_edit_inflight'] = True
    try:
        refs['coords_widget'].value = '2\nan atom deleted\nO 0 0 0\nH 0 0.76 0.59'
    finally:
        state['structure_edit_inflight'] = False
    # Frame 3: same atoms, a bond drawn by hand.
    refs['isomer_next_btn'].click()
    state['bond_edits'] = {(1, 2): 1}
    _viewer_edits_the_frame_on_screen(refs, _EDIT)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    refs['handle_submit'](object())
    assert len(ctx.backend.calls) == 3, _out(refs, capsys)
    control = {k: (ctx.calc_dir / f'w_{k}' / 'CONTROL.txt').read_text() for k in (1, 2, 3)}
    assert 'SMILES=O' in control[1]
    assert 'SMILES=' not in control[2] and 'SMILES=' not in control[3]


def test_the_agent_submits_the_frame_on_screen_whatever_the_row_says(tab, capsys):
    refs, ctx = tab
    _built(refs)
    compute = refs['compute']
    compute.buttons['frames'].value = True
    compute.all_button.click()
    refs['handle_submit'](None)                         # the agent's /submit
    assert [c['job_name'] for c in ctx.backend.calls] == ['w'], _out(refs, capsys)


def test_fukui_still_writes_its_job_and_starts_fresh(tab, capsys):
    """Fukui, moved into submit_fukui.py: the job folder, its settings, the
    queue call, and the name and the box cleared after it."""
    import json
    refs, ctx = tab
    _built(refs)
    refs['calculation_widget'].value = 'fukui'
    refs['handle_submit'](object())
    out = _out(refs, capsys)
    assert len(ctx.backend.calls) == 1, out
    call = ctx.backend.calls[0]
    assert call['mode'] == 'fukui' and call['job_name'] == 'w'
    settings = json.loads((ctx.calc_dir / 'w' / 'fukui_settings.json').read_text())
    assert settings['input_type'] == 'xyz' and settings['pre_opt'] is False
    assert _body((ctx.calc_dir / 'w' / 'input.txt').read_text()) == _body(_FRAMES[0][0])
    assert 'Submitted Fukui job w' in out
    assert refs['job_name_widget'].value == '' and refs['coords_widget'].value == ''


def test_fukui_refuses_a_taken_job_folder_and_leaves_it_untouched(tab, capsys):
    """Fukui returns before the single-job check for a taken folder, so it
    checks itself: an earlier job's CONTROL, input and outputs stay."""
    refs, ctx = tab
    earlier = ctx.calc_dir / 'w'
    earlier.mkdir()
    (earlier / 'CONTROL.txt').write_text('EARLIER CONTROL\n')
    (earlier / 'input.txt').write_text('CCO\n')
    (earlier / 'job.out').write_text('EARLIER OUTPUT\n')
    _built(refs)
    refs['calculation_widget'].value = 'fukui'
    refs['handle_submit'](object())
    out = _out(refs, capsys)
    assert ctx.backend.calls == [], out
    assert 'already exists' in out
    assert (earlier / 'CONTROL.txt').read_text() == 'EARLIER CONTROL\n'
    assert (earlier / 'input.txt').read_text() == 'CCO\n'
    assert not (earlier / 'fukui_settings.json').exists()
    assert refs['job_name_widget'].value == 'w'         # the form is kept
