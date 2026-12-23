"""The ORCA builder offers Level MLIP: the whole job runs on the model.

Each test is red on a base without ``orca_level`` (refs['orca_level']
raises KeyError there) and names the behaviour it protects. The tool
paths are placeholders -- no real orca-mlips, xtb or ORCA runs here.
"""
import json
import types

import pytest

from delfin.dashboard import tab_orca_builder

WATER = ("3\nwater\nO 0.000 0.000 0.117\n"
         "H 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n")
IRON = ("3\niron site\nFe 0.000 0.000 0.117\n"
        "O 0.757 -0.467 0.000\nN 0.000 0.900 0.400\n")


def _placeholder(tool_dir, name):
    """An existing executable file, so no real path is ever resolved."""
    tool_dir.mkdir(parents=True, exist_ok=True)
    exe = tool_dir / name
    exe.write_text('#!/bin/sh\nexit 0\n')
    exe.chmod(0o755)
    return str(exe)


@pytest.fixture
def refs(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    from delfin.dashboard.context import DashboardContext

    progext = _placeholder(tmp_path / 'tools', 'orca-mlips-aimnet2')
    xtb = _placeholder(tmp_path / 'tools', 'xtb')
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: progext)
    monkeypatch.setattr(tab_orca_builder, 'find_tool_executable',
                        lambda _name: xtb)
    monkeypatch.setattr(tab_orca_builder, 'detect_orca_mlips', dict)
    monkeypatch.setattr(tab_orca_builder, 'get_git_commit_info',
                        lambda: 'test-commit')

    submitted = {}

    def fake_submit_orca(**kwargs):
        submitted.update(kwargs)
        return types.SimpleNamespace(returncode=0, stdout='job 1', stderr='')

    ctx = DashboardContext(calc_dir=tmp_path / 'calc',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office',
                           backend=types.SimpleNamespace(
                               submit_orca=fake_submit_orca))
    ctx.run_js = lambda _script: None

    _tab, refs_tab = tab_orca_builder.create_tab(ctx)
    refs = dict(refs_tab)
    refs['_tab'] = _tab
    refs['mlip_submitted'] = submitted
    refs['mlip_calc_dir'] = ctx.calc_dir
    refs['orca_coords'].value = WATER
    refs['editor_state']['mlip_paths'] = None
    return refs


def _keyword_line(refs):
    return next(line for line in refs['orca_preview'].value.splitlines()
                if line.startswith('!'))


def test_level_defaults_to_dft(refs):
    assert refs['orca_level'].value == 'DFT'


def test_mlip_offers_aimnet2_only_and_restores_the_functional(refs):
    refs['editor_state']['dft_functional'] = refs['orca_method'].value
    refs['orca_level'].value = 'MLIP'
    assert list(refs['orca_method'].options) == ['AIMNet2']
    assert refs['orca_method'].value == 'AIMNet2'
    refs['orca_level'].value = 'DFT'
    assert refs['orca_method'].value == 'PBE0'
    assert 'PBE0' in list(refs['orca_method'].options)


def test_dft_only_dropdowns_are_disabled_at_mlip_and_back(refs):
    refs['orca_level'].value = 'MLIP'
    for key in ('orca_basis', 'orca_dispersion', 'orca_ri',
                'orca_aux_basis', 'orca_autoaux'):
        assert refs[key].disabled is True, key
    refs['orca_level'].value = 'DFT'
    for key in ('orca_basis', 'orca_dispersion', 'orca_ri',
                'orca_aux_basis', 'orca_autoaux'):
        assert refs[key].disabled is False, key


def test_solvation_stays_selectable_at_mlip(refs):
    refs['orca_level'].value = 'MLIP'
    assert refs['orca_solvation_type'].disabled is False
    assert refs['orca_solvent'].disabled is False


def test_mlip_job_types_are_the_measured_ones_plus_goat(refs):
    refs['orca_level'].value = 'MLIP'
    assert list(refs['orca_job_type'].options) == [
        'SP', 'OPT', 'FREQ', 'OPT FREQ', 'OPTTS', 'OPTTS FREQ', 'GOAT']


def test_generated_opt_freq_input_is_all_mlip(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT FREQ'
    refs['orca_job_name'].value = 'mlip-freq'
    refs['update_orca_preview']()
    line = _keyword_line(refs)
    assert '! Opt NumFreq ExtOpt' in line
    assert 'PBE0' not in line and 'def2-SVP' not in line


def test_generated_mlip_input_has_method_block_with_cpu(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    gen = refs['generate_orca_input']()
    assert '%method' in gen
    assert 'ProgExt' in gen
    assert '--device cpu' in gen
    # The basis set is a DFT concept: no basis keyword reaches the input.
    assert 'def2-SVP' not in gen


def test_optts_carries_both_hessian_lines_in_one_geom(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPTTS'
    gen = refs['generate_orca_input']()
    assert 'Calc_Hess true' in gen
    assert 'NumHess true' in gen
    assert gen.count('%geom') == 1
    # A DFT saddle search re-computes the Hessian every 5 steps; an MLIP
    # job has no SCF to hook that into.
    assert 'Recalc_Hess' not in gen


def test_cpcm_water_becomes_alpb_through_xtb(refs, tmp_path):
    refs['orca_level'].value = 'MLIP'
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    gen = refs['generate_orca_input']()
    assert 'CPCM' not in _keyword_line(refs)
    assert '--solvent water' in gen
    assert '--solvent-model alpb' in gen
    # The placeholder xtb from the fixture, not a path that happens to
    # exist on the machine the test runs on.
    assert f'--xtb-cmd {tmp_path / "tools" / "xtb"}' in gen


def test_level_note_names_the_solvent_only_when_chosen(refs):
    refs['orca_level'].value = 'MLIP'
    # Gas phase, nothing to report: the note is empty — the greyed-out
    # fields carry the level's meaning, no base sentence.
    assert refs['orca_level_note'].value == ''
    # A refresh (job type change, preview edit) must not re-enable the
    # checkbox behind the level's back.
    refs['orca_job_type'].value = 'SP'
    assert refs['orca_mlip_preopt'].disabled is True
    refs['orca_level'].value = 'DFT'
    assert refs['orca_mlip_preopt'].disabled is False


def test_save_writes_one_input_and_the_method_provenance(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_job_name'].value = 'mlip-level'
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-level'
    assert (job_dir / 'mlip-level.inp').exists()
    # No pre-input: the whole job runs on the model, there is no second run.
    assert not (job_dir / 'mlip-level_mlip.inp').exists()
    record = json.loads(
        (job_dir / 'mlip_method_provenance.json').read_text())
    assert record['method'] == 'MLIP'
    assert record['model'] == 'AIMNet2'
    assert record['device'] == 'cpu'
    assert '--device cpu' in record['ext_params']
    assert refs['editor_state']['mlip_pre_inp'] is None


def test_save_refuses_a_metal_at_mlip(refs):
    refs['orca_coords'].value = IRON
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_name'].value = 'mlip-iron'
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-iron'
    assert not (job_dir / 'mlip-iron.inp').exists()


def test_save_refuses_without_progext(refs, monkeypatch):
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: '')
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_name'].value = 'mlip-noprogram'
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-noprogram'
    assert not (job_dir / 'mlip-noprogram.inp').exists()


def test_template_round_trip_with_level_mlip(refs):
    # Applying a MLIP template sets the level first, so AIMNet2 is a valid
    # method option when the method is applied afterwards.
    refs['orca_level'].value = 'DFT'
    skipped = refs['apply_template_payload'](
        {'level': 'MLIP', 'method': 'AIMNet2', 'job_type': 'OPT FREQ'})
    assert skipped == []
    assert refs['orca_level'].value == 'MLIP'
    assert refs['orca_method'].value == 'AIMNet2'
    assert refs['orca_job_type'].value == 'OPT FREQ'
    # Back at DFT, an old template without the field restores PBE0.
    skipped = refs['apply_template_payload']({'method': 'PBE0'})
    assert skipped == []
    assert refs['orca_method'].value == 'PBE0'
    assert refs['orca_method'].options != ['AIMNet2']


# -- review A: the preview follows the Level, and SAVE writes what it shows --


def test_save_at_mlip_writes_method_block_and_no_basis(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT FREQ'
    refs['orca_job_name'].value = 'mlip-preview-a'
    refs['orca_preview'].value = ''
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-preview-a'
    text = (job_dir / 'mlip-preview-a.inp').read_text()
    assert '! Opt NumFreq ExtOpt' in text
    assert 'ProgExt "' in text
    assert '--device cpu' in text
    assert 'Basis' not in text
    # Back at DFT, no %method and no ExtOpt survive.
    refs['orca_level'].value = 'DFT'
    refs['orca_job_name'].value = 'mlip-preview-a-dft'
    refs['orca_save_btn'].click()
    dft_text = (job_dir.parent / 'mlip-preview-a-dft'
                / 'mlip-preview-a-dft.inp').read_text()
    assert 'ExtOpt' not in dft_text
    assert '%method' not in dft_text
    assert 'ProgExt' not in dft_text


# -- review B: no empty %geom accumulates, and the matcher knows one form --
def test_refresh_does_not_accumulate_geom_blocks(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_preview'].value = ''
    refs['orca_level'].value = 'DFT'
    # Three refreshes through the same path the dropdowns drive.
    for _ in range(3):
        refs['orca_charge'].value = refs['orca_charge'].value + 0
        refs['orca_pal'].value = 4
        refs['orca_maxcore'].value = 800
        refs['orca_level'].value = 'MLIP'
        refs['update_orca_preview']()
        refs['orca_level'].value = 'DFT'
    text = refs['orca_preview'].value
    assert text.count('%geom') == 0
    # And exactly one at OPTTS, where the measured Hessian lines belong.
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPTTS'
    refs['update_orca_preview']()
    assert refs['orca_preview'].value.count('%geom') == 1


# -- review C: reset at MLIP does not raise, and lands on DFT --
def test_reset_at_mlip_restores_dft(refs):
    refs['orca_level'].value = 'MLIP'
    refs['reset_orca_builder']()
    assert refs['orca_level'].value == 'DFT'
    assert refs['orca_method'].value == 'PBE0'
    assert refs['orca_basis'].disabled is False
    assert 'PBE0' in list(refs['orca_method'].options)


# -- review D: an MLIP template twice keeps the DFT functional a functional --
def test_mlip_template_twice_then_dft_restores_the_functional(refs):
    refs['orca_method'].value = 'PBE0'
    refs['apply_template_payload'](
        {'level': 'MLIP', 'method': 'AIMNet2', 'job_type': 'OPT'})
    refs['apply_template_payload'](
        {'level': 'MLIP', 'method': 'AIMNet2', 'job_type': 'OPT'})
    assert refs['editor_state']['dft_functional'] != 'AIMNet2'
    refs['orca_level'].value = 'DFT'
    assert refs['orca_method'].value == 'PBE0'


# -- review E: a DFT suffix typed after the auto line is dropped at MLIP --
def test_dft_suffix_is_dropped_at_mlip_with_a_note(refs):
    refs['orca_level'].value = 'DFT'
    # The auto line plus a typed-on suffix: the case review E names. A
    # fully hand-written line is the user's own and is kept (spec 4).
    refs['orca_preview'].value = '! Opt TightSCF def2/J\n\n* xyz 0 1\n O 0 0 0\n H 0 0 0\n*\n'
    refs['editor_state']['last_auto_keywords'] = '! Opt'
    refs['orca_level'].value = 'MLIP'
    line = next(line for line in refs['orca_preview'].value.splitlines()
                if line.startswith('!'))
    assert 'def2/J' not in line
    assert 'TightSCF' not in line
    assert 'ExtOpt' in line
    note = refs['orca_level_note'].value
    assert 'def2/J' in note or 'TightSCF' in note


# -- review F/G: the Level note carries the solvent meaning and the hint --
def test_level_note_names_alpb_solvent_at_mlip(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_level'].value = 'MLIP'
    note = refs['orca_level_note'].value
    assert 'Solvent: water via xTB ALPB.' in note


def test_level_note_names_the_install_hint_without_progext(refs, monkeypatch):
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: '')
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    note = refs['orca_level_note'].value
    assert 'orca-mlips not found' in note
    assert 'DELFIN_ORCA_MLIPS_PYTHON' in note


# -- review H: the job type survives the Level switch --
def test_job_type_survives_the_level_round_trip(refs):
    refs['orca_job_type'].value = 'OPT FREQ'
    refs['orca_level'].value = 'MLIP'
    assert refs['orca_job_type'].value == 'OPT FREQ'
    refs['orca_level'].value = 'DFT'
    assert refs['orca_job_type'].value == 'OPT FREQ'
    assert refs['orca_job_type'].value in list(refs['orca_job_type'].options)


# -- review I: provenance before the .inp, so a refusal leaves no orphan --
def test_save_refusal_leaves_no_input_behind(refs, monkeypatch):
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: '')
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_name'].value = 'mlip-orphan'
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-orphan'
    assert not (job_dir / 'mlip-orphan.inp').exists()
    assert not (job_dir / 'mlip_method_provenance.json').exists()


# -- review J: the refusal messages are said, not silent --
def test_metal_refusal_prints_the_message(refs, capsys):
    refs['orca_coords'].value = IRON
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_name'].value = 'mlip-iron-said'
    refs['orca_save_btn'].click()
    out = capsys.readouterr().out
    assert 'Error' in out
    # The refusal names the backend lower-case: "aimnet2 is not trained
    # on Fe" -- the model's own wording, per the measured message.
    assert 'aimnet2 is not trained on Fe' in out
    assert not (refs['mlip_calc_dir'] / 'mlip-iron-said'
                / 'mlip-iron-said.inp').exists()


def test_missing_progext_refusal_prints_the_hint(refs, monkeypatch, capsys):
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: '')
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_name'].value = 'mlip-noprogram-said'
    refs['orca_save_btn'].click()
    out = capsys.readouterr().out
    assert 'orca-mlips not found' in out
    assert 'DELFIN_ORCA_MLIPS_PYTHON' in out


# -- review J: the template round trip goes through collect -> apply --
def test_template_round_trip_through_collect_and_apply(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT FREQ'
    refs['orca_solvent'].value = 'water'
    payload = refs['collect_template_payload']()
    assert payload['level'] == 'MLIP'
    # A fresh tab state, then apply: level first, method valid after it.
    refs['orca_level'].value = 'DFT'
    skipped = refs['apply_template_payload'](payload)
    assert skipped == []
    assert refs['orca_level'].value == 'MLIP'
    assert refs['orca_method'].value == 'AIMNet2'
    assert refs['orca_job_type'].value == 'OPT FREQ'


# -- review J: CHECK INP says it skips MLIP inputs --
def test_check_inp_skips_mlip_inputs_with_a_note(refs, capsys):
    refs['orca_level'].value = 'MLIP'
    refs['orca_check_btn'].click()
    # The note is printed to stdout (captured), not the widget output.
    out = capsys.readouterr().out
    assert 'CHECK INP does not check MLIP inputs' in out


# -- second review: the %method block is only the tab's own to move --
def test_hand_written_progext_block_survives_a_refresh_at_dft(refs):
    # A %method block the user wrote at DFT is theirs: a charge change
    # rebuilds the preview but must not take their plugin out.
    refs['orca_level'].value = 'DFT'
    refs['orca_preview'].value = (
        '! OPT\n\n%method\n  ProgExt "/opt/my-mlips"\n'
        '  Ext_Params "--own"\nend\n\n* xyz 0 1\nC 0 0 0\n')
    refs['orca_charge'].value = 1
    refs['update_orca_preview']()
    assert 'ProgExt "/opt/my-mlips"' in refs['orca_preview'].value
    assert 'Ext_Params "--own"' in refs['orca_preview'].value


def test_hand_edited_ext_params_at_mlip_survive_a_refresh(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_preview'].value = (
        '! Opt NumFreq ExtOpt\n\n%method\n'
        '  ProgExt "/tools/orca-mlips-aimnet2"\n'
        '  Ext_Params "--device cuda"\nend\n\n* xyz 0 1\nC 0 0 0\n')
    refs['orca_charge'].value = 1
    refs['update_orca_preview']()
    assert '--device cuda' in refs['orca_preview'].value
    assert '--device cpu' not in refs['orca_preview'].value


def test_level_switch_mlip_to_dft_still_removes_the_auto_block(refs):
    refs['orca_level'].value = 'MLIP'
    refs['generate_orca_input']()
    refs['orca_level'].value = 'DFT'
    refs['update_orca_preview']()
    assert '%method' not in refs['orca_preview'].value


def test_empty_preview_rebuild_tracks_the_auto_block_for_dft(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_preview'].value = ''
    refs['update_orca_preview']()
    assert '%method' in refs['orca_preview'].value
    assert 'ProgExt' in refs['orca_preview'].value
    refs['orca_level'].value = 'DFT'
    refs['update_orca_preview']()
    assert '%method' not in refs['orca_preview'].value
    assert 'ProgExt' not in refs['orca_preview'].value
    saved = refs['generate_orca_input']()
    assert '%method' not in saved


def test_mlip_template_without_body_then_dft_leaves_no_method(refs):
    refs['orca_level'].value = 'MLIP'
    payload = refs['collect_template_payload']()
    payload['inp_body'] = ''
    refs['reset_orca_builder']()
    refs['apply_template_payload'](payload)
    assert refs['orca_level'].value == 'MLIP'
    refs['orca_level'].value = 'DFT'
    refs['update_orca_preview']()
    assert '%method' not in refs['orca_preview'].value
    assert 'ProgExt' not in refs['orca_preview'].value


def test_level_note_is_empty_at_mlip_gas_phase(refs):
    refs['orca_level'].value = 'MLIP'
    note = refs['orca_level_note'].value
    assert note == ''
    assert 'MLIP level' not in note


def test_level_note_is_empty_after_mlip_to_dft(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_level'].value = 'DFT'
    assert refs['orca_level_note'].value == ''


def test_level_note_is_empty_after_reset(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_level'].value = 'MLIP'
    assert refs['orca_level_note'].value
    refs['reset_orca_builder']()
    assert refs['orca_level_note'].value == ''
    assert refs['orca_level'].value == 'DFT'


def test_mlip_template_shows_the_mlip_note(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_preview'].value = _keyword_line(refs)
    payload = refs['collect_template_payload']()
    assert refs['orca_level'].value == 'MLIP'
    refs['reset_orca_builder']()
    assert refs['orca_level_note'].value == ''
    refs['apply_template_payload'](payload)
    assert refs['orca_level'].value == 'MLIP'
    assert 'Solvent: water via xTB ALPB.' in refs['orca_level_note'].value


def test_dft_template_at_mlip_clears_the_level_note(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_level'].value = 'MLIP'
    assert 'Solvent' in refs['orca_level_note'].value
    payload = refs['collect_template_payload']()
    payload['level'] = 'DFT'
    refs['apply_template_payload'](payload)
    assert refs['orca_level'].value == 'DFT'
    assert refs['orca_level_note'].value == ''


def test_dropped_suffix_note_shows_once(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['editor_state']['last_auto_keywords'] = _keyword_line(refs)
    refs['orca_preview'].value = _keyword_line(refs) + ' TightSCF def2/J'
    # Setting the charge is a user action and its rebuild already reads the
    # typed suffix and drops it -- so this is the single compose the drop
    # sentence belongs to, and the note must say it right here. An extra
    # update_orca_preview() would be a second action and, by the rule, a
    # compose without a drop, whose note no longer names it.
    refs['orca_charge'].value = 1
    assert 'TightSCF def2/J' in refs['orca_level_note'].value
    # A second refresh has its own reasons; the drop note is not repeated.
    refs['update_orca_preview']()
    assert 'TightSCF' not in refs['orca_level_note'].value


def test_dropped_suffix_note_does_not_return_after_dft_and_back(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['editor_state']['last_auto_keywords'] = _keyword_line(refs)
    refs['orca_preview'].value = _keyword_line(refs) + ' TightSCF def2/J'
    # The charge change is the action whose rebuild drops the suffix: one
    # compose, and the note names it there. No extra refresh -- that would
    # be a second action, whose compose is already past the drop.
    refs['orca_charge'].value = 1
    assert 'TightSCF' in refs['orca_level_note'].value
    # Back at DFT the note clears, and returning to MLIP does not
    # resurrect the dropped keyword -- it was shown once.
    refs['orca_level'].value = 'DFT'
    assert refs['orca_level_note'].value == ''
    refs['orca_level'].value = 'MLIP'
    assert 'TightSCF' not in refs['orca_level_note'].value


def test_save_records_hand_edited_device_in_provenance(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_job_name'].value = 'mlip-cuda'
    # Hand-edit the Ext_Params in the preview, as a user would.
    preview = refs['orca_preview'].value.replace(
        '--device cpu', '--device cuda')
    refs['orca_preview'].value = preview
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-cuda'
    record = json.loads(
        (job_dir / 'mlip_method_provenance.json').read_text())
    assert record['device'] == 'cuda'
    assert '--device cuda' in record['ext_params']


def test_level_note_says_gasphase_without_solvation(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_solvation_type'].value = 'None'
    refs['orca_job_type'].value = 'SP'
    refs['editor_state']['last_auto_keywords'] = _keyword_line(refs)
    refs['orca_preview'].value = _keyword_line(refs)
    refs['orca_charge'].value = 0
    refs['update_orca_preview']()
    # Gas phase says nothing: the greyed-out fields carry the meaning, and
    # no solvent sentence appears that a chosen solvent would not explain.
    assert refs['orca_level_note'].value == ''
    assert 'ALPB' not in refs['orca_level_note'].value


def test_level_note_refreshes_when_the_solvent_changes(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_solvent'].value = 'methanol'
    assert 'methanol' in refs['orca_level_note'].value


# -- GOAT at Level MLIP: the whole conformer search on the model -------------

def test_goat_is_offered_at_mlip_and_absent_at_dft(refs):
    refs['orca_level'].value = 'MLIP'
    assert 'GOAT' in list(refs['orca_job_type'].options)
    refs['orca_level'].value = 'DFT'
    assert 'GOAT' not in list(refs['orca_job_type'].options)
    # The DFT list is the original six, unchanged by the MLIP addition.
    assert list(refs['orca_job_type'].options) == [
        'SP', 'OPT', 'FREQ', 'OPT FREQ', 'OPTTS', 'OPTTS FREQ']


def test_mlip_goat_preview_has_the_keywords_and_one_goat_block(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 4
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert '! GOAT ExtOpt' in _keyword_line(refs)
    assert 'ProgExt' in text
    assert ['nworkers 4'] == [line.strip()
                              for line in text.splitlines()
                              if 'nworkers' in line]


def test_three_refreshes_leave_exactly_one_goat_block(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_preview'].value = ''
    for pal in (4, 8, 4):
        refs['orca_pal'].value = pal
    assert refs['orca_preview'].value.count('%goat') == 1
    assert refs['orca_preview'].value.count('%method') == 1


def test_a_hand_written_goat_block_survives_a_refresh(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_preview'].value = (
        '! GOAT ExtOpt\n\n%method\n'
        '  ProgExt "/tools/orca-mlips-aimnet2"\n'
        '  Ext_Params "--device cpu"\nend\n\n'
        '%goat\n    nworkers 8\n    maxen 3.0\nend\n\n* xyz 0 1\nC 0 0 0\n')
    refs['orca_charge'].value = 1
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert 'maxen 3.0' in text          # the user's own option, kept
    assert text.count('%goat') == 1


def test_mlip_goat_to_dft_falls_back_to_opt_and_drops_the_blocks(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_preview'].value = ''
    refs['orca_level'].value = 'DFT'
    assert refs['orca_job_type'].value == 'OPT'
    text = refs['orca_preview'].value
    assert '%goat' not in text
    assert '%method' not in text
    assert 'ProgExt' not in text
    assert 'GOAT' in refs['orca_level_note'].value


def test_save_at_mlip_goat_writes_the_goat_block_and_the_provenance(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 4
    refs['orca_job_name'].value = 'mlip-goat'
    refs['orca_preview'].value = ''
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-goat'
    text = (job_dir / 'mlip-goat.inp').read_text()
    assert '! GOAT ExtOpt' in text
    assert '%goat' in text and 'nworkers 4' in text
    record = json.loads((job_dir / 'mlip_method_provenance.json').read_text())
    assert record['job_type'] == 'GOAT'
    assert record['keyword_line'] == '! GOAT ExtOpt'
    assert 'MLIP' in record['note'] and 'not DFT' in record['note']


# -- %pal and %goat nworkers are one number at MLIP+GOAT ----------------------

@pytest.mark.parametrize('pal, workers', [
    (4, 4), (8, 8), (12, 8), (40, 8), (2, 4), (6, 4),
])
def test_goat_workers_follow_pal_and_pal_is_written_as_the_same_number(
        refs, pal, workers):
    """The CONTROL path writes nprocs == nworkers (docs/MLIP_GOAT_GPU.md:306)."""
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = pal
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert ['nworkers %d' % workers] == [
        line.strip() for line in text.splitlines() if 'nworkers' in line]
    assert ['nprocs %d' % workers] == [
        line.strip() for line in text.splitlines() if 'nprocs' in line]


def test_a_pal_the_plan_has_to_change_says_so_in_the_level_note(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 40
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert '%pal\n  nprocs 8\nend' in text
    # The field is the user's, so it is left where they put it.
    assert refs['orca_pal'].value == 40
    assert '%pal set to 8' in refs['orca_level_note'].value
    assert 'planned worker count' in refs['orca_level_note'].value


def test_a_pal_the_plan_keeps_is_not_remarked_on(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 8
    refs['update_orca_preview']()
    assert '%pal set to' not in refs['orca_level_note'].value


def test_a_pal_below_four_becomes_four_and_says_so(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 2
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert '%pal\n  nprocs 4\nend' in text
    assert 'nworkers 4' in text
    assert '%pal set to 4' in refs['orca_level_note'].value


def test_leaving_goat_restores_pal_and_removes_the_auto_goat_block(refs):
    """MLIP GOAT -> MLIP OPT: no %goat left over, and %pal is the field again."""
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_pal'].value = 40
    refs['update_orca_preview']()
    assert 'nworkers' in refs['orca_preview'].value
    refs['orca_job_type'].value = 'OPT'
    text = refs['orca_preview'].value
    assert '%goat' not in text
    assert '%pal\n  nprocs 40\nend' in text


def test_an_mlip_opt_preview_has_no_goat_block(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_pal'].value = 8
    refs['orca_preview'].value = ''
    refs['update_orca_preview']()
    text = refs['orca_preview'].value
    assert '%goat' not in text
    assert '%pal\n  nprocs 8\nend' in text


def test_a_hand_written_goat_block_survives_a_job_type_switch(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_preview'].value = (
        '! GOAT ExtOpt\n\n%method\n'
        '  ProgExt "/tools/orca-mlips-aimnet2"\n'
        '  Ext_Params "--device cpu"\nend\n\n'
        '%goat\n    nworkers 4\n    maxen 3.0\nend\n\n* xyz 0 1\nC 0 0 0\n')
    refs['orca_charge'].value = 1
    refs['update_orca_preview']()
    refs['orca_job_type'].value = 'OPT'
    text = refs['orca_preview'].value
    assert 'maxen 3.0' in text      # the user's own option, and their block
    assert text.count('%goat') == 1


def test_a_preview_refresh_never_probes_the_gpu(refs, monkeypatch):
    """The builder submits --device cpu: no nvidia-smi on every refresh."""
    from delfin.mlp_tools import mlip_goat

    def _no_gpu(*_a, **_k):
        raise AssertionError('the builder probed the GPU')

    monkeypatch.setattr(mlip_goat, 'gpu_status', _no_gpu)
    monkeypatch.setattr(mlip_goat, 'gpu_memory_gib', _no_gpu)
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'GOAT'
    refs['orca_preview'].value = ''
    for pal in (4, 8, 40):
        refs['orca_pal'].value = pal
    refs['orca_job_type'].value = 'OPT'
    refs['orca_job_type'].value = 'GOAT'
    assert 'nworkers 8' in refs['orca_preview'].value


# -- a template body is not the user's hand work -----------------------------

def _mlip_progext(refs):
    """The resolved placeholder ProgExt as the input writes it.

    Resolved through the tab's own resolver rather than read out of
    ``editor_state['mlip_paths']``: at Level DFT nothing fills that cache, so
    reading it there raised ``TypeError: 'NoneType' object is not
    subscriptable`` and only passed when an earlier test in the same process
    had happened to leave a path behind.
    """
    return refs['resolve_mlip_paths']()['progext']


def test_a_template_body_with_the_auto_goat_block_at_opt_is_treated_as_auto(refs):
    """The stored body is what the tab wrote: at OPT that %goat is not the user's."""
    refs['orca_level'].value = 'MLIP'
    refs['orca_pal'].value = 8
    progext = _mlip_progext(refs)
    refs['apply_template_payload']({
        'level': 'MLIP', 'job_type': 'OPT', 'method': 'AIMNet2',
        'pal': 8, 'maxcore': 6000,
        'inp_body': (f'! Opt ExtOpt\n\n%pal\n  nprocs 8\nend\n\n%maxcore 6000\n\n'
                     f'%method\n  ProgExt "{progext}"\n'
                     f'  Ext_Params "--device cpu"\nend\n\n'
                     f'%goat\n    nworkers 8\nend'),
    })
    assert '%goat' not in refs['orca_preview'].value
    assert '%method' in refs['orca_preview'].value


def test_a_template_body_with_the_auto_method_block_at_dft_is_treated_as_auto(refs):
    """A %method the tab wrote at MLIP is a leftover in a DFT template."""
    refs['orca_level'].value = 'DFT'
    progext = _mlip_progext(refs)
    refs['apply_template_payload']({
        'level': 'DFT', 'job_type': 'OPT', 'method': 'PBE0',
        'basis': 'def2-SVP', 'pal': 12, 'maxcore': 6000,
        'inp_body': (f'! PBE0 Opt def2-SVP\n\n%pal\n  nprocs 12\nend\n\n'
                     f'%maxcore 6000\n\n'
                     f'%method\n  ProgExt "{progext}"\n'
                     f'  Ext_Params "--device cpu"\nend'),
    })
    assert '%method' not in refs['orca_preview'].value
    assert 'ProgExt' not in refs['orca_preview'].value


def test_a_template_body_with_a_hand_written_block_keeps_it(refs):
    refs['orca_level'].value = 'MLIP'
    refs['apply_template_payload']({
        'level': 'MLIP', 'job_type': 'OPT', 'method': 'AIMNet2',
        'pal': 8, 'maxcore': 6000,
        'inp_body': ('! Opt ExtOpt\n\n%pal\n  nprocs 8\nend\n\n'
                     '%goat\n    nworkers 4\n    maxen 3.0\nend'),
    })
    assert 'maxen 3.0' in refs['orca_preview'].value


# -- layout: where the Level sits once the pre-opt row is shared ----------


def _row_of(widgets, root, member):
    stack = [root]
    while stack:
        node = stack.pop()
        children = getattr(node, 'children', ())
        if isinstance(node, widgets.HBox) and any(c is member for c in children):
            return node
        stack.extend(children)
    raise AssertionError(f'no row holds {member.description!r}')


def test_method_job_type_row_holds_exactly_two_children(refs):
    widgets = pytest.importorskip('ipywidgets')
    row = _row_of(widgets, refs['_tab'], refs['orca_job_type'])
    assert list(row.children) == [refs['orca_method'], refs['orca_job_type']]


def test_level_shares_the_preopt_row_with_the_checkbox(refs):
    widgets = pytest.importorskip('ipywidgets')
    row = _row_of(widgets, refs['_tab'], refs['orca_mlip_preopt'])
    assert list(row.children) == [refs['orca_level'], refs['orca_mlip_preopt']]


def test_level_note_follows_the_row_and_slot_is_gone(refs):
    widgets = pytest.importorskip('ipywidgets')
    assert 'orca_preopt_slot' not in refs
    level_row = _row_of(widgets, refs['_tab'], refs['orca_mlip_preopt'])
    job_type_row = _row_of(widgets, refs['_tab'], refs['orca_job_type'])
    stack = [refs['_tab']]
    while stack:
        node = stack.pop()
        children = getattr(node, 'children', ())
        if level_row in children and job_type_row in children:
            rows = list(children)
            break
        stack.extend(children)
    # Binding row order: Level|preopt FIRST, then Method|Job Type.
    assert rows.index(level_row) < rows.index(job_type_row)
    assert rows.index(refs['orca_level_note']) == rows.index(job_type_row) + 1


def test_level_note_is_the_only_note_at_mlip(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    refs['orca_level'].value = 'MLIP'
    # One note only: the pre-opt note is hidden, the shared note carries
    # the solvent.
    assert refs['orca_mlip_note'].layout.display == 'none'
    assert refs['orca_mlip_note'].value == ''
    note = refs['orca_level_note'].value
    assert 'MLIP level' not in note
    assert 'Solvent: water via xTB ALPB.' in note
    # One line: the solvent part and the one-shot sentences, no base reason.
    assert note.count('<br>') == 0
    # Back at DFT the shared note empties and the pre-opt note returns.
    refs['orca_level'].value = 'DFT'
    assert refs['orca_level_note'].value == ''
    assert refs['orca_mlip_note'].layout.display == 'flex'


def test_level_note_solvent_part_follows_the_solvation_choice(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_solvation_type'].value = 'None'
    refs['orca_level_note'].value = ''
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    note = refs['orca_level_note'].value
    assert 'Solvent: water via xTB ALPB.' in note
    # Another solvent: the note follows the dropdown, same sentence shape.
    refs['orca_solvent'].value = 'methanol'
    note = refs['orca_level_note'].value
    assert 'Solvent: methanol via xTB ALPB.' in note
    # Solvation off: the note recomposes and is empty — gas phase says
    # nothing, the greyed-out fields carry the level's meaning.
    refs['orca_solvation_type'].value = 'None'
    note = refs['orca_level_note'].value
    assert note == ''
    assert 'Solvent:' not in note


def test_level_note_names_the_stand_in_liquid_at_mlip(refs):
    refs['orca_solvation_type'].value = 'CPCM'
    # 1,2-dichloroethane is not in the dropdown's options, but ALPB has no
    # parameters for it: the composer reads the value and words the stand-in.
    refs['orca_solvent'].value = '1,2-dichloroethane'
    refs['orca_level'].value = 'MLIP'
    note = refs['orca_level_note'].value
    # ALPB has no 1,2-dichloroethane: the short stand-in form, one line.
    assert 'Solvent: 1,2-dichloroethane → CH2Cl2 stand-in via xTB ALPB.' in note
    assert note.count('<br>') == 0


def test_level_note_names_the_solvent_requested_when_xtb_is_missing(refs,
                                                                   monkeypatch):
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    # No xtb anywhere: the finder returns nothing, ALPB cannot run, and the
    # note words the job as requested-but-gas-phase.
    monkeypatch.setattr(tab_orca_builder, 'find_tool_executable',
                        lambda _name: None)
    refs['editor_state']['mlip_paths'] = None
    refs['orca_level'].value = 'MLIP'
    note = refs['orca_level_note'].value
    assert 'Solvent: water requested, xTB not found — gas phase.' in note
    assert 'MLIP level' not in note




def test_save_refuses_a_hand_written_line_without_extopt_at_mlip(refs, capsys):
    # A hand-written line survives the Level switch. Without ExtOpt ORCA
    # ignores %method ProgExt and runs the functional the line names, so
    # saving it would record a DFT job as an MLIP one.
    refs['orca_level'].value = 'DFT'
    refs['orca_job_name'].value = 'mlip-dft-line'
    refs['orca_preview'].value = (
        '! B3LYP def2-SVP Opt\n\n* xyz 0 1\n O 0 0 0.117\n'
        ' H 0 0.757 -0.467\n H 0 -0.757 -0.467\n*\n')
    refs['editor_state']['last_auto_keywords'] = '! PBE0 def2-SVP Opt'
    refs['orca_level'].value = 'MLIP'
    assert _keyword_line(refs) == '! B3LYP def2-SVP Opt'
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-dft-line'
    assert not (job_dir / 'mlip-dft-line.inp').exists()
    assert not (job_dir / 'mlip_method_provenance.json').exists()
    assert 'ExtOpt' in capsys.readouterr().out


def test_the_record_keeps_the_keyword_line_that_was_written(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_job_type'].value = 'OPT'
    refs['orca_job_name'].value = 'mlip-own-line'
    refs['orca_preview'].value = refs['orca_preview'].value.replace(
        '! Opt ExtOpt', '! Opt ExtOpt TightOpt')
    refs['orca_save_btn'].click()
    record = json.loads((refs['mlip_calc_dir'] / 'mlip-own-line'
                         / 'mlip_method_provenance.json').read_text())
    assert record['keyword_line'] == '! Opt ExtOpt TightOpt'
