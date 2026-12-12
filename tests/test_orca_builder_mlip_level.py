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


def test_mlip_job_types_are_the_measured_six(refs):
    refs['orca_level'].value = 'MLIP'
    assert list(refs['orca_job_type'].options) == [
        'SP', 'OPT', 'FREQ', 'OPT FREQ', 'OPTTS', 'OPTTS FREQ']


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


def test_cpcm_water_becomes_alpb_through_xtb(refs):
    refs['orca_level'].value = 'MLIP'
    refs['orca_solvation_type'].value = 'CPCM'
    refs['orca_solvent'].value = 'water'
    gen = refs['generate_orca_input']()
    assert 'CPCM' not in _keyword_line(refs)
    assert '--solvent water' in gen
    assert '--solvent-model alpb' in gen
    assert '--xtb-cmd' in gen


def test_preopt_checkbox_disabled_and_unticked_at_mlip(refs):
    refs['orca_level'].value = 'MLIP'
    assert refs['orca_mlip_preopt'].value is False
    assert refs['orca_mlip_preopt'].disabled is True
    assert 'Voroptimierung' in refs['orca_mlip_note'].value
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
