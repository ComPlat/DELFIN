"""MLIP as method: the strings, the refusals and the label on the numbers.

Everything here is pure. No ORCA, no subprocess, no machine path: the
``ProgExt`` and xtb values are fake absolute paths, because what is under
test is the text this module builds and the decisions it takes, not what a
particular machine has installed.

The expected keyword lines are the measured ones (ORCA 6.1.1, AIMNet2,
SLURM 9383659), spelled out literally rather than derived from the table:
a test that recomputes the table proves only that the table equals itself.
"""
import json

import pytest

from delfin.dashboard import mlip_method

PROGEXT = '/opt/fake/orca-mlips-aimnet2'
XTB = '/opt/fake/bin/xtb'


# ------------------------------------------------------------------ the table

def test_levels_are_exactly_dft_and_mlip():
    assert mlip_method.LEVELS == ('DFT', 'MLIP')


def test_step_one_offers_aimnet2_only():
    assert mlip_method.MLIP_MODELS == {'AIMNet2': 'aimnet2'}


def test_every_builder_job_type_is_covered():
    assert list(mlip_method.MLIP_JOB_TYPES) == [
        'SP', 'OPT', 'FREQ', 'OPT FREQ', 'OPTTS', 'OPTTS FREQ', 'GOAT']


@pytest.mark.parametrize('job_type,expected', [
    ('SP', '! ExtOpt'),
    ('OPT', '! Opt ExtOpt'),
    ('FREQ', '! NumFreq ExtOpt'),
    ('OPT FREQ', '! Opt NumFreq ExtOpt'),
    ('OPTTS', '! OptTS ExtOpt'),
    ('OPTTS FREQ', '! OptTS NumFreq ExtOpt'),
    ('GOAT', '! GOAT ExtOpt'),
])
def test_keyword_line_is_the_measured_one(job_type, expected):
    assert mlip_method.keyword_line(job_type) == expected


def test_a_freq_job_never_asks_for_a_bare_freq():
    """Beside ExtOpt a bare ``Freq`` computes no frequencies at all."""
    for job_type in ('FREQ', 'OPT FREQ', 'OPTTS FREQ'):
        words = mlip_method.keyword_line(job_type).split()
        assert 'NumFreq' in words
        assert 'Freq' not in words


def test_keyword_line_ignores_case_and_padding():
    assert mlip_method.keyword_line(' opt  freq ') == '! Opt NumFreq ExtOpt'


def test_unknown_job_type_names_the_allowed_ones():
    with pytest.raises(ValueError) as err:
        mlip_method.keyword_line('NEB')
    text = str(err.value)
    assert 'NEB' in text
    for allowed in mlip_method.MLIP_JOB_TYPES:
        assert allowed in text


@pytest.mark.parametrize('job_type,expected', [
    ('OPTTS', ['Calc_Hess true', 'NumHess true']),
    ('OPTTS FREQ', ['Calc_Hess true', 'NumHess true']),
    ('OPT', []),
    ('FREQ', []),
    ('OPT FREQ', []),
    ('SP', []),
    ('GOAT', []),
])
def test_geom_lines_only_for_a_saddle_search(job_type, expected):
    """Calc_Hess without NumHess dies in orca_propint, so both are needed."""
    assert mlip_method.geom_lines(job_type) == expected


def test_geom_lines_does_not_hand_out_its_own_list():
    first = mlip_method.geom_lines('OPTTS')
    first.append('Calc_Hess true')
    assert mlip_method.geom_lines('OPTTS') == ['Calc_Hess true', 'NumHess true']


# ---------------------------------------------------------------- %method block

def test_method_block_text():
    block = mlip_method.method_block(PROGEXT, '--device cpu')
    assert block == (
        '%method\n'
        f'  ProgExt "{PROGEXT}"\n'
        '  Ext_Params "--device cpu"\n'
        'end'
    )


def test_method_block_squashes_whitespace_in_the_params():
    block = mlip_method.method_block(PROGEXT, '  --device   cpu  ')
    assert '  Ext_Params "--device cpu"\n' in block


@pytest.mark.parametrize('relative', [
    'orca-mlips-aimnet2',
    './orca-mlips-aimnet2',
    'bin/orca-mlips-aimnet2',
    '',
    '/',
])
def test_relative_progext_is_refused(relative):
    with pytest.raises(ValueError) as err:
        mlip_method.method_block(relative, '--device cpu')
    assert 'absolute' in str(err.value)


# ------------------------------------------------------------- check_method

ETHANOL = ['C', 'C', 'O', 'H', 'H', 'H', 'H', 'H', 'H']
FERROCENE = ['Fe'] + ['C'] * 10 + ['H'] * 10


def test_ethanol_on_aimnet2_is_allowed():
    verdict = mlip_method.check_method('AIMNet2', 'OPT', ETHANOL, 0, 1)
    assert verdict.ok is True
    assert verdict.errors == ()
    assert verdict.warnings == ()


def test_a_metal_is_refused_and_points_at_the_issue():
    verdict = mlip_method.check_method('AIMNet2', 'OPT', FERROCENE, 0, 1)
    assert verdict.ok is False
    joined = ' '.join(verdict.errors)
    assert 'Fe' in joined
    assert 'https://github.com/ComPlat/DELFIN/issues/1143' in joined


def test_every_uncovered_element_is_named_once():
    verdict = mlip_method.check_method(
        'AIMNet2', 'SP', ['Fe', 'Pt', 'Fe', 'C'], 0, 1)
    joined = ' '.join(verdict.errors)
    assert 'Fe, Pt' in joined
    assert joined.count('Fe') == 1
    assert 'Pt' in joined


def test_element_case_does_not_matter():
    verdict = mlip_method.check_method('AIMNet2', 'OPT', ['c', 'CL'], 0, 1)
    assert verdict.ok is True


def test_open_shell_is_a_warning_not_an_error():
    verdict = mlip_method.check_method('AIMNet2', 'OPT', ['O', 'O'], 0, 3)
    assert verdict.ok is True
    assert any('multiplicity 3' in w for w in verdict.warnings)
    assert any('closed-shell' in w for w in verdict.warnings)


def test_the_open_shell_warning_names_the_model_it_was_given():
    """A second model must not be told about AIMNet2's training set."""
    verdict = mlip_method.check_method('AIMNet2', 'OPT', ['O', 'O'], 0, 3)
    joined = ' '.join(verdict.warnings)
    assert 'AIMNet2 is trained mostly on closed-shell' in joined
    assert 'multiplicity 3' in joined


@pytest.mark.parametrize('elements', [None, [], ['', ' ']])
def test_no_geometry_is_an_error_not_a_green_verdict(elements):
    """With no elements the coverage was never checked, so ok=True would lie."""
    verdict = mlip_method.check_method('AIMNet2', 'OPT', elements, 0, 1)
    assert verdict.ok is False
    assert any('no geometry read' in e for e in verdict.errors)
    assert any('cannot be checked' in e for e in verdict.errors)


def test_a_wholly_mlip_job_refuses_a_metal_in_its_own_words():
    """No DFT part is left to fall back on, and the text has to say that."""
    verdict = mlip_method.check_method('AIMNet2', 'OPT', FERROCENE, 0, 1)
    joined = ' '.join(verdict.errors)
    assert 'an all-MLIP job has no energy or gradient' in joined
    assert 'https://github.com/ComPlat/DELFIN/issues/1143' in joined
    # The pre-opt wording promises a DFT step; this job has none.
    assert 'MLIP step has no energy' not in joined


def test_the_unsupported_job_type_is_an_error():
    verdict = mlip_method.check_method('AIMNet2', 'NEB', ETHANOL, 0, 1)
    assert verdict.ok is False
    assert any('NEB' in e for e in verdict.errors)


def test_goat_is_allowed_by_check_method():
    """GOAT is covered now; the ensemble is MLIP, which the note says."""
    verdict = mlip_method.check_method('AIMNet2', 'GOAT', ETHANOL, 0, 1)
    assert verdict.ok is True
    assert verdict.errors == ()


def test_an_unknown_model_is_an_error_naming_the_known_one():
    verdict = mlip_method.check_method('MACE', 'OPT', ETHANOL, 0, 1)
    assert verdict.ok is False
    assert any('AIMNet2' in e for e in verdict.errors)


def test_states_are_tuples_so_a_caller_cannot_edit_them():
    verdict = mlip_method.check_method('AIMNet2', 'OPT', FERROCENE, 0, 1)
    assert isinstance(verdict.errors, tuple)
    assert isinstance(verdict.warnings, tuple)


# ------------------------------------------------------------------ solvent

def test_no_solvent_is_the_gas_phase_and_says_nothing():
    plan = mlip_method.solvent_params(None, XTB)
    assert plan.alpb is None
    assert plan.warnings == ()
    params = mlip_method.ext_params('AIMNet2', plan, XTB)
    assert '--solvent' not in params
    assert params == '--device cpu'


def test_water_with_xtb_becomes_alpb():
    plan = mlip_method.solvent_params('water', XTB)
    assert plan.alpb == 'water'
    assert plan.warnings == ()
    params = mlip_method.ext_params('AIMNet2', plan, XTB)
    assert '--solvent water' in params
    assert '--solvent-model alpb' in params
    assert f'--xtb-cmd {XTB}' in params


def test_water_without_xtb_falls_back_to_the_gas_phase():
    plan = mlip_method.solvent_params('water', None)
    assert plan.alpb is None
    assert plan.xtb_missing is True
    assert any('xtb not found' in w for w in plan.warnings)
    # A wholly-MLIP job has no DFT part left to keep the solvent.
    assert not any('DFT job keeps' in w for w in plan.warnings)
    params = mlip_method.ext_params('AIMNet2', plan, None)
    assert '--solvent' not in params


def test_the_whole_job_warning_does_not_promise_a_checkbox():
    """All-MLIP is chosen with a Level selector, and says how to redo it."""
    plan = mlip_method.solvent_params('water', None)
    joined = ' '.join(plan.warnings)
    assert 'tick the box' not in joined
    assert 'choose the MLIP level again' in joined
    # The xTB install hint itself is still there, or the warning is useless.
    assert 'install xtb' in joined


def test_a_solvent_without_an_alpb_equivalent_runs_in_the_gas_phase():
    """No mapping and no stand-in, so the record says gas phase and why."""
    plan = mlip_method.solvent_params('n-hexane', XTB)
    assert plan.alpb is None
    assert plan.stand_in is None
    joined = ' '.join(plan.warnings)
    assert 'has no xtb ALPB equivalent' in joined
    assert 'MLIP job runs without solvent' in joined
    assert 'DFT job keeps' not in joined
    assert 'gas phase' in joined.lower()
    record = _record('OPT', 'AIMNet2', 'n-hexane')
    assert record['solvent']['xtb_used'] is False
    assert 'no equivalent for n-hexane' in record['solvent']['ran']
    assert record['ext_params'] == '--device cpu'
    assert record['xtb_cmd'] is None


def test_dichloroethane_runs_as_ch2cl2_and_says_so():
    plan = mlip_method.solvent_params('1,2-dichloroethane', XTB)
    assert plan.alpb == 'ch2cl2'
    assert plan.stand_in
    assert 'ch2cl2' in plan.stand_in.lower()
    assert any(plan.stand_in == w for w in plan.warnings)
    params = mlip_method.ext_params('AIMNet2', plan, XTB)
    assert '--solvent ch2cl2' in params


def test_the_dichloroethane_stand_in_does_not_promise_a_dft_job():
    plan = mlip_method.solvent_params('1,2-dichloroethane', XTB)
    assert 'DFT job keeps' not in plan.stand_in
    assert 'MLIP runs with' in plan.stand_in


def test_ext_params_never_names_a_backend():
    """The command already is the backend; --backend stops the plugin."""
    plan = mlip_method.solvent_params('water', XTB)
    params = mlip_method.ext_params('AIMNet2', plan, XTB)
    assert '--backend' not in params
    assert params.startswith('--device cpu')


def test_ext_params_carries_the_device():
    plan = mlip_method.solvent_params(None, None)
    assert mlip_method.ext_params('AIMNet2', plan, None, 'cuda') == '--device cuda'


def test_ext_params_refuses_an_unknown_model():
    plan = mlip_method.solvent_params(None, None)
    with pytest.raises(ValueError):
        mlip_method.ext_params('MACE', plan, None)


def test_solvent_params_only_maps_the_name_it_was_given():
    plan = mlip_method.solvent_params('Water', XTB)
    assert plan.alpb == 'water'


# --------------------------------------------------------------- provenance

def _record(job_type='OPT FREQ', model='AIMNet2', solvent=None, xtb=XTB):
    plan = mlip_method.solvent_params(solvent, xtb)
    return mlip_method.provenance(
        model, job_type, PROGEXT, '1.2.3', 'cpu', plan,
        licence={'name': 'MIT', 'file': 'LICENSE'}, xtb_cmd=xtb,
    )


def test_provenance_is_json_able():
    record = _record('OPT FREQ', 'AIMNet2', 'water')
    assert json.loads(json.dumps(record)) == record


def test_provenance_names_the_method_and_the_job():
    record = _record('OPTTS FREQ')
    assert record['method'] == 'MLIP'
    assert record['model'] == 'AIMNet2'
    assert record['backend'] == 'aimnet2'
    assert record['orca_mlips_version'] == '1.2.3'
    assert record['device'] == 'cpu'
    assert record['job_type'] == 'OPTTS FREQ'
    assert record['keyword_line'] == '! OptTS NumFreq ExtOpt'
    assert record['geom_lines'] == ['Calc_Hess true', 'NumHess true']
    assert record['progext'] == PROGEXT


def test_provenance_note_says_the_energies_are_mlip_and_not_dft():
    note = _record()['note']
    assert 'MLIP' in note
    assert 'not DFT' in note


def test_the_note_names_where_the_number_lands_not_every_energy():
    """A reader mistakes the SCF slot for DFT; the note has to point there."""
    note = _record('OPT')['note']
    assert 'SCF slot' in note
    assert 'electronic MLIP energy of AIMNet2' in note
    assert 'not DFT and not a free energy' in note


def test_provenance_note_never_calls_an_electronic_energy_a_free_energy():
    """The wording itself, not just the absence of a glyph."""
    for job_type in mlip_method.MLIP_JOB_TYPES:
        note = _record(job_type)['note']
        assert 'not a free energy' in note or 'MLIP thermochemistry' in note
        assert 'free energy of this job' not in note
    # Only a FREQ job may mention a free energy at all, and only as MLIP's.
    for job_type in ('SP', 'OPT'):
        assert 'free energy' not in _record(job_type)['note'].replace(
            'not a free energy', '')


def test_the_freq_note_says_the_thermochemistry_is_mlip():
    note = _record('FREQ')['note']
    assert 'thermochemistry' in note
    assert 'MLIP Hessian' in note
    assert 'MLIP thermochemistry' in note
    assert 'never to be reported as a DFT one' in note
    assert '298.15 K' in note and 'quasi-RRHO' in note


def test_a_single_point_note_makes_no_thermochemistry_claim():
    note = _record('SP')['note']
    assert 'thermochemistry' not in note


def test_provenance_records_a_real_solvent():
    record = _record('OPT', 'AIMNet2', 'water')
    solvent = record['solvent']
    assert solvent['orca'] == 'water'
    assert solvent['xtb_solvent'] == 'water'
    assert solvent['xtb_used'] is True
    assert solvent['model'] == 'ALPB (xTB)'
    assert '--solvent water' in record['ext_params']


def test_provenance_records_the_xtb_the_job_actually_calls():
    """The stored Ext_Params must be the written one, xtb path included."""
    record = _record('OPT', 'AIMNet2', 'water')
    assert record['xtb_cmd'] == XTB
    assert f'--xtb-cmd {XTB}' in record['ext_params']
    assert record['ext_params'] == (
        f'--device cpu --solvent water --solvent-model alpb --xtb-cmd {XTB}'
    )
    assert 'ext_params_note' not in record


def test_a_gas_phase_record_names_no_xtb():
    record = _record('OPT', 'AIMNet2', None)
    assert record['xtb_cmd'] is None
    assert record['ext_params'] == '--device cpu'


def test_provenance_records_the_gas_phase_fallback_and_why():
    record = _record('OPT', 'AIMNet2', 'water', xtb=None)
    solvent = record['solvent']
    assert solvent['xtb_used'] is False
    assert solvent['model'] == 'none'
    assert 'xtb was not found' in solvent['ran']
    assert 'Solvation:' in record['note']


def test_provenance_records_the_stand_in():
    record = _record('OPT', 'AIMNet2', '1,2-dichloroethane')
    assert record['solvent']['xtb_solvent'] == 'ch2cl2'
    assert record['solvent']['stand_in']
    assert record['solvent']['warnings']


def test_provenance_carries_the_licence_it_was_given():
    assert _record()['licence'] == {'name': 'MIT', 'file': 'LICENSE'}


def test_provenance_refuses_an_unknown_job_type():
    plan = mlip_method.solvent_params(None, None)
    with pytest.raises(ValueError):
        mlip_method.provenance('AIMNet2', 'NEB', PROGEXT, None, 'cpu', plan)


# ---------------------------------------------------------------------- GOAT

def test_goat_is_one_of_the_covered_job_types():
    """The whole conformer search runs on the model -- nothing of it is DFT."""
    assert mlip_method.MLIP_JOB_TYPES['GOAT'] == mlip_method.JobSpec(
        ('GOAT', 'ExtOpt'))
    assert mlip_method.keyword_line('GOAT') == '! GOAT ExtOpt'


def test_goat_needs_no_hessian_lines_and_no_thermochemistry():
    assert mlip_method.geom_lines('GOAT') == []
    assert 'thermochemistry' not in _record('GOAT')['note']


def test_goat_workers_follow_pal_below_the_orca_mlips_cap():
    block = mlip_method.goat_block(4)
    assert block == '%goat\n    nworkers 4\nend'


def test_goat_workers_are_capped_at_the_orca_mlips_worker_cap():
    """One worker is one model process: 40 of them ran a GPU out of memory.

    The cap is the caller's argument, not a probe of this host: the builder
    submits a ``--device cpu`` job, so it plans with the plugin's fixed cap
    and a test that asked nvidia-smi would report the machine, not the code.
    """
    cap = mlip_method.MLIP_CPU_WORKER_CAP
    assert cap == 8
    assert mlip_method.goat_block(32) == f'%goat\n    nworkers {cap}\nend'
    assert mlip_method.goat_block(10_000) == f'%goat\n    nworkers {cap}\nend'
    # A caller that plans for another cap gets that one, and nothing else.
    assert mlip_method.goat_block(32, cap=4) == '%goat\n    nworkers 4\nend'
    assert mlip_method.goat_block(32, cap=16) == '%goat\n    nworkers 16\nend'


def test_no_gpu_is_probed_anywhere_in_the_builder_plan(monkeypatch):
    """The builder's plan must not touch nvidia-smi (it is a CPU job)."""
    from delfin.mlp_tools import mlip_goat

    def _no_gpu(*_a, **_k):
        raise AssertionError('the builder probed the GPU')

    monkeypatch.setattr(mlip_goat, 'gpu_status', _no_gpu)
    monkeypatch.setattr(mlip_goat, 'gpu_memory_gib', _no_gpu)
    assert mlip_method.goat_block(40) == '%goat\n    nworkers 8\nend'
    assert mlip_method.goat_plan(40) == (8, 8)


@pytest.mark.parametrize('pal, workers', [
    (4, 4), (8, 8), (12, 8), (40, 8), (2, 4), (6, 4), (0, 4), (1, 4),
])
def test_the_goat_plan_writes_one_number_as_nprocs_and_as_nworkers(pal, workers):
    """plan_goat's orca-mlips rule, and the value ORCA accepts (Table 4.9)."""
    assert mlip_method.goat_plan(pal) == (workers, workers)
    assert mlip_method.goat_workers(pal) == workers


def test_the_goat_plan_refuses_a_non_number():
    with pytest.raises(ValueError, match='not a number of cores'):
        mlip_method.goat_plan('eight')


def test_a_pal_below_four_still_writes_a_value_orca_accepts():
    """Table 4.9: nworkers is a positive multiple of 4, so 1 is not legal."""
    for nprocs in (0, -3, 1, 2, 3):
        assert mlip_method.goat_block(nprocs) == '%goat\n    nworkers 4\nend'


def test_goat_block_refuses_a_non_number():
    with pytest.raises(ValueError, match='not a number of cores'):
        mlip_method.goat_block('eight')


def test_the_goat_note_says_ensemble_energies_are_mlip_and_not_dft():
    note = _record('GOAT')['note']
    assert 'GOAT conformer search' in note
    assert 'MLIP' in note and 'not DFT' in note
    assert 'conformer ranking is the MLIP' in note
    assert 'kcal/mol' in note
    # A DFT re-ranking is the user's own step, and the note says it is not here.
    assert 'separate step the user starts himself' in note
    assert 'does not run one' in note


def test_a_written_line_counts_only_with_extopt():
    from delfin.dashboard.mlip_method import written_keyword_line

    assert written_keyword_line('! Opt extopt\n* xyz 0 1\n*\n') == '! Opt extopt'
    assert written_keyword_line('! Opt\n! ExtOpt\n') == '! Opt ! ExtOpt'
    for text in ('! B3LYP def2-SVP Opt\n%method\n ProgExt "/x"\nend\n',
                 '# ! ExtOpt\n! Opt\n', ''):
        with pytest.raises(ValueError, match='ExtOpt'):
            written_keyword_line(text)
