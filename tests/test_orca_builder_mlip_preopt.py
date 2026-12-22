"""The MLIP pre-optimisation inputs, built from strings only.

Every path here is a placeholder under ``/opt``, because the module takes
them as arguments and must never invent one.  Nothing in this file runs ORCA,
reads a calculation directory or depends on what is installed on the host:
what is checked is the text the builder hands to the job directory.

Two runs, not two jobs in one input.  ``$new_job`` was measured to fail on
ORCA 6.1.1 -- ``%method ProgExt`` is carried into the second job, so the DFT
job called orca-mlips again and reported the MLIP energy.  What these tests
protect is the separation: the DFT text never mentions ProgExt, ExtOpt or
orca-mlips, and it reads the geometry file the MLIP run writes.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

import pytest

from delfin.dashboard import mlip_preopt
from delfin.dashboard.input_processing import sanitize_orca_input
from delfin.mlp_tools import registry

PROGEXT = '/opt/x/bin/orca-mlips-aimnet2'
XTB = '/opt/x/bin/xtb'
BASE = 'job'

OPT_INPUT = """! PBE0 def2-SVP Opt CPCM(dichloromethane)
%pal
  nprocs 4
end
%maxcore 2000
* xyzfile 0 1 start.xyz
"""

OPTTS_INPUT = """! PBE0 def2-TZVP OptTS Freq
%pal nprocs 4 end
%maxcore 2000
%geom
  Calc_Hess true
  Recalc_Hess 5
end
* xyzfile 0 1 start.xyz
"""

INLINE_INPUT = """! r2SCAN-3c Opt
* xyz -1 2
O  0.000000  0.000000  0.000000
H  0.757000  0.586000  0.000000
H -0.757000  0.586000  0.000000
*
"""


def _build(text, **overrides):
    kwargs = {
        'basename': BASE,
        'progext': PROGEXT,
        'xtb_cmd': XTB,
    }
    kwargs.update(overrides)
    return mlip_preopt.build_inputs(text, **kwargs)


def _jobs(text):
    """``(mlip, dft)`` -- the two texts, as the box shows them."""
    inputs = text if isinstance(text, mlip_preopt.PreoptInputs) else _build(text)
    return inputs.mlip_text, inputs.dft_text


def _keyword_line(job):
    for line in job.split('\n'):
        if line.strip().startswith('!'):
            return line.strip()
    raise AssertionError('run has no keyword line')


def _ext_params(job):
    match = re.search(r'^\s*Ext_Params\s+"([^"]*)"', job, flags=re.MULTILINE)
    assert match is not None, 'the MLIP run has no Ext_Params line'
    return match.group(1)


def _geom_body(job):
    match = re.search(r'^%geom\s*$([\s\S]*?)^end\s*$', job, flags=re.MULTILINE)
    return match.group(1) if match else ''


def test_the_two_inputs_are_named_after_the_job():
    inputs = _build(OPT_INPUT)
    assert inputs.mlip_name == f'{BASE}_mlip.inp'
    assert inputs.dft_name == f'{BASE}.inp'
    assert inputs.geometry_file == f'{BASE}_mlip.xyz'


def test_no_input_mentions_new_job_any_more():
    # ORCA carries %method ProgExt across $new_job into the second job.
    for text in (_build(OPT_INPUT), _build(OPTTS_INPUT), _build(INLINE_INPUT)):
        assert '$new_job' not in text.mlip_text
        assert '$new_job' not in text.dft_text
        assert '$new_job' not in mlip_preopt.preview_text(text)


def test_the_dft_input_is_a_plain_dft_run():
    """The defect the real runs found: the DFT job reported the MLIP energy.

    A ProgExt or ExtOpt anywhere in this text is what makes ORCA hand the
    job to orca-mlips, and an Ext_Params naming orca-mlips is the same
    mistake written differently.
    """
    mlip, dft = _jobs(OPT_INPUT)
    assert 'ProgExt' in mlip          # it belongs to the first run only
    for leaked in ('ProgExt', 'Ext_Params', 'ExtOpt', 'orca-mlips', '%method'):
        assert leaked not in dft, leaked


def test_opt_runs_aimnet2_plus_xtb_then_the_user_job():
    inputs = _build(OPT_INPUT)
    mlip, dft = inputs.mlip_text, inputs.dft_text

    keyword_line = _keyword_line(mlip)
    # Exactly the spec's line, not merely a line that contains these words.
    # `startswith('! Opt ')` plus a membership test once let
    # `! Opt ExtOpt PBE0 def2-SVP Opt CPCM(dichloromethane)` through: the run
    # type twice over, and a DFT functional/basis and a CPCM keyword on the
    # ExtOpt job, which takes its gradient from ProgExt and its solvent from
    # Ext_Params.
    assert keyword_line == '! Opt ExtOpt'
    assert 'PBE0' not in mlip and 'def2-SVP' not in mlip
    assert 'CPCM' not in mlip
    # Resources stay blocks, as the user wrote them: the keyword line carries
    # no core count, and each run keeps its own %pal/%maxcore.
    assert 'nprocs' not in keyword_line and 'maxcore' not in keyword_line.lower()
    assert '%pal' in mlip and 'nprocs 4' in mlip
    assert '%maxcore 2000' in mlip

    assert 'ProgExt "' + PROGEXT + '"' in mlip
    params = _ext_params(mlip)
    assert '--solvent ch2cl2' in params
    assert '--solvent-model alpb' in params
    assert f'--xtb-cmd {XTB}' in params
    assert '--device cpu' in params
    # An Opt has no Hessian to dump, so it must not name one either.
    assert '--dump-hessian' not in params

    # The MLIP run keeps the user's own starting structure.
    assert '* xyzfile 0 1 start.xyz' in mlip

    # The user's job is the user's, reading what the MLIP produced.
    assert _keyword_line(dft) == '! PBE0 def2-SVP Opt CPCM(dichloromethane)'
    assert f'* xyzfile 0 1 {inputs.geometry_file}' in dft
    assert 'start.xyz' not in dft


def test_both_inputs_carry_the_users_pal_and_maxcore_as_blocks():
    mlip, dft = _jobs(OPT_INPUT)
    for job in (mlip, dft):
        assert 'nprocs 4' in job
        assert '%maxcore 2000' in job
    # One %pal per input: two in one would be one silently thrown away.
    assert len(re.findall(r'^%pal', dft, flags=re.MULTILINE)) == 1


def test_a_one_line_maxcore_pe_block_is_read_rather_than_dropped():
    # The builder writes %maxcore with no end line; reading only block/end
    # pairs would silently give the job no memory at all.
    text = '! PBE0 Opt\n%maxcore 2000\n* xyzfile 0 1 start.xyz\n'
    mlip, dft = _jobs(_build(text))
    assert '%maxcore 2000' in mlip
    assert '%maxcore 2000' in dft


def test_a_pal_written_as_a_one_line_block_is_carried_to_both_inputs():
    text = '! PBE0 Opt\n%pal nprocs 8 end\n* xyzfile 0 1 start.xyz\n'
    mlip, dft = _jobs(_build(text))
    assert 'nprocs 8' in mlip
    assert 'nprocs 8' in dft


@pytest.mark.parametrize('text', [OPT_INPUT, OPTTS_INPUT])
def test_each_input_has_exactly_one_pal_and_one_maxcore(text):
    # A one-line %maxcore 2000 (and %pal nprocs 4 end) used to be copied
    # with the user's other blocks as well as written as a resource, so
    # each job carried it twice.
    for job in _jobs(_build(text)):
        assert len(re.findall(r'^%pal\b', job, flags=re.MULTILINE)) == 1
        assert len(re.findall(r'^%maxcore\b', job, flags=re.MULTILINE)) == 1


def test_a_full_dft_keyword_line_leaves_the_mlip_input_only_its_run_type():
    # Everything the user names here belongs to the DFT run only: the MLIP
    # takes its energy from ProgExt and its solvent from Ext_Params, and a
    # CPCM/SMD keyword on the ExtOpt job would put ORCA's continuum on top of
    # xTB's ALPB -- two solvation models, neither of them the one requested.
    text = (
        '! PBE0 OPT def2-SVP D4 RIJCOSX def2/J CPCM(dichloromethane)\n'
        '* xyzfile 0 1 start.xyz\n'
    )
    mlip, dft = _jobs(_build(text))

    assert _keyword_line(mlip) == '! Opt ExtOpt'
    for leaked in ('PBE0', 'def2-SVP', 'D4', 'RIJCOSX', 'def2/J', 'CPCM'):
        assert leaked not in mlip
    # ... while the user's own run keeps every one of them.
    for kept in ('PBE0', 'OPT', 'def2-SVP', 'D4', 'RIJCOSX', 'CPCM'):
        assert kept in _keyword_line(dft)


def test_an_opt_strength_keyword_does_not_reach_the_mlip_input():
    # TightOpt/LooseOpt/VeryTightOpt are convergence settings of a DFT
    # optimisation; ExtOpt's run type is Opt, and the MLIP has no such knob
    # (orca-mlips OPTIONS.md: --device/--solvent/--precision/--dump-hessian
    # only).  So the MLIP runs plain Opt whatever convergence the user asked.
    for strength in ('TightOpt', 'LooseOpt', 'VeryTightOpt'):
        text = f'! PBE0 {strength}\n* xyzfile 0 1 start.xyz\n'
        mlip, dft = _jobs(_build(text))
        assert _keyword_line(mlip) == '! Opt ExtOpt'
        assert strength in _keyword_line(dft)


def test_no_base_is_set_because_each_run_takes_its_own_name():
    # ORCA writes <input base>.xyz at the end of an Opt, so naming the MLIP
    # input <base>_mlip.inp is what makes it write <base>_mlip.xyz.  A %base
    # would break that by pointing both runs at one file.
    mlip, dft = _jobs(_build(OPT_INPUT))
    assert '%base' not in mlip and '%base' not in dft
    assert '$base' not in mlip and '$base' not in dft


def test_optts_names_its_hessians_under_names_of_its_own():
    """Two Hessians, two names, neither of them ORCA's own <mlip base>.hess.

    The start one is what the MLIP job's ``inhess read`` asks for and the
    dump one is what the DFT job asks for.  They are different files because
    they describe different geometries: the input's, and the one the MLIP
    optimisation ended on -- and one overwriting the other would hand the DFT
    saddle search a second derivative of a structure it is not sitting on.
    """
    inputs = _build(OPTTS_INPUT)
    assert inputs.hessian_file == f'{BASE}_mlip_dump.hess'
    assert inputs.init_hessian_file == f'{BASE}_mlip_init.hess'
    assert inputs.hessian_file != inputs.init_hessian_file
    assert inputs.hessian_file != f'{BASE}_mlip.hess'
    assert inputs.init_hessian_file != f'{BASE}_mlip.hess'
    # Neither is passed to the plugin as an argument any more: the Hessian is
    # made by delfin.mlp_tools.mlip_hessian, not on every optimiser step.
    params = _ext_params(inputs.mlip_text)
    assert '--dump-hessian' not in params
    assert inputs.init_hessian_file in _geom_body(inputs.mlip_text)


def test_optts_mlip_reads_a_hessian_and_never_asks_orca_for_one():
    """Calc_Hess true died in orca_propint (SHARK) on the real run.

    And its numerical form, ``NumHess true``, is what killed 9409533: 3N
    displacement gradients, and under ``%pal nprocs`` each one started its own
    model server on the same socket.  So the MLIP job is GIVEN the Hessian
    (``inhess read``) instead of being asked for one, and the frequency still
    belongs to the DFT run.
    """
    mlip, _ = _jobs(OPTTS_INPUT)
    keyword_line = _keyword_line(mlip)
    assert keyword_line == '! OptTS ExtOpt'
    assert 'Freq' not in keyword_line

    body = _geom_body(mlip)
    settings = [
        line.strip().split()[0].lower().replace('=', '')
        for line in body.split('\n') if line.strip()
    ]
    assert 'calc_hess' not in settings
    assert 'numhess' not in settings
    assert settings[0] == 'inhess'
    assert f'InHessName "{BASE}_mlip_init.hess"' in body
    # One %geom in the MLIP input: two would be one silently dropped.
    assert len(re.findall(r'^%geom', mlip, flags=re.MULTILINE)) == 1


def test_optts_dft_reads_the_dumped_hessian_instead_of_making_one():
    dft = _build(OPTTS_INPUT).dft_text
    body = _geom_body(dft)
    assert 'inhess read' in body.lower()
    assert f'InHessName "{BASE}_mlip_dump.hess"' in body
    # Calc_Hess must be gone, but Recalc_Hess must STAY -- so this has to ask
    # about the setting itself, not about a substring: 'calc_hess' also occurs
    # inside 'recalc_hess', and a bare membership test failed on exactly that.
    settings = [
        line.strip().split()[0].lower().replace('=', '')
        for line in body.split('\n') if line.strip()
    ]
    assert 'calc_hess' not in settings
    assert 'recalc_hess' in settings
    assert 'Recalc_Hess 5' in body
    # NumHess belongs to the MLIP job that made the Hessian, not to this one.
    assert 'numhess' not in settings


def test_optts_without_a_geom_block_gets_one_carrying_the_hessian():
    dft = _build('! PBE0 def2-SVP OptTS\n* xyzfile 0 1 start.xyz\n').dft_text
    body = _geom_body(dft)
    assert 'inhess read' in body.lower()
    assert f'InHessName "{BASE}_mlip_dump.hess"' in body


def test_an_opt_has_no_hessian_file_at_all():
    inputs = _build(OPT_INPUT)
    assert inputs.hessian_file is None
    assert inputs.init_hessian_file is None
    assert '--dump-hessian' not in _ext_params(inputs.mlip_text)
    assert 'inhess' not in inputs.dft_text.lower()
    assert 'inhess' not in inputs.mlip_text.lower()


def test_optts_wins_over_opt_when_both_are_on_the_line():
    parsed = mlip_preopt.read_final_input(
        '! PBE0 TightOpt OptTS Freq\n* xyzfile 0 1 start.xyz\n')
    assert parsed.kind == 'optts'


def test_a_frequency_beside_the_opt_still_counts_as_a_geometry_step():
    for line in ('! PBE0 Opt Freq', '! PBE0 NumFreq TightOpt', '! Opt Copt'):
        assert mlip_preopt.read_final_input(line + '\n* xyzfile 0 1 s.xyz\n').kind == 'opt'


def test_charge_and_multiplicity_are_the_user_jobs_own_and_appear_twice():
    inputs = _build(INLINE_INPUT)
    mlip, dft = inputs.mlip_text, inputs.dft_text
    assert dft.count(f'* xyzfile -1 2 {BASE}_mlip.xyz') == 1
    # The MLIP run keeps the inline block, with the same -1 2 header.
    assert '* xyz -1 2' in mlip
    assert 'O  0.000000  0.000000  0.000000' in mlip
    assert mlip.rstrip().endswith('*')


def test_the_users_own_block_is_not_written_twice_in_the_dft_input():
    """Found while building this: the tail is what keeps it to one block.

    Replacing the coordinate block must replace it, not add a second one --
    an input with two ``* xyzfile`` lines is one ORCA refuses, or worse,
    reads the wrong one of.
    """
    for text in (OPT_INPUT, INLINE_INPUT):
        dft = _build(text).dft_text
        assert dft.count('*') == 1, dft
        assert 'start.xyz' not in dft
        assert dft.count(BASE + '_mlip.xyz') == 1


def test_what_the_user_wrote_after_the_coordinates_is_kept():
    text = OPT_INPUT + '%eprnmr\n  Nuclei = all C\nend\n'
    dft = _build(text).dft_text
    assert '%eprnmr' in dft
    assert 'Nuclei = all C' in dft
    # ... and the MLIP run does not get it: it is a property of the DFT job.
    assert '%eprnmr' not in _build(text).mlip_text


def test_the_preview_names_both_runs_in_the_order_they_run():
    inputs = _build(OPT_INPUT)
    preview = mlip_preopt.preview_text(inputs)
    first = preview.index(inputs.mlip_name)
    second = preview.index(inputs.dft_name)
    assert first < second
    assert 'runs first' in preview
    # The whole of both texts, so the box shows what will be written.
    assert '! Opt ExtOpt' in preview
    assert '! PBE0 def2-SVP Opt CPCM(dichloromethane)' in preview
    # ORCA ignores a '#' line, so a copied box is still two valid inputs.
    assert all('#' in line for line in preview.split('\n')[:1])
    assert sanitize_orca_input(preview) != ''


@pytest.mark.parametrize('line', [
    '! PBE0 def2-TZVP SP',
    '! PBE0 def2-TZVP Freq',
    '! PBE0 def2-SVP TDDFT iroot 1',
    '! PBE0 NEB-TS',
    '! PBE0 GOAT',
    '! PBE0 IRC',
])
def test_no_geometry_step_is_refused_without_a_job(line):
    text = line + '\n* xyzfile 0 1 start.xyz\n'
    parsed = mlip_preopt.read_final_input(text)
    assert parsed.kind is None
    verdict = mlip_preopt.check(parsed, ['C', 'H'])
    assert verdict.allowed is False
    assert verdict.reasons
    with pytest.raises(ValueError):
        _build(text)


def test_an_element_the_model_never_saw_is_refused_and_names_the_issue():
    text = '! PBE0 def2-SVP Opt\n* xyz 2 1\nCu 0.0 0.0 0.0\n*\n'
    verdict = mlip_preopt.check(mlip_preopt.read_final_input(text), ['Cu'])
    assert verdict.allowed is False
    joined = ' '.join(verdict.reasons)
    assert 'Cu' in joined
    assert 'https://github.com/ComPlat/DELFIN/issues/1143' in joined
    with pytest.raises(ValueError, match='1143'):
        _build(text)


def test_every_element_aimnet2_covers_passes_the_coverage_check():
    covered = registry.get_backend('aimnet2').elements
    text = ('! PBE0 def2-SVP Opt\n* xyz 0 1\n'
            + '\n'.join(f'{element} 0.0 0.0 0.0' for element in covered)
            + '\n*\n')
    verdict = mlip_preopt.check(mlip_preopt.read_final_input(text), covered)
    assert verdict.allowed is True, verdict.reasons


def test_an_open_shell_is_allowed_with_a_warning():
    parsed = mlip_preopt.read_final_input('! PBE0 Opt\n* xyzfile 0 3 s.xyz\n')
    verdict = mlip_preopt.check(parsed, ['C'])
    assert verdict.allowed is True
    assert any('open shell' in warning for warning in verdict.warnings)


def test_orca_solvent_names_map_onto_the_xtb_alpb_names():
    assert mlip_preopt.xtb_solvent('dichloromethane') == 'ch2cl2'
    assert mlip_preopt.xtb_solvent('DCM') == 'ch2cl2'
    assert mlip_preopt.xtb_solvent('CH2Cl2') == 'ch2cl2'
    assert mlip_preopt.xtb_solvent('water') == 'water'
    assert mlip_preopt.xtb_solvent('tetrahydrofuran') == 'thf'
    assert mlip_preopt.xtb_solvent('diethylether') == 'ether'
    # Not a name xtb's ALPB table holds.
    assert mlip_preopt.xtb_solvent('benzonitrile') is None
    assert mlip_preopt.xtb_solvent('') is None
    assert mlip_preopt.xtb_solvent(None) is None


def test_smd_water_in_a_cpcm_block_is_read_as_water():
    text = """! PBE0 def2-SVP Opt
%cpcm
  smd true
  SMDsolvent "water"
end
* xyzfile 0 1 start.xyz
"""
    parsed = mlip_preopt.read_final_input(text)
    assert parsed.solvation == 'SMD'
    assert parsed.orca_solvent == 'water'
    assert '--solvent water' in _ext_params(_build(text).mlip_text)


def test_an_unknown_orca_solvent_warns_and_the_mlip_part_runs_without_one():
    text = '! PBE0 def2-SVP Opt CPCM(benzonitrile)\n* xyzfile 0 1 start.xyz\n'
    verdict = mlip_preopt.check(mlip_preopt.read_final_input(text), ['C'])
    assert verdict.allowed is True
    assert any('no xtb ALPB equivalent' in warning for warning in verdict.warnings)

    params = _ext_params(_build(text).mlip_text)
    assert '--solvent' not in params
    # '--solvent none' is not a substitute: the point is that no solvent runs.
    assert 'none' not in params
    assert '--xtb-cmd' not in params
    assert '--device cpu' in params


def test_constraints_are_copied_into_the_mlip_geom_and_kept_in_the_dft_one():
    text = """! PBE0 def2-SVP Opt
%geom
  Constraints
    {B 0 1 1.5 C}
  end
end
* xyzfile 0 1 start.xyz
"""
    inputs = _build(text)
    mlip, dft = inputs.mlip_text, inputs.dft_text
    # One %geom in each, and the constraint in both: the first run must not
    # optimise away what the second is meant to hold.
    assert len(re.findall(r'^%geom', mlip, flags=re.MULTILINE)) == 1
    assert len(re.findall(r'^%geom', dft, flags=re.MULTILINE)) == 1
    assert '{B 0 1 1.5 C}' in _geom_body(mlip)
    assert '{B 0 1 1.5 C}' in _geom_body(dft)


def test_the_final_input_reads_keywords_coords_and_solvation():
    parsed = mlip_preopt.read_final_input(OPT_INPUT)
    assert parsed.kind == 'opt'
    assert parsed.charge == 0 and parsed.mult == 1
    assert parsed.coord_file == 'start.xyz'
    assert parsed.inline_coords is None
    assert parsed.solvation == 'CPCM'
    assert parsed.orca_solvent == 'dichloromethane'
    assert 'PBE0' in parsed.keywords and 'Opt' in parsed.keywords


def test_inline_coordinates_are_captured_whole():
    parsed = mlip_preopt.read_final_input(INLINE_INPUT)
    assert parsed.coord_file is None
    assert parsed.inline_coords.startswith('* xyz -1 2')
    assert parsed.inline_coords.rstrip().endswith('*')
    assert parsed.charge == -1 and parsed.mult == 2


def test_provenance_records_what_ran_and_what_the_geometry_is_worth():
    parsed = mlip_preopt.read_final_input(OPT_INPUT)
    record = mlip_preopt.provenance(
        parsed, backend='aimnet2', model_version='1.0.0',
        progext=PROGEXT, xtb_cmd=XTB, device='cpu', delfin_commit='22fba4094',
    )
    for key in ('model', 'version', 'device', 'solvent_model', 'xtb_solvent',
                'orca_solvation', 'progext', 'xtb_cmd', 'kind', 'delfin_commit',
                'note'):
        assert key in record, key
    assert record['model'] == 'aimnet2'
    assert record['version'] == '1.0.0'
    assert record['device'] == 'cpu'
    assert record['solvent_model'] == 'ALPB (xTB)'
    assert record['xtb_solvent'] == 'ch2cl2'
    assert record['orca_solvation'] == 'CPCM(dichloromethane)'
    assert record['kind'] == 'opt'
    assert record['delfin_commit'] == '22fba4094'
    assert 'starting point' in record['note']
    # The MLIP's own energy is not a number this feature reports anywhere.
    assert 'dG' not in record['note']
    assert set(record) & {'energy', 'dG', 'gibbs', 'mlip_energy'} == set()


def test_a_gas_phase_input_records_no_solvent_model():
    parsed = mlip_preopt.read_final_input(
        '! PBE0 def2-SVP Opt\n* xyzfile 0 1 start.xyz\n')
    record = mlip_preopt.provenance(
        parsed, backend='aimnet2', model_version='1.0.0',
        progext=PROGEXT, xtb_cmd=XTB, device='cuda', delfin_commit=None,
    )
    assert record['solvent_model'] == 'none'
    assert record['xtb_solvent'] is None
    assert record['orca_solvation'] is None
    assert record['device'] == 'cuda'


def test_the_module_hard_codes_no_path():
    source = Path(mlip_preopt.__file__).read_text()
    assert '/pfs/' not in source
    assert not re.search(r'/home/', source)
    assert not re.search(r'["\']/opt/', source)
    assert not re.search(r'["\']/usr/', source)
    assert 'orca-mlips-aimnet2' not in source


def test_the_module_writes_no_new_job():
    """The whole point of the change: two runs, so no compound input.

    Checked on the AST rather than the text: the prose here explains at
    length *why* ``$new_job`` was abandoned, and naming it in a docstring is
    not writing it.  What must not exist is a string the module could emit --
    so docstrings are excluded, and every other string literal is checked.
    """
    tree = ast.parse(Path(mlip_preopt.__file__).read_text())
    # A docstring is an ast.Constant too; ast.walk cannot tell them apart, so
    # collect them first and leave them out.  (Comments are not AST nodes at
    # all, which is why the `# $new_job` comment needs no handling here.)
    docstrings = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef,
                             ast.AsyncFunctionDef)):
            body = getattr(node, 'body', None)
            if not body or not isinstance(body[0], ast.Expr):
                continue
            value = body[0].value
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                docstrings.add(id(value))
    emitted = [
        node.value for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
        and id(node) not in docstrings
    ]
    assert not [text for text in emitted if '$new_job' in text], emitted


def test_the_dispatch_table_names_the_kinds_it_covers():
    assert mlip_preopt.GEOMETRY_KINDS['opt'] == ('Opt',)
    # No Freq on the saddle row: the frequency is the DFT run's.
    assert mlip_preopt.GEOMETRY_KINDS['optts'] == ('OptTS',)
    assert set(mlip_preopt.GEOMETRY_KINDS) == {'opt', 'optts'}


DCE_INPUT = '! PBE0 def2-SVP Opt CPCM(DCE)\n* xyzfile 0 1 start.xyz\n'


@pytest.mark.parametrize('missing', [None, '', 'None'])
def test_without_xtb_the_mlip_runs_in_the_gas_phase_instead_of_refusing(missing):
    """No xtb is not a reason to refuse: the MLIP half runs without solvent."""
    inputs = _build(OPT_INPUT, xtb_cmd=missing)
    params = _ext_params(inputs.mlip_text)
    assert '--solvent' not in params
    assert '--xtb-cmd' not in params
    # The DFT job keeps the user's solvent.
    assert 'CPCM(dichloromethane)' in inputs.dft_text


def test_a_missing_xtb_is_said_with_the_solvent_and_where_to_install_it():
    parsed = mlip_preopt.read_final_input(OPT_INPUT)
    verdict = mlip_preopt.check(parsed, ['C'], xtb_cmd=None, xtb_known=True)
    assert verdict.allowed is True
    said = ' '.join(verdict.warnings)
    assert 'xtb not found' in said
    assert 'dichloromethane' in said and 'CH2Cl2' in said
    assert 'GAS PHASE' in said
    assert 'Settings \u2192 qm_tools \u2192 install xtb' in said


def test_with_xtb_found_there_is_no_xtb_warning():
    parsed = mlip_preopt.read_final_input(OPT_INPUT)
    verdict = mlip_preopt.check(parsed, ['C'], xtb_cmd=XTB, xtb_known=True)
    assert not [w for w in verdict.warnings if 'xtb not found' in w]


def test_provenance_records_the_gas_phase_run_when_xtb_is_missing():
    record = mlip_preopt.provenance(
        mlip_preopt.read_final_input(OPT_INPUT), backend='aimnet2',
        model_version='1.0.0', progext=PROGEXT, xtb_cmd=None, device='cpu',
        delfin_commit=None,
    )
    assert record['solvent_model'] == 'none'
    assert record['xtb_solvent'] is None
    assert record['xtb_found'] is False
    assert record['xtb_solvent_wanted'] == 'ch2cl2'
    assert any('GAS PHASE' in w for w in record['warnings'])
    assert 'gas phase' in record['note']


@pytest.mark.parametrize('name', ['DCE', 'dichloroethane', '1,2-dichloroethane'])
def test_dce_run_as_ch2cl2_is_reported_as_a_stand_in(name):
    text = f'! PBE0 def2-SVP Opt CPCM({name})\n* xyzfile 0 1 start.xyz\n'
    parsed = mlip_preopt.read_final_input(text)
    verdict = mlip_preopt.check(parsed, ['C'], xtb_cmd=XTB, xtb_known=True)
    said = ' '.join(verdict.warnings)
    assert f'ALPB has no {name}' in said
    assert 'CH2Cl2 as an approximation' in said
    assert '--solvent ch2cl2' in _ext_params(_build(text).mlip_text)
    record = mlip_preopt.provenance(
        parsed, backend='aimnet2', model_version=None, progext=PROGEXT,
        xtb_cmd=XTB, device='cpu', delfin_commit=None,
    )
    assert 'CH2Cl2 as an approximation' in record['solvent_stand_in']
    assert record['solvent_stand_in'] in record['warnings']


@pytest.mark.parametrize('name', ['DCM', 'dichloromethane', 'CH2Cl2',
                                  'chloroform', 'tetrahydrofuran', 'water'])
def test_a_mere_spelling_of_an_alpb_liquid_is_no_stand_in(name):
    text = f'! PBE0 def2-SVP Opt CPCM({name})\n* xyzfile 0 1 start.xyz\n'
    parsed = mlip_preopt.read_final_input(text)
    verdict = mlip_preopt.check(parsed, ['C'], xtb_cmd=XTB, xtb_known=True)
    assert not [w for w in verdict.warnings if 'approximation' in w]
    assert mlip_preopt.alpb_stand_in(name) is None

