from pathlib import Path


def test_proteinmpnn_is_an_executable_design_block():
    from delfin.tools import list_steps
    adapter = list_steps().get('proteinmpnn_design')
    assert adapter is not None, 'ProteinMPNN has no executable design adapter'
    assert 'sequence_set' in adapter.produces

import json
import subprocess
from types import SimpleNamespace

import pytest

from delfin.tools import list_steps, run_step
def file_hash(path):
    from delfin.tools.bio.artifacts import file_hash as hash_file
    return hash_file(path)


def validate_artifact(path, kind):
    from delfin.tools.bio.artifacts import validate_artifact as validate
    return validate(path, kind)


def _pdb(path, *, missing=False, gap=False, altloc=False):
    rows = []
    for chain in ('A', 'B'):
        for number, name in enumerate(('MET', 'GLU'), 1):
            for atom in ('N', 'CA', 'C', 'O'):
                if missing and atom == 'O':
                    continue
                serial = len(rows) + 1
                residue = number + (1 if gap and number == 2 else 0)
                loc = 'A' if altloc else ' '
                rows.append(f'ATOM  {serial:5d} {atom:^4s}{loc}{name} {chain}{residue:4d}    '
                            f'{float(serial):8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{0.:6.2f}          {atom[0]:>2s}')
    path.write_text('\n'.join(rows + ['END']) + '\n')


@pytest.fixture
def design(tmp_path, monkeypatch):
    list_steps()
    from delfin.tools.bio import design as support
    import delfin.tools.adapters.bio_proteinmpnn as adapter
    root = tmp_path / 'assets'
    root.mkdir()
    code_files = []
    for name in support.SOURCE_HASHES:
        path = root / name
        path.write_text('# synthetic source identity; never executed\n')
        code_files.append({'path': name, 'sha256': file_hash(path)})
    pinned = {row['path']: row['sha256'] for row in code_files}
    monkeypatch.setattr(support, 'SOURCE_HASHES', pinned)
    monkeypatch.setattr(adapter, 'SOURCE_HASHES', pinned)
    code = root / 'code.json'
    code.write_text(json.dumps(dict(schema_version=1, engine='proteinmpnn_code', files=code_files)))
    weights = root / 'vanilla_model_weights/v_48_020.pt'
    weights.parent.mkdir()
    weights.write_bytes(b'synthetic checkpoint; never deserialized')
    assets = root / 'assets.json'
    assets.write_text(json.dumps(dict(schema_version=1, engine='proteinmpnn', files=[
        dict(path='vanilla_model_weights/v_48_020.pt', sha256=file_hash(weights))])))
    pdb = tmp_path / 'input.pdb'
    _pdb(pdb)
    params = dict(backbone_file=pdb, source_manifest=code, assets_file=assets, torch_version='fixture',
                  numpy_version='fixture', device='cpu', designed_chains=['A'], fixed_positions={'A': [1]},
                  seed=7, num_sequences=2, batch_size=1, temperature=0.1)
    state = SimpleNamespace(params=params, mode='success', calls=[], adapter=adapter, weights=weights)
    def worker(script, options, versions, **kwargs):
        compile(script, 'proteinmpnn-worker', 'exec')
        assert versions == {'torch': 'fixture', 'numpy': 'fixture'}
        assert options['native_designed_chains'] == ['A']
        assert options['residue_count'] == 4
        root = kwargs['work_dir']
        fixed = json.loads((root / 'fixed_positions.json').read_text())
        assert fixed == {'backbone': {'A': [1], 'B': []}}
        state.calls.append(options)
        if state.mode == 'timeout':
            raise subprocess.TimeoutExpired('fixture', 1)
        if state.mode == 'failed':
            raise RuntimeError('synthetic inference failure')
        directory = root / 'native/seqs'
        directory.mkdir(parents=True)
        native = ">backbone, score=1.2, global_score=1.3, fixed_chains=['B'], designed_chains=['A'], model_name=v_48_020, git_hash=unknown, seed=7\nME\n"
        sequences = [('MD', '0.0000'), ('ME', '1.0000')]
        if state.mode == 'fixed': sequences[0] = ('AD', '0.0000')
        if state.mode == 'length': sequences[0] = ('MDD', '0.0000')
        if state.mode == 'alphabet': sequences[0] = ('MX', '0.0000')
        if state.mode == 'recovery': sequences[0] = ('MD', '1.0000')
        if state.mode == 'count': sequences.pop()
        for index, (seq, recovery) in enumerate(sequences, 1):
            native += f'>T=0.1, sample={index}, score=0.7, global_score=0.8, seq_recovery={recovery}\n{seq}\n'
        if state.mode == 'seed': native = native.replace('seed=7', 'seed=0')
        if state.mode == 'chain': native = native.replace("designed_chains=['A']", "designed_chains=['B']")
        if state.mode == 'native': native = native.replace('\nME\n', '\nMA\n', 1)
        if state.mode == 'score': native = native.replace('score=0.7', 'score=nan')
        if state.mode == 'sample': native = native.replace('sample=2', 'sample=1')
        if state.mode == 'temperature': native = native.replace('T=0.1', 'T=0.2')
        if state.mode != 'missing': (directory / 'backbone.fa').write_text(native)
        (root / 'device.json').write_text(json.dumps(dict(requested=options['device'],
            actual='cuda:0' if state.mode == 'device' else 'cpu', cores=options['cores'])))
        return {'distributions': versions}
    monkeypatch.setattr(adapter, 'run_worker', worker)
    monkeypatch.setattr(adapter, 'probe_distribution', lambda *a, **k: {'distribution': a[0], 'version': k['expected_version']})
    return state


@pytest.mark.parametrize('mode', ['success', 'fixed', 'length', 'alphabet', 'recovery', 'count', 'seed', 'chain',
                                 'native', 'score', 'sample', 'temperature', 'device', 'missing', 'timeout', 'failed'])
def test_design_results_are_checked_at_run_step(design, tmp_path, mode):
    design.mode = mode
    result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    assert result.ok == (mode == 'success'), result.error
    if result.ok:
        validate_artifact(result.artifacts['sequence_set'], 'sequence_set')
        value = json.loads(result.artifacts['sequence_set'].read_text())
        assert value['designs'][0]['chains'] == {'A': 'MD', 'B': 'ME'}
        assert value['scientific_validation'] == 'not_performed'
        assert value['chains'][0]['residues'][0]['residue'] == 1
        assert 'negative log probability' in value['score_interpretation']


@pytest.mark.parametrize('change', ['source', 'weights', 'missing', 'gap', 'altloc', 'seed', 'batch', 'fixed', 'chain', 'occupancy'])
def test_invalid_design_inputs_stop_before_process(design, tmp_path, change):
    if change == 'source':
        source = design.params['source_manifest'].parent / 'protein_mpnn_run.py'
        source.write_text('different code')
        # Even a self-consistent caller-supplied manifest cannot replace pinned code.
        manifest = json.loads(design.params['source_manifest'].read_text())
        manifest['files'][0]['sha256'] = file_hash(source)
        design.params['source_manifest'].write_text(json.dumps(manifest))
    if change == 'weights': design.weights.write_text('changed')
    if change in ('missing', 'gap', 'altloc'): _pdb(design.params['backbone_file'], **{change: True})
    if change == 'occupancy':
        pdb = design.params['backbone_file']
        pdb.write_text(pdb.read_text().replace('  1.00', '  0.00'))
    if change == 'seed': design.params['seed'] = 0
    if change == 'batch': design.params['batch_size'] = 3
    if change == 'fixed': design.params['fixed_positions'] = {'A': [3]}
    if change == 'chain':
        design.params['designed_chains'] = ['C']
        design.params['fixed_positions'] = {}
    if change in ('seed', 'batch'):
        with pytest.raises(ValueError):
            run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    else:
        result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
        assert not result.ok
    assert not design.calls


@pytest.mark.parametrize('engine', ['alphafold2', 'alphafold_multimer', 'alphafold3', 'colabfold', 'esmfold', 'boltz2', 'chai1'])
def test_design_is_consumed_by_native_prediction_export(design, tmp_path, engine):
    result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    assert result.ok, result.error
    exported = run_step('bio_design_' + engine + '_input', sequences_file=result.artifacts['sequence_set'], sample_id=1,
                        chains=['A'], seeds=[9], msa_policy='engine_pipeline' if engine in ('alphafold2', 'alphafold_multimer') else 'single_sequence',
                        work_dir=tmp_path / 'export')
    assert exported.ok, exported.error
    assert 'MD' in exported.artifacts['prediction_input'].read_text()
    assert exported.data['sample_id'] == 1 and exported.data['request']['seeds'] == [9]
    assert exported.data['chain_mapping'] == {'A': 'A'}
    assert not exported.data['execution_performed']


def test_the_design_dag_exports_and_resumes_with_verified_assets(design, tmp_path):
    from delfin.tools.bio.execution import execute_plan
    settings = {k: str(v) if isinstance(v, Path) else v for k, v in design.params.items() if k != 'backbone_file'}
    plan = dict(schema_version=1, inputs={'backbone': {'type': 'macromolecule', 'path': str(design.params['backbone_file'])}}, nodes=[
        dict(id='design', backend='proteinmpnn', inputs={'backbone': 'inputs.backbone'}, settings=settings),
        dict(id='fold_input', backend='design_to_esmfold', inputs={'sequences': 'design.sequences'},
             settings=dict(sample_id=1, chains=['A'], seeds=[9], msa_policy='single_sequence'))])
    result = execute_plan(plan, tmp_path / 'dag')
    assert result['status'] == 'success', result
    assert len(design.calls) == 1
    assert execute_plan(plan, tmp_path / 'dag', resume=True)['status'] == 'success'
    assert len(design.calls) == 1
    raw = tmp_path / 'dag/design_1/native/seqs/backbone.fa'
    raw.write_text(raw.read_text().replace('MD', 'MA'))
    with pytest.raises(ValueError, match='changed'):
        execute_plan(plan, tmp_path / 'dag', resume=True)


@pytest.mark.parametrize('format', ['cif', 'insertion'])
def test_original_chain_and_residue_labels_survive_normalization(design, tmp_path, format):
    if format == 'cif':
        from delfin.tools.bio.structures import select_structure
        target = tmp_path / 'input.cif'
        select_structure(design.params['backbone_file'], target)
        target.write_text(target.read_text().replace(' A ', ' long_chain '))
        design.params.update(backbone_file=target, designed_chains=['long_chain'], fixed_positions={'long_chain': [1]})
    else:
        target = design.params['backbone_file']
        rows = target.read_text().splitlines()
        rows = [line[:22] + '   1A' + line[27:] if line.startswith('ATOM') and line[21]=='A' and line[22:26].strip()=='2' else line for line in rows]
        target.write_text('\n'.join(rows)+'\n')
    result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    assert result.ok, result.error
    value = json.loads(result.artifacts['sequence_set'].read_text())
    if format == 'cif':
        assert value['chains'][0]['id'] == 'long_chain'
        assert value['designs'][0]['chains']['long_chain'] == 'MD'
    else:
        assert value['chains'][0]['residues'][1]['residue'] == 1
        assert value['chains'][0]['residues'][1]['insertion_code'] == 'A'


@pytest.mark.parametrize('damage', ['native', 'mapping', 'design', 'escape'])
def test_prediction_export_refuses_changed_design_artifacts(design, tmp_path, damage):
    result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    bundle = result.artifacts['sequence_set']
    value = json.loads(bundle.read_text())
    if damage == 'native':
        path = bundle.parent / value['files']['native_sequences']['path']
        path.write_text(path.read_text().replace('MD', 'MA'))
    if damage == 'mapping': value['chains'][0]['residues'][0]['residue'] = 999
    if damage == 'design': value['designs'][0]['chains']['A'] = 'MA'
    if damage == 'escape': value['files']['source']['path'] = '../../escape.pdb'
    bundle.write_text(json.dumps(value))
    exported = run_step('bio_design_esmfold_input', sequences_file=bundle, sample_id=1, chains=['A'], seeds=[9],
                        msa_policy='single_sequence', work_dir=tmp_path / 'export')
    assert not exported.ok
    assert not (tmp_path / 'export/input.fasta').exists()


@pytest.mark.parametrize('device,visible,available,expected,error', [
    ('cpu', '3,5', True, '', None), ('cuda:1', '3,5', True, '5', None),
    ('cuda:0', 'GPU-fixture', True, 'GPU-fixture', None), ('cuda:0', '', True, None, 'allocation'),
    ('cuda:2', '3,5', True, None, 'allocation'), ('cuda:0', '3', False, None, 'fallback'),
    ('cuda:1', '-1,3', True, None, 'allocation'), ('cuda:1', '3,,5', True, None, 'allocation'),
    ('cpu', '3,5', True, None, 'weights changed'), ('cpu', '3,5', True, None, 'source changed')])
def test_worker_honors_device_allocation_and_native_arguments(design, tmp_path, monkeypatch, device, visible, available, expected, error):
    import os
    import runpy
    import sys
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', visible)
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    monkeypatch.setenv('MKL_NUM_THREADS', '1')
    monkeypatch.setattr(sys, 'path', list(sys.path))
    calls = []
    fake_torch = SimpleNamespace(cuda=SimpleNamespace(is_available=lambda: available),
                                 set_num_threads=lambda cores: calls.append(('threads', cores)), get_num_threads=lambda: 2)
    monkeypatch.setitem(sys.modules, 'torch', fake_torch)
    monkeypatch.setitem(sys.modules, 'protein_mpnn_utils', SimpleNamespace(source='unrelated preloaded version'))
    def native(path, **kwargs):
        assert Path(path).parent.name.startswith('delfin-mpnn-')
        assert kwargs['run_name'] == '__main__'
        assert 'protein_mpnn_utils' not in sys.modules
        assert os.environ['CUDA_VISIBLE_DEVICES'] == expected
        args = sys.argv[1:]
        assert args[args.index('--seed')+1] == '7'
        assert args[args.index('--num_seq_per_target')+1] == '2'
        assert args[args.index('--batch_size')+1] == '1'
        assert args[args.index('--sampling_temp')+1] == '0.1'
        assert args[args.index('--pdb_path_chains')+1] == 'A'
        assert Path(args[args.index('--path_to_model_weights')+1], 'v_48_020.pt').read_bytes() == design.weights.read_bytes()
        calls.append(('native', path))
    monkeypatch.setattr(runpy, 'run_path', native)
    options = dict(device=device, cores=2, source_hashes=design.adapter.SOURCE_HASHES,
                   source_dir=str(design.params['source_manifest'].parent), weights_file=str(design.weights),
                   weights_sha256=file_hash(design.weights), model_name='v_48_020', native_designed_chains=['A'],
                   seed=7, num_sequences=2, batch_size=1, temperature=0.1, residue_count=4)
    (tmp_path / 'worker_options.json').write_text(json.dumps(options))
    monkeypatch.setattr(sys, 'argv', ['worker.py', 'worker_options.json'])
    if error == 'weights changed':
        design.weights.write_text('changed after parent preflight')
    if error == 'source changed':
        (design.params['source_manifest'].parent / 'protein_mpnn_run.py').write_text('changed after parent preflight')
    if error:
        with pytest.raises(ValueError, match=error):
            exec(design.adapter._WORKER, {})
        assert not any(c[0]=='native' for c in calls)
    else:
        exec(design.adapter._WORKER, {})
        assert json.loads((tmp_path / 'device.json').read_text())['visible_devices'] == expected
        assert any(c[0]=='native' for c in calls)


def test_design_to_prediction_to_viewer_uses_the_real_dag(design, tmp_path, monkeypatch):
    from delfin.tools.bio.execution import execute_plan
    import delfin.tools.adapters.bio_esmfold as esm
    assets_root = tmp_path / 'esm_assets'
    assets_root.mkdir()
    files = []
    for relative in esm._REQUIRED:
        path = assets_root / relative
        path.parent.mkdir(exist_ok=True)
        path.write_text('synthetic inference asset; never loaded')
        files.append(dict(path=relative, sha256=file_hash(path)))
    assets = assets_root / 'assets.json'
    assets.write_text(json.dumps(dict(schema_version=1, engine='esmfold', files=files)))
    def predict(script, options, versions, **kwargs):
        assert options['sequence'] == 'MD'
        root = kwargs['work_dir']
        pdb = root / 'model.pdb'
        _pdb(pdb)
        rows = [line.replace('GLU', 'ASP') for line in pdb.read_text().splitlines() if not line.startswith('ATOM') or line[21]=='A']
        pdb.write_text('\n'.join(rows)+'\n')
        (root / 'confidence.json').write_text(json.dumps(dict(mean_plddt=80, ptm=0.7)))
        return {'distributions': versions}
    monkeypatch.setattr(esm, 'run_worker', predict)
    monkeypatch.setattr(esm, 'probe_distribution', lambda *a, **k: {'distribution': a[0], 'version': k['expected_version']})
    settings = {k: str(v) if isinstance(v, Path) else v for k, v in design.params.items() if k != 'backbone_file'}
    plan = dict(schema_version=1, inputs={'backbone': {'type': 'macromolecule', 'path': str(design.params['backbone_file'])}}, nodes=[
        dict(id='design', backend='proteinmpnn', inputs={'backbone': 'inputs.backbone'}, settings=settings),
        dict(id='fold_input', backend='design_to_esmfold', inputs={'sequences': 'design.sequences'},
             settings=dict(sample_id=1, chains=['A'], seeds=[9], msa_policy='single_sequence')),
        dict(id='fold', backend='esmfold', inputs={'request': 'fold_input.request'},
             settings=dict(assets_file=str(assets), expected_version='fixture', torch_version='fixture', device='cpu', seed=9)),
        dict(id='model', backend='select_model', inputs={'models': 'fold.models'}, settings=dict(model_id='model_1')),
        dict(id='view', backend='visualize', inputs={'structure': 'model.structure'}),
    ])
    result = execute_plan(plan, tmp_path / 'workflow')
    assert result['status'] == 'success', result
    assert [row['status'] for row in result['steps']] == ['success'] * 5
    assert (tmp_path / 'workflow' / result['steps'][-1]['outputs']['view']['path']).is_file()


def test_changed_weights_block_resume_without_another_engine_run(design, tmp_path):
    from delfin.tools.bio.execution import execute_plan
    settings = {k: str(v) if isinstance(v, Path) else v for k, v in design.params.items() if k != 'backbone_file'}
    plan = dict(schema_version=1, inputs={'backbone': {'type': 'macromolecule', 'path': str(design.params['backbone_file'])}}, nodes=[
        dict(id='design', backend='proteinmpnn', inputs={'backbone': 'inputs.backbone'}, settings=settings)])
    assert execute_plan(plan, tmp_path / 'dag')['status'] == 'success'
    design.weights.write_text('modified checkpoint')
    result = execute_plan(plan, tmp_path / 'dag', resume=True)
    assert result['status'] == 'blocked'
    assert len(design.calls) == 1
    manifest = json.loads(design.params['assets_file'].read_text())
    manifest['files'][0]['sha256'] = file_hash(design.weights)
    design.params['assets_file'].write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match='changed'):
        execute_plan(plan, tmp_path / 'dag', resume=True)
    assert len(design.calls) == 1


def test_multichain_design_and_cofold_export_preserve_chain_identity(design, tmp_path, monkeypatch):
    design.params.update(designed_chains=['B', 'A'])
    def worker(script, options, versions, **kwargs):
        root = kwargs['work_dir']
        assert options['native_designed_chains'] == ['A', 'B']
        target = root / 'native/seqs'
        target.mkdir(parents=True)
        (target / 'backbone.fa').write_text(
            ">backbone, score=1.2, global_score=1.3, fixed_chains=[], designed_chains=['A', 'B'], model_name=v_48_020, git_hash=unknown, seed=7\nME/ME\n"
            ">T=0.1, sample=1, score=0.7, global_score=0.8, seq_recovery=0.3333\nMD/VE\n"
            ">T=0.1, sample=2, score=0.7, global_score=0.8, seq_recovery=1.0000\nME/ME\n")
        (root / 'device.json').write_text(json.dumps(dict(requested='cpu', actual='cpu', cores=options['cores'])))
        return {'distributions': versions}
    monkeypatch.setattr(design.adapter, 'run_worker', worker)
    result = run_step('proteinmpnn_design', **design.params, work_dir=tmp_path / 'run')
    assert result.ok, result.error
    exported = run_step('bio_design_alphafold3_input', sequences_file=result.artifacts['sequence_set'], sample_id=1,
                        chains=['B', 'A'], seeds=[9], msa_policy='single_sequence', work_dir=tmp_path / 'export')
    assert exported.ok, exported.error
    value = json.loads(exported.artifacts['prediction_input'].read_text())
    assert [(entry['protein']['id'], entry['protein']['sequence']) for entry in value['sequences']] == [('A', 'VE'), ('B', 'MD')]
    assert exported.data['chain_mapping'] == {'B': 'A', 'A': 'B'}



def test_a_missing_backbone_is_reported_through_the_design_step(tmp_path):
    # This same public-entry regression is runnable on main without importing Bio.
    result = run_step('proteinmpnn_design', backbone_file=tmp_path / 'missing_backbone.pdb',
                      source_manifest=tmp_path / 'sources.json', assets_file=tmp_path / 'weights.json',
                      torch_version='fixture', numpy_version='fixture', device='cpu', designed_chains=['A'],
                      fixed_positions={}, seed=7, num_sequences=1, batch_size=1, temperature=0.1,
                      work_dir=tmp_path / 'run')
    assert not result.ok
    assert 'missing_backbone.pdb' in result.error
    assert not (tmp_path / 'run/sequence_set.json').exists()


@pytest.mark.parametrize('directory_mode', ['new', 'empty', 'automatic'])
def test_slurm_submission_leaves_design_directory_ready(design, tmp_path, monkeypatch, directory_mode):
    """Replay the submitted CLI with a synthetic engine, without a scheduler."""
    import shlex
    from delfin import cli_step, slurm_submit

    monkeypatch.chdir(tmp_path)
    directory = tmp_path / 'design with spaces'
    if directory_mode == 'empty':
        directory.mkdir()
    args = SimpleNamespace(step_name='proteinmpnn_design', geometry=None,
                           work_dir=None if directory_mode == 'automatic' else str(directory),
                           slurm_partition='cpu_test', slurm_gpus=0, slurm_memory_mb=2048)
    parameters = json.loads(json.dumps(design.params, default=str))
    submitted = []
    with monkeypatch.context() as patch:
        patch.setattr('shutil.which', lambda name: '/synthetic/sbatch')
        patch.setattr(slurm_submit, 'sbatch_command', lambda binary, script: [binary, str(script)])
        patch.setattr(subprocess, 'run', lambda command, **kwargs: submitted.append(command) or
                      SimpleNamespace(returncode=0, stdout='synthetic submission', stderr=''))
        assert cli_step._submit_step_slurm(args, 1, parameters) == 0
    assert not directory.exists() or not any(directory.iterdir())
    script = Path(submitted[0][-1])
    # Model the scheduler opening its logs before it starts the adapter.
    for flag in ('--output=', '--error='):
        log = Path(next(arg[len(flag):] for arg in submitted[0] if arg.startswith(flag)))
        log.write_text('synthetic scheduler log')
    command = next(line for line in script.read_text().splitlines() if line.startswith('exec '))
    argv = shlex.split(command)[1:]
    assert argv[1:3] == ['-m', 'delfin.cli_step']
    assert cli_step.main(argv[3:]) == 0
    assert len(design.calls) == 1
