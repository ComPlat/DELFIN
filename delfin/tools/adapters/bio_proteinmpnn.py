"""ProteinMPNN design with pinned local code, offline assets and checked sequences."""
from pathlib import Path
import math
import re
import shutil
import subprocess
import sys
import time

from delfin.tools._base import StepAdapter
from delfin.tools._registry import register
from delfin.tools._spec import ParamSpec, DataKeySpec
from delfin.tools._types import StepStatus, ErrorKind
from delfin.tools.bio.artifacts import child_path, file_hash, write_json
from delfin.tools.bio.design import (MODELS, SOURCE_HASHES, checked_sources, checked_weights, backbone_input,
                                    design_selection, parse_designs, validate_sequence_set)
from delfin.tools.bio.optional_runtime import run_worker, probe_distribution

_WORKER = '''import os,json,sys,hashlib,tempfile,runpy,re
from pathlib import Path
options=json.load(open(sys.argv[1]))
# Preserve scheduler-visible numbering, never silently select an unallocated GPU.
original=os.environ.get('CUDA_VISIBLE_DEVICES')
if options['device']=='cpu':
    os.environ['CUDA_VISIBLE_DEVICES']=''
else:
    index=int(options['device'].split(':')[1])
    if original is not None:
        devices=[item.strip() for item in original.split(',')] if original else []
        if (index>=len(devices) or len(set(devices))!=len(devices)
                or any(not re.fullmatch(r'(?:[0-9]+|(?:GPU|MIG)-[A-Za-z0-9/-]+)', item) for item in devices)):
            raise ValueError('requested GPU is outside the visible allocation')
        chosen=devices[index].strip()
    else:
        chosen=str(index)
    os.environ['CUDA_VISIBLE_DEVICES']=chosen
os.environ['OMP_NUM_THREADS']=str(options['cores'])
os.environ['MKL_NUM_THREADS']=str(options['cores'])
import torch
if options['device']!='cpu' and not torch.cuda.is_available():
    raise ValueError('requested CUDA device unavailable; CPU fallback is forbidden')
torch.set_num_threads(options['cores'])
# Upstream probes its git revision through a shell. Its __file__ must be under
# a generated safe path, never a user-controlled work-directory string.
with tempfile.TemporaryDirectory(prefix='delfin-mpnn-',dir='/tmp') as temporary:
    for name,digest in options['source_hashes'].items():
        data=(Path(options['source_dir'])/name).read_bytes()
        if hashlib.sha256(data).hexdigest()!=digest:
            raise ValueError('source changed before inference')
        (Path(temporary)/name).write_bytes(data)
    weight=Path(options['weights_file'])
    data=weight.read_bytes()
    if hashlib.sha256(data).hexdigest()!=options['weights_sha256']:
        raise ValueError('model weights changed before inference')
    (Path(temporary)/(options['model_name']+'.pt')).write_bytes(data)
    sys.path.insert(0,temporary)
    sys.modules.pop('protein_mpnn_utils',None)
    args=['--pdb_path',str(Path('backbone.pdb').resolve()),'--out_folder',str(Path('native').resolve()),
          '--path_to_model_weights',temporary,'--model_name',options['model_name'],
          '--pdb_path_chains',' '.join(options['native_designed_chains']),
          '--fixed_positions_jsonl',str(Path('fixed_positions.json').resolve()),
          '--seed',str(options['seed']),'--num_seq_per_target',str(options['num_sequences']),
          '--batch_size',str(options['batch_size']),'--sampling_temp',str(options['temperature']),
          '--backbone_noise','0','--max_length',str(options['residue_count']),
          '--omit_AAs','X']
    sys.argv=[str(Path(temporary)/'protein_mpnn_run.py'),*args]
    runpy.run_path(sys.argv[0],run_name='__main__')
Path('device.json').write_text(json.dumps(dict(requested=options['device'],
    visible_devices=os.environ.get('CUDA_VISIBLE_DEVICES'),original_visible_devices=original,
    actual='cpu' if options['device']=='cpu' else 'cuda:0',cores=torch.get_num_threads())))
'''


class ProteinMPNN(StepAdapter):
    name = 'proteinmpnn_design'
    category = 'structure'
    description = 'Design protein sequences from an explicit backbone using pinned offline ProteinMPNN sources and weights'
    produces_geometry = False
    consumes = ('macromolecule',)
    wires = (('macromolecule', 'backbone_file'),)
    produces = ('sequence_set', 'json_report')
    required_artifacts = produces
    params = (
        ParamSpec('backbone_file', 'path', required=True), ParamSpec('source_manifest', 'path', required=True),
        ParamSpec('assets_file', 'path', required=True), ParamSpec('torch_version', 'str', required=True),
        ParamSpec('numpy_version', 'str', required=True), ParamSpec('device', 'str', required=True),
        ParamSpec('designed_chains', 'list', required=True), ParamSpec('fixed_positions', 'dict', required=True,
                  description='Original chain IDs mapped to fixed 1-based positions within the chain; {} fixes none'),
        ParamSpec('seed', 'int', required=True), ParamSpec('num_sequences', 'int', required=True),
        ParamSpec('batch_size', 'int', required=True), ParamSpec('temperature', 'float', required=True),
        ParamSpec('model_name', 'str', default='v_48_020', enum=MODELS),
        ParamSpec('timeout', 'float', default=3600.), ParamSpec('python', 'path', default=sys.executable))
    data_keys = (DataKeySpec('runtime', 'dict'), DataKeySpec('design_count', 'int'), DataKeySpec('source_commit', 'str'))
    example_kwargs = dict(backbone_file='protein.cif', source_manifest='source/manifest.json', assets_file='weights/manifest.json',
                          torch_version='2.2.1', numpy_version='1.26.4', device='cpu', designed_chains=['A'], fixed_positions={},
                          seed=7, num_sequences=8, batch_size=1, temperature=0.1)

    def validate_params(self, **kwargs):
        for p in self.params:
            if p.required and (kwargs.get(p.name) is None or kwargs.get(p.name) == ''):
                raise ValueError(p.name + ' is required')
        for key in ('seed', 'num_sequences', 'batch_size'):
            if type(kwargs[key]) is not int or not 1 <= kwargs[key] < 2**31:
                raise ValueError(key + ' must be a positive integer; seed zero randomizes upstream')
        if kwargs['num_sequences'] % kwargs['batch_size']:
            raise ValueError('num_sequences must be divisible by batch_size; no silent truncation')
        for key, value in [('temperature', kwargs['temperature']), ('timeout', kwargs.get('timeout', 3600.))]:
            if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
                raise ValueError(key + ' must be finite and positive')
        if not isinstance(kwargs['device'], str) or not re.fullmatch(r'cpu|cuda:[0-9]+', kwargs['device']):
            raise ValueError('device requires cpu or explicit cuda:N')
        if kwargs.get('model_name', 'v_48_020') not in MODELS:
            raise ValueError('unsupported ProteinMPNN model')
        chains = kwargs['designed_chains']
        if not isinstance(chains, list) or not chains or any(not isinstance(c, str) for c in chains) or len(set(chains)) != len(chains):
            raise ValueError('designed_chains must be explicit unique chain IDs')
        fixed = kwargs['fixed_positions']
        if not isinstance(fixed, dict) or set(fixed) - set(chains):
            raise ValueError('fixed_positions keys must name designed chains')
        for positions in fixed.values():
            if not isinstance(positions, list) or any(type(i) is not int or i < 1 for i in positions) or len(set(positions)) != len(positions):
                raise ValueError('fixed_positions must contain unique positive positions')

    def runtime_preflight(self, **kwargs):
        self.validate_params(**kwargs)
        code = checked_sources(kwargs['source_manifest'])
        assets = checked_weights(kwargs['assets_file'], kwargs.get('model_name', 'v_48_020'))
        python = kwargs.get('python', sys.executable)
        versions = {name: probe_distribution(name, python=python, expected_version=kwargs[name + '_version'],
                                             work_dir=Path.cwd(), discover=False) for name in ('torch', 'numpy')}
        return {'code': code, 'assets': assets, 'versions': versions}

    def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
        root, start = Path(work_dir), time.monotonic()
        try:
            self.validate_params(**kwargs)
            if type(cores) is not int or cores < 1:
                raise ValueError('cores must be a positive integer')
            source = Path(kwargs['backbone_file']).resolve()
            chains, pdb = backbone_input(source)
            fixed = design_selection(chains, kwargs['designed_chains'], kwargs['fixed_positions'])
            code = checked_sources(kwargs['source_manifest'])
            model = kwargs.get('model_name', 'v_48_020')
            assets = checked_weights(kwargs['assets_file'], model)
            root.mkdir(parents=True, exist_ok=True)
            if any(root.iterdir()):
                raise ValueError('design requires a fresh empty step directory')
            copied_source = root / ('source' + source.suffix)
            shutil.copyfile(source, copied_source)
            (root / 'backbone.pdb').write_text(pdb)
            write_json(root / 'fixed_positions.json', {'backbone': fixed})
            settings = {key: kwargs[key] for key in ('seed', 'num_sequences', 'batch_size', 'temperature', 'designed_chains', 'fixed_positions', 'device')}
            settings['model_name'] = model
            weights_relative = 'vanilla_model_weights/' + model + '.pt'
            options = {**settings, 'cores': cores, 'source_dir': code['root'], 'source_hashes': SOURCE_HASHES,
                       'weights_file': str(child_path(Path(assets['root']), weights_relative)),
                       'weights_sha256': assets['files'][weights_relative]['sha256'],
                       'native_designed_chains': [c['native_id'] for c in chains if c['id'] in kwargs['designed_chains']],
                       'residue_count': sum(len(c['sequence']) for c in chains)}
            runtime = run_worker(_WORKER, options, {name: kwargs[name + '_version'] for name in ('torch', 'numpy')},
                                 python=kwargs.get('python', sys.executable), work_dir=root, timeout=kwargs.get('timeout', 3600.))
            from delfin.tools.bio.artifacts import read_json
            device = read_json(root / 'device.json')
            if (device.get('requested') != kwargs['device'] or device.get('cores') != cores
                    or device.get('actual') != ('cpu' if kwargs['device'] == 'cpu' else 'cuda:0')):
                raise ValueError('design device or thread allocation mismatch')
            native = child_path(root, 'native/seqs/backbone.fa')
            designs = parse_designs(native, chains, settings)
            files = {key: {'path': str(path.relative_to(root)), 'sha256': file_hash(path)} for key, path in
                     [('source', copied_source), ('backbone', root / 'backbone.pdb'), ('native_sequences', native)]}
            value = dict(schema_version=1, engine='proteinmpnn', files=files, chains=chains, settings=settings,
                         designs=designs, runtime=runtime, code=code, assets=assets, device=device,
                         score_interpretation='dimensionless mean negative log probability; not affinity or energy',
                         scientific_validation='not_performed')
            bundle = root / 'sequence_set.json'
            write_json(bundle, value)
            validate_sequence_set(bundle)
            data = dict(runtime=runtime, source_commit=code['commit'], design_count=len(designs), scientific_validation='not_performed')
            report = root / 'design_report.json'
            write_json(report, data)
            return self._make_result(self.name, StepStatus.SUCCESS, root, start, data=data,
                                     artifacts={'sequence_set': bundle, 'json_report': report})
        except subprocess.TimeoutExpired as exc:
            kind, error = ErrorKind.TIMEOUT, str(exc)
        except ImportError as exc:
            kind, error = ErrorKind.BINARY_NOT_FOUND, str(exc)
        except (ValueError, TypeError, KeyError, OSError) as exc:
            kind, error = ErrorKind.UNSUITABLE_INPUT, str(exc)
        except RuntimeError as exc:
            kind, error = ErrorKind.TOOL_FAILED, str(exc)
        return self._make_result(self.name, StepStatus.FAILED, root, start, error=error, error_kind=kind)


register(ProteinMPNN())
