"""Explicit selection from checked protein designs into native prediction inputs."""
from pathlib import Path
import time

from delfin.tools._base import StepAdapter
from delfin.tools._registry import register
from delfin.tools._spec import ParamSpec, DataKeySpec
from delfin.tools._types import StepStatus, ErrorKind
from delfin.tools.bio.artifacts import file_hash, write_json
from delfin.tools.bio.design import validate_sequence_set
from delfin.tools.bio.prediction_inputs import EXPORTERS, build_prediction_input


class DesignInput(StepAdapter):
    category = 'structure'
    description = 'Export an explicitly selected checked design and chains to a native prediction input'
    produces_geometry = False
    consumes = ('sequence_set',)
    wires = (('sequence_set', 'sequences_file'),)
    produces = ('prediction_input', 'json_report')
    required_artifacts = produces
    params = (ParamSpec('sequences_file', 'path', required=True), ParamSpec('sample_id', 'int', required=True),
              ParamSpec('chains', 'list', required=True), ParamSpec('seeds', 'list', required=True),
              ParamSpec('msa_policy', 'str', required=True, enum=('single_sequence', 'engine_pipeline')))
    data_keys = (DataKeySpec('backend', 'str'), DataKeySpec('sample_id', 'int'), DataKeySpec('chain_mapping', 'dict'))
    example_kwargs = dict(sequences_file='sequence_set.json', sample_id=1, chains=['A'], seeds=[7], msa_policy='single_sequence')

    def __init__(self, backend):
        self.backend = backend
        self.name = 'bio_design_' + backend + '_input'
        self.example_kwargs = {**type(self).example_kwargs,
                               'msa_policy': 'engine_pipeline' if backend in ('alphafold2', 'alphafold_multimer') else 'single_sequence'}

    def validate_params(self, **kwargs):
        if not kwargs.get('sequences_file'):
            raise ValueError('sequences_file is required')
        if type(kwargs.get('sample_id')) is not int or kwargs['sample_id'] < 1:
            raise ValueError('sample_id must be a positive integer')
        chains = kwargs.get('chains')
        if not isinstance(chains, list) or not chains or any(not isinstance(c, str) for c in chains) or len(set(chains)) != len(chains):
            raise ValueError('chains must explicitly select unique original chain IDs')
        if len(chains) > 62:
            raise ValueError('at most 62 design chains can be selected')
        # Reuse the native exporter's policy/seed/chain-count checks in preflight.
        self._request({c: 'ME' for c in chains}, **kwargs)

    def _request(self, sequences, **kwargs):
        chain_mapping = {chain: (chr(64 + i//26) if i >= 26 else '') + chr(65 + i%26)
                         for i, chain in enumerate(kwargs['chains'])}
        request = dict(schema_version=1, name='design_' + str(kwargs['sample_id']), seeds=kwargs.get('seeds'),
                       msa_policy=kwargs.get('msa_policy'),
                       entities=[dict(id=chain_mapping[c], kind='protein', sequence=sequences[c]) for c in kwargs['chains']])
        return build_prediction_input(self.backend, request), chain_mapping

    def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
        start, root = time.monotonic(), Path(work_dir)
        try:
            self.validate_params(**kwargs)
            designs = validate_sequence_set(kwargs['sequences_file'])
            chosen = next((d for d in designs['designs'] if d['id'] == kwargs['sample_id']), None)
            if chosen is None or set(kwargs['chains']) - set(chosen['chains']):
                raise ValueError('selected sample or chain is absent from the design set')
            value, mapping = self._request(chosen['chains'], **kwargs)
            root.mkdir(parents=True, exist_ok=True)
            if any(root.iterdir()):
                raise ValueError('design export requires a fresh empty directory')
            content = value.pop('content')
            target = root / value['filename']
            target.write_text(content)
            value.update(sample_id=kwargs['sample_id'], chain_mapping=mapping,
                         sequence_set_sha256=file_hash(Path(kwargs['sequences_file'])), input_sha256=file_hash(target))
            report = root / 'prediction_input_manifest.json'
            write_json(report, value)
            return self._make_result(self.name, StepStatus.SUCCESS, root, start, data=value,
                                     artifacts={'prediction_input': target, 'json_report': report})
        except (ValueError, KeyError, TypeError, OSError) as exc:
            return self._make_result(self.name, StepStatus.FAILED, root, start,
                                     error=str(exc), error_kind=ErrorKind.UNSUITABLE_INPUT)


for _engine in EXPORTERS:
    register(DesignInput(_engine))
