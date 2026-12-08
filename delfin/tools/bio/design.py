"""ProteinMPNN source identity, backbone mapping and checked sequence designs."""
from __future__ import annotations

import ast
import math
from pathlib import Path
import re
import string

from delfin.tools.bio import read_structure
from delfin.tools.bio.artifacts import child_path, file_hash, read_json
from delfin.tools.bio.assets import validate_assets

SOURCE_COMMIT = '8907e6671bfbfc92303b5f79c4b5e6ce47cdef57'
SOURCE_HASHES = {
    'protein_mpnn_run.py': '61f2c519a7f73fa12da9eb90da97b97ec2f8d5f31d42605639c7600cbd321cbe',
    'protein_mpnn_utils.py': '74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b',
}
AMINO = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
                 'ARNDCQEGHILKMFPSTWYV'))
MODELS = ('v_48_002', 'v_48_010', 'v_48_020', 'v_48_030')


def checked_sources(manifest):
    result = validate_assets(manifest, engine='proteinmpnn_code', required_paths=SOURCE_HASHES)
    if {name: row['sha256'] for name, row in result['files'].items()} != SOURCE_HASHES:
        raise ValueError('ProteinMPNN source files differ from the pinned upstream commit')
    return {**result, 'commit': SOURCE_COMMIT}


def checked_weights(manifest, model):
    if model not in MODELS:
        raise ValueError('unsupported ProteinMPNN model')
    return validate_assets(manifest, engine='proteinmpnn', required_paths=['vanilla_model_weights/' + model + '.pt'])


def backbone_input(path):
    """Normalize chain/residue labels for the native parser, retaining the bijection."""
    structure = read_structure(path)
    if len(structure.models) != 1 or structure.missing_residues or structure.bonded_ligands:
        raise ValueError('design requires one complete protein model without missing residues or ligand links')
    model = structure.first_model
    alphabet = string.ascii_uppercase + string.ascii_lowercase + string.digits
    if not model.chains or len(model.chains) > len(alphabet):
        raise ValueError('design supports 1..62 explicit protein chains')
    chains, lines, atoms = [], [], 0
    for chain, native_id in zip(model.chains, alphabet):
        sequence, mapping = '', []
        if not chain.residues or len(chain.residues) > 9999:
            raise ValueError('invalid protein chain length')
        previous = None
        for index, residue in enumerate(chain.residues, 1):
            if residue.is_hetero or residue.is_modified or residue.name not in AMINO or residue.altlocs:
                raise ValueError('design requires canonical protein residues with resolved alternate locations')
            if previous is not None and (residue.seq_id < previous or residue.seq_id > previous + 1):
                raise ValueError('residue numbering has a gap or reversed order; supply a complete backbone')
            previous = residue.seq_id
            names = [a.name for a in residue.atoms]
            if len(names) != len(set(names)) or not {'N', 'CA', 'C', 'O'} <= set(names):
                raise ValueError('design requires a unique complete N/CA/C/O backbone')
            sequence += AMINO[residue.name]
            mapping.append({'position': index, 'residue': residue.seq_id, 'insertion_code': residue.insertion_code,
                            'residue_name': residue.name})
            for name in ('N', 'CA', 'C', 'O'):
                atom = next(a for a in residue.atoms if a.name == name)
                if not math.isfinite(atom.occupancy) or not 0 < atom.occupancy <= 1:
                    raise ValueError('backbone atom has missing or invalid occupancy')
                if atom.element != name[0] or not all(math.isfinite(x) and -999.999 <= x <= 9999.999 for x in atom.position):
                    raise ValueError('backbone atom has an invalid element or nonrepresentable PDB coordinates')
                atoms += 1
                if atoms > 99999:
                    raise ValueError('backbone exceeds native PDB atom limit')
                lines.append(f'ATOM  {atoms:5d} {name:^4s} {residue.name} {native_id}{index:4d}    '
                             f'{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}{1.:6.2f}{0.:6.2f}          {atom.element:>2s}')
        lines.append('TER')
        chains.append({'id': chain.chain_id, 'native_id': native_id, 'sequence': sequence, 'residues': mapping})
    return chains, '\n'.join(lines + ['END']) + '\n'


def design_selection(chains, designed, fixed):
    ids = {c['id'] for c in chains}
    if (not isinstance(designed, list) or not designed or any(not isinstance(c, str) for c in designed)
            or len(set(designed)) != len(designed) or set(designed) - ids):
        raise ValueError('designed_chains must name unique existing chains explicitly')
    if not isinstance(fixed, dict) or set(fixed) - set(designed):
        raise ValueError('fixed_positions keys must refer to designed chains')
    native_fixed, design_count = {}, 0
    for chain in chains:
        positions = fixed.get(chain['id'], [])
        if (not isinstance(positions, list) or any(type(i) is not int or not 1 <= i <= len(chain['sequence']) for i in positions)
                or len(set(positions)) != len(positions)):
            raise ValueError('fixed_positions requires unique 1-based positions within each chain')
        native_fixed[chain['native_id']] = sorted(positions)
        if chain['id'] in designed:
            design_count += len(chain['sequence']) - len(positions)
    if not design_count:
        raise ValueError('at least one residue must remain designable')
    return native_fixed


def _fields(header):
    pairs = re.findall(r'(?:^|, )([A-Za-z_]+)=([^=]*?)(?=, [A-Za-z_]+=|$)', header)
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('duplicate ProteinMPNN result field')
    return result


def _finite(value, name, maximum=None):
    try:
        number = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError('invalid design score: ' + name) from exc
    if not math.isfinite(number) or number < 0 or (maximum is not None and number > maximum):
        raise ValueError('invalid design score: ' + name)
    return number


def parse_designs(path, chains, settings):
    """Native FASTA preserves designed-chain order; scores are model NLL, not energy."""
    records = []
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        if line.startswith('>'):
            records.append([line[1:], ''])
        elif records:
            records[-1][1] += line.strip()
        else:
            raise ValueError('design output is not FASTA')
    if len(records) != settings['num_sequences'] + 1:
        raise ValueError('design output count differs from requested samples')
    selected = sorted((c for c in chains if c['id'] in settings['designed_chains']), key=lambda c: c['native_id'])
    native = _fields(records[0][0])
    try:
        designed = ast.literal_eval(native['designed_chains'])
        fixed = ast.literal_eval(native['fixed_chains'])
    except (KeyError, ValueError, SyntaxError) as exc:
        raise ValueError('missing native design chain identities') from exc
    if (designed != [c['native_id'] for c in selected]
            or fixed != sorted(c['native_id'] for c in chains if c not in selected)
            or native.get('model_name') != settings['model_name'] or native.get('seed') != str(settings['seed'])
            or records[0][1] != '/'.join(c['sequence'] for c in selected)):
        raise ValueError('native design identity, sequence, model or seed mismatch')
    _finite(native.get('score'), 'native score')
    _finite(native.get('global_score'), 'native global score')
    designs = []
    fixed_positions = settings['fixed_positions']
    for index, (header, sequence) in enumerate(records[1:], 1):
        fields = _fields(header)
        if fields.get('sample') != str(index):
            raise ValueError('missing, duplicate or reordered design sample')
        temperature = _finite(fields.get('T'), 'temperature')
        if not math.isclose(temperature, settings['temperature'], rel_tol=1e-12, abs_tol=0.):
            raise ValueError('design sampling temperature mismatch')
        parts = sequence.split('/')
        if len(parts) != len(selected):
            raise ValueError('design chain count mismatch')
        all_sequences = {c['id']: c['sequence'] for c in chains}
        matches, designable = 0, 0
        for chain, part in zip(selected, parts):
            if len(part) != len(chain['sequence']) or set(part) - set(AMINO.values()):
                raise ValueError('design chain length or amino-acid alphabet mismatch')
            positions = fixed_positions.get(chain['id'], [])
            if any(part[i-1] != chain['sequence'][i-1] for i in positions):
                raise ValueError('design changed a fixed residue')
            for i, (a, b) in enumerate(zip(part, chain['sequence']), 1):
                if i not in positions:
                    matches += a == b
                    designable += 1
            all_sequences[chain['id']] = part
        recovery = _finite(fields.get('seq_recovery'), 'sequence recovery', 1)
        if not math.isclose(recovery, matches / designable, abs_tol=0.000051, rel_tol=0):
            raise ValueError('sequence recovery disagrees with designed residues')
        designs.append({'id': index, 'chains': all_sequences, 'score': _finite(fields.get('score'), 'score'),
                        'global_score': _finite(fields.get('global_score'), 'global score'), 'sequence_recovery': recovery})
    return designs


def validate_sequence_set(path):
    path = Path(path).resolve()
    value = read_json(path)
    if not isinstance(value, dict) or type(value.get('schema_version')) is not int or value['schema_version'] != 1 or value.get('engine') != 'proteinmpnn':
        raise ValueError('unsupported sequence-set schema/engine')
    files = value.get('files', {})
    if not isinstance(files, dict) or set(files) != {'source', 'backbone', 'native_sequences'}:
        raise ValueError('sequence set requires source, backbone and native sequence files')
    checked = {}
    for key, entry in files.items():
        if not isinstance(entry, dict) or set(entry) != {'path', 'sha256'}:
            raise ValueError('invalid sequence-set file entry')
        target = child_path(path.parent, entry['path'])
        if not target.is_file() or file_hash(target) != entry['sha256']:
            raise ValueError('sequence-set file missing or changed: ' + key)
        checked[key] = target
    chains, backbone = backbone_input(checked['source'])
    if value.get('chains') != chains or checked['backbone'].read_text() != backbone:
        raise ValueError('sequence-set backbone mapping mismatch')
    settings = value.get('settings')
    if not isinstance(settings, dict) or not {'designed_chains', 'fixed_positions', 'model_name', 'seed', 'num_sequences', 'temperature'} <= set(settings):
        raise ValueError('sequence set requires explicit design settings')
    if (type(settings['num_sequences']) is not int or settings['num_sequences'] < 1
            or type(settings['seed']) is not int or settings['seed'] < 1
            or settings['model_name'] not in MODELS
            or type(settings['temperature']) not in (int, float) or not math.isfinite(settings['temperature']) or settings['temperature'] <= 0):
        raise ValueError('invalid sequence-set design settings')
    design_selection(chains, settings['designed_chains'], settings['fixed_positions'])
    designs = parse_designs(checked['native_sequences'], chains, settings)
    if value.get('designs') != designs:
        raise ValueError('sequence-set data differs from native output')
    return value
