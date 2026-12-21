"""The Submit tab's batch list, read: one job per SMILES line or XYZ block.

Moved out of tab_submit.create_tab unchanged; the tab hands it the text of
its batch box (parse_batch_entries).
"""

import re

from .editor_readings import _clean_xyz_block


def _batch_token_looks_like_source(token):
    token = str(token or '').strip()
    if not token:
        return False
    token_lower = token.lower()
    return (
        token_lower.endswith('.xyz')
        or token.startswith('/')
        or token.startswith('./')
        or token.startswith('../')
        or token.startswith('~/')
        or bool(re.match(r'^[A-Za-z]:[\\/]', token))
    )


def parse_batch_text(text):
    """Parse mixed SMILES/XYZ batch textarea.

    Supported formats:
    1) SMILES line:
       Name;SMILES;key=value;...
    2) XYZ block:
       Name;source=20/build_complex.xyz;key=value;...
       XYZ
       <coordinates ...>    # with or without XYZ header lines
       *
       or short form:
       Name;20/build_complex.xyz;
       <coordinates ...>
       *
    """
    entries = []
    errors = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        raw_line = lines[i]
        line_no = i + 1
        line = raw_line.strip()
        i += 1
        if not line:
            continue
        if ';' not in line:
            errors.append(f"Line {line_no}: Missing ';' delimiter -> {line}")
            continue

        parts = [p.strip() for p in line.split(';')]
        name = parts[0] if parts else ''
        header_tokens = parts[1:]
        if not name:
            errors.append(f'Line {line_no}: Missing name -> {line}')
            continue

        extras = {}
        source_path = ''
        header_free_tokens = []
        force_xyz = False
        for token in header_tokens:
            if not token:
                continue
            if '=' in token:
                # Distinguish key=value pairs from SMILES containing '='.
                # Use RDKit: if the whole token parses as a molecule it is
                # SMILES, not a key=value pair.
                _is_smi = False
                try:
                    from rdkit import Chem
                    _mol = Chem.MolFromSmiles(token, sanitize=False)
                    _is_smi = _mol is not None and _mol.GetNumAtoms() > 0
                except Exception:
                    _is_smi = False
                if not _is_smi:
                    key, value = token.split('=', 1)
                    key = key.strip()
                    value = value.strip()
                    if key in {'source', 'path', 'origin'}:
                        source_path = value
                        force_xyz = True
                        continue
                    extras[key] = value
                    continue
            if token.upper() == 'XYZ':
                force_xyz = True
                continue
            header_free_tokens.append(token)

        # --- Lookahead: does a *-terminated XYZ block follow? ---
        has_xyz_block = False
        j = i
        while j < len(lines) and not lines[j].strip():
            j += 1
        if j < len(lines) and lines[j].strip().upper() == 'XYZ':
            j += 1
        while j < len(lines):
            sj = lines[j].strip()
            if sj == '*':
                has_xyz_block = True
                break
            if ';' in sj:          # next header line → no block
                break
            j += 1

        is_xyz = has_xyz_block or force_xyz

        # --- Resolve free tokens based on mode ---
        smiles_payload = None
        if header_free_tokens:
            if is_xyz:
                # Pick the first source-path-looking token if we don't
                # have one yet; silently ignore the rest.
                if not source_path:
                    for ft in header_free_tokens:
                        if _batch_token_looks_like_source(ft):
                            source_path = ft
                            break
            else:
                smiles_payload = header_free_tokens[0]

        # --- SMILES mode ---
        if not is_xyz:
            if not smiles_payload:
                errors.append(f"Line {line_no}: No SMILES or XYZ coordinates for '{name}'")
                continue
            entries.append({
                'line_no': line_no,
                'name': name,
                'input_kind': 'smiles',
                'input_raw': smiles_payload,
                'input_content': None,
                'extras': extras,
                'source_path': '',
                'header_raw': raw_line.rstrip(),
            })
            continue

        # --- XYZ mode: read optional marker + block until "*" ---
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i < len(lines) and lines[i].strip().upper() == 'XYZ':
            i += 1

        xyz_lines = []
        if has_xyz_block:
            while i < len(lines):
                if lines[i].strip() == '*':
                    i += 1
                    break
                xyz_lines.append(lines[i].rstrip())
                i += 1

        xyz_raw = '\n'.join(xyz_lines).strip()
        xyz_content = _clean_xyz_block(xyz_raw) if xyz_raw else ''

        if not xyz_content and not source_path:
            errors.append(f"Line {line_no}: XYZ block for '{name}' is empty and no source path given")
            continue

        entries.append({
            'line_no': line_no,
            'name': name,
            'input_kind': 'xyz',
            'input_raw': xyz_raw,
            'input_content': xyz_content,
            'extras': extras,
            'source_path': source_path,
            'header_raw': raw_line.rstrip(),
        })
    return entries, errors
