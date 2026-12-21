"""XYZ structure alignment and atom-order mapping for the Calculations browser.

Moved out of ``tab_calculations_browser``: the browser holds one ``create_tab``
of more than 15,000 lines, and the section that parses two XYZ structures,
superposes the reference onto the target and scores the candidate atom mappings
is 570 lines of it.  The names keep their ``_calc_`` prefix deliberately: a
search for ``_calc_align_reference_to_target`` still finds the definition and
the browser's rebinding of it.

The browser keeps a five-line delegation for each of the five names its body
calls (``_calc_parse_xyz_lines``, ``_calc_build_xyz_from_symbols_coords``,
``_calc_parse_reference_xyz_input``, ``_calc_get_current_xyz_model`` and
``_calc_align_reference_to_target``) so every call site still reads as before
and a patch on the browser module reaches the button.

The section takes one thing from the tab: ``state``, the frame store that
``_calc_get_current_xyz_model`` reads.  It is a parameter here.
"""

import re
from collections import Counter

import numpy as np

from . import calc_table
from .molecule_viewer import parse_xyz_frames


def _calc_parse_xyz_line(line):
    parts = line.split()
    if len(parts) < 4:
        return None
    index_patterns = [(0, 1, 2, 3)]
    if len(parts) >= 5:
        index_patterns.append((1, 2, 3, 4))
    for sym_idx, x_idx, y_idx, z_idx in index_patterns:
        if z_idx >= len(parts):
            continue
        symbol_raw = re.sub(r'[^A-Za-z]', '', parts[sym_idx] or '')
        if not symbol_raw:
            continue
        symbol = symbol_raw[0].upper() + symbol_raw[1:].lower()
        try:
            x = float(parts[x_idx].replace('D', 'E').replace('d', 'e'))
            y = float(parts[y_idx].replace('D', 'E').replace('d', 'e'))
            z = float(parts[z_idx].replace('D', 'E').replace('d', 'e'))
        except (TypeError, ValueError):
            continue
        return symbol, np.array([x, y, z], dtype=float)
    return None

def _calc_parse_xyz_lines(lines, expected_atoms=None, allow_skip=False):
    symbols = []
    coords = []
    for raw_line in lines:
        stripped = raw_line.strip()
        if not stripped:
            continue
        parsed = _calc_parse_xyz_line(stripped)
        if parsed is None:
            if allow_skip:
                continue
            raise ValueError(f'Could not parse XYZ line: {stripped[:120]}')
        symbol, xyz = parsed
        symbols.append(symbol)
        coords.append(xyz)
    if not symbols:
        raise ValueError('No coordinate lines found.')
    if expected_atoms is not None and len(symbols) != int(expected_atoms):
        raise ValueError(
            f'Atom count mismatch: expected {expected_atoms}, parsed {len(symbols)}.'
        )
    return symbols, np.asarray(coords, dtype=float)

def _calc_build_xyz_from_symbols_coords(symbols, coords, comment='Aligned reference'):
    body = []
    for symbol, (x, y, z) in zip(symbols, coords):
        body.append(f'{symbol:<2}  {x: .8f}  {y: .8f}  {z: .8f}')
    return f'{len(symbols)}\n{comment}\n' + '\n'.join(body) + '\n'

def _calc_parse_reference_xyz_input(raw_text):
    text = (raw_text or '').strip()
    if not text:
        raise ValueError('No reference coordinates pasted.')
    frames = parse_xyz_frames(text)
    if frames:
        comment, xyz_block, n_atoms = frames[0]
        symbols, coords = _calc_parse_xyz_lines(
            xyz_block.splitlines(), expected_atoms=n_atoms, allow_skip=False
        )
        return symbols, coords, (comment or 'Reference')
    symbols, coords = _calc_parse_xyz_lines(text.splitlines(), allow_skip=True)
    return symbols, coords, 'Reference'

def _calc_get_current_xyz_model(state):
    frames = state['xyz_frames']
    if not frames:
        raise ValueError('No XYZ frame is currently loaded.')
    idx = state['xyz_current_frame'][0]
    if idx < 0 or idx >= len(frames):
        raise ValueError('Invalid XYZ frame index.')
    comment, xyz_block, n_atoms = frames[idx]
    symbols, coords = _calc_parse_xyz_lines(
        xyz_block.splitlines(), expected_atoms=n_atoms, allow_skip=False
    )
    xyz_content = f'{n_atoms}\n{comment}\n{xyz_block}\n'
    return symbols, coords, comment, xyz_content

def _calc_kabsch_align(reference_coords, target_coords, mapping=None, return_rotation=False):
    ref = np.asarray(reference_coords, dtype=float)
    target = np.asarray(target_coords, dtype=float)
    if ref.shape != target.shape:
        raise ValueError(
            f'Coordinate shape mismatch: {ref.shape} vs {target.shape}.'
        )

    if mapping is not None:
        map_idx = np.asarray(mapping, dtype=int)
        if map_idx.ndim != 1 or map_idx.size != ref.shape[0]:
            raise ValueError('Invalid mapping length for Kabsch alignment.')
        if np.any(map_idx < 0) or np.any(map_idx >= target.shape[0]):
            raise ValueError('Mapping indices out of bounds.')
        if np.unique(map_idx).size != map_idx.size:
            raise ValueError('Mapping must be one-to-one.')
        target = target[map_idx]

    ref_centroid = ref.mean(axis=0)
    target_centroid = target.mean(axis=0)
    ref_centered = ref - ref_centroid
    target_centered = target - target_centroid
    covariance = ref_centered.T @ target_centered
    u, _s, vt = np.linalg.svd(covariance)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0:
        vt[-1, :] *= -1.0
        rotation = vt.T @ u.T
    # The rotation acts on column vectors; these coordinates are rows, so it
    # is applied transposed.  Untransposed it turns the reference the wrong
    # way and reports the RMSD of that.
    aligned = ref_centered @ rotation.T + target_centroid
    diff = aligned - target
    rmsd = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    if return_rotation:
        return aligned, rmsd, rotation
    return aligned, rmsd

def _calc_sq_distance_matrix(a, b):
    return calc_table.square_distance_matrix(a, b)

def _calc_element_assignment_for_rotation(
    ref_symbols_lc,
    target_symbols_lc,
    ref_rot_centered,
    target_centered,
):
    # This alignment cannot answer at all without SciPy, so a missing
    # SciPy is an error here; the ORCA builder's copy returns None.
    return calc_table.element_assignment_for_rotation(
        ref_symbols_lc, target_symbols_lc, ref_rot_centered,
        target_centered, on_missing_scipy='raise')

def _calc_generate_proper_axis_rotations():
    return calc_table.proper_axis_rotations()

def _calc_random_rotation_matrices(n_samples=64, seed=20260220):
    rng = np.random.default_rng(seed)
    mats = []
    for _ in range(max(0, int(n_samples))):
        q = rng.normal(size=4)
        norm = float(np.linalg.norm(q))
        if norm < 1e-12:
            continue
        q = q / norm
        w, x, y, z = q
        mat = np.array([
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
            [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
            [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
        ], dtype=float)
        if np.linalg.det(mat) > 0.0:
            mats.append(mat)
    return mats

def _calc_rdkit_best_alignment_from_xyz(
    ref_symbols,
    ref_coords,
    target_symbols,
    target_coords,
    max_matches=20000,
):
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds, rdMolAlign
    except Exception:
        return None

    ref_xyz = _calc_build_xyz_from_symbols_coords(ref_symbols, ref_coords, comment='Reference')
    target_xyz = _calc_build_xyz_from_symbols_coords(target_symbols, target_coords, comment='Target')
    ref_mol = Chem.MolFromXYZBlock(ref_xyz)
    target_mol = Chem.MolFromXYZBlock(target_xyz)
    if ref_mol is None or target_mol is None:
        return None

    try:
        rdDetermineBonds.DetermineConnectivity(ref_mol)
        rdDetermineBonds.DetermineConnectivity(target_mol)
    except Exception:
        return None

    try:
        rmsd, transform, atom_map = rdMolAlign.GetBestAlignmentTransform(
            ref_mol,
            target_mol,
            maxMatches=int(max_matches),
            reflect=False,
        )
    except Exception:
        return None

    if not atom_map:
        return None
    n_atoms = len(ref_symbols)
    mapping = np.full(n_atoms, -1, dtype=int)
    for probe_idx, ref_idx in atom_map:
        pi = int(probe_idx)
        ri = int(ref_idx)
        if pi < 0 or pi >= n_atoms or ri < 0 or ri >= n_atoms:
            return None
        mapping[pi] = ri
    if np.any(mapping < 0) or np.unique(mapping).size != n_atoms:
        return None

    ref_seq = [s.lower() for s in ref_symbols]
    target_seq = [s.lower() for s in target_symbols]
    if not all(ref_seq[i] == target_seq[mapping[i]] for i in range(n_atoms)):
        return None

    transform = np.asarray(transform, dtype=float)
    if transform.shape != (4, 4):
        return None
    ref_arr = np.asarray(ref_coords, dtype=float)
    aligned = ref_arr @ transform[:3, :3].T + transform[:3, 3]
    return aligned, float(rmsd), mapping

def _calc_topology_mappings_from_xyz(
    ref_symbols,
    ref_coords,
    target_symbols,
    target_coords,
    max_matches=4096,
):
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
    except Exception:
        return []

    ref_xyz = _calc_build_xyz_from_symbols_coords(ref_symbols, ref_coords, comment='Reference')
    target_xyz = _calc_build_xyz_from_symbols_coords(target_symbols, target_coords, comment='Target')
    ref_mol = Chem.MolFromXYZBlock(ref_xyz)
    target_mol = Chem.MolFromXYZBlock(target_xyz)
    if ref_mol is None or target_mol is None:
        return []

    try:
        rdDetermineBonds.DetermineConnectivity(ref_mol)
        rdDetermineBonds.DetermineConnectivity(target_mol)
    except Exception:
        return []

    if ref_mol.GetNumAtoms() != target_mol.GetNumAtoms():
        return []

    try:
        matches = target_mol.GetSubstructMatches(
            ref_mol,
            uniquify=True,
            useChirality=False,
            maxMatches=max_matches,
        )
    except TypeError:
        matches = target_mol.GetSubstructMatches(
            ref_mol,
            uniquify=True,
            useChirality=False,
        )

    ref_seq = [s.lower() for s in ref_symbols]
    target_seq = [s.lower() for s in target_symbols]
    uniq = set()
    mappings = []
    for match in matches:
        if len(match) != len(ref_seq):
            continue
        key = tuple(int(v) for v in match)
        if key in uniq:
            continue
        if not all(ref_seq[i] == target_seq[j] for i, j in enumerate(key)):
            continue
        uniq.add(key)
        mappings.append(np.asarray(key, dtype=int))
        if len(mappings) >= max_matches:
            break
    return mappings

def _calc_invert_mapping(mapping, n_atoms):
    map_idx = np.asarray(mapping, dtype=int)
    if map_idx.ndim != 1 or map_idx.size != int(n_atoms):
        return None
    inv = np.full(int(n_atoms), -1, dtype=int)
    for src_idx, dst_idx in enumerate(map_idx.tolist()):
        dst = int(dst_idx)
        if dst < 0 or dst >= int(n_atoms):
            return None
        if inv[dst] != -1:
            return None
        inv[dst] = int(src_idx)
    if np.any(inv < 0):
        return None
    return inv

def _calc_local_swap_optimize_mapping(
    ref_symbols_lc,
    ref_coords,
    target_coords,
    mapping,
    max_passes=2,
    max_group_size=12,
    max_total_swaps=2200,
):
    ref = np.asarray(ref_coords, dtype=float)
    target = np.asarray(target_coords, dtype=float)
    best_mapping = np.asarray(mapping, dtype=int).copy()
    best_aligned, best_rmsd = _calc_kabsch_align(ref, target, mapping=best_mapping)

    groups = {}
    for idx, symbol in enumerate(ref_symbols_lc):
        groups.setdefault(symbol, []).append(idx)

    swap_checks = 0
    for _ in range(max(0, int(max_passes))):
        improved = False
        for idx_list in groups.values():
            if len(idx_list) < 2 or len(idx_list) > int(max_group_size):
                continue
            for i_pos in range(len(idx_list) - 1):
                i = int(idx_list[i_pos])
                for j_pos in range(i_pos + 1, len(idx_list)):
                    j = int(idx_list[j_pos])
                    trial_mapping = best_mapping.copy()
                    trial_mapping[i], trial_mapping[j] = trial_mapping[j], trial_mapping[i]
                    trial_aligned, trial_rmsd = _calc_kabsch_align(
                        ref, target, mapping=trial_mapping
                    )
                    swap_checks += 1
                    if trial_rmsd < best_rmsd - 1e-12:
                        best_mapping = trial_mapping
                        best_aligned = trial_aligned
                        best_rmsd = float(trial_rmsd)
                        improved = True
                    if swap_checks >= int(max_total_swaps):
                        return best_aligned, best_rmsd, best_mapping
        if not improved:
            break
    return best_aligned, best_rmsd, best_mapping

def _calc_refine_alignment_with_mapping(
    ref_symbols_lc,
    target_symbols_lc,
    ref_coords,
    target_coords,
    initial_mapping,
    max_iter=14,
):
    ref = np.asarray(ref_coords, dtype=float)
    target = np.asarray(target_coords, dtype=float)
    ref_centered = ref - ref.mean(axis=0)
    target_centered = target - target.mean(axis=0)
    mapping = np.asarray(initial_mapping, dtype=int)

    visited = set()
    best = None
    for _ in range(max_iter):
        key = tuple(int(v) for v in mapping.tolist())
        if key in visited:
            break
        visited.add(key)

        aligned, rmsd, rotation = _calc_kabsch_align(
            ref, target, mapping=mapping, return_rotation=True
        )
        if best is None or rmsd < best[0] - 1e-12:
            best = (rmsd, aligned.copy(), mapping.copy())

        ref_rot_centered = ref_centered @ rotation.T
        new_mapping = _calc_element_assignment_for_rotation(
            ref_symbols_lc, target_symbols_lc, ref_rot_centered, target_centered
        )
        if new_mapping is None or np.array_equal(new_mapping, mapping):
            break
        mapping = new_mapping

    if best is None:
        aligned, rmsd = _calc_kabsch_align(ref, target, mapping=mapping)
        best_aligned, best_rmsd, best_mapping = aligned, float(rmsd), mapping.copy()
    else:
        best_aligned, best_rmsd, best_mapping = best[1], float(best[0]), best[2].copy()

    # Local remapping refinement: swap assignments of same-element atoms
    # and keep any swap that lowers the Kabsch RMSD.
    if ref.shape[0] <= 220:
        try:
            swap_aligned, swap_rmsd, swap_mapping = _calc_local_swap_optimize_mapping(
                ref_symbols_lc,
                ref,
                target,
                best_mapping,
            )
            if swap_rmsd < best_rmsd - 1e-12:
                best_aligned, best_rmsd, best_mapping = (
                    swap_aligned,
                    float(swap_rmsd),
                    swap_mapping,
                )
        except Exception:
            pass

    return best_aligned, best_rmsd, best_mapping

def _calc_align_reference_to_target(
    ref_symbols,
    ref_coords,
    target_symbols,
    target_coords,
):
    if len(ref_symbols) != len(target_symbols):
        raise ValueError(
            f'Atom count mismatch: ref {len(ref_symbols)} vs target {len(target_symbols)}.'
        )

    ref_seq = [s.lower() for s in ref_symbols]
    target_seq = [s.lower() for s in target_symbols]
    ref_counts = Counter(ref_seq)
    target_counts = Counter(target_seq)
    if ref_counts != target_counts:
        missing = sorted((ref_counts - target_counts).items())
        extra = sorted((target_counts - ref_counts).items())
        raise ValueError(
            f'Element composition mismatch. Missing in target: {missing}; extra in target: {extra}.'
        )

    ref = np.asarray(ref_coords, dtype=float)
    target = np.asarray(target_coords, dtype=float)
    n_atoms = ref.shape[0]
    target_centered = target - target.mean(axis=0)

    def _solve_for_reference(ref_work, orientation_label):
        ref_work = np.asarray(ref_work, dtype=float)
        ref_centered = ref_work - ref_work.mean(axis=0)
        candidates = []
        candidate_index_by_key = {}

        def _register_candidate(rmsd, aligned, mapping, source):
            map_idx = np.asarray(mapping, dtype=int)
            if map_idx.size != n_atoms:
                return
            key = tuple(int(v) for v in map_idx.tolist())
            row = (float(rmsd), np.asarray(aligned, dtype=float), map_idx.copy(), source)
            idx = candidate_index_by_key.get(key)
            if idx is None:
                candidate_index_by_key[key] = len(candidates)
                candidates.append(row)
            elif row[0] < candidates[idx][0] - 1e-12:
                candidates[idx] = row

        def _add_candidate(mapping, source):
            map_idx = np.asarray(mapping, dtype=int)
            if map_idx.size != n_atoms:
                return
            aligned, rmsd, refined = _calc_refine_alignment_with_mapping(
                ref_seq, target_seq, ref_work, target, map_idx
            )
            _register_candidate(rmsd, aligned, refined, source)

        # Keep direct order candidate for identical atom order.
        if ref_seq == target_seq:
            _add_candidate(np.arange(n_atoms, dtype=int), 'direct')

        # Best topological alignment via RDKit (symmetry-aware).
        rdkit_best = _calc_rdkit_best_alignment_from_xyz(
            ref_symbols, ref_work, target_symbols, target
        )
        if rdkit_best is not None:
            rd_aligned, rd_rmsd, rd_mapping = rdkit_best
            _register_candidate(rd_rmsd, rd_aligned, rd_mapping, 'rdkit-topology')
        rdkit_best_reverse = _calc_rdkit_best_alignment_from_xyz(
            target_symbols, target, ref_symbols, ref_work
        )
        if rdkit_best_reverse is not None:
            _rd_aligned_rev, rd_rmsd_rev, rd_mapping_rev = rdkit_best_reverse
            inv_map = _calc_invert_mapping(rd_mapping_rev, n_atoms)
            if inv_map is not None:
                _add_candidate(inv_map, 'rdkit-topology-reverse')

        # Topology-guided candidates from inferred connectivity.
        topo_maps = _calc_topology_mappings_from_xyz(
            ref_symbols, ref_work, target_symbols, target
        )
        if len(topo_maps) > 256:
            scored = []
            for mapping in topo_maps:
                try:
                    _aligned_quick, quick_rmsd = _calc_kabsch_align(
                        ref_work, target, mapping=mapping
                    )
                    scored.append((float(quick_rmsd), mapping))
                except Exception:
                    continue
            scored.sort(key=lambda item: item[0])
            topo_maps = [mapping for _rmsd, mapping in scored[:256]]
        for mapping in topo_maps:
            _add_candidate(mapping, 'topology')

        topo_maps_reverse_raw = _calc_topology_mappings_from_xyz(
            target_symbols, target, ref_symbols, ref_work
        )
        topo_maps_reverse = []
        for mapping_rev in topo_maps_reverse_raw:
            inv_map = _calc_invert_mapping(mapping_rev, n_atoms)
            if inv_map is not None:
                topo_maps_reverse.append(inv_map)
        if len(topo_maps_reverse) > 256:
            scored_rev = []
            for mapping in topo_maps_reverse:
                try:
                    _aligned_quick, quick_rmsd = _calc_kabsch_align(
                        ref_work, target, mapping=mapping
                    )
                    scored_rev.append((float(quick_rmsd), mapping))
                except Exception:
                    continue
            scored_rev.sort(key=lambda item: item[0])
            topo_maps_reverse = [mapping for _rmsd, mapping in scored_rev[:256]]
        for mapping in topo_maps_reverse:
            _add_candidate(mapping, 'topology-reverse')

        # Global orientation + Hungarian assignment candidates.
        n_random = 120 if n_atoms <= 40 else (72 if n_atoms <= 120 else 36)
        rotation_guesses = _calc_generate_proper_axis_rotations()
        rotation_guesses.extend(_calc_random_rotation_matrices(n_samples=n_random))
        for rot_guess in rotation_guesses:
            try:
                initial_map = _calc_element_assignment_for_rotation(
                    ref_seq,
                    target_seq,
                    ref_centered @ rot_guess,
                    target_centered,
                )
            except RuntimeError:
                initial_map = None
            if initial_map is not None:
                _add_candidate(initial_map, 'global-permutation')

        if not candidates:
            aligned, rmsd = _calc_kabsch_align(ref_work, target)
            return aligned, rmsd, {
                'method': 'direct-fallback',
                'mapping': list(range(n_atoms)),
                'orientation': orientation_label,
            }

        best_rmsd, best_aligned, best_mapping, best_source = min(
            candidates, key=lambda item: item[0]
        )
        return best_aligned, best_rmsd, {
            'method': best_source,
            'mapping': [int(v) for v in np.asarray(best_mapping, dtype=int).tolist()],
            'orientation': orientation_label,
        }

    normal_aligned, normal_rmsd, normal_meta = _solve_for_reference(ref, 'normal')
    ref_centroid = ref.mean(axis=0)
    inverted_ref = (2.0 * ref_centroid) - ref
    inverted_aligned, inverted_rmsd, inverted_meta = _solve_for_reference(
        inverted_ref, 'inverted'
    )

    if inverted_rmsd < normal_rmsd - 1e-12:
        meta = dict(inverted_meta)
        meta['rmsd_normal'] = float(normal_rmsd)
        meta['rmsd_inverted'] = float(inverted_rmsd)
        meta['orientation_choice'] = 'inverted'
        return inverted_aligned, inverted_rmsd, meta
    meta = dict(normal_meta)
    meta['rmsd_normal'] = float(normal_rmsd)
    meta['rmsd_inverted'] = float(inverted_rmsd)
    meta['orientation_choice'] = 'normal'
    return normal_aligned, normal_rmsd, meta
