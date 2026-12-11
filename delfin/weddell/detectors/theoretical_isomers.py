"""F8 — Theoretical Isomer Enumeration (Pólya).

For a given SMILES, computes the **theoretically expected** distinct
coordination isomers using the same topology enumerator as DELFIN's
own pipeline (``_enumerate_topological_isomers``).

Compared against the actual DELFIN output:
  - ``found_count = output_unique_isomer_clusters``
  - ``expected_count = theoretical canonical forms``
  - ``coverage_pct = found / expected``
  - ``missing = expected_canonical_forms - found_clusters``  (which
    fingerprints are NOT in the output → missing isomers)
  - ``extra   = found - expected``  (suggesting redundancy or wrong
    classifications)

Uses DELFIN's own enumerator via subprocess so we don't duplicate the
Pólya logic and stay consistent across versions.  The subprocess runs the
same interpreter as the caller (``sys.executable``); ``delfin`` and
``weddell`` must be importable there.
"""
from __future__ import annotations

import json
import subprocess
import sys
from typing import Dict, List, Optional

PYBIN = sys.executable


# Subprocess script that uses DELFIN's own enumerator + applies F11
# ligand-topology constraints to filter over-counted Pólya perms.
ENUM_SCRIPT = """
import os, sys, json
os.environ['PYTHONHASHSEED'] = '0'
from rdkit import Chem
from delfin.smiles_converter import (
    _enumerate_topological_isomers,
    _label_from_canonical_form,
    _chelate_pairs,
    _METAL_SET,
)
from delfin.weddell.detectors.ligand_topology import classify_ligand, _ligand_groups_per_metal

# Trans-position pairs per polyhedron (must mirror DELFIN's
# _TOPO_TRANS_POSITIONS exactly).  Used to test whether a perm puts a
# planar-tridentate's 3 donors meridionally vs facially.
_TRANS_POSITIONS = {
    'OH':  [(0,1),(2,3),(4,5)],
    'SQ':  [(0,1),(2,3)],
    'TBP': [(0,1)],
    'SP':  [(1,3),(2,4)],
    'PBP': [(0,1)],
    'COH': [(0,1),(2,3),(4,5)],
    'SAP': [(0,6),(1,7),(2,4),(3,5)],
    'DD':  [(0,2),(1,3),(4,6),(5,7)],
    'TS':  [(0,1)],
    'SS':  [(0,1)],
    'LIN': [(0,1)],
}

# Equatorial-only positions (for planar tetradentate ligands)
_EQUATORIAL_POS = {'OH': {0,1,2,3}}  # axial = {4,5}


def _is_meridional(perm_positions, geom):
    '''3 positions form a meridional set if EXACTLY one pair is trans.'''
    trans = _TRANS_POSITIONS.get(geom, [])
    n_trans_in_set = 0
    for a, b in trans:
        if a in perm_positions and b in perm_positions:
            n_trans_in_set += 1
    return n_trans_in_set == 1


def _is_facial(perm_positions, geom):
    '''3 positions are facial if NO pair is trans.'''
    trans = _TRANS_POSITIONS.get(geom, [])
    for a, b in trans:
        if a in perm_positions and b in perm_positions:
            return False
    return True


def _is_planar_4(perm_positions, geom):
    '''4 positions are coplanar if they match the equatorial set.'''
    eq = _EQUATORIAL_POS.get(geom)
    if eq is None:
        return True  # no constraint encoded
    return set(perm_positions) == eq


def _perm_satisfies_topology(perm, geom, ligand_donor_listidx_groups,
                              ligand_topologies):
    '''For each ligand, find its donor positions in the perm and verify
    they obey the binding-mode constraint.

    perm[position] = donor_listidx → invert to get listidx -> position.
    '''
    listidx_to_pos = {li: pos for pos, li in enumerate(perm)}

    for donor_listidxs, topo in zip(ligand_donor_listidx_groups, ligand_topologies):
        n = len(donor_listidxs)
        positions = {listidx_to_pos[li] for li in donor_listidxs
                     if li in listidx_to_pos}
        if len(positions) != n:
            continue  # mapping incomplete, skip constraint

        if topo == 'tridentate-mer':
            if not _is_meridional(positions, geom):
                return False
        elif topo == 'tridentate-fac-rigid':
            if not _is_facial(positions, geom):
                return False
        elif topo == 'tetradentate-planar':
            if not _is_planar_4(positions, geom):
                return False
        # tetradentate-macrocyclic: difficult to encode geometrically
        # (any 4 cis positions work for cyclam-like) — skip for now
    return True


smiles = sys.argv[1]
mol = Chem.MolFromSmiles(smiles, sanitize=False)
if mol is None:
    print('__JSON__' + json.dumps({'error': 'parse failed'}))
    sys.exit(0)

# Per-metal ligand grouping & topology classification (F11)
metal_ligand_info = _ligand_groups_per_metal(mol)

results = []
for atom in mol.GetAtoms():
    if atom.GetSymbol() not in _METAL_SET:
        continue
    metal_idx = atom.GetIdx()
    metal_sym = atom.GetSymbol()
    donor_indices = [n.GetIdx() for n in atom.GetNeighbors()
                     if n.GetAtomicNum() > 1]
    donor_labels = [mol.GetAtomWithIdx(i).GetSymbol() for i in donor_indices]
    n_coord = len(donor_indices)

    # Map: donor-atom-index → list-position (used everywhere)
    atom_to_listidx = {ai: li for li, ai in enumerate(donor_indices)}

    # Chelate constraints (pairwise) from DELFIN
    try:
        atom_chelates = _chelate_pairs(mol, metal_idx, donor_indices)
        chelate_pairs = []
        for cp in atom_chelates:
            pp = sorted(cp)
            if (len(pp) == 2 and pp[0] in atom_to_listidx
                    and pp[1] in atom_to_listidx):
                chelate_pairs.append(frozenset([
                    atom_to_listidx[pp[0]], atom_to_listidx[pp[1]]
                ]))
    except Exception:
        chelate_pairs = []

    # Ligand-topology constraints from F11
    lig_groups = metal_ligand_info.get(metal_idx, [])
    lig_donor_listidxs = []
    lig_topos = []
    for donor_atomidxs, lig_atoms in lig_groups:
        listidxs = [atom_to_listidx[d] for d in donor_atomidxs
                    if d in atom_to_listidx]
        if len(listidxs) >= 3:  # only mediate 3+ -dentate cases
            topo = classify_ligand(mol, donor_atomidxs, lig_atoms)
            lig_donor_listidxs.append(listidxs)
            lig_topos.append(topo)

    polya_isomers = _enumerate_topological_isomers(
        donor_labels, n_coord, chelate_pairs, metal_symbol=metal_sym
    )

    # F11-aware filter: drop perms that violate ligand-binding-mode
    canonical_forms = []
    n_filtered = 0
    seen_canonical = set()
    for canonical, perm in polya_isomers:
        geom = canonical[0] if isinstance(canonical, tuple) else None
        if lig_donor_listidxs and geom:
            if not _perm_satisfies_topology(
                list(perm), geom, lig_donor_listidxs, lig_topos):
                n_filtered += 1
                continue
        # Avoid duplicate canonical-forms after filtering
        canon_key = str(canonical)
        if canon_key in seen_canonical:
            continue
        seen_canonical.add(canon_key)
        try:
            label = _label_from_canonical_form(canonical)
        except Exception:
            label = ''
        canonical_forms.append({
            'canonical': str(canonical),
            'label': label,
            'perm': list(perm),
        })

    results.append({
        'metal_idx': metal_idx,
        'metal_sym': metal_sym,
        'cn': n_coord,
        'donor_labels': donor_labels,
        'n_chelate_pairs': len(chelate_pairs),
        'ligand_topologies': lig_topos,
        'n_polya_raw': len(polya_isomers),
        'n_filtered_by_topology': n_filtered,
        'theoretical_isomers': canonical_forms,
        'theoretical_count': len(canonical_forms),
    })

print('__JSON__' + json.dumps(results))
"""


def theoretical_isomer_count(smiles: str,
                              shadir: Optional[str] = None,
                              timeout: int = 30) -> List[Dict]:
    """Enumerate theoretical isomers via DELFIN's Pólya enumerator,
    then filter by F11 ligand-topology constraints (planar tridentate
    can only mer, fac-rigid only fac, planar tetradentate equatorial-only).

    ``shadir`` is accepted for backward compatibility and ignored: the
    enumerator imports ``delfin`` from the interpreter's own environment.
    """
    proc = subprocess.run(
        [PYBIN, "-c", ENUM_SCRIPT, smiles],
        capture_output=True, text=True, timeout=timeout,
    )
    for line in proc.stdout.splitlines():
        if line.startswith("__JSON__"):
            return json.loads(line[len("__JSON__"):])
    return []


def coverage_against_theoretical(actual_labels: List[str],
                                  theoretical: List[Dict]) -> Dict:
    """Compare actual DELFIN output labels against theoretical fingerprint set.

    Returns coverage_pct + missing/extra fingerprint lists.
    """
    if not theoretical:
        return {"theoretical_count": 0, "found_count": 0, "coverage_pct": 0.0}

    expected_labels = set()
    for metal_entry in theoretical:
        for iso in metal_entry.get("theoretical_isomers", []):
            expected_labels.add(iso.get("label", ""))

    actual_base_labels = set()
    for lab in actual_labels:
        # Strip trailing -N / -confN like DELFIN's _base_label
        import re
        base = re.sub(r"-(conf)?\d+$", "", lab)
        actual_base_labels.add(base)

    found = expected_labels & actual_base_labels
    missing = expected_labels - actual_base_labels
    extra = actual_base_labels - expected_labels
    expected_count = len(expected_labels)
    coverage = (
        100.0 * len(found) / max(1, expected_count) if expected_count else 0.0
    )
    return {
        "theoretical_count": expected_count,
        "found_count": len(found),
        "missing_count": len(missing),
        "extra_count": len(extra),
        "coverage_pct": round(coverage, 1),
        "expected_fingerprints": sorted(expected_labels),
        "found_fingerprints": sorted(found),
        "missing_fingerprints": sorted(missing),
        "extra_fingerprints": sorted(extra),
    }


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("smiles")
    args = ap.parse_args()
    rep = theoretical_isomer_count(args.smiles)
    print(json.dumps(rep, indent=2))
