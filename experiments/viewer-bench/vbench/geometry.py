"""RMSD (plain Kabsch and symmetry-aware) and the covalent bond graph."""
from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np

BOHR = 0.529177210903


def kabsch_rmsd(a, b, mask=None) -> float:
    a = np.asarray(a, float); b = np.asarray(b, float)
    if mask is not None:
        a, b = a[mask], b[mask]
    a = a - a.mean(0); b = b - b.mean(0)
    u, s, vt = np.linalg.svd(a.T @ b)
    if np.linalg.det(u @ vt) < 0:
        s[-1] = -s[-1]
    e = (a * a).sum() + (b * b).sum() - 2.0 * s.sum()
    return float(np.sqrt(max(e, 0.0) / len(a)))


def _mol(symbols: Sequence[str], coords, charge: int):
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    xyz = f'{len(symbols)}\n\n' + '\n'.join(
        f'{s} {x:.8f} {y:.8f} {z:.8f}' for s, (x, y, z) in zip(symbols, coords))
    mol = Chem.MolFromXYZBlock(xyz)
    rdDetermineBonds.DetermineConnectivity(mol, charge=int(charge))
    return mol


def symmetric_rmsd(symbols, a, b, charge: int = 0) -> Tuple[float, str]:
    """Best RMSD over the molecule's graph automorphisms (all atoms).

    Returns (rmsd, how); falls back to Kabsch with the reason when perception
    or alignment fails, so a number is never silently of the other kind.
    """
    try:
        from rdkit.Chem import rdMolAlign
        from rdkit.Chem import rdchem  # noqa: F401
        ma = _mol(symbols, a, charge)
        mb = _mol(symbols, b, charge)
        # The reference graph is the first geometry's; the second is placed
        # on it so both carry the same bonds.
        conf = mb.GetConformer()
        mb2 = type(ma)(ma)
        c2 = mb2.GetConformer()
        for i in range(len(symbols)):
            c2.SetAtomPosition(i, conf.GetAtomPosition(i))
        return float(rdMolAlign.GetBestRMS(mb2, ma, maxMatches=20000)), 'symmetric'
    except Exception as exc:  # pragma: no cover - reported, not hidden
        return kabsch_rmsd(a, b), f'kabsch ({type(exc).__name__})'


def bond_graph(symbols, coords) -> frozenset:
    """The editor's own bond graph (gfn_optimize.bond_graph), never a second rule."""
    from delfin.dashboard.gfn_optimize import bond_graph as _editor_graph
    xyz = f'{len(symbols)}\n\n' + '\n'.join(
        f'{s} {x:.8f} {y:.8f} {z:.8f}' for s, (x, y, z) in zip(symbols, coords))
    return _editor_graph(xyz)
