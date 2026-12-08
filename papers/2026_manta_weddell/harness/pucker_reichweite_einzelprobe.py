#!/usr/bin/env python3
"""pucker_reichweite_einzelprobe.py -- EIN System, laut mitgeschrieben.

Beipackzettel zu `pucker_defekt_xrd_reichweite.py`.  Dort faellt ein System als
"kein_faltbarer_ring" heraus, obwohl das ARCHIV Faltungsframes dieses Systems
enthaelt -- das ist ein Widerspruch und keine Randnotiz: eine falsch
rekonstruierte Vorlage liefert eine STILLE NULL, und genau die hat dieses Projekt
schon dreimal als Befund durchgehen lassen.

Gezeigt wird darum Schritt fuer Schritt, was die Rekonstruktion sieht: Atomzahl
des Konverter-Mols gegen die des Frames, welcher Frame den Konformertest besteht,
welche Ringe RDKit fuehrt und ob `_is_puckerable` sie annimmt.

MISST NUR.  Kein Bau, kein Auge, keine Aenderung an Produktionscode.

    /opt/delfin311/bin/python harness/pucker_reichweite_einzelprobe.py REFCODE [...]
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import sys
from pathlib import Path

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))

from pucker_defekt_xrd_reichweite import (                    # noqa: E402
    SC, RP, Chem, _archivframes, _legacy_vorlage, _champion_env, _pool)

ARCHIV = Path(_paper_path("MANTA2/results/archive_gkfam6kb_on", workspace=True))
POOL = Path(_paper_path("MANTA2/results/pool_6000.txt", workspace=True))


def _zeige_system(rc: str, pool: dict) -> None:
    smi = pool.get(rc, "")
    fr = _archivframes(ARCHIV / (rc + ".xyz"))
    print("=" * 72)
    if not fr:
        print(f"{rc}: kein Archivframe")
        return
    print(f"{rc}: {len(fr)} Frames im Archiv, Frame0 {len(fr[0][1])} Atome")
    print(f"  Etiketten mit 'pucker r': "
          f"{sum(1 for l, _s, _p in fr if 'pucker r' in l)}")
    mol = SC._prepare_mol_for_embedding(smi)
    print(f"  Konverter-Mol: {None if mol is None else mol.GetNumAtoms()} Atome; "
          f"AddHs: {None if mol is None else Chem.AddHs(mol).GetNumAtoms()}")
    m, frozen, info = _legacy_vorlage(smi, fr)
    if m is None:
        print(f"  ✗ Vorlage: {info}")
        return
    print(f"  ✓ Vorlage ueber '{info['basis_etikett']}', {info['n_atome_mol']} Atome, "
          f"frozen={len(frozen)}")
    ri = m.GetRingInfo()
    print(f"  Ringe laut RDKit: {ri.NumRings()}")
    for r in ri.AtomRings():
        syms = [m.GetAtomWithIdx(i).GetSymbol() for i in r]
        arom = sum(1 for i in r if m.GetAtomWithIdx(i).GetIsAromatic())
        print(f"    n={len(r)} {'-'.join(syms)}  aromatisch={arom}/{len(r)}"
              f"  faltbar={RP._is_puckerable(m, set(r))}")


def main() -> int:
    _champion_env()
    pool = _pool(POOL)
    for rc in sys.argv[1:]:
        _zeige_system(rc, pool)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
