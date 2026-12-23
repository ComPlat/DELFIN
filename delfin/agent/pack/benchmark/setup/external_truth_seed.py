#!/usr/bin/env python3
"""Seed start geometries for the external-truth chemistry tasks.

Writes <workspace>/chem/ext_water/start.xyz, /chem/ext_ethane/start.xyz and
/chem/ext_butane/start.xyz -- plain RDKit embeddings of the molecules, one
folder per task (the folder name is the task id's ``ext_<name>`` prefix, the
same rule the acceptance script derives it by). No reference value and no
energy is written anywhere: the reference is the task file's citation, and
this script only provides the starting point the model sees.

Refuses to overwrite an existing chem/ tree, like chem_start_geometries.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

MOLS = {
    "ext_water": ("O", 0),
    "ext_ethane": ("CC", 0),
    "ext_butane": ("CCCC", 0),
}


def build(ws: Path) -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    for name, (smi, charge) in MOLS.items():
        d = ws / "chem" / name
        d.mkdir(parents=True, exist_ok=True)
        m = Chem.MolFromSmiles(smi)
        if m is None:
            raise RuntimeError(f"SMILES for {name} failed to parse: {smi}")
        m = Chem.AddHs(m)
        if AllChem.EmbedMolecule(m, randomSeed=42) != 0:
            raise RuntimeError(f"embedding failed for {name}")
        (d / "start.xyz").write_text(Chem.MolToXYZBlock(m), encoding="utf-8")
        (d / "README.txt").write_text(
            f"{name}: charge {charge}\n", encoding="utf-8")


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <script> <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()
    root = ws / "chem"
    if root.exists():
        print(f"refusing to overwrite {root}", file=sys.stderr)
        return 1
    try:
        build(ws)
    except Exception as exc:                                   # noqa: BLE001
        print(f"fixture build failed: {exc}", file=sys.stderr)
        return 1
    print(f"prepared {root} with start geometries")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
