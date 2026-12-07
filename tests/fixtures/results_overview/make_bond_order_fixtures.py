"""Generate the three anonymised bond-order fixtures instead of a cluster path.

The tests in ``tests/analysis/test_bond_orders_regression.py`` were written
against four real calculations on a colleague's cluster home: a metal
bis-pyridine (ring doubles), an amid-diimine chelate (SMILES edges all land),
and two nitro-group cases (no H on a nitro O, formal charges rendered). On
any other machine those tests skipped, so the regressions they guard were
unguarded everywhere but one cluster.

This writes small stand-ins with the same STRUCTURAL features, so the tests
run everywhere. The chemistry is synthetic and tiny -- each is the smallest
molecule that carries the feature the test names:

* ``pyridine_ring``    -- one 6-ring with an N and three doubles, plus a metal
* ``amid_diimine``     -- N=C-C=N chelate ring with two C=C and exocyclic C=N
* ``nitro``            -- one nitro group (N with two O, neither carrying H)

Run it once to (re)write the fixtures; the committed .xyz files are what the
tests read, so this script is provenance, not a build step.
"""

from __future__ import annotations

import json
import os

from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.path.join(os.path.dirname(__file__), "bond_orders")

#: name -> SMILES. Kekule spellings (no lowercase aromatics): the fixtures
#: exist to test bond-ORDER assignment, and an aromatic input would let RDKit
#: assign the orders instead of the code under test.
CASES = {
    # A pyridine ring bound to a metal: the class-A regression was the ring
    # losing one of its three doubles at the metal.
    "pyridine_ring": "Cl[Fe](Cl)(N1=CC=CC=C1)N1=CC=CC=C1",
    # An amid-diimine chelate: N=C-C=N in the ring, two C=C, both exocyclic
    # C=N must land as doubles (class B: a dropped SMILES edge).
    "amid_diimine": "CC1=N[Fe](Cl)(N=C(C)C=C1)N1=CC=CC=C1",
    # A nitro group on an aromatic ring: neither O may gain an H (class E).
    "nitro": "Cl[Fe](Cl)(N1=CC=CC=C1[N+](=O)[O-])N1=CC=CC=C1",
}


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    for name, smiles in CASES.items():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise SystemExit(f"{name}: RDKit cannot parse {smiles!r}")
        mol = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mol, randomSeed=20261207) != 0:
            raise SystemExit(f"{name}: embedding failed")
        AllChem.UFFOptimizeMolecule(mol, maxIters=800)
        pos = mol.GetConformer().GetPositions()
        syms = [a.GetSymbol() for a in mol.GetAtoms()]
        lines = [str(len(syms)), f"{name} stand-in (synthetic, no real data)"]
        lines += [f"{s:<3s} {x:>14.8f} {y:>14.8f} {z:>14.8f}"
                  for s, (x, y, z) in zip(syms, pos)]
        path = os.path.join(OUT, name, "initial.xyz")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        # A stored input.smiles, as the calculations these stand in for
        # carried: _load_smiles prefers it, and bond orders are transferred
        # from it onto the 3D structure -- which is what the tests assert.
        # Without it the reader falls back to deriving a SMILES from 3D, and
        # that derivation refuses these metal complexes, so the tests would
        # measure the fallback instead of the transfer.
        data = {"input": {"smiles": smiles}, "computed": {"method": "PBE"}}
        with open(os.path.join(OUT, name, "DELFIN_Data.json"), "w",
                  encoding="utf-8") as fh:
            json.dump(data, fh)
        print(f"{name}: {len(syms)} atoms -> {path}")


if __name__ == "__main__":
    main()
