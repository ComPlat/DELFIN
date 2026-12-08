"""units.py -- check Molassembler's coordinate unit and explicit hydrogens on one small complex."""
import numpy as np
import scine_molassembler as masm

m = masm.io.experimental.from_smiles_multiple("Cl[Zn-2](Cl)(Cl)[NH3+]")[0]
els = [str(m.graph.element_type(i)).split(".")[-1] for i in range(m.graph.V)]
print("atoms", els)
masm.randomness_engine().seed(42)
pos = masm.dg.generate_random_ensemble(m, 1, masm.dg.Configuration())[0]
zn = els.index("Zn")
for i, e in enumerate(els):
    if i != zn:
        print(e, round(float(np.linalg.norm(pos[i] - pos[zn])), 3))
