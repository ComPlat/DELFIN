"""probe.py -- can Molassembler read our inputs, which shape does it pick, how many stereopermutations, DG conformers."""
import sys

import scine_molassembler as masm

CASES = {
    "cisplatin_dative": "[Cl-]->[Pt+2](<-[Cl-])(<-[NH3])<-[NH3]",
    "ZnCl4_covalent": "Cl[Zn-2](Cl)(Cl)Cl",
}
for ln in open(sys.argv[1]):
    rid, smi = ln.rstrip("\n").split("\t")
    CASES[rid] = smi
for name, smi in CASES.items():
    try:
        mols = masm.io.experimental.from_smiles_multiple(smi)
        m = max(mols, key=lambda x: x.graph.V)
        out = []
        for a in range(m.graph.V):
            el = str(m.graph.element_type(a))
            if el.split(".")[-1] in ("Pt", "Zn", "Cu", "Ni", "Pd", "Co", "Fe", "Ru", "Cd", "Mn", "Rh", "Ir", "Au", "Ag", "Re", "Os", "Cr", "V", "Ti", "Mo", "W"):
                st = m.stereopermutators.option(a)
                if st:
                    out.append(f"{el.split('.')[-1]} shape={st.shape.name} n_perm={st.num_stereopermutations} n_assignable={st.num_assignments}")
        confs = masm.dg.generate_random_ensemble(m, 3, masm.dg.Configuration())
        ok = sum(1 for c in confs if not isinstance(c, masm.dg.Error) and hasattr(c, "shape"))
        print(f"{name}: atoms={m.graph.V} {'; '.join(out) or 'no metal stereopermutator'}; DG {ok}/3")
    except Exception as e:  # noqa: BLE001
        print(f"{name}: FAIL {type(e).__name__}: {str(e)[:160]}")
