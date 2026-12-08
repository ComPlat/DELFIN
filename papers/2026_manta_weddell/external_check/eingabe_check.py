"""eingabe_check.py -- per input system (Batch_v2): (1) hydrogen count of our input SMILES against the hydrogen count
of the published formula of the heaviest fragment (csd_smiles.csv formula_heaviest_fragment) -> marks the systems
whose input lost hydrogens in our rewrite; (2) is the input's bond graph already the reference graph
(huckel_smiles_CSD_xyz) at the graph level used by ident.py?  Same keys as ident.py (ident_keys).

    eingabe_check.py OUT_TSV        columns: rid h_input h_formula h_lost input_eq_ref_conn ref_ok
"""
import re
import sys

from rdkit import Chem, RDLogger

import ident

RDLogger.DisableLog("rdApp.*")


def h_of_smiles(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    m.UpdatePropertyCache(strict=False)
    return sum(a.GetTotalNumHs() for a in m.GetAtoms()) + sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1)


def h_of_formula(f):
    m = re.search(r"(?:^|\s)H(\d+)(?:\s|$)", f)
    return int(m.group(1)) if m else 0


def main():
    ref, formula = {}, {}
    with open(ident.CSD) as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split(",")
            if len(p) >= 5:
                ref[p[0]], formula[p[0]] = p[3], p[4]
    with open(sys.argv[1], "w") as out:
        out.write("rid\th_input\th_formula\th_lost\tinput_eq_ref_conn\tref_ok\n")
        for ln in open(ident.BATCH):
            rid, _, smi = ln.rstrip("\n").partition(";")
            hi = h_of_smiles(smi)
            hf = h_of_formula(formula.get(rid, ""))
            rk = ident.ident_keys(ref[rid]) if ref.get(rid) else None
            ik = ident.ident_keys(smi)
            eq = int(bool(rk and ik and rk[0] == ik[0]))
            lost = (hf - hi) if hi is not None else ""
            out.write(f"{rid}\t{hi}\t{hf}\t{lost}\t{eq}\t{int(rk is not None)}\n")


if __name__ == "__main__":
    main()
