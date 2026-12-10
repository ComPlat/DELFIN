"""mc_convert.py IDS BATCH OUT_JSONL OUT_CSV -- our charge-separated SMILES (Batch_v2) -> MeCoBi input.

Decomposition = the same as for Architector and molSimplify: justus_batch/competitors/make_specs.py (one), i.e. DELFIN's
shipped split_complex_smiles (vendored external_builders.py, checked by sha256).  From it, per system:
  metal, oxidation state (MeCoBi column "Charge" = oxidation state of the metal, inputs.py), one SMILES per ligand
  (order of the decomposition) and the donor atoms from the M-D bonds of our SMILES graph as MeCoBi's
  documented notation "ligIdx(donorAtoms)" (0-based, heavy atoms of the ligand SMILES; README "Isomer notation").
  No site assignment (":sites"), no crystal information.
Not expressible (status not_expressible, reason in reason) = the same classes as for Architector/molSimplify
(bench_convert.bench_common_check): decomposition failed (polynuclear, H as donor, ...), radical ligand,
oxidation state outside 0..8.  The coordination-number limit (MeCoBi: 2..9 sites by its own hapto counting) is
checked by mc_one.py against MeCoBi's perception.
The CSV is the documented CLI form of the same input (provenance; building happens via mc_one.py).
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import csv
import importlib.util
import json
import sys

MAKE_SPECS = _paper_path("justus_batch/competitors/make_specs.py", workspace=True)


def load_make_specs():
    spec = importlib.util.spec_from_file_location("make_specs_competitors", MAKE_SPECS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def common_check(rec):
    """Word-for-word identical to bench_convert.bench_common_check (Architector/molSimplify)."""
    if rec.get("status") != "ok":
        return "spec_not_ok:" + str(rec.get("bail"))
    if any("radical_left" in l["flags"] for l in rec["ligands"]):
        return "radical_in_ligand"
    if not 0 <= rec["metal_ox"] <= 8:
        return "ox_out_of_range(%d)" % rec["metal_ox"]
    return None


def notation(ligs):
    return ";".join("%d(%s)" % (i, ",".join(str(c) for c in l["coordList"])) for i, l in enumerate(ligs))


def main():
    ids_path, batch, out_jsonl, out_csv = sys.argv[1:5]
    # List lines "REF" or "REF;SMILES" or "REF|..." -- only the refcode counts, SMILES come from BATCH
    want = [l.strip().split(";")[0].split("|")[0].strip() for l in open(ids_path) if l.strip()]
    wset = set(want)
    smi = {}
    for ln in open(batch):
        r, s = ln.rstrip("\n").split(";", 1)
        if r in wset:
            smi[r] = s
    ms = load_make_specs()
    rows, maxl = [], 0
    with open(out_jsonl, "w") as fh:
        for r in want:
            if r not in smi:
                rec = {"rid": r, "status": "not_expressible", "reason": "not_in_batch"}
            else:
                sp = ms.one((r, smi[r]))
                bad = common_check(sp)
                if bad:
                    rec = {"rid": r, "status": "not_expressible", "reason": bad}
                else:
                    ligs = sp["ligands"]
                    rec = {"rid": r, "status": "ok", "metal": sp["metal"], "ox": int(sp["metal_ox"]),
                           "ligands": [l["smiles"] for l in ligs],
                           "donors": [list(l["coordList"]) for l in ligs],
                           "notation": notation(ligs), "total_charge": sp["total_charge"],
                           "cn_atoms": sp["cn"], "hapto": sp["hapto"], "converter": sp["converter"]}
                    rows.append(rec)
                    maxl = max(maxl, len(ligs))
            fh.write(json.dumps(rec) + "\n")
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh, quoting=csv.QUOTE_MINIMAL)
        w.writerow(["Metal", "Charge"] + ["L%d" % (i + 1) for i in range(maxl)] + ["Name", "isomer"])
        for rec in rows:
            w.writerow([rec["metal"], rec["ox"]] + rec["ligands"] + [""] * (maxl - len(rec["ligands"]))
                       + [rec["rid"], rec["notation"]])


if __name__ == "__main__":
    main()
