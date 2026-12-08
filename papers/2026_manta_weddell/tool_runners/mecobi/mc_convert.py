"""mc_convert.py IDS BATCH OUT_JSONL OUT_CSV -- unsere ladungsgetrennten SMILES (Batch_v2) -> MeCoBi-Eingabe.

Zerlegung = dieselbe wie fuer Architector und molSimplify: justus_batch/competitors/make_specs.py (one), d. h. DELFINs
ausgeliefertes split_complex_smiles (vendored external_builders.py, sha256-geprueft).  Daraus je System:
  Metall, Oxidationsstufe (MeCoBi-Spalte "Charge" = Oxidationsstufe des Metalls, inputs.py), ein SMILES je Ligand
  (Reihenfolge der Zerlegung) und die Donoratome aus den M-D-Bindungen unseres SMILES-Graphen als MeCoBis
  dokumentierte Notation "ligIdx(donorAtoms)" (0-basiert, Schweratome des Ligand-SMILES; README "Isomer notation").
  Keine Platzzuordnung (":sites"), keine Kristallinformation.
Nicht eingebbar (status not_expressible, Grund in reason) = dieselben Klassen wie bei Architector/molSimplify
(bench_convert.bench_common_check): Zerlegung gescheitert (mehrkernig, H als Donor, ...), Radikal-Ligand,
Oxidationsstufe ausserhalb 0..8.  Die KZ-Grenze (MeCoBi: 2..9 Plaetze nach seiner eigenen Hapto-Zaehlung) prueft
mc_one.py nach MeCoBis Perzeption.
Die CSV ist die dokumentierte CLI-Form derselben Eingabe (Provenienz; gebaut wird ueber mc_one.py).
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
    """Wortgleich zu bench_convert.bench_common_check (Architector/molSimplify)."""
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
    # Listenzeilen "REF" oder "REF;SMILES" oder "REF|..." -- nur der Refcode zaehlt, SMILES kommen aus BATCH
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
