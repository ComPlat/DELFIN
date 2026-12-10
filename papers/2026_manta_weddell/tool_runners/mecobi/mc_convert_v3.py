"""mc_convert_v3.py IDS BATCH OUT_JSONL OUT_CSV -- mc_convert.py plus the input rule R1 (15.11.2026).

Identical to mc_convert.py (same cut make_specs.one, same common_check, same notation, same record fields) except:
R1 (justus_batch/competitors/fairness_v2/REPORT.md 4.4, the rule Architector, molSimplify and epic-MACE got in
RUN_2026_10, choice/input_choice_stage1.tsv): "use the decomposition of our input SMILES, and that of the original
SMILES of Rasmussen et al. only where ours is not a valid input for the tool (rejected by its converter or leaving a
carbocation in a ligand) while the original decomposes validly into the same molecule (identical heavy-atom graph
including metal-donor bonds, hydrogen count and total charge)".
* candidates = fairness_v2/out/s1_r1_candidates.txt (make_choice.py: our spec rejected or carbocation, original spec ok
  and the same molecule) -- tool independent;
* MeCoBi's converter = common_check (word-identical to bench_common_check of Architector/molSimplify), so a candidate
  switches when the original spec (fairness_v2/out/s1_specs_orig.jsonl, the spec line Architector got) passes it;
* a switched record carries "input": "original:fixed" / "original:api" (which Rasmussen column) and "r1": true;
  every other record is byte-identical to mc_convert.py's (no "input" key).
Stage-2 or calibration lists: the candidate list is the stage-1 one; ids outside it never switch.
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

import json
import sys

import mc_convert as V2  # noqa: E402 -- same directory; its functions unchanged

FV2 = _paper_path("justus_batch/competitors/fairness_v2/out/", workspace=True)
R1_CAND = FV2 + "s1_r1_candidates.txt"
ORIG_SPECS = FV2 + "s1_specs_orig.jsonl"


def mc3_r1_specs(want):
    cand = {l.split(";")[0].strip() for l in open(R1_CAND) if l.strip()} & set(want)
    out = {}
    if not cand:
        return out
    for ln in open(ORIG_SPECS):
        i = ln.find('"refcode": "')
        r = ln[i + 12:ln.find('"', i + 12)]
        if r in cand:
            out[r] = json.loads(ln)
    return out


def mc3_record(r, sp, src):
    ligs = sp["ligands"]
    rec = {"rid": r, "status": "ok", "metal": sp["metal"], "ox": int(sp["metal_ox"]),
           "ligands": [l["smiles"] for l in ligs],
           "donors": [list(l["coordList"]) for l in ligs],
           "notation": V2.notation(ligs), "total_charge": sp["total_charge"],
           "cn_atoms": sp["cn"], "hapto": sp["hapto"], "converter": sp.get("converter", "fairness_v2_orig")}
    if src:
        rec.update(input=src, r1=True)
    return rec


def main():
    ids_path, batch, out_jsonl, out_csv = sys.argv[1:5]
    want = [l.strip().split(";")[0].split("|")[0].strip() for l in open(ids_path) if l.strip()]
    wset = set(want)
    smi = {}
    for ln in open(batch):
        r, s = ln.rstrip("\n").split(";", 1)
        if r in wset:
            smi[r] = s
    ms = V2.load_make_specs()
    orig = mc3_r1_specs(want)
    rows, maxl, n_sw = [], 0, 0
    with open(out_jsonl, "w") as fh:
        for r in want:
            if r not in smi:
                rec = {"rid": r, "status": "not_expressible", "reason": "not_in_batch"}
            else:
                sp = ms.one((r, smi[r]))
                bad = V2.common_check(sp)
                o = orig.get(r)
                if o is not None and V2.common_check(o) is None:
                    rec = mc3_record(r, o, o.get("input", "original"))
                    n_sw += 1
                elif bad:
                    rec = {"rid": r, "status": "not_expressible", "reason": bad}
                else:
                    rec = mc3_record(r, sp, None)
                if rec["status"] == "ok":
                    rows.append(rec)
                    maxl = max(maxl, len(rec["ligands"]))
            fh.write(json.dumps(rec) + "\n")
    with open(out_csv, "w", newline="") as fh:
        import csv
        w = csv.writer(fh, quoting=csv.QUOTE_MINIMAL)
        w.writerow(["Metal", "Charge"] + ["L%d" % (i + 1) for i in range(maxl)] + ["Name", "isomer"])
        for rec in rows:
            w.writerow([rec["metal"], rec["ox"]] + rec["ligands"] + [""] * (maxl - len(rec["ligands"]))
                       + [rec["rid"], rec["notation"]])
    print(f"mc_convert_v3: {len(want)} ids, R1 original input for {n_sw}", file=sys.stderr)


if __name__ == "__main__":
    main()
