#!/usr/bin/env python3
"""compare_sources.py -- which reference SMILES did WEDDELL see, and how far is it from what the tools built?

WEDDELL (MANTA2/weddell/eye.py, _smiles / _smiles_for) takes a system's SMILES from EYE_SMILES_POOL when set,
otherwise from BATCH = MANTA2/Batch.txt (-> SMILES2XYZ/Batch.txt, the OLD input).  Every builder of the paper got
the Batch_v2 SMILES (stage1_v2.txt for the competitors, pool_freeze2_server.txt + freeze2_cluster.txt for MANTA).

For each id: compare the old Batch.txt SMILES with the built SMILES.
  identical         same text
  format_only       text differs, same graph (heavy atoms, H count, connectivity, bond orders, charges)
  order_charge_only same heavy atoms, H count and connectivity; bond orders / formal charges / dative differ
  h_diff            total H count differs (graph-different)
  heavy_or_topo     heavy-atom formula or heavy connectivity differs (graph-different)
  unparsable        one side does not parse
Hapto: the paper's own flag (draft data/build_paper_data.smiles_class, on the built SMILES).
Cp/arene: the paper's ligand class (ligand_classes_decomp_stage1_common.jsonl.json, common set only).

Usage: compare_sources.py OUT_DIR
Outputs: OUT_DIR/per_id.tsv (full set), OUT_DIR/summary.json.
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
import os
import sys
from collections import Counter

from rdkit import Chem, RDLogger

sys.path.insert(0, _paper_path("draft_SMILES2xyz/data"))
import build_paper_data as BPD  # noqa: E402  (paper's structural class, incl. its hapto flag)

RDLogger.DisableLog("rdApp.*")
AW = _paper_path("", workspace=True)
OLD = f"{AW}/SMILES2XYZ/Batch.txt"
V2 = f"{AW}/SMILES2XYZ/Batch_v2.txt"
STAGE1 = f"{AW}/justus_batch/competitors/stages_v2/stage1_v2.txt"
POOLS = [f"{AW}/MANTA2/results/pool_freeze2_server.txt",
         f"{AW}/justus_batch/RUN_2026_10_manta/inputs/pools/freeze2_cluster.txt"]
P6000 = {"pool_6000": f"{AW}/MANTA2/results/pool_6000.txt", "pool_6000_v2": f"{AW}/MANTA2/results/pool_6000_v2.txt"}
PRIV = f"{AW}/MANTA2/results/paper_data_private"
SETS = f"{PRIV}/fair_cache/fair_sets.json"
LIGCLS = f"{PRIV}/ligand_classes_decomp_stage1_common.jsonl.json"


def read_pool(path):
    d = {}
    for ln in open(path):
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        sep = "|" if "|" in s else (";" if ";" in s else None)
        if not sep:
            continue
        r, smi = s.split(sep, 1)
        d.setdefault(r.strip(), smi.strip())
    return d


def read_batch(path):
    """Batch.txt exactly as eye._smiles reads it: first line starting with 'RID;', text after the first ';'."""
    d = {}
    for ln in open(path):
        if ";" not in ln:
            continue
        r, smi = ln.rstrip().split(";", 1)
        d.setdefault(r, smi)
    return d


def _graph_sig(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        m.UpdatePropertyCache(strict=False)
    except Exception:
        pass
    heavy = Counter(a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() > 1)
    nh = sum(a.GetTotalNumHs() for a in m.GetAtoms()) + sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1)
    chg = sum(a.GetFormalCharge() for a in m.GetAtoms())
    rw = Chem.RWMol(m)                    # heavy topology: no H, all bonds single, no charges, no aromatic flags
    for a in list(rw.GetAtoms())[::-1]:
        if a.GetAtomicNum() == 1:
            rw.RemoveAtom(a.GetIdx())
    for a in rw.GetAtoms():
        a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(True); a.SetIsAromatic(False)
    for b in rw.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
    try:
        topo = Chem.MolToSmiles(rw, canonical=True)
    except Exception:
        topo = None
    try:
        full = Chem.MolToSmiles(m, canonical=True)
    except Exception:
        full = None
    return {"heavy": dict(sorted(heavy.items())), "nh": nh, "chg": chg, "topo": topo, "full": full}


def _source_category(old, new):
    if old is None:
        return "missing_in_batch", None, None
    if old == new:
        return "identical", None, None
    so, sn = _graph_sig(old), _graph_sig(new)
    if so is None or sn is None:
        return "unparsable", so, sn
    if so["heavy"] != sn["heavy"] or so["topo"] != sn["topo"]:
        return "heavy_or_topo", so, sn
    if so["nh"] != sn["nh"]:
        return "h_diff", so, sn
    if so["full"] == sn["full"]:
        return "format_only", so, sn
    return "order_charge_only", so, sn


GRAPH = ("h_diff", "heavy_or_topo", "unparsable")


def _tab(sel):
    c = Counter(r[5] for r in sel)
    hap = [r for r in sel if r[4]]
    cp = [r for r in sel if r[3]]
    return {"n": len(sel), "categories": dict(c),
            "graph_different": sum(1 for r in sel if r[5] in GRAPH),
            "text_only_different": c["format_only"] + c["order_charge_only"],
            "hapto_n": len(hap), "hapto_categories": dict(Counter(r[5] for r in hap)),
            "hapto_graph_different": sum(1 for r in hap if r[5] in GRAPH),
            "nonhapto_graph_different": sum(1 for r in sel if not r[4] and r[5] in GRAPH),
            "cp_arene_n": len(cp), "cp_arene_categories": dict(Counter(r[5] for r in cp)),
            "cp_arene_graph_different": sum(1 for r in cp if r[5] in GRAPH),
            "dH_hist_graph_different": dict(Counter(r[6] for r in sel if r[5] in GRAPH).most_common(12))}


def run_compare():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    old = read_batch(OLD)
    v2 = read_batch(V2)
    st1 = read_pool(STAGE1)
    pool = {}
    for p in POOLS:
        for k, v in read_pool(p).items():
            pool.setdefault(k, v)
    common = set(json.load(open(SETS))["common"])
    lig = json.load(open(LIGCLS))
    cparene = {k for k, v in lig.items() if isinstance(v, list) and len(v) > 1 and "Cp/arene" in (v[1] or [])}
    p6 = {k: read_pool(v) for k, v in P6000.items() if os.path.exists(v)}

    cons = {"stage1_n": len(st1), "stage1_eq_v2": sum(1 for k, s in st1.items() if v2.get(k) == s),
            "stage1_eq_old": sum(1 for k, s in st1.items() if old.get(k) == s),
            "pool_n": len(pool), "pool_eq_v2": sum(1 for k, s in pool.items() if v2.get(k) == s),
            "v2_n": len(v2), "old_n": len(old),
            "stage1_eq_pool": sum(1 for k, s in st1.items() if pool.get(k) == s),
            "common_n": len(common), "common_in_stage1": len(common & set(st1)),
            "cp_arene_in_common": len(cparene & common)}
    for k, d in p6.items():
        cons[f"{k}_n"] = len(d)
        cons[f"{k}_eq_v2"] = sum(1 for r, s in d.items() if v2.get(r) == s)
        cons[f"{k}_eq_old"] = sum(1 for r, s in d.items() if old.get(r) == s)

    rows = []
    with open(os.path.join(out, "per_id.tsv"), "w") as fh:
        fh.write("refcode\tin_stage1\tin_common\tcp_arene\thapto\tcategory\tdH_new_minus_old\t"
                 "dcharge\told_smiles\tbuilt_smiles\n")
        for rid, new in v2.items():
            built = st1.get(rid) or pool.get(rid) or new
            cat, so, sn = _source_category(old.get(rid), built)
            hp = bool(BPD.smiles_class(built).get("hapto")) if (cat != "identical" or rid in common) else None
            dh = (sn["nh"] - so["nh"]) if (so and sn) else ""
            dc = (sn["chg"] - so["chg"]) if (so and sn) else ""
            r = (rid, rid in st1, rid in common, rid in cparene, hp, cat, dh, dc)
            rows.append(r)
            fh.write("\t".join(str(x) for x in r) + f"\t{old.get(rid, '')}\t{built}\n")

    summ = {"consistency": cons,
            "full_set": _tab(rows),
            "stage1": _tab([r for r in rows if r[1]]),
            "common": _tab([r for r in rows if r[2]]),
            "common_missing_from_v2": len(common - set(v2)),
            "note": "hapto flag computed only where text differs or in common (None elsewhere -> hapto_n of "
                    "full_set/stage1 counts only those)"}
    for k, d in p6.items():
        sel = []
        for rid, s in d.items():
            cat, so, sn = _source_category(old.get(rid), s)
            hp = bool(BPD.smiles_class(s).get("hapto"))
            sel.append((rid, False, False, False, hp, cat, (sn["nh"] - so["nh"]) if (so and sn) else "", ""))
        summ[k] = _tab(sel)
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    run_compare()
