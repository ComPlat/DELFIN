#!/usr/bin/env python
"""Tool-neutral specs (metal, ox, CN, free ligands + donor indices) for a REFCODE;SMILES list,
cut with DELFIN's SHIPPED converter delfin/common/external_builders.py:split_complex_smiles
(vendored byte-identical from origin/main in vendor/, sha256 checked).  Needs only rdkit: run it
in the bench_arch env.  Output schema = the one of bench_competitors/delfin_decomp.py, so
bench_convert.py / bench_worker.py read it unchanged:

  {"refcode", "smiles", "status": "ok" | "split_failed", "bail": category (failures),
   "bail_msg", "metal", "cn", "metal_ox", "total_charge", "hapto", "ligands": [{"smiles",
   "coordList", "charge", "flags", "n_heavy", "denticity", "donor_elems"}], "denticities",
   "max_dent", "converter": "external_builders@<gitblob>"}

    make_specs.py LIST.txt OUT.jsonl [--workers 8]
"""
import argparse
import hashlib
import importlib.util
import json
import os
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
VENDOR = os.path.join(HERE, "vendor", "external_builders.py")
_EB = None


def eb():
    global _EB
    if _EB is None:
        want = open(VENDOR + ".sha256").read().split()[0]
        have = hashlib.sha256(open(VENDOR, "rb").read()).hexdigest()
        if want != have:
            raise SystemExit("vendor/external_builders.py sha256 mismatch")
        spec = importlib.util.spec_from_file_location("external_builders_vendored", VENDOR)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _EB = mod
    return _EB


BAIL = (("could not be parsed", "unparseable"), ("contains no metal", "no_metal"),
        ("metal atoms; only mononuclear", "multinuclear"),
        ("not bound to the metal", "spectator_fragment"),
        ("could not be sanitised", "ligand_sanitize_failed"),
        ("hydrogen is bound", "donor_is_hydrogen"), ("round-trip", "ligand_roundtrip_failed"),
        ("left as a radical", "radical_in_ligand"), ("outside 0..8", "ox_out_of_range"),
        ("has no ligands", "no_ligands"))


def one(item):
    ref, smi = item
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = eb()
    rec = {"refcode": ref, "smiles": smi,
           "converter": "external_builders@" + open(VENDOR + ".gitblob").read().strip()[:12]}
    try:
        sp = m.split_complex_smiles(smi)
    except m.BuildError as e:
        msg = str(e)
        rec.update(status="split_failed", bail_msg=msg[:200],
                   bail=next((c for k, c in BAIL if k in msg), "other"))
        return rec
    except Exception as e:  # noqa: BLE001
        rec.update(status="split_failed", bail="exception:" + type(e).__name__,
                   bail_msg=str(e)[:200])
        return rec
    ligs = []
    hapto = False
    for l in sp["ligands"]:
        chk = Chem.MolFromSmiles(l["smiles"])
        if chk is None:          # [H-] and friends parse; keep the record honest otherwise
            n_heavy, de = 0, []
        else:
            n_heavy = chk.GetNumAtoms()
            de = [chk.GetAtomWithIdx(c).GetSymbol() for c in l["coordList"]]
            cl = set(l["coordList"])
            for c in cl:
                for nb in chk.GetAtomWithIdx(c).GetNeighbors():
                    if nb.GetIdx() in cl:
                        hapto = True
        if l["smiles"] == "[H-]":
            n_heavy, de = 0, ["H"]
        ligs.append(dict(l, n_heavy=n_heavy, donor_elems=de))
    rec.update(status="ok", metal=sp["metal"], cn=sp["cn"], metal_ox=sp["metal_ox"],
               total_charge=sp["total_charge"], hapto=hapto, ligands=ligs,
               denticities=sorted((l["denticity"] for l in ligs), reverse=True))
    rec["max_dent"] = rec["denticities"][0]
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("list")
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    items = []
    for ln in open(a.list):
        ln = ln.strip()
        if ln:
            r, s = ln.split(";", 1) if ";" in ln else ln.split("|", 1)
            items.append((r.strip(), s.strip()))
    if os.path.exists(a.out):
        raise SystemExit(a.out + " exists -- never overwrite")
    with ProcessPoolExecutor(max_workers=a.workers) as ex, open(a.out, "w") as fh:
        for rec in ex.map(one, items, chunksize=32):
            fh.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main()
