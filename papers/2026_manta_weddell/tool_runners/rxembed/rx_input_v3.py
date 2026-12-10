"""rx_input_v3.py IDS OUT_PREFIX [--stage1] [--workers N] -- the rxembed v3 input rule, fixed 15.11.2026 BEFORE any
v3 result (no choice by crystal agreement or by any build metric).

Rule: rxembed must build the SAME molecule as every other tool, in the form its README prefers ("Dative SMILES with
charged anionic ligands ... is preferred and covalent SMILES is accepted").  Per system, first candidate that passes:
  (i)  dative_from_own_split: rx_v3_lib.dative_from_spec of the spec the other tools got (DELFIN split_complex_smiles
       of Batch_v2; the Rasmussen spec only where rule R1 of fairness_v2/REPORT.md 4.4 switches -- ours invalid or a
       carbocation in a ligand, original valid and the same molecule);
  (ii) rasmussen_dative: the metal fragment of smiles_csd_api_fixed (Rasmussen et al., csd_smiles.csv, = SPEC jensen);
  (iii) batch_v2_covalent: our Batch_v2 SMILES as run before (accepted form).
A candidate passes when (a) it is strictly the Batch_v2 molecule (rx_v3_lib.strict_key: same heavy-atom graph incl.
metal-donor bonds, same H count on every heavy atom, same total H, same net charge) and (b) rxembed reads it
(parse + canonical metal graph + site count, rx_v3_lib.rx_sites, 60 s).  (iii) is taken as is.
Geometry list of the chosen input: rx_v3_lib.geometry_choice (every polyhedron of rxembed's register for its site
count; default when not determinable).

Stage 1 (--stage1): specs = the stored files the other tools got (stages_v2/specs_stage1_v2.jsonl, fairness_v2
out/s1_specs_orig.jsonl), R1 switches = fairness_v2/out/s1_r1_candidates.txt; the split is recomputed as a check
(spec_recomputed_same).  Otherwise (calib): specs computed with the same split (fv2lib.spec_record on the vendored
external_builders.py of the cluster converter, src7e22) and R1 evaluated as fairness_v2/make_choice.mc_candidates does.
Output: OUT_PREFIX.jsonl (one record per system, all checks), OUT_PREFIX.tsv (rid, source, geometry note, geometry
list, SMILES) for the runner.  Prints the counts.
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

import argparse
import collections
import json
import os
import signal
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
WS = _paper_path("", workspace=True)
FV2 = os.path.join(WS, "justus_batch/competitors/fairness_v2")
sys.path.insert(1, FV2)
import fv2lib  # noqa: E402

import rx_v3_lib as V  # noqa: E402

fv2lib.EB_PATH = os.path.join(WS, "KONKURRENZ_FAIRNESS_2026_11_15/eingabe_pruefung/src7e22/external_builders.py")
BATCH = os.path.join(WS, "SMILES2XYZ/Batch_v2.txt")
S1_OURS = os.path.join(WS, "justus_batch/competitors/stages_v2/specs_stage1_v2.jsonl")
S1_ORIG = os.path.join(FV2, "out/s1_specs_orig.jsonl")
S1_R1 = os.path.join(FV2, "out/s1_r1_candidates.txt")


class RxInTimeout(Exception):
    pass


def rxin_alarm(*_):
    raise RxInTimeout()


def rxin_common_ok(spec):
    """= bench_convert.bench_common_check (Architector/molSimplify/MeCoBi) is None."""
    if not spec or spec.get("status") != "ok":
        return False
    if any("radical_left" in l["flags"] for l in spec["ligands"]):
        return False
    return 0 <= spec["metal_ox"] <= 8


def rxin_has_carbocation(spec):
    """= fairness_v2/adjudicate_ox.adj_has_carbocation."""
    for l in spec["ligands"]:
        m = V.rxv3_parse_lig(l["smiles"])
        if m is None:
            continue
        for a in m.GetAtoms():
            if a.GetSymbol() == "C" and a.GetFormalCharge() > 0:
                return True
    return False


def rxin_spec_sig(spec):
    if not spec or spec.get("status") != "ok":
        return (spec or {}).get("status")
    return (spec["metal"], spec["metal_ox"], tuple(sorted((l["smiles"], tuple(l["coordList"]), l["charge"])
                                                          for l in spec["ligands"])))


def rxin_r1_switch(smi_b, ours, orig, orig_smi, formula):
    """fairness_v2/make_choice.mc_candidates for one system (used for calib; checked against the stage-1 list)."""
    if not orig or orig.get("status") != "ok":
        return False
    differ = fv2lib.ligand_keys(ours) != fv2lib.ligand_keys(orig) or ours["metal_ox"] != orig["metal_ox"] \
        if ours and ours.get("status") == "ok" else True
    if ours and ours.get("status") == "ok":
        if not differ or not rxin_has_carbocation(ours) or rxin_has_carbocation(orig):
            return False
    kb, ko = fv2lib.smiles_key(smi_b), fv2lib.smiles_key(orig_smi)
    if kb is None or ko is None or kb["skel"] != ko["skel"] or kb["charge"] != ko["charge"]:
        return False
    _, ks = fv2lib.spec_molecule(orig)
    if not fv2lib.same_molecule(ks, ko):
        return False
    fel, fq = fv2lib.formula_counts(formula)
    if fel is not None and fel.get("H", 0) != ko["nH"]:
        return False
    if ko["nH"] != kb["nH"]:
        return False
    if fq is not None and fel is not None and fq != ko["charge"]:
        return False
    return True


def rxin_rx_read(smi):
    signal.signal(signal.SIGALRM, rxin_alarm)
    try:
        signal.alarm(60)
        s = V.rx_sites(smi)
        signal.alarm(0)
        return s, None
    except RxInTimeout:
        return None, "timeout60"
    except Exception as e:  # noqa: BLE001
        signal.alarm(0)
        return None, "%s: %s" % (type(e).__name__, str(e)[:120])


def rxin_check(smi, key_b, loose_b):
    m = V.rxv3_parse_any(smi)
    if m is None:
        return {"parse": False}
    ks = V.strict_key(m)
    kl = fv2lib.molecule_key(m)
    out = {"parse": True, "strict_same": ks == key_b, "loose_same": fv2lib.same_molecule(kl, loose_b),
           "charge": ks[1], "nH": ks[2]}
    sites, err = rxin_rx_read(smi)
    out["rx_read"] = err is None
    if err:
        out["rx_error"] = err
    else:
        out["rx_sites"] = [{k: s[k] for k in ("sym", "q", "sites", "faces")} for s in sites]
        out["_sites"] = sites
    return out


def rxin_one(job):
    rid, smi_b, ours, orig, fixed, formula, r1_listed, stage1 = job
    rec = {"rid": rid}
    mb = V.rxv3_parse_any(smi_b)
    key_b, loose_b = V.strict_key(mb), fv2lib.molecule_key(mb)
    rec["batch_charge"], rec["batch_nH"] = key_b[1], key_b[2]
    orig_smi = fv2lib.metal_fragment(fixed) if fixed else None
    if stage1:
        recomputed = fv2lib.spec_record(rid, smi_b)
        rec["spec_recomputed_same"] = rxin_spec_sig(recomputed) == rxin_spec_sig(ours)
        r1_mine = rxin_r1_switch(smi_b, ours, orig, orig_smi, formula) if orig_smi else False
        rec["r1_reproduced"] = r1_mine == r1_listed
        use_orig = r1_listed
    else:
        ours = fv2lib.spec_record(rid, smi_b)
        if orig_smi:
            o_smi, _col = fv2lib.original_smiles({"fixed": fixed, "api": ""})
            orig = fv2lib.spec_record(rid, o_smi) if o_smi else None
        use_orig = rxin_r1_switch(smi_b, ours, orig, orig_smi, formula) if orig_smi else False
    spec = orig if use_orig else ours
    rec["split"] = "original_R1" if use_orig else "ours"
    rec["spec_ok"] = rxin_common_ok(spec)
    if not rec["spec_ok"]:
        rec["spec_bail"] = (spec or {}).get("bail") or ("ox_%s" % (spec or {}).get("metal_ox"))
    cands = []
    if rec["spec_ok"]:
        try:
            smi_i = V.dative_from_spec(spec)
            ci = rxin_check(smi_i, key_b, loose_b)
        except Exception as e:  # noqa: BLE001
            smi_i, ci = None, {"parse": False, "build_error": "%s: %s" % (type(e).__name__, str(e)[:120])}
        cands.append(("dative_from_own_split", smi_i, ci))
    else:
        cands.append(("dative_from_own_split", None, {"parse": False, "no_valid_spec": True}))
    if orig_smi:
        cands.append(("rasmussen_dative", orig_smi, rxin_check(orig_smi, key_b, loose_b)))
        rec["rasmussen_fragment_taken"] = orig_smi != fixed
    else:
        cands.append(("rasmussen_dative", None, {"parse": False, "no_fixed_smiles": True}))
    chosen = None
    for name, smi, chk in cands:
        rec[name] = {k: v for k, v in chk.items() if not k.startswith("_")}
        if chosen is None and smi and chk.get("parse") and chk.get("strict_same") and chk.get("rx_read"):
            chosen = (name, smi, chk.get("_sites"))
    if chosen is None:
        sites, err = rxin_rx_read(smi_b)
        rec["batch_v2_covalent"] = {"rx_read": err is None, "rx_error": err}
        chosen = ("batch_v2_covalent", smi_b, sites)
    rec["source"], rec["smiles"] = chosen[0], chosen[1]
    geoms, note = V.geometry_choice(chosen[2])
    rec["geometry"], rec["geometry_note"] = geoms, note
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ids")
    ap.add_argument("out_prefix")
    ap.add_argument("--stage1", action="store_true")
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    ids = [l.strip().split(";")[0] for l in open(a.ids) if l.strip()]
    want = set(ids)
    smi = {}
    for ln in open(BATCH):
        r, s = ln.rstrip("\n").split(";", 1)
        if r in want:
            smi[r] = s
    src = fv2lib.load_source(want)
    ours = fv2lib.load_jsonl(S1_OURS) if a.stage1 else {}
    orig = fv2lib.load_jsonl(S1_ORIG) if a.stage1 else {}
    r1 = {l.split(";")[0] for l in open(S1_R1) if l.strip()} if a.stage1 else set()
    jobs = []
    for r in ids:
        row = src.get(r, {})
        fixed = row.get("fixed") if fv2lib._ok(row.get("fixed")) else None
        jobs.append((r, smi[r], ours.get(r), orig.get(r), fixed, row.get("formula"), r in r1, a.stage1))
    cnt = collections.Counter()
    with Pool(a.workers) as pool, open(a.out_prefix + ".jsonl", "w") as fj, open(a.out_prefix + ".tsv", "w") as ft:
        for rec in pool.imap(rxin_one, jobs, chunksize=8):
            fj.write(json.dumps(rec) + "\n")
            ft.write("\t".join([rec["rid"], rec["source"], rec["geometry_note"],
                                ",".join(rec["geometry"] or ["default"]), rec["smiles"]]) + "\n")
            cnt["source " + rec["source"]] += 1
            cnt["geometry " + rec["geometry_note"].split("(")[0]] += 1
            cnt["split " + rec["split"]] += 1
            for name in ("dative_from_own_split", "rasmussen_dative"):
                c = rec.get(name, {})
                cnt["%s parse=%s strict=%s loose=%s rx_read=%s" % (name, c.get("parse"), c.get("strict_same"),
                                                                   c.get("loose_same"), c.get("rx_read"))] += 1
            if a.stage1:
                cnt["spec_recomputed_same=%s" % rec["spec_recomputed_same"]] += 1
                cnt["r1_reproduced=%s" % rec["r1_reproduced"]] += 1
    for k, v in sorted(cnt.items()):
        print("%6d  %s" % (v, k))


if __name__ == "__main__":
    main()
