#!/usr/bin/env python3
"""mace_isomers.py -- isomers that epic-MACE builds against those MANTA builds, on the comparison set
(500 entries of the development pool), inside epic-MACE's domain (octahedral and square-planar centres:
its bench report class != not_expressible, as data/build_paper_data.py `admissible`).

Both tools' frames are read by the same WEDDELL version, the FINAL one (rows_RVBF4_bench_manta_frozen.json with MANTA frames of the frozen build, rows_RVBF4_bench_mace.json; copy of PAPER_CI/mace_isomers.py of 12.11.2026, 23.11.2026).
The rows carry per system the count of distinct coordination isomers realised on a valid frame AND
inside the expected set (n_isomers_built) and the size of the expected set (n_isomers_theory, from the
input graph on the polyhedron gate of the system, so it can differ between the tools: equal for
theory_same_entries of the compared entries; sums of the expected set use MANTA's); per-isomer keys of the built frames are not in the rows, so the
comparison is by count (a larger count means at least that many isomers the other tool lacks) plus
the crystal's own isomer (ccdc_isomer_realized), which is a set-level check on one named isomer.
Also epic-MACE's own enumeration count (n_stereoisomers_no_enantiomers of its report) against the
expected set.

Per molecule (data/per_molecule.py: canonical SMILES; a molecule = mean over its compared entries, i.e.
weight 1/|entries|; classification on these means gives integer molecule counts), per entry
as secondary. Only aggregates are printed.

usage: mace_isomers.py DRAFT_DIR OUT.json
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

draft, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, str(Path(draft) / "data"))
import per_molecule as PM  # noqa: E402

FZ = Path.home() / "agent_workspace/MANTA2/results"   # 23.11.2026: final-version bench readings RVBF4
B = Path.home() / "agent_workspace/MANTA2/bench_competitors"
POOL = Path.home() / "agent_workspace/MANTA2/results/pool_6000.txt"

RD = {"manta": "RVBF4_bench_manta_frozen", "mace": "RVBF4_bench_mace"}   # MANTA: frames of the frozen build
ev = {t: json.load(open(FZ / f"eyever_{RD[t]}.json")).get("eye_version") for t in ("manta", "mace")}
R = {t: {r["refcode"]: r for r in json.load(open(FZ / f"rows_{RD[t]}.json"))} for t in ("manta", "mace")}
members = [r["refcode"] for r in csv.DictReader(open(B / "bench_members.csv"))]
rep = {r["refcode"]: r for r in csv.DictReader(open(B / "mace_bench/report_paper_systems.csv"))}
pool = {}
for ln in open(POOL):
    ln = ln.strip()
    if ln:
        rc, smi = ln.split("|", 1)
        pool[rc] = smi
mol_of, _groups, _m, _c = PM.molecule_map({rc: pool[rc] for rc in members})

dom = [rc for rc in members if (rep.get(rc) or {}).get("class") not in (None, "not_expressible")]


def iso(t, rc):
    r = R[t].get(rc) or {}
    th, bu = r.get("n_isomers_theory"), r.get("n_isomers_built")
    if not (isinstance(th, int) and th > 0 and isinstance(bu, (int, float))):
        return None
    return th, min(bu, th)


cmp_ = [rc for rc in dom if iso("manta", rc) and iso("mace", rc)]
theory_same = sum(1 for rc in cmp_ if iso("manta", rc)[0] == iso("mace", rc)[0])
mace_not_read = [rc for rc in dom if not iso("mace", rc)]
w = PM.molecule_weights(cmp_, mol_of)


def wsum(rcs, weights):
    return round(sum(weights[rc] for rc in rcs), 1)


cls = defaultdict(list)
for rc in cmp_:
    a, b = iso("manta", rc)[1], iso("mace", rc)[1]
    cls["manta_more" if a > b else ("mace_more" if b > a else "equal")].append(rc)
eq_full = [rc for rc in cls["equal"] if iso("manta", rc)[1] == iso("manta", rc)[0]]

# crystal isomer on a valid frame, where both readings can tell
cx = [rc for rc in cmp_ if isinstance(R["manta"][rc].get("ccdc_isomer_realized"), bool)
      and isinstance(R["mace"][rc].get("ccdc_isomer_realized"), bool)]
wx = PM.molecule_weights(cx, mol_of)
cx_m = [rc for rc in cx if R["manta"][rc]["ccdc_isomer_realized"]]
cx_c = [rc for rc in cx if R["mace"][rc]["ccdc_isomer_realized"]]
cx_only_m = [rc for rc in cx if R["manta"][rc]["ccdc_isomer_realized"] and not R["mace"][rc]["ccdc_isomer_realized"]]
cx_only_c = [rc for rc in cx if R["mace"][rc]["ccdc_isomer_realized"] and not R["manta"][rc]["ccdc_isomer_realized"]]

# MACE's own enumeration (report) vs the expected set
en = []
for rc in cmp_:
    s = (rep[rc].get("n_stereoisomers_no_enantiomers") or "").strip()
    if s.isdigit():
        en.append((rc, int(s), iso("manta", rc)[0]))
we = PM.molecule_weights([x[0] for x in en], mol_of)

res = {
    "eye_versions": ev, "same_eye": len(set(ev.values())) == 1,
    "set_entries": len(members), "domain_entries": len(dom),
    "domain_molecules": len({mol_of[rc] for rc in dom}),
    "domain_mace_not_read_entries": len(mace_not_read),
    "cmp_entries": len(cmp_), "cmp_molecules": wsum(cmp_, w), "theory_same_entries": theory_same,
    "manta_more_mol": wsum(cls["manta_more"], w), "mace_more_mol": wsum(cls["mace_more"], w),
    "equal_mol": wsum(cls["equal"], w), "equal_complete_mol": wsum(eq_full, w),
    "manta_more_entries": len(cls["manta_more"]), "mace_more_entries": len(cls["mace_more"]),
    "equal_entries": len(cls["equal"]),
    "sum_theory_mol": round(sum(w[rc] * iso("manta", rc)[0] for rc in cmp_), 1),
    "sum_built_manta_mol": round(sum(w[rc] * iso("manta", rc)[1] for rc in cmp_), 1),
    "sum_built_mace_mol": round(sum(w[rc] * iso("mace", rc)[1] for rc in cmp_), 1),
    "excess_manta_mol": round(sum(w[rc] * (iso("manta", rc)[1] - iso("mace", rc)[1]) for rc in cls["manta_more"]), 1),
    "excess_mace_mol": round(sum(w[rc] * (iso("mace", rc)[1] - iso("manta", rc)[1]) for rc in cls["mace_more"]), 1),
    "crystal_cmp_mol": wsum(cx, wx), "crystal_manta_mol": wsum(cx_m, wx), "crystal_mace_mol": wsum(cx_c, wx),
    "crystal_only_manta_mol": wsum(cx_only_m, wx), "crystal_only_mace_mol": wsum(cx_only_c, wx),
    "enum_mol": wsum([x[0] for x in en], we),
    "enum_eq_theory_mol": wsum([x[0] for x in en if x[1] == x[2]], we),
    "enum_gt_theory_mol": wsum([x[0] for x in en if x[1] > x[2]], we),
    "enum_lt_theory_mol": wsum([x[0] for x in en if x[1] < x[2]], we),
}
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))

# --- per molecule as one unit: mean built count over its compared entries, then classify (integer counts)
byM = defaultdict(list)
for rc in cmp_:
    byM[mol_of[rc]].append(rc)
mc = defaultdict(int)
for m, rcs in byM.items():
    a = sum(iso("manta", rc)[1] for rc in rcs) / len(rcs)
    b = sum(iso("mace", rc)[1] for rc in rcs) / len(rcs)
    th = sum(iso("manta", rc)[0] for rc in rcs) / len(rcs)
    mc["manta_more" if a > b + 1e-9 else ("mace_more" if b > a + 1e-9 else "equal")] += 1
    if abs(a - b) < 1e-9 and abs(a - th) < 1e-9:
        mc["equal_complete"] += 1
mc["molecules"] = len(byM)
# domain molecules whose epic-MACE output has no reading (no frame / timeout) while MANTA's has
nr = {mol_of[rc] for rc in mace_not_read if iso("manta", rc)} - set(byM)
mc["mace_unread_manta_read"] = len(nr)
res["per_molecule_unit"] = dict(mc)
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res["per_molecule_unit"], indent=1))

# --- review 12.11.: the whole domain (molecules without a reading of one tool count 0 built isomers for it),
# isomers outside the expected set (n_isomers_extra) and the margins by which one tool leads
domM = defaultdict(list)
for rc in dom:
    domM[mol_of[rc]].append(rc)
acc = defaultdict(int)
tot = {"manta": 0.0, "mace": 0.0, "theory": 0.0}
for m, rcs in domM.items():
    rm = [rc for rc in rcs if iso("manta", rc)]
    rk = [rc for rc in rcs if iso("mace", rc)]
    acc[("manta_read" if rm else "manta_unread") + "_" + ("mace_read" if rk else "mace_unread")] += 1
    for t, rr in (("manta", rm), ("mace", rk)):
        tot[t] += sum(iso(t, rc)[1] for rc in rr) / len(rr) if rr else 0.0
    rt = rm or rk
    if rt:
        tot["theory"] += sum(iso("manta" if rm else "mace", rc)[0] for rc in rt) / len(rt)


def extra_sum(t):
    return round(sum(w[rc] * (R[t][rc].get("n_isomers_extra") or 0) for rc in cmp_), 1)


res["review"] = {"domain_molecules": len(domM), "accounting": dict(acc),
                 "domain_sum_built_manta": round(tot["manta"], 1), "domain_sum_built_mace": round(tot["mace"], 1),
                 "domain_sum_theory_read": round(tot["theory"], 1),
                 "extra_outside_expected_manta": extra_sum("manta"), "extra_outside_expected_mace": extra_sum("mace"),
                 "lead_margin_manta": res["excess_manta_mol"], "lead_margin_mace": res["excess_mace_mol"]}
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res["review"], indent=1))
