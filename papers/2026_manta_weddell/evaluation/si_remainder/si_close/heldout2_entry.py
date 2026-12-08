#!/usr/bin/env python3
"""heldout2_entry.py IN.json OUT.json -- the registry entry curated.heldout2_manta from heldout2_numbers.json
(26.11.2026).  Per scope (all, random, macrocycle, first held-out set for comparison): counts, the shares of the
scale section with their 95 % intervals, crystal isomer."""
import json
import sys

J = json.load(open(sys.argv[1]))
val = {}
for scope, d in J["scopes"].items():
    c, h, x = d["counts"], d["headline"]["all"], d["isomers"]
    v = {"molecules": c["molecules"], "built": c["built"], "timeout": c["timeout"], "oom": c["oom"],
         "empty": c["empty"], "read": c["read"], "unread_formula": c["unread_formula_mismatch"],
         "unread_no_verdict": c["unread_no_verdict"], "constructor_molecules": c["constructor_molecules"],
         "constructor_share_pct": round(c["constructor_share_pct_built"], 3)}
    for k in ("one_clean_pct_all", "one_clean_pct_read", "all_clean_pct_read", "hard_mean_pct", "hard_pooled_pct"):
        v[k] = h[k]["est"]
        v[k + "_ci95"] = [h[k]["lo"], h[k]["hi"]]
    v["crystal_isomer_pct"] = x["crystal_isomer_pct"]["est"]
    v["crystal_isomer_pct_ci95"] = [x["crystal_isomer_pct"]["lo"], x["crystal_isomer_pct"]["hi"]]
    v["crystal_determinable"] = x["n_crystal_determinable"]
    val[scope.replace("heldout2_", "")] = v
ent = {"value": val,
       "definition": "MANTA (frozen build c3189ce42) on the second held-out set (sealed lists LOCKBOX2, drawn 29.10.2026: all 1000, random 875, macrocycle class 125) and, for comparison with identical definitions, on the first held-out set (heldout1, 21 119 molecules), read from the ONE full-set reading by the final WEDDELL version (the reading of curated.freeze2_fullset, rows_RVF_canon_manta_freeze2_all_nt6). Definitions of the scale section imported from fullset_scale.py: per distinct molecule; one_clean = >= 1 frame without a hard finding (judge only, no metal-donor probe, so not the 'clean' of the six-tool comparison); all_clean = no hard frame; hard_mean = mean over read molecules of the hard-frame fraction; hard_pooled = hard frames / frames; crystal isomer on a valid frame per determinable molecule; *_all over every molecule of the list (not built or not read = not clean), *_read over read molecules; unread_formula = crystal with another sum formula (no verdict by design). 95 % percentile bootstrap over molecules (B 2000, seed 12).",
       "source": "agent_workspace PENDINGS_2026_11_24/si_close/heldout2_numbers.py (output heldout2_numbers.json, 24.11.2026) and heldout2_entry.py; lists agent_workspace/LOCKBOX2 (seals LOCKBOX2.sha256), opened once by FREEZE2_AUSWERTUNG/lockbox.sh on 16.11.2026",
       "status": "measured"}
json.dump(ent, open(sys.argv[2], "w"))
print(json.dumps(val["all"]))
