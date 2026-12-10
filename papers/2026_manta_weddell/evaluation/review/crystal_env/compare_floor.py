"""compare_floor.py NEW_JSONL REF_JSONL -- per crystal, a paired_floor.py reading against a reference reading
(e.g. delfin env vs the base-python F file): same flag (n_hard > 0)?  same hard / soft finding types and counts?
same n_findings, realism_score, graph_map?  Prints counts and, for differing crystals, only the finding types
(no refcodes)."""
import collections
import json
import sys


def cf_load(p):
    return {r["rc"]: r for r in (json.loads(ln) for ln in open(p) if ln.strip())}


def main():
    new, ref = cf_load(sys.argv[1]), cf_load(sys.argv[2])
    common = sorted(set(new) & set(ref))
    c = collections.Counter()
    ex = []
    for rc in common:
        a, b = new[rc], ref[rc]
        if "error" in a or "error" in b:
            c["error_either"] += 1
            continue
        fa, fb = a["n_hard"] > 0, b["n_hard"] > 0
        c["flag_same" if fa == fb else "flag_diff"] += 1
        same_hard = a["hard_types"] == b["hard_types"]
        same_soft = a["soft_types"] == b["soft_types"]
        same_rest = (a["n_findings"] == b["n_findings"] and a.get("realism_score") == b.get("realism_score")
                     and a.get("graph_map") == b.get("graph_map"))
        c["hard_types_same" if same_hard else "hard_types_diff"] += 1
        c["soft_types_same" if same_soft else "soft_types_diff"] += 1
        c["nfind_score_gmap_same" if same_rest else "nfind_score_gmap_diff"] += 1
        if not (same_hard and same_soft and same_rest):
            ex.append({"flag_new": fa, "flag_ref": fb,
                       "hard_only_new": {k: v for k, v in a["hard_types"].items() if b["hard_types"].get(k) != v},
                       "hard_only_ref": {k: v for k, v in b["hard_types"].items() if a["hard_types"].get(k) != v},
                       "soft_only_new": {k: v for k, v in a["soft_types"].items() if b["soft_types"].get(k) != v},
                       "soft_only_ref": {k: v for k, v in b["soft_types"].items() if a["soft_types"].get(k) != v},
                       "nfind": [a["n_findings"], b["n_findings"]],
                       "score": [a.get("realism_score"), b.get("realism_score")]})
    print("common", len(common), "new_only", len(set(new) - set(ref)), "ref_only_in_new_set", 0)
    print(dict(c))
    print("flagged new", sum(new[r]["n_hard"] > 0 for r in common if "error" not in new[r]),
          "flagged ref", sum(ref[r]["n_hard"] > 0 for r in common if "error" not in ref[r]))
    for e in ex[:15]:
        print(json.dumps(e))


if __name__ == "__main__":
    main()
