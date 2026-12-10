"""compare_verdict.py NEW_JSONL REF_JSONL -- per id, a 02_nachurteil.py result against the original: same hard types,
same n_hard, same soft types and n_soft?  Prints counts and up to 10 differing cases as finding types only."""
import collections
import json
import sys


def cu_load(p):
    return {r["id"]: r for r in (json.loads(ln) for ln in open(p) if ln.strip())}


def main():
    new, ref = cu_load(sys.argv[1]), cu_load(sys.argv[2])
    ids = sorted(set(new) & set(ref))
    c = collections.Counter()
    ex = []
    for i in ids:
        a, b = new[i], ref[i]
        if "fehler" in a or "fehler" in b:
            c["error_new" if "fehler" in a else "error_ref"] += 1
            continue
        c["flag_same" if (a["n_hard"] > 0) == (b["n_hard"] > 0) else "flag_diff"] += 1
        sh = a["hard_types"] == b["hard_types"] and a["n_hard"] == b["n_hard"]
        ss = a["soft_types"] == b["soft_types"] and a["n_soft"] == b["n_soft"]
        c["hard_same" if sh else "hard_diff"] += 1
        c["soft_same" if ss else "soft_diff"] += 1
        if not (sh and ss):
            ex.append({"hard": [a["hard_types"], b["hard_types"]], "n_hard": [a["n_hard"], b["n_hard"]],
                       "soft_new_only": sorted(set(a["soft_types"]) - set(b["soft_types"])),
                       "soft_ref_only": sorted(set(b["soft_types"]) - set(a["soft_types"])),
                       "n_soft": [a["n_soft"], b["n_soft"]]})
    print("ids", len(ids), "missing_in_new", len(set(ref) - set(new)), dict(c))
    for e in ex[:10]:
        print(json.dumps(e))


if __name__ == "__main__":
    main()
