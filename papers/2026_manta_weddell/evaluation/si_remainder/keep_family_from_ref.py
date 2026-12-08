"""Keep one key family of a registry at a reference state (e.g. HEAD) while taking every other key from a new run.

Usage: python keep_family_from_ref.py NEW.json REF.json PREFIX [PREFIX ...]
Rewrites NEW.json in place (same format as si_analyses: sorted keys, indent=1, ensure_ascii=False): keys starting
with any PREFIX are removed and replaced by those of REF.json. Prints how many keys were dropped and restored.
"""
import json
import sys


def keep_family():
    new_p, ref_p, prefixes = sys.argv[1], sys.argv[2], tuple(sys.argv[3:])
    new, ref = json.load(open(new_p)), json.load(open(ref_p))
    dropped = [k for k in new if k.startswith(prefixes)]
    for k in dropped:
        del new[k]
    restored = {k: v for k, v in ref.items() if k.startswith(prefixes)}
    new.update(restored)
    json.dump(dict(sorted(new.items())), open(new_p, "w"), indent=1, ensure_ascii=False)
    print("dropped %d, restored %d" % (len(dropped), len(restored)))


if __name__ == "__main__":
    keep_family()
