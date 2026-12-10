#!/usr/bin/env python
"""Cut a held-out list into shards of 250 systems, each with its own spec file.

    make_shards_competitors.py LIST.txt SPECS.jsonl OUTDIR [--size 250] [--first N] [--skip N]

LIST keeps its order (heldout_20k.txt / heldout_extra.txt are already stratified-interleaved,
so contiguous shards are mixed); --skip/--first cut a block (e.g. the extra list in blocks of
10 000: --skip 0 --first 10000 -> block 0).  Writes OUTDIR/shard_NNNN.txt (REFCODE;SMILES),
OUTDIR/specs_NNNN.jsonl (the spec lines of exactly those refcodes, same order),
OUTDIR/manifest.json (sha256 of every file, n, source list sha256) and OUTDIR/SHA256SUMS.
OUTDIR must not exist.  CCDC-derived content: private bundle only.
"""
import argparse
import hashlib
import json
import os


def shards_sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("list")
    ap.add_argument("specs")
    ap.add_argument("outdir")
    ap.add_argument("--size", type=int, default=250)
    ap.add_argument("--skip", type=int, default=0)
    ap.add_argument("--first", type=int, default=0)
    a = ap.parse_args()
    if os.path.exists(a.outdir):
        raise SystemExit(a.outdir + " exists -- never overwrite")
    lines = [l.rstrip("\n") for l in open(a.list) if l.strip()]
    lines = lines[a.skip:]
    if a.first:
        lines = lines[:a.first]
    spec = {}
    for l in open(a.specs):
        spec[json.loads(l)["refcode"]] = l if l.endswith("\n") else l + "\n"
    missing = [l.split(";", 1)[0] for l in lines if l.split(";", 1)[0] not in spec]
    if missing:
        raise SystemExit("%d refcodes without spec, e.g. %s" % (len(missing), missing[:5]))
    os.makedirs(a.outdir)
    man = {"source_list": os.path.basename(a.list), "source_sha256": shards_sha(a.list),
           "specs": os.path.basename(a.specs), "specs_sha256": shards_sha(a.specs),
           "skip": a.skip, "first": a.first, "size": a.size, "n_lines": len(lines),
           "shards": []}
    sums = []
    for k in range(0, len(lines), a.size):
        i = k // a.size
        part = lines[k:k + a.size]
        sp = os.path.join(a.outdir, "shard_%04d.txt" % i)
        jp = os.path.join(a.outdir, "specs_%04d.jsonl" % i)
        open(sp, "w").write("\n".join(part) + "\n")
        open(jp, "w").write("".join(spec[l.split(";", 1)[0]] for l in part))
        man["shards"].append({"shard": i, "n": len(part), "sha256": shards_sha(sp),
                              "specs_sha256": shards_sha(jp)})
        sums += ["%s  %s" % (shards_sha(sp), os.path.basename(sp)),
                 "%s  %s" % (shards_sha(jp), os.path.basename(jp))]
    man["n_shards"] = len(man["shards"])
    json.dump(man, open(os.path.join(a.outdir, "manifest.json"), "w"), indent=1)
    open(os.path.join(a.outdir, "SHA256SUMS"), "w").write("\n".join(sums) + "\n")
    print("%s: %d systems in %d shards" % (a.outdir, len(lines), man["n_shards"]))


if __name__ == "__main__":
    main()
