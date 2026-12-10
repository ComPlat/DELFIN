"""make_sample.py OUTDIR [N_METAL] [N_ORG] -- fixed sample of the paired crystal floor for the interpreter check
(26.11.2026): of the crystals read in results/paired_floor_{metal,org}_gmap_F.jsonl, the first N_METAL (150) /
N_ORG (100) in md5("crystal-env-2026-11-26|" + refcode) order.  Writes OUTDIR/pool_{metal,org}.txt with the
original pool lines (pool_6000.txt / pool_org_2000.txt, "refcode|SMILES"), in pool order, so paired_floor.py reads
exactly what it read for the F files.  OUTDIR must be a _ccdc_ (gitignored) folder: refcodes of CSD crystals."""
import hashlib
import json
import os
import sys

R = os.path.expanduser("~/agent_workspace/MANTA2/results")
SALT = "crystal-env-2026-11-26|"


def main():
    out = sys.argv[1]
    nm = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    no = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    assert "_ccdc_" in out, "sample folder must carry _ccdc_ in its name"
    os.makedirs(out, exist_ok=True)
    for name, pool, n in (("metal", "pool_6000.txt", nm), ("org", "pool_org_2000.txt", no)):
        read = [json.loads(ln)["rc"] for ln in open(os.path.join(R, f"paired_floor_{name}_gmap_F.jsonl"))]
        pick = set(sorted(read, key=lambda r: hashlib.md5((SALT + r).encode()).hexdigest())[:n])
        lines = [ln for ln in open(os.path.join(R, pool))
                 if ln.strip() and not ln.startswith("#") and ln.split("|")[0].split()[0].strip() in pick]
        open(os.path.join(out, f"pool_{name}.txt"), "w").write("".join(lines))
        print(name, len(read), "read in F;", len(pick), "picked;", len(lines), "pool lines written")


if __name__ == "__main__":
    main()
