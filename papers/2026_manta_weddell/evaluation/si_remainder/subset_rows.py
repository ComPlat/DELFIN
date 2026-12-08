"""Write the rows of a WEDDELL reading restricted to a list of entry ids (private output, name must carry _ccdc_).

Usage: python subset_rows.py ROWS.json IDS.txt OUT_ccdc_.json
Used on the frozen full-build reading (rows_RVF_canon_manta_freeze2_all_nt6.json, 2.1 GB) to cut out the
6000 development-pool entries once, so that the analyses read 70 MB instead of 2 GB.
"""
import sys

import json


def main():
    src, ids_f, dst = sys.argv[1:4]
    if "_ccdc_" not in dst:
        sys.exit("output name must contain _ccdc_ (private, gitignored)")
    ids = {l.strip() for l in open(ids_f) if l.strip()}
    with open(src) as fh:
        rows = json.load(fh)  # stdlib: the readings carry NaN, which orjson rejects
    if isinstance(rows, dict):
        rows = list(rows.values())
    out = [r for r in rows if r.get("refcode") in ids]
    with open(dst, "w") as fh:
        json.dump(out, fh)
    print(f"{len(rows)} rows, {len(out)} kept of {len(ids)} ids, "
          f"{sum(1 for r in out if r.get('n_frames') is not None)} read")


if __name__ == "__main__":
    main()
