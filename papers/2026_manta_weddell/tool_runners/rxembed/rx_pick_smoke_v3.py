"""rx_pick_smoke_v3.py S1_V3_TSV V1_STATUS OUT_TSV -- the 30-system stage-1 smoke of the v3 run (server), picked
WITHOUT any v3 result: 10 per input source (dative_from_own_split / rasmussen_dative / batch_v2_covalent), among the
systems the covalent v1 run (rxembed_s1) finished in under 300 s (so the smoke ends in reasonable time; that time is
the only criterion), spread over the geometry notes, random.Random(20261115).  Writes the input lines (same format
as the run input) to OUT_TSV."""
import collections
import json
import random
import sys

tsv, v1, out = sys.argv[1:4]
t1 = {}
for ln in open(v1):
    try:
        r = json.loads(ln)
    except Exception:  # noqa: BLE001
        continue
    if r.get("time_s") is not None and r.get("status") in ("ok", "fail", "empty"):
        t1[r["rid"]] = r["time_s"]
rows = [ln.rstrip("\n").split("\t") for ln in open(tsv)]
by = collections.defaultdict(lambda: collections.defaultdict(list))
for f in rows:
    if t1.get(f[0], 1e9) < 300:
        by[f[1]][f[2]].append(f)
rng = random.Random(20261115)
pick = []
for src in ("dative_from_own_split", "rasmussen_dative", "batch_v2_covalent"):
    notes = sorted(by[src])
    got, k = [], 0
    pools = {n: sorted(by[src][n]) for n in notes}
    for n in notes:
        rng.shuffle(pools[n])
    while len(got) < 10 and any(pools.values()):
        n = notes[k % len(notes)]
        if pools[n]:
            got.append(pools[n].pop())
        k += 1
    pick += got
    print(src, len(got), sorted(collections.Counter(f[2] for f in got).items()))
with open(out, "w") as fh:
    for f in pick:
        fh.write("\t".join(f) + "\n")
