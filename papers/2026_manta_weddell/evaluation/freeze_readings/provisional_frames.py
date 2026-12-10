"""provisional_frames.py -- frames per system and clean-frame share per tool on the provisional common set
(out/vorlaeufig, 22.11.2026): how much of '>= 1 clean frame' is the number of frames a tool emits."""
import json
import os

import numpy as np

V = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "vorlaeufig", "private", "fair_cache")
common = json.load(open(os.path.join(V, "fair_sets.json")))["common"]
print(f"{'tool':42s} {'n_read':>7s} {'frames med':>10s} {'mean':>7s} {'clean/frames':>12s} {'1 frame':>8s}")
for f in sorted(os.listdir(V)):
    if not f.startswith("fair_digest_"):
        continue
    D = json.load(open(os.path.join(V, f)))["sys"]
    ne, fr, one = [], [], 0
    for r in common:
        rec = D.get(r) or {}
        if rec.get("row") != "read":
            continue
        n = rec.get("nf") or rec.get("ne") or 0
        ne.append(n)
        if n:
            fr.append((rec.get("ncl") or 0) / n)
        one += n == 1
    ne = np.array(ne)
    print(f"{f[12:-5]:42s} {len(ne):7d} {np.median(ne):10.0f} {ne.mean():7.1f} {100*np.mean(fr):11.1f}% "
          f"{100*one/max(1,len(ne)):7.1f}%")
