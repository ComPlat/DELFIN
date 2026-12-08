"""Census of the non-eta labels in the mixed hapto systems of the frozen build."""
import collections
import json
import os
import re
import sys

S = json.load(open(sys.argv[1]))
A = sys.argv[2]
shape = collections.Counter()
examples = collections.defaultdict(list)
pos = collections.Counter()  # position of the first non-eta frame in emitted order
for r in S["mixed_refcodes"]:
    labs = []
    with open(os.path.join(A, r + ".xyz"), encoding="utf-8", errors="replace") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            h = h.strip()
            if not h:
                continue
            n = int(h)
            c = fh.readline().split()
            labs.append(c[2] if len(c) > 2 else "")
            for _ in range(n):
                fh.readline()
    for x in labs:
        if x.startswith("η"):
            continue
        # constructor labels start with a polyhedron code (OC-6, SP-4, T-4, TBP-5, SPY-5, ...)
        k = "polyhedron-prefixed" if re.match(r"^(OC|SP|T|TBP|SPY|TPR|PBP|CU|SAPR|DD|L|TP|TS|TPY)-\d", x) else "other"
        shape[k] += 1
        if len(examples[k]) < 15 and x not in examples[k]:
            examples[k].append(x)
print(dict(shape))
for k, v in examples.items():
    print(k, v)
