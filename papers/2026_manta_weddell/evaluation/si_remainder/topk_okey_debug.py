"""Debug the top-k fingerprint hooks in the chelate-aware orbit space (final WEDDELL version).

Usage: python topk_okey_debug.py PKG_DIR EYEVER.json BATCH.txt REFCODE
Logs every _realized_okey call on a build frame (frame index, polyhedron, signs or not, key) and every
_crystal_okey call (polyhedron, key), and prints the detector's own ccdc_isomer_realized.
"""
import json
import os
import sys
from pathlib import Path

W = os.path.expanduser("~/agent_workspace/MANTA2/weddell")


def debug_okey():
    pkg, ever, batch, rc = sys.argv[1:5]
    E = json.load(open(ever))
    for k, v in list(E.items()) + list((E.get("eye_switches") or {}).items()):
        if isinstance(v, (str, int)) and (k.startswith("DELFIN_") or k.startswith("EYE_")):
            os.environ[k] = str(v)
    sys.path.insert(0, os.path.join(W, "detectors"))
    sys.path.insert(0, W)
    import find_isomer_coverage as ISO
    smi = next(l.split(";", 1)[1].strip() for l in open(batch) if l.startswith(rc + ";"))
    ids, log = {}, []
    op, oro, oco = ISO.parse_multiframe_xyz, ISO._realized_okey, ISO._crystal_okey
    onf = os.path.join(pkg, rc + "_ON.xyz")

    def p(path, *a, **k):
        fr = list(op(path, *a, **k))
        if str(path) == onf:
            ids.update({id(at): i for i, (_h, at) in enumerate(fr)})
        return fr

    def ro(atoms, mi, donors, geom_key, units, signs_nb=None, *r, **k):
        out = oro(atoms, mi, donors, geom_key, units, signs_nb, *r, **k)
        log.append(("frame" if id(atoms) in ids else "other", ids.get(id(atoms)), geom_key, signs_nb is not None,
                    str(out[0])[:80], round(out[1] / max(1, len(donors)), 3)))
        return out

    def co(*a, **k):
        v = oco(*a, **k)
        log.append(("CRYSTAL", None, a[1] if len(a) > 1 else None, None, str(v)[:80], None))
        return v
    ISO.parse_multiframe_xyz, ISO._realized_okey, ISO._crystal_okey = p, ro, co
    rec = ISO.analyse_complex(Path(onf), smi, ccdc_xyz=os.path.join(pkg, rc + "_CCDC.xyz"), valid_fkeys=None)
    print("realized:", rec.get("ccdc_isomer_realized"), "space:", rec.get("isomer_space"), "fp:", rec.get("ccdc_isomer_fp"))
    import collections
    print(collections.Counter((x[0], x[2], x[3]) for x in log))
    for x in [y for y in log if y[0] != "frame"][:10] + [y for y in log if y[0] == "frame" and y[3]][:5]:
        print(x)


if __name__ == "__main__":
    debug_okey()
