#!/usr/bin/env python3
"""eyever_check.py -- fingerprint of the WEDDELL instrument, a deliberate read-only copy of the
recipe in harness/loop.py eye_version() (eye.py, manifold_gate.py, weddell/detectors,
MANTA2/detectors, champion_best_hist, crystal count, eye-sharpness env knobs).  loop.py is not
imported because importing it runs the harness module code.  The value is compared with the
eyever_*.json stamps of the final readings (7f75025a34445ade).  Also prints the code-only part.
Run in the same environment as the eye (eye_env.sh).
Usage: eyever_check.py [STAMP_JSON ...]
"""
import hashlib
import json
import os
import sys
from pathlib import Path

M2 = Path.home() / "agent_workspace/MANTA2"
CCDC = M2 / "ccdc" / "clean_v2"
KNOBS = ("EYE_CN_TOL", "EYE_POLYA_ALL_POLYHEDRA",
         "DELFIN_EYE_NH_STEREO", "DELFIN_EYE_STEREO_G15", "DELFIN_EYE_COVALENT_BONDS",
         "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", "DELFIN_EYE_ON_LOCAL_GEOM", "DELFIN_EYE_LONE_PAIR",
         "DELFIN_EYE_THEORY_FOLD", "DELFIN_EYE_ISOMER_VALID_FRAME",
         "DELFIN_EYE_SMILES_CCDC", "DELFIN_EYE_TORN_LIGAND",
         "LOOP_SMILES_CCDC_BAND")


def hash_code(h):
    for f in ("eye.py", "manifold_gate.py"):
        try:
            h.update((M2 / "weddell" / f).read_bytes())
        except Exception:
            pass
    for root in (M2 / "weddell" / "detectors", M2 / "detectors"):
        for p in sorted(root.rglob("*.py")):
            try:
                h.update(p.read_bytes())
            except Exception:
                pass


def loop_stamp():
    h = hashlib.sha256()
    hash_code(h)
    for d in (M2 / "weddell" / "champion_best_hist.tsv", M2 / "champion_best_hist.tsv"):
        try:
            h.update(d.read_bytes())
        except Exception:
            pass
    n = len(list(CCDC.glob("*")))
    h.update(f"ccdc_n={n}".encode())
    for k in KNOBS:
        h.update(f"{k}={os.environ.get(k, '')}".encode())
    return h.hexdigest()[:16], n


def main():
    full, n = loop_stamp()
    hc = hashlib.sha256()
    hash_code(hc)
    out = {"eye_version": full, "ccdc_n": n, "code_only_sha": hc.hexdigest()[:16],
           "knobs": {k: os.environ.get(k, "") for k in KNOBS}}
    for s in sys.argv[1:]:
        try:
            out.setdefault("stamps", {})[os.path.basename(s)] = json.load(open(s)).get("eye_version")
        except Exception as e:
            out.setdefault("stamps", {})[os.path.basename(s)] = f"unreadable: {e}"
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
