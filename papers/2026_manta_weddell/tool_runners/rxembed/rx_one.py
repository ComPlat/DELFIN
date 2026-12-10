"""rx_one.py RID SMILES OUT_XYZ -- one system through rxembed exactly as shipped (rx.embed(rx.isomers(smiles)) = every isomer, defaults, fixed
default seed), every embedded species/conformer into one multi-frame XYZ in the competitor archive format
("RID frameK <label> tool=rxembed").  Prints one JSON status line.  The caller enforces the wall limit."""
import json
import os
import sys
import tempfile
import time

import rxembed as rx


def main():
    rid, smi, out = sys.argv[1], sys.argv[2], sys.argv[3]
    t0 = time.time()
    rec = {"rid": rid, "status": "fail"}
    try:
        res = rx.embed(rx.isomers(smi))  # README "Metal Complexes": every isomer
        members = list(res) if isinstance(res, list) else [res]
        frames = []
        with tempfile.TemporaryDirectory() as td:
            paths = []
            for k, m in enumerate(members):
                if hasattr(m, "ids") and not m.ids:
                    continue
                p = m.dump(os.path.join(td, f"sp{k}.xyz"))  # one file per species (an EnsembleSet member)
                paths.extend(p if isinstance(p, list) else [p])
            for p in paths:
                label = os.path.basename(p)[:-4]
                lines = open(p).read().splitlines()
                i = 0
                while i < len(lines):
                    n = int(lines[i])
                    frames.append((label, lines[i + 2:i + 2 + n]))
                    i += 2 + n
        errs = len(getattr(res, "errors", []) or [])
        if frames:
            with open(out + ".part", "w") as fh:
                for k, (label, atoms) in enumerate(frames):
                    fh.write(f"{len(atoms)}\n{rid} frame{k} {label} tool=rxembed\n" + "\n".join(atoms) + "\n")
            os.replace(out + ".part", out)
            rec.update(status="ok", n_frames=len(frames), n_species_failed=errs)
        else:
            rec.update(status="empty", n_species_failed=errs)
    except Exception as e:  # noqa: BLE001 -- every failure is a result, named
        rec.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    rec["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
