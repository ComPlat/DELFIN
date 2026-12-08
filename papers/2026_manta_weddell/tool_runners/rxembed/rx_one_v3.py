"""rx_one_v3.py RID SOURCE GEOMS GEOM_NOTE SMILES OUT_XYZ -- one system through rxembed 0.2.0 (9c0ba5a6) as shipped, v3
(15.11.2026, user decisions: dative input form, every geometry of the coordination number).

Differences to rx_one.py (v1/v2, covalent Batch_v2, default polyhedron only), nothing else changed:
* SMILES = the input rx_input_v3.py chose (SOURCE: dative_from_own_split | rasmussen_dative | batch_v2_covalent).
* GEOMS = comma list of rxembed polyhedron codes (every polyhedron of rxembed's register for the site count it reads,
  default first), or "default".  Each geometry is its own call rx.embed(rx.isomers(smiles, geometry=g)) -- the
  documented geometry= argument (rx.isomers takes a name, a code or a list; one call per code so that a geometry rxembed
  refuses, e.g. its 1000-arrangement cap, does not take the others with it; this is how MeCoBi and molSimplify get
  their geometries too).  "default" = rx.embed(rx.isomers(smiles)) exactly as v1.
* Every embedded species/conformer of every geometry goes into one multi-frame XYZ, comment
  "RID frameK <label> geom=<code> tool=rxembed" (archive format of the competitor runs).
Prints one JSON status line: rid, status ok|empty|fail, source, geometry, geometry_note, per_geom {code: n_frames},
geom_time_s {code: s}, geom_errors {code: message}, n_frames, n_species_failed, time_s.  The caller enforces the wall limit (21600 s).
"""
import json
import os
import sys
import tempfile
import time

import rxembed as rx


def rx3_frames(res, td, tag):
    members = list(res) if isinstance(res, list) else [res]
    paths = []
    for k, m in enumerate(members):
        if hasattr(m, "ids") and not m.ids:
            continue
        p = m.dump(os.path.join(td, f"{tag}_sp{k}.xyz"))  # one file per species (an EnsembleSet member)
        paths.extend(p if isinstance(p, list) else [p])
    frames = []
    for p in paths:
        label = os.path.basename(p)[:-4]
        lines = open(p).read().splitlines()
        i = 0
        while i < len(lines):
            n = int(lines[i])
            frames.append((label, lines[i + 2:i + 2 + n]))
            i += 2 + n
    return frames, len(getattr(res, "errors", []) or [])


def main():
    rid, source, geoms_arg, note, smi, out = sys.argv[1:7]
    t0 = time.time()
    geoms = None if geoms_arg == "default" else geoms_arg.split(",")
    rec = {"rid": rid, "status": "fail", "source": source, "geometry": geoms_arg, "geometry_note": note}
    frames, per_geom, errs, n_failed, gtime = [], {}, {}, 0, {}
    try:
        with tempfile.TemporaryDirectory() as td:
            for g in (geoms or [None]):
                code = g or "default"
                tg = time.time()
                try:
                    sset = rx.isomers(smi) if g is None else rx.isomers(smi, geometry=g)
                    res = rx.embed(sset)  # README "Metal Complexes": every isomer
                    fr, nf = rx3_frames(res, td, code)
                    n_failed += nf
                    per_geom[code] = len(fr)
                    frames.extend((lab + " geom=" + code, atoms) for lab, atoms in fr)
                except Exception as e:  # noqa: BLE001 -- every failed geometry is a result, named
                    per_geom[code] = 0
                    errs[code] = f"{type(e).__name__}: {str(e)[:300]}"
                gtime[code] = round(time.time() - tg, 2)
        rec.update(per_geom=per_geom, geom_time_s=gtime, geom_errors=errs, n_species_failed=n_failed)
        if frames:
            with open(out + ".part", "w") as fh:
                for k, (label, atoms) in enumerate(frames):
                    fh.write(f"{len(atoms)}\n{rid} frame{k} {label} tool=rxembed\n" + "\n".join(atoms) + "\n")
            os.replace(out + ".part", out)
            rec.update(status="ok", n_frames=len(frames))
        else:
            rec.update(status="fail" if errs else "empty", n_frames=0,
                       error="; ".join(f"{k}: {v}" for k, v in errs.items())[:600])
    except Exception as e:  # noqa: BLE001
        rec.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    rec["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
