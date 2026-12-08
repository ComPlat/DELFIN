#!/usr/bin/env python3
"""ci_per_molecule.py -- per-entry tables of the tool comparison, one per instrument, for the bootstrap figures.

    python data/ci_per_molecule.py identity   --dir D --ids IDS --eingabe TSV --batch BATCH --out X_ccdc_.csv TOOL...
    python data/ci_per_molecule.py conformers --ids IDS --batch BATCH --out X_ccdc_.csv RESULT.json [...]
    python data/ci_per_molecule.py eye        --ids IDS --batch BATCH --out X_ccdc_.csv TOOL=rows_RVF_x.json [...]
    python data/ci_per_molecule.py isomers    --ids IDS --batch BATCH --out X_ccdc_.csv TOOL=iso.jsonl [...]

One row per (entry, tool) for EVERY entry of IDS and every tool (intention to treat: an entry a tool did not
build or the eye did not read is a row with the failure value, never a missing row).  Columns: entry (refcode),
mol (12-hex hash of the RDKit canonical input SMILES from BATCH; repeat entries of one molecule share it), tool,
then the instrument's per-entry quantities.  figures/ci_comparison_figures.py collapses entries to molecules
(paired_bootstrap.collapse_by_molecule) and computes the intervals.

The tables carry refcodes and per-entry crystal readings: they are private.  The output name must contain
"_ccdc_" (gitignored everywhere) and must lie outside this repository; the script refuses otherwise.

Instruments (the private workspace; formats as of 11/12.11.2026):
  identity   MESSUNG_EXTERN/ident.py jsonl per tool (per_frame: E exact, C same connectivity, n no, f tool
             failure).  Base = entries with a valid reference (ref_ok in any tool), as auswerten.py.
             built, id_graph (>= 1 frame of the reference connectivity), id_exact, id_frames_graph /
             id_frames (frame level), id_k (>= 1 graph match among k frames drawn per entry with
             random.Random(f"{seed}|{rid}"), identical to auswerten.py), faithful (input graph == reference).
  conformers MESSUNG_KONFORMERE/konformere.py result json(s): frames, ndc (distinct clean frames), ndc_k
             (from k = 10 random frames, mean of 20 draws), cb_fine / cb_basin (ring-conformation
             combinations), cb_fine_k / cb_basin_k, niso (clean isomer groups).  Not built = 0.
  eye        rows_RVF_*.json (Weddell rows), filtered to IDS before anything is read from them: read (row with
             n_frames), frames, hard (hard frames), clean (>= 1 frame, no hard frame), one_clean (>= 1 frame
             without a hard finding), clean_k (probability that k = 3 random frames carry no hard finding,
             hypergeometric, frame-count neutral), hard_frac (hard / frames of the entry), valid (>= 1 frame and
             not ALARM_no_valid), eye_base (0 = the eye read the entry for no tool: instrument gap, excluded),
             cryst_noreading (built and read, no crystal-isomer reading), cryst_raw (crystal isomer
             built: 1/0, NaN = not determinable), cryst_itt (NaN only if no tool has a determinable reading for
             the entry; otherwise a tool without a determinable reading counts 0).
  isomers    MESSUNG_ISOMERE/lauf.py jsonl: ok (status ok), iso_default (fraction of Molassembler's
             default-shape stereoisomer set hit, metal level), iso_dominant (fraction for the tool's dominant
             shape combination), iso_complete (default set complete).  Status not ok (tool did not build,
             instrument time-out) = 0, i.e. failure; ok = 0 marks them for the complete-case sensitivity subset.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

NAN = float("nan")
TOOL_KEY = {"manta": "manta", "architector": "architector", "molsimplify": "molsimplify", "mace": "mace",
            "epic-mace": "mace", "mace_ext": "mace_ext", "rxembed": "rxembed", "molassembler": "molassembler"}


def norm_tool_name(name):
    k = name.strip().lower()
    return TOOL_KEY.get(k, k)


def guard_private_out(path):
    p = os.path.realpath(path)
    if "_ccdc_" not in os.path.basename(p):
        raise SystemExit(f"refused: output {path} must carry _ccdc_ in its name (private, gitignored)")
    if p.startswith(os.path.realpath(REPO) + os.sep):
        raise SystemExit(f"refused: output {path} lies inside the paper repository")
    os.makedirs(os.path.dirname(p) or ".", exist_ok=True)
    return p


def read_id_list(path):
    out, seen = [], set()
    for ln in open(path):
        s = ln.strip().replace("|", ";").split(";", 1)[0].strip()
        if s and s not in seen:
            seen.add(s)
            out.append(s)
    return out


def molecule_keys(ids, batch):
    """entry -> 12-hex hash of the canonical input SMILES (entries absent from BATCH map to 'entry:<id>')."""
    from per_molecule import canonical_smiles
    want, smi = set(ids), {}
    for ln in open(batch):
        p = ln.rstrip("\n").split(";", 1)
        if len(p) == 2 and p[0] in want:
            smi[p[0]] = p[1].strip()
    return {e: (hashlib.sha1(canonical_smiles(smi[e])[0].encode()).hexdigest()[:12] if e in smi else "entry:" + e)
            for e in ids}


def _csv_value(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    return v


def write_entry_table(path, ids, mk, per_tool, cols):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["entry", "mol", "tool"] + cols)
        for t, rows in per_tool.items():
            for e in ids:
                w.writerow([e, mk[e], t] + [_csv_value(rows[e].get(c)) for c in cols])
    print(f"wrote {path}: {len(ids)} entries x {len(per_tool)} tools, "
          f"{len(set(mk[e] for e in ids))} distinct molecules")


# --------------------------------------------------------------------------------------------- identity
def cmd_identity(a):
    ids = read_id_list(a.ids)
    faithful = set()
    for ln in open(a.eingabe):
        p = ln.rstrip("\n").split("\t")
        if p[0] != "rid" and len(p) > 4 and p[4] == "1":
            faithful.add(p[0])
    data = {}
    for t in a.tools:
        d = {}
        for ln in open(os.path.join(a.dir, f"{t}.jsonl")):
            if ln.strip():
                r = json.loads(ln)
                d[r["rid"]] = r
        data[t] = d
    refok = {r for t in a.tools for r, v in data[t].items() if v.get("ref_ok")}
    per_tool = {}
    for t in a.tools:
        rows = {}
        for e in ids:
            if e not in refok:
                rows[e] = dict(base=0)
                continue
            pf = (data[t].get(e) or {}).get("per_frame", "")
            g = [c in "EC" for c in pf]
            rnd = random.Random(f"{a.seed}|{e}")
            pick = rnd.sample(range(len(g)), min(a.k, len(g))) if g else []
            rows[e] = dict(base=1, faithful=int(e in faithful), built=int(any(c != "f" for c in pf)), id_graph=int(any(g)),
                           id_exact=int("E" in pf), id_frames_graph=sum(g), id_frames=len(g),
                           id_k=int(any(g[i] for i in pick)),
                           id_frac=(sum(g) / len(g) if g else NAN))
        per_tool[norm_tool_name(t)] = rows
    cols = ["base", "faithful", "built", "id_graph", "id_exact", "id_frames_graph", "id_frames", "id_k", "id_frac"]
    write_entry_table(guard_private_out(a.out), ids, molecule_keys(ids, a.batch), per_tool, cols)


# --------------------------------------------------------------------------------------------- conformers
def cmd_conformers(a):
    ids = read_id_list(a.ids)
    per_tool = {}
    for f in a.results:
        D = json.load(open(f))
        if set(D["ids"]) != set(ids):
            raise SystemExit(f"{f}: ids differ from {a.ids}")
        for t, R in D["res"].items():
            mol = R["mol"]
            rows = {}
            for e in ids:
                m = mol.get(e)
                if not m or not m.get("n"):
                    rows[e] = dict(built=0, frames=0, ndc=0, ndc_k=0, cb_fine=0, cb_basin=0, cb_fine_k=0,
                                   cb_basin_k=0, niso=0, ndc_frac10=NAN)
                    continue
                s = m.get("sub10") or [0, 0, 0, 0, 0, 0]
                rows[e] = dict(built=1, frames=m["n"], ndc=m["n_clean_distinct"], ndc_k=s[1],
                               cb_fine=m["combos"]["fine"], cb_basin=m["combos"]["basin"],
                               cb_fine_k=s[4], cb_basin_k=s[2], niso=m["n_iso_clean"],
                               ndc_frac10=10.0 * m["n_clean_distinct"] / m["n"])
            per_tool[norm_tool_name(t)] = rows
    cols = ["built", "frames", "ndc", "ndc_k", "cb_fine", "cb_basin", "cb_fine_k", "cb_basin_k", "niso", "ndc_frac10"]
    write_entry_table(guard_private_out(a.out), ids, molecule_keys(ids, a.batch), per_tool, cols)


# --------------------------------------------------------------------------------------------- eye
def cmd_eye(a):
    ids = read_id_list(a.ids)
    want = set(ids)
    rows_of = {}
    for spec in a.arms:
        t, p = spec.split("=", 1)
        allrows = json.load(open(p))
        rows_of[norm_tool_name(t)] = {r["refcode"]: r for r in allrows if r.get("refcode") in want}
        del allrows                                  # nothing outside IDS is kept or read further
    per_tool = {}
    for t, R in rows_of.items():
        rows = {}
        for e in ids:
            r = R.get(e) or {}
            read = r.get("n_frames") is not None
            nf = int(r.get("n_frames") or 0) if read else 0
            nh = int(r.get("n_hard_frames") or 0) if read else 0
            ci = r.get("ccdc_isomer_realized") if read else None
            kk = min(a.k, nf)
            # probability that k frames drawn at random (without replacement) carry no hard finding: exact
            # hypergeometric expectation, frame-count neutral like id_k / ndc_k (0 if nothing was read)
            clean_k = (math.comb(nf - nh, kk) / math.comb(nf, kk)) if (read and nf > 0) else 0.0
            rows[e] = dict(read=int(read), frames=nf, hard=nh, clean=int(read and nf > 0 and nh == 0),
                           clean_k=clean_k, one_clean=int(read and nh < nf),
                           hard_frac=(nh / nf if read and nf > 0 else NAN),
                           valid=int(read and nf > 0 and not r.get("ALARM_no_valid")),
                           cryst_raw=(NAN if ci is None else int(bool(ci))),
                           cryst_noreading=int(read and nf > 0 and ci is None))
        per_tool[t] = rows
    for e in ids:
        # entries the eye read for no tool at all are an instrument gap, not a tool failure: excluded (eye_base 0)
        anyread = any(per_tool[t][e]["read"] for t in per_tool)
        det = any(not math.isnan(per_tool[t][e]["cryst_raw"]) for t in per_tool)
        for t in per_tool:
            per_tool[t][e]["eye_base"] = int(anyread)
            v = per_tool[t][e]["cryst_raw"]
            per_tool[t][e]["cryst_itt"] = (NAN if not det else (0 if math.isnan(v) else v))
    cols = ["eye_base", "read", "frames", "hard", "hard_frac", "clean", "clean_k", "one_clean", "valid", "cryst_raw",
            "cryst_itt", "cryst_noreading"]
    write_entry_table(guard_private_out(a.out), ids, molecule_keys(ids, a.batch), per_tool, cols)


# --------------------------------------------------------------------------------------------- isomers
def cmd_isomers(a):
    ids = read_id_list(a.ids)
    per_tool = {}
    for spec in a.arms:
        t, p = spec.split("=", 1)
        d = {}
        for ln in open(p):
            try:
                r = json.loads(ln)
            except ValueError:
                continue
            d[r["rid"]] = r
        rows = {}
        for e in ids:
            r = d.get(e)
            if not r or r.get("status") != "ok":
                rows[e] = dict(ok=0, iso_default=0.0, iso_dominant=0.0, iso_complete=0)   # failure, not missing
                continue
            m = r["metal"]
            fd = m.get("frac_default")
            rows[e] = dict(ok=1, iso_default=(NAN if fd is None else fd),
                           iso_dominant=float(m.get("dominant_combo_frac") or 0.0),
                           iso_complete=(NAN if fd is None else int(fd == 1.0)))
        per_tool[norm_tool_name(t)] = rows
    cols = ["ok", "iso_default", "iso_dominant", "iso_complete"]
    write_entry_table(guard_private_out(a.out), ids, molecule_keys(ids, a.batch), per_tool, cols)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("identity", "conformers", "eye", "isomers"):
        s = sub.add_parser(name)
        s.add_argument("--ids", required=True)
        s.add_argument("--batch", required=True)
        s.add_argument("--out", required=True)
        if name == "eye":
            s.add_argument("--k", type=int, default=3, help="frames per draw of clean_k")
        if name == "identity":
            s.add_argument("--dir", required=True)
            s.add_argument("--eingabe", required=True)
            s.add_argument("--k", type=int, default=3)
            s.add_argument("--seed", type=int, default=7)
            s.add_argument("tools", nargs="+")
        elif name == "conformers":
            s.add_argument("results", nargs="+")
        else:
            s.add_argument("arms", nargs="+")
    a = ap.parse_args(argv)
    {"identity": cmd_identity, "conformers": cmd_conformers, "eye": cmd_eye, "isomers": cmd_isomers}[a.cmd](a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
