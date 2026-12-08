"""auswerten.py -- summary of the external identity check per tool (11.11.2026).

    auswerten.py DIR IDS EINGABE_TSV TOOL [TOOL ...] [--k 3] [--boot 2000] [--seed 7]

DIR holds <tool>.jsonl from ident.py (with per_frame strings: E exact, C graph, n no, f tool failure).  Denominator
for "per molecule" = all ids with a valid reference; a molecule a tool did not build counts as a miss.  Reported, each
with a 95 % percentile bootstrap interval over molecules:
  mol_graph  : share of molecules with >= 1 frame of the reference graph
  mol_exact  : share with >= 1 frame of the reference SMILES
  frame_graph: share of checked frames with the reference graph (molecule-level bootstrap)
  k_graph    : share of molecules with >= 1 graph match among k frames drawn at random per molecule (fixed seed,
               the same draw rule for every tool; molecules with fewer than k frames use all of them)
Also on the "faithful" subset (input graph == reference graph, EINGABE_TSV column input_eq_ref_conn == 1).
"""
import argparse
import json
import random
from statistics import mean


def ausw_load(path):
    out = {}
    for ln in open(path):
        if ln.strip():
            r = json.loads(ln)
            out[r["rid"]] = r
    return out


def ausw_boot(vals, n, seed):
    rnd = random.Random(seed)
    m = len(vals)
    if m == 0:
        return (float("nan"),) * 3
    est = []
    for _ in range(n):
        s = [vals[rnd.randrange(m)] for _ in range(m)]
        est.append(ausw_ratio(s))
    est.sort()
    return ausw_ratio(vals), est[int(0.025 * n)], est[int(0.975 * n) - 1]


def ausw_ratio(pairs):
    num = sum(p[0] for p in pairs)
    den = sum(p[1] for p in pairs)
    return num / den if den else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("ids")
    ap.add_argument("eingabe")
    ap.add_argument("tools", nargs="+")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    ids = [ln.strip() for ln in open(a.ids) if ln.strip()]
    faithful = set()
    for ln in open(a.eingabe):
        p = ln.rstrip("\n").split("\t")
        if p[0] != "rid" and len(p) > 4 and p[4] == "1":
            faithful.add(p[0])
    data = {t: ausw_load(f"{a.dir}/{t}.jsonl") for t in a.tools}
    refok = {r for t in a.tools for r, v in data[t].items() if v.get("ref_ok")}
    base = [r for r in ids if r in refok]
    for name, subset in (("all", base), ("faithful", [r for r in base if r in faithful])):
        print(f"## {name}: {len(subset)} molecules with a valid reference")
        print(f"{'tool':14s} {'built':>6s} {'mol_graph':>22s} {'mol_exact':>22s} {'frame_graph':>22s} "
              f"{'k'+str(a.k)+'_graph':>22s} {'frames/mol':>10s}")
        for t in a.tools:
            d = data[t]
            mg, me, fg, kg, nfr = [], [], [], [], []
            for r in subset:
                pf = (d.get(r) or {}).get("per_frame", "")
                g = [c in "EC" for c in pf]
                mg.append((int(any(g)), 1))
                me.append((int("E" in pf), 1))
                fg.append((sum(g), len(g)))
                rnd = random.Random(f"{a.seed}|{r}")
                pick = rnd.sample(range(len(g)), min(a.k, len(g))) if g else []
                kg.append((int(any(g[i] for i in pick)), 1))
                if pf:
                    nfr.append(len(pf))
            built = len(nfr)
            cols = []
            for vals in (mg, me, fg, kg):
                v, lo, hi = ausw_boot(vals, a.boot, a.seed)
                cols.append(f"{100*v:5.1f} [{100*lo:5.1f},{100*hi:5.1f}]")
            fpm = mean(nfr) if nfr else 0.0
            print(f"{t:14s} {built:6d} " + " ".join(f"{c:>22s}" for c in cols) + f" {fpm:10.1f}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
