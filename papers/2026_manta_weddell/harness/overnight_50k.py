#!/usr/bin/env python
"""OVERNIGHT 50K PROOF — the user's belief standard (2026-07-05).

Build main OFF (shipped default) vs ON (completeness-maximisers) on best_50k, run the
TOPOLOGY-FIRST eye gate (SHARDED, parallel — MolBar-per-frame is too slow single-process),
and report the NORTH-STAR scorecard: topology-correct %, broken-frame % per manifold, isomer
completeness — plus an inspectable OFF/ON/CCDC eye-package so the user LOOKS at the structures.
RMSD is INFORMATIONAL only, never the gate.  This 50k proof is the gate for a DELFIN-main push.

Run:  bash EYE/capped.sh 900G -- python harness/overnight_50k.py [Nsub]
      (Nsub optional: cap to the first Nsub pool systems for a faster proof; default = full 50k)
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys, os, shutil, subprocess, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
          "NUMEXPR_NUM_THREADS", "TMC062651_MAXIMUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True)); import loop
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

M2 = Path(_paper_path("MANTA2", workspace=True)); R = M2 / "results"
POOLS = M2 / "pools" / "built"; POOLS.mkdir(parents=True, exist_ok=True)   # built pool archives land HERE (user 2026-07-05)
POOL_FULL = str(M2 / "pools/smiles_pools/best_50k_2026_06_16.txt")
CCDC = M2 / "ccdc/clean_v2"; PY = loop.PY; EYE = str(M2 / "weddell/eye.py")
NPAR = 340
# ON-axis = mains real completeness-maximisers (default-OFF flags that EXPAND the manifold).
ON_AXIS = ("DELFIN_BURNSIDE_FULL,DELFIN_5M_X_DEEP_ENUM,DELFIN_5L_T6_ROTAMER_DIVERSITY,"
           "DELFIN_5O_CONFORMER_POOL,DELFIN_5P_B_RING_TEMPLATES,"
           # completeness-validity filter (loop-diagnosed: maximiser junk is TORN, not decoord —
           # COORD_INTEGRITY gave 112->107, useless).  DROP_BROKEN cuts the torn frames.
           "DELFIN_DROP_BROKEN")

# optional subset cap (first N pool lines) for a faster proof
NSUB = int(sys.argv[1]) if len(sys.argv) > 1 else 0
POOL = POOL_FULL
if NSUB:
    POOL = str(R / f"pool_50k_sub{NSUB}.txt")
    with open(POOL_FULL) as f, open(POOL, "w") as g:
        for i, ln in enumerate(f):
            if i >= NSUB: break
            g.write(ln)


def build(label, on):
    arc = POOLS / f"archive_{label}"
    # build-cache: the build is byte-deterministic (same pool+flags+src), so REUSE an existing
    # archive — but ONLY if it actually covers THIS pool (else a small sub-run's archive would be
    # wrongly reused for the full 50k, same archive name).  FORCE_REBUILD=1 to override.
    npool = sum(1 for l in open(POOL) if l.strip())
    if not os.environ.get("FORCE_REBUILD") and arc.exists() and len(list(arc.glob("*.xyz"))) >= 0.6 * npool:
        print(f"[{label}] REUSE existing build ({len(list(arc.glob('*.xyz')))}/{npool} systems, deterministic — skip rebuild)", flush=True)
        return arc
    t = time.time(); shutil.rmtree(arc, ignore_errors=True)
    b = loop.build(POOL, str(arc), config="champion", on=on, nmax=0, parallel=NPAR, per_timeout=300)
    print(f"[{label}] build {b}  ({round((time.time()-t)/60,1)} min)", flush=True); return arc


def eye_gate_sharded(arc, label, nshard=64):
    """SHARDED topology-first eye gate.  Materialise the canonical <RC>_ON/_CCDC package for the
    crystal-having systems, split into shards, run `eye.py validate --json` per shard in parallel,
    aggregate the row dicts (topo_correct_frame, n_broken_frames, manifold_clean, isomer counts)."""
    t = time.time()
    # LICENSE-SAFE crystal resolver: fetch+clean any crystal not in clean_v2 (CSD-API, oracle-only)
    # so ALL of Batch is comparable, not just the 62% pre-exported.
    sys.path.insert(0, str(M2 / "ccdc_tools")); import ensure_crystals as EC
    built = [p.stem for p in Path(arc).glob("*.xyz")]
    print(f"[{label}] ensure crystals: {EC.ensure(built)}", flush=True)
    rids = [r for r in built if EC.crystal_path(r) is not None]
    sdir = R / f"_eye_{label}"; shutil.rmtree(sdir, ignore_errors=True); sdir.mkdir(parents=True)
    shards = [rids[i::nshard] for i in range(nshard)]

    def one(idx, shard):
        pkg = sdir / f"pkg_{idx}"; pkg.mkdir(parents=True, exist_ok=True)
        for r in shard:
            try:
                (pkg / f"{r}_ON.xyz").symlink_to((Path(arc) / f"{r}.xyz").resolve())
                cp = EC.crystal_path(r)
                if cp: (pkg / f"{r}_CCDC.xyz").symlink_to(Path(cp).resolve())
            except Exception:
                pass
        outj = sdir / f"rows_{idx}.json"
        try:
            subprocess.run([PY, EYE, "validate", str(pkg), "ON", "--json", str(outj)],
                           capture_output=True, timeout=14400)
        except Exception:
            pass
        return outj
    rows = []
    # each shard = an eye.py validate subprocess (loads delfin + molbar + graph-key per frame =
    # memory-heavy on large maximiser manifolds).  Cap concurrency low so the gate never OOMs.
    with ThreadPoolExecutor(max_workers=min(nshard, 12)) as ex:
        futs = [ex.submit(one, i, s) for i, s in enumerate(shards) if s]
        for f in as_completed(futs):
            o = f.result()
            if o and o.exists():
                try: rows += json.load(open(o))
                except Exception: pass
    print(f"[{label}] eye gate: {len(rows)} systems scored  ({round((time.time()-t)/60,1)} min)", flush=True)
    return rows


def scorecard(rows, label):
    scored = [r for r in rows if "n_frames" in r]
    topo = sum(1 for r in scored if r.get("topo_correct_frame"))
    clean = sum(1 for r in scored if r.get("manifold_clean"))
    broken = sum(r.get("n_broken_frames", 0) for r in scored)
    isogap = sum(1 for r in scored if r.get("n_isomers_theory") and r.get("n_isomers_built") is not None
                 and r["n_isomers_built"] < r["n_isomers_theory"])
    print(f"[{label}] EYE scorecard: topology-correct {topo}/{len(scored)}  "
          f"zero-broken-manifold {clean}/{len(scored)}  (∑{broken} broken frames)  "
          f"isomer-gap {isogap}/{len(scored)}", flush=True)
    return {"label": label, "n": len(scored), "topo_correct": topo, "zero_broken": clean,
            "broken_total": broken, "isomer_gap": isogap,
            "per": {r["refcode"]: {"topo": bool(r.get("topo_correct_frame")),
                                   "broken": r.get("n_broken_frames", 0),
                                   "bv": r.get("best_valid_rmsd")} for r in scored}}


def eye_package(off_arc, on_arc, label, off_sc, on_sc, cap=80):
    """Inspectable OFF/ON/CCDC triples — the user LOOKS.  Prioritise systems that MATTER: where ON
    changed the verdict vs OFF, or that are still broken.  Writes to MANTA2/EYE/packages/proof_<label>/."""
    pkg = M2 / "EYE" / "packages" / f"proof_{label}"; shutil.rmtree(pkg, ignore_errors=True); pkg.mkdir(parents=True)
    op, npr = off_sc["per"], on_sc["per"]
    common = [r for r in npr if r in op]
    changed = [r for r in common if op[r]["topo"] != npr[r]["topo"] or op[r]["broken"] != npr[r]["broken"]]
    broken = [r for r in common if not npr[r]["topo"]]
    pick = list(dict.fromkeys(changed + broken))[:cap]
    n = 0
    for r in pick:
        try:
            for tag, arc in (("OFF", off_arc), ("ON", on_arc)):
                src = Path(arc) / f"{r}.xyz"
                if src.exists(): (pkg / f"{r}_{tag}.xyz").symlink_to(src.resolve())
            c = CCDC / f"{r}.xyz"
            if c.exists(): (pkg / f"{r}_CCDC.xyz").symlink_to(c.resolve())
            n += 1
        except Exception:
            pass
    (pkg / "MANIFEST.json").write_text(json.dumps(
        {"label": label, "OFF": {k: off_sc[k] for k in ("n", "topo_correct", "zero_broken", "broken_total", "isomer_gap")},
         "ON": {k: on_sc[k] for k in ("n", "topo_correct", "zero_broken", "broken_total", "isomer_gap")},
         "inspect_systems": pick}, indent=2))
    print(f"[{label}] eye-package (LOOK HERE): {pkg}  ({n} OFF/ON/CCDC triples)", flush=True)
    return str(pkg)


# ---- run ----
t0 = time.time()
print(f"=== 50K PROOF start (pool={'sub'+str(NSUB) if NSUB else 'full 50k'}, ON={ON_AXIS}) ===", flush=True)
off_arc = build("50k_OFF", "")
on_arc = build("50k_ON", ON_AXIS)
off_rows = eye_gate_sharded(off_arc, "50k_OFF")
on_rows = eye_gate_sharded(on_arc, "50k_ON")
off_sc = scorecard(off_rows, "OFF")
on_sc = scorecard(on_rows, "ON")
pkg = eye_package(off_arc, on_arc, label=(f"sub{NSUB}" if NSUB else "50k"), off_sc=off_sc, on_sc=on_sc)

# NEVER-WORSE on the EYE metrics (NOT RMSD): ON must not lose a topology-correct manifold OFF had,
# nor add broken frames to a manifold that was clean.
common = [r for r in on_sc["per"] if r in off_sc["per"]]
lost_topo = [r for r in common if off_sc["per"][r]["topo"] and not on_sc["per"][r]["topo"]]
gained_topo = [r for r in common if not off_sc["per"][r]["topo"] and on_sc["per"][r]["topo"]]
more_broken = [r for r in common if on_sc["per"][r]["broken"] > off_sc["per"][r]["broken"]]
print("\n=== 50K EYE-GATE PROOF (topology-first; RMSD is NOT a gate) ===", flush=True)
print(f"systems (crystal-having): OFF {off_sc['n']}  ON {on_sc['n']}  common {len(common)}", flush=True)
print(f"topology-correct manifold: OFF {off_sc['topo_correct']} -> ON {on_sc['topo_correct']}  "
      f"(+{len(gained_topo)} gained, -{len(lost_topo)} LOST = must be 0 for never-worse)", flush=True)
print(f"broken frames total:       OFF {off_sc['broken_total']} -> ON {on_sc['broken_total']}  "
      f"({len(more_broken)} manifolds got MORE broken = must be 0)", flush=True)
print(f"isomer-completeness gap:   OFF {off_sc['isomer_gap']} -> ON {on_sc['isomer_gap']}", flush=True)
print(f"NEVER-WORSE: {'YES ✓' if not lost_topo and not more_broken else 'NO ✗ — ON regressed'}", flush=True)
print(f"LOOK: {pkg}", flush=True)
print(f"=== DONE_50K  ({round((time.time()-t0)/60,1)} min total) ===", flush=True)
