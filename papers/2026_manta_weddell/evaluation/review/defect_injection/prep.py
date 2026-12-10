#!/usr/bin/env python3
"""prep.py -- sample draw and eye packages for the defect-injection test (referee M4).

All outputs go below DATA (a *_ccdc_* folder, gitignored; crystal coordinates never enter git).

  prep.py draw DATA N_ELIGIBLE [WORKERS]
      stage1_v2 refcodes ordered by md5('inject-2026-11-24|'+refcode) ascending; each candidate is
      checked in that order (crystal on disk in clean_v2 or csd_fetched, one metal, no hapto bond,
      crystal maps onto the SMILES graph).  Writes DATA/candidates.jsonl (every candidate up to the
      N-th eligible one, in draw order, with its reason).
  prep.py controls DATA PHASE FROM TO [CHUNK]
      untouched copies (<RC>__c0_control) of eligible candidates FROM..TO-1 (eligible index) as eye
      packages DATA/pkg_PHASE/chunkNNN/ (<NAME>_ON.xyz + <NAME>_CCDC.xyz symlink) + DATA/pool_PHASE.txt.
  prep.py variants DATA PHASE KEPT_LIST POLY_JSON [CHUNK] [WORKERS]
      every variant of every kept refcode (inject_lib.dj_variants) as eye packages DATA/pkg_PHASE/
      + DATA/pool_PHASE.txt + DATA/variants_PHASE.jsonl (class, magnitude, site, achieved values,
      collateral flag, not-applicable reasons).  POLY_JSON: {refcode: poly_ccdc of the control row}.
"""
import json
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
STAGE1 = os.path.expanduser("~/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt")


def dj_load_stage1():
    d = {}
    for ln in open(STAGE1):
        if ";" in ln:
            r, s = ln.rstrip("\n").split(";", 1)
            d.setdefault(r.strip(), s.strip())
    return d


class DjTimeout(Exception):
    pass


def dj_on_alarm(*_):
    raise DjTimeout()


MAP_TIMEOUT_S = 300   # deviation from PLAN (24.11.): the VF2 graph map has no budget and hung on one
#                       candidate of the 700-1000 extension; a candidate whose map needs > 300 s is not eligible


def dj_check(item):
    import signal
    import inject_lib as L
    rc, smi = item
    t0 = time.time()
    signal.signal(signal.SIGALRM, dj_on_alarm)
    signal.alarm(MAP_TIMEOUT_S)
    try:
        cx = L.DjComplex(rc, smi)
        return {"rc": rc, "ok": cx.ok, "reason": cx.reason, "map": getattr(cx, "map_how", None),
                "n_atoms": len(getattr(cx, "syms", []) or []), "t": round(time.time() - t0, 2)}
    except DjTimeout:
        return {"rc": rc, "ok": False, "reason": f"map_timeout_{MAP_TIMEOUT_S}s", "t": round(time.time() - t0, 2)}
    except Exception as e:
        return {"rc": rc, "ok": False, "reason": f"exc_{type(e).__name__}: {e}"[:160], "t": round(time.time() - t0, 2)}
    finally:
        signal.alarm(0)


def dj_draw(data, n_elig, workers):
    import inject_lib as L
    st = dj_load_stage1()
    order = sorted(st, key=L.dj_draw_key)
    out, n_ok, pos = [], 0, 0
    with Pool(workers) as pl:
        while n_ok < n_elig and pos < len(order):
            batch = order[pos:pos + 4 * workers]
            pos += len(batch)
            for r in pl.map(dj_check, [(rc, st[rc]) for rc in batch]):
                if n_ok >= n_elig:
                    break
                r["draw_rank"] = len(out)
                out.append(r)
                n_ok += bool(r["ok"])
    with open(os.path.join(data, "candidates.jsonl"), "w") as fh:
        for r in out:
            fh.write(json.dumps(r) + "\n")
    print(f"drawn {len(out)} candidates, eligible {n_ok}")


def dj_eligible(data):
    return [json.loads(l)["rc"] for l in open(os.path.join(data, "candidates.jsonl")) if json.loads(l)["ok"]]


def dj_pkg_writer(data, phase, chunk):
    pk = os.path.join(data, f"pkg_{phase}")
    os.makedirs(pk, exist_ok=True)
    state = {"n": 0}
    pool = open(os.path.join(data, f"pool_{phase}.txt"), "a")

    def dj_put(name, syms, Q, cpath, smi):
        import inject_lib as L
        cd = os.path.join(pk, f"chunk{state['n'] // chunk:04d}")
        os.makedirs(cd, exist_ok=True)
        L.dj_write_xyz(os.path.join(cd, f"{name}_ON.xyz"), syms, Q, f"{name} defect_injection")
        link = os.path.join(cd, f"{name}_CCDC.xyz")
        if not os.path.lexists(link):
            os.symlink(os.path.realpath(cpath), link)
        pool.write(f"{name}|{smi}\n")
        state["n"] += 1
    return dj_put, pool


def dj_controls(data, phase, a, b, chunk):
    import inject_lib as L
    st = dj_load_stage1()
    el = dj_eligible(data)[a:b]
    put, pool = dj_pkg_writer(data, phase, chunk)
    for rc in el:
        cx = L.DjComplex(rc, st[rc])
        assert cx.ok, rc
        put(f"{rc}__c0_control", cx.syms, cx.P, cx.cpath, st[rc])
    pool.close()
    print(f"controls {len(el)} -> pkg_{phase}")


def dj_make_variants(item):
    import inject_lib as L
    rc, smi, poly = item
    t0 = time.time()
    cx = L.DjComplex(rc, smi)
    if not cx.ok:
        return rc, None, {"_all": cx.reason}, 0.0
    vs, na = L.dj_variants(cx, poly=poly)
    return rc, (cx.syms, cx.cpath, [(s, c, t, Q.tolist(), info) for s, c, t, Q, info in vs]), na, time.time() - t0


def dj_variants_cmd(data, phase, kept_list, poly_json, chunk, workers):
    import numpy as np
    st = dj_load_stage1()
    kept = [l.strip() for l in open(kept_list) if l.strip()]
    poly = json.load(open(poly_json))
    put, pool = dj_pkg_writer(data, phase, chunk)
    meta = open(os.path.join(data, f"variants_{phase}.jsonl"), "w")
    with Pool(workers) as pl:
        res = pl.map(dj_make_variants, [(rc, st[rc], poly.get(rc)) for rc in kept], chunksize=1)
    for rc, payload, na, dt in res:
        meta.write(json.dumps({"rc": rc, "not_applicable": na, "t_gen": round(dt, 1)}) + "\n")
        if payload is None:
            continue
        syms, cpath, vs = payload
        for suffix, cls, tag, Q, info in vs:
            name = f"{rc}__{suffix}"
            put(name, syms, np.asarray(Q), cpath, st[rc])
            meta.write(json.dumps({"rc": rc, "name": name, "cls": cls, "mag": tag, "info": info}) + "\n")
    pool.close()
    meta.close()
    print(f"variants for {len(kept)} refcodes -> pkg_{phase}")


if __name__ == "__main__":
    cmd, data = sys.argv[1], sys.argv[2]
    os.makedirs(data, exist_ok=True)
    assert "_ccdc_" in os.path.abspath(data), "DATA must be a *_ccdc_* folder (gitignored)"
    if cmd == "draw":
        dj_draw(data, int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 24)
    elif cmd == "controls":
        dj_controls(data, sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]) if len(sys.argv) > 6 else 10)
    elif cmd == "variants":
        dj_variants_cmd(data, sys.argv[3], sys.argv[4], sys.argv[5],
                        int(sys.argv[6]) if len(sys.argv) > 6 else 12, int(sys.argv[7]) if len(sys.argv) > 7 else 24)
    else:
        sys.exit(f"unknown command {cmd}")
