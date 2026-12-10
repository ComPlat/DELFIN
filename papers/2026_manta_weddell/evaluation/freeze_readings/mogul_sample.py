"""mogul_sample.py N WORKERS [TOOL ...] -- Mogul (CSD GeometryAnalyser) on the first emitted frame of every tool
for a fixed sample of the fair comparison's common set (21.11.2026, NOT pre-registered: a post-hoc plausibility
check of WEDDELL against an independent instrument; user decision 21.11.2026).

Sample (fixed before any score is seen): molecules of the common set (draft data/fair_heldout.py -> fair_sets.json)
that every listed tool built and the judge read with a known emitted frame 0, ordered by md5("mogul-2026-11-21|"
+ refcode), first N.  Frame: the frame the tool emitted first, taken from its ORIGINAL archive (emitted order;
canonical archives are md5-sorted).  Score: ccdc_tools/score_geometry_realism.py (single-frame mode): bonds,
angles and torsions with enough CSD hits, share not flagged unusual (realism), bonds perceived by Open Babel from
the coordinates.  WEDDELL side from the fair digest: f0c (emitted frame 0 clean) and a_sev (geometry audit of
emitted frame 0; empty = defect-free).
Out: out/mogul_sample/results.jsonl (one line per tool x molecule, resumable), sample.txt.
Generated frames only, no crystal coordinates; refcodes are allowed (private workspace).
"""
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.expanduser("~/agent_workspace/MANTA2/results")
C = os.path.join(R, "paper_data_private", "fair_cache")
SCORER = os.path.expanduser("~/agent_workspace/MANTA2/ccdc_tools/score_geometry_realism.py")
PY = os.path.expanduser("~/micromamba/envs/delfin/bin/python")
OUT = os.path.join(H, "out", "mogul_sample")
SALT = "mogul-2026-11-21|"
LABEL = {"manta": "canon_manta_freeze2_all", "mace_ext": "canon_cmp_mace_ext_s1", "mace": "canon_cmp_mace_s1",
         "molsimplify": "canon_cmp_molsimplify_s1", "mecobi": "canon_cmp_mecobi_s1_merged_fix1c",
         "mecobi_norelax": "canon_cmp_mecobi_norelax_s1_merged_fix1b",
         "architector": "canon_cmp_architector_s1", "architector_norelax": "canon_cmp_architector_norelax_s1",
         "molassembler": "canon_cmp_molassembler_s1_v3", "rxembed": "canon_cmp_rxembed_s1_v3b"}
SAMPLE_TOOLS = ("manta", "mace_ext", "mace", "molsimplify", "mecobi", "mecobi_norelax", "architector",
                "architector_norelax")


def orig_xyz(tool, rid):
    if tool == "manta":
        for d in ("archive_manta_freeze2_srv", "archive_manta_freeze2"):
            p = os.path.join(R, d, rid + ".xyz")
            if os.path.exists(p):
                return p
        return None
    p = os.path.join(R, "archive_" + LABEL[tool][len("canon_"):], rid + ".xyz")
    return p if os.path.exists(p) else None


def first_frame(path):
    with open(path) as fh:
        head = fh.readline()
        n = int(head.split()[0])
        lines = [head] + [fh.readline() for _ in range(n + 1)]
    return "".join(lines)


def score_one(tool, rid, dg):
    rec = {"tool": tool, "rid": rid, "f0c": dg.get("f0c"), "a_sev": dg.get("a_sev"), "a_st": dg.get("a_st")}
    p = orig_xyz(tool, rid)
    if not p:
        rec["status"] = "no_archive"
        return rec
    fd, tmp = tempfile.mkstemp(suffix=".xyz", prefix=f"mg_{tool}_{rid}_")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(first_frame(p))
        r = subprocess.run(["nice", "-n", "15", PY, SCORER, tmp], capture_output=True, text=True, timeout=3900,
                           env=dict(os.environ, MOGUL_TIMEOUT="3600"))
        d = None
        for ln in r.stdout.splitlines():
            if ln.startswith("{"):
                d = json.loads(ln)
                break
        if d is None:
            rec.update(status="crash", err=(r.stderr or "")[-200:])
        elif "timed out" in str(d.get("error")):
            rec.update(status="timeout", err=d.get("error"))
        elif d.get("realism") is None:
            rec.update(status="unscorable", err=d.get("error"), n_assessed=d.get("n_assessed"))
        else:
            rec.update(status="ok", **{k: d[k] for k in ("realism", "n_assessed", "n_unusual", "bonds", "angles",
                                                          "torsions")})
    except subprocess.TimeoutExpired:
        rec["status"] = "timeout"
    except Exception as e:  # noqa: BLE001 -- recorded, not dropped
        rec.update(status="crash", err=f"{type(e).__name__}: {e}"[:200])
    finally:
        os.unlink(tmp)
    return rec


def main():
    n = int(sys.argv[1])
    workers = int(sys.argv[2])
    tools = sys.argv[3:] or list(SAMPLE_TOOLS)
    os.makedirs(OUT, exist_ok=True)
    common = json.load(open(os.path.join(C, "fair_sets.json")))["common"]
    # a tool whose final digest is not there yet (reading running) takes the provisional one (provisional_fair.py);
    # its WEDDELL fields (f0c, a_sev) are then provisional and are refreshed from the final digest afterwards
    VC = os.path.join(H, "out", "vorlaeufig", "private", "fair_cache")
    dig = {t: json.load(open(next(p for p in (os.path.join(C, f"fair_digest_{LABEL[t]}.json"),
                                              os.path.join(VC, f"fair_digest_{LABEL[t]}.json")) if os.path.exists(p))))["sys"]
           for t in tools}
    sp = os.path.join(OUT, "sample.txt")
    if os.path.exists(sp):  # the sample is fixed once drawn; later tools are scored on the same molecules
        sample = open(sp).read().split()
    else:
        ok = [r for r in common if all((dig[t].get(r) or {}).get("row") == "read" and dig[t][r].get("emok")
                                       and (dig[t][r].get("nf") or 0) > 0 for t in tools)]
        sample = sorted(ok, key=lambda r: hashlib.md5((SALT + r).encode()).hexdigest())[:n]
        open(sp, "w").write("\n".join(sample) + "\n")
        print(f"[mogul] common {len(common)}, eligible {len(ok)}, sample {len(sample)}", flush=True)
    rp = os.path.join(OUT, "results.jsonl")
    done = set()
    if os.path.exists(rp):
        for ln in open(rp):
            d = json.loads(ln)
            if d.get("status") in ("ok", "unscorable", "no_archive") and "timed out" not in str(d.get("err")):
                done.add((d["tool"], d["rid"]))
    jobs = [(t, r) for t in tools for r in sample if (t, r) not in done and r in dig[t]]
    print(f"[mogul] {len(jobs)} frames to score ({len(done)} cached), {workers} workers", flush=True)
    with open(rp, "a") as fo, ThreadPoolExecutor(workers) as ex:
        futs = [ex.submit(score_one, t, r, dig[t][r]) for t, r in jobs]
        for i, f in enumerate(as_completed(futs), 1):
            fo.write(json.dumps(f.result(), sort_keys=True) + "\n")
            fo.flush()
            if i % 100 == 0:
                print(f"[mogul] {i}/{len(jobs)}", flush=True)
    print("[mogul] fertig", flush=True)


if __name__ == "__main__":
    main()
