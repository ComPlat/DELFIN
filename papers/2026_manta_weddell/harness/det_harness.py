"""Cross-process determinism harness.  For each refcode, build the production
champion manifold in K INDEPENDENT subprocesses (each fresh interpreter,
PYTHONHASHSEED=0, deterministic=True) and compare the full multi-frame XYZ
byte-for-byte.  Classifies any difference:
  IDENTICAL    — all K byte-identical (good)
  ORDER_DIFF   — same frames, different ORDER (manifold-ordering leak)
  COUNT_DIFF   — different number of frames (enumeration leak)
  COORD_DIFF   — same frames+order but coordinate values differ (geometry leak)
  LABEL_DIFF   — same coords but labels/headers differ
Localises the leak class so the fix targets the right code path.  Writes a
report + keeps the differing builds for inspection."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, subprocess, sys, hashlib, json
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = _paper_path("MANTA/OVERNIGHT_A_2026_06_29_DETERMINISM", workspace=True)
WORKER = _paper_path("MANTA/OVERNIGHT_A_2026_06_26/COVERAGE_CAMPAIGN/worker_champ_prod.py", workspace=True)
WORKTREE = _paper_path("ComPlat/DELFIN")
BEST = _paper_path("MANTA/SMILES_POOLS/best_50k_2026_06_16.txt", workspace=True)
K = int(os.environ.get("K", "3"))
N = int(os.environ.get("N", "60"))
STRIDE = int(os.environ.get("STRIDE", "7"))
QUALITY = os.environ.get("DELFIN_EYE_QUALITY", "normal")
MAXW = int(os.environ.get("MAXW", "36"))

rows = [tuple(l.rstrip("\n").split("|", 1)) for l in open(BEST) if "|" in l][::STRIDE][:N]
print(f"determinism harness: N={len(rows)} K={K} quality={QUALITY}", flush=True)


_BTO = float(os.environ.get("BTO", "200"))

def build_one(rid, smi, k):
    outd = f"{ROOT}/builds/{rid}/k{k}"
    os.makedirs(outd, exist_ok=True)
    env = dict(os.environ)
    env["DELFIN_EYE_QUALITY"] = QUALITY
    env["PYTHONHASHSEED"] = "0"
    # MEASUREMENT HYGIENE (2026-06-29): build cifix INLINE (else the grandchild
    # subprocess imports the editable-installed OLD DELFIN), and PIN internal
    # fan-out low so many concurrent builds don't oversubscribe the box (which
    # spuriously inflated build times in the first P2 measurement).
    env["DELFIN_UI_INLINE"] = "1"
    env["DELFIN_MAX_PROCESS_WORKERS"] = "2"
    env["DELFIN_MAX_THREAD_WORKERS"] = "2"
    try:
        subprocess.run([sys.executable, WORKER, rid, outd, smi], timeout=_BTO,
                       cwd=WORKTREE, env=env, capture_output=True, text=True)
        p = f"{outd}/{rid}.xyz"
        if os.path.exists(p) and os.path.getsize(p) > 0:
            return open(p).read()
    except Exception:
        pass
    return None


def parse_frames(txt):
    """list of (header, sorted-atom-lines-tuple, raw-atom-lines-tuple)"""
    out = []
    lines = txt.splitlines()
    i = 0
    while i < len(lines):
        try:
            n = int(lines[i].strip())
        except (ValueError, IndexError):
            i += 1; continue
        hdr = lines[i + 1] if i + 1 < len(lines) else ""
        atoms = lines[i + 2:i + 2 + n]
        out.append((hdr, tuple(sorted(atoms)), tuple(atoms)))
        i += 2 + n
    return out


def classify(texts):
    texts = [t for t in texts if t]
    if len(texts) < 2:
        return "BUILD_FAIL", {}
    hashes = {hashlib.sha256(t.encode()).hexdigest() for t in texts}
    if len(hashes) == 1:
        return "IDENTICAL", {}
    fr = [parse_frames(t) for t in texts]
    counts = {len(f) for f in fr}
    if len(counts) > 1:
        return "COUNT_DIFF", {"counts": sorted(counts)}
    # same count: compare frame SETS (order-insensitive) by sorted-atom content
    sets = [frozenset(f[i][1] for i in range(len(f))) for f in fr]
    if len({hash(s) for s in sets}) == 1:
        # same multiset of geometries -> ordering differs
        return "ORDER_DIFF", {}
    # frames differ in content: coord vs label
    # align by header label, compare sorted-atoms
    coord_diff = label_diff = False
    base = fr[0]
    for other in fr[1:]:
        for (h1, s1, _), (h2, s2, _) in zip(base, other):
            if s1 != s2:
                coord_diff = True
            if h1 != h2:
                label_diff = True
    if coord_diff:
        return "COORD_DIFF", {}
    if label_diff:
        return "LABEL_DIFF", {}
    return "OTHER_DIFF", {}


def work(args):
    rid, smi = args
    texts = [build_one(rid, smi, k) for k in range(K)]
    cls, meta = classify(texts)
    return rid, cls, meta


results = {}
with ThreadPoolExecutor(max_workers=MAXW) as ex:
    futs = {ex.submit(work, r): r for r in rows}
    done = 0
    for f in as_completed(futs):
        rid, cls, meta = f.result()
        results[rid] = {"class": cls, **meta}
        done += 1
        if cls not in ("IDENTICAL",):
            print(f"  [{cls}] {rid}  {meta}", flush=True)
        if done % 20 == 0:
            print(f"  ... {done}/{len(rows)}", flush=True)

from collections import Counter
tally = Counter(v["class"] for v in results.values())
print(f"\n=== DETERMINISM TALLY (N={len(rows)}, K={K}) ===", flush=True)
for k, v in tally.most_common():
    print(f"  {k:12s} {v}", flush=True)
nondet = [r for r, v in results.items() if v["class"] not in ("IDENTICAL", "BUILD_FAIL")]
print(f"\nNONDETERMINISTIC refcodes ({len(nondet)}): {nondet}", flush=True)
json.dump(results, open(f"{ROOT}/det_report.json", "w"), indent=2)
print("wrote det_report.json", flush=True)
print("DONE", flush=True)
