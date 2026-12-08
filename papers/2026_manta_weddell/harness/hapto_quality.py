"""Direct hapto-quality scorer: for each <rid>.xyz frame in a pool, run
hapto_geometry_report (F13 geometry: M-centroid dist, ring planarity, axis
alignment) + hapto_count_match_report (F17: declared η-count vs 3D bonds) with
the refcode's SMILES from best_50k. Aggregates per-frame clean-rate, best-of-
ensemble (is there ANY clean frame per refcode), and per-η-mode breakdown.
argv: <pool_dir>"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, glob
sys.path.insert(0, _paper_path("quality_framework/scripts", workspace=True))
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")
import hapto_realism as HR
import hapto_count_match as HC
POOL = sys.argv[1]
BEST = _paper_path("MANTA/SMILES_POOLS/best_50k_2026_06_16.txt", workspace=True)
smi = {}
for l in open(BEST):
    if "|" in l:
        r, s = l.rstrip("\n").split("|", 1); smi[r] = s

def frames(path):
    out = []; lines = open(path).read().splitlines(); i = 0
    while i < len(lines):
        try:
            n = int(lines[i].strip())
        except (ValueError, IndexError):
            i += 1; continue
        block = "\n".join(lines[i:i + 2 + n])
        out.append(block); i += 2 + n
    return out

from collections import Counter, defaultdict
n_files = 0; n_frames = 0
frame_geo_clean = 0; frame_geo_total = 0          # frames with >=1 verified block, all block_ok
frame_count_ok = 0; frame_count_total = 0         # F17 ok==True
best_clean_refcodes = 0; refcodes_with_hapto = 0
eta_block_ok = defaultdict(lambda: [0, 0])        # n_eta -> [ok, total]
eta_fail = defaultdict(lambda: Counter())         # n_eta -> which check fails
files = sorted(glob.glob(f"{POOL}/*.xyz"))
for fp in files:
    rid = os.path.basename(fp)[:-4]
    s = smi.get(rid)
    if not s:
        continue
    n_files += 1
    any_clean = False; has_hapto = False
    for fr in frames(fp):
        n_frames += 1
        gr = HR.hapto_geometry_report(fr, s)
        cr = HC.hapto_count_match_report(fr, s)
        nb = gr.get("n_verified_blocks", 0) or 0
        if nb > 0:
            has_hapto = True
            frame_geo_total += 1
            blocks = gr.get("blocks", [])
            all_ok = all(b.get("block_ok") for b in blocks if isinstance(b, dict))
            if all_ok:
                frame_geo_clean += 1; any_clean = True
            for b in blocks:
                if isinstance(b, dict) and b.get("n_eta"):
                    eta = b["n_eta"]
                    eta_block_ok[eta][1] += 1
                    if b.get("block_ok"):
                        eta_block_ok[eta][0] += 1
                    else:
                        if not b.get("M_centroid_ok"): eta_fail[eta]["M_centroid"] += 1
                        if not b.get("ring_planarity_ok"): eta_fail[eta]["planarity"] += 1
                        if not b.get("axis_alignment_ok"): eta_fail[eta]["axis"] += 1
        if cr.get("ok") is not None:
            frame_count_total += 1
            if cr.get("ok"):
                frame_count_ok += 1
    if has_hapto:
        refcodes_with_hapto += 1
        if any_clean:
            best_clean_refcodes += 1

print(f"=== HAPTO QUALITY (current champion pool, {n_files} files, {n_frames} frames) ===")
print(f"F13 geometry  per-frame clean-rate : {frame_geo_clean}/{frame_geo_total} = "
      f"{100.0*frame_geo_clean/frame_geo_total:.1f}%" if frame_geo_total else "no hapto frames")
print(f"F17 η-count   per-frame match-rate : {frame_count_ok}/{frame_count_total} = "
      f"{100.0*frame_count_ok/frame_count_total:.1f}%" if frame_count_total else "n/a")
print(f"BEST-of-ensemble (>=1 clean frame) : {best_clean_refcodes}/{refcodes_with_hapto} = "
      f"{100.0*best_clean_refcodes/refcodes_with_hapto:.1f}%" if refcodes_with_hapto else "n/a")
print("per-η-mode geometry block-ok rate:")
for eta in sorted(eta_block_ok):
    ok, tot = eta_block_ok[eta]
    fails = dict(eta_fail[eta].most_common())
    print(f"  η{eta}: {ok}/{tot} = {100.0*ok/tot:.0f}%  fail-modes={fails}")
print("\n(historical hapto champion: hapto_int_pct_clean ~43.7%, geomfault 76%)")
