"""Find TMC220492's bottleneck via a DAEMON-THREAD tally printer that runs even
while the main thread is stuck in RDKit C++ (GIL released there). Wrap the RDKit
geometry primitives + a few DELFIN orchestration functions, accumulate (calls,
total_time), and print the tally every 4s. Whichever line grows is the hot path."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, time, threading
sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
os.environ["DELFIN_UI_INLINE"] = "1"; os.environ["PYTHONHASHSEED"] = "0"; os.environ["DELFIN_EYE_QUALITY"] = "normal"
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import AllChem
import delfin.smiles_converter as sc

tally = {}
lock = threading.Lock()

def wrap(obj, name, attr=None):
    attr = attr or name.split(".")[-1]
    orig = getattr(obj, attr, None)
    if orig is None: return
    def w(*a, **k):
        t0 = time.time()
        try: return orig(*a, **k)
        finally:
            dt = time.time() - t0
            with lock:
                c, tt = tally.get(name, (0, 0.0)); tally[name] = (c + 1, tt + dt)
    setattr(obj, attr, w)

# RDKit geometry primitives (capture ALL embed/uff time wherever called)
for nm in ("EmbedMolecule", "EmbedMultipleConfs", "UFFOptimizeMolecule", "MMFFOptimizeMolecule",
           "UFFGetMoleculeForceField", "MMFFGetMoleculeForceField", "UFFOptimizeMoleculeConfs"):
    wrap(AllChem, "AllChem." + nm, nm)
# DELFIN orchestration
for nm in ("_build_topology_xyz_from_template", "_organic_conformer_pool", "_chelate_conformer_candidates",
           "_best_chelate_conformer_coords", "_rank_template_conformers", "_embed_with_timeout",
           "_embed_multiple_confs_with_timeout", "_conf_complete_filter", "_clean_gate_filter"):
    wrap(sc, "sc." + nm, nm)

stop = [False]
def printer():
    while not stop[0]:
        time.sleep(4)
        with lock:
            items = sorted(tally.items(), key=lambda x: -x[1][1])[:8]
        print("  TALLY @%.0fs: " % (time.time() - T0) + " | ".join(f"{n.split('.')[-1]}={c}calls/{tt:.0f}s" for n, (c, tt) in items), flush=True)
threading.Thread(target=printer, daemon=True).start()

rid = sys.argv[1]
SMI = [l.rstrip().split("|", 1) for l in open(_paper_path("MANTA/SMILES_POOLS/best_50k_2026_06_16.txt", workspace=True)) if l.startswith(rid + "|")][0][1]
# DERIVED, never copied -- see the note in mantavsquick.py.  The hardcoded 29-name list that stood
# here until 2026-08-05 shared only 11 names with the real 28-flag champion, so every hot-path
# profile taken with it profiled a configuration that has never shipped.  A profiler pointed at the
# wrong config finds the wrong bottleneck.  NO fallback: fail loudly rather than guess.
from delfin.cli_manta import _CHAMPION_FLAGS as _CHAMP
for f in _CHAMP: os.environ["DELFIN_FFFREE_" + f] = "1"
os.environ["DELFIN_FFFREE_BUILDER"] = "1"; os.environ["DELFIN_FRAME_RANK_FIX"] = "1"; os.environ["DELFIN_CHIRAL_ENUM"] = "1"
T0 = time.time()
print(f"build {rid}...", flush=True)
iso, err = sc.smiles_to_xyz_isomers(SMI, apply_uff=True, collapse_label_variants=False, include_binding_mode_isomers=True, deterministic=True, quality_mode="normal", max_isomers=200)
stop[0] = True
print(f"DONE {time.time()-T0:.0f}s n_iso={len(iso or [])}", flush=True)
with lock:
    for n, (c, tt) in sorted(tally.items(), key=lambda x: -x[1][1]):
        print(f"  FINAL {n}: {c} calls, {tt:.1f}s", flush=True)
