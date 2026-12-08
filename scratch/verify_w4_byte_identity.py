"""W4 verification (brief item b): switch OFF == weddell2/dev on the TEST FIXTURES and the SHIPPED
EXAMPLES, and the detector is DETERMINISTIC.

What it proves, all on committed data (no crystal data, no CSD licence):
  1. byte identity: for every frame of every shipped example (examples/manta_constructions/
     structures/*.xyz + their index.tsv) and every test fixture (tests/fixtures/weddell_cod/*.xyz),
     the switch-off result equals the result of the weddell2/dev detector loaded from git
     (detect_broken_methyls, AND the scan_archive jsonl the standalone CLI writes);
  2. determinism: two identical runs give byte-identical results (switch off AND switch on, the
     latter with the manta index as the SMILES pool);
  3. a determinism run of the whole scan (switch on) twice produces byte-identical jsonl.

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/verify_w4_byte_identity.py
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
os.environ.pop("WEDDELL_SMILES_POOL", None)

from delfin.weddell.detectors import find_methyl_angle_quality as NEW  # noqa: E402

WEDDELL2_DEV_SHA = "8087d3a2b8eb990cabdfb27a28762f5871087109"


def load_base():
    src = subprocess.run(
        ["git", "show", f"{WEDDELL2_DEV_SHA}:delfin/weddell/detectors/find_methyl_angle_quality.py"],
        cwd=REPO, check=True, capture_output=True, text=True).stdout
    p = REPO / "scratch" / "_w4_base_tmp.py"
    p.write_text(src)
    try:
        spec = importlib.util.spec_from_file_location("w4_base_verify", p)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        p.unlink(missing_ok=True)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


BASE = load_base()

# ---- the shipped examples (with SMILES in index.tsv) and the test fixtures (no SMILES) ---------
frames = []
index_tsv = REPO / "examples/manta_constructions/index.tsv"
smiles_by_id = {}
with index_tsv.open() as fh:
    header = fh.readline()
    assert header.split("\t")[:2] == ["id", "smiles"]
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[1]:
            smiles_by_id[parts[0]] = parts[1]

for xyz in sorted((REPO / "examples/manta_constructions/structures").glob("*.xyz")):
    for label, atoms, coords in NEW.parse_xyz_frames(xyz):
        frames.append((xyz.stem, label, list(atoms), coords, smiles_by_id.get(xyz.stem)))
for xyz in sorted((REPO / "tests/fixtures/weddell_cod").glob("*.xyz")):
    for label, atoms, coords in NEW.parse_xyz_frames(xyz):
        frames.append((xyz.stem, label, list(atoms), coords, None))

print(f"frames: {len(frames)} "
      f"({sum(1 for f in frames if f[4])} with SMILES, {sum(1 for f in frames if not f[4])} without)")

# ---- 1) byte identity, switch off (unset AND "0") ----------------------------------------------
diffs = 0
for switch in (None, "0"):
    if switch is None:
        os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
    else:
        os.environ["WEDDELL_METHYL_BY_GRAPH"] = switch
    for name, label, atoms, coords, smi in frames:
        rb = BASE.detect_broken_methyls(list(atoms), coords)
        rn = NEW.detect_broken_methyls(list(atoms), coords, smiles=smi)
        if json.dumps(rb, sort_keys=True) != json.dumps(rn, sort_keys=True):
            diffs += 1
            print(f"DIFF switch={switch} {name}/{label}")
print(f"[1] per-frame switch-off differences vs weddell2/dev: {diffs} (must be 0)")

# ---- scan_archive byte identity (the standalone CLI path the coordinator runs) ------------------
import shutil
import tempfile

tmp = Path(tempfile.mkdtemp(prefix="w4_verify_", dir=str(REPO / "scratch")))
try:
    for src_dir in (REPO / "tests/fixtures/weddell_cod",):
        dst = tmp / src_dir.name
        dst.mkdir()
        for f in sorted(src_dir.glob("*.xyz")):
            shutil.copy(f, dst / f.name)
    # fixtures have no pool -> both paths geometric
    os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
    rb = BASE.scan_archive(tmp / "weddell_cod")
    hb = sha256(tmp / "weddell_cod_methyl_angle.jsonl")
    rn = NEW.scan_archive(tmp / "weddell_cod")
    hn = sha256(tmp / "weddell_cod_methyl_angle.jsonl")
    print(f"[1b] scan_archive fixtures: summary identical = {rb == rn}; "
          f"jsonl sha base={hb[:12]} new={hn[:12]} identical={hb == hn}")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# ---- 2) determinism: two identical runs, switch off AND on --------------------------------------
det_diffs = 0
for switch in (None, "1"):
    if switch is None:
        os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
    else:
        os.environ["WEDDELL_METHYL_BY_GRAPH"] = switch
    for name, label, atoms, coords, smi in frames[:400]:
        r1 = NEW.detect_broken_methyls(list(atoms), coords, smiles=smi)
        r2 = NEW.detect_broken_methyls(list(atoms), coords, smiles=smi)
        if json.dumps(r1, sort_keys=True) != json.dumps(r2, sort_keys=True):
            det_diffs += 1
            print(f"NONDETERMINISTIC switch={switch} {name}/{label}")
print(f"[2] determinism differences (800 runs): {det_diffs} (must be 0)")

# ---- 3) scan_archive determinism with a pool (switch on), two full runs --------------------------
tmp2 = Path(tempfile.mkdtemp(prefix="w4_verify2_", dir=str(REPO / "scratch")))
try:
    dst = tmp2 / "examples"
    dst.mkdir()
    for f in sorted((REPO / "examples/manta_constructions/structures").glob("*.xyz")):
        shutil.copy(f, dst / f.name)
    pool = tmp2 / "pool.tsv"
    with pool.open("w") as fh:
        for rid, smi in sorted(smiles_by_id.items()):
            fh.write(f"{rid}\t{smi}\n")
    os.environ["WEDDELL_METHYL_BY_GRAPH"] = "1"
    os.environ["WEDDELL_SMILES_POOL"] = str(pool)
    NEW.scan_archive(dst)
    h1 = sha256(tmp2 / "examples_methyl_angle.jsonl")
    NEW.scan_archive(dst)
    h2 = sha256(tmp2 / "examples_methyl_angle.jsonl")
    print(f"[3] scan_archive over {len(list(dst.glob('*.xyz')))} shipped examples, switch on, "
          f"pool of {len(smiles_by_id)} SMILES: jsonl sha run1={h1[:12]} run2={h2[:12]} "
          f"identical={h1 == h2}")
finally:
    os.environ.pop("WEDDELL_SMILES_POOL", None)
    shutil.rmtree(tmp2, ignore_errors=True)

print("DONE")
