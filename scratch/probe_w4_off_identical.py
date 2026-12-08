"""W4 probe: switch OFF must behave IDENTICALLY to the weddell2/dev detector.

Runs the base detector (git show weddell2/dev:...) and the current detector on every shipped
example frame + the COD fixtures, both with the switch unset and explicitly "0", and compares the
full result dicts (frame by frame).  Any difference is a W4 regression on the off path.

Run from the worktree root:
    PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python scratch/probe_w4_off_identical.py
"""
from __future__ import annotations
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


def load_base():
    src = subprocess.run(
        ["git", "show", "weddell2/dev:delfin/weddell/detectors/find_methyl_angle_quality.py"],
        cwd=REPO, check=True, capture_output=True, text=True).stdout
    p = REPO / "scratch" / "_w4_base_detector_tmp.py"
    p.write_text(src)
    spec = importlib.util.spec_from_file_location("w4_base_detector", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    p.unlink()
    return mod


BASE = load_base()

example_frames = []
for xyz in sorted((REPO / "examples/manta_constructions/structures").glob("*.xyz")):
    for label, atoms, coords in NEW.parse_xyz_frames(xyz):
        example_frames.append((xyz.stem, label, list(atoms), coords))
for xyz in sorted((REPO / "tests/fixtures/weddell_cod").glob("*.xyz")):
    for label, atoms, coords in NEW.parse_xyz_frames(xyz):
        example_frames.append((xyz.stem, label, list(atoms), coords))

print(f"frames: {len(example_frames)}")
diffs = 0
for switch in (None, "0"):
    if switch is None:
        os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
    else:
        os.environ["WEDDELL_METHYL_BY_GRAPH"] = switch
    for name, label, atoms, coords in example_frames:
        rb = BASE.detect_broken_methyls(list(atoms), coords)
        rn = NEW.detect_broken_methyls(list(atoms), coords)
        jb = json.dumps(rb, sort_keys=True)
        jn = json.dumps(rn, sort_keys=True)
        if jb != jn:
            diffs += 1
            print(f"DIFF switch={switch} {name}/{label}:\n  base={jb}\n  new ={jn}")
print(f"switch-off differences vs weddell2/dev: {diffs} (must be 0)")

# and the off path with a smiles GIVEN must still be the geometric result (switch off ignores smiles)
os.environ.pop("WEDDELL_METHYL_BY_GRAPH", None)
for name, label, atoms, coords in example_frames[:5]:
    rb = BASE.detect_broken_methyls(list(atoms), coords)
    rn = NEW.detect_broken_methyls(list(atoms), coords, smiles="CCO")
    assert json.dumps(rb, sort_keys=True) == json.dumps(rn, sort_keys=True), (name, label)
print("switch-off ignores a given smiles: OK")
