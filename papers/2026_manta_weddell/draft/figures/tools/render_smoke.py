"""Smoke test of the renderer on one built frame (path and frame index as arguments)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from render.molrender import (load_xyz_frames, perceive_bonds, orient_molecule, localise_defects,  # noqa: E402
                              render_molecule, trim_png)

path, k, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
f = load_xyz_frames(path)[k]
b = perceive_bonds(f["symbols"], f["xyz"])
X = orient_molecule(f["symbols"], f["xyz"])
d = localise_defects(f["symbols"], X, b)
print(len(f["symbols"]), "atoms", len(b), "bonds", dict(d["kinds"]))
render_molecule(f["symbols"], X, b, out, dict(width_px=1200, height_px=1200), d["atoms"], d["bonds"], use_cache=False)
print(trim_png(out))
