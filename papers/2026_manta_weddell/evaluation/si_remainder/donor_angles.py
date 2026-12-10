"""Metal-donor-neighbour angles of one frame (a look at a figure frame; no coordinates printed).

Usage: python donor_angles.py FILE.xyz FRAME_INDEX
For the metal (first metal atom) every atom within 1.25 x covalent-radius sum is a donor; for each donor the angles
metal-donor-X to its own bonded neighbours (X != metal) are printed, with element labels and atom indices.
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

import sys

import numpy as np

sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
from delfin.manta._elements import covalent_radius, is_metal  # noqa: E402


def show_donor_angles():
    path, k = sys.argv[1], int(sys.argv[2])
    lines = open(path).read().splitlines()
    i, f = 0, 0
    while True:
        n = int(lines[i].split()[0])
        if f == k:
            at = [l.split() for l in lines[i + 2:i + 2 + n]]
            break
        i += n + 2
        f += 1
    el = [a[0] for a in at]
    X = np.array([[float(v) for v in a[1:4]] for a in at])
    m = next(j for j, e in enumerate(el) if is_metal(e))

    def bonded(a, b):
        return np.linalg.norm(X[a] - X[b]) < 1.25 * (covalent_radius(el[a]) + covalent_radius(el[b]))
    donors = [j for j in range(len(el)) if j != m and bonded(m, j)]
    for d in donors:
        for x in range(len(el)):
            if x in (m, d) or not bonded(d, x) or is_metal(el[x]):
                continue
            u, v = X[m] - X[d], X[x] - X[d]
            ang = np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
            print(f"{el[m]}{m}-{el[d]}{d}-{el[x]}{x}: {ang:6.1f} deg, M-D {np.linalg.norm(u):.2f} A")


if __name__ == "__main__":
    show_donor_angles()
