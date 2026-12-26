"""Shared helpers of the WEDDELL fine-order and frame-query tests.

A small COD coordinate table (spec cod_coord_v1) is built once per session
with the shipped builder (``python -m delfin.crystaltables.cod_coord_build``)
from jittered copies of the two CC0 COD frames in
``tests/data/cod_coord_golden/``.  The always-on tests therefore need no
shared folder; the table is centred on the two crystals, which is exactly
what the invariance and monotonicity tests need.  COD data only.
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from conftest import child_env

HERE = os.path.dirname(os.path.abspath(__file__))
LOCAL_DATA = os.path.join(HERE, "data", "cod_coord_golden")
LOCAL_FRAMES = ("2023245.xyz", "2225561_sc112.xyz")


def _fine_module_there(name):
    try:
        return importlib.util.find_spec(name) is not None
    except ImportError:
        return False


#: The COD coordinate likelihood member and its table builder are not on every branch yet;
#: without them F reads "cannot judge" and the tests that need F are skipped (with this reason).
HAVE_MEMBER = _fine_module_there("delfin.weddell.detectors.cod_coord_likelihood")
HAVE_BUILDER = _fine_module_there("delfin.crystaltables.cod_coord_build")
HAVE_LOCAL = all(os.path.exists(os.path.join(LOCAL_DATA, f)) for f in LOCAL_FRAMES)
NO_MEMBER_REASON = "the COD coordinate likelihood member (detectors/cod_coord_likelihood) is not on this branch"
NO_LOCAL_REASON = "the two CC0 COD frames of tests/data/cod_coord_golden are not on this branch"
NO_TABLE_REASON = ("the small COD table needs the likelihood member, its builder "
                   "(crystaltables/cod_coord_build) and tests/data/cod_coord_golden")
HAVE_SMALL_TABLE = HAVE_MEMBER and HAVE_BUILDER and HAVE_LOCAL
SHARED = os.environ.get("WEDDELL2_SHARED_TABLES",
                        os.path.join(os.path.expanduser("~"), "delfin-swarm", "shared_tables", "weddell"))
SHARED_TABLE = os.environ.get(
    "WEDDELL2_COD_COORD_TABLE",
    os.path.join(SHARED, "cod_coord_q_2026_12.npz"),  # license-guard: allow -- CC0 COD table (open data)
)
GOLDEN_DIR = os.environ.get("WEDDELL2_GOLDEN_DIR", os.path.join(SHARED, "golden"))
COPIES = 45
JITTER = 0.02


def read_frame(name):
    """(symbols, coords) of one local golden frame."""
    path = name if os.path.isabs(name) else os.path.join(LOCAL_DATA, name)
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, pts = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        pts.append([float(x) for x in t[1:4]])
    return syms, np.array(pts, float)


def xyz_text(syms, pts, comment=""):
    rows = [str(len(syms)), comment]
    rows += [f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for s, p in zip(syms, pts)]
    return "\n".join(rows) + "\n"


def build_small_table(folder):
    """Path of a cod_coord_v1 table built from jittered copies of the local frames."""
    src = os.path.join(folder, "frames")
    os.makedirs(src, exist_ok=True)
    rng = np.random.RandomState(20261223)
    for name in LOCAL_FRAMES:
        syms, pts = read_frame(name)
        for k in range(COPIES):
            moved = pts + rng.normal(0.0, JITTER, pts.shape)
            with open(os.path.join(src, f"{name[:-4]}_{k:02d}.xyz"), "w", encoding="utf-8") as fh:
                fh.write(xyz_text(syms, moved, "jittered copy"))
    out = os.path.join(folder, "small_table.npz")  # license-guard: allow -- built here from CC0 COD frames
    env = child_env(Path(folder))     # a private HOME: the child resolves no real ~/.delfin sink
    env["OMP_NUM_THREADS"] = "1"
    subprocess.run([sys.executable, "-m", "delfin.crystaltables.cod_coord_build", src, out,
                    "--workers", "1", "--kind", "test"],
                   check=True, env=env, cwd=os.path.dirname(HERE), capture_output=True)
    return out


def rotation(seed):
    """A proper rotation matrix, deterministic in *seed*."""
    rng = np.random.RandomState(seed)
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def variants(syms, pts, seed=7):
    """{name: (symbols, coords)}: the same molecule permuted, rotated, shifted, mirrored."""
    rng = np.random.RandomState(seed)
    perm = rng.permutation(len(syms))
    rot = rotation(seed)
    return {
        "permuted": ([syms[i] for i in perm], pts[perm]),
        "rotated": (list(syms), pts @ rot.T),
        "shifted": (list(syms), pts + np.array([11.3, -4.7, 2.9])),
        "mirrored": (list(syms), pts * np.array([1.0, 1.0, -1.0])),
        "all": ([syms[i] for i in perm], (pts[perm] @ rot.T) * np.array([-1.0, 1.0, 1.0]) + 3.0),
    }


def no_table(monkeypatch, tmp_path):
    """Switch the COD table off for the resolver of the likelihood member (the variable set to none;
    otherwise the shipped table is read; nothing to do when the member is not installed)."""
    if not HAVE_MEMBER:
        return
    import delfin.weddell.detectors.cod_coord_likelihood as ccl
    monkeypatch.setenv(ccl.TABLE_ENV_VAR, "none")        # the shipped COD table too: no table at all
    monkeypatch.delenv(ccl.TABLE_DIRS_ENV, raising=False)
    import delfin.crystaltables as ct
    monkeypatch.setattr(ct, "DEFAULT_ROOT", str(tmp_path / "absent"))
