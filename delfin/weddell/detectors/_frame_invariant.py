"""WEDDELL2 W29 (frame-invariance): canonical plane / eigenvector fits.

A geometric fit of a point set must be equivariant under a rigid transform of the
frame.  Two families of hand-rolled 3x3 fits in the detector tree are not:

  * candidate normals built from ROWS of a 3x3 covariance matrix (rows are not
    spatial vectors, so the candidate set re-ties under rotation), with an
    axis-anchored fallback (the absolute z axis);
  * power iteration seeded with a FIXED set of coordinate-axis vectors, keeping the
    best of the seeds -- the winning seed depends on the frame orientation.

Both are replaced here by the exact least-squares fit: the smallest right singular
vector of the CENTRED coordinate matrix (plane normal), or the smallest eigenvalue
eigenvector of the centred covariance (np.linalg.eigh).  Both are equivariant under
orthogonal transforms, and every consumer reads |n . d|, so the reported
out-of-plane distance is invariant under rotation, translation and reflection.

Wired behind WEDDELL2_ORIENT_INVARIANT (default off): with the switch off the
verdict is byte-identical to weddell2/main-1812.

Determinism: no RNG; numpy's SVD/eigh are deterministic for a given input.
"""
from __future__ import annotations

from typing import List, Sequence, Tuple

import numpy as np

Vec3 = Tuple[float, float, float]


def canonical_sign(normal) -> List[float]:
    """Canonical normal: the component of largest magnitude made positive.

    Deterministic; consumers use |n . d| so a sign flip under a reflection never
    moves a finding."""
    i = max(range(3), key=lambda k: abs(normal[k]))
    if normal[i] < 0:
        return [-c for c in normal]
    return list(normal)


def invariant_plane_fit(points: Sequence[Vec3]) -> Tuple[Tuple[float, float, float], List[float]]:
    """(centroid, unit normal) of the exact least-squares plane, centred SVD.

    Equivariant under rotation/translation/reflection: the singular values of the
    centred matrix are invariants of the frame, and the smallest-singular-value
    right vector is the plane normal."""
    Q = np.asarray(points, dtype=float)
    c = Q.mean(axis=0)
    _, _, vt = np.linalg.svd(Q - c)
    nrm = vt[-1]
    nrm = canonical_sign([float(nrm[0]), float(nrm[1]), float(nrm[2])])
    return (float(c[0]), float(c[1]), float(c[2])), nrm


def canonical_anomalies(anoms: List[dict]) -> List[dict]:
    """Frame-invariant anomaly list: quantise the severity above float roundoff and
    tie-break the order canonically.

    A metric computed with acos(dot) drifts by ~1e-15 relative under a pure rotation
    (float64 roundoff).  That is below any physical meaning: rounding the severity to
    9 decimal places absorbs the roundoff so the SAME frame gives the SAME record
    under any rigid transform.  Ties are then broken by (type, where, atoms), not by
    the arrival order from the per-atom loop.
    """
    out = []
    for a in anoms:
        b = dict(a)
        if "severity" in b:
            b["severity"] = round(float(b["severity"]), 9)
        out.append(b)
    out.sort(key=lambda a: (-float(a.get("severity", 0.0)), str(a.get("type", "")),
                            str(a.get("where", "")), str(a.get("atoms", ""))))
    return out


def invariant_smallest_eigvec(cov: List[List[float]]) -> List[float]:
    """Smallest-eigenvalue eigenvector of a centred 3x3 covariance, np.linalg.eigh.

    Replaces the axis-anchored fallbacks of the hand-rolled 3x3 solvers (the
    Cardano discriminant fallback (0,0,1) and the Jacobi first-index tie)."""
    w, v = np.linalg.eigh(np.asarray(cov, dtype=float))
    idx = int(np.argmin(w))
    vec = v[:, idx]
    return canonical_sign([float(vec[0]), float(vec[1]), float(vec[2])])
