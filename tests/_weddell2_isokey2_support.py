"""Constructed complexes for the isomer_key2 tests (no crystal data).

Vertices of the octahedron: 0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z.  A monodentate
donor is a bare atom on its vertex, a chelate A-C-C-B a planar five-ring.
"""
from __future__ import annotations

import math

import numpy as np

OCT = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
_T = 1 / math.sqrt(3)
TET = np.array([[_T, _T, _T], [_T, -_T, -_T], [-_T, _T, -_T], [-_T, -_T, _T]])
SQP = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
ML = {"N": 2.00, "O": 2.00, "F": 1.95, "Cl": 2.30, "Br": 2.45, "P": 2.30, "S": 2.30}


def mono(metal, verts, donors):
    """Metal at the origin, one bare donor atom per vertex."""
    syms = [metal] + list(donors)
    P = [np.zeros(3)] + [ML[d] * np.asarray(v, float) for d, v in zip(donors, verts)]
    return syms, np.array(P)


def chelated(metal, verts, chelates, monos=()):
    """chelates: (vertex a, vertex b, element a, element b); monos: (vertex, element)."""
    syms, P = [metal], [np.zeros(3)]
    for a, b, ea, eb in chelates:
        va, vb = np.asarray(verts[a], float), np.asarray(verts[b], float)
        u = (va + vb) / np.linalg.norm(va + vb)
        e = (vb - va) / np.linalg.norm(vb - va)
        pa, pb = ML[ea] * va, ML[eb] * vb
        ca = -0.75 * e + (float(np.dot(pa, u)) + 1.31) * u
        cb = 0.75 * e + (float(np.dot(pb, u)) + 1.31) * u
        syms += [ea, "C", "C", eb]
        P += [pa, ca, cb, pb]
        nrm = np.cross(u, e)
        for c, don, other in ((ca, pa, cb), (cb, pb, ca)):      # two H per carbon (sp3)
            out = c - 0.5 * (don + other)
            out = out / np.linalg.norm(out)
            for sgn in (1.0, -1.0):
                syms.append("H")
                P.append(c + 1.09 * (0.57 * out + sgn * 0.82 * nrm))
    for v, el in monos:
        syms.append(el)
        P.append(ML[el] * np.asarray(verts[v], float))
    return syms, np.array(P)


def tris(metal="Co", delta=True, a="N", b="N"):
    """[M(AB)3]: Delta = edges (+x,-y), (+y,-z), (+z,-x) (right-handed propeller about 111)."""
    edges = [(0, 3), (2, 5), (4, 1)] if delta else [(0, 5), (2, 1), (4, 3)]
    return chelated(metal, OCT, [(i, j, a, b) for i, j in edges])


def rotation(seed):
    q = np.random.default_rng(seed).normal(size=4)
    a, b, c, d = q / np.linalg.norm(q)
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def moved(syms, P, seed):
    """An atom-permuted, rotated and translated copy."""
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(syms))
    Q = P @ rotation(seed).T + np.array([1000.0, -700.0, 400.0])
    return [syms[i] for i in perm], Q[perm]


def mirrored(syms, P):
    Q = np.array(P, float)
    Q[:, 0] = -Q[:, 0]
    return list(syms), Q


def noisy(syms, P, sigma, seed):
    return list(syms), P + np.random.default_rng(seed).normal(scale=sigma, size=P.shape)
