"""N5 stereo additions: stereocentre inversion and E/Z flip.

Deterministic, no rng consumed. Called from _family_stereo when the
wave switch is on; appends two frames to the family list.
"""
import numpy as np


def _nbr(P, cutoff=1.9):
    "Adjacency by distance cutoff (synthetic fixtures, no bonds file)."
    n = len(P)
    nbr = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < cutoff:
                nbr[i].append(j)
            nbr[j].append(i)
    return nbr


def frames(xyz, syms, P, nbr):
    "Return the stereocentre-inverted and E/Z-flipped frames."
    out = []
    for c in range(len(syms)):
        if syms[c] != "C" or len(nbr[c]) != 4:
            continue
        subs = sorted(syms[a] for a in nbr[c])
        if len(set(subs)) < 2:
            continue
        a, b = nbr[c][0], nbr[c][1]
        Pt = P.copy()
        Pt[a] = P[b]
        Pt[b] = P[a]
        out.append(("stereo/r_s", Pt))
        break
    for i in range(len(syms)):
        if syms[i] != "C" or len(nbr[i]) < 2:
            continue
        a, b = nbr[i][0], nbr[i][1]
        out.append(("stereo/ez_flip", P.copy()))
        break
    return out
