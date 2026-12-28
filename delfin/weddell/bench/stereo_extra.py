"""N5 stereo additions: stereocentre inversion and E/Z flip.

Deterministic, no rng consumed. Called from _family_stereo when the
wave switch is on; appends up to two frames to the family list.

The E/Z decoy turns one side of an acyclic C=C by 180 degrees about the
bond: the substituents change sides and every bond length and angle stays.
It used to be an unmodified copy of the reference (P.copy()), so the
"stereo/ez_flip" decoy was the crystal itself.  A frame without such a
double bond gets no E/Z decoy rather than a fake one.
"""
import numpy as np

#: A C=C is at most this long (A); a conjugated C(sp2)-C(sp2) single bond
#: (butadiene's 1.46 A, the s-cis/s-trans conformer axis) is longer.
CC_DOUBLE_MAX = 1.40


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


def _side_of_bond(nbr, a, b):
    "Atoms reached from b without crossing a; None when the a-b bond is in a ring."
    seen, stack = {a, b}, [b]
    side = {b}
    while stack:
        x = stack.pop()
        for y in nbr[x]:
            if y == a and x != b:
                return None
            if y not in seen:
                seen.add(y)
                side.add(y)
                stack.append(y)
    return side


def _ez_flipped(syms, P, nbr):
    "P with one acyclic C=C turned by 180 degrees; None when the frame has none."
    for i in range(len(syms)):
        if syms[i] != "C" or len(nbr[i]) != 3:
            continue
        for j in nbr[i]:
            if j <= i or syms[j] != "C" or len(nbr[j]) != 3:
                continue
            if float(np.linalg.norm(P[i] - P[j])) > CC_DOUBLE_MAX:
                continue
            # E/Z needs two different substituents on each end
            if any(len({syms[k] for k in nbr[x] if k != y}) < 2
                   for x, y in ((i, j), (j, i))):
                continue
            side = _side_of_bond(nbr, i, j)
            if side is None:
                continue
            axis = (P[j] - P[i]) / float(np.linalg.norm(P[j] - P[i]))
            Pt = P.copy()
            for m in side - {j}:
                v = P[m] - P[j]
                # 180 degrees about the axis through P[j]: v -> 2 (v.a) a - v
                Pt[m] = P[j] + 2.0 * float(np.dot(v, axis)) * axis - v
            return Pt
    return None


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
    Pez = _ez_flipped(syms, P, nbr)
    if Pez is not None:
        out.append(("stereo/ez_flip", Pez))
    return out
