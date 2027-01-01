"""Isomer identity with chemist labels (bench instrument; switch WEDDELL2_ISOKEY2, default off).

``read_frame`` reads the configuration of one frame the way a chemist names
it and returns keys on two levels plus labels:

    strict        equal for two frames of the same stereoisomer, different for
                  a frame and its mirror image when the frame is chiral
    mirror        the strict key with mirror images merged (min of the two)
    image         the strict key the mirror image of this frame has
    coord         as strict, but the configuration AT THE METAL only: organic
                  stereocentres and double bonds are left out (a builder that
                  got a SMILES without stereo picks them at random)
    coord_mirror  coord with mirror images merged
    labels        polyhedron symbol, cis/trans, fac/mer, Delta/Lambda, eta-n,
                  number of organic stereocentres and cis/trans double bonds

Construction (every step is independent of the atom order, of rotation and
of translation, so the keys are invariant by construction):

1. Graph.  Organic bonds from the frame's distance graph
   (``_bond_decollapse._geometric_bonds_frame``), metal-donor bonds from the
   eye's donor reader (``metric_coord_shape._donors``; an eta face is ONE
   donor at the centroid of its atoms).  The colours live on the HEAVY-atom
   graph of the fragments that hold a metal: H atoms, solvent and
   counter-ions do not enter the key.
2. Atom colours.  Weisfeiler-Lehman refinement to convergence, start =
   element; a colour is a blake2b number, so it carries no atom index.  A
   second refinement adds the local stereo: the parity of an atom with four
   heavy neighbours of four different colours (sign of the volume with the
   neighbours in colour order), of an atom with three such neighbours and
   one H, and of a pyramidal P/S/As/Se/Sb/Te with three; and cis/trans at
   the localised acyclic double bonds, which are read from the graph (in
   every maximum matching of the pi atoms), not from a bond-length band.
3. Polyhedron.  Per metal the donor directions are fitted to every reference
   polyhedron of the coordination number (``_burnside_groups._GEO``): cost =
   100 x mean squared deviation of the unit vectors after the best proper
   rotation, minimised over the vertex assignment (exhaustive up to CN 7,
   anchored rotations + assignment + Kabsch above).
4. Configuration.  (polyhedron, colours at the vertices, link matrix = the
   shortest path in the ligand graph between two donors), canonical = the
   minimum over the ROTATION group of the polyhedron.  The mirror image is
   the minimum over the improper coset with all parities flipped; nothing is
   guessed from coordinates.
5. Tolerance.  Two hard decisions sit under the key, and each is probed
   instead of trusted: (a) the best configuration -- every other one whose
   cost is within ``ALT_WINDOW`` is an alternative, ``margin`` is the gap to
   the next one; (b) the eye's donor reading -- every distance to the metal
   is stretched and shrunk by ``SHELL_BAND``, and a probe that reads other
   donors is a second reading of the frame.  ``same_isomer`` (equal keys, or
   the key of one among the alternatives of the other) and ``group_frames``
   are the noise-tolerant equality built on them.  Equal costs are ordered
   by the mirror-merged configuration, so a mirror pair stays a pair.

Not delivered: the CIP configuration index (OC-6-xy) and R/S.  Both need CIP
ranks; the parities here are canonical but they are not R/S.  An equal key
says equal configuration, not similar geometry: ``cost`` is the distortion.

Hook for the frame query (``--where``): ``where_fields()`` is a field table
in the format of ``frame_query.FIELDS``, ``where_values(record)`` the values
per centre.  The identity for the funnel is ``identity()``; ``install(selection)``
plugs it into ``selection.set_isomer_identity`` only when the switch is on.
Nothing in the package imports this module; the bench frame query does, lazily,
only with the switch on (``--one-per-isomer``).
"""
from __future__ import annotations

import hashlib
import itertools
import os
from collections import Counter, deque
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linear_sum_assignment

import delfin.manta._bond_decollapse as bd
from delfin.weddell.detectors import _burnside_groups as _bg
from delfin.weddell.detectors import ez_stereo as _ez
from delfin.weddell.detectors import metric_coord_shape as _shape
from delfin.weddell.detectors import metric_stereo as _mstereo

ENV = "WEDDELL2_ISOKEY2"
#: cost window (units of the fit cost) inside which another configuration is an alternative;
#: 0 = only an exact tie is one (decided after the noise measurement; 0.5 was the trial value)
ALT_WINDOW = float(os.environ.get("WEDDELL2_ISOKEY2_WINDOW", "0"))
#: relative stretch of the metal-donor distances that probes the eye's donor reading
SHELL_BAND = float(os.environ.get("WEDDELL2_ISOKEY2_SHELL", "0.06"))
#: |normalised signed volume| below which a four-connected atom has no parity
FLAT_PARITY = 0.05
#: |triple product| below which a three-connected P/S/As is planar (no parity)
FLAT_PYRAMID = 0.15
_PYRAMID_ELEMENTS = {"P", "As", "S", "Se", "Sb", "Te"}
#: A frame with no H at all (a crystal without H positions): a three-connected
#: C/Si/Ge this pyramidal stands for an sp3 centre whose H is not listed.  An
#: sp3 centre with its H removed has a triple product near 0.77, an sp2 one
#: near 0; between them 0.45 keeps a slightly bent sp2 atom out.  The switch
#: is per frame: a single H anywhere (a hydride, one water H) turns implied H
#: off for the WHOLE frame, and every C then needs its listed H again.
IMPLIED_H_PYRAMID = 0.45
_IMPLIED_H_ELEMENTS = {"C", "Si", "Ge"}
_EXHAUSTIVE_MAX = 7
#: coordination number -> polyhedra of ``_burnside_groups._GEO`` (seesaw left out: its
#: vertex set there is planar and could not carry the chirality of a real seesaw)
POLYHEDRA = {2: ("LIN",), 3: ("TP", "TS"), 4: ("TH", "SQ"), 5: ("TBP", "SP"), 6: ("OH", "TPR"),
             7: ("PBP", "COH"), 8: ("SAP", "DD"), 9: ("TTP",), 10: ("BCSAP", "PAP"), 11: ("CPAP",),
             12: ("ICOS", "CUBO", "HBP")}
SYMBOL = {"LIN": "L-2", "TP": "TP-3", "TS": "TS-3", "TH": "T-4", "SQ": "SP-4", "TBP": "TBPY-5",
          "SP": "SPY-5", "OH": "OC-6", "TPR": "TPR-6", "PBP": "PBPY-7", "COH": "OCF-7",
          "SAP": "SAPR-8", "DD": "DD-8", "TTP": "TPRS-9", "BCSAP": "SAPRS-10", "PAP": "PAPR-10",
          "CPAP": "CPAPR-11", "ICOS": "IC-12", "CUBO": "CUBO-12", "HBP": "HPR-12"}
_GROUPS: Dict[str, Tuple[np.ndarray, tuple, tuple]] = {}
_PERMS: Dict[int, np.ndarray] = {}


def enabled() -> bool:
    """The switch.  Off: nothing of the package reads this module."""
    return os.environ.get(ENV, "0") == "1"


def _h(*parts: Any) -> int:
    return int.from_bytes(hashlib.blake2b(repr(parts).encode(), digest_size=8).digest(), "big")


def _polyhedron(geom: str):
    """(unit vertices, rotation group, improper coset) of a reference polyhedron."""
    hit = _GROUPS.get(geom)
    if hit is None:
        ref = np.asarray(_bg._GEO[geom], dtype=float)
        ref = ref / np.linalg.norm(ref, axis=1, keepdims=True)
        proper, full = _bg.get_groups(geom)
        rot = set(proper)
        # a planar vertex set: the reflection through its plane moves no vertex,
        # so the improper coset is the rotation group itself
        improper = tuple(g for g in full if g not in rot) or tuple(proper)
        hit = _GROUPS[geom] = (ref, tuple(proper), improper)
    return hit


# --------------------------------------------------------------------------
# graph and colours
# --------------------------------------------------------------------------

def _refine(start: Sequence[int], adj: Sequence[Sequence[int]]) -> List[int]:
    col = list(start)
    classes = len(set(col))
    for _ in range(len(col)):
        new = [_h(col[a], tuple(sorted(col[b] for b in adj[a]))) for a in range(len(col))]
        n_new = len(set(new))
        if n_new == classes:
            break
        col, classes = new, n_new
    return col


def _centres(syms, P, adj_org, scale=1.0):
    """Per metal: the donors of the eye as vertices (atoms of the vertex, direction).
    ``scale`` stretches every distance to the metal before the eye reads the donors
    (the probe of ``SHELL_BAND``); directions always come from the frame itself."""
    out = []
    for m in range(len(syms)):
        if not bd._is_metal(syms[m]):
            continue
        Ps = P if scale == 1.0 else P[m] + scale * (P - P[m])
        don = _shape._donors(syms, Ps, m)
        reps, claimed = _shape._hapto_donors(syms, Ps, m)
        verts = []
        for d in don:
            atoms = [d]
            if d in reps:
                seen, todo = {d}, [d]
                while todo:
                    u = todo.pop()
                    for v in adj_org[u]:
                        if v in claimed and v not in seen:
                            seen.add(v)
                            todo.append(v)
                atoms = sorted(seen)
            vec = np.mean([P[a] for a in atoms], axis=0) - P[m]
            norm = float(np.linalg.norm(vec))
            if norm < 1e-6:
                continue
            verts.append((atoms, vec / norm))
        out.append((m, verts))
    return out


def _parities(syms, P, adj, full, col):
    """Parity of the stereocentres, read on the heavy-atom graph (an H is the implied
    fourth neighbour, so a crystal without H positions reads the same).

    With H in the frame a three-connected C needs its listed H (four
    neighbours in ``full``).  In a frame without any H a pyramidal
    three-connected C/Si/Ge (|triple product| >= IMPLIED_H_PYRAMID) is read
    as that centre with its H implied; before, the H-less frame lost the
    parity.  The switch is per frame: a single H anywhere (for example a
    hydride) turns the implied H off for the whole frame.  N is not
    implied: an amine and its ammonium cannot be told apart without the H
    positions."""
    par = [0] * len(syms)
    implied_h = "H" not in syms
    for a in range(len(syms)):
        if bd._is_metal(syms[a]) or syms[a] == "H":
            continue
        nb = sorted(adj[a], key=lambda k: col[k])
        if len({col[k] for k in nb}) != len(nb):
            continue
        if len(nb) == 4:
            vol = _mstereo._signed_vol_norm(a, nb, P)
            if abs(vol) >= FLAT_PARITY:
                par[a] = 1 if vol > 0 else -1
        elif len(nb) == 3 and (len(full[a]) == (3 if syms[a] in _PYRAMID_ELEMENTS else 4)
                               or (implied_h and syms[a] in _IMPLIED_H_ELEMENTS
                                   and len(full[a]) == 3)):
            v = [(P[k] - P[a]) / (np.linalg.norm(P[k] - P[a]) or 1.0) for k in nb]
            vol = float(np.dot(np.cross(v[0], v[1]), v[2]))
            implied = syms[a] not in _PYRAMID_ELEMENTS and len(full[a]) == 3
            if abs(vol) >= (IMPLIED_H_PYRAMID if implied else FLAT_PYRAMID):
                par[a] = 1 if vol > 0 else -1
    return par


def _in_small_ring(i, j, adj, max_ring=8):
    """Is the bond i-j in a ring of at most ``max_ring`` atoms (breadth first, order free)?"""
    dist = {i: 0}
    todo = deque([i])
    while todo:
        u = todo.popleft()
        if dist[u] >= max_ring - 1:
            continue
        for v in adj[u]:
            if (u == i and v == j) or v in dist:
                continue
            if v == j:
                return True
            dist[v] = dist[u] + 1
            todo.append(v)
    return False


def _double_bonds(syms, P, adj, full, adj_org, col):
    """Per atom the cis/trans tokens of the localised acyclic double bonds.

    Read from the GRAPH, not from bond lengths (a length band flips under
    noise): pi atoms are three-connected C, N with two organic neighbours and
    one-connected O/S; a bond between two pi atoms is a double bond when it
    is in EVERY maximum matching of its pi component (a Kekule argument: the
    vinyl bond of styrene is, the bond between two rings and any bond that
    resonance moves is not).  cis/trans = the dihedral of the highest-colour
    substituent on each end."""
    pi = set()
    for a, s in enumerate(syms):
        n_all, n_org = len(full[a]), len(adj_org[a])
        if (s == "C" and n_all == 3) or (s == "N" and n_org == 2 and n_all <= 3) \
                or (s in ("O", "S", "Se") and n_all == 1):
            pi.add(a)
    tokens: Dict[int, List[int]] = {}
    n_ez = 0
    size: Dict[int, int] = {}
    graphs: Dict[int, Any] = {}
    for i in sorted(pi):
        for j in adj_org[i]:
            if j <= i or j not in pi or syms[i] not in ("C", "N") or syms[j] not in ("C", "N"):
                continue
            tops = []
            for a, b in ((i, j), (j, i)):
                subs = sorted((k for k in adj[a] if k != b), key=lambda k: col[k])
                if not subs or (len(subs) > 1 and col[subs[-1]] == col[subs[-2]]):
                    tops = None
                    break
                tops.append(subs[-1])
            if tops is None or _in_small_ring(i, j, adj_org):
                continue
            import networkx as nx
            comp, todo = {i}, [i]
            while todo:
                u = todo.pop()
                for v in adj_org[u]:
                    if v in pi and v not in comp:
                        comp.add(v)
                        todo.append(v)
            root = min(comp)
            if root not in graphs:
                g = nx.Graph()
                g.add_nodes_from(comp)
                g.add_edges_from((u, v) for u in comp for v in adj_org[u] if v in comp and u < v)
                graphs[root] = g
                size[root] = len(nx.max_weight_matching(g, maxcardinality=True))
            g = graphs[root].copy()
            g.remove_edge(i, j)
            if len(nx.max_weight_matching(g, maxcardinality=True)) == size[root]:
                continue                                    # not in every maximum matching
            side = "c" if abs(_ez._dihedral(P, tops[0], i, j, tops[1])) < 90.0 else "t"
            n_ez += 1
            tokens.setdefault(i, []).append(_h("ez", side, col[tops[0]], col[tops[1]]))
            tokens.setdefault(j, []).append(_h("ez", side, col[tops[1]], col[tops[0]]))
    return tokens, n_ez


def _links(verts, adj_org, n_atoms):
    """Link matrix: shortest path in the ligand graph between two vertices (0 = none)."""
    n = len(verts)
    L = [[0] * n for _ in range(n)]
    for a in range(n):
        dist = [-1] * n_atoms
        todo = deque()
        for s in verts[a][0]:
            dist[s] = 0
            todo.append(s)
        while todo:
            u = todo.popleft()
            for v in adj_org[u]:
                if dist[v] < 0:
                    dist[v] = dist[u] + 1
                    todo.append(v)
        for b in range(n):
            if b != a:
                d = [dist[t] for t in verts[b][0] if dist[t] >= 0]
                L[a][b] = min(d) if d else 0
    return L


# --------------------------------------------------------------------------
# polyhedron fit
# --------------------------------------------------------------------------

def _scores(Q, Rp):
    """Kabsch score (sum of q . Rot r) of a batch of assigned reference sets."""
    H = np.einsum("kia,ib->kab", Rp, Q)
    S = np.linalg.svd(H, compute_uv=False)
    return S[:, 0] + S[:, 1] + np.sign(np.linalg.det(H)) * S[:, 2]


def _frame(u, v):
    e2 = v - float(np.dot(u, v)) * u
    if float(np.linalg.norm(e2)) < 1e-6:
        e2 = np.cross(u, [1.0, 0.0, 0.0])
        if float(np.linalg.norm(e2)) < 1e-6:
            e2 = np.cross(u, [0.0, 1.0, 0.0])
    e2 = e2 / np.linalg.norm(e2)
    return np.array([u, e2, np.cross(u, e2)])


def _anchored(Q, R):
    """Local optima of the assignment for large CN: every rotation that puts a
    reference pair on an observed anchor pair, then assignment + Kabsch until stable."""
    n = len(Q)
    found = set()
    anchors, i = [], 0
    for _ in range(2):
        j = int(np.argmin(np.abs(Q @ Q[i]) + (np.arange(n) == i)))
        anchors.append((i, j))
        i = j
    for i, j in set(anchors):
        A = _frame(Q[i], Q[j])
        ang = float(np.dot(Q[i], Q[j]))
        for a in range(n):
            for b in range(n):
                if a == b or abs(float(np.dot(R[a], R[b])) - ang) > 0.7:
                    continue
                rot = A.T @ _frame(R[a], R[b])
                perm = None
                for _ in range(6):
                    cols = linear_sum_assignment(-(Q @ (R @ rot.T).T))[1]
                    new = tuple(int(c) for c in cols)
                    if new == perm:
                        break
                    perm = new
                    if perm in found:
                        break
                    U, _S, Vt = np.linalg.svd(R[list(perm)].T @ Q)
                    D = np.diag([1.0, 1.0, float(np.sign(np.linalg.det(Vt.T @ U.T))) or 1.0])
                    rot = Vt.T @ D @ U.T
                found.add(perm)
    if not found:
        found.add(tuple(int(c) for c in linear_sum_assignment(-(Q @ R.T))[1]))
    perms = np.array(sorted(found), dtype=int)
    return perms, _scores(Q, R[perms])


def _assignments(Q, R):
    """(assignments obs -> vertex, costs) inside the window above the best one."""
    n = len(Q)
    if n <= _EXHAUSTIVE_MAX:
        perms = _PERMS.get(n)
        if perms is None:
            perms = _PERMS[n] = np.array(list(itertools.permutations(range(n))), dtype=int)
        score = _scores(Q, R[perms])
    else:
        perms, score = _anchored(Q, R)
    cost = 100.0 * (2.0 - 2.0 * score / n)
    keep = cost <= float(cost.min()) + ALT_WINDOW + 1e-9
    return perms[keep], cost[keep]


def _canonical(colours, L, group):
    n = len(colours)
    pairs = [(v, w) for v in range(n) for w in range(v + 1, n)]
    return min((tuple(colours[g[v]] for v in range(n)), tuple(L[g[v]][g[w]] for v, w in pairs))
               for g in group)


def _fit_centre(Q, col_plus, col_minus, col_flat, L):
    """Alternatives of one centre, best first: dicts with cost, geom, the assignment
    and the configuration hashes of the frame (plus) and of its mirror image (minus)."""
    n = len(Q)
    best: Dict[Tuple[int, int], dict] = {}
    for geom in POLYHEDRA.get(n, ()):
        R, proper, improper = _polyhedron(geom)
        perms, costs = _assignments(Q, R)
        seen = set()
        for perm, cost in sorted(zip(perms.tolist(), costs.tolist()), key=lambda t: t[1]):
            coset = min(tuple(g[p] for p in perm) for g in proper)
            if coset in seen:
                continue
            seen.add(coset)
            inv = [0] * n
            for obs, vert in enumerate(perm):
                inv[vert] = obs
            Lv = [[L[inv[v]][inv[w]] for w in range(n)] for v in range(n)]
            plus = _h(geom, _canonical([col_plus[i] for i in inv], Lv, proper))
            minus = _h(geom, _canonical([col_minus[i] for i in inv], Lv, improper))
            old = best.get((plus, minus))
            if old is None or cost < old["cost"]:
                flat = [col_flat[i] for i in inv]
                best[(plus, minus)] = {
                    "cost": cost, "geom": geom, "inv": inv, "plus": plus, "minus": minus,
                    "fp": _h(geom, _canonical(flat, Lv, proper)), "fm": _h(geom, _canonical(flat, Lv, improper))}
    return sorted(best.values(), key=lambda r: (round(r["cost"], 6), min(r["plus"], r["minus"]), r["plus"]))


# --------------------------------------------------------------------------
# labels
# --------------------------------------------------------------------------

def _centre_labels(syms, verts, alt, col_flat_v, L):
    """cis/trans, fac/mer, Delta/Lambda and eta-n of the best configuration."""
    geom, inv = alt["geom"], alt["inv"]
    R = _polyhedron(geom)[0]
    n = len(inv)
    anti = {(v, w) for v in range(n) for w in range(n) if v != w and float(np.dot(R[v], R[w])) < -0.95}
    labels: List[Tuple[str, str]] = []                      # (element or "", label)
    by_colour: Dict[int, List[int]] = {}
    for v in range(n):
        by_colour.setdefault(col_flat_v[inv[v]], []).append(v)
    if anti:
        for _colour, vs in sorted(by_colour.items()):
            el = syms[verts[inv[vs[0]]][0][0]]
            if len(vs) == 2:
                labels.append((el, "trans" if (vs[0], vs[1]) in anti else "cis"))
            elif len(vs) == 3 and geom == "OH":
                labels.append((el, "mer" if any((a, b) in anti for a in vs for b in vs) else "fac"))
    if geom == "OH":
        edges = [(v, w) for v in range(n) for w in range(v + 1, n)
                 if 2 <= L[inv[v]][inv[w]] <= 5 and (v, w) not in anti]
        turn = 0.0
        for (a1, a2), (b1, b2) in itertools.combinations(edges, 2):
            if len({a1, a2, b1, b2}) < 4:
                continue
            d1, d2 = R[a2] - R[a1], R[b2] - R[b1]
            r = 0.5 * (R[b1] + R[b2]) - 0.5 * (R[a1] + R[a2])
            hand = float(np.dot(np.cross(d1, d2), r)) * float(np.dot(d1, d2))
            if abs(hand) > 1e-6:                            # skew pair; right-handed helix < 0
                turn += -1.0 if hand < 0 else 1.0
        if turn:
            labels.append(("", "Delta" if turn < 0 else "Lambda"))
    for i in inv:
        if len(verts[i][0]) > 1:
            labels.append((syms[verts[i][0][0]], f"eta{len(verts[i][0])}"))
    return labels


def _formula(syms, verts):
    cnt = Counter(syms[v[0][0]] if len(v[0]) == 1 else f"(eta{len(v[0])}-{syms[v[0][0]]}{len(v[0])})"
                  for v in verts)
    return "".join(f"{k}{c if c > 1 else ''}" for k, c in sorted(cnt.items()))


# --------------------------------------------------------------------------
# the record
# --------------------------------------------------------------------------

def _record(syms, P, adj_org, centres) -> Dict[str, Any]:
    """The record of one donor reading (``centres``) of a frame."""
    n_atoms = len(syms)
    full = [list(a) for a in adj_org]                       # with H and M-D: hybridisation
    for m, verts in centres:
        for atoms, _vec in verts:
            for a in atoms:
                full[m].append(a)
                full[a].append(m)
    # the colours live on the heavy-atom graph: a frame and a crystal that differ only
    # in the number of H atoms (or in H positions) read the same
    adj = [[k for k in nb if syms[k] != "H"] if syms[a] != "H" else [] for a, nb in enumerate(full)]
    metals = [m for m, _verts in centres]
    keep, todo = set(metals), list(metals)                  # fragments without a metal (solvent,
    while todo:                                             # counter-ion) are not part of the key
        u = todo.pop()
        for v in adj[u]:
            if v not in keep:
                keep.add(v)
                todo.append(v)
    if not metals:
        keep = {a for a in range(n_atoms) if syms[a] != "H"}
    flat = _refine([_h("el", s) for s in syms], adj)
    par = _parities(syms, P, adj, full, flat)
    tokens, n_ez = _double_bonds(syms, P, adj, full, adj_org, flat)
    stereo = any(par) or bool(tokens)
    plus = _refine([_h(flat[a], par[a], tuple(sorted(tokens.get(a, ())))) for a in range(n_atoms)],
                   adj) if stereo else flat
    minus = _refine([_h(flat[a], -par[a], tuple(sorted(tokens.get(a, ())))) for a in range(n_atoms)],
                    adj) if any(par) else plus

    def vcol(col, verts):
        return [col[v[0][0]] if len(v[0]) == 1 else _h("eta", tuple(sorted(col[a] for a in v[0])))
                for v in verts]

    recs, cfgs, swaps = [], [], []
    for m, verts in centres:
        n = len(verts)
        rec = {"atom": m, "metal": syms[m], "CN": n, "donors": _formula(syms, verts), "poly": None,
               "cost": None, "margin": None, "chiral": False, "labels": [], "n_alt": 0}
        vp, vm, vf = vcol(plus, verts), vcol(minus, verts), vcol(flat, verts)
        alts = []
        if n in POLYHEDRA:
            L = _links(verts, adj_org, n_atoms)
            alts = _fit_centre(np.array([v[1] for v in verts]), vp, vm, vf, L)
        if alts:
            a0 = alts[0]
            near = [a for a in alts[1:] if a["cost"] <= a0["cost"] + ALT_WINDOW]
            rec.update(poly=SYMBOL[a0["geom"]], cost=round(a0["cost"], 3), chiral=a0["fp"] != a0["fm"],
                       margin=round(alts[1]["cost"] - a0["cost"], 3) if len(alts) > 1 else None,
                       n_alt=len(near), labels=_centre_labels(syms, verts, a0, vf, L))
            cfg = (a0["plus"], a0["minus"], a0["fp"], a0["fm"])
            swaps.append((len(recs), [(a["plus"], a["minus"], a["fp"], a["fm"]) for a in near]))
        else:
            cfg = (_h("CN", n, tuple(sorted(vp))), _h("CN", n, tuple(sorted(vm)))) + (_h("CN", n, tuple(sorted(vf))),) * 2
        cfgs.append(cfg)
        recs.append(rec)

    mcol = [(plus[m], minus[m], flat[m], flat[m]) for m, _verts in centres]
    base = [tuple(sorted(col[a] for a in keep)) for col in (plus, minus, flat, flat)]

    def keys(cfgs_):
        """(strict, mirror, coord, coord_mirror, image) of one choice of configurations."""
        k = [_h(base[i], tuple(sorted((mc[i], c[i]) for mc, c in zip(mcol, cfgs_)))) for i in range(4)]
        return (f"{k[0]:016x}", f"{min(k[0], k[1]):016x}", f"{k[2]:016x}", f"{min(k[2], k[3]):016x}",
                f"{k[1]:016x}", k[0] != k[1], k[2] != k[3])

    strict, mirror, coord, coord_m, image, chiral, coord_chiral = keys(cfgs)
    alt_keys = []
    for idx, near in swaps:
        for cfg in near:
            other = list(cfgs)
            other[idx] = cfg
            alt_keys.append(keys(other)[:4])
    flat_labels = []
    for rec in recs:
        head = f"{rec['metal']} {rec['poly'] or 'CN' + str(rec['CN'])} {rec['donors']}"
        tail = [f"{lab}-{el}" if el else lab for el, lab in rec["labels"]]
        flat_labels.append(head + (": " + ", ".join(tail) if tail else ""))
    n_stereo = sum(1 for p in par if p)
    if n_stereo:
        flat_labels.append(f"{n_stereo} organic stereocentre(s), parity canonical (not R/S)")
    if n_ez:
        flat_labels.append(f"{n_ez} cis/trans double bond(s)")
    return {"strict": strict, "mirror": mirror, "image": image, "chiral": chiral, "coord": coord,
            "coord_mirror": coord_m, "coord_chiral": coord_chiral, "centres": recs, "alts": alt_keys,
            "graph": f"{_h(base[2]):016x}", "n_stereo": n_stereo, "n_ez": n_ez, "labels": flat_labels}


def read_frame(syms: Sequence[str], P) -> Optional[Dict[str, Any]]:
    """The isomer record of one frame (None: no atoms).

    The donors are the eye's reading.  That reading has hard distance cuts, so
    it is probed: every distance to the metal stretched and shrunk by
    ``SHELL_BAND``.  A probe that reads other donors is a second reading of the
    same frame; its keys join the alternatives and ``cn_stable`` is False."""
    syms = list(syms)
    P = np.asarray(P, dtype=float)
    if not len(syms):
        return None
    adj_org: List[List[int]] = [[] for _ in range(len(syms))]
    for i, j in bd._geometric_bonds_frame(syms, P):
        adj_org[i].append(j)
        adj_org[j].append(i)
    centres = _centres(syms, P, adj_org)
    rec = _record(syms, P, adj_org, centres)

    def reading(cs):
        return [(m, sorted(tuple(v[0]) for v in verts)) for m, verts in cs]

    seen = [reading(centres)]
    rec["cn_stable"] = True
    for scale in (1.0 - SHELL_BAND, 1.0 + SHELL_BAND):
        probe = _centres(syms, P, adj_org, scale)
        if reading(probe) in seen:
            continue
        seen.append(reading(probe))
        other = _record(syms, P, adj_org, probe)
        rec["cn_stable"] = False
        rec["alts"] += [(other["strict"], other["mirror"], other["coord"], other["coord_mirror"])] + other["alts"]
    return rec


def isomer_key2(syms: Sequence[str], P, mirror: bool = False) -> Optional[str]:
    """The strict key of a frame, or with ``mirror`` the key that merges mirror images."""
    rec = read_frame(syms, P)
    return None if rec is None else rec["mirror" if mirror else "strict"]


def _level(mirror: bool, coord: bool) -> Tuple[str, int]:
    name = ("coord_mirror" if mirror else "coord") if coord else ("mirror" if mirror else "strict")
    return name, ("strict", "mirror", "coord", "coord_mirror").index(name)


def same_isomer(a: Optional[dict], b: Optional[dict], mirror: bool = False, coord: bool = False) -> bool:
    """Noise-tolerant equality of two records: the keys are equal, or the key of one
    is among the alternatives of the other.  ``coord`` compares the configuration at
    the metal only (organic stereocentres and double bonds left out)."""
    if not a or not b:
        return False
    which, k = _level(mirror, coord)
    ka, kb = a[which], b[which]
    return ka == kb or any(alt[k] == kb for alt in a["alts"]) or any(alt[k] == ka for alt in b["alts"])


def group_frames(records: Sequence[Optional[dict]], mirror: bool = False,
                 coord: bool = False) -> List[Optional[int]]:
    """Isomer groups of an ensemble: frames linked by ``same_isomer`` (single linkage),
    numbered in order of first appearance; None for a frame without a record."""
    which, k = _level(mirror, coord)
    parent = list(range(len(records)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    first: Dict[str, int] = {}
    for i, rec in enumerate(records):
        if rec:
            first.setdefault(rec[which], i)
    for i, rec in enumerate(records):
        if rec:
            for key in [rec[which]] + [alt[k] for alt in rec["alts"]]:
                if key in first:
                    parent[find(i)] = find(first[key])
    names: Dict[int, int] = {}
    return [names.setdefault(find(i), len(names)) if rec else None for i, rec in enumerate(records)]


# --------------------------------------------------------------------------
# hooks: funnel identity and frame query
# --------------------------------------------------------------------------

def identity(mirror: bool = True) -> Callable[[Sequence[str]], Optional[str]]:
    """An isomer identity in the signature of ``selection.IsomerIdentity``."""
    def key(coords: Sequence[str]) -> Optional[str]:
        rows = [str(r).split() for r in coords]
        rows = [r for r in rows if len(r) >= 4]
        try:
            return isomer_key2([r[0] for r in rows], [[float(x) for x in r[1:4]] for r in rows], mirror)
        except Exception:                               # noqa: BLE001
            return None
    return key


def install(selection: Any) -> bool:
    """Hand the identity to the funnel's selection -- only when the switch is on.

    *selection* is the caller's ``delfin.workflows.selection`` module.  This
    file sits in the judge's source tree (delfin/weddell), whose imports must
    all be in the judge's cache key; passing the module in keeps the workflows
    out of that tree."""
    if not enabled():
        return False
    selection.set_isomer_identity(identity(True), "weddell.isomer_key2")
    return True


def where_fields() -> Dict[str, tuple]:
    """Fields for ``frame_query.FIELDS`` (level, value kind, operators, element argument)."""
    same, window = ("=", "!="), ("<", "<=", ">", ">=")
    return {"iso": ("centre", "label", same, "may"), "chiral": ("centre", "int", same, "never"),
            "margin": ("centre", "float", window, "never"),
            "isokey": ("frame", "label", same, "never"), "isokey_m": ("frame", "label", same, "never")}


def where_values(record: dict) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    """(frame values, per-centre values) of a record for the frame query.  ``iso`` is a
    list of (element or "", label); ``iso(Cl)=trans`` holds when ("Cl", "trans") is in it,
    ``iso=Delta`` when a label Delta is in it under any element."""
    frame = {"isokey": record["strict"], "isokey_m": record["mirror"]}
    centres = [{"atom": c["atom"], "iso": list(c["labels"]), "chiral": int(c["chiral"]),
                "margin": c["margin"]} for c in record["centres"]]
    return frame, centres
