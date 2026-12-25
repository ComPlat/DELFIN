"""How pyramidal a three-coordinate nitrogen may be, read from its chemical environment
(switch ``WEDDELL2_SP2N``, off in the package).

Whether a nitrogen is trigonal planar or pyramidal is not a property of the element: it is decided
by what its lone pair is conjugated with. An amide N gives its lone pair to the C=O and is flat; a
pyrrole N is part of an aromatic sextet and is flat; an aniline N is partly conjugated with the ring
and bends by a few degrees; a sulfonamide N has no pi partner and bends clearly; an amine is sp3.
One pyramidality ceiling for every "sp2" nitrogen, or one per neighbour list, is therefore wrong:
too narrow for the anilines and aminophosphines of real crystals, too wide for an amide.

This module gives every three-coordinate N one CLASS, read from the frame's bond graph -- which
atoms are bonded, how many non-metal neighbours each has, which neighbours carry a terminal
chalcogen, which rings are rings of trigonal atoms, the bond lengths that tell a double bond -- and
the Walsh-angle ceiling of that class measured on COD crystals (:data:`N_ENV_CEILING`, generator
``delfin/weddell/tools/calibration/n_env_bands.py``). The class never comes from a SMILES string,
from a list of named molecules or from the atom order, and it does not read the angles it judges.

Classes, in the order of precedence (the first that applies decides; where two effects compete the
stronger conjugation wins: an aryl sulfonamide N is a sulfonamide, not an aniline; an acyl hydrazine
N is an amide; an N-aryl amide N is an amide; an N-sulfonyl or N-phosphoryl azole N is a sulfonamide
or a phosphoramide (the acceptor pulls the lone pair out of the ring; such N bend clearly in
crystals). A class whose lone pair conjugates through an N-X
bond -- amide, amidine, aniline, enamine -- needs that bond at pi-bond length in the frame; when
every such partner sits at single-bond length the conjugation is not realised and the next class
that is realised decides, else ``twisted``):

=============  ================================================================================
side_on        the metal bound to N also binds one of N's substituents as closely as N itself (an
               eta-n bound pi system): the metal sits above the plane by bonding   (strained)
ring3          N in a three-membered ring of non-metal atoms (aziridine type; the bond
               between the two ring neighbours is real: C/N/O/B, or within 1.15 x radii) (strained)
nitro          two terminal O on N at pi-bond length (nitro, nitrate, nitramine N)  (planar)
aromatic       N in a five- or six-membered ring of trigonal atoms (pyrrole type, pyridinium
               type, a pyridine N bound to a metal; not one with a sulfonyl or
               phosphoryl substituent)                                              (planar)
amide          N bound to an unsaturated C that carries a terminal O, S or Se (amide, lactam,
               imide, carbamate, urea, thioamide)                                   (planar)
sulfonamide    N bound to an S that carries a terminal O (sulfonamide, sulfinamide,
               N-sulfonyl azole)                                                    (pyramidal)
phosphoryl     N bound to a P that carries a terminal O, S or Se (phosphoramide)    (pyramidal)
imine          N that carries the pi bond itself (an N=C or N=N bond length)        (planar)
amidine        N bound to an unsaturated C that binds a doubly bonded or two-coordinate N
               (amidine, amidinate, guanidine; a vinylogous enamine N: it bends like an
               aniline on COD crystals)                                             (partial)
aniline        N bound to a C of an aromatic ring (aryl amine)                       (partial)
enamine        N bound to another unsaturated C, or to an aromatic or two-coordinate N
               (N-vinyl, enamine, aminocarbene, N-N=X)                               (partial)
boryl          N bound to a three-coordinate B (empty p orbital)                    (planar)
heavy          N bound to a heavier non-metal (Si, P, S, Ge, As, Se ...; silylamide) (partial)
twisted        N next to an amide, amidine, aryl or vinyl partner, every such bond at
               single-bond length: the lone pair is not conjugated in this frame (a
               twisted N, or one built without the conjugation)                     (pyramidal)
hetero         N bound to an N, O or halogen without a pi partner (hydrazine,
               hydroxylamine)                                                       (pyramidal)
amine          every neighbour saturated (sp3 amine; with a metal, an amido)        (pyramidal)
=============  ================================================================================

Two modifiers refine a class: ``.M`` when the N is bound to one metal (an amido or a coordinated
donor N; the metal's donation decides how flat it is) and ``.H`` when it carries a hydrogen (an
N-H position in an X-ray structure is refined less well than a heavy atom). A key the table lacks
falls back to its PARENT: ``<class>.MH`` -> ``<class>.M`` -> ``<class>``; ``<class>.H`` ->
``<class>``; ``<class>`` -> its family in brackets above (``@planar``, ``@partial``,
``@pyramidal``, ``@strained``; a family pools all its classes). Never a global default: a key
whose whole chain is missing keeps the reading the judge makes without the switch.

The judge calls a structure broken when ANY of its nitrogens of a key lies beyond the ceiling, so
the ceiling is set per crystal: for every COD structure carrying the key, the largest Walsh angle
among its nitrogens of the key; the ceiling is the 95 % upper confidence bound of the p99.9 of that
per-crystal sample (an observed order statistic), so at most one real crystal in a thousand lies
beyond it. A per-nitrogen quantile would be breached by crystals that carry many nitrogens of one
class. The bound must still have at least two crystals above it (a crystal corpus carries a few
disordered entries in its extreme tail; it must not rest on them). It exists only when about 6300
crystals or more carry the key, so the sample-size rule is the statistics itself; a smaller key
reads its parent, unless its own crystals refute the parent's ceiling (significantly more than one
in a thousand above it; then its own bound, see the generator).

How the ceiling is read: every class (planar and partial; with every modifier) reads the smaller of
its class ceiling and the ceiling the judge reads without the switch (the one of the neighbour
list). The class adds a finding where the neighbour list is wider than what crystals of the class
show, and it never takes one away: every N the base finds is still found, so the switch is never
worse than the base by construction. The pyramidal and strained families have no bound on COD and
keep the base reading.
The Walsh angle is the one
``pyramidal_sp2`` reports
(:mod:`find_pyramidalization`), so a ceiling and a finding are on one scale. A N bound to two or
more metals (a bridge) is never classed: ``adapt_pyramidalization`` does not judge it either.
"""
from __future__ import annotations

import math
import os
from typing import Dict, List, Optional, Sequence, Tuple

from delfin.crystaltables import table
from delfin.weddell.detectors import find_pyramidalization as _PYR
from delfin.weddell.detectors._n_env_band_table import N_ENV_CEILING_DEFAULT

#: Elements that are not metals for this classification. Every other element bound to N is a metal
#: (its donation, not its conjugation, decides the N's shape). Metalloids that form covalent
#: N-substituent bonds (B, Si, Ge, As, Sb, Te) stay on the non-metal side.
NON_METALS = frozenset("H B C N O F Si P S Cl Ge As Se Br Sb Te I".split())
#: Terminal chalcogens that make a carbonyl-type acceptor (C=O, C=S, C=Se).
_CHALCOGEN = frozenset(("O", "S", "Se"))
_HALOGEN = frozenset(("F", "Cl", "Br", "I"))
#: Ring atoms whose sigma-graph contact is a ring bond of an aziridine-type ring without a tighter test.
_RING3_ATOMS = frozenset(("B", "C", "N", "O"))

#: The classes in their order of precedence (see the module text) and the family of each.
CLASSES = ("side_on", "ring3", "nitro", "aromatic", "amide", "sulfonamide", "phosphoryl", "imine", "amidine",
           "aniline", "enamine", "boryl", "heavy", "twisted", "hetero", "amine")
FAMILY = {"side_on": "strained", "ring3": "strained",
          "nitro": "planar", "aromatic": "planar", "amide": "planar", "imine": "planar",
          "boryl": "planar",
          "amidine": "partial", "aniline": "partial", "enamine": "partial", "heavy": "partial",
          "sulfonamide": "pyramidal", "phosphoryl": "pyramidal", "twisted": "pyramidal", "hetero": "pyramidal",
          "amine": "pyramidal"}

#: Walsh-angle ceiling (deg) of every class key on COD crystals: the 95 % upper confidence bound of
#: the p99.9, over the crystals carrying the key, of their largest N of the key.  Keys too small for
#: the bound are left out, so the reader falls back to the parent key.  A licensee replaces it from
#: the CSD through the crystal-tables register (embedded/n_environment.N_ENV_CEILING.tsv, rows
#: key<TAB>ceiling; the same generator on a CSD export).
N_ENV_CEILING: Dict[str, float] = table(
    "n_environment.N_ENV_CEILING", default=N_ENV_CEILING_DEFAULT,
    generator={"cod": "delfin/weddell/tools/calibration/n_env_bands.py --corpus <COD clean_v2> --exclude-suffix 0",
               "csd": "delfin/weddell/tools/calibration/n_env_bands.py --corpus <CSD export>"},
    source="COD",
    what=("Walsh-angle ceiling (deg; 95 % upper bound of the p99.9 over the crystals of their largest N "
          "of the class) of a three-coordinate N per chemical environment class read from the bond "
          "graph, by precedence: side_on (metal also binds a substituent), ring3 (aziridine type), "
          "nitro (two terminal O at pi length), aromatic (ring of trigonal atoms), "
          "amide (N-C(=O|S|Se)), sulfonamide (N-S with terminal O, also on a ring N; before aromatic), "
          "phosphoryl (N-P with terminal O|S|Se, also on a ring N), "
          "imine (N=C|N), amidine (N-C=N), aniline (N-aryl C), enamine (N-unsaturated C), boryl (N-BR2), "
          "heavy (N-Si|P|S|Ge|As|Se ...), twisted (an amide, amidine, aryl or vinyl partner only at "
          "single-bond length), hetero (N-N|O|halogen), amine (sp3); the conjugation classes need the "
          "N-partner bond at pi length; modifiers .M (one metal), "
          ".H (an N-H), .MH; parents .MH -> .M -> class -> @family (planar, partial, pyramidal, strained); "
          "read by full_verdict pyramidal_sp2 under WEDDELL2_SP2N as the smaller of this ceiling and the "
          "neighbour-list ceiling: the class only tightens"))


def sp2n_on() -> bool:
    """The switch, read at call time (a test sets it in a fresh process)."""
    return os.environ.get("WEDDELL2_SP2N", "0").strip() == "1"


def _cov(sym: str) -> float:
    return _PYR._COV_R.get(sym, 1.50)


def _dd(P, i: int, j: int) -> float:
    a, b = P[i], P[j]
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _nenv_is_metal(sym: str) -> bool:
    return sym not in NON_METALS


def sigma_graph(syms: Sequence[str], P) -> List[List[int]]:
    """Every atom's sigma neighbours, as ``analyze_pyramidalization`` sees them: heavy atoms bonded
    within 1.30 x the sum of covalent radii, each H on its single nearest heavy atom."""
    n = len(syms)
    heavy = [i for i in range(n) if syms[i] != "H"]
    nb: List[List[int]] = [[] for _ in range(n)]
    for a in range(len(heavy)):
        i = heavy[a]
        for b in range(a + 1, len(heavy)):
            j = heavy[b]
            if _dd(P, i, j) <= 1.30 * (_cov(syms[i]) + _cov(syms[j])):
                nb[i].append(j)
                nb[j].append(i)
    rh = _cov("H")
    for h in range(n):
        if syms[h] != "H":
            continue
        best, best_d = None, 1e9
        for i in heavy:
            dd = _dd(P, h, i)
            if dd <= 1.30 * (_cov(syms[i]) + rh) and dd < best_d:
                best, best_d = i, dd
        if best is not None:
            nb[best].append(h)
            nb[h].append(best)
    return nb


class _Graph:
    """The frame's bond graph with the few derived facts the classes read."""

    def __init__(self, syms: Sequence[str], P):
        self.syms = list(syms)
        self.P = [tuple(float(x) for x in p) for p in P]
        self.nb = sigma_graph(self.syms, self.P)
        self._arom: Optional[set] = None

    def nonmetal_nb(self, i: int) -> List[int]:
        return [j for j in self.nb[i] if not _nenv_is_metal(self.syms[j])]

    def heavy_nonmetal_nb(self, i: int) -> List[int]:
        return [j for j in self.nb[i] if self.syms[j] != "H" and not _nenv_is_metal(self.syms[j])]

    def unsaturated(self, i: int) -> bool:
        """A C or B with at most three non-metal neighbours (H counted, metals not: a carbene,
        cyclometalated or metal-bound carboxylate C stays unsaturated); a saturated C has four."""
        return len(self.nonmetal_nb(i)) <= 3

    def terminal(self, i: int) -> bool:
        """A heavy atom whose only non-metal neighbour is the one it hangs on (a C=O oxygen, also
        when a metal binds it)."""
        return len(self.nonmetal_nb(i)) == 1

    def _ring_ok(self, ring: Sequence[int]) -> bool:
        """A ring of trigonal atoms: C and B with three non-metal neighbours (two when a metal binds
        it: a cyclometalated or carbene C), N with two or three, a chalcogen with two; mean bond
        length at most 1.48 A (a saturated ring is near 1.50)."""
        for k in ring:
            s, c = self.syms[k], len(self.nonmetal_nb(k))
            if s in ("C", "B"):
                if not (c == 3 or (c == 2 and len(self.nb[k]) > 2)):
                    return False
            elif s == "N":
                if c not in (2, 3):
                    return False
            elif s in _CHALCOGEN:
                if c != 2:
                    return False
            else:
                return False
        mean = sum(_dd(self.P, ring[t], ring[(t + 1) % len(ring)]) for t in range(len(ring))) / len(ring)
        return mean <= 1.48

    def aromatic_atoms(self) -> set:
        """Atoms of five- and six-membered rings of trigonal non-metal atoms (connectivity and bond
        lengths, not planarity: a ring atom built out of plane stays a ring atom)."""
        if self._arom is not None:
            return self._arom
        out: set = set()
        seen: set = set()
        n = len(self.syms)
        adj = [self.heavy_nonmetal_nb(i) for i in range(n)]
        for start in range(n):
            if self.syms[start] == "H" or _nenv_is_metal(self.syms[start]):
                continue
            stack = [(start, [start])]
            while stack:
                node, path = stack.pop()
                for nxt in adj[node]:
                    if nxt == start and len(path) in (5, 6):
                        key = frozenset(path)
                        if key not in seen:
                            seen.add(key)
                            if self._ring_ok(path):
                                out.update(path)
                    elif nxt > start and nxt not in path and len(path) < 6:
                        stack.append((nxt, path + [nxt]))
        self._arom = out
        return out

    def side_on(self, i: int) -> bool:
        """The metal bound to N binds one of N's substituent atoms as closely as N itself (at most
        0.25 A longer than M-N, and within 1.15 x the covalent radii): the N is part of a side-on
        (eta-n) bound pi system and its metal sits above the plane by bonding.  The ortho C of a
        sigma-bound pyridine (about 0.8 A longer than M-N) and the central C of a four-membered
        chelate (about 0.4 A longer) are not side-on."""
        for m in self.nb[i]:
            if not _nenv_is_metal(self.syms[m]):
                continue
            d_mn = _dd(self.P, m, i)
            for j in self.heavy_nonmetal_nb(i):
                d_mj = _dd(self.P, m, j)
                if d_mj <= d_mn + 0.25 and d_mj <= 1.15 * (_cov(self.syms[m]) + _cov(self.syms[j])):
                    return True
        return False

    def ring3_bond(self, a: int, b: int) -> bool:
        """A real ring bond between two neighbours of one N: both are C/N/O/B (the sigma graph's
        1.30 x radii is a bond there), or the contact is within 1.15 x the covalent radii. Two heavy
        substituents on one N sit close by geometry alone (a folded N(SiMe3)3 brings Si...Si inside
        1.30 x the radii without a Si-Si bond), so that 1,3 contact is no ring."""
        if b not in self.nb[a]:
            return False
        sa, sb = self.syms[a], self.syms[b]
        if sa in _RING3_ATOMS and sb in _RING3_ATOMS:
            return True
        return _dd(self.P, a, b) <= 1.15 * (_cov(sa) + _cov(sb))

    def in_ring3(self, i: int) -> bool:
        hv = self.heavy_nonmetal_nb(i)
        return any(self.ring3_bond(a, b) for x, a in enumerate(hv) for b in hv[x + 1:])


def _double_to(g: _Graph, i: int, j: int) -> bool:
    """A double-bond length between i and j (find_pyramidalization's cutoffs, the bond classes of the
    neighbour-list signature).  The raw length, as built: projecting it onto the substituent plane
    would read every pyramidal enamine as an imine."""
    cut = _PYR._double_cutoff(g.syms[i], g.syms[j])
    return cut is not None and _dd(g.P, i, j) <= cut


def _pi_length(g: _Graph, i: int, j: int) -> bool:
    """A bond length with pi character (find_pyramidalization's conjugation cutoffs): two terminal
    O at single-bond length on one N are a disordered or mis-refined group, not a nitro group."""
    cut = _PYR._conj_cutoff(g.syms[i], g.syms[j])
    return cut is not None and _dd(g.P, i, j) <= cut


def _carries_terminal(g: _Graph, j: int, n: int, elements) -> bool:
    return any(k != n and g.syms[k] in elements and g.terminal(k) for k in g.heavy_nonmetal_nb(j))


def _base_class(g: _Graph, n: int) -> str:
    """The class of the three-coordinate N ``n`` (module text: precedence order)."""
    syms = g.syms
    nbs = g.heavy_nonmetal_nb(n)
    arom = g.aromatic_atoms()
    if g.side_on(n):
        return "side_on"
    if g.in_ring3(n):
        return "ring3"
    if sum(1 for j in nbs if syms[j] == "O" and g.terminal(j) and _pi_length(g, n, j)) >= 2:
        return "nitro"
    if n in arom:
        # a sulfonyl or phosphoryl on a ring N pulls the lone pair out of the ring: N-sulfonyl azoles
        # bend clearly in crystals, so the acceptor decides
        if any(syms[j] == "S" and _carries_terminal(g, j, n, ("O",)) for j in nbs):
            return "sulfonamide"
        if any(syms[j] == "P" and _carries_terminal(g, j, n, _CHALCOGEN) for j in nbs):
            return "phosphoryl"
        return "aromatic"
    # a class whose lone pair conjugates through an N-X bond (amide, amidine, aniline, enamine) needs
    # that bond at pi length in the frame: a partner at single-bond length is not conjugated here
    # (a twisted N, or one built without the conjugation) and does not make the class
    unrealized = False
    amide = [j for j in nbs if syms[j] == "C" and g.unsaturated(j) and _carries_terminal(g, j, n, _CHALCOGEN)]
    if any(_pi_length(g, n, j) for j in amide):
        return "amide"
    unrealized |= bool(amide)
    if any(syms[j] == "S" and _carries_terminal(g, j, n, ("O",)) for j in nbs):
        return "sulfonamide"
    if any(syms[j] == "P" and _carries_terminal(g, j, n, _CHALCOGEN) for j in nbs):
        return "phosphoryl"
    if any(syms[j] in ("C", "N") and _double_to(g, n, j) for j in nbs):
        return "imine"
    conj = (
        ("amidine", [j for j in nbs if syms[j] == "C" and g.unsaturated(j) and any(
            k != n and syms[k] == "N" and (_double_to(g, j, k) or len(g.nonmetal_nb(k)) <= 2)
            for k in g.heavy_nonmetal_nb(j))]),
        ("aniline", [j for j in nbs if syms[j] == "C" and j in arom]),
        ("enamine", [j for j in nbs if (syms[j] == "C" and g.unsaturated(j))
                     or (syms[j] == "N" and (j in arom or len(g.nonmetal_nb(j)) <= 2))]),
    )
    for name, partners in conj:
        if any(_pi_length(g, n, j) for j in partners):
            return name
        unrealized |= bool(partners)
    if any(syms[j] == "B" and g.unsaturated(j) for j in nbs):
        return "boryl"
    if any(syms[j] not in ("B", "C", "N", "O") and syms[j] not in _HALOGEN for j in nbs):
        return "heavy"
    if unrealized:
        return "twisted"
    if any(syms[j] in ("N", "O") or syms[j] in _HALOGEN for j in nbs):
        return "hetero"
    return "amine"


def classify_n(syms: Sequence[str], P, graph: Optional[_Graph] = None) -> Dict[int, str]:
    """``{atom index: class key}`` for every three-coordinate N of the frame bound to at most one
    metal (key ``<class>``, ``<class>.H``, ``<class>.M`` or ``<class>.MH``)."""
    g = graph or _Graph(syms, P)
    out: Dict[int, str] = {}
    for n, s in enumerate(g.syms):
        if s != "N" or len(g.nb[n]) != 3:
            continue
        n_m = sum(1 for j in g.nb[n] if _nenv_is_metal(g.syms[j]))
        if n_m >= 2:
            continue
        n_h = sum(1 for j in g.nb[n] if g.syms[j] == "H")
        mod = ("M" if n_m else "") + ("H" if n_h else "")
        out[n] = _base_class(g, n) + ("." + mod if mod else "")
    return out


def parents(key: str) -> List[str]:
    """The key and its parents in lookup order: ``x.MH`` -> ``x.M`` -> ``x`` -> ``@family``;
    ``x.H`` / ``x.M`` -> ``x`` -> ``@family``."""
    base, _, mod = key.partition(".")
    chain = [key]
    if mod == "MH":
        chain.append(base + ".M")
    if mod:
        chain.append(base)
    if base in FAMILY:
        chain.append("@" + FAMILY[base])
    return chain


def ceiling_for(key: str, ceilings: Optional[Dict[str, float]] = None) -> Optional[Tuple[str, float]]:
    """``(key read, ceiling)`` of the nearest key on the parent chain the table holds, else None.
    A ``nan`` row (a licensee replace table whose corpus gives that key no bound) is no ceiling:
    the key reads its parent."""
    tb = N_ENV_CEILING if ceilings is None else ceilings
    for k in parents(key):
        if k in tb and not math.isnan(float(tb[k])):
            return k, float(tb[k])
    return None


def n_ceiling(key: str, thr: float, label: str) -> Tuple[float, str]:
    """The Walsh ceiling of a nitrogen of class ``key`` and its label (``pyramidal_sp2`` under the
    switch). ``thr``/``label`` are the reading without the switch (the neighbour-list ceiling).

    A key whose chain the table lacks keeps them. The class only ever TIGHTENS: a class ceiling
    below ``thr`` is read, one at or above it keeps the base reading and its label, so every
    finding of the base stays, byte for byte (never worse by construction, every family)."""
    hit = ceiling_for(key)
    if hit is None:
        return thr, label
    read, ceil = hit
    if ceil >= thr:
        return thr, label
    return ceil, f"N class[{key}" + (f" -> {read}" if read != key else "") + "] COD ceiling"


def walsh_and_sum(P, n: int, nbrs: Sequence[int]) -> Tuple[float, float]:
    """Walsh angle (deg, as ``analyze_pyramidalization``) and the sum of the three bond angles at N."""
    p = P[n]
    vs = [tuple(P[k][t] - p[t] for t in range(3)) for k in nbrs]
    norms = [math.sqrt(sum(x * x for x in v)) for v in vs]

    def _nenv_angle(u, nu, v, nv):
        if nu < 1e-9 or nv < 1e-9:
            return 0.0
        return math.degrees(math.acos(max(-1.0, min(1.0, sum(x * y for x, y in zip(u, v)) / (nu * nv)))))

    total = (_nenv_angle(vs[0], norms[0], vs[1], norms[1]) + _nenv_angle(vs[0], norms[0], vs[2], norms[2])
             + _nenv_angle(vs[1], norms[1], vs[2], norms[2]))
    a, b, c = (P[k] for k in nbrs)
    v1 = tuple(b[t] - a[t] for t in range(3))
    v2 = tuple(c[t] - a[t] for t in range(3))
    nrm = (v1[1] * v2[2] - v1[2] * v2[1], v1[2] * v2[0] - v1[0] * v2[2], v1[0] * v2[1] - v1[1] * v2[0])
    m = math.sqrt(sum(x * x for x in nrm))
    r_mean = sum(norms) / 3.0
    if m < 1e-9 or r_mean < 1e-6:
        return 0.0, total
    oop = abs(sum((p[t] - a[t]) * nrm[t] for t in range(3)) / m)
    return math.degrees(math.atan2(oop, r_mean)), total


def n_environment_records(syms: Sequence[str], P) -> List[Dict]:
    """One record per classed N: index, class key, Walsh angle, angle sum (the generator's input)."""
    g = _Graph(syms, P)
    out = []
    for n, key in sorted(classify_n(syms, P, g).items()):
        w, s = walsh_and_sum(g.P, n, g.nb[n])
        out.append({"atom_idx": n, "class": key, "walsh_deg": w, "angle_sum_deg": s})
    return out
