#!/usr/bin/env python3
"""_polya_theory.py — pure-math Pólya / Cauchy–Frobenius (Burnside) library.

Computes the *theoretically expected* number of distinct coordination
isomers for a given coordination polyhedron + donor multiset + chelate
constraint, using only **group theory** (no DELFIN pipeline state).

The detector built on top of this is the Tier-1 acceptance metric for
DELFIN's unique value contract — *completeness of isomer enumeration*
(see ``feedback_isomer_completeness_contract.md``).  DFT / xTB can
refine a structure but cannot enumerate isomers; DELFIN's value is the
number of distinct coordination isomers per SMILES that it can deliver.

Mathematical foundation
-----------------------

For a coordination polyhedron of n vertices with point group G acting on
the vertex set, and a donor multiset M = (t_1,…,t_n) (positions store
discrete *types* — element-symbol + ligand-fragment-id), the number of
**distinct labellings up to G** is given by the Cauchy–Frobenius lemma::

    N_iso = (1/|G|) · Σ_{g ∈ G}  | Fix(g) ∩ Legal |

where ``Legal`` is the subset of labellings that respect the chelate
constraint (chelating donor pairs must be cis = NOT in a trans-pair
slot for ``geom``).  For tractable CN ≤ 12 we evaluate the count by
explicit orbit-min canonicalisation: every legal labelling is reduced
to its lex-min G-orbit representative, and the distinct representatives
are counted.  This is equivalent to the Cauchy–Frobenius formula and
exact (no Monte-Carlo, no approximation).

Universal-fundamental
---------------------

The library performs NO element / metal / refcode / SMILES-pattern
matching.  Every count is derived from:

  * The polyhedron's vertex set (DELFIN's idealised geometries, mirrored
    from ``delfin.manta._burnside_groups._GEO``)
  * Its full point-group permutation group ``G`` (computed once,
    cached, via ``delfin.manta._burnside_groups.get_groups``)
  * The position-trans-pair list ``_TOPO_TRANS_POSITIONS`` (mirrored
    from ``delfin.smiles_converter``)
  * The user-supplied donor multiset (sequence of strings of arbitrary
    length matching ``n``) — any element / charge / isotope label allowed
  * The user-supplied chelate-pair constraint (frozenset of donor indices
    that must be cis)

For polyhedra not in the registry, the library falls back to **identity
group only** (= return raw multinomial count, an upper bound).

Public API
----------

* :func:`count_isomers(geom, donor_labels, chelate_pairs, achiral=True)`
* :func:`count_combined(donor_labels, allowed_geoms, chelate_pairs, achiral=True)`
* :func:`default_geoms_for_cn(cn)`
* :func:`pretty_cell_descriptor(class_, cn, donor_labels, chelate_pattern,
  period)`

All functions are deterministic, side-effect-free, and import-cheap
(constants + lazy group cache via ``delfin.manta._burnside_groups``).
"""
from __future__ import annotations

import itertools
import os
import sys
from collections import Counter
from typing import Dict, FrozenSet, Iterable, List, Sequence, Set, Tuple


# ---------------------------------------------------------------------------
# DELFIN imports (point-group permutations + trans-position table)
# PATH-FREE: `delfin` is importable in the caller's environment (mirroring
# `import delfin.manta._bond_decollapse as bd`).  An optional DELFIN_DIR env var may
# prepend an override checkout, but there is NO hard-coded machine path here.
# ---------------------------------------------------------------------------
_DELFIN_DIR = os.environ.get("DELFIN_DIR")
if _DELFIN_DIR and _DELFIN_DIR not in sys.path:
    sys.path.insert(0, _DELFIN_DIR)

# PRIVATE + MOVE-READY: prefer the copy VENDORED alongside the eye (delfin/weddell/detectors/
# _burnside_groups.py — pure group theory, license-clean) so the isomer-completeness axis works
# regardless of which delfin checkout is on sys.path.  Fall back to delfin's copy for parity.
try:
    from delfin.weddell.detectors._burnside_groups import get_groups, group_size  # vendored in delfin/weddell/detectors
except Exception:
    try:
        from delfin.manta._burnside_groups import get_groups, group_size  # noqa: E402
    except Exception as _exc:  # pragma: no cover
        raise RuntimeError(
            "Cannot import _burnside_groups (vendored copy delfin/weddell/detectors/_burnside_groups.py "
            f"missing AND delfin.manta._burnside_groups unavailable): {_exc}"
        )


# ---------------------------------------------------------------------------
# Polyhedron trans-position table (mirrors smiles_converter._TOPO_TRANS_POSITIONS)
# ---------------------------------------------------------------------------
_TRANS_POSITIONS: Dict[str, List[Tuple[int, int]]] = {
    'LIN': [(0, 1)],
    'TP':  [],
    'TS':  [(0, 1)],
    'OH':  [(0, 1), (2, 3), (4, 5)],
    'SQ':  [(0, 1), (2, 3)],
    'TH':  [],
    'TBP': [(0, 1)],
    'SP':  [(1, 3), (2, 4)],
    'PBP': [(0, 1)],
    'SAP': [(0, 6), (1, 7), (2, 4), (3, 5)],
    'DD':  [(0, 2), (1, 3), (4, 6), (5, 7)],
    'SS':  [(0, 1)],
    'TPR': [],
    'COH': [(0, 1), (2, 3), (4, 5)],
    'TTP': [],
    'BCSAP': [(0, 2), (1, 3), (4, 6), (5, 7), (8, 9)],
    'PAP':   [(0, 7), (1, 8), (2, 9), (3, 5), (4, 6)],
    'CPAP':  [],
    'ICOS':  [(0, 6), (1, 7), (2, 8), (3, 9), (4, 10), (5, 11)],
    'CUBO':  [(0, 2), (1, 3), (4, 6), (5, 7), (8, 10), (9, 11)],
    'HBP':   [(0, 3), (1, 4), (2, 5), (6, 9), (7, 10), (8, 11)],
}

# CN → list of polyhedra DELFIN enumerates by default (the union over all
# metals, ignoring metal-specific preference orderings — we want the full
# theoretical reach across the polyhedron set DELFIN supports).
# CN10+ requires DELFIN_CN_HIGH_ENABLE=1; we include them so that
# completeness_ratio is computable when the flag is set.
_CN_TO_GEOMS: Dict[int, List[str]] = {
    2: ['LIN'],
    3: ['TP', 'TS'],
    4: ['SQ', 'TH', 'SS'],
    5: ['TBP', 'SP'],
    6: ['OH', 'TPR'],
    7: ['PBP', 'COH'],
    8: ['SAP', 'DD'],
    9: ['TTP'],
    10: ['BCSAP', 'PAP'],
    11: ['CPAP'],
    12: ['ICOS', 'CUBO', 'HBP'],
}


def default_geoms_for_cn(cn: int) -> List[str]:
    """Return the polyhedra DELFIN considers for the given coordination number.

    Empty list for unsupported CN (< 2 or > 12).
    """
    return list(_CN_TO_GEOMS.get(int(cn), []))


# ---------------------------------------------------------------------------
# Chelate-constraint legality
# ---------------------------------------------------------------------------


def _labelling_legal(perm: Tuple[int, ...],
                     chelate_pairs: Sequence[FrozenSet[int]],
                     trans_pairs: Sequence[Tuple[int, int]]) -> bool:
    """Return True iff every chelate pair's two donors are NOT in a trans
    slot.

    ``perm[position] = donor_listidx``.  Convert to ``listidx → position``
    and check that for every chelate-pair {a, b}, the positions of a and b
    are NOT a trans pair of the polyhedron.
    """
    if not chelate_pairs or not trans_pairs:
        return True
    listidx_to_pos = {li: pos for pos, li in enumerate(perm)}
    trans_set = {frozenset((a, b)) for a, b in trans_pairs}
    for cp in chelate_pairs:
        cp_pair = list(cp)
        if len(cp_pair) != 2:
            continue
        a, b = cp_pair
        if a not in listidx_to_pos or b not in listidx_to_pos:
            continue
        pos_pair = frozenset((listidx_to_pos[a], listidx_to_pos[b]))
        if pos_pair in trans_set:
            return False
    return True


# ---------------------------------------------------------------------------
# Core counter
# ---------------------------------------------------------------------------


def _types_canonical(types: Sequence[str], group_perms: Iterable[Tuple[int, ...]]) -> Tuple[str, ...]:
    """Lex-min orbit representative of ``types`` under ``group_perms``.

    Each permutation g maps vertex i → g[i] (i.e. the donor at position
    i moves to position g[i] under the rotation).  The transported
    labelling is ``types_t[g[i]]`` for i in range(n).
    """
    types_t = tuple(types)
    n = len(types_t)
    best = types_t
    for g in group_perms:
        if len(g) != n:
            continue
        candidate = tuple(types_t[g[i]] for i in range(n))
        if candidate < best:
            best = candidate
    return best


def _cycle_structure(perm: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return the sorted tuple of cycle lengths of ``perm``."""
    n = len(perm)
    visited = [False] * n
    cycles: List[int] = []
    for i in range(n):
        if visited[i]:
            continue
        j = i
        length = 0
        while not visited[j]:
            visited[j] = True
            j = perm[j]
            length += 1
        cycles.append(length)
    return tuple(sorted(cycles))


def _fix_count_for_cycle_structure(cycle_lengths: Tuple[int, ...],
                                   label_counts: Tuple[int, ...]) -> int:
    """Number of multiset-labelings (where multiplicities = ``label_counts``)
    fixed by a permutation with the given cycle structure.

    A labelling is fixed iff every cycle is monochromatic.  We count the
    number of ways to partition the cycles by label such that the sum of
    cycle-lengths assigned to label i equals ``label_counts[i]``.

    DP signature: state = remaining label counts; transition = pick a label
    for the next cycle.  Cycles are interchangeable (any cycle of length L
    is equivalent to any other of the same length) — we group cycles by
    length and use multinomial coefficients accordingly.

    Returns an int — exact, no approximation.
    """
    from math import factorial

    # Group cycles by length: {length: count}
    cyc_by_len: Dict[int, int] = {}
    for c in cycle_lengths:
        cyc_by_len[c] = cyc_by_len.get(c, 0) + 1

    n_labels = len(label_counts)

    # DP over cycle-lengths (in any order).  State = (label_counts_remaining)
    # Value = number of ways.
    # Distribute m cycles of length L among labels such that label i
    # receives k_i cycles (sum k_i == m) and each label i has its
    # remaining count reduced by k_i * L.
    # Number of ways for THIS partition = multinomial(m; k_0,…,k_{n-1}).

    state = (tuple(label_counts),)  # we'll evolve a dict of state -> ways
    ways: Dict[Tuple[int, ...], int] = {tuple(label_counts): 1}

    for length, m in sorted(cyc_by_len.items()):
        new_ways: Dict[Tuple[int, ...], int] = {}
        # Enumerate compositions of m into n_labels non-negative parts where
        # k_i * length <= remaining[i] for each state.
        for remaining, w in ways.items():
            # Iterate over compositions k = (k_0, …, k_{n-1}) with sum == m
            # and k_i * length <= remaining[i].
            # Use recursion via helper.
            def _enum(idx: int, m_left: int, k: List[int],
                      rem: List[int]):
                if idx == n_labels - 1:
                    if m_left * length <= rem[idx]:
                        k.append(m_left)
                        rem[idx] -= m_left * length
                        # multinomial coeff
                        coeff = factorial(m)
                        for ki in k:
                            coeff //= factorial(ki)
                        key = tuple(rem)
                        new_ways[key] = new_ways.get(key, 0) + w * coeff
                        k.pop()
                        rem[idx] += m_left * length
                    return
                max_k = min(m_left, rem[idx] // length)
                for ki in range(max_k + 1):
                    k.append(ki)
                    rem[idx] -= ki * length
                    _enum(idx + 1, m_left - ki, k, rem)
                    rem[idx] += ki * length
                    k.pop()

            _enum(0, m, [], list(remaining))
        ways = new_ways

    # Final ways: states where all remaining == 0
    zero = tuple([0] * n_labels)
    return ways.get(zero, 0)


def count_isomers(geom: str,
                  donor_labels: Sequence[str],
                  chelate_pairs: Sequence[FrozenSet[int]] = (),
                  achiral: bool = True) -> Tuple[int, int]:
    """Compute the theoretical isomer count for one polyhedron.

    Parameters
    ----------
    geom : str
        Polyhedron code (e.g. ``'OH'``, ``'TBP'``, ``'SAP'``).
    donor_labels : sequence of str
        Donor element / type labels.  Length must equal the polyhedron's
        vertex count.
    chelate_pairs : sequence of frozenset[int], default ()
        Pairs of donor-list indices that must remain cis.  Each frozenset
        contains exactly two donor indices.
    achiral : bool, default True
        If True, quotient by the FULL point group (mirror-image isomers
        collapse — apples-to-apples with DELFIN's achiral-by-construction
        canonical forms).  If False, quotient by proper rotations only
        (Λ / Δ enantiomer pairs counted distinctly).

    Returns
    -------
    (n_iso, n_legal_perms) : tuple of int
        ``n_iso``      : distinct G-orbits of legal labellings
        ``n_legal_perms``: total legal labellings (before quotient)
                          (== 0 when fast-path Cauchy-Frobenius used; the
                           orbit count is exact regardless)
    """
    n = len(donor_labels)
    proper_perms, full_perms = get_groups(geom)
    group = full_perms if achiral else proper_perms

    # Fall-back when no point group available for this n (unknown geom)
    if not group or all(len(g) != n for g in group):
        # Identity-only: orbit count = number of distinct labelling tuples
        # (a labelling tuple is (donor_labels[π(0)], donor_labels[π(1)], …)
        #  where π ranges over donor-permutations).  This collapses to the
        #  set of all distinct ORDERED multisets of donor_labels.
        cnt = Counter(donor_labels)
        seen: Set[Tuple[str, ...]] = set()
        for perm in itertools.permutations(range(n)):
            if not _labelling_legal(perm, chelate_pairs, _TRANS_POSITIONS.get(geom, [])):
                continue
            seen.add(tuple(donor_labels[perm[i]] for i in range(n)))
        return len(seen), 0

    trans_pairs = _TRANS_POSITIONS.get(geom, [])

    # ─────────────────────────────────────────────────────────────────────
    # Fast path: no chelate constraints → direct Cauchy-Frobenius formula.
    #     N_iso = (1/|G|) Σ_{g ∈ G}  Fix(g)
    # where Fix(g) is computed from the cycle structure of g.
    # ─────────────────────────────────────────────────────────────────────
    if not chelate_pairs or not trans_pairs:
        cnt = Counter(donor_labels)
        labels = sorted(cnt.keys())
        label_counts = tuple(cnt[lab] for lab in labels)

        total_fix = 0
        seen_cyc: Dict[Tuple[int, ...], int] = {}
        for g in group:
            if len(g) != n:
                continue
            cs = _cycle_structure(g)
            if cs not in seen_cyc:
                seen_cyc[cs] = _fix_count_for_cycle_structure(cs, label_counts)
            total_fix += seen_cyc[cs]
        # Cauchy-Frobenius: orbits = total_fix / |G|
        n_iso = total_fix // len(group)
        return n_iso, total_fix

    # ─────────────────────────────────────────────────────────────────────
    # Slow path: chelate constraints active → orbit-min enumeration.
    # We cap on permutation count to bound runtime; for the SMILES set
    # this matters only at CN >= 9 with chelates (rare).  When capped, the
    # returned count is a lower bound; the caller flags it via the
    # ``raw_capped`` field in the record.
    #
    # For very high CN with chelates we fall back to the chelate-free
    # Cauchy-Frobenius count (= upper bound, since chelates can only
    # reduce the legal-labelling set).  This makes the metric usable for
    # CN ≥ 10 lanthanides where direct orbit enumeration is intractable.
    # ─────────────────────────────────────────────────────────────────────
    PERM_CAP = int(os.environ.get("POLYA_THEORY_PERM_CAP", "200000"))
    from math import factorial
    if factorial(n) > PERM_CAP:
        # High CN with chelates: use chelate-free Cauchy-Frobenius as
        # upper bound.  This is correct for the *completeness metric* —
        # we overestimate N_theory, which understates completeness_ratio,
        # which is the conservative direction (fix-priority signal not
        # inflated).
        cnt = Counter(donor_labels)
        labels = sorted(cnt.keys())
        label_counts = tuple(cnt[lab] for lab in labels)
        total_fix = 0
        seen_cyc: Dict[Tuple[int, ...], int] = {}
        for g in group:
            if len(g) != n:
                continue
            cs = _cycle_structure(g)
            if cs not in seen_cyc:
                seen_cyc[cs] = _fix_count_for_cycle_structure(cs, label_counts)
            total_fix += seen_cyc[cs]
        return total_fix // len(group), 0

    seen_orbits: Set[Tuple[str, ...]] = set()
    legal_count = 0
    for k, perm in enumerate(itertools.permutations(range(n))):
        if k >= PERM_CAP:
            break
        if not _labelling_legal(perm, chelate_pairs, trans_pairs):
            continue
        legal_count += 1
        types_t = tuple(donor_labels[perm[i]] for i in range(n))
        canon = _types_canonical(types_t, group)
        seen_orbits.add(canon)
    return len(seen_orbits), legal_count


def count_combined(donor_labels: Sequence[str],
                   allowed_geoms: Sequence[str],
                   chelate_pairs: Sequence[FrozenSet[int]] = (),
                   achiral: bool = True) -> Tuple[int, Dict[str, int]]:
    """Sum of distinct isomers across multiple polyhedra DELFIN considers
    for a given CN.

    Different polyhedra produce structurally distinct frames (e.g. OH vs
    TPR for CN6), and DELFIN's pipeline emits both — they are distinct
    isomers in the *coordination-isomer* sense.  Hence the theoretical
    cap is the SUM across allowed geometries (not the max, not the
    union of identical canonical-keys which would be cross-polyhedron-
    incomparable).

    Returns
    -------
    (n_total, per_geom)
        ``n_total``: sum of count_isomers over allowed_geoms
        ``per_geom``: dict ``geom -> n_iso``
    """
    per_geom: Dict[str, int] = {}
    total = 0
    for g in allowed_geoms:
        n_iso, _ = count_isomers(g, donor_labels, chelate_pairs, achiral)
        per_geom[g] = n_iso
        total += n_iso
    return total, per_geom


# ---------------------------------------------------------------------------
# Cell-descriptor (8-axis classification, universal-fundamental)
# ---------------------------------------------------------------------------


# Element families (universal — no specific metal allowlist).  Bulky=True is
# a *substring* heuristic only ((C)(C)(C) carbon-only) — purely graph-feature.
def _period_bucket(metal_symbols: Sequence[str]) -> str:
    """Bucket: 3d / 4d5d / fblock / other.

    Universal: derived from the atomic-number table of the periodic
    system.  No metal allow-list — every element classified by Z.
    """
    Z_BY_SYMBOL = {
        # Period 4 d-block
        'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26,
        'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30,
        # Period 5 d-block
        'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42, 'Tc': 43, 'Ru': 44,
        'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48,
        # Period 6 d-block
        'Hf': 72, 'Ta': 73, 'W': 74, 'Re': 75, 'Os': 76, 'Ir': 77,
        'Pt': 78, 'Au': 79, 'Hg': 80,
        # f-block
        'La': 57, 'Ce': 58, 'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62,
        'Eu': 63, 'Gd': 64, 'Tb': 65, 'Dy': 66, 'Ho': 67, 'Er': 68,
        'Tm': 69, 'Yb': 70, 'Lu': 71,
        'Ac': 89, 'Th': 90, 'Pa': 91, 'U': 92, 'Np': 93, 'Pu': 94,
        'Am': 95, 'Cm': 96, 'Bk': 97, 'Cf': 98,
    }
    z_list = [Z_BY_SYMBOL.get(s, 0) for s in metal_symbols]
    if not z_list:
        return 'other'
    z = max(z_list)  # tie-break: highest-period metal sets the bucket
    if 21 <= z <= 30:
        return '3d'
    if 39 <= z <= 80:
        return '4d5d'
    if 57 <= z <= 71 or 89 <= z <= 98:
        return 'fblock'
    return 'other'


def _cn_bucket(cn: int) -> str:
    if cn <= 3:
        return 'CN2-3'
    if cn == 4:
        return 'CN4'
    if cn == 5:
        return 'CN5'
    if cn == 6:
        return 'CN6'
    return 'CN7+'


def _chelate_bucket(n_chelate_pairs: int,
                    ligand_topologies: Sequence[str]) -> str:
    """Universal chelate-pattern bucket.

    Based purely on the COUNT and DENTICITY string from F11.  No element
    or refcode pattern matching.
    """
    n_tri = sum(1 for t in ligand_topologies if 'tri' in t.lower())
    n_tetra = sum(1 for t in ligand_topologies if 'tetra' in t.lower())
    n_macro = sum(1 for t in ligand_topologies if 'macro' in t.lower())
    n_pincer = sum(1 for t in ligand_topologies if 'pincer' in t.lower())
    if n_macro >= 1:
        return 'macrocyclic'
    if n_pincer >= 1:
        return 'pincer'
    if n_tetra >= 1:
        return 'tetra'
    if n_tri >= 1:
        return 'tri'
    if n_chelate_pairs >= 3:
        return '3+bi'
    if n_chelate_pairs == 2:
        return '2-bi'
    if n_chelate_pairs == 1:
        return '1-bi'
    return 'mono-only'


def _donor_symmetry(donor_labels: Sequence[str]) -> str:
    """homo if all donor labels equal (after stripping numeric suffixes),
    else hetero."""
    base = [_strip_suffix(d) for d in donor_labels]
    return 'homo' if len(set(base)) == 1 else 'hetero'


def _strip_suffix(label: str) -> str:
    """Strip trailing digits (e.g. 'O2' -> 'O', 'N1' -> 'N').

    Universal: ligand-fragment-id is appended as integer by DELFIN's
    donor-labelling pass; the chemistry-relevant identity is the element
    symbol prefix.
    """
    out = []
    for ch in label:
        if ch.isdigit():
            break
        out.append(ch)
    return ''.join(out) if out else label


def cell_descriptor(class_: str,
                    cn: int,
                    donor_labels: Sequence[str],
                    n_chelate_pairs: int,
                    ligand_topologies: Sequence[str],
                    metal_symbols: Sequence[str]) -> str:
    """Compact 5-axis descriptor for cell aggregation.

    Returns e.g. ``"sigma-CN6-bi-mono+bid-5d"``.
    """
    cn_b = _cn_bucket(cn)
    chel_b = _chelate_bucket(n_chelate_pairs, ligand_topologies)
    period_b = _period_bucket(metal_symbols)
    donor_sym = _donor_symmetry(donor_labels)
    return f"{class_}-{cn_b}-{donor_sym}-{chel_b}-{period_b}"


# ---------------------------------------------------------------------------
# Convenience for tests
# ---------------------------------------------------------------------------


def n_theory_for_record(class_: str,
                        cn: int,
                        donor_labels: Sequence[str],
                        chelate_pairs: Sequence[FrozenSet[int]] = (),
                        achiral: bool = True) -> Tuple[int, Dict[str, int]]:
    """Theoretical isomer count for one (class, CN, donors, chelates)
    record, summed over the polyhedra DELFIN considers for the CN.

    Donor labels MUST already be the labelled-form (element + frag-id),
    e.g. ``['N0','N0','N1','N1','O2','O2']``.  Length == cn.
    """
    geoms = default_geoms_for_cn(cn)
    if not geoms:
        return 0, {}
    return count_combined(donor_labels, geoms, chelate_pairs, achiral)


__all__ = [
    'count_isomers',
    'count_combined',
    'default_geoms_for_cn',
    'cell_descriptor',
    'n_theory_for_record',
]
