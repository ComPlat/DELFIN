"""OCCUPIER spin candidates derived from the metal d-electron count (OCCUPIER_candidates=dcount).

Today's OCCUPIER computes one fixed list of spin configurations per electron
parity (define.py, ``OCCUPIER_sequence_profiles``: m 1,3,5 or 2,4,6 with
BrokenSym variants), whatever the metal.  A Cr(III) d3 centre then gets a
sextet as a bare guess, which three d electrons cannot form on their own, and
a Fe(III) d5 centre gets BrokenSym 3,2 and 5,2, two-centre states of a complex
that has one spin centre.  This module builds the list from the d count
instead, and every candidate has a named origin: a Cr(III) parent gets
m 2, 4, 6 and BrokenSym 2,1 and 4,1, where m = 6 is Cr(II) d4 high spin with a
ligand radical cation (ferro) and never a Cr(III) sextet.

Chemistry (ligand-field picture, one metal):

* ``d^n`` alone: total spin from low spin S = (n mod 2)/2 to high spin
  S = min(n, 10-n)/2 in steps of one (Hund's rule bounds the top, pairing the
  bottom).  Intermediate spins of d4-d7 lie in between; the low-spin end of
  d2, d3, d4 and d8 (singlet d2/d8, doublet d3) is reached only in low symmetry
  (square-planar d8, oxo d2) and is kept because the ladder cannot see the
  geometry.  d0, d9 and d10 have one state each.
* One-electron oxidation or reduction: the electron leaves or enters the
  metal (``d^(n-1)`` / ``d^(n+1)``) OR a ligand (metal stays ``d^n``, one
  ligand radical, S_L = 1/2).  Both are always offered.  A metal spin S_M
  with a ligand radical couples ferromagnetically (m = 2 S_M + 2, plain
  unrestricted) or antiferromagnetically: ORCA ``BrokenSym NA,NB`` with
  NA = 2 S_M unpaired electrons on the metal and NB = 1 on the ligand,
  m = |NA-NB| + 1 (Noodleman 1981; ORCA manual, BrokenSym).
* k electrons (|delta| = k): the ligand takes j = 0..k of them and the metal
  the rest; an even j leaves the ligand closed-shell (catecholate -> quinone),
  an odd j leaves one ligand radical, an even j >= 2 may also leave two
  (``ligand_radical_pairs``), and j = 3 may also leave three
  (``ligand_radical_triples``: three ligand radicals on a closed or open
  metal, e.g. [Cr(bpy)3]0 = Cr(III) d3 with three bpy radical anions, S = 0,
  BrokenSym 3,3; Scarborough et al., Inorg. Chem. 2011, 50, 12446,
  doi:10.1021/ic201123x).
  No more than three ligand radicals.
* The parent itself (delta 0): the formal oxidation state the SMILES gives
  need not be the physical one when a ligand is redox-active.  Besides the
  plain ``d^n`` ladder the parent also offers ``d^(n+1)`` and ``d^(n-1)``
  with one ligand radical (``parent_ligand_radical``): e.g. a formal Mn(IV)
  d3 macrocycle that is physically Mn(III) d4 with a ligand radical cation
  (S = 5/2 ferro, BrokenSym 4,1), or Ni(II) d8 as Ni(III) d7 low spin with a
  ligand radical anion (open-shell singlet BrokenSym 1,1).  Measured on the
  archive (independent review 27.12.2026): 21 of the 29 archived winners the
  plain ladder missed are recovered, at +14 % candidates.  With
  ``parent_ligand_radicals`` = 2 or 3 the parent also gets two or three
  ligand radicals (d(n+-2) and d(n) with two; d(n+-3) and d(n+-1) with
  three), for a complex whose redox-active ligands are drawn closed-shell:
  Fe(III)(ISQ)2Cl drawn as Fe(I)(IBQ)2Cl (BrokenSym 5,2), [Cr(bpy)3]0 drawn
  as Cr(0) (BrokenSym 3,3).  The caller decides how many
  (delfin/occupier_dcount_source.py, initial_ligand_radicals: by default
  one per redox-active ligand unit on the metal, at most three, none without
  one; the expert key OCCUPIER_initial_bs=yes|no overrides).  A redox step
  gets the same hidden radicals on its metal-centred d count
  (``redox_ligand_radicals``, min(units, 3); review C2, 29.12.2026):
  [Cr(bpy)3]2+ drawn as Cr(II) reaches Cr(III)(bpy*-)2 at red1 (BrokenSym 3,2).
* ``from`` (which earlier candidate's geometry, and wavefunction when
  ``pass_wavefunction=yes``, seeds this one): the lowest plain multiplicity
  starts from the input structure (0), every higher plain multiplicity from
  the one two below it, and every BrokenSym NA,NB from the plain state with
  NA+NB unpaired electrons -- the high-spin state ORCA converges first before
  it flips site B.
* 4d/5d metals: the large ligand-field splitting makes high spin rare; the
  high-spin end of d4-d6 is kept by default (last in the list, labelled
  optional) and dropped only on request, never silently.

No d count, several metals, or an electron parity that contradicts the d
count (a radical ligand already in the parent, or a wrong oxidation state)
-> no sequence; the caller keeps today's fixed even/odd sequence and says so.

Pure functions: no I/O, no configuration, no RDKit.  Output entries have the
keys of today's sequences ({"index", "m", "BS", "from"}), so selection and
evaluation stay as they are; the index names the configuration
(:func:`candidate_index`), so its files keep their names when the list changes.
Where the parent d count comes from: ``delfin/occupier_dcount_source.py``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations, product
from typing import Dict, List, Optional, Sequence, Set, Tuple

_ROW_OF_METAL: Dict[str, str] = {}
for _row, _symbols in (
    ("3d", "Sc Ti V Cr Mn Fe Co Ni Cu Zn"),
    ("4d", "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd"),
    ("5d", "La Hf Ta W Re Os Ir Pt Au Hg"),
):
    for _sym in _symbols.split():
        _ROW_OF_METAL[_sym] = _row


# Candidate indices name the spin configuration, not its place in the list:
# m without BrokenSym -> 100 + m (input105.inp is m=5), BrokenSym NA,NB ->
# 1000 + 10*NA + NB (input1051.inp is BrokenSym 5,1).  A candidate keeps its
# files when the list around it changes, and the range never meets the fixed
# sequences (index 1..99), whose files a stage computed earlier may hold.
DCOUNT_INDEX_MIN = 101


def candidate_index(m: int, bs: str = "") -> int:
    """The fixed index (and so the file names input<i>.*) of one spin configuration."""
    bs = str(bs or "").strip()
    if not bs:
        return 100 + int(m)
    na, nb = (int(x) for x in bs.split(","))
    return 1000 + 10 * na + nb


def configuration_of_index(index: int) -> Optional[Tuple[int, str]]:
    """(m, BrokenSym) a d-count candidate index names (the inverse of candidate_index), else None.

    The index alone says the configuration, so a stage's winner can be handed
    on even when its list can no longer be rebuilt (a CONTROL edited since).
    """
    index = int(index)
    if 101 <= index <= 111:
        return index - 100, ""
    if 1010 <= index <= 1099:
        na, nb = divmod(index - 1000, 10)
        if na >= nb >= 1:
            return na - nb + 1, f"{na},{nb}"
    return None


def is_dcount_sequence(sequence) -> bool:
    """Whether every entry of *sequence* carries a d-count candidate index."""
    try:
        return bool(sequence) and all(int(e["index"]) >= DCOUNT_INDEX_MIN for e in sequence)
    except (KeyError, TypeError, ValueError):
        return False


# Oxidation states a metal takes in molecular complexes often enough to trust a
# value read from a SMILES (textbook ranges, kept generous; the rare extremes --
# Fe(V/VI), Co(V), Ni(IV)+ in a ligand field, Pt(VI), Au(V) -- are left out on
# purpose).  Outside the window the reading is more likely an error of the bond
# cut than the chemistry: the archive held Fe(VII) and Fe(VI) readings.  For
# the metals of HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR (occupier_dcount_source)
# that gate decides first: with an oxo, imido, nitrido or fluoride donor such a
# state is accepted above the window ([NiF6]2-, ferrate(VI)), without one it
# falls back with that reason (user decision 29.12.2026).  An
# explicit metal_oxidation_state is the user's statement and is not
# filtered.
PLAUSIBLE_OXIDATION_STATES: Dict[str, Tuple[int, int]] = {
    "Sc": (3, 3), "Ti": (2, 4), "V": (2, 5), "Cr": (0, 6), "Mn": (1, 7), "Fe": (0, 4),
    "Co": (0, 4), "Ni": (0, 3), "Cu": (1, 3), "Zn": (2, 2),
    "Y": (3, 3), "Zr": (2, 4), "Nb": (1, 5), "Mo": (0, 6), "Tc": (1, 7), "Ru": (0, 8),
    "Rh": (0, 4), "Pd": (0, 4), "Ag": (1, 3), "Cd": (2, 2),
    "La": (3, 3), "Hf": (2, 4), "Ta": (1, 5), "W": (0, 6), "Re": (0, 7), "Os": (0, 8),
    "Ir": (0, 5), "Pt": (0, 4), "Au": (1, 3), "Hg": (1, 2),
}


def plausible_oxidation_state(metal: str, oxidation_state: int) -> bool:
    """Whether *oxidation_state* lies in the window of PLAUSIBLE_OXIDATION_STATES."""
    window = PLAUSIBLE_OXIDATION_STATES.get(str(metal or "").strip().capitalize())
    return window is not None and window[0] <= int(oxidation_state) <= window[1]


def parse_oxidation_state(value) -> Optional[int]:
    """'+3', '3', 'III' -> 3; empty -> None.  ValueError for anything else."""
    text = str(value if value is not None else "").strip()
    if not text:
        return None
    roman = {"0": 0, "I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8}
    upper = text.upper().lstrip("+")
    if upper in roman and not upper.isdigit():
        return roman[upper]
    try:
        number = int(text)
    except ValueError:
        raise ValueError("an oxidation state such as +3, 3 or III") from None
    if not 0 <= number <= 8:
        raise ValueError("an oxidation state between 0 and +8")
    return number


def metal_row(symbol: str) -> Optional[str]:
    """'3d', '4d' or '5d' for a d-block metal symbol, else None."""
    return _ROW_OF_METAL.get(str(symbol or "").strip().capitalize())


def spin_ladder(d_count: int) -> List[int]:
    """Multiplicities 2S+1 of a ``d^n`` centre, low spin first.

    S runs from (n mod 2)/2 to min(n, 10-n)/2 in steps of one:
    d3 -> [2, 4], d5 -> [2, 4, 6], d6 -> [1, 3, 5], d8 -> [1, 3], d10 -> [1].
    """
    n = int(d_count)
    if n < 0 or n > 10:
        raise ValueError(f"d count {n} outside 0..10")
    low = n % 2
    high = min(n, 10 - n)
    return [two_s + 1 for two_s in range(low, high + 1, 2)]


@dataclass
class DcountCandidates:
    """The derived sequence, or None with the reason the caller falls back."""

    sequence: Optional[List[Dict[str, object]]]
    reason: str = ""
    origins: List[Tuple[str, ...]] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)


_TRANSFER_SIGNS = {"anion": (1,), "cation": (-1,), "both": (1, -1)}


def hidden_radical_transfers(radicals: int, directions: Optional[Sequence[str]] = None) -> Set[int]:
    """The net electron transfers q to the ligands that ``radicals`` hidden ligand radicals can carry.

    Each radical sits on its own unit; a radical anion counts +1, a radical
    cation -1.  ``directions`` (one per unit: "anion", "cation", "both")
    limits the choice; None allows every q from -radicals to +radicals in
    steps of two.  Fewer units than radicals: no q.
    """
    r = int(radicals)
    if directions is None:
        return set(range(-r, r + 1, 2))
    signs = [_TRANSFER_SIGNS.get(str(d), (1, -1)) for d in directions]
    return {sum(pick) for chosen in combinations(range(len(signs)), r)
            for pick in product(*(signs[i] for i in chosen))}


def _sign(value: int) -> int:
    return (value > 0) - (value < 0)


def dcount_candidates(
    *,
    d_parent: Optional[int],
    delta: int,
    metal: str,
    n_metals: int = 1,
    electrons_even: Optional[bool] = None,
    prune_heavy_high_spin: bool = False,
    ligand_radical_pairs: bool = True,
    ligand_radical_triples: bool = True,
    parent_ligand_radical: bool = True,
    parent_ligand_radicals: int = 1,
    redox_ligand_radicals: int = 0,
    ligand_unit_directions: Optional[Sequence[str]] = None,
) -> DcountCandidates:
    """Spin candidates of the species ``delta`` electrons away from the parent.

    d_parent: d count of the metal in the parent (charge delta 0) structure,
        None when it could not be determined.
    delta: charge change against the parent: +k for the k-th oxidation,
        -k for the k-th reduction, 0 for the parent itself.
    metal: element symbol of the metal centre.
    n_metals: number of d-block metal atoms; only 1 is handled here.
    electrons_even: electron parity of this species when known; a parity the
        d count cannot give means the d count is wrong for this structure.
    prune_heavy_high_spin: drop the high-spin end of the d4-d6 ladder of a
        4d/5d metal (named in ``notes``); default keeps it as the last plain
        candidate.  Only that metal state goes: the same multiplicity stays
        when a neighbouring d count or a ligand radical gives it (Ru(II) d6
        keeps m = 5 through Ru(III) d5 or Ru(I) d7 with a ferro ligand radical).
    ligand_radical_pairs: for an even number j >= 2 of electrons on the
        ligands, also offer two ligand radicals instead of a closed-shell
        ligand: a ligand triplet (S_L = 1) coupled to the metal spin S_M
        (ferro m = 2 S_M + 3; antiferro BrokenSym max(2S_M,2),min(2S_M,2)),
        and for a closed-shell metal (S_M = 0) the open-shell ligand singlet
        BrokenSym 1,1.  On by default: with them the list held 64 more archived
        winners, nearly all at the second and third reduction.
    ligand_radical_triples: for j = 3 electrons on the ligands, also offer
        three ligand radicals: a ligand quartet (S_L = 3/2) coupled to the
        metal spin S_M (ferro m = 2 S_M + 4; antiferro BrokenSym
        max(2S_M,3),min(2S_M,3)), and for a closed-shell metal the
        ligand-only BrokenSym 2,1.  On by default (user decision 29.12.2026).
    parent_ligand_radical: at delta 0 also offer d(n+1) and d(n-1) with one
        ligand radical (ferro m = 2 S_M + 2, antiferro BrokenSym 2S_M,1).  On
        by default (user decision 29.12.2026).
    parent_ligand_radicals: with ``parent_ligand_radical``, at most this many
        ligand radicals at delta 0 (0..3).  1 (default) is decision 1; 2 adds
        two ligand radicals on d(n+-2) and on d(n) (one radical anion, one
        radical cation: Fe(III)(ISQ)2 drawn as Fe(III)(AP)(IBQ)), 3 also three
        on d(n+-3) and d(n+-1), with the pair and triple rules of the redox
        loop (user decision 29.12.2026, for redox-active ligands; the caller
        decides the number).
    redox_ligand_radicals: at a redox step (delta != 0), at most this many
        ligand radicals hidden by the drawing, applied to the metal-centred d
        count of the step with the same rules (0..3; default 0, the caller
        gives min(units, 3); review C2, user decision 29.12.2026).
    ligand_unit_directions: one entry per redox-active ligand unit, "anion"
        (takes an electron only), "cation" (gives one only) or "both"; limits
        the hidden radicals of the parent and the redox steps to what the units
        can do (review C5).  None (default): no limit.
    """
    if n_metals != 1:
        return DcountCandidates(None, f"{n_metals} metal centres: multinuclear complexes use the fixed sequence")
    row = metal_row(metal)
    if row is None:
        return DcountCandidates(None, f"{metal!r} is not a d-block metal with a known group")
    if d_parent is None:
        return DcountCandidates(None, "d count not determinable: fixed sequence")
    d0 = int(d_parent)
    if d0 < 0 or d0 > 10:
        return DcountCandidates(None, f"d count {d0} outside 0..10: fixed sequence")
    delta = int(delta)
    if electrons_even is not None and ((d0 + delta) % 2 == 0) != bool(electrons_even):
        return DcountCandidates(
            None,
            f"electron parity ({'even' if electrons_even else 'odd'}) contradicts d{d0} at charge delta "
            f"{delta:+d}: radical ligand or wrong oxidation state, fixed sequence",
        )

    k = abs(delta)
    s = _sign(delta)
    notes: List[str] = []
    plain: Dict[int, List[str]] = {}
    broken: Dict[Tuple[int, int], List[str]] = {}

    def _ladder(d_m: int) -> List[int]:
        ladder = spin_ladder(d_m)
        if prune_heavy_high_spin and row in ("4d", "5d") and 4 <= d_m <= 6 and len(ladder) >= 3:
            notes.append(f"{row} d{d_m}: the high-spin state of the d{d_m} metal itself (m={ladder[-1]}) "
                         f"is left out on request; m={ladder[-1]} stays where another d count or a "
                         "ligand radical gives it")
            return ladder[:-1]
        return ladder

    def _hs_label(d_m: int, m_m: int) -> str:
        if row in ("4d", "5d") and 4 <= d_m <= 6 and m_m == spin_ladder(d_m)[-1]:
            return ",optional-4d5d-high-spin"
        return ""

    for j in range(k + 1):
        d_m = d0 - s * (k - j)
        if d_m < 0 or d_m > 10:
            notes.append(f"metal d{d_m} impossible: {k - j} electron(s) cannot go to the metal")
            continue
        for m_m in _ladder(d_m):
            tag = _hs_label(d_m, m_m)
            if j % 2 == 0:
                origin = "metal" if j == 0 else "ligand-closed-shell"
                plain.setdefault(m_m, []).append(f"{origin}:d{d_m}:m{m_m}{tag}")
                if ligand_radical_pairs and j >= 2:
                    two_s_m = m_m - 1
                    plain.setdefault(m_m + 2, []).append(f"ligand-pair-ferro:d{d_m}:m{m_m}{tag}")
                    pair = (max(two_s_m, 2), min(two_s_m, 2)) if two_s_m > 0 else (1, 1)
                    broken.setdefault(pair, []).append(f"ligand-pair-bs:d{d_m}:m{m_m}{tag}")
                continue
            two_s_m = m_m - 1
            plain.setdefault(m_m + 1, []).append(f"ligand-radical-ferro:d{d_m}:m{m_m}{tag}")
            if two_s_m > 0:
                broken.setdefault((two_s_m, 1), []).append(f"ligand-radical-bs:d{d_m}:m{m_m}{tag}")
            if ligand_radical_triples and j == 3:
                plain.setdefault(m_m + 3, []).append(f"ligand-triple-ferro:d{d_m}:m{m_m}{tag}")
                triple = (max(two_s_m, 3), min(two_s_m, 3)) if two_s_m > 0 else (2, 1)
                broken.setdefault(triple, []).append(f"ligand-triple-bs:d{d_m}:m{m_m}{tag}")

    # Ligand radicals the drawing hides (closed-shell drawing of radical
    # ligands): formal d^n, physically r ligand radicals, of which q more are
    # radical anions than radical cations, so the metal is d^(n-q), |q| <= r,
    # q = r mod 2 (r = 1: d^(n+-1); r = 2: d^(n+-2) and d^n with one radical
    # anion and one radical cation, Fe(III)(ISQ)2 drawn Fe(III)(AP)(IBQ);
    # r = 3: d^(n+-3) and d^(n+-1)), with the pair and triple rules of the redox
    # loop.  The parent applies it to its d^n (parent_ligand_radicals); a redox
    # step applies it to its metal-centred d count (redox_ligand_radicals,
    # review C2: [Cr(bpy)3]2+ drawn Cr(II) reaches Cr(III)(bpy*-)2 at red1, BS 3,2,
    # and Cr(III)(bpy*-)3 at red2, BS 3,3).  ligand_unit_directions limits q to
    # what the units can do (review C5): an "anion" unit only takes an electron,
    # a "cation" unit only gives one, "both" either; None: every q.
    n_parent = max(0, min(3, int(parent_ligand_radicals))) if parent_ligand_radical else 0
    n_hidden, stem, d_formal = (n_parent, "parent", d0) if k == 0 else \
        (max(0, min(3, int(redox_ligand_radicals))), "redox", d0 - s * k)
    for r in range(1, n_hidden + 1):
        kind = {1: "radical", 2: "pair", 3: "triple"}[r]
        for d_m in sorted({d_formal - q for q in hidden_radical_transfers(r, ligand_unit_directions)},
                          reverse=True):
            if d_m < 0 or d_m > 10:
                continue
            for m_m in _ladder(d_m):
                tag = _hs_label(d_m, m_m)
                two_s_m = m_m - 1
                plain.setdefault(m_m + r, []).append(f"{stem}-ligand-{kind}-ferro:d{d_m}:m{m_m}{tag}")
                if two_s_m > 0:
                    pair = (max(two_s_m, r), min(two_s_m, r))
                elif r >= 2:
                    pair = (1, 1) if r == 2 else (2, 1)   # ligand-only open shell on a closed-shell metal
                else:
                    continue
                broken.setdefault(pair, []).append(f"{stem}-ligand-{kind}-bs:d{d_m}:m{m_m}{tag}")

    if not plain:
        return DcountCandidates(None, f"no spin state for d{d0} at charge delta {delta:+d}: fixed sequence", notes=notes)

    sequence: List[Dict[str, object]] = []
    origins: List[Tuple[str, ...]] = []
    index_of_plain: Dict[int, int] = {}
    previous_index = 0
    for m in sorted(plain):
        index = candidate_index(m, "")
        source = index_of_plain.get(m - 2, previous_index)
        sequence.append({"index": index, "m": m, "BS": "", "from": source})
        origins.append(tuple(plain[m]))
        index_of_plain[m] = index
        previous_index = index
    for na, nb in sorted(broken, key=lambda pair: (abs(pair[0] - pair[1]) + 1, pair)):
        m = abs(na - nb) + 1
        index = candidate_index(m, f"{na},{nb}")
        source = index_of_plain[na + nb + 1]
        sequence.append({"index": index, "m": m, "BS": f"{na},{nb}", "from": source})
        origins.append(tuple(broken[(na, nb)]))
    return DcountCandidates(sequence, "", origins, notes)


def dcount_sequence(**kwargs) -> Optional[List[Dict[str, object]]]:
    """The sequence of :func:`dcount_candidates`, or None (caller keeps the fixed one)."""
    return dcount_candidates(**kwargs).sequence
