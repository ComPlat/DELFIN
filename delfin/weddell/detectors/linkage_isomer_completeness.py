#!/usr/bin/env python3
"""linkage_isomer_completeness.py — WEDDELL MANIFOLD completeness axis for
LINKAGE ISOMERISM (an AMBIDENTATE ligand coordinating through ALTERNATIVE donor
ATOMS: M-SCN vs M-NCS, nitro-N vs nitrito-O, DMSO S vs O, cyanide C vs N, …).

This is a MANIFOLD axis — a sibling of ``find_isomer_completeness`` /
``find_polya_completeness`` / ``find_hapto_bridging_completeness`` — NOT a
per-frame realism axis.  It answers the question DELFIN exists to answer and
DFT/xTB cannot ("are ALL the isomers there?") for a family the group-theoretic
(Pólya) axis is STRUCTURALLY BLIND to: linkage isomers are NOT point-group
permutations of a fixed coordination polyhedron with a fixed donor multiset —
they are a CHANGE OF THE DONOR MULTISET ITSELF (the S of thiocyanate leaves the
metal's first shell and the N takes its place).  ``find_polya_completeness`` /
``find_isomer_completeness`` fix the donor multiset from the SMILES and can never
see that the SAME ligand offers a DIFFERENT donor atom; the coverage axis dedups
by polyhedron fingerprint and collapses M-SCN onto M-NCS (same CN, same idealised
octahedron) — so a manifold that built ONLY the S-bound mode reads "complete".

Like the multi-metal wiring in ``find_polya_completeness`` and the two axes in
``find_hapto_bridging_completeness``, this detector MEASURES the DEFICIT
theory − built so the eye SEES the gap.  It does NOT build the isomers — the
generator already CARRIES a linkage builder (delfin.smiles_converter
``_find_linkage_alternatives`` / ``_generate_linkage_isomers``); this axis is the
EYE that measures whether that builder SUCCEEDED, converting a FALSE "complete"
(nothing enumerated ⇒ nothing to be short of) into a MEASURED deficit a loop.py
floor can read, and anchoring the crystal's OWN linkage mode as a hard floor.

WHAT IS AN AMBIDENTATE LIGAND HERE (universal, topology-keyed — NEVER SMILES /
refcode / compound specific).  A ligand is ambidentate iff its candidate donor
atoms span ≥ 2 DISTINCT ELEMENTS.  Detected purely from the covalent bond graph
(covalent-radius table, the same one the sibling detectors use):

  motif                     local pattern (bond graph)                donors
  ----                      --------------------------                ------
  pseudohalide  X-C≡Y       central C, exactly 2 heavy nbrs X,Y ∈     {X, Y}
   (SCN, OCN, SeCN, …)      {N,O,S,Se,P,As,Te}, both chain-terminal
  cyanide/iso   C≡N         isolated C-N dyad (each atom's only        {C, N}
                            non-metal heavy nbr is the other)
  nitrite       N(=O)O      N with exactly 2 O nbrs, NO carbon nbr     {N, O}
   (nitro/nitrito)          (⇒ inorganic nitrite, not organic R-NO2
                            and not nitrate NO3 which has 3 O)
  sulfinyl/     S(=O)…      S (non-metal heavy degree ≤ 3 ⇒ lone       {S, O}
   sulfinate                pair) with ≥1 O nbr and ≥1 non-O nbr
   (DMSO, RSO2⁻)            (sulfonate/sulfate S deg 4 ⇒ no S lone
                            pair ⇒ O-only ⇒ NOT ambidentate)
  nitrosyl      N=O         isolated N-O dyad, both chain-terminal     {N, O}
  amide         O=C-N       carbonyl C bonded to =O and an N           {N, O}
                            (WEAK: detected as data but EXCLUDED from
                            the deficit — N-bound needs deprotonation
                            to amidate, and amide is ubiquitous)

DIFFERENT-ELEMENT ONLY (honest scope + why).  The PRIMARY deficit counts modes
by DISTINCT DONOR ELEMENT (S-vs-N, N-vs-O, S-vs-O, C-vs-N).  SAME-element
positional linkage isomers — pyrazolate/imidazolate N1-vs-N2, carboxylate
O1-vs-O2 — ARE genuine linkage isomers but are DELIBERATELY excluded from the
primary count and reported separately as ``n_positional_ambidentate`` (data), for
two reasons: (1) they need ATOM-level (not element-level) fingerprints, which are
not robust to the atom-reordering between the build manifold and the separate
crystal file; (2) carboxylate is ubiquitous, so counting every RCOO⁻ as
"incomplete" would flood the metric and break the XRD-silence contract.  This is
the SAME first-order discipline the hapto axis documents (it omits ring-WALK
positional isomers within a slipped rung).  Under-count, honest direction.

THEORY / BUILT / DEFICIT  (SUM over independent classes — mirrors the HAPTO axis,
which sums ceil(N/2) over rings; each ambidentate ligand is an independent mode
axis, exactly like each η-ring):

  n_linkage_modes_theory = Σ_class  (# distinct candidate donor ELEMENTS)   (≥2)
  n_linkage_modes_built  = Σ_class  |{ bound donor element realized ∈ frames }|
  linkage_deficit        = Σ_class  max(0, theory_class − built_class)

  A "class" is a set of SYMMETRY-EQUIVALENT ambidentate ligands, keyed by an
  index-free LOCAL SIGNATURE (motif + sorted donor elements + local element/
  degree environment).  Two exchange-equivalent SCN⁻ merge into one class (SAFE:
  the point group makes them one orbit — same convention hapto uses for ring
  symmetry and bridging documents for equivalent μ-bridges).  A class is scored
  only if it is METAL-COORDINATED in ≥ 1 build frame OR in the crystal (a free
  nitrite counter-ion poses no linkage-isomer question) — mirrors bridging's
  "bridge-capable iff μ≥2 in any frame or crystal".

CCDC ANCHOR (hard, XRD-silent by construction).  ``ccdc_linkage_realized`` — for
every ambidentate class the CRYSTAL coordinates, is the crystal's OWN bound-donor
element present in the build's realized set for that class?  A crystal shows
exactly ONE linkage mode, so the per-frame classifier NEVER "fires" on a clean
crystal (it reports the observed mode as DATA, severity 0); the anchor fires only
when the MANIFOLD failed to build the mode the crystal actually adopts — a real
construction defect, exactly like ``ccdc_isomer_realized`` /
``ccdc_bridge_config_realized``.  Matched by SIGNATURE, so it is robust to the
atom reordering between the build manifold and the separate ``{rc}_CCDC.xyz``.

SILENCE CONTRACT (identical to the other completeness axes).  A SINGLE-frame
input (a lone crystal) is ONE structure, not a manifold, and can never be
"incomplete": it REPORTS its one linkage mode as DATA with theory := built ⇒
deficit 0 (verdict "single-structure").  A system with NO ambidentate ligand is
"no-linkage" (silent).  No element / refcode / SMILES special-casing; every heavy
import is avoided entirely (pure covalent-radius geometry) so it can never crash
the eye.

CLI
---
    cd delfin/weddell/detectors
    python linkage_isomer_completeness.py <manifold.xyz> [<crystal.xyz>]
    python linkage_isomer_completeness.py --frame <single_frame.xyz>   # per-frame classify
"""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

_DET = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------- #
# Constants — MIRROR the sibling detectors so results compose cleanly.
#   _BOND_FACTOR / _COV_RADII : find_hapto_bridging_completeness (crisp graph)
# Public covalent radii (Cordero/Pyykko) — license-clean.
# --------------------------------------------------------------------------- #
_BOND_FACTOR = 1.30         # covalent bond iff d ≤ (r_a + r_b) * factor (== _HAPTO_FACTOR)
_COORD_FACTOR = 1.30        # metal–donor coordination bond uses the same window

_COV_RADII: Dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01,
    "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92,
    "Er": 1.89, "Yb": 1.87, "Lu": 1.87, "Th": 2.06, "U": 1.96,
}

# Union of the sibling detectors' metal sets (universal, superset-safe).
METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Ce", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Yb", "Lu",
    "Th", "U", "Pr",
}

# Elements that can act as a coordinating donor terminal of an ambidentate motif.
_DONOR_ELEMS = {"N", "O", "S", "Se", "P", "As", "Te", "C"}

# CHEMICALLY-WEAK ambidentate motifs — DETECTED (as data) but EXCLUDED from the
# primary different-element deficit.  A NEUTRAL amide's N-bound alternative needs
# deprotonation to an amidate (the N carries no free lone pair while conjugated to
# the carbonyl), so "O-bound amide ⇒ missing N-bound isomer" is not a simple donor
# swap like SCN/NO2/DMSO; amide is also ubiquitous in organic ligands, so counting
# it in the deficit would flood the metric.  Reported as ``n_weak_ambidentate``.
_WEAK_LABELS = {"amide"}

_MAX_FRAMES = 60            # bound cost on huge manifolds (matches the siblings)

Atom = Tuple[str, float, float, float]


def _dist(a: Atom, b: Atom) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _frame_atoms(syms: Sequence[str], P) -> List[Atom]:
    """(symbols, coords) → [(sym, x, y, z), …].  Accepts numpy arrays or lists."""
    return [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2]))
            for i in range(len(syms))]


# --------------------------------------------------------------------------- #
# Covalent bond graph (heavy + H) — the single source of local topology.
# --------------------------------------------------------------------------- #
def _bond_graph(atoms: List[Atom]) -> List[List[int]]:
    """Adjacency list; bond iff d ≤ (r_a + r_b) * _BOND_FACTOR.  O(n²), n small."""
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ri = _COV_RADII.get(atoms[i][0], 1.5)
        for j in range(i + 1, n):
            rj = _COV_RADII.get(atoms[j][0], 1.5)
            if _dist(atoms[i], atoms[j]) <= (ri + rj) * _BOND_FACTOR:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def _heavy_nonmetal_nbrs(i: int, atoms: List[Atom], adj: List[List[int]]) -> List[int]:
    return [j for j in adj[i] if atoms[j][0] != "H" and atoms[j][0] not in METALS]


def _metal_nbrs(i: int, atoms: List[Atom], adj: List[List[int]]) -> List[int]:
    return [j for j in adj[i] if atoms[j][0] in METALS]


# --------------------------------------------------------------------------- #
# AMBIDENTATE MOTIF DETECTION — universal, topology-keyed.  Each returns a list
# of motif dicts:
#   {label, atoms (all motif atom idxs), donor_idxs (candidate donor atoms),
#    donor_elems (set of their elements)}.
# A motif is AMBIDENTATE iff len(set(donor_elems)) >= 2.  Same-element motifs
# (azide end-to-end, carboxylate O/O, azolate N/N) are reported as POSITIONAL.
# --------------------------------------------------------------------------- #
def _detect_motifs(atoms: List[Atom], adj: List[List[int]]) -> List[Dict]:
    n = len(atoms)
    el = [a[0] for a in atoms]
    motifs: List[Dict] = []
    seen_atomsets: set = set()

    def _emit(label: str, motif_atoms: Sequence[int], donors: Sequence[int]):
        key = (label, frozenset(motif_atoms))
        if key in seen_atomsets:
            return
        seen_atomsets.add(key)
        donors = sorted(set(donors))
        motifs.append({
            "label": label,
            "atoms": tuple(sorted(motif_atoms)),
            "donor_idxs": tuple(donors),
            "donor_elems": tuple(sorted(el[d] for d in donors)),
        })

    for c in range(n):
        hn = _heavy_nonmetal_nbrs(c, atoms, adj)

        # ---- A. triatomic pseudohalide  X–C–Y  (SCN/OCN/SeCN + azide/cyanamide) ----
        if el[c] == "C" and len(hn) == 2:
            a, b = hn
            if el[a] in _DONOR_ELEMS and el[b] in _DONOR_ELEMS and el[a] != "C" and el[b] != "C":
                # both terminals chain-ends (only bonded back toward C, degree ≤ 2 heavy)
                if (len(_heavy_nonmetal_nbrs(a, atoms, adj)) <= 2
                        and len(_heavy_nonmetal_nbrs(b, atoms, adj)) <= 2):
                    _emit("pseudohalide_XCY", (c, a, b), (a, b))

        # ---- B. cyanide / isocyanide  C≡N  (isolated C–N dyad) ----
        if el[c] == "C" and len(hn) == 1 and el[hn[0]] == "N":
            nn = hn[0]
            if _heavy_nonmetal_nbrs(nn, atoms, adj) == [c]:      # N's only heavy nbr is this C
                _emit("cyanide", (c, nn), (c, nn))

        # ---- C. nitrite  N(=O)O  (inorganic; exactly 2 O, no carbon on N) ----
        if el[c] == "N":
            o_nbrs = [j for j in hn if el[j] == "O"]
            c_nbrs = [j for j in hn if el[j] == "C"]
            if len(o_nbrs) == 2 and not c_nbrs:
                # each O terminal-ish (heavy-degree ≤ 2 ⇒ nitrite, not a fused oxo-anion)
                if all(len(_heavy_nonmetal_nbrs(o, atoms, adj)) <= 2 for o in o_nbrs):
                    _emit("nitrite", (c, o_nbrs[0], o_nbrs[1]), (c, o_nbrs[0], o_nbrs[1]))

        # ---- D. sulfinyl / sulfinate  S(=O)…  (S has a lone pair: heavy degree ≤ 3) ----
        if el[c] == "S" and len(hn) <= 3:
            o_nbrs = [j for j in hn if el[j] == "O"]
            non_o = [j for j in hn if el[j] != "O"]
            # need ≥1 O AND ≥1 non-O substituent (⇒ DMSO/sulfinate, not sulfate/sulfite-only-O
            # which bind O-only; a bare S with only O nbrs & degree 3 is sulfite → still S/O).
            if o_nbrs and (non_o or len(o_nbrs) >= 2):
                _emit("sulfinyl", tuple([c] + o_nbrs), tuple([c] + o_nbrs))

        # ---- E. nitrosyl  N=O  (isolated N–O dyad) ----
        if el[c] == "N" and len(hn) == 1 and el[hn[0]] == "O":
            oo = hn[0]
            if _heavy_nonmetal_nbrs(oo, atoms, adj) == [c]:      # O's only heavy nbr is this N
                _emit("nitrosyl", (c, oo), (c, oo))

        # ---- F. amide  O=C–N  (scored only when coordinated; gate handles ubiquity) ----
        if el[c] == "C":
            o_nbrs = [j for j in hn if el[j] == "O"
                      and len(_heavy_nonmetal_nbrs(j, atoms, adj)) == 1]   # carbonyl O (terminal)
            n_nbrs = [j for j in hn if el[j] == "N"]
            if o_nbrs and n_nbrs:
                _emit("amide", (c, o_nbrs[0], n_nbrs[0]), (o_nbrs[0], n_nbrs[0]))

    return motifs


def _signature(motif: Dict, atoms: List[Atom], adj: List[List[int]]) -> Tuple:
    """Index-FREE local signature so the SAME ambidentate ligand is one class across
    build frames AND the separately-ordered crystal file.  Symmetry-equivalent
    ligands share it (safe merge); inequivalent ones (different local environment)
    separate.  First-order: motif label + sorted donor elements + sorted
    (element, non-metal-heavy-degree) of every motif atom + sorted elements of the
    motif's first-shell non-metal heavy neighbours."""
    el = [a[0] for a in atoms]
    core = tuple(sorted((el[i], len(_heavy_nonmetal_nbrs(i, atoms, adj)))
                        for i in motif["atoms"]))
    shell_elems = []
    mset = set(motif["atoms"])
    for i in motif["atoms"]:
        for j in _heavy_nonmetal_nbrs(i, atoms, adj):
            if j not in mset:
                shell_elems.append(el[j])
    return (motif["label"], motif["donor_elems"], core, tuple(sorted(shell_elems)))


def _bound_donor(motif: Dict, atoms: List[Atom]) -> Optional[Tuple[int, str, float]]:
    """The candidate donor atom of this motif that is COORDINATED to a metal, i.e.
    the NEAREST candidate donor within (r_donor+r_metal)*_COORD_FACTOR of ANY metal.
    Returns (donor_idx, donor_element, distance) or None (ligand not coordinated in
    this frame — a free counter-ion, no linkage-isomer question here)."""
    metals = [i for i, a in enumerate(atoms) if a[0] in METALS]
    if not metals:
        return None
    best = None
    for d in motif["donor_idxs"]:
        rd = _COV_RADII.get(atoms[d][0], 1.5)
        for m in metals:
            rm = _COV_RADII.get(atoms[m][0], 1.5)
            dist = _dist(atoms[d], atoms[m])
            if dist <= (rd + rm) * _COORD_FACTOR:
                if best is None or dist < best[2]:
                    best = (d, atoms[d][0], dist)
    return best


# --------------------------------------------------------------------------- #
# PER-FRAME classification — "which linkage mode does THIS frame realize?".
# Pure DATA (severity 0): a coordinated ambidentate ligand showing S- vs N-bound
# is NOT a defect.  This is the source the manifold rollup aggregates a built-set
# from, and the full_verdict per-frame adapter surface.
# --------------------------------------------------------------------------- #
def linkage_modes_in_frame(syms: Sequence[str], P) -> List[Dict]:
    """Records for every COORDINATED ambidentate ligand in one frame:
      {type, where, detail, severity(0.0), bound_element, candidate_elements,
       signature, positional(bool), atoms}
    ``positional=True`` ⇒ a SAME-element (azolate/carboxylate) ambidentate — reported
    as data but NOT counted in the different-element primary deficit."""
    atoms = _frame_atoms(syms, P)
    adj = _bond_graph(atoms)
    out: List[Dict] = []
    for motif in _detect_motifs(atoms, adj):
        bd = _bound_donor(motif, atoms)
        if bd is None:
            continue                                   # not coordinated in this frame
        d_idx, d_el, dist = bd
        n_elems = len(set(motif["donor_elems"]))
        positional = (n_elems < 2)
        weak = motif["label"] in _WEAK_LABELS
        cls = "positional" if positional else ("weak" if weak else "primary")
        sig = _signature(motif, atoms, adj)
        cand = "/".join(sorted(set(motif["donor_elems"])))
        m_idx = next((m for m in _metal_nbrs(d_idx, atoms, adj)), None)
        where = (f"{syms[m_idx]}{m_idx}-{d_el}{d_idx}" if m_idx is not None
                 else f"{d_el}{d_idx}")
        tag = {"positional": " [same-element positional]",
               "weak": " [weak: N-bound needs deprotonation]", "primary": ""}[cls]
        out.append({
            "type": "linkage_mode_realized",
            "where": where,
            "detail": (f"{motif['label']} coordinated {d_el}-bound "
                       f"(ambidentate donors {cand}, M-{d_el} {dist:.2f}A)" + tag),
            "severity": 0.0,                            # DATA, never a defect
            "bound_element": d_el,
            "candidate_elements": sorted(set(motif["donor_elems"])),
            "signature": sig,
            "cls": cls,                                 # primary | weak | positional
            "positional": positional,
            "atoms": list(motif["atoms"]) + ([m_idx] if m_idx is not None else []),
        })
    out.sort(key=lambda r: r["where"])
    return out


# --------------------------------------------------------------------------- #
# MANIFOLD rollup — theory / built / deficit + CCDC anchor.  Mirrors
# find_hapto_bridging_completeness.completeness (SUM over independent classes).
# --------------------------------------------------------------------------- #
def completeness(frames: Sequence[Tuple[Sequence[str], object]],
                 ccdc_xyz: Optional[str] = None) -> Dict:
    """Linkage-isomer manifold-completeness verdict.

    ``ccdc_xyz`` (optional) is a single-frame crystal whose realized linkage mode
    ANCHORS the completeness (a build that never reproduced the crystal's own
    S-/N-/O-bound choice is caught).  Never required; the manifold self-references
    without it (it still sees the unbuilt alternative donor of a built mode)."""
    frames = list(frames)[:_MAX_FRAMES]
    n_frames = len(frames)
    frame_atoms = [_frame_atoms(s, P) for s, P in frames]

    # ---- aggregate coordinated ambidentate ligands into signature CLASSES ----
    # class[sig] = {donor_elems(set), realized(set of bound elements over frames),
    #               cls (primary|weak|positional), label}
    classes: Dict[Tuple, Dict] = {}
    for atoms in frame_atoms:
        adj = _bond_graph(atoms)
        for motif in _detect_motifs(atoms, adj):
            bd = _bound_donor(motif, atoms)
            if bd is None:
                continue
            _, d_el, _ = bd
            sig = _signature(motif, atoms, adj)
            donor_elems = set(motif["donor_elems"])
            if len(donor_elems) < 2:
                cls_kind = "positional"
            elif motif["label"] in _WEAK_LABELS:
                cls_kind = "weak"
            else:
                cls_kind = "primary"
            cls = classes.get(sig)
            if cls is None:
                cls = {"donor_elems": donor_elems, "realized": set(),
                       "cls": cls_kind, "label": motif["label"]}
                classes[sig] = cls
            cls["realized"].add(d_el)

    # ---- CCDC crystal: signature → its bound donor element (hard anchor) ----
    ccdc_bound: Dict[Tuple, str] = {}
    if ccdc_xyz and os.path.exists(ccdc_xyz):
        try:
            cs, cP = _read_frame0(ccdc_xyz)
            catoms = _frame_atoms(cs, cP)
            cadj = _bond_graph(catoms)
            for motif in _detect_motifs(catoms, cadj):
                bd = _bound_donor(motif, catoms)
                if bd is None:
                    continue
                sig = _signature(motif, catoms, cadj)
                ccdc_bound[sig] = bd[1]
                # a crystal class not seen in the build still defines theory (an
                # ambidentate ligand DELFIN must reproduce) — register it (primary
                # different-element classical motifs only; weak/positional excluded).
                if (sig not in classes and len(set(motif["donor_elems"])) >= 2
                        and motif["label"] not in _WEAK_LABELS):
                    classes[sig] = {"donor_elems": set(motif["donor_elems"]),
                                    "realized": set(), "cls": "primary",
                                    "label": motif["label"]}
        except Exception:
            ccdc_bound = {}

    # ---- split primary (classical, different-element) vs weak (amide) vs
    #      positional (same-element) — deficit is measured over PRIMARY only ----
    primary = {sig: c for sig, c in classes.items() if c["cls"] == "primary"}
    n_weak = sum(1 for c in classes.values() if c["cls"] == "weak")
    n_positional = sum(1 for c in classes.values() if c["cls"] == "positional")

    per_class: List[Dict] = []
    tot_theory = tot_built = 0
    for sig, c in sorted(primary.items(), key=lambda kv: repr(kv[0])):
        theory_modes = len(c["donor_elems"])                     # ≥2
        built = c["realized"] & c["donor_elems"]                 # clamp to candidates
        built_modes = min(len(built), theory_modes)
        ccdc_el = ccdc_bound.get(sig)
        ccdc_realized = (ccdc_el in c["realized"]) if ccdc_el else None
        per_class.append({
            "label": c["label"],
            "candidate_elements": sorted(c["donor_elems"]),
            "realized_elements": sorted(built),
            "modes_theory": theory_modes,
            "modes_built": built_modes,
            "ccdc_bound_element": ccdc_el,
            "ccdc_mode_built": ccdc_realized,
        })
        tot_theory += theory_modes
        tot_built += built_modes

    out: Dict = {
        "status": "ok" if primary else (
            "weak_or_positional_only" if (n_weak or n_positional) else "no_linkage"),
        "n_frames": n_frames,
        "n_ambidentate_classes": len(primary),        # classical, different-element
        "n_weak_ambidentate": n_weak,                 # amide (data; not in deficit)
        "n_positional_ambidentate": n_positional,     # same-element (data; not in deficit)
        "per_class": per_class,
        "n_linkage_modes_built": tot_built,
    }
    if not primary:
        out["n_linkage_modes_theory"] = tot_built
        out["linkage_deficit"] = 0
        out["ccdc_linkage_realized"] = None
        out["verdict"] = ("weak-or-positional-only" if (n_weak or n_positional)
                          else "no-linkage")
        return out

    # SILENCE on a lone crystal: report the one mode as DATA, no deficit.
    if n_frames <= 1:
        out["n_linkage_modes_theory"] = tot_built
        out["linkage_deficit"] = 0
        out["verdict"] = "single-structure"
    else:
        out["n_linkage_modes_theory"] = tot_theory
        out["linkage_deficit"] = max(0, tot_theory - tot_built)
        out["verdict"] = ("INCOMPLETE-LINKAGE" if tot_theory > tot_built else "complete")

    ccdc_bools = [e["ccdc_mode_built"] for e in per_class
                  if e["ccdc_mode_built"] is not None]
    out["ccdc_linkage_realized"] = (all(ccdc_bools) if ccdc_bools else None)
    return out


# --------------------------------------------------------------------------- #
# full_verdict PER-FRAME adapter (mirrors metal_bond_asymmetry).  GATED /
# informational: the per-frame "which donor is bound" is a CLASSIFICATION, never a
# hard defect — it localizes + feeds the manifold rollup; the DEFICIT is gated at
# the manifold level in eye.py (loss-only on BUILT, ccdc_linkage_realized = hard).
# --------------------------------------------------------------------------- #
def adapt_linkage_isomer(syms, P, smiles=None):
    """linkage_mode_realized — per-frame classification of every COORDINATED
    ambidentate ligand's bound donor atom (S-vs-N thiocyanate, N-vs-O nitro/nitrito,
    S-vs-O DMSO, C-vs-N cyanide, …).  Pure DATA (severity 0): a frame showing one
    linkage mode is not a defect, so it NEVER counts toward n_hard — it localizes
    the ambidentate ligand and is the per-frame source the manifold rollup
    (``completeness``) aggregates the BUILT-set from to measure ``linkage_deficit``
    and the hard ``ccdc_linkage_realized`` anchor.  Reference-free; SMILES unused."""
    try:
        return linkage_modes_in_frame(list(syms), P)
    except Exception:
        return []


# registry tuple for full_verdict._REGISTRY (do NOT edit full_verdict.py from here;
# this is the TEXT to paste).  GATED: per-frame linkage classification is a
# localizer/data source, never a hard gate (the manifold deficit + CCDC anchor are
# the gates, wired in eye.py's manifold row exactly like hapto/bridging).
_REGISTRY = (
    "linkage_isomer", adapt_linkage_isomer, "gated",
    "linkage_mode_realized",
    "per-frame classification of a COORDINATED ambidentate ligand's bound donor atom "
    "(SCN S-vs-N, nitro-N vs nitrito-O, DMSO S-vs-O, cyanide C-vs-N, SeCN, OCN, "
    "sulfinate, amide N-vs-O); topology-keyed, reference-free, severity 0 = DATA so "
    "it is XRD-SILENT and never counts toward n_hard; it localizes the ambidentate "
    "ligand and feeds the MANIFOLD rollup linkage_isomer_completeness.completeness, "
    "whose linkage_deficit (loss-only on BUILT) + ccdc_linkage_realized (hard anchor) "
    "are gated in eye.py's manifold row like hapto_deficit / bridging_deficit",
)


# --------------------------------------------------------------------------- #
# I/O + CLI
# --------------------------------------------------------------------------- #
def _read_frame0(path: str) -> Tuple[List[str], List[List[float]]]:
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    s: List[str] = []
    P: List[List[float]] = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0])
            P.append([float(x) for x in t[1:4]])
    return s, P


def _read_all(path: str) -> List[Tuple[List[str], List[List[float]]]]:
    L = open(path).read().splitlines()
    i = 0
    fr: List[Tuple[List[str], List[List[float]]]] = []
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        s: List[str] = []
        P: List[List[float]] = []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0])
                P.append([float(x) for x in t[1:4]])
        fr.append((s, P))
        i += 2 + n
    return fr


if __name__ == "__main__":
    import json

    if len(sys.argv) < 2:
        print("usage: python linkage_isomer_completeness.py <manifold.xyz> [<crystal.xyz>]\n"
              "       python linkage_isomer_completeness.py --frame <single_frame.xyz>",
              file=sys.stderr)
        sys.exit(2)
    if sys.argv[1] == "--frame":
        s, P = _read_frame0(sys.argv[2])
        recs = linkage_modes_in_frame(s, P)
        # signatures are tuples (not JSON-native as keys, but fine as values)
        print(json.dumps([{k: v for k, v in r.items() if k != "signature"}
                          for r in recs], indent=2))
    else:
        xyz = sys.argv[1]
        ccdc = sys.argv[2] if len(sys.argv) > 2 else None
        res = completeness(_read_all(xyz), ccdc)
        # per_class carries no raw signature; top-level is JSON-clean
        print(json.dumps(res, indent=2, default=str))
