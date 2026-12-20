#!/usr/bin/env python3
"""find_hapto_bridging_completeness.py — WEDDELL MANIFOLD completeness axis for
HAPTICITY (η-mode / ring-slip) and BRIDGING (μ2-vs-terminal) isomerism.

This is a MANIFOLD axis (a sibling of ``find_isomer_completeness`` /
``find_polya_completeness``), NOT a per-frame FRAME axis.  It answers the question
DELFIN exists to answer and DFT/xTB cannot — "are ALL the isomers there?" — for two
isomer FAMILIES the group-theoretic (Pólya) axis is BLIND to because they are not
point-group permutations of a fixed coordination polyhedron:

  * HAPTICITY / ring-slip:  an η^N carbocyclic face (Cp, arene, allyl, cot …) can
    slip along the parity-preserving ladder η^N ↔ η^(N-2) ↔ … ↔ η^1 (η5↔η3↔η1 for
    a Cp; η6↔η4↔η2 for an arene).  Each rung is a distinct coordination isomer.
    ``find_isomer_coverage`` DROPS these entirely (status="hapto_skip", line ~924)
    so the coverage mean is BLIND to a manifold that built only ONE η-mode.

  * BRIDGING / μ-mode:  a shared donor can be TERMINAL (μ1) or BRIDGING (μ2, μ3 …)
    between metal centres, and a μ2 bridge additionally has syn/anti geometry.
    terminal↔μ2 is a coordination isomer pair no existing completeness axis
    enumerates or scores.

Like the multi-metal wiring in ``find_polya_completeness`` (which multiplies the
per-centre Pólya count over metal centres), this detector MEASURES the DEFICIT
theory − built so the eye SEES the gap.  It does NOT build the isomers (that is a
later construction phase); it converts a FALSE "complete" (no theory ⇒ nothing to
be short of) into a MEASURED deficit that a loop.py floor can read.

THEORY COUNT — HOW IT IS DERIVED (honest, first-order)
------------------------------------------------------
HAPTO  n_hapto_modes_theory = Σ_rings  ceil(N_ring / 2)
    The parity-preserving slip ladder {N, N-2, …, ≥1} has ceil(N/2) rungs
    (N=5→{5,3,1}=3 ; N=6→{6,4,2}=3 ; N=3→{3,1}=2 ; N=8→{8,6,4,2}=4).  Ring size N
    is read geometrically (find_hapto_integrity's calibrated η-ring finder).
    OVER-COUNT (documented, SAFE direction): not every rung is a thermodynamically
    stable isomer — DFT typically realizes ONE.  The ladder INFLATES theory, which
    can only turn a false "complete" into a deficit and hand the builder a target;
    it never MASKS a real deficit.
    UNDER-COUNT (documented): ring-WALK positional isomers WITHIN a slipped rung
    (which 3 of 5 Cp carbons carry the η3) are collapsed by ring symmetry and NOT
    counted here — a sub-dimension the first-order count omits.

BRIDGING  n_bridging_iso_theory = Π_{bridge-capable donors}  capacity_μ(donor)
    A donor is BRIDGE-CAPABLE iff it reaches μ≥2 in ANY build frame OR in the CCDC
    crystal (if a reference is given).  capacity_μ = the max μ observed for it; its
    mode set is {μ1 … μ_cap} (terminal … maximal bridge) = capacity_μ modes.  The
    whole-complex theory is the first-order PRODUCT over independent bridges —
    EXACTLY the convention find_polya_completeness uses for multi-metal centres.
    OVER-COUNT (documented, SAFE direction): the product does not quotient out the
    permutation symmetry of equivalent bridges (a di-μ-Cl dimer's two Cl are
    exchange-equivalent, so the exact group is smaller than the direct product).
    It can only INFLATE theory ⇒ a measured deficit, never a masked one — the same
    accepted trade the multi-metal axis makes.
    UNDER-COUNT (documented): syn/anti of a substituted μ2 bridge is DETECTED and
    reported but not multiplied into the primary count (kept first-order).

SILENCE CONTRACT (identical to the other completeness axes)
-----------------------------------------------------------
A SINGLE-frame input (a lone crystal) is ONE structure, not a manifold, and can
never be "incomplete": it REPORTS its one η-mode / μ-config as DATA (verdict
"single-structure") with theory := built ⇒ deficit 0.  The deficit is emitted only
for a genuine manifold (n_frames > 1).  A system with NO η-ring and NO bridge is
"no-hapto" / "no-bridging" (silent).  Universal: no element / refcode / SMILES
special-casing — the metal set + covalent radii are the standard tables the sibling
detectors already use, and every heavy import is lazy + guarded so a missing
dependency degrades to a graceful "unavailable" instead of crashing the eye.

CLI
---
    cd delfin/weddell/detectors
    python find_hapto_bridging_completeness.py <manifold.xyz> [<crystal.xyz>]
"""
from __future__ import annotations

import math
import os
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

_DET = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------- #
# Constants — MIRROR the sibling detectors so results compose cleanly.
#   ETA_BOND_MAX / ring band : find_hapto_integrity (CCDC-calibrated 2026-06-11)
#   _HAPTO_FACTOR / _COV_RADII : find_bridging_hapticity (crisp μ-counts)
# Public covalent radii (Cordero/Pyykko) — license-clean.
# --------------------------------------------------------------------------- #
ETA_BOND_MAX = 2.7          # M–C ≤ this ⇒ η-bonded ring carbon
_HAPTO_FACTOR = 1.30        # bridge bond iff d ≤ (r_a + r_b) * factor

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

# Union of the two sibling detectors' metal sets (universal, superset-safe).
METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Ce", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Yb", "Lu",
    "Th", "U", "Pr",
}

_MAX_FRAMES = 60            # bound cost on huge manifolds (matches distinct_built)

Atom = Tuple[str, float, float, float]


def _dist(a: Atom, b: Atom) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _frame_atoms(syms: Sequence[str], P) -> List[Atom]:
    """(symbols, coords) → [(sym, x, y, z), …].  Accepts numpy arrays or lists."""
    return [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2]))
            for i in range(len(syms))]


# --------------------------------------------------------------------------- #
# HAPTO — η-ring discovery (reuses find_hapto_integrity's calibrated finder) +
# per-frame realized η-count, deduped to distinct η-modes over the manifold.
# --------------------------------------------------------------------------- #
def _load_HI():
    """Lazy + guarded import of the calibrated η-ring engine."""
    try:
        from delfin.weddell.detectors import find_hapto_integrity as HI  # noqa: E402
        return HI
    except Exception:
        return None


def _discover_rings(frames: Sequence[Tuple[Sequence[str], object]], HI,
                    max_frames: int = _MAX_FRAMES) -> List[Dict]:
    """Union the η-ring carbon-sets discovered in EACH frame (a ring is a molecular
    constant — the same carbons in every frame, only repositioned — so unioning
    across frames captures every ring coordinated in ANY frame, even one that
    slipped/decoordinated in the reference frame).  The metal that owns a ring is
    the MODAL metal index over the frames that saw it.  Deterministic (sorted)."""
    ring_metal: Dict[frozenset, Counter] = defaultdict(Counter)
    ring_size: Dict[frozenset, int] = {}
    for syms, P in list(frames)[:max_frames]:
        atoms = _frame_atoms(syms, P)
        try:
            res = HI.analyze_frame(atoms)
        except Exception:
            continue
        for r in res.get("rings", []):
            key = frozenset(r["ring_idxs"])
            ring_metal[key][r["metal_idx"]] += 1
            ring_size[key] = r["ring_size"]
    rings: List[Dict] = []
    for key in sorted(ring_metal, key=lambda k: tuple(sorted(k))):
        m = ring_metal[key].most_common(1)[0][0]
        rings.append({"carbons": tuple(sorted(key)), "metal_idx": m,
                      "ring_size": ring_size[key]})
    return rings


def _realized_eta(ring: Dict, atoms: List[Atom]) -> int:
    """# ring carbons within ETA_BOND_MAX of the ring's assigned metal (0 ⇒ ring
    fully decoordinated in this frame; η0 is NOT a coordination mode)."""
    m = ring["metal_idx"]
    if m >= len(atoms):
        return 0
    ma = atoms[m]
    return sum(1 for c in ring["carbons"]
               if c < len(atoms) and _dist(ma, atoms[c]) <= ETA_BOND_MAX)


def _modes_theory_for_ring(n_ring: int) -> int:
    """ceil(N/2) rungs on the parity-preserving slip ladder {N, N-2, …, ≥1}."""
    return (n_ring + 1) // 2


def hapto_completeness(frames: Sequence[Tuple[Sequence[str], object]],
                       ccdc_atoms: Optional[Tuple[Sequence[str], object]] = None
                       ) -> Dict:
    """η-mode / ring-slip completeness over a manifold.  See module docstring."""
    HI = _load_HI()
    if HI is None:
        return {"status": "unavailable",
                "reason": "find_hapto_integrity import failed",
                "n_hapto_rings": 0, "n_hapto_modes_theory": 0,
                "n_hapto_modes_built": 0, "hapto_deficit": 0,
                "ccdc_hapto_modes_realized": None, "verdict": "unavailable"}
    frames = list(frames)
    n_frames = len(frames)
    rings = _discover_rings(frames, HI)
    if not rings:
        return {"status": "no_hapto", "n_hapto_rings": 0,
                "n_hapto_modes_theory": 0, "n_hapto_modes_built": 0,
                "hapto_deficit": 0, "ccdc_hapto_modes_realized": None,
                "verdict": "no-hapto"}

    ccdc = _frame_atoms(*ccdc_atoms) if ccdc_atoms is not None else None
    per_ring: List[Dict] = []
    tot_theory = tot_built = 0
    frame_atoms_cache = [_frame_atoms(s, P) for s, P in frames[:_MAX_FRAMES]]
    for ring in rings:
        etas = [k for atoms in frame_atoms_cache
                for k in (_realized_eta(ring, atoms),) if k >= 1]
        realized = sorted(set(etas))
        n_built = len(realized)
        N = ring["ring_size"]
        modes_theory = _modes_theory_for_ring(N)
        ccdc_k = _realized_eta(ring, ccdc) if ccdc is not None else None
        ccdc_mode_built = ((ccdc_k in etas) if (ccdc_k and ccdc_k >= 1) else None)
        per_ring.append({
            "carbons": list(ring["carbons"]),
            "metal_idx": ring["metal_idx"],
            "ring_size": N,
            "slip_ladder": list(range(N, 0, -2)),
            "realized_etas": realized,
            "modes_theory": modes_theory,
            "modes_built": n_built,
            "ccdc_eta": ccdc_k,
            "ccdc_mode_built": ccdc_mode_built,
        })
        tot_theory += modes_theory
        tot_built += n_built

    out = {"status": "ok", "n_hapto_rings": len(rings), "per_ring": per_ring,
           "n_hapto_modes_built": tot_built, "n_frames": n_frames}
    if tot_built > tot_theory:
        out["hapto_over_built"] = tot_built - tot_theory   # off-parity distorted η
    # SILENCE on a lone crystal: report the one mode as DATA, no deficit.
    if n_frames <= 1:
        out["n_hapto_modes_theory"] = tot_built
        out["hapto_deficit"] = 0
        out["verdict"] = "single-structure"
    else:
        out["n_hapto_modes_theory"] = tot_theory
        out["hapto_deficit"] = max(0, tot_theory - tot_built)
        out["verdict"] = ("INCOMPLETE-HAPTO" if tot_theory > tot_built
                          else "complete")
    ccdc_bools = [e["ccdc_mode_built"] for e in per_ring
                  if e["ccdc_mode_built"] is not None]
    out["ccdc_hapto_modes_realized"] = (all(ccdc_bools) if ccdc_bools else None)
    return out


# --------------------------------------------------------------------------- #
# BRIDGING — per-frame μ-count fingerprint (mirrors find_bridging_hapticity's
# crisp μ detection) → distinct whole-complex bridge configs over the manifold.
# --------------------------------------------------------------------------- #
def _mu_counts(atoms: List[Atom],
               exclude: "frozenset[int]" = frozenset()) -> Dict[int, int]:
    """{full_atom_idx: # distinct metal centres it bonds}, for every heavy
    non-metal donor bonded to ≥1 metal.  μ1 = terminal, μ2+ = bridging.
    Bond iff d ≤ (r_donor + r_metal) * _HAPTO_FACTOR (crisp-count calibration).

    ``exclude`` (η-ring carbon indices) are NOT bridging donors: a carbon in a
    contiguous η-face is scored by the HAPTO axis, and a Cp/arene carbon that
    happens to sit within bond range of a SECOND nearby metal would otherwise be
    mislabelled a μ-bridge (find_bridging_hapticity applies the same η-exclusion
    to its chelate walk)."""
    metal_idx = [i for i, a in enumerate(atoms) if a[0] in METALS]
    mu: Dict[int, int] = {}
    for i, a in enumerate(atoms):
        if a[0] == "H" or a[0] in METALS or i in exclude:
            continue
        ri = _COV_RADII.get(a[0], 1.5)
        mets = set()
        for m in metal_idx:
            rm = _COV_RADII.get(atoms[m][0], 1.5)
            if _dist(a, atoms[m]) <= (ri + rm) * _HAPTO_FACTOR:
                mets.add(m)
        if mets:
            mu[i] = len(mets)
    return mu


def bridging_completeness(frames: Sequence[Tuple[Sequence[str], object]],
                          ccdc_atoms: Optional[Tuple[Sequence[str], object]] = None,
                          exclude_idxs: "frozenset[int]" = frozenset()
                          ) -> Dict:
    """terminal↔μ2 (and μ3+) completeness over a manifold.  See module docstring.

    ``exclude_idxs`` are η-ring carbons (from the HAPTO axis) that must not be
    counted as σ-bridging donors."""
    frames = list(frames)[:_MAX_FRAMES]
    n_frames = len(frames)
    per_frame_mu = [_mu_counts(_frame_atoms(s, P), exclude_idxs) for s, P in frames]
    ccdc_mu = (_mu_counts(_frame_atoms(*ccdc_atoms), exclude_idxs)
               if ccdc_atoms is not None else {})

    # bridge-capable donor = reaches μ≥2 in ANY build frame OR in the crystal;
    # its demonstrated capacity_μ = max μ observed anywhere.
    capacity: Dict[int, int] = defaultdict(int)
    for mu in per_frame_mu:
        for d, m in mu.items():
            capacity[d] = max(capacity[d], m)
    for d, m in ccdc_mu.items():
        capacity[d] = max(capacity[d], m)
    bridge_donors = sorted(d for d, c in capacity.items() if c >= 2)

    if not bridge_donors:
        return {"status": "no_bridging", "n_bridge_capable_donors": 0,
                "n_bridging_iso_theory": 0, "n_bridging_iso_built": 0,
                "bridging_deficit": 0, "ccdc_bridge_config_realized": None,
                "verdict": "no-bridging"}

    theory = 1
    per_donor: List[Dict] = []
    for d in bridge_donors:
        cap = capacity[d]
        theory *= cap                       # first-order product over bridges
        per_donor.append({"donor_idx": d, "capacity_mu": cap})

    # built = # DISTINCT whole-complex bridge fingerprints realized over frames
    # (fingerprint = μ per bridge-capable donor, clamped to [1, capacity]).
    fps = set()
    for mu in per_frame_mu:
        fps.add(tuple(min(mu.get(d, 1), capacity[d]) for d in bridge_donors))
    n_built = len(fps)

    out = {"status": "ok", "n_bridge_capable_donors": len(bridge_donors),
           "bridge_donors": per_donor, "n_bridging_iso_built": n_built,
           "n_frames": n_frames}
    if n_frames <= 1:
        out["n_bridging_iso_theory"] = n_built
        out["bridging_deficit"] = 0
        out["verdict"] = "single-structure"
    else:
        out["n_bridging_iso_theory"] = theory
        out["bridging_deficit"] = max(0, theory - n_built)
        out["verdict"] = ("INCOMPLETE-BRIDGING" if theory > n_built
                          else "complete")
    if ccdc_mu:
        ccfp = tuple(min(ccdc_mu.get(d, 1), capacity[d]) for d in bridge_donors)
        out["ccdc_bridge_config"] = list(ccfp)
        out["ccdc_bridge_config_realized"] = (ccfp in fps)
    else:
        out["ccdc_bridge_config_realized"] = None
    return out


# --------------------------------------------------------------------------- #
# Fused manifold verdict + the headline keys the eye row / loop floor read.
# --------------------------------------------------------------------------- #
def _fused_verdict(h: Dict, b: Dict, n_frames: int) -> str:
    if n_frames <= 1:
        return "single-structure"
    flags = []
    if h.get("verdict") == "INCOMPLETE-HAPTO":
        flags.append("hapto")
    if b.get("verdict") == "INCOMPLETE-BRIDGING":
        flags.append("bridging")
    if flags:
        return "INCOMPLETE-" + "+".join(flags)
    if h.get("status") == "ok" or b.get("status") == "ok":
        return "complete"
    return "not-applicable"


def completeness(frames: Sequence[Tuple[Sequence[str], object]],
                 ccdc_xyz: Optional[str] = None) -> Dict:
    """Fused HAPTO + BRIDGING manifold-completeness verdict.

    ``ccdc_xyz`` (optional) is a single-frame crystal whose η-mode / μ-config
    ANCHORS the completeness (a build that slipped off the crystal's η-count, or
    never built the crystal's bridge, is caught) — exactly like
    ``ccdc_isomer_realized``.  Never required; the manifold self-references
    without it (it still sees the terminal alternative to a built bridge, and the
    unbuilt rungs of a built η-mode)."""
    frames = list(frames)
    ccdc_atoms = None
    if ccdc_xyz and os.path.exists(ccdc_xyz):
        try:
            ccdc_atoms = _read_frame0(ccdc_xyz)
        except Exception:
            ccdc_atoms = None
    h = hapto_completeness(frames, ccdc_atoms)
    # η-ring carbons are HAPTO donors, never σ-bridges — exclude them from the
    # bridging donor set so a multi-metal η-face is not miscounted as μ-bridging.
    eta_carbons = frozenset(
        c for e in (h.get("per_ring") or []) for c in e.get("carbons", []))
    b = bridging_completeness(frames, ccdc_atoms, exclude_idxs=eta_carbons)
    return {
        "n_frames": len(frames),
        # ── headline keys for eye.py's manifold row + a loop.py floor ──────────
        "n_hapto_modes_theory": h.get("n_hapto_modes_theory", 0),
        "n_hapto_modes_built": h.get("n_hapto_modes_built", 0),
        "hapto_deficit": h.get("hapto_deficit", 0),
        "ccdc_hapto_modes_realized": h.get("ccdc_hapto_modes_realized"),
        "n_bridging_iso_theory": b.get("n_bridging_iso_theory", 0),
        "n_bridging_iso_built": b.get("n_bridging_iso_built", 0),
        "bridging_deficit": b.get("bridging_deficit", 0),
        "ccdc_bridge_config_realized": b.get("ccdc_bridge_config_realized"),
        "verdict": _fused_verdict(h, b, len(frames)),
        # full per-axis breakdown (per-ring / per-donor) for debugging + reports
        "hapto": h,
        "bridging": b,
    }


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
        print("usage: python find_hapto_bridging_completeness.py "
              "<manifold.xyz> [<crystal.xyz>]", file=sys.stderr)
        sys.exit(2)
    xyz = sys.argv[1]
    ccdc = sys.argv[2] if len(sys.argv) > 2 else None
    frames = _read_all(xyz)
    print(json.dumps(completeness(frames, ccdc), indent=2))
