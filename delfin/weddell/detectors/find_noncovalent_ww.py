"""find_noncovalent_ww.py -- NON-COVALENT INTERACTION (WW) axis for the DELFIN eye.

DOCTRINE (user 2026-07-16, "see EVERYTHING = Goodhart-robust", applied to the forces the crystal is
built by): if the eye is blind to H-bonds / pi-stacking / conjugation, construction is free to ignore
them and the conformers will NOT match the crystal.  Concrete root case, one reference crystal: an intramolecular
N-H...O=C hydrogen bond PINS the conformation; the reference-free battery + the SMILES-hybridisation
layer both score it CLEAN, so the manifold may drop the pinned conformer with nothing to see it.

Same DUAL-GROUND-TRUTH pattern as the just-landed local-geometry axis (smiles_geometry_check):
  (a) SMILES topology -- which H-bond DONORS (N-H / O-H) and ACCEPTORS (C=O / hydroxyl / ring-N) EXIST,
      which aromatic / conjugated pi-systems EXIST.  The ONLY reference when constructing new space.
  (b) CCDC crystal -- which contacts are ACTUALLY FORMED and their geometry (D...A distance, D-H...A
      angle, ring centroid/interplanar).  GROUND TRUTH on conflict: a contact the crystal forms is
      real; a SMILES-possible contact the crystal does NOT form is not expected of the build.
Then check whether the BUILD realises the crystal's WW network.  A crystal interaction the build fails
to form (or breaks) in EVERY frame = a real conformer defect (the manifold missed the pinned geometry).

LIGAND-SCOPED (the crucial rule, 2026-07-16): donors/acceptors/rings DIRECTLY bonded to a metal are
the coordination sphere -- COMPLETENESS owns that (OC-6/TPR-6/... are valid isomers, not errors), so
they are EXEMPT here.  Only ligand<->ligand intramolecular WW is judged.

CALIBRATED silent on clean CCDC (p99.9, bidirectional): the axis compares BUILD to CRYSTAL, so a build
that equals the crystal has delta 0 -> silent BY CONSTRUCTION (feed the crystal as its own build and it
fires 0).  The distance/angle bands (what counts as a formed contact) are set on the standard N/O-H...O/N
band so the crystal reference itself never invents a contact, and the build-break margins are generous
(thermal / gas-phase relaxation of a real H-bond does NOT fire; only a fully-missed contact does).

UNIVERSAL (user 2026-07-16 "see UNIVERSALLY = whole periodic table + all bonding modes, not just
calibrated patterns"): donor / acceptor identity is derived from the element's PERIODIC GROUP (outer
electrons) + its bonding in the SMILES graph -- a SIGMA-HOLE sits ANTI to each covalent bond of a
halogen (group 17), heavy chalcogen (group 16) or heavy pnictogen (group 15); a LONE-PAIR ACCEPTOR is
any electron-rich p-block atom (group >=15) that keeps a free lone pair; a pi-FACE is any aromatic ring;
a CATION is any metal-free positive centre.  So a Te / At / Sb / rare acceptor is handled by the SAME
rule -- NOT a hardcoded donor-acceptor pair list.

INTRA vs INTER (the subtle, fundamental one, 2026-07-16): DELFIN builds ONE molecule; the crystal
conformation is partly fixed by INTERmolecular packing the single-molecule build cannot see.  So a
crystal contact whose donor and acceptor live in DIFFERENT connected components (salt / co-crystal /
symmetry-mate) must NOT be demanded of the build -- penalising it would flag a CORRECT build for packing
it never had.  Every candidate contact is classified intra (same RDKit fragment) vs inter (different
fragment); ONLY the intramolecular ones are held against the build, the inter ones are counted
(n_inter_skipped) and dropped.  NB: DELFIN writes counter-ions as covalent M-X, so every DELFIN SMILES
is a single component TODAY (n_inter_skipped==0) -- this is a universality guard for future multi-
component ingestion, proven on a constructed two-component input (see __main__ selftest).

COVERAGE (priority order; structured so more interaction types plug in):
  1. HYDROGEN BONDS      -- D-H (N-H/O-H) ... A (O of C=O / O-H / ring-N): D...A distance + D-H...A
                            angle.  Build's realised H-bond network vs the crystal's.  [PRIMARY]
  2. pi-pi STACKING       -- aromatic ring pairs: centroid-centroid + interplanar angle.  Build vs crystal.
  3. CONJUGATION          -- planarity + bond-length alternation (BLA) of conjugated/aromatic systems,
                            REUSING find_aromaticity (HOMA/BLA), build vs crystal (CCDC-anchored BLA is
                            the piece the existing sp2/biaryl/pyramid axes do NOT check).
  4. SIGMA-HOLE BONDS     -- halogen (C-X...A, X=Cl/Br/I/At), chalcogen (R-S/Se/Te...A), pnictogen
                            (R-P/As/Sb...A): R-D...A near-linear (sigma-hole geometry) + D...A < vdW sum.
                            ONE universal rule (periodic group + degree), build vs crystal.
  5. C-H...pi             -- a C-H whose H sits OVER an aromatic ring face (H...centroid + cone angle).
  6. CATION-pi            -- a metal-free cationic centre over an aromatic ring face.

SEVERITY: every realised-vs-broken interaction is merged into ONE severity-sorted list, BIGGEST DEFECT
FIRST (user requires biggest-first): a fully-missed strong H-bond (short crystal D...A, build blows it
open in every frame) outranks a marginally-elongated one, which outranks a broken stack, etc.

REUSE, not rebuild: smiles_geometry_check.ccdc_mapping (SMILES<->crystal graph isomorphism, identity
map for DELFIN builds), find_aromaticity.homa_for_ring (BLA/HOMA), the RDKit SMILES graph for
donor/acceptor/ring identity.  License-clean (the SMILES is the input; CCDC only anchors/calibrates).

STATUS: informational (READ-ONLY).  Wired into eye.py `inspect` and (env-gated DELFIN_EYE_WW, byte-id
off) into the validate row so the eye SEES it manifold-wide.  NOT in _mgate / NOT a never-worse floor.
Two-sided evidence (2026-07-16, ~2100 build-scorings across generations): the CHAMPION realises its whole
WW network (922/922 builds, 0 broken of any type -> silent-on-clean); each type FIRES on a real broken
contact -- an H-bond (2.69->4.43A), a chalcogen bond (S...N 2.84->4.74A), a C-H..pi contact (2.54->
5.67A), a cation-pi contact (4.25->6.82A), a pi-stack (4.02->10.02A).  Halogen (a Br...Br contact) and
pnictogen (a P...O and an As...As contact) occur + are realised in every available build (no natural break
found); they share the ONE sigma-hole path and their break logic is proven by the `selftest` unit cases.
GATE-READINESS: `ww_hbond_broken` (best-of, intramolecular-only, loss-only) is the readiest first FLOOR
(champion 0, fires only on a genuinely-missed pinned conformer); C-H..pi is precise but higher-volume;
halogen/chalcogen/pnictogen are precise but rare; cation-pi / pi-stack bands want broader calibration.
Run `python find_noncovalent_ww.py selftest` for the intra/inter + sigma-hole-label unit proof.
"""
from __future__ import annotations
import math
import os
import numpy as np

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:
    Chem = None

_METALS = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Pb Bi "
    "Sn Sb Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu U Th Al Ga In Tl Mg Ca Sr Ba Li Na K".split())
_COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07,
        "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Sn": 1.39, "Sb": 1.39,
        "Te": 1.38, "I": 1.39, "Ge": 1.20}

# ----------------------------- H-BOND thresholds (N/O-H...O/N band, clean-CCDC calibrated) -----------
_HB_DONOR_EL = frozenset({"N", "O", "S"})           # D-H donor heavy elements
_HB_ACCEPTOR_EL = frozenset({"O", "N"})             # A lone-pair acceptor heavy elements
_HB_DA_MAX = 3.30           # crystal D...A (heavy) <= this => the crystal FORMS this intramolecular H-bond
_HB_DA_MAX_S = 3.70         # wider band when S is donor/acceptor (longer bonds)
_HB_ANGLE_MIN = 100.0       # crystal D-H...A angle >= this (SOFT: only reject a clearly anti geometry; XRD-H approx)
_HB_GRAPH_MIN = 3           # D and A >= this many SMILES bonds apart => real through-space (>=5-membered H-bond ring)
_HB_REALIZE_MARGIN = 0.60   # build best-frame D...A within crystal + this (A) => the build REALISES it
_HB_BREAK_ABS = 3.70        # build best-frame D...A beyond this (A) ...
_HB_BREAK_MARGIN = 0.90     # ... AND beyond crystal by this (A) => the build BREAKS the crystal H-bond
_HB_H_NEIGHBOR = 1.30       # an H within this (A) of a donor heavy is that donor's H

# ----------------------------- pi-STACKING thresholds ------------------------------------------------
_PI_CC_MAX = 4.30           # crystal ring centroid-centroid <= this => a stacking contact
_PI_PARALLEL_MAX = 40.0     # interplanar angle <= this => parallel/offset (sandwich) stack
_PI_LINKER_GRAPH_MIN = 2    # rings must be >= this bonds apart (not fused/biaryl -> that is the biaryl axis)
_PI_REALIZE_MARGIN = 0.90   # build best centroid within crystal + this (A) => realised
_PI_BREAK_ABS = 5.50
_PI_BREAK_MARGIN = 1.50

# ----------------------------- CONJUGATION thresholds (build vs crystal, CCDC-anchored) --------------
_CONJ_BLA_OVER = 0.07       # build ring BLA (max-min bond, A) exceeds crystal by > this => conjugation broken
_CONJ_OOP_OVER = 0.18       # build ring out-of-plane (A) exceeds crystal by > this => aromatic ring buckled
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml)
from delfin.crystaltables import table as _ct_table  # noqa: E402
_HB_DA_MAX = _ct_table("find_noncovalent_ww._HB_DA_MAX", _HB_DA_MAX, generator=None, source="CSD-legacy", what="H-bond donor-acceptor cut")
_HB_DA_MAX_S = _ct_table("find_noncovalent_ww._HB_DA_MAX_S", _HB_DA_MAX_S, generator=None, source="CSD-legacy", what="H-bond sulfur band")
_HB_ANGLE_MIN = _ct_table("find_noncovalent_ww._HB_ANGLE_MIN", _HB_ANGLE_MIN, generator=None, source="CSD-legacy", what="H-bond angle minimum")
_HB_GRAPH_MIN = _ct_table("find_noncovalent_ww._HB_GRAPH_MIN", _HB_GRAPH_MIN, generator=None, source="CSD-legacy", what="H-bond graph distance minimum")
_HB_REALIZE_MARGIN = _ct_table("find_noncovalent_ww._HB_REALIZE_MARGIN", _HB_REALIZE_MARGIN, generator=None, source="CSD-legacy", what="H-bond realise margin")
_HB_BREAK_ABS = _ct_table("find_noncovalent_ww._HB_BREAK_ABS", _HB_BREAK_ABS, generator=None, source="CSD-legacy", what="H-bond break absolute cut")
_HB_BREAK_MARGIN = _ct_table("find_noncovalent_ww._HB_BREAK_MARGIN", _HB_BREAK_MARGIN, generator=None, source="CSD-legacy", what="H-bond break margin")
_HB_H_NEIGHBOR = _ct_table("find_noncovalent_ww._HB_H_NEIGHBOR", _HB_H_NEIGHBOR, generator=None, source="CSD-legacy", what="H-neighbor cut")
_PI_CC_MAX = _ct_table("find_noncovalent_ww._PI_CC_MAX", _PI_CC_MAX, generator=None, source="CSD-legacy", what="pi-stack centroid cut")
_PI_PARALLEL_MAX = _ct_table("find_noncovalent_ww._PI_PARALLEL_MAX", _PI_PARALLEL_MAX, generator=None, source="CSD-legacy", what="pi-stack parallel angle")
_PI_LINKER_GRAPH_MIN = _ct_table("find_noncovalent_ww._PI_LINKER_GRAPH_MIN", _PI_LINKER_GRAPH_MIN, generator=None, source="CSD-legacy", what="pi-stack graph minimum")
_PI_REALIZE_MARGIN = _ct_table("find_noncovalent_ww._PI_REALIZE_MARGIN", _PI_REALIZE_MARGIN, generator=None, source="CSD-legacy", what="pi-stack realise margin")
_PI_BREAK_ABS = _ct_table("find_noncovalent_ww._PI_BREAK_ABS", _PI_BREAK_ABS, generator=None, source="CSD-legacy", what="pi-stack break absolute")
_PI_BREAK_MARGIN = _ct_table("find_noncovalent_ww._PI_BREAK_MARGIN", _PI_BREAK_MARGIN, generator=None, source="CSD-legacy", what="pi-stack break margin")
_CONJ_BLA_OVER = _ct_table("find_noncovalent_ww._CONJ_BLA_OVER", _CONJ_BLA_OVER, generator=None, source="CSD-legacy", what="conjugation BLA excess")
_CONJ_OOP_OVER = _ct_table("find_noncovalent_ww._CONJ_OOP_OVER", _CONJ_OOP_OVER, generator=None, source="CSD-legacy", what="conjugation out-of-plane excess")

# ----------------------------- UNIVERSAL sigma-hole / lone-pair / pi-face bands (2026-07-16) ----------
# van-der-Waals radii (Bondi + heavy-p-block extensions).  A sigma-hole contact FORMS in the crystal
# when D...A < vdW(D)+vdW(A) (the classic XB/ChB/PnB criterion) AND the R-D...A angle is near-linear
# (the sigma-hole is ANTI to the R-D bond).  realise/break margins are generous so thermal / gas-phase
# relaxation of a real contact stays SILENT (only a fully-blown-open contact fires).  Same build-vs-
# crystal delta as the H-bond axis => silent-on-crystal BY CONSTRUCTION.
_VDW = {"H": 1.20, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80,
        "S": 1.80, "Cl": 1.75, "As": 1.85, "Se": 1.90, "Br": 1.85, "Sn": 2.17, "Sb": 2.06, "Te": 2.06,
        "I": 1.98, "At": 2.02, "Ge": 2.11, "Bi": 2.07}
_SIGMA_ANGLE_MIN = 150.0    # crystal R-D...A angle >= this => the acceptor sits in a sigma-hole (directional)
_SIGMA_FORM_SLACK = 0.05    # crystal D...A <= vdW(D)+vdW(A) + this => the crystal forms the sigma-hole contact
_SIGMA_GRAPH_MIN = 3        # D and A >= this many SMILES bonds apart => through-space (not a bonded pair)
_SIGMA_REALIZE = 0.70       # build best-of D...A within crystal + this (A) => realised
_SIGMA_BREAK_MARGIN = 1.20  # build best-of beyond crystal by this (A) ...
_SIGMA_BREAK_EXTRA = 0.80   # ... AND beyond the vdW contact by this (A) => the build BREAKS the contact

# ----------------------------- C-H...pi thresholds (H over an aromatic face) -------------------------
_CHPI_D = 3.20              # crystal H...ring-centroid <= this => a C-H...pi contact
_CHPI_CONE = 40.0           # angle(ring-normal, centroid->H) <= this => H sits OVER the pi-face (not edge/in-plane)
_CHPI_GRAPH_MIN = 2         # donor C >= this SMILES bonds from every ring atom (not fused / directly attached)
_CHPI_REALIZE = 0.80
_CHPI_BREAK_ABS = 4.50
_CHPI_BREAK_MARGIN = 1.50

# ----------------------------- cation-pi thresholds (metal-free cation over an aromatic face) --------
_CATPI_D = 4.50            # crystal cation...ring-centroid <= this => a cation-pi contact
_CATPI_CONE = 50.0        # cation sits over the pi-face
_CATPI_GRAPH_MIN = 2      # cation >= this SMILES bonds from every ring atom
_CATPI_REALIZE = 0.90
_CATPI_BREAK_ABS = 6.00
_CATPI_BREAK_MARGIN = 1.80

_BIG_GRAPH = 1e7          # RDKit distance-matrix sentinel for atoms in DIFFERENT components (disconnected)


# ========================================= geometry helpers ==========================================
def _angle(a, b, c):
    """Angle a-b-c (deg)."""
    u, v = np.asarray(a) - np.asarray(b), np.asarray(c) - np.asarray(b)
    nn = float(np.linalg.norm(u) * np.linalg.norm(v))
    if nn < 1e-9:
        return None
    return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u, v)) / nn))))


def _plane_normal(pts):
    pts = np.asarray(pts, float)
    ctr = pts.mean(0)
    _, _, vv = np.linalg.svd(pts - ctr)
    return ctr, vv[2]


def _ring_oop(pts):
    """Max out-of-plane distance (A) of the ring atoms from their own least-squares plane."""
    ctr, n = _plane_normal(pts)
    return max(abs(float(np.dot(p - ctr, n))) for p in pts)


def _identity_map(syms, mol):
    """{rdkit_idx -> xyz_idx} for a DELFIN build (heavy-atom RDKit order preserved).  None if the heavy
    element sequence does not match (a CCDC crystal is arbitrary-order -> use _ccdc_map instead)."""
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if mol.GetNumAtoms() != len(heavy):
        return None
    mp = {a.GetIdx(): heavy[a.GetIdx()] for a in mol.GetAtoms()}
    if any(syms[mp[a.GetIdx()]] != a.GetSymbol() for a in mol.GetAtoms()):
        return None
    return mp


def _map_structure(syms, P, mol, smi):
    """Map RDKit heavy indices to a structure's xyz indices.  Identity for a DELFIN build (fast);
    graph-isomorphism (reuse smiles_geometry_check.ccdc_mapping) for an arbitrary-order crystal."""
    mp = _identity_map(syms, mol)
    if mp is not None:
        return mp
    try:
        from delfin.weddell.detectors import smiles_geometry_check as _SGC
        return _SGC.ccdc_mapping(list(syms), np.asarray(P, float), smi)
    except Exception:
        return None


def _donor_H(dxyz, syms, P):
    """The H bonded to a donor heavy atom (nearest H within covalent range).  Returns (h_idx, h_xyz)
    or (None, None) -- crystals with unreliable/absent XRD H fall back to the heavy-heavy distance."""
    best = None
    for h in range(len(syms)):
        if syms[h] != "H":
            continue
        d = float(np.linalg.norm(np.asarray(P[h], float) - dxyz))
        if d < _HB_H_NEIGHBOR and (best is None or d < best[0]):
            best = (d, h)
    if best is None:
        return None, None
    return best[1], np.asarray(P[best[1]], float)


# ==================================== SMILES-derived WW candidates ====================================
def _metal_bonded_atoms(mol):
    """RDKit indices directly bonded to a metal (the coordination sphere -> ligand-scoped exemption)."""
    out = set()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtom(), b.GetEndAtom()
        if i.GetSymbol() in _METALS:
            out.add(j.GetIdx())
        if j.GetSymbol() in _METALS:
            out.add(i.GetIdx())
    return out


def _donors_acceptors(mol):
    """(donor_idxs, acceptor_idxs) from the SMILES graph, LIGAND-scoped (metal-bonded atoms excluded).
    Donor = N/O/S carrying >=1 H.  Acceptor = O (any lone-pair O) or neutral H-free N (pyridine-type);
    a positively-charged / metal-coordinated centre is NOT a free acceptor."""
    metal_bonded = _metal_bonded_atoms(mol)
    donors, acceptors = set(), set()
    for a in mol.GetAtoms():
        k = a.GetIdx()
        el = a.GetSymbol()
        if k in metal_bonded or el in _METALS:
            continue                                    # coordination sphere: completeness owns it
        try:
            nH = a.GetTotalNumHs()
        except Exception:
            nH = 0
        if el in _HB_DONOR_EL and nH >= 1:
            donors.add(k)
        if el == "O" and a.GetFormalCharge() <= 0:
            acceptors.add(k)                            # carbonyl / hydroxyl / ether / carboxylate-free O
        elif el == "N" and a.GetFormalCharge() <= 0 and nH == 0:
            acceptors.add(k)                            # pyridine / imine N with a free lone pair
    return donors, acceptors


def _aromatic_rings(mol):
    """Aromatic ring atom-index tuples (RDKit), LIGAND-scoped (drop rings that touch a metal)."""
    metal_bonded = _metal_bonded_atoms(mol)
    rings = []
    for ring in mol.GetRingInfo().AtomRings():
        if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        if any((i in metal_bonded) or (mol.GetAtomWithIdx(i).GetSymbol() in _METALS) for i in ring):
            continue
        rings.append(tuple(ring))
    return rings


# ================== UNIVERSAL donor / acceptor / cation identity from the PERIODIC GROUP ==============
# First principles (user 2026-07-16 "see UNIVERSALLY"): identity comes from the element's GROUP (outer
# electrons) + its bonding, NOT a hardcoded pair list.  So a Te / At / Sb / rare acceptor is covered by
# the SAME rule.  A sigma-hole sits ANTI to each covalent bond of a halogen (group 17, one bond), heavy
# chalcogen (group 16, two bonds) or heavy pnictogen (group 15, three bonds).  A lone-pair ACCEPTOR is
# any electron-rich p-block atom (group >=15, charge<=0) that keeps a free lone pair.
try:
    _PT = Chem.GetPeriodicTable() if Chem is not None else None
except Exception:
    _PT = None


def _n_outer(atom):
    """Outer-shell (valence) electrons = periodic group for the p-block (7=halogen, 6=chalcogen,
    5=pnictogen).  Universal: read from the element, so every row of the table is covered identically."""
    try:
        return _PT.GetNOuterElecs(atom.GetAtomicNum())
    except Exception:
        return 0


def _lone_pairs(atom):
    """Free lone pairs = (group electrons - bonds used incl. H - formal charge) // 2.  >=1 => the atom
    can ACCEPT a sigma-hole / H-bond / cation.  Universal: pyridine-N 1, carbonyl-O 2, C-F 3, C-Cl 3,
    thioether-S 2, quaternary-N+ 0 (no lone pair => not an acceptor)."""
    try:
        return (_n_outer(atom) - atom.GetTotalValence() - atom.GetFormalCharge()) // 2
    except Exception:
        return 0


def _sigma_hole_donors(mol, metal_bonded):
    """SMILES sigma-hole donors, LIGAND-scoped.  Returns [(idx, group_label, [heavy_neighbor_idxs])];
    the neighbours give the R-D bond directions the sigma-hole is ANTI to.  Label from OUTER ELECTRONS
    g (= periodic group of the p-block): g==7 -> halogen bond (Cl/Br/I/At, grp 17), g==6 -> chalcogen
    bond (S/Se/Te, grp 16), g==5 -> pnictogen bond (P/As/Sb/Bi, grp 15).  F/O/N (period 2) are excluded
    by the atomic-number floor z -- too electronegative / small for a usable sigma-hole (first-principles)."""
    out = []
    for a in mol.GetAtoms():
        k = a.GetIdx()
        if k in metal_bonded or a.GetSymbol() in _METALS:
            continue
        z = a.GetAtomicNum(); g = _n_outer(a); deg = a.GetDegree()   # g = OUTER ELECTRONS (7/6/5 = grp 17/16/15)
        nbrs = [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() not in _METALS]
        if not nbrs:
            continue
        label = None
        if g == 7 and deg == 1 and z > 9:           # group 17: Cl/Br/I/At   (F z=9 -> no usable sigma-hole)
            label = "halogen"
        elif g == 6 and deg == 2 and z > 8:         # group 16: S/Se/Te      (O z=8 -> negligible sigma-hole)
            label = "chalcogen"
        elif g == 5 and deg == 3 and z > 7:         # group 15: P/As/Sb/Bi   (N z=7 -> negligible)
            label = "pnictogen"
        if label:
            out.append((k, label, nbrs))
    return out


def _lone_pair_acceptors(mol, metal_bonded):
    """SMILES lone-pair acceptors (universal): any electron-rich p-block atom (group >=15, charge<=0)
    keeping a free lone pair.  Ligand-scoped.  Covers O/N AND F/Cl/Br/I/S/Se/Te/P/As/Sb... by ONE rule,
    so a heavy or rare acceptor is admitted the same way a carbonyl-O is."""
    out = set()
    for a in mol.GetAtoms():
        k = a.GetIdx()
        if k in metal_bonded or a.GetSymbol() in _METALS:
            continue
        if _n_outer(a) >= 5 and a.GetFormalCharge() <= 0 and _lone_pairs(a) >= 1:
            out.add(k)
    return out


def _cations(mol, metal_bonded):
    """Metal-free cationic centres (formal charge > 0) for cation-pi.  A metal / metal-bonded cation is
    coordination (completeness owns it) -> excluded (ligand-scoped)."""
    out = set()
    for a in mol.GetAtoms():
        if a.GetIdx() in metal_bonded or a.GetSymbol() in _METALS:
            continue
        if a.GetFormalCharge() > 0:
            out.add(a.GetIdx())
    return out


def _components(mol):
    """{rdkit_idx -> component_id} from the SMILES bond graph (RDKit fragments) = the INTRA/INTER
    classifier.  A contact is INTRAmolecular iff donor and acceptor share a component.  DELFIN builds
    ONE molecule, so an INTER-component contact (salt / co-crystal / symmetry-mate) is packing the
    single-molecule build cannot see -> must NOT be demanded of it."""
    comp = {}
    try:
        for cid, frag in enumerate(Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)):
            for i in frag:
                comp[i] = cid
    except Exception:
        for a in mol.GetAtoms():
            comp[a.GetIdx()] = 0
    return comp


def _hs_near(pos, syms, P, rmax=1.30):
    """All H positions within `rmax` (A) of `pos` (the H atoms bonded to a heavy donor)."""
    P = np.asarray(P, float); out = []
    for h in range(len(syms)):
        if syms[h] == "H" and float(np.linalg.norm(P[h] - pos)) < rmax:
            out.append(np.asarray(P[h], float))
    return out


def _cone(normal, vec):
    """Angle (deg) between a ring normal and a centroid->point vector, folded to [0,90] (face on either
    side counts).  Small => the point sits OVER the pi-face; ~90 => in the ring plane (edge)."""
    v = np.asarray(vec, float); nv = float(np.linalg.norm(v))
    if nv < 1e-9:
        return 0.0
    return math.degrees(math.acos(max(0.0, min(1.0, abs(float(np.dot(np.asarray(normal, float), v)) / nv)))))


# ==================================== CRYSTAL reference (ground truth) ================================
def crystal_hbonds(mol, dmat, comp, donors, acceptors, csyms, cP, cmap):
    """The intramolecular H-bonds the CRYSTAL actually FORMS (dual-derived: SMILES donors/acceptors AND
    crystal geometry).  Returns ([{D, A, DA, angle}], n_inter_skipped) with RDKit indices D,A.  A contact
    whose D and A live in DIFFERENT components (salt / co-crystal) is INTERmolecular packing the single-
    molecule build cannot see -> counted as inter and DROPPED, not demanded.  cmap = {rdkit->crystal_xyz}."""
    cP = np.asarray(cP, float)
    out = []; inter = 0
    for d in donors:
        if d not in cmap:
            continue
        dpos = cP[cmap[d]]
        hd = _donor_H(dpos, csyms, cP)[1]               # crystal H on the donor (may be None)
        for a in acceptors:
            if a == d or a not in cmap:
                continue
            if dmat[d][a] < _HB_GRAPH_MIN:
                continue                                # geminal/vicinal -> not a through-space H-bond
            apos = cP[cmap[a]]
            da = float(np.linalg.norm(dpos - apos))
            band = _HB_DA_MAX_S if ("S" in (mol.GetAtomWithIdx(d).GetSymbol(),
                                            mol.GetAtomWithIdx(a).GetSymbol())) else _HB_DA_MAX
            if da > band:
                continue
            ang = _angle(dpos, hd, apos) if hd is not None else None
            if ang is not None and ang < _HB_ANGLE_MIN:
                continue                                # clearly anti geometry -> not an H-bond
            if comp.get(d) != comp.get(a):
                inter += 1; continue                    # INTER-component -> packing, not the build's job
            out.append({"D": d, "A": a, "DA": round(da, 2), "angle": (round(ang, 0) if ang is not None else None)})
    out.sort(key=lambda h: h["DA"])                     # strongest (shortest) first
    return out, inter


def crystal_pi_stacks(mol, rings, csyms, cP, cmap):
    """The intramolecular pi-stacks the crystal forms: [{ringA, ringB, cc, interplanar}] (RDKit atom
    tuples).  Rings must be graph-separated (a fused/biaryl pair is the biaryl axis, not a stack)."""
    cP = np.asarray(cP, float)
    dm = Chem.GetDistanceMatrix(mol)
    out = []
    for x in range(len(rings)):
        for y in range(x + 1, len(rings)):
            ra, rb = rings[x], rings[y]
            if set(ra) & set(rb):
                continue
            if min(dm[i][j] for i in ra for j in rb) < _PI_LINKER_GRAPH_MIN:
                continue                                # directly linked / fused -> not through-space
            if any(i not in cmap for i in ra + rb):
                continue
            pa = np.array([cP[cmap[i]] for i in ra]); pb = np.array([cP[cmap[i]] for i in rb])
            cc = float(np.linalg.norm(pa.mean(0) - pb.mean(0)))
            if cc > _PI_CC_MAX:
                continue
            _, na = _plane_normal(pa); _, nb = _plane_normal(pb)
            ip = math.degrees(math.acos(max(-1.0, min(1.0, abs(float(np.dot(na, nb)))))))
            if ip > _PI_PARALLEL_MAX:
                continue                                # not parallel/offset (T-shaped edge-face: TODO)
            out.append({"ringA": ra, "ringB": rb, "cc": round(cc, 2), "interplanar": round(ip, 0)})
    out.sort(key=lambda p: p["cc"])
    return out


def crystal_ring_conjugation(rings, csyms, cP, cmap):
    """Per aromatic ring, the crystal's BLA (bond-length alternation, A) + out-of-plane (A).  The
    CCDC-anchored conjugation reference: the build must not break the delocalisation the crystal holds."""
    try:
        from delfin.weddell.detectors import find_aromaticity as _AR
    except Exception:
        _AR = None
    cP = np.asarray(cP, float)
    ref = {}
    for ring in rings:
        if any(i not in cmap for i in ring):
            continue
        pts = [cP[cmap[i]] for i in ring]
        syms = [csyms[cmap[i]] for i in ring]
        oop = _ring_oop(pts)
        bla = None
        if _AR is not None:
            try:
                cyc = list(range(len(ring)))
                _, bla, _ = _AR.homa_for_ring(cyc, syms, pts)
            except Exception:
                bla = None
        if bla is None:
            dl = [float(np.linalg.norm(pts[i] - pts[(i + 1) % len(pts)])) for i in range(len(pts))]
            bla = max(dl) - min(dl)
        ref[ring] = {"bla": round(float(bla), 3), "oop": round(float(oop), 3)}
    return ref


# ==================================== BUILD realisation vs the crystal ================================
def _best_over_frames(build_frames, mol, smi, measure):
    """Run `measure(mp, syms, P)` on every frame; return the LIST of per-frame values (skipping frames
    that fail to map).  measure returns a scalar or None."""
    vals = []
    for syms, P in build_frames:
        mp = _map_structure(syms, P, mol, smi)
        if not mp:
            continue
        v = measure(mp, syms, np.asarray(P, float))
        if v is not None:
            vals.append(v)
    return vals


def hbond_realization(build_frames, mol, smi, cryst_hbonds):
    """For each crystal H-bond, the build's BEST-OF D...A across frames + realised/broken verdict.
    best-of (min D...A) = the manifold's best attempt (does ANY frame pin the geometry?)."""
    res = []
    for hb in cryst_hbonds:
        d, a, crystal_da = hb["D"], hb["A"], hb["DA"]

        def _meas(mp, syms, P, _d=d, _a=a):
            if _d not in mp or _a not in mp:
                return None
            dpos, apos = P[mp[_d]], P[mp[_a]]
            da = float(np.linalg.norm(dpos - apos))
            hd = _donor_H(dpos, syms, P)[1]
            ang = _angle(dpos, hd, apos) if hd is not None else None
            return (da, ang)
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            res.append({**hb, "build_best_da": None, "realized": None, "broken": None,
                        "n_frames_broken": None, "n_frames": 0})
            continue
        das = [v[0] for v in vals]
        best_da = min(das)
        realized = best_da <= crystal_da + _HB_REALIZE_MARGIN
        broken = (best_da > _HB_BREAK_ABS) and (best_da - crystal_da > _HB_BREAK_MARGIN)
        n_broken = sum(1 for x in das if (x > _HB_BREAK_ABS) and (x - crystal_da > _HB_BREAK_MARGIN))
        res.append({**hb, "build_best_da": round(best_da, 2), "build_worst_da": round(max(das), 2),
                    "realized": bool(realized), "broken": bool(broken),
                    "n_frames_broken": n_broken, "n_frames": len(das)})
    return res


def pi_realization(build_frames, mol, smi, cryst_stacks):
    """For each crystal pi-stack, the build's best-of centroid-centroid + realised/broken verdict."""
    res = []
    for st in cryst_stacks:
        ra, rb, crystal_cc = st["ringA"], st["ringB"], st["cc"]

        def _meas(mp, syms, P, _ra=ra, _rb=rb):
            if any(i not in mp for i in _ra + _rb):
                return None
            pa = np.array([P[mp[i]] for i in _ra]); pb = np.array([P[mp[i]] for i in _rb])
            return float(np.linalg.norm(pa.mean(0) - pb.mean(0)))
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            res.append({**st, "build_best_cc": None, "realized": None, "broken": None})
            continue
        best_cc = min(vals)
        realized = best_cc <= crystal_cc + _PI_REALIZE_MARGIN
        broken = (best_cc > _PI_BREAK_ABS) and (best_cc - crystal_cc > _PI_BREAK_MARGIN)
        res.append({**st, "build_best_cc": round(best_cc, 2), "realized": bool(realized), "broken": bool(broken)})
    return res


def conjugation_realization(build_frames, mol, smi, rings, cryst_ref):
    """Per aromatic ring, does the BEST build frame keep the crystal's planarity + BLA (delocalisation)?
    Flags a ring the build buckles (oop) or de-conjugates (BLA) beyond the crystal + margin."""
    try:
        from delfin.weddell.detectors import find_aromaticity as _AR
    except Exception:
        _AR = None
    res = []
    for ring in rings:
        ref = cryst_ref.get(ring)
        if ref is None:
            continue

        def _meas(mp, syms, P, _ring=ring):
            if any(i not in mp for i in _ring):
                return None
            pts = [P[mp[i]] for i in _ring]
            rsyms = [syms[mp[i]] for i in _ring]
            oop = _ring_oop(pts)
            bla = None
            if _AR is not None:
                try:
                    _, bla, _ = _AR.homa_for_ring(list(range(len(_ring))), rsyms, pts)
                except Exception:
                    bla = None
            if bla is None:
                dl = [float(np.linalg.norm(pts[i] - pts[(i + 1) % len(pts)])) for i in range(len(pts))]
                bla = max(dl) - min(dl)
            return (float(oop), float(bla))
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            continue
        best_oop = min(v[0] for v in vals)              # best-of: least buckled frame
        best_bla = min(v[1] for v in vals)              # best-of: most delocalised frame
        oop_over = best_oop - ref["oop"]
        bla_over = best_bla - ref["bla"]
        broken = (oop_over > _CONJ_OOP_OVER) or (bla_over > _CONJ_BLA_OVER)
        res.append({"ring": ring, "crystal_oop": ref["oop"], "build_oop": round(best_oop, 3),
                    "crystal_bla": ref["bla"], "build_bla": round(best_bla, 3),
                    "oop_over": round(oop_over, 3), "bla_over": round(bla_over, 3), "broken": bool(broken)})
    return res


# =================== UNIVERSAL sigma-hole (halogen / chalcogen / pnictogen) BONDS =====================
def crystal_sigma_holes(mol, dmat, comp, donors, acceptors, csyms, cP, cmap):
    """Intramolecular sigma-hole contacts the CRYSTAL forms (dual-derived: SMILES sigma-hole donor +
    lone-pair acceptor identity, crystal geometry).  donors = [(idx,label,nbrs)]; acceptors = set of idx.
    A contact forms iff D...A < vdW(D)+vdW(A) AND the acceptor sits ANTI to some R-D bond (near-linear
    R-D...A).  Returns ([{D,A,label,DA,angle,vdw}], n_inter_skipped)."""
    cP = np.asarray(cP, float); out = []; inter = 0
    for (d, label, nbrs) in donors:
        if d not in cmap:
            continue
        dpos = cP[cmap[d]]; de = mol.GetAtomWithIdx(d).GetSymbol()
        for a in acceptors:
            if a == d or a in nbrs or a not in cmap:
                continue
            if dmat[d][a] < _SIGMA_GRAPH_MIN:
                continue                                # bonded / geminal -> not through-space
            ae = mol.GetAtomWithIdx(a).GetSymbol()
            apos = cP[cmap[a]]
            da = float(np.linalg.norm(dpos - apos))
            vdw = _VDW.get(de, 1.9) + _VDW.get(ae, 1.6)
            if da > vdw + _SIGMA_FORM_SLACK:
                continue                                # not a van-der-Waals contact
            best_ang = max((_angle(cP[cmap[n]], dpos, apos) for n in nbrs if n in cmap), default=None)
            if best_ang is None or best_ang < _SIGMA_ANGLE_MIN:
                continue                                # acceptor not in a sigma-hole (off-axis)
            if comp.get(d) != comp.get(a):
                inter += 1; continue                    # INTER-component -> packing, not demanded
            out.append({"D": d, "A": a, "label": label, "DA": round(da, 2),
                        "angle": round(best_ang, 0), "vdw": round(vdw, 2)})
    out.sort(key=lambda h: h["DA"])
    return out, inter


def sigma_hole_realization(build_frames, mol, smi, cryst):
    """For each crystal sigma-hole contact, the build's best-of D...A + realised/broken verdict."""
    res = []
    for c in cryst:
        d, a, cda = c["D"], c["A"], c["DA"]

        def _meas(mp, syms, P, _d=d, _a=a):
            if _d not in mp or _a not in mp:
                return None
            return float(np.linalg.norm(P[mp[_d]] - P[mp[_a]]))
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            res.append({**c, "build_best_da": None, "realized": None, "broken": None, "n_frames": 0})
            continue
        best = min(vals)
        realized = best <= cda + _SIGMA_REALIZE
        broken = (best - cda > _SIGMA_BREAK_MARGIN) and (best > c["vdw"] + _SIGMA_BREAK_EXTRA)
        res.append({**c, "build_best_da": round(best, 2), "build_worst_da": round(max(vals), 2),
                    "realized": bool(realized), "broken": bool(broken), "n_frames": len(vals)})
    return res


# =================================== C-H...pi (H over an aromatic face) ===============================
def crystal_ch_pi(mol, comp, rings, csyms, cP, cmap):
    """Intramolecular C-H...pi contacts the crystal forms: a C-H whose H sits OVER an aromatic ring face
    (H...centroid short + within the face cone).  Donor = any mapped C with >=1 H; acceptor = the pi-face.
    Returns ([{C, ring, Hc, cone}], n_inter_skipped)."""
    cP = np.asarray(cP, float); dm = Chem.GetDistanceMatrix(mol); out = []; inter = 0
    carbons = [a.GetIdx() for a in mol.GetAtoms()
               if a.GetSymbol() == "C" and a.GetIdx() in cmap and a.GetTotalNumHs() >= 1]
    for cidx in carbons:
        cpos = cP[cmap[cidx]]
        hs = _hs_near(cpos, csyms, cP)
        if not hs:
            continue
        for ring in rings:
            if cidx in ring or any(i not in cmap for i in ring):
                continue
            if min(dm[cidx][i] for i in ring) < _CHPI_GRAPH_MIN:
                continue                                # attached / fused -> not through-space
            rp = np.array([cP[cmap[i]] for i in ring]); ctr, nrm = _plane_normal(rp)
            best = None
            for hpos in hs:
                hc = float(np.linalg.norm(hpos - ctr))
                if hc > _CHPI_D:
                    continue
                cone = _cone(nrm, hpos - ctr)
                if cone > _CHPI_CONE:
                    continue                            # H is edge-on / in-plane, not over the face
                if best is None or hc < best[0]:
                    best = (hc, cone)
            if best is None:
                continue
            if comp.get(cidx) != comp.get(ring[0]):
                inter += 1; continue                    # INTER-component -> packing, not demanded
            out.append({"C": cidx, "ring": ring, "Hc": round(best[0], 2), "cone": round(best[1], 0)})
    out.sort(key=lambda x: x["Hc"])
    return out, inter


def ch_pi_realization(build_frames, mol, smi, cryst):
    """For each crystal C-H...pi contact, the build's best-of H...centroid + realised/broken verdict."""
    res = []
    for c in cryst:
        cidx, ring, chc = c["C"], c["ring"], c["Hc"]

        def _meas(mp, syms, P, _c=cidx, _ring=ring):
            if _c not in mp or any(i not in mp for i in _ring):
                return None
            cpos = P[mp[_c]]; hs = _hs_near(cpos, syms, P)
            if not hs:
                return None
            ctr = np.array([P[mp[i]] for i in _ring]).mean(0)
            return min(float(np.linalg.norm(h - ctr)) for h in hs)
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            res.append({**c, "build_best": None, "realized": None, "broken": None, "n_frames": 0})
            continue
        best = min(vals)
        realized = best <= chc + _CHPI_REALIZE
        broken = (best > _CHPI_BREAK_ABS) and (best - chc > _CHPI_BREAK_MARGIN)
        res.append({**c, "build_best": round(best, 2), "realized": bool(realized),
                    "broken": bool(broken), "n_frames": len(vals)})
    return res


# =============================== cation-pi (metal-free cation over a pi-face) =========================
def crystal_cation_pi(mol, comp, cations, rings, csyms, cP, cmap):
    """Intramolecular cation-pi contacts the crystal forms: a metal-free cationic centre over an aromatic
    ring face.  Returns ([{cat, ring, cc, cone}], n_inter_skipped)."""
    cP = np.asarray(cP, float); dm = Chem.GetDistanceMatrix(mol); out = []; inter = 0
    for cat in cations:
        if cat not in cmap:
            continue
        catpos = cP[cmap[cat]]
        for ring in rings:
            if cat in ring or any(i not in cmap for i in ring):
                continue
            if min(dm[cat][i] for i in ring) < _CATPI_GRAPH_MIN:
                continue
            rp = np.array([cP[cmap[i]] for i in ring]); ctr, nrm = _plane_normal(rp)
            cc = float(np.linalg.norm(catpos - ctr))
            if cc > _CATPI_D:
                continue
            cone = _cone(nrm, catpos - ctr)
            if cone > _CATPI_CONE:
                continue
            if comp.get(cat) != comp.get(ring[0]):
                inter += 1; continue
            out.append({"cat": cat, "ring": ring, "cc": round(cc, 2), "cone": round(cone, 0)})
    out.sort(key=lambda x: x["cc"])
    return out, inter


def cation_pi_realization(build_frames, mol, smi, cryst):
    """For each crystal cation-pi contact, the build's best-of cation...centroid + realised/broken."""
    res = []
    for c in cryst:
        cat, ring, ccc = c["cat"], c["ring"], c["cc"]

        def _meas(mp, syms, P, _cat=cat, _ring=ring):
            if _cat not in mp or any(i not in mp for i in _ring):
                return None
            ctr = np.array([P[mp[i]] for i in _ring]).mean(0)
            return float(np.linalg.norm(P[mp[_cat]] - ctr))
        vals = _best_over_frames(build_frames, mol, smi, _meas)
        if not vals:
            res.append({**c, "build_best": None, "realized": None, "broken": None, "n_frames": 0})
            continue
        best = min(vals)
        realized = best <= ccc + _CATPI_REALIZE
        broken = (best > _CATPI_BREAK_ABS) and (best - ccc > _CATPI_BREAK_MARGIN)
        res.append({**c, "build_best": round(best, 2), "realized": bool(realized),
                    "broken": bool(broken), "n_frames": len(vals)})
    return res


# ============================================ severity + entry ========================================
def _hb_severity(hb):
    gap = (hb["build_best_da"] or 0.0) - hb["DA"]
    strong = max(0.0, (3.0 - hb["DA"]))                 # shorter crystal H-bond => stronger => worse to miss
    return round(min(8.0, 3.5 + gap / 0.6 + strong), 1)


def _pi_severity(st):
    gap = (st["build_best_cc"] or 0.0) - st["cc"]
    return round(min(7.0, 3.0 + gap / 0.8), 1)


def _conj_severity(c):
    return round(min(6.0, 2.5 + max(c["oop_over"] / 0.1, c["bla_over"] / 0.05)), 1)


def _sigma_severity(c):
    gap = (c["build_best_da"] or 0.0) - c["DA"]
    strong = max(0.0, (c["vdw"] - c["DA"]))             # deeper inside vdW => stronger sigma-hole => worse to miss
    return round(min(7.0, 3.0 + gap / 0.7 + strong), 1)


def _chpi_severity(c):
    gap = (c["build_best"] or 0.0) - c["Hc"]
    return round(min(5.5, 2.5 + gap / 0.9), 1)


def _catpi_severity(c):
    gap = (c["build_best"] or 0.0) - c["cc"]
    return round(min(6.0, 3.0 + gap / 1.0), 1)


def run(smi, build_frames, crystal_syms=None, crystal_P=None):
    """Entry point.  smi = SMILES; build_frames = list of (syms, P) WITH H (identity-mapped DELFIN
    build); crystal_syms/crystal_P = the CCDC crystal WITH H when available (arbitrary order -> graph
    mapped).  Returns the WW verdict: expected/realised/broken counts per interaction type + ONE
    severity-sorted anomaly list (biggest defect first).  Without a crystal it is informational only
    (lists SMILES candidates + whether the build forms them) and flags NOTHING as a defect (CCDC is the
    ground truth for which contacts are real)."""
    if Chem is None:
        return {"error": "rdkit unavailable"}
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return {"error": "smiles parse failed", "smiles": smi}
    donors, acceptors = _donors_acceptors(mol)
    rings = _aromatic_rings(mol)
    dmat = Chem.GetDistanceMatrix(mol)
    have_crystal = crystal_syms is not None and crystal_P is not None
    # UNIVERSAL candidates (first-principles, periodic-group derived) + INTRA/INTER classifier:
    metal_bonded = _metal_bonded_atoms(mol)
    comp = _components(mol)
    sig_donors = _sigma_hole_donors(mol, metal_bonded)          # [(idx,label,nbrs)] halogen/chalcogen/pnictogen
    lp_acceptors = _lone_pair_acceptors(mol, metal_bonded)      # universal lone-pair acceptor set
    cations = _cations(mol, metal_bonded)                       # metal-free cationic centres

    out = {
        "smiles": smi, "n_donors": len(donors), "n_acceptors": len(acceptors),
        "n_aromatic_rings": len(rings), "have_crystal": bool(have_crystal),
        "n_components": (max(comp.values()) + 1 if comp else 1),
        "n_hbond_expected": 0, "n_hbond_realized": 0, "n_hbond_broken": 0, "hbond_worst_gap": None,
        "n_pi_expected": 0, "n_pi_realized": 0, "n_pi_broken": 0,
        "n_conj_rings": len(rings), "n_conj_broken": 0,
        # UNIVERSAL broadened types (2026-07-16) -- each derived from element/group, not a pair list:
        "n_sigma_hole_donors": len(sig_donors), "n_lone_pair_acceptors": len(lp_acceptors),
        "n_cations": len(cations),
        "n_halogen_expected": 0, "n_halogen_realized": 0, "n_halogen_broken": 0,
        "n_chalcogen_expected": 0, "n_chalcogen_realized": 0, "n_chalcogen_broken": 0,
        "n_pnictogen_expected": 0, "n_pnictogen_realized": 0, "n_pnictogen_broken": 0,
        "n_chpi_expected": 0, "n_chpi_realized": 0, "n_chpi_broken": 0,
        "n_catpi_expected": 0, "n_catpi_realized": 0, "n_catpi_broken": 0,
        "n_inter_skipped": 0,          # INTRA/INTER classifier: crystal contacts dropped as inter-component
        "anomalies": [], "realized": [], "worst": None,
    }
    if not have_crystal:
        out["note"] = ("no crystal ground truth -> informational only; a WW is only a DEFECT when the "
                       "crystal forms it and the build does not")
        return out

    cmap = _map_structure(crystal_syms, crystal_P, mol, smi)
    if not cmap:
        out["note"] = "crystal<->SMILES mapping failed (graph isomorphism) -> cannot dual-derive"
        return out

    anomalies = []; realized = []; inter_skipped = 0

    # ---- 1. HYDROGEN BONDS ----
    ch, _inter = crystal_hbonds(mol, dmat, comp, donors, acceptors, crystal_syms, crystal_P, cmap)
    inter_skipped += _inter
    hb_real = hbond_realization(build_frames, mol, smi, ch)
    out["n_hbond_expected"] = len(hb_real)
    gaps = []
    for hb in hb_real:
        de = mol.GetAtomWithIdx(hb["D"]).GetSymbol(); ae = mol.GetAtomWithIdx(hb["A"]).GetSymbol()
        where = f"{de}{cmap.get(hb['D'])}..{ae}{cmap.get(hb['A'])}"
        if hb["realized"]:
            out["n_hbond_realized"] += 1
            realized.append({"type": "h-bond", "where": where,
                             "n_frames_broken": hb["n_frames_broken"], "n_frames": hb["n_frames"],
                             "detail": f"crystal N/O-H...O/N D...A {hb['DA']}A realised (build best "
                                       f"{hb['build_best_da']}A, worst {hb['build_worst_da']}A, "
                                       f"{hb['n_frames_broken']}/{hb['n_frames']} frames broken)"})
        elif hb["broken"]:
            out["n_hbond_broken"] += 1
            gaps.append(hb["build_best_da"] - hb["DA"])
            anomalies.append({
                "type": "h-bond-broken", "where": where,
                "D_rdkit": hb["D"], "A_rdkit": hb["A"], "atoms": [cmap.get(hb["D"]), cmap.get(hb["A"])],
                "detail": (f"crystal intramolecular {de}-H...{ae} H-bond (D...A {hb['DA']}A"
                           + (f", angle {hb['angle']:.0f}deg" if hb["angle"] is not None else "")
                           + f") NOT realised: build best D...A {hb['build_best_da']}A over {hb['n_frames']} frames "
                             f"({hb['n_frames_broken']} broken) -> the pinned conformer is missing"),
                "severity": _hb_severity(hb)})
    out["hbond_worst_gap"] = round(max(gaps), 2) if gaps else None

    # ---- 2. pi-pi STACKING ----
    cs = crystal_pi_stacks(mol, rings, crystal_syms, crystal_P, cmap)
    pi_real = pi_realization(build_frames, mol, smi, cs)
    out["n_pi_expected"] = len(pi_real)
    for st in pi_real:
        where = f"ring@{cmap.get(st['ringA'][0])}|ring@{cmap.get(st['ringB'][0])}"
        if st["realized"]:
            out["n_pi_realized"] += 1
            realized.append({"type": "pi-stack", "where": where,
                             "detail": f"crystal pi-stack cc {st['cc']}A realised (build best {st['build_best_cc']}A)"})
        elif st["broken"]:
            out["n_pi_broken"] += 1
            anomalies.append({
                "type": "pi-stack-broken", "where": where,
                "atoms": [cmap.get(i) for i in st["ringA"] + st["ringB"]],
                "detail": (f"crystal intramolecular pi-stack (centroid {st['cc']}A, interplanar "
                           f"{st['interplanar']:.0f}deg) NOT realised: build best centroid {st['build_best_cc']}A"),
                "severity": _pi_severity(st)})

    # ---- 3. CONJUGATION (planarity + BLA vs crystal) ----
    cref = crystal_ring_conjugation(rings, crystal_syms, crystal_P, cmap)
    conj = conjugation_realization(build_frames, mol, smi, rings, cref)
    for c in conj:
        if not c["broken"]:
            continue
        out["n_conj_broken"] += 1
        why = []
        if c["oop_over"] > _CONJ_OOP_OVER:
            why.append(f"buckled (oop {c['build_oop']}A vs crystal {c['crystal_oop']}A)")
        if c["bla_over"] > _CONJ_BLA_OVER:
            why.append(f"de-conjugated (BLA {c['build_bla']}A vs crystal {c['crystal_bla']}A)")
        anomalies.append({
            "type": "conjugation-broken", "where": f"ring@{cmap.get(c['ring'][0])}",
            "atoms": [cmap.get(i) for i in c["ring"]],
            "detail": "conjugated ring " + " + ".join(why) + " -> the crystal holds it planar/delocalised",
            "severity": _conj_severity(c)})

    # ---- 4. SIGMA-HOLE BONDS (halogen / chalcogen / pnictogen) -- UNIVERSAL, first-principles ----
    csig, _inter = crystal_sigma_holes(mol, dmat, comp, sig_donors, lp_acceptors, crystal_syms, crystal_P, cmap)
    inter_skipped += _inter
    for c in sigma_hole_realization(build_frames, mol, smi, csig):
        lab = c["label"]                                       # halogen | chalcogen | pnictogen
        out[f"n_{lab}_expected"] += 1
        de = mol.GetAtomWithIdx(c["D"]).GetSymbol(); ae = mol.GetAtomWithIdx(c["A"]).GetSymbol()
        where = f"{de}{cmap.get(c['D'])}..{ae}{cmap.get(c['A'])}"
        if c["realized"]:
            out[f"n_{lab}_realized"] += 1
            realized.append({"type": f"{lab}-bond", "where": where,
                             "detail": f"crystal {de}...{ae} {lab} bond D...A {c['DA']}A (R-D...A {c['angle']:.0f}deg) "
                                       f"realised (build best {c['build_best_da']}A)"})
        elif c["broken"]:
            out[f"n_{lab}_broken"] += 1
            anomalies.append({
                "type": f"{lab}-bond-broken", "where": where,
                "atoms": [cmap.get(c["D"]), cmap.get(c["A"])],
                "detail": (f"crystal intramolecular {de}...{ae} {lab} bond (D...A {c['DA']}A, R-D...A "
                           f"{c['angle']:.0f}deg, vdW sum {c['vdw']}A) NOT realised: build best D...A "
                           f"{c['build_best_da']}A over {c['n_frames']} frames -> sigma-hole contact missing"),
                "severity": _sigma_severity(c)})

    # ---- 5. C-H...pi (activated C-H over an aromatic face) ----
    cch, _inter = crystal_ch_pi(mol, comp, rings, crystal_syms, crystal_P, cmap)
    inter_skipped += _inter
    for c in ch_pi_realization(build_frames, mol, smi, cch):
        out["n_chpi_expected"] += 1
        where = f"C{cmap.get(c['C'])}..ring@{cmap.get(c['ring'][0])}"
        if c["realized"]:
            out["n_chpi_realized"] += 1
            realized.append({"type": "ch-pi", "where": where,
                             "detail": f"crystal C-H...pi H...centroid {c['Hc']}A realised (build best {c['build_best']}A)"})
        elif c["broken"]:
            out["n_chpi_broken"] += 1
            anomalies.append({
                "type": "ch-pi-broken", "where": where,
                "atoms": [cmap.get(c["C"])] + [cmap.get(i) for i in c["ring"]],
                "detail": (f"crystal intramolecular C-H...pi (H...centroid {c['Hc']}A, cone {c['cone']:.0f}deg) "
                           f"NOT realised: build best {c['build_best']}A"),
                "severity": _chpi_severity(c)})

    # ---- 6. CATION-pi (metal-free cation over an aromatic face) ----
    ccat, _inter = crystal_cation_pi(mol, comp, cations, rings, crystal_syms, crystal_P, cmap)
    inter_skipped += _inter
    for c in cation_pi_realization(build_frames, mol, smi, ccat):
        out["n_catpi_expected"] += 1
        ce = mol.GetAtomWithIdx(c["cat"]).GetSymbol()
        where = f"{ce}+{cmap.get(c['cat'])}..ring@{cmap.get(c['ring'][0])}"
        if c["realized"]:
            out["n_catpi_realized"] += 1
            realized.append({"type": "cation-pi", "where": where,
                             "detail": f"crystal cation-pi centroid {c['cc']}A realised (build best {c['build_best']}A)"})
        elif c["broken"]:
            out["n_catpi_broken"] += 1
            anomalies.append({
                "type": "cation-pi-broken", "where": where,
                "atoms": [cmap.get(c["cat"])] + [cmap.get(i) for i in c["ring"]],
                "detail": (f"crystal intramolecular cation-pi ({ce}+...centroid {c['cc']}A, cone {c['cone']:.0f}deg) "
                           f"NOT realised: build best {c['build_best']}A"),
                "severity": _catpi_severity(c)})

    out["n_inter_skipped"] = inter_skipped
    anomalies.sort(key=lambda a: -a.get("severity", 0.0))
    out["anomalies"] = anomalies
    out["realized"] = realized
    out["worst"] = (f"{anomalies[0]['type']}:{anomalies[0]['where']} {anomalies[0]['detail']}"
                    if anomalies else None)
    out["n_broken_total"] = len(anomalies)
    return out


# ============================================ detector CLI ===========================================
# Foreground, read-only verification of THIS detector (no loop / no gate).  `run` = arbitrary
# build+crystal+SMILES; `sweep` = find real fires per type across a build dir; `selftest` = the
# intra/inter classifier proven on a constructed two-component input.
from delfin.weddell import _config                                      # noqa: E402
_BATCH = _config.smiles_pool()          # <id>|<SMILES> (or <id>;<SMILES>) pool file, may be None
_CCDC = _config.crystal_dir()           # folder of reference crystal <id>.xyz files, may be None


def _read_xyz_frames(path):
    """All frames of an xyz (syms, P-with-H) — standalone twin of eye._read_all_frames."""
    L = open(path).read().splitlines(); i = 0; fr = []
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        s = []; P = []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); P.append([float(x) for x in t[1:4]])
        fr.append((s, np.asarray(P, float))); i += 2 + n
    return fr


def _smiles_for(rid):
    if not _BATCH:
        raise SystemExit("no SMILES pool configured: set WEDDELL_SMILES_POOL to an <id>|<SMILES> file")
    return _config.smiles_for(rid, _BATCH)


def _cli_run(build_xyz, crystal_xyz, smi):
    cs = cp = None
    if crystal_xyz and crystal_xyz != "-" and os.path.exists(crystal_xyz):
        cf = _read_xyz_frames(crystal_xyz)
        if cf:
            cs, cp = cf[0]
    return run(smi, _read_xyz_frames(build_xyz), cs, cp)


def _cli_sweep(builds_dir, limit=None, only=None):
    import glob
    if not _CCDC:
        raise SystemExit("no crystal folder configured: set WEDDELL_CRYSTAL_DIR to the folder of <id>.xyz files")
    files = sorted(glob.glob(os.path.join(builds_dir, "*.xyz")))
    labs = ("hbond", "halogen", "chalcogen", "pnictogen", "chpi", "catpi", "pi", "conj", "inter")
    fired = {k: [] for k in labs}
    tot = {k: [0, 0, 0] for k in ("hbond", "halogen", "chalcogen", "pnictogen", "chpi", "catpi", "pi")}  # [exp,real,broken]
    n = 0
    for f in files:
        rid = os.path.basename(f)[:-4]
        if "." in rid or rid.endswith("anomalies"):
            continue
        smi = _smiles_for(rid)
        if not smi:
            continue
        cc = os.path.join(_CCDC, rid + ".xyz")
        cs = cp = None
        if os.path.exists(cc):
            cf = _read_xyz_frames(cc)
            if cf:
                cs, cp = cf[0]
        try:
            r = run(smi, _read_xyz_frames(f), cs, cp)
        except Exception:
            continue
        if "error" in r or not r.get("have_crystal"):
            continue
        n += 1
        for lab, key in (("hbond", "n_hbond_broken"), ("halogen", "n_halogen_broken"),
                         ("chalcogen", "n_chalcogen_broken"), ("pnictogen", "n_pnictogen_broken"),
                         ("chpi", "n_chpi_broken"), ("catpi", "n_catpi_broken"),
                         ("pi", "n_pi_broken"), ("conj", "n_conj_broken")):
            if r.get(key):
                fired[lab].append((rid, r[key], r.get("worst")))
        if r.get("n_inter_skipped"):
            fired["inter"].append((rid, r["n_inter_skipped"]))
        for lab, base in (("hbond", "hbond"), ("halogen", "halogen"), ("chalcogen", "chalcogen"),
                          ("pnictogen", "pnictogen"), ("chpi", "chpi"), ("catpi", "catpi"), ("pi", "pi")):
            tot[lab][0] += r.get(f"n_{base}_expected", 0)
            tot[lab][1] += r.get(f"n_{base}_realized", 0)
            tot[lab][2] += r.get(f"n_{base}_broken", 0)
        for base in ("halogen", "chalcogen", "pnictogen"):        # rare types: record which refcodes carry them
            if r.get(f"n_{base}_expected", 0):
                fired.setdefault("has_" + base, []).append((rid, r[f"n_{base}_expected"], r[f"n_{base}_realized"]))
        if limit and n >= limit:
            break
    print(f"# WW sweep: {n} crystal-anchored builds scored in {builds_dir}")
    print("# TOTALS (crystal contacts, expected/realized/broken) across the sweep:")
    for lab in ("hbond", "halogen", "chalcogen", "pnictogen", "chpi", "catpi", "pi"):
        e, rz, b = tot[lab]
        print(f"#   {lab:10} expected={e:5d} realized={rz:5d} broken={b:4d}")
    for base in ("halogen", "chalcogen", "pnictogen"):
        rows = fired.get("has_" + base, [])
        print(f"\n== refcodes carrying an intramolecular {base} contact ({len(rows)}): "
              f"{[x[0] for x in rows][:20]} ==")
    for lab in labs:
        if only and lab != only:
            continue
        rows = fired[lab]
        print(f"\n== {lab}: {len(rows)} build(s) with a broken/skipped contact ==")
        for row in rows[:15]:
            print("   ", row)
    return fired


def _cli_selftest():
    """Deterministic unit proof of (a) the INTRA/INTER classifier and (b) the sigma-hole break logic for
    the halogen and pnictogen labels (which chalcogen exercises naturally on the acyl-hydrazone case).  All identity-mapped
    (crystal heavy order == SMILES order), so only the WW-relevant geometry is asserted."""
    import json
    out = {}
    # (a) INTER two-component: methylamine (N-H donor) + formaldehyde (O acceptor) at H-bond distance but
    #     in DIFFERENT components -> must be classified inter and NOT demanded of a single-molecule build.
    smi = "CN.C=O"                                       # heavy order C0 N1 C2 O3
    syms = ["C", "N", "C", "O", "H", "H", "H", "H"]
    P = np.array([[0.0, 0, 0], [1.47, 0, 0], [5.57, 0, 0], [4.37, 0, 0],
                  [2.47, 0, 0], [1.0, -0.9, 0], [6.1, 0.9, 0], [6.1, -0.9, 0]])
    r = run(smi, [(syms, P)], syms, P)                   # N1...O3 = 2.9A linear, but INTER
    ok_inter = (r.get("n_inter_skipped") == 1 and r.get("n_hbond_expected") == 0)
    out["inter_two_component"] = {"n_components": r.get("n_components"),
                                  "n_hbond_expected": r.get("n_hbond_expected"),
                                  "n_inter_skipped": r.get("n_inter_skipped")}
    # (a') INTRA one-component control -> inter must be 0.
    smi2 = "NCCO"
    syms2 = ["N", "C", "C", "O", "H", "H", "H", "H", "H", "H", "H"]
    P2 = np.array([[0.0, 0, 0], [1.47, 0.3, 0], [2.6, -0.4, 0], [2.6, -1.8, 0], [0.82, -0.57, 0],
                   [-0.3, 0.8, 0], [1.5, 0.9, 0], [1.4, -1.0, 0], [3.5, 0.1, 0], [2.9, -2.2, 0], [-0.5, -0.5, 0]])
    r2 = run(smi2, [(syms2, P2)], syms2, P2)
    ok_intra = (r2.get("n_inter_skipped") == 0 and r2.get("n_components") == 1)
    out["intra_one_component"] = {"n_components": r2.get("n_components"), "n_inter_skipped": r2.get("n_inter_skipped")}
    # (b) HALOGEN break: 5-bromopentanal (Br-C-C-C-C=O).  CRYSTAL folds C-Br...O=C (3.0A, linear sigma-hole);
    #     BUILD splays the acceptor away -> the halogen bond must fire broken.
    smih = "BrCCCC=O"                                    # heavy order Br0 C1 C2 C3 C4 O5
    symh = ["Br", "C", "C", "C", "C", "O"]
    cryh = np.array([[0.0, 0, 0], [-1.94, 0, 0], [-2.5, 1.2, 0], [-2.0, 2.5, 0], [3.9, 0.6, 0], [3.0, 0, 0]])
    bldh = np.array([[0.0, 0, 0], [-1.94, 0, 0], [-2.5, 1.2, 0], [-2.0, 2.5, 0], [3.9, 8.6, 0], [3.0, 8.0, 0]])
    rh = run(smih, [(symh, bldh)], symh, cryh)           # Br0...O5 crystal 3.0A -> build 8.5A
    ok_hal = (rh.get("n_halogen_expected") == 1 and rh.get("n_halogen_broken") == 1)
    out["halogen_break"] = {"n_halogen_expected": rh.get("n_halogen_expected"),
                            "n_halogen_broken": rh.get("n_halogen_broken"),
                            "worst": rh.get("worst")}
    # (c) PNICTOGEN break: a phosphine-aldehyde (O=C-C-C-P(C)C).  CRYSTAL forms C-P...O=C (2.8A, linear);
    #     BUILD splays it -> the pnictogen bond must fire broken.
    smip = "O=CCCP(C)C"                                  # heavy order O0 C1 C2 C3 P4 C5 C6
    symp = ["O", "C", "C", "C", "P", "C", "C"]
    cryp = np.array([[2.8, 0, 0], [3.8, 0.6, 0], [-3.0, 1.5, 0], [-1.8, 0, 0], [0.0, 0, 0], [0.5, 1.5, 0], [0.5, -1.5, 0]])
    bldp = np.array([[2.8, 8.0, 0], [3.8, 8.6, 0], [-3.0, 1.5, 0], [-1.8, 0, 0], [0.0, 0, 0], [0.5, 1.5, 0], [0.5, -1.5, 0]])
    rp = run(smip, [(symp, bldp)], symp, cryp)           # P4...O0 crystal 2.8A -> build 8.5A
    ok_pni = (rp.get("n_pnictogen_expected") == 1 and rp.get("n_pnictogen_broken") == 1)
    out["pnictogen_break"] = {"n_pnictogen_expected": rp.get("n_pnictogen_expected"),
                              "n_pnictogen_broken": rp.get("n_pnictogen_broken"),
                              "worst": rp.get("worst")}
    out["PASS"] = bool(ok_inter and ok_intra and ok_hal and ok_pni)
    print(json.dumps(out, indent=2))
    return out["PASS"]


if __name__ == "__main__":
    import sys
    import json
    if len(sys.argv) < 2:
        print("usage: find_noncovalent_ww.py run <build.xyz> <crystal.xyz|-> <SMILES>\n"
              "       find_noncovalent_ww.py sweep <builds_dir> [--limit N] [--type hbond|halogen|...]\n"
              "       find_noncovalent_ww.py selftest")
        sys.exit(0)
    cmd = sys.argv[1]
    if cmd == "run":
        print(json.dumps(_cli_run(sys.argv[2], sys.argv[3], sys.argv[4]), indent=2, default=str))
    elif cmd == "sweep":
        lim = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
        typ = sys.argv[sys.argv.index("--type") + 1] if "--type" in sys.argv else None
        _cli_sweep(sys.argv[2], lim, typ)
    elif cmd == "selftest":
        sys.exit(0 if _cli_selftest() else 1)
    else:
        print("unknown subcommand:", cmd)
