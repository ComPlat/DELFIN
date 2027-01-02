#!/usr/bin/env python3
"""find_hydride_donor.py -- HYDRIDE / BOROHYDRIDE (mu-H) DONOR axis (Axis 11, dual ground truth, BIDIRECTIONAL).

The residual b-list blind spot the M-L LENGTH axis (Axis, find_ml_bond_length) leaves OPEN: hydride
(M-H) and borohydride (M...BH4) donors.  The M-L axis is HEAVY-donor-only and its crystal<->SMILES
correspondence is HEAVY-atom (H dropped), and H-realism (find_h_realism) CEDES hydrides to the metal
sphere -- so NOTHING checks whether a metal-hydride / metal-borohydride is coordinated at the RIGHT
distance.  Confirmed eye-silent (every current axis == 0):

  * a Zr(BH4-cyclooctyl)4 crystal : 4x B-Zr borohydride contacts built +0.33 .. +0.80 A TOO LONG vs
            the crystal (build Zr-B ~2.82-3.15 A vs crystal ~2.34-2.50 A) -- a decoordinated / loose
            borohydride the eye could not see.  The SMILES writes the coordination as Zr-H-B (a
            BRIDGING H bonded to BOTH the metal and the borate B), so ml_bonds_from_smiles emits only
            Zr-H "bonds" that the HEAVY-only map can never anchor (n_crystal_anchored == 0) and there
            is NO direct Zr-B bond to check -- the M-L axis is structurally blind here.
  * a Sc-aminoborohydride crystal : B-Sc +0.46 A.
  * a Ni-BH2 chelate and a Rh-BPh2H borate crystal : same M-H-B bridging family.

WHY THE M...B DISTANCE IS THE WORKHORSE.  The borohydride's BRIDGING H is placed unreliably by X-ray
(the classic XRD-H limit), but the borate B is a heavy atom the crystal places accurately.  So the
HEAVY-HEAVY M...B distance is the robust, crystal-anchored signal (it IS the Zr borohydride defect), while the
M...H(bridge) distance is a soft cross-check only.  A PURE terminal hydride (M-H, no B) has only the
M-H distance -- crystal-anchored WHEN the crystal actually placed that H, else the per-(metal,mode)
clean-CCDC band (the no-crystal fallback / band that keeps the eye silent on a real long/weak M-H).

STRUCTURAL detection (NOT an assumed bond order -- DELFIN's SMILES writes hydrides/BH4 in its own
way, cf. the M=E-terminal detection in the M-L axis).  A coordinating hydride/borohydride is found
from the SMILES GRAPH as an explicit H bonded to a coordination CENTRE (the bridging [H+] survive
RDKit as real graph nodes), classified by that H's OTHER neighbour:
    B      -> BOROHYDRIDE   (M...B primary, M...H bridge secondary)  [the four crystals above]
    metal  -> bridging hydride M-H-M
    C      -> agostic M...H-C          (optional; cleanly separable = the H also bonds a C)
    (none) -> terminal hydride M-H

DUAL GROUND TRUTH (CCDC authority, crystal wins):
  (a) the crystal's OWN distance for that exact contact (M...B / M-H), mapped SMILES<->crystal with
      the SAME build-anchored heavy correspondence the M-L axis uses (_structure_mapping +
      _build_anchored_mapping).  AUTHORITATIVE.
  (b) a per-(metal, mode) band calibrated on clean CCDC -- the fallback when no crystal exists
      (constructing new space) and the band that keeps the eye SILENT on a real long/weak M-H/M-B.

XRD-silent BY CONSTRUCTION (build := crystal -> delta 0).  License-clean (the SMILES is the INPUT;
CCDC only calibrates the band + anchors the per-contact reference).  BIDIRECTIONAL: the signed delta
distinguishes too-long (decoordinated / loose borohydride -- the Zr case) from too-short (over-compressed).
READ-ONLY eye instrument -- env-gated DELFIN_EYE_HYDRIDE, byte-identical when off, NOT a gate floor.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

from delfin.weddell import _config

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# REUSE the M-L stack verbatim -- the SAME covalent radii, centre set, geometric bond perception,
# heavy-atom correspondence (identity -> full graph iso -> ligand+metal), build-anchored map, bond
# ceiling and crystal-fragment extraction.  Hydride/borohydride is the H/B twin of that axis, so the
# correspondence MUST be byte-identical (a divergent map would manufacture phantom deltas).
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    _COV, _MET, _CENTER, _center_elems, _dist, _geom_bonds,
    _structure_mapping, _full_graph_mapping, _ligand_map_plus_metal,
    _build_anchored_mapping, _bond_ceiling, ml_bonds_from_smiles,
    extract_crystal_fragment,
)

# ---- thresholds (calibrated to fire on the b-list, silent on clean CCDC crystal-vs-itself) --------
# CRYSTAL-ANCHORED: the crystal IS the truth for this contact, so the only tolerance is the LEGITIMATE
# build-vs-crystal difference (thermal + gas-phase-vs-packing).  A correct borohydride M...B differs
# from its crystal by <~0.25 A; the b-list defects are 0.33-0.80 A.
_TOL_BH_CRYST = 0.30     # borohydride M...B (heavy-heavy, RELIABLE): flag |build - crystal| beyond this (A)
_TOL_MH_CRYST = 0.35     # terminal/bridging hydride M-H: WIDER -- the crystal H itself carries XRD-H softness (A)
_REPORT_CRYST = 0.20     # inspect surfaces smaller deltas too (informational)
_SEV_SCALE = 0.20        # severity = |delta| / this  (0.47 A -> 2.35, 0.80 A -> 4.0)

# PRIOR band half-pad beyond the calibrated [lo, hi] before the band-only path flags (A).  Wider than
# the M-L axis (0.10): the hydride/borohydride bands are SPARSE (rare chemistry) so the band is coarse
# -- only meant to catch GROSS errors + keep a no-crystal build inside real M-H/M-B chemistry.
_PRIOR_PAD = 0.15

# GEOMETRIC coordination ranges (used ONLY for calibration scanning + the build/crystal terminal-H
# search; the SMILES graph -- not geometry -- is what CLASSIFIES a build contact's mode).
_HYDRIDE_TOL = 1.35      # M-H coordination range = tol*(r_M + r_H); generous for long/weak hydrides
_BH_TOL = 1.35           # M...B coordination range = tol*(r_M + r_B) (calibration scan)
_BH_DETECT = 1.60        # M...B DETECTION window on a build -- wider so a moderately DECOORDINATED
                         # borohydride (the very defect) is still detected + then MEASURED, not missed
_XH_TOL = 1.30           # B-H / C-H bond tol (which heavy owns an H)

# ---------------------------------------------------------------------------------------------------
# per-(metal, mode) clean-CCDC band (dual ground truth part b) -- filled by the `calibrate` CLI.
# mode in {"bh" (M...B), "mh" (M-H)}.  Keyed (metal, mode) with (row, mode) -> (mode) fallbacks.
# ---------------------------------------------------------------------------------------------------
_HYD_PRIOR: dict = {}        # (metal, mode)      -> (mu, lo, hi, n)
_HYD_PRIOR_ROW: dict = {}    # (row, mode)        -> (mu, lo, hi, n)
_HYD_PRIOR_MODE: dict = {}   # (mode,)            -> (mu, lo, hi, n)

# transition-period rows (reuse the M-L convention: 3rd-row M-L is systematically longer than 1st-row)
_ROW = {}
for _m in "Sc Ti V Cr Mn Fe Co Ni Cu Zn".split():
    _ROW[_m] = 4
for _m in "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La".split():
    _ROW[_m] = 5
for _m in "Hf Ta W Re Os Ir Pt Au Hg".split():
    _ROW[_m] = 6
for _m in "Al Ga In Tl Sn Pb Bi Sb Mg Ca Sr Ba".split():
    _ROW[_m] = 0


def _load_prior():
    """Load the calibrated per-(metal, mode) band from the committed JSON artifact (if present).
    Deterministic; license-clean (CCDC-derived, same provenance as every calibrated threshold)."""
    import json
    path = _config.calibration_file("_hydride_prior.json")
    if path is None or not os.path.exists(path):
        return
    try:
        d = json.load(open(path))
    except Exception:
        return
    for k, v in d.get("pair", {}).items():
        _HYD_PRIOR[tuple(k.split("|"))] = tuple(v)
    for k, v in d.get("row", {}).items():
        r, mo = k.split("|")
        _HYD_PRIOR_ROW[(int(r), mo)] = tuple(v)
    for k, v in d.get("mode", {}).items():
        _HYD_PRIOR_MODE[(k,)] = tuple(v)


_load_prior()


def prior_band(metal, mode):
    """(mu, lo, hi, source) for (metal, mode), coarsest-sufficient fallback:
    exact pair -> (period-row, mode) -> (mode) -> covalent-radii default.  A WIDE band (only GROSS
    errors flag) that stays inside real chemistry -- silent on clean crystals."""
    key = (metal, mode)
    if key in _HYD_PRIOR:
        mu, lo, hi, n = _HYD_PRIOR[key]
        return mu, lo, hi, "pair"
    rk = (_ROW.get(metal, 0), mode)
    if rk in _HYD_PRIOR_ROW:
        mu, lo, hi, n = _HYD_PRIOR_ROW[rk]
        return mu, lo, hi, "row"
    mk = (mode,)
    if mk in _HYD_PRIOR_MODE:
        mu, lo, hi, n = _HYD_PRIOR_MODE[mk]
        return mu, lo, hi, "mode"
    # covalent-radii default -- last resort (no calibration data): a kappa-BH4 M...B is ~0.93x the
    # radii sum, a terminal M-H is ~the radii sum.  Wide band (only gross collapse/decoordination).
    if mode == "bh":
        rs = _COV.get(metal, 1.5) + _COV.get("B", 0.84)
        mu = rs * 0.93
        return mu, mu - 0.55, mu + 0.55, "radii"
    rs = _COV.get(metal, 1.5) + _COV.get("H", 0.31)
    return rs, rs - 0.45, rs + 0.45, "radii"


# ===================================================================================================
# 1) STRUCTURAL hydride / borohydride contacts from the SMILES graph
# ===================================================================================================
def _terminal_hydride_on() -> bool:
    """Terminal hydrides are read from the metal's H count, one contact per H (default ON since
    02.01.2027); WEDDELL2_TERMINAL_HYDRIDE=0 opts out and gives the axis as it was before."""
    return os.environ.get("WEDDELL2_TERMINAL_HYDRIDE", "1").strip() != "0"


def hydride_contacts_from_smiles(smi):
    """Every coordinating hydride / borohydride / agostic contact in the SMILES, from the GRAPH (an
    explicit H bonded to a coordination CENTRE), classified by that H's OTHER heavy neighbour.  Returns
    a list of dicts:
        borohydride     {"mode":"bh",   "m":rdkit_metal, "b":rdkit_B,  "metal":sym, "donor":"B",
                         "h_bridge":[rdkit_H..]}
        bridging M-H-M  {"mode":"mhm",  "m":rdkit_metal, "m2":rdkit_metal2, "h":rdkit_H, "metal":sym,
                         "donor":"H"}
        agostic M-H-C   {"mode":"agostic", "m":rdkit_metal, "c":rdkit_C, "h":rdkit_H, "metal":sym,
                         "donor":"H"}
        terminal M-H    {"mode":"mh",   "m":rdkit_metal, "h":rdkit_H, "metal":sym, "donor":"H"}
    Empty list if the SMILES has no metal-bonded H.  rdkit atom idx (build/crystal placement via the
    heavy correspondence for the metal + B; the H is resolved geometrically per structure).

    A TERMINAL hydride in the bracket or neutral-H spelling ([FeH+], [H][Fe+]) never becomes a graph
    atom: RDKit's parse folds it into the metal's H count, so the loop below finds none and the axis
    is silent on it.  A charged [H-] atom stays a graph atom from RDKit 2025.09.2 on (up to
    2025.09.1 it was folded away too), so which terminal M-H the loop sees depends on spelling and
    release.
    By default (WEDDELL2_TERMINAL_HYDRIDE=0 opts out, the axis as before) the SMILES is read with
    the reader that folds every terminal hydride into its metal, and the metal's H count is read
    too: one terminal contact per H ("h": None -- the H is placed geometrically anyway), the same
    for every spelling on every release."""
    if Chem is None:
        return []
    terminal = _terminal_hydride_on()
    if terminal:
        from delfin.manta._oxidation_state import mol_keeping_hydride_charge
        m = mol_keeping_hydride_charge(smi)
    else:
        m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    cen = _center_elems([a.GetSymbol() for a in m.GetAtoms()])
    if not cen:
        return []
    bh_group = defaultdict(lambda: {"h": [], "b": None})     # (metal_idx, B_idx) -> bridging H's
    contacts = []
    for a in m.GetAtoms():
        if a.GetSymbol() != "H":
            continue
        met_nb = [nb.GetIdx() for nb in a.GetNeighbors() if nb.GetSymbol() in cen]
        if not met_nb:
            continue                                         # not a metal-bonded H
        other = [nb for nb in a.GetNeighbors() if nb.GetSymbol() not in cen]
        b_nb = [nb.GetIdx() for nb in other if nb.GetSymbol() == "B"]
        c_nb = [nb.GetIdx() for nb in other if nb.GetSymbol() == "C"]
        mk = met_nb[0]
        msym = m.GetAtomWithIdx(mk).GetSymbol()
        if b_nb:                                             # BOROHYDRIDE bridging H (M-H-B)
            g = bh_group[(mk, b_nb[0])]
            g["h"].append(a.GetIdx())
            g["metal"] = msym
        elif len(met_nb) >= 2:                               # bridging hydride M-H-M
            contacts.append({"mode": "mhm", "m": mk, "m2": met_nb[1], "h": a.GetIdx(),
                             "metal": msym, "donor": "H"})
        elif c_nb:                                           # agostic M...H-C (cleanly separable)
            contacts.append({"mode": "agostic", "m": mk, "c": c_nb[0], "h": a.GetIdx(),
                             "metal": msym, "donor": "H"})
        else:                                                # terminal hydride M-H
            contacts.append({"mode": "mh", "m": mk, "h": a.GetIdx(), "metal": msym, "donor": "H"})
    if terminal:                                             # terminal hydrides held in the H count
        for a in m.GetAtoms():
            if a.GetSymbol() in cen:
                for _ in range(int(a.GetTotalNumHs())):
                    contacts.append({"mode": "mh", "m": a.GetIdx(), "h": None, "metal": a.GetSymbol(),
                                     "donor": "H"})
    for (mk, bk), g in bh_group.items():
        contacts.append({"mode": "bh", "m": mk, "b": bk, "metal": g["metal"], "donor": "B",
                         "h_bridge": sorted(g["h"])})
    return contacts


# ===================================================================================================
# 2) STRUCTURAL detection in a build/crystal + geometric build<->crystal heavy correspondence
# ===================================================================================================
# WHY GEOMETRIC, NOT rdkit-index-mapped: the borohydride SMILES carries EXPLICIT bridging [H+] atoms
# (they survive RDKit as real graph nodes -- ml_bonds_from_smiles even emits Zr-H "bonds"), which shift
# every rdkit index off the heavy-atom position the M-L stack's maps assume.  So the metal + B are
# placed GEOMETRICALLY (the SMILES only CONFIRMS the mode + the metal element + the contact COUNT), and
# build<->crystal is the M-L build-anchored geometric correspondence (_atom_correspondence) -- which
# needs no rdkit indices and is symmetry-robust for a symmetric M(BH4)n sphere.
def detect_build_contacts(syms, P, smi):
    """The hydride/borohydride contacts actually present in THIS structure, keyed by its OWN atom
    indices (frame-0 anchors the manifold; the SAME atoms are measured on every frame -> a
    decoordinated frame is MEASURED, not missed).  SMILES-gated (only a metal element the SMILES
    declares a hydride/borohydride on is eligible -> silent on a random near-metal B / carborane) and
    capped at the SMILES contact count (never over-detect).  Returns dicts
        {"mode":"bh","m":metal_xyz,"l":B_xyz,"metal":sym} | {"mode":"mh","m":metal_xyz,"l":None,...};
    by default (WEDDELL2_TERMINAL_HYDRIDE=0 opts out) a terminal M-H carries its own H ("l":H_xyz), one per H."""
    contacts_smi = hydride_contacts_from_smiles(smi)
    if not contacts_smi:
        return []
    from collections import Counter
    n_bh = Counter(c["metal"] for c in contacts_smi if c["mode"] == "bh")
    mh_metals = {c["metal"] for c in contacts_smi if c["mode"] in ("mh", "mhm", "agostic")}
    P = np.asarray(P, float)
    cen = _center_elems(list(syms))
    mets = [i for i in range(len(syms)) if syms[i] in cen]
    out = []
    # borohydride: each B assigned to its NEAREST bh-metal within the (generous) M...B coordination
    # window; per metal element keep only the SMILES-declared count (closest-first) so a distant B
    # never manufactures a phantom contact.
    cand = defaultdict(list)                                  # metal_elem -> [(dist, m_xyz, b_xyz)]
    for bi in range(len(syms)):
        if syms[bi] != "B":
            continue
        best_m, best_d = None, 1e9
        for mi in mets:
            if syms[mi] not in n_bh:
                continue
            d = _dist(P[bi], P[mi])
            if d < _BH_DETECT * (_COV.get(syms[mi], 1.5) + _COV["B"]) and d < best_d:
                best_m, best_d = mi, d
        if best_m is not None:
            cand[syms[best_m]].append((best_d, best_m, bi))
    for el, lst in cand.items():
        lst.sort()
        for d, mi, bi in lst[:n_bh[el]]:
            out.append({"mode": "bh", "m": mi, "l": bi, "metal": el})
    # terminal hydride: a metal (of an mh element) carrying an H whose NEAREST heavy is that metal
    if _terminal_hydride_on():
        # one contact per terminal H, each on its own H atom: a dihydride (HRh, H2Ir, ...) is two
        # M-H, not one metal measured once; per metal element the SMILES count caps it, closest first
        n_mh = Counter(c["metal"] for c in contacts_smi if c["mode"] == "mh")
        cand_h = defaultdict(list)                            # metal_elem -> [(dist, m_xyz, h_xyz)]
        for mi in mets:
            if syms[mi] in n_mh:
                for d, hi in _terminal_MH_all(list(syms), P, mi, syms[mi]):
                    cand_h[syms[mi]].append((d, mi, hi))
        for el, lst in cand_h.items():
            lst.sort()
            for d, mi, hi in lst[:n_mh[el]]:
                out.append({"mode": "mh", "m": mi, "l": hi, "metal": el})
        mh_metals = mh_metals - set(n_mh)                     # left: metals with only M-H-M / agostic H
    for mi in mets:
        if syms[mi] not in mh_metals:
            continue
        if _terminal_MH(list(syms), P, mi, syms[mi]) is not None:
            out.append({"mode": "mh", "m": mi, "l": None, "metal": syms[mi]})
    return out


def _heavy_correspondence(build_syms, build_P, ccdc_syms, ccdc_P):
    """build xyz idx -> crystal xyz idx for the HEAVY atoms, via the M-L build-anchored geometric
    correspondence (find_csd_vs_delfin_diff._atom_correspondence: element-grouped Hungarian-Kabsch).
    The SAME symmetry-robust map the M-L axis uses -- but keyed by xyz index (immune to the explicit
    bridging H).  Returns {} on failure."""
    try:
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence
    except Exception:
        return {}
    b_idx = [i for i in range(len(build_syms)) if build_syms[i] != "H"]
    c_idx = [i for i in range(len(ccdc_syms)) if ccdc_syms[i] != "H"]
    if len(b_idx) < 3 or len(c_idx) < 3:
        return {}
    b_heavy = [(build_syms[i], np.asarray(build_P[i], float)) for i in b_idx]
    c_heavy = [(ccdc_syms[i], np.asarray(ccdc_P[i], float)) for i in c_idx]
    try:
        corr = _atom_correspondence(c_heavy, b_heavy)
    except Exception:
        corr = None
    if not corr:
        return {}
    return {b_idx[bp]: c_idx[cp] for cp, bp in corr["pairs"]}   # build_xyz -> crystal_xyz (heavy)


def _terminal_MH(syms, P, m_xyz, metal_sym):
    """Shortest M-H for a TERMINAL hydride at crystal/build metal atom `m_xyz`: an H within the M-H
    coordination range whose NEAREST heavy atom is this metal (a genuine terminal hydride, not a
    riding organic C-H).  None when no such H is placed (an X-ray crystal that omitted the hydride ->
    the caller falls back to the band)."""
    found = _terminal_MH_all(syms, P, m_xyz, metal_sym)
    return found[0][0] if found else None


def _terminal_MH_all(syms, P, m_xyz, metal_sym):
    """Every terminal hydride H at metal atom `m_xyz` as [(M-H distance, H index)], shortest first:
    an H within the M-H coordination range whose NEAREST heavy atom is this metal."""
    P = np.asarray(P, float)
    rm = _COV.get(metal_sym, 1.5)
    rng = _HYDRIDE_TOL * (rm + _COV["H"])
    found = []
    for i, s in enumerate(syms):
        if s != "H":
            continue
        d = _dist(P[i], P[m_xyz])
        if d > rng:
            continue
        # nearest heavy neighbour == this metal (else it belongs to a C/N/O -> not a terminal hydride)
        nh_d, nh_j = 1e9, None
        for j, sj in enumerate(syms):
            if sj == "H" or j == i:
                continue
            dj = _dist(P[i], P[j])
            if dj < nh_d:
                nh_d, nh_j = dj, j
        if nh_j == m_xyz:
            found.append((d, i))
    found.sort()
    return found


# ===================================================================================================
# 3) crystal reference (dual ground truth part a) -- precomputed ONCE per crystal from the build
# ===================================================================================================
def crystal_hydride_reference(smi, ccdc_syms, ccdc_P, build_syms, build_P):
    """Precompute {contact_id: crystal_distance} ONCE per crystal.  Detects the contacts in the BUILD
    (frame-0), maps each contact's heavy atoms build->crystal geometrically, and reads the crystal's
    OWN distance.  contact_id:
        ("bh", m_build, b_build)  -> crystal M...B distance   (borohydride, heavy-heavy, RELIABLE)
        ("mh", m_build)           -> crystal terminal M-H     (only when the crystal placed the H)
    A borohydride's M...H(bridge) is NOT crystal-anchored (XRD-H unreliable) -- M...B is the authority.
    Empty dict when neither the map nor the crystal H yields a reference (-> band)."""
    if not ccdc_syms or build_syms is None:
        return {}
    build_P = np.asarray(build_P, float)
    ccdc_P = np.asarray(ccdc_P, float)
    contacts_b = detect_build_contacts(list(build_syms), build_P, smi)
    if not contacts_b:
        return {}
    # the crystal's OWN hydride/borohydride bonds (same structural detector on the crystal) -- the
    # reference is drawn ONLY from these REAL crystal contacts, so a flexible arm / symmetric-sphere
    # correspondence that lands a build-B on a NON-bridging crystal B (the Sc case: phantom 3.07A) cannot
    # manufacture a spurious reference; the build contact is SNAPPED to the nearest real crystal bond.
    contacts_c = detect_build_contacts(list(ccdc_syms), ccdc_P, smi)
    b2c = _heavy_correspondence(list(build_syms), build_P, list(ccdc_syms), ccdc_P)
    cbonds = defaultdict(list)                                # crystal_metal_xyz -> [(B_c_xyz, dist)]
    cmetals = set()
    for cc in contacts_c:
        cmetals.add(cc["m"])
        if cc["mode"] == "bh":
            cbonds[cc["m"]].append((cc["l"], _dist(ccdc_P[cc["m"]], ccdc_P[cc["l"]])))

    def _crystal_metal(mb):
        mc = b2c.get(mb)
        if mc in cmetals:
            return mc
        if len(cmetals) == 1:
            return next(iter(cmetals))
        if mc is not None and cmetals:                       # nearest crystal contact-metal to the map target
            return min(cmetals, key=lambda cm: _dist(ccdc_P[cm], ccdc_P[mc]))
        return mc

    ref = {}
    used = defaultdict(set)
    mh_rank = defaultdict(int)                                # crystal metal -> terminal H matched so far
    for c in contacts_b:
        cm = _crystal_metal(c["m"])
        if cm is None:
            continue
        if c["mode"] == "bh":
            cand = [(bx, d) for bx, d in cbonds.get(cm, []) if bx not in used[cm]]
            if not cand:
                continue
            tgt = b2c.get(c["l"])                            # where the correspondence points (may be a wrong B)
            if tgt is not None:                              # SNAP to the nearest REAL crystal Sc-B bond
                bx, d = min(cand, key=lambda t: _dist(ccdc_P[t[0]], ccdc_P[tgt]))
            else:
                bx, d = cand[0]
            if d <= _bond_ceiling(c["metal"], "B"):
                ref[("bh", c["m"], c["l"])] = d
                used[cm].add(bx)
        elif c.get("l") is not None:                         # one terminal H (the per-H path, default)
            # the k-th shortest build M-H on this metal against the crystal's k-th shortest M-H
            k = mh_rank[cm]
            mh_rank[cm] += 1
            found = _terminal_MH_all(list(ccdc_syms), ccdc_P, cm, c["metal"])
            if k < len(found):
                ref[("mh", c["m"], c["l"])] = found[k][0]
        else:                                                # terminal / bridging / agostic hydride M-H
            d = _terminal_MH(list(ccdc_syms), ccdc_P, cm, c["metal"])
            if d is not None:
                ref[("mh", c["m"])] = d
    return ref


# ===================================================================================================
# 4) THE CHECK -- per structure (one frame)
# ===================================================================================================
def check_hydride(syms, P, smi, crystal_ref=None, contacts=None, report_cryst=_REPORT_CRYST):
    """Per hydride / borohydride contact: build distance vs EXPECTED (the crystal's own distance when
    available, else the per-(metal,mode) band).  Flag |build - expected| beyond the calibrated band.
    BIDIRECTIONAL: the signed delta labels too-long (decoordinated / loose borohydride -- the Zr case) vs
    too-short (over-compressed).  `contacts` (frame-0 fixed atoms) is passed by the manifold so the
    SAME atoms are measured on every frame (a decoordinated frame is MEASURED, not missed); when None
    the contacts are detected on THIS frame.  Returns a severity-sorted anomaly list (empty if the
    SMILES declares no hydride/borohydride)."""
    P = np.asarray(P, float)
    if contacts is None:
        contacts = detect_build_contacts(list(syms), P, smi)
    if not contacts:
        return []
    anoms = []
    for c in contacts:
        if c["mode"] == "bh":
            build = _dist(P[c["m"]], P[c["l"]])
            cid = ("bh", c["m"], c["l"])
            mode, tol = "bh", _TOL_BH_CRYST
            where = f"{c['metal']}{c['m']}...B{c['l']}"
            label = "borohydride M...B"
        elif c.get("l") is not None:                         # one terminal H, the same atom on every frame
            build = _dist(P[c["m"]], P[c["l"]])
            cid = ("mh", c["m"], c["l"])
            mode, tol = "mh", _TOL_MH_CRYST
            where = f"{c['metal']}{c['m']}-H{c['l']}"
            label = "terminal hydride M-H"
        else:
            build = _terminal_MH(list(syms), P, c["m"], c["metal"])
            if build is None:
                continue                                     # this frame placed no terminal hydride H
            cid = ("mh", c["m"])
            mode, tol = "mh", _TOL_MH_CRYST
            where = f"{c['metal']}{c['m']}-H"
            label = "terminal hydride M-H"

        if crystal_ref and cid in crystal_ref:
            expected = crystal_ref[cid]
            delta = build - expected
            source = "crystal"
            beyond = abs(delta) - tol
            report = abs(delta) > report_cryst
        else:
            mu, lo, hi, source = prior_band(c["metal"], mode)
            expected = mu
            delta = build - mu
            if build < lo - _PRIOR_PAD:
                beyond = (lo - _PRIOR_PAD) - build
            elif build > hi + _PRIOR_PAD:
                beyond = build - (hi + _PRIOR_PAD)
            else:
                beyond = -1.0
            report = beyond > 0.0
        if not report:
            continue
        direction = "too-long" if delta > 0 else "too-short"
        if mode == "bh" and delta > 0:
            what = "borohydride built too long (decoordinated / loose M...BH4)"
        elif mode == "bh":
            what = "borohydride built too short (over-compressed M...BH4)"
        elif delta > 0:
            what = f"{label} built too long (decoordinated hydride)"
        else:
            what = f"{label} built too short (over-compressed hydride)"
        sev = abs(delta) / _SEV_SCALE
        anoms.append({
            "type": "hydride-too-long" if delta > 0 else "hydride-too-short",
            "where": where,
            "detail": (f"{c['metal']}-{'B' if mode == 'bh' else 'H'} {label} {build:.2f}A vs "
                       f"{'crystal' if source == 'crystal' else 'band'} {expected:.2f}A "
                       f"(delta {delta:+.2f}A, {source}) -- {what}"),
            "severity": round(sev, 2), "delta": round(delta, 3), "direction": direction,
            "source": source, "mode": mode, "m": c["m"],
            "l": (c["l"] if mode == "bh" else None),
            "build": round(build, 3), "expected": round(expected, 3)})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def _hard(anoms, bh_tol=_TOL_BH_CRYST, mh_tol=_TOL_MH_CRYST):
    """Subset of anomalies past the HARD flag threshold (crystal-anchored: mode-dependent tol;
    band-anchored: any reported deviation is already past the padded band)."""
    out = []
    for a in anoms:
        if a["source"] == "crystal":
            tol = bh_tol if a["mode"] == "bh" else mh_tol
            if abs(a["delta"]) > tol:
                out.append(a)
        else:
            out.append(a)
    return out


# ===================================================================================================
# 5) manifold aggregation (validate columns) + inspect (frame-0 verdict)
# ===================================================================================================
def manifold_worst_hydride(frames, smi, ccdc_syms=None, ccdc_P=None):
    """PER-FRAME worst hydride/borohydride distance violation over the WHOLE build manifold (not
    best_valid) -- the loop must see a frame-0 defect the best-of would hide.  Returns the validate
    columns.  frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal HEAVY fragment
    (anchors the M...B reference; a heavy-only fragment cedes terminal M-H to the band)."""
    contacts = []
    ref = {}
    if frames:
        bs, bP = frames[0]
        bP = np.asarray(bP, float)
        contacts = detect_build_contacts(list(bs), bP, smi)                     # frame-0 FIXED atoms
        if ccdc_syms is not None and ccdc_P is not None and contacts:
            try:
                ref = crystal_hydride_reference(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                                                list(bs), bP)
            except Exception:
                ref = {}
    worst_sev = 0.0
    worst_n = 0
    worst_ex = worst_delta = worst_dir = worst_mode = None
    best_clean = None
    n_anchored = len(ref)
    n_contacts = len(contacts)
    for syms, P in frames:
        an = check_hydride(list(syms), np.asarray(P, float), smi, crystal_ref=ref, contacts=contacts)
        if an is None:
            continue
        hard = _hard(an)
        best_clean = len(hard) if best_clean is None else min(best_clean, len(hard))
        if hard and hard[0]["severity"] > worst_sev:
            worst_sev = hard[0]["severity"]
            worst_n = len(hard)
            worst_ex = hard[0]["where"]
            worst_delta = hard[0]["delta"]
            worst_dir = hard[0]["direction"]
            worst_mode = hard[0]["mode"]
    return {
        "hydride_worst_sev": round(worst_sev, 2),       # PER-FRAME worst hard hydride/borohydride violation
        "hydride_worst_n": worst_n,                     # #contacts violating on that worst frame
        "hydride_worst_delta": worst_delta,             # signed A (build - expected): direction-carrying
        "hydride_worst_dir": worst_dir,                 # too-long (decoordinated) | too-short
        "hydride_worst_mode": worst_mode,               # bh (M...B) | mh (M-H)
        "hydride_worst_where": worst_ex,                # which contact (diagnosis)
        "hydride_realized": (best_clean == 0) if best_clean is not None else None,  # some frame clean?
        "hydride_n_contacts": n_contacts,               # #hydride/borohydride contacts in the SMILES
        "hydride_n_anchored": n_anchored,               # #contacts anchored to the crystal (else band)
    }


def inspect_hydride(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None):
    """The hydride/borohydride verdict for inspect (frame 0): biggest-first anomaly list + summary.
    Anchors to the crystal when one is supplied (extracts the metal fragment KEEPING H so a terminal
    M-H can crystal-anchor); otherwise the per-(metal,mode) band.  Returns {anoms, n_contacts,
    n_anchored, source}."""
    build_P = np.asarray(build_P, float)
    contacts = detect_build_contacts(list(build_syms), build_P, smi)
    ref = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None and contacts:
        fs, fp = _fragment_with_h(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                ref = crystal_hydride_reference(smi, fs, fp, list(build_syms), build_P)
            except Exception:
                ref = {}
    an = check_hydride(list(build_syms), build_P, smi, crystal_ref=ref, contacts=contacts)
    return {"anoms": an or [], "n_contacts": len(contacts), "n_anchored": len(ref),
            "source": "crystal" if ref else "band"}


def _fragment_with_h(ccdc_syms, ccdc_P, build_syms):
    """Crystal metal-component fragment matched to the build's heavy formula, KEEPING the H (so a
    terminal M-H crystal-anchors -- unlike extract_crystal_fragment which strips H for the heavy M-L
    map).  Returns (frag_syms, frag_P) or (None, None)."""
    try:
        from delfin.weddell.detectors.csd_rmsd_best_isomer import extract_metal_fragment
        from collections import Counter
    except Exception:
        return None, None
    atoms = [(s, np.asarray(p, float)) for s, p in zip(ccdc_syms, ccdc_P)]
    bh = Counter(s for s in build_syms if s != "H")
    frag = extract_metal_fragment(atoms, bh)                 # metal component WITH its H
    if not frag:
        return None, None
    return [s for s, _ in frag], [np.asarray(p, float) for _, p in frag]


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [p for _, p in at]


def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _cli_calibrate(ccdc_dir, rids, out_json, cap=100000):
    """Build the per-(metal, mode) band from clean CCDC: GEOMETRIC borohydride (a B with >=1 H within
    range of a metal -> M...B) + terminal hydride (an H whose nearest heavy is the metal -> M-H).
    Robust p0.5..p99.5 band per key (NORMAL band, not MAX -- silent on real long/weak tails)."""
    import json
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    buckets = defaultdict(list)
    n_ok = n_bh = n_mh = 0
    for rc in rids[:cap]:
        p = os.path.join(ccdc_dir, rc + ".xyz")
        if not os.path.exists(p):
            continue
        at = parse_xyz_single(Path(p))
        if not at:
            continue
        syms = [s for s, _ in at]
        P = np.array([q for _, q in at])
        cen = _center_elems(syms)
        if not cen:
            continue
        mets = [i for i in range(len(syms)) if syms[i] in cen]
        had = False
        for mi in mets:
            rm = _COV.get(syms[mi], 1.5)
            # borohydride M...B: a B carrying >=1 H, within M...B coordination range
            for bi in range(len(syms)):
                if syms[bi] != "B":
                    continue
                if not any(syms[k] == "H" and _dist(P[bi], P[k]) < _XH_TOL * (_COV["B"] + _COV["H"])
                           for k in range(len(syms))):
                    continue
                d = _dist(P[mi], P[bi])
                if d < _BH_DETECT * (rm + _COV["B"]):        # SAME window the runtime detector uses
                    buckets[(syms[mi], "bh")].append(d)      #  -> the band spans everything detect can flag
                    n_bh += 1
                    had = True
            # terminal hydride M-H: an H whose nearest heavy is this metal, within range
            for hi in range(len(syms)):
                if syms[hi] != "H":
                    continue
                d = _dist(P[mi], P[hi])
                if d >= _HYDRIDE_TOL * (rm + _COV["H"]):
                    continue
                nh_d, nh_j = 1e9, None
                for j in range(len(syms)):
                    if syms[j] == "H" or j == hi:
                        continue
                    dj = _dist(P[hi], P[j])
                    if dj < nh_d:
                        nh_d, nh_j = dj, j
                if nh_j == mi:
                    buckets[(syms[mi], "mh")].append(d)
                    n_mh += 1
                    had = True
        if had:
            n_ok += 1

    def _band(vals):
        # p0.1..p99.9 robust NORMAL band (user rule: "calibrate to the NORMAL band p99.9, not the MAX"; the
        # SAME percentiles the M-L axis uses) -- wide enough to stay SILENT on the real long/weak M...B
        # / M-H tail (a genuine long kappa-1 borohydride must not fire); the band is only a gross-error net.
        v = sorted(vals)
        n = len(v)
        mu = float(np.median(v))
        lo = v[max(0, int(0.001 * n))]
        hi = v[min(n - 1, int(round(0.999 * n)) - 1)]
        return round(mu, 3), round(lo, 3), round(hi, 3), n

    pair, row, mode = {}, {}, {}
    row_acc = defaultdict(list)
    mode_acc = defaultdict(list)
    for (mm, mo), vals in buckets.items():
        row_acc[(_ROW.get(mm, 0), mo)].extend(vals)
        mode_acc[mo].extend(vals)
        if len(vals) >= 6:
            pair["|".join((mm, mo))] = _band(vals)
    for (r, mo), vals in row_acc.items():
        if len(vals) >= 8:
            row["|".join((str(r), mo))] = _band(vals)
    for mo, vals in mode_acc.items():
        if len(vals) >= 8:
            mode[mo] = _band(vals)
    json.dump({"pair": pair, "row": row, "mode": mode, "n_crystals": n_ok},
              open(out_json, "w"), indent=0)
    print(f"[calibrate] crystals_with_contact={n_ok}  n_bh={n_bh}  n_mh={n_mh}  "
          f"pair_keys={len(pair)}  row_keys={len(row)}  mode_keys={len(mode)}")
    print(f"[calibrate] wrote {out_json}")
    for mo in ("bh", "mh"):
        if mo in mode:
            print(f"    mode {mo}: mu={mode[mo][0]} band=[{mode[mo][1]},{mode[mo][2]}] n={mode[mo][3]}")


def _cli_contacts(rid):
    """Print the SMILES-detected hydride/borohydride contacts for a rid (structural sanity check)."""
    smi = _smiles_of(rid)
    cs = hydride_contacts_from_smiles(smi)
    print(f"{rid}  n_contacts={len(cs)}")
    for c in cs:
        print(f"  {c}")


def _cli_rids(out_path=None):
    """Scan the SMILES pool file for every rid whose SMILES declares a hydride/borohydride contact (fast, SMILES
    only) -- the universe of systems this axis is relevant to (calibration + the SILENT sweep)."""
    n = 0
    lines = []
    for l in open(_require_pool()):
        if ";" not in l:
            continue
        rid, smi = l.rstrip().split(";", 1)
        try:
            cs = hydride_contacts_from_smiles(smi)
        except Exception:
            cs = []
        if cs:
            n_bh = sum(1 for c in cs if c["mode"] == "bh")
            n_mh = sum(1 for c in cs if c["mode"] != "bh")
            lines.append(rid)
            print(f"{rid}\tbh={n_bh}\tmh={n_mh}")
            n += 1
    if out_path:
        open(out_path, "w").write("\n".join(lines) + "\n")
    print(f"# {n} rids with hydride/borohydride contacts" + (f" -> {out_path}" if out_path else ""))


def _cli_crystal(rid, ccdc_dir):
    """Crystal-as-its-own-build: detect the contacts in the crystal + anchor them crystal-vs-crystal
    (identity -> delta 0).  The SILENT-by-construction sanity check (build := crystal)."""
    smi = _smiles_of(rid)
    csyms, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
    fs, fp = _fragment_with_h(csyms, cP, csyms)
    if fs is None:
        fs, fp = csyms, cP
    contacts = detect_build_contacts(list(fs), np.asarray(fp, float), smi)
    ref = crystal_hydride_reference(smi, list(fs), np.asarray(fp, float), list(fs), np.asarray(fp, float))
    print(f"{rid}  n_contacts={len(contacts)}  n_crystal_anchored={len(ref)}")
    for c in contacts:
        if c["mode"] == "bh":
            d = ref.get(("bh", c["m"], c["l"]))
            print(f"  bh {c['metal']}{c['m']}...B{c['l']}  crystal={('%.3f' % d) if d else 'unmapped'}")
        else:
            d = ref.get(("mh", c["m"]))
            print(f"  mh {c['metal']}{c['m']}-H  crystal={('%.3f' % d) if d else 'unmapped'}")


def _cli_check(build_xyz, rid, ccdc_dir):
    smi = _smiles_of(rid)
    frames = _read_frames(build_xyz)
    csyms = cP = None
    cpath = os.path.join(ccdc_dir, rid + ".xyz")
    if os.path.exists(cpath):
        csyms, cP = _read_xyz_single(cpath)
        csyms, cP = _fragment_with_h(csyms, cP, frames[0][0])
    # heavy fragment for the M...B anchor (validate passes heavy-only; mirror it here)
    if csyms:
        heavy = [(csyms[i], cP[i]) for i in range(len(csyms)) if csyms[i] != "H"]
        res = manifold_worst_hydride(frames, smi, [s for s, _ in heavy], [p for _, p in heavy])
    else:
        res = manifold_worst_hydride(frames, smi)
    print(f"{rid}: {res}")
    ins = inspect_hydride(frames[0][0], frames[0][1], smi, csyms, cP)
    print(f"  inspect: n_contacts={ins['n_contacts']} n_anchored={ins['n_anchored']} source={ins['source']}")
    for a in _hard(ins["anoms"]):
        print(f"  [{a['type']:16}] {a['where']:20} sev {a['severity']:.2f}  {a['detail']}")


_BATCH = _config.smiles_pool()      # the `<id>;<SMILES>` pool file (WEDDELL_SMILES_POOL); None = not configured


def _require_pool():
    """The configured SMILES pool file, or a clear exit when none is configured."""
    if not _BATCH or not os.path.isfile(_BATCH):
        sys.exit("no SMILES pool file configured: set WEDDELL_SMILES_POOL to a <id>;<SMILES> file")
    return _BATCH


def _smiles_of(rid):
    for l in open(_require_pool()):
        if l.startswith(rid + ";"):
            return l.rstrip().split(";", 1)[1]
    return None


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "calibrate":
        ccdc_dir = sys.argv[2]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1])] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc_dir) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv \
            else os.path.join(_config.calibration_dir(), "_hydride_prior.json")
        _cli_calibrate(ccdc_dir, rids, out, cap)
    elif cmd == "contacts":
        _cli_contacts(sys.argv[2])
    elif cmd == "rids":
        _cli_rids(sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else None)
    elif cmd == "crystal":
        _cli_crystal(sys.argv[2], sys.argv[3])
    elif cmd == "check":
        _cli_check(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "verify":
        # TWO-SIDED evidence harness.
        #   --fire  <rids>  builds/<rid>.xyz vs crystal -> systems that FIRE (biggest-first)
        #   --silent <rids> the crystal's OWN contact vs the BAND -> false-fire count (target ~0)
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            for rid in rids:
                smi = _smiles_of(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    continue
                frames = _read_frames(bx)
                csyms, cP = _read_xyz_single(cx)
                csyms, cP = _fragment_with_h(csyms, cP, frames[0][0])
                heavy = [(csyms[i], cP[i]) for i in range(len(csyms)) if csyms[i] != "H"] if csyms else []
                res = manifold_worst_hydride(frames, smi, [s for s, _ in heavy], [p for _, p in heavy])
                if res["hydride_worst_sev"] > 0:
                    fires.append((abs(res["hydride_worst_delta"] or 0), rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side: {len(fires)}/{len(rids)} systems fire (biggest-first) ===")
            for ad, rid, r in fires:
                print(f"  {rid:9} {r['hydride_worst_where']:20} delta={r['hydride_worst_delta']:+.2f}A "
                      f"({r['hydride_worst_dir']:9}) mode={r['hydride_worst_mode']} "
                      f"sev={r['hydride_worst_sev']:.2f} anchored={r['hydride_n_anchored']}")
        if "--silent" in sys.argv:
            # Measure each CLEAN crystal's OWN hydride/borohydride contact distance and check it against
            # the BAND -> false-fire count.  A correct crystal contact must sit INSIDE the band (target
            # ~0, only the p0.5/p99.5 calibration tails may fire).  (The crystal-vs-crystal delta is 0
            # BY CONSTRUCTION -- build := crystal -- so the crystal-anchored path is silent by design;
            # this is the harder BAND test that a real long/weak metal-hydride must not fire.)
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = n_contact = 0
            offenders = []
            for rid in rids:
                smi = _smiles_of(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                csyms, cP = _read_xyz_single(cx)
                fs, fp = _fragment_with_h(csyms, cP, csyms)
                if fs is None:
                    fs, fp = csyms, cP
                fpn = np.asarray(fp, float)
                contacts = detect_build_contacts(list(fs), fpn, smi)
                if not contacts:
                    continue
                n_ok += 1
                bad = []
                for c in contacts:
                    if c["mode"] == "bh":
                        d, mode = _dist(fpn[c["m"]], fpn[c["l"]]), "bh"
                    else:
                        d, mode = _terminal_MH(list(fs), fpn, c["m"], c["metal"]), "mh"
                        if d is None:
                            continue
                    n_contact += 1
                    mu, lo, hi, src = prior_band(c["metal"], mode)
                    if d < lo - _PRIOR_PAD or d > hi + _PRIOR_PAD:
                        bad.append(f"{c['metal']}-{mode} {d:.2f} outside [{lo},{hi}]({src})")
                if bad:
                    n_fire += 1
                    offenders.append((rid, bad))
            print(f"=== SILENT side (band vs real crystal contact): {n_fire}/{n_ok} crystals false-fire "
                  f"across {n_contact} contacts (target ~0) ===")
            for rid, bad in offenders[:25]:
                print(f"  FALSE-FIRE {rid}: {'; '.join(bad)}")
    else:
        print("usage: find_hydride_donor.py {calibrate <ccdc_dir> [--rids f] [--cap N] [--out j] | "
              "contacts <rid> | crystal <rid> <ccdc_dir> | check <build_xyz> <rid> <ccdc_dir> | "
              "verify --builds D --ccdc D (--fire f | --silent f)}")
