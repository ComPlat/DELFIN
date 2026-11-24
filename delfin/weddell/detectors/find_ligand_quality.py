"""Ligand-quality: CCDC-anchored biaryl OVER-PLANARISATION (2026-07-15).

Does the BUILD force a pendant/inter-ring aromatic FLAT (~0 deg) that the crystal actually TWISTS?
Found via a biaryl-ligand crystal (build 0.0 deg, crystal ~16-17 deg); the reference-free battery (eye_score 0.04)
was blind to it.

WHY CCDC-anchored (not pure physics): a universal ortho-clash test is NOT separable -- measured on
the CCDC dataset, real crystals TOLERATE coplanar biaryls with ortho-clash overlaps 0.5-0.8 A, the
SAME magnitude as that build defect (0.52 A).  So flat+clash alone cannot be XRD-silent AND
catch the defect.  The crystal is the only ground truth for whether a given biaryl's true minimum is
twisted.  This detector is therefore CCDC-anchored (build twist vs crystal twist) -- XRD-silent BY
CONSTRUCTION (crystal vs itself = 0), exactly like ccdc_backbone/pucker_realized.

PROTON-REALISM ROBUST: the signal is the HEAVY-ATOM ring-ring dihedral, so it does not depend on the
CCDC's unreliable XRD hydrogen positions.  No atom correspondence needed (sorted-pairwise match of the
dihedral SETS) -> robust to build-vs-CIF atom-order differences.
"""
import os as _os

import numpy as np

_BIARYL_MIN, _BIARYL_MAX = 1.44, 1.53   # inter-ring single bond (aromatic in-ring is ~1.39)
_AROM_MIN, _AROM_MAX = 1.24, 1.44       # aromatic/sp2 in-ring bond (C-C ~1.39, C-N ~1.34, C=N ~1.29)
_T_CRYST = 12.0                          # crystal biaryl twisted MORE than this = genuinely twisted
_OVER_TOL = 8.0                          # build flatter than crystal by MORE than this (deg) = over-planarised
                                         #   -> below this, movement is within crystal-packing/thermal spread ("not bad")


def _dihedral(p1, p2, p3, p4):
    b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
    n1 = np.cross(b1, b2); n2 = np.cross(b2, b3)
    b2n = b2 / (np.linalg.norm(b2) + 1e-12)
    m1 = np.cross(n1, b2n)
    d = abs(np.degrees(np.arctan2(float(np.dot(m1, n2)), float(np.dot(n1, n2)))))
    return 180.0 - d if d > 90.0 else d


def biaryl_dihedrals(atoms):
    """Heavy-atom inter-ring (biaryl) dihedrals (deg, 0=coplanar).  A biaryl bond = a C-C 1.44-1.53 A
    whose BOTH carbons are aromatic (>=2 aromatic in-ring neighbours) -- excludes methyl/alkyl-aromatic
    single bonds (the alkyl C has no aromatic neighbours) and FUSED rings (a fusion bond is <1.44 A)."""
    if not atoms or len(atoms) < 4:
        return []
    P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
    S = [a[0] for a in atoms]
    n = len(atoms)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    arom = [set(np.where((D[i] >= _AROM_MIN) & (D[i] <= _AROM_MAX))[0].tolist()) for i in range(n)]
    out = []
    for a in range(n):
        if S[a] != 'C':
            continue
        for b in range(a + 1, n):
            if S[b] != 'C' or not (_BIARYL_MIN <= D[a, b] <= _BIARYL_MAX):
                continue
            ra = sorted(arom[a] - {b}); rb = sorted(arom[b] - {a})
            if len(ra) < 2 or len(rb) < 2:
                continue
            out.append(_dihedral(P[ra[0]], P[a], P[b], P[rb[0]]))
    return out


def ccdc_biaryl_coverage(cryst, build_frames):
    """Does the build's BEST frame reproduce the crystal's biaryl twists (no over-planarisation)?
    cryst / build_frames: (sym,x,y,z) list / list of such lists.  Sorted-pairwise match of the dihedral
    sets (largest-first).  A crystal biaryl twisted > _T_CRYST that the build flattens by > _OVER_TOL is
    over-planarised.  None when the crystal has no biaryl (silent).  Realized=True on a crystal-vs-itself
    -> XRD-silent by construction."""
    cd = sorted(biaryl_dihedrals(cryst), reverse=True)
    if not cd:
        return {"ccdc_biaryl_realized": None, "n_crystal_biaryls": 0,
                "biaryl_overplanar_max": None, "n_biaryl_overplanar": None}
    best_over, best_n = None, None
    for frame in build_frames:
        bd = sorted(biaryl_dihedrals(frame), reverse=True)
        # BIDIRECTIONAL (user 2026-07-15 "positive AND negative extrema"): a build biaryl that differs
        # from the crystal by > _OVER_TOL in EITHER direction is wrong -- over-PLANARISED (crystal
        # twisted, build flat: the original biaryl defect) OR over-TWISTED (crystal flat, build twisted).
        # Gated on max(cd,bd) > _T_CRYST so near-coplanar thermal noise on both sides is ignored.
        overs = [abs(cd[i] - bd[i]) for i in range(min(len(cd), len(bd)))
                 if max(cd[i], bd[i]) > _T_CRYST and abs(cd[i] - bd[i]) > _OVER_TOL]
        mo = max(overs) if overs else 0.0
        if best_over is None or mo < best_over:       # best-of over the manifold (least distorted vs crystal)
            best_over, best_n = mo, len(overs)
    return {"ccdc_biaryl_realized": bool(best_n == 0),          # True = build reproduces the crystal twist
            "n_crystal_biaryls": len(cd),
            "biaryl_overplanar_max": round(best_over, 1) if best_over is not None else None,
            "n_biaryl_overplanar": best_n}


# ===========================================================================
# CCDC-anchored sp2 PYRAMIDALIZATION (2026-07-15) — the "experiment" instrument for hybridisation.
# A build can pyramidalise an sp2 centre that the crystal keeps planar (an imine C of N~CH-C~ in one crystal: build
# Walsh 19 deg, crystal ~2 deg).  Reference-free VSEPR alone CANNOT catch this: clean crystals hold
# GENUINELY pyramidalised sp2 up to ~31 deg (strained / anti-Bredt / fused), so a universal ceiling
# that stays 0/CCDC-silent (>31) misses the moderate 19-deg defect (statistically normal for its
# coarse context).  The crystal is the only ground truth for whether THIS molecule's sp2 is planar
# -> compare the build's Walsh to the crystal's, PER universal topological ENVIRONMENT (centre +
# heavy-neighbour elements; user 2026-07-15 "take the environment of the atom into account ... if there
# are crystals in which it is just the same, everything is fine").  XRD-silent BY CONSTRUCTION (crystal vs
# itself -> 0), universal (no atom/element list).  Reuses the calibrated find_pyramidalization
# detection (H-as-sigma + bond-order sp2), so it sees every sp2 C-H too.
# ===========================================================================
_PYR_OVER_TOL = 8.0     # build Walsh exceeds the same-environment crystal Walsh by > this (deg) = over-pyramidalised
_PYR_MIN_BUILD = 8.0    # only judge build centres that are actually pyramidalised (Walsh > this)


def _coarse_env(sig):
    """'C|Cc,Nc|h1' -> 'C|C,N' : drop bond-class letters + H-suffix so the environment match is ROBUST
    to build-vs-crystal bond-length noise (a UFF 1.42 'c' vs an XRD 1.30 'd' must still match)."""
    head = str(sig).split("|h")[0]
    if "|" not in head:
        return head
    centre, nbrs = head.split("|", 1)
    toks = sorted(t.rstrip("cds") for t in nbrs.split(",")) if nbrs else []
    return centre + "|" + ",".join(toks)


def _sp2_walsh_by_env(atoms):
    """{coarse_env: sorted-desc [walsh...]} over every expected-sp2 centre (find_pyramidalization)."""
    try:
        from delfin.weddell.detectors import find_pyramidalization as _P
    except Exception:
        return {}
    buckets = {}
    for c in _P.analyze_pyramidalization(atoms).get("sp2_centers", []):
        buckets.setdefault(_coarse_env(c.get("env_sig", "")), []).append(c.get("walsh_angle_deg", 0.0))
    for k in buckets:
        buckets[k].sort(reverse=True)
    return buckets


def ccdc_pyramidalization_coverage(cryst, build_frames):
    """Does the build's BEST frame keep every sp2 centre as planar as the crystal does?  Per universal
    coarse environment, sorted-pairwise match the build vs crystal Walsh angles (same-environment
    preferred, crystal-global as fallback); a build centre pyramidalised > _PYR_OVER_TOL beyond the
    rank-matched crystal centre is over-pyramidalised.  None when the crystal has no sp2 (silent).
    Realized=True on a crystal-vs-itself -> XRD-silent by construction."""
    cb = _sp2_walsh_by_env(cryst)
    cglobal = sorted((w for v in cb.values() for w in v), reverse=True)
    if not cglobal:
        return {"ccdc_pyramid_realized": None, "n_crystal_sp2": 0,
                "pyramid_over_max": None, "n_pyramid_over": None}
    best_over, best_n = None, None
    n_frames_over = 0          # PER-FRAME (not best-of): how many frames over-distort an sp2 vs crystal
    worst_frame_over = 0.0     # the single worst build-vs-crystal Walsh excess across ALL frames
    for frame in build_frames:
        bb = _sp2_walsh_by_env(frame)
        overs = []
        # BIDIRECTIONAL (user 2026-07-15: "metrics must always measure in BOTH directions"):
        # flag both build MORE pyramidal than the crystal (over-pyramidalised, the imine C above) AND build
        # FLATTER than a genuinely-pyramidal crystal sp2 (over-planarised a strained centre) — the two
        # opposite hybridisation errors.  Over the UNION of environments so a centre the build dropped
        # (or invented) is still compared.  XRD-silent by construction (crystal vs itself -> 0 deltas).
        for sig in set(bb) | set(cb):
            bw = bb.get(sig, [])
            cw = cb.get(sig)
            if not cw:                                   # env absent in crystal -> global crystal reference
                cw = cglobal
            m = max(len(bw), len(cw))
            for i in range(m):
                bv = bw[i] if i < len(bw) else (bw[-1] if bw else 0.0)
                cv = cw[i] if i < len(cw) else (cw[-1] if cw else 0.0)
                # only when at least one side is non-trivially pyramidal (ignore near-planar XRD noise)
                if max(bv, cv) > _PYR_MIN_BUILD and abs(bv - cv) > _PYR_OVER_TOL:
                    overs.append(abs(bv - cv))
        mo = max(overs) if overs else 0.0
        if overs:
            n_frames_over += 1                           # this frame has >=1 over-distorted sp2
        worst_frame_over = max(worst_frame_over, mo)     # PER-FRAME worst (user "frame 0 must go into the eye")
        if best_over is None or mo < best_over:          # best-of over the manifold (least distorted vs crystal)
            best_over, best_n = mo, len(overs)
    # best-of ccdc_pyramid_realized = MANIFOLD COMPLETENESS (does ANY frame reproduce the crystal's
    # planarity).  n_frames_pyramid_over / pyramid_over_worst = PER-FRAME QUALITY (how many frames, and
    # the worst, carry the defect) -> so the loop SEES a frame-0 defect the best-of hides, and can VERIFY
    # a construction fix that planarises the sp2 (best-of stays True either way).
    return {"ccdc_pyramid_realized": bool(best_n == 0),
            "n_crystal_sp2": len(cglobal),
            "pyramid_over_max": round(best_over, 1) if best_over is not None else None,
            "n_pyramid_over": best_n,
            "n_frames_pyramid_over": n_frames_over,
            "pyramid_over_worst": round(worst_frame_over, 1),
            "n_build_frames": len(build_frames)}


_METALS = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Tc",
           "Ru", "Rh", "Pd", "Ag", "Cd", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
           "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
           "Al", "Ga", "In", "Sn", "Pb", "Bi", "Mg", "Ca", "Sr", "Ba", "Li", "Na", "K"}


def backbone_stereo(atoms):
    """Mirror-invariant, conformer-independent cis/trans descriptors for coordination-created
    1,2-backbone C-stereocentres (e.g. the cyclohexane-diamine salen backbone of a Jacobsen-type crystal).
    For each pair of ADJACENT sp3 carbons that each bear a metal-coordinating donor, return the RELATIVE
    chirality sign(ha*hb): +1 = like (R,R/S,S) = TRANS, -1 = unlike (meso R,S) = CIS.  Correspondence-
    free (a local geometric triple product per centre); mirror-invariant (a reflection flips BOTH ha and
    hb, so the product is unchanged -- exactly the cis/trans invariant).  Returns list of +-1 ints."""
    if not atoms or len(atoms) < 6:
        return []
    P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
    S = [a[0] for a in atoms]
    n = len(atoms)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    mi = [i for i in range(n) if S[i] in _METALS]
    if not mi:
        return []
    donors = [i for i in range(n) if S[i] in ("N", "O")
              and any(0.5 < D[i, m] < 2.6 for m in mi)]

    def _stereo_c(dn):
        for c in range(n):
            if S[c] != "C" or not (1.30 < D[dn, c] < 1.60):
                continue
            heavy = [k for k in range(n) if k != c and S[k] != "H" and 0.5 < D[c, k] < 1.80]
            if len(heavy) >= 3 and all(D[c, k] > 1.42 for k in heavy):   # sp3: no aromatic/double bond
                return c
        return None

    sc = {dn: _stereo_c(dn) for dn in donors}
    dl = [dn for dn in donors if sc[dn] is not None]
    out = []
    for i in range(len(dl)):
        for j in range(i + 1, len(dl)):
            da, db = dl[i], dl[j]
            ca, cb = sc[da], sc[db]
            if ca == cb or not (1.30 < D[ca, cb] < 1.70):        # the two centres must be adjacent (C-C)
                continue
            ra = next((k for k in range(n) if k not in (cb, da) and S[k] == "C" and 1.30 < D[ca, k] < 1.70), None)
            rb = next((k for k in range(n) if k not in (ca, db) and S[k] == "C" and 1.30 < D[cb, k] < 1.70), None)
            if ra is None or rb is None:
                continue
            ha = float(np.dot(P[da] - P[ca], np.cross(P[cb] - P[ca], P[ra] - P[ca])))
            hb = float(np.dot(P[db] - P[cb], np.cross(P[ca] - P[cb], P[rb] - P[cb])))
            if abs(ha) < 1e-6 or abs(hb) < 1e-6:
                continue
            out.append(1 if ha * hb > 0 else -1)
    return out


def ccdc_backbone_stereo_coverage(cryst, build_frames):
    """Does the build MANIFOLD realise the CRYSTAL's backbone C-stereo configuration (cis/trans)?
    Multiset match (no atom correspondence).  A crystal descriptor the build never produces = the
    crystal's stereocentre is MISSING (e.g. a Jacobsen-type salen: crystal trans, build only cis).  None when there is
    no coordination-created 1,2-backbone stereocentre.  Crystal-vs-itself -> realized=True (XRD-silent)."""
    cd = backbone_stereo(cryst)
    if not cd:
        return {"ccdc_backbone_stereo_realized": None, "n_backbone_stereocentres": 0,
                "backbone_stereo_missing": None}
    from collections import Counter
    need = Counter(cd)
    built = Counter()
    for frame in build_frames:
        built.update(backbone_stereo(frame))
    missing = sum(max(0, need[k] - built.get(k, 0)) for k in need)
    return {"ccdc_backbone_stereo_realized": bool(missing == 0),
            "n_backbone_stereocentres": len(cd),
            "backbone_stereo_missing": missing}


_DONOR_ELEMS = {"N", "O", "S", "P", "C", "F", "Cl", "Br", "I", "Se", "As", "Sb", "Te"}


def metal_arrangement(atoms):
    """Per-metal TRANS-PATTERN signature: the multiset of donor pairs TRANS at the metal (angle > 150
    deg), each labelled by the sorted donor ELEMENTS.  This is the cis/trans/fac/mer ARRANGEMENT that the
    coarse donor-SET fingerprint misses (two reference crystals: same donor set, different arrangement -> the coord
    fp says realized=true while the crystal isomer is MISSING).  Correspondence-free (element + geometry).
    Returns a sorted list of per-metal signatures (each a sorted tuple of element-pair tuples)."""
    if not atoms or len(atoms) < 3:
        return []
    P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
    S = [a[0] for a in atoms]
    n = len(atoms)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    mi = [i for i in range(n) if S[i] in _METALS]
    sigs = []
    for m in mi:
        don = [i for i in range(n) if i != m and 0.5 < D[m, i] < 2.75 and S[i] in _DONOR_ELEMS]
        pairs = []
        for x in range(len(don)):
            for y in range(x + 1, len(don)):
                i, j = don[x], don[y]
                v1 = P[i] - P[m]; v2 = P[j] - P[m]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                if nn < 1e-6:
                    continue
                ang = np.degrees(np.arccos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / nn))))
                if ang > 150.0:
                    pairs.append(tuple(sorted((S[i], S[j]))))
        sigs.append(tuple(sorted(pairs)))
    return sorted(sigs)


def ccdc_arrangement_coverage(cryst, build_frames):
    """Does the build MANIFOLD realise the CRYSTAL's exact donor ARRANGEMENT (trans-pattern)?  Best-of
    over frames; per-metal multiset match.  None when the crystal has no trans pair (low CN -> nothing to
    distinguish).  Crystal-vs-itself -> realized=True (XRD-silent)."""
    cd = metal_arrangement(cryst)
    if not cd or all(len(x) == 0 for x in cd):
        return {"ccdc_arrangement_realized": None, "n_crystal_trans_pairs": 0}
    from collections import Counter
    need = Counter(cd)                                   # per-metal signatures the crystal needs
    for frame in build_frames:
        have = Counter(metal_arrangement(frame))
        if all(have.get(k, 0) >= v for k, v in need.items()):
            return {"ccdc_arrangement_realized": True,
                    "n_crystal_trans_pairs": sum(len(x) for x in cd)}
    return {"ccdc_arrangement_realized": False,
            "n_crystal_trans_pairs": sum(len(x) for x in cd)}


def sp2_donor_metal_oop(atoms):
    """UNIVERSAL, reference-free coordination-geometry check: an sp2 (aromatic/conjugated) donor
    coordinates through its IN-PLANE lone pair, so the metal must lie IN the donor's pi-plane.  A build
    that puts the metal OUT of that plane is physically wrong (a Ru crystal: build Ru 0.4-0.9 A oop vs crystal
    <=0.21 A; the eye_score was 0.0 -- blind).  This COMPLEMENTS the sp3 lone-pair axes (O-H / ether /
    amine coordinate bent through a tetrahedral lone pair).  A donor is sp2 iff it has >=2 aromatic/sp2
    in-ring neighbours.  Returns [(donor_idx, metal_oop_A)] -- the metal's distance from the sp2 donor's
    local ring plane.  Fundamental (lone-pair geometry), works on ALL systems, no CCDC needed."""
    if not atoms or len(atoms) < 4:
        return []
    P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
    S = [a[0] for a in atoms]
    n = len(atoms)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    mi = [i for i in range(n) if S[i] in _METALS]
    out = []
    for m in mi:
        for dn in range(n):
            if dn == m or S[dn] not in ("N", "O") or not (0.5 < D[m, dn] < 2.75):
                continue
            ring = [k for k in range(n) if k not in (m, dn) and S[k] != "H"
                    and _AROM_MIN <= D[dn, k] <= _AROM_MAX]        # aromatic/sp2 in-ring neighbours
            if len(ring) < 2:                                      # not sp2 (sp3 donor -> handled elsewhere)
                continue
            a, b = ring[0], ring[1]
            ux, uy, uz = P[a] - P[dn]; vx, vy, vz = P[b] - P[dn]
            nx = uy * vz - uz * vy; ny = uz * vx - ux * vz; nz = ux * vy - uy * vx
            nl = (nx * nx + ny * ny + nz * nz) ** 0.5
            if nl < 1e-6:
                continue
            oop = abs(float((P[m] - P[dn]) @ np.array([nx, ny, nz])) / nl)
            out.append((dn, round(oop, 2)))
    return out


def sp2_donor_planarity(build_frames, oop_cut=0.40):
    """UNIVERSAL summary over the manifold (best frame = smallest max sp2-donor metal-oop).  oop_cut
    calibrated so real crystals are silent (that Ru crystal max 0.21 A).

    AGGREGATION HOLE (measured 2026-07-29): this is BEST-OF only.  On the DELIVERED frame the share of
    systems past 0.40 A is 60.3 %, best-of reports 24.2 % -- the aggregation hides 2541 systems, 36.1
    percentage points.  `DELFIN_EYE_SP2_DONOR_V2=1` ADDS (never replaces) the delivered-frame and the
    worst-frame numbers plus the four measurement fixes (elevation ANGLE instead of Angstrom, SVD-fitted
    ring normal instead of two neighbours, no N/O element lock, element-dependent band).  Default OFF ->
    byte-identical, and even ON the four legacy keys keep their exact old values."""
    best = None
    for frame in build_frames:
        ov = sp2_donor_metal_oop(frame)
        worst = max((o[1] for o in ov), default=0.0)
        nbad = sum(1 for o in ov if o[1] > oop_cut)
        if best is None or worst < best["max_sp2_metal_oop"]:
            best = {"max_sp2_metal_oop": round(worst, 2), "n_sp2_donor_out_of_plane": nbad}
    out = best or {"max_sp2_metal_oop": 0.0, "n_sp2_donor_out_of_plane": 0}
    if _os.environ.get("DELFIN_EYE_SP2_DONOR_V2", "0") == "1":
        out.update(_sp2_donor_planarity_v2(build_frames))
    return out


def _sp2_donor_planarity_v2(build_frames):
    """The ADDITIVE half of the sp2-donor axis (env DELFIN_EYE_SP2_DONOR_V2).  Four fixes, each a
    separate defect of the legacy path:

      (a) DELIVERED / WORST frame, not only best-of -- best-of is what hid 36.1 points of the signal.
      (b) NO element lock.  The legacy path only looks at N and O, so an aromatic S (thiophene,
          thiazole), a P (phosphinine, phosphole) and every carbene / aryl carbon donor are structurally
          invisible.  Here every element is admitted.
      (c) ANGLE, not Angstrom.  The Angstrom metric scales with the M-D bond, so the SAME tilt reads
          0.30 A on a 2.0 A Ni-N and 0.42 A on a 2.8 A Ba-O -- the legacy 0.40 A cut is therefore a
          hidden gate on the metal's radius.
      (d) SVD-fitted normal over the WHOLE ring instead of the cross product of exactly two neighbours
          (which a 0.05 A ring pucker rotates), plus a flatness precondition on the ring itself.

    The band is ELEMENT-DEPENDENT because the crystal says the allowed elevation is chemistry, not a
    constant (measured on 20000 clean reference crystals: N p90 10.8 deg, P p90 57.6 deg, and a thioether S
    stands 65-70 deg off its own plane by nature).  A single element-blind cut would report a large part
    of the CSD as broken.  Silent (all-None) if the shared geometry module is unavailable."""
    try:
        from delfin.weddell.detectors import find_angle_realism as _AR
    except Exception:
        return {"sp2_oop_deg_f0": None, "sp2_oop_deg_worst": None, "sp2_oop_deg_best": None,
                "n_sp2_oop_deg_over_f0": None, "n_sp2_oop_deg_over_worst": None,
                "sp2_oop_deg_worst_where": None}
    per, cnt, where = [], [], []
    for frame in build_frames:
        try:
            ev = _AR.pi_donor_metal_elevation(frame)
        except Exception:
            ev = []
        exc = [(e["elev_deg"] - _AR._cut(_AR._ELEV_CUT, e["elem"]), e) for e in ev]
        per.append(round(max((x for x, _ in exc), default=0.0), 2))
        cnt.append(sum(1 for x, _ in exc if x > 0))
        w = max(exc, key=lambda t: t[0], default=None)
        where.append(None if w is None else
                     f"{w[1]['elem']}{w[1]['idx']}-{w[1]['metal']} {w[1]['elev_deg']}deg")
    if not per:
        per, cnt, where = [0.0], [0], [None]
    return {"sp2_oop_deg_f0": per[0], "sp2_oop_deg_worst": max(per), "sp2_oop_deg_best": min(per),
            "n_sp2_oop_deg_over_f0": cnt[0], "n_sp2_oop_deg_over_worst": max(cnt),
            "sp2_oop_deg_worst_where": where[int(np.argmax(per))]}


def metal_helicity_signs(atoms):
    """Λ/Δ helicity SIGN (+1=Delta, -1=Lambda) per tris(bidentate) octahedral metal, via the triple
    product of the three donor-donor axes (DELFIN's _observed_chirality algorithm).  The sign convention
    is arbitrary but CONSISTENT within one parse -> use it for the convention-free completeness question
    'does the build MANIFOLD contain BOTH helicities?'.  Returns a list of +-1 (one per applicable metal),
    [] when no metal is tris(bidentate)."""
    if not atoms or len(atoms) < 7:
        return []
    P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
    S = [a[0] for a in atoms]
    n = len(atoms)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    mi = [i for i in range(n) if S[i] in _METALS]
    out = []
    for m in mi:
        don = [i for i in range(n) if i != m and 0.5 < D[m, i] < 2.75 and S[i] in _DONOR_ELEMS]
        if len(don) != 6:
            continue
        # group the 6 donors into chelate pairs: two donors of the SAME ligand joined by a short heavy
        # backbone path (cis at the metal, ~90 deg, and linked by <=3 covalent bonds).  Approximate the
        # ligand grouping geometrically: a chelate pair = two cis donors whose closest through-bond
        # connection is short.  Here: pair each donor with its nearest cis co-donor.
        used = set(); chel = []
        for a in don:
            if a in used:
                continue
            best = None; bd = 1e9
            for b in don:
                if b == a or b in used:
                    continue
                v1 = P[a] - P[m]; v2 = P[b] - P[m]
                nn = np.linalg.norm(v1) * np.linalg.norm(v2)
                ang = np.degrees(np.arccos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / nn)))) if nn > 1e-6 else 180
                if ang < 120 and D[a, b] < bd:      # cis + spatially closest = same chelate
                    bd = D[a, b]; best = b
            if best is not None:
                used.add(a); used.add(best); chel.append((a, best))
        if len(chel) != 3:
            continue
        axes = []
        for (d1, d2) in chel:
            ax = P[d2] - P[d1]
            nrm = np.linalg.norm(ax)
            if nrm < 1e-6:
                break
            axes.append(ax / nrm)
        if len(axes) != 3:
            continue
        triple = float(np.dot(axes[0], np.cross(axes[1], axes[2])))
        if abs(triple) < 0.15:                       # too planar to be chiral -> skip
            continue
        out.append(1 if triple > 0 else -1)
    return out


def ccdc_helicity_coverage(cryst, build_frames):
    """Does the build MANIFOLD realise the metal Λ/Δ helicity?  A tris(bidentate) Oh metal has Λ/Δ
    isomerism; with an achiral SMILES the manifold must contain BOTH.  Convention-free (both-signs check
    within the build).  Anchored: only applicable when the CRYSTAL is tris(bidentate) (proves the
    isomerism exists).  None otherwise -> silent."""
    if not metal_helicity_signs(cryst):
        return {"ccdc_helicity_realized": None, "helicity_both_built": None}
    signs = set()
    for f in build_frames:
        signs.update(metal_helicity_signs(f))
    both = (1 in signs and -1 in signs)
    return {"ccdc_helicity_realized": both, "helicity_both_built": both,
            "n_helicity_signs_built": len(signs)}


if __name__ == "__main__":
    import sys
    def _read(path):
        ls = open(path).read().splitlines(); nat = int(ls[0].split()[0])
        return [(p[0], float(p[1]), float(p[2]), float(p[3]))
                for ln in ls[2:2 + nat] if len(p := ln.split()) >= 4]
    build, cryst = _read(sys.argv[1]), _read(sys.argv[2])
    print("build biaryl dihedrals:", sorted((round(x, 1) for x in biaryl_dihedrals(build)), reverse=True))
    print("cryst biaryl dihedrals:", sorted((round(x, 1) for x in biaryl_dihedrals(cryst)), reverse=True))
    print("biaryl coverage:", ccdc_biaryl_coverage(cryst, [build]))
    print("build backbone-stereo (+1=trans,-1=cis):", backbone_stereo(build))
    print("cryst backbone-stereo (+1=trans,-1=cis):", backbone_stereo(cryst))
    print("backbone-stereo coverage:", ccdc_backbone_stereo_coverage(cryst, [build]))
    print("build arrangement:", metal_arrangement(build))
    print("cryst arrangement:", metal_arrangement(cryst))
    print("arrangement coverage:", ccdc_arrangement_coverage(cryst, [build]))
    print("build helicity signs:", metal_helicity_signs(build))
    print("cryst helicity signs:", metal_helicity_signs(cryst))
    print("helicity coverage:", ccdc_helicity_coverage(cryst, [build]))
    print("build sp2-donor metal-oop:", sp2_donor_planarity([build]))
    print("cryst sp2-donor metal-oop:", sp2_donor_planarity([cryst]))
    print("build sp2 walsh-by-env:", {k: [round(x, 1) for x in v[:3]] for k, v in _sp2_walsh_by_env(build).items()})
    print("cryst sp2 walsh-by-env:", {k: [round(x, 1) for x in v[:3]] for k, v in _sp2_walsh_by_env(cryst).items()})
    print("pyramid coverage (build vs cryst):", ccdc_pyramidalization_coverage(cryst, [build]))
    print("pyramid coverage (cryst vs cryst = must be realized/None):", ccdc_pyramidalization_coverage(cryst, [cryst]))
