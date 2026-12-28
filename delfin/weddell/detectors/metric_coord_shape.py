#!/usr/bin/env python3
"""metric_coord_shape.py — Phase 0.3 literature metrics for coordination geometry.

Continuous Shape Measure (CShM, Pinsky/Avnir 1998; Alvarez 2005) + τ4/τ4' (Houser
2007) + τ5 (Addison 1984).  CShM(structure, ideal) in [0,100] = how far the donor
polyhedron is from an ideal shape (0 = perfect).  For each metal we take the
distance-based donor set, and for the relevant CN compute CShM against every
reference polyhedron of that CN; the minimum identifies the shape, its value the
distortion.  τ4/τ5 are closed-form CN4/CN5 descriptors.

Deterministic (brute-force vertex permutations + Kabsch optimal rotation; CN<=7).
Used both as a battery metric (flag distortion beyond the COD band — TWO-SIDED for
symmetry: too-distorted AND suspiciously-perfect) and for shape classification.
"""
from __future__ import annotations
import itertools, math, os, sys
import numpy as np
import delfin.manta._bond_decollapse as bd    # NATIVE import, no hard-coded path (caller puts delfin on path)

from delfin.manta import _elements as _EL   # noqa: E402  ONE M-D criterion (16.08.2026)
from delfin.crystaltables import table as _crystal_table   # noqa: E402  the SS-4 angle slot
# 1.65 was a COMPENSATION for the missing metal radius in bd._COV -- the hapto helper below
# works it out itself (`bd._ideal_bond(Ir,C)=1.66` instead of 2.17).  With real radii the
# factor drops to 1.30.  Default OFF -> unchanged 1.65.
# IMPORT TIME: the switch must be present in the process environment BEFORE the import (that is
# how the loop sets it); a later os.environ assignment has no effect and would look like reach 0.
MD_FACTOR = _EL.md_factor(1.65, "coord_shape")

# --- THE SS-4 SEESAW REFERENCE: WHAT IT IS BUILT FROM ---------------------------------------
# The reference shipped before this change was four nearly linear pairs folded together: its two
# largest L-M-L angles measured 168.6 and 160.4 deg, i.e. TWO nearly linear pairs -- a folded
# square, not a seesaw.  Measured consequence: a square-planar d8 centre folded along one
# diagonal (both trans angles 170 deg) fits that reference better (CShM 0.249) than SP-4 (0.76),
# so a detector expecting SP-4 for d8 fires on real Pd and Pt crystals.
# A seesaw (C2v) has ONE nearly linear axial pair and a clearly bent equatorial pair: SF4 has
# 173.1 and 101.6 deg (Tolles and Gwinn, J. Chem. Phys. 1962, 36, 1119, DOI 10.1063/1.1732702),
# and the continuous-shape-measure reference for four-coordinate transition metals is the
# cis-divacant octahedron, 180 and 90 deg (Cirera, Alemany, Alvarez, Chem. Eur. J. 2004, 10, 190,
# DOI 10.1002/chem.200305074).
# WEDDELL2_SS4_COD=1 (default OFF) builds the reference from those two angles.  OFF returns the
# array this module has always shipped, bit for bit.  IMPORT TIME: the switch must be in the
# process environment BEFORE the import (as for MD_FACTOR above); a later os.environ assignment
# has no effect on _REFS and would look like reach 0.
SS4_SWITCH = "WEDDELL2_SS4_COD"

#: The SS-4 reference angles (axial, equatorial) in degrees: an embedded crystal-table constant,
#: so a licence holder replaces it with a file and ``delfin crystal-tables status`` lists it.
#: Measured from the four-coordinate metal and main-group centres of the COD dev crystals by
#: ``python -m delfin.crystaltables.generators.ss4_angles`` (see scratch/PR.md for n and the
#: fallback rule: fewer than 200 centres in the window -> the cis-divacant octahedron, 180/90).
SS4_ANGLES = _crystal_table(
    "metric_coord_shape.SS4_ANGLES", default=(180.0, 90.0), source="literature",
    generator={"cod": "python -m delfin.crystaltables.generators.ss4_angles", "csd": None},
    what="SS-4 seesaw reference angles (axial, equatorial) in deg; COD median over four-coordinate "
         "centres with a>=160 and 80<=b<=135, cis-divacant octahedron when fewer than 200 centres "
         "qualify (metric_coord_shape)")


def ss4_cod_on(environ=None):
    """Is the seesaw reference switch on?  Read at import for ``_REFS``; a test may ask both."""
    env = os.environ if environ is None else environ
    return env.get(SS4_SWITCH, "0") == "1"


def _ss4_reference(axial_deg, equatorial_deg):
    """The SS-4 seesaw reference as four unit vectors from TWO angles (C2v).

    ``axial_deg`` is the angle of the axial pair, ``equatorial_deg`` that of the equatorial pair,
    and the two pairs lie in PERPENDICULAR planes (the C2v seesaw: the axial pair in the xz plane,
    the equatorial pair in the yz plane).  ``(180, 90)`` is the cis-divacant octahedron; SF4 is
    ``(173.1, 101.6)``.
    """
    a = math.radians(float(axial_deg))
    e = math.radians(float(equatorial_deg))
    return _norm_rows(np.array(
        [[math.sin(a / 2), 0.0, math.cos(a / 2)],     # axial +
         [-math.sin(a / 2), 0.0, math.cos(a / 2)],    # axial -
         [0.0, math.sin(e / 2), -math.cos(e / 2)],    # equatorial +
         [0.0, -math.sin(e / 2), -math.cos(e / 2)]],  # equatorial -
        float))


def _norm_rows(V):
    return V / np.linalg.norm(V, axis=1, keepdims=True)


def _ref_polyhedra(ss4_cod=None):
    """Unit-vector reference polyhedra per coordination number.

    ``ss4_cod`` asks for the seesaw reference built from :data:`SS4_ANGLES` (two angles,
    perpendicular planes) instead of the array this module always shipped; ``None`` reads the
    environment through :func:`ss4_cod_on`.  OFF (the default) returns every entry as before, the
    SS-4 one included, bit for bit.
    """
    if ss4_cod is None:
        ss4_cod = ss4_cod_on()
    R = {}
    # CN4
    t = 1 / math.sqrt(3)
    R[("CN4", "T-4 tetrahedron")] = np.array(
        [[t, t, t], [t, -t, -t], [-t, t, -t], [-t, -t, t]])
    R[("CN4", "SP-4 square planar")] = np.array(
        [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
    # CN5
    R[("CN5", "TBP-5 trigonal bipyramid")] = np.array(
        [[0, 0, 1], [0, 0, -1], [1, 0, 0],
         [-0.5, math.sqrt(3) / 2, 0], [-0.5, -math.sqrt(3) / 2, 0]])
    R[("CN5", "SPY-5 square pyramid")] = _norm_rows(np.array(
        [[0, 0, 1], [1, 1, 0.2], [1, -1, 0.2], [-1, 1, 0.2], [-1, -1, 0.2]], float))
    # CN6
    R[("CN6", "OC-6 octahedron")] = np.array(
        [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    R[("CN6", "TPR-6 trigonal prism")] = _norm_rows(np.array(
        [[1, 0, 0.7], [-0.5, math.sqrt(3) / 2, 0.7], [-0.5, -math.sqrt(3) / 2, 0.7],
         [1, 0, -0.7], [-0.5, math.sqrt(3) / 2, -0.7], [-0.5, -math.sqrt(3) / 2, -0.7]]))
    # CN7 — pentagonal bipyramid (dominant 7-coordinate shape for high-CN d/f metals):
    # 2 axial + 5 equatorial at 72 deg.  Closes the CN7 shape blindspot (cshm distortion;
    # no COD band yet -> diagnostic-only, so it cannot false-positive on ground truth).
    R[("CN7", "PBPY-7 pentagonal bipyramid")] = _norm_rows(np.array(
        [[0, 0, 1], [0, 0, -1]] +
        [[math.cos(2 * math.pi * k / 5), math.sin(2 * math.pi * k / 5), 0] for k in range(5)],
        float))
    # --- VSEPR completeness (user 2026-07-05: "MANTA must build all VSEPR shapes per CN" -> the eye must
    # KNOW all VSEPR per CN to classify/rank them).  Ideal unit-vertex polyhedra; no COD band yet
    # (diagnostic-only, cannot false-positive on ground truth). -----------------------------------
    _s3 = math.sqrt(3) / 2
    # CN2
    R[("CN2", "L-2 linear")] = np.array([[0, 0, 1], [0, 0, -1]], float)
    R[("CN2", "A-2 bent")] = _norm_rows(np.array([[0, math.sin(math.radians(52.5)),
                                                   math.cos(math.radians(52.5))],
                                                  [0, math.sin(math.radians(52.5)),
                                                   -math.cos(math.radians(52.5))]]))
    # CN3
    R[("CN3", "TP-3 trigonal planar")] = np.array(
        [[1, 0, 0], [-0.5, _s3, 0], [-0.5, -_s3, 0]], float)
    R[("CN3", "TPy-3 trigonal pyramidal")] = _norm_rows(np.array(
        [[math.cos(a) * 0.94, math.sin(a) * 0.94, -0.33] for a in
         (0, 2 * math.pi / 3, 4 * math.pi / 3)]))
    R[("CN3", "TS-3 T-shaped")] = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0]], float)
    # CN4 see-saw (SF4-type: 2 axial bent + 2 equatorial).  OFF (the default) keeps the array this
    # module always shipped -- its two largest L-M-L angles are 168.6 and 160.4 deg, TWO nearly
    # linear pairs, a folded square; see the note above SS4_SWITCH for what it costs.  ON builds a
    # true seesaw from SS4_ANGLES (one nearly linear axial pair, one clearly bent equatorial pair).
    if ss4_cod:
        R[("CN4", "SS-4 seesaw")] = _ss4_reference(*SS4_ANGLES)
    else:
        R[("CN4", "SS-4 seesaw")] = _norm_rows(np.array(
            [[0, 0.17, 0.985], [0, 0.17, -0.985], [1, 0, 0.1], [-1, 0, 0.1]], float))
    # CN7 capped variants
    R[("CN7", "CTPR-7 capped trigonal prism")] = _norm_rows(np.array(
        [[1, 0, 0.7], [-0.5, _s3, 0.7], [-0.5, -_s3, 0.7],
         [1, 0, -0.7], [-0.5, _s3, -0.7], [-0.5, -_s3, -0.7], [-1, 0, 0]], float))
    R[("CN7", "COC-7 capped octahedron")] = _norm_rows(np.array(
        [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1], [0.7, 0.7, 0.7]], float))
    # CN8
    R[("CN8", "CU-8 cube")] = _norm_rows(np.array(
        [[x, y, z] for x in (1, -1) for y in (1, -1) for z in (1, -1)], float))
    R[("CN8", "SAPR-8 square antiprism")] = _norm_rows(np.array(
        [[math.cos(k * math.pi / 2), math.sin(k * math.pi / 2), 0.6] for k in range(4)] +
        [[math.cos(k * math.pi / 2 + math.pi / 4), math.sin(k * math.pi / 2 + math.pi / 4), -0.6]
         for k in range(4)], float))
    R[("CN8", "HBPY-8 hexagonal bipyramid")] = _norm_rows(np.array(
        [[0, 0, 1], [0, 0, -1]] +
        [[math.cos(k * math.pi / 3), math.sin(k * math.pi / 3), 0] for k in range(6)], float))
    # CN9 tricapped trigonal prism (TPR + 3 equatorial caps)
    R[("CN9", "TCTPR-9 tricapped trig prism")] = _norm_rows(np.array(
        [[1, 0, 0.8], [-0.5, _s3, 0.8], [-0.5, -_s3, 0.8],
         [1, 0, -0.8], [-0.5, _s3, -0.8], [-0.5, -_s3, -0.8],
         [-1, 0, 0], [0.5, _s3, 0], [0.5, -_s3, 0]], float))
    return {k: _norm_rows(v) for k, v in R.items()}


_REFS = _ref_polyhedra()


def _kabsch_residual(Q, Pr):
    """Min Σ|Q - sR·Pr|² / Σ|Q|² over rotation R and scale s, for fixed pairing."""
    H = Pr.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    Rot = (Vt.T @ D @ U.T)
    Pr_rot = Pr @ Rot.T
    num = float(np.sum(S) * d) if False else None  # not used
    # optimal scale s = <Q,Pr_rot>/<Pr_rot,Pr_rot>
    denom = float(np.sum(Pr_rot * Pr_rot))
    s = float(np.sum(Q * Pr_rot)) / denom if denom > 1e-12 else 0.0
    resid = float(np.sum((Q - s * Pr_rot) ** 2))
    return resid


def cshm(donor_vecs, ref):
    """Continuous Shape Measure (0..100) of donor_vecs vs reference polyhedron."""
    Q = donor_vecs - donor_vecs.mean(axis=0)
    scale = math.sqrt(np.sum(Q * Q))
    if scale < 1e-9:
        return 100.0
    Q = Q / scale
    Pr0 = ref - ref.mean(axis=0)
    Pr0 = Pr0 / math.sqrt(np.sum(Pr0 * Pr0))
    n = len(Q)
    best = 1e9
    for perm in itertools.permutations(range(n)):
        resid = _kabsch_residual(Q, Pr0[list(perm)])
        if resid < best:
            best = resid
    return round(100.0 * best, 3)


def tau5(angles_sorted):
    a, b = angles_sorted[0], angles_sorted[1]   # two largest L-M-L
    return round((a - b) / 60.0, 3)


def tau4(angles_sorted):
    a, b = angles_sorted[0], angles_sorted[1]
    return round((360.0 - (a + b)) / 141.0, 3)


_CONE_MIN = 35.0   # a candidate within this angle of a CLOSER accepted donor is shadowed by it
                   # (a chelate-backbone C sits ~26 deg behind its N/O donor) -> not a real donor


def _hapto_donors(syms, P, m, eta_cut=2.9, cc_max=1.75, min_ring=3,
                  uniform_tol=0.75, centroid_cut=2.6):
    """eta-HAPTO detection (piano-stool): a set of >=min_ring CARBONS in the eta window that are
    mutually C-C bonded (a conjugated ring face, Cp/Cp*/arene) counts as ONE centroid donor -- the
    standard hapto convention -- so the metal is NOT read as CN0 (one eta-Ir crystal case was 0/93 frames;
    bd._ideal_bond(Ir,C)=1.66 makes a relative cut too tight, hapto M-C is 2.0-2.7 A, so the window is
    ABSOLUTE).  Returns (rep_indices, claimed_set): one representative C per hapto ring (nearest the
    ring-centroid direction) + all ring-C indices to EXCLUDE from the sigma pass so they are not
    double-counted / mis-read as a distorted high-CN polyhedron.  Specificity guards so a chelate
    backbone / agostic C never false-triggers (preserving the 0/250-FP CN-gate): >=3 MUTUALLY-BONDED
    C, their M-C distances UNIFORM (max-min < uniform_tol -- a real eta-face is equidistant, a
    backbone C is a lone outlier), and the ring CENTROID close to M (< centroid_cut, a bound face).
    Same rule for build + crystal -> FP-safe on clean hapto crystals."""
    Pm = P[m]
    near = [j for j in range(len(syms)) if syms[j] == "C" and j != m
            and float(np.linalg.norm(P[j] - Pm)) < eta_cut]
    if len(near) < min_ring:
        return [], set()
    adj = {j: [] for j in near}
    for a_i in range(len(near)):
        for b_i in range(a_i + 1, len(near)):
            if float(np.linalg.norm(P[near[a_i]] - P[near[b_i]])) < cc_max:
                adj[near[a_i]].append(near[b_i]); adj[near[b_i]].append(near[a_i])
    seen, reps, claimed = set(), [], set()
    for start in near:
        if start in seen:
            continue
        comp, stack = [], [start]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u); comp.append(u)
            stack.extend(v for v in adj[u] if v not in seen)
        if len(comp) < min_ring:
            continue
        dists = [float(np.linalg.norm(P[c] - Pm)) for c in comp]
        if max(dists) - min(dists) > uniform_tol:          # a lone backbone-C outlier -> not a face
            continue
        cen = np.mean([P[c] for c in comp], axis=0)
        vcen = cen - Pm; ncen = float(np.linalg.norm(vcen))
        if ncen > centroid_cut:                            # centroid too far -> not a bound eta-face
            continue
        # FACE-ON guard: a real eta-face points its ring PLANE at the metal (ring normal ~PARALLEL to
        # the M->centroid axis, angle ~0-15 deg); an edge-on / tilted aromatic sigma-ligand (bipy,
        # phen, a chelate arene) has its normal ~PERPENDICULAR (angle ~90 deg) -> reject.  This is the
        # discriminator that keeps true metallocenes/piano-stools while excluding sigma-aromatics.
        if ncen > 1e-6 and len(comp) >= 3:
            X = np.array([P[c] for c in comp]) - cen
            try:
                normal = np.linalg.svd(X)[2][2]
                face_ang = np.degrees(np.arccos(
                    abs(np.clip(float(np.dot(normal, vcen / ncen)), -1.0, 1.0))))
            except Exception:
                face_ang = 0.0
            if face_ang > 30.0:
                continue
        if ncen < 1e-6:
            reps.append(comp[0])
        else:
            vcen /= ncen
            rep = max(comp, key=lambda c: float(np.dot(
                (P[c] - Pm) / (np.linalg.norm(P[c] - Pm) + 1e-12), vcen)))
            reps.append(rep)
        claimed.update(comp)
    return reps, claimed


def _donors(syms, P, m):
    # eta-hapto ring(s) -> one centroid donor each; their ring-C are excluded from the sigma pass.
    hapto_reps, hapto_claimed = _hapto_donors(syms, P, m)
    cand = [j for j in range(len(syms))
            if j != m and syms[j] != "H" and not bd._is_metal(syms[j]) and j not in hapto_claimed
            and np.linalg.norm(P[j] - P[m]) < MD_FACTOR * bd._ideal_bond(syms[m], syms[j])]
    # Angular de-shadowing: the distance cut alone pulls in second-sphere backbone atoms (Ni/Cu
    # square-planar mis-read as CN6 by grabbing chelate-ring C at 2.7 A -> CShM 34 garbage).  Keep,
    # per direction, only the CLOSEST atom: drop any candidate lying within _CONE_MIN of an already
    # accepted (closer) donor.  A real cis-donor pair is >=60 deg apart, so genuine CN is preserved.
    cand.sort(key=lambda j: np.linalg.norm(P[j] - P[m]))
    accepted = []
    for j in cand:
        vj = P[j] - P[m]; nj = float(np.linalg.norm(vj))
        if nj < 1e-6:
            continue
        # a CARBON is only a donor via a real (short) organometallic M-C bond (~1.0x ideal); a
        # C sitting axially at 1.3x+ ideal is a chelate-backbone carbon, not a donor (a NiS4 crystal
        # + 2 axial C at 2.71 A = 1.35x -> mis-read as CN6).  Weak sigma-donors (C/Si) beyond
        # 1.25x ideal are excluded; N/O/S/P/halide donors keep the full 1.65x ionic window.
        if syms[j] in ("C", "Si") and nj > 1.25 * bd._ideal_bond(syms[m], syms[j]):
            continue
        vj = vj / nj
        shadowed = False
        for a in accepted:
            va = P[a] - P[m]; va = va / (np.linalg.norm(va) + 1e-12)
            if np.degrees(np.arccos(np.clip(float(np.dot(vj, va)), -1.0, 1.0))) < _CONE_MIN:
                shadowed = True
                break
        if not shadowed:
            accepted.append(j)
    return accepted + hapto_reps


import json   # os is imported at the top of the module (SS4_SWITCH is read at import time)
from delfin.weddell import _config as _wcfg
# Calibration table (CShM p1/p99 band per shape, measured on the COD metal-complex set; the
# paper's judge read the same values): DELFIN_CSHM_BANDS names the file explicitly, else
# "_cshm_bands.json" is looked up in the calibration folders (shipped: calibration/), then the
# development name "cshm_calib_result.json"; without any of them no band check runs.
_CSHM_BAND_ARTIFACT = (os.environ.get("DELFIN_CSHM_BANDS")
                       or _wcfg.calibration_file("_cshm_bands.json")
                       or _wcfg.calibration_file("cshm_calib_result.json"))


def _load_cshm_bands(path):
    if not path:
        return {}
    try:
        d = json.load(open(path))
    except Exception:
        return {}
    # key "CN6:OC-6 octahedron" -> (p1, p99); index by shape name.  The provenance keys
    # ("source", "generator") of a stamped table are strings and are skipped.
    out = {}
    for k, v in d.items():
        if not isinstance(v, dict):
            continue
        shape = k.split(":", 1)[1] if ":" in k else k
        out[shape] = (v["p1"], v["p99"])
    return out


_CSHM_BANDS = _load_cshm_bands(_CSHM_BAND_ARTIFACT)


def coord_shape_violations(syms, P):
    """Battery metric (loaded artifact): flag a metal whose best-fit-shape CShM
    exceeds the COD p99 for that shape (= distorted beyond the real-crystal band).
    Graded metric; the too-perfect side (CShM<p1) is a Phase-2 builder / Phase-4
    discriminator concern, not a clean-structure defect, so not flagged here."""
    out = []
    for rec in coord_shape(syms, P):
        if "cshm" not in rec:
            continue
        band = _CSHM_BANDS.get(rec.get("shape", ""))
        if band and rec["cshm"] > band[1]:
            out.append({"metal": rec["metal"], "shape": rec["shape"],
                        "cshm": rec["cshm"], "p99": band[1]})
    return out


def coord_shape(syms, P):
    """Per metal: CN, best-fit shape + CShM, and τ4/τ5 for CN4/5.  Returns list."""
    out = []
    for m in range(len(syms)):
        if not bd._is_metal(syms[m]):
            continue
        don = _donors(syms, P, m)
        cn = len(don)
        # VSEPR-complete: classify every CN for which we hold a reference polyhedron
        # (CN2-9, extended _ref_polyhedra).  The COD distortion band (coord_shape_violations)
        # still only fires on CN4-7 shapes that have a band, so FP calibration is unchanged;
        # CN2/3/8/9 get a diagnostic shape name only (no band -> never a violation).
        if cn < 2 or cn > 9:
            continue
        V = np.array([P[j] - P[m] for j in don], float)
        Vn = _norm_rows(V)
        rec = {"metal": m, "CN": cn}
        cand = {k[1]: cshm(Vn, ref) for k, ref in _REFS.items() if k[0] == f"CN{cn}"}
        if cand:
            shape = min(cand, key=cand.get)
            rec["shape"] = shape
            rec["cshm"] = cand[shape]
            rec["cshm_all"] = cand
        if cn in (4, 5):
            ang = sorted((math.degrees(math.acos(np.clip(np.dot(Vn[i], Vn[j]), -1, 1)))
                          for i in range(cn) for j in range(i + 1, cn)), reverse=True)
            rec["tau"] = (tau5(ang) if cn == 5 else tau4(ang))
        out.append(rec)
    return out


if __name__ == "__main__":
    # self-test: perfect polyhedra -> CShM ~0; distorted -> >0
    for (cnlabel, shape), ref in _REFS.items():
        s = cshm(ref.copy(), ref)
        print(f"{cnlabel} {shape:<28} self-CShM={s:.4f} (expect ~0)")
    oct_ref = _REFS[("CN6", "OC-6 octahedron")]
    dist = oct_ref.copy(); dist[0] = _norm_rows((oct_ref[0] + 0.4 * oct_ref[2])[None])[0]
    print(f"\ndistorted octahedron -> OC-6 CShM={cshm(dist, oct_ref):.3f} (expect >0)")
    print(f"octahedron vs TPR-6 prism CShM={cshm(oct_ref, _REFS[('CN6','TPR-6 trigonal prism')]):.3f} (expect large)")
