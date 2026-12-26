#!/usr/bin/env python3
"""WEDDELL -- the canonical eye-measurement entry point (the judge's CLI and driver).

Every measurement goes through THIS module -> one consistent record schema, so per-system /
per-class / per-commit results are always comparable and a construction loop built on it is
reproducible.  No ad-hoc measurement scripts.

Subcommands:
  measure   <xyz> [CRYSTAL]             -> one record (JSON) for a built structure
  full      <xyz> [REFID|SMILES]        -> AGGREGATED verdict: the WHOLE calibrated
                                           detector battery on ONE structure (geometric
                                           axis) FUSED with the group-theoretic isomer-
                                           completeness axis over the whole manifold
  manifold  <xyz> [REFID|SMILES]        -> the 3-level omni-verdict (space / manifold / frames)
  coverage  <xyz> [REFID|SMILES] [CRYSTAL] -> GROUP-THEORETIC axis alone: MolBar-distinct
                                           isomers BUILT vs Polya THEORETICAL + the GAP
                                           ('are all isomers there?')
  inspect   <xyz> [REFID|SMILES] [CRYSTAL] -> human-readable localized anomaly report
  check     <xyz> <REFID|SMILES>        -> the SMILES-vs-built local-geometry check alone
  ww        <xyz> [REFID|SMILES]        -> the non-covalent-interaction verdict as JSON
  validate  <package_dir> [TAG] [--json FILE] -> crystal-anchored verdict rows over a package of
                                           <ID>_<TAG>.xyz manifolds with <ID>_CCDC.xyz references
  diagnose  <REFID> [--flags F1,F2] [--out DIR] -> build OFF/ON/CCDC + measure + classify
                                           (real|metric); needs WEDDELL_BUILD_SCRIPT
  scoreboard <package_dir>              -> per-class defect rate over a build package (TSV+JSON);
                                           needs WEDDELL_BUILD_SCRIPT
  space     <pool_dir> [--n N]          -> per-class weakness map over a pool of builds;
                                           needs WEDDELL_BUILD_SCRIPT
  ancestry  <REFID> [CRYSTAL]           -> ALL-ARCHIVES TRUTH SCAN: which of the historical build
                                           archives under WEDDELL_POOLS_DIR build the CRYSTAL
                                           TOPOLOGY (MolBar), ranked -- the truth is in ALL of
                                           them, not in one favourite archive

A REFID is resolved to its SMILES through the configured pool file and to its crystal through
the configured crystal folder (see delfin/weddell/_config.py: WEDDELL_SMILES_POOL / EYE_SMILES_POOL,
WEDDELL_CRYSTAL_DIR / EYE_CCDC_DIR).  Without them a SMILES can always be passed literally.

`measure` = the core reference-free realism SCORE (whole_system_realism) + the SMILES-exact
layer.  `full` runs the SAME core PLUS the ~31 further CALIBRATED anomaly detectors of the
battery (full_verdict.run_full) so the eye SEES EVERY kind of anomaly it can localize (hapto
ring integrity, chelate planarity, coordination-angle distortion, macrocycle break, X-H
integrity, oxo-anion geometry, SMILES topology / M-D-bond loss, hapticity drift, ...).  The
core `measure` score is unchanged -- `full` only ADDS detectors on top.  See delfin/weddell/README.md.

Record schema (stable):
  {refcode, tag, n_atoms, n_frames, eye_score, n_overlaps, worst_anomaly,
   n_hard_anomalies, vs_ccdc:{donor_missing, worst_MD_delta, ring_angle_delta, symm_rmsd},
   verdict}   # verdict in {clean, real-defect, metric-fp, no-ccdc}
"""
import os, sys, json, glob, re, subprocess

from delfin.weddell import quality_gate as _QG  # enforces on load: quality = whole battery, RMSD is tiebreaker-only,
_QG.assert_gate_intact()     # can NEVER outrank topology. Raises if the gate ever regresses to RMSD.
from delfin.weddell import manifold_gate as _MG  # enforces on load: the eye ALWAYS judges the WHOLE MANIFOLD across all
_MG.assert_manifold_intact() # THREE axes (coverage + group-theoretic + quality), never frame0 alone.
from delfin.weddell import _config
# DETECTORS resolves relative to THIS file (delfin/weddell/detectors sits next to eye.py), so a checkout's
# eye.py always addresses ITS OWN detector scripts (used for subprocess script paths).
DETECTORS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "detectors")
# Optional data locations -- all configured through delfin/weddell/_config.py (environment variables):
#   _config.smiles_pool()   <id>|<SMILES> pool file   (WEDDELL_SMILES_POOL / EYE_SMILES_POOL)
#   _config.crystal_dir()   reference crystals        (WEDDELL_CRYSTAL_DIR / EYE_CCDC_DIR)
#   _config.pools_dir()     historical build archives (WEDDELL_POOLS_DIR) for `ancestry`
# EYEBUILD: an external build harness used by diagnose/scoreboard/space.  It must provide a
# `--build-one <id> <smiles> <flags> <dst>` CLI and a `_classify_smiles(smiles)` function.
# Unset -> those commands report {"status": "unavailable"} instead of running.
EYEBUILD = os.environ.get("WEDDELL_BUILD_SCRIPT") or None
import math                                           # noqa: E402
import numpy as np                                    # noqa: E402
import warnings; warnings.filterwarnings("ignore")    # noqa: E402
import delfin.manta._bond_decollapse as bd                  # noqa: E402  (license-clean _is_metal)


def _read_frame0(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0]); s = []; P = []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0]); P.append([float(x) for x in t[1:4]])
    return s, np.array(P)


def _metal_cns(syms, P):
    """Coordination-number multiset (one entry per metal) via the CALIBRATED donor model
    metric_coord_shape._donors (tight C-window so backbone-C is NOT a donor + angular de-shadowing).
    The CN-gate compares build vs crystal with THIS same function => FP-safe (a clean crystal is its
    own reference; measured 0/250 FP on confirmed-PERFECT builds).  Closes the coordination blindspot:
    bd._geometric_bonds skips metals (metal CN=0 in the neighbor graph) so the graph-key and realism
    never see M-L bonds; a wrong-CN build (one Re crystal: Re built 3-coord vs the 6-coord fac-Re(CO)3
    crystal, realism 0.0) would otherwise pass as topology-correct.  Returns () if no metal, None on error."""
    try:
        from delfin.weddell.detectors import metric_coord_shape as _MCS
        Pn = np.asarray(P, float)
        ms = [i for i in range(len(syms)) if bd._is_metal(syms[i])]
        return tuple(sorted(len(_MCS._donors(list(syms), Pn, m)) for m in ms))
    except Exception:
        return None


def _cns_ok(cryst_cns, syms, P):
    """CN-gate predicate: the frame's metal-CN multiset must match cryst_cns.

    It used to tolerate a total |dCN| <= 1, on the honest grounds that a gas-phase M-L length shift
    can flip ONE weak contact across the distance cutoff.  But that tolerance is exactly the width of
    the defect the gate exists to catch: a DECOORDINATED frame, missing one donor.  Both guards then
    look away at the same frame -- the graph key skips the metal (coordination-blind) and the CN gate
    forgives the one missing bond.  One reference crystal: build CN [4] vs crystal CN [5], poly "SS-4 seesaw" vs
    "SPY-5 square pyramid" (a seesaw IS a square pyramid minus a ligand), and it counted as
    topology-correct -- which means it counted toward `valid` in the capability floor.

    Exact by default.  EYE_CN_TOL reproduces the old reading for A/B measurement only.  If a stretched
    gas-phase bond genuinely falls outside the cutoff, the fix belongs in _metal_cns (adaptive cutoff /
    donor identity from the SMILES), never in a tolerance that also swallows a missing ligand."""
    if cryst_cns is None:
        return True
    fc = _metal_cns(syms, P)
    if fc is None or len(fc) != len(cryst_cns):
        return fc == cryst_cns
    return sum(abs(a - b) for a, b in zip(fc, cryst_cns)) <= int(os.environ.get("EYE_CN_TOL", "0"))


def _read_all_frames(path):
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
        fr.append((s, np.array(P))); i += 2 + n
    return fr


def _hard_clash_matrix(syms):
    """Per-pair clash threshold (0.62 * ideal covalent bond length) for the heavy atoms of `syms`,
    computed ONCE (constant across a manifold's frames).  Returns (heavy_index, S) where S[i,j] is the
    distance below which heavy pair (i,j) is a hard clash.  Uses the detector's memoised _ideal."""
    import numpy as np
    from delfin.weddell.detectors import whole_system_anomaly as W
    idx = [i for i, s in enumerate(syms) if s != 'H']
    m = len(idx)
    S = np.zeros((m, m))
    for a in range(m):
        for b in range(a + 1, m):
            try:
                ideal = W._ideal(syms[idx[a]], syms[idx[b]])
            except Exception:
                ideal = 1.5
            S[a, b] = S[b, a] = 0.62 * ideal
    return idx, S


def _scan_all_frames(xyz, realism_alarm=3.0, realism_sample=48):
    """Scan EVERY frame (user 2026-07-06: never frame 0 alone).  Two CHEAP per-frame signals over ALL
    frames, so 1000+-frame manifolds stay fast:
      (1) metal-CN vs the manifold's OWN modal CN  -> a DONOR that DECOORDINATED in a minority of
          frames (one phosphine complex: 76/1465 frames throw the P donor 3.6-9.9 A off the metal; a lost donor only
          nudges realism to ~0.55, UNDER the 3.0 alarm, so realism alone misses it -> the CN-drop is
          the honest signal).  Reference-free: modal CN = expected coordination.
      (2) hard heavy-atom clashes (pair < 0.62*ideal bond)  -> a torn / exploded / self-overlapping
          frame (hapto misfire, ring collapse).
    Full realism (expensive CShM) is computed only on a bounded SAMPLE (frame 0/last + all flagged
    frames + evenly-spaced fill) to report the worst frame without scoring thousands."""
    import numpy as np
    from collections import Counter
    frames = _read_all_frames(xyz)
    n = len(frames)
    if n == 0:
        return {"n_frames": 0, "scanned": 0}
    idx, S = _hard_clash_matrix(frames[0][0])
    cns, clashes = [], []
    for s, P in frames:
        mc = _metal_cns(s, P)
        cns.append(sum(mc) if mc is not None else None)
        Ph = np.asarray(P, float)[idx]
        D = np.sqrt(((Ph[:, None, :] - Ph[None, :, :]) ** 2).sum(-1))
        clashes.append(int((np.triu(((D < S) & (D > 1e-6)), 1)).sum()))
    valid = [c for c in cns if c is not None]
    mode_cn = Counter(valid).most_common(1)[0][0] if valid else None
    decoord = [i for i, c in enumerate(cns)
               if c is not None and mode_cn is not None and c < mode_cn]
    clash_fr = [i for i, cl in enumerate(clashes) if cl > 0]
    from delfin.weddell.detectors import whole_system_anomaly as W
    step = max(1, n // max(1, realism_sample))
    sample = sorted(set([0, n - 1] + decoord[:20] + clash_fr[:20] + list(range(0, n, step))))
    reals = {}
    for i in sample:
        try:
            reals[i] = W.whole_system_realism(frames[i][0], frames[i][1])["realism_score"]
        except Exception:
            reals[i] = None
    rv = [(i, r) for i, r in reals.items() if r is not None]
    wi, wr = max(rv, key=lambda t: t[1]) if rv else (0, None)
    high = [i for i, r in reals.items() if r is not None and r >= realism_alarm]
    return {
        "n_frames": n, "scanned": n, "modal_metal_CN": mode_cn,
        "metal_CN_distribution": dict(Counter(valid)),
        "n_decoord_frames": len(decoord), "decoord_frac": round(len(decoord) / n, 3),
        "decoord_examples": decoord[:8],
        "n_clash_frames": len(clash_fr), "clash_examples": clash_fr[:8],
        "n_high_realism_sampled": len(high), "realism_sampled": len(sample),
        "worst_frame": {"index": wi, "realism": round(wr, 3) if wr is not None else None,
                        "metal_CN": cns[wi], "clashes": clashes[wi]},
    }


def _coord_isomer_fp(syms, P):
    """Canonical coordination-ISOMER fingerprint (geometry-based, reference-free): the metal's
    donor-type multiset + the multiset of donor-element pairs that sit TRANS (~180 deg opposite).
    Distinguishes cis/trans/fac/mer by WHICH donor elements are mutually trans — e.g. in one bis(O-donor)
    complex O-cis has no ('O','O') trans pair, O-trans (the crystal) does.  Returns None if no metal / <2
    donors (mono-isomer)."""
    metals = [i for i in range(len(syms)) if bd._is_metal(syms[i])]
    if not metals:
        return None
    # primary metal = the one with most donors within coordination distance
    def _don(m):
        return [i for i in range(len(syms)) if i != m and syms[i] != "H"
                and not bd._is_metal(syms[i]) and float(np.linalg.norm(P[i] - P[m])) < 2.9]
    m = max(metals, key=lambda mm: len(_don(mm)))
    don = _don(m)
    if len(don) < 2:
        return None
    u = {i: (P[i] - P[m]) / (np.linalg.norm(P[i] - P[m]) or 1.0) for i in don}
    trans = []
    for ai in range(len(don)):
        for bi in range(ai + 1, len(don)):
            a, b = don[ai], don[bi]
            ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u[a], u[b]))))))
            if ang > 150:
                trans.append(tuple(sorted((syms[a], syms[b]))))
    return (tuple(sorted(syms[i] for i in don)), tuple(sorted(trans)))


def coverage(manifold_xyz, rid_or_smi=None, ccdc=None):
    """GROUP-THEORETIC completeness axis — 'are all isomers there?'.  Reports, for a
    manifold: (a) how many DISTINCT coordination isomers were BUILT (deduped by MolBar
    barcode, a configuration-sensitive / conformer-invariant identifier; fallback to
    the geometry fingerprint), (b) the THEORETICAL isomer count from Polya / Cauchy-
    Frobenius (_polya_theory) for the CN + donor multiset + chelate constraint derived
    from the SMILES, and (c) the GAP = expected - built.  Also keeps the geometry-based
    coordination-isomer fingerprints and (if a CCDC reference is given) whether the
    crystal's isomer is present at all (surfaces the 'one Polya, one isomer' collapse:
    one bis(O-donor) complex: 623 frames all O-cis, crystal O-trans -> crystal isomer MISSING).

    `rid_or_smi` may be a SMILES, or a reference id from the configured SMILES pool (whose
    SMILES + crystal path are auto-resolved).  A single-frame input (crystal) is ONE isomer and
    is never flagged incomplete."""
    # a malformed embedded override stops the reading here (slot + file)
    from delfin.crystaltables import check_overrides
    check_overrides()
    # resolve SMILES + crystal from the token (SMILES-literal / reference id / stray xyz path)
    smi = None
    if rid_or_smi:
        if os.path.exists(rid_or_smi) and rid_or_smi.endswith(".xyz"):
            ccdc = rid_or_smi                      # tolerate old-style coverage(m, ccdc)
        elif any(c in rid_or_smi for c in "=#()[]"):
            smi = rid_or_smi
        else:
            smi = _smiles(rid_or_smi)
            if ccdc is None:
                ccdc = _ccdc_path(rid_or_smi)
    fr = _read_all_frames(manifold_xyz)
    built = {}
    for s, P in fr:
        fp = _coord_isomer_fp(s, P)
        if fp is not None:
            built[fp] = built.get(fp, 0) + 1
    out = {"n_frames": len(fr), "n_distinct_coord_isomers": len(built),
           "built_isomers": [{"donors": list(k[0]), "trans_pairs": [list(t) for t in k[1]], "n_frames": v}
                             for k, v in sorted(built.items(), key=lambda x: -x[1])]}
    # ---- GROUP-THEORETIC block: MolBar-distinct built vs Polya theoretical -------
    try:
        from delfin.weddell.detectors import find_isomer_completeness as IC
        gt = IC.completeness(list(fr), smi)
        out["group_theoretic"] = gt
        # mislabeled-duplicate cross-check: the crude coordination-fingerprint calls N
        # "distinct" isomers but MolBar collapses them to fewer configurations -> some
        # geometry-fingerprint "isomers" are actually the SAME configuration.
        if gt.get("dedup_method") == "molbar" and gt.get("n_built_distinct") is not None \
                and len(built) > gt["n_built_distinct"]:
            out["fingerprint_over_split"] = len(built) - gt["n_built_distinct"]
    except Exception as _e:
        out["group_theoretic"] = {"error": f"{type(_e).__name__}: {_e}"}
    if ccdc and os.path.exists(ccdc):
        cs, cP = _read_frame0(ccdc)
        cfp = _coord_isomer_fp(cs, cP)
        out["ccdc_isomer"] = None if cfp is None else {"donors": list(cfp[0]),
                                                       "trans_pairs": [list(t) for t in cfp[1]]}
        out["ccdc_isomer_present"] = (cfp in built) if cfp is not None else None
        if cfp is not None and cfp not in built:
            # what trans-pattern the crystal has that NO built frame reproduces
            built_trans = set(t for k in built for t in k[1])
            miss = [list(t) for t in cfp[1] if t not in built_trans]
            out["verdict"] = "CCDC-ISOMER-MISSING"
            out["missing_trans_arrangement"] = miss or "different-donor-arrangement"
        elif cfp is not None:
            out["verdict"] = "ccdc-isomer-present"
    return out


def check_geometry(xyz, rid_or_smi):
    """FUNDAMENTAL SMILES-vs-built check: derive the ideal local geometry per atom from the SMILES
    (RDKit hybridisation SP->180 / SP2->120 / SP3->109.5, aromatic ring -> planar) and flag any
    built atom that deviates.  ONE universal mechanism for linear ligands (MeCN/SCN/CO/allene),
    aromatic-planarity, sp2-pyramidalisation.  For a DELFIN build the xyz heavy-atom order matches
    the RDKit order (identity mapping)."""
    from delfin.weddell.detectors import smiles_geometry_check as SG
    smi = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
    if not smi:
        return {"error": "no SMILES for " + rid_or_smi}
    s, P = _read_frame0(xyz)
    # DUAL-REFERENCE (SMILES ∧ CCDC): when the refcode has a crystal, pass it so the sp2/sp3 strict
    # check can DEFER to the crystal (CCDC wins) — this is what fires on the RDKit-mislabelled
    # ligand C of one reference crystal.  Falls back to SMILES-only when no crystal (constructing new space).
    csyms = cP = None
    if not any(c in rid_or_smi for c in "=#()[]"):
        _cc = _ccdc_path(rid_or_smi)
        if _cc:
            try:
                csyms, cP = _read_frame0(_cc)
            except Exception:
                csyms = cP = None
    a = SG.check_vs_smiles_ccdc(s, P, smi, csyms, cP)
    if a is None:
        return {"error": "SMILES parse / atom-count mismatch", "smiles": smi}
    return {"n_smiles_anomalies": len(a),
            "worst": (f"{a[0]['type']}:{a[0]['where']} {a[0]['detail']}" if a else None),
            "anomalies": a}


def inspect(xyz, rid_or_smi=None, ccdc=None):
    """OUTPUT all anomalies for a structure, localized — 'make it visible': let a human SEE exactly
    what is wrong and WHERE.  Lists every geometric + SMILES-exact anomaly with atom labels, then
    the 0-based xyz atom indices to select/highlight in a 3D viewer.  Optionally writes a companion
    <xyz>.anomalies.txt so the report travels with the structure."""
    from delfin.weddell.detectors import whole_system_anomaly as W
    s, P = _read_frame0(xyz)
    r = W.whole_system_realism(s, P, top=80)
    out = [f"# WEDDELL inspect: {os.path.basename(xyz)}",
           f"eye_score = {round(r['realism_score'], 2)}   ({len(s)} atoms, {_n_frames(xyz)} frames)"]
    bad = set()

    def _idx(where):
        return [int(n) for _, n in re.findall(r"([A-Z][a-z]?)(\d+)", where or "")]

    geo = r["worst_anomalies"]
    out.append(f"\n== GEOMETRIC anomalies (reference-free): {len(geo)} ==")
    for a in geo:
        out.append(f"  [{a['type']:14}] {a.get('where',''):16} {a.get('detail','')}")
        bad.update(_idx(a.get("where")))
    if rid_or_smi:
        sg = check_geometry(xyz, rid_or_smi)
        sa = sg.get("anomalies") or []
        out.append(f"\n== SMILES-EXACT anomalies: {len(sa)} ==")
        for a in sa:
            out.append(f"  [{a['type']:14}] {a.get('where',''):16} {a.get('detail','')}")
            bad.update(_idx(a.get("where")))
        # BOND-GRAPH INTEGRITY (ligand-scoped, worst frame): for every SMILES bond, is it realised or
        # TORN?  This is the ROOT — a torn C-CH3 / C-H (flying methyl / flying H) makes the carbon's
        # geometry wrong as a SYMPTOM, so the torn bond is ranked (severity) ABOVE the angle noise.
        smi_bg = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
        if smi_bg:
            try:
                sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "tools"))
                from delfin.weddell.tools import eye_integrity as _EI
                tb = _EI.torn_ligand_bonds(_read_all_frames(xyz), smi_bg)
                if tb is not None:
                    out.append(f"\n== BOND-GRAPH INTEGRITY (ligand, worst frame): {tb['worst_n_torn']} "
                               f"torn/collapsed bond(s) in {tb['n_frames_torn']}/{tb['n_frames_scored']} frames ==")
                    for b in tb["worst_bonds"]:
                        out.append(f"  [{b['kind']:10}] {b['bond']:18} sev {b['severity']:.1f}  "
                                   f"d={b['d']}A (ideal {b['ideal']}A)")
                        bad.update(_idx(b.get("bond")))
            except Exception as _e:
                out.append(f"\n== BOND-GRAPH INTEGRITY: (unavailable: {_e}) ==")
        # WW / NON-COVALENT INTERACTIONS (2026-07-16): dual-derived (SMILES ∧ CCDC) intramolecular
        # H-bonds / pi-stacking / conjugation.  Derive which donors/acceptors/pi-systems EXIST from the
        # SMILES AND which contacts the CRYSTAL actually forms (CCDC ground truth); a crystal contact the
        # build fails to realise in EVERY frame = a real conformer defect (in one amide crystal an
        # N-H...O=C pins the geometry, and the reference-free battery + SMILES-hybridisation layer are
        # BLIND to it).
        # Severity-sorted BIGGEST-FIRST.  Informational section (no gate floor yet).
        if smi_bg:
            try:
                from delfin.weddell.detectors import find_noncovalent_ww as _WW
                _cc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                _csyms = _cP = None
                if _cc:
                    _csyms, _cP = _read_frame0(_cc)
                _ww = _WW.run(smi_bg, _read_all_frames(xyz), _csyms, _cP)
                if "error" in _ww:
                    out.append(f"\n== WW / NON-COVALENT: (unavailable: {_ww['error']}) ==")
                else:
                    _wa = _ww.get("anomalies") or []
                    _sig = (_ww.get('n_halogen_realized', 0) + _ww.get('n_chalcogen_realized', 0)
                            + _ww.get('n_pnictogen_realized', 0))
                    _sige = (_ww.get('n_halogen_expected', 0) + _ww.get('n_chalcogen_expected', 0)
                             + _ww.get('n_pnictogen_expected', 0))
                    out.append(
                        f"\n== WW / NON-COVALENT INTERACTIONS: {len(_wa)} broken  "
                        f"(H-bond {_ww['n_hbond_realized']}/{_ww['n_hbond_expected']} realised, "
                        f"sigma-hole {_sig}/{_sige} realised, "
                        f"pi-stack {_ww['n_pi_realized']}/{_ww['n_pi_expected']} realised, "
                        f"C-H..pi {_ww.get('n_chpi_realized',0)}/{_ww.get('n_chpi_expected',0)}, "
                        f"cation-pi {_ww.get('n_catpi_realized',0)}/{_ww.get('n_catpi_expected',0)}, "
                        f"conj {_ww['n_conj_broken']} broken, inter-skipped {_ww.get('n_inter_skipped',0)}; "
                        f"{'crystal-anchored' if _ww['have_crystal'] else 'SMILES-only/informational'}) ==")
                    for a in _wa:
                        out.append(f"  [{a['type']:22}] {a.get('where',''):20} sev {a.get('severity',0):.1f}  "
                                   f"{a.get('detail','')}")
                        bad.update(int(x) for x in (a.get("atoms") or []) if x is not None)
            except Exception as _e:
                out.append(f"\n== WW / NON-COVALENT: (unavailable: {_e}) ==")
        # ===== ELECTRONIC GEOMETRY / SPIN / JAHN-TELLER (Axis 8, 2026-07-16) — the d-count blind spot =====
        # A metal's coordination geometry is DICTATED by its d-electron count (group − oxidation state,
        # the oxidation state reconstructed from the SMILES charges — NOT a hardcoded per-metal table),
        # so a d9 Cu(II) / high-spin d4 Mn(III) octahedron is ELONGATED (2 long axial + 4 short
        # equatorial), never regular.  DUAL-NATURED: (recall) fire "too-regular" when the build makes a
        # J-T ion symmetric where the crystal is elongated; (precision) EMIT a whitelist of the
        # electronically-expected-long bonds (J-T axial + trans-influence) that the M-L axis consumes so
        # the two axes never double-report a legitimate long bond as "too-long".  Universal for ANY
        # transition metal in a J-T config; f-block + spin-crossover out of scope.  READ-ONLY, env-gated
        # DELFIN_EYE_ELECTRONIC.  Placed BEFORE the M-L block so its whitelist (_elec_wl) reaches it.
        _elec_wl = None
        if smi_bg and os.environ.get("DELFIN_EYE_ELECTRONIC", "1") == "1":
            try:
                from delfin.weddell.detectors import find_electronic_geometry as _EG
                _ec_syms = _ec_P = None
                _ecc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _ecc:
                    _ec_syms, _ec_P = _read_frame0(_ecc)
                _egi = _EG.inspect_electronic(s, P, smi_bg, _ec_syms, _ec_P)
                _elec_wl = _egi["whitelist"]
                _n_jt = len([m for m in _egi["metals"] if m["jt"] in ("strong", "conditional")])
                out.append(
                    f"\n== ELECTRONIC GEOMETRY (J-T / d-count): {len(_egi['anoms'])} too-regular  "
                    f"({_n_jt} J-T-active center(s), {_egi['n_whitelist']} expected-long bond(s) "
                    f"whitelisted for the M–L axis; "
                    f"{'crystal-anchored' if _egi['source'] == 'crystal' else 'build-only'}) ==")
                for m in _egi["metals"]:
                    out.append(f"  {m['metal']}{m['m']}: ox {m['ox']:+d} d^{m['d_count']} J-T={m['jt']} "
                               f"[{m['confidence']}] elong build={m['elong_build']} crystal={m['elong_crystal']}"
                               f"{('  ** ' + m['note']) if m['note'] else ''}")
                for a in _egi["anoms"]:
                    out.append(f"  [{a['type']:16}] {a.get('where',''):22} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(_idx(a.get("where")))
            except Exception as _e:
                out.append(f"\n== ELECTRONIC GEOMETRY: (unavailable: {_e}) ==")
        # M–L / M=E BOND-LENGTH (2026-07-16): the biggest confirmed blind spot — the eye had NO
        # crystal-calibrated metal-ligand length check.  Per M-L / terminal-M=E bond, the EXPECTED
        # length is the CRYSTAL's own distance for that exact bond (dual ground truth (a); the
        # chemistry prior (b) is the no-crystal fallback).  BIDIRECTIONAL: dative donors built too
        # SHORT at the covalent-radii floor (one Mn complex: Mn-N 2.05 vs 2.52) AND terminal M=E built too
        # LONG (one Tc oxo complex: Tc=O 2.16 vs 1.65).  Biggest-first.  Consumes _elec_wl (electronic whitelist) so
        # a J-T-elongated / trans-influence long bond is not double-reported on the PRIOR path.
        if smi_bg:
            try:
                from delfin.weddell.detectors import find_ml_bond_length as _ML
                _mc_syms = _mc_P = None
                _mcc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _mcc:
                    _mc_syms, _mc_P = _read_frame0(_mcc)
                _mlr = _ML.inspect_ml(s, P, smi_bg, _mc_syms, _mc_P, whitelist=_elec_wl)
                _mla = _mlr["anoms"]
                _n_unc = _mlr.get("n_uncoord", 0)
                out.append(
                    f"\n== M–L / M=E BOND-LENGTH: {len(_mla) - _n_unc} length-off"
                    f"{f' + {_n_unc} donor-not-coordinated' if _n_unc else ''}  "
                    f"({_mlr['n_anchored']}/{_mlr['n_bonds']} bonds anchored to the crystal, "
                    f"{'crystal-anchored' if _mlr['source'] == 'crystal' else 'chemistry-prior'}) ==")
                for a in _mla:
                    out.append(f"  [{a['type']:12}] {a.get('where',''):18} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(_idx(a.get("where")))
            except Exception as _e:
                out.append(f"\n== M–L / M=E BOND-LENGTH: (unavailable: {_e}) ==")
        # ===== HYDRIDE / BOROHYDRIDE (μ-H) DONOR (Axis 11, 2026-07-16) — the H/B twin of the M–L axis =====
        # The residual b-list family the M–L LENGTH axis leaves OPEN: hydride (M–H) + borohydride (M···BH4)
        # donors.  The M–L axis is HEAVY-donor-only and its correspondence is HEAVY-atom (H dropped), and
        # H-realism CEDES hydrides to the metal sphere — so NOTHING checked whether a metal-hydride /
        # borohydride sits at the RIGHT distance (a Zr tetrakis(borohydride) built its 4× B–Zr +0.33..+0.80 Å
        # too long; a Sc borohydride, a Ni-BH2 and a Rh-BPh2H complex were all eye-silent).  Detected
        # STRUCTURALLY (SMILES-gated:
        # an H bonded to a metal AND a B = borohydride; an H whose nearest heavy is the metal = terminal
        # hydride), the borohydride M···B (heavy-heavy, RELIABLE — the bridging H is XRD-soft) / terminal
        # M–H distance vs the CRYSTAL's OWN (dual ground truth; per-(metal,mode) band = no-crystal
        # fallback).  BIDIRECTIONAL (too-long = decoordinated/loose vs too-short).  DE-DUPS M–L / torn /
        # H-realism (hydrides+BH4 are ceded to THIS axis, so never double-fired).  Env-gated
        # DELFIN_EYE_HYDRIDE -> byte-identical off.
        if smi_bg and os.environ.get("DELFIN_EYE_HYDRIDE", "1") == "1":
            try:
                from delfin.weddell.detectors import find_hydride_donor as _HY
                _hyc_syms = _hyc_P = None
                _hycc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _hycc:
                    _hyc_syms, _hyc_P = _read_frame0(_hycc)
                _hyr = _HY.inspect_hydride(s, P, smi_bg, _hyc_syms, _hyc_P)
                _hya = _hyr["anoms"]
                out.append(
                    f"\n== HYDRIDE / BOROHYDRIDE: {len(_hya)} off  "
                    f"({_hyr['n_anchored']}/{_hyr['n_contacts']} contacts anchored to the crystal, "
                    f"{'crystal-anchored' if _hyr['source'] == 'crystal' else 'chemistry-band'}) ==")
                for a in _hya:
                    out.append(f"  [{a['type']:16}] {a.get('where',''):18} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in (a.get("m"), a.get("l")) if x is not None)
            except Exception as _e:
                out.append(f"\n== HYDRIDE / BOROHYDRIDE: (unavailable: {_e}) ==")
        # ===== ORGANIC BOND-LENGTH / BOND-ORDER (Axis 10, 2026-07-16) — the ORGANIC twin of the M–L axis =====
        # No axis checked an ORGANIC (non-metal-non-metal) bond's LENGTH against its SMILES bond ORDER, so
        # a build that made an organic bond the WRONG length for its order slipped through EVERY axis
        # (one crystal: C-C 1.37->1.52 = a C=C/aromatic-length bond stretched to single length; another:
        # 1.49->1.35 = a single compressed toward double).  Per organic bond, build length vs the CRYSTAL's OWN length
        # for that exact bond (dual ground truth, crystal wins; the per-(element-pair,order) clean-CCDC band
        # is the no-crystal fallback).  DE-DUPS the gross-breakage detectors: too_short_bonds (absolute
        # floor) + torn_ligand (torn/collapsed) own the crushed/snapped bond; THIS axis owns the physically-
        # fine-but-wrong-for-its-order length (fires only inside the plausible-bond window).  BIDIRECTIONAL:
        # too-long (order lost) | too-short (order added).  Env-gated DELFIN_EYE_ORG_BOND -> byte-id off.
        if smi_bg and os.environ.get("DELFIN_EYE_ORG_BOND", "1") == "1":
            try:
                from delfin.weddell.detectors import find_organic_bond_length as _OB
                _ob_syms = _ob_P = None
                _obc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _obc:
                    _ob_syms, _ob_P = _read_frame0(_obc)
                _obr = _OB.inspect_organic(s, P, smi_bg, _ob_syms, _ob_P)
                _oba = _obr["anoms"]
                out.append(
                    f"\n== ORGANIC BOND-LENGTH: {len(_oba)} off  "
                    f"({_obr['n_anchored']}/{_obr['n_bonds']} organic bonds anchored to the crystal, "
                    f"{'crystal-anchored' if _obr['source'] == 'crystal' else 'chemistry-prior'}) ==")
                for a in _oba:
                    out.append(f"  [{a['type']:12}] {a.get('where',''):18} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in (a.get("a"), a.get("b")) if x is not None)
            except Exception as _e:
                out.append(f"\n== ORGANIC BOND-LENGTH: (unavailable: {_e}) ==")
        # COORDINATION ARRANGEMENT (2026-07-16): does the build realise the crystal's cis/trans/fac-mer
        # ARRANGEMENT?  Atom-correspondence (build↔crystal, TOPOLOGY-mapped so it is arrangement-
        # independent), per donor-pair donor-M-donor angle build-vs-crystal, biggest-first cis↔trans
        # SWAP (one Cu complex: N-Cu-N 93° cis in the build but 176° trans in the crystal).  The eye's MolBar
        # dedup COLLAPSES cis/trans so it says "complete" here.  Env-gated DELFIN_EYE_ARRANGEMENT.
        if smi_bg and os.environ.get("DELFIN_EYE_ARRANGEMENT", "1") == "1":
            try:
                from delfin.weddell.detectors import find_arrangement as _AR
                _ac_syms = _ac_P = None
                _acc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _acc:
                    _ac_syms, _ac_P = _read_frame0(_acc)
                _arr = _AR.inspect_arrangement(s, P, smi_bg, _ac_syms, _ac_P)
                _ara = _arr["anoms"]
                out.append(
                    f"\n== COORDINATION ARRANGEMENT: {len(_ara)} cis↔trans swap(s)  "
                    f"({_arr['n_pairs']} donor-pairs, "
                    f"{'crystal-anchored' if _arr['have_crystal'] else 'no crystal — informational'}) ==")
                for a in _ara:
                    out.append(f"  [{a['type']:16}] {a.get('where',''):26} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in (a.get("m"), a.get("l1"), a.get("l2")) if x is not None)
            except Exception as _e:
                out.append(f"\n== COORDINATION ARRANGEMENT: (unavailable: {_e}) ==")
        # ===== COORDINATION ANGLE (Axis 9, 2026-07-16) — the angular twin of the M–L LENGTH axis =====
        # The audit's #1 remaining blind spot: a build can hold every M–L bond LENGTH and the arrangement
        # (no cis↔trans SWAP) yet DISTORT the donor-metal-donor coordination ANGLES vs the crystal.  Per
        # donor pair, the build angle vs the CRYSTAL's OWN angle (dual ground truth, no per-polyhedron
        # ideal table — universal for any metal/CN/block, esp. high-CN lanthanides).  Reuses the M–L
        # build↔crystal correspondence + the arrangement GEOMETRIC donor detection; DE-DUPS the clean
        # cis↔trans SWAPS the ARRANGEMENT axis owns (Axis 9 = the CONTINUOUS distortion that is NOT a
        # swap); CONSUMES the ELECTRONIC whitelist (_elec_wl) so a J-T angle is not double-reported.
        # BIDIRECTIONAL (opened/compressed), biggest-first.  Env-gated DELFIN_EYE_COORD_ANGLE -> byte-id off.
        if smi_bg and os.environ.get("DELFIN_EYE_COORD_ANGLE", "1") == "1":
            try:
                from delfin.weddell.detectors import find_coord_angle as _CA
                _cac_syms = _cac_P = None
                _cacc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _cacc:
                    _cac_syms, _cac_P = _read_frame0(_cacc)
                _car = _CA.inspect_coord_angle(s, P, smi_bg, _cac_syms, _cac_P, whitelist=_elec_wl)
                _caa = _car["anoms"]
                _cahard = [a for a in _caa if a.get("hard")]
                out.append(
                    f"\n== COORDINATION ANGLE: {len(_cahard)} hard / {len(_caa)} off  "
                    f"({_car['n_pairs']} donor-pairs, "
                    f"{'crystal-anchored' if _car['source'] == 'crystal' else 'no crystal — informational'}) ==")
                for a in _caa:
                    out.append(f"  [{a['type']:16}] {a.get('where',''):26} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in (a.get("m"), a.get("l1"), a.get("l2")) if x is not None)
            except Exception as _e:
                out.append(f"\n== COORDINATION ANGLE: (unavailable: {_e}) ==")
        # ===== DONOR ANGLE (Axis 12, 2026-07-16) — the angle AT the coordinating donor atom =====
        # The last solid eye-silent b-list entry: Axis 9 is METAL-centered (donor-M-donor) and cannot see
        # the angle AT the donor.  A build that places a donor LINEARLY (M-E-X ≈ 180° where the crystal is
        # bent ~100-125°) passes all 11 axes — a bis(selenourea)ZnCl₂ crystal builds both C=Se-Zn at 180°
        # (crystal ~100°) with pristine bonds.  Per coordinating heteroatom donor (S/Se/Te/O/N/P, 2- or
        # 3-coordinate), the build's SET of M-E-X angles (substituent X read LOCALLY on each side, only M+E
        # cross-mapped) vs the crystal's SET, sorted + rank-matched (SWAP-INVARIANT).  DE-DUP with Axis 9 is
        # STRUCTURAL (vertex at the donor here, at the metal there — never the same angle).  Universal: the
        # crystal's own angle, no per-element table (a genuinely-linear nitrile M-N-C ≈ 180° reads its own
        # 180° → silent).  BIDIRECTIONAL (opened/compressed).  Env-gated DELFIN_EYE_DONOR_ANGLE → byte-id off.
        if smi_bg and os.environ.get("DELFIN_EYE_DONOR_ANGLE", "1") == "1":
            try:
                from delfin.weddell.detectors import find_donor_angle as _DA
                _dac_syms = _dac_P = None
                _dacc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _dacc:
                    _dac_syms, _dac_P = _read_frame0(_dacc)
                _dar = _DA.inspect_donor_angle(s, P, smi_bg, _dac_syms, _dac_P, whitelist=_elec_wl)
                _daa = _dar["anoms"]
                _dahard = [a for a in _daa if a.get("hard")]
                out.append(
                    f"\n== DONOR ANGLE: {len(_dahard)} hard / {len(_daa)} off  "
                    f"({_dar['n_angles']} donor angles / {_dar.get('n_donors', 0)} donors, "
                    f"{'crystal-anchored' if _dar['source'] == 'crystal' else 'no crystal — informational'}) ==")
                for a in _daa:
                    out.append(f"  [{a['type']:16}] {a.get('where',''):26} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in (a.get("m"), a.get("e")) if x is not None)
            except Exception as _e:
                out.append(f"\n== DONOR ANGLE: (unavailable: {_e}) ==")
        # H-REALISM (2026-07-16): per SMILES-implied hydrogen, is it realised on its CORRECT parent
        # within covalent range?  Fills the gap torn_ligand_bonds SKIPS (it cedes hydrides + runs on the
        # heavy graph only) and the nearest-heavy geometry detectors structurally cannot see (they re-home
        # each H to its nearest heavy, so a wrong-parent / flown organic C-H looks valid).  BIDIRECTIONAL:
        # dissociated (flown beyond covalent range) | missing | extra | mis-parented.  Biggest-first.
        if smi_bg:
            try:
                from delfin.weddell.detectors import find_h_realism as _HR
                _hrr = _HR.inspect_h(s, P, smi_bg)
                _hra = _hrr["anoms"]
                out.append(
                    f"\n== H-REALISM: {len(_hra)} unrealistic/dissociated H  "
                    f"({_hrr['n_expected']} SMILES-implied organic H; "
                    f"{'unplaceable' if _hrr['unplaceable'] else 'SMILES-anchored'}) ==")
                for a in _hra:
                    out.append(f"  [{a['type']:14}] {a.get('where',''):18} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(_idx(a.get("where")))
                    if a.get("h_idx") is not None:
                        bad.add(int(a["h_idx"]))
            except Exception as _e:
                out.append(f"\n== H-REALISM: (unavailable: {_e}) ==")
        # ===== PROPER-TORSION / backbone-conformer (2026-07-16, axis 4) — the FOLD blind spot =====
        # The eye had NO torsion term: a build can hold every bond LENGTH and every ANGLE yet fold a
        # rotatable bond wrong (anti where the crystal is gauche, an amide/ester omega flipped) at large
        # RMSD, and every other section stays silent.  Per rotatable bond, the build's proper dihedral
        # A-B-C-D vs the CRYSTAL's OWN dihedral for that SAME bond (dual ground truth, the SAME
        # build-anchored map the M-L length axis uses; the per-type CCDC landscape is the no-crystal
        # fallback).  SIGN-carrying, biggest-first.  Env-gated DELFIN_EYE_TORSION -> byte-identical off.
        if smi_bg and os.environ.get("DELFIN_EYE_TORSION", "1") == "1":
            try:
                from delfin.weddell.detectors import find_torsion as _TOR
                _tc_syms = _tc_P = None
                _tcc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _tcc:
                    _tc_syms, _tc_P = _read_frame0(_tcc)
                _tr = _TOR.inspect_torsion(s, P, smi_bg, _tc_syms, _tc_P)
                _ta = _tr["anoms"]
                out.append(
                    f"\n== PROPER-TORSION: {len(_ta)} off  "
                    f"({_tr['n_anchored']}/{_tr['n_bonds']} rotatable bonds anchored to the crystal, "
                    f"{'crystal-anchored' if _tr['source'] == 'crystal' else 'theory-landscape'}) ==")
                for a in _ta:
                    out.append(f"  [{a['type']:20}] {a.get('where',''):16} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in a.get("quad", []))
            except Exception as _e:
                out.append(f"\n== PROPER-TORSION: (unavailable: {_e}) ==")
        # ===== CONJUGATION-PLANARITY (Axis 13, 2026-07-17) — the inter-fragment / donor-into-pi COPLANARITY
        # a locally-sp2 group keeps at its centre but the build ROTATES out of its conjugation plane (the #1
        # human-calibration blind spot: an aromatic -NH2 twisted out of its ring, a hydrazone inter-ring
        # twist).  DUAL ground truth: the CRYSTAL's OWN fold for that SAME conjugated bond wins (build
        # twisted where the crystal is flat -> fires; a biaryl genuinely twisted IN the crystal -> build
        # matches -> SILENT); the reference-free SMOOTHNESS law is the no-crystal fallback (a smooth global
        # bow is allowed, only a SHARP local kink fires).  Bond-order-aware (SMILES/aromaticity + length ->
        # NEVER a saturated sp3 bond, the cyclohexane guard).  Complements find_torsion (proper A-B-C-D dihedral
        # for ROTATABLE bonds — it SKIPS terminal donors like -NH2 and never asks the pi-coplanarity /
        # smoothness question).  Env-gated DELFIN_EYE_CONJ_PLANAR -> byte-identical off.
        if smi_bg and os.environ.get("DELFIN_EYE_CONJ_PLANAR", "1") == "1":
            try:
                from delfin.weddell.detectors import conjugated_torsion as _CP
                _cpc_syms = _cpc_P = None
                _cpcc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _cpcc:
                    _cpc_syms, _cpc_P = _read_frame0(_cpcc)
                _cpr = _CP.inspect_conj_planar(s, P, smi_bg, _cpc_syms, _cpc_P)
                _cpa = _cpr["anoms"]
                out.append(
                    f"\n== CONJUGATION-PLANARITY: {len(_cpa)} off  "
                    f"({_cpr['n_anchored']}/{_cpr['n_axes']} conjugated axes crystal-anchored, "
                    f"{_cpr['source']}) ==")
                for a in _cpa:
                    out.append(f"  [{a['type']:20}] {a.get('where',''):16} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(int(x) for x in a.get("pair", []))
            except Exception as _e:
                out.append(f"\n== CONJUGATION-PLANARITY: (unavailable: {_e}) ==")
        # ===== CONFORMER COMPLETENESS (Axis 5, 2026-07-16): does the MANIFOLD realise the two ANCHOR
        # conformers?  ANCHOR A = the CCDC crystal ring-pucker basin (best-of; diversity-safe).  ANCHOR
        # B = the theory/CCDC LOW-ENERGY conformer (all free (saturated, unconstrained) 6-rings as
        # CHAIRS at once — one cyclohexane-ligand system builds boats, the chair conformer ABSENT; needs NO crystal).  OVER-
        # BUILD = spurious high-energy free-6 boats.  NO global-minimum claim (DELFIN is deterministic
        # construction, no QM).  Broken frames excluded (hard-clash fallback here).  Env-gated
        # DELFIN_EYE_CONFORMER.
        if os.environ.get("DELFIN_EYE_CONFORMER", "1") == "1":
            try:
                from delfin.weddell.detectors import find_conformer_completeness as _CC
                _cc_frames = [[(sy[i], float(pp[i][0]), float(pp[i][1]), float(pp[i][2]))
                               for i in range(len(sy))] for sy, pp in _read_all_frames(xyz)]
                _cc_cryst = None
                _cccc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _cccc and _cc_frames:
                    from delfin.weddell.detectors import csd_rmsd_best_isomer as _Rc
                    from collections import Counter as _Ctr
                    _csd = _Rc.parse_xyz_single(__import__("pathlib").Path(_cccc))
                    _f0h = _Rc.heavy_only([(a[0], np.array(a[1:4])) for a in _cc_frames[0]])
                    _frag = _Rc.extract_metal_fragment(_csd, _Ctr(s for s, _ in _f0h))
                    _cc_cryst = [(s, p[0], p[1], p[2]) for s, p in _Rc.heavy_only(_frag)]
                _ccr = _CC.manifold_conformer_completeness(_cc_cryst, _cc_frames)
                out.append(
                    f"\n== CONFORMER COMPLETENESS: "
                    f"crystal-anchor(A) pucker_realized={_ccr['conf_crystal_realized']} | "
                    f"lowenergy-anchor(B) realized={_ccr['conf_lowE_realized']} "
                    f"({_ccr['conf_n_free6_motifs']} free 6-ring(s)) | "
                    f"over-build {_ccr['conf_overbuilt']} "
                    f"({'crystal-anchored' if _cc_cryst else 'no crystal — Anchor B only'}) ==")
                if _ccr['conf_crystal_missing']:
                    out.append(f"  [missing-crystal ] crystal ring-pucker not realised: {_ccr['conf_crystal_missing']}")
                if _ccr['conf_lowE_missing']:
                    out.append(f"  [missing-lowE    ] {'; '.join(_ccr['conf_lowE_missing'])}")
                if _ccr['conf_crystal_backbone_missing']:
                    out.append(f"  [backbone (soft) ] frac {_ccr['conf_crystal_backbone_frac']} — not sampled: {_ccr['conf_crystal_backbone_missing'][:6]}")
                if _ccr['conf_overbuilt']:
                    out.append(f"  [over-built(info)] {_ccr['conf_overbuilt_example']}")
                if _ccr['conf_crystal_underrep'] is not None:
                    out.append(f"  [under-rep (soft)] worst crystal-basin realised-in fraction {_ccr['conf_crystal_underrep']}")
                if _ccr['conf_worst_missing']:
                    out.append(f"  WORST [{_ccr['conf_direction']}]: {_ccr['conf_worst_missing']}")
            except Exception as _e:
                out.append(f"\n== CONFORMER COMPLETENESS: (unavailable: {_e}) ==")
        # ===== GRAPH-GEOMETRY per-atom (Axis 7, 2026-07-16) — the UNIVERSALITY backbone =====
        # Every atom's EXPECTED local geometry is DERIVED FROM ITS GRAPH ENVIRONMENT (neighbours,
        # their bond orders perceived from LENGTH, ring/aromatic membership, the local pattern) via
        # covalent radii (whole periodic table) + VSEPR-from-periodic-group + the 307k-CCDC per-env-
        # SIGNATURE Walsh landscape — NOT an RDKit hybridisation label.  So it is UNIVERSAL (a Sb, a Te,
        # an actinide, a hypervalent / pi / bridging centre all judged by the SAME rule) and it FIXES
        # the RDKit sp2/sp3 mislabel (reads the C=C from the geometry, not the SMILES tautomer).
        # Generalises the RDKit-hyb hyb-angle / sp3 detectors; complements find_pyramidalization (keys
        # the SAME env_sig / ceiling, no duplicate-fire).  Dual ground truth (crystal wins).  Env-gated
        # DELFIN_EYE_GRAPH_GEOM -> byte-identical off.
        if smi_bg and os.environ.get("DELFIN_EYE_GRAPH_GEOM", "1") == "1":
            try:
                from delfin.weddell.detectors import find_graph_geometry as _GG
                _gg_syms = _gg_P = None
                _ggc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _ggc:
                    _gg_syms, _gg_P = _read_frame0(_ggc)
                _ggr = _GG.inspect_graph_geom(s, P, smi_bg, _gg_syms, _gg_P)
                _gga = _ggr["anoms"]
                out.append(
                    f"\n== GRAPH-GEOMETRY: {len(_gga)} off  "
                    f"({_ggr['n_anchored']}/{_ggr['n_atoms']} atoms anchored to the crystal, "
                    f"{'crystal-anchored' if _ggr['source'] == 'crystal' else 'graph-theory'}) ==")
                for a in _gga:
                    out.append(f"  [{a['type']:20}] {a.get('where',''):16} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(_idx(a.get("where")))
            except Exception as _e:
                out.append(f"\n== GRAPH-GEOMETRY: (unavailable: {_e}) ==")
        # ===== LINEAR-CENTRE (sp / cumulated-double or triple: azide N=N=N, allene/cumulene, isocyanate/
        # thiocyanate/carbodiimide, INTERNAL alkyne/nitrile) — a 2-heavy-neighbour, 0-H, non-metal centre
        # VSEPR forces to ~180° built BENT.  Human calibration case: a coordinated azide N=N=N built bent.  The
        # existing graph-geometry axis MISSES it: its linear check gates on the BUILD's own graph class, but
        # the distorted build stretches an N-N bond and self-labels the centre "bent" (sp2) so the check never
        # runs; the generic angle axis catches only 1 of 4 equivalent azides (one global-fit correspondence
        # can't align them all).  This dedicated axis anchors the LINEARITY verdict to the CRYSTAL via a
        # bond-order-INDEPENDENT relaxed signature (element + heavy-neighbour ELEMENTS + H-count), so it reaches
        # the build atom the build mislabels AND needs no per-atom correspondence (fires all 4).  180° theory
        # band is the no-crystal fallback.  UNIVERSAL (N azide, C cumulene, Br polybromide by the SAME rule).
        # Env-gated DELFIN_EYE_LINEAR_CENTRE -> byte-identical off.  READ-ONLY (NOT in _mgate).
        if os.environ.get("DELFIN_EYE_LINEAR_CENTRE", "1") == "1":
            try:
                from delfin.weddell.detectors import find_graph_geometry as _LC
                _lc_syms = _lc_P = None
                _lcc = None if any(c in rid_or_smi for c in "=#()[]") else _ccdc_path(rid_or_smi)
                if _lcc:
                    _lc_syms, _lc_P = _read_frame0(_lcc)
                _lcr = _LC.inspect_linear_centre(s, P, _lc_syms, _lc_P)
                _lca = _lcr["anoms"]
                out.append(
                    f"\n== LINEAR-CENTRE: {len(_lca)} bent  "
                    f"({_lcr['n_sigs']} crystal-linear signature(s), "
                    f"{'crystal-anchored' if _lcr['source'] == 'crystal' else 'graph-theory 180deg'}) ==")
                for a in _lca:
                    out.append(f"  [{a['type']:18}] {a.get('where',''):10} sev {a.get('severity',0):.2f}  "
                               f"{a.get('detail','')}")
                    bad.update(_idx(a.get("where")))
            except Exception as _e:
                out.append(f"\n== LINEAR-CENTRE: (unavailable: {_e}) ==")
    # ===== ENVIRONMENT REALISM + REFERENCE-FREE BOND BAND (2026-07-29) — the NO-CRYSTAL branch =====
    # 30.6% of our systems have NO crystal at all; there EVERY crystal-anchored axis above is blind by
    # construction — so this block sits OUTSIDE the `if rid_or_smi` guard: it needs neither a crystal nor
    # a SMILES, only the geometry.  Two questions nothing asked, both from the LEARNED CSD prior alone:
    #   (A) env_unseen — does this local environment EXIST in chemistry?  4.42% of our bonds sit in a
    #       two-sided atom-signature bin the whole CSD populates with <200 counterparts (crystals 0.83%,
    #       factor 5.3).  Not a length/angle deviation: the statement that the construction LEFT the
    #       known chemical space.  LENGTH-FREE by construction -> the riding-H artefact cannot leak in.
    #   (B) sigband — is the length inside the p0.1..p99.9 NORMALBAND its OWN signature has in the CSD?
    #       7.95% of our frame-0 heavy bonds are outside (held-out crystals 0.283%, factor 28); 67.5%
    #       of the systems the eye calls perfectly clean carry >=1 such bond, org_bond silent on 37.9%
    #       of them, ml_len on 83.7%.  X-H is EXCLUDED from (B) on purpose: crystal C-H 0.9775 vs our
    #       1.1075 A -- there the X-RAY riding model is the artefact, so it must not calibrate us.
    # BIDIRECTIONAL, never the maximum.  Purely ADDITIVE and READ-ONLY (NOT in _mgate, NOT a never-worse
    # floor).  Env-gated DELFIN_EYE_ENV_REALISM, default OFF -> byte-identical when unset.
    if os.environ.get("DELFIN_EYE_ENV_REALISM", "0") == "1":
        try:
            from delfin.weddell.detectors import find_env_realism as _ER
            _err = _ER.inspect_env(s, P)
            out.append(
                f"\n== ENV REALISM (reference-free CSD prior): "
                f"{_err['env_unseen_n']} unseen environment(s) "
                f"({100 * _err['env_unseen_frac']:.2f}% vs crystal base rate 0.83%), "
                f"{_err['sigband_n_oob']} bond(s) out of band "
                f"({100 * _err['sigband_frac']:.2f}% vs 0.28%; "
                f"{_err['sigband_n_oob_strong']} from bins n>=1000) ==")
            for a in _err["anoms"]:
                out.append(f"  [{a['type']:11}] {a.get('where',''):16} "
                           f"sev {a.get('severity', 0):.2f}  {a.get('detail','')}")
                bad.update(_idx(a.get("where")))
        except Exception as _e:
            out.append(f"\n== ENV REALISM: (unavailable: {_e}) ==")
    # FULL BATTERY layer — every OTHER calibrated detector, merged + deduplicated.
    # These are anomaly TYPES the core reference-free score does not cover (hapto ring
    # integrity, chelate planarity, coord-angle distortion, macrocycle break, X-H
    # integrity, oxo-anion geometry, SMILES topology / M-D-bond loss, hapticity drift).
    try:
        from delfin.weddell.detectors import full_verdict as FV
        smi_full = None
        if rid_or_smi:
            smi_full = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
        fv = FV.run_full(s, P, smi_full)
        # exclude core + the SMILES-exact layer (both already shown in their own sections above)
        extra = [m for m in fv["findings"]
                 if set(m["sources"]) - {"core", "smiles_geometry"}]
        out.append(f"\n== FULL BATTERY anomalies (calibrated detectors beyond the core): "
                   f"{len(extra)} ({fv['n_hard']} hard of {fv['n_findings']} total) ==")
        for m in extra:
            agree = f" [x{m['n_detectors_agree']}: {','.join(m['sources'])}]" if m['n_detectors_agree'] > 1 else ""
            out.append(f"  [{m['type']:22}] {m.get('where',''):20} sev {m['severity']:.1f}  "
                       f"{m.get('detail','')}{agree}")
            bad.update(int(x) for x in m.get("atoms", []))
    except Exception as _e:
        out.append(f"\n== FULL BATTERY anomalies: (unavailable: {_e}) ==")
    if ccdc or rid_or_smi:
        cov = coverage(xyz, rid_or_smi, ccdc)
        gt = cov.get("group_theoretic") or {}
        gline = ""
        # A COUNT is not a SET: gap==0 means "built as MANY isomers as theory expects", not "built
        # the RIGHT ones".  A manifold can invent isomers, miss the one the crystal actually has, and
        # score [complete] -- one reference system did.  So the count-verdict is overridden to INCOMPLETE whenever
        # the crystal isomer is provably absent (cov.verdict == CCDC-ISOMER-MISSING).
        _crystal_missing = cov.get("verdict", "").startswith("CCDC-ISOMER-MISSING")
        _vd = "INCOMPLETE-crystal-isomer-missing" if _crystal_missing else gt.get("verdict")
        if gt.get("n_theory") is not None:
            gline = (f"built {gt.get('n_built_distinct')} distinct (MolBar) / "
                     f"theory {gt.get('n_theory')} -> gap {gt.get('gap')} [{_vd}]")
        elif gt.get("verdict"):
            gline = f"{_vd} (built {gt.get('n_built_distinct')} distinct)"
        if gline:
            out.append(f"\n== GROUP-THEORETIC (isomer completeness): {gline} ==")
        if cov.get("verdict", "").startswith("CCDC-ISOMER"):
            out.append(f"   CCDC crystal isomer: {cov['verdict']}  "
                       f"missing={cov.get('missing_trans_arrangement')}")
    out.append(f"\n== atoms to look at (0-based xyz index): {sorted(bad)} ==")
    report = "\n".join(out)
    try:
        open(xyz + ".anomalies.txt", "w").write(report + "\n")
    except Exception:
        pass
    return report


def ww(xyz, rid_or_smi=None):
    """The WW / NON-COVALENT verdict as a dict (for evidence dumps + the informational validate column):
    dual-derived (SMILES ∧ CCDC) intramolecular H-bonds / pi-stacking / conjugation, realised-vs-broken,
    severity-sorted biggest-first.  rid_or_smi = reference id (pulls the crystal) or a raw SMILES (informational)."""
    from delfin.weddell.detectors import find_noncovalent_ww as _WW
    smi = None
    if rid_or_smi:
        smi = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
    elif "_" in os.path.basename(xyz):
        rid_or_smi = os.path.basename(xyz).split("_")[0]
        smi = _smiles(rid_or_smi)
    if not smi:
        return {"error": "no SMILES for " + str(rid_or_smi)}
    csyms = cP = None
    if rid_or_smi and not any(c in rid_or_smi for c in "=#()[]"):
        cc = _ccdc_path(rid_or_smi)
        if cc:
            csyms, cP = _read_frame0(cc)
    return _WW.run(smi, _read_all_frames(xyz), csyms, cP)


def _n_frames(path):
    L = open(path).read().splitlines(); i = 0; c = 0
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        c += 1; i += 2 + n
    return c


def _overlaps(s, P):
    return sum(1 for i in range(len(s)) for j in range(i + 1, len(s))
               if s[i] != "H" and s[j] != "H" and float(np.linalg.norm(P[i] - P[j])) < 1.35)


def measure(xyz, ccdc=None):
    """THE single measurement -> stable record for a built structure."""
    from delfin.weddell.detectors import whole_system_anomaly as W
    s, P = _read_frame0(xyz)
    r = W.whole_system_realism(s, P)
    hard = [a for a in r["worst_anomalies"] if a["type"] in ("bond", "angle", "clash", "md", "coord", "planar", "torn", "hclash", "geom", "hhclash", "decoord", "explode")]
    rec = {
        "n_atoms": len(s), "n_frames": _n_frames(xyz),
        "eye_score": round(r["realism_score"], 2), "n_overlaps": _overlaps(s, P),
        "n_hard_anomalies": len(hard),
        "worst_anomaly": (f"{hard[0]['type']}:{hard[0]['where']} {hard[0]['detail']}" if hard else None),
    }
    # FUNDAMENTAL SMILES-vs-built check (the exact SMILES-derived layer over the reference-free
    # score).  Auto-skips CCDC crystals: check_vs_smiles returns None if the xyz heavy-atom order
    # doesn't match the RDKit order (only DELFIN builds match), so the clean-CCDC guard is safe.
    try:
        rid = os.path.basename(xyz).split("_")[0].replace(".xyz", "")
        smi = _smiles(rid)
        if smi:
            from delfin.weddell.detectors import smiles_geometry_check as SG
            sa = SG.check_vs_smiles(s, P, smi)
            if sa:                                  # non-empty = valid build WITH SMILES-anomalies
                rec["smiles_geom"] = {"n": len(sa),
                                      "worst": f"{sa[0]['type']}:{sa[0]['where']} {sa[0]['detail']}"}
                rec["n_hard_anomalies"] += len(sa)
                if not hard:                        # surface the SMILES defect when reference-free clean
                    rec["worst_anomaly"] = f"{sa[0]['type']}:{sa[0]['where']} {sa[0]['detail']}"
    except Exception:
        pass
    # ALL-FRAMES scan (user 2026-07-06: "the eye must look at EVERY frame, not only 0").  A
    # frame-0 view is blind to a donor that decoordinates only in a minority of buried frames.
    try:
        afs = _scan_all_frames(xyz)
        rec["all_frames"] = afs
        if afs.get("n_decoord_frames"):
            rec["n_hard_anomalies"] += 1
            wf = afs.get("worst_frame", {})
            _msg = (f"decoord:{afs['n_decoord_frames']}/{afs['n_frames']} frames lose a donor "
                    f"(metal CN {wf.get('metal_CN')}<{afs.get('modal_metal_CN')}; "
                    f"e.g. frame {afs.get('decoord_examples', [None])[0]})")
            if not rec.get("worst_anomaly"):
                rec["worst_anomaly"] = _msg
        elif afs.get("n_high_realism_frames"):
            rec["n_hard_anomalies"] += 1
            if not rec.get("worst_anomaly"):
                rec["worst_anomaly"] = (f"torn:{afs['n_high_realism_frames']}/{afs['n_frames']} frames "
                                        f"realism>=3 (worst frame {afs['worst_frame']['index']} "
                                        f"@ {afs['worst_frame']['realism']})")
    except Exception:
        pass
    if ccdc and os.path.exists(ccdc):
        try:
            from delfin.weddell.detectors import gen_vs_ref as G
            g = G.localize(xyz, ccdc)
            if g:
                ra = g.get("gvr_ring_angle_delta")
                rec["vs_ccdc"] = {
                    "donor_missing": g.get("gvr_n_donor_missing"),
                    "worst_MD_delta": g.get("gvr_worst_MD_len_delta"),
                    "ring_angle_delta": ra.get("max") if ra else None,
                    "symm_rmsd": g.get("gvr_symm_rmsd_vs_ccdc"),
                }
        except Exception:
            pass
    return rec


_SMILES_POOL_CACHE = None


def _smiles_pool_lookup(rid):
    """EYE_SMILES_POOL (17.09.2026): an explicit SMILES source -- a pool file with `ID|SMILES` or
    `ID;SMILES` lines, read ONCE and cached.  Before it existed the eye read a single fixed pool file
    only, so an organic archive of 1632 systems with its own pool file produced 0 rows: every system
    without a line in that one file was invisible."""
    global _SMILES_POOL_CACHE
    p = os.environ.get("EYE_SMILES_POOL", "")
    if not p:
        return None
    if _SMILES_POOL_CACHE is None:
        d = {}
        try:
            for ln in open(p):
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                sep = "|" if "|" in ln else (";" if ";" in ln else None)
                if sep:
                    r, s = ln.split(sep, 1)
                    d.setdefault(r.strip(), s.strip())
        except Exception:
            pass
        _SMILES_POOL_CACHE = d
    return _SMILES_POOL_CACHE.get(rid)


def _smiles(rid):
    """SMILES of reference id `rid`: the cached EYE_SMILES_POOL first, then the configured pool file
    (_config.smiles_pool()).  None when no pool is configured or the id is unknown."""
    _s = _smiles_pool_lookup(rid)
    if _s:
        return _s
    return _config.smiles_for(rid)


def _ccdc_path(rid):
    """Path of the reference crystal `<rid>.xyz` in the configured crystal folder, or None."""
    return _config.crystal_file(rid)


def full(xyz, rid_or_smi=None, ccdc=None):
    """AGGREGATED verdict — run the WHOLE calibrated detector battery on ONE structure
    (frame 0) and return a SINGLE localized anomaly list, merged + deduplicated across
    every detector.  This is the eye that SEES EVERY KIND of anomaly: the reference-free
    core PLUS ~31 further calibrated detectors (full_verdict.run_full).  The core score is
    untouched (byte-identical to `measure`); this only ADDS detectors on top.

    Returns {realism_score, n_findings, n_hard, findings:[{type, where, detail, severity,
    atoms, sources, types, n_detectors_agree, hard}], per_detector}."""
    from delfin.weddell.detectors import full_verdict as FV
    s, P = _read_frame0(xyz)
    smi = None
    if rid_or_smi:
        smi = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
    elif "_" in os.path.basename(xyz):
        smi = _smiles(os.path.basename(xyz).split("_")[0])
    res = FV.run_full(s, P, smi)
    res["xyz"] = os.path.basename(xyz)
    res["n_atoms"] = len(s)
    res["n_frames"] = _n_frames(xyz)
    # SECOND AXIS — fuse the GROUP-THEORETIC isomer-completeness verdict over the WHOLE
    # manifold (MolBar-distinct built vs Polya theoretical).  The geometric verdict above
    # is untouched (byte-identical to before); this only ADDS a section.  A single-frame
    # input (crystal) reports 'single-structure' and never flags incomplete.
    try:
        from delfin.weddell.detectors import find_isomer_completeness as IC
        res["group_theoretic"] = IC.completeness(_read_all_frames(xyz), smi)
    except Exception as _e:
        res["group_theoretic"] = {"error": f"{type(_e).__name__}: {_e}"}
    # THIRD AXIS — ALL-FRAMES per-frame defect scan (user 2026-07-06: every frame, not just 0).
    # Surfaces buried per-frame defects (a donor that decoordinates in a minority of frames, torn
    # frames) that the frame-0 verdict above cannot see.
    try:
        res["all_frames"] = _scan_all_frames(xyz)
    except Exception as _e:
        res["all_frames"] = {"error": f"{type(_e).__name__}: {_e}"}
    # ===== THE GATE SCORE (user 2026-07-07: "the eye sees everything, the gate receives everything") =====
    # realism_score reflects only whole_system_realism; the full ~31-detector battery
    # (sp3_flattened, geometry_faults, *_decoord, hapto, flat-ring, smiles_topology, methyl_broken,
    # X-H integrity, ...) FIRES but did not move the gate.  gate_score AGGREGATES the core PLUS
    # every HARD non-core finding so EVERY error the eye sees influences the gate — NOTHING is
    # filtered out (the earlier H-track exclusion is GONE: the H detectors were each root-calibrated
    # crystal-silent instead — agostic proximal >2.0A, X-H stretch >1.4A, metal never "isolated",
    # sp2/aromatic C never "sp3-linear", long dative M-L never "lost").  The ONLY exclusion is
    # core_* (already inside realism_score -> avoids double-counting).  Clean-CCDC FP (EVERYTHING
    # in) = 1.2% (3 residual edge crystals); defects sit ~10-100x above.  This IS the loop gate.
    try:
        _extra = [x for x in res.get("findings", [])
                  if x.get("hard") and not str(x.get("type", "")).startswith("core")]
        res["gate_score"] = round(float(res.get("realism_score", 0.0))
                                  + sum(float(x.get("severity", 0.0)) for x in _extra), 3)
    except Exception:
        res["gate_score"] = res.get("realism_score", 0.0)
    # ===== CAUSAL TRIAGE (user 2026-07-15: "see AND understand the connections; identify the right
    # solution — the ROOT").  Group the localized findings into causal REGIONS and
    # name, per region, the ROOT (the most-upstream axis that fired) + its CASCADE.  Frame quality as
    # a DIAGNOSTIC IMAGE, not just a number: the eye does not only SEE the anomalies, it understands
    # HOW they connect, so the loop can react to the root instead of double-counting its symptoms.
    try:
        from delfin.weddell.detectors import causal_triage as CT
        res["causal"] = CT.triage(res.get("findings", []))
    except Exception as _e:
        res["causal"] = {"error": f"{type(_e).__name__}: {_e}"}
    return res


def manifold(xyz, rid_or_smi=None, ccdc=None):
    """THE 3-LEVEL OMNI-VERDICT (user 2026-07-07: "all 3 levels must be built out perfectly so
    that the eye becomes all-seeing ... Space / System-Manifold / Frames").  For ONE
    system it reports the WHOLE picture on three levels, each level using the tools that fit it:

      LEVEL 3 — FRAMES: the full ~35-detector battery per frame (gate_score) -> best/worst gate +
        the BROKEN FRACTION (how much of the manifold is good vs broken, so level 2 can LEAD into
        level 3) + the WORST frame's LOCALISED findings (CF3 wrong, coordination unrealistic,
        protons unrealistic, topology broken -> atom level).
      LEVEL 2 — MANIFOLD: is the individual manifold COMPLETE + non-redundant?
        * isomer completeness (find_isomer_coverage: n_expected/realized/MISSING coordination
          isomers; Polya/Burnside symmetry; coord-isomer granularity, conformer-invariant)
        * conformer coverage  (find_conformer_coverage: ring-pucker families realized vs frozen)
        * duplicates          (redundant near-identical frames — "not too many identical structures")
        * CCDC-in-manifold    (is the crystal a frame of the manifold — via validate(), if ccdc given)
      LEVEL 1 — SPACE: the system's class tag (space() rolls level-2/3 up across systems by class).

    Self-contained + license-clean.  ccdc is optional (only the CCDC-in-manifold sub-axis needs it).
    The level-1 class tag needs the external build harness (WEDDELL_BUILD_SCRIPT); it is None
    when that is not configured."""
    from delfin.weddell.detectors import full_verdict as FV
    from pathlib import Path
    smi = None
    if rid_or_smi:
        smi = rid_or_smi if any(c in rid_or_smi for c in "=#()[]") else _smiles(rid_or_smi)
    elif "_" in os.path.basename(xyz):
        smi = _smiles(os.path.basename(xyz).split("_")[0])
    frames = _read_all_frames(xyz)
    # ---- LEVEL 3: per-frame full battery -> gate_score (EVERYTHING in, same as full()) ----
    gates = []
    for syms, P in frames:
        try:
            r = FV.run_full(syms, P, smi)
            core = float(r.get("realism_score", 0.0))
            extra = sum(float(x.get("severity", 0.0)) for x in r.get("findings", [])
                        if x.get("hard") and not str(x.get("type", "")).startswith("core"))
            gates.append((round(core + extra, 3), r))
        except Exception:
            gates.append((0.0, {"findings": []}))
    gvals = [g for g, _ in gates]
    n = len(gvals)
    best_i = min(range(n), key=lambda i: gvals[i]) if n else None
    worst_i = max(range(n), key=lambda i: gvals[i]) if n else None
    # A9 (30.09.2026, DELFIN_EYE_BROKEN_CUT_INCLUSIVE): validate() calls a frame broken iff g >= 3.0;
    # this count used g > 3.0, so a frame at exactly 3.000 was valid here and broken there.
    n_broken = sum(1 for g in gvals if (g >= 3.0 if _MG.broken_cut_inclusive() else g > 3.0))
    worst_localized = []
    if worst_i is not None:
        for x in gates[worst_i][1].get("findings", []):
            if (x.get("hard") and not str(x.get("type", "")).startswith("core")
                    and x.get("severity", 0) >= 1.0):
                worst_localized.append({"type": x.get("type"), "where": x.get("where"),
                                        "detail": (x.get("detail") or x.get("note") or "")[:80],
                                        "severity": round(float(x.get("severity", 0)), 2)})
        worst_localized = sorted(worst_localized, key=lambda d: -d["severity"])[:8]
    level3 = {
        "n_frames": n,
        "best_frame": best_i, "best_gate": (gvals[best_i] if best_i is not None else None),
        "worst_frame": worst_i, "worst_gate": (gvals[worst_i] if worst_i is not None else None),
        "n_broken_frames": n_broken, "broken_frac": (round(n_broken / n, 3) if n else None),
        "manifold_clean": (n_broken == 0),
        "worst_frame_localized": worst_localized,     # CF3 / coordination / protons / topology -> atom
    }
    # ---- LEVEL 2: manifold completeness (which isomers missing? conformers? duplicates?) ----
    level2 = {}
    try:
        from delfin.weddell.detectors import find_isomer_coverage as ISO
        ic = ISO.analyse_complex(Path(xyz), smi or "")
        level2["isomer_completeness"] = {k: ic.get(k) for k in
                                         ("n_expected", "n_expected_raw", "n_realized_distinct",
                                          "n_missing", "missing_labels", "coverage_pct", "status",
                                          "geometry", "cn", "denticities", "n_chelate",
                                          "n_monodentate", "donor_elems")}
        level2["duplicates"] = {"n_duplicate_isomer_labels": ic.get("n_duplicate_labels"),
                                "note": "frames collapsing to an already-built coordination isomer"}
    except Exception as e:
        level2["isomer_completeness"] = {"error": f"{type(e).__name__}: {e}"}
    try:
        from delfin.weddell.detectors import find_conformer_coverage as CC
        cc = CC.analyse_complex(Path(xyz), smi or "")
        level2["conformer_coverage"] = {k: cc.get(k) for k in
                                        ("n_flexible_rings", "n_realized_conformers",
                                         "pucker_family_diversity", "all_rings_single_family",
                                         "frac_rings_single_family", "mean_families_per_ring", "status")}
    except Exception as e:
        level2["conformer_coverage"] = {"error": f"{type(e).__name__}: {e}"}
    # ---- LEVEL 1: chemical-space class tag ----
    cls = None
    try:
        B = _build_harness()
        cls = B._classify_smiles(smi) if (smi and B is not None) else None
    except Exception:
        pass
    return {
        "xyz": os.path.basename(xyz), "smiles": smi,
        "level1_space": {"class": cls},
        "level2_manifold": level2,
        "level3_frames": level3,
    }


_BUILD_UNAVAILABLE = {"status": "unavailable",
                      "reason": "set WEDDELL_BUILD_SCRIPT to a build script that provides "
                                "--build-one and _classify_smiles"}


def _build_harness():
    """Import the external build harness named by WEDDELL_BUILD_SCRIPT as a module (for its
    `_classify_smiles`), or return None when the variable is unset or the import fails."""
    if not EYEBUILD or not os.path.isfile(EYEBUILD):
        return None
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location("weddell_build_harness", EYEBUILD)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    except Exception:
        return None


def diagnose(rid, flags="", out_dir=None):
    """Build OFF/ON(flags)/CCDC, measure each, classify defect real vs metric-false-positive.

    Needs the external build harness (WEDDELL_BUILD_SCRIPT, `--build-one <id> <smiles> <flags> <dst>`);
    without it returns {"status": "unavailable", ...}.  `out_dir` defaults to a fresh temporary folder."""
    if not EYEBUILD:
        return dict(_BUILD_UNAVAILABLE, refcode=rid)
    if out_dir is None:
        import tempfile
        out_dir = tempfile.mkdtemp(prefix="weddell_diag_")
    os.makedirs(out_dir, exist_ok=True)
    smi = _smiles(rid)
    if not smi:
        return {"refcode": rid, "error": "no SMILES in the configured pool"}
    out = {"refcode": rid, "flags": flags, "out_dir": out_dir}
    builds = {"OFF": "", "ON": flags} if flags else {"OFF": ""}
    for tag, fx in builds.items():
        dst = os.path.join(out_dir, f"{rid}_{tag}.xyz")
        subprocess.run([sys.executable, EYEBUILD, "--build-one", rid, smi, fx, dst],
                       timeout=320, capture_output=True)
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            out[tag] = measure(dst, _ccdc_path(rid))
    cc = _ccdc_path(rid)
    if cc:
        out["CCDC"] = measure(cc)
    # verdict: a defect that the CCDC crystal ALSO shows = metric false-positive; build-only = real
    off = out.get("OFF", {})
    if not cc:
        out["verdict"] = "no-ccdc"
    elif off.get("n_hard_anomalies", 0) == 0:
        out["verdict"] = "clean"
    elif out.get("CCDC", {}).get("n_hard_anomalies", 0) > 0:
        out["verdict"] = "metric-fp"
    else:
        out["verdict"] = "real-defect"
    return out


# Optional TSV (header + `<id>\t<best_rmsd>` lines) of a historical best-RMSD envelope per system,
# read by validate() for the `champion` / `beats_champion` columns.  None -> those columns stay None.
_CHAMPION_BEST_HIST = _config.champion_history()


def _smiles_for(rc):
    """Like _smiles(), but never raises (used inside validate()'s per-system loop)."""
    _s = _smiles_pool_lookup(rc)
    if _s:
        return _s
    try:
        return _config.smiles_for(rc)
    except Exception:
        pass
    return None


def _geom_dev_vs_ccdc(R, _np, build_heavy, csd_heavy):
    """Mogul-style geometry precision beyond RMSD: mean heavy-bond-length deviation from the
    covalent ideal (A) + mean heavy-angle deviation from the hybridisation ideal (deg), over the
    best-VALID frame.  Self-contained + license-clean (delfin ideals).  ("bond lengths, angles")"""
    import numpy as np2
    import delfin.manta._bond_decollapse as bd
    syms = [s for s, _ in build_heavy]
    P = np2.array([p for _, p in build_heavy], float)
    bonds = bd._geometric_bonds_frame(syms, P)
    bdev = []
    nbr = {}
    for i, j in bonds:
        d = float(np2.linalg.norm(P[i] - P[j])); ideal = bd._ideal_bond(syms[i], syms[j])
        if ideal and ideal > 0:
            bdev.append(abs(d - ideal))
        nbr.setdefault(i, []).append(j); nbr.setdefault(j, []).append(i)
    adev = []
    import math
    for c, nn in nbr.items():
        if len(nn) < 2:
            continue
        ideal = {2: 180.0, 3: 120.0, 4: 109.5, 5: 90.0, 6: 90.0}.get(len(nn), 109.5)
        for a in range(len(nn)):
            for b in range(a + 1, len(nn)):
                v1 = P[nn[a]] - P[c]; v2 = P[nn[b]] - P[c]
                nrm = float(np2.linalg.norm(v1) * np2.linalg.norm(v2))
                if nrm < 1e-9:
                    continue
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np2.dot(v1, v2)) / nrm))))
                adev.append(abs(ang - ideal))
    return (sum(bdev) / len(bdev) if bdev else None,
            sum(adev) / len(adev) if adev else None)


def validate(pkg_dir, tag="ON"):
    """THE GROUND-TRUTH CALIBRATION (the morning command).  Weddell is only a real eye if its
    realism score PREDICTS crystal-closeness: from a manifold, exactly one frame is closest to
    the CCDC crystal, and Weddell must rank THAT one first.  For every <RC>_<tag>.xyz with a
    <RC>_CCDC.xyz, we compute per-frame (Weddell realism, RMSD-vs-CCDC) and check:
      * weddell_pick    = argmin(realism)  -> the frame Weddell would emit first
      * rmsd_best        = argmin(RMSD)     -> the genuinely crystal-closest frame
      * ALARM if Weddell's pick is FAR from crystal while a much closer frame exists
        (weddell_pick_rmsd - rmsd_best > 0.5 A) -> Weddell chose wrong = blind here.
      * champion column: min-RMSD vs the historical champion envelope (best_hist) -> are we there?
    Reuses the license-gated CCDC RMSD scorer (oracle: needs a crystal reference)."""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "scorers"))
    import numpy as np
    from delfin.weddell.detectors import csd_rmsd_best_isomer as R
    from delfin.weddell.detectors import whole_system_anomaly as W
    from delfin.weddell.detectors import full_verdict as FV
    # ===== PER-FRAME GATE SCORE (user 2026-07-07: "the eye sees everything + steers everything into the gate") =====
    # The loop's never-worse decision runs on validate()'s rows.  Until now the per-frame quality
    # signal (reals[]) was ONLY whole_system_realism (the reference-free CORE) -> the ~31-detector
    # battery (flat-ring, broken NO3/CF3, sp3_flattened, *_decoord, smiles_topology, methyl_broken,
    # X-H integrity, ...) FIRED but NEVER reached the gate: best_valid / n_broken / realism_cut were
    # blind to it.  _frame_gate AGGREGATES core realism + Σ severity of EVERY hard non-core battery
    # finding (identical to full()'s gate_score, NOTHING filtered), so the WHOLE eye drives the loop.
    # Clean crystals stay ~0.4 (the battery is root-calibrated silent on them: EVERYTHING-in clean-CCDC
    # FP = 1.2%); a broken frame jumps 10-100x -> correctly excluded from best_valid AND counted in
    # n_broken_frames.  Cost ~60ms/frame (8x core), within the 4h validate budget.
    # SILENT-DEGRADATION GUARD (2026-07-09): the bare `except: return core` below made a battery
    # CRASH indistinguishable from a clean frame -- the gate would read a plausible core-realism
    # number and never know the ~31 detectors had not run.  That is exactly how the round-trip
    # pillar stored a ModuleNotFoundError as its measurement for weeks.  Count the failures and
    # surface them per system; a frame whose battery did not run is NOT a frame that passed it.
    _battery_fail = [0]
    # ROOT TYPES (2026-08-11).  The same loss the battery carried until 2026-07-28, one level deeper:
    # causal_triage already resolves every hard finding to its independent ROOT region and names that
    # root's TYPE and its causal LAYER -- and eye.py kept only the COUNT.  Measured over the 10000-pool
    # (rows_foldrev): 26354 roots behind 157197 hard frames, a factor of six.  Five of six hard findings
    # are cascade, and the rows could not say which layer the sixth sits in.  That is exactly the
    # difference between attacking a cause and polishing a symptom: the flat frequency ranking puts
    # local geometry on top (layer HYB, 141255 findings), while the eye's own layer model says L0
    # topology "poisons ALL downstream geometry" -- so without root types we cannot tell whether the
    # HYB mountain IS the problem or merely its shadow.
    # Purely additive READ-ONLY diagnosis, exactly like fv_types: nothing here feeds _frame_gate,
    # manifold_gate or any floor.  Counted over HARD root regions only (any_hard), so the totals
    # reconcile with n_root_defects instead of inventing a second, larger denominator.
    _root_types = {}    # root finding type -> number of frames whose hard root region carries it
    _root_layers = {}   # causal layer name  -> the same, aggregated one level up
    _frame_roots = []   # per-frame count of independent ROOT defects (causal_triage) — the AXIS-DEPENDENCY
    #                     signal into the gate: root+cascade collapsed to the count of independent causes,
    #                     so the loop reacts to a NEW root (not to a symptom already implied by its root).
    # BATTERY RESOLUTION (2026-07-28, user: "every metric we have must go into the census").
    # FV.run_full already runs the whole 49-adapter battery on EVERY frame, but only the COUNT of hard
    # findings survived into the row (n_hard_frames) -- the finding TYPES were computed and thrown away,
    # so 18043 systems with n_hard_frames>0 were anonymous: the eye knew WHICH detector fired and the
    # census could not say.  Accumulate the type names here and emit them as READ-ONLY diagnosis columns.
    # Purely additive: _frame_gate's return value (and therefore manifold_gate / every floor) is untouched.
    _frame_types = {}   # finding type -> number of frames carrying it as a HARD finding
    _fv_worst = [0.0, None]   # [max severity over all hard findings, its type]
    _frame_sev = {}     # finding type -> WORST severity seen for it anywhere in the manifold.  fv_types
    #                     counts occurrences; this carries the magnitude, without which an axis cannot
    #                     be calibrated or gated.
    _frame_soft = {}    # SOFT side (2026-07-29): same, for findings the battery does NOT call hard.
    #                     The `gated` tier -- 16 of the 49 adapters -- was computed on every frame and
    #                     then discarded, so a detector could be firing pool-wide and stay invisible.
    #                     Its own column, never mixed with the hard one.
    _frame_type_list = []   # per-frame SORTED list of hard finding types (2026-09-10): the set
    #                     _seen_t existed per frame and was folded into _frame_types (a per-system counter);
    #                     the per-frame information was thrown away, and with it the single-cause test on
    #                     frame level (factor 3.1 undecidable).  Zero extra computation, +1.6 % row size.
    _frame_hard = []    # per-frame count of ANY hard finding (core OR battery) — closes the gate hole where
    #                     a MODEST hard finding (severity 1-3) leaves gate_score < the 3.0 broken threshold
    #                     AND raises manifold_gate < the severe=5.0 band, so neither broken_regressed nor
    #                     good_regressions reacts.  n_hard_frames -> loop hard_frames_regressed: ANY new hard
    #                     finding on an existing baseline frame gates, regardless of severity magnitude.

    def _frame_gate(_syms, _Pm, _smi):
        core = W.whole_system_realism(_syms, _Pm)["realism_score"]
        try:
            _r = FV.run_full(_syms, _Pm, _smi)
            _extra = [x for x in _r.get("findings", []) if x.get("hard")
                      and not str(x.get("type", "")).startswith("core")]
            # ANY hard finding (core OR battery) => this frame carries a real defect the eye is confident
            # about; count it so the loop gates on a NEW one even when its severity is below the broken band.
            _frame_hard.append(int(sum(1 for x in _r.get("findings", []) if x.get("hard"))))
            try:    # READ-ONLY battery resolution: which detector types fired on this frame
                _seen_t = set()
                _seen_s = set()
                for _x in _r.get("findings", []):
                    _t = str(_x.get("type", "") or "?")
                    if not _x.get("hard"):
                        _seen_s.add(_t)
                        continue
                    _seen_t.add(_t)
                    _sv = float(_x.get("severity", 0.0) or 0.0)
                    # PER-TYPE worst severity (2026-07-29).  fv_types gives a COUNT per type, which
                    # says how often a detector fired but nothing about how badly.  Without a magnitude
                    # per type an axis cannot be calibrated or used as an A/B metric -- that is exactly
                    # why clash, the most frequent family in the eye, never had an owner.  One dict
                    # instead of a column per axis: every one of the 49 adapters becomes measurable,
                    # not just the ones somebody thought to add a column for.
                    if _sv > _frame_sev.get(_t, 0.0):
                        _frame_sev[_t] = _sv
                    if _sv > _fv_worst[0]:
                        _fv_worst[0] = _sv; _fv_worst[1] = _t
                for _t in _seen_t:                      # per-FRAME count (not per-finding)
                    _frame_types[_t] = _frame_types.get(_t, 0) + 1
                for _t in _seen_s:
                    _frame_soft[_t] = _frame_soft.get(_t, 0) + 1
                _frame_type_list.append(sorted(_seen_t))   # the census per frame
            except Exception:
                _frame_type_list.append(None)
                pass
            try:
                from delfin.weddell.detectors import causal_triage as _CT
                _tri = _CT.triage(_r.get("findings", []))
                _frame_roots.append(int(_tri.get("n_root_defects", 0)))
                # ...and keep WHAT the roots were, not just how many.  One count per FRAME per type
                # (a frame with two roots of the same type counts once), so the numbers read the same
                # way as fv_types: "on how many frames was this the root".
                _seen_rt, _seen_rl = set(), set()
                for _reg in (_tri.get("roots") or ()):
                    if not _reg.get("any_hard"):
                        continue                       # soft regions are not in n_root_defects either
                    _rt = (_reg.get("root") or {}).get("type")
                    _rl = (_reg.get("root") or {}).get("layer_name")
                    if _rt:
                        _seen_rt.add(_rt)
                    if _rl:
                        _seen_rl.add(_rl)
                for _t in _seen_rt:
                    _root_types[_t] = _root_types.get(_t, 0) + 1
                for _l in _seen_rl:
                    _root_layers[_l] = _root_layers.get(_l, 0) + 1
            except Exception:
                _frame_roots.append(None)
            return core + sum(float(x.get("severity", 0.0)) for x in _extra)
        except Exception:
            _battery_fail[0] += 1
            _frame_roots.append(None)
            _frame_hard.append(None)
            _frame_type_list.append(None)
            return core
    champ = {}
    if _CHAMPION_BEST_HIST and os.path.exists(_CHAMPION_BEST_HIST):
        for ln in open(_CHAMPION_BEST_HIST).read().splitlines()[1:]:
            p = ln.split("\t")
            if len(p) >= 2:
                try: champ[p[0]] = float(p[1])
                except ValueError: pass
    import glob
    rows = []
    for onf in sorted(glob.glob(os.path.join(pkg_dir, f"*_{tag}.xyz"))):
        rc = os.path.basename(onf)[:-(len(tag) + 5)]
        ccf = os.path.join(pkg_dir, f"{rc}_CCDC.xyz")
        if not os.path.exists(ccf):
            continue
        try:
            frames = list(R.parse_xyz_multiframe(onf))
            if len(frames) < 1:
                continue
            csd_atoms = R.parse_xyz_single(__import__("pathlib").Path(ccf))
            f0_heavy = R.heavy_only(frames[0][1])
            from collections import Counter
            csd_heavy = R.heavy_only(R.extract_metal_fragment(csd_atoms, Counter(s for s, _ in f0_heavy)))
            if not csd_heavy:
                continue
            # FORMULA-MATCH GUARD (user 2026-07-05): compare like-for-like ONLY — the build's heavy-atom
            # sum formula MUST equal the crystal fragment's (CH4 only vs CH4).  A mismatch (build kept
            # counter-ions/solvent the crystal-clean stripped, or a different protonation/component)
            # means DIFFERENT molecules -> RMSD/MolBar/topology are meaningless.  Flag as NOT-COMPARABLE
            # (own status, NO n_frames key) so it is excluded from the topology-gap denominator, not
            # mis-counted as a construction gap.
            _build_f = Counter(s for s, _ in f0_heavy)
            _cryst_f = Counter(s for s, _ in csd_heavy)
            if _build_f != _cryst_f:
                rows.append({"refcode": rc, "status": "formula_mismatch",
                             "build_formula": dict(_build_f), "crystal_formula": dict(_cryst_f)})
                continue
            try:
                from delfin.weddell.detectors import molbar_helper as MB
                ccdc_bc = MB.barcode(np.array([p for _, p in csd_heavy]), [s for s, _ in csd_heavy])
            except Exception:
                MB = None; ccdc_bc = None
            _smi_rc = _smiles_for(rc)                # for the per-frame gate battery (SMILES-topology etc.)
            _battery_fail[0] = 0                     # per-system: how many frames did the battery NOT judge?
            _frame_roots.clear()                     # per-system: causal root-defect count per frame
            _root_types.clear(); _root_layers.clear()   # ⚠ reset these TOO -- exactly the omission
            #                     that on 2026-07-31 turned fv_types into running grand totals and
            #                     inflated pyramidal_sp2 from 4382 to 19042 frames.
            _frame_hard.clear()                      # per-system: per-frame count of ANY hard finding
            _frame_type_list.clear()                 # per-system: the census per frame
            # ...and the FOUR accumulators declared next to _frame_hard but never reset with it
            # (found 2026-07-31).  _frame_hard was cleared here from the start, so n_hard_frames
            # is right; fv_types / fv_soft_types / fv_sev_by_type / fv_worst_* were RUNNING
            # TOTALS over every system validated so far in this call.  The rows say it plainly
            # once you look: 345 of 995 systems carry fv_types[pyramidal_sp2] LARGER than their
            # own n_frames, and one system has n_hard_frames=0 together with pyramidal_sp2=3 -- a
            # hard type on a system with no hard frame at all, i.e. somebody else's count.
            # Over the pool that inflated pyramidal_sp2 from 4382 frames (measured directly,
            # one structure at a time) to 19042.
            # These are READ-ONLY diagnosis columns: _frame_gate's return value, and with it
            # manifold_gate and every floor, never saw them -- so no past VERDICT is affected,
            # only every per-system reading taken from them (my own first ranking included).
            _frame_types.clear(); _frame_soft.clear(); _frame_sev.clear()
            _fv_worst[0] = 0.0; _fv_worst[1] = None
            rmsds, reals, _fkeys = [], [], []
            for _lbl, at in frames:
                fh = R.heavy_only(at)
                res = R.hungarian_kabsch_iter(csd_heavy, fh)
                rmsds.append(res["rmsd"] if res else 1e9)
                # reals[] is now the FULL gate_score (core + battery), not core realism alone.
                _P = np.array([p for _, p in at])
                reals.append(_frame_gate([s for s, _ in at], _P, _smi_rc))
                # GOODHART GUARD: a structural key per frame so DUPLICATE-frame PADDING cannot dilute
                # broken_frac (you can't game the gate by emitting a heap of identical GOOD frames —
                # nor hide broken ones).  Centre + round the coords (translation-invariant); identical/
                # near-identical frames collapse to one key, distinct isomers/conformers stay distinct.
                try:
                    _c = _P - _P.mean(axis=0)
                    _fkeys.append(hash(tuple(sorted(tuple(np.round(r, 1)) for r in _c))))
                except Exception:
                    _fkeys.append(id(at))
            # MULTI-METRIC best frame over the WHOLE MANIFOLD (manifold_gate.best_valid_over_manifold —
            # the single hardened scanner; import self-test proves it visits frames beyond frame0):
            # RMSD alone is too imprecise (a point-cloud distance after optimal permutation — a
            # topologically WRONG frame can score low).  The honest best is the min-RMSD frame that
            # ALSO (a) is chemically sane (Weddell realism < 3) AND (b) matches the CCDC connectivity
            # (MolBar barcode == crystal's).  The topo-callback caps expensive MolBar calls to the
            # closest few; once the cap is hit no further frame can qualify (returns None = an ALARM).
            # heavy-atom CONNECTIVITY graph key (delfin's own geometric bond model via W._neighbors,
            # Weisfeiler-Lehman hash: atom-order-invariant, distance-tolerant).  Used as a robust
            # crystal-match that does NOT suffer MolBar's distance-inferred false negatives.
            def _gkey(syms, P):
                try:
                    _, nbr = W._neighbors(list(syms), np.asarray(P, float))
                except Exception:
                    return None
                import hashlib
                lab = [str(s) for s in syms]
                for _ in range(3):
                    lab = [hashlib.md5((lab[i] + "|" + "".join(sorted(lab[j] for j in nbr[i]))).encode()
                                       ).hexdigest()[:8] for i in range(len(syms))]
                return tuple(sorted(lab))
            _cryst_gkey = _gkey([s for s, _ in csd_heavy], [p for _, p in csd_heavy])
            # COORDINATION-NUMBER GATE (2026-07-06, user-greenlit): the graph-key above is
            # coordination-BLIND (bd._geometric_bonds skips metals -> metal CN=0), so a build that
            # mis-coordinates the metal (one Re crystal: Re built 3-coord vs the 6-coord crystal) passes with
            # realism 0.0.  Fix = require the frame's metal-CN multiset to match the crystal's; see the
            # module-level _metal_cns / _cns_ok (calibrated: 0/250 FP on PERFECT, catches that wrong-CN type).
            _cryst_cns = _metal_cns([s for s, _ in csd_heavy], [p for _, p in csd_heavy])
            # FIX 1 (04.09.2026): `budget` and `cache` are NEW and are only read when
            # `DELFIN_EYE_MB_BUDGET_HONEST=1` -- otherwise the old branch runs with the
            # fixed 12 and everything is byte-identical.
            # The budget gets a floor of 12 so that on small manifolds the switch never
            # checks FEWER frames than today.
            _MB_HONEST = os.environ.get("DELFIN_EYE_MB_BUDGET_HONEST", "0") == "1"
            _n_real = sum(1 for _r in reals if _r < 3.0)
            _mb_state = {"checked": 0, "cache": {}, "_fk": _fkeys,
                         "n_real": _n_real, "budget": max(12, _n_real)}
            # 24.09.2026, DELFIN_EYE_TOPO_DONOR_IDENTITY, default off: the graph key skips the
            # metal and the CN gate counts bonds, so a frame bound through the WRONG atom (one Pt
            # selenoether complex "alt-bind-C": Pt-C instead of Pt-Se) with the right CN and an intact ligand skeleton
            # counted as topology-correct -- a capability the champion never had.  The user's rule:
            # the donor atom decides THAT a bond is made.  With the switch, the frame's geometric
            # metal donors must be exactly the SMILES donors mapped onto this frame (graph
            # isomorphism per element sequence, as SPEC_PER_ORDER); no mapping -> no change.
            _donor_id_on = os.environ.get("DELFIN_EYE_TOPO_DONOR_IDENTITY", "0") == "1"
            _donor_spec_cache = {}
            _donor_id_stats = {"checked": 0, "rejected": 0, "unmapped": 0}

            def _donor_identity_ok(k):
                if not _donor_id_on or not _smi_rc:
                    return True
                try:
                    from delfin.weddell.detectors import find_isomer_coverage as _ISO_d
                    _at = [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in frames[k][1]]
                    _seq = tuple(a[0] for a in _at)
                    if _seq not in _donor_spec_cache:
                        _sp = _ISO_d._graph_spec_from_smiles(_smi_rc, [("", _at)])
                        _donor_spec_cache[_seq] = None if (_sp is None or "error" in _sp) else _sp
                    _sp = _donor_spec_cache[_seq]
                    if _sp is None:
                        _donor_id_stats["unmapped"] += 1
                        return True
                    _mi = _ISO_d._find_metal(_at)
                    if _mi is None or _mi != _sp["mi"]:
                        return True
                    _geo = set(int(d) for d in _ISO_d._find_donors(_at, _mi, cn_cap=None))
                    _donor_id_stats["checked"] += 1
                    if _geo != set(int(d) for d in _sp["donors"]):
                        _donor_id_stats["rejected"] += 1
                        return False
                    return True
                except Exception:
                    return True

            def _topo_ok(k):
                fh = R.heavy_only(frames[k][1])
                # COORDINATION-NUMBER hard pre-gate (2026-07-06): a frame that builds the wrong metal
                # CN is NOT topology-correct, no matter what the ligand-skeleton graph-key OR MolBar
                # says — both infer bonds from distance and can miss M-L bonds (bd._geometric_bonds
                # skips metals entirely -> graph-key is coordination-blind; MolBar mis-reads dangling
                # donors).  This closes the wrong-CN blindspot (Re built 3-coord vs the 6-coord crystal,
                # realism 0.0, previously topo-correct).  See _cns_ok (|dCN|<=1 tolerated).
                if not _cns_ok(_cryst_cns, [s for s, _ in fh], [p for _, p in fh]):
                    return False
                if not _donor_identity_ok(k):
                    return False
                # TOLERANT connectivity path (user 2026-07-05): a realistic frame whose heavy-atom
                # connectivity graph == the crystal's counts as topology-correct EVEN IF MolBar's exact
                # barcode differs.  MolBar infers bonds from distance and gives FALSE NEGATIVES on
                # gas-phase M-L lengths (one system: a 0.64 A, realism-0.0 frame was wrongly flagged NO).
                # MolBar stays for isomer dedup; the crystal-match is now distance-tolerant.  A torn
                # frame's graph differs from the crystal -> correctly still fails.
                if reals[k] < 3.0 and _cryst_gkey is not None \
                        and _gkey([s for s, _ in fh], [p for _, p in fh]) == _cryst_gkey:
                    return True
                if MB is None or ccdc_bc is None:
                    return True                       # no MolBar -> realistic min-RMSD is the best-valid
                # ══ FIX 1 (04.09.2026): AN EXHAUSTED BUDGET MUST NOT TURN "NOT YET
                #    CHECKED" INTO "DOES NOT MATCH".
                #
                # `best_valid_over_manifold` scans in RMSD ORDER.  If a purely additive
                # mechanism appends frames with SMALLER RMSD that miss the cheap
                # graph-key path above, they consume the budget BEFORE the frame that
                # really matches.  This callback then returns `False` for a frame that
                # was NEVER checked:
                #     best_valid = None -> topo_correct_frame False -> capability_lost
                # `capability_lost` is a HARD term.  ⇒ APPENDING CAN DESTROY CAPABILITY
                # without any existing frame having been touched.
                #
                # Three changes, all behind DELFIN_EYE_MB_BUDGET_HONEST:
                #  (a) cache the barcode per STRUCTURE KEY -- exact duplicates then
                #      cost no budget (the champion carries 1135 copies in 323 systems).
                #  (b) couple the budget to the number of REALISTIC frames instead of
                #      the fixed 12.
                #  (c) report LOUDLY when the cap binds -- the same pattern the
                #      `DELFIN_EYE_BV_NO_RMSD_MAX` backstop below already follows.
                #
                # ⚠️ NO SOFTENING: a manifold in which REALLY no frame carries the
                #    crystal topology still yields None -- there every frame fails on
                #    the barcode, not on the cap.
                # ⚠️ Default OFF -> byte-identical.
                if _MB_HONEST:
                    _fk = _mb_state.get("_fk")
                    _key = None
                    if _fk is not None and k < len(_fk):
                        _key = _fk[k]
                        if _key in _mb_state["cache"]:
                            return _mb_state["cache"][_key]
                    if _mb_state["checked"] >= _mb_state["budget"]:
                        if not _mb_state.get("bound_warned"):
                            _mb_state["bound_warned"] = True
                            print("[eye] ⚠ MolBar budget %d EXHAUSTED at %d "
                                  "realistic frames -- further frames remain "
                                  "UNCHECKED (not: non-matching)."
                                  % (_mb_state["budget"], _mb_state.get("n_real", -1)),
                                  file=sys.stderr)
                        return False
                    bc = MB.barcode(np.array([p for _, p in fh]), [s for s, _ in fh])
                    _mb_state["checked"] += 1
                    _res = bc is not None and bc == ccdc_bc
                    if _key is not None:
                        _mb_state["cache"][_key] = _res
                    return _res
                if _mb_state["checked"] >= 12:
                    return False                      # cap reached -> treat remaining as non-matching
                bc = MB.barcode(np.array([p for _, p in fh]), [s for s, _ in fh])
                _mb_state["checked"] += 1
                return bc is not None and bc == ccdc_bc
            # 19.09.2026, DELFIN_EYE_REF_OWN_POLYHEDRON, default off: the crystal-matching
            # reference frame (best_valid = min-RMSD topo-valid) must lie in the CRYSTAL'S polyhedron.
            # One Re(d3) OC-6 crystal: a PRISM frame had the lowest RMSD (1.469, it carried the
            # crystal's backbone rotamers), so every *_bv_sev column described a prism; dropping the
            # prisms moved the reference to an octahedron (1.593) and torsion_bv_sev 0 -> 56.9 read as
            # a regression of the build.  The isomer-coverage analysis (which classifies each frame's
            # own polyhedron under DELFIN_EYE_FRAME_OWN_POLYHEDRON) is run here once and reused below.
            _icov_pre = None
            _other_pre = set()
            if os.environ.get("DELFIN_EYE_REF_OWN_POLYHEDRON", "0") == "1":
                try:
                    _smi_pre = _smiles_for(rc)
                    if _smi_pre:
                        from delfin.weddell.detectors import find_isomer_coverage as _ISO_pre
                        _vfk_pre = {_fkeys[_k] for _k in range(min(len(reals), len(_fkeys))) if reals[_k] < 3.0}
                        _icov_pre = _ISO_pre.analyse_complex(__import__("pathlib").Path(onf), _smi_pre,
                                                             ccdc_xyz=ccf, valid_fkeys=_vfk_pre)
                        _other_pre = set(_icov_pre.get("other_polyhedron_fkeys") or [])
                except Exception:
                    _icov_pre = None
                    _other_pre = set()
            # 28.09.2026: DELFIN_EYE_BV_TRACE=<file> -- one line per frame the best_valid scan
            # examines: rmsd, realism, other-polyhedron, CN gate, donor identity, graph-key match and the
            # final _topo_ok verdict, so a 'no valid frame' can be read instead of guessed (one system: 21
            # identical frames valid in one arm, none in the other).  Pure observability, default off.
            _bv_tf = os.environ.get("DELFIN_EYE_BV_TRACE")
            if _bv_tf:
                _topo_ok_inner = _topo_ok

                def _topo_ok(k):
                    _res = _topo_ok_inner(k)
                    try:
                        _fh_ = R.heavy_only(frames[k][1])
                        _cns = _cns_ok(_cryst_cns, [s for s, _ in _fh_], [p for _, p in _fh_])
                        _don = _donor_identity_ok(k)
                        _gk = (_cryst_gkey is not None and _gkey([s for s, _ in _fh_], [p for _, p in _fh_]) == _cryst_gkey)
                        with open(_bv_tf, "a") as _f:
                            _f.write(f"{rc} k={k} lbl={str(frames[k][0])[:28]} rmsd={rmsds[k]:.3f} real={reals[k]:.2f} "
                                     f"other={_fkeys[k] in _other_pre if k < len(_fkeys) else None} cns={_cns} frame_cn={_metal_cns([s for s, _ in _fh_], [p for _, p in _fh_])} cryst_cn={_cryst_cns} donor={_don} gkey={_gk} ok={_res}\n")
                    except Exception as _e:
                        pass    # a failing trace must never fail the eye
                    return _res
            best_valid = None
            _bv_own_poly = None          # True = chosen among crystal-polyhedron frames, False = fallback, None = REF_OWN off
            if _other_pre and len(_fkeys) >= len(rmsds):
                best_valid = _MG.best_valid_over_manifold(
                    rmsds, reals, lambda k: (_fkeys[k] not in _other_pre) and _topo_ok(k), realism_cut=3.0)
                _bv_own_poly = True if best_valid is not None else None
            if best_valid is None:
                best_valid = _MG.best_valid_over_manifold(rmsds, reals, _topo_ok, realism_cut=3.0)
                if os.environ.get("DELFIN_EYE_REF_OWN_POLYHEDRON", "0") == "1" and best_valid is not None:
                    _bv_own_poly = (None if _icov_pre is None else (True if not _other_pre else False))
        except Exception as e:
            rows.append({"refcode": rc, "status": f"err:{type(e).__name__}"})
            continue
        rb = int(np.argmin(rmsds))                          # raw min RMSD (may be a point-cloud artifact)
        f0 = rmsds[0]                                        # THE PRODUCT = emitted frame-0
        bv = rmsds[best_valid] if best_valid is not None else None   # topo-correct + realistic + min-RMSD
        # bond-length + angle deviation of the best-VALID frame vs CCDC (matched heavy atoms by
        # nearest-same-element after Kabsch) — Mogul-style precision beyond RMSD.
        bond_dev = ang_dev = None
        poly_build = poly_ccdc = None; poly_match = None
        poly_cshm_vs_ccdc = None; poly_cshm_ccdc_self = None   # CCDC-anchored poly distortion + the crystal's own baseline
        coord_cn_build = coord_cn_ccdc = None; coord_cn_match = None
        # ===== THE CRYSTAL DOES NOT DEPEND ON THE BUILD ================================
        # Measured 18.08.2026 over four archives: `poly_build == null` is in 98.63 % of
        # cases THE SAME BIT as `ALARM_no_valid` -- because the `if best_valid is not None`
        # directly below gates the WHOLE block, including `poly_ccdc`.
        # So the crystal is not even asked when the BUILD delivers no valid frame.
        # Consequence: 2623 systems (28.7 %, 23.4 % of the hard-defect mass) carry
        # `poly_ccdc = null` for pure control-flow reasons, and every discriminator that
        # sets `poly_ccdc` against `poly_build` is structurally blind -- the cell
        # "crystal has a shape, build has none" is empty by construction, not
        # chemically.  Exactly that nearly defeated a cause-or-consequence question today.
        #
        # `poly_ccdc` and `poly_cshm_ccdc_self` depend exclusively on `csd_atoms`.
        # They belong BEFORE the gate.
        #
        # ⚠ EYE CHANGE -- NEVER measure it with an A/B of two builds; revalidate the
        # SAME build under both eyes and compare.  An eye change judges the same build
        # differently; an A/B would read the ruler change as a build difference.
        #
        # DELFIN_EYE_POLY_CCDC_UNGATED (default 0 -> byte-identical).
        if os.environ.get("DELFIN_EYE_POLY_CCDC_UNGATED", "0") == "1":
            try:
                from delfin.weddell.detectors import metric_coord_shape as _MCS0
                _pc0 = _MCS0.coord_shape([s for s, _ in csd_atoms],
                                         np.array([p for _, p in csd_atoms]))
                if _pc0:
                    poly_ccdc = _pc0[0].get("shape")
                    poly_cshm_ccdc_self = _pc0[0].get("cshm")
            except Exception:
                pass
        if best_valid is not None:
            try:
                bond_dev, ang_dev = _geom_dev_vs_ccdc(R, np.array, R.heavy_only(frames[best_valid][1]), csd_heavy)
            except Exception:
                pass
            try:                       # POLYHEDRON QUALITY: does the build realise the crystal's coordination shape?
                from delfin.weddell.detectors import metric_coord_shape as MCS
                pc = MCS.coord_shape([s for s, _ in csd_atoms], np.array([p for _, p in csd_atoms]))
                poly_ccdc = pc[0].get("shape") if pc else None
                poly_cshm_ccdc_self = pc[0].get("cshm") if pc else None   # crystal's OWN CShM to its polyhedron
                # COMPLETENESS, not min-RMSD chance.  poly is the CCDC-ANCHORED floor (matched median 0.25 vs
                # mismatch 8.05, VALIDATED 2026-07-14) -- BUT it was read off the single best_valid (min-RMSD)
                # frame, and RMSD is a point-cloud distance that the project explicitly distrusts: an ADDED
                # sibling with a marginally lower RMSD but the WRONG polyhedron then hijacked the report
                # (one system: an OC-6 at rmsd 0.665 outranked the correct TPR-6 at 0.669 -> the floor fired on a
                # 50->100% completeness WIN, the crystal's TPR-6 still built at cshm 0.676).  The floor's
                # INTENT is "does the manifold REALISE the crystal polyhedron?" -> scan ALL realistic frames
                # and keep the BEST (min) donor-cloud CShM to the CRYSTAL shape.  Still fires when NO frame
                # realises it (min stays high); no longer punishes adding the right isomer.  poly_build =
                # that best-fitting frame's shape.  (User 2026-07-16: 3/1000 "regressions" were wins the
                # min-RMSD frame hid -- fix measures per-manifold presence, not one frame's luck.)
                _scan = [k for k in range(len(frames)) if reals[k] < 3.0]
                if best_valid is not None and best_valid not in _scan:
                    _scan = [best_valid] + _scan
                for k in _scan[:60]:
                    try:
                        _bat = frames[k][1]
                        pb = MCS.coord_shape([s for s, _ in _bat], np.array([p for _, p in _bat]))
                    except Exception:
                        continue
                    if not pb:
                        continue
                    _sh = pb[0].get("shape")
                    if poly_build is None:
                        poly_build = _sh                       # first realistic frame = representative display
                    _c = (pb[0].get("cshm_all", {}) or {}).get(poly_ccdc)
                    if _c is not None and (poly_cshm_vs_ccdc is None or _c < poly_cshm_vs_ccdc):
                        poly_cshm_vs_ccdc = _c
                        poly_build = _sh                       # the shape of the CRYSTAL-closest frame
                    if _sh == poly_ccdc:
                        poly_match = True                      # SOME realistic frame realises the crystal shape
                if poly_match is None and poly_build is not None:
                    poly_match = (poly_build == poly_ccdc)
            except Exception:
                pass
            try:                       # COORDINATION-NUMBER diagnostic (the CN-gate; folded into _topo_ok above)
                coord_cn_ccdc = list(_cryst_cns) if _cryst_cns is not None else None
                _bch = R.heavy_only(frames[best_valid][1])
                _bc = _metal_cns([s for s, _ in _bch], [p for _, p in _bch])
                coord_cn_build = list(_bc) if _bc is not None else None
                if _cryst_cns is not None and _bc is not None and len(_bc) == len(_cryst_cns):
                    # The CN gate was built to catch the coordination blindspot (topo_correct skips
                    # the metal in the graph key, so a DECOORDINATED frame passes it).  It then
                    # allowed a total deviation of <= 1 -- which is EXACTLY the defect it exists to
                    # catch: losing one donor.  One reference crystal: build CN [4], crystal CN [5], match=True,
                    # poly "SS-4 seesaw" vs "SPY-5 square pyramid" (a seesaw IS a square pyramid
                    # minus a ligand).  Two guards looking away at the same frame.
                    # Exact by default.  EYE_CN_TOL exists to reproduce the old reading, never to
                    # silence a real one; if hapto centroids cause false alarms on clean CCDC, the
                    # fix belongs in _metal_cns (hapto counting), not in a tolerance.
                    _tol = int(os.environ.get("EYE_CN_TOL", "0"))
                    coord_cn_match = sum(abs(a - b) for a, b in zip(_bc, _cryst_cns)) <= _tol
            except Exception:
                pass
        # LEVEL 2 — MANIFOLD COMPLETENESS (user 2026-07-07: fold into the gate).  Use
        # find_isomer_coverage (COORD-ISOMER granularity, conformer-invariant _fingerprint) so
        # n_realized is comparable to n_expected: n_missing = coordination isomers the manifold
        # LACKS (completeness is sacred), n_duplicate_labels = redundant frames ("not too many
        # identical structures").  Falls back to the MolBar completeness only if coverage errors.
        # ISOMER COMPLETENESS (L2) -- coverage is PRIMARY, MolBar is a FLAGGED cross-check.
        # find_isomer_coverage is NOT "RMSD" (a persistent misnomer): it maps the donors onto the ideal-
        # polyhedron vertices (Kabsch best-permutation) and forms a DISCRETE configuration fingerprint
        # GROUNDED in the Polya-expected isomer set, so it is polyhedron-AWARE and PHYSICALLY BOUNDED
        # (n_realized <= n_expected, always).  That makes it the right primary for coordination-isomer
        # completeness.  Raw MolBar-distinct is NOT a valid isomer count for organometallics: its
        # distance-inferred bonds are unstable at floppy M-L lengths, so its full barcode OVER-splits
        # conformers into fake isomers -- MEASURED 2026-07-13 it EXCEEDED the theoretical maximum on
        # 42/121 CN6 systems (one system: molbar 24 vs theory 2), while coverage exceeded it on 0/121; and its
        # connectivity section is polyhedron-BLIND (Oh vs TPR share a bond graph -> merged).  So MolBar
        # rides ALONGSIDE as a cross-check, never as the authoritative count.  Everything is recorded on
        # EVERY row so nothing is silent (User: use all signals; RMSD never authoritative; the eye must
        # SEE the discrepancy and reconcile it against the theory):
        #   n_isomers_built         = coverage (primary, grounded, <= theory)
        #   n_isomers_built_molbar  = MolBar-distinct over VALID frames (cross-check, may exceed theory)
        #   dedup_method            = how the PRIMARY count was produced
        #   isomer_count_uncertain  = the cross-check could NOT confirm the count (MolBar disagrees or
        #                             exceeds theory) -> the eye SEES that this system's count is soft.
        n_iso = n_theory = n_missing_iso = n_dup_iso = iso_cov = None
        n_iso_molbar = None
        dedup_method = "none"                            # never silent: every row carries what produced n_iso
        isomer_count_uncertain = None
        ccdc_iso_realized = None                         # HARD FLOOR: crystal's isomer built? (always-valid)
        ccdc_iso_fp = ccdc_iso_in_exp = None
        # BEFORE the try -- otherwise NameError when the row is built, if `smi` is empty or
        # the coverage analysis throws.  (Exactly that would have broken my own addition of 28.08.)
        cn_vote_source = cn_all_frames = cn_n_voters = None
        spec_source = geom_source = spec_fallback_reason = None      # see below
        n_spec_orders = n_spec_orders_failed = n_frames_other_polyhedron = None
        n_frames_donor_mismatch = None
        _other_fk = set()   # content keys of frames of another polyhedron than the crystal
        # ---- WHAT WAS BUILT, INDEPENDENT OF THE EXPECTED SET (28.08.2026) ---------
        # `n_isomers_built` is NOT "how many isomers were built" but
        # `n_realized_in_expected` = |built ∩ expected| (see below).  If the EXPECTED set
        # changes between two arms, the gate compares two different quantities.
        # MEASURED on 9260 systems: on one system `built 1 -> 0` falls while
        # `theory 12 -> 2` and the MolBar cross-check `1 -> 8` RISES.
        # The detector has long computed `n_realized_distinct` and `n_extra_realized`
        # (find_isomer_coverage) -- they NEVER reached the row.
        # ⚠ THIRD INSTANCE of the same defect in one day (after `cn_vote_source` and
        #   `PUCKER_TRACE`): a diagnostic field that never leaves the detector is not
        #   an instrument -- its absence looks like a finding.
        # ⛔ CHANGES NO TERM.  Purely additive output; the gate keeps reading `n_iso`.
        n_iso_distinct = n_iso_extra = n_theory_raw = None
        iso_theory_chel = None   # 30.09.2026, DELFIN_EYE_THEORY_CHELATE_CHIRAL
        iso_gate_own = None      # 30.09.2026, DELFIN_EYE_GATE_OWN_POLYHEDRON
        iso_cc_own = None        # 09.10.2026, DELFIN_EYE_CRYSTAL_ISO_OWN_POLYHEDRON
        poly_angle_dev_mean = poly_angle_dev_max = None  # POLY QUALITY: per-donor deviation from the ideal
                                                         # polyhedron vertices (deg), over realized isomers --
                                                         # how DEFORMED the built polyhedra are (0=ideal).
        try:
            smi = _smiles_for(rc)
            if smi:
                from delfin.weddell.detectors import find_isomer_coverage as ISO
                # EYE PRIO 1 (User 2026-07-15): ccdc_isomer_realized must require a TOPOLOGY-VALID frame.
                # The crystal-isomer floor previously counted BROKEN frames -> it over-reported (one system
                # with no valid frame said realized=true though inspect/MolBar says CCDC-ISOMER-MISSING; a second
                # the same, producing a FALSE ccdc_isomer_lost in an A/B).  Thread the valid-frame set (reals[k] <
                # 3.0 -- the SAME broken threshold the MolBar cross-check below already uses), matched by
                # the translation-invariant content key _fkeys so it is robust to the two parsers' frame
                # order.  Byte-identical unless DELFIN_EYE_ISOMER_VALID_FRAME=1 (analyse_complex ignores it).
                _vfk = {_fkeys[_k] for _k in range(min(len(reals), len(_fkeys))) if reals[_k] < 3.0}
                icov = (_icov_pre if (_icov_pre is not None and _icov_pre.get("refcode") in (None, rc))
                        else ISO.analyse_complex(__import__("pathlib").Path(onf), smi, ccdc_xyz=ccf, valid_fkeys=_vfk))
                # HARD FLOOR: the isomer that crystallised MUST be built (always-valid completeness).
                ccdc_iso_realized = icov.get("ccdc_isomer_realized")
                ccdc_iso_fp = icov.get("ccdc_isomer_fp")            # the crystal's coord-isomer (named)
                ccdc_iso_in_exp = icov.get("ccdc_isomer_in_expected")
                # ---- MAKE THE CN CHOICE VISIBLE (28.08.2026) ------------------------------
                # `find_isomer_coverage` sets `cn_vote_source` / `cn_all_frames` /
                # `cn_n_voters` as soon as `DELFIN_EYE_CN_VOTE_VALID_ONLY` is on -- built
                # precisely so the CN choice can be checked afterwards.  They were NEVER
                # copied into the row (0 hits in this file), so the instrument was dead:
                # their absence looked like "switch was off", and on 28.08. I nearly read
                # it that way.  Only the version history of the queue could prove that the
                # switch was on.
                # ⚠ A diagnostic field that never leaves the detector is not an instrument --
                #   the same construction as the trace that never arrived.
                cn_vote_source = icov.get("cn_vote_source")
                cn_all_frames = icov.get("cn_all_frames")
                cn_n_voters = icov.get("cn_n_voters")
                # where the EXPECTATION came from (smiles_graph / frame_vote) and why a
                # graph spec fell back -- None when DELFIN_EYE_SPEC_FROM_GRAPH is off
                spec_source = icov.get("spec_source")
                geom_source = icov.get("geom_source")
                spec_fallback_reason = icov.get("spec_fallback_reason")
                # 19.09.2026: per-order spec and own-polyhedron counters -- a diagnostic field
                # that never leaves the detector is not an instrument (28.08.)
                n_spec_orders = icov.get("n_spec_orders")
                n_spec_orders_failed = icov.get("n_spec_orders_failed")
                n_frames_other_polyhedron = icov.get("n_frames_other_polyhedron")
                n_frames_donor_mismatch = (_donor_id_stats["rejected"] if _donor_id_on else None)
                _other_fk = set(icov.get("other_polyhedron_fkeys") or [])
                # see the block before the try: the build without the expectation filter.
                n_iso_distinct = icov.get("n_realized_distinct")
                n_iso_extra = icov.get("n_extra_realized")
                n_theory_raw = icov.get("n_expected_raw")
                iso_theory_chel = icov.get("theory_chelate_chiral")   # None unless the switch is on
                # DELFIN_EYE_GATE_OWN_POLYHEDRON: the detector already put the OWN polyhedron's counts into
                # n_expected / n_realized_in_expected / n_missing / coverage_pct, so n_theory, n_iso,
                # n_missing_iso, iso_cov -- and with them manifold_gate, ALARM_incomplete and every loop.py
                # term that reads these row names -- follow.  The sums travel beside them, report only.
                if icov.get("ccdc_isomer_n_frames_own") is not None:
                    iso_cc_own = (icov.get("ccdc_isomer_realized_forcemap"), icov.get("ccdc_isomer_n_frames_own"))
                if icov.get("isomer_gate_scope") is not None:
                    iso_gate_own = {k: icov.get(k) for k in (
                        "isomer_gate_scope", "isomer_gate_polyhedron", "isomer_gate_polyhedron_source",
                        "n_expected_all_polyhedra", "n_realized_all_polyhedra",
                        "n_missing_all_polyhedra", "coverage_pct_all_polyhedra", "per_polyhedron")}
                # POLY QUALITY (essential, co-equal with completeness -- User 2026-07-13 "strongly deformed"):
                # coverage's per-donor Kabsch residual to the ideal vertices IS the deformation.  Convert
                # resid=2(1-cos t) back to the per-donor angular deviation in degrees (0=ideal polyhedron).
                import math as _mq
                _r2deg = lambda r: (round(_mq.degrees(_mq.acos(max(-1.0, min(1.0, 1.0 - r / 2.0)))), 1)
                                    if isinstance(r, (int, float)) else None)
                poly_angle_dev_mean = _r2deg(icov.get("mean_resid_per_donor"))
                poly_angle_dev_max = _r2deg(icov.get("max_resid_per_donor"))
                if icov.get("status") == "ok" and icov.get("n_expected") is not None:
                    n_theory = icov.get("n_expected")
                    n_iso = icov.get("n_realized_in_expected", icov.get("n_realized_distinct"))
                    n_missing_iso = icov.get("n_missing")
                    n_dup_iso = icov.get("n_duplicate_labels")
                    iso_cov = icov.get("coverage_pct")
                    dedup_method = "coverage_fingerprint"
                else:                                        # coverage engine can't enumerate this system
                    from delfin.weddell.detectors import find_isomer_completeness as IC
                    # 18.09.2026 (DELFIN_EYE_ISOMERS_VALID_ONLY): the polyhedron-free fallback counted
                    # EVERY distinct frame as an isomer -- a collapsed conformer of an organic molecule too.
                    # The clean gate then "lost isomers" by dropping exactly the hard frames (an organic
                    # run: 8 -> 7 frames, hard 1 -> 0, counted as isomers_lost).  With the switch, only
                    # frames the eye itself holds VALID (reals < 3.0, the MolBar cross-check's rule) count;
                    # if none is valid the full list is used so a broken manifold still reports its size.
                    _cc_in = frames
                    if os.environ.get("DELFIN_EYE_ISOMERS_VALID_ONLY", "0") == "1":
                        _cc_valid = [frames[_k] for _k in range(len(frames))
                                     if _k < len(reals) and reals[_k] < 3.0]
                        if _cc_valid:
                            _cc_in = _cc_valid
                    cc = IC.completeness(_cc_in, smi)        # polyhedron-free fallback (rare)
                    n_iso = cc.get("n_built_distinct"); n_theory = cc.get("n_theory")
                    dedup_method = cc.get("dedup_method") or "completeness"
                # CROSS-CHECK (never authoritative): distinct MolBar barcodes over the VALID frames.
                # Convert validate()'s (label, atoms) frames to (symbols, coords) so MolBar actually runs;
                # restrict to reals[k] < 3.0.  Its DISAGREEMENT with coverage, reconciled against theory,
                # is what the eye records -- it does NOT change n_isomers_built.
                try:
                    from delfin.weddell.detectors import molbar_helper as _MBH
                    _MB_CAP = 60                          # bound MolBar cost (matches distinct_built)
                    _valid_at = [frames[_k][1] for _k in range(len(frames))
                                 if _k < len(reals) and reals[_k] < 3.0][:_MB_CAP]
                    if _valid_at:
                        _mb_frames = [([s for s, _ in _at], np.array([p for _, p in _at]))
                                      for _at in _valid_at]
                        _, _bcs = _MBH.distinct_barcodes(_mb_frames)
                        _ok = [b for b in _bcs if b is not None]
                        if _ok:
                            n_iso_molbar = len(set(_ok))   # distinct VERIFIED barcodes (no None inflation)
                except Exception:
                    pass
                # Reconcile the two measures against theory so the eye SEES an unreliable count: the
                # cross-check failed to confirm coverage if MolBar exceeds the physical max (noise regime)
                # or simply disagrees.  Does NOT alter the primary count -- it makes the softness visible.
                if n_iso_molbar is not None and n_iso is not None:
                    _mb_over_theory = (n_theory is not None and n_iso_molbar > n_theory)
                    isomer_count_uncertain = bool(_mb_over_theory or n_iso_molbar != n_iso)
        except Exception:
            pass
        # NORTH-STAR "no broken structure IN the manifold" (report-only; same realism<3.0 cut the
        # eye already uses for best_valid).  A frame is BROKEN if chemically insane (torn/collapse/
        # clash -> realism>=3.0).  n_broken -> 0 for EVERY manifold = every emitted structure perfect.
        _nbroken = int(sum(1 for r in reals if r >= 3.0))          # RAW count (reported)
        # GOODHART-ROBUST broken fraction over DISTINCT structures (padding-immune): collapse duplicate
        # frames by their structural key, keeping the WORST gate per distinct structure, so neither a
        # heap of GOOD duplicates (would dilute a raw fraction) NOR hiding a broken one can game the
        # gate.  broken_frac / manifold_clean below use THIS distinct set.
        _seen_gate = {}
        for _k, _r in zip(_fkeys, reals):
            if _k not in _seen_gate or _r > _seen_gate[_k]:
                _seen_gate[_k] = _r
        _reals_distinct = list(_seen_gate.values()) or list(reals)
        _nbroken_distinct = int(sum(1 for r in _reals_distinct if r >= 3.0))
        # ---- THE FRAME IDENTITY MUST LEAVE THE EYE (28.08.2026) ---------------
        #
        # `_fkeys` (computed above) is a translation-invariant CONTENT key per frame,
        # built explicitly as a Goodhart guard against duplicate padding.  It is used
        # twice (`_vfk` above, the de-duplication here) and NEVER reached the row --
        # the thirteenth instance of "the mechanism already exists, but its result
        # does not arrive".
        #
        # WHAT IT IS NEEDED FOR.  The gate asks aggregate questions of a set that has
        # changed its SIZE -- that is where all four defects measured on 28.08. come
        # from (`all()` over growing rings · single-anchor `caq` · `poly_build` instead
        # of `poly_match` · maximum-over-frames for the torn-bond axis).  With the keys
        # in the row, a construction loop can ask FIRST, per system:
        #       are ALL frames of the baseline arm still present in the candidate?
        # If the answer is YES, nothing was destroyed, and NO loss term applies to
        # this system -- by construction, not by exception.
        # MEASURED: additive levers 597/600 (99.5 %) subset-faithful, a refiner 0/40.
        # The test separates the two classes more sharply than anything else.
        #
        # ⛔ CHANGES NO TERM.  Purely additive output; the gate reads it only once it is
        #    rebuilt for that -- and that is a separate decision to be measured on its own.
        # ⚠️ LIMIT, shipped with it: the rounding is 0.1 A (`np.round(r, 1)`).
        #    Two GENUINELY different frames can collide, a small real degradation can
        #    hide.  Whoever gates on it must calibrate the rounding first -- which is
        #    why the number stands beside it as its own column.
        _fk_list = sorted(str(_k) for _k in _fkeys)
        _fk_digest = __import__("hashlib").sha1(("|".join(_fk_list)).encode()).hexdigest()[:16]
        # DECOORD (2026-07-06): a donor that decoordinates in a MINORITY of frames drops that frame's
        # metal-CN below the manifold's OWN modal CN.  A lost donor only nudges realism to ~0.55 (< the
        # 3.0 broken cut) so n_broken MISSES it -> count it explicitly here so the LOOP GATE sees the
        # metallacycle-rotation / donor-eject defect (else a fix for it is unmeasurable in validate).
        _decoord = 0; _modal_cn = None
        try:
            from collections import Counter as _Cnt
            _cns = []
            for _lbl, _at in frames:
                _mc = _metal_cns([s for s, _ in _at], [p for _, p in _at])
                _cns.append(sum(_mc) if _mc is not None else None)
            _valid_cn = [c for c in _cns if c is not None]
            if _valid_cn:
                _modal_cn = _Cnt(_valid_cn).most_common(1)[0][0]
                _decoord = int(sum(1 for c in _cns if c is not None and c < _modal_cn))
        except Exception:
            pass
        # FRAME CONSISTENCY (2026-07-29): every frame of a manifold must be the SAME COMPOUND.  Cheap
        # and exact -- compare atom count and the sorted element multiset against frame 0.  Measured on
        # 3000 census systems: atom mismatch 0.100 %, element change 6.333 %.  The element-change case
        # is the alarming one: a manifold whose frames do not share a composition is not a set of
        # isomers at all.  Bond-graph drift is NOT checked here on purpose (70 % of systems, because a
        # different M-L connectivity is precisely what a coordination isomer is).
        _fc_atoms = _fc_elems = None
        _fc_where = None
        try:
            if frames:
                _f0s = [s for s, _ in frames[0][1]]
                _n0 = len(_f0s)
                _e0 = tuple(sorted(_f0s))
                _bad_n = [i for i, (_l, _a) in enumerate(frames) if len(_a) != _n0]
                _bad_e = [i for i, (_l, _a) in enumerate(frames)
                          if tuple(sorted(s for s, _ in _a)) != _e0]
                _fc_atoms = not _bad_n
                _fc_elems = not _bad_e
                if _bad_n or _bad_e:
                    _fc_where = (f"atoms@{_bad_n[:6]}" if _bad_n else "") + \
                                (f" elems@{_bad_e[:6]}" if _bad_e else "")
                    _fc_where = _fc_where.strip() or None
        except Exception:
            pass
        # ISOMER HONESTY (2026-07-29).  The eye could count frames but not say whether an EXTRA frame
        # is a real isomer.  That blocked every judgement about completeness GAINS -- and the loop gate
        # punishes them: on one Zn complex, 3 -> 4 frames left all three originals untouched (Zn-N 2.05 on both
        # sides, third-decimal differences) while broken_frac went 0/3 -> 1/4 and hard_frames_regressed
        # fired.  Nothing had got worse; the manifold had grown.
        # Reference-free, from primitives the eye already owns.  Two SEPARATE questions, because
        # conflating them was my first mistake here:
        #   isomer_distinct_n  -- how many DISTINCT coordination isomers the manifold really contains.
        #                         The fingerprint is the donor multiset plus which donor elements sit
        #                         TRANS, so it separates cis/trans/fac/mer without a reference.  Two
        #                         frames sharing a fingerprint are CONFORMERS of one isomer -- entirely
        #                         legitimate, and the user's rule is that every chemically relevant
        #                         conformer stays.  My first cut called them "duplicate artifacts",
        #                         which would have labelled real chemistry as garbage; that Zn complex's
        #                         frame 1 showed it immediately.
        #   isomer_artifact_n  -- frames that are not an isomer at all: metal CN below the manifold's
        #                         OWN modal CN, i.e. a fragment that lost a donor.
        # The collapse case (an M-L bond under the covalent floor) is deliberately NOT re-judged here;
        # find_ml_bond_length owns it and does it pair-specifically, which is stricter than anything a
        # global factor could do.
        # NEVER suppresses or reorders a frame -- completeness is holy.  It writes a verdict, nothing else.
        _iso_distinct = _iso_artifact = None
        _iso_where = None
        # ═══ THE ASSIGNMENT PER FRAME -- computed and thrown away until now (30.08.2026) ══
        #
        # OCCASION (user): "bring the isomer assignment per frame into the eye.  and we
        # must keep in mind that one isomer can have many conformers."
        #
        # The loop below has always computed a coordination-isomer fingerprint per frame
        # and put it into a SET -- after that only `len(_fps)` survives.  So "which frame
        # is which isomer?" could not be asked, and consequently neither could the
        # question whether a BROKEN frame is the ONLY carrier of its isomer.  Exactly
        # that decides whether it may be discarded (30.08.: 556 systems carry the
        # crystal isomer without a valid frame, 64 % of them with several isomers in
        # the manifold).
        #
        # 🔑 GROUP = ISOMER, GROUP SIZE = CONFORMERS.  Two frames with the same
        #    fingerprint are THE SAME isomer in another conformation.  Only with that
        #    can "broken and redundant" be separated from "broken and unique" --
        #    and without this separation no frame may be discarded.
        #
        # ⚠️ `_iso_distinct` stays exactly the same number: the group numbers come from
        #    THE SAME key that already went into the set.  New are only three output
        #    fields, and the switch stays at default OFF -> byte-identical.
        # ⚠️ The fallback `("mono", _i)` turns every non-fingerprintable frame into a
        #    group of its OWN.  That was so before and inflates `_iso_distinct`; the
        #    group sizes inherit the error.  Therefore `iso_fp_failed` is written
        #    alongside -- where it is > 0, the sizes are NOT a conformer count.
        _iso_frame_group = _iso_group_sizes = _iso_fp_failed = None
        try:
            if frames and os.environ.get("DELFIN_EYE_ISOMER_HONESTY", "0") == "1":
                _fps = set()
                _bad = []
                _fp_ix = {}            # fingerprint -> running group number
                _grp = []              # per frame the group number, None = no contribution
                _nfail = 0
                for _i, (_l, _at) in enumerate(frames):
                    _cn = _cns[_i] if _i < len(_cns) else None
                    if _modal_cn is not None and _cn is not None and _cn < _modal_cn:
                        _bad.append((_i, f"decoord-cn{_cn}-of-{_modal_cn}"))
                        _grp.append(None)
                        continue          # a fragment contributes no isomer
                    try:
                        _fp = _coord_isomer_fp([s for s, _ in _at],
                                               np.asarray([p for _, p in _at], float))
                    except Exception:
                        _fp = None
                    if _fp is None:
                        _nfail += 1
                    _key = _fp if _fp is not None else ("mono", _i)
                    _fps.add(_key)
                    if _key not in _fp_ix:
                        _fp_ix[_key] = len(_fp_ix)
                    _grp.append(_fp_ix[_key])
                _iso_distinct = len(_fps)
                _iso_artifact = len(_bad)
                _iso_where = ("; ".join(f"f{i}:{v}" for i, v in _bad[:8]) or None)
                _iso_frame_group = _grp
                _iso_fp_failed = _nfail
                # How many frames (= conformers) does each isomer carry?  A 1 means:
                # this isomer hangs on ONE single frame -- if it goes, the isomer goes.
                # Index = group number from `_iso_frame_group`.
                _sz = [0] * len(_fp_ix)
                for _g in _grp:
                    if _g is not None:
                        _sz[_g] += 1
                _iso_group_sizes = _sz
        except Exception:
            pass
        # ===== THE MANIFOLD GATE (user 2026-07-07: "fold level 2 into the gate") =====
        # ONE per-system number the loop minimises, folding Level 3 (frame quality) AND Level 2
        # (manifold completeness + redundancy) so the never-worse decision optimises for MISSING
        # ISOMERS and DUPLICATES too, not just frame quality.  Components stay visible as columns
        # so never-worse can also be checked per-component (quality / completeness never regress).
        #   best-frame gate  (L3: 0 if a perfect frame exists in the manifold)
        # + 3 * broken_frac  (L3: how much of the manifold is broken)
        # + 2 * n_missing     (L2: coordination isomers the manifold LACKS — completeness is sacred)
        # DUPLICATES are NOT in the minimised gate on purpose: penalising them would reward FRAME-
        # DROPPING (forbidden — "completeness is sacred, never drop frames").  Diversity is already
        # rewarded by the missing-isomer term (build MORE distinct isomers); duplicates stay VISIBLE
        # as the n_duplicate_frames column (the eye SEES them) to flag redundant SAMPLING at the root.
        _best_frame_gate = round(min(reals), 3) if reals else None      # MIN -> bad frames can't inject quality
        _bf = (round(_nbroken_distinct / len(_reals_distinct), 3) if _reals_distinct else 0.0) or 0.0  # distinct = padding-immune
        _mgate = float(_best_frame_gate or 0.0) + 3.0 * _bf
        if n_missing_iso:
            _mgate += 2.0 * n_missing_iso
        # ===== CCDC-ANCHORED RING-PUCKER COVERAGE (conformer axis, 2026-07-14) =====
        # Does the build MANIFOLD realise the CRYSTAL's ring-pucker basins (ligand rings AND
        # metallacycles)?  Completeness measure, exactly like ccdc_isomer_realized -- a loss-only floor
        # (ccdc_pucker_lost) guards against a fix DROPPING a crystal conformer.  Basin-level + multiset
        # (no atom correspondence) -> robust to noise.  None when the crystal has no flexible ring.
        ccdc_pucker_realized = None; _pk_missing = None; _n_cryst_flex_rings = None
        try:
            from delfin.weddell.detectors import find_conformer_coverage as _CPK
            _cryst_pk = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
            # ⚠ 25.08.2026 -- COUNT CLEAN FRAMES ONLY (user: "isomers that can only be built
            # with defects we do not need -- rather all that can be built WITHOUT defects,
            # and their conformers").
            #
            # Until here this axis received ALL frames, the broken ones too.  A ring pucker
            # thus counted as "contained" if it existed only on a broken frame -- a
            # conformer nobody can use.  For the ISOMER axis exactly this error is already
            # repaired (the valid-frame set above), and the comment there names the damage:
            # "previously counted BROKEN frames -> it over-reported (a system with no valid
            # frame said realized=true though inspect/MolBar says CCDC-ISOMER-MISSING)".
            # The pucker axis has the same construction and stayed unfiltered.
            #
            # Filtered with THE SAME quantity as there: `reals[k] < 3.0`, the broken
            # threshold the MolBar cross-check also uses.  No second measure.
            # ⚠ If the filtering fails (lengths do not match, `reals` missing), it stays
            # at ALL frames -- better the old, too lenient number than a silently halved one.
            #
            # ⛔ BEHIND A SWITCH, default OFF -- and that is mandatory, not caution.
            # The eye is the yardstick against which EVERY run is measured; a silent
            # tightening would make every existing rows file incomparable and would look
            # in every next A/B like a degradation of the BUILDER.
            # Exactly the same safeguard carries the isomer repair
            # (`DELFIN_EYE_ISOMER_VALID_FRAME`, find_isomer_coverage).
            # Arm it exclusively by revalidating BOTH arms under the new eye and then
            # comparing -- never with a build A/B, otherwise one measures instrument
            # against instrument instead of arm against arm (doctrine of 03.08.).
            _pk_src = list(frames)
            _pk_gefiltert = False
            # 19.09.2026, DELFIN_EYE_CONF_OWN_POLYHEDRON, default off: a ring pucker realised only on a
            # frame of ANOTHER polyhedron than the crystal's is no realisation of the crystal's conformer.
            # Two Re(d3) crystals: the crystal bins B-N:gauche / N-Re:gauche sat on prism frames only;
            # dropping the prisms read as ccdc_pucker_lost although no octahedral frame ever had them
            # (one revalidation run).  Same key space as the valid-frame filter (_fkeys); byte-identical off.
            _pk_valid_on = os.environ.get("DELFIN_EYE_PUCKER_VALID_FRAME") == "1"
            _pk_poly_on = (os.environ.get("DELFIN_EYE_CONF_OWN_POLYHEDRON") == "1"
                           and bool(_other_fk) and len(_fkeys) >= len(frames))
            if _pk_valid_on or _pk_poly_on:
                try:
                    _pk_ok_valid = (reals is not None and len(reals) >= len(frames)) if _pk_valid_on else False
                    if _pk_ok_valid or _pk_poly_on:
                        _pk_src = [fr for _i, fr in enumerate(frames)
                                   if (not _pk_ok_valid or reals[_i] < 3.0)
                                   and (not _pk_poly_on or _fkeys[_i] not in _other_fk)]
                        _pk_gefiltert = _pk_ok_valid
                except Exception:
                    _pk_src = list(frames)
                    _pk_gefiltert = False
            _build_pk = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in _pk_src]
            _pk = _CPK.ccdc_pucker_coverage(_cryst_pk, _build_pk)
            ccdc_pucker_realized = _pk.get("ccdc_pucker_realized")
            _pk_missing = _pk.get("missing_puckers")
            _n_cryst_flex_rings = _pk.get("n_crystal_flexible_rings")
        except Exception:
            pass
        # ===== CCDC-ANCHORED BACKBONE/CHAIN COVERAGE (conformer axis, 2026-07-14) =====
        # Does the build realise the CRYSTAL's ACYCLIC backbone rotamers (the chain analogue of pucker)?
        ccdc_backbone_realized = None; _bb_frac = None; _bb_missing = None; _n_bb_bonds = None
        # ⚠ BEFORE the try, not inside it.  The output row below reads both; if the import
        #   or `csd_heavy` fails they would otherwise be UNDEFINED and the eye would die
        #   with NameError -- for EVERY system, not just the one.  The pucker axis carries
        #   this risk to this day (`_pk_src` is only set inside the try); it is not
        #   repeated here.
        _bb_src = list(frames)
        _bb_gefiltert = False
        try:
            from delfin.weddell.detectors import find_conformer_coverage as _CPK2
            _cryst_bb = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
            # ---- COUNT CLEAN FRAMES ONLY (26.08.2026) ---------------------------------
            #
            # The pucker axis has had this filter since 25.08.  Its own comment names the
            # gap and leaves it standing: "the pucker axis has the same construction and
            # stayed unfiltered" -- pucker was meant, but for the BACKBONE it applied just
            # the same, and there it was never caught up.
            #
            # Consequence: a backbone rotamer counts as REALISED if it exists only on a
            # BROKEN frame.  If it is then lost, `ccdc_backbone_lost` fires -- although
            # nothing usable was ever there.
            #
            # WHAT THAT COSTS, measured in the blocker census of 26.08.: of the seven
            # mechanisms that fail on EXACTLY ONE term, TWO hang on exactly this one
            # (two sigma-ensemble levers, n=187 gained=10 and n=165 gained=10).
            # ⚠️ The term ITSELF is clean -- `ccdc_backbone_lost` in the loop checks
            #    `topo_correct_frame`.  But that is the SYSTEM level: "does this system
            #    have any valid frame at all".  Whether the rotamer sat ON a valid frame
            #    was thus never checked.  Exactly this level is closed by the filter.
            #
            # Filtered with THE SAME quantity as for pucker and isomer:
            # `reals[k] < 3.0`, the broken threshold of the MolBar cross-check.  No second measure.
            # ⚠ If the filtering fails (lengths do not match, `reals` missing), it stays at
            #   ALL frames -- better the old, too lenient number than a silently halved one.
            # ⛔ SWITCH, default OFF -- mandatory as for pucker: a silent tightening of the
            #   yardstick would make every existing rows file incomparable and would look in
            #   the next A/B like a degradation of the BUILDER.  Arm it only by revalidating
            #   BOTH arms under the new eye, then comparing.
            _bb_src = list(frames)
            _bb_gefiltert = False
            # 19.09.2026, DELFIN_EYE_CONF_OWN_POLYHEDRON, default off: a rotamer realised only on a
            # frame of ANOTHER polyhedron than the crystal's is no realisation of the crystal's conformer.
            # Two Re(d3) crystals: the crystal bins B-N:gauche / N-Re:gauche sat on prism frames only;
            # dropping the prisms read as ccdc_backbone_lost although no octahedral frame ever had them
            # (one revalidation run).  Same key space as the valid-frame filter (_fkeys); byte-identical off.
            _bb_valid_on = os.environ.get("DELFIN_EYE_BACKBONE_VALID_FRAME") == "1"
            _bb_poly_on = (os.environ.get("DELFIN_EYE_CONF_OWN_POLYHEDRON") == "1"
                           and bool(_other_fk) and len(_fkeys) >= len(frames))
            if _bb_valid_on or _bb_poly_on:
                try:
                    _bb_ok_valid = (reals is not None and len(reals) >= len(frames)) if _bb_valid_on else False
                    if _bb_ok_valid or _bb_poly_on:
                        _bb_src = [fr for _i, fr in enumerate(frames)
                                   if (not _bb_ok_valid or reals[_i] < 3.0)
                                   and (not _bb_poly_on or _fkeys[_i] not in _other_fk)]
                        _bb_gefiltert = _bb_ok_valid
                except Exception:
                    _bb_src = list(frames)
                    _bb_gefiltert = False
            _build_bb = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in _bb_src]
            _bb = _CPK2.ccdc_backbone_coverage(_cryst_bb, _build_bb)
            ccdc_backbone_realized = _bb.get("ccdc_backbone_realized")
            _bb_frac = _bb.get("ccdc_backbone_frac")
            _bb_missing = _bb.get("backbone_missing")
            _n_bb_bonds = _bb.get("n_crystal_backbone_bonds")
        except Exception:
            pass
        # ===== THE MANIFOLD IN ITS OWN COORDINATES (26.08.2026) =====================
        #
        # We never counted the manifold in its own unit.  It was counted in FRAMES
        # (inflated), in ISOMER LABELS (collapses the conformers -- the isomer-honesty
        # block itself says that two frames with the same fingerprint are "CONFORMERS of
        # one isomer") and in the builder in RMSD clusters (dedup thresholds 0.30 / 0.5) --
        # i.e. of all things with the instrument the project ranks as its worst.
        #
        # A CELL is (isomer fingerprint x ring puckers x backbone torsions).
        # No distance, no threshold.  Two frames in THE SAME cell are truly redundant;
        # two in different cells are manifold.  That is the honest replacement for the
        # "90 % duplicates" figure withdrawn on 26.08.
        #
        # ⚠️ `cells_clean_n` is the number that counts (user: "isomers that can only be
        #    built with defects we do not need").  `cells_n` stands beside it so the
        #    difference is VISIBLE instead of assumed.  Filtered with `reals[i] < 3.0`,
        #    the same broken threshold as for pucker and isomer -- no second measure.
        # ⚠️ `ccdc_cell_hit_clean` is "perfect" for THIS system, denominator-free: the
        #    crystal is the one point we KNOW exists.  It is a LOWER bound, not
        #    completeness -- that needs the arbiter (a theoretical expected set).
        # ⛔ SWITCH, default OFF.  Mandatory, no hesitation: the eye is the yardstick of
        #    every run; a silent change would make every existing rows file incomparable.
        #    Arm it only by revalidating BOTH arms under the new eye.
        _mfz = {}
        if os.environ.get("DELFIN_EYE_MANIFOLD_CELLS", "0") == "1":
            try:
                from delfin.weddell.detectors import find_conformer_coverage as _CZ
                _z_at = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _z_clean = None
                try:
                    if reals is not None and len(reals) >= len(frames):
                        _z_clean = [bool(reals[_i] < 3.0) for _i in range(len(frames))]
                except Exception:
                    _z_clean = None
                # ---- THE ARRANGEMENT AXIS, AND THE PRODUCTIVE ONE (corrected 26.08.) ----
                #
                # The first version took `_coord_isomer_fp` (module level above).  Measured
                # on six systems: `iso 0/n` on five of them -- the cell could never hit.
                # The function sits behind `DELFIN_EYE_ISOMER_HONESTY` (default 0) and has
                # therefore NEVER run in production.  Against `metal_arrangement`
                # (find_ligand_quality, productively ON, XRD-silent at 0/40) it has THREE
                # deviations, each of which alone suffices for a permanent failure:
                #
                #   1. donor cutoff 2.9 A instead of 2.75 A         -> different donor set
                #   2. NO element filter: every heavy non-metal within 2.9 A counts as a
                #      donor -- in a chelate therefore backbone CARBONS too.  Tiny geometry
                #      differences flip which C fall inside, and with them the whole
                #      fingerprint.
                #   3. only ONE metal (the one with the most donors); multinuclear systems
                #      are judged on one centre.
                #
                # ⇒ No FOURTH instrument for the same question.  The cell uses the axis
                #   that already stands in the verdict anyway.
                from delfin.weddell.detectors import find_ligand_quality as _LQZ
                _z_fps = []
                for _lbl, _at in frames:
                    try:
                        _z_fps.append(tuple(_LQZ.metal_arrangement(
                            [(s, p[0], p[1], p[2]) for s, p in _at])))
                    except Exception:
                        _z_fps.append(None)
                _z_cry = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                try:
                    _z_cfp = tuple(_LQZ.metal_arrangement(_z_cry))
                except Exception:
                    _z_cfp = None
                # No trans pair (low CN) -> nothing to distinguish; then the cell carries
                # only the conformation axes instead of failing on an empty signature.
                if not _z_cfp or all(len(_x) == 0 for _x in _z_cfp):
                    _z_cfp = None
                    _z_fps = [None] * len(frames)
                _mfz = _CZ.manifold_cells(_z_at, iso_fps=_z_fps, clean_mask=_z_clean,
                                          crystal_atoms=_z_cry, crystal_iso_fp=_z_cfp) or {}
            except Exception:
                _mfz = {}
        # ===== LIGAND-QUALITY: CCDC-anchored BIARYL over-planarisation (2026-07-15) =====
        # Does the build force a pendant/inter-ring aromatic FLAT that the crystal TWISTS?  Found via
        # one biaryl crystal (build 0 deg vs crystal ~17 deg); reference-free battery (eye_score 0.04) was blind.
        # HEAVY-ATOM dihedral (proton-robust -> immune to the CCDC's unreliable XRD H positions);
        # XRD-SILENT by construction (crystal vs itself = 0), like backbone/pucker.  A universal ortho-
        # clash test was proven NON-separable (crystals tolerate the same clash magnitude as the defect),
        # so it is CCDC-anchored.  Env-gated DELFIN_EYE_BIARYL -> byte-identical when off; None w/o biaryl.
        ccdc_biaryl_realized = None; _biaryl_over_max = None; _n_biaryl_over = None
        if os.environ.get("DELFIN_EYE_BIARYL", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ
                _cr_bi = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_bi = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _bq = _LQ.ccdc_biaryl_coverage(_cr_bi, _bf_bi)
                ccdc_biaryl_realized = _bq.get("ccdc_biaryl_realized")
                _biaryl_over_max = _bq.get("biaryl_overplanar_max")
                _n_biaryl_over = _bq.get("n_biaryl_overplanar")
            except Exception:
                pass
        # ===== BACKBONE C-STEREO: CCDC-anchored coordination-created 1,2-C stereocentre (2026-07-15) =====
        # Does the build realise the CRYSTAL's backbone C-stereo config (cis/trans)?  Found via a
        # cyclohexane-diamine salen crystal (crystal TRANS, build only cis).  Mirror-invariant, conformer-
        # independent RELATIVE chirality sign(ha*hb) per adjacent stereocentre pair -> correspondence-free
        # and XRD-silent (crystal vs itself = realized; validated 0/45).  Construction rule (User): stereo
        # GIVEN in SMILES -> fixed; NOT given -> enumerate ALL (the STEREOCENTER_ENUM extension to ring C).
        # Env-gated DELFIN_EYE_BACKBONE_STEREO -> byte-identical when off; None w/o a 1,2-backbone centre.
        ccdc_backbone_stereo_realized = None; _bb_stereo_n = None; _bb_stereo_missing = None
        if os.environ.get("DELFIN_EYE_BACKBONE_STEREO", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ2
                _cr_bs = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_bs = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _bs = _LQ2.ccdc_backbone_stereo_coverage(_cr_bs, _bf_bs)
                ccdc_backbone_stereo_realized = _bs.get("ccdc_backbone_stereo_realized")
                _bb_stereo_n = _bs.get("n_backbone_stereocentres")
                _bb_stereo_missing = _bs.get("backbone_stereo_missing")
            except Exception:
                pass
        # ===== STEREOCENTRE (R/S) COMPLETENESS: ABSOLUTE-config completeness + sp3 realism (2026-07-17) =====
        # Human calibration case: a Cu bis(diaminocyclohexane-diimine) crystal.  ``ccdc_backbone_stereo`` above is a
        # MIRROR-INVARIANT cis/trans sign -> BLIND to an ABSOLUTE R/S (enantiomeric) incompleteness.  This
        # axis compares the built vs crystal ABSOLUTE handedness at EVERY graph-defined stereocentre —
        # main-group sp3 (backbone N-C*-C*-N + P/Si/B/Sb...) AND coordination-number-4 tetrahedral metal
        # twists (Delta/Lambda; tau4>=0.5 gates out square-planar, owned by ARRANGEMENT).  Sign = normalised
        # signed volume in a FIXED rdkit-template neighbour order (crystal & every frame share the anchor ->
        # no atom correspondence needed); rdkit->xyz is the robust _structure_mapping the M-L/angle axes use;
        # completeness matched UP TO graph automorphism.  COMPLETENESS (never "must match the crystal": both
        # R and S are realistic -> DELFIN builds the whole space): fire only when NO built frame realises the
        # crystal's FULL stereoisomer (a build-it target); an alternative valid config is diversity, never
        # penalised.  REALISM: a main-group sp3 centre FLATTENED in a frame (collapsed tetrahedron) fires.
        # XRD-silent BY CONSTRUCTION (crystal-as-build realises its own config: 0 false fires / 800 clean).
        # ``stereo_config_realized`` is a LOSS-ONLY never-worse FLOOR (2026-07-17): the loop blocks a landing
        # that drops it true->false on a valid baseline (loop.py stereo_config_lost, wired EXACTLY like
        # ccdc_isomer_lost / ccdc_pucker_lost) -- adding an alternative valid config is diversity, never
        # blocked.  The remaining sub-columns (_stereo_bb_real / _stereo_met_real / frac / flat / where /
        # detail) stay READ-ONLY diagnostics (NOT folded into _mgate).  Env-gated DELFIN_EYE_STEREO_RS ->
        # the field is None on both sides when off, so the floor is dormant and the run byte-identical.
        stereo_config_realized = None; _stereo_bb_real = None; _stereo_met_real = None
        _stereo_n = None; _stereo_bb_n = None; _stereo_met_n = None
        _stereo_frac = None; _stereo_flat = None; _stereo_where = None; _stereo_detail = None
        if os.environ.get("DELFIN_EYE_STEREO_RS", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_stereocenter_completeness as _SRS
                _bf_srs = [([s for s, _ in R.heavy_only(at)],
                            np.array([p for _, p in R.heavy_only(at)])) for _lbl, at in frames]
                _srs = _SRS.stereocentre_completeness(
                    _smi_rc, [s for s, _ in csd_heavy], np.array([p for _, p in csd_heavy]), _bf_srs)
                stereo_config_realized = _srs["stereo_config_realized"]
                _stereo_bb_real = _srs["stereo_backbone_realized"]
                _stereo_met_real = _srs["stereo_metal_realized"]
                _stereo_n = _srs["n_stereocentres"]
                _stereo_bb_n = _srs["n_backbone_stereocentres"]
                _stereo_met_n = _srs["n_metal_stereocentres"]
                _stereo_frac = _srs["stereo_realized_frac"]
                _stereo_flat = _srs["n_stereo_flat_build"]
                _stereo_where = _srs["stereo_missing_where"]
                _stereo_detail = _srs["stereo_detail"]
            except Exception:
                pass
        # ===== ARRANGEMENT: CCDC-anchored exact donor trans-pattern (2026-07-15, #4 fp-granularity) =====
        # The coarse coordination fp matches the donor SET (e.g. [NNNNSS|mono]) -> says ccdc_isomer_realized
        # =true even when the donor ARRANGEMENT differs (two reference crystals: MolBar/inspect say CCDC-ISOMER-
        # MISSING different-donor-arrangement).  This axis is the element-labelled TRANS-PATTERN (which
        # donor pairs are trans at the metal) -> the cis/trans/fac/mer the set-fp misses, WITHOUT MolBar's
        # over-count.  Correspondence-free; XRD-silent (crystal vs itself; validated 0/40).  Env-gated.
        ccdc_arrangement_realized = None; _n_trans_pairs = None
        if os.environ.get("DELFIN_EYE_ARRANGEMENT", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ3
                _cr_ar = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_ar = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _ar = _LQ3.ccdc_arrangement_coverage(_cr_ar, _bf_ar)
                ccdc_arrangement_realized = _ar.get("ccdc_arrangement_realized")
                _n_trans_pairs = _ar.get("n_crystal_trans_pairs")
            except Exception:
                pass
        # ===== CONFORMER COMPLETENESS (Axis 5, 2026-07-16) — the two ANCHOR conformers =====
        # READ-ONLY (informational; NOT folded into the gate).  DELFIN is DETERMINISTIC construction
        # with NO QM -> this NEVER claims a global energy minimum.  Per isomer, are the two anchor
        # conformers realised?
        #   ANCHOR A = the CCDC CRYSTAL conformer (packing-pinned): does SOME valid frame realise the
        #     crystal's ring-pucker basin (ligand rings AND metallacycles)?  best-of -> DIVERSITY-SAFE.
        #     under-rep = pinned conformer realised in few frames (soft).  Acyclic backbone
        #     rotamers reported GRADED+soft (fine per-bond bins make a binary verdict over-strict).
        #   ANCHOR B = the THEORY/STATISTICS low-energy conformer (NOT a QM min): does SOME valid frame
        #     realise ALL free (saturated, unconstrained) 6-rings as CHAIRS at once (the whole-molecule
        #     low-E form)?  One cyclohexane-ligand system builds boats, the chair conformer ABSENT.  Uniquely needs NO crystal
        #     -> the only low-E completeness signal for the whole-space endgame.
        #   OVER-BUILD = spurious high-energy conformers (free-6 boats not crystal-supported).
        # A torn/broken frame is NEVER a valid conformer -> excluded via the detector's TOPOLOGY-
        # INTEGRITY mask (hard heavy-atom clash + _is_phantom_ring + open-ring drop-out).  The full
        # per-frame gate score (reals>=3.0) is DELIBERATELY NOT used: it over-excludes a frame whose
        # conformer DOF are intact but which carries an UNRELATED defect (that system's 6 frames are all
        # gate-broken by a smiles_topology fault, yet their cyclohexanes are genuinely built as boats
        # -> the chair-absent conformer defect is real and must be SEEN).  Rank by ENERGY (chair<boat),
        # never RMSD; XRD-silent on clean crystals.  Env-gated DELFIN_EYE_CONFORMER -> byte-id when off.
        conf_crystal_realized = conf_lowE_realized = None
        conf_crystal_underrep = conf_backbone_frac = None
        conf_backbone_realized = None
        conf_n_folds_built = conf_rings_single_fold = conf_rings_multi_fold = None
        conf_overbuilt = None; conf_worst_missing = conf_direction = None
        _conf_crystal_missing = _conf_lowE_missing = None; _conf_n_free6 = None
        if os.environ.get("DELFIN_EYE_CONFORMER", "1") == "1":
            try:
                from delfin.weddell.detectors import find_conformer_completeness as _CC
                _cc_cryst = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _cc_build = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _cc = _CC.manifold_conformer_completeness(_cc_cryst, _cc_build)  # topology-integrity mask (see above)
                conf_crystal_realized = _cc["conf_crystal_realized"]
                conf_lowE_realized = _cc["conf_lowE_realized"]
                conf_crystal_underrep = _cc["conf_crystal_underrep"]
                conf_backbone_frac = _cc["conf_crystal_backbone_frac"]
                conf_backbone_realized = _cc.get("conf_backbone_realized")
                conf_overbuilt = _cc["conf_overbuilt"]
                conf_n_folds_built = _cc.get("conf_n_folds_built")
                conf_rings_single_fold = _cc.get("conf_rings_single_fold")
                conf_rings_multi_fold = _cc.get("conf_rings_multi_fold")
                conf_worst_missing = _cc["conf_worst_missing"]
                conf_direction = _cc["conf_direction"]
                _conf_crystal_missing = _cc["conf_crystal_missing"]
                _conf_lowE_missing = _cc["conf_lowE_missing"]
                _conf_n_free6 = _cc["conf_n_free6_motifs"]
            except Exception:
                pass
        # ===== Λ/Δ HELICITY: tris(bidentate) metal helicity built (2026-07-15, #5) =====
        # A tris(bidentate) Oh metal has Λ/Δ isomerism; with an achiral SMILES the manifold must contain
        # BOTH (completeness).  MEASUREMENT (not a per-frame flag -> XRD-neutral: a single crystal reports
        # its one sign as data): n_helicity_signs_built (1 or 2) via DELFIN's triple-product algorithm,
        # convention-free within the build.  Applicable only when the CRYSTAL is tris(bidentate).  The gate
        # reads incompleteness = (achiral SMILES & applicable & n<2).  Env-gated DELFIN_EYE_HELICITY.
        _helicity_applicable = None; _n_helicity_signs = None
        if os.environ.get("DELFIN_EYE_HELICITY", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ4
                _cr_h = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_h = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _hc = _LQ4.ccdc_helicity_coverage(_cr_h, _bf_h)
                _helicity_applicable = (_hc.get("ccdc_helicity_realized") is not None)
                _n_helicity_signs = _hc.get("n_helicity_signs_built")
            except Exception:
                pass
        # ===== UNIVERSAL COORDINATION GEOMETRY: sp2-donor metal in-plane (2026-07-15, #6) =====
        # An sp2 (aromatic/conjugated) donor coordinates through its IN-PLANE lone pair -> the metal must
        # lie IN the donor's pi-plane.  Complements the sp3 lone-pair axes (O-H/ether/amine bent).  Found
        # via one Ru crystal (build Ru 0.4-0.9 A out of plane vs crystal <=0.21 A; eye_score was 0.0 -- BLIND).
        # UNIVERSAL / reference-free (physics: sp2 lone pair is in-plane), calibrated 0/60 XRD-silent at
        # 0.40 A.  Env-gated DELFIN_EYE_SP2_DONOR -> byte-identical when off.
        _sp2_metal_oop_max = None; _n_sp2_donor_oop = None
        _sp2_oop_deg = {}
        if os.environ.get("DELFIN_EYE_SP2_DONOR", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ5
                _bf_s = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _sp = _LQ5.sp2_donor_planarity(_bf_s)
                _sp2_metal_oop_max = _sp.get("max_sp2_metal_oop")
                _n_sp2_donor_oop = _sp.get("n_sp2_donor_out_of_plane")
                # DELFIN_EYE_SP2_DONOR_V2 (default OFF, byte-identical off): the delivered-frame /
                # worst-frame numbers the best-of aggregation hid (60.3 % vs 24.2 % on the delivered
                # frame = 2541 systems), measured as an ANGLE with an SVD ring normal, no N/O element
                # lock, element-dependent band.  ADDITIVE -- the four legacy keys above are untouched.
                _sp2_oop_deg = {k: v for k, v in _sp.items() if k.startswith("sp2_oop_deg")
                                or k.startswith("n_sp2_oop_deg")}
            except Exception:
                pass
        # ===== REFERENCE-FREE ATOM-SPECIFIC ANGLE REALISM (2026-07-29, the angle blind spot) =====
        # Three things nothing in the eye measured, found on 53.5 M crystal angles vs 3.05 M build
        # angles: (A) the SINGLE-ANGLE SPREAD at a centre whose angle SUM is a perfect 360 (53 % of the
        # systems; every planarity axis here is a sum / out-of-plane axis and a sum cannot see a
        # spread), (B) the metal elevation over a pi-donor plane as an ANGLE with an SVD normal and no
        # element lock, (C) the pyramidal donor (phosphines / amines / carbon donors), which
        # find_donor_angle structurally skips.  REFERENCE-FREE -> also covers the 27.6 % of systems with
        # no crystal.  Ideal = the regular polygon (180-360/n) and the period rule, both measured, not
        # fitted.  Env-gated DELFIN_EYE_ANGLE_REALISM -> byte-identical when off; purely ADDITIVE.
        _angreal = {}
        if os.environ.get("DELFIN_EYE_ANGLE_REALISM", "0") == "1":
            try:
                from delfin.weddell.detectors import find_angle_realism as _AR
                _bf_a = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _angreal = _AR.manifold_angle_realism(_bf_a)
            except Exception:
                _angreal = {}
        # ===== CCDC-ANCHORED sp2 PYRAMIDALIZATION: build vs crystal, per environment (2026-07-15) =====
        # Does the build keep every sp2 centre as PLANAR as the crystal does?  Found via one crystal (backbone
        # N~CH-C~ carbon: build Walsh 19 deg, crystal ~2 deg; the core scored a clean 0.245 -- BLIND).
        # Reference-free VSEPR cannot catch it (clean crystals hold genuinely pyramidalised sp2 up to ~31
        # deg, so a 0/CCDC ceiling misses the moderate 19-deg defect).  The crystal is the ground truth for
        # whether THIS molecule's sp2 is planar -> compare build vs crystal Walsh, per UNIVERSAL topological
        # environment (centre + heavy-neighbour elements; user "take the atom's environment into account").
        # XRD-silent BY CONSTRUCTION (crystal vs itself = 0).  Env-gated DELFIN_EYE_PYRAMID -> byte-id off.
        ccdc_pyramid_realized = None; _pyr_over_max = None; _n_pyr_over = None
        _n_frames_pyr = None; _pyr_worst = None
        if os.environ.get("DELFIN_EYE_PYRAMID", "1") == "1":
            try:
                from delfin.weddell.detectors import find_ligand_quality as _LQ6
                _cr_py = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_py = [[(s, p[0], p[1], p[2]) for s, p in at] for _lbl, at in frames]
                _py = _LQ6.ccdc_pyramidalization_coverage(_cr_py, _bf_py)
                ccdc_pyramid_realized = _py.get("ccdc_pyramid_realized")
                _pyr_over_max = _py.get("pyramid_over_max")
                _n_pyr_over = _py.get("n_pyramid_over")
                _n_frames_pyr = _py.get("n_frames_pyramid_over")     # PER-FRAME: how many frames carry the defect
                _pyr_worst = _py.get("pyramid_over_worst")           # PER-FRAME: worst frame's Walsh excess vs crystal
            except Exception:
                pass
        # ===== HAPTO/BRIDGING COMPLETENESS (MANIFOLD): eta ring-slip + mu2-vs-terminal deficit (2026-07-15) =====
        # The Polya/coverage axis is structurally blind to hapticity (coverage drops it, hapto_skip) and
        # bridging (never enumerated).  This axis MEASURES the deficit (theory vs BUILT) so the eye SEES the
        # gap; silent on a lone crystal (no manifold to be incomplete); gates on BUILT (loss-only).  It does
        # NOT build isomers (that is a construction phase).  Env-gated DELFIN_EYE_HAPTO_BRIDGING -> byte-id off.
        n_hapto_modes_theory = n_hapto_modes_built = hapto_deficit = None
        n_bridging_iso_theory = n_bridging_iso_built = bridging_deficit = None
        ccdc_hapto_modes_realized = ccdc_bridge_config_realized = None
        n_hapto_rings = n_bridge_capable_donors = None
        if os.environ.get("DELFIN_EYE_HAPTO_BRIDGING", "1") == "1":
            try:
                from delfin.weddell.detectors import find_hapto_bridging_completeness as _HB
                _hbf = [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames]
                _hb = _HB.completeness(_hbf, ccf)
                n_hapto_modes_theory = _hb.get("n_hapto_modes_theory"); n_hapto_modes_built = _hb.get("n_hapto_modes_built")
                hapto_deficit = _hb.get("hapto_deficit"); ccdc_hapto_modes_realized = _hb.get("ccdc_hapto_modes_realized")
                n_bridging_iso_theory = _hb.get("n_bridging_iso_theory"); n_bridging_iso_built = _hb.get("n_bridging_iso_built")
                bridging_deficit = _hb.get("bridging_deficit"); ccdc_bridge_config_realized = _hb.get("ccdc_bridge_config_realized")
                # ===== THE TWO DENOMINATORS (17.08.2026, ADDITIVE) ============================
                # WHY: `ccdc_hapto_modes_realized` is at 10/35 = 28.6 % the WORST axis of
                # the whole board (crystal scoreboard on one rows file) -- and its two
                # reference quantities were so far computed and thrown away.
                # Without them one cannot say whether 25 systems each miss ONE mode or a
                # few systems many.  Exactly this question made the difference today for
                # `ccdc_backbone` (there `..._frac` and `..._missing` existed, and only
                # therefore was the second-largest defect mass decomposable at all).
                #
                # The detector delivers them in the NESTED sub-dicts, not at the top --
                # so only one level deeper had to be reached here, NO detector change.
                #
                # ⚠ ADDITIVE: all eight existing fields keep meaning AND value exactly.
                # The new ones come BESIDE them.  A ruler changed in the middle of the
                # campaign devalues every number before it.
                # ⚠ Measured by revalidation, not by a build A/B: it changes the eye,
                # not the build.
                try:
                    n_hapto_rings = (_hb.get("hapto") or {}).get("n_hapto_rings")
                except Exception:
                    n_hapto_rings = None
                try:
                    n_bridge_capable_donors = (_hb.get("bridging") or {}).get("n_bridge_capable_donors")
                except Exception:
                    n_bridge_capable_donors = None
            except Exception:
                pass
        # LINKAGE-ISOMER completeness (ambidentate S-vs-N / N-vs-O / S-vs-O ...): built modes vs theory +
        # the crystal's own linkage mode realised.  The BUILDER already attempts linkage isomers but
        # silently DROPS some (smiles_converter guards), so the eye is the ceiling that MEASURES whether
        # they were actually built.  Env-gated DELFIN_EYE_LINKAGE -> byte-id off.  Mirrors hapto/bridging.
        n_linkage_modes_theory = n_linkage_modes_built = linkage_deficit = ccdc_linkage_realized = None
        if os.environ.get("DELFIN_EYE_LINKAGE", "1") == "1":
            try:
                from delfin.weddell.detectors import linkage_isomer_completeness as _LI
                _lif = [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames]
                _li = _LI.completeness(_lif, ccf)
                n_linkage_modes_theory = _li.get("n_linkage_modes_theory"); n_linkage_modes_built = _li.get("n_linkage_modes_built")
                linkage_deficit = _li.get("linkage_deficit"); ccdc_linkage_realized = _li.get("ccdc_linkage_realized")
            except Exception:
                pass
        # ATROPISOMER SIGN completeness (axial biaryl M/P): is the CRYSTAL's axial sign realised in the
        # built manifold?  XRD-silent by construction (crystal vs itself).  Env-gated DELFIN_EYE_ATROPISOMER
        # -> byte-id off.  Mirrors ccdc_helicity_coverage.
        ccdc_atropisomer_realized = None
        # ===== KEEP THE DETAILS TOO (17.08.2026, ADDITIVE) ==========================
        # MEASURED today: an atropisomer lever added 23 frames on 15 systems, and the frames
        # CARRY the sought feature -- one system goes on its biaryl axis from {?,P} to
        # {?,M,P} (the missing M was added) and gains TWO entirely new axes; another raises
        # its largest twist from 27.2 to 74.8 degrees.  The axis nevertheless stayed 0/44.
        #
        # CAUSE: `atropisomer_sign_coverage` COMPUTES `n_crystal_axes`,
        # `atropisomer_sign_missing` and `records` -- and the line below fetched exactly
        # ONE key with `.get("ccdc_atropisomer_realized")` and threw the rest away.
        # Together with the all-or-nothing condition (EVERY crystal axis must find its
        # sign, at ~3.3 axes per system) partial progress is thus invisible BY
        # CONSTRUCTION.  Counted: of three single-key accesses in the whole eye, two are
        # nested dict lookups -- EXACTLY THIS ONE axis does that, it is not a systemic pattern.
        #
        # ⚠ ADDITIVE, and that is not a matter of style: `ccdc_atropisomer_realized` keeps
        # meaning AND value exactly, so every running A/B stays comparable.  The new
        # fields come BESIDE it, never in its place.  A ruler changed in the middle of
        # the campaign devalues every number before it.
        # ⚠ This is measured by revalidation, NOT by a build A/B: it changes the EYE,
        # not the build.
        n_crystal_atrop_axes = None
        atropisomer_missing_mode = None
        atropisomer_missing_where = None
        atrop_sig_crystal = atrop_sig_built = None
        n_built_atrop_sigs = None
        atropisomer_sign_missing = None
        ccdc_atropisomer_frac = None
        if os.environ.get("DELFIN_EYE_ATROPISOMER", "1") == "1":
            try:
                from delfin.weddell.detectors import atropisomer_sign as _AT
                # ===== BOTH SIDES HEAVY-ATOM-ONLY (17.08.2026) =======================
                # THE CAUSE OF `ccdc_atropisomer_realized` 0/44, documented in the source:
                # on the right stood `frames` -- the FULL frames WITH hydrogen --, on the
                # left however `csd_heavy`, i.e. H-STRIPPED.  The comparison runs over
                # `axis_sig`, and its flank key is according to `_sub_profile`
                # `(descending heavy atomic numbers within 2 bonds, -nH)` --
                # it COUNTS HYDROGENS (`return (tuple(heavy_z), -nH)`).
                #
                # For an aryl ortho-C with one H that means:
                #     crystal  ((6,),  0)      <- H stripped, nH always 0
                #     build    ((6,), -1)      <- H present
                # different => axis_sig different => `built_signs.get(sig)` EMPTY =>
                # every crystal axis counts as missing, regardless of the sign.
                #
                # MEASURED 17.08. (revalidation of the atropisomer arm):
                # **all 44 systems `atropisomer_missing_mode = "no_axis_match"`**, all 51
                # crystal axes missing, `ccdc_atropisomer_frac` 0.0000 in BOTH arms.
                # And empirically cross-checked: the same frame with and without H yields
                # THE SAME axis (one biaryl axis, dih -19.8 in both) -- so it is purely
                # the key, not the axis finding.
                #
                # ⚠ THE CRYSTAL CANNOT HAVE HYDROGENS (XRD does not place them reliably,
                # which is exactly why `heavy_only`).  Symmetry is therefore only reachable by
                # stripping the BUILD side, not by completing the crystal side.
                #
                # ⚠ THIS CHANGES THE RULER -- deliberately.  The previous values were not
                # "other numbers" but **structurally always false**; a comparison against
                # them is no comparison.  This is a REPAIR, not a Goodhart move.
                _cr_at = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
                _bf_at = [[(s, p[0], p[1], p[2]) for s, p in R.heavy_only(at)]
                          for _lbl, at in frames]
                _atd = _AT.atropisomer_sign_coverage(_cr_at, _bf_at) or {}
                ccdc_atropisomer_realized = _atd.get("ccdc_atropisomer_realized")
                n_crystal_atrop_axes = _atd.get("n_crystal_axes")
                atropisomer_sign_missing = _atd.get("atropisomer_sign_missing")
                # The GRADED version -- the same pattern as `ccdc_backbone_frac`, which today
                # was the only one to allow a decomposition of the second-largest defect
                # mass (mean 0.607 on the failures).  Without it no progress is measurable
                # on this family, no matter how good the mechanism becomes.
                try:
                    _na = int(n_crystal_atrop_axes or 0)
                    _nm = int(atropisomer_sign_missing or 0)
                    if _na > 0:
                        ccdc_atropisomer_frac = round((_na - _nm) / _na, 3)
                except Exception:
                    ccdc_atropisomer_frac = None
                # ===== WHICH OF THE TWO CAUSES (17.08.2026, ADDITIVE) ===================
                # MEASURED: 51 crystal axes on 44 systems, ALL 51 missing, in BOTH arms.
                # And the distribution refutes my own explanation of 16.08.: 37 systems
                # have EXACTLY ONE axis, 7 have two -- on average 1.16, not the 3.3 I named
                # then (those were the axes of the BUILD, not of the crystal).  So on 84 %
                # of the systems ONE sign would have to be right, and it never is.
                # "All-or-nothing" does NOT explain that.
                #
                # `atropisomer_sign_coverage` compares via the SIGNATURE (`axis_sig`).
                # Its record already distinguishes the two possible causes:
                #   built signs {M}   -> signature hit, SIGN wrong
                #   built signs none  -> the signature NEVER matched (then it is not a
                #                        sign problem; the build takes a DIFFERENT bond
                #                        for the stereogenic axis)
                # The build finds 145 axes where the crystal has 51 -- almost three times.
                # Without this field the two are indistinguishable from the outside.
                try:
                    _recs = _atd.get("records") or []
                    if _recs:
                        _nomatch = sum(1 for _r in _recs
                                       if "built signs none" in str(_r.get("detail", "")))
                        atropisomer_missing_mode = ("no_axis_match" if _nomatch == len(_recs)
                                                    else "wrong_sign" if _nomatch == 0
                                                    else "mixed")
                        atropisomer_missing_where = ";".join(
                            str(_r.get("where")) for _r in _recs[:8])
                except Exception:
                    pass
                # ADDITIVE (17.08.): the signatures of BOTH sides, to measure the last open
                # question of the atropisomer axis positively -- 23 of 29 failures are
                # `no_axis_match`, and twist window / element pair / complexity are already
                # excluded as causes.  What remains is the flank key.
                try:
                    atrop_sig_crystal = _atd.get("atrop_sig_crystal")
                    atrop_sig_built = _atd.get("atrop_sig_built")
                    n_built_atrop_sigs = _atd.get("n_built_sigs")
                except Exception:
                    pass
            except Exception:
                pass
        # ===== DUAL-DERIVED (SMILES ∧ CCDC) sp2/sp3 STRICT LIGAND CHECK (2026-07-16) =====
        # Per-atom hybridisation ideal from BOTH the SMILES (RDKit) AND the crystal (CCDC WINS on
        # conflict) -> a ligand centre both call trigonal-PLANAR may NEVER be built pyramidal in ANY
        # frame.  This is the mislabelled-ligand-C fix (RDKit mis-labelled a ligand C sp3; the crystal C is planar).
        # PER-FRAME worst (not best-of) severity -> the loop sees a frame-0 defect the best-of hides.
        # XRD-silent by construction (build := crystal -> Walsh delta 0).  Env-gated -> byte-id off.
        smiles_ccdc_worst_sev = None; n_smiles_ccdc_worst = None
        smiles_ccdc_realized = None; smiles_ccdc_worst_atom = None
        smiles_ccdc_bv_sev = None       # eye bundle 6: BEST frame, see below
        if os.environ.get("DELFIN_EYE_SMILES_CCDC", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import smiles_geometry_check as _SGC
                _cref = _SGC.ccdc_sp2_reference(_smi_rc, [s for s, _ in csd_heavy],
                                                [p for _, p in csd_heavy])   # crystal verdict, computed ONCE
                _wmax = 0.0; _wn = 0; _wclean = None; _watom = None
                # ===== EYE BUNDLE 6 (23.08.2026): THE BEST FRAME, BESIDE THE WORST =====
                # `smiles_ccdc_worst_sev` is a MAXIMUM over the frames -- an appended sibling
                # raises it without any existing frame having been touched, and the gate term
                # `smiles_ccdc_regressed` reads that as a regression.  The note in the loop
                # already said it: the clean way would be a `*_bv_sev`, and that was the one
                # axis without one.  Here it is -- the MINIMUM over the same loop, no second
                # detector logic, no second denominator.
                # Appending can only lower or hold it; a real degradation raises it because it
                # hits EVERY frame.  Purely additive: no existing value changes.
                _wmin = None
                for _lbl, at in frames:
                    # the WHOLE SMILES-EXACT ligand layer (sp-linear / sp2 / sp3 / aromatic-planar +
                    # dual-derived sp2-pyramidalized), severity-sorted -> the STRONGEST defect first.
                    _an = _SGC.check_vs_smiles_ccdc([s for s, _ in at], np.array([p for _, p in at]),
                                                    _smi_rc, crystal_ref=_cref) or []
                    _wclean = len(_an) if _wclean is None else min(_wclean, len(_an))
                    _fsev = float(_an[0]["severity"]) if _an else 0.0
                    _wmin = _fsev if _wmin is None else min(_wmin, _fsev)
                    if _an and _an[0]["severity"] > _wmax:
                        _wmax = _an[0]["severity"]; _wn = len(_an); _watom = _an[0]["where"]
                smiles_ccdc_worst_sev = round(_wmax, 1)         # worst frame's STRONGEST SMILES-exact ligand violation (severity)
                smiles_ccdc_bv_sev = (round(_wmin, 1) if _wmin is not None else None)  # BEST frame -> diversity-safe
                n_smiles_ccdc_worst = _wn
                smiles_ccdc_realized = (_wclean == 0)           # best-of: some frame has NO SMILES-exact ligand violation
                smiles_ccdc_worst_atom = _watom
            except Exception:
                pass
        # ===== BOND-GRAPH INTEGRITY (ligand-scoped torn/collapsed SMILES bonds, 2026-07-16) =====
        # For every SMILES ligand bond: realised or TORN?  Diagnosed via the GRAPH (which bonds), not
        # raw-distance clashes.  ROOT axis (a flying methyl / flying H makes the C geometry wrong as a
        # symptom) -> severity ranks it above the angle noise.  PER-FRAME worst.  Metal-donor bonds =
        # coordination sphere (excluded).  XRD-silent on a clean build.  Env-gated -> byte-id off.
        torn_ligand_worst_n = None; torn_ligand_worst_sev = None
        torn_ligand_n_frames_torn = None; torn_ligand_n_frames_scored = None
        torn_ligand_realized = None; torn_ligand_example = None
        if os.environ.get("DELFIN_EYE_TORN_LIGAND", "1") == "1" and _smi_rc:
            try:
                sys.path.insert(0, os.path.join(here, "tools"))
                from delfin.weddell.tools import eye_integrity as _EI
                _tb = _EI.torn_ligand_bonds([([s for s, _ in at], np.array([p for _, p in at]))
                                             for _lbl, at in frames], _smi_rc)
                if _tb is not None:
                    torn_ligand_worst_n = _tb["worst_n_torn"]
                    torn_ligand_worst_sev = _tb["worst_max_sev"]
                    torn_ligand_realized = _tb["torn_realized"]
                    # ── THE ADDITIVE-SAFE NUMBER that was thrown away here until now ──
                    #    `worst_n_torn` is a MAXIMUM over all frames; over a GROWING set
                    #    it can only rise.  `n_frames_scored` minus `n_frames_torn` = the
                    #    CLEAN frames, and those cannot be diluted by adding: an appended
                    #    broken frame leaves them unchanged, a damaged existing one lowers
                    #    them.  `eye_integrity` has always computed both -- they just never
                    #    reached the rows (05.09.2026).  Default OFF.
                    if os.environ.get("DELFIN_EYE_TORN_FRAME_COUNTS", "0") == "1":
                        torn_ligand_n_frames_torn = _tb["n_frames_torn"]
                        torn_ligand_n_frames_scored = _tb["n_frames_scored"]
                    torn_ligand_example = "; ".join(f"{b['bond']}({b['kind']},{b['severity']})"
                                                    for b in _tb["worst_bonds"][:4]) or None
            except Exception:
                pass
        # ===== WW / NON-COVALENT INTERACTIONS (2026-07-16) — INFORMATIONAL, NOT a gate floor yet =====
        # Dual-derived (SMILES ∧ CCDC) intramolecular non-covalent network: does the build MANIFOLD realise
        # the crystal's WW contacts?  UNIVERSAL (first-principles, periodic-group derived): H-bond, pi-stack,
        # conjugation PLUS sigma-hole bonds (halogen C-X...A / chalcogen R-S,Se,Te...A / pnictogen R-P,As...A,
        # ONE rule), C-H...pi, cation-pi.  INTRA-only: a crystal contact between DIFFERENT connected components
        # (salt / co-crystal / symmetry-mate) is packing the single-molecule build cannot see -> classified
        # inter (ww_inter_skipped) and NOT demanded.  Each type PROVEN to fire (chalcogen S...N 2.84->
        # 4.74A; a C-H..pi case; a cation-pi case); champion realises 922/922 (silent-on-clean).  READ-ONLY
        # columns so the eye SEES it manifold-wide — NOT folded into _mgate and NOT a never-worse floor (two-
        # sided evidence first; cation-pi / pi-stack bands still want broad calibration).  Env-gated
        # DELFIN_EYE_WW -> byte-id off.
        ww_hb_expected = ww_hb_realized = ww_hb_broken = None
        ww_hbond_worst_gap = ww_pi_broken = ww_conj_broken = ww_worst = None
        # UNIVERSAL broadened types (2026-07-16) — each derived from the periodic group, not a pair list;
        # halogen/chalcogen/pnictogen share ONE sigma-hole path.  ww_inter_skipped = the intra/inter
        # classifier (crystal contacts between DIFFERENT components, NOT demanded of a 1-molecule build).
        ww_halogen_broken = ww_chalcogen_broken = ww_pnictogen_broken = None
        ww_chpi_broken = ww_catpi_broken = ww_inter_skipped = ww_broken_total = None
        if os.environ.get("DELFIN_EYE_WW", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_noncovalent_ww as _WW
                _wc_syms = _wc_P = None
                try:
                    _wc_syms, _wc_P = _read_frame0(ccf)   # crystal WITH H (D-H...A angle) when present
                except Exception:
                    _wc_syms = _wc_P = None
                _wwr = _WW.run(_smi_rc,
                               [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                               _wc_syms, _wc_P)
                if "error" not in _wwr:
                    ww_hb_expected = _wwr.get("n_hbond_expected")
                    ww_hb_realized = _wwr.get("n_hbond_realized")
                    ww_hb_broken = _wwr.get("n_hbond_broken")
                    ww_hbond_worst_gap = _wwr.get("hbond_worst_gap")
                    ww_pi_broken = _wwr.get("n_pi_broken")
                    ww_conj_broken = _wwr.get("n_conj_broken")
                    ww_worst = _wwr.get("worst")
                    ww_halogen_broken = _wwr.get("n_halogen_broken")
                    ww_chalcogen_broken = _wwr.get("n_chalcogen_broken")
                    ww_pnictogen_broken = _wwr.get("n_pnictogen_broken")
                    ww_chpi_broken = _wwr.get("n_chpi_broken")
                    ww_catpi_broken = _wwr.get("n_catpi_broken")
                    ww_inter_skipped = _wwr.get("n_inter_skipped")
                    ww_broken_total = _wwr.get("n_broken_total")
            except Exception:
                pass
        # ===== ELECTRONIC GEOMETRY / SPIN / JAHN-TELLER (Axis 8, 2026-07-16) — the d-count blind spot =====
        # d_count = group − oxidation_state (the oxidation state reconstructed from the SMILES charges,
        # first-principles / universal, NOT a hardcoded per-metal table) dictates the EXPECTED electronic
        # distortion: a d9 Cu(II) / high-spin d4 Mn(III) octahedron is ELONGATED, not regular.  Fires
        # "too-regular" when the build makes a J-T ion symmetric where the crystal is elongated (PER-FRAME
        # worst, dual ground truth), and EMITS the electronically-expected-long bonds (_elec_wl) that the
        # M-L axis consumes (prior path) so the two never double-report.  READ-ONLY columns — NOT folded
        # into _mgate / NOT a never-worse floor (gate-readiness assessed on the two-sided evidence first).
        # f-block + spin-crossover out of scope.  Env-gated DELFIN_EYE_ELECTRONIC -> byte-id off.  Placed
        # BEFORE the M-L block so the whitelist reaches it.
        elec_worst_sev = elec_worst_type = elec_worst_delta = elec_worst_dir = None
        elec_worst_where = elec_worst_metal = elec_worst_dcount = elec_realized = None
        elec_n_jt_centers = elec_n_whitelist = elec_metals = elec_dcounts = None
        _elec_wl = None
        if os.environ.get("DELFIN_EYE_ELECTRONIC", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_electronic_geometry as _EG
                _eg_frames = [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames]
                _egr = _EG.manifold_electronic(_eg_frames, _smi_rc,
                                               [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                elec_worst_sev = _egr["elec_worst_sev"]; elec_worst_type = _egr["elec_worst_type"]
                elec_worst_delta = _egr["elec_worst_delta"]; elec_worst_dir = _egr["elec_worst_dir"]
                elec_worst_where = _egr["elec_worst_where"]; elec_worst_metal = _egr["elec_worst_metal"]
                elec_worst_dcount = _egr["elec_worst_dcount"]; elec_realized = _egr["elec_realized"]
                elec_n_jt_centers = _egr["elec_n_jt_centers"]; elec_n_whitelist = _egr["elec_n_whitelist"]
                elec_metals = _egr["elec_metals"]; elec_dcounts = _egr["elec_dcounts"]
                # the electronically-expected-long bonds -> hand to the M-L axis (below) so it does not
                # double-report a J-T-axial / trans-influence long bond as "too-long" on the prior path.
                _bs0, _bP0 = _eg_frames[0]
                _elec_wl = _EG.electronic_whitelist(_bs0, _bP0, _smi_rc,
                                                    [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
            except Exception:
                pass
        # ===== M–L / M=E BOND-LENGTH (2026-07-16) — the biggest confirmed blind spot =====
        # Per M-L / terminal-M=E bond, EXPECTED length = the CRYSTAL's OWN distance for that exact bond
        # (dual ground truth (a), build-anchored crystal map); the chemistry prior (b) is the no-crystal
        # fallback + the element-aware band that stays SILENT on a real heavy-donor crystal (a
        # Pd-Te 2.77 case).  BIDIRECTIONAL: dative donors built too SHORT at the covalent-radii floor
        # (one Mn complex: Mn-N 2.05 vs 2.52) AND terminal M=E built too LONG (one Tc oxo: Tc=O 2.16 vs 1.65 — the
        # multiple-bond character flattened).  Smoking gun: linkage_mode_realized PRINTS "M-N 2.05A"
        # but bond_too_short (absolute floor) + md_break (full breakage only) never flag the 0.47 A
        # short.  PER-FRAME worst (frame-0-visible, not best-of).  READ-ONLY columns — the eye SEES it
        # manifold-wide; NOT folded into _mgate / NOT a never-worse floor yet (gate-readiness assessed
        # on the two-sided evidence first).  Env-gated DELFIN_EYE_ML_LENGTH -> byte-id off.  Consumes
        # _elec_wl (electronic whitelist) so a J-T / trans-influence long bond is not double-reported.
        ml_len_worst_sev = ml_len_worst_n = ml_len_worst_delta = None
        ml_len_worst_dir = ml_len_worst_where = ml_len_realized = ml_len_n_anchored = None
        ml_len_uncoord_n = ml_len_uncoord_where = None
        ml_len_collapse_n = ml_len_collapse_where = None
        if os.environ.get("DELFIN_EYE_ML_LENGTH", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_ml_bond_length as _ML
                _mlr = _ML.manifold_worst_ml(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy], whitelist=_elec_wl)
                ml_len_worst_sev = _mlr["ml_len_worst_sev"]; ml_len_worst_n = _mlr["ml_len_worst_n"]
                ml_len_worst_delta = _mlr["ml_len_worst_delta"]; ml_len_worst_dir = _mlr["ml_len_worst_dir"]
                ml_len_worst_where = _mlr["ml_len_worst_where"]; ml_len_realized = _mlr["ml_len_realized"]
                ml_len_n_anchored = _mlr["ml_len_n_anchored"]
                ml_len_uncoord_n = _mlr.get("ml_len_uncoord_n"); ml_len_uncoord_where = _mlr.get("ml_len_uncoord_where")
                ml_len_collapse_n = _mlr.get("ml_len_collapse_n"); ml_len_collapse_where = _mlr.get("ml_len_collapse_where")
            except Exception:
                pass
        # ===== HYDRIDE / BOROHYDRIDE (μ-H) DONOR (Axis 11, 2026-07-16) — the H/B twin of the M–L axis =====
        # Hydride (M–H) + borohydride (M···BH4) donors the M–L axis (heavy-donor-only, H-dropped map) and
        # H-realism (cedes hydrides) leave OPEN — the eye was SILENT on a Zr tetrakis(borohydride)'s 4× B–Zr built +0.33..+0.80 Å
        # too long.  Detected STRUCTURALLY (SMILES-gated: an H bonded to a metal AND a B = borohydride; an H
        # whose nearest heavy is the metal = terminal hydride), the borohydride M···B (heavy-heavy, RELIABLE)
        # / terminal M–H distance vs the CRYSTAL's OWN (dual ground truth, the SAME build-anchored geometric
        # correspondence the M-L axis uses — immune to the explicit bridging H the borohydride SMILES carries;
        # the crystal reference is drawn ONLY from the crystal's OWN M···B bonds so a symmetric sphere cannot
        # manufacture a phantom).  PER-FRAME worst (frame-0-visible, not best-of) — the contacts are FIXED
        # frame-0 atoms so a decoordinated frame is MEASURED, not missed.  BIDIRECTIONAL.  READ-ONLY columns —
        # NOT folded into _mgate / NOT a never-worse floor (gate-readiness on two-sided evidence + human calibration
        # first, as the M-L axis needed).  DE-DUPS M–L / torn / H-realism (hydrides ceded here).  XRD-silent
        # by construction (build:=crystal -> 0).  Env-gated DELFIN_EYE_HYDRIDE -> byte-identical off.
        hydride_worst_sev = hydride_worst_n = hydride_worst_delta = hydride_worst_dir = None
        hydride_worst_mode = hydride_worst_where = hydride_realized = None
        hydride_n_contacts = hydride_n_anchored = None
        if os.environ.get("DELFIN_EYE_HYDRIDE", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_hydride_donor as _HY
                _hyr = _HY.manifold_worst_hydride(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                hydride_worst_sev = _hyr["hydride_worst_sev"]; hydride_worst_n = _hyr["hydride_worst_n"]
                hydride_worst_delta = _hyr["hydride_worst_delta"]; hydride_worst_dir = _hyr["hydride_worst_dir"]
                hydride_worst_mode = _hyr["hydride_worst_mode"]; hydride_worst_where = _hyr["hydride_worst_where"]
                hydride_realized = _hyr["hydride_realized"]; hydride_n_contacts = _hyr["hydride_n_contacts"]
                hydride_n_anchored = _hyr["hydride_n_anchored"]
            except Exception:
                pass
        # ===== ORGANIC BOND-LENGTH / BOND-ORDER (Axis 10, 2026-07-16) — the ORGANIC twin of the M–L axis =====
        # Per ORGANIC (non-metal-non-metal) bond, build length vs the CRYSTAL's OWN length for that exact
        # bond (dual ground truth (a), the SAME build-anchored map the M-L axis uses; the per-(element-pair,
        # SMILES-order) clean-CCDC band (b) is the no-crystal fallback).  Catches a bond built the WRONG
        # LENGTH FOR ITS ORDER — an aromatic C-C 1.37->1.52 (order LOST), a single 1.49->1.35
        # (order ADDED) — that too_short_bonds (absolute floor) + torn_ligand (torn/collapsed) NEVER flag:
        # a physically-fine bond, just wrong for a C=C.  DE-DUPS them (fires ONLY in the plausible-bond
        # window; gross breakage ceded).  BIDIRECTIONAL.  PER-FRAME worst (frame-0-visible, not best-of)
        # AND best-of realized (diversity-safe).  READ-ONLY columns — NOT folded into _mgate / NOT a
        # never-worse floor (gate-readiness assessed on two-sided evidence + human calibration first).  XRD-silent
        # by construction (build:=crystal -> 0).  Env-gated DELFIN_EYE_ORG_BOND -> byte-id off.
        ob_worst_sev = ob_worst_n = ob_worst_delta = ob_worst_dir = None
        ob_worst_order = ob_worst_where = ob_realized = ob_n_anchored = None
        if os.environ.get("DELFIN_EYE_ORG_BOND", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_organic_bond_length as _OB
                _obr = _OB.manifold_worst_organic(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                ob_worst_sev = _obr["org_bond_worst_sev"]; ob_worst_n = _obr["org_bond_worst_n"]
                ob_worst_delta = _obr["org_bond_worst_delta"]; ob_worst_dir = _obr["org_bond_worst_dir"]
                ob_worst_order = _obr["org_bond_worst_order"]; ob_worst_where = _obr["org_bond_worst_where"]
                ob_realized = _obr["org_bond_realized"]; ob_n_anchored = _obr["org_bond_n_anchored"]
            except Exception:
                pass
        # ===== COORDINATION ARRANGEMENT (2026-07-16) — cis/trans/fac-mer vs the crystal + group theory =====
        # The eye's MolBar dedup COLLAPSES cis/trans, so it calls a manifold "complete" even when the build
        # realises the WRONG arrangement (one Cu complex: N-Cu-N built cis where the crystal is trans).  Dual ground
        # truth: (a) atom-correspondence (build↔crystal, TOPOLOGY-mapped -> arrangement-independent) per
        # donor-pair angle, best-of over frames (DIVERSITY-SAFE: 0 iff SOME frame reproduces the crystal
        # arrangement, so legitimate alternative isomers on other frames do NOT inflate it); (b) Polya/
        # Burnside (chelate-aware) is the AUTHORITY for how many distinct arrangements exist -> missing /
        # over-count, NOT via MolBar.  READ-ONLY columns — the eye SEES it manifold-wide; NOT folded into
        # _mgate / NOT a never-worse floor (gate-readiness assessed on the two-sided evidence + human calibration
        # first).  Env-gated DELFIN_EYE_ARRANGEMENT -> byte-id off.
        # ===== ENV REALISM (2026-07-29) — the two REFERENCE-FREE axes, for the 30.6% with NO crystal =====
        # (A) env_unseen_*  : bonds whose two-sided, LENGTH-FREE atom-signature bin the whole CSD populates
        #     with < 200 counterparts -> the construction left the known chemical space (build 4.42% vs
        #     crystal 0.83%).  (B) sigband_* : bonds outside the p0.1..p99.9 CSD band of their OWN signature
        #     (build heavy-atom 7.95% vs held-out crystal 0.283%).  X-H excluded from (B) — the X-ray riding
        #     H is the artefact there, not our build.  PER-FRAME worst + best-of `realized` (diversity-safe).
        #     Needs NEITHER a crystal NOR a SMILES.  READ-ONLY, ADDITIVE, NOT in _mgate.  Env-gated
        #     DELFIN_EYE_ENV_REALISM, default OFF -> the row carries no new key at all when unset.
        _env_cols = None
        if os.environ.get("DELFIN_EYE_ENV_REALISM", "0") == "1":
            try:
                from delfin.weddell.detectors import find_env_realism as _ER
                _env_cols = _ER.manifold_env(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames])
            except Exception:
                _env_cols = None
        arr_worst_dev = arr_worst_where = arr_worst_dir = arr_realized = None
        arr_n_theory = arr_n_realized = arr_missing = arr_overcount = arr_complete = None
        if os.environ.get("DELFIN_EYE_ARRANGEMENT", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_arrangement as _AR
                # frames of another polyhedron than the crystal's are arrangement-INVISIBLE
                # (a prism has no trans pairs -- its 135-degree pairs are 'ambiguous' and skipped, so
                # it never reports a swap and reads as dev 0).  Under DELFIN_EYE_REF_OWN_POLYHEDRON the
                # best-of over frames runs on the crystal-polyhedron frames only (all frames if none).
                _arr_frames = frames
                if os.environ.get("DELFIN_EYE_REF_OWN_POLYHEDRON", "0") == "1" and _other_fk \
                        and len(_fkeys) >= len(frames):
                    _arr_keep = [fr for _i, fr in enumerate(frames) if _fkeys[_i] not in _other_fk
                                 and (_i >= len(reals) or reals[_i] < 3.0)]   # valid + crystal polyhedron
                    if _arr_keep:
                        _arr_frames = _arr_keep
                _arr = _AR.manifold_arrangement(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in _arr_frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                arr_worst_dev = _arr["arrangement_worst_dev"]; arr_worst_where = _arr["arrangement_worst_where"]
                arr_worst_dir = _arr["arrangement_worst_dir"]; arr_realized = _arr["arrangement_realized"]
                arr_n_theory = _arr["arrangement_n_theory"]; arr_n_realized = _arr["arrangement_n_realized"]
                arr_missing = _arr["arrangement_missing"]; arr_overcount = _arr["arrangement_overcount"]
                arr_complete = _arr["arrangement_complete"]
            except Exception:
                pass
        # ===== COORDINATION ANGLE (Axis 9, 2026-07-16) — the angular twin of the M–L LENGTH axis =====
        # The audit's #1 remaining blind spot: a build can hold every M–L LENGTH and the arrangement (no
        # cis↔trans SWAP) yet DISTORT the donor-metal-donor coordination ANGLES vs the crystal (an
        # HfI8 collapsed to 14°, an Ir eta-2 spread to 134° where the crystal is 24°).  Per donor
        # pair, the build angle vs the CRYSTAL's OWN angle (dual ground truth, no per-polyhedron ideal
        # table — universal for any metal/CN/block, esp. high-CN lanthanides the audit flagged worst).
        # Reuses the M–L build↔crystal correspondence (BUILD-ANCHORED so a symmetric sphere does not
        # manufacture a spurious angle from an automorphism mismatch) + the arrangement GEOMETRIC donor
        # detection; DE-DUPS the clean cis↔trans SWAPS the ARRANGEMENT axis owns; CONSUMES _elec_wl so a
        # J-T angle is not double-reported.  PER-FRAME worst (frame-0-visible) AND best-of (diversity-safe
        # coord_angle_realized).  READ-ONLY columns — NOT folded into _mgate / NOT a never-worse floor
        # (gate-readiness assessed on the two-sided evidence + human calibration first).  Env-gated
        # DELFIN_EYE_COORD_ANGLE -> byte-id off.
        ca_worst_sev = ca_worst_delta = ca_worst_dir = ca_worst_where = ca_worst_n = None
        ca_realized = ca_best_maxdev = ca_perframe_maxdev = ca_n_pairs = None
        if os.environ.get("DELFIN_EYE_COORD_ANGLE", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_coord_angle as _CA
                _car = _CA.manifold_worst_coord_angle(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy], whitelist=_elec_wl)
                ca_worst_sev = _car["coord_angle_worst_sev"]; ca_worst_delta = _car["coord_angle_worst_delta"]
                ca_worst_dir = _car["coord_angle_worst_dir"]; ca_worst_where = _car["coord_angle_worst_where"]
                ca_worst_n = _car["coord_angle_worst_n"]; ca_realized = _car["coord_angle_realized"]
                ca_best_maxdev = _car["coord_angle_best_maxdev"]
                ca_perframe_maxdev = _car["coord_angle_perframe_maxdev"]; ca_n_pairs = _car["coord_angle_n_pairs"]
            except Exception:
                pass
        # ===== DONOR ANGLE (Axis 12, 2026-07-16) — the angle AT the coordinating donor atom =====
        # Axis 9 (coordination angle) is METAL-centered (donor-M-donor) and STRUCTURALLY cannot see the
        # angle AT the donor.  A build that linearises a donor (M-E-X ≈ 180° where the crystal is bent
        # ~100-125°) passes all 11 axes (a bis(selenourea)ZnCl₂ crystal: both C=Se-Zn built 180° vs crystal
        # ~100°, bonds pristine).  Per coordinating heteroatom donor (S/Se/Te/O/N/P, 2- or 3-coordinate),
        # the build's SET of M-E-X angles vs the crystal's SET — substituent X read LOCALLY on each side (only
        # M+E cross-mapped, immune to the ligand-internal automorphism that fabricates phantom angles),
        # sorted + rank-matched (SWAP-INVARIANT).  DE-DUP with Axis 9 is STRUCTURAL (donor vertex vs metal
        # vertex).  Universal: the crystal's own angle, no per-element table (a genuinely-linear nitrile
        # reads its own 180° → silent).  PER-FRAME worst (frame-0-visible) AND best-of (diversity-safe
        # donor_angle_realized).  READ-ONLY columns — NOT folded into _mgate / NOT a never-worse floor
        # (gate-readiness assessed on the two-sided evidence + human calibration first).  Env-gated
        # DELFIN_EYE_DONOR_ANGLE → byte-id off.
        da_worst_sev = da_worst_delta = da_worst_dir = da_worst_where = da_worst_n = None
        da_realized = da_best_maxdev = da_perframe_maxdev = da_n_angles = None
        _da_reffree = {}          # DELFIN_EYE_DONOR_ANGLE_REFFREE: the branch that needs no crystal
        if os.environ.get("DELFIN_EYE_DONOR_ANGLE", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_donor_angle as _DA
                _dar = _DA.manifold_worst_donor_angle(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy], whitelist=_elec_wl)
                da_worst_sev = _dar["donor_angle_worst_sev"]; da_worst_delta = _dar["donor_angle_worst_delta"]
                da_worst_dir = _dar["donor_angle_worst_dir"]; da_worst_where = _dar["donor_angle_worst_where"]
                da_worst_n = _dar["donor_angle_worst_n"]; da_realized = _dar["donor_angle_realized"]
                da_best_maxdev = _dar["donor_angle_best_maxdev"]
                da_perframe_maxdev = _dar["donor_angle_perframe_maxdev"]; da_n_angles = _dar["donor_angle_n_angles"]
                _da_reffree = {k: v for k, v in _dar.items() if k.startswith("donor_angle_reffree")
                               and v is not None}
            except Exception:
                pass
        # ===== H-REALISM (2026-07-16) — SMILES-anchored per-hydrogen parent identity =====
        # Per SMILES-implied H (RDKit GetTotalNumHs, incl. CARBON), is it realised on its CORRECT parent
        # within covalent range?  Fills the organic-H dissociation gap torn_ligand_bonds SKIPS (hydrides
        # ceded + heavy-graph only) and the nearest-heavy geometry detectors cannot see (a wrong-parent /
        # flown C-H looks valid once re-homed to its nearest heavy).  BIDIRECTIONAL: dissociated (flown
        # beyond covalent range) | missing | extra | mis-parented.  PER-FRAME worst (frame-0-visible, not
        # best-of).  READ-ONLY columns — NOT folded into _mgate / NOT a never-worse floor (two-sided
        # evidence first, like the M-L axis).  XRD-H softness tolerated (band silent on clean crystals).
        # Env-gated DELFIN_EYE_H_REALISM -> byte-identical when off.
        # ===== THE DONOR-H / sp3-DONOR CLUSTER (2026-08-03) — four detectors, never called =====
        #
        # The user saw on one built structure: donor H point into the metal or even lie ON
        # the M-N axis, and sp3 donors (NH, NH2) are built planar instead of tetrahedral.
        # The detectors for that have existed for months and eye.py called NONE of them:
        #     find_donor_h_toward_metal        M-X-H folded onto the metal  (should be ~109 deg)
        #     metric_h_axis                    H on the metal / on the M-D axis
        #     find_amine_h_orientation         sp3-N donor: H must point AWAY from the metal
        #     find_sp3_carbon_donor_geometry   M-C-X ~180 instead of ~109 (metal behind the donor)
        # Their own docstrings say why nobody else sees them: the polyhedron and cshm metrics
        # see ONLY the M-X vector, the H is invisible to them; generic angle and pyramidality
        # tests see the H-C-H angle, which stays intact.
        # They did not vanish -- checked with git, none of them ever stood in this file.  They
        # came in on 03.07. as a file move (107 modules) and were never wired up.
        #
        # PER-FRAME worst frame (frame-0-visible) AND best-of over the manifold, like the other
        # local axes.  READ-ONLY columns, NO never-worse floor yet -- two-sided evidence first,
        # then gate.  Env-gated -> byte-identical when off.
        dhf_worst_mxh = dhf_n_folded = dhf_n_severe = dhf_where = dhf_best_min_mxh = None
        haxis_n_bad = haxis_best_n_bad = haxis_worst_mode = None
        amineh_n_bad = amineh_best_n_bad = None
        sp3d_n_viol = sp3d_best_n_viol = cgr_n_flag = cgr_best_n_flag = None
        dhyb_worst_dev = dhyb_worst_kind = dhyb_worst_where = None
        dhyb_n_bad = dhyb_best_n_bad = dhyb_n_judged = None
        slp_aryl_oop_max = slp_best_aryl_oop = slp_n_aryl_viol = None
        slp_n_chel_viol = slp_chel_oop_max = None
        tband_n_over = tband_best_n_over = tband_n_binned = tband_n_below_p10 = None
        # ===== THE CRYSTAL HALF OF THE HYBRIDISATION (16.08.2026) =========================
        # A donor-hybridisation run measured on 16.08. over 965 systems 381 of 8244 donors
        # wrongly hybridised (4.6 %, on 232 of 960 systems) -- and ALL 31 crystal axes stood
        # at +0.0, because NO axis reads `dhyb_*`.  This one reads it.
        # OWN BLOCK, OWN SWITCH: `DELFIN_EYE_DONOR_H_CLUSTER` switches the ABSOLUTE band
        # question ("does the build lie in the crystal band in general"), this one the
        # OBJECTIVE question ("did the build realise THIS crystal").  Two questions, two
        # switches -- otherwise a verdict no longer says which of the two acted.
        # Default OFF -> byte-identical.
        dhyb_realized = dhyb_n_comparable = dhyb_source = None
        if os.environ.get("DELFIN_EYE_DHYB_REALIZED", "0") == "1" and csd_heavy:
            try:
                from delfin.weddell.detectors import find_donor_hybridisation as _DHR
                _dhr = _DHR.donor_hyb_realized(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                dhyb_realized = _dhr["donor_hyb_realized"]
                dhyb_n_comparable = _dhr["dhyb_n_comparable"]
                dhyb_source = _dhr["dhyb_source"]
            except Exception:
                pass
        if os.environ.get("DELFIN_EYE_DONOR_H_CLUSTER", "0") == "1":
            _fr_sp = [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames]
            _fr_at = [[(s, float(p[0]), float(p[1]), float(p[2])) for s, p in at] for _lbl, at in frames]
            try:
                from delfin.weddell.detectors import find_donor_h_toward_metal as _DHF
                _rs = [r for r in (_DHF.analyze_frame(s, P_) for s, P_ in _fr_sp) if r]
                if _rs:
                    _w = max(_rs, key=lambda r: (r.get("n_severe", 0), r.get("n_folded", 0)))
                    dhf_n_folded = int(_w.get("n_folded", 0)); dhf_n_severe = int(_w.get("n_severe", 0))
                    dhf_worst_mxh = _w.get("min_mxh_deg")
                    _f0 = (_w.get("folded") or [None])[0]
                    if _f0:
                        dhf_where = f"{_f0.get('metal')}-{_f0.get('donor_sym')}-H"
                    dhf_best_min_mxh = max((r.get("min_mxh_deg") or 180.0) for r in _rs)
            except Exception:
                pass
            try:
                from delfin.weddell.detectors import metric_h_axis as _HAX
                _vs = [_HAX.h_axis_violations(s, P_) or [] for s, P_ in _fr_sp]
                if _vs:
                    haxis_n_bad = max(len(v) for v in _vs)
                    haxis_best_n_bad = min(len(v) for v in _vs)
                    _wv = max(_vs, key=len)
                    if _wv:
                        haxis_worst_mode = _wv[0].get("mode")
            except Exception:
                pass
            try:
                from delfin.weddell.detectors import find_amine_h_orientation as _AMH
                _av = [[r for r in (_AMH.find_amine_h_violations(a) or []) if r.get("violation")
                        or r.get("is_violation") or r.get("bad")] for a in _fr_at]
                if _av:
                    amineh_n_bad = max(len(v) for v in _av)
                    amineh_best_n_bad = min(len(v) for v in _av)
            except Exception:
                pass
            try:
                from delfin.weddell.detectors import find_sp3_carbon_donor_geometry as _S3D
                _sv = [_S3D._scan_frame(a) for a in _fr_at]
                if _sv:
                    sp3d_n_viol = max(int(r.get("n_violations", 0)) for r in _sv)
                    sp3d_best_n_viol = min(int(r.get("n_violations", 0)) for r in _sv)
            except Exception:
                pass
            try:
                # LIGAND ORIENTATION: DOES THE METAL LIE IN THE PLANE OF ITS sigma-BOUND ARENE?
                # (find_sigma_ligand_planarity, dark since the move.)  The detector fits an
                # SVD plane through the sigma-bound arene and measures the distance of the
                # METAL from it -- ideal aromatic coordination means the metal sits IN the
                # ring plane.  That is the other half to the donor hybridisation below:
                # here the position of the metal relative to the ligand, there the geometry AT the donor.
                from delfin.weddell.detectors import find_sigma_ligand_planarity as _SLP
                _sp = [r for r in (_SLP.analyze_frame([a[0] for a in fr],
                                                      [(a[1], a[2], a[3]) for a in fr])
                                   for fr in _fr_at) if r]
                if _sp:
                    slp_aryl_oop_max = max(float(r.get("aryl_M_oop_max") or 0.0) for r in _sp)
                    slp_best_aryl_oop = min(float(r.get("aryl_M_oop_max") or 0.0) for r in _sp)
                    slp_n_aryl_viol = max(int(r.get("n_aryl_M_violations") or 0) for r in _sp)
                    slp_n_chel_viol = max(int(r.get("n_chelate_violations") or 0) for r in _sp)
                    slp_chel_oop_max = max(float(r.get("chelate_oop_max") or 0.0) for r in _sp)
            except Exception:
                pass
            try:
                # TORSIONS AGAINST THE CRYSTAL-DERIVED BAND TABLE (torsion_band, dark).
                # That is the pattern that matters: bands derived from crystals that lie
                # BESIDE the module (_torsion_bands.tsv 864 rows, _torsion_l1.tsv 84,
                # _torsion_sigbands.tsv 80) and judge without a crystal for the concrete
                # system -- because in the end the construction must hit without a crystal.
                # The table was finished and nobody read it.
                from delfin.weddell.detectors import torsion_band as _TB
                _tb = [r for r in (_TB.judge_frame(s, P_) for s, P_ in _fr_sp) if r]
                if _tb:
                    tband_n_over = max(int(r.get("n_over") or r.get("n_law") or 0) for r in _tb)
                    tband_best_n_over = min(int(r.get("n_over") or r.get("n_law") or 0) for r in _tb)
                    tband_n_binned = max(int(r.get("n_binned") or 0) for r in _tb)
                    tband_n_below_p10 = max(int(r.get("n_below_p10") or 0) for r in _tb)
            except Exception:
                pass
            try:
                # THE AXIS THAT DID NOT EXIST: HYBRIDISATION OF THE DONOR, METAL COUNTED IN.
                #
                # find_pyramidalization is wired and does NOT count the metal as a sigma
                # partner.  So exactly the case the user saw on one built structure is invisible:
                # a donor whose fourth partner is THE METAL is built trigonal-planar instead
                # of tetrahedral.  The same root that is documented in the construction --
                # hybridisation is decided on a METAL-FREE graph, the donor counts one
                # partner too few and gets not the wrong restraint but NONE AT ALL.
                from delfin.weddell.detectors import find_donor_hybridisation as _DHY
                _hy = [r for r in (_DHY.donor_hyb_frame(s, P_) for s, P_ in _fr_sp) if r]
                if _hy:
                    _w = max(_hy, key=lambda r: r.get("worst_dev") or 0.0)
                    dhyb_worst_dev = _w.get("worst_dev")
                    dhyb_worst_kind = _w.get("worst_kind")
                    dhyb_worst_where = _w.get("worst_where")
                    dhyb_n_bad = max(int(r.get("n_bad", 0)) for r in _hy)
                    dhyb_best_n_bad = min(int(r.get("n_bad", 0)) for r in _hy)
                    dhyb_n_judged = _w.get("n_judged")
                    # ⚠ 16.08.: the detector has always delivered `source`, the harvest
                    # discarded it -- of all things the field that decides GATE-WORTHINESS.
                    # Its own docstring says it: 'band' = calibrated and gate-capable,
                    # 'rule' = NO table, a stopgap, explicitly informational only.
                    # Without this field every dhyb number is indistinguishable between
                    # "measured calibrated" and "guessed".
                    if dhyb_source is None:
                        dhyb_source = _w.get("source")
            except Exception:
                pass
            try:
                # Coordination realism at the METAL (dark since the move).  Measures NOT the
                # hybridisation of the donor -- that now has its own axis above -- but whether
                # the observed polyhedron fits the coordination number and whether a metal
                # stands decoordinated.  Metal-aware, and exactly therefore right here.
                from delfin.weddell.detectors import find_coord_geometry_realism as _CGR
                _cg = [_CGR.analyze_frame(a) or [] for a in _fr_at]
                if _cg:
                    cgr_n_flag = max(sum(1 for r in fr if r.get("realism_flag")
                                         or r.get("decoordinated")) for fr in _cg)
                    cgr_best_n_flag = min(sum(1 for r in fr if r.get("realism_flag")
                                              or r.get("decoordinated")) for fr in _cg)
            except Exception:
                pass
        h_realism_worst_sev = h_realism_n_bad = h_realism_worst_where = None
        h_realism_worst_kind = h_realism_realized = h_realism_n_expected = None
        if os.environ.get("DELFIN_EYE_H_REALISM", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_h_realism as _HR
                _hrr = _HR.manifold_worst_h(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames], _smi_rc)
                h_realism_worst_sev = _hrr["h_realism_worst_sev"]; h_realism_n_bad = _hrr["h_realism_n_bad"]
                h_realism_worst_where = _hrr["h_realism_worst_where"]; h_realism_worst_kind = _hrr["h_realism_worst_kind"]
                h_realism_realized = _hrr["h_realism_realized"]; h_realism_n_expected = _hrr["h_realism_n_expected"]
            except Exception:
                pass
        # ===== PROPER-TORSION / backbone-conformer (2026-07-16, axis 4) — the FOLD blind spot =====
        # Per rotatable bond, the build's proper dihedral A-B-C-D vs the CRYSTAL's OWN dihedral for that
        # SAME bond (dual ground truth, build-anchored map — the SAME correspondence the M-L length axis
        # uses; the per-type CCDC landscape is the no-crystal fallback).  Closes the gap where bond
        # LENGTHS and ANGLES all match yet the FOLD is wrong (anti vs gauche, omega flip) at large RMSD
        # and the eye said 0.  SIGN-carrying.  best-of `torsion_realized` = does SOME frame reproduce
        # the crystal fold (legit-rotamer-safe); PER-FRAME `torsion_worst_dev` surfaces a frame-0
        # wrong-fold the best-of hides.  READ-ONLY columns — NOT folded into _mgate / NOT a never-worse
        # floor yet (gate-readiness assessed on the two-sided evidence first, as the M-L axis needed).
        # Env-gated DELFIN_EYE_TORSION -> byte-identical off.
        torsion_worst_dev = torsion_worst_signed = torsion_worst_where = None
        torsion_worst_type = torsion_worst_n = torsion_realized = torsion_n_anchored = None
        if os.environ.get("DELFIN_EYE_TORSION", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_torsion as _TOR
                _tr = _TOR.manifold_worst_torsion(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                torsion_worst_dev = _tr["torsion_worst_dev"]; torsion_worst_signed = _tr["torsion_worst_signed"]
                torsion_worst_where = _tr["torsion_worst_where"]; torsion_worst_type = _tr["torsion_worst_type"]
                torsion_worst_n = _tr["torsion_worst_n"]; torsion_realized = _tr["torsion_realized"]
                torsion_n_anchored = _tr["torsion_n_anchored"]
            except Exception:
                pass
        # ===== GRAPH-GEOMETRY per-atom (Axis 7, 2026-07-16) — the UNIVERSALITY backbone =====
        # Per heavy atom, the build's local geometry vs the geometry DERIVED FROM ITS GRAPH ENVIRONMENT
        # (neighbours + bond orders from length + ring/aromatic) — covalent radii (whole periodic table)
        # + VSEPR-from-group + the 307k-CCDC per-signature Walsh ceiling, NOT an RDKit hyb label.  So it
        # is UNIVERSAL (any element/CN/bonding-mode by the SAME rule) and fixes the RDKit sp2/sp3
        # mislabel.  Dual ground truth (the crystal's OWN per-atom geometry wins; the SAME build-anchored
        # correspondence the M-L axis threads).  best-of `graph_geom_realized` = some frame reproduces
        # every atom's ideal (legit-distortion-safe); PER-FRAME `graph_geom_worst_sev` surfaces a frame-0
        # per-atom defect the best-of hides.  READ-ONLY columns — NOT folded into _mgate / NOT a
        # never-worse floor yet (gate-readiness on two-sided evidence + human calibration first, as M-L needed).
        # Env-gated DELFIN_EYE_GRAPH_GEOM -> byte-identical off.
        graph_geom_worst_sev = graph_geom_worst_signed = graph_geom_worst_where = None
        graph_geom_worst_type = graph_geom_worst_n = graph_geom_realized = graph_geom_n_anchored = None
        if os.environ.get("DELFIN_EYE_GRAPH_GEOM", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import find_graph_geometry as _GG
                _ggr = _GG.manifold_worst_graph_geom(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                graph_geom_worst_sev = _ggr["graph_geom_worst_sev"]; graph_geom_worst_signed = _ggr["graph_geom_worst_signed"]
                graph_geom_worst_where = _ggr["graph_geom_worst_where"]; graph_geom_worst_type = _ggr["graph_geom_worst_type"]
                graph_geom_worst_n = _ggr["graph_geom_worst_n"]; graph_geom_realized = _ggr["graph_geom_realized"]
                graph_geom_n_anchored = _ggr["graph_geom_n_anchored"]
            except Exception:
                pass
        # ===== LINEAR-CENTRE (sp / cumulated-double or triple) — an sp centre (azide N=N=N central N,
        # allene/cumulene =C=, isocyanate/thiocyanate/carbodiimide central atom, INTERNAL alkyne/nitrile,
        # linear polyhalide) built BENT off ~180°.  Human calibration case: a coordinated azide N=N=N built
        # bent.  The graph-geometry axis misses it (its linear check gates on the build's OWN class, which a
        # distorted/stretched build self-mislabels "bent"; the generic angle axis catches only 1 of 4
        # equivalent azides under one global-fit correspondence).  This axis anchors the linearity verdict to
        # the CRYSTAL via a bond-order-INDEPENDENT relaxed signature (element + heavy-neighbour ELEMENTS +
        # H-count) so it reaches the mislabelled build atom AND needs no per-atom correspondence (fires all 4);
        # 180° theory band is the no-crystal fallback.  UNIVERSAL (N/C/Br… by the SAME first-principles rule).
        # best-of `linear_centre_realized` = some frame builds every sp centre linear (legit-distortion-safe);
        # PER-FRAME `linear_centre_worst_sev` surfaces a frame-0 bend the best-of hides.  READ-ONLY columns —
        # NOT folded into _mgate / NOT a never-worse floor yet (gate-readiness on two-sided evidence + human
        # calibration first, as every axis before it).  Env-gated DELFIN_EYE_LINEAR_CENTRE -> byte-identical off.
        linear_centre_worst_sev = linear_centre_worst_signed = linear_centre_worst_where = None
        linear_centre_build_ang = linear_centre_ref_ang = linear_centre_delta = None
        linear_centre_worst_n = linear_centre_realized = linear_centre_n_sigs = None
        if os.environ.get("DELFIN_EYE_LINEAR_CENTRE", "1") == "1":
            try:
                from delfin.weddell.detectors import find_graph_geometry as _LC
                _lcr = _LC.manifold_worst_linear_centre(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    [s for s, _ in csd_heavy], [p for _, p in csd_heavy])
                linear_centre_worst_sev = _lcr["linear_centre_worst_sev"]; linear_centre_worst_signed = _lcr["linear_centre_worst_signed"]
                linear_centre_worst_where = _lcr["linear_centre_worst_where"]; linear_centre_build_ang = _lcr["linear_centre_build_ang"]
                linear_centre_ref_ang = _lcr["linear_centre_ref_ang"]; linear_centre_delta = _lcr["linear_centre_delta"]
                linear_centre_worst_n = _lcr["linear_centre_worst_n"]; linear_centre_realized = _lcr["linear_centre_realized"]
                linear_centre_n_sigs = _lcr["linear_centre_n_sigs"]
            except Exception:
                pass
        # ===== CONJUGATION-PLANARITY (Axis 13, 2026-07-17) — the inter-fragment / donor-into-pi coplanarity
        # a locally-sp2 group ROTATES out of (an aromatic -NH2, a hydrazone inter-ring twist; the #1
        # human-calibration blind spot).  DUAL ground truth: the crystal's OWN fold for that SAME conjugated bond
        # wins (build-vs-crystal delta -> XRD-silent by construction, crystal-as-build -> 0; twisted-in-
        # crystal biaryl silent); reference-free SMOOTHNESS law is the no-crystal fallback (smooth bow OK,
        # sharp kink fires).  The crystal is passed WITH H (the amine coplanarity fold needs it).  READ-ONLY
        # columns — NOT folded into _mgate / NOT a never-worse floor (gate-readiness assessed on the two-
        # sided evidence + human calibration first, as every new axis before it).  Env-gated -> byte-identical off.
        conj_planar_realized = conj_planar_worst_delta = conj_planar_n_off = None
        conj_planar_worst = None; conj_planar_n_axes = None
        if os.environ.get("DELFIN_EYE_CONJ_PLANAR", "1") == "1" and _smi_rc:
            try:
                from delfin.weddell.detectors import conjugated_torsion as _CP
                _cpv = _CP.manifold_conj_planar(
                    [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames],
                    _smi_rc, [s for s, _ in csd_atoms], [p for _, p in csd_atoms])
                conj_planar_realized = _cpv["conj_planar_realized"]
                conj_planar_worst_delta = _cpv["conj_planar_worst_delta"]
                conj_planar_n_off = _cpv["conj_planar_n_off"]
                conj_planar_worst = _cpv["conj_planar_worst"]
                conj_planar_n_axes = _cpv["n_conj_axes"]
            except Exception:
                pass
        # ===== TIER-2 BEST-VALID-FRAME SEVERITY (the never-worse GATE anchor, 2026-07-17) =====
        # The 12 per-frame-worst axis columns above are READ-ONLY DIAGNOSTICS: worst-over-ALL-frames, so a
        # candidate that legitimately ADDS a distorted sibling frame (diversity) RAISES them -> they cannot
        # gate (a false block STALLS the construction loop).  The never-worse GATE instead reads the severity
        # ON THE CRYSTAL-MATCHING (best_valid = min-RMSD topo-valid) FRAME: a distorted sibling has a HIGHER
        # RMSD so it NEVER becomes best_valid -> this value is UNCHANGED by adding it (diversity-safe by
        # construction); a real regression on the EMITTED frame RAISES it; a defect fix LOWERS it.  Computed
        # through the SAME detector code path on the SINGLE best_valid frame (best-of-over-1 == that frame's
        # severity) so no new severity logic is introduced.  None when best_valid is None OR the axis env
        # flag is OFF -> the loop's tier-2 floor is then DORMANT (byte-identical).  ONE uniform loop; ww is
        # computed read-only (HELD out of the gate in loop.py -- broken-COUNT, bands still want calibration).
        _bv = {k: None for k in ("ml_len_bv_sev", "coord_angle_bv_sev", "donor_angle_bv_sev",
                                 "org_bond_bv_sev", "graph_geom_bv_sev", "linear_centre_bv_sev",
                                 "torsion_bv_sev", "arrangement_bv_sev", "elec_bv_sev",
                                 "hydride_bv_sev", "conj_planar_bv_sev", "reffree_torsion_bv_sev",
                                 "lone_pair_bv_sev", "ww_bv_sev")}
        if best_valid is not None and 0 <= best_valid < len(frames):
            if len(frames) == 1:
                # the single frame IS best_valid -> the per-frame-worst columns ALREADY are its severity
                _bv.update(ml_len_bv_sev=ml_len_worst_sev, coord_angle_bv_sev=ca_worst_sev,
                           donor_angle_bv_sev=da_worst_sev, org_bond_bv_sev=ob_worst_sev,
                           graph_geom_bv_sev=graph_geom_worst_sev, linear_centre_bv_sev=linear_centre_worst_sev,
                           torsion_bv_sev=torsion_worst_dev, arrangement_bv_sev=arr_worst_dev,
                           elec_bv_sev=elec_worst_sev, hydride_bv_sev=hydride_worst_sev,
                           conj_planar_bv_sev=conj_planar_worst_delta, ww_bv_sev=ww_broken_total)
            else:
                _bvat = frames[best_valid][1]
                _bvf = [([s for s, _ in _bvat], np.array([p for _, p in _bvat]))]   # crystal-matching frame ONLY
                _chs = [s for s, _ in csd_heavy]; _chp = [p for _, p in csd_heavy]
                _cas = [s for s, _ in csd_atoms]; _cap = [p for _, p in csd_atoms]
                try: _wcs, _wcp = _read_frame0(ccf)                                 # crystal WITH H (for ww)
                except Exception: _wcs = _wcp = None
                _I = __import__

                # ===== THE min-RMSD FRAME IS NOT A SAFE ANCHOR (DELFIN_EYE_BV_MANIFOLD_MIN) =====
                #
                # The block above argues these axes are "diversity-safe by construction" because
                # "a distorted sibling has a HIGHER RMSD so it NEVER becomes best_valid".  That
                # holds for a BAD sibling and FAILS for a GOOD one -- and a good additive lever
                # adds exactly the good kind.  Measured 2026-08-03 on the five systems that
                # blocked an additive beta pass: best_valid_rmsd MOVED, and moved DOWN every time
                # (1.928->1.673, 1.284->0.992, 0.647->0.622, 0.656->0.647, 0.999->0.957 on the
                # five systems).  The new frame matched the crystal BETTER,
                # took over the anchor, and its local severity was then reported as a regression
                # -- while cap_LOST and good_regr were both 0 and no existing frame had changed.
                # Three independent completeness levers hit this the same night.
                #
                # SAME defect this file already fixed TWICE: the polyhedron floor ("scan ALL
                # realistic frames and keep the BEST ... no longer punishes adding the right
                # isomer"; 3/1000 "regressions" were wins the min-RMSD frame hid) and
                # arrangement_bv_sev (switched to the full-manifold value for the symmetric-
                # ligand artifact).  The remaining twelve axes never got it.
                #
                # The fix keeps the INTENT -- "did the emitted geometry get worse?" -- and drops
                # the reliance on one frame's RMSD luck: evaluate each axis over the realistic
                # frames and keep the BEST (min) severity.  Adding a frame can then only lower or
                # hold a value, never raise it, so a completeness win cannot read as a regression;
                # a genuine degradation still raises it, because it degrades every frame.
                #
                # Default OFF -> byte-identical, ONE env read, and it is measured against the
                # PLAIN champion with no construction flag on: the correction has to stand on its
                # own before it may license anything.
                # THE CAP WAS SIX, AND SIX WAS MY SHORTCUT, NOT THE INTENT.  Both earlier fixes
                # in this file say "scan ALL realistic frames and keep the BEST"; sampling the
                # six lowest-RMSD ones re-introduces exactly the reliance on RMSD luck that the
                # correction exists to remove -- RMSD rank has no reason to correlate with a
                # donor-angle or torsion severity.  Measured 2026-08-03, the two systems that
                # still blocked the additive conformer ensemble with the correction ALREADY on:
                #     system A   9 -> 46 frames   best_valid_rmsd 1.376 -> 1.184   donor_angle 1.93 -> 4.01
                #     system B   3 -> 21 frames   best_valid_rmsd 1.650 -> 1.536   torsion 0.0 -> 160.8
                # Both anchors moved CLOSER to the crystal and both were reported as regressions
                # -- the same defect, one layer down, hidden behind the cap.
                # The cap stays only as a runtime backstop, high enough not to bind in practice.
                _bv_frames = [_bvf]
                if os.environ.get("DELFIN_EYE_BV_MANIFOLD_MIN", "0") == "1":
                    try:
                        _bvmax = max(6, int(os.environ.get("DELFIN_EYE_BV_MANIFOLD_MAX", "64")))
                        _real = [k for k in range(len(frames)) if reals[k] < 3.0]
                        # ===== RMSD MUST NOT SELECT WHAT THE EYE LOOKS AT =====================
                        # (User 2026-08-03: "RMSD is the worst measure we have ... Weddell sees
                        # everything, and if it does not see it yet it is sharpened with my eye.")
                        # The realism condition reals[k] < 3.0 is a PHYSICAL criterion and may
                        # filter.  The sorting after it was RMSD -- and on a manifold of more than
                        # _bvmax frames the worst measure we have thus decided WHICH frames the
                        # severity axes got to see at all.
                        # Measured over 994 systems (one rows file):
                        #     112 systems have MORE than 64 frames  -> there the cap bound
                        #      27 systems have more than 128,  largest manifold 287 frames
                        #     these 112 carry on average 74.3 hard frames of 116.8
                        # So exactly the most broken manifolds were those in which RMSD made the choice.
                        # With DELFIN_EYE_BV_NO_RMSD_PICK=1 (default 0 -> byte-identical) the axis sees
                        # ALL realistic frames in CONSTRUCTION ORDER.  _bvsev takes the minimum over
                        # the candidates anyway, so more candidates can only LOWER the reported
                        # severity, never raise it -- the change is monotone and cannot invent a
                        # new regression.
                        # The backstop stays, but high enough that it does not bind -- and if it
                        # does bind, it says so LOUDLY (a silent cap reads as "looked at everything"
                        # although it was not).
                        if os.environ.get("DELFIN_EYE_BV_NO_RMSD_PICK", "0") == "1":
                            _bvmax = max(_bvmax, int(os.environ.get("DELFIN_EYE_BV_NO_RMSD_MAX", "512")))
                            _cand = _real[:_bvmax]
                            if len(_real) > _bvmax:
                                print(f"[eye] ⚠ BV candidates CAPPED: {len(_real)} realistic frames "
                                      f"-> {_bvmax} (construction order, no RMSD). Raise the backstop "
                                      f"DELFIN_EYE_BV_NO_RMSD_MAX if this binds.")
                        else:
                            _cand = sorted(_real, key=lambda k: rmsds[k])[:_bvmax]
                        if best_valid is not None and best_valid not in _cand:
                            _cand = [best_valid] + _cand
                        _bvfs = []
                        for _k in _cand:
                            _at = frames[_k][1]
                            _bvfs.append([([s for s, _ in _at], np.array([p for _, p in _at]))])
                        if _bvfs:
                            _bv_frames = _bvfs
                    except Exception:
                        _bv_frames = [_bvf]

                def _bvsev(flag, thunk, key, need_smi=True):
                    nonlocal _bvf
                    if os.environ.get(flag, "1") != "1" or (need_smi and not _smi_rc):
                        return None
                    _keep, _best = _bvf, None
                    for _f in _bv_frames:
                        _bvf = _f                      # the thunks close over this NAME
                        try:
                            _r = thunk()
                            _v = _r.get(key) if isinstance(_r, dict) else None
                        except Exception:
                            _v = None
                        if isinstance(_v, (int, float)) and not isinstance(_v, bool):
                            _best = _v if _best is None else min(_best, _v)
                    _bvf = _keep
                    return _best
                _bv.update(
                    ml_len_bv_sev=_bvsev("DELFIN_EYE_ML_LENGTH",
                        lambda: _I("find_ml_bond_length").manifold_worst_ml(_bvf, _smi_rc, _chs, _chp, whitelist=_elec_wl), "ml_len_worst_sev"),
                    coord_angle_bv_sev=_bvsev("DELFIN_EYE_COORD_ANGLE",
                        lambda: _I("find_coord_angle").manifold_worst_coord_angle(_bvf, _smi_rc, _chs, _chp, whitelist=_elec_wl), "coord_angle_worst_sev"),
                    donor_angle_bv_sev=_bvsev("DELFIN_EYE_DONOR_ANGLE",
                        lambda: _I("find_donor_angle").manifold_worst_donor_angle(_bvf, _smi_rc, _chs, _chp, whitelist=_elec_wl), "donor_angle_worst_sev"),
                    org_bond_bv_sev=_bvsev("DELFIN_EYE_ORG_BOND",
                        lambda: _I("find_organic_bond_length").manifold_worst_organic(_bvf, _smi_rc, _chs, _chp), "org_bond_worst_sev"),
                    graph_geom_bv_sev=_bvsev("DELFIN_EYE_GRAPH_GEOM",
                        lambda: _I("find_graph_geometry").manifold_worst_graph_geom(_bvf, _smi_rc, _chs, _chp), "graph_geom_worst_sev"),
                    linear_centre_bv_sev=_bvsev("DELFIN_EYE_LINEAR_CENTRE",
                        lambda: _I("find_graph_geometry").manifold_worst_linear_centre(_bvf, _chs, _chp), "linear_centre_worst_sev", need_smi=False),
                    torsion_bv_sev=_bvsev("DELFIN_EYE_TORSION",
                        lambda: _I("find_torsion").manifold_worst_torsion(_bvf, _smi_rc, _chs, _chp), "torsion_worst_dev"),
                    # reference-free, ENERGY-FREE torsion realism: deviation from the ALLOWED rotamer value
                    # (planar for amide/ester), NO crystal mapping -> NO symmetric-ligand artifact (unlike the
                    # crystal-anchored torsion_worst_dev).  Conservative: only STIFF amide/ester wrong folds fire;
                    # sp3/flexible legitimately populate the full range -> silent (one symmetric-ligand system reads 0, not the 91 artifact).
                    reffree_torsion_bv_sev=_bvsev("DELFIN_EYE_TORSION_REFFREE",
                        lambda: _I("find_torsion").manifold_reffree_torsion(_bvf, _smi_rc), "reffree_torsion_worst_sev"),
                    # arrangement: the single best-valid-FRAME call mis-maps a SYMMETRIC ligand -> a false ~90deg
                    # on a frame RMSD says matches the crystal (one system: best_valid_rmsd 0.223 but bv 92 while the
                    # robust FULL-MANIFOLD arr_worst_dev=0; 6596 systems, 24%).  Use the full-manifold arrangement
                    # (arr_worst_dev, best-of over all frames, diversity-safe) already computed above as the truth.
                    arrangement_bv_sev=arr_worst_dev,
                    elec_bv_sev=_bvsev("DELFIN_EYE_ELECTRONIC",
                        lambda: _I("find_electronic_geometry").manifold_electronic(_bvf, _smi_rc, _chs, _chp), "elec_worst_sev"),
                    hydride_bv_sev=_bvsev("DELFIN_EYE_HYDRIDE",
                        lambda: _I("find_hydride_donor").manifold_worst_hydride(_bvf, _smi_rc, _chs, _chp), "hydride_worst_sev"),
                    conj_planar_bv_sev=_bvsev("DELFIN_EYE_CONJ_PLANAR",
                        lambda: _I("conjugated_torsion").manifold_conj_planar(_bvf, _smi_rc, _cas, _cap), "conj_planar_worst_delta"),
                    lone_pair_bv_sev=_bvsev("DELFIN_EYE_LONE_PAIR",
                        lambda: _I("find_lone_pair_coordination").manifold_worst_lone_pair(_bvf, _smi_rc, _cas, _cap), "lone_pair_worst_sev"),
                    ww_bv_sev=_bvsev("DELFIN_EYE_WW",
                        lambda: _I("find_noncovalent_ww").run(_smi_rc, _bvf, _wcs, _wcp), "ww_broken_total"),
                )
        # ===== CRYSTAL-ANCHORED QUALITY into the folded gate (User 2026-07-20 eye-review) =====
        # manifold_gate omitted the crystal-anchored per-frame quality, so a build with a defect the eye
        # MEASURED (one system: poly CShM 11; another: donor_angle 2.6) still scored ~0 = "perfect".  Fold the
        # RELIABLE crystal-anchored axes: the severity axes (poly + M-L length, coord/donor angle, organic
        # bond, graph geometry, electronic, hydride, linear centre) as band-normalised excess over the tier2
        # band, PLUS conj_planar -- the INTER-FRAGMENT pi-twist (User 2026-07-20: biphenyl "not completely
        # planar to each other"; relative orientation of fragments = conformational realism).  conj_planar is a
        # CRYSTAL-ANCHORED build-vs-crystal fold DELTA (band 30deg) -> reliable (p50=0, clean systems null).
        # torsion/arrangement are EXCLUDED: those are ABSOLUTE (a clean crystal legitimately twists -- one
        # at 92deg -- non-discriminative); they stay in the never-worse GATE as regression deltas.  Verified on
        # a 50000-system census: silent on clean (three clean systems caq=0), surfaces defects (0->7.8,
        # 0.03->0.62, a biphenyl twist conj90 -> +4).  best-valid-frame -> diversity-safe.  Env
        # DELFIN_EYE_QUALITY_IN_GATE=1 default, =0 reverts.
        if os.environ.get("DELFIN_EYE_QUALITY_IN_GATE", "1") == "1":
            _caq = 0.0
            if isinstance(poly_cshm_vs_ccdc, (int, float)) and not isinstance(poly_cshm_vs_ccdc, bool):
                _caq += max(0.0, float(poly_cshm_vs_ccdc) - 3.0) / 3.0
            for _ck in ("ml_len_bv_sev", "coord_angle_bv_sev", "donor_angle_bv_sev", "org_bond_bv_sev",
                        "graph_geom_bv_sev", "elec_bv_sev", "hydride_bv_sev", "linear_centre_bv_sev"):
                _cv = _bv.get(_ck)
                if isinstance(_cv, (int, float)) and not isinstance(_cv, bool):
                    _caq += max(0.0, float(_cv) - 2.0) / 2.0
            _cp = _bv.get("conj_planar_bv_sev")   # inter-fragment pi-twist (biphenyl), crystal-anchored delta
            if isinstance(_cp, (int, float)) and not isinstance(_cp, bool):
                _caq += max(0.0, float(_cp) - 30.0) / 30.0
            _ar = _bv.get("arrangement_bv_sev")   # coordination arrangement (cis/trans, donor sites) vs crystal (robust manifold)
            if isinstance(_ar, (int, float)) and not isinstance(_ar, bool):
                _caq += max(0.0, float(_ar) - 30.0) / 30.0
            _rt = _bv.get("reffree_torsion_bv_sev")  # STIFF amide/ester wrong fold, reference-free/energy-free (sev 0-~5)
            if isinstance(_rt, (int, float)) and not isinstance(_rt, bool):
                _caq += max(0.0, float(_rt) - 2.0) / 2.0
            _lp = _bv.get("lone_pair_bv_sev")     # sp3 donor coordinating trigonal-planar (lone-pair defect; sev 0-0.6)
            if isinstance(_lp, (int, float)) and not isinstance(_lp, bool):
                _caq += max(0.0, float(_lp) - 0.3) / 0.3
            _mgate += 2.0 * _caq
        row = {
            "refcode": rc, "n_frames": len(frames),
            "ccdc_biaryl_realized": ccdc_biaryl_realized,          # ligand-quality: build reproduces crystal twist?
            "biaryl_overplanar_max": _biaryl_over_max,             # deg the build flattened vs the crystal
            "n_biaryl_overplanar": _n_biaryl_over,
            "ccdc_backbone_stereo_realized": ccdc_backbone_stereo_realized,  # build reproduces crystal cis/trans?
            "n_backbone_stereocentres": _bb_stereo_n,
            "backbone_stereo_missing": _bb_stereo_missing,
            # STEREOCENTRE (R/S) ABSOLUTE-config completeness + sp3 realism (2026-07-17, human calibration case).
            "stereo_config_realized": stereo_config_realized,  # some frame IS the crystal's FULL stereoisomer (up to automorph)
            "stereo_backbone_realized": _stereo_bb_real,       # main-group sp3 backbone R/S alone realised?
            "stereo_metal_realized": _stereo_met_real,         # CN4 tetrahedral metal twist (Delta/Lambda) alone realised?
            "n_stereocentres": _stereo_n,                      # genuine stereocentres (sp3 + non-planar CN4 metal)
            "n_stereo_backbone": _stereo_bb_n,
            "n_stereo_metal": _stereo_met_n,
            "stereo_realized_frac": _stereo_frac,              # fraction of frames realising the crystal's full config
            "n_stereo_flat_build": _stereo_flat,               # REALISM: build frames with a flattened sp3 stereocentre
            "stereo_missing_where": _stereo_where,             # bottleneck centre(s) / "joint" (diagnosis)
            "stereo_detail": _stereo_detail,
            "ccdc_arrangement_realized": ccdc_arrangement_realized,   # #4: build reproduces crystal trans-pattern?
            "n_crystal_trans_pairs": _n_trans_pairs,
            "helicity_applicable": _helicity_applicable,             # #5: tris(bidentate) -> Λ/Δ isomerism exists?
            "n_helicity_signs_built": _n_helicity_signs,             # 1 or 2 (achiral SMILES needs 2)
            "sp2_donor_metal_oop_max": _sp2_metal_oop_max,           # #6: metal out of sp2-donor pi-plane (A)
            "n_sp2_donor_out_of_plane": _n_sp2_donor_oop,
            **_sp2_oop_deg,          # sp2 oop as an ANGLE, delivered/worst frame (DELFIN_EYE_SP2_DONOR_V2)
            **_angreal,                   # reference-free angle realism (DELFIN_EYE_ANGLE_REALISM)
            "ccdc_pyramid_realized": ccdc_pyramid_realized,           # best-of: build keeps sp2 as planar as the crystal?
            "pyramid_over_max": _pyr_over_max,                        # best frame's build-vs-crystal Walsh excess (deg)
            "n_pyramid_over": _n_pyr_over,
            "n_frames_pyramid_over": _n_frames_pyr,                   # PER-FRAME: # frames with an over-distorted sp2
            "pyramid_over_worst": _pyr_worst,                         # PER-FRAME: worst frame's Walsh excess (frame-0-visible)
            # DUAL-DERIVED (SMILES ∧ CCDC) SMILES-EXACT LOCAL LIGAND GEOMETRY axis (2026-07-16): CCDC wins.
            "smiles_ccdc_worst_sev": smiles_ccdc_worst_sev,          # PER-FRAME worst SMILES-exact ligand-violation severity (gate: must not rise)
            "n_smiles_ccdc_worst": n_smiles_ccdc_worst,               # how many ligand atoms violate on that worst frame
            # Eye bundle 6: BEST frame of the same axis -- diversity-safe, because appending can only
            # lower a minimum.  The `*_bv_sev` this axis was missing, now present.
            "smiles_ccdc_bv_sev": smiles_ccdc_bv_sev,                 # BEST frame's strongest SMILES-exact violation
            "smiles_ccdc_realized": smiles_ccdc_realized,             # best-of: some frame has NO SMILES-exact ligand violation
            "smiles_ccdc_worst_atom": smiles_ccdc_worst_atom,         # which ligand atom (diagnosis)
            # BOND-GRAPH INTEGRITY (ligand-scoped torn/collapsed SMILES bonds, 2026-07-16): the ROOT axis.
            "torn_ligand_n_frames_torn": torn_ligand_n_frames_torn,     # frames WITH a torn bond (additive-safe)
            "torn_ligand_n_frames_scored": torn_ligand_n_frames_scored, # scored frames -- difference = CLEAN frames
            "torn_ligand_worst_n": torn_ligand_worst_n,               # PER-FRAME worst count of torn/collapsed LIGAND bonds (gate: additive-aware)
            "torn_ligand_worst_sev": torn_ligand_worst_sev,           # its strongest severity (ROOT ranks above symptoms)
            "torn_ligand_realized": torn_ligand_realized,             # best-of: some frame realises the whole ligand graph
            "torn_ligand_example": torn_ligand_example,               # WHICH bonds are torn (diagnosis)
            # WW / NON-COVALENT (2026-07-16) — INFORMATIONAL only (the eye SEES it; NOT folded into the gate):
            "ww_hbond_expected": ww_hb_expected,       # crystal intramolecular H-bonds (dual-derived SMILES∧CCDC)
            "ww_hbond_realized": ww_hb_realized,       # how many the build realises (best-of across frames)
            "ww_hbond_broken": ww_hb_broken,           # crystal H-bonds the build MISSES in every frame (real conformer defect)
            "ww_hbond_worst_gap": ww_hbond_worst_gap,  # biggest build-vs-crystal D...A elongation (A)
            "ww_pi_broken": ww_pi_broken,              # crystal pi-stacks the build misses (e.g. 3.7A->10A)
            "ww_conj_broken": ww_conj_broken,          # conjugated rings the build buckles/de-conjugates vs crystal
            # UNIVERSAL broadened WW types (2026-07-16) — first-principles (periodic group), each proven to fire:
            "ww_halogen_broken": ww_halogen_broken,    # crystal C-X...A (X=Cl/Br/I/At) sigma-hole bonds the build breaks
            "ww_chalcogen_broken": ww_chalcogen_broken,# crystal R-S/Se/Te...A chalcogen bonds broken (e.g. S...N 2.84->4.74A)
            "ww_pnictogen_broken": ww_pnictogen_broken,# crystal R-P/As/Sb...A pnictogen bonds broken
            "ww_chpi_broken": ww_chpi_broken,          # crystal C-H...pi contacts the build splays (e.g. 2.54->5.67A)
            "ww_cationpi_broken": ww_catpi_broken,     # crystal cation-pi contacts broken (e.g. N+...ring 4.25->6.82A)
            "ww_inter_skipped": ww_inter_skipped,      # INTRA/INTER classifier: crystal contacts dropped as inter-component
            "ww_broken_total": ww_broken_total,        # all broken WW contacts (every type) — informational manifold-wide
            "ww_worst": ww_worst,                      # the biggest WW defect (diagnosis)
            # M–L / M=E BOND-LENGTH (2026-07-16) — dual-ground-truth, BIDIRECTIONAL.  READ-ONLY (the eye
            # SEES it manifold-wide; NOT folded into the gate yet — two-sided evidence first).
            "ml_len_worst_sev": ml_len_worst_sev,      # PER-FRAME worst hard M-L/M=E length-violation severity
            "ml_len_worst_n": ml_len_worst_n,          # how many M-L bonds violate on that worst frame
            "ml_len_worst_delta": ml_len_worst_delta,  # signed A (build - crystal): direction-carrying (bidirectional)
            "ml_len_worst_dir": ml_len_worst_dir,      # too-short (dative floor) | too-long (M=E flattened / decoord)
            "ml_len_worst_where": ml_len_worst_where,  # which M-L bond (diagnosis)
            "ml_len_realized": ml_len_realized,        # best-of: some frame has NO hard M-L length violation
            "ml_len_n_anchored": ml_len_n_anchored,    # #M-L bonds anchored to the crystal (else chemistry prior)
            "ml_len_uncoord_n": ml_len_uncoord_n,      # #SMILES donors the CRYSTAL leaves beyond bonding (NOT a length defect)
            "ml_len_uncoord_where": ml_len_uncoord_where,  # which donor(s) — coordination-topology / completeness signal
            "ml_len_collapse_n": ml_len_collapse_n,     # #UNDRAWN heavy atoms crushed into a metal (worst frame) — WEDDELL_ML_COLLAPSE
            "ml_len_collapse_where": ml_len_collapse_where,  # which atom(s) — the collapse the DRAWN-bond scan cannot see
            # HYDRIDE / BOROHYDRIDE (μ-H) DONOR (Axis 11, 2026-07-16) — the H/B twin of the M–L axis: hydride
            # (M–H) + borohydride (M···B) donors the M–L axis (heavy-donor-only, H-dropped map) + H-realism
            # (cedes hydrides) leave OPEN (a 4× B–Zr built +0.33..+0.80 Å too long was eye-silent).  Dual ground
            # truth (crystal M···B wins).  BIDIRECTIONAL.  READ-ONLY (the eye SEES it manifold-wide; NOT in _mgate).
            "hydride_worst_sev": hydride_worst_sev,      # PER-FRAME worst hard hydride/borohydride distance violation
            "hydride_worst_n": hydride_worst_n,          # #contacts violating on that worst frame
            "hydride_worst_delta": hydride_worst_delta,  # signed A (build - crystal): direction-carrying (bidirectional)
            "hydride_worst_dir": hydride_worst_dir,      # too-long (loose/decoordinated borohydride) | too-short
            "hydride_worst_mode": hydride_worst_mode,    # bh (borohydride M···B) | mh (terminal hydride M–H)
            "hydride_worst_where": hydride_worst_where,  # which contact (diagnosis)
            "hydride_realized": hydride_realized,        # best-of: some frame has NO hard hydride/borohydride violation
            "hydride_n_contacts": hydride_n_contacts,    # #hydride/borohydride contacts detected in the build (frame-0)
            "hydride_n_anchored": hydride_n_anchored,    # #contacts anchored to the crystal (else per-(metal,mode) band)
            # ORGANIC BOND-LENGTH / BOND-ORDER (Axis 10, 2026-07-16) — the ORGANIC twin of the M–L length
            # axis: an organic bond built the WRONG LENGTH FOR ITS SMILES ORDER (order lost/added, e.g.
            # a C=C-length bond stretched to C-C single length) that the gross-breakage detectors miss.
            # Dual ground truth (crystal wins).  BIDIRECTIONAL.  READ-ONLY (the eye SEES it; NOT in _mgate).
            "org_bond_worst_sev": ob_worst_sev,        # PER-FRAME worst hard organic length/order violation severity
            "org_bond_worst_n": ob_worst_n,            # #organic bonds violating on that worst frame
            "org_bond_worst_delta": ob_worst_delta,    # signed A (build - expected): direction-carrying (bidirectional)
            "org_bond_worst_dir": ob_worst_dir,        # too-short (order added) | too-long (order lost)
            "org_bond_worst_order": ob_worst_order,    # SMILES order-class of the worst bond (single/double/triple/aromatic)
            "org_bond_worst_where": ob_worst_where,    # which organic bond (diagnosis)
            "org_bond_realized": ob_realized,          # best-of: some frame has NO hard organic length violation
            "org_bond_n_anchored": ob_n_anchored,      # #organic bonds anchored to the crystal (else calibrated prior)
            # ELECTRONIC GEOMETRY / J-T (Axis 8, 2026-07-16) — d_count = group − ox (first-principles /
            # universal); build too-REGULAR where the crystal's J-T ion is elongated.  READ-ONLY (NOT in
            # _mgate).  The whitelist keeps the M-L axis from double-reporting the expected-long bonds.
            "elec_worst_sev": elec_worst_sev,          # PER-FRAME worst electronic-geometry violation severity
            "elec_worst_type": elec_worst_type,        # jt-too-regular | jt-over-distorted
            "elec_worst_delta": elec_worst_delta,      # signed A (crystal − build axial elongation): direction-carrying
            "elec_worst_dir": elec_worst_dir,          # too-regular (build ignores J-T) | over-distorted (rare)
            "elec_worst_where": elec_worst_where,      # which J-T center + axial pair (diagnosis)
            "elec_worst_metal": elec_worst_metal,      # the J-T metal
            "elec_worst_dcount": elec_worst_dcount,    # its d-electron count (from ox = group − d)
            "elec_realized": elec_realized,            # best-of: some frame reproduces the J-T elongation
            "elec_n_jt_centers": elec_n_jt_centers,    # #strong-J-T centers the crystal shows as distorted
            "elec_n_whitelist": elec_n_whitelist,      # #electronically-expected-long bonds emitted for the M-L axis
            "elec_metals": elec_metals,                # transition metals analysed
            "elec_dcounts": elec_dcounts,              # their d-counts (universality trace)
            # COORDINATION ARRANGEMENT (2026-07-16) — cis/trans/fac-mer vs crystal (dual ground truth) +
            # group-theoretic completeness (Polya AUTHORITY, not MolBar).  READ-ONLY (the eye SEES it; NOT
            # folded into the gate — two-sided evidence + human calibration first).
            "arrangement_worst_dev": arr_worst_dev,    # BEST-of worst donor-pair cis↔trans swap-vs-crystal (deg); 0 iff realised
            "arrangement_worst_where": arr_worst_where,  # which metal + donor pair (diagnosis)
            "arrangement_worst_dir": arr_worst_dir,    # build-cis/crystal-trans | build-trans/crystal-cis (bidirectional)
            "arrangement_realized": arr_realized,      # best-of: some frame reproduces the crystal arrangement (no swap)
            "arrangement_n_theory": arr_n_theory,      # chelate-aware Polya count of distinct arrangements (the AUTHORITY)
            "arrangement_n_realized": arr_n_realized,  # distinct arrangements the manifold realises (crystal-geometry-fixed fp)
            "arrangement_missing": arr_missing,        # group-theoretic arrangements the manifold LACKS (>=1 if crystal's absent)
            "arrangement_overcount": arr_overcount,    # arrangements built BEYOND the group-theoretic count (spurious/folded)
            "arrangement_complete": arr_complete,      # crystal arrangement realised AND no group-theoretic isomer missing
            # COORDINATION ANGLE (Axis 9, 2026-07-16) — the CONTINUOUS donor-metal-donor angle distorted vs
            # the crystal's OWN angle (dual ground truth, universal, no per-polyhedron table).  De-dups the
            # arrangement axis's clean cis↔trans swaps; consumes _elec_wl.  READ-ONLY (NOT in _mgate).
            "coord_angle_worst_sev": ca_worst_sev,     # PER-FRAME worst hard coordination-angle distortion severity
            "coord_angle_worst_delta": ca_worst_delta,  # signed deg (build − crystal): opened(+)/compressed(−), bidirectional
            "coord_angle_worst_dir": ca_worst_dir,     # opened (straightened) | compressed (pinched)
            "coord_angle_worst_where": ca_worst_where,  # which metal + donor pair (diagnosis)
            "coord_angle_worst_n": ca_worst_n,         # #hard distorted donor pairs on that worst frame
            "coord_angle_realized": ca_realized,       # best-of: some frame reproduces the crystal's angles (diversity-safe)
            "coord_angle_best_maxdev": ca_best_maxdev,  # best-of: smallest (over frames) worst-pair |delta| (deg)
            "coord_angle_perframe_maxdev": ca_perframe_maxdev,  # per-frame worst |delta| over all frames (raw, deg)
            "coord_angle_n_pairs": ca_n_pairs,         # #donor pairs anchored to the crystal
            # DONOR ANGLE (Axis 12, 2026-07-16) — the angle AT the coordinating donor (M-E-X, vertex at the
            # donor), sorted swap-invariant vs the crystal's own angle.  Complementary to Axis 9 (metal
            # vertex); catches the build-linearised-to-180° donor (the selenourea case) all 11 axes miss.  READ-ONLY.
            "donor_angle_worst_sev": da_worst_sev,       # PER-FRAME worst hard donor-angle distortion severity
            "donor_angle_worst_delta": da_worst_delta,   # signed deg (build − crystal): opened(+)/compressed(−), bidirectional
            "donor_angle_worst_dir": da_worst_dir,       # opened (straightened toward linear) | compressed (over-pinched)
            "donor_angle_worst_where": da_worst_where,   # which metal + donor (diagnosis)
            "donor_angle_worst_n": da_worst_n,           # #hard distorted donors on that worst frame
            "donor_angle_realized": da_realized,         # best-of: some frame reproduces the crystal's donor angles (diversity-safe)
            "donor_angle_best_maxdev": da_best_maxdev,   # best-of: smallest (over frames) worst-donor |delta| (deg)
            "donor_angle_perframe_maxdev": da_perframe_maxdev,  # per-frame worst |delta| over all frames (raw, deg)
            "donor_angle_n_angles": da_n_angles,         # #M-E-X angles anchored to the crystal
            **_da_reffree,   # REFERENCE-FREE donor angle (period rule; DELFIN_EYE_DONOR_ANGLE_REFFREE):
                             # the branch that still speaks on the 46.7 % of rows the crystal anchor
                             # leaves null, and on phosphines / amines / carbon donors that the
                             # crystal-anchored gate above structurally skips (DELFIN_EYE_DONOR_ANGLE_OPEN)
            # DONOR-H / sp3-DONOR CLUSTER (2026-08-03) — four detectors that existed and that
            # eye.py never called.  The user saw on one built structure that donor H point into the
            # metal and lie on the M-D axis and that sp3-N donors are built planar instead of tetrahedral.
            # PER-FRAME worst frame + best-of.  READ-ONLY, NO never-worse floor yet.
            "dhf_worst_mxh": dhf_worst_mxh,           # smallest M-X-H angle (crystals ~109 deg)
            "dhf_n_folded": dhf_n_folded,             # #H folded onto the metal, worst frame
            "dhf_n_severe": dhf_n_severe,             # of which severe
            "dhf_where": dhf_where,                   # M-donor-H (diagnosis)
            "dhf_best_min_mxh": dhf_best_min_mxh,     # best-of: best frame in the manifold
            "haxis_n_bad": haxis_n_bad,               # H on the metal / on the M-D axis
            "haxis_best_n_bad": haxis_best_n_bad,     # best-of
            "haxis_worst_mode": haxis_worst_mode,     # H_metal_overlap | H_on_MD_axis
            "amineh_n_bad": amineh_n_bad,             # sp3-N donor: H point toward the metal instead of away
            "amineh_best_n_bad": amineh_best_n_bad,   # best-of
            "sp3d_n_viol": sp3d_n_viol,               # sp3-C donor on the M-C-X axis (~180 instead of 109)
            "sp3d_best_n_viol": sp3d_best_n_viol,     # best-of
            "cgr_n_flag": cgr_n_flag,                 # polyhedron does not fit the CN / metal decoordinated
            "cgr_best_n_flag": cgr_best_n_flag,       # best-of
            # DONOR HYBRIDISATION with the METAL COUNTED IN -- the axis that did not exist
            "dhyb_worst_dev": dhyb_worst_dev,         # degrees of deviation from the expected geometry
            "dhyb_worst_kind": dhyb_worst_kind,       # tetrahedral_flattened / planar_pyramidalised / ...
            "dhyb_worst_where": dhyb_worst_where,     # M-donor (diagnosis)
            "dhyb_n_bad": dhyb_n_bad,                 # #donors outside the band, worst frame
            "dhyb_best_n_bad": dhyb_best_n_bad,       # best-of
            "dhyb_n_judged": dhyb_n_judged,           # #judged donors (denominator)
            # THE OBJECTIVE AXIS: does the manifold have the hybridisation of THIS crystal?
            "donor_hyb_realized": dhyb_realized,      # True/False/None -- None = not applicable
            "dhyb_n_comparable": dhyb_n_comparable,   # #comparable frames (empty = measurement statement)
            "dhyb_source": dhyb_source,               # 'band' = gate-capable, 'rule' = NOT
            # LIGAND ORIENTATION: does the metal sit IN the plane of its sigma-bound arene?
            "slp_aryl_oop_max": slp_aryl_oop_max,     # distance of the metal from the arene plane (A)
            "slp_best_aryl_oop": slp_best_aryl_oop,   # best-of over the manifold
            "slp_n_aryl_viol": slp_n_aryl_viol,       # #arenes with the metal more than 0.30 A off-plane
            "slp_n_chel_viol": slp_n_chel_viol,       # #chelate rings more than 0.20 A out of plane
            "slp_chel_oop_max": slp_chel_oop_max,     # largest chelate-ring deflection (A)
            # TORSIONS against the crystal-derived band table -- usable without a crystal for the system
            "tband_n_over": tband_n_over,             # #bonds beyond p99.9 of their own bin
            "tband_best_n_over": tband_best_n_over,   # best-of
            "tband_n_binned": tband_n_binned,         # #bonds with a bin (denominator)
            "tband_n_below_p10": tband_n_below_p10,   # #below p10 (too tight)
            # H-REALISM (2026-07-16) — SMILES-anchored per-hydrogen parent identity, BIDIRECTIONAL.
            # READ-ONLY (the eye SEES every unrealistic / dissociated organic H manifold-wide; NOT gated).
            "h_realism_worst_sev": h_realism_worst_sev,    # PER-FRAME worst H-realism defect severity
            "h_realism_n_bad": h_realism_n_bad,            # #bad H on that worst frame
            "h_realism_worst_where": h_realism_worst_where,  # which H / parent (diagnosis)
            "h_realism_worst_kind": h_realism_worst_kind,  # dissociated | missing | extra | mis-parented
            "h_realism_realized": h_realism_realized,      # best-of: some frame realises every H correctly
            "h_realism_n_expected": h_realism_n_expected,  # #SMILES-implied organic H (denominator)
            # PROPER-TORSION / backbone-conformer (2026-07-16, axis 4) — dual-ground-truth, SIGN-carrying.
            # READ-ONLY (the eye SEES the fold manifold-wide; NOT a gate floor yet — two-sided evidence first).
            "torsion_worst_dev": torsion_worst_dev,        # PER-FRAME worst |Δtorsion| vs crystal (deg); frame-0-visible fold defect
            "torsion_worst_signed": torsion_worst_signed,  # signed deg: WHICH WAY the fold is wrong (bidirectional)
            "torsion_worst_where": torsion_worst_where,    # which rotatable bond (diagnosis)
            "torsion_worst_type": torsion_worst_type,      # amide/ester/sp3_sp3/conj (diagnosis)
            "torsion_worst_n": torsion_worst_n,            # how many rotatable bonds fold-violate on that worst frame
            "torsion_realized": torsion_realized,          # best-of: some frame reproduces the crystal fold (legit-rotamer-safe)
            "torsion_n_anchored": torsion_n_anchored,      # #rotatable bonds anchored to the crystal (else theory landscape)
            # CONFORMER COMPLETENESS (Axis 5, 2026-07-16) — the two ANCHOR conformers.  READ-ONLY (the
            # eye SEES it manifold-wide; NOT folded into the gate — two-sided evidence + human calibration
            # first).  NO global-minimum claim: Anchor B = the theory/CCDC-expected low-energy anchor.
            "conf_crystal_realized": conf_crystal_realized,   # ANCHOR A: some valid frame realises the crystal ring-pucker (best-of; DIVERSITY-SAFE loss-only)
            "conf_crystal_missing": _conf_crystal_missing,    # crystal pucker basins no valid frame realises (diagnosis)
            "conf_crystal_underrep": conf_crystal_underrep,   # SOFT: worst fraction of valid frames realising a crystal basin (pinned conformer under-represented)
            "conf_crystal_backbone_frac": conf_backbone_frac, # GRADED+soft: fraction of crystal acyclic backbone rotamers the manifold samples
            "conf_lowE_realized": conf_lowE_realized,         # ANCHOR B: some valid frame realises the low-energy (all-free-6-chair) conformer; None w/o a free 6-ring
            "conf_lowE_missing": _conf_lowE_missing,          # the low-energy chair conformer the manifold never builds simultaneously
            "conf_n_free6_motifs": _conf_n_free6,             # # saturated unconstrained 6-rings (Anchor B applicability)
            "conf_overbuilt": conf_overbuilt,                 # INFORMATIONAL: # valid frames carrying a spurious free-6 boat (NEVER gated — penalising it rewards frame-dropping)
            "conf_worst_missing": conf_worst_missing,         # biggest-gap-first diagnosis (bidirectional)
            "conf_direction": conf_direction,                 # missing-crystal | missing-lowE | backbone-incomplete | over-built
            # THE MISSING AXIS (16.08.): `conf_crystal_realized` is the PUCKER anchor and ONLY
            # that -- 162 systems with an unsampled crystal backbone rotamer were counted as
            # HITS.  This axis measures exactly what was missing there.  Default OFF.
            "conf_backbone_realized": conf_backbone_realized,
            # THE BUILT SIDE of the ring puckers (16.08.).  Without it "one pucker built, the
            # other missing" (enumeration gap) cannot be separated from "the ring is never
            # puckered" (geometry).  Default OFF.
            "conf_n_folds_built": conf_n_folds_built,
            "conf_rings_single_fold": conf_rings_single_fold,
            "conf_rings_multi_fold": conf_rings_multi_fold,
            # GRAPH-GEOMETRY per-atom (Axis 7, 2026-07-16) — the UNIVERSALITY backbone: every atom's
            # expected local geometry DERIVED from its graph environment (covalent-radii bond perception
            # + VSEPR-from-group + 307k-CCDC env ceiling), NOT an RDKit hyb label -> universal (any
            # element/CN/bonding-mode) and fixes the sp2/sp3 mislabel.  Dual ground truth (crystal wins).
            # READ-ONLY (the eye SEES it manifold-wide; NOT folded into _mgate / NOT a floor yet —
            # two-sided evidence + human calibration first).  BIDIRECTIONAL (signed).
            "graph_geom_worst_sev": graph_geom_worst_sev,      # PER-FRAME worst per-atom graph-geometry violation severity
            "graph_geom_worst_signed": graph_geom_worst_signed,  # signed deg/CN: WHICH WAY (over-pyramidal/over-flat/too-open/over-coord)
            "graph_geom_worst_where": graph_geom_worst_where,  # which atom (diagnosis)
            "graph_geom_worst_type": graph_geom_worst_type,    # overcoord / sp2-pyramidal / sp3-flat / angle / linear-bent
            "graph_geom_worst_n": graph_geom_worst_n,          # how many atoms violate on that worst frame
            "graph_geom_realized": graph_geom_realized,        # best-of: some frame reproduces every atom's graph-ideal geometry
            "graph_geom_n_anchored": graph_geom_n_anchored,    # #atoms anchored to the crystal (else pure graph theory)
            # LINEAR-CENTRE (sp/cumulated: azide/allene/isocyanate/nitrile/polyhalide) built bent off ~180°.
            # Crystal-anchored via a bond-order-independent relaxed signature (fixes the coordinated azide the
            # graph-geometry axis mislabels; fires all N equivalent centres).  READ-ONLY (NOT in _mgate).
            "linear_centre_worst_sev": linear_centre_worst_sev,      # PER-FRAME worst sp-centre bend severity
            "linear_centre_worst_signed": linear_centre_worst_signed,  # signed deg (build - ref; negative = bent short of linear)
            "linear_centre_worst_where": linear_centre_worst_where,  # which centre (diagnosis)
            "linear_centre_build_ang": linear_centre_build_ang,      # the build's angle at that centre (deg)
            "linear_centre_ref_ang": linear_centre_ref_ang,          # the crystal's OWN angle (crystal wins) else 180
            "linear_centre_delta": linear_centre_delta,              # bend below the reference (deg)
            "linear_centre_worst_n": linear_centre_worst_n,          # #sp centres bent on that worst frame
            "linear_centre_realized": linear_centre_realized,        # best-of: some frame builds every sp centre linear
            "linear_centre_n_sigs": linear_centre_n_sigs,            # #crystal-linear signatures anchored (else pure theory)
            # CONJUGATION-PLANARITY (Axis 13, 2026-07-17): build reproduces the crystal's OWN fold for every
            # conjugated planar-preferring bond (inter-fragment / donor-into-pi)?  READ-ONLY (NOT in _mgate).
            "conj_planar_realized": conj_planar_realized,      # best-of: some frame reproduces every conjugated fold
            "conj_planar_worst_delta": conj_planar_worst_delta,  # worst |build-crystal| conjugated-fold delta (deg)
            "conj_planar_n_off": conj_planar_n_off,            # #conjugated bonds twisted vs the crystal (best frame)
            "conj_planar_worst": conj_planar_worst,            # WHICH bond (type/atoms/build°/crystal°) — diagnosis
            "conj_planar_n_axes": conj_planar_n_axes,          # #conjugated planar-preferring axes anchored
            # TIER-2 BEST-VALID-FRAME severities (the never-worse GATE anchor): the crystal-matching
            # (best_valid) frame's severity per axis, NOT the per-frame worst -> DIVERSITY-SAFE (a distorted
            # sibling never becomes best_valid).  None when best_valid is None / the axis env flag is OFF.
            # ww_bv_sev is read-only (HELD out of the gate in loop.py -- broken-COUNT, bands want calibration).
            **_bv,
            "manifold_gate": round(_mgate, 3),          # THE folded gate (L3 quality + L2 completeness/dup)
            "best_frame_gate": _best_frame_gate,         # L3: best frame's full-battery gate_score
            # frames on which the ~31-detector battery CRASHED and silently fell back to core realism.
            # >0 means this system's L3 score is not what it claims to be -- the gate must not trust it.
            "battery_failed_frames": _battery_fail[0],
            "n_broken_frames": _nbroken,
            # frames carrying >=1 HARD finding (core OR battery) regardless of severity magnitude -> the loop
            # gates on a NEW hard finding on an existing frame even when it stays below the broken/severe band.
            "n_hard_frames": int(sum(1 for h in _frame_hard if h)),
            # BATTERY RESOLUTION (2026-07-28) — READ-ONLY diagnosis, NOT a gate/floor:
            # WHICH battery detectors fired, so n_hard_frames stops being anonymous.  fv_types maps
            # finding-type -> how many frames carry it; fv_worst_type/_sev name the strongest one.
            "fv_types": (dict(sorted(_frame_types.items(), key=lambda kv: (-kv[1], kv[0])))
                         if _frame_types else None),
            "fv_n_types": (len(_frame_types) or None),
            # CENSUS PER FRAME (2026-09-10): the sorted hard types of EVERY frame, in
            # frame order (None = battery failed on that frame).  fv_types is this list folded into
            # a counter; the fold lost the single-cause test on frame level.  New measurement.
            "fv_frame_types": (list(_frame_type_list)
                               if any(t for t in _frame_type_list if t) else None),
            "fv_worst_type": _fv_worst[1],
            "fv_worst_sev": (round(_fv_worst[0], 3) if _fv_worst[1] is not None else None),
            # SOFT tier (2026-07-29): the `gated` adapters -- 16 of 49 -- produced findings on every
            # frame that never reached the row, so a detector could fire pool-wide and stay invisible.
            # Separate column on purpose: a soft finding is a lead, not a verdict, and folding it into
            # fv_types would have made the hard signal unreadable.
            "fv_soft_types": (dict(sorted(_frame_soft.items(), key=lambda kv: (-kv[1], kv[0])))
                              if _frame_soft else None),
            "fv_soft_n_types": (len(_frame_soft) or None),
            # WORST SEVERITY PER TYPE -- the magnitude fv_types lacks.  A count says a detector fired,
            # not how badly; without the magnitude an axis cannot be calibrated against a CCDC band or
            # used as an A/B metric.  One dict rather than a column per axis, so all 49 adapters become
            # measurable instead of only those somebody added a column for.
            "fv_sev_by_type": (dict(sorted(((k, round(v, 3)) for k, v in _frame_sev.items()),
                                           key=lambda kv: (-kv[1], kv[0])))
                               if _frame_sev else None),
            # FRAME CONSISTENCY (2026-07-29).  A manifold is supposed to be one COMPOUND in several
            # geometries.  find_frame_consistency.py existed and was wired nowhere; measured on 3000
            # census systems it reports atom_mismatch 0.100 % (~22 systems extrapolated) and
            # element_change 6.333 % (~1400) -- frames of one "manifold" that do not even share an
            # element composition, which cannot be isomers of the same compound.
            # DELIBERATELY NOT wired: the detector's third arm, bond_graph_drift, fires on 70.067 % of
            # systems, because in coordination chemistry a different M-L connectivity is exactly what
            # an isomer IS.  That arm flags the intended variation, so folding it in would have
            # flooded the eye with false positives.
            "frame_atoms_consistent": _fc_atoms,
            "frame_elements_consistent": _fc_elems,
            "frame_inconsistent_where": _fc_where,
            # ISOMER HONESTY -- how many DISTINCT coordination isomers a manifold really holds, and how
            # many of its frames are not an isomer at all.  Without this no completeness GAIN can be
            # judged, and the loop gate punishes them (see the block above).  Frames sharing an isomer
            # are conformers, NOT artifacts.
            # ---- THE MANIFOLD IN CELLS (26.08.) -- None as long as the switch is off.
            # `mf_cells_clean_n` is the number that counts; `mf_cells_n` stands beside it
            # so the difference is visible.  `mf_redundant_frames` is the REAL redundancy
            # (frames that merely repeat an occupied cell) and replaces the withdrawn
            # "90 % duplicates".  `mf_ccdc_cell_hit_clean` is "perfect" for this system:
            # the crystal cell lies on a CLEAN frame.
            "mf_cells_n": _mfz.get("cells_n"),
            "mf_cells_clean_n": _mfz.get("cells_clean_n"),
            "mf_redundant_frames": _mfz.get("redundant_frames"),
            "mf_frames_per_cell_max": _mfz.get("frames_per_cell_max"),
            "mf_ccdc_cell_hit": _mfz.get("ccdc_cell_hit"),
            "mf_ccdc_cell_hit_clean": _mfz.get("ccdc_cell_hit_clean"),
            # ⚠️ A "false" has THREE causes.  This row says which -- otherwise there is a
            #    zero one can interpret at will.
            "mf_ccdc_cell_miss": _mfz.get("ccdc_cell_miss"),
            "isomer_distinct_n": _iso_distinct,
            "isomer_artifact_n": _iso_artifact,
            "isomer_artifact_where": _iso_where,
            # THE ASSIGNMENT PER FRAME (30.08.2026).  `iso_frame_group[i]` is the isomer
            # number of frame i, `None` if the frame contributes no isomer (decoordination).
            # `iso_group_sizes[g]` is the number of frames of this isomer -- i.e. its
            # CONFORMERS.  A 1 means: the isomer hangs on a single frame and falls with it.
            # ⚠️ `iso_fp_failed` > 0 ⇒ do NOT read the sizes as a conformer count (every
            #    non-fingerprintable frame became a group of its own).
            "iso_frame_group": _iso_frame_group,
            "iso_group_sizes": _iso_group_sizes,
            "iso_fp_failed": _iso_fp_failed,
            "n_decoord_frames": _decoord,
            "decoord_frac": (round(_decoord / len(frames), 3) if frames else None),
            "modal_metal_CN": _modal_cn,
            "broken_frac": (round(_nbroken_distinct / len(_reals_distinct), 3) if _reals_distinct else None),  # distinct (padding-immune)
            "broken_frac_raw": (round(_nbroken / len(reals), 3) if reals else None),
            "manifold_clean": (_nbroken_distinct == 0),
            "frame0_rmsd": round(f0, 3), "frame0_realism": round(reals[0], 2),
            "best_valid_rmsd": (round(bv, 3) if bv is not None else None),   # the HONEST best (topo+real)
            "bv_key": (str(_fkeys[best_valid]) if (best_valid is not None and best_valid < len(_fkeys)) else None),   # identity of the best_valid frame (content key) -- a tie at equal RMSD picks a different frame, and the loop must see that
            "bv_own_polyhedron": _bv_own_poly,   # best_valid from the crystal-polyhedron set (True) or the fallback (False); None when REF_OWN is off
            "rmsd_best_raw": round(rmsds[rb], 3),           # RMSD-only min (contrast: imprecise)
            "topo_correct_frame": best_valid is not None,   # does ANY frame match the crystal topology?
            "bond_dev": (round(bond_dev, 3) if bond_dev is not None else None),   # mean |Δbond| vs ideal (A)
            "angle_dev": (round(ang_dev, 1) if ang_dev is not None else None),    # mean |Δangle| vs ideal (deg)
            "poly_build": poly_build, "poly_ccdc": poly_ccdc, "poly_match": poly_match,  # polyhedron quality
            "poly_cshm_vs_ccdc": poly_cshm_vs_ccdc,      # CCDC-ANCHORED FLOOR: build donor-cloud CShM to the CRYSTAL polyhedron (0=ideal; must not rise)
            "poly_cshm_ccdc_self": poly_cshm_ccdc_self,  # baseline: the crystal's OWN CShM to that polyhedron (build >> self = distorted build)
            "coord_cn_build": coord_cn_build, "coord_cn_ccdc": coord_cn_ccdc, "coord_cn_match": coord_cn_match,  # CN-gate

            "n_isomers_built": n_iso, "n_isomers_theory": n_theory,   # PRIMARY = coverage (grounded, <= theory)
            "dedup_method": dedup_method,                   # HOW n_isomers_built was counted: coverage_fingerprint
                                                            # | completeness | none.  NEVER silently a weak measure.
            "n_isomers_built_molbar": n_iso_molbar,         # MolBar-distinct cross-check (NOT authoritative; may
                                                            # exceed theory = its conformer-noise regime for M-L)
            "isomer_count_uncertain": isomer_count_uncertain,  # cross-check couldn't confirm -> soft count, SEE it
            # The build WITHOUT the expectation filter -- so that "lost" becomes
            # distinguishable from "sorted differently" without anyone opening the archives.
            # If `n_isomers_built` falls while `n_isomers_realized_distinct` RISES,
            # nothing has vanished: the expected set has moved.
            # FRAME IDENTITY (see the block at the de-duplication): the content key per
            # frame, so the gate can distinguish "was something DESTROYED?" from "was
            # something APPENDED?" without reading archives.  `frame_keys` is the sorted
            # list, `frame_keys_digest` its short digest for fast equality,
            # `frame_key_round` the rounding both rest on -- without it the list is not
            # interpretable.
            "frame_keys": _fk_list,
            "frame_keys_digest": _fk_digest,
            "frame_key_round": 0.1,
            "n_isomers_realized_distinct": n_iso_distinct,   # all built fingerprints
            "n_isomers_extra": n_iso_extra,                  # built, but OUTSIDE the expected set
            "n_isomers_theory_raw": n_theory_raw,            # expected BEFORE the cap
            "ccdc_isomer_realized": ccdc_iso_realized,       # HARD FLOOR: is the crystal's isomer built?
                                                            # False = REAL defect | None = crystal fp not computable
                                                            # (2026-08-01: 12 of 35 ffree 'false' were merely
                                                            # unknown -- never sum False and None together)
            "ccdc_isomer_fp": ccdc_iso_fp,                   # the crystal's coordination isomer (for debugging the floor)
            "ccdc_isomer_in_expected": ccdc_iso_in_exp,      # is the crystal's isomer even in the theory set?
            # WHICH frames chose the coordination number?  `valid` = only topologically
            # valid ones (switch on and there were some), `fallback_all` = the switch was
            # on but NO valid frame -> fallback to all.  `null` = switch off.
            # `cn_all_frames` names for comparison the choice over ALL frames,
            # `cn_n_voters` the number of voters.
            "cn_vote_source": cn_vote_source,
            "cn_all_frames": cn_all_frames,
            "cn_n_voters": cn_n_voters,
            "ccdc_pucker_realized": ccdc_pucker_realized,    # CONFORMER AXIS: is the crystal's ring-pucker (ligand+metallacycle) realised? None=no flexible ring
            "ccdc_pucker_missing": _pk_missing,              # which crystal pucker basins the manifold LACKS (debug)
            # Was the pucker axis restricted to CLEAN frames?  Without this row
            # `_pk_gefiltert` would be a counter without an effect line -- the same
            # construction that has already been exposed twice today (a rollback gate, a
            # measurement tool).  And it answers the question a number does not show by
            # itself: is a `ccdc_pucker_realized=false` a MISSING conformer or only a
            # conformer that lies exclusively on a broken frame?
            "ccdc_pucker_valid_only": _pk_gefiltert,
            "n_pucker_frames_used": len(_pk_src) if isinstance(_pk_src, list) else None,
            "n_crystal_flexible_rings": _n_cryst_flex_rings, # how many flexible rings the crystal shows (pucker DOF)
            # The same question for the BACKBONE axis, and for the same reason: a
            # `ccdc_backbone_frac` computed on broken frames lets `ccdc_backbone_lost`
            # fire although a usable rotamer was never there.  That hits two of the seven
            # mechanisms that fail on exactly ONE term.
            "ccdc_backbone_valid_only": _bb_gefiltert,
            "n_backbone_frames_used": len(_bb_src) if isinstance(_bb_src, list) else None,
            "ccdc_backbone_realized": ccdc_backbone_realized,# CONFORMER AXIS: is the crystal's ACYCLIC backbone rotamer set realised? None=no rotatable backbone
            "ccdc_backbone_frac": _bb_frac,                  # graded: fraction of crystal backbone rotamer bins realised
            "ccdc_backbone_missing": _bb_missing,            # which crystal backbone rotamers the manifold LACKS (debug)
            "n_crystal_backbone_bonds": _n_bb_bonds,         # how many rotatable backbone bonds the crystal shows
            "poly_angle_dev_mean": poly_angle_dev_mean,     # POLY QUALITY: mean per-donor deviation from ideal (deg), 0=ideal
            "poly_angle_dev_max": poly_angle_dev_max,        # POLY QUALITY: worst per-donor deviation (deg) -- catches deformed isomers
            "n_isomers_missing": n_missing_iso,             # L2: coordination isomers the manifold LACKS
            # HAPTO/BRIDGING completeness (MANIFOLD): BUILT counts gate (loss-only), deficit=report, ccdc=hard anchor
            "n_hapto_modes_theory": n_hapto_modes_theory, "n_hapto_modes_built": n_hapto_modes_built,
            "hapto_deficit": hapto_deficit, "ccdc_hapto_modes_realized": ccdc_hapto_modes_realized,
            # ADDITIVE (17.08.2026): the two REFERENCE QUANTITIES of the weakest axis of the
            # board (ccdc_hapto_modes_realized 10/35 = 28.6 %).  The detector computed them
            # in its sub-dicts, the eye never reached in.  All existing fields stay
            # unchanged -- these come BESIDE them.
            "n_hapto_rings": n_hapto_rings,
            "n_bridge_capable_donors": n_bridge_capable_donors,
            "n_bridging_iso_theory": n_bridging_iso_theory, "n_bridging_iso_built": n_bridging_iso_built,
            "bridging_deficit": bridging_deficit, "ccdc_bridge_config_realized": ccdc_bridge_config_realized,
            # LINKAGE-ISOMER completeness (ambidentate donor-atom choice) + ATROPISOMER axial SIGN: BUILT
            # counts gate loss-only, deficit=report, ccdc=hard anchor (dormant until env-on both sides).
            "n_linkage_modes_theory": n_linkage_modes_theory, "n_linkage_modes_built": n_linkage_modes_built,
            "linkage_deficit": linkage_deficit, "ccdc_linkage_realized": ccdc_linkage_realized,
            "ccdc_atropisomer_realized": ccdc_atropisomer_realized,
            # ADDITIVE (17.08.2026): the detector already computed these three, the eye threw
            # them away with a single-key .get().  `..._realized` stays UNCHANGED -- these
            # fields come BESIDE it.  `..._frac` is the graded version, without which partial
            # progress on an all-or-nothing axis stays invisible.
            "n_crystal_atrop_axes": n_crystal_atrop_axes,
            "atropisomer_sign_missing": atropisomer_sign_missing,
            "ccdc_atropisomer_frac": ccdc_atropisomer_frac,
            # WHICH of the two causes: "no_axis_match" = the build takes a DIFFERENT bond for
            # the stereogenic axis (then it is not a sign problem), "wrong_sign" = signature
            # hit, handedness wrong.  Otherwise indistinguishable from the outside.
            "atropisomer_missing_mode": atropisomer_missing_mode,
            "atropisomer_missing_where": atropisomer_missing_where,
            # The last open question of the axis, made positively measurable: is the BOND
            # right and only the environment not, or does the build carry a different axis?
            "atrop_sig_crystal": atrop_sig_crystal,
            "atrop_sig_built": atrop_sig_built,
            "n_built_atrop_sigs": n_built_atrop_sigs,
            # CAUSAL axis-dependency into the gate: the worst frame's count of INDEPENDENT root defects
            # (causal_triage collapses each root+cascade to one) -> the loop reacts to a NEW root, not a symptom.
            "n_root_defects": max([r for r in _frame_roots if r is not None], default=None),
            # ===== EYE BUNDLE 6 (23.08.2026): THE BEST FRAME, BESIDE THE WORST =========
            # `n_root_defects` is a MAXIMUM over the frames.  An additive mechanism appends
            # frames; if one of them carries more root defects than the worst so far, the
            # maximum rises WITHOUT any existing frame having been touched -- and the gate term
            # `root_defects_increased` reads that as a regression.  Measured on a 10000-system
            # atropisomer run: all four reported systems are BYTE-IDENTICAL without the appended frames.
            # The minimum over THE SAME list is the diversity-safe counterpart: appending can
            # only lower or hold it, a real degradation raises it because it hits EVERY frame.
            # Purely additive -- no existing value changes, only one key is added.
            # (The same construction as `pyramid_over_max` beside `pyramid_over_worst`.)
            "n_root_defects_best": min([r for r in _frame_roots if r is not None], default=None),
            # WHAT the roots were, not only how many.  Frame count per type and per causal layer,
            # only over HARD root regions -- so they are compatible with n_root_defects and can
            # be summed over the pool without inventing a second denominator.
            "root_types": (dict(sorted(_root_types.items(), key=lambda kv: (-kv[1], kv[0])))
                           if _root_types else None),
            "root_layers": (dict(sorted(_root_layers.items(), key=lambda kv: (-kv[1], kv[0])))
                            if _root_layers else None),
            "isomer_coverage_pct": iso_cov,                 # L2: n_realized_in_expected / n_expected
            "n_duplicate_frames": n_dup_iso,                # L2: redundant frames (same coord isomer)
            "ALARM_no_valid": best_valid is None,           # construction gap: no topo-correct realistic frame
            "ALARM_incomplete": (n_missing_iso is not None and n_missing_iso > 0),  # L2: isomers missing
            "champion": champ.get(rc),
            "beats_champion": (champ.get(rc) is not None and bv is not None and bv <= champ[rc] + 1e-6),
        }
        # ENV REALISM columns — ADDITIVE ONLY, and only when DELFIN_EYE_ENV_REALISM=1: with the flag
        # unset `_env_cols` is None and `row` gets NO new key, so the verdict is byte-identical.
        if _env_cols:
            row.update({("env_" + k if not k.startswith(("env_", "sigband_")) else k): v
                        for k, v in _env_cols.items()})
        # DELFIN_EYE_SPEC_FROM_GRAPH: where the expectation came from.  Same additive
        # rule as above -- with the switch off the coverage record carries no `spec_source`,
        # `row` gets no new key, the rows stay byte-identical.
        if spec_source is not None:
            row.update({"spec_source": spec_source,                  # smiles_graph / frame_vote
                        "geom_source": geom_source,                  # crystal / frame_vote / None
                        "n_frames_donor_mismatch": n_frames_donor_mismatch,   # frames bound through the wrong atom
                        "n_spec_orders": n_spec_orders,                       # atom orders mapped (SPEC_PER_ORDER)
                        "n_spec_orders_failed": n_spec_orders_failed,
                        "n_frames_other_polyhedron": n_frames_other_polyhedron,   # frames of another polyhedron
                        "spec_fallback_reason": spec_fallback_reason})
        # 30.09.2026 (DELFIN_EYE_THEORY_CHELATE_CHIRAL): the isomer count of the system's OWN
        # polyhedron beside the all-polyhedra sum the gate reads (n_isomers_theory).  Additive, and
        # only with the switch on -- off, the record carries no such key and the row is unchanged.
        if iso_theory_chel is not None:
            row.update({"isomer_primary_polyhedron": iso_theory_chel.get("primary_polyhedron"),
                        "n_isomers_theory_primary": iso_theory_chel.get("n_expected_primary"),
                        "n_isomers_built_primary": iso_theory_chel.get("n_realized_primary"),
                        "isomers_per_polyhedron": iso_theory_chel.get("per_polyhedron")})
        # 30.09.2026 (DELFIN_EYE_GATE_OWN_POLYHEDRON, user decision): n_isomers_theory / _built / _missing,
        # isomer_coverage_pct, ALARM_incomplete and manifold_gate above are the OWN polyhedron's (the
        # crystal's, else the build's frame vote -- defined in find_isomer_coverage.analyse_complex).
        # The all-polyhedra sums and every side polyhedron are reported here and judged nowhere.
        # Additive; off, the record carries no isomer_gate_scope and the row is unchanged.
        if iso_gate_own is not None:
            row.update({"isomer_gate_scope": iso_gate_own["isomer_gate_scope"],
                        "isomer_gate_polyhedron": iso_gate_own["isomer_gate_polyhedron"],
                        "isomer_gate_polyhedron_source": iso_gate_own["isomer_gate_polyhedron_source"],
                        "n_isomers_theory_all_polyhedra": iso_gate_own["n_expected_all_polyhedra"],
                        "n_isomers_built_all_polyhedra": iso_gate_own["n_realized_all_polyhedra"],
                        "n_isomers_missing_all_polyhedra": iso_gate_own["n_missing_all_polyhedra"],
                        "isomer_coverage_pct_all_polyhedra": iso_gate_own["coverage_pct_all_polyhedra"],
                        "isomers_per_polyhedron": iso_gate_own["per_polyhedron"]})
        # 09.10.2026 (DELFIN_EYE_CRYSTAL_ISO_OWN_POLYHEDRON): ccdc_isomer_realized above counts only
        # frames whose own polyhedron is the crystal's; the force-mapped reading it replaced and the number
        # of own-polyhedron frames carrying the crystal isomer travel beside it.  Additive, only with the switch.
        if iso_cc_own is not None:
            row.update({"ccdc_isomer_realized_forcemap": iso_cc_own[0],
                        "ccdc_isomer_n_frames_own": iso_cc_own[1]})
        _MG.assert_verdict_complete(row)   # HARD: every verdict spans coverage + group-theoretic + quality
        rows.append(row)
    return rows


def ancestry(refcode, ccdc=None, max_frames=40):
    """ALL-ARCHIVES TRUTH SCAN (user 2026-07-04: 'not only the latest iteration — there were
    others that were better; keep ALL archives in view, the truth is in ALL of them, not in one').

    For one reference id, scan EVERY historical build archive under WEDDELL_POOLS_DIR
    (_config.pools_dir(); one sub-folder per archive) that built it and report, over the WHOLE
    manifold of each, whether the CRYSTAL TOPOLOGY is built (MolBar barcode == crystal), the
    best-VALID RMSD, and n_frames.  Ranked so the archives that ACTUALLY build the crystal
    isomer surface FIRST — the construction DOF to port lives in THOSE builds, learned across all
    of them, not one favourite archive.  Reuses the license-gated crystal scorer + MolBar + the
    hardened whole-manifold selector (manifold_gate.best_valid_over_manifold).
    Returns {"status": "no-pools-dir", ...} when no archive root is configured."""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "scorers"))
    import numpy as np
    import glob
    from collections import Counter
    from delfin.weddell.detectors import csd_rmsd_best_isomer as R
    from delfin.weddell.detectors import whole_system_anomaly as W
    POOLS = _config.pools_dir()
    if not POOLS:
        return {"status": "no-pools-dir", "refcode": refcode,
                "reason": "set WEDDELL_POOLS_DIR to the root folder of the historical build archives"}
    ccf = ccdc or _ccdc_path(refcode)
    if not ccf or not os.path.exists(ccf):
        return {"error": f"no reference crystal for {refcode}"}
    csd_atoms = R.parse_xyz_single(__import__("pathlib").Path(ccf))
    try:
        from delfin.weddell.detectors import molbar_helper as MB
    except Exception:
        MB = None
    # one representative file per archive that built this reference id
    seen = {}
    for pf in sorted(glob.glob(os.path.join(POOLS, f"*/*{refcode}*"))):
        if not pf.endswith(".xyz"):
            continue
        pool = pf[len(POOLS) + 1:].split("/")[0]
        seen.setdefault(pool, pf)
    rows = []
    for pool, pf in seen.items():
        try:
            frames = list(R.parse_xyz_multiframe(pf))
            if not frames:
                continue
            f0_heavy = R.heavy_only(frames[0][1])
            csd_heavy = R.heavy_only(R.extract_metal_fragment(csd_atoms, Counter(s for s, _ in f0_heavy)))
            if not csd_heavy:
                continue
            ccdc_bc = (MB.barcode(np.array([p for _, p in csd_heavy]), [s for s, _ in csd_heavy])
                       if MB else None)
            fr = frames[:max_frames]
            rmsds, reals = [], []
            for _l, at in fr:
                fh = R.heavy_only(at)
                res = R.hungarian_kabsch_iter(csd_heavy, fh)
                rmsds.append(res["rmsd"] if res else 1e9)
                reals.append(W.whole_system_realism([s for s, _ in at],
                                                    np.array([p for _, p in at]))["realism_score"])
            _cryst_cns = _metal_cns([s for s, _ in csd_heavy], [p for _, p in csd_heavy])
            _st = {"checked": 0}
            def _topo_ok(k):
                fhk = R.heavy_only(fr[k][1])
                if not _cns_ok(_cryst_cns, [s for s, _ in fhk], [p for _, p in fhk]):
                    return False                      # coordination-number gate (see _metal_cns/_cns_ok)
                if MB is None or ccdc_bc is None:
                    return True
                if _st["checked"] >= 12:
                    return False
                fh = R.heavy_only(fr[k][1])
                bc = MB.barcode(np.array([p for _, p in fh]), [s for s, _ in fh])
                _st["checked"] += 1
                return bc is not None and bc == ccdc_bc
            bv = _MG.best_valid_over_manifold(rmsds, reals, _topo_ok, realism_cut=3.0)
            rows.append({"pool": pool, "n_frames": len(frames),
                         "topo_correct": bv is not None,
                         "best_valid_rmsd": (round(rmsds[bv], 3) if bv is not None else None),
                         "rmsd_min_raw": round(min(rmsds), 3)})
        except Exception as e:
            rows.append({"pool": pool, "status": f"err:{type(e).__name__}"})
    rows.sort(key=lambda r: (not r.get("topo_correct"),
                             r.get("best_valid_rmsd") if r.get("best_valid_rmsd") is not None else 9e9))
    return rows


def _smiles_map():
    """The whole configured SMILES pool (_config.smiles_pool()) as {id: SMILES}; {} when no pool
    is configured.  Lines are `<id>|<SMILES>`, `<id>;<SMILES>` or tab-separated."""
    smi = {}
    p = _config.smiles_pool()
    if not p or not os.path.isfile(p):
        return smi
    for l in open(p, encoding="utf-8", errors="replace"):
        l = l.rstrip()
        if not l or l.startswith("#"):
            continue
        for sep in ("|", ";", "\t"):
            if sep in l:
                r, s = l.split(sep, 1); smi.setdefault(r.strip(), s.strip())
                break
    return smi


def scoreboard(pkg_dir):
    """Per-class defect rate over a build package (consistent classification).

    Needs the external build harness (WEDDELL_BUILD_SCRIPT) for `_classify_smiles`; without it
    returns {"status": "unavailable", ...}.  SMILES come from the configured pool file.

    It used to glob only ``*_OFF.xyz`` -- the naming of an OLD eye package.  The loop writes flat
    ``<RC>.xyz`` archives, so the glob matched NOTHING, the body never ran, and it returned ``{}``
    with exit 0 -- a diagnostic that looks like a measurement and is not.  Now it accepts BOTH
    layouts and refuses loudly on an empty match; a system whose SMILES is unknown or whose measure()
    throws is COUNTED (as skipped/errored), never silently dropped."""
    B = _build_harness()
    if B is None:
        return dict(_BUILD_UNAVAILABLE)
    from collections import defaultdict
    smi = _smiles_map()
    # accept both the eye-package layout (<RC>_OFF.xyz / _ON.xyz) and the loop's flat <RC>.xyz
    files = sorted(glob.glob(f"{pkg_dir}/*_OFF.xyz")) or sorted(glob.glob(f"{pkg_dir}/*_ON.xyz"))
    _flat = False
    if not files:
        files = [f for f in sorted(glob.glob(f"{pkg_dir}/*.xyz")) if not f.endswith("_CCDC.xyz")]
        _flat = True
    if not files:
        raise SystemExit(f"scoreboard: no .xyz files under {pkg_dir} -- nothing to score "
                         f"(an empty scoreboard is not a clean one)")
    bycls = defaultdict(lambda: {"n": 0, "defective": 0, "no_smiles": 0, "errored": 0, "examples": []})
    for off in files:
        rid = os.path.basename(off)
        for suf in ("_OFF.xyz", "_ON.xyz", ".xyz"):
            if rid.endswith(suf): rid = rid[:-len(suf)]; break
        cls = B._classify_smiles(smi[rid]) if rid in smi else "UNKNOWN_no_smiles"
        if rid not in smi:
            bycls[cls]["no_smiles"] += 1; bycls[cls]["n"] += 1; continue
        try:
            rec = measure(off)
        except Exception as _e:
            bycls[cls]["errored"] += 1; bycls[cls]["n"] += 1
            if len(bycls[cls]["examples"]) < 4:
                bycls[cls]["examples"].append(f"{rid}:ERR:{type(_e).__name__}")
            continue
        bycls[cls]["n"] += 1
        if rec["n_hard_anomalies"] > 0:
            bycls[cls]["defective"] += 1
            if len(bycls[cls]["examples"]) < 4:
                bycls[cls]["examples"].append(f"{rid}({rec['eye_score']}):{rec['worst_anomaly']}")
    rows = {c: {"defect_rate": round(d["defective"] / max(d["n"], 1), 3), **d} for c, d in bycls.items()}
    return rows


def space(pool_dir, n=None, frame_cap=15):
    """LEVEL 1 — THE SPACE MAP (user 2026-07-07: "look at one pool to see where the biggest
    weak spots in the whole space are").  Aggregates the per-system 3-level verdict over a
    whole pool of builds ({id}.xyz) BY CLASS, so the weakest regions of chemical space
    surface first.  Per system it folds:
      LEVEL 2 (manifold): isomer_coverage_pct + n_missing (find_isomer_coverage) — completeness.
      LEVEL 3 (frames):   broken_frac + best gate_score (full battery over up to frame_cap frames).
    Per CLASS it reports n, mean coverage, mean broken_frac, #incomplete (isomers missing),
    #under-coordinated builds, mean best-gate, and the worst example systems — ranked by a WEAKNESS
    score = mean_broken_frac + (1 - mean_coverage) so 'badly built' AND 'incomplete' both count.
    Needs the external build harness (WEDDELL_BUILD_SCRIPT) for the class tag; without it returns
    {"status": "unavailable", ...}.  SMILES come from the configured pool file."""
    import glob as _glob
    B = _build_harness()
    if B is None:
        return dict(_BUILD_UNAVAILABLE)
    import numpy as np
    from delfin.weddell.detectors import full_verdict as FV
    from delfin.weddell.detectors import whole_system_anomaly as W
    from delfin.weddell.detectors import find_isomer_coverage as ISO
    from collections import defaultdict
    from pathlib import Path
    smi = _smiles_map()
    files = sorted(_glob.glob(os.path.join(pool_dir, "*.xyz")))
    files = [f for f in files if not f.endswith(("_CCDC.xyz",))]
    if n:
        files = files[:int(n)]
    def _frames(path):
        L = open(path).read().splitlines(); i = 0; out = []
        while i < len(L):
            try: k = int(L[i].split()[0])
            except Exception: break
            s = [x.split()[0] for x in L[i + 2:i + 2 + k]]
            P = np.array([[float(v) for v in x.split()[1:4]] for x in L[i + 2:i + 2 + k]])
            out.append((s, P)); i += 2 + k
        return out
    def _gate(s, P, sm):
        core = float(W.whole_system_realism(s, P)["realism_score"])
        try:
            r = FV.run_full(s, P, sm)
            return core + sum(float(x.get("severity", 0.0)) for x in r.get("findings", [])
                              if x.get("hard") and not str(x.get("type", "")).startswith("core"))
        except Exception:
            return core
    bycls = defaultdict(lambda: {"n": 0, "cov": [], "broken": [], "bestgate": [],
                                 "incomplete": 0, "under_coord": 0, "hapto": 0, "worst": []})
    for f in files:
        rid = os.path.basename(f)[:-4]
        sm = smi.get(rid)
        if not sm:
            continue
        cls = B._classify_smiles(sm)
        d = bycls[cls]; d["n"] += 1
        # LEVEL 2
        try:
            ic = ISO.analyse_complex(Path(f), sm); st = ic.get("status")
            if st == "ok":
                if ic.get("coverage_pct") is not None:
                    d["cov"].append(ic["coverage_pct"])
                if ic.get("n_missing"):
                    d["incomplete"] += 1
            elif st == "under_coordinated":
                d["under_coord"] += 1
            elif st == "hapto_skip":
                d["hapto"] += 1
        except Exception:
            pass
        # LEVEL 3
        try:
            fr = _frames(f)[:int(frame_cap)]
            gates = [_gate(s, P, sm) for s, P in fr]
            if gates:
                bf = sum(1 for g in gates if (g >= 3.0 if _MG.broken_cut_inclusive() else g > 3.0)) / len(gates)
                d["broken"].append(bf); d["bestgate"].append(min(gates))
                if bf > 0.5 and len(d["worst"]) < 5:
                    d["worst"].append(f"{rid}(broken {bf:.0%})")
        except Exception:
            pass
    rows = []
    for cls, d in bycls.items():
        mcov = round(sum(d["cov"]) / len(d["cov"]), 1) if d["cov"] else None
        mbrk = round(sum(d["broken"]) / len(d["broken"]), 3) if d["broken"] else None
        weakness = (mbrk or 0.0) + (1.0 - (mcov or 100.0) / 100.0)
        rows.append({
            "class": cls, "n": d["n"],
            "mean_isomer_coverage_pct": mcov,
            "n_incomplete": d["incomplete"], "incomplete_frac": round(d["incomplete"] / max(d["n"], 1), 3),
            "mean_broken_frac": mbrk,
            "mean_best_gate": round(sum(d["bestgate"]) / len(d["bestgate"]), 2) if d["bestgate"] else None,
            "n_under_coordinated": d["under_coord"], "n_hapto_skip": d["hapto"],
            "weakness_score": round(weakness, 3),
            "worst_examples": d["worst"],
        })
    rows.sort(key=lambda r: -r["weakness_score"])   # weakest region of the space first
    return rows


def build_parser():
    """The command-line parser (prog `delfin weddell`): one subparser per command, with the
    positional arguments and options the commands accept.  The command is optional; without
    one, main() prints the module docstring."""
    import argparse
    p = argparse.ArgumentParser(prog="delfin weddell",
                                description="Weddell: the crystal-anchored judge of built structures.")
    sub = p.add_subparsers(dest="command")
    _ref = dict(nargs="?", default=None,
                help="reference id (resolved through the configured SMILES pool / crystal folder) or a SMILES")
    _cry = dict(nargs="?", default=None, help="reference crystal xyz (overrides the configured folder)")
    s = sub.add_parser("measure", help="one record (JSON) for a built structure")
    s.add_argument("xyz"); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("full", help="the whole detector battery fused with isomer completeness")
    s.add_argument("xyz"); s.add_argument("ref", **_ref); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("manifold", help="the 3-level omni-verdict (space / manifold / frames)")
    s.add_argument("xyz"); s.add_argument("ref", **_ref); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("space", help="per-class weakness map over a pool of builds")
    s.add_argument("pool_dir"); s.add_argument("--n", type=int, default=None, help="only the first N systems")
    s = sub.add_parser("diagnose", help="build OFF/ON/CCDC + measure + classify (needs WEDDELL_BUILD_SCRIPT)")
    s.add_argument("ref"); s.add_argument("--flags", default="", help="comma-separated construction flags for the ON build")
    s.add_argument("--out", default=None, help="output folder (default: a fresh temporary folder)")
    s = sub.add_parser("coverage", help="group-theoretic isomer-completeness axis alone")
    s.add_argument("xyz"); s.add_argument("ref", **_ref); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("check", help="SMILES-vs-built local-geometry check")
    s.add_argument("xyz"); s.add_argument("ref", help="reference id or SMILES")
    s = sub.add_parser("inspect", help="human-readable localized anomaly report")
    s.add_argument("xyz"); s.add_argument("ref", **_ref); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("ww", help="non-covalent-interaction verdict (JSON)")
    s.add_argument("xyz"); s.add_argument("ref", **_ref)
    s = sub.add_parser("validate", help="crystal-anchored verdict rows over a package of manifolds")
    s.add_argument("pkg_dir"); s.add_argument("tag", nargs="?", default="ON", help="file tag of the manifolds (<ID>_<TAG>.xyz)")
    s.add_argument("--json", dest="json_out", default=None, metavar="FILE", help="also dump the rows as JSON to FILE")
    s = sub.add_parser("ancestry", help="all-archives truth scan for one reference id (needs WEDDELL_POOLS_DIR)")
    s.add_argument("ref"); s.add_argument("ccdc", **_cry)
    s = sub.add_parser("scoreboard", help="per-class defect rate over a build package (needs WEDDELL_BUILD_SCRIPT)")
    s.add_argument("pkg_dir")
    return p


def main(argv=None):
    """Entry point of `delfin weddell`, `delfin-weddell` and `python -m delfin.weddell`.  Parses `argv`
    (sys.argv[1:] when None), runs the command and returns 0; argparse exits with 2 on bad input."""
    parser = build_parser()
    args = parser.parse_args(argv)
    cmd = args.command
    if not cmd:
        print(__doc__); return 0
    if cmd == "measure":
        print(json.dumps(measure(args.xyz, args.ccdc), indent=2))
    elif cmd == "full":
        print(json.dumps(full(args.xyz, args.ref, args.ccdc), indent=2))
    elif cmd == "manifold":                          # the 3-level omni-verdict (Space/Manifold/Frames)
        print(json.dumps(manifold(args.xyz, args.ref, args.ccdc), indent=2))
    elif cmd == "space":                             # LEVEL 1: the pool weakness map (by class)
        print(json.dumps(space(args.pool_dir, n=args.n), indent=2))
    elif cmd == "diagnose":
        print(json.dumps(diagnose(args.ref, args.flags, args.out), indent=2))
    elif cmd == "coverage":
        print(json.dumps(coverage(args.xyz, args.ref, args.ccdc), indent=2))
    elif cmd == "check":
        print(json.dumps(check_geometry(args.xyz, args.ref), indent=2))
    elif cmd == "inspect":
        print(inspect(args.xyz, args.ref, args.ccdc))
    elif cmd == "ww":                                # WW / NON-COVALENT verdict dump (evidence)
        print(json.dumps(ww(args.xyz, args.ref), indent=2, default=str))
    elif cmd == "validate":
        rows = validate(args.pkg_dir, args.tag)
        if args.json_out:                        # output-only: dump the rows for sharded aggregation
            json.dump(rows, open(args.json_out, "w"))
        scored = [r for r in rows if "n_frames" in r]
        no_valid = [r for r in scored if r.get("ALARM_no_valid")]
        beat = [r for r in scored if r.get("beats_champion")]
        have_champ = [r for r in scored if r.get("champion") is not None]
        print("refcode\tnfr\ttopo\tpolyhedron(build→ccdc)\tbondΔ\tangΔ\tbest_rmsd\tchamp\tbeats")
        for r in sorted(scored, key=lambda x: (x.get("best_valid_rmsd") is None, x.get("best_valid_rmsd") or 0)):
            poly = (f"{'✓' if r.get('poly_match') else '✗'} {r.get('poly_build')}→{r.get('poly_ccdc')}"
                    if r.get('poly_build') else "-")
            print(f"{r['refcode']}\t{r['n_frames']}\t{'yes' if r['topo_correct_frame'] else '⚠️NO'}\t"
                  f"{poly}\t{r.get('bond_dev')}\t{r.get('angle_dev')}\t{r['best_valid_rmsd']}\t"
                  f"{r['champion']}\t{r['beats_champion']}")
        for r in rows:
            if "status" in r:
                print(f"{r['refcode']}\t{r['status']}")
        iso_gap = [r for r in scored if r.get("n_isomers_theory") and r.get("n_isomers_built") is not None
                   and r["n_isomers_built"] < r["n_isomers_theory"]]
        _fmm = [r for r in rows if r.get("status") == "formula_mismatch"]
        print(f"\nMULTI-METRIC vs CCDC (RMSD + MolBar-topology + Polya-isomers + bond/angle + realism):")
        if _fmm:
            print(f"  NOT-COMPARABLE (formula mismatch)        : {len(_fmm)} excluded "
                  f"(build heavy-formula != crystal — only like-for-like compared)")
        print(f"  topology-correct realistic frame EXISTS : {len(scored)-len(no_valid)}/{len(scored)} "
              f"(⚠️ {len(no_valid)} have NONE = construction gap; of the COMPARABLE {len(scored)})")
        print(f"  isomer-completeness gap (built < theory) : {len(iso_gap)}/{len(scored)}")
        _clean = [r for r in scored if r.get("manifold_clean")]
        _tot_broken = sum(r.get("n_broken_frames", 0) for r in scored)
        print(f"  manifolds with ZERO broken frames        : {len(_clean)}/{len(scored)} "
              f"(∑ {_tot_broken} broken frames = 'every structure perfect' target → 0)")
        print(f"  VALID best beats champion                : {len(beat)}/{len(have_champ)}")
        # THE FOLDED MANIFOLD GATE (user 2026-07-07: L3 frame quality + L2 completeness in ONE
        # per-system number; the loop parses this as its primary never-worse scalar).  Lower=better.
        _mg = [r.get("manifold_gate") for r in scored if r.get("manifold_gate") is not None]
        _mg_mean = round(sum(_mg) / len(_mg), 3) if _mg else None
        _mg_incompl = sum(1 for r in scored if r.get("ALARM_incomplete"))
        print(f"  MANIFOLD GATE (L3 quality + L2 completeness) : mean {_mg_mean} over {len(_mg)} "
              f"(sum {round(sum(_mg), 1) if _mg else 0}; {_mg_incompl} incomplete) -- lower=better, the folded never-worse number")
    elif cmd == "ancestry":
        rc = args.ref
        rows = ancestry(rc, args.ccdc)
        if isinstance(rows, dict):
            print(json.dumps(rows)); return 0
        ok = [r for r in rows if r.get("topo_correct")]
        print(f"# {rc}: ALL-ARCHIVES truth scan — {len(ok)}/{len(rows)} archives build the CRYSTAL TOPOLOGY")
        print("pool\tnfr\ttopo\tbest_valid_rmsd\trmsd_min_raw")
        for r in rows:
            if "status" in r:
                print(f"{r['pool']}\t{r['status']}"); continue
            print(f"{r['pool']}\t{r['n_frames']}\t{'✓' if r['topo_correct'] else '·'}\t"
                  f"{r['best_valid_rmsd']}\t{r['rmsd_min_raw']}")
    elif cmd == "scoreboard":
        rows = scoreboard(args.pkg_dir)
        if rows.get("status") == "unavailable":
            print(json.dumps(rows)); return 0
        print("class\tdefect_rate\tn\tdefective")
        for c in sorted(rows):
            r = rows[c]
            print(f"{c}\t{r['defect_rate']}\t{r['n']}\t{r['defective']}")
            for e in r["examples"][:2]:
                print(f"    {e}")
        print("\n" + json.dumps(rows))
    else:
        print(f"unknown subcommand: {cmd}\n{__doc__}")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
