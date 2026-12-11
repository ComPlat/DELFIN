#!/usr/bin/env python3
"""find_conformer_completeness.py — CONFORMER-COMPLETENESS eye axis (Axis 5 of the
eye-omniscience roadmap).  READ-ONLY eye instrument (like the M-L, arrangement,
H-realism, torsion axes): it SEES manifold conformer completeness, it does NOT gate.

THE HONEST FRAME (settled with the user — read before touching this file):
  DELFIN is DETERMINISTIC construction, NOT global geometry optimisation, and there
  is NO QM.  So this module NEVER claims a "global energy minimum".  The manifold-
  completeness question per isomer is: are the TWO ANCHOR conformers realised?

  * ANCHOR A = the CCDC CRYSTAL conformer (packing-pinned; we have it directly).
      Does SOME built frame realise the crystal's specific ring pucker (Cremer-Pople
      basin) AND acyclic backbone rotamer?  Best-of across the manifold -> a loss-
      only, DIVERSITY-SAFE completeness signal (exactly like ccdc_pucker_realized).
      A crystal (pinned) conformer realised in only a FEW frames is a SOFT under-
      representation signal (one reference crystal: its N-H...O=C H-bond conformer in
      39-52/61 frames) -- informational, never a floor.

  * ANCHOR B = the THEORY / STATISTICS-expected LOW-ENERGY conformer (NOT a QM min).
      Derived WITHOUT QM from:
        (1) THEORY RULES.  The one universally-decidable, CCDC-calibrated case is:
            a fully-saturated, UNCONSTRAINED (not fused/spiro/bridged/metal-chelating)
            6-ring -> the CHAIR is the low-energy anchor; a boat/twist-boat is a
            genuine high-energy build defect (one reference crystal: 4 saturated
            6-rings built boat/twist-boat, the chair ABSENT -> the manifold lacks the
            low-energy conformer).  The threshold is metric_ring_conformation's CHAIR/BOAT band,
            calibrated 0/30k-clean-silent (a real crystal never populates a FREE
            cyclohexane boat -> the clean-crystal frequency IS the empirical energy
            landscape here, i.e. statistics source (2) already backs the theory rule).
        (2) CCDC STATISTICS as the empirical energy landscape.  Where the rule is not
            obvious (5-rings pseudorotate, chelate/constrained rings legitimately
            boat/twist, backbone rotamers), the CRYSTAL's OWN realised basin is the
            empirical low-energy anchor -> that is ANCHOR A.  A full 307k motif-
            frequency table is the documented extension point (see GATE-READINESS).
        (3) UFF only as a CRUDE relative ranking of what EXISTS -- NEVER as the sole
            minimum detector (it cannot reveal a MISSING low-energy form).  Not needed
            here: chair < boat IS the energy ordering, deterministic and QM-free.
      ANCHOR B uniquely needs NO crystal -> it is the ONLY low-energy-completeness
      signal for the whole-space endgame (the ~185k-system SMILES pool has no CCDC).  When a
      crystal IS present, Anchor B is made XRD-silent-by-construction: if the crystal
      itself shows a 6-ring boat, that boat is packing-real and does NOT demand a
      chair (the crystal excuses that many build boats).

  * OVER-BUILD = spurious HIGH-energy conformers with no chemical relevance (a free-6
      boat where a chair exists / is expected).  A torn/broken-topology frame is NEVER
      counted as a conformer -- broken frames are excluded up front (eye.py passes the
      authoritative per-frame gate mask; the CLI uses a conservative hard-clash mask).

  RANK BY ENERGY, NEVER RMSD.  Keep ALL chemically-relevant conformers (this axis
  measures completeness/over-build; it never prunes).  BIDIRECTIONAL + biggest-gap-
  first: missing-lowE vs missing-crystal vs over-built are distinct, ranked directions.

Reuses (no re-implementation of calibrated geometry):
  * metric_ring_conformation.ring_conformations  -> per-ring chair/boat TYPE + the
    saturated/unconstrained gate + the high_energy flag (Anchor B theory rule).
  * find_conformer_coverage._ring_basins_of_frame / _backbone_bins_of_frame / _bonds /
    _ring_bond_set -> the blessed, calibrated crystal-basin + backbone-rotamer
    fingerprints (Anchor A), folded here into ONE manifold pass for efficiency.
"""
from __future__ import annotations

import os
import sys
from collections import Counter
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_DET = os.path.dirname(os.path.abspath(__file__))

from delfin.weddell import _config
from delfin.weddell.detectors import metric_ring_conformation as mrc  # ring_conformations (chair/boat TYPE + saturated/constrained)
from delfin.weddell.detectors import find_conformer_coverage as fcc  # _ring_basins_of_frame / _backbone_bins_of_frame / _bonds / _ring_bond_set

# heavy-heavy distance (A) below which a frame is exploded/overlapping -> not a valid
# conformer.  ONLY the CLI/inspect fallback; eye.py passes the authoritative gate mask.
_HARD_CLASH = 0.75
_BOAT_TYPES = ("boat", "twist-boat")


# --------------------------------------------------------------------------- #
def _syms_P(atoms: Sequence[tuple]):
    syms = [a[0] for a in atoms]
    P = np.array([(a[1], a[2], a[3]) for a in atoms], dtype=float)
    return syms, P


def _cheap_broken(atoms: Sequence[tuple]) -> bool:
    """Conservative STANDALONE broken-frame test: a hard heavy-atom clash (< _HARD_CLASH
    A) marks an exploded/overlapping/torn frame.  eye.py passes the AUTHORITATIVE per-
    frame gate mask (full-battery gate_score >= 3.0); this is only the CLI/inspect
    fallback so a torn frame is never mistaken for a valid conformer.  (A frame torn
    ONLY at a ring simply fails ring perception there and drops out per-ring anyway.)"""
    heavy = [a for a in atoms if a[0] != "H"]
    if len(heavy) < 2:
        return False
    P = np.array([(a[1], a[2], a[3]) for a in heavy], dtype=float)
    for i in range(len(P) - 1):
        d = np.linalg.norm(P[i + 1:] - P[i], axis=1)
        if d.size and float(d.min()) < _HARD_CLASH:
            return True
    return False


def _crystal_fps(crystal_atoms: Optional[Sequence[tuple]]):
    """(pucker Counter, backbone Counter, n_free6_boat) for the crystal, or (None,None,0).
    All three are HEAVY-ATOM / geometry only -> independent of the CCDC's unreliable XRD
    H positions.  n_free6_boat = # non-metallacycle 6-ring boat/twist basins the crystal
    itself shows (these EXCUSE that many build boats from the Anchor-B chair demand)."""
    if not crystal_atoms:
        return None, None, 0
    cx = np.array([(a[1], a[2], a[3]) for a in crystal_atoms], dtype=float)
    try:
        cpk = fcc._ring_basins_of_frame(crystal_atoms, cx)
    except Exception:
        cpk = Counter()
    try:
        nbc = fcc._bonds(crystal_atoms)
        cbb = fcc._backbone_bins_of_frame(crystal_atoms, nbc, fcc._ring_bond_set(nbc))
    except Exception:
        cbb = Counter()
    n_free6_boat = sum(c for (sz, mc, b), c in cpk.items()
                       if sz == 6 and not mc and ("boat" in b))
    return cpk, cbb, int(n_free6_boat)


# --------------------------------------------------------------------------- #
def manifold_conformer_completeness(
        crystal_atoms: Optional[Sequence[tuple]],
        build_frames_atoms: List[Sequence[tuple]],
        broken_mask: Optional[List[bool]] = None) -> dict:
    """MANIFOLD conformer completeness (READ-ONLY).  See the module docstring for the
    honest frame (NO global-minimum claim; Anchor A = crystal, Anchor B = theory/stats
    low-energy anchor).

    crystal_atoms      : list of (sym, x, y, z) heavy crystal atoms (eye.py's csd_heavy),
                         or None (whole-space / no CCDC -> Anchor B + over-build only).
    build_frames_atoms : list of frames; each a list of (sym, x, y, z) WITH H (H is
                         needed for the saturated-ring test; ignored for pucker basins).
    broken_mask        : list[bool], True = broken frame (skip -- not a valid conformer).
                         eye.py passes [gate_score >= 3.0 ...]; None -> hard-clash fallback.

    Returns the column dict (see the READ-ONLY columns wired in eye.py).  Bidirectional
    (missing-lowE / missing-crystal / over-built), biggest-gap-first."""
    n_frames_in = len(build_frames_atoms)
    if broken_mask is None:
        broken_mask = [_cheap_broken(f) for f in build_frames_atoms]
    valid = [f for f, b in zip(build_frames_atoms, broken_mask) if not b]
    n_broken = n_frames_in - len(valid)
    nvalid = len(valid)

    out = {
        "conf_applicable": False,
        "conf_n_valid_frames": nvalid,
        "conf_n_broken_excluded": n_broken,
        "conf_n_free6_motifs": 0,
        # Anchor A (crystal) — best-of, diversity-safe
        "conf_crystal_realized": None,
        "conf_crystal_missing": [],
        "conf_crystal_underrep": None,
        "conf_crystal_backbone_frac": None,
        "conf_crystal_backbone_missing": [],
        # Anchor B (theory/stats low-energy)
        "conf_lowE_realized": None,
        "conf_lowE_missing": [],
        # over-build (spurious high-energy conformers)
        "conf_overbuilt": 0,
        "conf_overbuilt_example": None,
        # summary / direction
        "conf_worst_missing": None,
        "conf_direction": None,
    }
    if nvalid == 0:
        out["note"] = "no valid frame (all broken)"
        return out

    cryst_pk, cryst_bb, n_crystal_free6_boat = _crystal_fps(crystal_atoms)
    have_crystal = cryst_pk is not None

    # ---- ONE pass over VALID frames: Anchor-A union + under-rep counts + Anchor-B free-6 ----
    pk_max: Dict[tuple, int] = {}      # crystal-basin union: max count any single frame realises
    bb_max: Dict[tuple, int] = {}
    pk_cnt: Dict[tuple, int] = {}      # under-rep: # valid frames realising a crystal basin (full mult.)
    bb_cnt: Dict[tuple, int] = {}
    free6_id_types: Dict[frozenset, set] = {}   # free-6-ring identity (atom-idx set) -> {pucker_type,...}
    boat_pf: List[int] = []            # per valid frame: # free-6 boats
    chair_pf: List[int] = []           # per valid frame: # free-6 chairs
    n6_pf: List[int] = []              # per valid frame: # free-6 rings
    ref_syms = None
    consistent = True                  # do all frames share atom order (identity tracking valid)?

    for atoms in valid:
        syms, P = _syms_P(atoms)
        # Anchor A: pucker + backbone fingerprints (heavy-only inside; H ignored)
        try:
            fpk = fcc._ring_basins_of_frame(atoms, P)
        except Exception:
            fpk = Counter()
        for k, c in fpk.items():
            if c > pk_max.get(k, 0):
                pk_max[k] = c
        try:
            nbb = fcc._bonds(atoms)
            fbb = fcc._backbone_bins_of_frame(atoms, nbb, fcc._ring_bond_set(nbb))
        except Exception:
            fbb = Counter()
        for k, c in fbb.items():
            if c > bb_max.get(k, 0):
                bb_max[k] = c
        if have_crystal:
            for k, cc in cryst_pk.items():
                if fpk.get(k, 0) >= cc:
                    pk_cnt[k] = pk_cnt.get(k, 0) + 1
            for k, cc in cryst_bb.items():
                if fbb.get(k, 0) >= cc:
                    bb_cnt[k] = bb_cnt.get(k, 0) + 1
        # Anchor B: theory chair rule on saturated UNCONSTRAINED 6-rings (needs H for sp3)
        if ref_syms is None:
            ref_syms = syms
        elif syms != ref_syms:
            consistent = False
        nb = nc = n6 = 0
        try:
            recs = mrc.ring_conformations(syms, P)
        except Exception:
            recs = []
        for r in recs:
            if r["N"] == 6 and r["saturated"] and not r["constrained"]:
                n6 += 1
                free6_id_types.setdefault(frozenset(r["ring"]), set()).add(r["pucker_type"])
                if r["pucker_type"] == "chair":
                    nc += 1
                if r["high_energy"]:
                    nb += 1
        boat_pf.append(nb)
        chair_pf.append(nc)
        n6_pf.append(n6)

    # ---- Anchor A verdicts ----
    # RING PUCKER is the robust, calibrated conformer BASIN (ligand rings AND metallacycles,
    # coarse chair/boat-twistboat/planar) -> the binary conf_crystal_realized rides on it.
    # ACYCLIC BACKBONE rotamers are fine-grained per-bond anti/gauche/cis bins (and include
    # coordination-set metal/donor torsions that are NOT free conformer DOF), so a BINARY
    # "every crystal rotamer realised" is over-strict -> backbone is reported GRADED + soft
    # (conf_crystal_backbone_frac), exactly like eye.py's existing ccdc_backbone_frac, and
    # is NOT folded into the binary realized verdict (keeps the false-fire low).
    pk_missing: List[str] = []
    if have_crystal:
        for k, c in cryst_pk.items():
            deficit = c - pk_max.get(k, 0)
            if deficit > 0:
                sz, mc, b = k
                pk_missing += [f"{sz}{'M' if mc else ''}:{b}"] * deficit
    # ===== COUNT THE BUILT SIDE (2026-08-16) ========================================
    # `pk_max` carries the ring folds built over ALL frames -- complete, and until today
    # used only to form the difference, then thrown away.  The rows file therefore carried
    # exclusively the MISSING side (`conf_crystal_missing`).
    #
    # WHAT WAS IMPOSSIBLE WITH THAT.  One could not distinguish between
    #     "the ring was built in ONE fold, the other is missing"        (enumeration gap)
    # and "the ring is NEVER folded"                                    (geometry problem).
    # Exactly this distinction delivered the cause for the atropisomers on 2026-08-16:
    # there 41 % of the axes carry only ONE handedness -- a completeness gap, not a
    # geometry error.  For hapticity both sides exist (`n_hapto_modes_theory` and
    # `_built`), and only because of that it was measurable there that equally many, but
    # WRONG modes are built.  For the ring folds the built side was missing.
    #
    # 🔑 `conf_rings_single_fold`: for how many RING CLASSES does the WHOLE manifold show
    # only ONE basin type?
    #
    # ⚠⚠ CORRECTION 2026-08-17 -- THE FIRST VERSION OF THIS TEXT WAS MISLABELLED.
    # It spoke of "ring IDENTITIES".  That is NOT what it is.  `pk_max` carries a
    # MULTISET fingerprint `(ring size, is_metallacycle, basin)` -- no atom identity
    # (see `find_conformer_coverage._ring_basins_of_frame`).  Grouping here is by
    # `(size, metallacycle)`, i.e. by RING CLASS: three different five-membered
    # metallacycles of the same molecule fall into ONE pot.  The **1055 of 1766** measured
    # on 2026-08-16 therefore refer to ~1.8 CLASSES per system, not to individual rings.
    # A figure with a wrong label is more dangerous than none.
    #
    # ⚠ AND THE SECOND POINT, WHICH ONLY MAKES THE FINDING READABLE.  The builder emits
    # Cremer-Pople STATES (`pucker r0:1` … `r0:4` on one reference system, measured
    # 2026-08-17), the eye classifies into NAMED BASINS (chair/boat/twist/planar).  **Four
    # CP states can fall into ONE basin** -- then the builder reports four folds and the
    # eye sees one, and both are right.  The finding is therefore not "the builder does
    # not fold", but: **it folds, but not far enough to change the basin.**
    # That is sharper, not weaker -- and it fits the finding of 2026-08-02
    # ("655 of 1000 torsionally rigid -- ring pucker IS the conformer space"): if the fold
    # stays in the same basin, that space is effectively one-dimensional.
    #
    # Default OFF -> byte-identical (the fields do not even appear).
    conf_built_folds = conf_n_folds_built = None
    conf_rings_single_fold = conf_rings_multi_fold = None
    if os.environ.get("DELFIN_EYE_CONF_FOLDS", "0") == "1":
        _by_ring: Dict[tuple, set] = {}
        for k in pk_max:
            sz, mc, b = k
            _by_ring.setdefault((sz, mc), set()).add(b)
        conf_built_folds = sorted(
            f"{sz}{'M' if mc else ''}:{b}" for (sz, mc), bs in _by_ring.items() for b in bs)
        conf_n_folds_built = len(conf_built_folds)
        conf_rings_single_fold = sum(1 for bs in _by_ring.values() if len(bs) == 1)
        conf_rings_multi_fold = sum(1 for bs in _by_ring.values() if len(bs) > 1)

    bb_missing: List[str] = []
    if have_crystal:
        for k, c in cryst_bb.items():
            deficit = c - bb_max.get(k, 0)
            if deficit > 0:
                bb_missing += [f"{'-'.join(k[0])}:{k[1]}"] * deficit
    n_cryst_pk = int(sum(cryst_pk.values())) if have_crystal else 0
    n_cryst_bb = int(sum(cryst_bb.values())) if have_crystal else 0
    conf_crystal_realized = (len(pk_missing) == 0) if n_cryst_pk > 0 else None   # PUCKER anchor (binary)
    conf_crystal_missing = sorted(pk_missing)
    conf_crystal_backbone_frac = (round((n_cryst_bb - len(bb_missing)) / n_cryst_bb, 3)
                                  if n_cryst_bb > 0 else None)                    # backbone (graded, soft)
    conf_crystal_backbone_missing = sorted(bb_missing)

    # ===== THE MISSING AXIS (2026-08-16) ===========================================
    # `conf_crystal_realized` above is the PUCKER anchor and ONLY that.  The backbone
    # rotamers are computed here in full (`bb_missing`, `_frac`) and land on NO boolean
    # axis -- a system whose crystal backbone rotamer was never sampled therefore counts
    # as "crystal conformer realised".
    #
    # MEASURED on 2026-08-16 on one revalidation (965 systems): 306 systems carry
    # `conf_direction = backbone-incomplete`; of those **162 are counted as HITS** and
    # 144 are not judged at all -- not a single failure.  **The axis acquits exactly where
    # the molecule is most broken**, and the 71.9 % are biased upwards.
    #
    # ⚠ THE EXISTING AXIS IS NOT TOUCHED.  Silently shifting its meaning would be Goodhart
    # in its purest form: the same number would mean something else tomorrow and no
    # comparison with yesterday would be valid any more.  Instead the MISSING measurement
    # as its own axis -- the same procedure as for `donor_hyb_realized` on the same day.
    #
    # Default OFF -> byte-identical (the field does not even appear).
    conf_backbone_realized = None
    if os.environ.get("DELFIN_EYE_CONF_BACKBONE", "0") == "1":
        conf_backbone_realized = (len(bb_missing) == 0) if n_cryst_bb > 0 else None

    # under-representation (soft): worst fraction of valid frames realising a crystal
    # basin that IS realised somewhere (a pinned conformer present in few frames).
    conf_crystal_underrep = None
    if have_crystal:
        fracs = []
        for k in cryst_pk:
            if pk_cnt.get(k, 0) > 0:
                fracs.append(pk_cnt[k] / nvalid)
        for k in cryst_bb:
            if bb_cnt.get(k, 0) > 0:
                fracs.append(bb_cnt[k] / nvalid)
        if fracs:
            conf_crystal_underrep = round(min(fracs), 3)

    # ---- Anchor B verdict (theory/stats low-energy conformer) ----
    # SIMULTANEOUS best-of: does SOME valid frame realise the whole-molecule low-energy
    # conformer, i.e. ALL free (saturated, unconstrained) 6-rings as chairs AT ONCE?  A
    # forcefield-free constructor's natural default IS the all-chair frame, so its ABSENCE
    # is a real completeness gap (one reference system: every frame carries >=1 boat -> the all-chair
    # low-energy conformer is never built, even though individual rings reach chair in
    # different frames).  best-of (MAX over frames) -> DIVERSITY-SAFE: adding frames can
    # only raise the realised-chair count, never lower it; boats never reduce it; the only
    # way to regress True->False is to DROP the all-chair frame (which is exactly the loss
    # we want a gate to forbid).  Crystal-corrected: a 6-ring the crystal ITSELF shows as a
    # boat is packing-real and does NOT demand a chair (XRD-silent by construction).
    n_free6_motifs = len(free6_id_types)
    applicable_B = (max(n6_pf, default=0) > 0)
    n_missing_lowE = 0
    lowE_missing: List[str] = []
    if applicable_B:
        expected_chairs = max(0, max(n6_pf) - n_crystal_free6_boat)
        realized_chairs = max(chair_pf, default=0)      # best single frame (simultaneous)
        n_missing_lowE = max(0, expected_chairs - realized_chairs)
        if n_missing_lowE > 0:
            # HARD-absent rings (boat in EVERY frame -> never reach chair) are the worst;
            # surface them when atom order is consistent across frames (single-system manifold).
            hard = []
            if consistent:
                hard = [k for k, t in free6_id_types.items()
                        if (t & set(_BOAT_TYPES)) and "chair" not in t]
            if hard:
                for k in sorted(hard, key=lambda s: sorted(s))[:4]:
                    lowE_missing.append(
                        "6-ring{" + ",".join(str(i) for i in sorted(k)) + "}:chair-NEVER-built built="
                        + "/".join(sorted(free6_id_types[k])))
            lowE_missing.append(
                f"low-energy conformer absent: expected {expected_chairs} chair(s) "
                f"simultaneously, best frame realises {realized_chairs}")
    conf_lowE_realized = (n_missing_lowE == 0) if applicable_B else None

    # ---- over-build (spurious high-energy conformers) ----
    conf_overbuilt = int(sum(1 for nb in boat_pf if nb > n_crystal_free6_boat))
    conf_overbuilt_example = None
    if conf_overbuilt > 0:
        conf_overbuilt_example = (
            f"{conf_overbuilt}/{nvalid} valid frames carry a spurious free-6-ring "
            f"boat/twist (chair is the low-energy anchor)")

    # ---- worst / direction (biggest-gap-first, BIDIRECTIONAL) ----
    # Real completeness defects (missing-crystal pucker, missing-lowE) rank first; backbone-
    # incomplete and over-built are down-weighted (informational: penalising over-build would
    # reward frame-DROPPING, forbidden by "completeness is sacred, never drop frames").
    cands: List[Tuple[float, str, str]] = []
    if conf_crystal_missing:
        cands.append((10.0 + len(conf_crystal_missing), "missing-crystal",
                      "crystal ring-pucker not realised in any valid frame: "
                      + ", ".join(conf_crystal_missing[:4])))
    if n_missing_lowE > 0:
        cands.append((10.0 + n_missing_lowE, "missing-lowE",
                      "; ".join(lowE_missing) or f"low-energy chair absent x{n_missing_lowE}"))
    if conf_crystal_backbone_missing:
        cands.append((1.0 + 0.01 * len(conf_crystal_backbone_missing), "backbone-incomplete",
                      f"crystal backbone rotamer(s) not sampled (frac {conf_crystal_backbone_frac}): "
                      + ", ".join(conf_crystal_backbone_missing[:4])))
    if conf_overbuilt > 0:
        cands.append((0.1 + 0.001 * conf_overbuilt, "over-built", conf_overbuilt_example))
    if cands:
        cands.sort(key=lambda z: z[0], reverse=True)
        out["conf_worst_missing"] = cands[0][2]
        out["conf_direction"] = cands[0][1]

    out.update({
        "conf_applicable": bool(n_cryst_pk > 0 or n_cryst_bb > 0 or applicable_B),
        "conf_n_free6_motifs": n_free6_motifs,
        "conf_crystal_realized": conf_crystal_realized,
        "conf_crystal_missing": conf_crystal_missing,
        "conf_crystal_underrep": conf_crystal_underrep,
        "conf_crystal_backbone_frac": conf_crystal_backbone_frac,
        "conf_crystal_backbone_missing": conf_crystal_backbone_missing,
        "conf_backbone_realized": conf_backbone_realized,   # the missing axis, see above
        # THE BUILT SIDE -- without it "enumeration gap or geometry problem" is not
        # decidable.  See the block above.
        "conf_built_folds": conf_built_folds,
        "conf_n_folds_built": conf_n_folds_built,
        "conf_rings_single_fold": conf_rings_single_fold,   # 🔑 only ONE fold built
        "conf_rings_multi_fold": conf_rings_multi_fold,
        "conf_lowE_realized": conf_lowE_realized,
        "conf_lowE_missing": lowE_missing,
        "conf_overbuilt": conf_overbuilt,
        "conf_overbuilt_example": conf_overbuilt_example,
    })
    return out


# --------------------------------------------------------------------------- #
# Standalone CLI (satisfies the enforce_loop hook: a real detector CLI, no inline python)
# --------------------------------------------------------------------------- #
def _load_multiframe(path: str) -> List[List[tuple]]:
    """[(sym,x,y,z), ...] per frame.  Same bare parser as eye.py:_read_all_frames."""
    L = open(path).read().splitlines()
    i = 0
    frames: List[List[tuple]] = []
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        atoms = []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                atoms.append((t[0], float(t[1]), float(t[2]), float(t[3])))
        frames.append(atoms)
        i += 2 + n
    return frames


def _load_single(path: str) -> List[tuple]:
    fr = _load_multiframe(path)
    return fr[0] if fr else []


def _pick(*paths: str) -> Optional[str]:
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def main(argv: Optional[List[str]] = None) -> int:
    import json
    argv = argv if argv is not None else sys.argv[1:]
    if not argv:
        print("usage: find_conformer_completeness.py <build_dir> <RID>\n"
              "       find_conformer_completeness.py --self-test")
        return 2
    if argv[0] == "--self-test":
        return _self_test()
    if argv[0] == "--crystal-self":
        # XRD-SILENCE check: feed a CLEAN CCDC crystal as BOTH the crystal anchor AND the sole
        # build frame -> the axis MUST be silent (a crystal realises its own conformer by
        # construction; a clean saturated ring is a chair, never a boat).  target: 0/N fire.
        # The crystals come from the configured corpus (WEDDELL_CRYSTAL_DIR, see delfin.weddell._config).
        rids = argv[1:]
        n_fire = 0
        for rid in rids:
            cf = _config.crystal_file(rid)
            if not cf:
                print(f"{rid}: no reference crystal"); continue
            cryst = _load_single(cf)
            res = manifold_conformer_completeness(
                [(a[0], a[1], a[2], a[3]) for a in cryst], [cryst])
            fired = bool(res["conf_crystal_missing"] or res["conf_lowE_missing"]
                         or res["conf_overbuilt"] or res["conf_crystal_backbone_missing"])
            n_fire += int(fired)
            print(f"{rid}: A_pucker={res['conf_crystal_realized']} B_lowE={res['conf_lowE_realized']} "
                  f"overbuilt={res['conf_overbuilt']} backbone_missing={len(res['conf_crystal_backbone_missing'])} "
                  f"-> {'FIRE' if fired else 'silent'}")
        print(f"[crystal-self] {n_fire}/{len(rids)} fired (target 0)")
        return 0 if n_fire == 0 else 1
    if len(argv) < 2:
        print("usage: find_conformer_completeness.py <build_dir> <RID>")
        return 2
    build_dir, rid = argv[0], argv[1]
    onf = _pick(os.path.join(build_dir, f"{rid}_ON.xyz"),
                os.path.join(build_dir, f"{rid}.xyz"))
    if not onf:
        print(f"no build manifold for {rid} in {build_dir}")
        return 1
    frames = _load_multiframe(onf)
    ccf = _pick(os.path.join(build_dir, f"{rid}_CCDC.xyz"),
                _config.crystal_file(rid))
    crystal = None
    if ccf and frames:
        # match eye.py: isolate the metal-anchored crystal fragment with the build's heavy formula
        try:
            from delfin.weddell.detectors import csd_rmsd_best_isomer as R
            from pathlib import Path
            csd_atoms = R.parse_xyz_single(Path(ccf))
            f0_heavy = R.heavy_only([(a[0], np.array(a[1:4])) for a in frames[0]])
            frag = R.extract_metal_fragment(csd_atoms, Counter(s for s, _ in f0_heavy))
            csd_heavy = R.heavy_only(frag)
            crystal = [(s, p[0], p[1], p[2]) for s, p in csd_heavy]
        except Exception as e:
            print(f"# (crystal extraction failed: {type(e).__name__}: {e}; reference-free only)")
            crystal = None

    res = manifold_conformer_completeness(crystal, frames)
    print(f"# CONFORMER COMPLETENESS: {rid}  ({res['conf_n_valid_frames']} valid "
          f"of {len(frames)} frames, {res['conf_n_broken_excluded']} broken excluded; "
          f"crystal={'yes' if crystal else 'NO — Anchor B only'})")
    print(f"  Anchor A (crystal)  pucker_realized={res['conf_crystal_realized']}  "
          f"missing={res['conf_crystal_missing']}  underrep={res['conf_crystal_underrep']}")
    print(f"                      backbone_frac={res['conf_crystal_backbone_frac']}  "
          f"backbone_missing={res['conf_crystal_backbone_missing']}")
    print(f"  Anchor B (low-E)    realized={res['conf_lowE_realized']}  "
          f"free6_motifs={res['conf_n_free6_motifs']}  missing={res['conf_lowE_missing']}")
    print(f"  over-build          {res['conf_overbuilt']}  ({res['conf_overbuilt_example']})")
    print(f"  WORST [{res['conf_direction']}]: {res['conf_worst_missing']}")
    print(json.dumps(res, default=str))
    return 0


def _self_test() -> int:
    """Deterministic toy check: a manifold whose ONLY frame builds a saturated
    unconstrained 6-ring as a BOAT must fire Anchor B (chair-absent); an all-chair
    manifold must be silent.  No CCDC, no files -> pure Anchor-B + over-build path."""
    import math
    # ideal chair cyclohexane (D3d), r(C-C)=1.54; decorate each C with 2 H -> sp3
    chair = np.array([
        [1.261, 0.728, 0.229], [1.261, -0.728, -0.229], [0.0, -1.456, 0.229],
        [-1.261, -0.728, -0.229], [-1.261, 0.728, 0.229], [0.0, 1.456, -0.229]])
    # ideal boat: flip two para atoms to the SAME side of the mean plane
    boat = chair.copy()
    boat[0, 2] = 0.5
    boat[3, 2] = 0.5

    def _decorate(ringC):
        syms = ["C"] * 6
        P = [list(p) for p in ringC]
        for k, p in enumerate(ringC):
            rad = p / (np.linalg.norm(p) + 1e-9)
            P.append(list(p + 0.9 * rad + np.array([0, 0, 0.63])))
            P.append(list(p + 0.9 * rad - np.array([0, 0, 0.63])))
            syms += ["H", "H"]
        return [(syms[i], P[i][0], P[i][1], P[i][2]) for i in range(len(syms))]

    boat_frame = _decorate(boat)
    chair_frame = _decorate(chair)

    r_boat = manifold_conformer_completeness(None, [boat_frame])
    r_chair = manifold_conformer_completeness(None, [chair_frame])
    r_both = manifold_conformer_completeness(None, [boat_frame, chair_frame])
    ok = True
    print(f"[self-test] boat-only  : lowE_realized={r_boat['conf_lowE_realized']} "
          f"(expect False)  overbuilt={r_boat['conf_overbuilt']} (expect 1)  "
          f"dir={r_boat['conf_direction']}")
    ok &= (r_boat["conf_lowE_realized"] is False and r_boat["conf_overbuilt"] == 1)
    print(f"[self-test] chair-only : lowE_realized={r_chair['conf_lowE_realized']} "
          f"(expect True)   overbuilt={r_chair['conf_overbuilt']} (expect 0)")
    ok &= (r_chair["conf_lowE_realized"] is True and r_chair["conf_overbuilt"] == 0)
    print(f"[self-test] chair+boat : lowE_realized={r_both['conf_lowE_realized']} "
          f"(expect True — chair realised somewhere)  overbuilt={r_both['conf_overbuilt']} (expect 1)")
    ok &= (r_both["conf_lowE_realized"] is True and r_both["conf_overbuilt"] == 1)
    print("[self-test]", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
