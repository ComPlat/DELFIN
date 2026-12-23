"""Command-line interface for MANTA — the deterministic constructor of the
isomer–conformer ensemble of a metal complex.

    delfin-manta "SMILES" -o out/ [--rank] [--method gfn2|gfnff] ...

From a (metal) SMILES it constructs the isomer–conformer ensemble and writes
one XYZ per emitted frame plus a ``manifest.json``.

Energy ranking (GFN2/GFN-FF, requires ``xtb`` on PATH) is **OFF by default**, so
the output is byte-identical to the library default; pass ``--rank`` to enable it.
Charge is taken from the SMILES (e.g. ``[Co+3]``).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

# "All": a guard high above any real coordination-isomer set (octahedral MABCDEF
# = 30; with chelate conformers still only low hundreds). The enumeration itself
# is provably complete (Burnside-Pólya); generation terminates naturally once the
# finite isomer set is exhausted, so this only bounds pathological blow-ups. If it
# is ever actually hit we WARN — completeness is never silently violated.
_ALL_ISOMERS = 100_000

# Construction configs (env-flag sets). 'champion' = the DE-BLOATED best config; 'builder' = lean
# core + reach; 'default' = library/legacy. champion is the MANTA default.
#
# 2026-07-04 DE-BLOAT: the old ~29-flag champion stack (dense conformer generators + geometry
# correctors + chelate cap-raisers) was NET-NEGATIVE. Measured on ~450 region-balanced Batch.txt
# systems via the canonical whole-manifold eye: the full old stack scored 13.7% topology-correct,
# against 33.6% for zero-flags legacy and 28.6% for the de-bloated set that replaced it -- so the
# old stack was WORSE than no flags at all, in every donor class (P/S 4x, NO/O 3x, ...). Removing
# the 20 proven-negative flags is the 13.7 -> 28.6 step, i.e. the 2.1x below; never-worse in every
# class, while KEEPING the edge-class
# builders (hapto/carbonyl/NHC/metalloid/kappa4/arom) so under-sampled edge chemistry cannot
# regress, plus main's own never-worse CAGE_MD_GUARD + CN4_BOTH additions. Removed flags stay in
# git history + remain individually env-gated (DELFIN_FFFREE_<flag>). The measurement is commit
# f8141ce3 on a private CCDC-derived pool and cannot be reproduced from this repository; the
# percentages are recorded for the decision they justify, not as a published benchmark.
# Spot-verified: KITNEJ/QIDGEP/
# VULMOE (50-junk topo-wrong manifolds under the old stack) now build the crystal topology.
_CHAMPION_FLAGS = (
    "DET_CLASSIFY",       # DETERMINISM: classify conformers without sharing one RDKit mol across
                          # threads (its ring/property caches init lazily and are not thread-safe, so
                          # the SCORES raced -> another conformer won its fingerprint -> same label,
                          # different geometry; and the FILTERS raced -> a different frame COUNT).
                          # landed 2026-07-10, whole-pool byte-determinism, full-fidelity, all pillars:
                          #   main            108 systems, byte_identical 101, nondeterministic 7
                          #   main+DET_CLASSIFY                        108,                    0
                          # capability never-worse: valid 85->85, cap_LOST=0, build_lost=0, rt 0 lost
    "AROM_PLANARIZE", "ARYL_RING_SIZE", "DIATOMIC_ORIENT", "HAPTO_AXIS_ROT",
    "HAPTO_HALFSANDWICH_GATE", "METALLOID_DONOR", "NHC_CARBENE", "RIGID_HAPTO", "KAPPA4",
    "METALLOID_MD_LEN",   # correct M-metalloid bond length (no row-offset overshoot); landed 2026-07-09:
                          # heavy_donor cap-never-worse (+8 valid frames, 0 lost), byte-id off metalloids
    "JOINT_DECLASH", "DECLASH_METALLOID_LIGAND",  # general inter-ligand azimuthal declash (hard M-D
                          # invariant + rollback) + metalloid-ligand awareness; landed 2026-07-09:
                          # full:120 whole-space cap-never-worse, +3 valid frames, mean -0.3
    "SP3C_TET_SEAT",      # tetrahedral seating of PENDANT sp3-alkyl C donors (M-C-X ~114 deg, not 180);
                          # landed 2026-07-09: class:sigma_coord:100 cap-never-worse (n=94, 0 lost,
                          # mean -2.009) + full:120 whole-space (n=105, 0 lost, +1 perfect manifold).
                          # Scoped by element+graph only: not aromatic, not in-ring (sp2 carbene/aryl
                          # have no vacant tetrahedral slot; ring C orientation is fixed by the scaffold)
    "CAGE_MD_GUARD",   # main's user-approved net-positive cage/over-coord M-D guard (kept)
    "CN4_BOTH",        # main's native-additive CN4 dual-geometry completeness, never-worse (kept)
    "METALLOID_MD_CLAMP", # post-UFF re-snap of M-metalloid bonds (Sb/As/Bi/Te/Se/Ge/Sn/Pb) to ideal;
                          # OB-UFF has no params for these soft donors and collapses them (QIGFOF Ag-Sb
                          # 2.01 vs 2.65).  Completes METALLOID_MD_LEN (which sets the target; this holds
                          # it through UFF).  landed 2026-07-11 under the NOISE-BAND gate: champion+CLAMP
                          # vs champion never-worse BOTH directions, mean -0.204, 0 regressions, whole-
                          # pool byte-determinism 109/109 (TOCSAI needed per_timeout 1800, then identical)
    "STEREOCENTER_ENUM",  # #18: coordination-created STEREOCENTRE completeness -- additively builds every
                          # buildable +/- fold of a pnictogen (N/P/As/Sb/Bi) X-H or X-R stereocentre (the
                          # metal locks the pyramidal inversion), so the crystal's N-H fold is no longer
                          # missing.  Eye: ccdc_isomer_realized false->true (USEMOW [..N+N-N+N-], OFAJOV).
                          # landed 2026-07-14, complete eye+battery gate (NO mogul, per user), full:120
                          # never-worse: cap/build/poly/isomers/roundtrip/realism/battery/good_regr ALL 0,
                          # 0 ccdc-breaks, mean_delta ~0, whole-pool byte-determinism 108/108 (TOCSAI a
                          # no-op timeout).  Additive+deterministic; scoped to group-15 (O/C are NOT stable
                          # centres and broke the ccdc floor when included -> restricted).  Impl:
                          # delfin/manta/_stereocenter_enum.py; env DELFIN_(FFFREE_)STEREOCENTER_ENUM.
    "D8_SQ_ADD",          # #19: ADDITIVE d8 CN4 square-planar completeness.  A UFF-SP-4 octahedron... no:
                          # a UFF SQUARE frame is added as a PURELY ADDITIVE sibling (force_d8_sq) next to
                          # the normal build; the PRIMARY frame is untouched, so a bulky ligand keeps its
                          # valid tetrahedral primary (NO broken_regressed -- the earlier REPLACE-the-frame
                          # SP-4 cost HAKQES a frame) while a d8-no-valid system GAINS its valid SP-4 frame.
                          # landed 2026-07-14, full:120 never-worse: cap_LOST=0, good_regressions=0,
                          # broken_regressed=0, no ccdc_isomer_lost / poly_cshm_regressed, mean_delta -0.116
                          # (slightly BETTER); rescues the d8-no-valid tail (+2 on pool_d8novalid,
                          # ITANUN/XETKAI 0->topo).  Byte-deterministic (29/29).  Only blockers were the
                          # TOCSAI build-TIMEOUT (additive is a bit slower -> raise per-timeout) and an
                          # axis-record artefact.  Env DELFIN_FFFREE_D8_SQ_ADD; impl smiles_converter batch
                          # loop.  CN4 SQ has ONE polyhedron so no OC/TPR isomer ambiguity (unlike CN6).
    "CN6_OH_ADD",         # #20: ADDITIVE CN6 octahedron completeness -- adds the OC-6 octahedron isomer as a
                          # PURELY ADDITIVE sibling for CN6 systems missing it (AVEDOW iso_theory=2: coverage
                          # 50%->100%, builds the theory-expected 2nd isomer).  landed 2026-07-16, smart-1000
                          # (full:1000 --ab): 243 affected + 728 byte-identical, cap_LOST=0, cap_gained=4
                          # (ALUDAO/APIKER/QUHWAT/TADYIJ), good_regressions=0, poly_lost=0, ccdc_isomer_lost=0,
                          # mean_delta -0.402 (BETTER); never_worse_ok=False ONLY because REALISM+RT not
                          # measured (--no-mogul), topology_floor=True.  ENABLED BY two two-sided-verified
                          # eye/gate sharpenings the user's per-frame push surfaced (agent_workspace): (1) the
                          # polyhedron floor now reads the BEST (min CShM to crystal shape) over ANY realistic
                          # frame, not the single min-RMSD best_valid frame -- RMSD-selection had hijacked
                          # AVEDOW/MOYDOV onto the added-isomer sibling -> false poly_lost on a completeness
                          # WIN; firing-side kept (16 systems still poly_cshm>2, max 33).  (2) ccdc_isomer_lost
                          # valid-baseline-scoped like ccdc_pucker_lost (SUPTON: NO valid frame either way ->
                          # its 'realisation' was on a broken frame; firing-side kept -- FONKOL still fires).
                          # Env DELFIN_FFFREE_CN6_OH_ADD; impl smiles_converter energy-outlier-cut root (keep
                          # inf-energy topo-valid isomer primaries; VOYWUD 6->5->6).
    "AROM_SEAT",          # #21: construction-time FREE-aromatic bond-length seat toward the delocalised
                          # targets of delfin.fffree.aromatic_bond_targets (COD-derived since landing 8,
                          # see delfin/manta/PROVENANCE.md).  refine() aromatic-aware (coordinated ring SYSTEMS EXCLUDED ->
                          # coordination byte-identical, never-worse by construction) + UFF AddDistanceConstraint
                          # on the metal-free path + bond_decollapse target.  landed 2026-07-17 (night):
                          # class:sigma_coord:100 never-worse (n=3 affected, cap_LOST=0, mean -13.5) + full:120
                          # never-worse (n=3, within band).  Reach = FREE aromatics only; coordinated aromatics
                          # deferred to embed-time seating (AROM_EMBED_SEAT, separate).  Env DELFIN_FFFREE_AROM_SEAT.
    "ENUM_FEAS_PREFERRED", # #22: ISOMER-COMPLETENESS -- recover the LFSE-preferred coordination isomers the
                          # naive chelate-distance pre-filter over-prunes (bis-tridentate Ir all-cis; GOWFED:
                          # iso_miss 1->0, best_valid_rmsd 1.244->0.442 = a genuinely missing crystal-matching
                          # isomer).  BASE-PRESERVATION via TOPOLOGY, not RMSD (user 2026-07-22 "RMSD is the
                          # worst metric"; gate = topology): on a RIGID scaffold a reach-recovered
                          # arrangement relaxes (UFF) onto an isomer the base set ALREADY built -> its built
                          # coordination FINGERPRINT equals a base frame's -> redundant, and the downstream
                          # fingerprint dedup would then drop the GOOD base frame in its favour (AXOKED: +5
                          # reach-recoveries cost a good square-pyramidal base conformer).  Fix: keep a recovery
                          # IFF its built fingerprint is NEW (adds a missing isomer); drop if already realised by
                          # a base frame = the exact definition of "recovers a MISSING isomer".  Plus geometric
                          # guards (poly-vs-intended-geom, torn-ligand, donor-H-at-metal).  All topology/geometry,
                          # no RMSD, no energy, no fitted threshold; additive by construction (primary/champion
                          # frames never touched -> Goodhart-safe under any present/future eye).  landed 2026-07-22,
                          # full:1000 --ab (feas4): affected=27, byte-identical=929, good_regr=0, broken_regr=0,
                          # cap_LOST=0, cap_gained=1 (BAVJUF), AXOKED byte-IDENTICAL (fix fully resolves the only
                          # broken_regressed), GOWFED win kept, JAMHUB excluded (unverifiable baseline).  Only
                          # blocker was BUILD LOST on 3 heavy systems = LOAD-DEPENDENT timeouts (LOPTEQ was
                          # build_lost in a prior run, built in feas4; re-measure tmo3 at per_timeout 3600:
                          # COTQIL/UXOGAR02 byte-IDENTICAL, TOMGOT additive good 95->95 = all never-worse).  50K/
                          # ship gate must use per_timeout>=3600 for the heaviest systems.  Env
                          # DELFIN_FFFREE_ENUM_FEAS_PREFERRED; impl smiles_converter _generate_topological_isomers.
    "ISOLATED_SEAT",      # #23 ERDBEBEN (block #1): FF-free isolated-fragment re-seating.  The metal-context
                          # whole-complex ETKDG collapses rigid cages / polydentate ligands into a PLANAR local
                          # minimum (AQIBAE: cage RMSD 0.000, crushed bonds) though the SAME fragment embeds 3D
                          # 20/20 in ISOLATION -- a metal-context artefact, not a fragment wall; only a fresh
                          # isolated embed pops it (spring-relax cannot).  Re-embeds each collapsed fragment
                          # cleanly, GRAFT-preserving (RDKit coordMap pins the NON-collapsed atoms to their
                          # CCDC-anchored positions so only the collapse pops), Kabsch-aligns donors back, PER-
                          # FRAME rollback.  Never-worse BY CONSTRUCTION: the rollback rebuilds the eye's per-frame
                          # quality axes license-clean in DELFIN (no CCDC / no eye import) -- collapse must DROP and
                          # sp3-angle, sp2-planarity, bond-length, coordination-set, donor-position must not worsen,
                          # no M-D break, no worse clash -- else the ORIGINAL frame is kept.  Only rescues FULLY-
                          # collapsed systems (a system with any clean frame returns byte-identical).  landed
                          # 2026-07-26, full:5000 --ab (reseat_land5k6): affected=19 + byte-identical=4090,
                          # cap_LOST=0, cap_gained=6 (HEDWUJ/LATTUW/LIGJUH/NESHID/PUYXAJ/QASCIW), build_gained=4,
                          # good_regr=0, mean_delta -40.637 (much BETTER) -> never_worse_ok=True (topology_floor=
                          # True).  Only "loss" = BETXAB build-TIMEOUT (aggregate timeouts flat 892 vs 895 = load
                          # jitter, not a slowdown).  Env DELFIN_FFFREE_ISOLATED_SEAT; impl
                          # delfin/manta/_isolated_reseat.py, dispatched at smiles_converter.py final-pass.
    "RING_PUCKER",        # #24: ADDITIVE ring-conformer completeness.  For 655 of 1000 systems the ligands are
                          # torsionally RIGID, so the ring pucker IS their conformer space -- and it was never
                          # enumerated.  Adds the Cremer-Pople pucker siblings NEXT TO the seated frame; the
                          # primary is untouched, so a system that was already good keeps its good frame and one
                          # that was missing the crystal's pucker GAINS it.  landed 2026-08-03.
                          # REACH proven on the FULL pool (ffpuck1k, pool_full_1000): byte-partition affected=7
                          # + byte-identical=991 -- the flag touches exactly seven systems in the whole
                          # 1000-pool and NOTHING else, so the 991 are never-worse BY CONSTRUCTION.
                          # QUALITY on those same seven, eye-measured WITH the roundtrip axis and the CORRECTED
                          # manifold anchor (DELFIN_EYE_BV_MANIFOLD_MIN), THREE independent runs
                          # (ffpuck2rt/ffpuck3rt/ffpuck5rt) with identical numbers each time:
                          #   never_worse_ok=True, roundtrip_axis_measured=True, roundtrip_lost=0, rt_unscored=0,
                          #   topology_floor_ok=True, quality_agg_regressed=false
                          #   valid 4->5, cap_LOST=0, cap_gained=1, n_improved=6, n_worse=0, mean_delta -2.584
                          #   ALL THIRTY regression terms exactly 0 (capability/build/realism/roundtrip/poly/
                          #   ccdc_*/broken/hard_frames/sp2_donor_oop/pyramid_frame/root_defects/tier2/...).
                          # The earlier ffpuck1k FALSE came from ONE term -- tier2_regressed on YAGQIG via
                          # ml_len_bv_sev -- and that run PREDATES the manifold-anchor fix, so the axis was read
                          # on the min-RMSD frame; with the fix the same system reports tier2=0.
                          # puck1krt3 was NOT a verdict at all: 501 of 1000 systems lost to the per-system clock
                          # on an overbooked machine, build_lost_hard empty.
                          # Env DELFIN_FFFREE_RING_PUCKER; impl delfin/manta/converter_backend.py:427.

    "LP_SIBLING",         # #25: ADDITIVE lone-pair-oriented sibling.  A donor's in-plane lone pair must point AT
                          # the metal; the seating gets that right and the conformer/re-embed passes tilt it back.
                          # Adds the lone-pair-oriented pose as a SIBLING (-lp) next to the seated frame instead of
                          # REPLACING it -- the same lever failed as a seating (commit ee9a1cf3) because replacing
                          # the frame cost systems their good pose.  landed 2026-08-04, full:1000 (lpsib1k):
                          #   affected=8 + byte-identical=983, builds SYMMETRIC (off ok 991/timeout 9,
                          #   on ok 991/timeout 9 -> no build_lost, no build_gained, the compared set is clean)
                          #   never_worse_ok=True, roundtrip_axis_measured=True, roundtrip_lost=0, rt_unscored=0,
                          #   topology_floor_ok=True, quality_agg_regressed=false
                          #   valid 3->4, cap_LOST=0, cap_gained=1, n_improved=4, n_equal=3, n_worse=1,
                          #   mean_delta -2.09 (BETTER).  EVERY regression term exactly 0.
                          # Affected: AVUNUC02 BIGDAX JOCCUC MANPAS OVEXIZ REYFOS VURMIE WUDNEQ -- VURMIE is the
                          # system the user pointed at for sp2-built donors that must coordinate sp3.
                          # ⚠ PRE-REGISTERED PREDICTION NOT CONFIRMED: the affected set was expected to be
                          # ENRICHED in the 57 systems whose PRIMARY frame is hard on the donor-elevation axis
                          # (elev_hard_f0_57.tsv, base rate 5.7 %).  Measured: 1 of 8 = 12.5 %, i.e. MANPAS alone
                          # -- at n=8 that is ordinary chance (expected 0.46).  So this lever does NOT address
                          # the tilted-donor class; those 57 need their own lever (DELFIN_FFFREE_PI_RIGID_PLACE,
                          # measured separately).  Env DELFIN_FFFREE_LP_SIBLING; impl converter_backend.py.
    "SIGMA_ENSEMBLE",     # #26: ADDITIVE sigma-donor conformer ensemble -- by far the widest lever landed so far
                          # (152 of 1000 systems touched).  An ETKDG conformer pool is generated for the ligand
                          # and the resulting poses are APPENDED as siblings next to the seated frame.
                          # ⚠ IT WAS NOT ALWAYS ADDITIVE.  Until 2026-08-03 two short-circuit branches in
                          # converter_backend.py REPLACED the primary frame with an ensemble member for 49 of 187
                          # systems -- which is why every earlier ensemble A/B lost capability.  Both branches are
                          # deleted; conformers now flow through the normal path and are appended afterwards.
                          # Containment measured 187/187 (every off-arm frame still present in the on arm).
                          # landed 2026-08-04, full:1000 (sigmaens1k):
                          #   affected=152 + byte-identical=842; builds off ok 993/timeout 7, on ok 994/timeout 6
                          #   (build_gained 1, no build_lost -- the compared set is clean)
                          #   never_worse_ok=True, roundtrip_axis_measured=True, roundtrip_lost=0, rt_unscored=0,
                          #   topology_floor_ok=True, quality_agg_regressed=false
                          #   n=151, valid 119->127 (+8), cap_LOST=0, cap_gained=8, n_improved=82, n_equal=61,
                          #   n_worse=8, mean_delta -1.286 (BETTER).  EVERY regression term exactly 0.
                          #   capability gained: DUGWAG HEZPEJ HEZPIN JOCCUC URUTEH VAQPAE WIGFIB XUPGAR
                          # NOTE it makes manifolds BIGGER, not cleaner: the additive family (this, RING_PUCKER,
                          # LP_SIBLING) adds frames to manifolds in which 62.7 % of frames already carry a hard
                          # finding.  The floor at the emit point is the separate work that RAISES quality.
                          # Env DELFIN_FFFREE_SIGMA_ENSEMBLE; impl delfin/manta/converter_backend.py.
    "BETA_SIBLING", "BETA_SIBLING_STRICT",
                          # #27: ADDITIVE donor-plane (beta) sibling, with the sibling bar.  beta is the angle
                          # between M->D and the plane of the donor's own substituents; the crystals sit at
                          # 3.4 deg (monodentate) to 4.8 (tetradentate), our builds at 9.3 (bidentate) to 15.9
                          # (tetradentate).  The lever appends a beta-relaxed pose as a SIBLING instead of
                          # replacing the frame -- as a SELECTION (betasel/betaband) the same idea cost 4
                          # capabilities against 3 gained; appending costs none.
                          # _STRICT is the sibling BAR: a sibling is only emitted if it does not introduce a
                          # collapsed bond, does not worsen the worst relative covalent-bond deviation
                          # (_org_bond_worst, band 2 %), and does not worsen sp2 planarity (_sp2_planarity_worst,
                          # angle sum 360 = planar).  Built 2026-08-03 after the bar was three times measured
                          # against the WRONG quantity (contact bar: reach 0 because the primary IS the
                          # clash-minimal frame; _beta_score instead of the sp2 Walsh angle: blockers unchanged;
                          # a flat 0.82x collapse factor instead of a graded org_bond: AVUNUC02 STRETCHED a bond,
                          # it did not collapse one).
                          # landed 2026-08-04, full:1000 (betastr1k):
                          #   affected=16 + byte-identical=977; builds IDENTICAL in both arms (ok 993 / timeout 7)
                          #   never_worse_ok=True, roundtrip_axis_measured=True, roundtrip_lost=0, rt_unscored=0,
                          #   topology_floor_ok=True, quality_agg_regressed=false
                          #   n=16, valid 10->10, cap_LOST=0, cap_gained=0, n_improved=13, n_equal=2, n_worse=1,
                          #   mean_delta -2.312 (BETTER).  EVERY regression term exactly 0.
                          # NOTE this one is PURE QUALITY: it gains no capability and no valid system, it makes
                          # 13 of 16 touched manifolds better.  That is the rarer and more valuable shape --
                          # the other additive levers grow the manifold, this one improves it.
                          # Env DELFIN_FFFREE_BETA_SIBLING(+_STRICT); impl converter_backend.py / assemble_complex.py.
    "TPR6", "TPR6_EARLY_TM",
                          # #29: CN6 trigonal-prismatic COMPLETENESS, additive in the clean builder.
                          # decompose always sets CN6 to OC-6; the trigonal prism was missing from the
                          # FF-free Polya enumerator entirely.  results += _enumerate_geometry(...) --
                          # the primary frame stays untouched, a sibling is added.
                          #
                          # SCOPE, and why it does not come from the code comment: the lever fired on
                          # EVERY CN6 system.  Its rationale names "early-TM Mo/W", but the CRYSTALS
                          # say otherwise -- only a few CN6 crystals in the 1000-pool are
                          # trigonal-prismatic, and their metals are mixed (Zr, Co, Zn, Ti, Fe,
                          # Cu).  The prism is forced by the LIGAND (clathrochelates, dithiolenes),
                          # not by the metal.  TPR6_EARLY_TM nevertheless restricts to d0-d2 of
                          # groups 3-7: element-based, universal, no SMILES and no refcode -- and
                          # MEASURED better than without (without the restriction tier2 broke on 2
                          # systems and so did the historic floor; with it both are zero).
                          #
                          # landed 2026-08-08, pool_ffree_cn6 (69 systems = CN6 intersected with
                          # what FF-free actually builds), label tpr6final, --reuse-build:
                          #   n=17, valid 17->17, cap_LOST=0, cap_gained=0, build_lost=0
                          #   17 better / 0 equal / 0 WORSE, mean_delta -9.209
                          #   BLOCKER (0) -- all 38 veto terms zero, topology_floor=True
                          #   historic floor against HIST1K (state as of 01.07.): blocked_by = []
                          #
                          # ⚠ HONEST ABOUT THE GATE: landing_gate.ok was FALSE, blocked by exactly one
                          # term, absolute_not_improved.  It measures a FRACTION: 617 frames with 29
                          # hard ones become 804 with 82, because 187 frames are added -- 134 CLEAN
                          # and 53 defective.  Nothing that existed gets worse (the 38 zeros prove
                          # it), but the fraction rises.  Three attempts to filter the 53 have failed,
                          # as measured: TORN_GATE (wrong direction, 0/24 reach), SPURIOUS_BOND (also
                          # hit the primary frames, isomers_lost 4), TOPO_ENV (criterion fires on
                          # good frames, shown in isolation).
                          # The USER, after a full presentation of this trade-off, decided to land:
                          # 17 of 17 systems better and nothing destroyed outweighs an increased fraction.
                          # That is a DECISION, not a passed gate, and it stands here so that nobody
                          # later mistakes it for the latter.
                          # Env DELFIN_FFFREE_TPR6(+_EARLY_TM); impl converter_backend.py:2350ff.
    "BACKBONE_REEMBED", "INTERLIG_PAIR_GATE",
                          # #30: backbone re-embedding of ligands WITH the pairwise never-worse gate in
                          # front of it -- landed together, 2026-09-05, as the first landing written by
                          # loop.py --ab itself in 683 verdicts (register #338; verdict_pairgate6kv.json).
                          #   pool_6000, both historic floors: n_compared 5775, judged 1191,
                          #   valid 1096->1103, cap_LOST=0, cap_gained=7, n_good_regressions=0,
                          #   never_worse_ok=True (topology_floor=True), landing_gate.ok=True,
                          #   blocked_by=[] ; HIST1KV2 n=101 all values equal to the control arm,
                          #   HIST6K n=1191 all values 0.
                          # ⚠ THREE CAVEATS, stated here so nobody reads the landing as more than it is:
                          #   (1) improves_absolute=False, hard_frame_frac_delta=+0.0638.  It passed via
                          #       stock_proven_intact (dilution rule of 2026-08-11): no existing frame is
                          #       lost on any of the 1325 systems, but the APPENDED frames are broken in
                          #       35.3 % of cases against 17.1 % in the stock -- denser, not cleaner (#337).
                          #   (2) two excuses carry it: EKAKIK via _nd_base (nondeterministic, measured
                          #       twice) and 25 systems via the timeout excuse (machine load).
                          #   (3) the determinism file came from the first attempt of the same label.
                          # What the two flags do: BACKBONE_REEMBED alone (bbre6k) appends +4972 frames
                          # of which 38.2 % are broken and is blocked by WABMOD/ECOQIX/GABYIS, all three
                          # deterministic (DETBBRE3, 3/3 byte-identical, register #340) -- construction,
                          # not instrument.  INTERLIG_PAIR_GATE rejects 679 of those appended frames
                          # (38.2 % -> 35.3 %); it fires on ordinary C-C/C-N ligand-periphery contacts,
                          # three quarters without any metal involvement, so the rejections are correct
                          # (#339).  Isomer breadth: +2 isomers on 1191 systems -- density, not breadth.
                          # Env DELFIN_FFFREE_BACKBONE_REEMBED / DELFIN_FFFREE_INTERLIG_PAIR_GATE;
                          # impl delfin/manta/backbone_reembed.py, converter_backend.py (pair gate at
                          # the re-embed loop).
    "PUCKER_SYMM", "PUCKER_SYMM_ADD",
    # LANDING 4 (2026-09-19, AB:hplace6k4, register #466): H placement with three guards.
    # 6000-pool A/B on this 34-flag champion: never-worse, landing gate open, 449 affected
    # (7.5 %) + 5374 byte-identical, capability 0 lost / 1 gained, every loss term 0, hard
    # frames -3.0 points on the intersection; the nine blockers of hplace6k3b healed
    # (register #444/#451: the metal is a substituent -- a coordinated centre keeps its
    # lone pair, the only move there is the swap H <-> lone pair).  Reach probe 8/24.
    # Mechanism (delfin/manta/_h_placement.py): H_PLACEMENT = the three-stage H rotor;
    # H_CONTACT_GATE = whole-frame inter-ligand contact census before/after; H_PARENT_REGAIN
    # = the topology gate lets an H regain its own parent; H_EYE_GATE = the eye's own
    # severity profile (0.70 x vdW, lone-pair cones) may not get worse or the frame falls
    # back; H_SP3_ONLY = the rotor turns only tetrahedral / pyramidal centres.
    "H_PLACEMENT", "H_CONTACT_GATE", "H_PARENT_REGAIN", "H_EYE_GATE", "H_SP3_ONLY",
    # LANDING 7 (2026-10-14, AB:lonepair6k3, #525): the lone pairs of a coordinating sp3
    # group-16 donor (aqua, alcohol, hydroxo, thiol) sit on free tetrahedral corners and the
    # metal takes one of them, instead of the bisector in the substituent plane; the M-O(H)
    # length is the ionic one for the oxidation state read by cutting the M-D bonds of the
    # SMILES (Zn-OH2 1.88 -> 2.04 A, Cu 1.98 -> 2.09 A).  6000-pool A/B: 5850 byte-identical,
    # 63 affected, every never-worse term 0, absolute hard frames 485 -> 446 and no system with
    # more hard frames.  Impl delfin/manta/_lone_pair_space.py, _oxidation_state.py.
    "LONE_PAIR_SPACE", "LONE_PAIR_MD",
    # LANDING 8 (2026-10-19, AB:codwerte6k): no new switch -- the five aromatic bond targets
    # (delfin/fffree/aromatic_bond_targets.py) and the donor-plane tolerance _BETA_BAND
    # (4.8 -> 5.2 deg, assemble_donor_plane.py) are now COD (CC0) statistics.  6000-pool A/B:
    # 5866 byte-identical, 51 affected, every never-worse term 0, existing frames intact;
    # absolute hard frames 829 -> 832, all three in 11 added frames (8 of them clean).
                          # #31: ring-pucker symmetry reduction WITH the add guard in front of it --
                          # landed 2026-09-07, label symmfoldadd6k, pool_6000, both historic floors.
                          #   n_compared 5819, affected 123, judged intersection 107,
                          #   EVERY never-worse term 0: capability_lost, capability_gained,
                          #   isomers_lost, ccdc_isomer_lost, poly_lost, broken_regressed,
                          #   hard_frames_regressed, torn_ligand_regressed, n_good_regressions,
                          #   build_lost.  stock_proven_intact=True.
                          # ⚠ THIS LANDING IS A COVERAGE GAIN, NOT A QUALITY GAIN.  What carries it
                          # is `stock_proven_intact`.
                          # `improves_absolute` reads True, with hard_frame_frac_delta = -0.0013
                          # on the judged intersection (641 frames / 149 hard -> 649 / 150) -- but
                          # that margin is SMALLER THAN ONE FRAME: had a single one of the 649 been
                          # hard, the delta would read +0.0002 and the sign would flip. All five
                          # systems known to build non-deterministically (EKAKIK, FIHWOL, ILEDUB,
                          # NOJMEE, OLUFIK) sit inside that judged set, and any one of them can move
                          # a frame by itself.  The figure is therefore not evidence of a cleaner
                          # manifold, and is not read as one.  It is not what the
                          # landing rests on. The two earlier landings were denser but not cleaner
                          # (+0.0638 and +0.0512); this one is at worst neutral there, which is
                          # already a difference, but it is not proof of a cleaner manifold.
                          # WHY THE SECOND FLAG IS NOT OPTIONAL.  PUCKER_SYMM alone (symmfold6k) was
                          # blocked by exactly two systems: RONSIW SWAPPED a fold representative
                          # instead of appending it (r0:base+r1:1+r2:3 -> r0:3+r1:base+r2:4, 12 frames
                          # for 12 with one new), which violates add-never-replace, and EBAGOF hung on
                          # it.  PUCKER_SYMM_ADD builds the champion's combination set first and only
                          # then fills up with the reduced one, so the champion frame set is contained
                          # by construction.  Both blockers are gone in the A/B, measured, not argued.
                          # ⚠ THE PRICE, stated honestly: with the guard the union can reach twice the
                          # budget cap.  That is the intent -- the reduction exists to make DEEPER fold
                          # states reachable, not to displace shallower ones.  Whoever must hold the
                          # cap leaves PUCKER_SYMM_ADD off.
                          # ⚠ REACH IS NARROW: the axis touches ~123 of 6000 systems (it needs at least
                          # two rings in one automorphism orbit).  The judged intersection of 107 clears
                          # the floor of 100, but only just.
                          # ⚠ AND HOW MUCH IT ACTUALLY CHANGES, counted file by file after the fact
                          # (2026-09-07): of 5815 built systems 5805 are byte-identical to the
                          # champion.  Eight differ, and five of those eight are the known
                          # non-deterministic set -- they differ between two runs of the SAME champion
                          # as well, so they cannot be credited here.  THREE systems are genuinely
                          # changed by this axis: DUTCUQ 111 -> 119 frames, ZEHPOU 48 -> 49,
                          # ZIRYEG 27 -> 28.  Net +10 frames on a pool of 6000.
                          # "Touches ~123" means the code path runs there; "changes" means three.
                          # Whoever reads the first number as the second overstates this landing by
                          # a factor of forty.  The mechanism is right and the A/B is clean, but the
                          # yield on this pool is small, and that belongs next to the flag.
                          # Env DELFIN_FFFREE_PUCKER_SYMM / DELFIN_FFFREE_PUCKER_SYMM_ADD;
                          # impl delfin/manta/_ring_pucker.py (orbit reduction and the add guard).
    # LANDING 9 (2026-11-03, AB:s6k_gf2 vs s6k_base): bond-valence metal-donor targets and the
    # geometry-root fixes.  The metal-donor lengths come from a bond-valence table (shipped COD
    # table delfin/manta/data/ml_targets_cod.tsv; a licence holder may point
    # DELFIN_FFFREE_ML_TARGETS_BV_TABLE at a locally derived CSD table), embedded already at
    # construction; scope and Jahn-Teller handling are set in _CHAMPION_EXTRA_ENV.  The fixes:
    # the chelate embed keeps the ring-closure chemistry (BV_EMBED_GEOM), a cached ligand
    # conformer comes back in the caller's atom order (CONF_CACHE_ATOM_ORDER), and frames are
    # emitted best first by a crystal-free realism score (DELFIN_FRAME_REALISM_RANK, a pure
    # permutation).
    # 6000-pool A/B, 5226 held-out systems, canonical frame order for both arms: valid 4089 -> 4145
    # (10 lost / 66 gained), crystal isomer built 3386 -> 3467 (44 / 125), isomers built
    # 7623 -> 8132, clean distinct frames 23253 -> 24780, systems with >= 1 clean distinct frame
    # 3689 -> 3830, hard frames at equal frame count 57251 -> 56076, probe-severe frames
    # 26.0 % -> 18.1 %.  First emitted frame defective (geometry audit): 47.6 % -> 27.1 % of the
    # systems.  The three fixes off: 5826/5827 byte-identical with the unfixed construction.
    # NOTE: both arms of this A/B were built with a development-stage CSD table that was later found
    # to contain families of the 6000 pool and of a held-out set (leaky); the numbers above are not
    # evidence and are not reported in the paper, which re-measures the landing with the shipped tables.
    "ML_TARGETS_BV", "ML_TARGETS_BV_EMBED", "ML_TARGETS_BV_HISTORIC",
    "CN5_BOTH", "UNION", "AROM_PLANARIZE_CARRY_H", "RING_SNAP_KEEP_LENGTH",
    "TEMPLATE_COMPRESSED_RESEAT", "TEMPLATE_COMPRESSED_CONJ", "SP3_PYRAMIDAL_SEAT",
    "BV_EMBED_GEOM", "CONF_CACHE_ATOM_ORDER",
    # LANDING 10 (2026-11-07, AB:l9b_csd vs l10a_csd): bond orders and the one-substituent donor seat.
    # Open Babel's UFF read the bare xyz with the metal in it and guessed bond orders; the metal-donor
    # bond filled the donor valence, so the double bond next to a donor was typed single and stretched
    # (C=N 1.45 instead of 1.27 A, C=O 1.39 instead of 1.22, coordinated pyridines alternating).
    # OB_KEKULE_ORDERS hands every non-metal bond its template Kekule order and aromaticity
    # (openbabel_optimize._apply_template_kekule_orders); FLATTEN_P3_PYRAMIDAL keeps a period-3+
    # atom with three or more sigma partners (sulfoxide S) out of the sp2 flattening.
    # ORIENT_ONE_SUB_LP adds, next to every legacy frame with a monodentate one-substituent donor, a
    # sibling seated by the donor's hybridisation instead of M-D-X 180 degrees; a sibling enters only
    # if it is no worse than its primary in any defect class.
    # 6000-pool A/B, 5226 held-out systems, canonical frame order for both arms: valid 4157 -> 4230
    # (18 lost / 91 gained), crystal isomer built 3477 -> 3543 (55 / 121), isomers built
    # 8159 -> 8328, clean distinct frames 24838 -> 28025, systems with >= 1 clean distinct frame
    # 3841 -> 3948, hard frames at equal frame count 27630 -> 26790 (raw) and 20078 -> 19353
    # (distinct), probe-severe frames 18.2 % -> 16.2 %.
    # NOTE: as for landing 9, both arms were built with the leaky development-stage CSD table;
    # the numbers above are not evidence (the paper reports the re-measurement with the shipped tables).
    "OB_KEKULE_ORDERS", "FLATTEN_P3_PYRAMIDAL", "ORIENT_ONE_SUB_LP",
)
_BUILDER_FLAGS = ("KAPPA4", "SIGMA_ENSEMBLE", "CONF_ENERGY_RANK")


# Champion settings that are NOT DELFIN_FFFREE_-prefixed and therefore cannot live in
# _CHAMPION_FLAGS.  ONE definition for every entry point (CLI and dashboard import it), so the
# two can never drift apart again -- landing 5 first reached the CLI only.
# LANDING 5 (2026-09-21, AB:mirrfix6kb): mirror enumeration, one mirror frame per system behind
# the stereo gate; the stereocentre enumerator no longer counts a mirror frame as a built fold.
# 6000-pool A/B: never-worse, landing gate open, 1665 affected + 4150 byte-identical,
# capability 0/0, every loss term 0.
# LANDING 6 (2026-10-14, AB:detrng6k): Open Babel's contact and angle nudges draw from a fixed
# seed per call instead of a clock-seeded rand() (#527), so a minimisation that passes through
# such a contact gives the same geometry in every run.  6000-pool A/B: 5894 byte-identical,
# 7 changed, every never-worse term 0, absolute hard frames 175 -> 173; the five previously
# non-reproducible systems byte-identical in seven builds.
_CHAMPION_EXTRA_ENV = {
    "DELFIN_MIRROR_ENUM": "1",
    "DELFIN_MIRROR_ONE_PER_SYSTEM": "1",
    "DELFIN_MIRROR_STEREO_GATE": "1",
    "DELFIN_STEREOCENTER_SKIP_MIRROR": "1",
    "DELFIN_OB_DETERMINISTIC_RNG": "1",
    # Every Open Babel minimisation gets the full setup of its own input instead of the
    # previous call's setup of the same atoms and bonds (openbabel_optimize
    # _forget_previous_setup), so a batch-UFF result no longer depends on which input the
    # pool scheduled before it in the same worker process (fewer cores than inputs).
    "DELFIN_OB_FULL_SETUP": "1",
    # LANDING 9 (2026-11-03, AB:s6k_gf2): valued settings of the bond-valence targets and the
    # realism ranking (see the LANDING 9 note in _CHAMPION_FLAGS).
    "DELFIN_FFFREE_ML_TARGETS_BV_SCOPE": "lengths",
    "DELFIN_FFFREE_ML_TARGETS_BV_JT": "all",
    "DELFIN_FRAME_REALISM_RANK": "1",
    # GUPPY's post-xTB topology check counts metal-donor contacts by distance (<= 1.30 x MANTA's
    # own M-D check length) next to Open Babel's bond perception, which misses e.g. every Fe-O of
    # [Fe(OH2)6]: all 30 converged xTB runs of Fe(aq) were rejected and smiles_converter=MANTA
    # failed.  Value 'guppy' touches only that check (guppy_sampling._topology_checks_pass); the
    # constructor's own candidate checks keep the old verdict.  Measured: Fe(aq) 0 / 30 -> 30 / 30
    # runs kept; 479 xTB-relaxed benchmark systems, 53 rescued (no kept frame before), 1535 frames
    # rejected -> kept, 0 kept -> rejected; constructor A/B on the loop pool byte-identical where
    # both arms finished in time.  'off' restores the old check exactly
    # (DELFIN_MANTA_ML_DISTANCE_EDGES, delfin/manta/topology_checks.py).
    "DELFIN_MANTA_ML_DISTANCE_EDGES": "guppy",
}


def construction_env(config: str, *, rank: bool = False, method: str = "gfn2",
                     charge=None, environ=None, manta2=None) -> dict:
    """The environment a MANTA build needs, as a dict -- the ONE definition.

    Every entry point that builds a MANTA manifold (this CLI, the dashboard's MANTA
    button, CONTROL via ``manta_settings.apply_construction_env``) takes its switches
    from here, so a landing cannot reach one of them and not the other.

    * ``config``: 'champion' | 'builder' | 'default' (no construction switches).
    * ``rank``/``method``: the in-library GFN energy ranking (``--rank``).
    * ``charge``: the complex charge for that ranking (``DELFIN_GFNFF_CHARGE``); the
      caller derives it from the SMILES when the user gave none.
    * ``manta2``: the MANTA2 rebuild, ON by default -- the best construction DELFIN ships.
      ``DELFIN_MANTA2`` is read by ``smiles_converter`` in the build process, which then
      rebuilds MANTA's frames by distance geometry (``delfin.manta.manta2``).  ``None``
      (the default): on for ``champion`` and ``builder``, unless ``DELFIN_MANTA2`` is
      already set in ``environ`` (an explicit ``0`` there is the environment-level
      opt-out); ``config='default'`` (no construction switches) stays without it.
      ``True`` / ``False``: forced on / off (``--manta2-rebuild`` / ``--no-manta2-rebuild``,
      the dashboard's "MANTA2 rebuild" setting).  Off gives MANTA's own frames, as in
      the MANTA/WEDDELL paper.
    * ``environ``: where overrides are read from (default ``os.environ``).  The
      ``DELFIN_FFFREE_*`` set and the master switches are always forced to 1; the
      non-FFFREE champion settings in ``_CHAMPION_EXTRA_ENV`` keep a value that is
      already present there, so they stay overridable from the environment -- in
      the CLI and in the dashboard alike (the dashboard used to force them).
    """
    environ = os.environ if environ is None else environ
    env: dict = {}
    if charge is not None:
        env["DELFIN_GFNFF_CHARGE"] = str(int(charge))
    if rank:
        env["DELFIN_FFFREE_GFNFF_RANK"] = "1"
        env["DELFIN_CONF_RANK_METHOD"] = method
    if manta2 is None:
        manta2 = environ.get("DELFIN_MANTA2", "0" if config == "default" else "1") == "1"
    env["DELFIN_MANTA2"] = "1" if manta2 else "0"
    if config == "default":
        return env
    env["DELFIN_FFFREE_BUILDER"] = "1"
    env["DELFIN_FRAME_RANK_FIX"] = "1"
    env["DELFIN_CHIRAL_ENUM"] = "1"   # Lambda/Delta enantiomer enumeration (>=2 chelate pairs)
    flags = _CHAMPION_FLAGS if config == "champion" else _BUILDER_FLAGS
    for f in flags:
        env["DELFIN_FFFREE_" + f] = "1"
    if config == "champion":
        for _k, _v in _CHAMPION_EXTRA_ENV.items():
            env[_k] = environ.get(_k, _v)      # overridable through the environment
    return env


def best_construction(smiles=None) -> dict:
    """The best MANTA DELFIN ships, as build settings -- the ONE place that names it.

    Every entry point that promises "the best MANTA" reads it here: the dashboard's
    MANTA button builds exactly this, and ``delfin-manta`` builds it for every
    construction setting given no option.  Today the best MANTA is MANTA2: the
    champion construction with the MANTA2 rebuild, deterministic, quality preset
    ``extreme`` with that preset's own seed count, the complete manifold (no isomer
    cap), every label variant kept, the UFF cleanup of the construction on.

    Keys: ``construction`` (a ``construction_env`` config), ``manta2_rebuild``,
    ``quality_mode``, ``seeds_override``, ``num_confs``, ``max_isomers``,
    ``collapse``, ``deterministic``, ``apply_uff`` -- the keyword arguments of the
    build (``manta_build`` / ``smiles_to_xyz_isomers``).

    *smiles* is the molecule about to be built. Every caller passes it, so the
    answer may depend on it: an entry that routes (for example "auto": the best
    constructor per SMILES from the benchmark) is a function of the SMILES placed
    here, and every "best" entry point follows it. Today the answer is the same
    for every SMILES.

    RULE: a newer version (MANTA3, another construction, another preset) enters
    here only after it has been MEASURED better than the one it replaces -- against
    the shipped MANTA and the external builders, under the frozen eye -- and then
    by changing this definition alone.  No widget default, no CLI default and no
    other entry point has to follow; tests/test_the_manta_button_builds_the_best_manta.py
    pins that.
    """
    return dict(construction="champion", manta2_rebuild=True, quality_mode="extreme",
                seeds_override=None, num_confs=None, max_isomers=_ALL_ISOMERS,
                collapse=False, deterministic=True, apply_uff=True)


def _apply_construction_env(config: str) -> None:
    """Set the DELFIN_FFFREE_* construction env for the chosen config (before import)."""
    os.environ.update(construction_env(config))


def _safe_name(label: str, idx: int) -> str:
    """Filesystem-safe ``NNN__label.xyz`` from an isomer label."""
    s = re.sub(r"[^A-Za-z0-9._+-]+", "_", (label or "").strip()).strip("_")
    return f"{idx:03d}__{s or 'isomer'}.xyz"


def _atom_lines(block: str) -> list:
    """Non-empty coordinate lines, skipping any existing count/comment header."""
    lines = [ln for ln in block.splitlines() if ln.strip()]
    if len(lines) >= 2 and lines[0].strip().isdigit():
        return lines[2:]  # already standard XYZ -> drop count + comment
    return lines


def _to_xyz(block: str, comment: str) -> str:
    """Wrap a bare coordinate block in a valid standard XYZ file (count + comment)."""
    atoms = _atom_lines(block)
    comment = (comment or "MANTA").replace("\n", " ").strip() or "MANTA"
    return f"{len(atoms)}\n{comment}\n" + "\n".join(atoms) + "\n"


def _crystal_tables_used(build_env) -> dict:
    """The crystal-derived tables the build subprocess could read (its environment is this
    process's plus ``build_env``): shipped COD, the crystal-tables folder or a variable."""
    try:
        from delfin.crystaltables import tables_provenance
        merged = dict(os.environ)
        merged.update(build_env or {})
        return tables_provenance(merged)
    except Exception as exc:  # noqa: BLE001 - the record never stops a build
        return {"error": f"{type(exc).__name__}: {exc}"}


def _write_whole(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` so that a reader sees the old file or the new one, never a
    truncated one: write a temporary file in the same directory, then rename it over the
    destination.  ``Path.write_text`` truncates the destination first, and a second run into
    the same output directory (or anything reading it) then finds an empty frame file."""
    import tempfile

    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        _umask = os.umask(0)
        os.umask(_umask)
        os.chmod(tmp, 0o666 & ~_umask)          # the permissions write_text would give
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="delfin-manta",
        description=(
            "MANTA: construct the isomer–conformer ensemble (coordination isomers "
            "with ring-pucker, pose and mirror siblings) from a (metal) SMILES. "
            "Deterministic, no force field on a free metal centre, "
            "license-clean. Output is a UFF-quality STARTING geometry "
            "— relax with xTB/DFT before production calculations."
        ),
    )
    p.add_argument("smiles", help="input SMILES (charge encoded in the SMILES, e.g. '[Co+3]')")
    p.add_argument("-o", "--out", default=Path("manta_out"), type=Path,
                   help="output directory (default: ./manta_out)")
    p.add_argument("--rank", action="store_true",
                   help="energy-rank the ensemble with xtb (default: off / byte-identical). "
                        "Same as the dashboard's Rank: the builder's own GFN conformer ranking "
                        "is switched on AND the emitted frames are reordered best-first by xtb "
                        "single-point energy (geometry unchanged).")
    p.add_argument("--method", choices=["gfn2", "gfnff", "gfn1", "gfn0"], default="gfn2",
                   help="ranking/opt Hamiltonian when --rank/--opt is set (default: gfn2)")
    p.add_argument("--opt", type=int, default=None, metavar="N",
                   help="POST-PROCESSING (opt-in): xtb geometry-optimise the top-N emitted "
                        "structures (0 = the whole ensemble), as the dashboard's Opt: the "
                        "optimised head is re-sorted by its optimised energy and its labels get "
                        "an '[METHOD-opt E kcal]' tag. Default: off — the ensemble is "
                        "emitted with its construction geometry, unchanged. Independent of --rank.")
    p.add_argument("--spin", default="auto",
                   help="spin multiplicity for --rank/--opt: auto (default; parity-correct "
                        "ground state) or a fixed multiplicity 1, 2, 3, ... (as the dashboard's "
                        "Spin)")
    p.add_argument("--max-isomers", type=int, default=None, dest="max_isomers",
                   help="optionally cap the number of isomers (default: ALL — "
                        "the complete enumerated set)")
    p.add_argument("--quality", choices=["fast", "normal", "max", "extreme"], default=None,
                   help="conformer-depth preset (seeds x templates x cap): "
                        "fast(12 seeds) | normal(20) | max(40) | extreme(60). "
                        "Default: the preset of the best shipped MANTA (best_construction; "
                        "today extreme). "
                        "Convergence study: fast/normal MISS the GFN2 global minimum by "
                        "~2.5 kcal/mol on multi-isomer systems; extreme captures it for all "
                        "tested -> extreme is the default for guaranteed global-min coverage. "
                        "Lower it only for quick previews.")
    p.add_argument("--seeds", type=int, default=None, dest="seeds",
                   help="override the ETKDG conformer-seed count directly (the key "
                        "completeness/speed switch; overrides --quality's seed count). "
                        "Higher = more conformers/rotamers, slower.")
    p.add_argument("--num-confs", type=int, default=None, dest="num_confs",
                   help="conformers embedded per isomer (default: 200)")
    p.add_argument("--construction", choices=["champion", "builder", "default"],
                   default=None,
                   help="construction config: champion (full SHIP-31 rich) | "
                        "builder (lean core+reach) | default (library/legacy). "
                        "Default: the best shipped MANTA (best_construction; today champion "
                        "with the MANTA2 rebuild)")
    p.add_argument("--collapse-variants", dest="collapse", action="store_true", default=None,
                   help="merge label-variant isomers (default: OFF — keep every variant = "
                        "maximum richness)")
    p.add_argument("--no-binding-modes", dest="binding_modes", action="store_false", default=True,
                   help="disable alternative binding-mode isomers (default: ON)")
    p.add_argument("--hapto-approx", choices=["auto", "on", "off"], default="auto",
                   help="hapto (eta) approximation: auto (default) | on | off")
    p.add_argument("--no-uff", dest="apply_uff", action="store_false", default=None,
                   help="skip the UFF cleanup of emitted geometries (default: UFF on)")
    p.add_argument("--no-deterministic", dest="deterministic", action="store_false", default=None,
                   help="allow non-deterministic embedding (default: deterministic)")
    p.add_argument("--manta2-rebuild", dest="manta2_rebuild", action="store_true", default=None,
                   help="rebuild MANTA's frames by whole-molecule distance geometry (MANTA2; "
                        "default: as the best shipped MANTA when no --construction is given, "
                        "else ON for the champion and builder constructions)")
    p.add_argument("--no-manta2-rebuild", dest="manta2_rebuild", action="store_false",
                   help="keep MANTA's own frames, as in the MANTA/WEDDELL paper (MANTA2 off)")
    p.add_argument("--charge", type=int, default=None,
                   help="override the metal/complex charge (default: read from the SMILES)")
    p.add_argument("-q", "--quiet", action="store_true",
                   help="suppress the per-structure listing")
    return p


def _charge_for_opt(smiles, cli_charge):
    """Charge for --opt: the explicit --charge if given, else RDKit formal charge of the SMILES
    (same derivation the Submit tab uses), else 0."""
    if cli_charge is not None:
        return int(cli_charge)
    try:
        from rdkit import Chem as _Chem
        _m = _Chem.MolFromSmiles(smiles, sanitize=False)
        if _m is not None:
            return int(_Chem.GetFormalCharge(_m))
    except Exception:
        pass
    return 0


def main(argv=None) -> int:
    args = _build_parser().parse_args(argv)

    # Agent-only install: the construction needs the chemistry stack, which
    # is the [chem] extra since 1.5.0. Answer with the install command before
    # the build subprocess fails on its first rdkit import.
    from delfin.main import CHEM_EXTRA_HINT, _stack_member_absent
    if _stack_member_absent():
        print("delfin-manta: the construction needs delfin-complat[chem].\n"
              f"  Install it with:  {CHEM_EXTRA_HINT}  (or [full])",
              file=sys.stderr)
        return 3

    # The build runs through the SAME runner as the dashboard's MANTA button
    # (delfin.common.manta_build): a fresh subprocess that gets this build's
    # construction env and PYTHONHASHSEED=0, and nothing else from this process
    # is changed.  The ranking charge is the SMILES formal charge unless --charge
    # overrides it, the same derivation as the dashboard.
    from delfin.common import manta_build

    _charge = _charge_for_opt(args.smiles, args.charge)
    _rank_charge = _charge if (args.rank or args.charge is not None) else None
    # Every setting not given on the command line is the best shipped MANTA's.
    best = best_construction(args.smiles)

    def _given_or_best(value, key):
        return best[key] if value is None else value

    construction = _given_or_best(args.construction, "construction")
    manta2 = args.manta2_rebuild
    if manta2 is None and args.construction is None and "DELFIN_MANTA2" not in os.environ:
        # The best MANTA's rebuild; DELFIN_MANTA2 in the environment still opts out, and
        # a construction named on the command line keeps its own default.
        manta2 = best["manta2_rebuild"]
    env = construction_env(construction, rank=bool(args.rank),
                           method=args.method, charge=_rank_charge,
                           manta2=manta2)

    kwargs = {
        "max_isomers": _given_or_best(args.max_isomers, "max_isomers"),
        "collapse_label_variants": bool(_given_or_best(args.collapse, "collapse")),
        "include_binding_mode_isomers": bool(args.binding_modes),
        "apply_uff": bool(_given_or_best(args.apply_uff, "apply_uff")),
        "deterministic": bool(_given_or_best(args.deterministic, "deterministic")),
    }
    for arg, key in ((args.quality, "quality_mode"), (args.seeds, "seeds_override"),
                     (args.num_confs, "num_confs")):
        value = _given_or_best(arg, key)
        if value is not None:
            kwargs[key] = value
    cap = kwargs["max_isomers"]
    if args.hapto_approx != "auto":
        kwargs["hapto_approx"] = (args.hapto_approx == "on")

    # No time cap on the command line (the dashboard has a UI budget, this has none).
    isomers, error = manta_build.build_isomers_isolated(
        args.smiles, kwargs, timeout=None, env=env)

    if error:
        print(f"delfin-manta: error: {error}", file=sys.stderr)
        return 1
    if not isomers:
        print("delfin-manta: error: no structures generated", file=sys.stderr)
        return 1

    # POST-PROCESSING (opt-in), the same two functions as the dashboard's Rank / Opt.
    # Omitted -> the pure manifold, unchanged.
    triples = [(xyz, len(_atom_lines(xyz)), label) for xyz, label in isomers]
    if args.rank:
        triples = manta_build.rank_by_single_point(
            triples, _charge, method=args.method, spin=args.spin)
    if args.opt is not None and args.opt >= 0:
        from delfin.manta import _gfnff_rank as _gff
        if not _gff.available():
            print("delfin-manta: --opt requested but xtb was not found on PATH; "
                  "keeping construction geometry.", file=sys.stderr)
        triples = manta_build.optimise_top(
            triples, _charge, topn=args.opt, method=args.method, spin=args.spin)
    isomers = [(xyz, label) for xyz, _n, label in triples]

    out: Path = args.out
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for i, (xyz, label) in enumerate(isomers):
        fname = _safe_name(label, i)
        comment = f"{label}  |  {args.smiles}" if label else args.smiles
        _write_whole(out / fname, _to_xyz(xyz, comment))
        natoms = len(_atom_lines(xyz))
        manifest.append({"index": i, "label": label, "file": fname, "natoms": natoms})
        if not args.quiet:
            print(f"  [{i:03d}] {label or '(single)'}  ({natoms} atoms)  -> {fname}")

    _write_whole(out / "manifest.json", json.dumps(
        {
            "smiles": args.smiles,
            "count": len(manifest),
            "ranked": bool(args.rank),
            "method": args.method if args.rank else None,
            "isomers": manifest,
            # which crystal-derived tables the build could read (shipped COD,
            # the crystal-tables folder or a variable); docs/crystal_tables.md
            "crystal_tables": _crystal_tables_used(env),
        },
        indent=2,
    ))

    print(f"\ndelfin-manta: {len(manifest)} structure(s) written to {out}/  (manifest.json)")
    if len(isomers) >= cap:
        print(
            f"delfin-manta: WARNING: output reached the cap of {cap} isomers and may "
            f"be INCOMPLETE — raise --max-isomers for the full enumerated set.",
            file=sys.stderr,
        )
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
