# WEDDELL2 W4 — methyl groups recognised from the molecular graph (weakness of paper 1)

Branch `wave/weddell2-w16-0812/w16-methyl-graph`, on top of weddell2/dev (`4f63db517`).
One default-off switch: **`WEDDELL_METHYL_BY_GRAPH`** (read at call time; unset / `0` = off).
No crystal data, no CSD licence; all numbers below are aggregates, reproducible by the scripts
in `scratch/` (run from the worktree root with
`PYTHONPATH=. nice -n 15 ~/micromamba/envs/delfin-ci/bin/python <script>`).

## The weakness

`delfin/weddell/detectors/find_methyl_angle_quality.py` recognised a methyl group only
GEOMETRICALLY: a carbon with exactly 3 hydrogens within 1.30 A counted as a methyl. A displaced
hydrogen next to a CH2 is then counted as a methyl, so the detector both **misses real methyl
defects** and **reports non-methyl ones** (coordinator sample: 43 of 103 hits were no methyl;
for one comparison tool 17 of 17). The angle test itself (H-C-H deviation from 109.47°, tolerance
25°) is unchanged — the defect is in **membership**, not in the measurement.

## What changed (a)

`detect_broken_methyls(atoms, coords, *, smiles=None, ...)` — behind the switch, methyl
**membership** comes from the molecular graph the SMILES describes:

- a graph methyl is a carbon bonded to **exactly 3 hydrogens AND one heavy atom** in the parsed
  SMILES (`GetTotalNumHs() == 3`, one neighbour; covers implicit and explicit H),
- graph atoms are mapped to frame atoms **the way the other graph-based detectors map them** —
  `find_ml_bond_length._structure_mapping` (identity fast-path → full graph isomorphism →
  ligand-graph + metal resolution), the same helper `too_short_bond_w1` and the H-realism family
  use,
- the geometric H test (3 H within `ch_max`) still runs on that methyl's own H neighbours, so the
  H positions stay the measured ones and the angle check is untouched,
- **the geometric membership is the fallback only when no graph is available** (no SMILES given,
  unparsable SMILES, or a structure the map cannot place), and **every violation records why** —
  `"membership": "graph"` or `"membership": "geometry"` — in the detector record, the
  `scan_archive` jsonl, and (unchanged fields) the `methyl_broken` finding.

Wiring: `full_verdict.adapt_methyl_quality` already received `smiles` from `run_full` but dropped
it; it now hands it through (ONE line + docstring; the registry is untouched). Standalone CLI:
`scan_archive` resolves a per-file SMILES from `WEDDELL_SMILES_POOL` (`_config.smiles_for`, the
same pool plumbing the other archive detectors use); no pool → geometric fallback, labelled.

Root, universal, fundamental: membership follows from the molecular graph (chemistry), not from a
distance cutoff tuned per system; no system-, refcode-, element- or SMILES-specific case; no frame
dropped — an unmappable frame falls back to the old geometric membership, labelled.

## What did NOT change

- The angle test, `ch_max`, `angle_tolerance`, thresholds, severity formula, finding type
  (`methyl_broken`), and the dedup behaviour in `full_verdict` are byte-identical to weddell2/dev.
- With the switch off the detector **ignores a given smiles** and behaves exactly as before.
- The W1b byte-pin on `full_verdict.py` moved to the W4 wiring tip (`FV_WIRING_TIP_SHA`,
  `tests/test_weddell2_w1b_too_short_bond_fix.py`) — the pin still byte-checks every later wiring
  change; W1's change is announced here and in the commit.

## (b) Switch off == weddell2/dev, and determinism — verified

`scratch/verify_w4_byte_identity.py` (base detector loaded from git, `8087d3a2b` = weddell2/dev
before W1 landed; the current branch descends from it with W1/W1b already merged):

- **per frame**: 7,151 frames — all 596 shipped examples
  (`examples/manta_constructions/structures/*.xyz`, SMILES from `index.tsv`) plus the 4 test
  fixtures (`tests/fixtures/weddell_cod/*.xyz`) — switch unset AND `0`: **0 differences** vs the
  base detector (result dicts compared key by key); a given smiles is ignored off.
- **scan_archive**: the fixtures scanned by base and new code → identical summary and
  byte-identical jsonl (sha256 `e3b0c442…` both, the empty-violation file).
- **determinism**: 800 double runs (switch on and off, first 400 frames) → 0 differences; two
  full `scan_archive` runs over the 596 examples with the switch on and a pool of 596 SMILES →
  byte-identical jsonl.
- `scratch/probe_w4_off_identical.py` is the smaller standalone version of the per-frame proof
  (same result: 0 diffs / 7,151 frames).

## The test list (c)

`tests/test_weddell2_w4_methyl_by_graph.py` — 7 passed (rdkit embedded or hand-built frames):

1. `test_good_methyl_is_silent_by_graph` — a real methyl at a good angle: silent with the switch
   on (defect absent).
2. `test_distorted_methyl_is_found_by_graph` — a real methyl with one H-C-H collapsed: found,
   `membership="graph"` (defect present).
3. `test_ch2_with_displaced_h_is_not_a_methyl_by_graph` — **the paper-1 false positive**: ethanol
   embedded, one methyl H displaced next to the CH2 carbon (1.10 Å along the bisector of its two
   C-H bonds). Geometric membership counts the CH2 carbon as a methyl (the false positive);
   graph membership counts nothing (the CH2 is not a methyl, the methyl lost an H).
4. `test_methyl_next_to_metal_is_a_graph_methyl` — a methyl bonded to Ni (`C[Ni](N)(N)(N)`):
   graph membership (good angle silent, collapsed found).
5. `test_frame_without_graph_uses_geometric_fallback` — hand-built collapsed-methyl frame with no
   SMILES and with an unparsable SMILES: geometric fallback, `membership="geometry"`.
6. `test_determinism_two_runs_byte_identical` — two identical runs byte-identical, on and off.
7. `test_switch_off_matches_weddell2_dev` — switch off == base detector from `git show`
   (`8087d3a2b`), smiles ignored.

Plus the existing suites: W1 (13) + W1b (6) = **19 passed** after the pin move.

## (d) What the coordinator should measure

**On crystals (false alarms)** — the crystals are the rotating set you never see; this branch does
not touch them. Expectation, stated not hoped:

- The graph switch can only REMOVE methyl memberships that geometry invented (a displaced H next
  to a CH2, a CH3 next to a ring carbon whose 4th H sits within 1.30 Å, …). It cannot invent a
  membership the geometry did not have, and the angle test is unchanged. So the false-alarm rate
  of `methyl_broken` on crystals should be **≤ the geometric rate** (coordinator sample: the
  43/103 no-methyl hits should drop towards 0 where the SMILES is available and mappable).
- Measure with `WEDDELL_METHYL_BY_GRAPH=1` + the crystal SMILES pool, and report: (i) the
  `methyl_broken` false-alarm rate split by `membership` (the finding label is in the record);
  (ii) the fraction of frames that fell back to geometry (no pool entry / unmappable) — those
  frames keep the old behaviour by construction; (iii) sensitivity: injected methyl collapses
  (the >30° genuine collapses the FP audit of 2026-07-15 calibrates on) must still fire.
- Risk to watch: a crystal whose graph map is WRONG (a symmetry-equivalent automorphism) could
  mislabel a methyl. `_structure_mapping` carries the usual guards (identity fast-path first; the
  full iso is element-labelled; the ligand+metal fallback), and the membership label makes any
  such case visible per finding. The geometric fallback only fires when the map is absent, never
  when it is merely wrong — that is the inherited behaviour of every graph detector (W1 included).

**On built structures** — measured here, on the shipped examples (all reproducible by
`scratch/aggregate_w4_examples.py`, aggregates only):

- 596 files / 7,147 frames, 0 violations at the current thresholds (both memberships agree on
  the methyl count: **24,869** methyl groups counted, off and on) — the shipped builds are clean,
  so the effect on them is zero. Of the frames, **4,121 (57.7 %) graph-mapped**; the other 3,026
  fell back, but almost all of them are molecules that simply HAVE no methyl carbon
  (`scratch/probe_w4_fallback_reasons.py`: 2,972 = graph has no methyl carbon, 54 = map failed,
  0 = no/unparsable SMILES) — for those the geometric fallback and the graph agree there is no
  methyl to count, so the fallback changes nothing. Only the 54 map-failed frames keep the old
  geometric membership, and there the label `membership="geometry"` says so.
- The false-positive correction is the injected case: `test_ch2_with_displaced_h_is_not_a_methyl_by_graph`
  reproduces the paper-1 sample defect on an embedded frame and shows graph membership refusing it.

**What I did not test**: real crystals (forbidden here — no crystal data, no CSD licence), the
SLURM path, and the `run_all_detectors.py` subprocess wrapper (unchanged; it calls the same CLI
whose behaviour is proven above). The 25° angle tolerance and `ch_max = 1.30` were NOT
re-calibrated — W4 changes membership only.

## Risks

1. **Wrong-but-non-None map** (inherited from `_structure_mapping`): a graph automorphism could
   map a graph methyl onto a different frame carbon. Mitigation: identity fast-path first,
   element-labelled iso, the `membership` label per finding; the same risk is already accepted by
   W1 and the H-realism family. Not introduced by W4.
2. **Fallback frames keep the old behaviour** (by design, principle 1: no frame dropped). The
   fallback fraction on real crystal pools is the first number to measure; a high fraction means
   the pool is thin, not that the switch is wrong.
3. **Explicit-H SMILES**: `GetTotalNumHs()` counts implicit + explicit H, so `[H]C([H])([H])C`
   reads as a methyl carbon (verified in `scratch/probe_w4_graph_semantics.py`); the frame mapping
   uses the heavy-only graph as `_full_graph_mapping` documents.
4. The W1b wiring pin moved once (announced, committed separately). A future wiring change fails
   that pin until its SHA is recorded — the pin does its job.

## Commits (this branch, on top of `4f63db517`)

1. `dc5075ba2` the detector: graph membership behind `WEDDELL_METHYL_BY_GRAPH` (+113/−3).
2. `1fe349f17` the verdict wiring: the adapter hands the smiles through (ONE line).
3. `8dada37be` the W1b wiring pin moves to the W4 wiring tip.
4. `8f5c5809d` the tests + the scratch probes and verification scripts.
5. this commit: `scratch/PR_W4.md`.
