# Viewer bench protocol (v1.1; v1 frozen 2026-12-21, amendments dated inline)

What is measured, on what, and how a change is judged, for every interactive
optimisation function of the molecule viewer. Written before the numbers; a
change to this file after a baseline has counted is a new version, and every
number says which version it was measured under.

## 0. Principles

1. Three questions, never mixed:
   - **Q1 optimiser quality** on a fixed surface. The reference is the same
     method's best-known stationary point.
   - **Q2 method error** against DFT. It is only reported, because the
     viewer cannot change it.
   - **Q3 usefulness as a DFT pre-optimiser.** It is answered only by DFT
     energies and real re-optimisations.
2. **Cost** is counted in gradient (or energy) evaluations. Wall time is
   secondary: median of at least 5 interleaved repeats, process start-up
   reported separately, cores pinned.
3. **Every comparator** runs on the same surface, with the same connectivity
   file, the same starts, the same charge and multiplicity, and the same
   thread count. It is judged post hoc by the same criterion (section 3),
   never by its own "converged". Comparators run at their defaults and at
   one documented tuned setting.
4. **The judge is independent of the code under test.** Neither
   `saddle.verdict` nor `Climb.verdict` judges anything here.
5. **Development and held-out are split by molecule or reaction identity**
   (section 2). Tuning happens on development only. Held-out is evaluated
   once per candidate change, by the reviewing session only; swarm members
   never see held-out cases or per-case results.
6. **Bench code and judge** never change in the same PR as the code under
   test.
7. **No reference data in the repository.** That covers DFT/ORCA outputs and
   the t1 geometries. Scripts take data paths as arguments. Manifests carry
   ids and sha256 only.

## 1. Functions under test (F-ids)

| id | function | code |
|---|---|---|
| F1 | Optimise / Settle, browser force field (UFF, MMFF94) | molecule_forcefield_js.py relax() |
| F2 | Optimise / Settle, GFN-FF / GFN2 / g-xTB | gfn_optimize.optimize_with_gfn |
| F3 | Dynamik Opt live follow (drag) under FF and GFN | structure_editor _gfn_follow_step, relax_steps, JS tether |
| F4 | Held values / constraints | gfn_optimize.constraint_input, JS mask |
| F5 | Scans (walk, walk back) | structure_editor scan, _SCAN_CYCLES |
| F6 | Climb / To the saddle from one structure | climb.Climb, reach_the_reaction, saddle.optimise_to_saddle |
| F7 | Mark the beginning / end, then path | gfn_optimize.walk_the_path, saddle.path_to_saddle, saddle.neb_to_saddle |
| F8 | Follow the mode down (IRC substitute) | climb.follow_the_mode_down |
| F9 | Thermal budget (anchor, T, wall) | thermal.py, structure_editor _thermal_* |
| F10 | Steer / under load | climb.steer*, under_load.py |
| F11 | Editor integrity: undo/redo, stop, marks, reset, method switch | structure_editor |

## 2. Data and split

- **T1** = ~/sqc_data/t1_minima/jobs. All 440 `start.xyz` count for
  robustness metrics. The 254 `STATUS=done` count for Q2/Q3 (reference
  `job.xyz`, `job_trj.xyz`). Read-only.
- **T1-P**: seeded perturbations of T1 minima. These are rattles of 0.05,
  0.1 and 0.3 A, one 0.6 A clash, one bond stretched by 1.5x, and a
  flattened copy with z set to 0. Seeds are fixed in the manifest.
- **RX** is a public reaction set with reactant, product and TS
  (Transition1x / Grambow / RGD1, whichever licence admits use as external
  bench input). It gets GFN2 references: minima, a saddle by ORCA OptTS
  from the DFT TS, and ORCA IRC ends. A reaction with no GFN2 saddle
  connecting the GFN2 ends is excluded, and the exclusion is recorded
  before any viewer function runs.
- **DRAG** consists of gestures generated from RX by rule:
  - the held pair is the atom pair with the largest distance change from
    reactant to TS;
  - the editor's recipe walks that pair in 0.1 A steps with 5 cycles
    between steps and everything else free;
  - it stops at 50, 70, 85, 100 and 115 % of the way.
- **DEV21** is the 21 original hand drags plus the Diels-Alder. It is a
  development set only, never a judge.
- **Split.** `held_out = int(sha256(id).hexdigest(), 16) % 3 == 0`, where
  id is the t1 job id or the RX reaction id. About a third is held out. The
  manifest lists the ids per side with the hash of this rule.

## 3. Common criteria and the judge

- **Converged (post hoc, on the method's surface):**
  - max |g| <= 4.5e-4 Eh/bohr and RMS |g| <= 3.0e-4 Eh/bohr (the "normal"
    level);
  - also reported at 1.5e-3 / 1.0e-3 (loose) and 1.5e-5 / 1.0e-5 (tight).
- **Minimum:** converged, and `xtb --hess` (or the FF Hessian) has no
  imaginary mode below -20 cm-1.
- **Outcome class against the best-known minimum of that method,** where
  the best-known minimum is the lowest of all runs that ended in the same
  bond graph:
  - SAME: dE < 0.1 kcal/mol and symmetry-aware RMSD < 0.1 A;
  - LOWER;
  - HIGHER;
  - TORN: the bond graph changed against the start (covalent radii x 1.3).
- **v1.1 (2026-12-21, before any change was measured):** a changed graph
  is classified against the reference graph (the DFT minimum), not against
  the start: HEALED, BROKEN, OTHER, UNKNOWN (`judge.torn_kind`). The reason
  is the first baseline: most GFN2 graph changes on T1 repair a poor start
  toward the DFT graph. Only BROKEN and OTHER count as tears.
- **Saddle judge (F6, F7):**
  - exactly one imaginary mode below -50 cm-1 in `xtb --hess`;
  - the mode followed down both ways (ORCA IRC, or a damped steepest
    descent in this harness) ends in the reference reactant and product
    bond graphs;
  - RMSD to the reference GFN2 saddle is reported.
  - Classes: CORRECT; OTHER-SADDLE-SAME-ENDS; WRONG-REACTION (incl.
    methyl torsion / fragment rock); NOT-A-SADDLE; FAILED.
- **IRC judge (F8):** both ends match the ORCA IRC end graphs, and their
  energies agree within 1 kcal/mol after a relaxation on both sides.

## 4. Metrics per function

| F | primary | secondary |
|---|---|---|
| F1, F2 | gradients to "normal" convergence; outcome class | final dE above best-known; wall; failure/TORN counts; Q2 RMSD to DFT; Q3 DFT single-point energy at the result and the equivalent DFT cycle (the first DFT trajectory frame with E <= it) |
| F3 | jitter: median and p95 per-frame displacement of atoms not held, after removing the rigid motion of the held part | answers per second (p50/p95); hand-atom lag; energy above the constrained-relaxed reference at the same held value; flip-flops (sign changes of the held coordinate's conjugate); TORN; out-and-back hysteresis; release+settle against Optimise from the same point |
| F4 | | achieved minus target value; restraint energy leaking into the reported energy |
| F5 | scan maximum minus the saddle energy (RX) | there-and-back hysteresis; jump detection (where_a_walk_jumped) recall on seeded jumps |
| F6 | CORRECT rate | gradients; wall; class distribution; rate per DRAG distance |
| F7 | CORRECT rate per end-input class (IRC ends; independently optimised; user-marked from scan/drag; mismatched -> must be refused) | barrier error against the GFN2 saddle; gradients; timeout rate |
| F8 | IRC judge pass rate | wall |
| F9 | confusion matrix (allow/refuse against reachable) at 298/400/500/773 K, with reachable = the reference GFN2 dE‡ (and dG‡) from the anchor <= ceiling; false-allow is primary | decomposition (priced drag max, converged relaxed-scan max, climbed dE‡, dG‡, DFT barrier); cases within 3 kcal/mol of the ceiling reported separately |
| F10 | settle_the_load_off returns to the start basin (yes/no) | force against barrier consistency |
| F11 | scripted UI sequences pass (undo after every function, redo, stop mid-run, reset, method switch mid-run, marks cleared) | none |

## 5. Comparators

- F1: RDKit UFF/MMFF; obminimize SD/CG (the Avogadro engine proxy).
- F2: `xtb --opt`; ASE LBFGS/FIRE on xtb-python; geomeTRIC on xtb.
- F3: ASE with FixAtoms or a harmonic spring on the held atom as the
  scripted reference; Avogadro 2 auto-optimise as a manual protocol
  (qualitative).
- F4: ASE FixInternals; geomeTRIC constraints.
- F5: geomeTRIC or ORCA relaxed scan on xtb.
- F6: Sella on xtb; ORCA OptTS.
- F7: ORCA NEB-TS; ASE NEB (IDPP, climbing image) on xtb; `xtb --path`.
- F8: ORCA IRC; Sella IRC.
- Basins: CREST ensemble on a subset.

## 6. Statistics

- Paired per case: Wilcoxon signed-rank on gradient counts, and a
  bootstrap 95 % CI (10,000 resamples, seed 0) on the median of the paired
  ratio.
- Success rates: Wilson 95 % CI; McNemar for paired A/B.
- Noise floor: an A/A run of the baseline against itself before any A/B.
  A gain smaller than the A/A spread does not count.
- **A change counts as a gain** when, on held-out:
  - its primary metric improves with a CI that excludes zero;
  - no other primary metric of any F gets worse beyond the A/A spread;
  - the golden outputs (section 7) are identical where nothing was meant
    to change.

## 7. Golden outputs (results-identical rule)

Before each change, fixed inputs per F are run on the base commit and
stored by hash: geometry, energy, status and frame count. After the
change, every F the change is not meant to alter must reproduce them:
- same graph;
- |dE| < 0.01 kcal/mol;
- RMSD < 0.01 A.

## 8. Host

The server is shared. Bench processes run at nice 15 with ionice idle and
at most 4 cores per job. ORCA and DFT run at low priority on a stratified
subset first. Swarm members write and test bench code but do not run xtb
or ORCA on this server; the reviewing session runs the measurements.
