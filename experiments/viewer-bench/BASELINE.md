# Viewer bench baselines

Numbers only. Raw rows stay outside the repository (reference data rule).
Each block names the protocol version, the commit under test and the command.

## F2 Optimise / Settle (optimize_with_gfn, no cycle cap), T1 development side

Protocol v1.1. Code under test: f7af681b1 (origin/main). xtb 6.7.1, 4 cores,
nice 15, host load about 350-410 of 384. Run on 2026-12-21. The referee
gradient comes from the same xtb binary with `--grad` at the final geometry.

| | GFN-FF | GFN2 |
|---|---|---|
| starts | 289 | 289 |
| failed runs | 0 | 2 (SCC / optimiser abort) |
| gradients to the end, median / p90 / max | 68 / 175 / 219 | 51 / 155 / 219 |
| wall, median | 0.12 s | 1.03 s |
| post-hoc converged: loose / normal / tight | 281 / 246 / 0 | 281 / 253 / 5 |
| graph vs DFT reference: kept / healed / broken / other / unknown | 279 / 2 / 1 / 2 / 5 | 250 / 15 / 6 / 2 / 14 |
| outcome vs best-known minimum of the method (done jobs): same / same-energy-other-place / higher | 102 / 12 / 42 | 91 / 8 / 39 |
| Q2: symmetric RMSD to DFT, result / the method's own minimum from the DFT start (median) | 0.74 / 0.40 A | 0.49 / 0.28 A |

Caveats:
- The GFN-FF referee perceives its topology at the START geometry, as the
  optimisation does. A first pass that perceived it afresh at the final
  geometry reported 211/289 at normal: a different surface, not a different
  result. It is corrected here.
- xtb's own default convergence is looser than the protocol's "normal" level
  (4.5e-4 / 3.0e-4 Eh/bohr). The viewer therefore reports "converged" for
  12 % (GFN2) to 15 % (GFN-FF) of structures that are not converged at that
  level.
- "Higher" is a local optimiser landing in a higher local minimum than the
  one reached from the DFT geometry. That is not an optimiser failure, but it
  shows what an exploration tool lacks.

Commands: `opt_gfn_v1.py <method> <out.jsonl>`, then `judge_f2.py <out.jsonl> dev`
(bench workspace scripts; they move into this directory with the vb-gfn
runner).

## Change 1: Optimise, Settle and Auto ask xtb for `--opt vtight` (2026-12-21)

What changed: `gfn_optimize.optimize_with_gfn` takes a `level` (default None:
the command line is unchanged); `OPTIMISE_LEVEL = 'vtight'` is passed by the
Optimise press (single and all frames, both with and without the multiplicity
scan) and by Settle.  Auto reaches a minimum through the Optimise switch, so it
asks at the same level.  The drag's follow, scans, the climb and the saddle
tools are not touched (no caller of theirs passes a level).

Measurement: F2 on T1, every start, the same call the editor makes
(`max_steps=None`), before = code f7af681b1, after = this branch; final
gradients and energies re-evaluated by the same xtb 6.7.1 binary (GFN-FF on the
start's topology); paired per molecule.  Development side first; the held-out
side once, afterwards, with nothing changed in between.

| | GFN-FF dev | GFN-FF held-out | GFN2 dev | GFN2 held-out |
|---|---|---|---|---|
| paired runs | 289 | 151 | 287 | 148 |
| at a minimum (normal: gmax 4.5e-4, RMS 3e-4 Eh/bohr), before -> after | 246 -> 279 | 129 -> 147 | 253 -> 286 | 131 -> 148 |
| won / lost | 34 / 1 | 20 / 2 | 34 / 1 | 17 / 0 |
| McNemar exact p | 2e-9 | 1.2e-4 | 2e-9 | 1.5e-5 |
| energy lower by > 0.1 kcal/mol / higher | 88 / 1 | 42 / 2 | 70 / 3 | 33 / 0 |
| largest drop, kcal/mol | -24.6 | -7.3 | -13.7 | -8.2 |
| gradients, median ratio after/before (95% CI) | 1.49 (1.42-1.59) | 1.57 (1.49-1.69) | 1.40 (1.37-1.48) | 1.43 (1.35-1.60) |
| wall, median before -> after | 0.12 -> 0.18 s | 0.12 -> 0.17 s | 1.03 -> 1.76 s | 1.04 -> 1.55 s |
| bond graph vs reference (kept/healed/broken/other/unknown) | unchanged | unchanged | unchanged | unchanged |

The losses, every one read:

* Five runs (four GFN-FF, one GFN2; of 875) did not reach the tighter level
  within xtb's own cycle limit and say so: "stopped before converging ... the
  geometry it reached is shown".  One of the GFN-FF ones had already stopped
  short at the default level and ends 17.2 kcal/mol higher; the other three end
  +0.2, +1.9 and -2.0 kcal/mol from before.  Pressing Optimise again continues
  from there.
* Three GFN2 runs converge at both levels and end in a neighbouring minimum,
  +0.25, +1.2 and +2.0 kcal/mol higher; against them 103 GFN2 runs end lower.

Tests: `tests/test_an_optimisation_ends_at_a_minimum.py` (red on origin/main,
green here; one test runs real xtb on lactic acid: default level gmax above
4.5e-4, vtight below, energy not higher).  Thirteen viewer test files
(498 tests) were run on main and on the branch: same outcomes.
