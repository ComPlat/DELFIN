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
