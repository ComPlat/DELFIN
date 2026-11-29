# H2b real run — molSimplify bookkeeping (F2a/F2b/F2c)

Real (not test) run of the two task molecules through the DELFIN MOLSIMPLIFY
route, exercising the new per-geometry bookkeeping. Both built successfully
through `delfin.workflows.pipeline.build_smiles_geometry` with converter
`MOLSIMPLIFY`.

## Environment

- Driver interpreter: `/home/qmchem_max/micromamba/envs/delfin-ci/bin/python`
  (DELFIN 1.4.0, RDKit 2026.03.5), run from the worktree root under
  `nice -n 15`.
- Tool interpreter (where molSimplify runs):
  `/home/qmchem_max/micromamba/envs/bench_arch/bin/python`
  (RDKit 2026.03.6, molSimplify present), passed as
  `DELFIN_MOLSIMPLIFY_PYTHON`.
- `DELFIN_EXTERNAL_BUILDER_TIMEOUT=2400`, `DELFIN_EXTERNAL_BUILDER_KEEP=1`
  (so the worker temp dirs and their `result.json` survive for inspection).
- Path: `build_smiles_geometry -> smiles_to_xyz_with -> smiles_to_xyz_molsimplify
  -> build_first_xyz('molsimplify') -> build_frames -> _worker ->
  _run_molsimplify`. `per_geometry` is only surfaced on the error path, so the
  bookkeeping below was read from each worker's `result.json`
  (`scratch/realrun_h2/tmp_<name>/delfin_molsimplify_*/result.json`).

## Results

| | Co complex | Pt complex |
|---|---|---|
| SMILES | `[NH3][Co](Cl)(Cl)([NH3])([NH3])Cl` | `[Pt](Cl)(Cl)([NH3])[NH3]` |
| driver exit | 0 | 0 |
| atoms (start.txt) | 16 | 11 |
| metal coordination number | 6 (octahedral) | 4 (square planar) |
| per_geometry | `oct_ann: "ANN attempt aborted by signal 6"`, `oct: ok`, `tpr: ok` | `sqp: ok`, `thd: ok` |
| n_frames | 2 (oct + tpr) | 2 (sqp + thd) |

The Co octahedral case shows exactly the target behaviour of the fix:

1. The first child for the `oct` geometry (the CN6 first geometry) ran the
   bond-length ANN and was aborted by signal 6 (SIGABRT) — the Keras-2.2 model
   the current Keras cannot load aborting the process. This is recorded as
   `oct_ann: "ANN attempt aborted by signal 6"` (F2a: the signal-death string).
2. The geometry was retried once in a fresh child with `-skipANN: True`, which
   succeeded: `oct: ok`. A zero exit with its xyz stayed a success (F2c), with
   no `-skipANN` on the (absent) retry.
3. The second CN6 geometry `tpr` needed no retry: `tpr: ok`.

The Pt complex is CN4, whose first geometry is square planar (`sqp`); it builds
without an ANN abort, so `per_geometry` carries only `sqp: ok` and `thd: ok`.

Atom counts reconcile with the SMILES: Co complex = 1 Co + 3 N + 9 H + 3 Cl =
16 atoms, metal bonded to 3 N + 3 Cl = 6; Pt complex = 1 Pt + 2 N + 6 H + 2 Cl
= 11 atoms, metal bonded to 2 N + 2 Cl = 4.

## Verification (pytest)

Run with the CI interpreter on the two task-specified files:

- `tests/test_molsimplify_ann_abort_falls_back.py`: **7 passed**
  (signal-death retry, non-zero exit with a partial xyz retried and not used,
  failed retry recorded with exit code + exception, every retry kind leaving
  its `<geo>_ann` record, and a real spawn child that SIGABRTs itself mapping
  to signal 6).
- `tests/test_molsimplify_ann_abort_falls_back.py` +
  `tests/test_rxembed_molassembler_metallogen_are_constructors.py`:
  **1 failed, 48 passed, 14 skipped**.

The single failure is `test_importing_delfin_needs_none_of_them`, which is a
pre-existing host-environment fragility in a test file this change does not
touch: `conftest.child_env` copies `os.environ` (which includes `PYTHONPATH`
when set by the calling shell) and the test also passes `PYTHONPATH=`
explicitly, so `dict(os.environ, PYTHONPATH=..., **child_env)` raises
`TypeError: dict() got multiple values for keyword argument 'PYTHONPATH'`. It
fails identically on the base commit (a45c15161) — it is not a regression from
this change.

## Loop rule

No command failed twice with the same error during this run; nothing was
recorded-and-stopped under the loop rule.

## Artifacts (gitignored scratch, not committed)

- `scratch/realrun_h2/driver.py` — the run script (the only file carrying a
  host path; it lives under gitignored `scratch/`, never in committed code or
  tests).
- `scratch/realrun_h2/{co,pt}/start.txt` — the written geometries (16 and 11
  atoms).
- `scratch/realrun_h2/tmp_{co,pt}/delfin_molsimplify_*/result.json` — the
  authoritative `per_geometry` records quoted above.
