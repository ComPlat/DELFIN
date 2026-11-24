# Weddell in DELFIN: how the copy is made and how to refresh it

Weddell is developed in a private workspace as a flat tree of scripts. The
`delfin/weddell/` package in this repository is a **synchronised, cleaned copy** of
that tree. This note records how the copy was produced and how to repeat the
synchronisation at the code freeze without redoing the clean-up by hand.

> **RULE: every Weddell change lands in BOTH places, and logic only through the original.**
> A change of Weddell's logic (detectors, thresholds, the eye, the gates) is
> made in the development tree (and its eye-development branch) and reaches
> `delfin/weddell/` only through `tools/weddell_sync.py` plus a rebase of the
> clean-up commits (below). Detector logic is never changed in the copy alone.
> Changes made directly in the copy are limited to porting: data locations
> through `_config`, packaging, translation, licence hygiene. A port defect
> that would need a logic difference is not fixed in the copy -- it is fixed
> in the original and synchronised.
> `python3 delfin/weddell/tools/weddell_sync.py --source <dev weddell> --check`
> (and `tools/identity_check.py`, which runs the same check first) warns when
> the copy's `SOURCE_COMMIT` is behind the development tree's HEAD for the
> Weddell folder or the folder has uncommitted changes.

## The branch is three layers

1. **Tools** -- `delfin/weddell/tools/weddell_sync.py` (the synchroniser) and
   `delfin/weddell/tools/weddell_public_audit.py` (the scan for private information).
2. **Sync commit** -- the pure output of the synchroniser at the source commit
   recorded in `delfin/weddell/SOURCE_COMMIT`; the list of copied files, renames and
   exclusions is `delfin/weddell/SYNC_MANIFEST.txt`. Nothing in this commit was
   edited by hand.
3. **Clean-up commits** on top -- English comments and docstrings, no private
   information, data locations through `delfin/weddell/_config.py`, README, the
   CLI entry (`delfin weddell`, `delfin-weddell`, `python -m delfin.weddell`),
   packaging (`pyproject.toml`, `MANIFEST.in`) and the tests under
   `tests/test_weddell_*.py` / `tests/test_delfin_weddell_*.py`.

Keeping layer 2 free of manual edits is what makes a refresh cheap: a new sync
commit replaces it, and layer 3 is rebased on top.

## What the synchroniser does (mechanically, idempotently)

* copies `eye.py`, `manifold_gate.py`, `quality_gate.py`, `detectors/*.py`,
  `oracle/*.py` and a short list of `tools/*.py` (see `TOOLS` in the script);
  the remaining tools and all `scorers/` are campaign tooling bound to private
  pools and archives and are not copied;
* leaves out, with a recorded reason (`EXCLUDE`): calibration tables and
  priors derived from licensed crystal structures (`_donor_hyb_bands*.tsv`,
  `_ml_multiple_bond_bands.tsv`, `_hydride_prior.json`, `_ml_prior.json`,
  `_org_bond_prior.json`, `_metal_overlap_floor.json`, `_core_p999_bands.py`,
  `_bond_sig_bands.py`, `_pyramid_env_ceilings.py`, `_torsion_landscape.json`,
  `_torsion_bands.tsv`, `_torsion_sigbands.tsv`, `_torsion_l1.tsv`), one
  detector that needs a crystal-derived binary fragment library
  (`per_element_bond_accuracy.py`) and one oracle module that depends on a
  private helper script (`correct_ccdc_h_positions.py`). Every excluded
  table has a COD-derived counterpart in
  the repository-owned `calibration/` folder (see below);
* renames modules whose file name the repository licence guard refuses
  (`RENAMES`): `_ccdc_utils` -> `_crystal_api_utils`, `calibrate_ccdc` ->
  `calibrate_on_crystals`, `oracle/ccdc_compare` -> `oracle/crystal_compare`,
  `oracle/ccdc_overlay_symmetric` -> `oracle/crystal_overlay_symmetric`,
  `oracle/ccdc_validate` -> `oracle/crystal_validate`,
  `oracle/native_mogul_pool` -> `oracle/native_geometry_analyser_pool`, and
  rewrites every reference to the old names;
* rewrites bare intra-package imports (`import full_verdict`,
  `from find_x import y`) into `from delfin.weddell.detectors import full_verdict`
  / `from delfin.weddell.detectors.find_x import y`, and `import _bond_decollapse`
  into `from delfin.manta import _bond_decollapse`;
* redirects stale `delfin.fffree.*` / `delfin._burnside_groups` imports to
  their `delfin.manta` home;
* drops the one-line `sys.path` bootstraps of the flat layout (self-directory
  inserts, private DELFIN checkout inserts) and the `if ... not in sys.path:`
  headers that guarded them;
* appends `# license-guard: allow` to every `import ccdc` / `from ccdc ...`
  line (the CSD Python API is optional and called only by licence holders);
* rewrites the identifier fragments `ccdc_ref`, `ccdc_fragment`,
  `ccdc_validation` (our own reference-crystal arguments) to a neutral
  spelling, because the repository guard reads them as licensed-data
  references;
* writes `SOURCE_COMMIT` and `SYNC_MANIFEST.txt`, seeds missing
  `__init__.py` files, and removes files it wrote in an earlier run that the
  source no longer has. It never touches `REPO_OWNED` files nor the
  repository-owned folders `calibration/` and `tools/calibration/`
  (`REPO_OWNED_DIRS`).

Everything the synchroniser cannot do mechanically is in the clean-up
commits.

## The calibration layer (repository-owned, not synchronised)

The development tree calibrates its tables on the CSD. The repository ships
the same tables derived from the COD (CC0) instead:

* `calibration/` -- the COD-derived tables, each with a provenance header
  (`# source: COD ...` / `"source": "COD ..."`), `README.md` (corpus,
  generator and parameters per table), `CHECKSUMS` (content checksums of
  both the shipped COD tables and the project's CSD tables, with the
  reproducibility status of each, and the sha256 of the CSD corpus id list)
  and `cod/` (the COD id lists); no CSD refcode list is shipped
  (`tools/calibration/export_csd_corpus.py` rebuilds and verifies the corpus);
* `tools/calibration/` -- the generators: `rebuild_tables.py` runs every
  table from a corpus folder with the recorded parameters,
  `calibrate_core_p999.py`, `bond_sig_bands.py`, `pyramid_env_ceilings.py`
  and `ml_multiple_bond_bands.py` are the generators that do not live in a
  detector's own `calibrate` mode, `compare_tables.py` computes content
  checksums (markers stripped) and diffs;
* `_config.calibration_file()` searches `WEDDELL_CALIBRATION_DIR`, then the
  shipped `calibration/`, then `detectors/` (the historical location).

A CSD rebuild must never be committed: `.gitignore` under `delfin/weddell/`
ignores the output names, the repository licence guard refuses them by name
(`detectors/_*.tsv|json`, `.csd.` infix, `calibration/csd|local|private/`)
and by content (a provenance marker or legacy header naming the CSD, or a
table in `calibration/` without any marker), and
`tools/weddell_public_audit.py` reports the same as `csd_table` hits. When
a detector's table changes upstream, regenerate the COD table with
`rebuild_tables.py --only <table>` and update `CHECKSUMS`.

## Refreshing the copy at the code freeze

```
# 0. in a clean worktree of the move branch
git fetch <backup remote>
git checkout work/2026-10-01-weddell-move

# 1. find the three layers
git log --oneline            # note: <sync> = "Weddell: synchronised tree ...",
                             #       <tools> = its parent, <tip> = HEAD

# 2. new branch from the tools commit, fresh sync on top
git checkout -b work/<date>-weddell-resync <tools>
python3 delfin/weddell/tools/weddell_sync.py --source /path/to/private/weddell
python3 -m compileall -q weddell
git add weddell && git commit -m "Weddell: synchronised tree from the development repository (<new source commit>)"

# 3. rebase the clean-up commits onto the fresh sync
git rebase --onto HEAD <sync> <tip>      # i.e. replay (<sync>, <tip>] here
```

Conflicts arise only in files that changed upstream between the two source
commits AND were edited by the clean-up. For each conflicting hunk the rule is:
take the upstream code, re-apply the clean-up intent (English wording, no
private information, `_config` accessors). `git diff <old source>..<new source>
-- <path of the weddell tree>` in the development repository lists exactly which files
need attention before the rebase starts.

If the sync script itself needs a new rule (a new module name the guard
refuses, a new private helper import), add it to the script in a commit
BEFORE the sync commit, so that the sync commit stays a pure output.

## What must be checked by hand after a refresh

1. `python3 delfin/weddell/tools/weddell_public_audit.py weddell` -- must be clean.
   New German comments, refcodes, register numbers, run labels or paths in
   upstream changes show up here; translate / neutralise them as in the
   clean-up commits. False "refcode" hits on English words go into
   `delfin/weddell/tools/audit_allowlist.txt`.
2. `python3 scripts/license_guard.py --package` -- the repository guard over
   the whole tracked tree.
3. `python3 -m pytest -q tests/test_weddell_*.py tests/test_delfin_weddell_*.py
   tests/test_license_guard.py tests/test_the_manual_every_recipe_runs.py`.
4. `ruff check --select F821,F811,F601,F402,F823 delfin/weddell/`.
5. New files upstream: does any new module import a private helper, read a
   private path or a new calibration table? Extend `EXCLUDE` /
   `EXTERNAL_MODULE_MAP` in the sync script or the `_config` module.
6. New data files upstream (`*.tsv`, `*.json`, baked `_*.py` tables): the
   synchroniser copies only `.py` files, so a baked Python table slips in
   unless it is listed in `EXCLUDE` -- every new table derived from licensed
   crystal structures must be added to `EXCLUDE` first (the audit's
   `csd_table` category and the licence guard catch the ones with a
   CSD header), and a COD-derived counterpart generated into
   `calibration/` with `tools/calibration/rebuild_tables.py --only <table>`
   (add the table to `rebuild_tables.py` if it is new), with `CHECKSUMS`
   updated.
7. `delfin/weddell/README.md`: the detector tables and the command list describe the
   package; update them if the battery or the CLI changed.
8. The eye's verdicts must not change through the move: `tools/identity_check.py`
   (next section) on a sample of a completed reading; and run `delfin weddell
   full` on a few built structures with the private copy and with the
   package and compare the records (the clean-up never touches numbers or
   logic; a difference means a rebase conflict was resolved wrongly).

## At the freeze: the copy replaces the original only after an identity check

Before the copy reads any archive that feeds the paper:

1. **Resync** (section *Refreshing the copy* above); `weddell_sync.py --check`
   must report the copy up to date.
2. **Rebuild the CSD tables** locally, outside the repository:
   `python -m delfin.weddell.tools.calibration.rebuild_tables --corpus <metal crystal folder>
   --organic-corpus <organic crystal folder> --smiles-pool <organic pool> --out ~/weddell_csd_tables
   --source-label "CSD ..."`, then
   `python -m delfin.weddell.tools.calibration.compare_tables verify delfin/weddell/calibration/CHECKSUMS ~/weddell_csd_tables --set csd`.
   The tables marked `subset` / `none` in `CHECKSUMS` do not reproduce from
   the whole corpus; for the identity check the copy must read **the
   original's own table files** (a local folder of links to them, never in
   the repository), otherwise a table difference masks or mimics a port
   difference.
3. **Identity check on the full pool** -- 0 differences required:

   ```
   python -m delfin.weddell.tools.identity_check \
       --original-eye <dev weddell> \
       --rows '<results>/rows_rows_<label>__chunk*.json' \
       --package <results>/eyepkg_<label> \
       --env-from-queue <harness>/QUEUE_DONE.txt --label <label> \
       --stamp <results>/eyever_<label>.json \
       --crystal-dir <crystal folder the original read> --smiles-pool <pool the original read> \
       --champion-history <best-RMSD history the original read> \
       --calibration-dir <folder with the original's tables> \
       --sample 0 --workers 16 --frame-check 50 --out <work folder>
   ```

   `<label>` is a completed reading by the current original instrument (the
   eye files unchanged since its start). The script compares every field of
   every row (the gate fields included) and, with `--frame-check K`, the
   localized findings of `full` on frame 0 of K systems read by both eyes.
   Every difference is classified: sync drift (copy behind -- resync),
   path/config (a location or switch the copy does not receive -- fix the
   port), table (calibration file -- check `WEDDELL_CALIBRATION_DIR`), or
   logic (fix in the original, resync; never in the copy alone).
4. Only then may the copy read paper archives. A second run without
   `--calibration-dir` (shipped COD tables) quantifies how far the public
   default reads differently; that difference is expected and is reported,
   not fixed.

## Decisions that belong to the author (not taken here)

* Thresholds baked into the code as constants were calibrated on licensed
  crystal structures. They ship as numbers (the position of the earlier
  licence architecture); whether individual constants should be re-derived
  from an open corpus (COD) before publication is an author's decision.
* Decided: the excluded CSD-derived tables ship as COD-derived counterparts
  (`calibration/`, generated with the same code and parameters), the CSD
  versions never enter the repository, and a licensee rebuilds them locally
  (`calibration/README.md`, `CHECKSUMS`). The three torsion band TSVs
  (`_torsion_bands.tsv`, `_torsion_sigbands.tsv`, `_torsion_l1.tsv`) are
  generated by `tools/calibration/torsion_band_tables.py` (shipped from the COD
  since the code freeze). Still open: the paired-crystal floor and the
  `calibrate_full` silence proof need a crystal folder of the user's own.
* `detectors/per_element_bond_accuracy.py` and
  `oracle/correct_ccdc_h_positions.py` are not copied (see above); they can
  be added once their private dependencies are replaced.
* The CSD-API modules under `oracle/` ship as optional clients (lazy imports,
  `# license-guard: allow`). The earlier never-ship list of the development
  tree treated them as internal; publishing them as bring-your-own-licence
  clients is the position of the move and should be confirmed against the
  licence text.
* Found by the first identity check (2026-10-02; 500 of 500 rows and 30 of 30
  frame-0 findings identical once the copy read the original's own tables and
  best-RMSD history), both to be decided in the development tree, never in the
  copy alone:
  - `detectors/find_donor_hybridisation.py` imports `_bond_decollapse` by bare
    name; that import never resolves in the development eye, so the detector
    runs its own metal test (Sb and the other elements of its radius table are
    not metals). The sync keeps the import as it is (`EXTERNAL_MODULE_MAP` is
    empty); redirecting it to `delfin.manta` changed `dhyb_*` and
    `donor_hyb_realized` in 19 of 500 systems.
  - The project's `_pyramid_env_ceilings.py` was baked on 2026-07-15 from a
    Walsh dump; the bond classifier of `find_pyramidalization` changed since,
    so a rebuild from the corpus gives 1028 instead of 929 environments and
    today's environment signatures miss part of the old keys. With the
    rebuilt table the copy reads `pyramidal_sp2` differently (`CHECKSUMS`,
    status `dump`).
