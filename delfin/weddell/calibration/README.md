# Weddell calibration tables

Every file `_*.tsv`, `_*.json` and `_*.py` in this folder (and `cod_coord_q.tsv.gz`) is a calibration
table that one of Weddell's detectors reads at import time. The tables
shipped here are derived from the **Crystallography Open Database** (COD,
<https://www.crystallography.net/cod/>, CC0): the complete set of COD entries
as of **2026-05-21**, cleaned to one complete molecule per entry (metadata
and geometric disorder rejected, no partial occupancy, no clash, metal
present for the metal set / absent for the organic set), giving **117 427
metal-complex structures** and **54 216 organic structures**. The COD ids of
both sets are shipped gzipped in [`cod/`](cod) so that the tables can be
regenerated from the public database.

Every table carries a provenance marker in its header -- `# source: COD ...`
and `# generator: <script> <args>` for a TSV or Python table, the keys
`"source"` and `"generator"` for a JSON table -- and every table was written
by the generators in [`../tools/calibration/`](../tools/calibration) with the
parameters recorded in the marker. `rebuild_tables.py` runs all of them from
a corpus folder in one command; [`CHECKSUMS`](CHECKSUMS) records the content
checksum of every table (markers stripped, so a rebuild with another label
still verifies).

Inside the DELFIN project the same tables were calibrated on the Cambridge
Structural Database (CSD). Those tables are **not** in the repository and
never will be: the licence guard refuses them by name and by marker. A CSD
licensee rebuilds them (see *Rebuilding from the CSD* below) into a folder
outside the repository and sets `WEDDELL_CALIBRATION_DIR`; Weddell then
prefers that folder over the shipped tables, file by file.

## Lookup order

`delfin.weddell._config.calibration_file(name)` searches, in this order:

1. `WEDDELL_CALIBRATION_DIR` (when set) -- the user's own rebuild;
2. this folder -- the shipped COD tables;
3. `delfin/weddell/detectors/` -- the historical location (empty in the
   repository).

A table that is absent everywhere leaves its detector on its built-in default
(covalent radii, VSEPR, bond-order lengths); the detector's record says so
(`source='rule'`). `_config.calibration_source(name)` returns the provenance
of the table a detector uses.

## The tables

| Table | Consumer | Generator (parameters of the shipped file) | What it holds |
|-------|----------|--------------------------------------------|---------------|
| `_ml_prior.json` | `find_ml_bond_length` | `find_ml_bond_length calibrate`, all metal-set ids, `--cap 100000` | metal-ligand bond length band (median, p0.1, p99.9, n) per `metal\|donor\|kind` with `kind = sigma` / `me` (terminal), per period row and per donor kind |
| `_ml_multiple_bond_bands.tsv` | MANTA (terminal M=E seating) | `ml_multiple_bond_bands.py` from `_ml_prior.json`, n >= 50 | terminal M=E lengths and the measured shortening ratio mu(me)/mu(sigma) per pair |
| `_hydride_prior.json` | `find_hydride_donor` | `find_hydride_donor calibrate`, all metal-set ids, `--cap 100000` | M-H and M...B(H) bands per metal, period row and mode |
| `_org_bond_prior.json` | `find_organic_bond_length` | `find_organic_bond_length calibrate`, organic set with a SMILES, `--cap 3000` | organic bond length band per `element pair\|order` (single/double/triple/aromatic) |
| `_donor_hyb_bands.tsv` | `find_donor_hybridisation` | `find_donor_hybridisation --calibrate 60000` (first 60 000 sorted ids) | donor mean sigma-angle band (p0.1 ... p99.9) per `donor element\|partners` |
| `_metal_overlap_floor.json` | `find_metal_atom_overlap`, `find_ml_bond_length` | `find_metal_atom_overlap --ratios` over the whole metal set, `--floors`, n >= 200 | 0.1st percentile of d(M-X)/(r_M + r_X) per element pair and per donor element |
| `_torsion_landscape.json` | `find_torsion` | `find_torsion calibrate`, all metal-set ids, `--cap 100000`, floor 0.004 | populated 10-degree torsion bins per bond type (sp3-sp3, amide, ester) |
| `_core_p999_bands.py` | `whole_system_anomaly` (`DELFIN_CORE_P999=1`) | `calibrate_core_p999.py --sample 40000 --seed 0` | p99.9 stretch / compress band per element pair, p99.9 angle deviation per hybridisation bucket |
| `_bond_sig_bands.py` | `find_env_realism` (`DELFIN_EYE_ENV_REALISM=1`) | `bond_sig_bands.py` over the whole metal set, n >= 200 | p0.1 ... p99.9 bond length band per two-sided atom-signature bin at 7 aggregation levels |
| `_torsion_l1.tsv`, `_torsion_bands.tsv`, `_torsion_sigbands.tsv` | `torsion_band` (`DELFIN_EYE_TORSION_BAND=1`) | `torsion_band_tables.py` over the whole metal set, n >= 200 | pure-single reference length L1 per element pair; torsion deviation quantiles (p0.1 ... p99.9) per coarse bin and per local signature |
| `_pyramid_env_ceilings.py` | `find_graph_geometry`, `full_verdict` | `pyramid_env_ceilings.py` over the whole metal set, n >= 100, floor 8 deg, p99.9 (method `lower`) | Walsh-angle ceiling per sp2 environment signature |
| `_cshm_bands.json` | `metric_coord_shape` (the `core_coord` finding of `whole_system_anomaly`) | `cshm_bands.py`, 15 000 structures of the metal set drawn with seed 0 (measured 2026-05-21) | CShM p1 ... p99 per (CN, best-fit shape); flags a metal beyond the p99 of its shape. Not CSD-calibrated in the project either: the paper's judge read these values |
| `cod_coord_q.tsv.gz` | `cod_coord_likelihood` (`WEDDELL2_COD_LIKELIHOOD=1`; a score for SORT FRAMES and the funnel, never a hard finding) | `python -m delfin.crystaltables.cod_coord_build` over the metal set without the COD ids ending in 0 (104 136 structures read), defaults (N >= 20 kept); the line `cod_coord_likelihood.P999` = 10.9905 from `cod_coord_threshold` on the same set (20 % of the formula families held out of the table it reads) | gzipped text (spec cod_coord_v1): per internal-coordinate key (ML, LML, MDX, B, A, T at several key levels) the surprise s = -ln q at every bin centre, in whole thousandths; 18 594 keys, 7 777 820 values, 5.54 MB; file sha256 `1291879ebb13e31121d133b6a743d5f702d3ef9cf03182afe269dacabb92bd65` |
| `_embedded_bands.json` | detectors that keep crystal statistics in their code (`too_short_bonds`, `whole_system_anomaly`, `conjugated_torsion`, `full_verdict`, `find_h_anomaly`, `find_xh_integrity`, `find_donor_h_toward_metal`, `find_methyl_angle_quality`, `metal_bond_asymmetry`, `find_coord_angle_rmsd`, `ring_piercing`, `metric_two_coord_angle`), read only with `WEDDELL_COD_RECAL` (`1` = all, or a comma list of families `bond,torsion,angle,h,ml,rest` or table names) | `python -m delfin.crystaltables.generators.weddell_embedded build --part calib --exclude-suffix 0` over the metal set (ids ending in 0 never read, a fixed fifth held out for testing) | soft bands: the same percentiles the built-in numbers were measured with; hard thresholds: a crystal quota (at most 0.1 % of the corpus crystals carrying the quantity flagged), taken only where it is looser than the built-in number (`--hard-rule loosen-only`, for every table of a hard check); amide/ester twists and amide/ester/aryl-nitro jags keep the built-in window; per key the observation count; keys under the table's minimum are listed as `thin`, kept built-in numbers as `keep`. The reader applies the same limits again: a missing, thin or kept key keeps the built-in number, no hard threshold moves tighter, and a malformed table or an unknown `format` keeps every built-in number (with a warning). Each table is also the crystal-tables slot `cod_recal.<table>` (an override file `embedded/cod_recal.<table>.tsv` replaces or extends it, `--tsv-out` writes them; `docs/crystal_tables.md`) |

The three torsion band TSVs were first made by a shell pipeline of the
development tree; `tools/calibration/torsion_band_tables.py` rebuilds them
with the measurement of `torsion_band.py` itself (`CHECKSUMS` records how far
the rebuild reproduces the first tables). The superseded donor-band variants of the development tree are not
shipped either.

## Regenerating the COD tables

```bash
# the COD export: one complete molecule per entry as <id>.xyz, ids as in cod/*.ids.gz
python -m delfin.weddell.tools.calibration.rebuild_tables \
    --corpus /path/to/cod_metal_xyz --organic-corpus /path/to/cod_organic_xyz \
    --smiles-pool /path/to/cod_organic_ids_and_smiles.txt \
    --out /tmp/weddell_cod --source-label "COD <date> (Crystallography Open Database, CC0; ...)" --workers 16
python -m delfin.weddell.tools.calibration.compare_tables verify delfin/weddell/calibration/CHECKSUMS /tmp/weddell_cod
```

`compare_tables.py sum FILE` prints the content checksum of one table,
`compare_tables.py diff A B` the unified diff of two tables with the markers
stripped (a baked band module is compared row by row).

## Rebuilding from the CSD

A CSD licensee reproduces the project's CSD-calibrated tables with the same
generators:

1. export the CSD to one single-complex `<refcode>.xyz` per structure with
   `tools/calibration/export_csd_corpus.py --out-dir DIR --verify`, run with
   the CSD Python API interpreter (the project's cleaning: the largest
   metal-containing component, disorder and partial occupancy rejected,
   carbon required, 5-500 atoms, no clash); it writes the sorted id list
   `DIR/corpus.ids` and compares its sha256 with the corpus line of
   `CHECKSUMS` (the project's run: 307 370 refcodes, CSD 2026.1); no refcode
   is distributed;
2. run `rebuild_tables.py` as above with `--corpus` pointing at that export,
   `--source-label "CSD <version> ..."` and `--out` OUTSIDE the repository
   (e.g. `~/weddell_csd_tables`); `--ids-dir` may point at a folder of
   `<table>.ids` lists when a table should be derived from a subset;
3. `compare_tables.py verify CHECKSUMS ~/weddell_csd_tables` compares the
   content checksums with the project's CSD tables (see `CHECKSUMS` for which
   tables reproduce exactly, which nearly, and which were derived from an
   input subset that was not archived);
4. `export WEDDELL_CALIBRATION_DIR=~/weddell_csd_tables`.
5. the statistics embedded in the detectors' code (`_embedded_bands.json`, read
   with `WEDDELL_COD_RECAL`) come from their own generator:
   `python -m delfin.crystaltables.generators.weddell_embedded build --corpus DIR
   --source "CSD <version> ..." --part all --workers 32 --out ~/weddell_csd_tables/_embedded_bands.json`
   (it refuses a CSD source label with an output inside the repository).

`.gitignore` in `delfin/weddell/` and the repository licence guard make sure
such a rebuild cannot be committed: output names in `detectors/`, a `.csd.`
infix and `calibration/csd|local|private/` are refused by path, and any table
whose marker or header names the CSD -- or any table in this folder without a
marker -- is refused by content.
