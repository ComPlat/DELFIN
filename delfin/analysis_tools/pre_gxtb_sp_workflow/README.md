# DELFIN Pre-Screening: `finalensemble.xyz` → g-xTB Opt → ORCA DFT SP

**Standalone, non-invasive workflow module**, suitable for later integration with DELFIN. It does **not** modify the clustering code or an existing DELFIN checkout. Uses Python 3 standard library, Bash, and Slurm.

## Chemistry and selection

1. Read **every** conformer from an ORCA/GOAT multi-XYZ `finalensemble.xyz` (no geometry clustering/deduplication).
2. Optimize all structures independently using **g-xTB** (`xtb --gxtb --opt`, gas phase).
3. Calculate **ωB97X-D4/def2-TZVP RIJCOSX def2/J CPCM(<solvent>) TightSCF** single-point energies using ORCA 6.1.1 on each successfully g-xTB-optimized geometry. `<solvent>` is the solvent of the GOAT run (see [Solvent of the single points](#solvent-of-the-single-points)); a gas-phase GOAT run gives `! wB97X-D4 def2-TZVP RIJCOSX def2/J TightSCF` with no `CPCM(...)`. There is deliberately **no** ORCA `Opt` or `Freq` keyword.
4. Validate termination and geometry, and generate `results/single_point_energies.csv`, `per_conformer_status.csv`, and g-xTB end geometries sorted by the DFT-SP energy (`gxtb_geometries_sorted_by_dft_sp.xyz`). All original zero-based GOAT indices are retained.

**Scientific caveat:** This ranks single-point energies evaluated at **g-xTB minima**, not fully relaxed DFT energies or DFT Gibbs energies; selecting a few candidates for DFT Opt/Freq is a subsequent, separate workflow.

## Solvent of the single points

`prepare` reads the implicit solvent of the GOAT run that produced the ensemble with `delfin/analysis_tools/goat_solvent.py` (`read_goat_solvent`, before the run folder is created) and puts it into the ORCA `!` line as `CPCM(<name>)`. The ORCA CPCM name is translated by `goat_solvent.py` from the existing solvent lists (e.g. `ch2cl2` -> `dichloromethane`); a gas-phase GOAT run puts no `CPCM(...)` into the `!` line and records `sp_solvent` = `gas phase`. For an MLIP GOAT run a matching `mlip_method_provenance.json` wins over the input.

The GOAT input is copied into the run folder as `goat_input.inp`. `settings.json` records `sp_method` (the full `!` line), `sp_solvent` (`CPCM(name)` or `gas phase`) and `solvent_source` (`goat_input`, `goat_input_sha256`, `goat_solvation` as the input spells it e.g. `ALPB(ch2cl2)`, `source`, `source_file`, `note`). `prepare` prints one line, repeated in the run's `README.txt`:

```
Solvent: CPCM(dichloromethane) for the single points, from <file name> (GOAT: ALPB(ch2cl2)); g-xTB in the gas phase.
```

Stops: `prepare` stops with an ERROR **before** creating the run folder — no folder is left and nothing is submitted — when the GOAT input is missing, when the solvent has no ORCA CPCM name (e.g. furan, wet octanol) or when two different solvents are named (`GoatSolventError`). In the dashboard, the buttons are **Re-rank conformers (DFT)** (prepare/submit) and **Load DFT ranking** (report); `results/summary.json` repeats `sp_method`, `sp_solvent`, `gxtb_model` and `solvent_source` from `settings.json` (older run folders without those keys still report).

**Why g-xTB stays in the gas phase** (`--gxtb --opt`, unchanged): measured with the installed g-xTB v2.0.1 (jobs 9443640, 9443649, 9443670, 9443675): `--alpb`/`--gbsa` stop with "No ALPB/GBSA parameters found for the method/solvent"; `--cpcmx` is ignored silently (same energy as gas phase); `--cosmo` runs with correct gradients, but for CH2Cl2 it shifts water by +1.3, methane +1.0, ethanol +1.0 and acetonitrile −2.6 kcal/mol. Raising neutral molecules is unphysical for a continuum, and the sign pattern would distort the conformer ranking, so only the DFT single points carry the solvent.

## On a Slurm cluster

The defaults expect g-xTB v2.0.1 at `~/software/gxtb-v2.0.1/xtb-6.7.1/bin/xtb` and ORCA 6.1.1 at `~/software/orca_6_1_1_linux_x86-64_shared_openmpi418_avx2/orca`; point `--gxtb PATH --orca PATH` at your own installation otherwise.

```bash
# Once this zip has been unpacked on the HPC:
cd ~/DELFIN_pre_gxtb_sp_workflow
python3 prescreen.py prepare \
  --ensemble /path/to/GOAT_run/molecule.finalensemble.xyz \
  --account <your-slurm-account> \
  --submit
```

The script prints a **new unique** `pre_gxtb_sp_*` folder next to the given ensemble. `--submit` immediately queues both arrays and an automatic collector. Omit `--submit` for preparation only. The same scripts work for any positive number of conformers sharing the same atom order (not hardcoded to 34 or 38).

Default charge/multiplicity: `0 1`; override with `--charge N --multiplicity M` if necessary. Paths to binaries can be overridden using `--gxtb PATH --orca PATH`. The Slurm account is taken from `--account`, else from `$SBATCH_ACCOUNT`, else the site's default; the shipped scripts name none.

## Array configuration

| Stage | Slurm | CPU/task | RAM/task | Walltime | Parallelism |
|---|---|---:|---:|---|---|
| g-xTB geometry opt | `ntasks=1` | 4 | 4 GB | 2 h | Entire array; **no `%` limit** |
| ORCA DFT SP | `ntasks=8`, `ntasks-per-node=8`, `cpus-per-task=1` | 8 MPI ranks | 40 GB | 24 h | Entire array; **no `%` limit** |
| Postprocessor | – | 1 | 1 GB | 15 min | 1 |

`%pal nprocs 8` matches `--ntasks=8`; `%maxcore 4000`. ORCA runs by its full binary path without a prepended `srun`/`mpirun`. Compute jobs use node-local scratch and copy results back on exit. A read-only output-log snapshot is attempted before walltime if a job lasts that long. Each job has a lock, separate working directory, exit code and log; no existing run directory is overwritten. A frozen `jobs.<stage>.submission.txt` defines the array bounds.

## Partition choice

The shipped scripts name no partition of their own. At submit time each stage gets the **same partition choice as normal DELFIN jobs**: `delfin/slurm_submit.py`'s `choose_partitions` probes each candidate partition with `sbatch --test-only` against the stage's own resources above, and the submit passes the fitting partitions to `sbatch -p`. SLURM then starts a multi-partition job **wherever it can start first**, so a second fitting partition is a second queue at no cost.

Override with `--partition NAME[,NAME...]` (on `prepare` and on `submit`): that partition is used for all three stages and nothing is probed.

When the probe cannot run (delfin not importable from the standalone script, no candidate partitions configured, or the probe fails), the workflow falls back to `cpu` with a `WARNING` line on stderr naming the stage and the reason. `submission.json` records, per stage, the partition given to `sbatch` and where it came from (`partition_source`: `auto`, `manual` or `fallback`, with the fallback reason in `partition_note`). `settings.json`'s `partition` is the `--partition` value, or `auto`.

The SP array has `afterok:<gxtb-array-job-id>`: it starts only if **all** g-xTB array tasks succeeded. Result collection runs `afterany:<sp-array-job-id>`, writes partial status even if an SP task fails, and returns failure if not all are valid. If the entire g-xTB array does not succeed, the dependent SP jobs remain blocked; run the manual reporter to diagnose:

```bash
python3 prescreen.py report --run-dir /absolute/path/to/pre_gxtb_sp_...
```

## Inspect

```bash
squeue -u "$USER"
sacct -j <gxtb-array-id>,<sp-array-id> -X --array --format=JobID,JobName,State,Elapsed,AllocCPUS,AllocTRES
```

The `submission.json` in the new run directory lists all three job IDs. Once everything has ended:

```bash
cd /path/to/pre_gxtb_sp_...
python3 prescreen.py report --run-dir .
head -n 12 results/single_point_energies.csv
```

`results/single_point_energies.csv` is **0-based GOAT index** and sorted by lowest SP energy; ΔE is in kcal/mol. All original GOAT frames and provenance are copied into the run directory. No cleanup of chemical results is automated.

## Test (without HPC)

```bash
python -m pytest tests/test_the_goat_prescreen_prepares_and_submits.py
```

The test uses fake `xtb`, `orca` and `sbatch` programs. It checks staging (one folder per conformer, original frames and indices kept, the source folder untouched), the refusal of an existing run folder and of a changed atom order, and the three submissions with their array bounds, dependencies and optional account, submitted once only. It does **not** establish the chemistry or the MPI behaviour of ORCA on a cluster.
