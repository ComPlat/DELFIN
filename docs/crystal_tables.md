# Crystal tables: one folder for every crystal-derived table

MANTA, WEDDELL and the ranking of an ensemble read numbers that were measured
on crystal structures: bond-valence targets, realism bands, WEDDELL's
calibration bands, and how often each arrangement of the donors occurs in
crystals. DELFIN ships these tables built from the **Crystallography Open
Database** (COD, CC0). Inside the project the same tables were also built from
the **Cambridge Structural Database** (CSD).

> **Licence.** CSD-derived tables are for CSD licence holders only and must
> never be published or committed. Hand a CSD folder only to colleagues who
> hold a CSD licence themselves.

## Where the folder goes

```
~/.delfin/crystal_tables/          (the default; or any folder named by DELFIN_CRYSTAL_TABLES_DIR)
    manta/      MANTA and MANTA2 tables   frame_realism.json, ml_targets_bv.tsv, mc_len.tsv, theta.tsv,
                                          arom_ratio.tsv, chelate_fold.tsv, ligand_swing.tsv,
                                          ml_me_bands.tsv, bond_bands.tsv, angle_bands.tsv,
                                          md_bands.tsv, dmd_bands.tsv
    weddell/    WEDDELL's calibration tables, with the names of delfin/weddell/calibration
                (_ml_prior.json, _bond_sig_bands.py, _pyramid_env_ceilings.py, ...)
    ranking/    crystal_frequency.tsv     the crystal-frequency table of the R2 ranking
    MANIFEST.json                         written by the build: source, CSD version, date, checksums
```

Every subfolder and every file is optional: a table that is not in the folder
comes from the next place in the order below.

**Which table a run reads**, per table, first hit wins:

1. its own environment variable, for example `DELFIN_FRAME_REALISM_TABLE`,
   `DELFIN_FFFREE_ML_TARGETS_BV_TABLE`, `WEDDELL_CALIBRATION_DIR` or
   `DELFIN_RANKING_TABLE` (an explicit variable always wins);
2. the file in the folder: `DELFIN_CRYSTAL_TABLES_DIR` when set, else
   `~/.delfin/crystal_tables` when it exists;
3. the shipped COD table. For the MANTA tables DELFIN does not ship, there is
   no table, and the reader keeps its built-in rule.

`DELFIN_CRYSTAL_TABLES_DIR=none` switches the folder off.

Without a folder and without the variables, DELFIN reads exactly what it read
before the folder existed: MANTA and WEDDELL output is byte-identical. The
folder works by setting the same variables when `delfin` is imported, and only
the ones that are not set. A run with a folder is therefore the same run as a
run with the variables pointing at the folder's files. Tests prove both
(`tests/test_crystal_tables_folder.py`).

The weddell/ subfolder is searched file by file before the shipped COD folder,
exactly as `WEDDELL_CALIBRATION_DIR` is.

## Commands

```bash
delfin crystal-tables status                 # which table every slot uses: folder, variable or shipped COD
delfin crystal-tables verify ~/csd_tables    # is every table one of the published tables?
delfin crystal-tables install ~/csd_tables   # verify, then copy to ~/.delfin/crystal_tables
delfin crystal-tables build --csd-export ~/csd_export --out ~/csd_tables \
    --source-label "CSD 2026.1 export" --csd-version 2026.1 --workers 16
```

**status** lists every table with its source:
- `folder`: the crystal-tables folder;
- `env`: an explicit variable;
- `shipped`: DELFIN's COD table;
- `none`: no table.

It also shows the path, the table's provenance marker and its content
checksum. `--json` prints the same as JSON.

**verify DIR** computes the content checksum of every table in the folder and
compares it with the published checksums. The content checksum leaves out the
provenance markers, as WEDDELL's `compare_tables` does.

The published checksums are:
- the project's CSD tables: `delfin/crystaltables/CHECKSUMS` for manta/ and
  ranking/, and `delfin/weddell/calibration/CHECKSUMS` for weddell/;
- DELFIN's shipped COD tables.

The project's CSD ranking table was built from an export of 307 369 of the
307 370 refcodes of the WEDDELL corpus (one file was taken out after an anomaly
check). A fresh export of the same CSD release can therefore move single rows
of a rebuilt ranking table, and its checksum then differs from the published
one; the table is still a correct table of that export.

With a `MANIFEST.json`, verify also checks that every file still has the bytes
the build wrote.

Exit 0 means that every table is a published one, and readings with this folder
match the project's readings. For a colleague who got the folder from the
user, that is the check to run.

**install DIR** runs verify, then copies the folder to `~/.delfin/crystal_tables`
(`--to` another place, `--force` to replace an existing folder or to install
one that does not verify).

**build** makes a folder from your own CSD export. It reuses the existing
generators:

| step | command it runs | output |
|---|---|---|
| export (only with `--csd-python` and no `corpus.ids` yet) | `delfin.weddell.tools.calibration.export_csd_corpus --verify`, under the CSD Python API interpreter | `<refcode>.xyz` per structure |
| weddell | `delfin.weddell.tools.calibration.rebuild_tables` | weddell/ |
| manta (with `--pairs id;SMILES`) | `tools/derive_ml_targets.py records-pairs` + `table --fit` | manta/ml_targets_bv.tsv |
| ranking | `delfin.crystaltables.ranking_build` | ranking/crystal_frequency.tsv |

The build also writes `MANIFEST.json`. It holds:
- the source label, the CSD version, the date, and the DELFIN version and commit;
- for every file: the byte checksum, the content checksum, the provenance
  marker and the table version.

Options:
- `--only weddell,manta,ranking` builds a subset;
- `--exclude` takes `id;SMILES` files of held-out systems;
- `--dry-run` prints the commands without running them.

The build refuses an output folder inside the DELFIN repository.

The other manta/ tables (frame_realism.json, chelate_fold.tsv, ...) have no
generator in DELFIN. A licence holder copies them from a licensed colleague's
folder, and verify checks them.

## Exporting the CSD

The export runs under the interpreter of the CSD Python API (bring your own
licence). It keeps one complete complex per refcode, the project's cleaning:

```bash
<CSD install>/ccdc-software/csd-python-api/run_csd_python_api \
    -m delfin.weddell.tools.calibration.export_csd_corpus --out-dir ~/csd_export --verify
```

`--verify` compares the exported id list with the sha256 of the project's
corpus (CSD 2026.1, 307 370 refcodes); no refcode is distributed. The same
export feeds every step of `build`. Alternatively, pass `--csd-python` to
`build`, and it exports first.

## The ranking table (R2)

`ranking/crystal_frequency.tsv` counts, per coordination pattern
(`metal|CN|denticity:donor elements,...`), how often each arrangement of the
donors occurs in crystals. An arrangement is the polyhedron, the donor at every
vertex and the vertices of every chelate, canonical under rotations and the
mirror.

Both keys are read from each crystal the way WEDDELL reads a crystal
(`delfin.crystaltables.ranking_build`). DELFIN ships the COD table:
- `delfin/crystaltables/data/crystal_frequency_cod.tsv`;
- 117 427 COD complexes, one-metal structures only;
- every evaluation-set family excluded by heavy-atom formula;
- one count per formula, pattern and arrangement;
- 14 575 patterns.

`delfin.crystaltables.ranking.load_ranking_table()` loads the table in use, and
`order_key()` gives the R2 sort key of a frame: (hard finding, -frequency, not
clean, emitted index). Without a hard finding this is the evaluation's order. A
pattern without a row orders its frames as R1 (clean first, then emitted
order); that fall-back is per system.

The WEDDELL selection of the constructor funnel reads this table
(`SELECTION_RANKING=CRYSTAL`, the default; docs/CONSTRUCTOR_FUNNEL.md):
1. the table comes from `DELFIN_RANKING_TABLE`, else the folder's
   `ranking/crystal_frequency.tsv`, else the shipped COD table; only with none
   of them does the run fall back to `CLEAN`;
2. the keys of the built frames come from `ranking_build.rk_frame_keys`, the
   definition that reads the crystals of the table. The selection runs it in a
   child process under the `paper_2026` judge configuration, so the run's own
   environment is not touched;
3. `SELECT/selection_report.json` records, under `crystal_ranking`:
   - the table (origin, path, source, key version);
   - its content checksum next to the shipped table's (`same_as_shipped`);
   - the system's pattern and its row support;
   - every frame's arrangement and crystal frequency.

MANTA and WEDDELL themselves still read nothing of it.

Measured on dev2k (family-disjoint held-out split, n = 748; first frame =
crystal isomer):

| tool set | R1 (no table) | R2, COD table | R2, CSD table built here | R2, project's CSD table |
|---|---|---|---|---|
| rxembed | 44.9 % | 55.4 % | 59.9 % | 61.7 % |
| MANTA2 | 43.9 % | 53.4 % | 57.9 % | 58.9 % |
| Molassembler | 27.8 % | 53.0 % | 59.3 % | 61.7 % |
| MANTA2 + Molassembler | 45.7 % | 56.0 % | 61.4 % | 62.6 % |

- The COD table keeps about 60 % of the CSD gain.
- The rest is coverage: 29 % of the held-out patterns have no COD row (CSD: 13 %),
  mostly CN 5 to 8 and hapto. Where a pattern has a row, the most frequent
  arrangement is the crystal's about as often for both tables.
- "CSD table built here" is what `delfin crystal-tables build` makes from a CSD
  export (with the same exclusions as the COD table); it stays within 1 to 2.5
  points of the project's CSD table, so the gap of the COD table is the size of
  the corpus, not the way the table is read.
- "First frame clean" and "clean with every M-L within 0.05 A" do not depend on
  the table.

The selection itself, run on the same held-out frames with the same WEDDELL
readings (the table from `selection_table()`, the keys from the key child):
- with the readings as the evaluation used them, it gives every number of
  the COD and R1 columns to the decimal, system by system;
- the arrangement keys read in code give the same crystal frequency for
  99.96 to 100 % of the frames, and no first frame changes its label;
- as shipped, with its hard gate, it gives 55.8 % (MANTA2 + Molassembler),
  55.1 % (rxembed), 53.2 % (MANTA2) and 52.2 % (Molassembler). The gate drops
  the evaluation's first frame when it carries a hard WEDDELL finding, and a
  frame the evaluation ranked lower only for a probe class ties as clean.
  Those two causes explain every system that differs (1 to 13 of 661 per tool
  set).

## Which tables a result used

A result records its tables:
- `delfin-manta` writes them into its `manifest.json` (key `crystal_tables`);
- the WEDDELL judge of the dashboard and the agent puts them into its record
  (`delfin.common.weddell_judge.judge_xyz`).

The record has the folder (as `~/...`) and, for every table, `shipped`, `none`,
`folder:<content checksum>` or `env:<content checksum>`.

`delfin weddell` itself is unchanged. Run `delfin crystal-tables status --json`
next to it to record its tables.

## Guards

- `.gitignore` ignores every folder named `crystal_tables` (also
  `*_crystal_tables/` and `crystal_tables_*/`) and `.delfin/`.
- `scripts/license_guard.py` refuses the same paths in a commit.
- The guard also checks the shipped tables under `delfin/crystaltables/data/`
  like WEDDELL's calibration tables. Each needs a `# source:` marker, and the
  marker must not name the CSD.
