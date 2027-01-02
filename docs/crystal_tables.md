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
provenance markers, as WEDDELL's `compare_tables` does. A slot whose name
starts with `+` (a scalar variable, no file) has no folder file and can never
be part of the manifest walk — `verify` covers the file slots only.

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

## The per-coordinate crystal likelihood (WEDDELL2_COD_LIKELIHOOD)

With `WEDDELL2_COD_LIKELIHOOD=1` WEDDELL scores every internal coordinate of
a frame (metal-ligand bonds, angles at the metal, bonds, angles, torsions)
against how often crystals show that value, and sums how far the frame lies
beyond the line (the p99.9 of the crystals' worst coordinate). The score
sorts SORT FRAMES and the funnel after the hard verdict; it never adds a hard
finding. The two orders use it when the readings carry it, that is when the
judge that read the frames ran with the switch (its configuration or the
environment it inherited); the environment of the process that sorts plays no
part. In the funnel the score may reorder isomers, but never below a floor:
the first half of the shortlist (`SELECTION_TOP_K` x 0.5, at least 1) is the
frames the order without the score would hand to GUPPY first, and the score
fills the other places (`CODLIK_FLOOR_SHARE` in
`delfin/workflows/selection.py`). No energy exists where the shortlist is cut
(GUPPY's xTB runs after it), so the floor is today's order, not an energy.
Off (the default), nothing is read, and a result's record of its tables
lists neither the table nor its line (the line only when you override it).

`WEDDELL2_FINE_ORDER=1` (default off) reads the same table and the same rows
for a second number: F, the mean surprise over all internal coordinates of a
frame (about 1 on a crystal). Every reading then carries
`cod_fine = [F, F_met, max_s, n]`, and both orders use it after the score:
SORT FRAMES after the sort number with a dead zone (a gate score up to 0.087,
the 95th percentile of clean COD dev crystals, counts as 0), the funnel before
the tool preference. The floor above stays as it is: it compares against the
order without the score and without F. Replace the table and F follows it.
With F on, a result's record of its tables names this table even without the
likelihood (the line only when the likelihood is on or you override it), so a
cached reading is never served after the table changed.

DELFIN ships the table built from COD (CC0) as
`delfin/weddell/calibration/cod_coord_q.tsv.gz`: gzipped text with a
`# source:` / `# generator:` / `# meta:` header and one row per key (key, N,
the surprise s at every bin centre in whole thousandths). The first table
found wins:

1. the file named by `WEDDELL2_COD_COORD_TABLE` (`none` switches the table off:
   the switch then judges nothing and changes no order);
2. `weddell/cod_coord_q.tsv.gz`, else `weddell/cod_coord_q.npz`, in the
   crystal-tables folder (`DELFIN_CRYSTAL_TABLES_DIR=none` switches only the
   folder off);
3. the same names in `WEDDELL_CALIBRATION_DIR`;
4. the shipped COD table.

The register (`delfin.crystaltables.resolve_cod_coord`) and the scorer use
this one lookup, so a result records the table it really read: `folder:` or
`env:` with the content checksum for a table of your own (npz or text),
`shipped` only for the COD table in the package.

What the scorer does with what it finds:

- a coordinate whose key (at every level of its key hierarchy) is missing from
  the table, or has fewer than `nmin_backoff` crystals, is **unjudged**: it
  adds nothing to the score and is counted in `unjudged`; a table without
  metal keys therefore judges only the organic coordinates;
- a frame with a NaN or infinite coordinate is not judged (score `None`);
- a file that cannot be read or lacks what the scorer needs (the grid of one
  of the six coordinate types, `nmin_backoff`, arrays that match its keys)
  gives one loud warning per process, and its failed load is remembered:
  every frame stays unjudged (score `None`) until the file is replaced;
- a table of another spec than `cod_coord_v1` stops the verdict with an error:
  a wrong statistic is never read silently.

Build a table from COD, or from a CSD export (several folders are pooled:
extend; one CSD folder alone: replace; `--exclude` drops formula families).
A name ending in `.tsv.gz` gives the text format; any other name an npz.
s is stored as uint16 in steps of 1/1000 (about 1/20 000 of the line);
`--float` keeps float32 (npz only). The reader takes all of these, and npz
tables without a format field (float, written before the field existed):

```bash
python -m delfin.crystaltables.cod_coord_build COD_XYZ_DIR OUT_TABLE.tsv.gz --workers 16
python -m delfin.crystaltables.cod_coord_build CSD_EXPORT_DIR COD_XYZ_DIR OUT_TABLE --source "CSD 2026.1"
```

A table built from CSD data is licensed data: keep it outside the repository.
The builder never reads a file whose COD id (its leading digits) ends in 0:
those are the held-back lockbox, left out with a count on stderr.

The line is the embedded constant `cod_coord_likelihood.P999`. Its generator
holds 20 % of the formula families out, builds the table from the rest and
writes the p99.9 measured on the held-out crystals:

```bash
python -m delfin.weddell.tools.calibration.cod_coord_threshold COD_XYZ_DIR --tsv-out FILE
```

Install `FILE` as `embedded/cod_coord_likelihood.P999.tsv` (or point
`DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999` at it) next to a table built from the
same corpus.

What was used for the shipped table and its line (all COD, CC0):

- the corpus: the curated clean COD metal set without every COD id ending in 0
  (those are a held-back lockbox and never read), 105 691 files, 104 136
  structures read (the others have no metal or more than 400 atoms);
- the table: the whole corpus, 18 594 keys, 7 777 820 values, 5 537 750 bytes
  (5.28 MiB compressed, 38.7 MB unpacked; the wheel grows by 5.54 MB, +29 %),
  file sha256 `1291879ebb13e31121d133b6a743d5f702d3ef9cf03182afe269dacabb92bd65`;
- the line, 10.9905: `cod_coord_threshold` with its defaults on the same corpus,
  so the line is read on 21 190 crystals of 15 838 formula families that the
  table it reads had never seen (22 crystals beyond it). The shipped table
  holds those families too; the line is not read against it;
- for the measurements of the switch, a further table and line were built the
  same way with every formula family of the evaluation set left out of table
  and calibration (line 10.9421); they are not shipped.

## Which tables a result used

A result records its tables:
- `delfin-manta` writes them into its `manifest.json` (key `crystal_tables`);
- the WEDDELL judge of the dashboard and the agent puts them into its record
  (`delfin.common.weddell_judge.judge_xyz`).

The record has the folder (as `~/...`) and, for every table, `shipped`, `none`,
`folder:<content checksum>` or `env:<content checksum>`.

### The summary

Since the register knows every WEDDELL calibration file as its own slot,
the record also carries a compact `summary`:

```json
"summary": {"source": "COD", "mode": null, "slots_from_folder": 0}
```

- `source`: `COD` when no table comes from a folder or a variable (the
  default); otherwise the corpus the overrides name: `CSD <version>` when the
  MANIFEST records a CSD version, else the `# source:` label of the override
  files (one label: that label; several: `mixed`). `mixed` also when some
  slots resolve into the folder and others still reach the shipped tables.
  An embedded or a `manta/` override counts like a calibration file: the
  summary never says `COD` while a CSD-labelled override is active.
- `mode`: the mode each override was really read with: an embedded dict's
  own mode (below), `replace` for a file table (a folder or variable file
  replaces the shipped file as a whole; nothing merges file tables row by
  row). One mode, or `mixed` with `modes` counting each; `null` when nothing
  is overridden.
- `slots_from_folder`: how many slots resolve into the user folder.

The `+` slots (a variable naming a file, such as `COD_FRAGMENT_INDEX`,
`COD_FRAGMENT_SQLITE` or `DELFIN_FRAGMENT_LIB`, or holding a value) are
recorded by size and modification time, never read whole: a fragment index
can be hundreds of MB. They count as an override of the COD tables only
when the first 8 KB of the file carry a `source` marker (`# source: ...` or
a JSON `"source": "..."`) that does not start with `COD`, or when the
variable is a `CRYSTAL_*` one (`CRYSTAL_FRAGMENT_INDEX`,
`CRYSTAL_FRAGMENT_SQLITE`: the user's own corpus by definition). Pointing
`COD_FRAGMENT_INDEX` at the COD index therefore leaves the summary `COD`; a
licensee's index without a marker in its head is not seen by the summary
(its size and time still change the record, so a judge cache notices it).

`delfin crystal-tables status` prints the same line, so the CLI and the
verdict cannot disagree about where the tables came from. Every slot also
says its `kind` (`file`, `weddell_file`, or `embedded` — the scalar
variables), its `merge_key` (the column or JSON path identifying one row)
and its `generator` (the COD-side tool that produced the shipped table;
`csd` names the builder for a CSD export, `None` when none exists yet).

`delfin weddell` itself is unchanged. Run `delfin crystal-tables status --json`
next to it to record its tables.

## Guards

- `.gitignore` ignores every folder named `crystal_tables` (also
  `*_crystal_tables/` and `crystal_tables_*/`) and `.delfin/`.
- `scripts/license_guard.py` refuses the same paths in a commit.
- The guard also checks the shipped tables under `delfin/crystaltables/data/`
  like WEDDELL's calibration tables. Each needs a `# source:` marker, and the
  marker must not name the CSD.


## Embedded constants (crystaltables.table)

COD-derived constants in the code (tolerances, band values, prior targets)
are read through `crystaltables.table(name, default, generator, source)`.
Without an override the call returns exactly the default object —
byte-identical by construction. Each call registers an `embedded` slot.
The register also ships the static list of every embedded slot
(`delfin/crystaltables/_embedded_slots.py`, regenerated with
`python -m delfin.crystaltables.cli slot-list --write`; a test holds it
against the registry), so `delfin crystal-tables status` and the provenance
record know every slot without importing a detector — the judge and the
MANTA CLI record an installed override even though they import none.

Two override routes, both keyed `key<TAB>value` in the shape of the default
(a scalar constant takes one row with the key `value`, a dict one row per
key):

- a file `~/.delfin/crystal_tables/embedded/<name>.tsv`;
- an environment variable `DELFIN_TABLE_<NAME>` holding the file path. The
  name keeps the constant's dots (`DELFIN_TABLE_FIND_ANGLE_REALISM._P3_CUT`),
  which bash cannot `export`; the shell-safe spelling with every dot as an
  underscore (`DELFIN_TABLE_FIND_ANGLE_REALISM__P3_CUT`) is accepted too (the
  exact name wins when both are set).

How a dict file relates to the default is its mode — the file's own
`# mode:` line, else its entry in the folder's MANIFEST.json, else the
MANIFEST's `mode` key (a folder default for `embedded/` files, written by
hand: `build` writes file tables only and refuses `--mode extend`), else
`replace`:

- `replace`: the file's rows are the table; every key of the default must
  be present (a missing row is refused, never dropped in silence);
- `extend`: the default's rows with the file's on top; a partial file keeps
  every row it does not name.

In both modes a row the default lacks is added (a CSD table knows more
element pairs). A table whose reader looks element pairs up in sorted
order (the aromatic targets, the bond floors, the conjugation cuts) refuses
a new pair written the other way round and names the spelling it reads
(`Se-As` is refused: write `As-Se`). A scalar or a band (tuple) reads the
same in both modes. The build records each file's mode in MANIFEST.json,
`verify` checks that every `embedded/` file names a known slot, and the
provenance record lists the mode of each override (`modes`).

A malformed or incomplete file raises `TableOverrideError`, naming the slot,
the file and the problem; an integer constant refuses a fraction rather than
truncating it. The WEDDELL readings (`eye.full`, `eye.coverage`, the per-frame
runner) and the MANTA build child read every installed override first
(`crystaltables.check_overrides`), so a broken file stops the run instead of
switching a detector off; a file under `embedded/` that names no slot is
refused too. Without an override that check does nothing.

This is on purpose, and it stops every reading, not only the detector
concerned: an unknown `DELFIN_TABLE_*` variable (a typo, or a slot renamed
since the variable was set) and an orphan file under `embedded/` (left over
after a slot rename or from another DELFIN version) both raise
`TableOverrideError` at the start of each WEDDELL reading and MANTA build,
because an override that nothing reads would otherwise look installed while
the default answers. To fix it: run `delfin crystal-tables status` (it lists
every slot name and reports the problem), then rename the file or the
variable to the slot's current name, or remove it (`unset` the variable,
move the file out of `embedded/`).

`delfin crystal-tables export-defaults DIR` writes every embedded default as
its TSV file: the exact format an override needs. The generators write only
what they measured, to the folder they are given, labelled with the corpus
they measured (`--source-label`), under `# mode: extend`:
`find_angle_realism calibrate --tsv-out DIR` (the four per-element cut
tables), `find_donor_h_toward_metal --calibrate DIR --tsv-out OUT`
(`FOLD_DEG`, the p0.1 of the crystal M-X-H angles; `SEVERE_DEG` has no
percentile definition and no generator), `find_coord_angle_rmsd --calibrate
DIR --tsv-out OUT` (the per-shape p95 for the shapes `PER_SHAPE_FLAG` knows)
and `find_lone_pair_coordination DIR --calibrate --tsv-out OUT` (the measured
basis of `_SUM3_THR`, to review before installing).

The inter-ligand pair factor keeps its explicit variable first:
`DELFIN_FFFREE_INTERLIG_PAIR_FACTOR` beats the slot `interlig_pair_factor`,
whose file beats the shipped 0.70.

### Detector statistics measured on the CSD (source `CSD-legacy`)

Many WEDDELL detector thresholds and bands, and three MANTA values, were
measured on the project's CSD corpus before the COD tables existed. They keep
their values and go through the same `table()` call with the source label
`CSD-legacy`, so a licence holder can replace each of them like any other
embedded constant. Their shapes in an override file:

- a number: one row `value<TAB>x`;
- a band (a tuple): one row `value<TAB>a b` (space- or comma-separated);
- a dict of numbers: one row per key, `key<TAB>x` (a pair key `(A, B)` is
  written `A-B`);
- a dict of bands: one row per key with one tab-separated field per value of
  that key's band, `key<TAB>a<TAB>b` (a key whose default is a plain number
  takes one field).

The export writes every slot in exactly the shape it reads back, and a folder
holding the unedited export changes no value. The record counts the
`CSD-legacy` defaults a reading still uses in `csd_legacy_defaults`; each such
slot is recorded as `default:CSD-legacy` (`default:COD` for a COD constant),
an overridden one as `folder:<checksum>` or `env:<checksum>`. The count covers
every slot of the static list, whatever the reading's process imported.

### The same statistics re-measured on the COD (`WEDDELL_COD_RECAL`, slots `cod_recal.<table>`)

`delfin/weddell/calibration/_embedded_bands.json` holds twelve detectors'
embedded statistics measured with the same rules on the COD (generator
`python -m delfin.crystaltables.generators.weddell_embedded build`). The
detectors use them only with `WEDDELL_COD_RECAL` on (the best judge sets
`ml,rest,torsion,angle,h`); without it every detector keeps its own numbers.
Each table of the document is the embedded slot `cod_recal.<table>`, source
`COD`, whose default is the shipped COD table (for example
`cod_recal.conj_type_thr`, a dict per conjugation type;
`cod_recal.too_short_floors`, pairs written `A-B` in sorted order;
`cod_recal.mco_lo`, one row `value`). The document itself is the WEDDELL
calibration-file slot `weddell/_embedded_bands.json`. A licence holder swaps
them in two ways:

- the whole document: `weddell_embedded build --corpus <CSD export> --source
  "CSD <version> ..." --out <folder>/weddell/_embedded_bands.json` (also run by
  `delfin crystal-tables build` through `rebuild_tables`); it replaces the COD
  document, and a table it lacks keeps the detector's own numbers;
- single tables or rows: `--tsv-out <folder>/embedded` writes each table with
  values as `cod_recal.<table>.tsv` under `# mode: extend`; its rows go on top
  of the document in use, every other row stays. This is the mode for a CSD
  table with fewer keys than the COD one. A hand-written `# mode: replace` file
  must name every key of the COD default (the slot's default), otherwise it
  raises `TableOverrideError`; a complete one is the table, whichever document
  is in use.

The reader applies its limits to an override as to the COD table: no hard
threshold moves tighter than the detector's own number, and the amide/ester
twists and amide/ester/aryl-nitro kinks keep theirs. A value that is not a
finite positive number, a pair in the wrong order or a single-value row not
named `value` raises `TableOverrideError` (also from `check_overrides`); a
malformed document keeps the detectors' numbers and is named in the record
(`cod_recal.fallback`).
