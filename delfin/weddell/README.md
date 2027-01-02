<p align="center">
  <img src="../logo/WEDDELL_readme_demo.gif" alt="Weddell logo animation" width="820">
</p>

<p align="center">
  <a href="../../LICENSE"><img src="https://img.shields.io/badge/License-LGPL--3.0--or--later-blue.svg?style=for-the-badge" alt="License"></a>
  <img src="https://img.shields.io/badge/data-license--clean-success.svg?style=for-the-badge" alt="License-clean">
  <img src="https://img.shields.io/badge/verdict-reference--free%20core-blue.svg?style=for-the-badge" alt="Reference-free core">
  <img src="https://img.shields.io/badge/part%20of-DELFIN-blueviolet.svg?style=for-the-badge" alt="Part of DELFIN">
</p>

# Weddell

**Weddell** is the judge inside [DELFIN](../../README.md): given a built structure, or a whole
isomer/conformer manifold, it decides -- **localised, per atom** -- whether the geometry is
**chemically realistic**, and whether the manifold is **complete**. It is the instrument that
[MANTA](../manta/README.md), DELFIN's coordination-structure constructor, is measured with;
it works just as well on any other structure source (force-field builders, optimisers, crystal
structures), because every check is pattern-based and never tied to a particular system or
SMILES.

> **Judge, don't trust.** A constructor can emit a structure that is topologically right and
> geometrically wrong -- a metal sitting out of the plane of its donors, a ring torn open, a
> hydrogen buried in a metal, an isomer missing from an ensemble that claims to be complete.
> Weddell reports every such anomaly with the atoms that carry it, so a structure is never
> accepted on a single number.

## Quick start

Install DELFIN (`pip install -e .` in the repository, optionally with
`-c env/reference-environment.lock`), then judge a built structure or a whole
manifold -- no crystal structures and no CSD licence needed:

```bash
# the whole calibrated battery on one built structure: a JSON record with
# realism_score, n_findings, n_hard and one localised finding per anomaly
delfin weddell full examples/manta_constructions/structures/ex_0001.xyz \
    "C1=CC2=CC=CC3=C2[N+](=C1)[Pd-2]1([Se]3)[Se]C2=C3C(=CC=C2)C=CC=[N+]31"

# the group-theoretic axis on a manifold: isomers built vs. the Polya count
delfin weddell coverage examples/manta_constructions/structures/ex_0002.xyz \
    "C1=CC2=CC=C3C=CC=[N+]4C3=C2[N+](=C1)[Cu-4]412([N+]3=CC=CC4=CC=C5C=CC=[N+]1C5=C43)[N+]1=CC=CC3=CC=C4C=CC=[N+]2C4=C31"

# the same entry points as a module and as a console script
python -m delfin.weddell full examples/manta_constructions/structures/ex_0003.xyz \
    "[I][Cu-3]12[N+]3=CC=CC=C3[As](C3=CC=CC=[N+]31)C1=CC=CC=[N+]12"
delfin-weddell measure examples/manta_constructions/structures/ex_0001.xyz
```

The first lines of `full` look like this (the finding names the atoms, zero-based):

```
{
  "realism_score": 0.0,
  "n_findings": 1,
  "n_hard": 0,
  "findings": [
    {
      "type": "aromatic_bla",
      "where": "C1/C2/C3..",
      "detail": "flat pyridine ring aromaticity destroyed: BLA 0.27A (crystal HOMA>-1.4, BLA<0.21)",
      "severity": 1.092,
      "atoms": [1, 2, 3, 8, 9, 10],
      ...
```

With a local folder of reference crystal structures (`WEDDELL_CRYSTAL_DIR`,
one `<id>.xyz` per structure) the same commands accept a reference id in
place of the SMILES and add the crystal-anchored readings; see
[Without a CCDC licence](#without-a-ccdc-licence).

## Two axes

| Axis | Question | How |
|------|----------|-----|
| **Geometric** | Is *this* geometry chemically correct? | bond lengths and angles against physically principled priors (Cordero/Pyykkö covalent radii, VSEPR ideal angles, bond-order-aware lengths), hybridisation and aromatic planarity derived from the input SMILES (RDKit), continuous-shape measure of the coordination polyhedron, metal-donor distances, intra- and inter-ligand clashes, torn rings and chains, explosion/decoordination -- **both extrema, too close and too far** |
| **Group-theoretic** | Are *all* coordination isomers present? | Burnside/Pólya counting over the point group of the coordination polyhedron gives the theoretical count; MolBar barcodes de-duplicate the built frames into distinct isomers; **gap = theory − built** is the completeness deficit; with a reference structure the verdict also says whether the reference isomer is among the built ones |

Every verdict judges the **whole manifold** across both axes (the best *valid* frame is chosen by
scanning every frame), and the quality score is the whole battery -- RMSD against a reference is
never more than a tiebreaker. Two guards (`quality_gate.py`, `manifold_gate.py`) assert these two
properties when the package is imported, so an edit cannot silently regress them.

## Usage

```bash
delfin weddell measure   structure.xyz                 # reference-free realism score + core anomalies
delfin weddell full      structure.xyz "SMILES"        # the whole calibrated battery, one localised list
delfin weddell coverage  manifold.xyz  "SMILES"        # isomers built vs theory (group-theoretic axis)
delfin weddell inspect   structure.xyz "SMILES"        # human-readable report with atom indices
delfin weddell check     structure.xyz "SMILES"        # SMILES-exact local geometry only
delfin weddell pick      ensemble.xyz --where "CN=6; ML(N)<2.10; clean"
                                                       # the frames that satisfy every condition
```

`delfin weddell pick` is the frame query of [`delfin/weddell/pick.py`](pick.py) as a command:
it keeps the frames of an xyz ensemble whose record satisfies every `--where` condition
(conditions, fields and rules in the module text: `CN`, `M`, `shape`, `donors`, `n(E)`,
`ML(E)`, `hapto`, `clean`/`hard`, `n_hard`, `nat`, `F`, `F_met`, `F_lig`, `Z`, `max_s`),
prints them in fine order (`--sort fine`, the default) or input order, with `--top N`,
`--smiles S`, `--config NAME`, `--no-judge`, `--json` and `--out PICKED.xyz` (the picked
frames in pick order, with their comment lines and control characters stripped).  Exit codes: 0 at least one
frame picked; 1 no frame satisfies the conditions -- the condition that excluded every
frame is named and no "next best" frame is printed; 2 a usage error, an unknown field or
a malformed term (the term is named).  The `shape` field is the best-fit label of
`metric_coord_shape.coord_shape`, whose CShM is computed with the metal NOT as a vertex
(a switch is coming); for CN4 a `tau4` condition is more reliable than the shape label.

`delfin-weddell` and `python -m delfin.weddell` are the same command line. From Python:

```python
from delfin.weddell.eye import full, measure, coverage
from delfin.weddell.detectors.full_verdict import run_full

verdict = run_full(symbols, coordinates, smiles)   # {realism_score, n_findings, n_hard, findings: [...], per_detector}
```

Each finding is `{type, where, detail, severity, atoms, sources, n_detectors_agree, hard}`.
`n_hard` counts findings from the detectors that are calibrated to be silent on clean crystal
structures; everything else is advisory.

## In the dashboard and for the agent

The same judge runs inside DELFIN without the command line. Both ways are read-only and
reference-free: nothing is written, no crystal folder is read (`WEDDELL_CRYSTAL_DIR` is not
passed on), and the judge runs in a child process
([`delfin/common/weddell_judge.py`](../common/weddell_judge.py)), so a slow judge never blocks
the caller and is stopped at its time limit.

**Dashboard.** Under the build of the structure editor (Submit Job and ORCA Builder) sits
**WEDDELL CHECK**; the row appears as soon as a structure is on screen. It judges the structure
-- built by MANTA or another constructor, loaded, or edited -- and says the verdict in words
(no problems found, advisories, hard problems) with the score (the gate score; lower is
better), then the findings (hard or advisory, type, the atoms named as `<symbol><zero-based
index>`, detail, severity). Pointing at a finding marks its atoms in the viewer. A
multi-frame XYZ in the box has every frame judged and listed in a table; **SORT FRAMES**
judges every frame of a built ensemble and reorders it most realistic first (fewest hard
findings, then the lowest score) -- the isomer stepper in Submit Job, the named blocks in the
ORCA Builder. When an ensemble and a SMILES are known, the panel adds the coverage axis: the
isomers built against the Pólya count, the gap and the verdict. The SMILES is the one the
structure was built from (used only when its heavy atoms match the structure); a field for
one appears beside the button only when there is none. Without a SMILES the geometry is
judged alone and the panel says which checks need one. The dashboard always runs the best
judge configuration DELFIN ships, named in one place
([`weddell_judge.best_config`](../common/weddell_judge.py); today
[`configs/best_2026_12.env`](configs/best_2026_12.env): the judge switches of the paper and
the optional checks measured better since, see below). A judge error is shown in the panel,
and an answer about a structure that is no longer on screen is taken away. The
widget-free functions are in [`delfin/dashboard/weddell_check.py`](../dashboard/weddell_check.py).

**Agent.** The `delfin-ops` server offers `weddell_judge` (chemistry tool group, read-only, so
it is allowed in every permission mode):

```
weddell_judge(path="examples/manta_constructions/structures/ex_0001.xyz",
              smiles="C1=CC2=CC=CC3=C2[N+](=C1)[Pd-2]1([Se]3)[Se]C2=C3C(=CC=C2)C=CC=[N+]31",
              mode="full")
```

Give `path` (an `.xyz` file) or `xyz` (the text), not both. `mode="full"` judges the first
frame and returns the compact record (`realism_score`, `gate_score`, `n_findings`, `n_hard`,
`findings` with `atom_names`, hard first, at most `max_findings`); `mode="coverage"` judges the
whole file as one ensemble (isomers built vs. the Pólya count). `config` is `best` (the
default: the best judge configuration DELFIN ships), `default` (the judge as installed),
`paper_2026` or `best_2026_12`. From Python the same is `delfin.api.weddell_judge(...)`.

## Without a CCDC licence

Weddell runs **reference-free out of the box**: the core needs coordinates (and the SMILES for the
SMILES-exact layer) and nothing else. **No crystal structure and no CSD-derived data table is
distributed** with this package; the repository's licence guard (`scripts/license_guard.py`) and
`tools/weddell_public_audit.py` refuse such files by name and by content marker.

**What works without a licence** (everything the quick start shows):

* every reference-free check -- the core realism score, the SMILES-exact per-atom geometry,
  hybridisation and aromatic planarity, torsions, clashes, torn ligands, decoordination, the
  continuous-shape measure of the coordination polyhedron, hydrogen placement, the
  group-theoretic isomer count and the completeness gap;
* the **calibration tables shipped in [`calibration/`](calibration)**: metal-ligand and
  organic bond-length priors, the hydride prior, the terminal M=E bands, the donor-hybridisation
  bands, the metal-overlap floor, the core p99.9 bands, the atom-signature bond bands, the
  torsion landscape and the sp2 pyramidalisation ceilings -- all derived from the
  **Crystallography Open Database (COD, CC0)** with the generators in
  [`tools/calibration/`](tools/calibration), provenance in every file header
  (`source: COD ...`) and in [`calibration/README.md`](calibration/README.md);
* the **rule defaults**: a detector whose table is absent falls back to its built-in
  physically principled default (covalent radii, VSEPR, bond-order lengths) and says so in its
  record (`source='rule'`).

**What needs a licence** (or your own crystal structures):

* the **crystal-anchored readings** -- `full`/`coverage`/`inspect` with a reference id compare
  the build with that crystal (`WEDDELL_CRYSTAL_DIR`, one `<id>.xyz` per reference; extracted
  locally, never distributed); without the folder those readings report `no-reference`;
* **CSD-calibrated tables**: the tables used inside the DELFIN project were derived from the
  CSD; a licensee rebuilds them locally (below) and `WEDDELL_CALIBRATION_DIR` makes Weddell
  prefer them over the shipped COD tables;
* the **Mogul / CSD-API detectors** under [`oracle/`](oracle) and a few detectors
  (`geometry_reference`, `metric_pucker`, `metric_angles`, ...) call the CSD Python API when
  the `ccdc` package is importable; the imports are lazy and marked `# license-guard: allow`,
  and without the package the functions report that the API is unavailable and nothing else
  changes.

**Rebuilding the CSD-calibrated tables with a licence.** Export the CSD to one single-complex
`<refcode>.xyz` per structure with
[`tools/calibration/export_csd_corpus.py`](tools/calibration/export_csd_corpus.py) (run with the
CSD Python API interpreter; `--verify` checks the exported id list against the sha256, size and CSD
release of our corpus recorded in [`calibration/CHECKSUMS`](calibration/CHECKSUMS) -- no refcode is
distributed), then run the one-command rebuild into a folder OUTSIDE the repository and point
Weddell at it:

```bash
python -m delfin.weddell.tools.calibration.rebuild_tables \
    --corpus /path/to/csd_export --organic-corpus /path/to/csd_organic_export \
    --smiles-pool /path/to/organic_ids_and_smiles.txt \
    --ids-dir /path/to/ids --out ~/weddell_csd_tables --source-label "CSD 2026.1 export" --workers 16
python -m delfin.weddell.tools.calibration.compare_tables verify \
    delfin/weddell/calibration/CHECKSUMS ~/weddell_csd_tables      # content checksums, markers ignored
export WEDDELL_CALIBRATION_DIR=~/weddell_csd_tables
```

Such a rebuilt table must never be committed: `.gitignore` under `delfin/weddell/` and the
licence guard refuse the output names, and the guard also refuses any table whose provenance
marker (`# source: ...` / `"source": ...`) names the CSD.

Optional inputs, all through environment variables (documented in [`_config.py`](_config.py)):

| Variable | What it points to |
|----------|-------------------|
| `WEDDELL_CALIBRATION_DIR` | locally rebuilt calibration tables; searched before the shipped `calibration/` folder. |
| `WEDDELL_CRYSTAL_DIR` | reference crystal structures as `<id>.xyz`, for the crystal-anchored checks. |
| `WEDDELL_SMILES_POOL` | an `<id>|<SMILES>` list so that a reference id can stand in for its SMILES on the command line. |
| `WEDDELL_CHAMPION_HISTORY` | optional TSV (header + `<id>\t<best_rmsd>` rows) of a historical best-RMSD envelope; the eye's `validate()` reads it for the `champion` / `beats_champion` columns. Unset -> those columns stay `None`. |

## What an eye verdict is defined by

Two eye readings are comparable only when everything that feeds the verdict
is identical. A verdict is defined by the tuple

1. **eye commit** -- the DELFIN commit of the Weddell eye that produced the
   rows,
2. **delfin commit** -- the commit of the surrounding DELFIN library (the eye
   imports shared DELFIN code),
3. **SMILES source** -- where every system's SMILES came from (the pool file
   configured through `WEDDELL_SMILES_POOL`, or the command line; a different
   pool file is a different input even for the same ids),
4. **table hashes** -- the content checksums of the calibration tables the
   battery read (`calibration/CHECKSUMS` format; the shipped COD tables vs a
   rebuilt set differ there), plus, for the crystal-anchored checks, the
   crystal folder and, for the champion columns, the champion-history file.

A comparison across any of these differences is not a like-for-like result.

## Reading like the paper

The WEDDELL readings reported in the MANTA/WEDDELL paper were made with the
eye at its development commit (the files of this package are that commit's
files, ported mechanically; the development commit, the port notes, the
identity check and the evaluation tools of the paper are archived with the
paper's analysis code under the git tag `paper/2026-manta-weddell` and on
Zenodo) and with the judge switches listed in
[`configs/paper_2026.env`](configs/paper_2026.env) (the judge configuration
of the paper's Supplementary Data). Most of these switches default to off, so
an unconfigured run is not a paper reading. To read with the paper's switches:

```bash
set -a; . delfin/weddell/configs/paper_2026.env; set +a
export WEDDELL_SMILES_POOL=/path/to/ids_and_smiles.txt        # <id>|<SMILES>
export WEDDELL_CALIBRATION_DIR=~/weddell_csd_tables            # optional, CSD licence holders only
export WEDDELL_CRYSTAL_DIR=/path/to/crystal_xyz                # optional, for the crystal-anchored fields
delfin weddell validate <package> ON --json rows.json
```

The paper readings used CSD-calibrated tables and local crystal structures;
neither is distributed. With the shipped COD tables every field that reads a
calibration table may differ from the paper readings, and without a crystal
folder the crystal-anchored fields report `no-reference`.

## Optional checks after the paper (off by default)

Each switch below is off by default; off, every verdict is byte-identical to
the eye of the paper (the tests compare against `tests/fixtures/weddell2_base`).
Turn one on with `export NAME=1`. The best judge configuration
([`configs/best_2026_12.env`](configs/best_2026_12.env), what the dashboard and the agent run)
is `paper_2026.env` with `WEDDELL2_DCOUNT_POLY`, `WEDDELL_METHYL_BY_GRAPH` and
`WEDDELL_STEREO_GRAPHMAP` on: all three were measured better than the paper's judge.
`WEDDELL2_FAST_PREFILTER` (same verdicts, faster) and `WEDDELL2_ORIENT_INVARIANT` (verdicts
independent of the frame's orientation) are on there too, as are `WEDDELL2_FALSEALARM2`
(fewer false alarms on real crystal structures, no crystal made hard),
`WEDDELL_COD_RECAL=ml,rest,torsion,angle,h` (the detectors' embedded statistics from the shipped COD table, all families but the bond floors),
`WEDDELL2_SP2N` (the nitrogen pyramidality ceiling of the N's chemical class, no crystal made hard),
`WEDDELL2_COD_LIKELIHOOD` (frames ordered by how crystal-like every internal coordinate is;
no verdict changes)
and `WEDDELL2_HYDRIDE_DONOR` (hydrides count as donors in the decoordination check; on by the user's decision of 27.12.2026).

| Switch | What it does |
|--------|--------------|
| `WEDDELL2_SHORT_BOND` | A bond of the SMILES graph shorter than the low edge of its calibrated band (padded by 0.10 A) is a hard finding; an M-L shell that is short as a whole is flagged as a systematic centre. On 2066 crystal structures it adds 0.5 % false alarms and finds 97.6 % of organic and 55.4 % of M-L bonds shortened by 0.35 A. |
| `WEDDELL2_DCOUNT_POLY` | The polyhedron of a four-coordinate centre against its d-electron count (from the SMILES by the ionic balance, hydrides counted): a d8 Pd(II)/Pt(II)/Au(III)/Rh(I)/Ir(I) built tetrahedral or a d10 Zn(II)/Cd(II)/Hg(II)/Cu(I)/Ag(I) built square planar is a hard finding. Ni(II) and any undeterminable state are never flagged; a d10 centre whose ligands impose the plane (one non-tripodal tetradentate ligand, or a chelated N2O2 set) is not flagged. On 2066 crystal structures it adds no false alarm; on 10835 frames of four builders it adds 401 hard findings and the crystal contradicts none of them (320 confirmed, for the other 81 the crystal centre is not four-coordinate or lies between the two classes). About 20 % more judge time per frame. |
| `WEDDELL_METHYL_BY_GRAPH` | Methyl groups for the methyl-angle check come from the SMILES graph instead of the geometry, so a CH2 with a displaced H is no longer judged as a methyl. On 2067 crystal structures the false alarms stay the same (24 -> 24); on 10835 built frames it adds no finding and removes 73, all on a carbon that is not a CH3 in the SMILES. Methyl membership needs the frame in SMILES atom order; otherwise the geometry rule is used as before. |
| `WEDDELL2_FAST_PREFILTER` | The geometric bond graph of a frame is computed once and shared by the checks that read it (a memo keyed by the frame content, at most 4096 frames). On 2097 crystal structures and 10885 frames of four builders every verdict is byte-identical on and off; judge time per frame drops by 28-30 % (median) and 35-37 % (p90). |
| `WEDDELL2_ORIENT_INVARIANT` | The plane and smallest-eigenvector fits of the aromaticity, bridging-hapticity, hapto-integrity and ligand-specific checks are the exact least-squares fits (centred SVD, eigh) instead of fits anchored to the frame's axes, and the SMILES-geometry anomaly lists round the severity above float roundoff and break ties canonically. On 2097 crystal structures no finding changes; on 10885 frames of four builders only the NHC ligand check changes, on 12 frames whose verdict depended on the orientation, and under a rotation the hard verdict and the hard finding set are kept on 100 % of the frames (before 99.96 % and 99.89 %). |
| `WEDDELL2_FALSEALARM2` | Readings a chemist makes before calling a real structure broken ([`detectors/falsealarm2.py`](detectors/falsealarm2.py)): which rings must be flat comes from the SMILES on any atom order, a ring bound to the metal through only part of its atoms and a macrocycle carry no planarity demand, a carbon with three substituents is not an sp3 donor, a two-coordinate oxygen is bent near 109.5 degrees, an X-O-H angle is judged against the band of real COD crystals for its class (alcohol, phenol, acid, other), and atoms that are twins of the bare graph are told apart by their hydrogens and metal contacts. On three crystal sets (2097, 1062 and 2117 structures, each also in a permuted atom order) no crystal becomes hard and hard crystals fall 295 -> 259, 122 -> 105 and 322 -> 280; on 10885 frames of four builders hard frames fall 2972 -> 2936, and none of the 87 findings it adds is contradicted by the crystal (the Molassembler frames gain 14: puckered aromatic rings whose crystal ring is flat). No crystal isomer is lost. Mildly bent planted hydroxyl hydrogens are found less often (24 -> 14 of 51). |
| `WEDDELL2_COD_LIKELIHOOD` | Every internal coordinate of a frame (metal-ligand bonds, angles at the metal, bonds, angles, torsions; a torsion over a linear fragment is left out, every other one is read from both ends) is read against how often COD crystals show that value ([`detectors/cod_coord_likelihood.py`](detectors/cod_coord_likelihood.py), the shipped COD table [`calibration/cod_coord_q.tsv.gz`](calibration/cod_coord_q.tsv.gz), swappable per [`docs/crystal_tables.md`](../../docs/crystal_tables.md)). The frame's score sums how far its coordinates lie beyond the p99.9 of the crystals' worst coordinate; it orders SORT FRAMES and the funnel after the hard verdict and adds only gated notes, never a hard finding. On in the best judge configuration: it changes which isomers the funnel hands to GUPPY (both orders read the score from the readings, so they follow the configuration the judge ran with), but never the first half of the shortlist: those places keep the frames the order without the score puts first (`CODLIK_FLOOR_SHARE`; no energy exists where the shortlist is cut), and the score fills the rest. On the 8 complexes of the real-run gate the shortlist changed in 3, isomers entered and left it in 3, and the lowest xTB energy of the shortlist, every winner and every start stayed main's. On 2117 crystal structures and 400 polynuclear ones no crystal becomes hard (score above 0 on 0.5 % and 0.25 %), on 1571 planted defects none is lost, on 7760 frames of three builders no hard finding changes, the score is the same under an atom permutation, and the AUTO first frame stays clean as often (98.0 %); among 297 ensembles the crystal is ranked first 19 -> 25 times (6 gained, 0 lost). |
| `WEDDELL2_FINE_ORDER` | The fine number F of a frame, the mean COD surprise s = -ln q over all its internal coordinates (the rows of `WEDDELL2_COD_LIKELIHOOD`, the same shipped COD table; [`detectors/cod_fine.py`](detectors/cod_fine.py)), is written into every reading as `cod_fine = [F, F_met, max_s, n]` (about 1 on a crystal; lower is more usual) and orders both SORT FRAMES and the funnel, read from the readings: SORT FRAMES after the hard findings, the likelihood's score and the sort number with a dead zone (a gate score up to 0.087, the p95 of clean COD dev crystals, counts as 0), the funnel after the crystal frequency and the likelihood's score, before the tool. The shortlist floor stays as shipped (compared against the order without the score and without F), and an energy chosen with `SELECTION_ENERGY` orders first, with F breaking its ties. In SORT FRAMES, an ensemble whose every frame carries a file energy is ordered as with the switch off when no energy is chosen (F has no effect), and the panel says so. "File energy" means a negative first decimal number (or an Epreopt value) in every comment line: relative energies (the first frame 0.0) count as a builder ensemble, and a builder whose labels all carry a negative number counts as relaxed. F never adds a finding or changes `n_hard`. Limit: the coordinates come from the distance graph, so F does not see a donor that leaves the coordination sphere. Beyond 1.25 times the sum of the covalent radii the bond and its angles drop out of the mean, which removes exactly the most surprising coordinates. A copy with a stretched long bond can therefore get a smaller F than the crystal, and a fully detached donor raises F only slightly. The hard findings, the crystal frequency and the likelihood's score stand in front of F, and F_met sees such a bond. Compare `n` before trusting a small difference in F. Off by default and not in the best configuration: it waits for its preregistered measurement. |
| `WEDDELL2_SP2N` | How pyramidal a three-coordinate nitrogen may be comes from what its lone pair is conjugated with ([`detectors/n_environment.py`](detectors/n_environment.py)): every such N gets a class from the frame's bond graph (aromatic ring N, amide, sulfonamide (also an N-sulfonyl azole), phosphoramide, imine, amidine, aniline, enamine, boryl, silyl/phosphino and other heavy substituents, hydrazine/hydroxylamine, amine, aziridine, side-on bound, nitro; the stronger conjugation decides, and a conjugation partner at single-bond length does not count), with modifiers for a bound metal and an N-H. The class ceiling is the 95 % upper bound of the p99.9, over COD crystals, of the largest such N per crystal; a class too small for the bound reads its parent (the class, then its family: planar, partial, pyramidal, strained), never a global value, and a family without a bound keeps today's reading. `pyramidal_sp2` reads the smaller of the class ceiling and the ceiling of the neighbour list: the class only tightens, so every finding of today's judge stays (never worse by construction). The table is a crystal-tables slot (`n_environment.N_ENV_CEILING`, generator `tools/calibration/n_env_bands.py`), so a CSD licensee replaces it; an incomplete replace-mode file aborts the import, switch on or off (register policy). On 2117 crystal structures no crystal becomes hard (hard crystals 280 -> 280); 400 polynuclear crystals, the planted-defect set and 2000 organic COD crystals without a changed hard finding. On built frames it adds findings (aromatic, imine and enamine N bent beyond their class band, none contradicted by the crystal) and takes none away; planted N defects of 15, 20 and 25 degrees are all still found, and more of them. |
| `WEDDELL2_HYDRIDE_DONOR` | In the whole-system decoordination check ([`detectors/whole_system_anomaly.py`](detectors/whole_system_anomaly.py)) a hydride within covalent(M) + covalent(H) + 0.4 A counts as a donor, so a metal whose only ligands are hydrides is no longer called fully DECOORDINATED; an H farther away than that M-H limit is still no donor. Off, every verdict is the paper's. On every frame of the 596 shipped example structures and on a judged sample of 60 COD crystals (of about 2238 with an M-H bond and heavy donors) nothing changes; the only 2 homoleptic hydride centres among 2240 COD crystals with an M-H bond lose the false alarm (score 10 -> 0). |
| `WEDDELL_COD_RECAL` | The crystal statistics twelve detectors keep in their code (bond floors, conjugation twist windows, hydrogen-geometry tails, the M-CO C-O floor, pyramidalisation ceilings, metal-ligand ratios and per-shape angle flags, ring-piercing floors, two-coordinate angle flags) are read from `calibration/_embedded_bands.json`, measured with the same rules on the COD (or on the CSD by a licensee, into `WEDDELL_CALIBRATION_DIR`; each table is also the crystal-tables slot `cod_recal.<table>`, replaceable or extendable row by row, see `docs/crystal_tables.md`). `1` = all families, or a comma list of `bond`, `torsion`, `angle`, `h`, `ml`, `rest` or table names. No hard threshold moves tighter than the built-in one (a crystal quota of 0.1 % of the corpus crystals, taken only where looser; amide/ester twists and amide/ester/aryl-nitro kinks keep their window); a key the table lacks keeps the built-in number, and a malformed table or an unknown format keeps all of them (logged, and named per table in the `cod_recal` entry of the verdict's table record). On 5276 local crystal structures, 24 065 held-out COD crystals (each also with permuted atom order), 800 polynuclear crystals and 18 645 frames of four builders `ml,rest,torsion,angle,h` makes no crystal and no frame newly hard, loses no isomer and finds every planted defect as before. 12 crystals (10 COD metal, 1 COD organic, 1 polynuclear) become clean, all by a conjugation-twist finding near the 90 degree bound; on the frames 16 become clean and 25 hard findings go (aryl nitro 11, enone 8, sp2 pyramidalisation 5, amidinate 1), 24 of them where the crystal is free of the finding. The conjugation-kink check of `eye.py` (inspect, manifold, reference-free) only loses findings (7 kinks, 12 manifold and 25 reference-free systems with fewer off-plane axes). Soft alarms: coordination angle 1019 lost, 225 gained; overcompaction 108 lost. `bond` also adds no hard finding but silences 125 bond-floor findings on frames whose crystal does not support them (17 frames newly clean), so the best configuration leaves it out. |
| `WEDDELL2_CORR_SEEDED`, `WEDDELL2_HKI_PRINCIPAL_STARTS` | The build-to-crystal atom correspondence starts from the best alignment, also from the principal axes of both molecules, so it does not depend on a rigid motion of the frame. |
| `WEDDELL2_POLY_INVARIANT_STARTS`, `WEDDELL2_ML_ANCHOR_VIA_STRUCTURE_MAP` | The high-CN polyhedron search and the M-L anchor do not depend on the frame or the atom order; at a remaining tie the canonically smallest coordination-isomer fingerprint is taken. |
| `WEDDELL2_SPEC_ORDER_FREE` | The isomer specification maps the SMILES onto a build by one route for every atom order. |
| `WEDDELL_STEREO_GRAPHMAP` | The CIP-centre and double-bond stereo check (`stereo_cip_inverted`) maps the frame onto the SMILES by its bond graph (elements, hydrogen counts, connectivity; the mapping of the global-optimiser stereo gate) instead of pairing the atoms per element in file order. Every symmetry placement of the stereo atoms is read and one match suffices; a frame that holds every SMILES bond plus up to three contacts is still mapped when that is unambiguous; a missing bond, more contacts or another hydrogen count leaves the check undecidable (silent). Stereo resting on atoms that differ only by isotope, charge or bond order is read only from a frame written in SMILES order (coordinates cannot show the difference); in any other order it is undecidable when the readings differ. Every isomorphism goes through canonical ranks and is checked bond by bond; the work of one mapping is bounded by counts (placements, isomorphism tests, contact sets), so the verdict does not depend on the load, and a search past a bound is undecidable; a time watchdog far above those counts marks any result it stops as load-dependent. On 3000 COD organic crystal structures with SMILES the hard share falls from 50.2 % to 6.5 % (1315 newly clean); 4 become hard, each a centre where the crystal and its SMILES disagree, confirmed by an independent order-free check. Under an atom permutation the finding changes on no crystal (before 1223). Planted one-centre inversions: none lost (3818 frames, native and permuted order), nor of 7305 that also break the bond graph. The metal sets carry no declared stereo and do not change. |

## Data inputs of the eye

| Input | Where it comes from | Default without it |
|-------|--------------------|--------------------|
| SMILES pool | `WEDDELL_SMILES_POOL` (aliases `EYE_SMILES_POOL`, `WEDDELL_BATCH`) | reference ids must be given with a SMILES on the command line |
| Crystal dir | `WEDDELL_CRYSTAL_DIR` (alias `EYE_CCDC_DIR`) | crystal-anchored checks report `no-reference` |
| Calibration dir | `WEDDELL_CALIBRATION_DIR` (searched first), then the shipped `calibration/` | shipped COD-derived tables (see below) |
| Champion history | `WEDDELL_CHAMPION_HISTORY` | `champion` / `beats_champion` columns are `None` |

**Shipped COD defaults.** The tables in `calibration/` are derived from the
Crystallography Open Database (CC0), complete COD set as of 2026-05-21,
cleaned to one complete molecule per entry: 117 427 metal-complex and 54 216
organic structures. Their COD ids are shipped in `calibration/cod/` so the
tables regenerate from the public database; `calibration/CHECKSUMS` holds the
content checksum of every table (markers stripped).

**Deriving the CSD versions (licence holders only).** Export the CSD to one
single-complex `<refcode>.xyz` per structure with
`tools/calibration/export_csd_corpus.py --out-dir DIR --verify` (its id list is checked against
the checksum of our corpus in `calibration/CHECKSUMS`), run
`python -m delfin.weddell.tools.calibration.rebuild_tables --corpus DIR --out
OUT_DIR --source-label "CSD ..."` with `OUT_DIR` outside the repository,
verify with `python -m delfin.weddell.tools.calibration.compare_tables verify
calibration/CHECKSUMS OUT_DIR --set csd`, and point `WEDDELL_CALIBRATION_DIR`
at `OUT_DIR`. CSD-derived tables must never be committed into this
repository: the licence guard refuses them by name and by provenance marker
(see [`calibration/README.md`](calibration/README.md) and
[`LICENSE_GUARD.md`](../../LICENSE_GUARD.md)).

## Layout

```
delfin/weddell/
  eye.py              command line and library entry (measure / full / coverage / inspect / check ...)
  quality_gate.py     import-time guard: quality is the whole battery, RMSD is a tiebreaker only
  manifold_gate.py    import-time guard: every verdict judges the whole manifold on every axis
  _config.py          optional data locations (environment variables), calibration lookup
  configs/            paper_2026.env: the judge switches of the paper readings (opt-in);
                      best_2026_12.env: those plus the checks measured better since
  calibration/        the shipped COD-derived calibration tables, their provenance, checksums,
                      the COD id lists (README.md, CHECKSUMS, cod/)
  detectors/          the calibrated detector battery
    full_verdict.py           the aggregator: runs the battery on one structure, merges and de-duplicates
    whole_system_anomaly.py   reference-free core score
    smiles_geometry_check.py  SMILES-exact per-atom ideal geometry (RDKit)
    metric_coord_shape.py     continuous shape measure of the coordination polyhedron
    find_isomer_completeness.py / _polya_theory.py   the group-theoretic axis
    find_*.py, metric_*.py    the individual detectors
  oracle/             crystal-anchored comparisons (optional; some use the CSD Python API)
  tools/              calibration on the user's own corpus, paired crystal floor, licence guard,
                      the sync and audit scripts of the public copy
    calibration/      the generators of every shipped table (rebuild_tables.py = one command for
                      all of them; compare_tables.py = content checksums and diffs)
```

## Adding a detector

1. Write `adapt_<name>(syms, P, smiles=None)` in `detectors/full_verdict.py` returning
   `[{type, where, detail, severity, atoms}, ...]` -- only the detector's calibrated hard flags,
   wrapped in `try/except -> []`.
2. Show that it is silent on clean crystal structures (`tools/calibrate_full.py` on your own
   corpus); if it is not, gate it or leave it out and record the reason.
3. Append `(key, fn, tier, types, calibration_note)` to `_REGISTRY`. The verdict, the
   de-duplication and `inspect` all read from it.

## Dependencies

Core: numpy, scipy, networkx, RDKit (all DELFIN dependencies). Optional: MolBar (isomer
de-duplication on the group-theoretic axis; without it the axis falls back to a heavy-atom
clustering), pymatgen/ChemEnv (coordination-environment cross-check), spyrmsd
(symmetry-corrected RMSD against a reference), `ccdc` (CSD Python API, licence holders only).
Install the optional open-source ones with `pip install "delfin-complat[weddell]"`.

## Honestly still open

The completeness gap is a count, not yet the list of the missing isomers; the theoretical count is
an upper bound over all polyhedra DELFIN considers for a coordination number; multi-metal complexes
are judged on the primary metal; conformer completeness is measured against a reference only. A
blind spot is invisible until a wider view -- a human eye, a crystal, the whole built space --
exposes it, so Weddell converges through use and is never provably finished.
