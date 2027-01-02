# DELFIN User Manual

This manual is a practical guide for using DELFIN. It covers installation, workspace setup, the command-line tools, the `CONTROL.txt` keys, dashboard usage, and troubleshooting; not every subcommand and key is described here.

For scientific methodology and validation details, see [methodology.md](methodology.md).
For implementation and architecture, see the [README](../README.md).

---

## Table of Contents

1. [Installation](#1-installation)
2. [Getting Started](#2-getting-started)
3. [Input Files](#3-input-files)
4. [How DELFIN works](#4-how-delfin-works)
5. [CONTROL.txt Reference](#5-controltxt-reference)
6. [CLI Reference](#6-cli-reference)
7. [Workflow Modes](#7-workflow-modes)
8. [Optional Modules](#8-optional-modules)
9. [Structure Generation & Sampling](#9-structure-generation--sampling)
10. [Dashboard](#10-dashboard)
11. [Settings & Runtime Configuration](#11-settings--runtime-configuration)
12. [The AI Agents](#12-the-ai-agents)
13. [Error Recovery & Retry System](#13-error-recovery--retry-system)
14. [Reporting & Export](#14-reporting--export)
15. [Cluster & HPC Usage](#15-cluster--hpc-usage)
16. [Troubleshooting](#16-troubleshooting)
17. [Recipes & Examples](#17-recipes--examples)

---

## 1. Installation

### Requirements

- **Python 3.10, 3.11 or 3.12** (for byte-reproducible MANTA builds see *Reference environment* in the README and `env/reference-environment.lock`)
- **ORCA 6.1.1** in your `PATH` — [free for academic use](https://orcaforum.kofo.mpg.de/app.php/portal)
- **Optional:** `xtb`, `crest` (for xTB/CREST workflows)
- **Optional:** `xtb4stda`, `stda`, `std2` (for xTB-based screening)
- **Optional:** `censo`, `anmr`, `c2anmr`, `nmrplot` (for ensemble NMR)
- **Optional:** OpenMPI (for parallel ORCA), `g-xtb`, `dftb+`, `mopac`, `packmol`, `Multiwfn`
- **Optional:** JupyterLab/Notebook or Voila (for dashboard)

### The installer (recommended)

One script sets up DELFIN, wires up ORCA, builds OpenMPI as ORCA needs it, and
installs the QM and analysis tools. It needs no root and no module system.

```bash
git clone https://github.com/ComPlat/DELFIN.git ~/software/delfin
bash ~/software/delfin/install.sh              # DELFIN, ORCA wiring, QM/analysis tools
```

These two commands are a complete first install. The installer checks first what it
needs (curl or wget, tar, git, writable directories, about 6 GB free, a C compiler
where OpenMPI has to be built) and stops before changing anything when something is
missing. It keeps its output in `~/software/logs/`; a failed step is named, and the
same command run again continues. It ends with how to start: `source ~/.delfin_env.sh`
(new shells do it by themselves), `delfin-voila` for the dashboard,
`cd ~/calc && delfin-agent` for the agent, and, on a cluster login node, the
`ssh -L 8866:127.0.0.1:8866 ...` tunnel to reach the dashboard from your own computer.

```bash
bash ~/software/delfin/install.sh --all        # everything, ML and AI stacks too (several GB)
bash ~/software/delfin/install.sh --only crest,gxtb
bash ~/software/delfin/install.sh --dry-run    # print the plan, change nothing
bash ~/software/delfin/install.sh --update     # update DELFIN and every installed tool
bash ~/software/delfin/install.sh --repair     # check everything, fix what is broken
```

ORCA is licensed and never downloaded; point the script at an unpacked copy with
`--orca DIR|TARBALL`. What was left out can be added later with `--only`, from the
dashboard's Settings tab, or automatically when a calculation first needs it.
`python -m delfin.installer --list` shows what can be installed, `--status` what is.
A tool that cannot live in DELFIN's own Python gets an environment of its own: epic-MACE
(`--install epic-mace`) is built with micromamba as Python 3.7 + RDKit 2020.09 under
`~/.delfin/ai_tools/.mamba_env/epic_mace` and is called there as an external program; rxembed
(`--install rxembed`, Python 3.12 + RDKit 2026.9), Molassembler (`--install molassembler`) and
MetalloGen (`--install metallogen`) the same way under `.mamba_env/<name>`.

### Standard install

```bash
pip install delfin-complat
```

### Development install (from source)

```bash
git clone https://github.com/ComPlat/DELFIN.git
cd DELFIN
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

### Optional extras (source install)

```bash
pip install -e ".[agent,docs,dev]"      # the agent, the MCP servers, the test tools
pip install -e ".[office]"              # formula results, .ods/.odt reading (formulas: EUPL-1.1+, odfpy: GPL in part; not in [agent])
pip install -e ".[analysis,mlp]"        # analysis wrappers and ML potentials
pip install -e ".[pymol]"               # PyMOL: ESP, dipole and orbital pictures in the reports
```

PyMOL is optional: without it the reports come without those pictures (a notice
is logged) and everything else, construction and dashboard included, is unchanged.
Its PyPI wheels need glibc 2.35 or newer; on RHEL 9 and its clones (glibc 2.34,
typical for HPC login nodes) the `pymol` extra does not resolve, so leave it out.

### External QM tool setup

The installer above does this. By hand, **from a source checkout** (the paths are
relative to it, so this does not work after a plain `pip install`):

```bash
source delfin/qm_tools/env.sh
bash delfin/qm_tools/install_qm_tools.sh
bash delfin/qm_tools/check_qm_tools.sh
```

This can also be done from the dashboard Settings tab (see [Section 10](#11-settings--runtime-configuration)).

---

## 2. Getting Started

DELFIN works with a **workspace directory** containing at least two files:

- `CONTROL.txt` — workflow and runtime configuration
- `input.txt` — geometry (XYZ body without header lines) or a SMILES string

### Create a workspace

```bash
mkdir my_project && cd my_project
delfin --define
```

This generates a template `CONTROL.txt` and an empty `input.txt`.

### Start from an XYZ file

```bash
delfin --define=structure.xyz
```

DELFIN removes the first two XYZ header lines, writes `input.txt`, and sets `input_file=input.txt` in `CONTROL.txt`.

### Create a workspace in another directory

```bash
delfin /path/to/project --define
```

### Edit CONTROL.txt

The template is written with placeholders in square brackets. A choice list
such as `[a|b|c]` that has a default takes it when left as it is; every other
placeholder has to be replaced before the run starts, or DELFIN stops with
`Missing required CONTROL values for: …`. At minimum:

```ini
charge=0
solvent=water
method=OCCUPIER
calc_initial=yes
oxidation_steps=1
reduction_steps=1
```

A run that builds its structure from a SMILES also needs `smiles_converter`.

### Run

```bash
delfin
```

or equivalently:

```bash
python -m delfin
```

or for a different workspace:

```bash
delfin /path/to/project
```

### Outputs

Typical results include:

| File | Content |
|------|---------|
| `DELFIN.txt` | Text summary with redox potentials |
| `DELFIN_Data.json` | Structured data export |
| `OCCUPIER.txt` | OCCUPIER workflow tracking |
| `delfin_run.log` | Run-level log |
| `initial_OCCUPIER/` | Initial state calculations |
| `ox_step_1_OCCUPIER/` | Oxidation step directories |
| `red_step_1_OCCUPIER/` | Reduction step directories |

---

## 3. Input Files

### input.txt

`input.txt` contains either:

**Atomic coordinates** (XYZ body without the first two header lines):

```
C     0.000000     0.000000     0.000000
H     0.000000     0.000000     1.089000
H     1.026719     0.000000    -0.363000
...
```

**A SMILES string** (single line):

```
[Fe+2]([N]1=CC=CC=C1)([N]2=CC=CC=C2)([N]3=CC=CC=C3)([N]4=CC=CC=C4)([N]5=CC=CC=C5)[N]6=CC=CC=C6
```

**QM/MM region splitting**: Insert a line containing only `$` to separate QM and MM regions. The classic, OCCUPIER, Fukui and stability-constant ORCA inputs carry this splitting; the excited-state (ESD), imaginary-frequency and xTB/GOAT/CREST steps do not.

### CONTROL.txt

`CONTROL.txt` is the main configuration file. All keys use `key=value` format. Lines starting with `----` are section separators (ignored by the parser). Most keys may be left empty and then take their default; a required key without a default (`charge`, `method`) may not.

See [Section 4](#5-controltxt-reference) for the complete reference.

---

## 4. How DELFIN works

What happens between typing `delfin` and reading `DELFIN.txt`. Read this once and the rest of the manual is a reference; skip it and the settings are a list of words.

### A run, in order

1. **CONTROL is read and validated.** Every key the schema knows is checked against its allowed values (a key it does not know is kept without a message, and an unknown functional name is passed to ORCA), missing required keys are named, and everything you left out is filled from the template. A bad value of a checked key stops the run here, before anything is computed.
2. **Resources are settled.** `PAL` and `maxcore` come from CONTROL; an empty value takes the default (`PAL=6`, `maxcore=4500`). They are read **once** and handed to a global job manager that hands out cores for the whole run.
3. **The structure is prepared.** A SMILES is built into 3D, an XYZ is taken as it is; then the optional xTB / GOAT / CREST steps refine it. The result is `start.txt`.
4. **The redox method runs.** `classic`, `manually` or `OCCUPIER` — this is the part that submits ORCA jobs.
5. **The extras run**, where enabled: excited states (with `method=classic` only), stability constants, hyperpolarizability, TADF. CO₂ coordination is a separate chained job (`delfin co2`), and a recalc runs it at the end.
6. **The reports are written**: `DELFIN.txt`, `DELFIN_Data.json`, the DOCX, and `ESD.txt` when the ESD module produced data.

### Two files, one geometry

| File | Who writes it | What it is |
|------|---------------|------------|
| `input.txt` | you | Your input, a geometry or a SMILES. **A run never overwrites it**; only `delfin --define <file>.xyz` writes it, from the XYZ. |
| `start.txt` | DELFIN | The working geometry, in DELFIN's coordinate format (element and three numbers per line, no XYZ header). Every later step reads and rewrites this one. |

Confusing the two is the most common mistake: editing `input.txt` after a run changes nothing until the structure is built again.

### The structure stage

A SMILES goes through the converter named by `smiles_converter`:

| Value | What it does |
|-------|--------------|
| `QUICK` | One embedding. Fast, one structure. |
| `NORMAL` | Embedding with force-field refinement: several seeds for a metal complex of up to 50 heavy atoms, one seed otherwise. One structure. |
| `MANTA` | Builds the isomer–conformer ensemble of a metal complex, ranks it, and picks a winner. See *Structure generation*. |
| `ARCHITECTOR` | The external Architector builder, for metal complexes. |
| `MOLSIMPLIFY` | The external molSimplify builder, for metal complexes. |
| `MACE` | The external epic-MACE builder, for metal complexes (hapto ligands included). |

Then, if enabled and in this order: `XTB_preOPT` (a quick xTB optimisation), `global_optimizer=GOAT|CREST` (a conformer search), `XTB_SOLVATOR` (explicit solvent shells). Each writes its result back over `start.txt`, so the next step starts from the last one.

Two exceptions worth knowing: MANTA can finish with a GOAT-refined winner, in which case the separate GOAT step is skipped; and in OCCUPIER the solvator runs *after* the first stage, on its winning geometry.

### OCCUPIER

The core idea: **the spin state of a metal complex is not known in advance, so DELFIN computes several and lets the energies decide** — for every charge state, and carrying what it learnt into the next one.

**Vocabulary.** A **stage** is one charge state, and it has a folder: `initial_OCCUPIER`, `ox_step_1_OCCUPIER`, `red_step_1_OCCUPIER`, and so on. Inside a stage, a **FoB** is one candidate electron configuration — a multiplicity, optionally a broken-symmetry label `M,N`, and the earlier FoB whose geometry it starts from. The list of FoBs is the stage's **sequence**.

**How a stage runs.** Each FoB is an ORCA optimisation; FoBs whose parents are independent run at the same time. When all of them are done, one selector job compares them: lowest energy first, ties broken on spin quality, with configurable windows that let a noticeably cleaner solution win against a marginally lower one. The result is written into the stage's `OCCUPIER.txt`, whose last two lines name the winner — that file is what DELFIN reads back.

**The hand-over.** The winner's geometry and orbitals are copied out of the stage folder to `input_<stage>_OCCUPIER.xyz` and `.gbw` beside CONTROL.txt. The next stage starts from them with its charge shifted by one.

**Where the sequence comes from.** With `OCCUPIER_candidates=auto` (older name `OCCUPIER_method=auto`) the start runs the ladder your CONTROL writes in `OCCUPIER_sequence_profiles` (`even_seq` / `odd_seq`; without one, the template's); every later stage is derived from the stage before it. On the reduction side (and on the oxidation side only with `OWN_BS_IN_OXIDATION=yes`): if a pure state won, broken symmetry is tried next; if a broken-symmetry state `BS(M,N)` won, its neighbours `BS(M±1,N)` and `BS(M,N±1)` are tried. When several configurations are thermally populated rather than one clearly winning, all of them seed the next stage. The generated sequence is written into the stage's own CONTROL.txt, so you can read afterwards what was tried. A ladder without a block for charge 0 leaves the start (and the baseline of the rules) to the template's ladder, and a ladder that gives the start only one electron parity takes the template's for the other; the log says so. With `custom` (older name `manually`) every stage runs the ladder you write; the two d-count modes are below.

**Where the spin candidates come from (`OCCUPIER_candidates`).** One switch, four modes:

| Value | The start (initial) | Each oxidation and reduction |
|---|---|---|
| `auto` (default) | the CONTROL's own ladder (`OCCUPIER_sequence_profiles`); without one, the template's | derived from the preceding winner by the winner rules |
| `custom` (older name `manually`) | the CONTROL ladder | the CONTROL ladder |
| `dcount` | the full d-count list (below) | every pure m of the d-count list; the metal spin coupled to one ligand radical in broken symmetry (at a reduction always, at an oxidation only after an open-shell winner); the ligand radicals a closed-shell drawing hides; the other broken-symmetry states where the winner rules name them around the preceding winner; the full list where no preceding winner is recorded |
| `dcount_all` | the full d-count list | the full d-count list |

`dcount` keeps the d-count physics at a fraction of the calculations. Every pure spin state always runs, so a spin change of five in m is never lost (Fe(II) low spin m = 1 to Fe(III) high spin m = 6, Co(III) low spin to Co(II) high spin), and so does every metal spin coupled antiferromagnetically to the one ligand radical a redox step makes (Fe(III)-phenoxyl broken symmetry 5,1, Cu(II)-phenoxyl 1,1, the compound-I-type 2,1, Co(II) low spin with a radical anion 3,1), also for ligands DELFIN does not count as redox-active (phenolates, thiolates, amides). At an oxidation after a closed-shell winner (m = 1, no broken symmetry) that state is left out: a diamagnetic metal with one ligand radical is a plain doublet, and on the archive broken symmetry won 1 of 24 such oxidations where it was offered, against 7 of 27 after an open-shell winner. `OWN_TREE_PURE_WINDOW` and `OWN_BS_IN_OXIDATION` shape only the remaining broken-symmetry states (two or three ligand radicals) under `dcount`; their label `NA,NB` decides, and the top m of the rules is the d-count list's own. `OCCUPIER.txt` names the mode, how the list was chosen and what `dcount_all` would add, e.g. `left out (dcount_all would add): BS 4,2, BS 3,3`; it also says when no preceding winner was recorded, when the winner rules had no baseline ladder, or when the state could not be read (each gives the full list). `dcount_all` also finds a two-radical state far from the preceding winner (figures at the end of this section).

**Candidates from the d count (`OCCUPIER_candidates=dcount` and `dcount_all`).** Instead of the fixed sequences, each stage gets the spin states its metal can form, each with a named origin. The d count of the starting structure is read from the SMILES (or set with `metal_oxidation_state`); a d^n centre gets every total spin from low spin S = (n mod 2)/2 to high spin S = min(n, 10-n)/2. A redox-active ligand can make the formal oxidation state of the SMILES differ from the physical one, so the starting structure also gets ligand-radical states when such a ligand is bound to the metal (catecholate/semiquinone, o-iminophenolate/iminosemiquinone, o-phenylenediamide, dithiolene/benzenedithiolate, formazanate, an N^N chelate of two N-heteroaromatics or of a heteroaromatic and an imine such as bpy, phen, terpy, bipyrimidine, pyridyl-imine, pyridyl-triazole or pyrazolylpyridine, and the porphyrin, phthalocyanine and corrole macrocycles): one ligand radical per redox-active unit, three at most; a unit is one chelating bite or macrocycle, so terpy or a porphyrin counts once and two phenanthrolines linked in one molecule count twice; ethers, thioethers, tertiary amines, maltolate-type hydroxypyranones and -pyridinones, salophen and dimethylglyoxime are not counted -- one radical on d^(n+1) or d^(n-1), two on d^(n+2), d^(n-2) or d^n (a radical anion and a radical cation, ligand-to-ligand charge transfer), three on d^(n+3), d^(n-3), d^(n+1) or d^(n-1); with one unit there are no pairs, with two no triples. Each unit sends its radical the way its ligand goes: a diimine (bpy, phen, terpy, pyridyl-imine and the like) only takes an electron (radical anion), a corrole only gives one, porphyrin, phthalocyanine, formazanate and dithiolene go either way, and a catecholate, amidophenolate or diamide gives one while a quinone, iminoquinone or diiminoquinone takes one, read from how the ligand is drawn; [Ru(bpy)3]2+ thus gets 10 candidates at the start, not 12, and a radical anion with a radical cation on d^n needs one unit that gives and one that takes. Fe(III) with two iminosemiquinonate radicals drawn closed-shell as Fe(I) with two iminobenzoquinones thus gets broken symmetry 5,2, and [Cr(bpy)3]0 drawn as Cr(0) gets broken symmetry 3,3. With one ligand radical a Cr(III) d3 parent gets m = 2, 4, 6 and broken symmetry 2,1 and 4,1: m = 6 there is Cr(II) d4 high spin with a ligand radical cation, never a Cr(III) sextet; a Ni(II) d8 parent gets the open-shell singlet broken symmetry 1,1 (Ni(III) d7 with a ligand radical anion). A complex without a redox-active ligand ([Fe(H2O)6]2+, cisplatin, halides, phosphines, CO) gets its metal spins only. You set nothing for this; the log and `OCCUPIER.txt` say in one line what was chosen, e.g. `initial: 2 redox-active ligand units (iminosemiquinone x2) -> metal spins + ligand radicals and ligand-radical pairs`. The expert key `OCCUPIER_initial_bs` (written in no template, read only with dcount) overrides it: `no` gives the starting structure its metal spins only, `yes` one, two and three ligand radicals whatever its ligands and either way; any other value warns and runs as `auto`. At an oxidation or reduction the electron can leave or enter the metal or a ligand: both are offered, a ligand radical coupled ferro- or antiferromagnetically (broken symmetry `NA,NB` with NA unpaired electrons on the metal, NB on the ligand), from the second step on also two ligand radicals, and at the third step three ([Cr(bpy)3]0 is Cr(III) d3 with three bpy radical anions, S = 0, broken symmetry 3,3). With redox-active ligand units on the metal every redox step also gets the ligand radicals a closed-shell drawing hides, one per unit and three at most, as at the start: [Cr(bpy)3]2+ drawn as Cr(II) gets broken symmetry 3,2 at its first reduction and 3,3 at its second. A CONTROL `charge` that differs from the charge of the SMILES is taken as that many more redox steps of the SMILES species, with the metal- and the ligand-centred states both offered; the log and `OCCUPIER.txt` say so. Broken symmetry appears only where there are two spin centres. ORCA runs a broken-symmetry input first as the high-spin state with m = NA + NB + 1, whatever multiplicity the input names, and then flips NB electrons (ORCA manual 7.0, section 5.28, the same as 6.1.1). The candidates keep their names when the list changes (`input105` is m = 5, `input1051` is broken symmetry 5,1), so a recalc computes only new candidates and takes over finished ones of the fixed sequence whose input says the same; a finished output is never overwritten. Each run records the parent it read (SMILES, charge, stated oxidation state) in `.delfin_occ_dcount_parent.json`; a stage whose CONTROL no longer says the same keeps the fixed sequence. Without a SMILES the d count is not read from coordinates: a start geometry gets d-count candidates only with `metal_oxidation_state` set (the metal is taken from its element list). A lone alkali or alkaline-earth cation written as its own fragment ([K+], [Na+], [Ca+2]) is a counter-ion, not a second metal; the same atom bound to the complex, or written neutral or negative ([K], [Mg]), still counts as one. With several metals (a second metal of any kind, f-block and main-group included), with an oxidation state outside the usual range of the metal, with a high oxidation state and no oxo, imido, nitrido or fluoride donor on the metal (this check comes before the usual range: with such a donor a high state is read above it, up to the highest state the metal is known to reach, e.g. [NiF6]2-, [PtF6]-, [AuF6]-, Fe(V) nitrido, ferrate(VI); Cr and Mn from V, Fe, Co, Ni and Cu from IV, Ru and Os from VI, Rh, Ir, Pd and Pt from V, Ag and Au from IV; such a reading is more likely radical ligands drawn closed-shell, so a neutral Cr(catecholate)3 read as Cr(VI) keeps the fixed sequence unless `metal_oxidation_state` is set), or with a SMILES the bond cut would misread, the stage keeps the fixed sequence and `OCCUPIER.txt` names the reason. A d-count CONTROL needs no `OCCUPIER_sequence_profiles` block of its own: the fixed sequence is then the built-in ladder of the CONTROL template, and `OCCUPIER.txt` says so; a ladder it does write is that fallback, as under `auto`. The bond cut is not trusted for a pyridine-type aromatic N or an N, P, As, O, S or Se donor with implicit hydrogens such as N[M] on a plain bond (write it [n+], [NH3+] or dative instead), for a carbon donor with implicit hydrogens (C[Pt], C=[M]: an NHC drawn as an sp3 carbon would read as an alkyl anion; the reason names the bond order it saw), and for a SMILES RDKit cannot sanitise. An NHC written with a bracket [CH] is read as drawn, as an alkyl, so write carbenes as [C] or with the dative form. The oxidation state read from the SMILES is printed in the log and in `OCCUPIER.txt`; set `metal_oxidation_state` if it is wrong. On 2431 archived OCCUPIER steps with a readable SMILES (five more keep the fixed sequence through the high-oxidation-state check) the list held the archived winner in 2424 (the one it misses is broken symmetry 5,2 of an Fe(III) with two linked diimine units, which would need a diimine radical cation); With `dcount_all` it computes about 73 % more candidates than the fixed sequence actually computed on those steps (16157 against 9314), slightly fewer than its nominal seven per stage (17017), and the hidden radicals at the redox steps account for 1489 of them. `dcount` holds the same 2424 winners with 15177 candidates (about 63 % more than the archive, 6 % fewer than `dcount_all`; every pure m and the one-ligand-radical broken symmetry add 1244 and the match on the broken-symmetry label 15 to the 13918 of a neighbourhood-only rule). The archive can only show winners the old rules computed, so a spin state far from the preceding winner is what `dcount_all` is for. With `OCCUPIER_initial_bs=yes` it held 2425, at 18773 candidates; with `no` it held 2404 at 14280.

**The frequency job.** After the stages, one ORCA job per stage runs an optimisation *with* frequencies on the winning geometry, in the run root: `initial.inp`, `ox_step_1.inp`, and so on. **Its Gibbs energies are the ones the redox potentials come from** — not the FoB energies. FoBs get frequencies only when `OCCUPIER_compare=G`, and then only to rank configurations against each other.

### Running things at the same time

`PAL` is the total core budget; `pal_jobs` caps how many ORCA jobs run at once. One pool hands out cores: a job that starts while nothing else is waiting gets more; a running job keeps its cores until it ends. Jobs that many others depend on are started first.

Oxidation and reduction do not wait for each other — both branch off the initial stage, so they run side by side and share the cores. Excited-state jobs join the same pool rather than queueing behind the redox ladder.

The classic, OCCUPIER and excited-state jobs each run in their own directory, on the scratch disk when one is configured (`DELFIN_SCRATCH`), and their results are copied back; several side modules (stability constants, pKa, Fukui, TADF) and a single `delfin run_orca` job run ORCA in their working directory, with ORCA's scratch still on `DELFIN_SCRATCH`.

### When a job fails

Failure detection is not just ORCA's exit: an optimisation that ran out of cycles, a collapsed excited-state root and an unphysical rate count as failures even when ORCA said it terminated normally.

With `enable_auto_recovery=yes`, DELFIN classifies the failure — SCF not converged, geometry not converged, memory, MPI, frequency, excited-state problems, transient system errors — and writes a **new** input `<name>.retry1.inp` with a targeted change: tighter or looser convergence, another SCF strategy, fewer cores, more memory. The original input is never edited, and the failed output is kept as `<name>.old1.out`.

A retry continues from the job's **own** last orbitals and geometry, never from another job's. The same error type recurring escalates the strategy rather than repeating it, up to `max_recovery_attempts`.

Two failures end a job immediately: an input ORCA refuses (no retry changes that) and an error DELFIN cannot classify. Without `enable_auto_recovery=yes` there is no retry at all.

### After the jobs

**Redox potentials** come from the Gibbs energies of the charge states in `initial.out`, `ox_step_*.out`, `red_step_*.out`. `calc_potential_method` selects how: from the neutral species, step by step, or the mean of both.

**Excited states**, with `ESD_modul=yes`, add their own jobs in `ESD/`: the states you listed, then the crossing, conversion and emission rates between them. Note that in classic mode ESD's own S0 job replaces the initial job.

**IMAG** runs after each frequency job when `IMAG=yes`: a structure with an imaginary mode is displaced along it in both directions, the lower side is re-optimised, and the frequencies are recomputed — up to `IMAG_max_rounds` times. The saddle's results are archived rather than deleted.

**The reports** are written last: `DELFIN.txt` (the potentials and the provenance), `ESD.txt` (the rates), `DELFIN_Data.json`, and the DOCX with the plots. A completed run also records the CONTROL it ran with, which is what makes the next point possible.

### Recalculation

`delfin --recalc` continues a run instead of starting over. A job is kept when its output is complete **and** its input has not changed. "Changed" is decided by a fingerprint over the input file — with the core and memory lines removed, because those do not change a result — and over the files it depends on.

What an edited CONTROL causes:

| You changed | What happens |
|-------------|--------------|
| Cores, memory, timeouts, the report name | Nothing is recomputed |
| The structure keys (SMILES, converter, charge, solvent, the pre-optimisation steps) | The structure is built again, and everything that follows from it |
| Anything else | The ORCA inputs it reaches are written anew and compared; a job runs again only if its input actually came out different |

Within OCCUPIER this is split once more: keys that only the stage frequency jobs are written from do not touch the configurations, and the excited-state, IMAG and side-module keys reach no OCCUPIER input at all.

`--occupier-override <stage>=<index>` forces a different winner for a stage and recomputes what depends on it.

### Names that are easy to confuse

| | |
|---|---|
| `input.txt` / `start.txt` | Your input / DELFIN's working geometry |
| `initial_OCCUPIER/input.xyz` / `input0.xyz` | The live geometry of the first configuration / the stage's untouched start |
| `input_initial_OCCUPIER.xyz` / `initial.xyz` | The stage's winner / the copy the frequency job uses |
| `OCCUPIER.txt` / `DELFIN.txt` | Which configuration won, per stage / the potentials, for the run |
| FoB frequencies / the stage frequency job | Ranking configurations / the energies the potentials use |

---

## 5. CONTROL.txt Reference

### Input & Identity

| Key | Default | Description |
|-----|---------|-------------|
| `input_file` | `input.txt` | Geometry or SMILES input file |
| `NAME` | (empty) | Project name |
| `SMILES` | (empty) | The molecule's SMILES, shown in the report and used for checks; the structure is always read from `input_file` |
| `charge` | (required) | System charge |

### Solvation

| Key | Default | Description |
|-----|---------|-------------|
| `implicit_solvation_model` | `CPCM` | Solvation model: `CPCM` (also spelled `C-PCM`) or `SMD` |
| `solvent` | (required) | Solvent name (e.g., `acetonitrile`, `dmf`, `dcm`, `thf`, `dmso`, `acetone`) |
| `XTB_SOLVATOR` | `no` | Enable xTB ALPB solvation |
| `number_explicit_solv_molecules` | `2` | Number of explicit solvent molecules |

### Global Geometry Optimisation

| Key | Default | Description |
|-----|---------|-------------|
| `xTB_method` | `XTB2` | xTB method for pre-optimisation |
| `smiles_converter` | (required for a SMILES run) | `QUICK`, `NORMAL`, `MANTA`, `ARCHITECTOR`, `MOLSIMPLIFY` or `MACE` (own section). `GUPPY` is still read as a spelling of `MANTA` |
| `XTB_preOPT` | `no` | Run xTB geometry optimisation before DFT |
| `global_optimizer` | (empty) | Global optimisation: `GOAT`, `CREST`, or none |
| `multiplicity_global_opt` | (empty) | Override multiplicity for pre-optimisation |
| `global_opt_method` | (empty) | Method GOAT optimises with: empty = the `xTB_method`; `mlip:uma`, `mlip:mace`, `mlip:orb` or `mlip:aimnet2` = an orca-mlips machine-learned potential through ORCA's ExtOpt. Not with CREST |
| `global_opt_mlip_model` | (empty) | Model name for the orca-mlips plugin (`--model`); empty = its default |
| `global_opt_mlip_device` | `cuda` | `cuda` or `cpu`; `cuda` without a visible GPU stops the GOAT step |
| `global_opt_mlip_provider` | `auto` | ExtOpt provider: `auto` takes orca-external-tools (one model server per job) when it is installed with the backend, else orca-mlips; `oet` or `orca-mlips` forces one |
| `global_opt_gpu_stage` | `yes` | An MLIP GOAT on `cuda` runs in a GPU job of its own and the rest of the workflow in a CPU job after it (docs/MLIP_GOAT_GPU.md); `no` keeps one GPU job |
| `global_opt_time_limit` | (empty) | Time limit of that GPU job, e.g. `02:00:00`; empty = 30 min (the short GPU partitions start such a job soonest), or the workflow's limit when shorter. A GOAT that does not finish in it ends the GPU job, and the log says to raise it |
| `goat_max_workers` | (empty) | GOAT workers of an MLIP GOAT, a multiple of 4; empty = DELFIN's measured choice (docs/MLIP_GOAT_GPU.md) |
| `mlip_fast_client` | `auto` | orca-external-tools client: `auto` (measured default, the documented `oet_client`), `yes` (the same request sent with curl), `no` |
| `refuse_noncommercial_weights` | `no` | `yes` refuses MLIP weights under a non-commercial licence (`mlip:mace`) |

With `global_opt_method=mlip:<plugin>` the GOAT step runs inside the
workflow's own job, so that job must run on a node with the GPU (and the
orca-mlips environment active). The files keep their names
(`<xTB_method>_GOAT/XTB_GOAT.inp`, `output_XTB_GOAT.out`,
`XTB_GOAT.globalminimum.xyz`); `XTB_GOAT.method.json` records the method.
The ensemble's MLIP energies are a screen: for charged, open-shell or
metal-containing systems re-rank the lowest conformers with DFT. Weights:
UMA is gated (your own HuggingFace access), MACE is non-commercial
(Academic Software License). The shipped template carries
`global_opt_method`, `global_opt_mlip_model` and `global_opt_time_limit`
(empty); the other MLIP keys above are not in it. With `global_opt_method`
empty, GOAT runs with xTB exactly as before.

The older spellings are still accepted, so existing CONTROL.txt files keep
working unchanged: `XTB_preOPT` is read as the older `XTB_OPT`, and `XTB_GOAT=yes` /
`CREST=yes` as `global_optimizer=GOAT` / `global_optimizer=CREST`.

### Imaginary Frequency Elimination (IMAG)

| Key | Default | Description |
|-----|---------|-------------|
| `IMAG` | `yes` | Move a structure whose frequencies show an imaginary mode to a minimum |
| `IMAG_scope` | `all` | `all`: the initial structure and every redox step; `initial`: the initial structure only. Excited states of the ESD module are always treated when `IMAG=yes`, since a rate needs both states at minima |
| `IMAG_option` | `2` | How OCCUPIER schedules IMAG |
| `allow_imaginary_freq` | `-50` | Imaginary frequencies smaller in magnitude than this (cm⁻¹, written ≤ 0) are numerical noise: IMAG leaves them and ESD rates are computed. The old template value `0` is read as `-50`; to treat every imaginary mode, write e.g. `-0.1` |
| `IMAG_sp_energy_window` | `1e-5` | A displaced single point must lie this far (Eh) below a single point at the saddle to be taken — a noise floor; which modes are worth removing is `allow_imaginary_freq`'s question. The old template value `1e-3` is read as `1e-5` |
| `IMAG_optimize_candidates` | `no` | Optimise the displaced structures instead of single points |
| `IMAG_max_rounds` | `2` | Most rounds per structure; each round costs one frequency calculation |

One round: the geometry in the structure's `.hess` is displaced along the
imaginary mode both ways (the atom that moves most by 0.3 Å, times
`IMAG_displacement_scale`), a single point of the same state is computed at
each, and the lower one — if it lies below the saddle — is re-optimised with
frequencies. If neither lies lower, the displacement is halved, at most twice.
Everything runs on the structure's own input, in place: the method, reference
and per-atom basis stay as written, jobs appended to the input run again at
the new geometry, and afterwards `.out`, `.xyz`, `.hess` and `.gbw` all belong
to the final geometry. Each round's saddle is kept in `<step>_IMAG/round<n>/`.

### Properties of Interest

| Key | Default | Description |
|-----|---------|-------------|
| `calc_prop_of_interest` | `no` | Calculate additional properties |
| `properties_of_interest` | `IP,EA` | Properties to calculate |
| `reorganisation_energy` | `lambda_p,lambda_m` | Reorganisation energy types |

### Redox Workflow

| Key | Default | Description |
|-----|---------|-------------|
| `calc_initial` | `yes` | Calculate initial (neutral) state |
| `oxidation_steps` | (empty) | **Which** oxidation steps to run, as a list: `1`, `1,2` or `1,2,3`. Not a count — `oxidation_steps=2` runs only the second step, whose chain assumes the first one ran |
| `reduction_steps` | (empty) | Which reduction steps to run, same form |
| `method` | (required) | Workflow method: `classic`, `manually`, or `OCCUPIER` |
| `calc_potential_method` | `2` | Potential calculation method |

### ESD Module (Excited-State Dynamics)

| Key | Default | Description |
|-----|---------|-------------|
| `ESD_modul` | `no` | Enable excited-state dynamics |
| `ESD_modus` | `TDDFT` | Method: `TDDFT`, `deltaSCF`, or `hybrid1` |
| `ESD_T1_opt` | `uks` | T1 optimisation method: `uks` or `tddft` |
| `ESD_frequency` | `yes` | Run frequency calculation for ESD states |
| `states` | (empty) | Electronic states to compute, e.g. `S1,T1,S2,T2`. S1–S6 and T1–T6; a listed `S0` is dropped because S0 is always computed |
| `ISCs` | (empty) | Intersystem crossing rates, e.g. `S1>T1,T1>S1` |
| `ICs` | (empty) | Internal conversion rates, e.g. `S1>S0`. ORCA's ESD(IC) ends in the reference state, so singlets go `Sn>S0` and triplets `Tn>T1` |
| `emission_rates` | (empty) | Emission rates: `f` (fluorescence), `p` (phosphorescence) |

These four are **empty on purpose**: excited-state work is opt-in, and `ESD_modul=yes`
alone computes nothing. List the states and transitions you want. ESD also requires
`method=classic` — with `OCCUPIER` or `manually` the ESD module is skipped (the
log says so) and the rest of the run goes ahead.
| `phosp_IROOT` | `1,2,3` | Phosphorescence IROOT sublevels |
| `phosp_keywords` | (empty) | Additional phosphorescence keywords |
| `fluor_keywords` | (empty) | Additional fluorescence keywords |
| `TROOTSSL` | `-1,0,1` | TROOT spin sublevels |
| `addition_S0` | (empty) | Additional S0 ORCA keywords |
| `DOHT` | `TRUE` | Duschinsky/Herzberg-Teller coupling |
| `ESD_LINES` | `LORENTZ` | Broadening function |
| `ESD_LINEW` | `50` | Line width |
| `ESD_INLINEW` | `250` | Input line width |
| `ESD_NPOINTS` | `auto` | Points of the ISC/IC correlation-function grid; `auto` lets ORCA choose |
| `ESD_MAXTIME` | `auto` | Time window of the ISC/IC correlation function (a.u.); `auto` lets ORCA choose it from the linewidth. The older template's `12000` (290 fs) is read as `auto`: it cut the correlation function off early (formaldehyde ISC 2.3x too fast, IC rate negative) |
| `hybrid1_geom_MaxIter` | `60` | Max geometry iterations for hybrid1 |

### xTB Hyperpolarizability (sTD-DFT-xTB)

| Key | Default | Description |
|-----|---------|-------------|
| `hyperpol_xTB` | `no` | Enable xTB hyperpolarizability |
| `hyperpol_xTB_xyz` | `start.txt` | Input geometry |
| `hyperpol_xTB_preopt` | `none` | Pre-optimisation method |
| `hyperpol_xTB_engine` | `std2` | Calculation engine |
| `hyperpol_xTB_bfw` | `no` | Bandwidth-filtered weights |
| `hyperpol_xTB_wavelengths` | `1064` | Wavelengths in nm, comma-separated for several (`1064,532`); `none` or `static` for the static tensor only |
| `hyperpol_xTB_energy_window` | `15.0` | Energy window (eV) |

### xTB TADF Screening

| Key | Default | Description |
|-----|---------|-------------|
| `tadf_xTB` | `no` | Enable TADF screening |
| `tadf_xTB_xyz` | `start.txt` | Input geometry |
| `tadf_xTB_preopt` | `none` | Pre-optimisation method |
| `tadf_xTB_excited_method` | `stda` | Excited-state method |
| `tadf_xTB_bfw` | `no` | Bandwidth-filtered weights |
| `tadf_xTB_energy_window` | `10.0` | Energy window (eV) |
| `tadf_xTB_run_t1_opt` | `yes` | Optimize T1 state |

### Thermodynamics

| Key | Default | Description |
|-----|---------|-------------|
| `thermodynamics` | `no` | Enable thermodynamics workflow |
| `thermodynamics_mode` | (empty) | Mode: `auto` or `reaction` |
| `thermodynamics_reaction` | the template's own pattern | Reaction SMILES: `a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}...`; spin per species with `{SMILES\|m=3}`, `{SMILES\|occ=yes}`, `{SMILES\|m=1\|bs=1,1}` (see below) |
| `n_explicit_solvent` | `6` | Number of explicit solvent molecules |
| `logK_exp` | (empty) | Experimental log K for comparison |
| `thdy_smiles_converter` | `NORMAL` | Converter: `QUICK`, `NORMAL`, `MANTA`, `ARCHITECTOR`, `MOLSIMPLIFY`, `MACE`, `RXEMBED`, `MOLASSEMBLER`, `METALLOGEN` or `MECOBI` |
| `thdy_preopt` | `xtb` | Pre-optimisation: `none`, `xtb`, `crest` or `goat` |

**Charge and spin of each species in `thermodynamics_reaction`.** The charge is
the sum of the formal charges written in the SMILES (`[Fe+2]`, `[O-]`). The
spin is chosen per species, after the SMILES and inside the braces:

| Written | Meaning |
|---------|---------|
| `{SMILES}` | default: with a metal OCCUPIER finds the spin, without a metal the species is a singlet (m=1) |
| `{SMILES\|m=3}` | multiplicity set by hand (here a triplet); no OCCUPIER run for this species |
| `{SMILES\|occ=yes}` | OCCUPIER finds the spin, also for a species without a metal |
| `{SMILES\|m=5\|occ=no}` | the same as `m=5`, said explicitly |
| `{SMILES\|m=1\|bs=1,1}` | broken symmetry NA,NB as in the OCCUPIER sequences (m = \|NA-NB\|+1) |
| `{input}` | the main calculation of this CONTROL.txt; takes no options |

Example, a high-spin complex and triplet O2 giving a peroxo adduct whose spin
OCCUPIER determines:

```ini
thermodynamics_reaction={[Fe+2](N)(N)(N)(N)|m=5} + {[O][O]|m=3} >>> {[Fe+2]1(N)(N)(N)(N)OO1|occ=yes}
```

Nothing is guessed. A species without a metal and with an odd number of
electrons (a radical such as `{[CH3]}`) is reported before the run: give `m=2`
(or `m=4`), or `occ=yes`. The same holds for a multiplicity that does not fit
the electron count, for `m=` together with `occ=yes`, and for an unknown
option. The report `STABILITY.txt` lists for every species its charge,
multiplicity, broken symmetry and where the spin came from.

### Electrical Properties

| Key | Default | Description |
|-----|---------|-------------|
| `elprop_Dipole` | `no` | Calculate dipole moment |
| `elprop_Quadrupole` | `no` | Calculate quadrupole moment |
| `elprop_Hyperpol` | `no` | Calculate hyperpolarizability |
| `elprop_Polar` | `no` | Calculate polarizability |
| `elprop_PolarVelocity` | `no` | Velocity-gauge polarizability |
| `elprop_PolarDipQuad` | `no` | Dipole-quadrupole polarizability |
| `elprop_PolarQuadQuad` | `no` | Quadrupole-quadrupole polarizability |

### deltaSCF Settings

| Key | Default | Description |
|-----|---------|-------------|
| `deltaSCF_DOMOM` | `true` | Use MOM (Maximum Overlap Method) |
| `deltaSCF_PMOM` | `false` | Use PMOM |
| `deltaSCF_keepinitialref` | `true` | Keep initial reference |
| `deltaSCF_SOSCFHESSUP` | `LSR1` | SOSCF Hessian update method |
| `deltaSCF_keywords` | `FreezeAndRelease` | Additional deltaSCF keywords |
| `deltaSCF_maxiter` | `300` | Max SCF iterations |
| `deltaSCF_SOSCFConvFactor` | `500` | SOSCF convergence factor |
| `deltaSCF_SOSCFMaxStep` | `0.1` | SOSCF maximum step size |

### TD-DFT Settings

These keys reach every `%tddft` block DELFIN writes: the S0 absorption check,
every excited-state optimisation, the deltaSCF and hybrid1 check jobs, and the
ESD(ISC/IC/FLUOR/PHOSP) rate jobs. `KEY=?` in CONTROL.txt prints what a key
does and runs on the default.

| Key | Default | Description |
|-----|---------|-------------|
| `TDDFT_nroots` | `15` | Number of excited states (NRoots). Must reach the highest root a job asks for. |
| `TDDFT_maxdim` | `auto` | Davidson expansion space **in units of NRoots**: ORCA holds MaxDim × NRoots vectors. `auto` writes ORCA's own default, 10 (upper end of the 5–10 the ORCA manual recommends). |
| `TDDFT_maxiter` | `500` | Most Davidson iterations (MaxIter). `auto` leaves ORCA's own limit (100 in ORCA 6). |
| `TDDFT_TDA` | `TRUE` | Tamm-Dancoff approximation; `FALSE` is full TD-DFT (RPA). Applies to the rate jobs too, so states and rates share one level. |
| `TDDFT_followiroot` | `true` | Follow the optimised state by overlap when roots reorder. |
| `TDDFT_SOC` | `false` | DoSOC in state and check jobs. ISC and phosphorescence switch it on themselves. |
| `TDDFT_additions` | *(empty)* | Any other ORCA `%tddft` keyword, verbatim, `;`-separated, into every block — e.g. `DoNTO true; NTOThresh 1e-4; ETol 1e-7; EWin -5,10`. Keywords with their own key above, or set per job (iroot, irootmult, triplets, sroot, troot, trootssl, nacme, etf), are refused. |

Older spellings still work and mean the same key: `TDDFT_TDDFT_maxiter` and
`ESD_TDDFT_maxiter` → `TDDFT_maxiter`; `ESD_nroots`, `ESD_maxdim`, `ESD_TDA`,
`ESD_followiroot`, `ESD_SOC` → their `TDDFT_` names. A rate job can still get
its own root count with `ESD_ISC_NROOTS`, `ESD_IC_NROOTS`, `ESD_FLUOR_NROOTS`
or `ESD_PHOSP_NROOTS`.

### Manual Multiplicity Settings (for `method=manually`)

| Key | Description |
|-----|-------------|
| `multiplicity_0` | Multiplicity of the state at `charge`; empty lets the starting multiplicity stand (`multiplicity_global_opt`, else the parity of the electron count). With `method=OCCUPIER` the initial OCCUPIER run picks it itself |
| `BrokenSym_0` | Broken symmetry specification for initial state; not applied by `method=manually`, whose initial job runs without one (OCCUPIER and `--imag` read it) |
| `multiplicity_ox1` / `BrokenSym_ox1` | First oxidation step (charge + 1) |
| `multiplicity_ox2` / `BrokenSym_ox2` | Second oxidation step (charge + 2) |
| `multiplicity_ox3` / `BrokenSym_ox3` | Third oxidation step (charge + 3) |
| `multiplicity_red1` / `BrokenSym_red1` | First reduction step (charge - 1) |
| `multiplicity_red2` / `BrokenSym_red2` | Second reduction step (charge - 2) |
| `multiplicity_red3` / `BrokenSym_red3` | Third reduction step (charge - 3) |

The `multiplicity_ox*` / `multiplicity_red*` keys are ignored with `method=OCCUPIER`: OCCUPIER picks multiplicity and broken symmetry per charge itself from its sequence. They are needed only for `method=manually`, where you set multiplicity and broken symmetry of every state yourself: a switched-on oxidation or reduction step with an empty multiplicity is refused at validation and at the run start, never filled (filling is what `method=classic` does). A recalc of a folder that already ran only warns about such a slot and keeps the starting multiplicity it ran with, in the run, in the dashboard's Recalc tab and in the agent's verdict on `delfin --recalc`. The message suggests the parent's one-electron neighbours M-1 / M+1; any value of the right parity is accepted. A set multiplicity must fit the electron count of its charge (N_q = N_0 - q electrons; M odd exactly when N_q is even, and M - 1 <= N_q: no more unpaired electrons than electrons): otherwise validation refuses it and names the allowed neighbours M-1 / M+1, it is never changed. The refusal holds for the keys the run uses and for an exact electron count. Keys used: `multiplicity_global_opt` with every method; `multiplicity_0` with every method when the run builds its structure from a SMILES and `multiplicity_global_opt` is empty (the constructor funnel reads it; QUICK, NORMAL and legacy MANTA do not, but the check counts every SMILES build alike on purpose, since it should not depend on the converter routing and a wrong parity is wrong for the state whoever reads it; the run checks it on the SMILES count before the build); with `co2_coordination=on` and a method other than OCCUPIER the multiplicity and `BrokenSym_*` of `co2_species_delta`, which the CO2 module reads for certain; with `co2_coordination=on` and any method a set `co2_multiplicity` (1 or more), which replaces that multiplicity and must fit the state of `co2_species_delta`; with `method=manually` `multiplicity_0` and `BrokenSym_0` (its initial job and the reorganisation-energy neutral single point run in that state) and the keys of every oxidation or reduction step switched on; with `method=classic` `multiplicity_0` only for the ESD S0 IP/EA job (classic computes its DFT states with the lowest parity spin); with `method=OCCUPIER` `multiplicity_0` for the reorganisation-energy single point (as a fallback when OCCUPIER has no result); with `IMAG=yes` the `BrokenSym_*` of the states IMAG re-runs. A multiplicity below 1 is refused on any count. Exact: counted on coordinates naming only known elements, or on a SMILES that names no metal and that RDKit sanitises. Next to a metal RDKit's hydrogens can differ from the structure the converter builds (it puts one H on an unbracketed phosphorus bound to Au), so a misfit counted on such a SMILES is a warning and the run start checks again on the built structure. A misfit in a key the run does not read is a warning that says who may still read it (OCCUPIER without its OCCUPIER.txt, the CO2 module, IMAG). A set `BrokenSym_*` pair NA,NB must have the parity of the multiplicity set with it; a multiplicity other than |NA-NB|+1, or NA < NB, is a warning, shown with the multiplicity hints at Submit. Both common spellings run the same: the high-spin multiplicity NA+NB+1 (as in the ORCA manual) and the broken-symmetry multiplicity |NA-NB|+1, because ORCA converges the high-spin state first and then flips to the broken-symmetry state. With `method=classic` every DFT state, the starting one included, runs in the lowest spin state its parity allows (M=1 for an even, M=2 for an odd electron count); with transition metals present a warning says so once per run. A set `multiplicity_global_opt` acts with classic only on the geometry before DFT (structure build, xTB pre-optimisation, GOAT, CREST, solvator). The Submit check and the run say so once, in one note that also names a set `multiplicity_0` classic does not read; a key of the wrong parity keeps its own message instead. DELFIN.txt, `delfin --report` and the calculation index state the multiplicity the DFT steps ran with. For a triplet or other high-spin ground state use `method=manually` or `method=OCCUPIER`.

### Level of Theory

| Key | Default | Description |
|-----|---------|-------------|
| `functional` | `PBE0` | Exchange-correlation functional |
| `disp_corr` | `D4` | Dispersion correction |
| `ri_jkx` | `RIJCOSX` | RI approximation |
| `relativity` | `ZORA` | Scalar-relativistic Hamiltonian: `ZORA`, `IORA`, `DKH` (= `DKH2`), `DKH1`, `X2C`, `DLU-X2C` or `none` (with `none` a 4d/5d/4f metal gets the def2 bases with the def2-ECP written on its atom line and `def2/J`, not the `_rel` bases; a `metal_basisset` that is not def2 is kept as given, without an ECP). See *Relativistic treatment* below |
| `relativity_basis` | `auto` | `auto`: under DKH and X2C a `*_rel` key left at the template value follows the Hamiltonian; `as_given`: the `*_rel` keys are written as they are |
| `relativity_one_center` | (empty) | `on` writes `Rel1C`, `off` writes `RelFull`, empty leaves ORCA's choice; `on` is refused with X2C/DLU-X2C |
| `soc_operator` | (empty) | Spin-orbit operator of the ESD ISC and phosphorescence jobs (`RI-SOMF(1X)`, `VEFF-SOC`, ...); empty is ORCA's default `RI-SOMF(1X)` |
| `aux_jk` | `def2/J` | Auxiliary basis (non-relativistic) |
| `aux_jk_rel` | `SARC/J` | Auxiliary basis (relativistic) |
| `main_basisset` | `def2-SVP` | Main basis set |
| `main_basisset_rel` | `ZORA-def2-SVP` | Main basis set (relativistic) |
| `metal_basisset` | `def2-TZVP` | Metal basis set |
| `metal_basisset_rel` | `SARC-ZORA-TZVP` | Metal basis set (relativistic) |
| `first_coordination_sphere_metal_basisset` | `no` | Use metal basis set for first coordination sphere |
| `first_coordination_sphere_scale` | `1.3` | Bond detection scale factor |
| `geom_opt` | `OPT` | Geometry optimisation keyword |
| `freq_type` | `FREQ` | Frequency keyword |
| `initial_guess` | `PModel` | SCF initial guess |
| `temperature` | `298.15` | Temperature (K) |
| `maxiter` | `125` | Max SCF iterations |
| `qmmm_option` | `QM/PBEH-3c` | QM/MM level for QM/MM regions |

DELFIN automatically selects relativistic settings when 4d/5d transition metals are detected.

#### Relativistic treatment

`relativity` applies to systems with a 4d, 5d, 4f or 5f metal; a metal-free or
3d-only system runs without a Hamiltonian whatever it says. DELFIN offers every
scalar-relativistic Hamiltonian of ORCA 6.1.1:

| Value | When it is the better choice | Bases (`*_rel` keys left at the template) |
|---|---|---|
| `ZORA` (template) | Robust default for structures and energies of 4d/5d/4f complexes | ZORA-def2-SVP, SARC-ZORA-TZVP on the metal, SARC/J |
| `X2C` | ORCA's recommended Hamiltonian: analytic gradients, full picture change; first choice for all-electron optimisations and core properties of elements up to Rn | x2c-SVPall, x2c-TZVPall on the metal, x2c/J |
| `DLU-X2C` | X2C with the diagonal local approximation: faster for large systems, within 0.03 mEh of X2C on [PdCl4]2- | as X2C |
| `DKH` (= `DKH2`) | Second-order Douglas-Kroll-Hess, the standard for correlated wavefunction work and for cc-pVnZ-DK / ANO-RCC bases; with ANO-RCC (H-Cm) the only family that has bases for Fr and Ra | DKH-def2-SVP, SARC-DKH-TZVP on the metal, SARC/J |
| `DKH1` | First-order DKH, for comparisons only | as DKH |
| `IORA` | Infinite-order regular approximation, for comparisons where ZORA's gauge dependence matters; ORCA has no IORA-contracted bases, so the ZORA families are used | as ZORA |
| `none` | def2 bases with the small-core def2-ECP on Rb-Rn (the ECP carries the scalar-relativistic effects of the core); no spin-orbit coupling is possible | def2-SVP, def2-TZVP + def2-ECP, def2/J |

Under DKH and X2C a `main_basisset_rel`, `metal_basisset_rel` or `aux_jk_rel`
that is empty or holds the template value follows the Hamiltonian as listed,
and the run log warns "template ZORA bases replaced by X2C bases (...); to keep
them set relativity_basis=as_given". A value you set is written as given, with
a warning when it was contracted for another Hamiltonian (absolute energies
shift by several Eh); with `relativity_basis=as_given` the template's ZORA bases
are kept and the same warning names the basis of the job's family. ZORA and
IORA inputs are the same as before.

Refused before any input is written, each with its reason: values ORCA 6.1.1
does not run (`DKH3`, `IORAMM`, `NESC`, `RESC`, the removed `ZORA/RI` variants),
`relativity_one_center=on` with X2C, a def2 (ECP) basis on any atom under a
Hamiltonian, `def2/J` or `def2/JK` as the Coulomb fitting set with all-electron
heavy atoms (`aux_jk_rel` under a Hamiltonian, `aux_jk` without one: about
180-190 Eh error in the RI-J energy, ORCA only warns), an element without a basis of the
Hamiltonian's family (an iodide or stannane next to a 4d metal under ZORA or
DKH, an actinide under X2C), and spin-orbit coupling (`TDDFT_SOC=true`, ESD
ISC, phosphorescence with `ESD_PHOSP_DOSOC=true`) while any atom carries an
ECP: ORCA has no spin-orbit integrals for ECPs. For a heavy metal, choose ZORA,
DKH or X2C so every atom is all-electron. A metal-free molecule (an organic
iodide) runs without a Hamiltonian whatever `relativity` says, so the route
there is an all-electron main basis with its own fitting set:
`main_basisset=x2c-SVPall` with `aux_jk=x2c/J` (H-Rn). With the template's
`def2/J` the RI-J energy of HI is off by 182 Eh, and the start check refuses it.

`relativity=none` with an actinide is a warning, not a refusal: def2 has
neither a basis nor an ECP for it, so the run keeps the ZORA-contracted bases
without a Hamiltonian and is not relativistic. Set `relativity=ZORA` or `DKH`
for a relativistic run (X2C has no actinide basis).

ORCA uses the one-centre approximation automatically for ZORA, IORA and DKH
gradients and Hessians (OPT, FREQ), not for single points; on [PdCl4]2- the two
differ by 0.66 kcal/mol (ZORA). `relativity_one_center=on` makes the single
points one-centre too.

### Reference Values

`E_ref` sits in the Calculation section. The experimental comparison keys below
are **optional** and are not written by `delfin --define` — paste in the ones
you want and the report gains an "Experimental properties" section.

| Key | Default | Description |
|-----|---------|-------------|
| `E_ref` | (auto) | Reference electrode potential override (V vs SHE) |
| `Literature_reference` | (empty) | Literature reference |
| `reference_CV` | `V Vs. Fc+/Fc` | Reference convention |
| `E_00_exp` | (empty) | Experimental E₀₀ for comparison |
| `E_red_exp` / `E_red_2_exp` / `E_red_3_exp` | (empty) | Experimental reduction potentials |
| `E_ox_exp` / `E_ox_2_exp` / `E_ox_3_exp` | (empty) | Experimental oxidation potentials |
| `*E_red_exp` / `*E_ox_exp` | (empty) | Excited-state experimental potentials |

### Prints

| Key | Default | Description |
|-----|---------|-------------|
| `print_MOs` | `no` | Print molecular orbital information |
| `print_Loewdin_population_analysis` | `no` | Print Loewdin population analysis |

### Resource Settings

| Key | Default | Description |
|-----|---------|-------------|
| `PAL` | `48` | Number of CPU cores for ORCA |
| `maxcore` | `4500` | Memory per core (MB) |
| `parallel_workflows` | `yes` | Run ox/red workflows in parallel (auto-splits PAL) |
| `pal_jobs` | `4` | Number of parallel job slots |
| `enable_job_timeouts` | `no` | Stop jobs that pass their limit. Not set means off. The limit counts computing time (CPU time per allocated core), not wall-clock time, so a job that uses fewer CPUs than its cores reaches it later. Any job, also one waiting without CPU, is stopped after ten times its limit in wall-clock time; that backstop is the only limit for a job whose processes DELFIN does not see (started from a helper thread or a workflow's local pool, or not through DELFIN's process registry). No job declares its kind yet, so every job gets the largest of the four limits: with yes and the defaults a single point may run 36 h (it was cut at 3 h before). The four limits are hours above zero (fractions allowed); any other value is ignored with a warning and its default is used. The defaults apply on every path, also to configs built without the keys |
| `job_timeout_hours` | `36` | Limit of a job that declares no kind (all jobs at present); such a job gets the largest of this and the three limits below |
| `opt_timeout_hours` | `14` | Limit of a job declared a geometry optimisation; at present only raises the limit of undeclared jobs |
| `frequency_timeout_hours` | `36` | Limit of a job declared a frequency calculation; at present only raises the limit of undeclared jobs |
| `sp_timeout_hours` | `3` | Limit of a job declared a single point; at present only raises the limit of undeclared jobs |

### MANTA Settings

The builder and its funnel. The template `delfin --define` writes has no
MANTA block; add the keys you need (each has the default below). `KEY=?` in a
CONTROL file prints a key's own explanation.

**Building the ensemble**

| Key | Default | Description |
|-----|---------|-------------|
| `MANTA_QUALITY` | `extreme` | How thorough: `fast`, `normal`, `max`, `extreme` |
| `MANTA_SEEDS` / `MANTA_NUM_CONFS` | (empty) | Override the seed and conformer counts the quality implies |
| `MANTA_CONSTRUCTION` | `champion` | The flag set the builder runs with: `champion`, `builder`, `default` |
| `MANTA_MAX_ISOMERS` | `0` | `0` means no cap on the isomers built; a number shrinks the search, not just the answer |
| `MANTA_BINDING_MODES` | `yes` | Enumerate binding modes |
| `MANTA_HAPTO` | `auto` | Hapticity: `auto`, `on`, `off` (with `off` the MANTA builder refuses a hapto SMILES instead of approximating it; GUPPY's seeded fallback starts can still approximate it) |
| `MANTA_UFF` | `yes` | Force-field refinement of the organic periphery (never on a free metal centre) |
| `MANTA_DETERMINISTIC` | `yes` | Same SMILES in, same ensemble out (on the same commit and environment) |
| `MANTA_ENV` | (empty) | `KEY=VALUE` pairs passed to the builder verbatim — the escape hatch |

**Gates** (each drops frames that are wrong, never frames that are merely unusual)

The gates are the one deliberate difference between a CONTROL run and `delfin-manta` / the dashboard MANTA button: a pipeline optimises the frames it gets, and a torn frame at the head of the ordering costs a whole DFT chain, so CONTROL switches these on; the command line and the dashboard build the same champion without them and return the full ensemble. With all three set to `no` a CONTROL run builds exactly what `delfin-manta` builds.

| Key | Default | Description |
|-----|---------|-------------|
| `MANTA_CLEAN_GATE` | `yes` | Drop collapsed bonds and decoordinated metals; the inter-ligand clash test measured against the van der Waals sum is off unless `DELFIN_FFFREE_CLEAN_GATE_CLASH_VDW=1` |
| `MANTA_TOPOLOGY_GATE` | `yes` | Drop frames with a bond the consensus says is not there |
| `MANTA_DEDUP` | `yes` | Remove permutation duplicates |

**The funnel: screen → optimise → refine**

| Key | Default | Description |
|-----|---------|-------------|
| `MANTA_SCREEN` | (empty) | Single-point method: `none`, `clash`, `gfnff`, `gfn0`, `gfn1`, `gfn2`, `gxtb` |
| `MANTA_SCREEN_ABOVE` | `30` | Screen first only above this many frames |
| `MANTA_SCREEN_KEEP` | `all` | How many survivors go on to the optimisation |
| `MANTA_OPT` | `xtb` | Optimise the survivors: `none`, `xtb`, or `xtb_held_shell` (metal and donor atoms held in place) |
| `MANTA_OPT_METHOD` | (empty) | Override the xTB method used there |
| `MANTA_MULTIPLICITIES` | `auto` | Which multiplicities every frame is screened and optimised at. Frames are ranked within each multiplicity, never across; the job continues with the best frame at the `auto` multiplicity (else the lowest listed), and `GUPPY/best_coordniation_M<m>.xyz` holds the best frame of each |
| `MANTA_REFINE` | `goat` | Refine the best: `none`, `goat`, `crest` |
| `MANTA_REFINE_TOPK` | `0` | How many of the best go into the refinement (ceiling 10) |
| `MANTA_RMSD_CUTOFF` | `0.3` | Deduplication distance in Å |
| `MANTA_ENERGY_WINDOW` | `25.0` | Energy window in kcal/mol |
| `MANTA_PARALLEL_JOBS` | `auto` | Parallel frame jobs; `auto` is PAL/4 |
| `MANTA_TIME_BUDGET` | `3600` | Seconds the build may take before it is stopped |

Every `MANTA_*` key falls back to its `GUPPY_*` predecessor, so a CONTROL file
written before the rename keeps working and means the same thing. Still read:
`GUPPY_RUNS` (`20`), `GUPPY_SEED` (`31`), `GUPPY_GOAT` (the refinement top-k, not a
number of runs), `GUPPY_PARALLEL_JOBS`, and the bare `GUPPY=yes`, which means
`smiles_converter=MANTA`.

The same funnel, with a WEDDELL selection in front, runs behind every
constructor and behind `smiles_converter=AUTO` / `BEST` when a CONTROL file asks
for it (`SELECTION`, `PRESET`, `MANTA_SCREEN_ORDER`, `MANTA_SPIN_CARRY`,
`MANTA_SPIN_WINDOW`, `MANTA_BRANCHES`, `AUTO_THOROUGH`): see
[CONSTRUCTOR_FUNNEL.md](CONSTRUCTOR_FUNNEL.md).

**GUPPY = geometry, OCCUPIER = spin.** The funnel hands the pipeline
coordinates and nothing else: no multiplicity list, order, pruning or
broken-symmetry hint reaches OCCUPIER, which keeps its own parity-based
sequences and selection rules. Plain GFN2 is not trusted with spin states (a
too-low multiplicity first in 53 % of 300 archived OCCUPIER systems, median
gap error 34 kcal/mol), so with several `MANTA_MULTIPLICITIES` it only orders
frames within one multiplicity. `MANTA_SPIN_CARRY` is advisory: it writes
`GUPPY/spin_carry.json` for the report, and OCCUPIER does not read it.

### Error Recovery

| Key | Default | Description |
|-----|---------|-------------|
| `enable_auto_recovery` | `yes` | Enable automatic ORCA error recovery |
| `max_recovery_attempts` | `3` | Maximum retry attempts per job |
| `enable_adaptive_parallelism` | `yes` | Adapt parallelism on resource failures |
| `enable_performance_metrics` | `yes` | Track performance metrics |

### OCCUPIER Settings

| Key | Default | Description |
|-----|---------|-------------|
| `OCCUPIER_candidates` | `auto` | Where OCCUPIER's spin candidates come from; one switch, four modes: `auto`, `custom`, `dcount`, `dcount_all` (table under "Candidates from the d count" above). Both d-count modes need no ladder of their own and fall back to it, with the reason in `OCCUPIER.txt`. The template writes the choice list `[auto\|custom\|dcount\|dcount_all]`, which left untouched runs as `auto`; a bracket with one mode (`[dcount]`) is that mode, a list of several runs as `auto` with a warning. `manually` is read as `custom`, and the older key `OCCUPIER_method=auto\|manually` is still read; where both are set and disagree, `OCCUPIER_candidates` wins. An unknown value warns (with a did-you-mean), says so in `OCCUPIER.txt` and runs as `auto`. A change of wording only (the choice list to `auto`, `manually` to `custom`, the older key to the new one) is no change for a recalc. |
| `OCCUPIER_method` | `auto` | Older name of `OCCUPIER_candidates` (`auto`, or `manually` = `custom`), still read. |
| `metal_oxidation_state` | (empty) | With `OCCUPIER_candidates=dcount` or `dcount_all`: the oxidation state of the metal in the starting structure (e.g. `+3`), used instead of the one read from the SMILES. Empty reads it from the SMILES. With a start geometry and no SMILES, setting it lets dcount run (the metal is taken from the geometry). |
| `OCCUPIER_initial_bs` | `auto` | Expert key, read only with OCCUPIER_candidates=dcount or dcount_all and written in no template: whether the starting structure (initial stage, no charge change) also gets ligand-radical and broken-symmetry candidates. auto (default, nothing to set): only with redox-active ligand units on the metal (catecholate, iminosemiquinone, phenylenediamide, dithiolene, formazanate, an N^N diimine such as bpy, phen, terpy, bipyrimidine, pyridyl-imine, pyridyl-triazole or pyrazolylpyridine, porphyrin, phthalocyanine, corrole), one ligand radical per unit (two chelating units in one molecule count twice, terpy or a porphyrin once) and three in all, the ligand-to-ligand states with two or three units only; a complex without one (aqua, ammine, halide, phosphine, CO, acac) gets its metal spins only. yes: one, two and three ligand radicals for every complex. no: metal spins only. Any other value warns and runs as auto. The log and OCCUPIER.txt say in one line what auto chose and why. |
| `OWN_TREE_PURE_WINDOW` | `3` | Pure spin state window |
| `OWN_progressive_from` | `no` | Progressive tree expansion |
| `fob_equal_weights` | `yes` | Equal weights for FoB calculations |
| `OCCUPIER_compare` | `FSPE` | Energy OCCUPIER ranks configurations by: `FSPE` (electronic) or `G` (Gibbs; adds a frequency run per candidate). The former key `frequency_calculation_OCCUPIER` is still accepted. |
| `occupier_selection` | `tolerance` | Selection method: `tolerance`, `truncation`, or `rounding` |
| `occupier_precision` | `3` | Precision for selection |
| `occupier_epsilon` | `5e-4` | Energy tolerance (Hartree) |
| `clean_override_window_h` | `0.002` | Clean state override window (Hartree) |
| `clean_quality_improvement` | `0.05` | Quality improvement threshold (Hartree) |
| `clean_quality_good` | `0.05` | Good quality threshold (Hartree) |
| `maxiter_occupier` | `125` | Max SCF iterations for OCCUPIER |
| `geom_opt_OCCUPIER` | `OPT` | Geometry optimisation keyword |
| `pass_wavefunction` | `no` | Pass wavefunction between OCCUPIER stages |
| `approximate_spin_projection_APMethod` | `2` | Spin projection method (Noodleman/Ruiz/Yamaguchi) |

### ORCA Base Overrides

| Key | Description |
|-----|-------------|
| `keyword:<job>=[...]` | ORCA `!` keywords for the jobs `<job>` names |
| `additions:<job>=[...]` | ORCA `%` blocks, one-line `%` settings or `!` lines for the jobs `<job>` names |

`<job>` is a job's name (its `%base`, else its input file name: `initial`,
`ox_step_1`, `S0`, `S1`, `T1_TDDFT`, `S1_T1_ISC_msp1`, ...), an OCCUPIER
folder (`initial_OCCUPIER`: every run in it), a pattern (`S*`, `*_ISC*`), or
`all`. Several entries reach a job in the order `all`, patterns, own name, so
the most specific wins.

Values are merged the way ORCA reads an input (ORCA 6.1.1 manual, section 2.1):

- A keyword replaces the member of its family the job has — `VeryTightSCF`
  for `TightSCF`, `DEFGRID3` for the grid, `B3LYP` for the functional,
  `TightOpt` for `Opt`. ORCA does not take the last of two such keywords.
- A block variable replaces the job's own value or is added to the block;
  `%scf maxiter 500 end` changes MaxIter, it does not add a second `%scf`.
- What DELFIN decides per job is left alone, with a hint: `%pal`/`PALn`,
  `%maxcore`, `%base`, `%moinp`/`MORead`, `%coords` (a bare `* xyz` block is
  reported as an error), the run type
  (`SP`, `OptTS`, ...), and the ESD module's `%tddft` roots
  (`iroot`, `irootmult`, `triplets`, ...).
- For `all` and patterns, a method keyword (functional, basis, dispersion,
  ...) only replaces what a job has — it is never added to an xTB job — and a
  block that starts a calculation of its own (`%tddft`, `%eprnmr`, a bare
  `%cpcm`, ...) only joins jobs that already run it. TD-DFT settings that
  have a `TDDFT_*` key are set there.

```ini
keyword:all=[VeryTightSCF DEFGRID3]
additions:initial=[
%scf
  maxiter 500
end
]
additions:S1_TDDFT=["%tddft maxiter 300 end"]
```

The Submit tab reports a malformed override key or block text that is not
ORCA input as an error, and a name no job has, or a setting DELFIN keeps, as a
hint. Keywords are not checked against ORCA's vocabulary: ORCA reports an
unknown one when the job runs.

### CO2 Coordination

| Key | Default | Description |
|-----|---------|-------------|
| `co2_coordination` | `off` | CO2 coordination mode |
| `co2_species_delta` | `0` | CO2 species delta |

---

## 6. CLI Reference

### Main command: `delfin`

```bash
delfin [WORKSPACE] [OPTIONS]
```

| Option | Description |
|--------|-------------|
| `WORKSPACE` | Workspace directory (default: current directory) |
| `-D`, `--define[=FILE]` | Generate CONTROL.txt + input file and exit. `.xyz` files are auto-converted |
| `--overwrite` | Overwrite an existing CONTROL.txt. An existing input file is kept, except that an `.xyz` given to `--define` is always converted into `input.txt`, replacing one that exists |
| `--control FILE` | Use a specific CONTROL.txt |
| `--recalc` | Keep finished jobs; compute missing, incomplete and changed ones. Smart mode is **on by default**; `DELFIN_SMART_RECALC=0` falls back to skipping by output alone |
| `--occupier-override STAGE=INDEX` | Force OCCUPIER index for a stage during recalc |
| `--report [text\|docx]` | Regenerate report from existing outputs |
| `--imag` | Run IMAG elimination on existing outputs, then generate report |
| `--json` | Generate DELFIN_Data.json and exit |
| `--json-output FILE` | Custom path for DELFIN_Data.json |
| `--afp` | Generate AFP spectrum plot |
| `--afp-fwhm NM` | FWHM for AFP Gaussian broadening (default: 50.0 nm); also used by `--report docx` |
| `-C`, `--cleanup` | Remove intermediate files and exit |
| `--purge` | Remove every file and folder of the workspace except CONTROL.txt and its input file, including files DELFIN did not write. Asks before it does |
| `--no-cleanup` | Keep intermediate files after run |
| `-V`, `--version` | Show version and exit |

#### Subcommands

```bash
delfin cleanup [--dry-run] [--workspace PATH] [--scratch PATH] [--orca]
delfin stop [--workspace PATH] [--signal INT|TERM|KILL] [--dry-run] [--cleanup] [--wait-seconds S]
delfin co2 [--define] [--recalc] [--charge N] [--multiplicity M] [--solvent S] [--metal M] [--broken_sym B]
delfin run_orca [file.inp] [-i FILE] [-o FILE]
delfin review summary review_NAME.json [--csv FILE] [--no-csv]
delfin tadf_xtb ...            # xTB/sTDA TADF screening
delfin hyperpol_xtb ...        # xTB hyperpolarizability
```

Checking an installation:

```bash
delfin doctor [--json] [--scratch PATH]   # ORCA, xTB, OpenMPI, scratch, SLURM, keys, doc index
delfin qm_check [TOOL ...]                # how each QM binary is resolved
delfin qm_run TOOL [--cwd DIR] [--capture] -- [ARGS]
delfin mlp_check                          # ML-potential backends, PyTorch, CUDA
delfin analysis_check                     # Multiwfn, CENSO, ANMR, morfeus
delfin csp_check                          # Genarris
delfin tools list                         # what can be installed; ORCA found or not
delfin tools update TOOL ...              # update installed tools through delfin/installer.py
```

Excited-state dynamics has no subcommand: set `ESD_modul=yes` in `CONTROL.txt`
and run `delfin`. A word that is not a subcommand is read as the workspace
directory, so a typo looks like a missing CONTROL file; an unknown `--flag`
stops the run with exit code 2.

#### `delfin tools` — installing and updating tools

`delfin tools` is a short front end to `delfin/installer.py`, the one list of
what DELFIN can install (`python -m delfin.installer` does the same); the
Settings tab's install buttons run the same install scripts directly. Output and exit codes are the
installer's. ORCA is licensed, so `delfin tools list` reports whether it was
found where DELFIN looks and nothing ever installs it.

```bash
delfin tools list                    # every installable tool, by group; ORCA found or not
delfin tools update                  # update every installed tool
delfin tools update TOOL ...         # update only these
delfin tools install TOOL ...        # install these tools
delfin tools repair                  # check every installed tool and fix what is broken
delfin tools profile standard        # the tools a profile (core, standard, all) installs
```

#### `delfin doctor` — installation self-check

`delfin doctor` verifies that the local installation is usable before you
start a run: it locates ORCA (which has no `--version`), probes xTB and
OpenMPI via `--version`, tests that the
scratch directory is writable, and reports whether SLURM, the KIT-Toolbox
API key and the doc-search index are configured, plus one line per cluster
in `remote.clusters` (asked of the local tunnel's control socket). It never
starts a computation and opens no network connection, except with
`--budget`, which also runs each logged-in cluster's budget script over its
tunnel. Each check prints one
`OK` / `MISSING` / `BROKEN` line with a detail, and `MISSING`/`BROKEN`
results additionally print a fix hint where one is known (a cluster the
tunnel reports broken has none). Only `BROKEN` (present but not
working) makes the command exit non-zero — a machine without SLURM or
without a KIT key is a valid setup.

```bash
delfin doctor               # human-readable report
delfin doctor --json        # raw results as JSON (name/status/detail/fix_hint)
delfin doctor --scratch /path/to/scratch
delfin doctor --budget      # also the remaining compute budget per logged-in cluster
```

### Companion CLI tools

| Command | Description |
|---------|-------------|
| `delfin-voila` | Launch dashboard as a standalone web app via Voila |
| `delfin-build INPUT` | Build metal complex stepwise using ORCA XTB DOCKER |
| `delfin-manta` | MANTA on its own: the isomer–conformer ensemble of a metal SMILES |
| `delfin-fukui` | Atomic Fukui indices from three ORCA single points |
| `delfin-step` | Run a single registered step |
| `delfin-pipeline YAML` | Execute a YAML-defined multi-step pipeline |
| `delfin-app` | Application registry: `list`, `template`, `run <keyfile>`, `describe` |
| `delfin-agent` | The AI agent in the terminal (own chapter) |
| `delfin-json DIR` | Collect a project's outputs into JSON (the directory is required) |
| `delfin_ESD OUTPUT` | UV-Vis report from an ORCA output (writes a DOCX) |
| `delfin_IR OUTPUT` | IR report from an ORCA frequency output (DOCX + PNG) |
| `delfin_NMR OUTPUT` | ¹H NMR report from an ORCA NMR output (PNG) |
| `delfin-docs-index` | Build the documentation search index from `literature/` |
| `delfin-docs-server` · `delfin-ops-server` · `delfin-tools-server` | DELFIN's three MCP servers |
| `delfin-weddell` | WEDDELL, the structure judge: `measure`, `full`, `manifold`, `check`, `inspect` and further subcommands on a built structure (same as `delfin weddell`) |
| `delfin-cluster` | Batch construction of many SMILES: `prepare`, `slurm`, `run-shard`, `status`, `collect`, `repeat-stats` (same as `delfin cluster`; see [CONSTRUCTION_BATCH.md](CONSTRUCTION_BATCH.md)) |
| `delfin-dev` | Maintenance helpers for DELFIN itself: private fixture store, CI precheck, code maps, import graph, duplication census, worktree clean-up |

### delfin-voila

```bash
delfin-voila                     # starts on 127.0.0.1:8866, in the background
delfin-voila status              # running? URL, uptime, kept dashboards, kept agent sessions
delfin-voila stop                # end the server, as Ctrl+C did
delfin-voila restart             # after an update: same port, address and token, new code
delfin-voila --port 9000         # custom port
delfin-voila --dark              # dark theme
delfin-voila --keep              # every window starts with Keep dashboard on
delfin-voila --resume SID        # reopen a previous agent session
delfin-voila --foreground        # run in this terminal (debugging)

# On HPC/login nodes, keep 127.0.0.1 and use an SSH tunnel.
# Direct network binds require an explicit security override:
delfin-voila --ip 0.0.0.0 --allow-remote-bind
```

`delfin-voila` prints a URL containing an access token; token authentication is
mandatory and cannot be switched off. If the port is taken, the next free one is
used — read the printed URL rather than assuming 8866.

**The server outlives the terminal.** Typed at a terminal, `delfin-voila` starts
the server detached from it (its own session, its output in
`~/.delfin/dashboard_server/logs/<host>.log`), waits until it answers, prints
the URL and, on a remote host, the `ssh -L` command for your computer, and
returns the prompt. Closing the terminal or a dropped SSH connection ends
nothing; no tmux is needed. `--keep` no longer starts tmux; it switches
Keep dashboard on in the first dashboard it opens; a further window offers the
kept one and is kept only when you switch it on there.

**One server per user and host.** A second `delfin-voila` finds the running
server (its record is `~/.delfin/dashboard_server/run/<host>.json`, owner-only,
judged by process id and start time) and opens it instead of starting another.
`delfin-voila status` shows it: URL, uptime, the open dashboards, every kept
dashboard with its return address and last activity, and the number of kept
agent sessions. `delfin-voila stop` ends it the way Ctrl+C did: the dashboards
end, and agent sessions with Keep session on go on in the agent service.

**After an update.** A deploy that writes a `DEPLOYED_VERSION` file into the
installed tree (the Pi's does) is noticed by what was already running:
`delfin-voila status` and a bar in the dashboard name the build it runs and the
installed one. `delfin-voila restart`, or **Restart now** in the bar, starts the
server again in place, with the same port, address and token; kept agent
sessions go on, open dashboards start afresh. It is refused, and nothing is
stopped, while an agent turn, a background shell or a subagent runs. A dashboard
started by a version without this command needs `delfin-voila stop` and a new
start once. An idle agent service moves to the installed build by itself; a busy
one stays until it is idle.

**Several dashboards.** Each window is a dashboard of its own. The header's
**Dashboards** menu lists the kept ones: **Open** brings one back in a new tab
with its state, **End** ends it after one confirmation, **New dashboard** opens
another.

**When it ends by itself.** A server with no open window, no kept dashboard and
no running kernel ends itself after 10 minutes, so a forgotten one does not hold
a port and memory on a shared login node; within that time `delfin-voila` and
the old address reach it again. `DELFIN_DASHBOARD_IDLE_EXIT_MINUTES` sets the
grace (`0` keeps the server up).

**Stays in the foreground** (as before, Ctrl+C ends it): a launch without a
terminal (a script, systemd, launchd, the Pi's dashboard unit), inside a SLURM
job (`--job`), inside tmux or screen (the Windows launcher), with
`--foreground`, or with `DELFIN_VOILA_FOREGROUND=1`.

### delfin-build

Build metal complexes stepwise from SMILES using ORCA XTB DOCKER workflow.

```bash
delfin-build [INPUT] [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `INPUT` | `input.txt` | Input file with SMILES string |
| `-d`, `--directory` | `builder` | Output directory |
| `-m`, `--multiplicity` | `1` | Spin multiplicity |
| `-p`, `--pal` | `32` | CPU cores |
| `--maxcore` | `1000` | Memory per core (MB) |
| `--dry-run` | — | Only create input files |
| `--goat` | — | Run GOAT global optimisation |
| `--no-ligand-goat` | — | Skip GOAT for initial ligand structures |
| `--uphill-include-metals` | — | Include metals in UPHILLATOMS for GOAT |
| `--step-goat-preoptimized` | — | Use preoptimized trajectory for GOAT steps |
| `--step-goat-swarm` | — | Use swarm trajectory for GOAT steps |
| `-v`, `--verbose` | — | Verbose output |

### delfin-step

Run a single registered computational step.

```bash
delfin-step --list                    # list available steps
delfin-step xtb_opt --geometry input.xyz --charge 0 --cores 8
delfin-step orca_sp --geometry input.xyz --charge 0 --method B3LYP --basis def2-SVP
```

### delfin-pipeline

Execute a YAML-defined multi-step pipeline.

```bash
delfin-pipeline workflow.yaml --cores 8
delfin-pipeline workflow.yaml --cores auto --scheduled
```

---

## 7. Workflow Modes

DELFIN supports three workflow methods, selected via `method=` in CONTROL.txt.

### OCCUPIER

Best for transition-metal complexes and systems with non-innocent ligands. OCCUPIER systematically explores spin states, handles broken-symmetry DFT, and manages wavefunction passing between stages.

**Key features:**
- Automated spin-state screening across multiplicities
- Broken-symmetry workflows for antiferromagnetic coupling
- Adaptive tree-based sequence navigation (`OCCUPIER_candidates=auto`)
- Per-atom basis set assignment for metals and first coordination sphere
- Approximate spin projection (Noodleman/Ruiz/Yamaguchi)
- Automatic PAL splitting for parallel ox/red branches

**How it works:**
1. DELFIN determines whether the system has even or odd electron count
2. Runs through a sequence of (multiplicity, BrokenSym) combinations
3. Ranks results by energy, checking spin contamination (⟨S²⟩)
4. Selects the preferred electronic state
5. Hands the winner's geometry to the next redox step, and its orbitals as the start guess when `pass_wavefunction=yes` (default `no`)

### classic

Standard DFT workflow for straightforward systems. Each redox state is calculated independently with automatic multiplicity detection from electron count.

**Best for:**
- Conventional organic redox systems
- Systems where spin state is not in question
- Simpler, easier-to-interpret per-state calculations

### manually

Expert-driven workflow where you specify multiplicities and broken-symmetry assignments explicitly for each state via `multiplicity_0`, `multiplicity_ox1`, `BrokenSym_ox1`, etc. (`BrokenSym_0` is not applied in this mode).

**Best for:**
- Reproducing known literature setups exactly
- Curated spin-state assignments
- Non-standard electronic configurations

---

## 8. Optional Modules

### Excited-State Dynamics (ESD)

Calculates photophysical properties: ISC/RISC rates, fluorescence and phosphorescence rate constants, E₀₀ energies, and ΔE(S-T) gaps.

```ini
ESD_modul=yes
ESD_modus=TDDFT
states=S0,S1,T1,T2
ISCs=S1>T1,T1>S1
ICs=S1>S0,T2>T1
emission_rates=f,p
```

Creates a dedicated `ESD/` directory with ESD-specific ORCA jobs.

### Thermodynamics / Stability Constants

Predicts log K values from Born-Haber thermodynamic cycles for coordination complexes.

**Auto mode** (from complex SMILES):

```ini
thermodynamics=yes
thermodynamics_mode=auto
# required companions of thermodynamics=yes:
thdy_smiles_converter=ARCHITECTOR
thdy_preopt=xtb
```

**Reaction mode** (explicit reaction):

<!-- recipe: not-runnable — the reaction line is the {SMILES} template from delfin/stability_constant.py; replace a/b/c/d and every {SMILES} before use -->
```ini
thermodynamics=yes
thermodynamics_mode=reaction
thermodynamics_reaction=a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}...
thdy_smiles_converter=ARCHITECTOR
thdy_preopt=xtb
```

### TADF Screening (xTB-based)

Fast screening of TADF candidates using semi-empirical methods:

```ini
tadf_xTB=yes
```

Estimates S0/T1 optimisation, S1 via Stokes shift, and ΔE(S-T) gaps.

### Hyperpolarizability (xTB-based)

Static and frequency-dependent β tensors for NLO materials:

```ini
hyperpol_xTB=yes
hyperpol_xTB_wavelengths=1064,532
```

### IMAG Elimination

Automatically detects and eliminates imaginary frequencies from converged structures:

```ini
IMAG=yes
IMAG_scope=all
allow_imaginary_freq=-50
```

Can also be run standalone: `delfin --imag`.

---

## 9. Structure Generation & Sampling

### Which builder a run uses

One CONTROL key decides, and a run that builds from a SMILES must set it:

```ini
smiles_converter=[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN]
```

| Value | What it does |
|-------|--------------|
| `QUICK` | One embedding. Fast, one structure. |
| `NORMAL` | Multi-seed embedding with force-field refinement. One structure. The fallback when nothing decides otherwise. |
| `MANTA` | Builds the isomer–conformer ensemble of a metal complex and ranks it down to one geometry — see below. |
| `ARCHITECTOR` | The external Architector builder; needs a metal-containing SMILES. Its lowest-energy structure is used. |
| `MOLSIMPLIFY` | The external molSimplify builder; needs a metal-containing SMILES. Its first geometry (square planar for CN 4, octahedral for CN 6) is used. |
| `MACE` | The external epic-MACE builder; needs a metal-containing SMILES. The lowest-energy conformer of its first geometry (octahedral for 6 donor sites, square planar for 4) is used. |
| `RXEMBED` | The external rxembed builder (`rx.embed(rx.isomers(smiles, geometry=...))` once per polyhedron of rxembed's register for the site count, on the dative form of DELFIN's split, or the SMILES as written when the split refuses it); organic or metal-containing SMILES. The first frame is used. |
| `MOLASSEMBLER` | The external Molassembler builder (every stereoisomer, ten seeded distance-geometry conformers each); charge-separated SMILES only, a dative `->` is refused. The first conformer of the first isomer is used. |
| `METALLOGEN` | The external MetalloGen builder with its ORCA calculator (every donor arrangement on the usual geometries of the site count, relaxed with GFN2-xTB through ORCA); needs a metal-containing SMILES and ORCA. The lowest-energy frame is used. |

The external builders are optional (Architector and molSimplify: `pip install 'delfin-complat[ai-complex]'`; epic-MACE, rxembed, Molassembler, MetalloGen: `python -m delfin.installer --install epic-mace` / `rxembed` / `molassembler` / `metallogen`, see below) and share one build with the dashboard buttons (`delfin/common/external_builders.py`): the SMILES is split into metal and ligands (rxembed gets a dative rewrite of it and Molassembler a charge-separated one, each checked to be the same molecule), the coordination number and oxidation state are read from it, and the tool runs in its own process. When the tool lives in another Python environment, point `DELFIN_ARCHITECTOR_PYTHON` / `DELFIN_MOLSIMPLIFY_PYTHON` / `DELFIN_MACE_PYTHON` / `DELFIN_RXEMBED_PYTHON` / `DELFIN_MOLASSEMBLER_PYTHON` / `DELFIN_METALLOGEN_PYTHON` to that interpreter. A missing tool is an error; nothing falls back to another builder. Mononuclear complexes only (rxembed and Molassembler take any SMILES they can read).

epic-MACE (Chernyshov & Pidko, *J. Chem. Theory Comput.* 2024, 20, 2313; [EPiCs-group/epic-mace](https://github.com/EPiCs-group/epic-mace), GPL-3.0) needs Python 3.7 and RDKit 2020.09, so it is never installed beside DELFIN: `python -m delfin.installer --install epic-mace` (or `install.sh --only epic-mace`, or the Install button in Settings) builds an environment of its own with micromamba under `~/.delfin/ai_tools/.mamba_env/epic_mace` (from the pinned GitHub commit efb5778e, which adds hapto ligands and the TET/SPY/TBP/SAN geometries to the octahedron and square of the PyPI release), and DELFIN calls it there as an external program; `DELFIN_MACE_PYTHON` points it to another interpreter. The geometry follows from the number of donor sites (a hapto ligand is one site): OH for 6, SP + TET for 4, SPY + TBP for 5, SAN for two hapto ligands. Every stereomer (enantiomers kept) gets ten conformers; MACE has no random seed, so two builds can differ.

rxembed ([aligfellow/rxembed](https://github.com/aligfellow/rxembed), MIT), Molassembler (Sobez & Reiher, *J. Chem. Inf. Model.* 2020, 60, 3884; [qcscine/molassembler](https://github.com/qcscine/molassembler), BSD-3) and MetalloGen (Lee, Park, Park & Kim, *J. Chem. Inf. Model.* 2025, 65, 11878; [kyunghoonlee777/MetalloGen](https://github.com/kyunghoonlee777/MetalloGen), BSD-3) each get an environment of their own the same way: `python -m delfin.installer --install rxembed` (pinned commit 9c0ba5a6; it needs Python >= 3.12 and RDKit >= 2026.9.1, newer than DELFIN's), `--install molassembler` (scine-molassembler 3.0.1), `--install metallogen` (pinned commit fa26e2ad); `DELFIN_RXEMBED_PYTHON` / `DELFIN_MOLASSEMBLER_PYTHON` / `DELFIN_METALLOGEN_PYTHON` point elsewhere. Their builds are defined once in `delfin/cluster_bench/tool_workers/smiles_tools.py` (dashboard buttons, CONTROL and `delfin cluster` run the same one). rxembed builds from the dative form of DELFIN's split and Molassembler from the charge-separated form (each the SMILES as written when the rewrite is refused); Molassembler's reader does not parse dative bonds (write `[NH3+][Pt-2]([NH3+])(Cl)Cl`, not `N->[Pt](<-N)(Cl)Cl`) and picks one polyhedron per centre from its graph model (four-coordinate Pt(II): tetrahedral). MetalloGen's default calculator is xTB through Gaussian; DELFIN runs only its ORCA calculator (GFN2-xTB through ORCA's `otool_xtb`), never Gaussian, so it needs ORCA. MetalloGen builds the one arrangement its m-SMILES writes; DELFIN writes one m-SMILES per distinct arrangement of the donor sites on the usual polyhedra of the site count (SP + TET for 4, TBP + SPY for 5, OH for 6; proper rotations, ligand automorphisms and swaps of identical ligands identify arrangements, mirror images are kept, donors of one ligand at most four bonds apart are never trans; at most 48 per geometry, flagged `truncated`), and each is generated, clustered and relaxed as MetalloGen's command line does, with `random` and `numpy.random` seeded per m-SMILES (the xTB relaxations through ORCA can still differ in the last digits, so frame counts can vary). MetalloGen's time limit is 7200 s; a time-out keeps the finished arrangements in a partial xyz. Molassembler counts each stereoisomer once (meso included).

`GUPPY` is still read as a spelling of `MANTA`, as is the older bare `GUPPY=yes`.

### MANTA

MANTA is DELFIN's deterministic constructor for metal complexes: from a metal SMILES
it enumerates the coordination isomers as symmetry orbits rather than searching for
them, seats each one on an ideal polyhedron with metal–donor distances from covalent
radii, and adds ring-pucker, pose and mirror siblings. The frames emitted for one
SMILES form its **isomer–conformer ensemble**; a single structure is a frame.
**No force field acts on a free metal centre** on this path — universal force fields
have only generic parameters for the metal, which is what distorts metal–donor
distances and L–M–L angles in conventional builders. Inputs outside the
constructor's scope, or whose isomers all fail its self-gate, are built by a legacy
path that minimises UFF over the whole complex.

The ensemble then goes through a funnel that the `MANTA_*` keys steer:

<!-- recipe: not-runnable — prose diagram of the MANTA funnel, not a command -->
```
build the ensemble → screen (one single point per frame and multiplicity)
                   → optimise (xTB per survivor)
                   → refine (GOAT or CREST on the best)
                   → winner written to start.txt
```

The ranked unit is a (frame, multiplicity) pair, not a frame — the same geometry is
compared in several spin states. Working files land in a `GUPPY/` folder, the
winner in `best_coordniation.xyz` (the misspelling is the real file name).

**What it is for:** starting geometries, not production geometries. The result is
correct in topology and coordination, at roughly force-field quality — not
xTB- or DFT-accurate.

If MANTA's refinement already produced a GOAT-optimised winner, the separate
`global_optimizer=GOAT` step is skipped.

### In the dashboard

The Submit tab builds the 3D structure in its step ② with one **Method** dropdown and one
**BUILD** button; only the settings of the chosen method are shown. MANTA always builds the
best MANTA DELFIN ships (today MANTA2: every isomer and conformer, deterministic; the same as
`delfin-manta SMILES` with no option) and asks only three things: *Sort by energy* (GFN2-xTB
single point, the structures unchanged), *Optimise* (No, Best 5 or All, with GFN2-xTB) and,
when either is on, the *Spin*. Quality, seeds, isomer cap, construction and determinism stay
on the command line (`delfin-manta --help`).

| Method | What it does | Best for |
|--------|--------------|----------|
| Quick | One conformer | Quick previews |
| Convert | Isomer and conformer search (RDKit; deterministic by default) | Thorough exploration |
| Convert + UFF | The same search with force-field refinement | Refined geometries |
| MANTA | The isomer–conformer ensemble, with isomer navigation in the viewer | Metal complexes |
| Architector | Every isomer Architector builds, lowest energy first, with isomer navigation | Metal complexes |
| molSimplify | One molSimplify structure per geometry of the coordination number | Metal complexes |
| MACE | Every epic-MACE stereomer of every geometry that fits the donor sites, ten conformers each, geometry by geometry, lowest energy first | Metal complexes, hapto ligands |
| rxembed, Molassembler, MetalloGen, MeCoBi | Every frame the tool returns, with isomer navigation | Metal complexes |

On a login node the metal-complex constructors say that a large complex builds faster in
the job: the method chosen in step ② is already the `smiles_converter` of the CONTROL, so
Compute = Start SMILES sends the SMILES and the job builds it on the cluster.

**WEDDELL** appears under the build as soon as a structure is on screen -- built by any
method, pasted or uploaded as XYZ (one frame or many), edited, or handed over from a
calculation. `WEDDELL CHECK` judges it with the best judge configuration DELFIN ships
(read-only; [delfin/weddell/README.md](../delfin/weddell/README.md#in-the-dashboard-and-for-the-agent)):
the verdict in words (looks realistic, points to check, problems to fix), the score (lower
is better) and the findings in plain words -- pointing at a finding marks its atoms in the
viewer. Every frame of a multi-frame XYZ is judged. With a built ensemble **SORT FRAMES**
judges every frame and puts them in order, most realistic first (fewest hard findings, then
the lowest score), so the isomer stepper -- in the ORCA Builder, the first named block, the
one the input reads -- starts on the best one. A SMILES field appears beside the button only
when no SMILES of the structure is known; without one the geometry is judged alone and the
panel says what a SMILES would add.

The methods live in the structure editor, which the Submit and ORCA Builder tabs both embed
(in the ORCA Builder every frame becomes a named block).

Batch construction of many SMILES with the metal-complex builders of this table -- MANTA, Architector, molSimplify, MACE, rxembed, Molassembler, MetalloGen and MeCoBi; not Quick, Convert or Convert + UFF -- (`delfin cluster`, Slurm array or workstation, resumable, one archive): [CONSTRUCTION_BATCH.md](CONSTRUCTION_BATCH.md). The **Batch builds** tab does the same (off by default; switch it on in Settings > Dashboard Tabs): choose Builder and Mode, optionally a Run name (empty = automatic) and a list file (empty = the tab's list field), then Prepare (a one-line summary with molecules, shards, cost and wall time), Submit, Status/Refresh (one progress line per set) and Collect (where the archive is, how many molecules have frames); the rarely needed options are under Advanced, each with its default shown.

### delfin-build (ORCA/XTB DOCKER)

Stepwise metal-complex assembly using ORCA's XTB DOCKER workflow. With one metal, ligands are docked one at a time onto the metal centre; with several identical metals, metal–ligand units are built that way and docked as a whole; otherwise the first ligand is the host and the metals and the remaining ligands are docked onto it.

```bash
delfin-build input.txt --goat --pal 16
```

### delfin-manta

MANTA on the command line: the isomer–conformer ensemble of a metal SMILES.
In a run, `smiles_converter=MANTA` in CONTROL.txt does the same.

```bash
delfin-manta "[Co](N)(N)(N)(N)(Cl)Cl"
```

### CREST / XTB-GOAT

Conformer search and global optimisation are triggered via CONTROL.txt:

```ini
# xTB geometry optimisation
XTB_preOPT=yes
# XTB-GOAT global optimisation, or CREST for conformer search
global_optimizer=GOAT
```

`XTB_OPT` / `XTB_GOAT` / `CREST` remain valid in older files.

---

## 10. Dashboard

### Starting the dashboard

**From Python / Jupyter:**

```python
from delfin.dashboard import create_dashboard
ctx = create_dashboard(backend="auto")
```

**As standalone app via Voila:**

```bash
delfin-voila
delfin-voila --port 9000 --dark
```

`backend="auto"` selects SLURM if `sbatch` is available, otherwise local execution.

### Dashboard tabs

| Tab | Purpose |
|-----|---------|
| **Submit Job** | Four steps: ① the molecule (job name suggested from its formula; SMILES, Draw or Batch), ② its 3D structure (one method, one BUILD; WEDDELL), ③ CONTROL.txt (checked while you type), ④ the run (DELFIN workflow, global optimisation only, Fukui indices, xTB hyperpolarizability, xTB TADF screening, thermodynamics (stability constant) or CO2 coordination; PAL, MaxCore, time limit; SUBMIT, which checks first) |
| **Recalc** | Edit and resubmit existing CONTROL.txt (smart recalc: what the edit changes is computed) |
| **ORCA Builder** | Interactive ORCA input generation with geometry preview |
| **TURBOMOLE Builder** | Turbomole define workflow (SLURM backends) |
| **Job Status** | Real-time queue monitoring (local/SLURM), resource usage, job cancellation |
| **Calculations** | File browser, search, recalculation trigger, energy extraction, NMR/ANMR workflows |
| **Archive** | The same browser on the archive folder |
| **Remote Archive** | Browse and transfer results on another machine over SSH |
| **ChemDarwin** | Reaction-SMARTS structure enumeration and chemical-space map |
| **DELFIN Agent** | The AI agent — see its own chapter |
| **Agent Activity** | Running and recent agent work (subagents are shown in the DELFIN Agent tab) |
| **Office** | Documents and spreadsheets, with an agent that has no chemistry tools |
| **Literature** | The indexed literature corpus |
| **Tools** | The registered tool steps by category, and the applications with their inputs and outputs |
| **Ketcher** | 2D structure drawing |
| **Reactions** | Reaction graph |
| **Review** | Look at every frame of multi-frame XYZ files and rate it Pass/Block with categories and comments |
| **Pipelines** | Declarative step pipelines |
| **Settings** | Tool detection, install/update buttons, runtime configuration, agent settings |

Not every tab is visible: some are hidden until their module or key is present,
and the set can be changed under Settings → Dashboard Tabs. The table is not
complete: Home, Help, Lab, Swarm, Swarm Watch, Results Overview, the Gibbs
profile and Batch builds tabs are not listed.

### Ensemble NMR via the Calculations tab

Select an `.xyz` file; the per-file dropdown then offers:

- **Calc NMR** — single-structure ORCA NMR
- **Calc CENSO/ANMR** — the ensemble chain: CREST → CENSO → c2anmr → ANMR

For an ORCA output file the dropdown offers **Print Mode**, **MO Plot** and
**Print NMR** instead.

### Reviewing structures

The **Review** tab walks through the frames of one multi-frame XYZ file, or of
every `*.xyz` in a folder, and lets you rate each frame by eye.

1. Under **Open a review** enter the file or folder, a **Name** (optional) and,
   for a new review, the categories (one per line), then press **Open**. The
   section folds away once a review is open; click its title to open another.
2. The bar across the top holds **List** (shows or hides the files and frames
   on the left; rated frames are marked `✓` pass or `✗` block), **Prev** /
   **Next** / **Next unrated**, which frame is shown and, at its right end, two
   more buttons. The progress (rated / total, a bar, pass and block counts)
   heads the column on the right.
3. The structure is drawn large in the middle, in the dashboard's 3D viewer.
   On the right: a large **Pass** and **Block** button, the categories as
   toggles (a chosen one is coloured), the comment on this frame, a line that
   says when the rating was saved, and the keys. Pick categories and type a
   comment first, then rate; the next unrated frame is shown.
4. Keys (while no text field has the focus; the file and frame lists and the
   checkboxes do not hold them): `P` pass, `B` block, `1`–`9` categories, `N`
   next unrated, `←` / `→` previous / next; `Esc` leaves the comment field.
   A rating key, and a click on **Pass** / **Block**, rates the frame that was
   on screen at that moment: held down a key rates once, and a second press or
   click before the next frame has appeared is ignored.
5. Every rating is written at once to `<folder>/review_<name>.json` (name:
   the **Name** field, else the folder or file name). Opening the same folder
   again keeps its ratings and shows the first frame still to be rated. Each record holds verdict, categories,
   comment, timestamp, file name, frame index and label, and the sha256 of the
   file; a frame rated again keeps its earlier ratings under `history`. If a
   file has changed since, its old ratings are kept but no longer count. When
   the folder or its parent contains an `index.tsv` with an `id` column (the
   file stem), that row (e.g. the SMILES) is linked to the file and shown.
   A comment typed on a frame you have not rated yet is saved as well (under
   `notes`; it is not a rating and does not count in the progress), shown
   again when you come back to the frame, exported as a row with an empty
   verdict, and taken into the rating once you rate the frame.
6. **Blinded** shuffles all frames of all files in a fixed order (same
   **Seed**, same order), hides file names, labels and findings and shows only
   `structure #k`. The JSON keeps the order and, per record, the anonymous
   number, so every rating maps back to its file and frame.
7. In the normal mode findings from elsewhere are shown next to a frame when a
   JSON `{"<file>": {"<frame_index>": ["text", ...]}}` is given under
   **Findings** (default: `findings.json` in the folder; frame indices are
   0-based, the file may be named with or without `.xyz`).
8. Under **More**: a comment on the whole file and on the whole review, and
   **Export CSV**, which writes `review_<name>.csv`.

The categories are configurable (one per line, **Apply categories**) and are
stored in the review file: a list set before a new review is opened is used by
it, a resumed review keeps its own until you apply another. The default list
is: bond length, angle/hybridisation, contact/clash, coordination polyhedron,
planarity/aromaticity, torn/broken ligand, wrong isomer, other.

To evaluate a review on the command line:

```bash
delfin review summary structures/review_structures.json
```

prints rated/total, pass and block counts and the count per category (all
ratings and blocked only), and writes the records as CSV next to the JSON
(`--csv FILE` for another place, `--no-csv` to only print).

---

## 11. Settings & Runtime Configuration

User settings are stored in `~/.delfin_settings.json` (outside the git repo, not overwritten by updates).

### Settings tab sections

**Workspace Paths:**
- Calculations root (default: `~/calc`, or `calc/` in the directory that holds
  `software/delfin` when one is found above the dashboard's folder and has a
  `calc/`; the archive is then its sibling)
- Archive root (default: `~/archive`)

**Transfer Target:**
- SSH host, user, port, remote path for remote archive/transfer

**Runtime / Execution:**
- Backend: `Auto` / `Local` / `SLURM`
- ORCA path (global, local-only, SLURM-only overrides)
- qm_tools root (default: `~/.delfin/qm_tools`)
- Local CPU / RAM limits
- SLURM submit template directory
- Site profile (e.g., `bwunicluster3`)

**Web search** (how the agent's `web_search` searches, as other agents do it):
- **Search engine:** *Automatic* asks the first engine that is set up, in the
  order Tavily, Google (Custom Search, until it ends on 2027-01-01), Brave,
  SearXNG, DDGS; or name one; or *DELFIN's own reader only*. The program
  manuals, OpenAlex and Wikipedia are always behind every engine.
- **Tavily key:** free, 1,000 searches a month, no card (app.tavily.com).
  **Brave key:** a monthly credit (api-dashboard.search.brave.com).
  **Google key and engine ID:** a Custom Search JSON API key and the ID (cx)
  of a Programmable Search Engine set to the whole web. Keys go to the
  credential store and are never shown again.
- **SearXNG:** the address of a SearXNG instance with its JSON output on. A
  localhost or private-network address is refused at Save: every search is
  checked against the network deny-list, so such an instance is never asked.
- **Keyless metasearch (DDGS):** Bing, Brave, DuckDuckGo, Mojeek and Wikipedia
  without a key; needs `pip install "delfin-complat[web]"` and stays off until
  switched on here.
- **Deeper search:** the engine's deeper mode (Tavily's advanced search,
  Brave's extra snippets), and Europe PMC and arXiv asked beside it, for every
  search. Slower; off by default.
- **Test search** asks one public question and says which engine answered.

Whatever is set up, private parts of a question (paths, sample codes, host
names) are removed before any engine is asked. The agent can limit a search to
some domains or leave some out, and read PDFs with `web_fetch`.

### Setup buttons

| Button | Action |
|--------|--------|
| **Save Settings** | Persist current values to `~/.delfin_settings.json` |
| **Reload** | Reload settings from disk |
| **Validate Setup** | Run runtime diagnostics (read-only) |
| **Scan ORCA** | Search standard locations for ORCA installations |
| **Detect local resources** | Detect CPUs and RAM |
| **Prepare qm_tools** | Stage bundled QM tools to user area |
| **Install qm_tools** | Download and build the QM tools (the staged bundle is what *Prepare* copies) |
| **Update qm_tools** | Refresh DELFIN-managed QM tools |
| **Setup cluster** | Configure DELFIN for the detected cluster (the light setup) |
| **Verify install** | Read-only readiness check |
| **Full install** | The complete installation, including OpenMPI, the venv and the wiring of an ORCA you supply (ORCA cannot be downloaded for you) |

### ORCA resolution order

Several ORCA versions can be installed side by side, for example
`~/software/orca_6_1_1_…` and `~/software/orca_7_0_0_…`. The settings tab
lists every one it finds, newest first; the one chosen there is the one every
job runs, whether the dashboard or the agent submits it.

DELFIN takes the first of these that is set; it does not check that the path holds a working ORCA:

1. A path given explicitly to the call
2. The **backend-specific** setting — `runtime.local.orca_base` for local runs,
   `runtime.slurm.orca_base` for SLURM. This beats the global setting.
3. The global `runtime.orca_base` setting
4. The environment: `DELFIN_ORCA_BASE`, then `ORCA_BINARY`, then `ORCA_PATH`
5. What `delfin doctor` names: an ORCA on `PATH`, else the **newest** unpacked
   `orca_*` under `~/software` or `~` (the dashboard also searches the
   project's `software` directory), else a system or module ORCA

With nothing chosen (step 5), a newly unpacked ORCA becomes the one jobs run.
To keep a version, choose it in the settings tab.

### Tool detection

```bash
delfin qm_check                     # check all known tools
delfin qm_check xtb crest stda      # check specific tools
delfin qm_run xtb -- --version      # run a tool through DELFIN's resolver
```

For the full Settings documentation, see [SETTINGS_AND_SETUP.md](SETTINGS_AND_SETUP.md).

---

## 12. The AI Agents

Conversational agents that operate DELFIN and edit its code. One runs in the
dashboard's **DELFIN Agent** tab or as the terminal program `delfin-agent`; both
surfaces run the same engine, but their modes and slash commands differ in part
(the dashboard adds commands for its tabs, such as `/submit`; the terminal has
its own, such as `/trust` and `/rewind`). That one delegates work
that stands on its own to **subagents**, which run in parallel with their own tools
and permissions — so a session is usually several agents, not one.

### How to get into a running session

Sessions live in your agent service, not in a window: the dashboard, the terminal and the phone are views on the same one, at the same time.
- **Dashboard:** the sidebar's *Running sessions* lists every session of your service (any folder, started anywhere). One click on a session that is done or asleep moves it into the dashboard: the service saves and ends it, and the agent tab's full chat continues the same session with its whole history. A session that is working or waiting for an answer is not interrupted; it opens in the service's view, its recent turns, then live. The pencil renames it. *×* closes only the view; *End session…* (with a confirmation) ends it.
- **Terminal:** `delfin-agent tui`, then **←** on an empty prompt for the agent view, **↑ ↓** to a session, **Enter** to open it. `/name NAME` (or F2 / ctrl+r in the agent view) renames it.
- **Phone:** `hol` in the messenger chat.

An approval may be answered in any of them; the first answer counts, and every window shows which one gave it. Names are kept by the service (at most 50 characters; empty: folder and short id). A session started in the dashboard runs in the dashboard's kernel by default, with the agent tab's full chat; the terminal and the phone cannot open it. Sessions of a running service (started in the terminal or on the phone) are still listed under *Running sessions* and open from there. Once a finished session has moved into the dashboard, the terminal and the phone no longer have it, and the page says so. If the service has not saved and released it within 20 s, the page says so and nothing opens; click it again a moment later. `DELFIN_DASHBOARD_SESSIONS=service` (or `agent.dashboard_sessions: "service"` in the settings) starts dashboard sessions in the service instead; their view does not yet have all of the chat's controls.

### Starting it

```bash
delfin-agent                     # chat in the current directory
delfin-agent tui                 # the terminal window over all sessions (below)
delfin-agent run "<task>"        # one turn, headless
delfin-agent init                # scaffold AGENTS.md + .delfin/ in a project
delfin-agent doctor              # models, keys, sandbox, MCP servers
```

In the dashboard: the **DELFIN Agent** tab. Model, mode and permission level are chosen per session.

The message is written in one rounded box at the bottom of the tab. The text field is at the top of the box. Below it, from left to right: `/` (browse the slash commands), **Files** (attach files; they land in `uploads` in the agent's own folder, else in the workspace's `.delfin/uploads`), the permission chip (with a shield icon), the model chip, the effort chip, the KIT mode button (shown when the session has KIT permission modes), and the round **Send** button with an arrow at the lower right. Enter also sends. The chips change the same settings as before; mode, provider, auto, stop, the git buttons and the bug report stay in the header above the chat.

### Modes

A mode decides the role prompt and the tool surface. `plan` is **not** a mode but a permission level.

| Mode | Where | For |
|------|-------|-----|
| `dashboard` (default) | dashboard, terminal | Operating DELFIN: settings, submission, results |
| `solo`, shown as **Code** | dashboard, terminal | Reading and writing code |
| `office` | dashboard, terminal | Documents and spreadsheets, without the chemistry tools |
| `research` | terminal only | Literature and method research |

Switch with `/mode`. Older mode names (`quick`, `reviewed`, `tdd`, `cluster`, `full`, `pipeline`) are retired and resolve to `solo`; the multi-agent review pipeline they belonged to no longer exists.

### Models

| Provider | Authentication | Notes |
|----------|----------------|-------|
| `claude` (default) | `ANTHROPIC_API_KEY` | Uses the `claude` CLI when it is on PATH, otherwise the API |
| `openai` | `OPENAI_API_KEY` | Uses the `codex` CLI when it is on PATH, otherwise the API |
| `kit` | `KIT_TOOLBOX_API_KEY` | University-hosted, OpenAI-compatible |
| `ollama` | none | Any OpenAI-compatible endpoint: Ollama, vLLM, LM Studio, llama.cpp-server. `OLLAMA_HOST`, default `http://localhost:11434` |

Choose with `--provider` / `--model` or `/model`. Without `--provider` and without a provider in the settings file, a model id that names its provider chooses it (`kit.` / `azure.` → kit, `name:tag` → ollama, `gpt-` / `o1` / `o3` / `o4` → openai, `claude` → claude) and the start notes say so; `--provider` always wins. DELFIN detects each model's real context window and its tool, vision and reasoning support — live from the endpoint where that is possible, otherwise from a built-in table — and sizes context management to it. For Ollama it sends a `num_ctx` of the model's window, capped at 32,768 tokens unless `agent.ollama.num_ctx` sets another cap, and context management uses the same value.

<!-- claim:manual.model-without-tools-refused -->**A model that cannot call tools gets none.** Every non-trivial action is a tool call, so such a model can only talk: the dashboard says so when the session starts and suggests tool-capable models, and the session runs as plain chat. Small models automatically get a shorter prompt and a reduced tool surface.<!-- /claim -->

### KIT quotas

KIT limits each API key to 6 million tokens an hour, 50 million tokens a day and 2,000 requests a day; the daily counts reset at 00:00 UTC. These limits are KIT's, not DELFIN's. When a key is over a limit, KIT answers with HTTP 429 and its message names the time the limit resets. On a 429 for the hourly token quota DELFIN reads the reset time from the message and waits until then (at most 65 minutes, plus a few seconds of jitter) without sending a request, then retries the round; the wait counts toward the run's time budget and can be stopped. Other 429s, the daily request quota included, are treated like other temporary endpoint errors: the round is retried up to seven times with growing pauses, then the turn ends with the endpoint's message in the error. A daily-quota 429 also corrects DELFIN's shared request count for that key, and a swarm starts no new member on a key below its reserve.

Every request counts, not only the turn's own: the action watcher (below) sends its own requests, and on KIT an allow needs a second model family, which is a second request. A bug report's request list counts the watcher's requests separately from the turn's.

### API keys

```bash
delfin-agent credentials set KIT_TOOLBOX_API_KEY   # input hidden, never echoed
delfin-agent credentials list                      # masked, with the store each key is in
delfin-agent credentials migrate                   # move file entries into the OS keyring
delfin-agent credentials delete KIT_TOOLBOX_API_KEY
```

A key is looked up in this order: the environment variable, the operating system's credential store (macOS Keychain, Secret Service on Linux, Windows Credential Manager), then `~/.delfin/credentials.json` (mode 0600). The OS store is used through the optional `keyring` package: `pip install "delfin-complat[keyring]"`.

Where `set` writes is `agent.credentials.store` in `~/.delfin_settings.json` — a workspace settings file cannot choose it:

| Value | Writes go to |
|-------|--------------|
| `auto` (default) | the keyring when a secure backend answers in time, otherwise the file |
| `keyring` | the keyring only; with none usable the key is not stored and the command says why |
| `file` | the 0600 file |

Every keyring call is bounded: 3 s without a terminal and display (a cluster node, a job, the dashboard), 60 s at a desktop terminal so an unlock dialog can be answered. A keyring that does not answer is not asked again for the rest of the process, so a headless run never waits on a prompt nobody sees. Backends that are not a secure store (keyring's `fail` and `null` backends, the plaintext and encrypted-file backends of `keyrings.alt`) are not used.

Nothing moves on its own. Keys already in the file keep working after the setting changes; `credentials migrate [NAME ...]` copies each into the keyring, reads it back, and removes it from the file only when the read-back is equal. A name whose keyring entry holds a different value is reported and left alone. `~/.delfin/credentials.keyring.json` records which names are in the keyring — names only, never a value.

The agent's own tools read neither store: the credentials file is on the deny list, commands that print a keyring entry (`secret-tool lookup`, `security find-generic-password`, `keyring get`, `python -m keyring`, `keyring.get_password`) are refused, sandboxed commands get no session bus, and every tool result is scrubbed of the exact value of every stored key of 12 or more characters before the model sees it.

### What the agent is doing right now

While a turn runs, one line says what it waits on, with a clock for that phase. The terminal shows it at the head of the status row above the input box; the dashboard shows it under the chat, and the header chip mirrors it. Both read the same state from the engine and say the same thing:

| Line | Meaning |
|---|---|
| `waiting for <model> … 45 s` | A request is out and no token of it has arrived yet — the endpoint is queueing or prefilling. Counted from the request, so the request after a tool result starts again at 0 s. |
| `<model> is answering … 12 s` | The model is producing text or reasoning. |
| `running bash: pytest -q … 12 s` | A tool call is executing; its name and the argument you would recognise it by. |
| `waiting for your approval … 8 s` / `waiting for your answer` | The turn is paused on a dialog. In the terminal the dialog itself starts with this line. |
| `done in 31 s` | The turn is over (dashboard, while the tab finishes saving); the line then disappears. A stopped or failed turn shows `stopped after` / `failed after`, and the line goes away all the same. |

The line is redrawn from a timer, not from the model's output, so the clock keeps moving through a silent endpoint or a long test run.

When a phase runs past what is usual — 60 s without a first token, two minutes for a shell command or test run, ten for a sub-agent, 30 s for other tools — one more line says what is slow and how to stop it: Esc in the terminal, Stop in the dashboard. Either one stops a running shell command or test run; another running tool call is not cut, and the turn ends when it returns. `DELFIN_SLOW_FIRST_TOKEN_S` and `DELFIN_SLOW_TOOL_S` change the thresholds.

### Permissions

| Level | Writes | Shell |
|-------|--------|-------|
| `plan` | refused | read-only |
| `default` | destructive actions ask first | asks, except for an allow-list |
| `diff_approval` | staged as a diff for `/approve` | asks |
| `acceptEdits` | allowed inside the workspace | asks |
| `bypassPermissions` | allowed, no prompts | no prompts |

A session starts in `default` unless `--permission-mode` or `default_mode` in your permission settings names another level; `plan` applies only when one of them asks for it. `bypassPermissions` needs `--unattended` beside it, in a terminal session, on a `-p` run and on `delfin-agent run` alike, and a `bypassPermissions` default in your settings is never inherited: a terminal session starts in `default` instead, and a `-p` or `run` invocation without `--unattended` is refused (exit 2). With nobody to ask — a `-p` or `run` invocation without `--supervised` — `default` refuses a shell command off the allow-list, unless the bubblewrap cage holds it (see *A caged command is not asked about* below), and allows writes inside the workspace.

Cycle with `/permissions` or Shift+Tab: default → acceptEdits → plan → bypassPermissions → default. Shift+Tab stops on bypass only where the managed policy allows it and an isolation layer holds each command (elsewhere it steps over it), and the first time in a session it only asks: type `y` (Enter in the REPL) to switch -- in the full-screen window a click on `[y] switch` does the same, from 0.3 s after the offer appeared; any other key or line stays where it was. `/permissions bypassPermissions` stays refused. Two things hold at **every** level: the sandbox and the deny lists stay in force, and a file that defines the agent's own permissions always requires explicit confirmation.

Settings, hook commands, MCP servers and skills (`.delfin/skills/`) that come from a checked-out repository are ignored until you trust that directory (`/trust`, then `/trust grant hooks|mcp|skills`); trust covers exactly the content you saw, and a change asks again. A repository skill never replaces a built-in or your own skill of the same name.

#### Answering a choice question in your own words

When the agent asks a choice question (numbered options in the terminal, buttons in the dashboard), you can also type the answer. In the dashboard, a message sent from the normal chat input while the question waits answers it: the buttons disappear and the turn continues with what you typed. In the terminal dialog, a number key on an empty line picks that option; any other key starts a typed answer, sent with Enter (Esc clears it, Esc on an empty line skips the question). A typed answer that is an option's label or number counts as that option; anything else reaches the agent as your free-text answer, marked as typed rather than picked, also when the question offered fixed options only. A typed answer is not sent a second time as a message. Slash commands such as `/stop` keep their meaning while a question waits.

#### Answering an approval from another terminal

A waiting approval can also be answered with `delfin-agent approvals approve|deny <id>` (or `answer <id> <n>` for a choice question). Each waiting request has a one-time code, shown only where the session asks: in its terminal dialog, in its dashboard row, or on the controlling terminal of a `chat --supervised` run. Pass it with `--code ABC-DEF`; on a terminal the command asks for it when it is left out. A supervised run with no terminal at all (a batch or cluster job) keeps the code in `~/.delfin/approval_codes/<id>.code` (readable only by you, deleted once answered or expired; on a shared home the same file from every node): `approvals ls`, `show` and `approve` read it from there, so `delfin-agent approvals approve <id>` from your own shell works without typing it. No agent can read the code file through its tools, and the agent's own `approvals` commands never show a code. Inside the shell sandbox it is masked by bubblewrap and Seatbelt in every layout; under Landlock (hosts without usable bubblewrap) it is hidden unless the code directory lies inside a directory the session may write (a granted `~/.delfin`, a workspace that holds your home), because Landlock cannot hide a path there without refusing every new file in that directory. In that one layout the shell's read checks are what keep it out, so prefer not to grant `~/.delfin` to a session on such a host. The code is in no request, answer or log file, and the answer carries a signature made with it rather than the code. An answer without the right code is ignored and shown as a security event; the third one expires the request. A key in the terminal dialog or a click in the dashboard needs no code.

Not covered: a program that can read the DELFIN process's memory (on Linux, `kernel.yama.ptrace_scope` 0 allows any program of your account; 1 or higher allows only DELFIN's own parents), a program that sees the session's terminal itself (an assistant driving it through a pseudo-terminal), the external-CLI backend's own hook, which DELFIN's relay answers from your dialog, and, for a run with no terminal, a program of your account running with no shell sandbox at all, which can read the code file (the same trust an answer file had before codes existed).

### The action watcher

Behind the rules, a small model gives a second opinion on actions the rules allowed without anyone seeing them: everything under `bypassPermissions`, messages to other agents and network calls in every mode, and — when nobody can be asked (`delfin agent run`, `chat -p`, the scheduler) — every auto-allowed action that leaves the workspace, such as `git fetch`. It can only add friction: ask you, or refuse with its reason. Plain reads never reach it. Its state — on or off, model, scope, last failure — is in the start banner and in `/status`.

On KIT the watcher picks its model from the models the endpoint serves, the fastest of its lineup first. A refusal or a question from that model stands at once; an allow is only accepted after a model of a second family also allows it. When the process does not yet know the served models, they are fetched once as the session starts, so this also holds in a fresh headless run. When `agent.classifier.model` is set explicitly, that model judges first, and its allow still needs a second family. When the endpoint serves no second judge family, an allow is not granted on one vote: the action is asked, or refused when nobody can be asked.

When the watcher's model fails (one retry on an error, none on a timeout), an action that leaves the workspace is asked about, or held when nobody can be asked; reading, commands on the auto-allow list and writing inside the workspace go on, so a long unattended run keeps working. After three failures in a row the watcher is reported down, and its model is re-tried at most once a minute until it answers again.

`agent.classifier.enabled`, `.model`, `.scope` (`unattended` or `all`) and `.user_rules` in `~/.delfin_settings.json` configure it, `DELFIN_CLASSIFIER=off|on|all` overrides it for one process. A process started from inside an agent session ignores `DELFIN_CLASSIFIER=off`, and the agent cannot edit the settings file.

### Permission rules

Rules in `~/.delfin_settings.json` decide single actions in advance, in every level:

<!-- recipe: not-runnable — a settings file excerpt; tests/test_permission_rules_hold_in_the_real_gate.py parses every rule in it -->
```json
{
  "permissions": {
    "deny":  ["bash(git push)", "read(/data/private/**)", "web_fetch(domain:example.org)"],
    "ask":   ["write(src/**)", "mcp__github__*"],
    "allow": ["bash(pytest:*)", "read(/data/shared/**)"]
  }
}
```

| Rule | Means |
|------|-------|
| `bash(git push)` | that command, by its words; `bash(pytest:*)` the command with any arguments |
| `read(<glob>)`, `write(<glob>)` | a path; absolute or `~/…` as written, otherwise relative to the workspace; `*` is one path segment, `**` any number |
| `web_fetch(domain:example.org)` | `web_fetch` to that host and its subdomains |
| `mcp__server__tool`, `mcp__server__*`, `mcp__server` | MCP tools |
| `web_search` (a bare name) | every call of that tool |

- **deny** refuses and **ask** puts the call to you first, at every level, `bypassPermissions` included. An ask with nobody to answer it (an unattended run) is a refusal. deny wins over ask, ask over allow.
- deny and ask match widely: `bash(git push)` also matches `cd x && git push`, `sh -c 'git push'` and `timeout 5 git --no-pager push`; a read or write rule also matches the paths a shell command names; a rule without `*` covers the directory below it. An unrelated command that merely contains the words is caught too.
- **allow** only answers a question DELFIN would otherwise ask you about that exact call: the command dialog, a read outside the workspace (that one read; no directory is opened for the session), the write dialog in `default`, an MCP tool with side effects. It never lifts a refusal: secrets, outside-workspace writes, a locked folder, the agent's own configuration and safety files, git settings that name a program, a push or pull request you did not ask for, an upload, a command you refused earlier, the deny patterns, all stay as they are.
- An allow covers one plain command: a command with `;`, `&`, `|`, `<`, `>`, `` ` ``, `$`, brackets, braces, a backslash or a newline is never covered, nor one that runs another program from its words (`env …`, `xargs …`, `timeout …`, `sudo …`, `python -c …`, `sh -c …`, `perl -e …`). `bash(make)` covers exactly `make`; `bash(make:*)` covers `make test`.
- A repository can only add friction: `deny` and `ask` in its `.delfin/settings.json` apply, its `allow` is ignored.
- **Scope allow rules to a repository** (recommended). Under `"repos"` in the same `permissions` block, each entry's rules apply only in the repository it names:

  <!-- recipe: not-runnable — a settings file excerpt; tests/test_allow_rules_apply_per_repository.py pins what it means -->
  ```json
  "permissions": {
    "deny": ["bash(git push)"],
    "repos": {
      "github.com/me/analysis": {"allow": ["bash(pytest:*)"]},
      "~/scratch/*":            {"allow": ["bash(make:*)"], "ask": ["write(data/**)"]}
    }
  }
  ```

  A key is written like an `agent.git_roles` key: `github.com/owner/repo` or any remote URL, compared with the workspace's origin push URL (else its only remote, else the checkout's top-level path); or an absolute or `~` path, with `*`/`?` a glob over the checkout's top-level directory, without them that directory and everything below it. The top-level `deny` and `ask` apply in every repository. The top-level `allow` also still applies in every repository, and each start names those rules with a one-line notice: set `"global_allow": true` to keep them without the notice, or `"global_allow": false` to turn them off and rely on `repos` alone. `/permissions` names the repository of the workspace and, for every allow, the repository it applies in (`every repository` for the top-level list), and lists the entries for other repositories; `delfin-agent capabilities` shows the repository of the workspace and the scope of every rule in force, but not the entries for other repositories.
- A rule that cannot be read grants nothing. Broken rules, and rules naming a tool that does not exist, are listed when the terminal starts; a broken deny or ask is marked `ERROR`.
- `/permissions` in the terminal shows the level, every rule in force with its file, and what is not in force; `/permissions rules` shows the rules alone. You edit the file yourself: the agent cannot write it from any tool or command.
- What you granted during a session is listed too; the rules and readable directories can be taken back, a workspace root added during the session stays until it ends. An "always allow" on a command dialog writes a bash rule into `~/.delfin/settings.json`, and "always allow reading here" writes a directory there — a different file from the permission rules above. `/permissions` and `/permissions granted` list those entries; `/permissions forget <pattern>` withdraws an allow rule, `/permissions forget deny <pattern>` a deny rule, and `/permissions unread <dir>` a readable directory. Each withdrawal removes the entry from the file **and** from the running session, and the agent is told mid-turn that the rule is gone, so it asks again instead of relying on it. A pattern DELFIN ships is refused rather than withdrawn: it stands in no file, so the removal could not be recorded and the next start would apply it again — deny it instead, which is recorded and outranks an auto-allow.
- On the CLI backend, deny and ask apply to its tools through the same hook that keeps its file boundary; allow is not used there.
- An administrator's managed policy (below) uses the same rules, matched the same way, and is evaluated before yours: its deny and ask come first, and its `only_allow` bounds your allow rules — an allow outside it answers nothing. `/permissions` lists both, each rule with its source (`managed`, `user` or `project` and the file).

### The shell sandbox

<!-- claim:manual.shell-gate-first -->Every command first passes the permission gate (deny patterns, protected paths, the approval and egress checks).<!-- /claim --> It is then run isolated wherever the host can hold it (`agent.bash_isolation = "auto"`, the default): under bubblewrap, else Landlock, else Seatbelt on macOS. Isolated, a command writes only in the workspace roots and its session scratch directory, cannot read the credential directories (`~/.ssh`, `~/.aws`, `~/.gnupg`, …), cannot reach your terminal, SSH agent or session sockets, and reaches the network only through the egress proxy, which lets through an allow-list of domains (`agent.sandbox_network`), apart from the direct routes named below (SSH git remotes on allowed hosts, the SLURM controller, licence servers). `--isolate` refuses commands where no isolation is available; `--no-isolate` turns it off for one session. When isolation is unavailable the agent says so rather than running unprotected in silence. The dashboard's approval of a CLI-backend `Bash` call uses its own allow-list sandbox, selected with `DELFIN_AGENT_SANDBOX={auto,bwrap,firejail,allowlist,off}`.

What each layer guarantees on which host, what is out of scope and how to run safest is in the [security model](SECURITY_MODEL.md); how to report a vulnerability privately is in [SECURITY.md](../SECURITY.md).

### Running commands in a container

The strongest layer: `bash`, `bash_background` and `run_tests` run each command in a container that sees only the session's directories. Opt in in `~/.delfin_settings.json` (the agent cannot change this file):

<!-- recipe: not-runnable — a settings file excerpt -->
```json
"agent": {
  "bash_isolation": "container",
  "container": {"runtime": "auto", "image": ""}
}
```

`runtime` is `auto` (the first of Apptainer, Singularity, Podman, Docker that is installed and has the image), or one of them by name; a named runtime is never swapped for another. `image` empty means `docker.io/library/python@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce` (python:3.11-slim pinned by the digest of its image index; a copy pulled by tag is not used) for Podman and Docker, and `~/.local/share/delfin/containers/python_3.11-slim.sif` for Apptainer. Any image works that has `/bin/bash`; put the tools your commands need into it (a module system or a conda environment of the host is not visible inside unless it lies in a session directory).

Inside the container the writable workspace roots (and the git metadata of a worktree) are mounted read-write, read-only and confirm-write roots, git hooks and the approvals directory read-only, credential directories inside a mounted root are covered, and nothing else of your home exists. The command runs as your uid, without capabilities, with no-new-privileges, on a read-only root filesystem, without network. Only `agent.sandbox_network.mode = "open"` gives it the runtime's normal network; the egress proxy is not reachable from inside a container, so `proxy` means no network here. The permission gate still reads every command first.

If no runtime is installed or the image is missing, commands fall back to bubblewrap, Landlock or Seatbelt, and the security panel says why once. `delfin-agent capabilities` shows `container (<runtime>)` with the image, or the reason it is not used; `delfin-agent doctor` says the same. The session banner's isolation line does not know the container mode yet and reports it as not isolated.

**HPC (Apptainer, no root needed).** Build the image once on a login node, where the registry is reachable:

<!-- recipe: not-runnable — pulls a container image from a registry; needs Apptainer on an HPC login node -->
```bash
mkdir -p ~/.local/share/delfin/containers
apptainer pull ~/.local/share/delfin/containers/python_3.11-slim.sif docker://docker.io/library/python@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce
```

Requires Apptainer 1.1 or SingularityCE 3.8 or newer (`--no-mount hostfs,bind-paths`, so the site's default bind paths are not mounted). An image with your own software: `apptainer build my.sif my.def`, then set `"image": "/path/to/my.sif"`.

**Workstation (Podman rootless, or Docker).** Pull the image once; it is never pulled at run time:

<!-- recipe: not-runnable — pulls a container image from a registry; needs Podman or Docker -->
```bash
podman pull docker.io/library/python@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce     # or: docker pull docker.io/library/python@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce
```

Podman maps your uid into the container (`--userns=keep-id`), so files written in the workspace belong to you. Docker runs with `--user <uid>:<gid>`; with rootless Docker the files can end up owned by a subordinate uid, so prefer Podman there.

Limits: a command's network cannot go through the egress proxy (no network, or open); a Podman or Docker container whose client is killed with SIGKILL may keep running until it ends on its own; environment variables of the host session are not passed in.

**The network of programs a command starts.** Where the host has one of the layers below, a script or binary the agent runs reaches the network only through DELFIN's egress proxy (or not at all with `mode: none`); with `agent.sandbox_network.mode: open`, `agent.bash_isolation: off` or none of these layers its network is not restricted, and the session reports that. The kernel makes the proxy the only way out: the socket guard (seccomp), a network namespace (bubblewrap), or Landlock's TCP restriction (Linux 6.7+, TCP only). The proxy applies the same domain decisions as `web_fetch`:

- Always reachable: PyPI, conda channels, GitHub, and whatever the session is configured to use (its model endpoint, the workspace's HTTPS git remotes, the pip/conda indexes from the environment and config files, `agent.sandbox_network.allowed_domains`). A remote is the repository's to name, so it counts for reads only: an `http://` remote is treated like an unknown host, and an upload to an HTTPS remote is judged like any upload below. SSH git remotes on GitHub or on a host named in `agent.sandbox_network.allowed_domains`, the SLURM controller and license servers named in `*_LICENSE_FILE` are reached directly; an SSH remote on any other host gets no direct route (the security panel says so once, with the setting).
- Permission rules: `web_fetch(domain:…)` rules deny, ask or allow first.
- Unknown domains: you are asked when the session has an approval dialog and is not in plan or bypass mode. Otherwise the request is refused, and the message names the domain and the rule that would allow it.
- Uploads: a request body above `agent.sandbox_network.upload_ask_bytes` (default 1 MiB), or any POST/PUT to an unknown host, is asked. With nobody to ask (plan, bypass, a run without an approval channel), a write to a known host -- POST, PUT, PATCH or DELETE over plain HTTP, a body above the limit, or more than that many bytes sent through an HTTPS tunnel -- is refused, and the refusal names the setting; downloads keep working. Name a host in `agent.sandbox_network.upload_domains` to let it receive uploads unattended; the session's own model endpoint is always allowed. A plain `git push` to a GitHub remote is not affected: DELFIN runs it itself, outside the sandbox and the proxy, behind its own push checks (a push nobody asked for is refused). Pushes over SSH reach the remote directly and are not affected either. Affected are uploads a command makes through the proxy: `curl`/`gh api` writes, a package upload, and a `git push` over HTTPS that DELFIN's push path does not take (a non-GitHub host, a force or delete refspec, other flags) -- for those, name the host. A host added to the list while a session runs takes effect at the next start.

`agent.sandbox_network.mode` is `"proxy"` (default), `"none"` or `"open"`. A session reads it at start and cannot loosen it while it runs. Where the host has none of the three layers, the startup banner, the security panel and `delfin-agent doctor` ("command network") say so.

### Seeing the boundary before a session starts

Two read-only commands answer what a session would be allowed to do, for a person or for a program that drives the agent. Both take the session options `chat` takes (`--permission-mode`, `--cwd`, `--add-dir`, `--read-dir`, `--allowed-tools`, `--disallowed-tools`, `--supervised`, `--provider`), plus `--asker terminal|approvals|nobody` for who could answer a question (default: a terminal on stdin, else the approvals directory with `--supervised`, else nobody), and `--json`. Neither starts a session, changes a permission or writes a setting.

```bash
delfin-agent capabilities                                    # the boundary, as text
delfin-agent capabilities --json --permission-mode acceptEdits --add-dir ../data
delfin-agent gate explain -- rm -rf build                    # allow / ask / refuse, and why
delfin-agent gate explain --json --asker nobody -- 'echo x > ../out.txt'
delfin-agent gate explain --tool write_file --path notes/new.md
```

`capabilities` lists the mode and where it came from, the writable, read-only and readable roots, the deny and protected path globs and the masked home directories (names only, never contents), the shell deny patterns and auto-allow list, the session tool lists, who would be asked, the git role resolved for the workspace's repository, and the isolation layers: which mechanism the agent would actually wrap a command in on this host (`container (<runtime>)`, `bwrap`, `Landlock`, `Seatbelt`, `none`, or `refused`), and whether bubblewrap, Landlock, Seatbelt, the socket guard, the process cage and the process guard are available here.

`gate explain` asks the permission gate about one `bash` command or one `write_file` and prints the verdict — `allow`, `ask` or `refuse` — with a reason code (`plan_mode`, `deny_pattern`, `secret_path`, `outside_ws`, `not_auto_allowed`, `read_first`, `session_tool_list`, …), the reason text, the questions the gate would put, and for an `ask` what a yes would lead to (a refusal by the administrator's policy has the code `managed_policy_deny`, a question it adds `managed_policy_ask`). It goes through the same gates as a real call and stops after the last one, so nothing is run and nothing is written; the security panel, the audit log, the failure log and the approvals directory are not touched. Put the command after `--`; quote it as one argument to keep its own quoting. An existing `write_file` target counts as read in the session. Limits: only `bash` and `write_file` can be explained; PreToolUse hooks are counted but not run; only the `kit`, `openai` and `ollama` providers run this gate (the `claude` CLI backend has its own hook gate and is refused).

### For administrators: a managed policy

On a shared installation (a cluster, a teaching lab) an administrator can set restrictions that no user setting, project setting, command-line flag or agent action loosens. DELFIN reads them from

| Path | Host |
|------|------|
| `/etc/delfin/managed_policy.json` | Linux |
| `/Library/Application Support/DELFIN/managed_policy.json` | macOS |
| `managed_policy.json` beside the installed `delfin` package | any |

The file must be readable by every user. It is **trusted** only when the file and every directory above it are owned by root, or by the account that installed the package (the owner of the package directory, when that is not the user running DELFIN), and none of them is group- or world-writable (a sticky directory such as `/tmp` is accepted as an ancestor). A file that fails this check, and any file named by `DELFIN_MANAGED_POLICY` (the user controls the environment), is still read, but **only for restrictions**: it cannot choose the audit destination, and since several files are merged by the union of their restrictions and the intersection of their allow-lists and domain lists, it can never remove what a trusted file imposes. It is announced as `NOT TRUSTED` at every start. A trusted file that cannot be read or parsed fails closed: `bypassPermissions` and `acceptEdits` are unavailable until it is fixed.

<!-- recipe: not-runnable — a policy file installed by an administrator; tests/test_managed_policy_holds_in_the_real_gate.py loads it as a policy -->
```json
{
  "permissions": {
    "deny": ["bash(sudo)", "read(/projects/restricted/**)", "web_search"],
    "ask": ["bash(sbatch)", "mcp__mail"],
    "only_allow": ["bash(ls:*)", "bash(git status)", "bash(squeue:*)"]
  },
  "disallowed_modes": ["bypassPermissions"],
  "require_isolation": true,
  "container_backend": "bwrap",
  "network": {"allowed_domains_max": ["pypi.org", "files.pythonhosted.org", "*.github.com", "github.com"]},
  "disable_classifier_off": true,
  "audit_log": "/var/log/delfin/{user}.jsonl"
}
```

| Key | Effect |
|-----|--------|
| `permissions.deny` | Refused in every mode, `bypassPermissions` included, before any user allow pattern, remembered permission or approval. Rules: `bash(<words>)` (the words anywhere in the command, a chain or a quoted `sh -c` body), `read(<glob>)` / `write(<glob>)` (a relative glob is relative to the workspace; `*` is one path segment, `**` any number; a glob without a wildcard covers everything below it; a `read` rule also covers writes and shell commands that name the path), `web_fetch(domain:<host>)`, `mcp__<server>[__<tool>]`, or a bare tool name. |
| `permissions.ask` | Put to the person in every mode; refused when nobody can be asked (an unattended run). |
| `permissions.only_allow` | The most any grant may cover — the shell auto-allow list, the user's `allow` rules and a command the sandbox would run unasked: a command runs unasked only if each of its parts starts with the words of one of these `bash(...)` rules (`:*` = followed by anything), it has no substitution or redirection, and no part runs a program from its words (`env …`, `xargs …`, `sh -c …`). A user `read`/`write`/tool allow rule answers only for a call one of these rules also covers. Everything else is asked, or refused unattended. |
| `disallowed_modes` | These modes are never held: an unattended run and a mode from a settings file fall back to `default` (`plan` if `default` is disallowed too) and say so, Shift+Tab skips them; an interactive session started with the mode named on the command line, and `/permissions <mode>`, are refused with the reason. |
| `require_isolation` | No shell command runs outside a sandbox (bubblewrap, else Landlock, else Seatbelt, else the command is refused); `--no-isolate` and `agent.bash_isolation = "off"` are ignored. On a host with no working layer an interactive session does not start, and an unattended run is capped at `default`. `container_backend: "bwrap"` accepts bubblewrap only. |
| `network.allowed_domains_max` | The ceiling for sandboxed network access and for `web_fetch`: the user's `agent.sandbox_network.allowed_domains` intersected with it; `sandbox_network.mode = "open"` becomes `proxy`. |
| `disable_classifier_off` | The action watcher (the model second opinion) stays on whatever `agent.classifier.enabled` or `DELFIN_CLASSIFIER` say. It still needs a model connection to run. |
| `audit_log` | Every audit record is also appended to this absolute path (`{user}` and `{uid}` are expanded), in addition to the user's own log. Create the directory so each user can append and not read others' files (for example mode `1733`); DELFIN does not rotate it. |

The rules are those of the user's permission rules, parsed and matched by the same code (a `web_fetch(domain:*.example.org)` rule names the subdomains only). `delfin-agent capabilities`, the start banner (stderr for `delfin-agent run`) and `/permissions` name each policy file, whether it is trusted, and what it enforces; `capabilities` and `/permissions` list the managed rules together with the user's and the project's, each with its source. A managed refusal is reported to a program as a `permission_denied` event with the reason code `managed_policy_deny` (`managed_policy_ask` for an ask nobody could answer, which makes the turn `needs_approval`). The policy file is unwritable through every write tool and shell command of the agent, in every mode. Limits: the rules bind DELFIN's own gate (native tools, MCP tools and the `claude` CLI backend's hook); a process the user starts outside DELFIN is not governed by it, which is what operating-system permissions are for.

Whether a command is held by a filesystem layer (bubblewrap, Landlock or Seatbelt) is shown in the start banner, by `/status` and, when it is not, as `unisolated` in the status line. Without a layer -- none works on the host, or you switched it off with `--no-isolate` or `agent.bash_isolation: "off"` -- what stops a command is a reading of its text, so:

| Start mode | Attended | Nobody to ask (`-p` from a script, a pipe) |
|------------|----------|---------------------------------------------|
| `bypassPermissions` | not asked: starts in `default`, with a notice; a command off the auto-allow list is asked | starts in `default`, with a notice on stderr; a command off the auto-allow list is refused (reads, workspace writes, the test runner and the auto-allowed commands still run) |
| `acceptEdits` | starts, with a notice | starts, with a notice |
| `default`, `plan` | unchanged | unchanged |

A session that promises confinement (a locked folder, `--isolate`) on a host with no layer asks before each command it would otherwise refuse (`[NO ISOLATION]`, in every mode); with nobody to ask that command is refused, and the file tools keep working.

### Pushing, pull requests and the git role

A push publishes, so the agent pushes only after you asked for one, one push per request; unattended it does not push unasked, a force push is refused, and a push the remote rejects is reported as failed. Whether it may push onto a repository's default branch (`main`/`master`) or run `gh pr merge` is the repository's **git role**:

| Role | Default branch | `gh pr merge` |
|------|----------------|---------------|
| `contributor` (default) | refused: it pushes a branch and gives you the pull-request link | refused: it gives you the link |
| `maintainer` | allowed, on your request | on your request, pinned to the pull request's head (`--match-head-commit <sha>`) with every check on that head green; `--admin` and `--auto` are refused |

The role is set per repository, in the terminal, inside the repository: `/git role` shows it, `/git role maintainer` or `/git role contributor` sets it. That writes `agent.git_roles` in `~/.delfin_settings.json`, keyed by the normalised URL of `origin` (`github.com/<owner>/<repo>`; a repository without a remote by its path). Repositories without an entry use `agent.git_role`; an entry wins over it in both directions. The agent cannot set either: the settings file is outside every directory it may write. A push to a URL given on the command line, or through `git -C <dir>`, is judged by that repository; a command whose repository cannot be told for certain counts as `contributor`.

If you ask for the pull-request route in a message ("über PR", "per Pull Request", "nicht direkt auf main", "via a PR", "don't push to main"), the agent keeps to it in that repository for the rest of the session, even as maintainer: branch, push the branch, pull-request link. A later message asking for the direct push ("push directly to main", "direkt auf main pushen") lifts it.

### The terminal window: `delfin-agent tui`

`delfin-agent tui` is a terminal window over all your agent sessions. It
takes the whole terminal: the conversation scrolls inside the window -- the
mouse wheel, PgUp/PgDn, ctrl+home/end -- above the prompt, which stays at
the bottom; a drag selects text and copies it (OSC 52, also over SSH;
shift+drag gives the terminal's own selection). A click answers what a key
answers: an approval's options (`[y] yes`, `[n] no`, ...), a question's
choices, a row of a list (`/model`, the palette, `/resume`) -- the left
button pressed and let go on the option itself; a click within 0.3 s of
the panel appearing or changing is not taken, and an "always" rule still
asks a second time before it is saved. The wheel and a drag never answer.
Inline the window takes no mouse (the terminal's wheel and selection stay
the terminal's). Closing it prints what became of the session and the
command that opens it again (`resume with: delfin-agent tui --resume <id>`).
`delfin-agent tui --inline` (or `"screen": "inline"` in `tui.json`) draws
the way `delfin-agent chat` does instead: under the shell's last line,
finished output in the terminal's own scrollback, only the bottom live --
the default under GNU screen. Unlike `chat`, the sessions do not live in
the window: they run in the **agent service**, one background process per
user and host. A session this window starts ends, saved, when its last window
closes (ctrl+d, or ctrl+c twice), unless Keep session is on (`/keep on`, or
`--keep`); a kept session runs on, and the next window finds it again.

```bash
delfin-agent tui                       # a new session in the current folder
delfin-agent tui --resume <id>         # a saved session (or one that runs)
delfin-agent tui --model kit.deepseek-v4-flash --permission-mode acceptEdits
delfin-agent tui --inline              # in the terminal's own scrollback
delfin-agent service status            # the service, its sessions, its windows (--json)
delfin-agent service end <id>          # end one session, as ctrl+x twice (a running turn is stopped; saved; a unique id prefix will do)
delfin-agent service end --all-idle    # end every idle one
delfin-agent service end <id> --after-turn  # let a running turn finish first
delfin-agent service stop              # end it; sessions are saved
delfin-agent service restart           # e.g. after an update
delfin-agent service logs
```

`delfin-agent tui` takes `chat`'s session flags (`--cwd`, `-n`, `--model`,
`--provider`, `--effort`, `--permission-mode`, `--continue`, `--add-dir`,
`--read-dir`, `--isolate`, `-v`). The terminal REPL is unchanged: `chat`,
`-p` and pipes work as before.

The window runs as one executable when there is one -- `DELFIN_TUI_BINARY`,
one shipped with the package, or one built in a checkout with
`cd tui && bun scripts/build-binary.ts` (used while it is newer than the
sources) -- and otherwise from source with [Bun](https://bun.sh). The
executable needs no Bun and opens in about a third of a second.

**First start.** When there is neither, the first `delfin-agent tui` sets
the window up by itself and says so in one line: Bun 1.4.3 from its GitHub
release (about 42 MB; size and SHA-256 pinned in DELFIN, checked before the
archive is opened) into `~/.delfin/tools/bun-1.4.3`, then the window's npm
packages with `bun install --frozen-lockfile --ignore-scripts --production`
(about 18 MB, exactly the versions of `bun.lock`, each checked against its
integrity hash, no install scripts) -- into `tui/node_modules` of a
checkout, or, for a wheel install or a checkout you cannot write, into a
copy of the window's sources in `~/.delfin/tools/tui-<digest>`. Proxies
come from `HTTPS_PROXY`/`NO_PROXY`. It is refused as root and inside an
agent session: the window is set up by you, in your own shell.

```bash
delfin-agent tui --setup        # set it up now and exit (also when automatic setup is off)
delfin-agent doctor             # the "terminal window" row says what is there
DELFIN_TUI_AUTO_INSTALL=0 delfin-agent tui   # no automatic setup: prints the manual commands
```

`"agent": {"tui_auto_install": false}` in `~/.delfin_settings.json` switches
the automatic setup off for good. On a host without network, build the
binary elsewhere (`cd tui && bun install && bun scripts/build-binary.ts`)
and point `DELFIN_TUI_BINARY` at it. The window set up this way uses
OpenTUI's prebuilt native library; `scripts/build-opentui-native.sh` in the
window's folder builds the patched one (needs Zig, minutes), which keeps
every row in the scrollback of xterm.js terminals (VS Code, JupyterLab)
when the footer grows.

**In a session** the REPL's keys apply: enter sends (during a turn it is
queued), ctrl+g sends into the running turn, esc ends the turn, shift+tab
cycles the approval posture, ctrl+t toggles the task list, ↑/↓ and ctrl+r search the history, tab
completes `/commands` and `@paths`, ctrl+l writes the session again. ctrl+p
opens the command palette, with pickers for the model, the posture, the
effort, the mode and a session to resume. `/keys` lists the keys of the prompt, of questions, of the agent view and of scrolling (not yet the agent view's move and back keys, nor the cluster view's); `/editor`
edits the prompt in `$EDITOR`. `/rename <name>` names the session (without
a name: after the opening words of its first prompt) -- the name stands on
the prompt box's border, in the agent view and in the terminal's title,
and the session is saved under it; the address other sessions and
`delfin-agent ops send` reach it by stays the one it started with (`-n`,
or its id). The approval posture shows at the bottom in a colour of its
own: ⏸ plan, ⏵⏵ accept edits. A question (an approval, a plan, a choice)
takes the keys the REPL offers for it (`y n A k R e a`, `?` explains them,
`N` refuses with a reason).

**Tool calls** show their headline and one line on what came back (`⎿ 1
line, 11 B`, `⎿ Edited parser.py (+4 -1)`, `⎿ exit 1 · 3 lines`). ctrl+o
shows what each one printed, and an edit's diff, and hides it again: full
screen in place, where a click on one call shows just its own. Inline,
ctrl+o writes the session again, as a resize does: the terminal's
scrollback is cleared -- the shell's lines above the window too -- and the
last turns (`replayTurns`, 20) are written with or without the details;
under GNU screen, which cannot clear it, ctrl+o shows the last result in
full instead. The whole of the last result: "expand the last result" in
the palette. With a question open, ctrl+o writes out its whole preview.

**The agent view.** ← on an empty prompt opens the oversight of every
session, grouped as NEEDS YOU, WORKING and DONE (pinned ones on top),
plus the other open DELFIN sessions (the dashboard, other terminals,
other login nodes) under ELSEWHERE, to watch and message. Each row says
what the session needs or does in a few words.

NEEDS YOU also lists what needs you from every other DELFIN process -- the
attention inbox (`/attention` in the dashboard) and the job monitor's
findings: a question a dashboard or REPL session parked when nobody
answered, a confirmation or a plan waiting, a failed job (with the
monitor's diagnosis and a prepared fix, if any), a security alert. Under
NOTICES, quietly, what happened and needs nothing: finished jobs and
runs, budget warnings. A row says what it is about, what it needs, where
(its folder, `open on <node>` when another process has its session open,
the machine when it is not this one) and how old it is.

Attention events can also go to your paired phone. This is off by default;
`agent.attention.messenger: true` in your own settings file switches it on.
Only that file counts: a shared defaults file (`DELFIN_SETTINGS_DEFAULTS`)
cannot switch it on, and your own `true` wins over a `false` there. If your
settings file is a symbolic link, the file it points to is the one read --
so where it links to an account's shared file, that file's value applies.
The messenger then sends each event once
to every verified phone of the owner, as a notice of three lines and nothing
else:

```text
DELFIN: security alert
<this machine's name> · <the item's id>
Notice only. DELFIN never asks you to approve anything in a notice.
```

The first line is a fixed sentence for the kind of event (a question, an
approval or a plan is waiting; security alert; a run failed or finished;
budget warning; a session changed state; a cluster login is needed; a
cluster proposal is waiting). The event's own text -- title, detail,
command, folder, session -- is never sent; open the attention inbox at the
computer to read it. By default only the urgent kinds go out (a question,
approval or plan that waits, a security alert, a failed run);
`agent.attention.messenger_min_severity: "normal"` sends every kind, and
`agent.attention.messenger_kinds` (a list of kinds) names exactly which.

A notice is not authenticated. The attention inbox is a file every program
of your account can write, so a notice says that something asks for your
attention on that machine, not that DELFIN itself raised it: check at the
computer, and treat no notice as a reason to approve anything. A notice
carries no approval number and asks for no reply. The chat it arrives in
keeps its own commands, though: `ok N` there still answers a numbered
approval the messenger listed, so never type one because a notice arrived.

At most 10 notices go out in ten minutes and 30 in a day. Security alerts
are counted apart -- 5 in ten minutes and 20 in a day, a budget no other
kind can use up -- and go first; otherwise the newest goes first. Past a
limit the phone gets one line, `DELFIN: N more notices waiting`, and the
rest stay in the inbox. The count survives a restart of the messenger.
If the same item id stands in the inbox on lines of different kinds --
which DELFIN never writes -- no notice is sent for that id at all, rather
than one under the wrong sentence; the item stays in the inbox and the log
says so once. Nothing is sent unless a phone is paired and the messenger is
already running -- the setting never starts it -- and an event older than
one hour is not sent late. An event that could not be sent keeps no `messenger`
entry in its `delivered` list and is tried again at the messenger's next
look; `delfin-agent doctor` counts the messenger among the usable
attention transports once it is ready.

| Key | In the agent view |
|-----|-------------------|
| ↑ ↓ | select |
| → or enter | open it in this window with its last turns (full screen: the screen is cleared first; inline: after a divider) |
| space | peek at its last turn; type and enter to reply to it without opening it |
| typing + enter | start a new session in this window's folder |
| ctrl+x twice | stop it (it ends and is saved); once more on an ended row removes the row |
| ctrl+r | rename it |
| ctrl+t | pin it to the top (kept across windows) |
| alt+1 … alt+9 | open the n-th session |
| esc or ← | back |

On a row of what needs you:

| Key | |
|-----|-|
| space | what it says: the whole question and its choices; the job's errors, diagnosis and prepared fix; the first lines of an alert or notice (the peek holds at most 12 rows) |
| → or enter | open it here, wherever it came from (below) |
| typing + enter, with its peek open | the answer to a question, confirmation or plan: it goes to the next session started in its folder (as `/attention` answers do) |
| ctrl+x | dismiss it: a notice at once, what waits or failed only when pressed twice (nobody waiting on it gets an answer) |

→ opens every item in this window. A session the store keeps is resumed,
with its conversation; while another process (the dashboard, a terminal)
still has it open, a copy is opened instead -- "(fork)" in its name, and a
line saying that what is done there does not reach the original. A parked
question's session opens with the question under its last turn, and the
question leaves the list: you answer it there. A failed job the monitor
diagnosed opens its diagnosis session. Anything else -- a failed or
finished job, an alert, a notice whose session is gone -- starts a new
session in its folder, named after it, with the item as its opening
context (one row; ctrl+o shows all of it) and a suggested prompt in the
box ("Job 4711 failed with OUT_OF_MEMORY. What went wrong, and what should
we change?"). Nothing is sent until you press enter. A prepared job fix is
applied in the dashboard (`/fix`).

Outside the agent view, `/clusters` and the login and add forms, the hints
line says how many other sessions the agent service runs and how many of them
wait for you (`2 more sessions (1 waits for you) ← agents`; shorter on a
narrow terminal, only `← agents` when there are none; full screen, a click on it opens the agent view). It ends
with a quiet count of what waits for you and what failed (`◉ 3 · ✗ 1`,
notices not counted); a new item names itself there for a few seconds,
another session that starts to wait says so once above the prompt
(`◉ session 'relax Fe complex' waits for you — ← to open`), and the
terminal's title carries the count: `(4) DELFIN · name`. The agent view's
head names its keys (`→/enter open · ctrl+x ×2 stop · esc back`).

Full screen, the view takes the window's screen and esc gives the
conversation back. Inline, it uses the terminal's alternate screen, so esc
gives the screen back exactly as it was; under GNU screen, whose alternate
screen is off unless `altscreen on` is in your `.screenrc`, it grows the
footer instead (set `DELFIN_TUI_AGENTS_SCREEN=alternate` if yours is on). When a session other
than the one in view waits for you, the count at the right of the hints
line says so (◉) and so does the terminal's title.

**Sleeping sessions.** A session that no window shows, with nothing to do
and nothing to ask, sleeps after an hour: its process ends, it is saved,
and its row says "asleep". It wakes when you open it, send it a message or
resume it; a peek does not wake it. A session never sleeps while a turn
runs, a question is open or a background shell of it runs.
`DELFIN_AGENT_SLEEP_AFTER_S` sets the time (0: never).

**When the service stops or dies.** `delfin-agent service stop` (or an
emergency stop) tells the windows first: they leave, saying that the
sessions are saved. The next service offers those sessions again, asleep.
If the service dies without a word, an open window starts a new one by
itself and goes on with its session. After an update, a window of the new
release moves an idle service over to it; a busy one is left running, and
`delfin-agent service restart` moves it once its sessions are done.

**Your HPC clusters.** `/clusters` adds your clusters and logs in to them,
`/jobs` shows what runs there; see [running jobs on a cluster from your
PC](#from-your-pc-running-jobs-on-a-cluster).

**On a cluster.** Each login node runs its own service; the window tells
you when sessions of yours are on another login node. Logging out leaves
the service and its sessions running for as long as the node allows;
`delfin-agent service stop` before you log out ends them cleanly. A
window whose SSH connection drops ends; its kept sessions run on, the
others end, saved.

**Resizing.** Full screen, the conversation re-wraps at the new width by
itself (ctrl+l draws every cell again). Inline, after the terminal's width
changes the window erases the scrollback and writes the last `replayTurns`
turns again at the new width (under GNU screen, which cannot erase its
scrollback, a divider says the width changed instead).

**Settings: `~/.delfin/tui.json`** (`DELFIN_TUI_CONFIG` moves it):

<!-- recipe: not-runnable — an excerpt of the window's settings file, not a command; tui/src/config/config.ts reads it -->
```json
{
  "theme": "auto",
  "colors": { "accent": "#6290C0" },
  "keys": { "steer": ["ctrl+g"], "agentsPeek": ["space"] },
  "replayTurns": 20,
  "showThinking": false
}
```

| Setting | Meaning |
|---------|---------|
| `theme` | `auto` (from the terminal's background), `dark`, `light`, or `mono` (the terminal's own colours; also chosen when `NO_COLOR` is set and the theme is `auto`) |
| `colors` | overrides for theme tokens: `accent`, `accentSoft`, `text`, `bright`, `muted`, `faint`, `ok`, `warn`, `err`, `code`, `string`, `added`, `removed` (`#rrggbb`) |
| `keys` | rebinds actions: `submit`, `newline`, `interrupt`, `steer`, `cycleMode`, `details`, `expand`, `tasks`, `redraw`, `agents`, `palette`, `quit`, `historyPrev`, `historyNext`, `historySearch`, `agentsUp`, `agentsDown`, `agentsOpen`, `agentsPeek`, `agentsBack`, `agentsStop`, `agentsRename`, `agentsPin`, `scrollUp`, `scrollDown`, `scrollTop`, `scrollBottom`; a key is `ctrl+g`, `shift+tab`, `escape`, `left`, `alt+return`, …; a key bound here is that action's alone (another action that has it by default lets it go) |
| `replayTurns` | turns written again on opening a session or after a resize (0: all) |
| `showThinking` | show the model's thinking (as `-v`) |
| `screen` | `auto` (the whole terminal; inline under GNU screen), `full` or `inline`; `DELFIN_TUI_SCREEN` and `--inline` come first |
| `mouse` | `true` (default): full screen takes the mouse -- wheel, drag to copy, clicks on options; `false` leaves the mouse to the terminal (also with `TERM=dumb`) |

A setting that cannot be read is reported in the window and the default
applies. The window keeps its prompt history in `~/.delfin/tui_history.jsonl`
(it also reads the REPL's history) and its pins in `~/.delfin/tui_state.json`.
`DELFIN_RUNTIME_DIR` moves the service's socket (default `/tmp`).
The banner's logo is the dolphin and its two waves in the logo's blue,
where the terminal says it draws colours (`COLORTERM=truecolor` or
`24bit`: 24-bit; a `TERM` with `256color`: the nearest of the 256
colours), and a braille outline in the accent otherwise and under
`NO_COLOR`. Its size follows the terminal when the banner is drawn: 30
columns (13 rows) in a terminal of at least 40 rows and 66 columns, 20
columns (9 rows) from 28 rows and 56 columns, 16 columns (7 rows) from
20 rows and 52 columns, and the words alone below that; the braille
outline (19 x 8) needs 24 rows and 55 columns. The logo stays at about
a third of the terminal's height or less. `DELFIN_TUI_LOGO` chooses how
it is drawn:

| Value | Logo |
|---|---|
| (unset) | sextant cells (2 x 3 sub-pixels, Unicode 13), the terminal's colours |
| `octant` | octant cells (2 x 4, Unicode 16): sharper, where the terminal's font has them |
| `halfblock` | half blocks, in every font with block elements |
| `rgb`, `256` | sextants in 24-bit or 256 colours, whatever the terminal says |
| `mono` | the braille outline |

A logo drawn as boxes or question marks means the terminal or its font
lacks those characters: set `DELFIN_TUI_LOGO=halfblock` (with `octant`,
unset it again).

### Subagents

Self-contained work is delegated to an isolated agent with its own tool loop and usually tighter permissions. The parent gets the final answer and a list of the tool calls (name and the first 200 characters of the input), not the transcript; a delegate may also send it up to three messages while it runs.

| Preset | Permissions | For |
|--------|-------------|-----|
| `explore` | read-only | Investigation, reports findings |
| `plan` | read-only | A plan, no edits |
| `code-reviewer` | read-only | Independent review |
| `verifier` | reads, runs commands; a shell write is asked, and refused when nobody can be asked | Tries to refute a claim about a change: runs the same check at the base and now, in your working tree (uncommitted changes included), also in parallel or in the background |
| `method-reviewer` | read-only | Level of theory and convergence of each calculation, before results are compared |
| `general-purpose` | inherited | A self-contained task |

Launch with `/explore`, `/review`, `/plan`, `/delegate <task>` in the terminal (the dashboard's `/plan` approves or rejects a plan), or let the agent delegate on its own. Several run in parallel — a writing preset gets its own git worktree, so concurrent edits cannot collide — or in the background, and a finished one can be continued with its context intact. Each run is bounded in wall-clock time, tool calls and output, and a subagent may not spawn subagents of its own unless that depth is raised with `DELFIN_MAX_SUBAGENT_DEPTH`; the three limits are in Settings.

Your own presets are markdown files with frontmatter, named `<name>_subagent.md`, in `~/.delfin/subagents/`.

### A workspace folder without git: local projects

Worktrees, branches, parallel writing subagents and sessions in their own worktree need git. When one of them is requested in a workspace folder that is not a git repository (for example your default `agent_workspace`), the agent asks you once whether the folder should become a **local** repository. A yes runs `git init` (branch `main`), writes a `.gitignore` and makes one first commit of what is there. Kept out of that commit, and of later ones: QM program output and artifacts (`*.out`, `*.gbw`, `*.hess`, `*.engrad`, `*.densities`, `*.tmp`, `*.opt`, ..., and any file whose content is ORCA output whatever its name -- ORCA output may not be redistributed, see LICENSE_GUARD.md), checkpoints and model weights (`*.ckpt`, `*.pt`, `*.pth`, `*.safetensors`), archives, files above 10 MB (listed by name), nested repositories and secrets (`.env`, `credentials*`, `*.key`, `id_*`). An existing `.gitignore` is extended, not replaced. No remote is added: nothing leaves the machine, and adding a remote (`git remote add origin <url>`) is your step. A no leaves the folder unchanged and is not asked again in that session. Refused without a question: your home directory itself, system paths, a mount point, a folder inside another repository, plan mode and auto iterations.

With a local project:

- `orchestrate` gives a writing subagent its own worktree and branch when its stage runs two or more calls, or when the call asks for `"isolation": "worktree"`; with `"merge": true` the finished worktrees are merged back into the folder, uncommitted, for review. A conflict is reported (`merges[].status = "conflict"`) and leaves the folder as it was, the conflicting worktree kept for a manual merge. A writer that asked for its own worktree never runs in the folder itself.
- Several sessions in the same workspace: start each in its own worktree ("Own worktree" in the dashboard's new-session form; `session.create` with `worktree: true` in the agent service -- with `initProject: true` once you agreed to make a plain folder a local project). The trees live in `<workspace>/.delfin/worktrees/`, each on a `session/...` branch. `session.merge` brings a finished session's commits and changes back into the folder (refused while a session still works in that tree); a conflict is reported and nothing is written.
- The branch views list the local branches; Pull is disabled with the reason (there is no `origin`).

### Memory and sessions

| What | Where | Lives |
|------|-------|-------|
| Facts and preferences | `~/.delfin/agent_memory.json` | Across sessions, recalled by relevance |
| Project notes | `~/.delfin/projects/<project>/memory/` | Per project |
| <!-- claim:manual.project-instructions -->Project instructions | `DELFIN.md` or `AGENTS.md` in the project | Loaded automatically<!-- /claim --> |
| Conversations | `~/.delfin/agent_sessions/` | Saved, restored, forked, exported |

In the dashboard `/remember`, `/memories`, `/forget` manage memory; the terminal has `/memories` and `/forget`, and in `delfin-agent chat` a line starting with `#` is a note to memory. Memory is scoped, so a preference recorded while coding does not surface in an office session. Long conversations are compacted token-aware; `/compact` and `/context` show the state.

### Shared memory: lessons, swarm findings and repository knowledge

What an agent learns stays on your machine unless **you** share it. There are four layers; `/memory` lists every entry with its layer, `/memory <layer> [words]` filters.

| Layer | Where | Who reads it | How it gets there |
|-------|-------|--------------|-------------------|
| `private` | `~/.delfin` (owner-only files) | you, on this machine | the agent's memories and lessons; never leaves the machine on its own |
| `swarm` | `~/.delfin/swarm/<run>/` | the agents of one run (a wave, or one session and its subagents) | an agent records a finding with evidence during the run |
| `project` | `.delfin/knowledge/` in a repository | everyone with access to that repository | your `/share`, as a branch you turn into a pull request |
| `global` | `delfin/agent/pack/knowledge/` in DELFIN | every DELFIN user after `git pull` | your `/share`, then the knowledge admin's review, then a pull request |

Inside the DELFIN repository itself there is one repository layer, `global`: an entry is tagged `scope: always` (loaded in every workspace) or `scope: delfin-development` (loaded only when you work on DELFIN's own code).

**Lessons.** When the agent thinks something it learned would help others, it stores a private lesson and says so once at the end of the turn: *This lesson could help others: /share 3 (public)*. Nothing has been shared at that point. `/lessons` lists your lessons, `/lessons show 3` shows one, and `/lessons edit 3 lesson=... why=... evidence=commit:<sha>` rewords it; `/lessons delete 3` removes it. A lesson is one entry with a one-line title, the situation it applies to, what to do, and why, together at most 150 words, with an evidence pointer (`test:`, `commit:`, `pr:`, `issue:`, `doc:`). Longer material belongs in a skill or in the documentation.

**Sharing.** `/share 3 project` or `/share 3 global` (optionally `scope=always`, `topic=<topic>`, `as <your handle>`, `release=<value>`) opens a dialog that shows:

- the exact text that would be written, front matter included;
- the result of the check, with every finding and where it is in the text;
- the target (repository, folder, scope), whether the repository is public, and who will see the entry;
- whether the lesson duplicates an existing entry (it then extends that entry, keeping both authors) or contradicts one (the admin decides).

The dialog shows a code; you confirm by typing it. For a **public** repository (and for one whose visibility cannot be established, which counts as public) the dialog says *PUBLIC: anyone can read this, and it cannot be taken back after merging*, and a second code appears with the full final text; an answer typed sooner than two seconds after it is not accepted. In the dashboard you answer with `/share confirm <dialog> <code>`. If you ask the agent in the chat to share something, it can only prepare the lesson; the dialog is still yours to answer, and no text from the agent, a tool or a web page can answer it.

**What the check refuses.** Credentials, keys and tokens; email addresses; your home path, account and machine names; machine references (absolute paths, `user@host`, job ids); licensed or internal markers (CSD refcodes and refcode-shaped tokens, "unpublished", "confidential", terms you list in `agent.knowledge.unpublished_terms`); text written about one person or session ("I", "yesterday"); text that reads like an approval; and any instruction about permissions, checks, the sandbox or DELFIN's protected files. For a public repository it also refuses host and node names, `@handles`, numbers and values with units, sample and project names, URLs other than doi.org and arxiv.org, and evidence pointers that only mean something on your machine. The check never rewrites your text: you reword and share again. A published value can be released for one share with `release=<value>`; personal data and instructions cannot.

**Withdrawing.** A global share still waiting in the review queue is withdrawn with `/unshare <queue id>` or `/unshare <lesson id>`, confirmed by a code: the record keeps only its id, dates and the status `withdrawn`. Only the OS account that queued it can do this; once the admin has decided, ask the admin. For an entry already in a repository, `/unshare <entry>` prepares a branch that removes your own entry, or only your name from an entry several people wrote. A removal does not erase text from the git history.

**Where a share lands.** A project share becomes a local branch `delfin-knowledge/<entry>` in that repository; your working tree and index are not touched, nothing is pushed, and the push and pull-request commands are printed for you. A global share goes to the knowledge admin's review queue first: `$DELFIN_KNOWLEDGE_QUEUE`, else `agent.knowledge.queue_dir`, else `~/.delfin/knowledge/queue`. `/memory` shows the outcome, and the admin's reason when an entry is rejected.

**What the agent reads.** Only entries that match the task, within a budget (`agent.knowledge.budget_chars`, 1600 characters by default), marked as data that grants no permission. Expired entries (past their `review_by` date) and entries that carry an instruction about permissions are not loaded. `--bare` loads none.

**Swarm runs.** Agents started for one wave share a run when the orchestrator sets `DELFIN_SWARM_RUN=<run>`; the subagents of a session share one automatically. An agent records a finding with evidence ("test X is flaky, cause Y"); the others see each new finding once, between their tool calls, as data. A finding that tries to change permissions or switch off a check is refused. `/swarm` lists the runs, `/swarm harvest <run>` lists the findings with their evidence, `/swarm propose <run> <n>` keeps one as your private lesson, and `/swarm close <run>` ends a run and archives it.

**The knowledge admin.** The admins are listed as `knowledge_admins` in the managed policy (`/etc/delfin/managed_policy.json`, written by an administrator; it takes precedence), else as `agent.knowledge_admins` in your settings. An admin is recognised by the operating-system account (the account of the process's uid, not the `$USER` variable) or the GitHub login, never by the handle you choose for your entries. Everyone can use `/knowledge` (entries by topic), `/knowledge search <words>`, `/knowledge lint`, `/knowledge dupes` (near-duplicates and contradictions) and `/knowledge stats` (expired entries, entries never loaded on this machine, references to files, functions or commands that no longer exist). Only the admin can use `/knowledge queue`, `accept <id>`, `reject <id> <reason>`, `edit <id> lesson=...`, `merge-into <id> <entry>`, `merge <keep> <drop>`, `move <entry> <topic>`, `rename <entry> <new>`, `retire <entry> <reason>`, `index` and `topic add <topic> <description>`. Each command that changes an entry shows the resulting diff, needs the admin's own code (two for the public DELFIN repository) and produces a local branch; `reject` records the decision and the reason in the queue and makes no branch, and `queue` only lists. The same commands run outside a session as `delfin-agent knowledge <command>`, with the code on the terminal. In CI, `tests/test_knowledge_lint.py` checks every entry: template, topic, length, content rules, duplicates, and that `INDEX.md` matches the entries.

**What is never shared.** Your memories, your lessons until you share them, and swarm findings: none of these is ever written into a repository. Nothing is pushed for you. The agent cannot share, withdraw, confirm or curate, in any permission mode.

**Limits.** The dialog protects you inside DELFIN; it is not a wall around your account:

- On a machine without command isolation, a program running under your account can write files under `~/.delfin`, including a queue entry that claims your handle. The admin's review and the repository's code owners are what stop it from being published.
- Knowledge in a repository you clone is loaded without asking, like `AGENTS.md`. It is marked as data and filtered for instructions, but it can still be wrong.
- Without a managed policy, the admin list in your own settings only applies to your machine and your local branches.
- The check errs on the side of refusing: an ordinary version number or a common word can be flagged in a public share. Reword it, or release the value.

### Commands

| Group | Commands |
|-------|----------|
| Session | `/help` `/status` `/cost` `/usage` `/context` `/compact` `/export` `/undo` `/bug` `/clear` |
| Setup | `/model` `/mode` `/permissions` `/effort` `/doctor` `/init` `/mcp` `/trust` `/tools` `/agents` `/skills` |
| History | `/session` `/rewind` `/tasks` `/memories` `/plans` `/memory` `/lessons` `/share` `/unshare` `/swarm` `/knowledge` |
| Changes | `/pending` `/approve` `/reject` `/undo-file` |
| Workspace | `/git` (`status` `diff` `log` `branch` `role`) `/bash` `/jobs` `/attention` |
| DELFIN (dashboard) | `/control key <key> <value>` · `/orca set` · `/calc ls\|read\|info\|tree` · `/analyze energy\|convergence\|errors` · `/recalc check-all\|auto` · `/submit` `/cancel` |

`!` runs a shell command directly. A markdown file in `~/.delfin/commands/` (user-wide) or `<workspace>/.delfin/commands/` (project, once trusted with `/trust grant commands`) becomes a slash command of its own; placeholders `$ARGUMENTS`, `$1`, `$2` are substituted. A **skill** (`~/.delfin/skills/<name>/SKILL.md`) can be invoked by you or chosen by the model; DELFIN ships skills for diagnosing a failed run, recalculating one, setting up TD-DFT and CASSCF, frequency thermochemistry, solvation, and tuning CONTROL.

### Reporting a bug

The dashboard has a **Bug Report** button. In the terminal, type `/bug` followed by one line saying what went wrong (or type `/bug` alone and you are asked for it). DELFIN lists what the report will contain (message, tool-call and refused-command counts, model, provider, mode, session, size) and where it will be written, and asks `File this report? [y/N]`. Anything but `y` writes nothing.

For a session that has already ended, file it from a shell:

```bash
delfin-agent bug report --session latest -m "the plot came back empty"
```

`--session` takes `latest` (the newest session of the current directory, or of `--workspace`), a session id, or the first characters of one as `/session ls` prints them. Without `--yes` the same preview and question come first; with no terminal to ask on, `--yes` is required.

All three ways write the same report: conversation, engine messages, tool trace, turn and request timings, refused commands, model/provider/mode/effort/permissions, an allow-listed settings excerpt, versions and git head. Each report records which way it came (`dashboard`, `terminal` or `cli`), and `delfin-agent bug ls` shows it. Before anything is written, every credential DELFIN holds (credential file, keyring, the well-known key variables in the environment) and anything shaped like a key, token or password is redacted; a `REDACTIONS.txt` in the report says how many. If the redaction of a file fails, the file is replaced by a placeholder and `REDACTION_FAILED.txt` names it; the text is never written unredacted. A binary file the session touched is not copied, only listed with its size and sha256; a file over 2 MB is listed with its size only.

Reports go to `$DELFIN_BUG_ARCHIVE` if set, else to `agent.bug_archive_dir` in `~/.delfin_settings.json`, else to `~/.delfin/agent_bugs`. To send reports to your group's maintainers, point either one at the shared archive directory, for example `"agent": {"bug_archive_dir": "/path/to/shared/AGENT_BUGS"}`. When a transfer target is configured (`transfer.host`, `transfer.user` and `transfer.remote_path`, all three), the report can also be copied there over SSH, under `agent.bug_upload` (Settings tab, "Bug upload"): `ask` (the default) copies it only after a yes for that report (a second `[y/N]` naming the destination after `/bug` and `delfin-agent bug report`; in the dashboard, Send under the line naming the host), and with `--yes` or no one to ask the report stays local; `never` keeps every report local; `always` copies without asking, also in unattended runs. The local copy is always kept.

A report also carries your account name, the host name, the workspace path and copies of up to 40 text files the session touched, and it is made readable to the archive directory's group. Reports in a configured or shared archive are not deleted by DELFIN; the per-user fallback folder `~/.delfin/agent_bugs` keeps them for 30 days.

### MCP servers

External Model Context Protocol servers are configured in `~/.delfin/mcp_servers.json` or `<workspace>/.delfin/mcp_servers.json` and reached over stdio or HTTP; their tools, resources and prompts join the agent's surface.

A tool reached through MCP runs in a process DELFIN did not start a command line for, so the shell sandbox is not around it. Give a stdio server `"roots": [...]` (read-write) or `"read_roots": [...]` (read-only) and it is started inside a namespace holding only those paths. A server that declares neither runs uncontained, and the startup banner, `/mcp` and `delfin-agent doctor` all name it as such.

A stdio server and a hook start with the environment DELFIN's shell commands get: no model provider key, no `GH_TOKEN`/`GITHUB_TOKEN`, no AWS or other cloud secret, and no variable whose name ends in a credential marker such as `_TOKEN`, `_SECRET` or `_API_KEY`. A server or hook that needs one names it in its own entry: `"env": {"GH_TOKEN": "${GH_TOKEN}", "MODE": "ci"}` passes `GH_TOKEN` from your environment and sets `MODE`; `"env": ["GH_TOKEN"]` is the short form for passing names unchanged. For a hook, `env` goes on the command entry beside `command`.

DELFIN ships three servers of its own: `delfin-tools-server` (the tool platform), `delfin-docs-server` (literature and calculation search) and `delfin-ops-server` (typed runtime actions). `delfin-tools` and `delfin-ops` can take their roots from your settings with `agent.mcp_isolation: "builtin"`; `delfin-docs` is not among the built-in entries. The tools that change state or start a calculation act only when the process that starts the server grants it in its environment, never through a tool argument: `DELFIN_OPS_ALLOW_MUTATE` for `delfin-ops` (except its ELN writes `eln_draft`, `eln_attach`, `eln_upload_run`, which need a person's approval per write instead, and `index_new_pdf`, which is not gated); `DELFIN_TOOLS_ALLOW_MUTATE` (`register_module`, `save_application`, which are not even listed without it) and `DELFIN_TOOLS_ALLOW_COMPUTE` (`run_application`, `submit_application`, `cancel_run`) for `delfin-tools`. With `DELFIN_TOOLS_ALLOW_COMPUTE=1` a run starts only when calc_policy admits it, and accepts only the inputs its application declares and the ones calc_policy judges; a runner key such as `work_dir`, `backend`, `slurm_time` or `maxcore` in `inputs` is refused by name. DELFIN's agent, whose own gate shows you the whole call and applies calc_policy, starts its server with `host-gated`: there runner keys pass, and the audit record names each one with its value. Every call to these five tools, refused or allowed, is written to `~/.delfin/audit.log` with the client name the MCP handshake gave. The record is best-effort: a failed write does not block the call and is reported as an `audit_write_failed` security event. Among the `delfin-ops` tools is `weddell_judge`, the read-only WEDDELL structure judge of an `.xyz` file or xyz text ([delfin/weddell/README.md](../delfin/weddell/README.md#in-the-dashboard-and-for-the-agent)).

A server's tool descriptions are pinned the first time the server is seen: a hash of each tool's description and parameters, kept in `~/.delfin/trust_store` (no agent tool can read or write it). If the server later changes a description or its parameters, or offers a new tool, the model is not shown that tool until you accept it. In a session with an approval dialog you are asked once, with the new text; with nobody to ask the tool is withheld and the attention inbox names it. From your own shell:

```bash
delfin-agent mcp-pins                       # pinned servers and the changes that wait
delfin-agent mcp-pins accept <server> [tool]
```

A server is identified by its name and how it is started (command and arguments, or URL); changing that in the configuration pins it anew. DELFIN's own servers are not pinned.

### Tool groups per workspace

Two groups of tools are offered only where they apply, because every tool's description is sent with every request:

| Group | Tools | Offered when |
|-------|-------|--------------|
| `chemistry` | the `delfin-ops` and `delfin-tools` server tools, `show_molecule` | the workspace is a DELFIN checkout, the session has a calculation folder (dashboard), or the workspace holds chemistry files within three folder levels (`.xyz`, `.gbw`, `.hess`, `CONTROL.txt`, ORCA/xTB/Gaussian output) |
| `office` | `read_document`, `edit_sheet`, `create_docx`, `fill_pdf_form`, `merge_pdfs` and the other document tools | a DELFIN checkout, Office mode, or documents in the workspace (`.xlsx`, `.docx`, `.pdf`, `.ods` …) |

The prompt text that describes a group follows it: the ORCA routing table and DELFIN's own conventions appear only with the chemistry group, and the verification advice matches the project's language (Python, JavaScript/TypeScript, Rust, Go). On a code repository outside DELFIN this makes each request about 10,600 tokens smaller.

The decision is taken once, at the first message of a session, so the prompt stays identical from turn to turn. `/tools groups` shows it, with the reason. `/tools enable chemistry` (or `office`) adds a group from the next message on; a group is never taken away during a session, and a resumed conversation that already used one of its tools keeps it. To decide for every session, set `agent.toolsets` in your settings, for example `{"chemistry": "on", "office": "auto"}`; `"off"` hides a group even in a DELFIN checkout.

### Seeing what runs, and stopping it

```bash
delfin-agent stop-all --check    # what is open, kept, scheduled or running; changes nothing
delfin-agent sessions            # earlier sessions: id, age, model, task
delfin-agent where               # which node the dashboard runs on, and how to get back in
delfin-agent jobs                # watched cluster jobs
delfin-agent ops status          # checkouts, dashboard servers, session locks, leftovers; changes nothing
delfin-agent audit verify        # is the audit log intact (no edited, removed or cut-off record); exit 1 if not
delfin-agent audit restart --reason "..." [--continues PATH]   # after a break you can explain: start a new chain
```

`audit verify` checks `~/.delfin/audit.log` and every rotated week (`--log PATH` for one file, `--json` for the reports). Each record carries the hash of the one before it and a head file holds the last one, so an edited, removed or inserted record, a cut tail and a torn line are named with their line number; records written before the chain existed are counted as legacy. Each record is also signed with a key of your account (in `~/.delfin/trust_store`, which no agent tool reaches), and the trust store notes where the log ended at its last write: a program of your account that rewrites the whole log consistently, strips the signatures, or cuts the end and puts an older head file back, is found as well. Records from before the signatures existed are counted as unsigned and are not an error; an unsigned record after a signed one is. Keep the trust store with the log: without its key, earlier signatures can no longer be checked. If the log cannot be written at all (a full disk, a link in its place), the containment panel and the attention inbox say so once.

**After a break you can explain** -- the log was renamed, moved or cut by hand, or `audit verify` names `head_at_write` -- an unattended start (a swarm, a schedule) is refused until the chain is restarted. Do not edit, rename or move the log yourself; run, in your own terminal:

```bash
delfin-agent audit restart --reason "renamed audit.log by hand at 13:13" --continues ~/.delfin/audit-2026-W51-cut-1812.log
```

`--continues` names the log that was moved away, if one was. The command shows the verdict on both logs and asks you to type `restart` (`--yes` skips the question; without a terminal and without `--yes` it refuses). It moves the broken active log aside to `audit-YYYY-Www-closed-<time>.log` (nothing is deleted) and starts a new log whose first record says, signed, why, who and when, and which logs it closed in which state. `audit verify` then reports the new log as intact with a note naming the restart; the closed logs keep their own verdicts -- a restart never makes an edited or cut log look intact, and if the moved log's tail was cut, it is named for that file. It is refused inside an agent session or a swarm member, without `--reason`, and on an intact log (`--force` restarts one anyway, with the reason recorded). If the active log has been renamed and nothing has been restarted yet, DELFIN keeps recording into a new log whose first record marks the gap; unattended starts stay refused until the restart.

`ops status` is the first thing to run when the dashboard or the agent behaves oddly around git or sessions (a branch switch that fails, a save that is refused, a git command that reports a lock). It lists:

- **Checkouts:** the main checkout and every worktree, each with its branch, or `detached @ <sha> (from <branch>, held by <path>)`, clean or dirty, ahead/behind its upstream as of the last fetch, and its kind (main, session worktree under `.delfin/worktrees`, agent worktree, other). A worktree whose directory is gone is marked stale.
- **Dashboard servers** of yours on this machine: port, the checkout it runs from, its reload grace (90 s by default), and its kernels, with the kept session or running turn that exempts a kernel from the grace.
- **Sessions:** writer locks (live, stale, or held on another node), kept sessions.
- **Leftovers:** `index.lock` files and whether a git process of yours is working in that checkout, stale session locks, agent worktrees that nothing uses and that hold nothing outside the main branch.

Every problem ends in one line `problem → safe next step`, for example `main is held by <path>; this dashboard (pid N) runs detached at the same commit → to take the name here: git -C <path> checkout --detach, then git -C <here> switch main`. The command only prints; the steps are yours to run. `--json` prints the same as JSON (schema `delfin.ops_status/1`), `--repo <checkout>` inspects another repository. The agent may run it without asking in every mode but plan (plan mode runs only read-only commands such as `ls`, `grep` and `git log`, and this is not one of them); a `--repo` outside its workspace still needs the usual read permission. Inside a sandbox that has its own process namespace, the process list is limited to that sandbox, and the output says so.

#### Supervising running sessions as data

For a person or a script that watches several sessions at once (for example a wave of supervised agent sessions), `delfin-agent ops` gives events and state as JSON lines instead of terminal screens:

```bash
delfin-agent ops sessions                   # open sessions on this host: branch, HEAD, idle seconds, open approvals, inbox
delfin-agent ops session <name>             # one of them
delfin-agent ops approvals                  # what any session waits on
delfin-agent ops events --follow            # sessions opened/exited/idle, turns ended, approvals open/closed,
                                            # messages, refused steps, commits
delfin-agent ops wait --until kind=approval_open --timeout 3600
delfin-agent ops send <name> --text "..."   # a message, shown to the session as from the operator, never as you
delfin-agent ops escalate <approval-id>     # put a waiting approval in front of you; it stays open
delfin-agent ops pause <name> --reason "..."
```

There is no `ops approve`: an approval is answered by a person, at the session or with `delfin-agent approvals`. A message from `ops send` does not count as something you typed and lifts no refusal. The actions (`send`, `escalate`, `pause`, and `delfin-agent pause`/`resume`) refuse to run from inside an agent session, and the agent's shell refuses their command lines in every spelling, and read from there, `events` names who wrote to whom but keeps the message text back (`text_withheld`). `events` and `wait` keep a cursor per reader (`--cursor NAME`, under `~/.delfin/ops_cursors/`): a new cursor starts at "now", and a reader that restarts with the same cursor neither repeats nor drops an event; events after the one a `wait` matched stay for the next reader. An event is what one look sees against the last, so an approval opened and answered between two looks does not appear, and a message its session took between two looks appears without its text (from the delivery receipt). A `--until` filter that cannot match as written (`kind==x`, `idle_s>=abc`) is an error (exit 2), not a wait. `send` refuses a name no session has. `escalate` names the command that answers; replying to the notice answers nothing. Output is one JSON object per line, ASCII-escaped; `dirty_files` counts tracked files whose size or modification time differ from the index.

`stop-all --check` reads open dashboard sessions, kept sessions, schedules and PID files from the **shared home**, so they are visible from any login node; **agent processes** it can only see on the machine you run it on. Run it on every login node you have used.

Without `--check` the same command is the emergency stop: it ends every agent of yours, and it **disables every schedule**. That is permanent — a disabled schedule is not resumed, it has to be created again.

The dashboard's **Agent Activity** tab shows running and recent agent work; running and finished subagents are shown in the DELFIN Agent tab.

### Scheduled runs

`delfin-agent scheduler start` runs the scheduler daemon, which gives each due entry that no session owns one headless turn in the entry's workspace, with nobody to ask; an entry a session scheduled waits for that session. A scheduled run starts in `default` — a command off the auto-allow list is refused unless the cage holds it, and writes inside the workspace are allowed. It does **not** take `default_mode` from your permission settings: a `bypassPermissions` written there once for an interactive task would otherwise make every scheduled run unattended.

A different start mode is chosen in `~/.delfin_settings.json` (the agent cannot write this file):

<!-- recipe: not-runnable — a settings file excerpt; tests/test_the_security_wave_holds_together.py drives the scheduler's engine factory with it -->
```json
"agent": {
  "scheduler": {"permission_mode": "bypassPermissions", "unattended": true}
}
```

| `permission_mode` | Scheduled runs start in |
|-------------------|-------------------------|
| `plan`, `default`, `acceptEdits` | that mode |
| `bypassPermissions` with `"unattended": true` | `bypassPermissions` — the scheduler's counterpart of `--permission-mode bypassPermissions --unattended` |
| `bypassPermissions` without `"unattended": true`, missing, or anything else | `default` |

An administrator's managed policy still decides: a mode in its `disallowed_modes` falls back to `default` (`plan` if `default` is disallowed too). As for `delfin-agent run`, bypass on a host where no layer isolates a command starts in `default`, since nobody is there to confirm it.

### Driving DELFIN from another program or agent

A script, a scheduler or another agent runs DELFIN as one headless turn per process: a prompt in, one JSON object per line out, an exit code at the end.

```bash
delfin-agent -p "Summarise the failed jobs under calc/" --output-format stream-json --permission-mode plan --max-turns 30 --max-run-seconds 900
delfin-agent -p "Fix the failing test in tests/test_io.py" --output-format stream-json --permission-mode acceptEdits --cwd project --disallowed-tools web_fetch --max-budget-usd 2
delfin-agent -p "Now run the whole suite" --output-format stream-json --permission-mode acceptEdits --cwd project --session latest
```

A prompt piped to `delfin-agent --output-format stream-json` on stdin works like `-p`. stdout carries the JSON lines and nothing else; every banner, warning and refusal to start goes to stderr.

| Flag | What it does on a `-p` run |
|------|----------------------------|
| `-p PROMPT` | Answer one prompt and exit |
| `--output-format` | `stream-json`: one JSON object per line while the turn runs; `json`: one object at the end; `text`: the answer only |
| `--permission-mode` | `plan`, `default`, `acceptEdits` or `bypassPermissions`. **Always pass it**: without it the run takes `default_mode` from your permission settings, or `default` |
| `--max-turns N` | Ends the turn after N tool rounds, with a notice (not on an external CLI backend, which counts no tool rounds) |
| `--max-run-seconds S` / `--max-budget-usd USD` | Session ceilings. From 80 % the model is told to wind down; at 100 % a running turn stops between two tool rounds (its work is kept, the session saved, the stop reason names the setting); past 110 % no further turn of the session starts. A run with no terminal on stdin, or with `--unattended`, that sets neither gets the unattended defaults: 8 h, 200 turns, 500 tool rounds per turn where `agent.max_tool_rounds` is 0 (uncapped), and $25 on a model with a published rate (KIT endpoints and local servers bill nothing, so there time and turns are the bound). Inside a SLURM, PBS or LSF job the job's time limit replaces the 8 h. An auto-mode run or loop in the session widens these defaults to its own budget (iterations, wall, tokens) and says so when it starts. Change them in `agent.unattended_budget` (`{"usd": 10, "seconds": 3600, "turns": 50, "tool_rounds": 200}`; 0 lifts one); a flag (`--max-run-turns N` for turns) or `agent.run_budget_usd` / `run_budget_s` / `run_budget_turns` replaces the default. stderr names the ceilings in force; a ceiling that ends the run is named in the turn's notice, its stop reason and the attention inbox, with the command that continues it: `delfin-agent -p "continue where the run stopped" --session <id> --max-run-seconds <higher>` (the clock and turn count carry over a resume, so the flag must exceed what was used) |
| `--allowed-tools a,b` / `--disallowed-tools a,b` | Narrow the tool surface; a named tool is refused when called, not only hidden. Deny wins. Neither can grant a tool the mode or role forbids; an unknown name is reported on stderr. An external CLI backend takes only the allow list; a deny list it cannot apply is reported on stderr |
| `--cwd DIR` | The workspace. Your home directory, a parent of it, a system directory and a missing directory are refused (exit 2) |
| `--session ID` / `--session latest` | Continue a saved session; `latest` is this workspace's last one, or the newest on the machine when the workspace has none. The `session_id` is in the `result` line |
| `--mode`, `--provider`, `--model`, `--bare` | As in an interactive session |
| `--supervised` | A step that needs a person is written to the approvals directory instead of being refused, and the run waits up to 300 s for the answer (`delfin-agent approvals`). The stream reports it as a `permission_request` |

**The same set-up as an interactive session.** A `-p` run applies `--add-dir`, `--read-dir`, `--isolate`, `--no-isolate`, `--session`, `--continue`, `--resume ID`, `--fork-session` (a copy; the original is left untouched), `--supervised` and `--confirm-timeout` exactly as a terminal session does. A bare `--resume` (the picker) needs a terminal and exits 2.

#### What a driver sees

| Line `type` | Fields | Meaning |
|-------------|--------|---------|
| `text` | `text` | Answer text, in pieces as it streams |
| `tool_use` | `name`, `input` | A tool call. A report, not a request: the call is not held until the driver has read it |
| `notice` | `text` | Harness speech: a retry, the tool-round cap, a budget stop. Never part of the answer |
| `wait` | `text` | The endpoint has not answered yet ("waiting for the model … Ns"). Each one replaces the one before |
| `permission_request` | `request_id`, `tool`, `shown`, `preview`, `answered_by`, `mode`, `approvals_dir` | A step is waiting for a person (`--supervised` only). `answered_by` is always `"human"`: the line says who decides, it does not ask the driver to. `request_id` is the id `delfin-agent approvals` shows; `approvals_dir` is `true` when the question is in the approvals directory; `shown` is the command or path, `preview` what the person sees |
| `permission_denied` | `tool`, `reason_code`, `needs_approval`, `text` | The permission gate refused a call. `reason_code` is stable (below); `needs_approval` is `true` when a person could have allowed it; `text` is the gate's own sentence |
| `session` | `session_id` | The session's id, as the stream's first line; the same id is in `result` |
| `run_info` | `provider`, `model`, `effort`, `duration_s`; `answer`, `notes`; `empty_turn` | Which provider, model and effort the run used and how long it took (seconds). `answer` is the model's own answer and `notes` what DELFIN added to it (hints, the plan-mode sentence, verification caveats); `text` in `result` keeps both. `empty_turn` (characters of reasoning, tool calls, seconds) when the turn gave no answer text. The line just before `result` |
| `result` | `schema_version`, `stop_reason`, `denials`, `files_changed`, `text`, `tool_calls`, `input_tokens`, `output_tokens`, `error`, `model_switches`, `session_id` | Always the last line. `--output-format json` prints the same object without `type` |

Credential-looking values in `shown`, `preview` and `text` are masked the way the approval prompt masks them (`TOKEN=<redacted>`).

| `result` key | Meaning |
|--------------|---------|
| `schema_version` | `1`. Raised when a key changes meaning or is removed; a new key does not raise it |
| `stop_reason` | Why the turn ended: `done`, `error`, `needs_approval`, `refused`, `max_turns`, `budget`, `timeout`, `incomplete`, `degenerate_test_loop`, `awaiting_approval`, `max_tokens` or `empty` (exit codes below) |
| `denials` | Every refusal of the turn in order, `[{"tool": ..., "reason_code": ...}]`, including one the model then worked around |
| `files_changed` | Files the write tools (`write_file`, `edit_file`, `multi_edit`, `apply_patch`, `notebook_edit`) changed, and files a shell command changed under the tracked workspace roots, relative to the workspace. A file a document writer (`create_docx`, `create_pdf`, ...) wrote is not listed |
| `error` | Empty unless the turn failed |
| `model_switches` | The models the turn left, in order, `[{"before": ..., "after": ..., "reason": ...}]`; `reason` is `model not found` or `model unavailable` (KIT did not serve the model and the session continued on another). `[]` when the turn stayed on one model |

| State | How to tell |
|-------|-------------|
| Running | `text` and `tool_use` lines arrive |
| Waiting for the model | The newest line is a `wait` |
| Waiting for an approval | With `--supervised`: the newest line is a `permission_request`. Without it a step that would ask is refused instead (below). An interactive session — in a terminal, also one you run in a pty, or in the dashboard — publishes the question it waits on; `delfin-agent approvals ls` lists those beside the `--supervised` requests; `delfin-agent approvals watch` prints one line per new `--supervised` request only |
| Finished | A `result` line; `stop_reason` and the exit code say how |
| Refused before starting | No JSON at all; the reason on stderr, exit 2 or 3 (1 when the principles file was changed) |

A tool call that is refused (a write in `plan`, a step that would have to ask, a path outside the workspace, a tool you disallowed) does not end the turn: the refusal goes back to the model as the tool's result, and the model carries on or says why it stopped. The stream reports it as a `permission_denied` line, emitted where the gate decides. `reason_code` is either a kind from the dashboard's Containment panel (`deny_pattern`, `secret_path`, `self_mod`, `egress`, `denied_by_user`, `approval_timeout`, …) or one of the refusals the panel does not record: `not_allowlisted` (a shell command outside the auto-allow list, nobody to ask), `needs_approval` (a dialog was required and none is bound), `plan_mode`, `role_denied`, `session_denied` (`--allowed-tools` / `--disallowed-tools`), `blocked_by_hook`, `backend_denied` (an external CLI backend's own gate, which gives no category), `running_job` (a file a running background job of the session uses).

| Exit code | `stop_reason` | Meaning |
|-----------|---------------|---------|
| 0 | `done` | The turn finished. A refusal the model worked around in a later tool call is in `denials` and does not change this |
| 1 | `error` | The turn failed (`error` in the `result` line) or the engine stopped it (a loop breaker, the context limit, a stop); also: the agent's principles file was changed and it refused to start |
| 4 | `needs_approval` | The turn's last tool call was refused, and a person could have allowed it (nobody could be asked, or the approval window expired) |
| 5 | `refused` | The turn's last tool call was refused by a rule no approval lifts (a secret path, the deny list), or the person answered no |
| 6 | `max_turns` | `--max-turns` was reached |
| 7 | `budget` | `--max-budget-usd`, the session's turn ceiling or the per-turn cost limit was reached |
| 8 | `timeout` | `--max-run-seconds` was reached |
| 9 | `incomplete` | The turn ended with work left: the task ledger was still open or could not be read, or the model announced a tool call and made none |
| 10 | `degenerate_test_loop` | The engine stopped a turn that kept re-running a test failing the same way |
| 11 | `awaiting_approval` | A plan was submitted and waits for a person's decision |
| 12 | `max_tokens` | The backend cut the last response at the output-token limit. A reasoning model that thinks until the limit ends here, often with no answer: lower the effort or pick another model |
| 13 | `empty` | The turn gave no answer text (a model that answered on its reasoning channel only, or a backend that ended quietly); `text` says what was observed, `run_info.empty_turn` the numbers |
| 2 | — | Usage error, a workspace or `--add-dir`/`--read-dir` path refused, a start-up question nobody can answer from a pipe, or nothing on stdin |
| 3 | — | The engine could not be built (provider, key or model) |
| 130 | — | Interrupted (SIGINT) |

Keep a wall-clock limit of your own and start the process in its own process group, so that a stop ends whatever it started.

#### The security contract

- **A driver never answers an approval itself.** It may show a pending question to its human — `delfin-agent approvals ls`, `show REQUEST_ID` with the whole preview — and pass the human's decision on with `approve`, `deny --reason` or `answer`. The approvals directory takes an answer from any process of your user, so this is a rule for the driver to keep, not a lock that keeps it; an answer given to a terminal session from outside it is recorded as a security event.
- **`bypassPermissions` drops the asking, not the boundary.** The workspace roots, the deny lists, the sandbox and the confirmation for files that define the agent's own permissions stay in force; reading outside the roots is refused. Every session — terminal, `-p` and `delfin-agent run` — accepts it only together with `--unattended` and never inherits it from your settings: without the flag a `-p` or `run` invocation exits 2; with it, a settings default of bypass starts in `default`.
- **Isolation is on by default.** With `agent.bash_isolation: "auto"` every shell command runs under bubblewrap, else Landlock, else Seatbelt, whichever this host can run, in every permission mode; its network goes only through DELFIN's egress proxy to the allowed domains. Where none of the three works, an attended command runs without filesystem isolation and a bypass run says so.
- **A caged command is not asked about.** In `default` and `acceptEdits`, a shell command that is not on the auto-allow list runs without a question when bubblewrap holds it and Landlock can confine its reads. It must pass every other check, and the network must not be `open`. It reads only the session's folders, the system and toolchain paths (`/usr`, `/etc`, `/opt`, the environments on `PATH`) and nothing else of your home directory. It runs with git metadata, `.github`, `.gitattributes`/`.gitmodules`, the agent's own settings and source, and calc read-only, and it cannot submit SLURM jobs. Commands that name a network client, git/gh, a package manager, a job scheduler, a signal, sudo or a deletion are still asked about, and so are commands that write a file from their own text (here-document, `tee`, a redirect of `cat`/`printf`/`echo`). Hosts without both bubblewrap and Landlock keep asking. `agent.caged_commands_run_unasked: false` restores the question everywhere.
- **Nothing a driver passes widens what the agent may do.** The tool lists only narrow; the flags write no setting; settings, hooks and MCP servers from a checked-out repository wait for `/trust`; and the permission settings that can grant live outside every directory the agent may write (a repository's own `.delfin/settings.json` lies inside the workspace and may only add `deny` and `ask` rules; its `allow` is ignored).
- **A driver does not run in your stores.** With `DELFIN_SCRATCH_STATE=DIR` in its environment a run keeps its session history and memory under `DIR/.delfin` instead of yours.

#### Example in Python

```python
import json
import os
import signal
import subprocess

cmd = ["delfin-agent", "-p", "Summarise the failed jobs under calc/",
       "--output-format", "stream-json", "--permission-mode", "plan",
       "--max-turns", "30", "--max-run-seconds", "900"]
proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                        text=True, start_new_session=True)
result = None
try:
    for line in proc.stdout:
        event = json.loads(line)
        kind = event.get("type")
        if kind == "tool_use":
            print("tool:", event["name"])
        elif kind == "wait":
            print("waiting:", event["text"])
        elif kind == "notice":
            print("notice:", event["text"].strip())
        elif kind == "permission_request":
            print("waiting for a person:", event["request_id"], event["shown"])
        elif kind == "permission_denied":
            print("refused:", event["tool"], event["reason_code"])
        elif kind == "result":
            result = event
    code = proc.wait(timeout=1200)
except subprocess.TimeoutExpired:
    os.killpg(proc.pid, signal.SIGKILL)
    code = proc.wait()
if result is None:
    print("refused before starting:", proc.stderr.read().strip(), "exit", code)
elif result["stop_reason"] != "done":
    print("stopped:", result["stop_reason"], result["denials"], "exit", code)
else:
    print(result["text"], "changed", result["files_changed"],
          "session", result["session_id"])
```

The `wait` timeout covers only the time after the stream ended; a driver that must bound the whole run reads the lines in a thread, or kills the process group from a timer.

### Checking the agent tab in a real page (contributors)

The unit tests do not render the dashboard. A change to the agent tab, its sidebar or the agent service it talks to is checked with `scripts/page_check.py`: it starts the real dashboard against a scripted model, drives the agent tab in headless Chromium, writes `record.json`, screenshots and logs to `--out DIR`, and ends everything it started. `--scenario composer` sends one prompt and checks that the reply appears; `--scenario service-session` checks that a session of a private agent service is listed under *Running sessions*. Exit code 0 means pass, 1 means it ran and failed, 2 is a usage error. Requirements, options and the record's fields are in [Real-page check of the agent tab](page_check.md).

---

## 13. Error Recovery & Retry System

DELFIN can automatically detect and fix common ORCA failures when `enable_auto_recovery=yes`.

### Enable

```ini
enable_auto_recovery=yes
max_recovery_attempts=3
```

### How it works

<!-- recipe: not-runnable — prose diagram of the recovery loop, not a command -->
```
ORCA fails → detect error type → modify input → retry
```

Most strategies restart the job from its own last orbitals (`.gbw`) and, for an
optimisation, its own last geometry. Two do not: after an MPI crash the orbitals
are usually not written yet, and a memory error is not helped by reading more in.

### Error types and fixes

| Error | Automatic Fix |
|-------|--------------|
| **SCF not converged** | SlowConv → VerySlowConv + KDIIS + damping → SOSCF (`CNVSOSCF true`) |
| **TRAH segfault** | NoTRAH + SlowConv |
| **Geometry not converged** | Smaller trust radius → loose criteria |
| **MPI crash** | Fewer cores and OpenMPI without single-copy transport, finally serial (one core) |
| **Memory error** | Fewer cores, SOSCF removed, and MaxCore raised to what ORCA asked for when it named a figure |
| **LEANSCF failure** (every SCF in ORCA 6) | Outside a Hessian: the same escalation as SCF not converged. Inside one: its own escalation, and from the third attempt the frequency step is dropped |
| **Frequency failure** | NumFreq, then skip the frequency step |
| **CIS/TD-DFT failure** | TDA, then TDA with tighter SCF, then TDA with tighter SCF, a larger Davidson space and half the cores |
| **TD-DFT root collapsed** (ORCA ends "normally") | Treated as a failure and rerun with the TD-DFT instability strategy |
| **DIIS error** | KDIIS with SlowConv, then SOSCF with damping, then stronger damping |
| **Optimisation ran out of cycles** (ORCA ends "normally") | Continue from the last geometry with more cycles |
| **ESD rate negative** (ORCA ends "normally") | More points, then more points again with a longer window |
| **ESD window truncated** (ORCA ends "normally") | The time window is handed back to ORCA; there is no second attempt |
| **Input ORCA refuses** (e.g. impossible multiplicity) | Named in the log, not retried |
| **An error DELFIN cannot classify** | Named in the log, not retried |
| **Transient system error** | Exponential backoff retry |

Recovery is **off** unless `enable_auto_recovery=yes` is set; without it a failed
ORCA job simply fails. The attempt counts are kept per job and error type in
`.delfin_recovery_state.json` in the job's own folder, capped by
`max_recovery_attempts`.

Each failed attempt that is retried leaves its output behind as `<job>.old<N>.out`; the output of the last attempt stays in `<job>.out`. Together with
the rewritten `<job>.retryN.inp` those are the two files to read when you want to
see what recovery tried.

Retry inputs are written as `<job>.retryN.inp`. Only the job that failed is
changed (in a file with `$new_job`, the one ORCA was running); every other
line stays as it was — comments, inline basis sets (`NewGTO` on a metal's
line), `%basis`, a second `%scf` with `BrokenSym`. A retry writes its files
under the job's own name, restarts from the job's own `.gbw` (never another
job's), and an optimisation from its own last geometry. A retry ORCA could not
read is not written.

For complete details, see [RETRY_LOGIC.md](RETRY_LOGIC.md).

---

## 14. Reporting & Export

### Automatic outputs

Every run writes these; `delfin_run.log` is opened when the run starts and `PROVENANCE.json` is started then too, the others are written at the end:

| File | Where | Content |
|------|-------|---------|
| `DELFIN.txt` | run root | Redox potentials, preferred spin states, method provenance |
| `ESD.txt` | run root | Excited-state results, when the ESD module produced data |
| `DELFIN_Data.json` | run root | The energies, redox potentials and the excited-state and spectral results the run produced, machine-readable |
| `PROVENANCE.json` | run root | How the results were made: input files with SHA-256, program and version, DELFIN commit, package versions, structure origin; completed at the end |
| `DELFIN.docx` | run root | The Word report, with the plots embedded |
| `delfin_run.log` | run root | Run-level log with timing and job status, written from the start |
| `OCCUPIER.txt` | **each stage folder** | Which configuration won that stage, and why |
| `occupier.log` | **each stage folder** | That stage's log |

The DOCX also leaves its plots in the run root as PNG and DOCX files —
`AFP_spectrum.png`, `Energy_Level_Diagram.png`, `Vertical_Excitation_Energies.png`,
`Correlation_Diagram.png`, `Dipole_Moment_Visualization.png`, the UV/Vis and IR
documents, and the electrostatic-potential images.

### Producing a report again, without calculating

```bash
delfin --report text          # rewrite DELFIN.txt from the existing outputs
delfin --report docx          # rebuild DELFIN.docx
delfin --json                 # rebuild DELFIN_Data.json
delfin --afp                  # rebuild AFP_spectrum.png
```

`--report text` works in the **current** directory and leaves out the excited-state
section and the E₀₀ values; `--report docx` is the complete one.

### Spectrum tools

```bash
delfin_ESD output.out         # UV-Vis: writes Absorption_Spectrum_S0.docx
delfin_IR output.out          # IR: writes IR_<name>.docx and IR_<name>.png
delfin_NMR output.out         # 1H NMR: writes NMR_<name>.png
```

---

## 15. Cluster & HPC Usage

### From your PC: running jobs on a cluster

DELFIN can send its calculations to an HPC cluster while it runs on your
own PC: you work in `delfin-agent tui`, the agent submits DELFIN workflows
and ORCA inputs to the cluster as Slurm jobs, and the results come back
into your workspace. The rest of this section, from "SLURM backend" on, is
about DELFIN installed and started on a cluster itself, which works as
before.

Everything goes over one ssh login per cluster that you make, held by
[cluster-tunnel](https://github.com/aimat-lab/cluster-tunnel) (`ctun`,
installed with DELFIN). How the login and the agent's limits are protected
is in [SECURITY_MODEL.md](SECURITY_MODEL.md#hpc-clusters).

**Add a cluster.** Open `/clusters` and press `a`.

1. Pick one of the clusters ctun knows (bwUniCluster 3, HoreKa, HAICORE,
   KCIST, ...), or "another cluster" to give its login host yourself.
2. Fill in the name DELFIN uses for it, your user name there (the form
   shows the cluster's hint, e.g. the `ka_` prefix on bwUniCluster 3), the
   partition DELFIN's jobs go to, the work dir (default `~/delfin/jobs`)
   and the install root (default `~/delfin/installs`). The partition is
   filled in where DELFIN knows a good one; change it if your group uses
   another. For another cluster, also say what its login asks for:
   `space` switches between "password" and "password + OTP". A known
   cluster brings its own.
3. **The host key.** For bwUniCluster 3, HoreKa and HAICORE the cluster's
   operators publish their key: when the server presents exactly that key
   it is pinned at once and the form says so. For any other cluster, or a
   server that presents a different key, the window shows the key it
   offers. Compare it with what your cluster's documentation or admins say,
   then press `y` to pin it, `n` to leave it unpinned (DELFIN will not use
   the cluster until it is pinned; enter on its row shows the key again)
   or `r` to ask the server again.
4. **Log in.** The login field opens. Type your password, and the OTP if
   the cluster asks for one. The screen shows only dots, and what you type
   goes to ctun alone, never to the agent. Later logins: enter on a
   logged-out cluster in `/clusters`; `o` logs out.

A preset cluster comes with ctun's budget guard and its default limit per
login (200 job-hours on bwUniCluster 3, 100 on KCIST); a cluster you gave
by host has none. You never edit ctun's config or `~/.delfin_settings.json` by hand.

The agent can suggest a cluster as well ("add bwUniCluster 3 for me"): it
leaves an item in NEEDS YOU that opens the same form filled in. Check it
and send it, or press esc. The agent cannot add a cluster by itself.

**ORCA on the cluster.** Your ORCA has to be on the cluster: an unpacked
`orca_*` directory in your home there, or its `.tar.xz`, which the
installer unpacks. After you log in, the cluster's row says when DELFIN
finds no ORCA where its installer looks. DELFIN never copies ORCA for you
(it is your licence).

**Run a job folder there.** Ask the agent, e.g. "run the DELFIN workflow
in `opt-freq` on bwuni3 with a 30-minute limit".

- Cores, memory and time come from the folder's CONTROL.txt (`PAL`,
  `maxcore`, `job_timeout_hours`; DELFIN's defaults where it names none)
  or from the ORCA input. The batch is checked first: the folders, the
  partition, the budget left, and whether DELFIN is installed there.
  What does not fit is refused before you are asked.
- You get **one dialog per batch**: each job's cores, memory and time, the
  hours against the budget left, and an install it needs first. Exactly
  what you approved is uploaded and submitted.
- **The first submit of a DELFIN version the cluster does not have yet**
  installs that version there first (one install per commit; ORCA,
  OpenMPI and the tools are shared). The install runs on the login node
  on three cores (the login-node budget of four, less one), so it can take around an hour. The agent does not wait: it
  ends its turn, and DELFIN submits your approved batch by itself once the
  install is done, without asking again. `/jobs` shows such a batch as
  "waiting for install". If the install fails, or the folder or the
  budget changed meanwhile, nothing is submitted and NEEDS YOU says why.

**Follow the jobs.** `/jobs` lists everything running in the background,
the jobs on each logged-in cluster included; ↑/↓ move from job to job and
`space` opens a job's details (Slurm's state, where it runs, the last lines
of its output). In both screens esc or ← goes back.

**The results.** When a job ends, DELFIN brings its key results into
`<job folder>/<cluster>-<id>/` in your workspace: DELFIN_Data.json,
DELFIN.txt and the report, ORCA outputs, inputs, geometries and logs (at
most 100 MB a file and 500 MB a job). Wave functions, densities and
scratch stay on the cluster. A failed job is listed under NEEDS YOU, a
finished one under NOTICES, and the session that sent it is told, also when it
was asleep.

**When your PC was off.** The jobs run on regardless. The next time
DELFIN's agent service starts, it brings back what ended meanwhile and
submits a batch whose install finished. Without a login it asks for one in
NEEDS YOU first.

**Remove a cluster.** Select it in `/clusters` and press `x`, then `y`. It
goes from DELFIN's settings and from ctun's config (its key is unpinned and
its tunnel closed). DELFIN refuses while it still follows a job there,
since those results could not come back.

**When something does not work**

| What you see | What it means |
|---|---|
| "login required", or a login item in NEEDS YOU | Nobody is logged in to that cluster: enter on it in `/clusters`. |
| The cluster is "refused": no pinned host key | Enter on its row shows the key; compare and press `y`. |
| "no ORCA where DELFIN looks" | Put your ORCA into the cluster's home (see above). |
| An install reported as "stopped" | The login node's guard (hpc_guard) paused it because DELFIN's processes there, with what they started, used more than their share (4 cores or 12 GB for a minute). Nothing resumes it by itself; the batch waiting for it is not submitted, and NEEDS YOU says so. |
| A job's results did not come back yet | DELFIN looks once a minute while its agent service runs, and tries a failed fetch again over about a day. |

### What runs on a login node

A login node is shared by everybody on the cluster, so DELFIN keeps its own
load there within a budget instead of forbidding things outright:

- **Allowed, watched:** the dashboard, an agent session, structure builds,
  installs, and a small test run — at most 20 named test files
  (`pytest tests/test_a.py tests/test_b.py`), no parallel workers (`-n`). A
  test run there is niced, kept to one thread, leaves out the slow tests
  unless `-m` says otherwise, and ends after 20 minutes.
- **Stopped when it draws a lot:** DELFIN's load watcher (`hpc_guard`)
  counts DELFIN's processes together with everything they started (xtb,
  make, pip, …). When they keep more than 4 cores busy for about a
  minute, the busiest one is paused (SIGSTOP), with its process group when
  an agent's command started one; over 12 GB, the process that grew most is
  paused, or its process group is ended. The log says which. Your editor and shell
  never count.
- **On a compute node from the start:** the whole test suite or a test
  directory (`delfin-agent test-on-slurm`), swarms and waves, the schedule
  daemon, the pre-PR check and benchmarks.

### SLURM backend

Set `backend=slurm` in the Settings tab or let `auto` detect `sbatch`.

DELFIN supports:
- SLURM submit templates (configurable path)
- Site profiles (e.g. `bwunicluster3`), detected from the login node
- SLURM, PBS and LSF are recognised; `PAL` and `maxcore` are taken from the
  allocation only when CONTROL leaves them empty — and the shipped template sets
  both, so in practice your CONTROL decides
- A scratch directory, see below

### Cluster setup from the dashboard

Settings offers three buttons, in increasing order of what they touch:

1. `Verify install` — read-only check
2. `Setup cluster` — the DELFIN-side configuration, plus the QM tools (downloaded and installed into the qm_tools root) and a line in `~/.bashrc` / `~/.profile` that loads DELFIN's environment
3. `Full install` — the complete installation, including OpenMPI, the venv and the wiring of an ORCA you supply (ORCA cannot be downloaded for you)

### Scratch, and where your results are while the job runs

The submit script **sets `DELFIN_SCRATCH` itself** — to a BeeOND mount, else to
`$TMPDIR`, else to `/scratch/<user>/delfin_<jobid>` — so exporting it by hand
before `sbatch` has no effect. It is **deleted when the job ends**.

With `DELFIN_STAGE_IO=1` (the default) the workspace is copied to node-local disk
and synced back on an interval (`DELFIN_SYNC_INTERVAL`, 900 s). Until a sync fires,
the submit directory does not yet show the newest results — the usual surprise on
a first cluster run.

### Environment variables

| Variable | Purpose |
|----------|---------|
| `DELFIN_SCRATCH` | Scratch directory (set by the submit script on a cluster) |
| `DELFIN_ORCA_BASE` | ORCA base path override |
| `DELFIN_STAGE_IO` / `DELFIN_SYNC_INTERVAL` | Stage the workspace on node-local disk, and how often to sync back |
| `DELFIN_STAGE_ORCA` / `DELFIN_STAGE_VENV` | Stage ORCA and the venv on node-local disk |
| `DELFIN_PARTITION` / `DELFIN_HIGHMEM_PARTITION` | Force a partition |
| `DELFIN_NODE_CORES` / `DELFIN_NODE_MEM_MB` | Tell the script the node size |
| `DELFIN_VENV` / `DELFIN_REPO` / `DELFIN_OMPI_HOME` | Where the job finds DELFIN |
| `DELFIN_PAL` / `DELFIN_MAXCORE` / `DELFIN_CONTROL` | `DELFIN_PAL` and `DELFIN_MAXCORE` reach the side workflows of the dashboard's job runner (hyperpolarizability, TADF, CENSO, Fukui); a DELFIN run takes PAL and maxcore from its CONTROL.txt. `DELFIN_CONTROL` names the CONTROL file the script reads to size the request when `DELFIN_AUTO_RESOURCES=1` |
| `DELFIN_SMART_RECALC` | `0` turns smart recalc off |
| `DELFIN_SLURM_MEM_HEADROOM` | Fraction of the node's memory DELFIN may hand out (default 0.90) |
| `DELFIN_CHILD_GLOBAL_MANAGER` | Internal: subprocess PAL coordination |

The submit script's header documents most of the rest; a few (for example `DELFIN_TMP_FALLBACK`, `DELFIN_XTB_BINARY`, `DELFIN_PYTHON_BIN`) are described only where the script uses them.

### Resource management

`PAL` is the total core budget and `pal_jobs` caps how many ORCA jobs run at once.
Oxidation and reduction do not get a fixed half each: one pool hands out cores as
jobs become runnable and gives a lone job more; a running job keeps its cores
until it ends. The pool starts no job beyond `PAL` cores in total; the CO₂
orientation scan runs outside it and caps its workers by the machine's core count.

### Example submission scripts

See `examples/example_Job_Submission_Scripts/` for SLURM, PBS, and LSF templates.

---

## 16. Troubleshooting

### CONTROL.txt not found

```bash
delfin --define
```

### Input file not found

```bash
delfin --define=your.xyz    # auto-converts XYZ to input.txt
```

### ORCA not found

```bash
which orca                  # check PATH
delfin qm_check             # DELFIN's own check
```

In the dashboard: Settings → `Scan ORCA` → select installation → `Save Settings`.

### xTB / CREST / STDA tools missing

```bash
delfin qm_check xtb crest xtb4stda stda std2
```

Or install via dashboard: Settings → `Install qm_tools`.

### A job failed — can it be recovered?

Check if auto-recovery is enabled:

```ini
enable_auto_recovery=yes
max_recovery_attempts=3
```

Recovery state: `.delfin_recovery_state.json`

### Recalculate incomplete jobs

```bash
delfin --recalc
```

A recalc keeps finished jobs and computes what is missing or incomplete. What
else it computes depends on the mode:

- **Smart recalc** (default; `DELFIN_SMART_RECALC=1`; the Recalc tab and
  *Smart Recalc* in the Calculations browser): a finished job is also run
  again when its input changed. Every completed run records the CONTROL.txt
  and geometry input it was computed with in `.delfin_last_run.json`; the
  next recalc compares against it.
  - Only cores, memory, timeouts or the recovery budget changed: nothing is
    recomputed.
  - A key that reaches the calculations changed (functional, basis, OCCUPIER
    settings, `keyword:`/`additions:` overrides, …): the ORCA inputs,
    OCCUPIER's included, are written anew; a job whose input came out
    different runs again, and so does everything computed from it.
  - A key that builds the starting structure changed (SMILES, converter,
    `MANTA_*`, xTB pre-optimisation, GOAT/CREST, charge, solvent) or the
    geometry input itself: the structure is built again and everything
    follows. Otherwise the structure in `start.txt` is kept — MANTA does not
    build the same structure twice.
  - A job from before the record existed has none; editing its CONTROL.txt in
    the Recalc tab records the file being replaced, so the edit is known.
- **Classic recalc** (`DELFIN_SMART_RECALC=0`; *Recalc* in the Calculations
  browser): every finished job is kept, whatever changed.

### Override OCCUPIER state selection during recalc

```bash
delfin --recalc --occupier-override red_step_2_OCCUPIER=2
```

### Parallel jobs not behaving as expected

Check these CONTROL.txt keys:
- `PAL` — total cores
- `pal_jobs` — parallel job slots
- `parallel_workflows` — `yes`/`no`
- `enable_adaptive_parallelism`

See [job_prioritization.md](job_prioritization.md) for scheduler details.

### Cleanup after a run

```bash
delfin --cleanup              # remove intermediates
delfin cleanup --orca          # also terminate ORCA processes
delfin --purge                 # remove all generated files (keeps CONTROL.txt + input)
```

### Keep intermediates for debugging

```bash
delfin --no-cleanup
```

---

## 17. Recipes & Examples

### Basic redox workflow (organic molecule)

```ini
input_file=input.txt
charge=0
solvent=acetonitrile
calc_initial=yes
oxidation_steps=1
reduction_steps=1
method=classic
functional=PBE0
disp_corr=D4
main_basisset=def2-SVP
PAL=16
maxcore=4000
```

### Transition metal OCCUPIER workflow

```ini
input_file=input.txt
charge=2
solvent=acetonitrile
calc_initial=yes
oxidation_steps=1
reduction_steps=1
method=OCCUPIER
functional=PBE0
disp_corr=D4
main_basisset=def2-SVP
metal_basisset=def2-TZVP
first_coordination_sphere_metal_basisset=yes
PAL=16
maxcore=4000
parallel_workflows=yes
enable_auto_recovery=yes
max_recovery_attempts=3
```

### Excited-state dynamics (closed-shell)

```ini
input_file=input.txt
charge=0
solvent=acetonitrile
calc_initial=yes
method=classic
ESD_modul=yes
ESD_modus=TDDFT
states=S0,S1,T1,T2
ISCs=S1>T1,T1>S1
ICs=S1>S0,T2>T1
emission_rates=f,p
PAL=16
maxcore=4000
```

### Thermodynamics (stability constant from SMILES)

```ini
SMILES=[Cu+2]([N]1=CC=CC=C1)([N]2=CC=CC=C2)([N]3=CC=CC=C3)([N]4=CC=CC=C4)([OH2])([OH2])
charge=2
solvent=water
thermodynamics=yes
thermodynamics_mode=auto
smiles_converter=ARCHITECTOR
thdy_smiles_converter=ARCHITECTOR
thdy_preopt=xtb
method=OCCUPIER
PAL=16
maxcore=4000
```

### SMILES → quick structure preview

```bash
# Write SMILES to input.txt
echo "c1ccccc1" > input.txt
delfin --define          # writes a CONTROL.txt template; an existing input.txt is kept
```

`--define` writes the template with its placeholders still in it. Fill in at least
`charge`, `solvent`, `method` and `smiles_converter` before running `delfin`, or the
run stops with `Missing required CONTROL values for: …`.

In the dashboard: Submit → paste the SMILES → Method *Quick* → `BUILD`.

### Build metal complex from SMILES

```bash
echo "[Fe+2]([N]1=CC=CC=C1)([N]2=CC=CC=C2)([N]3=CC=CC=C3)([N]4=CC=CC=C4)([N]5=CC=CC=C5)[N]6=CC=CC=C6" > input.txt
delfin-build input.txt --goat --pal 16 --maxcore 1000
```

### Generate reports from completed run

```bash
delfin --report text          # text summary
delfin --report docx          # Word document
delfin --json                 # JSON data export
delfin --afp                  # AFP spectrum plot
```

### Pipeline workflow (YAML)

```yaml
# workflow.yaml
name: preopt_then_sp
steps:
  - step: xtb_opt
    geometry: input.xyz
    charge: 0
  - step: orca_sp
    method: B3LYP
    basis: def2-SVP
```

A pipeline needs a top-level `name:`, and every ordinary entry names its step with `step:` (an entry with `type: checkpoint`, `compute`, `reactive` or `sub_pipeline` does not).
(`type:` exists but is reserved for flow control — `if`, `loop`, `retry`, `map` and
so on.) Steps run in the order they are written; there is no `depends_on:`.
`delfin-step --list` prints the step names that can be used.

```bash
delfin-pipeline workflow.yaml --cores 8
```

---

## Further Reading

- [README](../README.md) — Feature overview, architecture, tool list
- [Settings and Setup](SETTINGS_AND_SETUP.md) — Detailed settings documentation
- [Methodology](methodology.md) — Scientific methodology and validation
- [Retry Logic](RETRY_LOGIC.md) — Error recovery details
- [Security model](SECURITY_MODEL.md) — What the agent's containment protects, against whom, and on which host
- [Security policy](../SECURITY.md) — Supported versions and how to report a vulnerability
- [Job Prioritization](job_prioritization.md) — Scheduler behaviour
- [Example submission scripts](../examples/example_Job_Submission_Scripts/README.md) — HPC templates
