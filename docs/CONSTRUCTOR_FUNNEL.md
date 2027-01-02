# The constructor funnel

A SMILES run turns the SMILES into one start geometry. Until now only
`smiles_converter=MANTA` could do more than build: it ran its frames through a
screen, an optimisation and a refinement (the `MANTA_*` funnel, see
[USER_MANUAL.md](USER_MANUAL.md#manta-settings)). The constructor funnel puts
the same funnel, plus a WEDDELL selection in front of it, behind every
constructor:

<!-- recipe: not-runnable — prose diagram of the stages, not a command -->
```text
build (one or more constructors, each its full ensemble)
  -> SELECTION   WEDDELL judges, ranks, gates and keeps frames   SELECT/
  -> screen      single point per (frame, multiplicity)          GUPPY/
  -> optimise    xTB, optionally with the metal shell held       GUPPY/run_NN/
  -> refine      GOAT or CREST on the best                       GUPPY/
  -> start.txt   the winner (geometry only); branches           BRANCH_NN_*/
```

## When it runs

Nothing changes for a CONTROL file that does not ask for it. The funnel runs when

* `smiles_converter=AUTO` or `smiles_converter=BEST`, or
* any constructor (MANTA included) has one of the keys new with the funnel set:
  `SELECTION` (not `NONE`), `PRESET`, `MANTA_SCREEN_ORDER`, `MANTA_SPIN_CARRY`,
  `MANTA_SPIN_WINDOW`, `MANTA_BRANCHES`, `AUTO_THOROUGH=yes`, or
  `MANTA_OPT=xtb_held_shell`.

The older `MANTA_*` keys alone never switch a non-MANTA constructor onto the
funnel: CONTROL files written from the template carry them for every
constructor, where they did nothing, and they still do nothing there.
`smiles_converter=MANTA` with only the older keys runs exactly as before -- the
same plan, the same `start.txt`, the same `GUPPY/` folder.

## AUTO and BEST

`AUTO` builds with the measured pair, **MANTA2 and Molassembler**, each its
full ensemble, and lets WEDDELL pick; MANTA2 is first among equals when
WEDDELL cannot tell two frames apart. With `AUTO_THOROUGH=yes`, rxembed (when
installed) builds as well for a metal with coordination number 7 or more or a
hapto ligand. AUTO is not rxembed by default.

A metal-free SMILES takes the organic route (`AUTO_ORGANIC_ROUTE`, on by
default since 31.12.2026): ETKDG builds first, MANTA2 and Molassembler stay as
comparison arms, and Molassembler is left out when the SMILES sets R/S or E/Z
(it enumerates every stereoisomer and does not keep the declared one; left
out, it is no substitute either). Measured on 200 COD organics against the
route off: first frame within 0.5 A of the crystal 5.5 -> 13.5 % (21 molecules
better, 5 worse), within 1.0 A 20.0 -> 27.0 % (29 better, 15 worse,
borderline), hard picks 4 -> 0 and 5 -> 0 of 200 (too rare to be significant),
stereo of the pick 100 % in both; build and selection per molecule on one core
median 27 -> 106 s, p90 73 -> 658 s (4 of 200 ETKDG builds ran into the 1800 s
limit). `AUTO_ORGANIC_ROUTE=no` in the CONTROL
gives the route from before, tool for tool. The switch is a CONTROL key: the
funnel passes the CONTROL's keys to the route, so `AUTO_ORGANIC_ROUTE` in the
process environment does not switch it in a job -- the freeze leg is the
CONTROL line. A metal complex builds the same either way.

When a tool fails on a molecule, AUTO substitutes the next installed tool in
the order ETKDG -> Molassembler -> MANTA2 -> rxembed, and when nothing built a
frame,
NORMAL is the last resort. Every substitution is in the log and in
`SELECT/selection_report.json`. A constructor named directly
(`smiles_converter=RXEMBED`, ...) is never substituted.

`BEST` builds what the best-version resolver names (today MANTA2 at its best
construction). Under AUTO and BEST the selection is WEDDELL unless the file
says `SELECTION=NONE`. A plain `smiles_converter=MANTA` keeps MANTA's CONTROL
settings and never asks the resolver.

## Keys

Absent, every key below means what the run did before it existed.

| Key | Default | Values | What it does |
|-----|---------|--------|--------------|
| `smiles_converter` | -- | the ten constructors, `AUTO`, `BEST` | `AUTO`: MANTA2 + Molassembler for a metal complex, ETKDG first for a metal-free SMILES (`AUTO_ORGANIC_ROUTE`); WEDDELL picks. `BEST`: the resolver's constructor. |
| `PRESET` | (none) | `FAST`, `STANDARD`, `THOROUGH` | Fills every key below that the file leaves unset (absent, empty or a `[placeholder]`). A key the file sets keeps its value. |
| `AUTO_THOROUGH` | `no` | `yes`, `no` | AUTO only: rxembed builds too for CN >= 7 or hapto. |
| `AUTO_ORGANIC_ROUTE` | `yes` | `yes`, `no` (empty = `yes`) | AUTO only, metal-free SMILES: ETKDG first, Molassembler left out when the SMILES sets R/S or E/Z. `no` gives the route from before. Read from the CONTROL, not from the process environment. |
| `SELECTION` | `NONE` (`WEDDELL` under AUTO/BEST) | `NONE`, `WEDDELL` | WEDDELL judges every frame, orders them, drops frames with a hard finding and keeps what `SELECTION_SCOPE` asks for. |
| `SELECTION_RANKING` | `CRYSTAL` | `CRYSTAL`, `CLEAN` | `CRYSTAL` (R2): frames without a hard finding first, then the crystal frequency of each frame's arrangement under the system's coordination pattern, then clean first, then builder order. The table is the crystal-tables folder's, else the shipped COD table (docs/crystal_tables.md); a pattern without a row keeps the `CLEAN` order, and only without any table does the run use `CLEAN` (the report says so). `CLEAN` (R1): clean frames first, then builder order. |
| `SELECTION_SCOPE` | `ISOMERS_CONFORMERS` | `ONE`, `BEST_ISOMER`, `ALL_ISOMERS`, `ISOMERS_CONFORMERS`, `ALL` | Which ranked frames go on to the screen. |
| `SELECTION_TOP_K` | `10` | 1-200 | Isomers kept under `ISOMERS_CONFORMERS`, isomer-stratified. |
| `SELECTION_CONFORMERS_PER_ISOMER` | `1` | 1-50 | Conformers per isomer under `ISOMERS_CONFORMERS` and `BEST_ISOMER`. |
| `SELECTION_KEEP_HARD` | `no` | `yes`, `no` | Keep frames with a hard finding. With `no` they are dropped -- never all of them. |
| `SELECTION_MAX_FRAMES` | `200` | positive integer | Upper bound for `ALL` and `ALL_ISOMERS`. |
| `MANTA_OPT` | `xtb` | `none`, `xtb`, `xtb_held_shell` | `xtb_held_shell`: the metal and its donor atoms keep their positions, so every metal-donor distance stays as built. |
| `MANTA_SCREEN_ORDER` | `ENERGY`, or `WEDDELL` when `SELECTION=WEDDELL` | `ENERGY`, `WEDDELL` | `WEDDELL`: WEDDELL's isomer order stays; the energy orders only conformers inside an isomer and one multiplicity, and pairs the screen could not score are dropped.  Without it the energy orders everything the screen hands on.  An explicit value wins over the default. |
| `MANTA_SPIN_CARRY` | (no report) | 1-6 | Advisory, OCCUPIER does not read it: how many spin states of the winner's frame the report lists (GFN2 order, within `MANTA_SPIN_WINDOW`), in `GUPPY/spin_carry.json`. Nothing is handed on. |
| `MANTA_SPIN_WINDOW` | `25` | kcal/mol | Window for the advisory `MANTA_SPIN_CARRY` list. Separate from `MANTA_ENERGY_WINDOW`. |
  | `MANTA_BRANCHES` | `1` | 1-50 | Above 1, the best survivors each get a ready-to-run job folder `BRANCH_NN_isoX_cY[_HARD]/`. |
  | `GUPPY_METHOD` | -- | `MANTA_SCREEN`'s values, plus the ORCA keywords `XTB2`, `XTB1`, `XTB0`, `XTBFF`, `GXTB` | New spelling of `MANTA_SCREEN`. The ORCA keywords map to `gfn2`, `gfn1`, `gfn0`, `gfnff`, `gxtb`. When both are set, the new key wins and the validator warns. |
  | `GUPPY_OPT` | -- | `held_shell`, `free`, `none` | New spelling of `MANTA_OPT`: held_shell holds the coordination shell, free is a free xTB optimisation, none ranks on the screen alone. When both are set, the new key wins and the validator warns. |
  | `GUPPY_KEEP` | -- | `all`, or a positive integer | New spelling of `MANTA_SCREEN_KEEP`. When both are set, the new key wins and the validator warns. |

Charge and spin -- **GUPPY = geometry, OCCUPIER = spin**:

* GUPPY (the screen, the optimisation, the refinement) hands on coordinates
  and nothing else. No multiplicity list, order, pruning or broken-symmetry
  hint crosses into OCCUPIER, which keeps its own parity-based sequences and
  selection rules. The reason is measured: over 300 systems from the OCCUPIER
  archive, plain GFN2 put a too-low multiplicity first in 53 % of them, with a
  median spin-gap error of 34 kcal/mol.
* The charge goes unchanged to every branch (each branch's `CONTROL.txt` is the
  job's own, with the geometry taken from its `input.txt`).
* On the funnel, a multiplicity the CONTROL file names (`multiplicity_global_opt`,
  else `multiplicity_0`) overrides `MANTA_MULTIPLICITIES`.
* With several `MANTA_MULTIPLICITIES`, every frame is screened and optimised at
  each of them, but frames are ranked only within one multiplicity, never
  across. The job continues with the best frame at the `auto` multiplicity
  (parity: even electron count 1, odd 2; or `MANTA_RANK_MULTIPLICITY`) when it
  is listed, else at the lowest listed one. `GUPPY/best_coordniation_M<m>.xyz`
  holds the best frame of every multiplicity. `MANTA_SCREEN_KEEP`, the energy
  window, the deduplication, the refinement top-k and the branches take the
  multiplicities in turns (best of each, then second best of each, ...).
* `MANTA_SPIN_CARRY` is advisory: it writes a GFN2 spin-state order of the
  winner's frame to `GUPPY/spin_carry.json` for the report. OCCUPIER does not
  read it and nothing is handed on. With `MANTA_MULTIPLICITIES=auto` only one
  state is tried, so only one can be listed.

## Presets

A preset fills only the keys the file leaves unset. In a CONTROL file written
by `delfin --define`, several `MANTA_*` lines carry template values
(`MANTA_OPT=xtb`, `MANTA_SCREEN_KEEP=all`, `MANTA_REFINE=goat`,
`MANTA_REFINE_TOPK=0`, `MANTA_MULTIPLICITIES=auto`): those are set, and the
preset leaves them alone. Empty the lines you want the preset to decide.

`smiles_converter` is a required key for a SMILES run and is checked before the
preset is read, so write it out (`AUTO`) even with a preset.

### FAST

WEDDELL picks one frame from AUTO's pair; nothing is screened, optimised or
refined.

<!-- recipe: not-runnable — CONTROL.txt excerpt, not a whole file -->
```ini
smiles_converter=AUTO
PRESET=FAST
# fills:
# SELECTION=WEDDELL
# SELECTION_SCOPE=ONE
# MANTA_SCREEN=none
# MANTA_OPT=none
# MANTA_BRANCHES=1
```

### STANDARD

The agreed default funnel.

<!-- recipe: not-runnable — CONTROL.txt excerpt, not a whole file -->
```ini
smiles_converter=AUTO
PRESET=STANDARD
# fills:
# SELECTION=WEDDELL
# SELECTION_RANKING=CRYSTAL
# SELECTION_SCOPE=ISOMERS_CONFORMERS
# SELECTION_TOP_K=10
# SELECTION_CONFORMERS_PER_ISOMER=1
# MANTA_SCREEN=gfn2
# MANTA_SCREEN_ORDER=WEDDELL
# MANTA_SCREEN_KEEP=10
# MANTA_MULTIPLICITIES=auto
# MANTA_OPT=xtb_held_shell
# MANTA_ENERGY_WINDOW=15
# MANTA_SPIN_WINDOW=25
# global_optimizer=GOAT
# global_opt_method=XTB2
# MANTA_BRANCHES=1
```

### THOROUGH

STANDARD with rxembed for CN >= 7 and hapto, more isomers and conformers, and
two branches.

<!-- recipe: not-runnable — CONTROL.txt excerpt, not a whole file -->
```ini
smiles_converter=AUTO
PRESET=THOROUGH
# fills STANDARD, except:
# AUTO_THOROUGH=yes
# SELECTION_TOP_K=20
# SELECTION_CONFORMERS_PER_ISOMER=3
# MANTA_SCREEN_KEEP=20
# MANTA_ENERGY_WINDOW=20
# MANTA_SPIN_WINDOW=30
# MANTA_BRANCHES=2
```

## What a run writes

| Path | Content |
|------|---------|
| `SELECT/selection_report.json` | Every frame with its WEDDELL reading, isomer key, arrangement, crystal frequency and rank; every dropped frame with the reason; the ranking used (and why, when CRYSTAL fell back to CLEAN); under `crystal_ranking` the table that ran (origin, path, content checksum next to the shipped table's) and the system's pattern with its row support; the resolved versions (MANTA construction, WEDDELL configuration, AUTO rule table). |
| `SELECT/selected.xyz` | The frames handed to the screen, in order. |
| `GUPPY/` | The funnel, the same files as a MANTA run (`best_coordniation.xyz`, `guppy_run_summary.json`, ...). |
| `GUPPY/spin_carry.json` | With `MANTA_SPIN_CARRY`: an advisory GFN2 spin-state order of the winner's frame. OCCUPIER does not read it. |
| `GUPPY/best_coordniation_M<m>.xyz` | With several `MANTA_MULTIPLICITIES`: the best frame of each multiplicity (ranked within it). |
| `guppy_settings.json` | The plan: constructors, build log, notes, selection and funnel settings. |
| `BRANCH_NN_isoX_cY[_HARD]/` | With `MANTA_BRANCHES` > 1: `CONTROL.txt`, `input.txt` (coordinates), `branch.json`. Branch 01 is the geometry the job folder continues with; run `delfin` in another branch folder to follow it. |

## Plug-ins

Two parts of the selection are interfaces, so a later version can swap them
without touching the funnel (`delfin/workflows/selection.py`):

* the isomer identity -- `set_isomer_identity(fn, name)`; the default is
  WEDDELL's coordination-isomer fingerprint (donor multiset and trans pairs);
* the crystal-frequency table -- `register_crystal_table_loader(loader)`; a
  table has `name`, `version`, `frame_keys(frames, smiles, workers)`,
  `frequency(pattern, arrangement)`, `support(pattern)` and `provenance()`.
  The default loader is `delfin.crystaltables.ranking.selection_table()`: the
  crystal-tables folder's table, else the shipped COD table; the selection
  runs `CLEAN` only when no loader returns a table.
