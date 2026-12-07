# Gibbs profile from finished calculations

Build a Gibbs free-energy profile (minima and transition states) from a
folder of finished calculations, without typing one energy by hand:

```
delfin gibbs-profile propose <folder> -o route.yaml   # find, classify, propose
$EDITOR route.yaml                                    # a person checks it
delfin gibbs-profile draw route.yaml -o profile/      # dG, figure, tables
```

and the same in the dashboard tab **Gibbs Profile**.

The contract the modules share is `delfin/gibbs_profile/types.py`. Read its
module docstring first: the four rules there (nothing is guessed, a state
is a sum of fragments with a balanced composition, one level of theory,
minimum or saddle is read from the frequencies) are the acceptance rules of
every package.

## What already exists and MUST be reused

Do not write a second parser or a second plotting layout.

| Need | Use |
|---|---|
| Read G, E, imaginary-mode count, composition, charge of an ORCA / xtb / other output | `delfin.agent.energy_profile.read_output(text, path, energy)`, `composition`, `total_charge`, `formula`, `imaginary_modes`, `has_free_energy` |
| ORCA quantities (sanctioned reader) | `delfin.orca_read.read(work_dir, base_name, Quantity.X)` |
| Composition difference message | `delfin.agent.energy_profile.balance_difference` |
| The group's profile figure (bars, dashes, humps for uncomputed TS, branches) | `delfin.agent.energy_profile.Pathway`, `placed`, `figsize`, `draw` |
| Reaction network document (optional export target) | `delfin.dashboard.reaction_graph` (`create`, `add_state`, `add_transition`, `Record`) |
| Registering a dashboard tab | `delfin.dashboard.tab_registry.register_tab` + `_BUILTIN_DYNAMIC_TABS` |
| Dashboard tab conventions (layout, widgets, file pickers) | `delfin/dashboard/tab_reaction_graph.py` |

The individual imaginary frequencies (values, not only their count) are
not exposed by an existing helper: read them from the last
`VIBRATIONAL FREQUENCIES` block (`***imaginary mode***` lines) in
`discover.py`, and nowhere else.

## Module APIs

### `discover.py` (package T1)

```python
def discover(root, *, include=None, exclude=DEFAULT_EXCLUDE) -> list[SpeciesRecord]
def read_record(path, root) -> SpeciesRecord
def classify(imag_cm: Sequence[float]) -> tuple[Kind, tuple[str, ...]]
def imaginary_frequencies(text: str) -> tuple[float, ...]
```

* Walks `root`; one record per species folder. When a folder holds several
  outputs, the final one wins in this order: `final/final_*.out`,
  `final/*.out`, `*.out` -- and the choice is a warning when ambiguous.
* `DEFAULT_EXCLUDE` skips IRC, NEB, scan, single-point-only, scratch and
  SLURM log outputs (`delfin_*.out`, `slurm-*.out`) and names what it
  skipped in the record warnings of the folder (never silently).
* `classify`: 0 modes -> MINIMUM; only modes with |nu| < `SMALL_IMAG_CM`
  -> MINIMUM + warning; exactly one significant mode -> TS; 2+ significant
  -> UNKNOWN + warning; no frequency block -> UNKNOWN + warning.
* Not converged, not terminated normally, no Gibbs energy: the record is
  kept with `g_eh=None` and a warning. It is never dropped.
* `key` = folder path relative to root with a trailing `final` removed,
  `/`-separated (`indolizine/SM/indolizine`).

### `route.py` (package T2)

```python
def propose_route(records, *, title="") -> Route
def load_route(path) -> Route          # YAML, schema-checked
def dump_route(route, path) -> None    # YAML, commented, stable order
def validate_route(route, records) -> list[str]   # problems, [] when fine
```

`propose_route` heuristics, in order, each one stated in a YAML comment
of the proposal so the person sees why:

1. The **full composition** is the formula+charge most records share.
2. Records with that composition are single-fragment states.
3. Smaller records are combined into states whose fragment compositions
   add up to the full one (educts `SM/*`, products `PROD/*` by folder,
   otherwise the smallest exact combination). A combination that is not
   unique is proposed once and flagged `# CHECK`.
4. Order: folder-name hints (`SM`, `TS1`, `Int-1`, `TS-2`, `PROD`,
   numbers), minima and saddles alternating; several saddles with the same
   index become branches (one pathway each).
5. Reference: the educt state (`SM`/`educt`/first).
6. A missing saddle between two minima of a pathway is an uncomputed TS
   (state with no fragments, drawn as a hump), named in a comment.

`route.yaml` example (the indolizine case):

```yaml
schema: delfin-gibbs-profile/1
title: Indolizine + Rh carbene
root: ../calc/indolizine          # relative to this file
reference: SM
temperature_k: 298.15
standard_state: 1atm              # or 1M (+1.894 kcal/mol per molecule)
energy: gibbs
states:
  - {name: SM,  fragments: [SM/indolizine, SM/rhodium-carbene], kind: minimum}
  - {name: TS-1-like, fragments: [], kind: ts}          # not computed
  - {name: Int-1-like, fragments: [Int-1-like-face], kind: minimum}
  - {name: TS-2-like-E, fragments: [TS-2-like-face-to-E], kind: ts}
  - {name: Prod-EZ, fragments: [PROD/E_Z_diene, PROD/Rh2OAc4], kind: minimum}
pathways:
  - {label: like -> E, states: [SM, TS-1-like, Int-1-like, TS-2-like-E, Prod-EZ]}
```

### `energies.py` (package T2)

```python
def build_profile(route, records) -> Profile
```

* `G(state) = sum G(fragments)`; `dG = (G(state) - G(reference)) * HARTREE_TO_KCAL`.
* `standard_state: 1M` adds `n_fragments * standard_state_shift_kcal(T)`
  to every state (so only a change in molecule count moves the profile).
* Refusals (`GibbsProfileError`, message names state and file): unknown
  fragment key; composition or charge differs from the reference (use
  `balance_difference`); a state declared `ts` with no TS fragment or more
  than one; records at different temperatures; `energy: gibbs` with a
  fragment that has no Gibbs energy.
* Warnings (kept in the profile and printed under the figure): mixed
  methods, small imaginary modes, a minimum-declared state containing a TS
  record, ambiguous output choice from discovery.
* Missing (state named in `Profile.missing`): a computed state whose
  fragment record exists but has no energy -- only if `--allow-missing`;
  otherwise refused.

### `export.py` + CLI (package T3)

```python
def to_json(profile, path) -> Path
def to_csv(profile, path) -> Path       # the group's "Index;deltaG" format, one block per pathway
def to_figure(profile, path, *, fmt="png", title=None) -> Path   # via energy_profile.draw
def to_reaction_graph(profile, folder) -> Path   # optional, reaction_graph document
def write_all(profile, out_dir, formats=("json","csv","png","svg")) -> list[Path]
```

CLI: subcommand `gibbs-profile` of the `delfin` console script
(`delfin/cli.py`, dispatched like the existing `co2` subcommand):
`propose ROOT [-o route.yaml] [--title T]`,
`draw ROUTE [-o DIR] [--format png,svg,csv,json] [--standard-state 1atm|1M] [--allow-missing]`,
`check ROUTE` (validate only, exit 1 on problems). Every warning is
printed; exit code 2 on a refusal with the message.

### Dashboard tab (package T4)

`delfin/dashboard/tab_gibbs_profile.py`, registered in
`tab_registry._BUILTIN_DYNAMIC_TABS`. Flow: choose folder (default the
calculations directory from settings) -> **Find** (table: key, kind,
G/Eh, imaginary modes, formula, warnings; refusals in red) -> **Propose
route** (YAML in an editable text area) -> **Draw** (figure, dG table,
warnings, missing) -> **Export** (JSON/CSV/PNG/SVG next to the route
file). No calculation is started from this tab. Long reads run off the UI
thread like the other tabs do.

## Tests

* Name tests after the behaviour they protect
  (`tests/test_gibbs_profile_<module>_<behaviour>.py`).
* **No ORCA output may be committed** (LICENSE_GUARD.md, rule family 2).
  CI tests use either
  * hand-written ORCA-format fixtures whose FIRST line is exactly
    `# SYNTHETIC test fixture written for DELFIN -- not ORCA output`
    under `tests/fixtures/gibbs_profile/synthetic/`, invented but
    physically consistent, or
  * the existing real xtb fixtures `tests/fixtures/energy_profile/*.out.gz`
    (LGPL output: BH3 + NH3 -> H3N-BH3 with frequencies, a real
    bimolecular case).
* The real indolizine case (ORCA 6.1.1, 14 species, 4 branches, an Rh
  carbene minimum with one -22 cm^-1 mode) lives in the private fixture
  store under `tests/fixtures/gibbs_profile/indolizine/` with the expected
  numbers in `tests/fixtures/gibbs_profile/reference/indolizine_reference.json`.
  Tests reading it go through `delfin.fixtures_store.private_fixtures_path`,
  carry the `private_fixtures` marker and SKIP when the store is absent.
  Acceptance: every reference dG reproduced within 0.01 kcal/mol with
  `standard_state: 1atm`.
* Tests run on SLURM, never on a login node (`delfin-agent test-on-slurm`).
