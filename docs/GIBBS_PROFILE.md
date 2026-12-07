# Gibbs profile from finished calculations

Build a Gibbs free-energy profile (minima and transition states) from a
folder of finished calculations, without typing one energy by hand:

```
delfin gibbs-profile propose <folder> -o route.yaml   # find, classify, propose
delfin gibbs-profile draw route.yaml -o profile/      # dG, figure, tables
```

and interactively in the dashboard tab **Gibbs Profile**: find the
structures, drag the states into order, click the states of each pathway
one after another, look at every structure in 3D, export.

The contract the modules share is `delfin/gibbs_profile/types.py`. Read its
module docstring first: the rules there (nothing is guessed, a state is a
sum of fragments with a balanced composition, one level of theory, minimum
or saddle is read from the frequencies) are the acceptance rules of every
package. Do not change `types.py`; a contract problem is reported in
`scratch/PR.md` with the concrete case.

## Scope of version 1

In: ORCA and xtb outputs that are finished; one output = one species;
composite energies (high-level single point + thermal correction);
1 M standard state and solvent concentrations; energetic span and
selectivities; static figure (group layout) and an interactive dashboard
view with drag-to-order, click-to-build pathways and a 3D viewer that
animates a transition state's imaginary mode; JSON, CSV, PNG, SVG and an SI
table; an agent tool so the DELFIN chat agent can build a profile.

Out (later): starting calculations, assigning TS by IRC, re-evaluating
thermochemistry at another temperature, Gaussian/Turbomole.

## What already exists and MUST be reused

Do not write a second parser, a second figure layout or a second viewer.

| Need | Use |
|---|---|
| G, E, imaginary-mode count, composition, charge of an ORCA / xtb output | `delfin.agent.energy_profile.read_output(text, path, energy)`, `composition`, `total_charge`, `formula`, `imaginary_modes`, `has_free_energy` |
| ORCA quantities incl. final geometry (sanctioned reader) | `delfin.orca_read.read(work_dir, base_name, Quantity.X)` |
| Composite G = E(sp) + (G-E)(freq) | `delfin.agent.energy_profile.composite_output` |
| Composition difference message | `delfin.agent.energy_profile.balance_difference` |
| Same structure? | `delfin.dashboard.reaction_graph.fingerprint` |
| The group's profile figure (bars, dashes, humps, branches by shared names) | `delfin.agent.energy_profile.Pathway`, `placed`, `figsize`, `draw` |
| Highest point of a route | `delfin.dashboard.reaction_profile.summit` |
| Reaction network document (optional export) | `delfin.dashboard.reaction_graph` |
| Playing precomputed frames in a viewer without moving the camera | `delfin.dashboard.molecule_viewer.ts_goat_viewer_frames_js` (as the calculations browser plays TS modes) |
| Locating output sections (NORMAL MODES, ...) | `delfin.tools.orca_out_index.orca_out_index`, `orca_out_section` |
| 3D viewer (rotate/zoom, vendored 3Dmol, hardened) | `delfin.dashboard.molecule_viewer` (`py3dmol`, `vendored_3dmol_js`, `build_viewer_config`, `get_viewer_profile`) |
| Browser -> Python messages | the hidden-`Text` sync pattern of `molecule_viewer.py` (`pushCommandToPython`: JS sets the value of an `ipywidgets.Text` with a css class and dispatches `input`/`change`; Python `observe`s it; a serial number makes repeated commands distinct) |
| Foreign scripts | none: everything the view runs is inline or vendored; `pinned_cdn.py` and the page-CSP test refuse anything else |
| Tab registration, tab conventions | `delfin.dashboard.tab_registry.register_tab` + `_BUILTIN_DYNAMIC_TABS`; `delfin/dashboard/tab_reaction_graph.py` |

## The pipeline

```
discover.py   folder(s)            -> [SpeciesRecord]
route.py      [SpeciesRecord]      -> Route   (proposed; edited in YAML or the tab)
energies.py   Route + records      -> Profile (dG per state, warnings, missing)
analysis.py   Profile              -> Profile with spans and selectivities
export.py     Profile              -> JSON / CSV / PNG / SVG / SI table
cli.py        delfin gibbs-profile propose | draw | check
agent_tool.py the chat agent's gibbs_profile tool (schema + handler)
dashboard     tab_gibbs_profile.py (workflow) + gibbs_profile_view.py (interactive view)
```

### `discover.py`

```python
def discover(root, *, include=None, exclude=DEFAULT_EXCLUDE) -> list[SpeciesRecord]
def read_record(path, root) -> SpeciesRecord
def classify(imag_cm: Sequence[float]) -> tuple[Kind, tuple[str, ...]]
def imaginary_frequencies(text: str) -> tuple[float, ...]
```

* **One output = one record.** Every ORCA/xtb output under `root` that
  finished becomes a record. `calc` is read from the input line: `opt`,
  `optts` (with `Freq` they are state candidates), `sp` (kept for
  composite energies), `freq`, `other`.
* `DEFAULT_EXCLUDE` skips IRC, NEB, scans, scratch folders and SLURM/DELFIN
  logs (`delfin_*.out`, `slurm-*.out`); `discover` returns them nowhere but
  logs each skipped path with its reason (`discover.skipped` list on the
  module-level result, or a second return via `discover_with_report`).
* `key`: path relative to root without extension, with a `final/`
  directory level and a `final_`/`Opt_`/`OptTS_` file prefix removed,
  `/`-separated (`indolizine/SM/indolizine`); unique within one discovery
  (a clash gets `#2`).
* `method`, `basis`, `solvation`, `temperature_k`, `multiplicity`,
  `charge`, `converged`, `xyz` (final geometry), `sha256` of the file.
* `imag_mode`: the Cartesian displacement of the largest imaginary mode
  from the last `NORMAL MODES` block (ORCA prints mass-weighted-normalised
  Cartesian displacements in column blocks of 6; pick the column of the
  imaginary frequency), flat, atom order of `xyz`; empty without one.
* `classify`: 0 modes -> MINIMUM; only modes with |nu| < `SMALL_IMAG_CM`
  -> MINIMUM + warning; exactly one significant mode -> TS; 2+ significant
  -> UNKNOWN + warning; no frequency block -> UNKNOWN + warning.
* An output that did not terminate normally, did not converge or has no
  Gibbs energy is kept with `g_eh=None` and a warning, never dropped.
* **Duplicates**: two records with the same fingerprint (same structure,
  e.g. a job output and its copy in `final/`) -> the later one gets
  `duplicate_of` and a warning. Nothing is merged or deleted.
* Outputs are tens of MB: read only the regions needed (as `orca_read`
  does), never the whole file twice.

### `route.py`

```python
def propose_route(records, *, title="") -> Route
def load_route(path) -> Route          # YAML, schema-checked
def dump_route(route, path) -> None    # YAML, commented, stable order
def validate_route(route, records) -> list[str]   # problems, [] when fine
```

`propose_route` heuristics, each stated in a YAML comment of the proposal:

1. Candidates are `opt`/`optts` records with frequencies, not duplicates.
2. The **full composition** is the formula+charge most candidates share;
   those are single-fragment states.
3. Smaller candidates are combined into states whose compositions add up
   to the full one (folder hints `SM`/`educt` and `PROD`/`product` first,
   otherwise the smallest exact combination). A non-unique combination is
   proposed once and flagged `# CHECK`.
4. **State order = column order** (the order of `Route.states`): folder
   hints (`SM`, `TS1`, `Int-1`, `TS-2`, `PROD`, numbers), minima and
   saddles alternating.
5. Pathways: several saddles with the same index become branches, one
   pathway each; a missing saddle between two minima of a pathway is an
   uncomputed TS (state without fragments, drawn as a hump).
6. Reference: the educt state. Single points are paired with frequency
   records of the same structure (fingerprint) into `single_points` when
   both exist; `energy: composite` is proposed only if every fragment has
   one.

`route.yaml` (the indolizine case, abbreviated):

```yaml
schema: delfin-gibbs-profile/1
title: Indolizine + Rh carbene
root: ../calc/indolizine          # relative to this file
reference: SM
temperature_k: 298.15
standard_state: 1M                # 1atm = raw program values
energy: gibbs                     # gibbs | electronic | composite
units: kcal/mol                   # or kJ/mol
close_cycle: false
single_points: {}                 # freq key -> sp key (composite)
concentrations: {}                # fragment key -> mol/L when not 1 M
states:                           # this order is the column order
  - {name: SM,  fragments: [indolizine/SM/indolizine, indolizine/SM/rhodium-carbene/rhodium-carbene], kind: minimum}
  - {name: TS-1-like, fragments: [], kind: ts}          # not computed
  - {name: Int-1-like, fragments: [indolizine/Int-1-like-face/Int-1-like-face], kind: minimum}
  - {name: TS-2-like-E, fragments: [indolizine/TS-2-like-face-to-E/TS-2-like-face-to-E], kind: ts}
  - {name: Prod-EZ, fragments: [indolizine/PROD/E_Z_diene/E_Z_diene, indolizine/PROD/Rh2OAc4/Rh2OAc4], kind: minimum}
pathways:
  - {label: like -> E, states: [SM, TS-1-like, Int-1-like, TS-2-like-E, Prod-EZ]}
```

### `energies.py`

```python
def build_profile(route, records, *, allow_missing=False) -> Profile
```

* `G(state) = sum G(fragments)` (composite: per fragment
  `E(sp) + (G - E)(freq)` via `composite_output`).
* `dG = (G(state) - G(reference)) * HARTREE_TO_KCAL`, then:
  `1M` adds `n_fragments * standard_state_shift_kcal(T)` and
  `concentration_shift_kcal(T, c)` per fragment listed in
  `concentrations` (so only a change in molecule count or concentration
  moves the profile). `units: kJ/mol` multiplies by `KCAL_TO_KJ` at the
  very end; every stored number says its unit through `route.units`.
* `close_cycle`: the reference state is appended to each pathway once
  more, shifted by the pathway's reaction free energy (last minus first).
* **Refusals** (`GibbsProfileError`, message names state and file):
  unknown fragment key; composition or charge differs from the reference
  (`balance_difference`); a `ts` state without exactly one TS fragment;
  records at different temperatures; `gibbs` with a fragment lacking G;
  `composite` with a fragment lacking its single point; concentrations
  under `1atm`; a state used in a pathway but not defined.
* **Warnings** (kept in `Profile.warnings`, shown under every figure):
  mixed method/basis/solvation; small imaginary modes; a minimum state
  containing a TS record; spin multiplicities of fragments that cannot
  add up to the state's; duplicates; anything discovery warned about.
* `missing`: with `allow_missing`, a state whose energy cannot be read is
  named here and left out; otherwise refused.
* `delfin_version` is filled from the installed package.

### `analysis.py`

```python
def energetic_span(profile, pathway) -> Span
def selectivities(profile) -> list[Selectivity]
def analyse(profile) -> Profile      # returns the profile with spans and selectivities
```

* Energetic span (Kozuch & Shaik): TDTS, TDI, `delta_e`; with
  `close_cycle` the cycle formula with `dg_r`; otherwise the largest rise
  from an intermediate to a later TS.
* Selectivity: where pathways leave one shared state through different
  TS, `ddg` vs the lowest TS and Boltzmann shares at `temperature_k`
  (e.g. `E:Z = 97:3`).
* Uncomputed TS never enter either number; a span that would need one is
  reported with a warning instead of a value.

### `export.py`

```python
def to_json(profile, path) -> Path
def to_csv(profile, path) -> Path       # the group's "Index;deltaG" format, one block per pathway
def to_figure(profile, path, *, fmt="png", title=None) -> Path   # energy_profile.draw
def to_si_table(profile, path, *, fmt="csv"|"docx") -> Path      # per species: key, calc, method, E, G, imag, formula, charge, mult
def to_reaction_graph(profile, folder) -> Path
def write_all(profile, out_dir, formats=("json","csv","png","svg","si.csv")) -> list[Path]
```

JSON carries every record's `sha256` and `delfin_version`: the figure can
always be traced to the exact outputs. The figure prints the warnings and
missing states under the axes, the unit and standard state in the y label.

### CLI (`cli.py`)

Subcommand `gibbs-profile` of the `delfin` console script, dispatched from
`delfin/cli.py` like the existing `co2` subcommand:

```
delfin gibbs-profile propose ROOT [-o route.yaml] [--title T]
delfin gibbs-profile draw ROUTE [-o DIR] [--format png,svg,csv,json,si.csv,si.docx]
                     [--standard-state 1atm|1M] [--units kcal/mol|kJ/mol] [--allow-missing]
delfin gibbs-profile check ROUTE        # validate only; exit 1 on problems
```

Every warning is printed; exit 2 with the message on a refusal.

### Interactive view (`delfin/dashboard/gibbs_profile_view.py`)

```python
class ProfileView:
    def __init__(self, *, on_order=None, on_pathways=None, on_select=None): ...
    widget: ipywidgets.Widget
    def show(self, profile: Profile) -> None
```

* The profile drawn in the browser as SVG in the group's layout (bars,
  dashes in pathway colours, humps for uncomputed TS, values), with
  **zoom and pan** (wheel, drag on empty space, buttons +/−/reset).
* **Order**: a state's bar can be dragged left/right; dropping it sets a
  new column order -> `on_order(list_of_state_names)`.
* **Pathways**: "New pathway" mode -> clicking states one after another
  builds the pathway (shown live), "Done" -> `on_pathways(list[Pathway])`;
  a pathway can be deleted or renamed; "insert uncomputed TS" between two
  clicked minima adds a hump.
* **Animate**: for a state with an imaginary mode the viewer has
  Play/Pause and an amplitude slider; frames are the geometry displaced
  along `imag_mode` (a sine over ~20 frames, amplitude scaled so the
  largest atom moves about 0.3 Angstrom by default), played with
  `ts_goat_viewer_frames_js`; the imaginary frequency is printed.
* **Select**: a click on a bar (outside pathway mode) shows that state in
  ONE 3D viewer to the right of the profile (rotate/zoom, the
  `molecule_viewer` viewer), with its name, kind, dG, G, imaginary
  frequencies and warnings; a state of several fragments shows them side by
  side in that viewer -> `on_select(state_name)`.
* Browser -> Python through the hidden-`Text` sync pattern; Python is the
  owner of the route: the browser only reports gestures.
* No foreign script, no network access, works in Voila.

### Agent tool (`delfin/gibbs_profile/agent_tool.py`)

```python
TOOL_SCHEMA: dict      # name "gibbs_profile", JSON schema of the arguments
def run_tool(args: dict, *, workspace: Path) -> dict   # JSON-able result
```

Actions: `propose` (root -> route.yaml written in the workspace, returns
the route summary and every warning), `draw` (route.yaml -> exports in the
workspace, returns dG per state, spans, selectivities, warnings, missing
and the written paths), `check`. Paths resolve inside the workspace or
under the configured calculations directory, nowhere else; reading outputs
elsewhere needs the same permission `make_plot` asks for. The result is
text a model can quote: numbers with units and the standard state.

Registration in `delfin/agent/api_client.py` (schema list + dispatch) is
done by the orchestrator after the wave, because that file is protected
from swarm members; the module must therefore be complete and tested on
its own (`run_tool` driven directly with real-shaped arguments).

### Dashboard tab (`delfin/dashboard/tab_gibbs_profile.py`)

Registered in `tab_registry._BUILTIN_DYNAMIC_TABS`. Workflow:

1. **Folder** (default: the calculations directory from settings) ->
   **Find**: table of records (key, calc, kind, G, imaginary modes,
   formula, method, warnings; refusals red, duplicates marked).
2. **Propose** -> route from `propose_route`; **Combine**: select records
   in the table and combine them into one state (`SM = A + B`); rename
   states; choose the reference; set standard state, units, T display,
   composite/single points, concentrations, close cycle.
3. The `ProfileView` with the current route: drag to order, click to build
   pathways, click to inspect in 3D. Every change re-runs
   `build_profile` + `analyse` (cached records, no re-read of outputs).
4. Warnings, missing states, energetic span and selectivities under the
   view.
5. **Save route** (`route.yaml`) / **Load route**; **Export**
   (`write_all`) next to the route file. An "Advanced: YAML" box shows the
   route as text for direct editing.

No calculation is ever started from this tab; long reads run off the UI
thread like the other tabs do.

## Tests

* Name tests after the behaviour they protect
  (`tests/test_gibbs_profile_<module>_<behaviour>.py`); drive the product
  entry points (`cli.main([...])`, the tab's callbacks) where one exists.
* **No ORCA output may be committed** (LICENSE_GUARD.md, rule family 2).
  CI tests use
  * hand-written ORCA-format fixtures whose FIRST line is exactly
    `# SYNTHETIC test fixture written for DELFIN -- not ORCA output`
    under `tests/fixtures/gibbs_profile/synthetic/`, or
  * the real xtb fixtures `tests/fixtures/energy_profile/*.out.gz` (LGPL
    output: BH3 + NH3 -> H3N-BH3 with frequencies, a bimolecular case), or
  * contract objects built in the test.
* The real indolizine case (ORCA 6.1.1, wB97X-D4/def2-TZVP CPCM(DCM),
  14 species, 4 branches, an Rh carbene minimum with one -22 cm^-1 mode)
  is in the private fixture store under
  `tests/fixtures/gibbs_profile/indolizine/`, the expected numbers in
  `tests/fixtures/gibbs_profile/reference/indolizine_reference.json`.
  Tests reading it go through `delfin.fixtures_store.private_fixtures_path`,
  carry the `private_fixtures` marker and SKIP when the store is absent.
  **Acceptance**: every reference dG reproduced within 0.01 kcal/mol with
  `standard_state: 1atm`; with `1M` the bimolecular states (SM, products,
  EC states) move by exactly one `standard_state_shift_kcal(298.15)`
  relative to the unimolecular ones.
* Tests run on SLURM, never on a login node (`delfin-agent test-on-slurm`).
