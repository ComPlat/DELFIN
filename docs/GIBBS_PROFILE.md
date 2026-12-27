# Gibbs profile from finished calculations

Build a Gibbs free-energy profile (minima and transition states) from a
folder of finished calculations, without typing one energy by hand. This
package is the calculation core: it finds the species, proposes a route,
prices every state as dG and reports the energetic span and selectivities.
The interactive view (`delfin/dashboard/gibbs_profile_view.py`) shows a
profile; files, a command line, an agent tool and a dashboard tab are not
part of this package (see "Later").

The contract the modules share is `delfin/gibbs_profile/types.py`. Read its
module docstring first: the rules there (nothing is guessed, a state is a
sum of fragments with a balanced composition, one level of theory, minimum
or saddle is read from the frequencies) are the acceptance rules of every
module.

## Scope of version 1

In: ORCA and xtb outputs that are finished; one output = one species;
composite energies (high-level single point + thermal correction);
1 M standard state and solvent concentrations; energetic span and
selectivities; static figure (group layout) and an interactive dashboard
view with drag-to-order, click-to-build pathways and a 3D viewer that
animates a transition state's imaginary mode.

Out (later): export (JSON, CSV, PNG, SVG, SI table), the `delfin
gibbs-profile` command, the chat-agent tool and the dashboard tab. These
belong on the shared results core (#1117, w240), not in a second
evaluation layer here; this package moves onto that core as a domain
package once it is on main. Also later: starting calculations, assigning
TS by IRC, re-evaluating thermochemistry at another temperature,
Gaussian/Turbomole.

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
| Playing precomputed frames in a viewer without moving the camera | `delfin.dashboard.molecule_viewer.ts_goat_viewer_frames_js` (as the calculations browser plays TS modes) |
| Locating output sections (NORMAL MODES, ...) | `delfin.tools.orca_out_index.orca_out_index`, `orca_out_section` |
| 3D viewer (rotate/zoom, vendored 3Dmol, hardened) | `delfin.dashboard.molecule_viewer` (`py3dmol`, `vendored_3dmol_js`, `build_viewer_config`, `get_viewer_profile`) |
| Browser -> Python messages | the hidden-`Text` sync pattern of `molecule_viewer.py` (`pushCommandToPython`: JS sets the value of an `ipywidgets.Text` with a css class and dispatches `input`/`change`; Python `observe`s it; a serial number makes repeated commands distinct) |
| Foreign scripts | none: everything the view runs is inline or vendored; `pinned_cdn.py` and the page-CSP test refuse anything else |

## The pipeline

```
discover.py   folder(s)            -> [SpeciesRecord]
route.py      [SpeciesRecord]      -> Route   (proposed; edited in YAML)
energies.py   Route + records      -> Profile (dG per state, warnings, missing)
analysis.py   Profile              -> Profile with spans and selectivities
dashboard     gibbs_profile_view.py (interactive view of a Profile)
dashboard     tab_gibbs_profile.py  (the 'Gibbs Profile' tab around it)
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
   A step layout (`S1/`, `S2/`, ... each with educt, TS and product) is
   one chain, pathway `mechanism`, in step order: an educt that is the
   same structure as the previous step's product (discover's
   `duplicate_of`) is that state, drawn once. An educt equal to an
   earlier step's educt starts a branch named after its step. An educt
   whose composition differs from the chain state before it is kept and
   flagged `# CHECK` (add the fragments that balance it, or start a
   separate route); a step without TS output is flagged `# CHECK` too.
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
* `close_cycle`: each pathway is one turnover of a catalytic cycle and
  ends on its catalyst + product state, at the reaction free energy
  `dg_r` (that state minus the first state, i.e. catalyst + product minus
  catalyst + substrate). The cycle is closed by the energetic span, through
  `dg_r`; it is not drawn as a return to the reference. A pathway that
  starts on the reference and repeats it at the end *after a minimum* loses
  that repeat: one name is one point, so it could only be drawn at 0, a
  step uphill by `|dg_r|` that no reaction makes (decided 27.12.2026).
  Figure, table, JSON and the dashboard tab all end on catalyst + product.
  A reference right *after a saddle* stays: that step makes the reference
  itself, so it is the catalyst + product state at `dg_r = 0` (a degenerate
  or thermoneutral cycle). A closed pathway that ends on a saddle is warned
  about: `dg_r` then falls back to its last minimum.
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
  `close_cycle` the cycle formula with `dg_r` (`T - I + dg_r` when the TS
  comes before the intermediate), `dg_r` read over one turnover and never
  to a repeated reference; otherwise the largest rise from an
  intermediate to a later TS.
* Selectivity: where pathways leave one shared state through different
  TS, `ddg` vs the lowest TS and Boltzmann shares at `temperature_k`
  (e.g. `E:Z = 97:3`).
* Uncomputed TS never enter either number; a span that would need one is
  reported with a warning instead of a value.

### Interactive view (`delfin/dashboard/gibbs_profile_view.py`)

```python
class ProfileView:
    def __init__(self, *, on_order=None, on_pathways=None, on_select=None): ...
    widget: ipywidgets.Widget
    def show(self, profile: Profile) -> None
    def edited_route(self) -> Route  # order, pathways, inserted TSs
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

### Dashboard tab (`delfin/dashboard/tab_gibbs_profile.py`)

The "Gibbs Profile" tab, registered through `tab_registry`. One flow:

1. **Folder** of finished calculations, then Enter or **Open**. Without a
   `route.yaml` there, `cli.propose` writes one first (an existing file is
   never replaced); then `cli.load_profile` draws the profile.
2. **Profile**: the figure of `export.figure` (below; at most 760 px wide
   on the page) with one transparent box per bar (`export.figure_spots`):
   hovering names the state and its value, a click shows that state in
   the 3D viewer and frames its bar. The state table of
   `export.table` (ΔG or ΔE in the route's unit, "no number" for a state
   without energy), the summary line (T, standard state, entropy model)
   and every warning. Below it a structure chooser with a 3D viewer; it
   starts on the first TS with an imaginary mode, ▶ plays that mode.
3. **Export**: ticked formats (`json, csv, xlsx, latex, png, svg`) into
   `<route folder>/gibbs_profile/`. Refused while the edit section holds
   changes the route file does not: the export reads the file.

**Edit route** (folded away): route file, units, leave out states
without an energy, reference state, column order (up/down), pathways as
text (`label: A, TS1, B`), **Check** (`cli.check`), **Save and redraw**
(`dump_route`), **Propose again** (replaces `route.yaml` only with the
tick "my edits are lost", for that one press), export folder.

The click reaches Python through a hidden `Text` (`PICK_CSS`) that one
delegated document listener (`PICK_JS`) fills. Actions run in the
kernel's message handler, not in a thread: output a
thread writes (the viewer's `Output`, `run_js`) never reaches a Voila
page, and that left the 3D viewer empty. Every path passes the session
form's working boundary (`agent_sessions.working_boundary`) before it is
read or written.

### Figure (`export.figure`)

`figure(profile)` draws with `energy_profile` as `make_plot` does
(`rc_context(RC)`, `figsize`, `draw`): round ticks, value labels placed
without overlap, ΔG/ΔE with the unit on the axis. `figure_pathways`
turns the route into its pathways: a TS without a number is a hump, a
minimum without one is left out. `to_png` (300 dpi) and `to_svg` write
it; both are export formats.

## Tests

* Name tests after the behaviour they protect
  (`tests/test_gibbs_profile_<module>_<behaviour>.py`); drive the public
  functions of each module.
* **No ORCA output may be committed** (LICENSE_GUARD.md, rule family 2).
  CI tests use
  * hand-written ORCA-format fixtures whose FIRST line is exactly
    `# SYNTHETIC test fixture written for DELFIN -- not ORCA output`
    under `tests/fixtures/gibbs_profile/synthetic/`, or
  * the real xtb fixtures `tests/fixtures/energy_profile/*.out.gz` (LGPL
    output: BH3 + NH3 -> H3N-BH3 with frequencies, a bimolecular case), or
  * contract objects built in the test.
* Every test runs on every machine: no cluster paths, no test that skips
  depending on the machine. The indolizine acceptance case (14 species,
  4 branches, an Rh carbene minimum with one small imaginary mode) is to be
  rebuilt as a small anonymised synthetic fixture under
  `tests/fixtures/gibbs_profile/synthetic/`. **Acceptance**: every
  reference dG reproduced within 0.01 kcal/mol with `standard_state: 1atm`;
  with `1M` the bimolecular states move by exactly one
  `standard_state_shift_kcal(298.15)` relative to the unimolecular ones.
* The suite runs on SLURM (`delfin-agent test-on-slurm`); on a login node only a
  few named test files (see the manual, "What runs on a login node").
