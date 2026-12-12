# One table and JSON-path toolkit for the dashboard's calculation tabs

**This should land.** One shared module, `delfin/dashboard/calc_table.py`, now
holds each of fifteen duplicated mechanisms of the calculation tabs once; every
old closure name survives as a thin call, so the three tabs keep their public
shape. The duplication census falls from **126 clusters / 274 copies to 110 /
242** (family members 114 → 113), measured by me on the finished tree and on
`origin/main` with the repository's own `delfin-dev dup`. The two dashboard size
rows the change pays down are lowered to what the tree now measures, and no row
is raised.

The package's own evidence: a new test file drives the real pages
(`create_tab`, a preset dropdown, a Run click) and requires both tabs to route a
column read through the shared function; the integrator's two real-run probes
separate the trees (below). I did **not** run the test suite — that is the land
stage's duty and CI's, and this report says so.

Base: `origin/main` = `c31fa035b`.

| commit | what it holds |
|---|---|
| `d971292b8` | `calc_table.py` (936 lines), the three tabs rewired, the size rows lowered (4 rows, none raised) |
| `6a876eb54` | the lowered census fixture and the proof test (628 lines) |
| `9a88a2b6c` | the integrator's report, re-measured against this base |
| `19292a390` | that report re-measured again after the base moved |
| `a42fb1f3b` | what the two real-run probes showed |
| `c860b8b9e` | why the commit trailers come from the commit mechanism |

Bundle diff: 8 files, +2079 / −1282.

---

## Decision table — one row per package

| package | decision | test | real run |
|---|---|---|---|
| `ddt-int` — table/JSON toolkit, three tabs rewired | **land** | `tests/test_the_table_toolkit_is_one_mechanism.py` | `three-tabs-one-toolkit` |
| `ddt-int` — preset default type stays per-tab | **land** (pinned, not unified) | `tests/test_the_table_toolkit_is_one_mechanism.py` | `preset-default-type` |

The one branch that is **not** landed is below, with its reason; it carries no
test and no probe because none of its work is in this branch.

| branch | decision | reason |
|---|---|---|
| `ddt-a2` | **skip** | it wrote a second, parallel module and rewired nothing; its own report says "Do NOT land this branch as it stands" |

### Why `ddt-a2` does not land

Its own report opens *"Status: PARTIAL — checkpoint … **Do NOT land this branch
as it stands**"*. I checked that against the branch: `git diff --stat` of
`ddt-a2` against its base names two files — a 738-line `calc_table.py` and
`scratch/PR.md`. The three tabs still hold their copies, so its own census test
is red in the direction a2 calls honest (the new module plus the untouched tab
copies form a *new* cluster). It adds no test file and lowers no fixture.
Keeping it alongside `ddt-int` would store one mechanism twice, which is the
defect this wave removes.

### A package that is not in the branch

`ddt-a1` was the arm `ddt-int` integrated. Its content is what landed:
`git diff --stat` between the two branches at the arm's base shows `ddt-int`
carries a1's module, a1's three rewired tabs and a1's test file, plus the size
rows and the report. Neither arm's worktree was left uncommitted — no
`scratch/arms/<id>/UNCOMMITTED.md` exists for this wave, and both branches'
worktrees are clean (`git worktree list` shows each on its own branch at its own
HEAD) — so nothing is omitted here. `ddt-a2` is the one branch that is
deliberately left out, and its commits stay on its branch, unaltered.

---

## What I predicted, and what I measured

Written before the measurements below:

| # | prediction | measured |
|---|---|---|
| 1 | the census falls by ~16 clusters and 32 copies, one family member | **exactly**: base `126 clusters, 274 copies / families 5, 114` → bundle `110 clusters, 242 copies / families 5, 113` |
| 2 | the two dashboard size rows that the change pays down must be lowered, no row raised | **confirmed**: 4 rows lowered (two functions, two modules), 0 raised, 0 stale, 0 new |
| 3 | the recorded census fixture still matches the finished tree even though main gained a whole subtree since it was written | **confirmed on both sides**: 0 differences on the bundle (110/110) and 0 on `origin/main` (126/126) |
| 4 | the bundle merges onto current main without a conflict, and main's newest work survives | **confirmed**, but only after a first attempt got it wrong — see below |

### The mistake I made and corrected

My first rebuild of the bundle parented main's *newest* commit (`c31fa035b`)
with a tree taken from the *older* checkout (`c7a2bf67e`), because `origin/main`
advanced while I was reading the reports. That bundle silently reverted main's
newest work — seven files, including a security fix — and `git diff --name-only
origin/main..HEAD` showed it: it named seven files this package never touches.

I rebuilt all six commits with `git merge-tree --write-base`/`--merge-base`
three-way merges against current `origin/main`, one commit at a time, writing
only objects. The check that it is right is the file list: the bundle now
changes **exactly** the eight files the integrator's own branch changed —
`comm` on the two sorted lists is empty. That is the check to repeat if this
branch is ever re-based by hand.

---

## Measured on the finished tree

### Duplication census — the repository's own tool, not a test

```
$ PYTHONPATH=. python3 -m delfin.dev_cli dup        # bundle, HEAD c860b8b9e
files    1056
units    21089
clones   110 clusters, 242 copies
families 5, 113 members
forks    66 in 14 files

$ PYTHONPATH=. python3 -m delfin.dev_cli dup        # origin/main c31fa035b (git archive)
files    1055
units    21057
clones   126 clusters, 274 copies
families 5, 114 members
forks    66 in 14 files
```

`files`/`units` go *up* by one file and 32 units because `calc_table.py` is new;
the clusters and copies go down. The fixture's diff is 18 deletions and one
addition, and that addition is not a new duplicate — it replaces the two
`quote_state_scanner` members the tabs carried with the single
`calc_table.split_json_path` they now call.

### The census fixture still matches the tree it ships with

Driven through `delfin.agent.dup_census` (`census`, `load`, `compare`):

```
bundle:      compare(census(tree), load(fixture)).describe() -> ''   (110 == 110)
origin/main: compare(census(tree), load(fixture)).describe() -> ''   (126 == 126)
```

The second line matters: the integrator lowered this fixture on a base that
predates the `gibbs_profile` package, and the fixture is *not* regenerated by
the test. It still matches, so the base's own ratchet stays green.

### Size ratchet

Driven through the ratchet's own `measure`/`compare`:

```
[bundle]      delfin/dashboard: 0 findings (66 rows over limit)
              delfin/agent:     0 findings (63 rows over limit)
[origin/main] delfin/dashboard: 0 findings   delfin/agent: 0 findings
```

The four changed rows, each lowered:

| row | before | after |
|---|---|---|
| `function tab_calculations_browser.py::create_tab` | 16 541 | 16 006 |
| `function tab_remote_archive.py::create_tab` | 5 203 | 4 858 |
| `module tab_calculations_browser.py` | 16 741 | 16 206 |
| `module tab_remote_archive.py` | 5 315 | 4 971 |

`calc_table.py` is 936 lines, under the 1500-line module limit, so it needs no
row.

### The entry points, checked one by one

| definition added | reached by | how |
|---|---|---|
| `calc_table.*` (all of it) | `delfin/dashboard/tab_calculations_browser.py:44`, `tab_remote_archive.py:51`, `tab_orca_builder.py:42` — `from . import calc_table`, used 26 / 17 / 3 times inside their `create_tab` | the dashboard builds these three tabs; `create_tab` is the panel constructor |
| `receive_upload_chunk` | a widget `observe` callback and the upload button's click handler, `tab_calculations_browser.py:2958` and `:2974` | user action, not an import |
| `element_assignment_for_rotation` | `_calc_element_assignment_for_rotation` and `_orca_element_assignment_for_rotation`, called by the alignment code in both tabs | not dead |

None of this is an import-only capability: each is called from a function the
dashboard's panel construction runs.

### Prior art

Searched with `git grep` before accepting the merge; the integrator's own table
is in the commit message and in `calc_table.py`'s docstring. The near-misses,
and why they are not reused:

| existing definition | reused? | why |
|---|---|---|
| `delfin/analysis/results_overview.py::_json_path_get` | no | answers a *single* value with its own `[*]` / `?(@.k=="v")` dialect; the table reader answers a *list* and falls back to a recursive key search |
| `delfin/agent/benchmark.py::numbers_in` | no | resolves every reading to `float`; the table must hand back the token as printed |
| `delfin/dashboard/helpers.py::_format_csv_number` | no | re-formats a float for the NEB CSV; the table re-spells what the file printed |
| `delfin/atom_mapping.py::kabsch_rt`, `apply_rt` | no | that is the SVD superposition; the merged function is the permutation assignment that feeds it |
| `delfin/dashboard/widget_lifecycle.py::replace_children` | **yes**, unchanged | already closes the rows a table rebuild drops; both tabs still call it |

I found no second table/JSON reader under another name (`git grep
extract_values` outside the changed files is empty), so this is one mechanism
in one place rather than a second copy.

---

## The real runs (asked for; the stage makes them outside my cage)

Three probes are in `scratch/realrun.json`, each run on the base and on this
branch's HEAD, same prompt and model, fresh HOME and workspace, so each pair is
a before/after. Their predictions are below, written **before** the runs. A
prediction that misses is a finding about the merge, not a detail to explain
away.

**`three-tabs-one-toolkit`** — *"…for the column reader, does each tab implement
it itself or call one shared function…; the atom assignment used by the RMSD
alignment: is it one mechanism shared by the browser and the ORCA builder, or
two? … what happens inside it when SciPy is missing…"*

Prediction. On the **base**: the browser and the remote archive each define their
own `_extract_values` closure and neither imports the other; the two alignment
closures (`_calc_element_assignment_for_rotation`,
`_orca_element_assignment_for_rotation`) are two separate bodies — the browser's
raises on a missing SciPy, the ORCA builder's returns `None` — and no module
holding shared dashboard table code exists. On the **branch**: both tabs answer
through `calc_table.extract_column_values`; the two alignment closures survive as
one-line calls into `calc_table.element_assignment_for_rotation`, which takes
`on_missing_scipy='raise'` from the browser and `'return_none'` from the ORCA
builder; and the module is named `delfin/dashboard/calc_table.py`. A branch run
that reports two readers, or a base run that reports a shared one, refutes the
bundle.

**`preset-default-type`** — *"…what type does a preset column with no type get on
each tab, are the two the same, and which function are they passed to?"*

Prediction. On the **base**: `text` on the local browser and `regex` on the remote
archive, passed to two different local normalisers. On the **branch**: still
`text` and `regex` — the behaviour is deliberately unchanged — but both now go to
the one `calc_table.normalize_column_defs` with the tab's own default as an
argument. A branch run that reports one default for both tabs would contradict
the two tests that pin the difference and would be a regression, not a success.

**`upload-chunk-one-body`** — *"…whether those two paths share one reassembly
implementation or each carry their own. … what stays in the tab at each call site
that is not in the shared body."*

Prediction. On the **base**: two full reassembly bodies in the browser, one
behind the voila bridge sequence and one behind the button. On the **branch**:
both paths call `calc_table.receive_upload_chunk`, and what stays in the tab is
the sequence bookkeeping (the bridge path guards on `last_seq`, the button path
bumps it) plus the acknowledgement write — which is what differed. A branch run
that finds two bodies, or a base run that finds one, refutes the merge.

The integrator's identical pair of probes already ran on its branch and met its
prediction: the base answered *"there is no shared function … both tabs define
their own `_extract_values` closure"* and named no shared module, while the branch
answered *"both delegate to one function"* and quoted the one-line bodies calling
`calc_table.extract_column_values`; and the base found two different preset
normalisers where the branch found one. Both branch logs name `calc_table.py`,
which only this branch has. That is the integrator's measurement, not mine — the
probes above are the ones this stage runs on my branch.

---

## Test configuration

**No test configuration changed.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini`, and no pytest section of
`pyproject.toml` is in the diff. The bundle changes two fixture files, both
ratchet records (`duplication_census.txt`, `module_size_budget.txt`), and adds
one test file.

## What I did NOT run, and why

- **No test suite at all.** Not the consuming selection, not `tests/`, not the
  full suite. My cage cannot build the namespace the duty needs, and a
  hand-picked selection is what has missed CI failures twice. The land stage
  runs the consuming tests on the bundle merged with current main and on main,
  every test function the bundle adds on the base, the mutation set and the
  line-number drift check; the full suite is CI's, on the PR this becomes.
- **No mutation run of my own**, for the same reason.
- **`delfin-dev precheck` was not run** — it exceeds the foreground ceiling and
  the land duty covers what it would.

## Every measurement I ran, with numbers

| measurement | command | base | bundle |
|---|---|---|---|
| duplication census | `python3 -m delfin.dev_cli dup` | 126 clusters / 274 copies, families 5/114 | **110 / 242**, families 5/113 |
| census fixture matches tree | `dup_census.compare(census, load)` | `''` (126/126) | `''` (110/110) |
| size ratchet | the ratchet's `measure`/`compare` | 0 findings | **0 findings** |
| size rows changed | `git diff` of the fixture | — | 4 lowered, 0 raised |
| bundle's file set | `git diff --name-only origin/main..HEAD` vs the integrator's | — | identical (8 files) |
| merge onto current main | `git merge-tree --write-tree` per commit | — | clean, 6/6 |
| commit trailers | `git log --format=%B origin/main..HEAD` | — | 6 × one `Co-Authored-By`, 0 × `Agent:` |

I measured the entry points by `git grep` for the call sites, not by calling
them; the call sites are cited above with file:line.
