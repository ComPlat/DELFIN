# Split the shared viewer fullscreen out of molecule_viewer.py

The shared structure-viewer fullscreen — the sheet every overlay is laid out
by, the script that moves a viewer's members into it and back, and the three
accessors around them — was 785 cohesive lines inside
`delfin/dashboard/molecule_viewer.py`, a file that had passed 8,000. It is
`delfin/dashboard/structure_viewer_fullscreen.py` now, and `molecule_viewer.py`
is 7,289 lines. Every old import path still serves the same objects: the names
resolve from `molecule_viewer` through a PEP 562 module `__getattr__`, because
that module is also loaded by path with no package registered. The four
matplotlib-3Dmol dashboard tabs, `tests/editor_source.py` and the doc
reference are untouched and keep importing from the old path.

One package, one integrator branch, bundled onto the current base
`origin/main` = `c31fa035b`:

| Item | Value |
|---|---|
| Landing branch | `wave/d-split-molecule-viewer/zz-land` (this worktree's own, and the only one) |
| Integrator branch | `wave/d-split-molecule-viewer/smv-int`, 8 commits |
| Bundle commit | `d5f6e9631` — `git merge --no-ff`, no conflict |
| Commits ahead of `origin/main` | 9 (8 from the integrator + the bundle merge) |
| Files changed | 6 (`git diff --name-only origin/main..HEAD`) |
| Measured effect | `molecule_viewer.py` 8037 → 7289 lines, net −748 |

The integrator's branch was rebased onto `c7a2bf67e`; main has since moved to
`c31fa035b`. The merge was clean, and the one file both sides touch —
`tests/fixtures/module_size_budget.txt` — kept main's row and the branch's in
the same file: `module	40440	delfin/agent/api_client.py` (main's, unchanged)
and `module	7289	delfin/dashboard/molecule_viewer.py` (this branch's,
lowered from 8037). Nothing from the intervening main commits was reverted:
`tests/test_the_permission_and_secret_checks_fail_closed.py` and
`delfin/agent/security_events.py` are both present in the merged tree.

## Decision table

| Package | Decision | Commits | Test that shows the change | Probe | Measured effect |
|---|---|---|---|---|---|
| Split the fullscreen section (CSS constant, JS constant, three accessors) into its own module, with a PEP 562 re-export from the old path | **LANDED** | `d0dc7cbc6`, `4b28e1edc`, `b8557551b`, `3ff39d069`, `69ec84a74`, `26f0eb0c1`, `afeec2dce`, `8d72be484`; bundle `d5f6e9631` | `tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py` | `locate-the-sheet`, `old-path-serves-them`, `sheet-tests-pass` | `molecule_viewer.py` 7289 lines (−748); new module 804; identity of all five names `True` ×5 |
| Lower the module-size ratchet row for `molecule_viewer.py` 8037 → 7289 | **LANDED (required)** | `69ec84a74` | `tests/test_no_agent_module_grows_past_its_budget.py` | `sheet-tests-pass` | the ratchet fails a paid-down module until its row comes down; the row is down |
| Arm `smv-a2`, the second attempt at the same extraction | **NOT LANDED** | — | — | — | no code: the branch carries only its report, and that report says the extraction was never performed and that the arm should not land |
| Arm `smv-a1`, the first extraction | **NOT LANDED SEPARATELY** | — | — | — | superseded: its three changed files are blob-identical to the integrator's, so the integrator's rebased branch is what lands and a1 would add nothing |

The arm reports and their artifacts are under `scratch/arms/smv-int/`
(`PR.md`, `records/`, `realrun/`) and `scratch/arms/smv-a1/`,
`scratch/arms/smv-a2/`. `scratch/` is ignored, so those are working copies, not
part of the diff.

No package arrived held dirty: there is no `scratch/arms/*/UNCOMMITTED.md`
anywhere in the wave, and no `scratch/integrator-empty.md` — the integrator's
branch carries 8 commits of real work, so neither of the two fallback routes
applied.

## Predictions, written before the measurement

### The land stage's self-check

I predict the duty finds the bundle green and its added tests genuinely red on
the base:

- **Consuming tests**, bundle merged with current `origin/main`: green. The
  change moves text and re-exports names; the local static checks below show
  the objects a caller gets are the same objects as before.
- **The same selection on `origin/main`**: also green — this change has no
  expected effect on a tree where it is absent, so a difference here would be
  noise, not a result.
- **The 7 test functions this bundle adds, on `origin/main` with main's product
  code**: **red**, all 7, for the reason the file names. Six of them import
  `delfin.dashboard.structure_viewer_fullscreen`, which does not exist on the
  base; the seventh
  (`test_the_old_path_no_longer_carries_the_text_of_its_own`) asserts the old
  file no longer defines the sheet, which on the base it still does. This is
  the one measurement in this report I have not made myself — see "What I did
  not do".
- **Mutation of the decisive lines** (the `__getattr__` forwarder, the
  attribute-name set, the `kind_js` JSON shape): the tests that name each
  property should die. The one mutation I expect to survive is a **blank line
  at the top of `structure_viewer_fullscreen.py`**: nothing in this bundle
  pins a line number, and the ratchet test explicitly tolerates a leading blank
  line (`test_a_blank_line_at_the_top_is_not_growth`), so a surviving mutant
  there is not a defect.

### Real runs

Each probe runs on the base and on this branch HEAD, same prompt:

| Probe | Prediction on base | Prediction on branch |
|---|---|---|
| `locate-the-sheet` | the five names are defined inside `delfin/dashboard/molecule_viewer.py`; no `structure_viewer_fullscreen.py` exists; the tabs import the three accessors from `molecule_viewer` | the five are defined in `delfin/dashboard/structure_viewer_fullscreen.py`; the tabs still import the three accessors from `molecule_viewer` — the definition moved, the import path did not |
| `old-path-serves-them` | all five resolve from `delfin.dashboard.molecule_viewer` (they are defined there); identity holds trivially; 8037 lines | all five still resolve from `delfin.dashboard.molecule_viewer` and are the same objects as the new module's, now through the forwarder; 7289 lines |
| `sheet-tests-pass` | the new test file does not exist, so the run reports it as not found; the other three files pass | all four run and pass, 7 of them in the new file |

## What I measured, with the command and its output

Everything below is static or read-only and was run on the merged tree at
`d5f6e9631`. **I ran no test suite** — that is the land stage's, by design.

```
$ git merge --no-ff wave/d-split-molecule-viewer/smv-int
Merge made by the 'ort' strategy.
 delfin/dashboard/molecule_viewer.py                | 822 +--------------------
 delfin/dashboard/structure_viewer_fullscreen.py    | 804 ++++++++++++++++++++
 scratch/PR.md                                      | 542 +++++++++-----
 scratch/realrun.json                               |  22 +
 tests/fixtures/module_size_budget.txt              |   2 +-
 ...heet_is_one_module_the_old_path_still_serves.py | 203 +++++
 6 files changed, 1408 insertions(+), 987 deletions(-)
 create mode 100644 delfin/dashboard/structure_viewer_fullscreen.py
 create mode 100644 scratch/realrun.json
 create mode 100644 tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py

$ git diff --name-only origin/main..HEAD
delfin/dashboard/molecule_viewer.py
delfin/dashboard/structure_viewer_fullscreen.py
scratch/PR.md
scratch/realrun.json
tests/fixtures/module_size_budget.txt
tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py

$ wc -l delfin/dashboard/molecule_viewer.py delfin/dashboard/structure_viewer_fullscreen.py
  7289 delfin/dashboard/molecule_viewer.py
   804 delfin/dashboard/structure_viewer_fullscreen.py

$ python3 -c "import delfin.dashboard.molecule_viewer as m; import delfin.dashboard.structure_viewer_fullscreen as s; ..."
same object for each name: [True, True, True, True, True]
css chars: 23531
mv lines: 7289
```

The caller chain, which is what makes this reachable rather than a module
nobody imports. Twelve call sites of the three accessors outside the defining
module, three in each of the four tabs:

```
$ grep -rn -E 'structure_viewer_fullscreen_(css|bootstrap_js|kind_js)\(' delfin/ | grep -v structure_viewer_fullscreen.py
      3 delfin/dashboard/tab_calculations_browser.py
      3 delfin/dashboard/tab_orca_builder.py
      3 delfin/dashboard/tab_remote_archive.py
      3 delfin/dashboard/tab_submit.py
```

They reach the moved code through the old path, unchanged — each tab has
`from .molecule_viewer import (... structure_viewer_fullscreen_css, ...)`
(`tab_orca_builder.py:44`, `tab_remote_archive.py:66`,
`tab_calculations_browser.py:78`, `tab_submit.py:54`) and the forwarder answers
from the new module. The four tab files are byte-identical to `origin/main`:

```
$ git diff --stat origin/main..HEAD -- delfin/dashboard/tab_calculations_browser.py \
    delfin/dashboard/tab_orca_builder.py delfin/dashboard/tab_remote_archive.py delfin/dashboard/tab_submit.py
(no output)
```

The only direct importer of the new module inside `delfin/` is the forwarder
itself (`molecule_viewer.py:6078`), inside the `__getattr__` — so the module is
not dead code: the tabs call its functions 12 times per page build, and the
import happens on the first lookup.

The new module imports nothing but `json` (AST walk over its top level), so
there is no import cycle back into `molecule_viewer`.

Commit-message hygiene, the repository's own gate:

```
$ PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
pull request hygiene: no Agent: trailer, no personal path
```

Each of the 9 commits carries exactly one attribution trailer, for the
repository's agent account; author and committer of every one is the configured
identity.

## What I did not do, and why

- **Did not run any test.** The full suite and the duty's selection are the
  land stage's and CI's: `pytest -q -m "not slow" --timeout=300
  --timeout-method=signal` runs on the pull request this branch becomes. This
  sandbox cannot build the cage the duty needs, so a hand-picked selection run
  here would be the weaker measurement, not an additional one.
- **Did not take arm `smv-a1`.** Its three changed files are blob-identical to
  the integrator's (`git rev-parse` on each `wave/.../smv-a1:<path>` vs
  `wave/.../smv-int:<path>` → same object id for all three), so landing it
  would be landing the same diff twice. Its report stays where it is.
- **Did not take arm `smv-a2`.** Its own report says the extraction was never
  performed and that the arm should not land; its branch carries only
  `scratch/PR.md`.
- **Did not apply any patch.** No report in this wave asks for one.
- **Did not push, and did not open a pull request.** Not asked.

## Prior art

- `delfin/dashboard/agent_terminal.py:172` — the same PEP 562 idiom for the
  same reason: keep a dotted name resolvable that a launcher hands over as
  text, without the eager import. **Not extended**: that one builds a class on
  first use, this one forwards five names to a sibling module; the two have no
  shared state, and folding them together would need a helper that four modules
  do not currently use.
- `delfin/agent/skill_proposals.py:29` and `delfin/agent/skill_usage.py:74` —
  the other two module-level `__getattr__`s on main. Both resolve a *path* per
  call; neither re-exports a name, so neither is the mechanism this needs.
- No shared lazy-re-export helper exists on main (`git grep -n -i 'PEP 562'
  origin/main -- delfin` finds those three sites and no helper), so the
  forwarder is written where it is used rather than a fourth abstraction
  invented for one caller.
- `tests/fixtures/module_size_budget.txt` and
  `tests/test_no_agent_module_grows_past_its_budget.py` — the existing ratchet,
  **extended by lowering one row**, not by a second size check.

## Test configuration changes

**None.** No `conftest.py` at any depth, no `pytest.ini`, no `setup.cfg`, no
`tox.ini`, and no pytest section of `pyproject.toml` is touched by this branch:

```
$ git diff --name-only c7a2bf67e..wave/d-split-molecule-viewer/smv-int | grep -iE 'conftest|pytest.ini|setup.cfg|tox.ini|pyproject'
(no output)
```

## Wave artefacts in the diff

`scratch/PR.md` (this file) and `scratch/realrun.json` are the stage's own
inputs and asks, not product code; main has previously dropped such JSONs from
the tree (`2eebf5118`) and can do so again once the wave closes. The product
change is the other four files.
