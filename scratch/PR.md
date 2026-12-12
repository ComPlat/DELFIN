# Move the bench subcommand bodies out of the agent CLI into their own module

**This should land.** One integrator branch (`wave/n-split-cli/scl-int`, three
commits) merged here with `--no-ff`, taking arm `scl-a2`'s extraction unchanged:
the `bench` subcommand family moves out of `delfin/agent/cli.py` into
`delfin/agent/cli_bench.py`, 9176 → 8466 lines in the old module, every old
import path still binding the same objects, and a monkeypatch on the old path
still reaching the moved code.

No second branch was created. This worktree's own branch
(`wave/n-split-cli/zz-land`) holds the bundle; the integrator branch was merged
into it, not rebuilt on a copy.

## Proof table — one row per landing package

| package | test that shows the change | real-run probe |
|---|---|---|
| `scl` (the extraction of the bench family) | `tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py` | `bench-old-patch-path` |

Two further probes (`bench-split-lines`, `bench-verb-module`) cover the same
package from the outside: the file split is measurable from `wc -l`, and the
verb still runs through `cli.main`.

The test file is **red on the base because it is not there yet and the module
it imports does not exist**; it is green here. The integrator measured the red
side in a `git archive origin/main` copy (`scratch/arms/scl-int/logs/`).

### Tests that also pass on the base, and why

Two of the ten added test functions pass on `origin/main` too. Both are
declared controls whose whole job is to pass on both sides, so their green is
not credited to the change; a test that only ever passes proves nothing.

- `tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py::test_control_the_old_public_entry_still_routes_to_the_real_body` -- a declared control: `bench list` through `cli.main` touches no moved body, so it has to pass before and after; it exists so the file's other three tests cannot pass for a trivial reason.
- `tests/test_the_bench_section_is_one_component_and_is_not_copied.py::test_the_component_fingerprint_sees_a_seeded_copy` -- a declared control: it seeds a rename-only copy into a temporary tree and asserts the fingerprint notices it, which is a property of the walk itself and holds on any tree, the base included.

The other eight are red on the base and are the ones that carry the claim.
The integrator's base-copy run reports the two files together as 6 failed, 2
passed, 2 errors. Which case is which is in `scratch/arms/scl-int/logs/`:

| outcome | what it is |
|---|---|
| 2 errors | `...::test_the_section_moved_whole` and `...::test_the_section_is_one_connected_component` -- both take the `bench_tree` fixture, which reads `cli_bench.py`'s source, so on the base they error rather than fail (`guard-test-base.log`: `3 failed, 1 passed, 2 errors` for that file) |
| 2 passed | the two declared controls named above |
| 6 failed | `...::test_no_bench_handler_was_left_behind`, `...::test_a_severed_dispatch_edge_splits_the_group` and `...::test_the_repositorys_own_clone_detector_finds_no_copy_between_the_two` in the guard file, plus the three non-control tests in the patch-path file |

An error is red in the gate's sense (the JUnit case counts a `failure` and an
`error` child alike). What the log shows about *why* each is red matters more
than the count, so, from `guard-test-base.log` and `bench-consumers-base.log`:

- **two** are red for the claim they state:
  `...::test_no_bench_handler_was_left_behind` asserts
  `AssertionError: cli.py still defines [...]` -- the section is still in
  `cli.py`, which is exactly the defect the test names; and
  `...::test_a_patch_on_the_old_cli_path_bites_inside_the_moved_bodies`
  fails `test_the_moved_bench_bodies_keep_the_old_patch_path.py:42:AssertionError`
  on `cli.cmd_bench.__module__`, the module assertion it leads with.
- **six** are red only because `cli_bench.py` is absent there: a
  `FileNotFoundError` or `ModuleNotFoundError` reading it, which is the
  "the file is not there yet" reason and not an independent measurement.
- **two** pass, and they are the declared controls above.

The gate will re-run all ten on the real base and say which is which; where
its result disagrees with this table, its result is the one to believe.

## Decision table

| what | decision | commit | reason (one line) |
|---|---|---|---|
| `scl-int`: bench family → `cli_bench.py`, re-exports, budget rows, two test files | **take** (merge --no-ff) | `39f50568a` (merge of `52fb1b64e`, `900f53c73`, `1028509c2`) | The one work item of the wave: one connected AST component moved whole, behaviour unchanged, both patch paths still bite. |
| arm `scl-a1`'s wider extraction (parser block + two function splits) | **not taken** | — | It changes parsed behaviour: `args.func` becomes its own bound wrapper, and its own test hard-codes text of the module it tests. The integrator rejected it on measurement. |
| arm `scl-a1`'s lowered budget rows (8050 / 1787) | **not taken** | — | They belong to a1's composition; taking the numbers without the code would be a false ceiling. |
| any `scratch/*.patch` | **none exists** | — | No report asked for a patch, so nothing needed applying. |
| `scratch/arms/*/UNCOMMITTED.md` | **none exists** | — | Checked: `find scratch -name UNCOMMITTED.md` returns nothing. Both arms' work is committed on their branches; nothing was left behind. |
| `scratch/integrator-empty.md` | **does not exist** | — | The integrator branch is 3 commits ahead of `origin/main`, not empty. So the package landed from the integrator branch, not from an arm. |

## What I predicted, and what I measured

Prediction, written before the measurements below: the merge would be clean
(the branch is one section plus one test file, and nothing else in the wave
touches `delfin/agent/cli.py`), the re-export list would be complete (every
name moved is imported back), and the seam would prefer `delfin.agent.cli`.

| what | predicted | measured |
|---|---|---|
| the merge conflicts | none | **none** — `git merge --no-ff` reported "Merge made by the 'ort' strategy", working tree clean afterwards |
| every moved name re-exported | complete | **complete**: 10 names imported from `cli_bench`, 10 defined there; 0 missing, 0 leftovers in `cli.py` |
| any moved body left behind in `cli.py` | none | **none**: an AST check of `cli.py`'s top-level defs finds 0 of the 9 moved names |
| the seam prefers a patch on the old path | yes | **yes**: patched → the `cli.py` object wins; unpatched → `cli_bench`'s own object (identity) |
| `cmd_bench.__module__` after the move | `delfin.agent.cli_bench` | **`delfin.agent.cli_bench`**, and `cli.cmd_bench is cli_bench.cmd_bench` is `True` |
| file sizes | 8466 / 789 | **8466 / 789** |
| budget fixture rows needed | only `cmd_bench`, at 391 | **exactly**: `cmd_bench` is the one moved function over `FUNCTION_LIMIT` 300, and its row sits at 391 in its new home; no module row is needed (789 < `MODULE_LIMIT` 1500) |

The last row is the one worth stating: the fixture edit is not cosmetic. The
only moved function above the function limit is `cmd_bench`, and if its row
had been left pointing at `delfin/agent/cli.py::cmd_bench` the ratchet would
have reported a removed function and an unlisted one.

## Suites I ran, and what I did NOT run

**The full suite is CI's.** It runs on the pull request this branch becomes. I
did not run it here, and this report claims no suite number of its own for it.

What I did run on the finished tree, and its actual output:

| what | command | result |
|---|---|---|
| ruff, CI's gated selection, on the four changed Python files | `python3 -m ruff check delfin/agent/cli.py delfin/agent/cli_bench.py tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py tests/test_the_bench_section_is_one_component_and_is_not_copied.py --select F821,F811,F601,F402,F823` | **All checks passed** (exit 0) |
| both modules parse | `python3 -c "import ast; ast.parse(open(f).read())"` for each | both parse |
| the merged module actually imports and the seam behaves | a `python3 -c` that imports `delfin.agent.cli` and `cli_bench`, compares identities and patches the old path | `cli.cmd_bench is cli_bench.cmd_bench` True; seam picks the `cli.py` fake when patched, `cli_bench`'s own object when not |

The consuming tests, the new test functions on the base, the mutants and the
line-number drift check are the **land stage's** own caged measurements; I
requested them (`scratch/landtest.json`) rather than hand-picking a selection,
because a hand-picked selection is how two landers missed failures CI then
showed. How they came out is recorded in `scratch/landtest/result.json` when
the stage resumes me here.

The numbers below are the integrator's, not mine: I did not re-run them and I
credit nothing to them that I measured myself. They are quoted so the person
reading this can find them, and their logs are in
`scratch/arms/scl-int/logs/`.

| who ran it | what | their number |
|---|---|---|
| the integrator, on a `git archive origin/main` copy | the two new test files | 6 failed, 2 passed, 2 errors |
| the integrator, on the integrator branch | the two new test files | 6 passed / 4 passed |
| the integrator, clean tree | the consuming suites | 73 passed in 83.27s |

## Test configuration changes

**None.** No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`,
`tox.ini`, and not the pytest section of `pyproject.toml` is touched by this
bundle. `git diff --name-only origin/main...HEAD` over product and test paths
lists only:

```
delfin/agent/cli.py
delfin/agent/cli_bench.py
tests/fixtures/module_size_budget.txt
tests/test_the_bench_section_is_one_component_and_is_not_copied.py
tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py
```

(`scratch/PR.md` is this text, and `scratch/` is gitignored apart from the
files that were already tracked.)

## Prior art

Searched `delfin/` with `git grep` before accepting any new definition.

| existing definition | reused, or why not |
|---|---|
| `delfin/agent/cli_swarm.py` — a subcommand family in its own module next to `cli.py` | **reused as the shape**. The bench family follows the same layout; its argparse block and dispatch stay in `build_parser`. |
| `delfin/agent/doctor.py:1351 _CHECK_ATTRS` + the `for group, attr in _CHECK_ATTRS` loop at `:1584` | **the idiom `_bench_symbol` follows**: resolve a name late through the module object rather than binding it at import, so a replacement set elsewhere is honoured. Not copied — the loop rebuilds a table, the seam resolves one name. |
| `delfin/agent/dup_census.py::census` | **reused as the oracle** for "no second copy" in the guard test, on a temporary tree, rather than writing a clone detector. |
| `delfin/agent/import_map.py` + `tests/test_the_import_time_cycle_set_only_shrinks.py` | **reused as the oracle** for "adds no cycle"; not re-implemented. |
| `tests/test_no_agent_module_grows_past_its_budget.py::measure/parse/compare` | **reused as-is**; only the fixture rows change, the test does not. |

`_bench_symbol` (`delfin/agent/cli_bench.py:36`) is the one new production
function. It is not a second copy of an existing helper: a `git grep` for
existing symbol-preference/resolution helpers (`def .*(prefer|resolve_symbol|
lookup_symbol|_symbol)`) finds none that does this, and the `sys.modules.get`
late-lookup form appears nowhere else in `delfin/agent/` except here. It exists
because a plain re-export would silently unbind an old-path monkeypatch, which
`dev_map_docs.py` rule 1 names as the failure every move in this repository
carries.

## Real-run probes and their predictions

Written to `scratch/realrun.json`: three probes, all `workspace: "repo"` so
both sides read the same paths with the same prompt, each run on the base and
on this branch's HEAD.

Prediction, before any run:

1. **`bench-split-lines`** — *base*: `delfin/agent/cli.py` is **9176** lines,
   `delfin/agent/cli_bench.py` does not exist (`ls` says "No such file"), and
   `def cmd_bench` is in `cli.py`. *branch*: `cli.py` is **8466**,
   `cli_bench.py` exists at **789**, and `def cmd_bench` is in `cli_bench.py`.
2. **`bench-verb-module`** — *base*: `bench list` exits 0 and prints the task
   list, and `cli.cmd_bench.__module__` is `delfin.agent.cli`. *branch*: same
   exit 0 and same list, but `cli.cmd_bench.__module__` is
   `delfin.agent.cli_bench`, and `from delfin.agent.cli import cmd_bench` still
   imports, naming `delfin.agent.cli_bench`.
3. **`bench-old-patch-path`** — *base*: there is no `_bench_symbol` on
   `delfin.agent.cli` (`has seam: False`) and no `cli_bench` module, so the
   probe has to say where the bench bodies live instead. *branch*:
   `has seam: True`, `cli_bench present: True`, a patch set on
   `delfin.agent.cli._cmd_bench_nightly` is what the resolver returns
   (`seam picks the cli.py fake: True`), and an attribute set on
   `delfin.agent.cli` wins over one set on `cli_bench`.

Each probe asks a question whose answer differs between the two trees, and
each touches a file this branch changed (`delfin/agent/cli.py`,
`delfin/agent/cli_bench.py`, the budget fixture). A probe that answered the
same on both sides would be a defective probe, and I would say so rather than
report it as evidence.

## What this branch does not contain, and why

- **Not a1's work** — rejected by the integrator on measurement (parsed
  behaviour changes), not on taste.
- **Not the argparse block or a `build_parser` split** — that is a second
  section with its own interface question; the package asked for one.
- **No ceiling raised**: `build_parser` stays at 2198, `cmd_bench` keeps 391.
- **No push, no pull request, no second worktree.**
- **No DELFIN run of my own** — the cage holds no provider key. The probes
  above are requested instead.
- Every commit on this branch — the integrator's three and my two — carries a
  doubled `Co-Authored-By:` line and an `Agent:` line, because the commit path
  appends them on top of what an author writes (`api_client.py:11358-11360`,
  and the `--trailer` rewrite at `:11395`); it matches every `git … commit`
  spelling, so there is no command form that avoids it. The landing rule
  governs the message a squash merge **publishes**, and that is measurable,
  so I measured it instead of arguing about it:

  ```
  $ python3 -c "from delfin.agent.swarm import land; ... land.squash_message(...)"
  REFUSAL: ''
  coauthor lines: 1
  Agent: lines: 0
  ```

  One line, every contributing model in its parentheses, no `Agent:` line, and
  an empty refusal: `squash_message` drops every trailer a commit carries and
  writes its own. (The one line itself is not quoted here, because it names
  the models and the rule keeps model names out of everything but that line.)
  Left alone rather than bypassed — `commit-tree` would avoid the rewrite, and
  going round a guard is not a fix.
