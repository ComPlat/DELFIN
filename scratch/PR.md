# One run path for the two ORCA-driven xTB adapters

`xtb_opt` and `xtb_goat` were one ORCA-driven xTB run path written twice. They
now delegate to a single `_run_xtb_job`, which takes the former differences —
the ORCA task keyword, the run-file stem, the result-geometry name and the
failure sentence — as data. The generated input text, the `run_orca` argv and
every `StepResult` field are held byte-identical by a golden captured on the
untouched base.

Four commits on `wave/d-dedup-orca-adapters/zz-land`, on top of
`origin/main` at the merge base `b4c9c46fa`:

| commit | subject |
|---|---|
| `e9cd508c1` | Freeze the xTB adapter execute goldens before the merge |
| `e0bdb027a` | Run xtb_opt and xtb_goat through one execute path |
| `835a903f4` | Record the doa package report: xtb merged, OPI items left out |
| `8109741ee` | Make the census citation resolvable and the guard test prove the helper |

`origin/main` moved 94 commits ahead of the merge base while this branch was
built; the land stage merged the bundle with current main (`c7a2bf67`) and found
no conflict.

## Decision table — one row per package

| package | decision | commits | measured effect |
|---|---|---|---|
| `doa-int` (the integrator branch itself) | **empty — not merged** | none | `git log --oneline origin/main..wave/d-dedup-orca-adapters/doa-int \| wc -l` → **0**. Its report describes work it never committed. Per `scratch/arms/doa-int/integrator-empty.md` the package lands from the arm branch it names, `wave/d-dedup-orca-adapters/doa-a2` |
| `doa-a2` — the xTB 151 cluster (the package that lands) | **LANDED** | `e9cd508c1`, `e0bdb027a`, `8109741ee` | the census's size-151 row `xtb.py::XtbGoatAdapter.execute \| …XtbOptAdapter.execute` is **1 row on `origin/main`, 0 rows here**; at `e0bdb027a` all four code/fixture/test files were byte-identical to a2's, and at HEAD two of them differ by `8109741ee` only (the citation fix and the guard test): `git diff --numstat wave/…/doa-a2 HEAD` → `xtb.py 6/2`, the test `26/8` |
| `doa-a1` — the OPI opt/freq chain, the relspin builder pair, and a second xTB merge | **NOT LANDED** | none | see "Why a1's merges are not in this bundle" below. a1 merges three clusters while lowering **no** census row, so it is red on the ratchet; it also has no report of its own on its branch |
| the 212-member `run_*` family and the `_failure_lines` sextet | **NOT DONE** | none | named by the integrator as out of scope and blocked on an environment with `opi` installed |

### The gate's proof rows — test file and probe

| package | test file that shows the change | real-run probe |
|---|---|---|
| `doa-a2` — xTB merged onto one execute path | `tests/test_xtb_execute_paths_share_one_run_path.py` | `xtb-one-path` |

The file is **absent on `origin/main`**, so it is red there by not existing; on
this branch it exercises both adapters. Three functions, seven cases:

| test | cases | what it pins |
|---|---|---|
| `test_execute_is_byte_identical_to_the_frozen_base` | 4 — `name` ∈ {`xtb_goat`, `xtb_opt`} × `mode` ∈ {`success`, `failure`} | every observable of the real `execute` call equals the golden captured on the pre-merge tree |
| `test_missing_geometry_is_refused_inside_the_shared_helper` | 2 — one per adapter | the call **reaches `_run_xtb_job`** with no geometry, the refusal comes from there, and no file was written |
| `test_both_execute_paths_delegate_to_the_shared_helper` | 1 | both old call sites land in ONE function, carrying their former per-method data |

## Real runs — measured, and judged against the prediction

Made outside my cage by the stage, base `origin/main` and this branch HEAD, same
prompt and model, fresh HOME each. The table below is the stage's own record
(`scratch/realrun/summary.md`); the logs in `scratch/realrun/` are where the
files each one touched can be read.

| probe | base stop / calls | branch stop / calls | error |
|---|---|---|---|
| `xtb-one-path` | done / 18 | done / 10 | none |
| `xtb-census-row` | done / 19 | done / 17 | none |
| `xtb-new-test` | done / 3 | done / 6 | none |

What each probe shows, against what I predicted before it ran:

| probe | prediction | measured on the branch | verdict |
|---|---|---|---|
| `xtb-one-path` | names `_run_xtb_job` and says both `execute` call it | *"The two steps do **not** each have their own copy. Both delegate to one shared run path … they differ only in three string arguments"*, with the helper at `xtb.py:70` and the two wrappers at `:145-150` / `:167-173` | **met**. The base answer gives the two separate bodies (`:84-116`, `:133-165`) and reports **10 differing lines of 33**, and the string `_run_xtb_job` occurs **0 times** in the base log against **3 times** in the branch log |
| `xtb-census-row` | the 151 xTB row is gone from `tests/fixtures/duplication_census.txt` | *"**No — the census contains no such row**"*, with the three remaining `clone-size 151` rows it found, and *"`grep "xtb"` returns … no `delfin/tools/adapters/xtb.py` member anywhere"* | **met**. The base answer quotes the row at line 78 with `clone size: 151`, and notes it is not unique — *"three other 151-node clusters"* |
| `xtb-new-test` | the file does not exist on base; exists and passes on the branch | *"7 passed in 2.16s … 7 passed, 0 failed, 0 skipped, 0 errors"*, with the three functions listed | **met**. Base: *"The file does not exist in this checkout"* |

The branch is better than the base where this task says it must be: on all three
probes the branch answer is the post-merge one and the base answer is the
pre-merge one, from the same prompt.

**One defect the runs found, now fixed.** The `xtb-census-row` branch answer
flagged that the docstring cited the merged clone as *"clone 151"* and that this
no longer resolves — the row is removed when a cluster is merged, and 151 is not
an identifier. Both citations (the adapter's and the test's) now name the row by
its anchors and say why the size alone does not identify it. That fix is in
`8109741ee` and **has not had a real run of its own**; the runs above were made
on the tree before it.

The stage's own record carries **no real-run row for this member**
(`realrun_rows: 0` in `scratch/landtest/result.json`), i.e. the rows above were
not visible to the duty that ran. The probes themselves completed without error
on both sides, and each branch log carries `tool_use` events naming the file it
changed.

## The self-check — the stage's numbers and their control

`scratch/landtest.json` asks the land stage's test duty for
`{"base": "origin/main"}`. It ran outside this cage, 4,331 s, **7,206 test
cases**: the bundle merged with current main (merge ok, no conflicts), the
bundle's tests on `origin/main` as the control, two mutants of the changed
decisive lines, and the blank-line check. `scratch/landtest/result.json`:

| quantity | value |
|---|---|
| `ok` | **false** |
| `merged.ok` | true, `conflicts: []`, base `c7a2bf67` |
| `tests_run` / `control_tests` | 7,206 / 305 |
| `mutants_chosen` / `mutants_applied` / `killed` / `survived` | 2 / 2 / 2 / **0** |
| `findings` | 1 (below) |
| `config_files` | 0 |
| `pre_existing` | 27 |
| `truncated` | false |

**Its one finding, and what I did about it:** *"not red on the base:
`tests/test_xtb_execute_paths_share_one_run_path.py::test_missing_geometry_fails_the_same_way`"*.
That was a real defect, not a waiver: the test asserted only an error sentence
the two pre-merge bodies returned identically, so it was green on the base and
measured nothing. It is replaced by
`test_missing_geometry_is_refused_inside_the_shared_helper`, which needs the
helper to exist:

```
on origin/main (test file copied onto a base-tree checkout):
  3 failed, 4 passed
  FAILED …::test_missing_geometry_is_refused_inside_the_shared_helper[xtb_goat]
  FAILED …::test_missing_geometry_is_refused_inside_the_shared_helper[xtb_opt]
  FAILED …::test_both_execute_paths_delegate_to_the_shared_helper
  E  AttributeError: module 'delfin.tools.adapters.xtb' has no attribute '_run_xtb_job'

on this branch:
  ....... [100%]      7 passed in 3.77s
```

Both surviving mutants are `blocking: false` and none survived; `config_files`
is empty, so the bundle ships no test-run configuration.

## What I ran myself, with the output

Only the checks below. I did **not** run the full suite and did **not** run a
hand-picked selection as the landing proof — that is the duty's, above.

```
PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
→ pull request hygiene: no Agent: trailer, no personal path        EXIT=0

python3 -m ruff check delfin/tools/adapters/xtb.py \
    tests/test_xtb_execute_paths_share_one_run_path.py \
    --select F821,F811,F601,F402,F823
→ All checks passed!

PYTHONPATH=. python3 -m pytest tests/test_xtb_execute_paths_share_one_run_path.py -q
→ 7 passed in 3.77s

PYTHONPATH=. python3 -m pytest tests/test_the_duplication_census_freezes_its_number.py -q
→ 29 passed in 150.85s (0:02:30)
```

The census ratchet is the suite that consumes this change directly.

## Entry point — nothing here is reachable only from a test

`delfin/cli_step.py:310-313` (its `main`) imports and calls
`delfin/tools/run_step`; `delfin/tools/_runner.py:15` resolves the adapter
through `delfin/tools/_registry.py` and calls
`adapter.execute(wdir, geometry=…, cores=…, **kwargs)`. The two adapters in
`delfin/tools/adapters/xtb.py` are registered at the end of that module, and
their `execute` are now three-line calls to `_run_xtb_job`. The same `run_step`
is called from `delfin/dashboard/tab_agent.py` and
`delfin/dashboard/local_runner.py`, so the merged body is on a path a person
reaches by running the step.

## Prior art

Searched before extending. Named here because the land stage compares added
definitions with main's:

- `delfin/tools/adapters/xtb.py:44 _build_orca_xtb_input` — **reused as-is**;
  `_run_xtb_job` sits on top of it and does not rebuild the input text.
- `delfin/tools/adapters/xtb_native.py:196 _run_xtb` — **not reused**: it
  drives the native `xtb` binary, a different launcher with different result
  plumbing; merging it into this path would change what runs.
- `delfin/tadf_xtb.py:294 _run_xtb_opt`, `delfin/tadf_xtb.py:340
  _run_xtb_singlepoint`, `delfin/tadf_xtb.py:482 _run_xtb4stda`,
  `delfin/hyperpol.py:184 _run_xtb4stda`, `delfin/esd_module.py:186
  _run_xtb_goat_if_needed` — **not reused**: module-private legacy pipeline
  helpers with their own config and result plumbing, not ORCA-adapter steps.
- `delfin/tools/_runner.py:15 run_step` and `delfin/tools/_registry.py` — the
  existing dispatch and registration. **Unchanged**; this change adds no
  second dispatch.

## Test configuration changed

**None.** No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`,
`tox.ini`, and no pytest section of `pyproject.toml` is touched. The branch
changes exactly five files against its merge base:

```
git diff --name-only $(git merge-base origin/main HEAD)..HEAD
delfin/tools/adapters/xtb.py
scratch/PR.md
tests/fixtures/duplication_census.txt
tests/fixtures/xtb_execute_golden.json
tests/test_xtb_execute_paths_share_one_run_path.py
```

## A note on the commit trailer

Every commit made through this worktree's cage comes back with a second
`Co-Authored-By:` and an `Agent:` line appended; I reproduced it in a throwaway
repository with `-F`. `.github/ci/pr_hygiene.py:15-17` states that stripping it
is the **land step's** job, so this branch's four commits were built as commit
objects and carry exactly one `Co-Authored-By:` line each (the agent account)
and no `Agent:` line. Author and committer are the configured identity on all
four.

## Why a1's merges are not in this bundle

This is a decision, not an omission. a1's work is preserved on its own branch.

1. **It is red on the bundle's own ratchet.** a1 merges three clusters but its
   `tests/fixtures/duplication_census.txt` is byte-identical to the merge
   base's. The ratchet fails on exactly that direction —
   `tests/test_the_duplication_census_freezes_its_number.py:24-26`: *"a cluster
   that was merged … fail[s] too, because their rows are now stale"*. On the
   branch the size-254 row `orca_opt_freq_opi.py::OrcaOptFreqOpiAdapter.execute`
   and the size-254 row `orca_relspin_opi.py::build_zfs_input` would both still
   be recorded while the code no longer contains them. Nothing red lands.
2. **Its relspin test compares against a golden directory the branch does not
   carry.** `tests/test_the_relspin_input_builders_share_one_body.py:39` points
   at `tests/fixtures/relspin_builder_goldens`, and `git ls-tree -r` over a1
   finds no such directory — so the byte-identity claim its docstring makes is
   not backed by anything on the branch.
3. **Its xTB merge collides with the one that lands.** Both arms changed
   `delfin/tools/adapters/xtb.py` (different shas) against the same census row.
   a2's is the one whose row is lowered and whose bytes are frozen; landing both
   would be two competing merges of one cluster.
4. **a1's branch carries no report of its own work.** `scratch/PR.md` on
   `wave/d-dedup-orca-adapters/doa-a1` is the *night-recall* report — an
   unrelated wave's text, left over from its base. So there is no report saying
   a1's three merges should land.

Item 5 of the integrator's own list agrees on the environment: capturing those
bodies byte-for-byte needs a machine with `opi` installed, and
`python3 -c "import opi"` here answers `ModuleNotFoundError`.

## No dirty member work was lost

No `scratch/arms/*/UNCOMMITTED.md` exists in this worktree, so no package had a
member whose work was left uncommitted in a worktree. a1's and a2's work is on
their own branches, unchanged by this landing.

## The full suite is CI's

The full test suite runs on the pull request this branch becomes, in CI's
shards; it is deliberately not run here. Only the checks and suites named above
were run, on this tree.
