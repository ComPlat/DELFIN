# One run path for the two ORCA-driven xTB adapters

`xtb_opt` and `xtb_goat` were one ORCA-driven xTB run path written twice
(duplication census clone, size 151). They now delegate to a single
`_run_xtb_job`, which takes the former differences — the ORCA task keyword,
the run-file stem, the result-geometry name and the failure sentence — as
data. The generated input text, the `run_orca` argv and every `StepResult`
field are held byte-identical by a golden captured on the untouched base.

Two commits on `wave/d-dedup-orca-adapters/zz-land`, on top of
`origin/main` (`b4c9c46fa`):

| commit | subject |
|---|---|
| `e9cd508c1` | Freeze the xTB adapter execute goldens before the merge |
| `e0bdb027a` | Run xtb_opt and xtb_goat through one execute path |

## Decision table — one row per package

| package | decision | commits | measured effect |
|---|---|---|---|
| `doa-int` (the integrator branch itself) | **empty — not merged** | none | `git log --oneline origin/main..wave/d-dedup-orca-adapters/doa-int \| wc -l` → **0**. Its report describes work it never committed. Per `scratch/arms/doa-int/integrator-empty.md` the package lands from the arm branch it names, `wave/d-dedup-orca-adapters/doa-a2` |
| `doa-a2` — the xTB 151 cluster (the package that lands) | **LANDED** | `e9cd508c1`, `e0bdb027a` | the census's size-151 row `xtb.py::XtbGoatAdapter.execute \| …XtbOptAdapter.execute` is **1 row on `origin/main`, 0 rows here**; the four code/fixture/test files are byte-identical to a2's |
| `doa-a1` — the OPI opt/freq chain (254), the relspin builder pair (254), and a second xTB 151 merge | **NOT LANDED** | none | see "Why a1's three merges are not in this bundle" below. a1 merges three clusters while lowering **no** census row, so it is red on the ratchet; it also has no report of its own on its branch |
| `doa-int` item 1 (the 212-member `run_*` family) and the `_failure_lines` sextet | **NOT DONE** | none | named by the integrator as out of scope and blocked on an environment with `opi` installed |

### The gate's proof rows — test file and probe

| package | test file that shows the change | real-run probe |
|---|---|---|
| `doa-a2` — xTB 151 merged onto one execute path | `tests/test_xtb_execute_paths_share_one_run_path.py` | `xtb-one-path` |

The file is **absent on `origin/main`** (`git cat-file -e
origin/main:tests/test_xtb_execute_paths_share_one_run_path.py` → *exists on
disk, but not in 'origin/main'*), so it is red there by not existing; on this
branch it exercises both adapters. Its two non-parametrized cases are
`test_both_execute_paths_delegate_to_the_shared_helper` (needs `_run_xtb_job`,
which occurs **0 times** in `origin/main:delfin/tools/adapters/xtb.py`) and
`test_missing_geometry_fails_the_same_way`; the byte-identity case is
`test_execute_is_byte_identical_to_the_frozen_base`, parametrized over adapter
and mode.

## Why a1's three merges are not in this bundle

This is a decision, not an omission. a1's work is preserved on its own branch.

1. **It is red on the bundle's own ratchet.** a1 merges three clusters but its
   `tests/fixtures/duplication_census.txt` is byte-identical to
   `origin/main`'s (`05c1c16b2` on both). The ratchet fails on exactly that
   direction — `tests/test_the_duplication_census_freezes_its_number.py:24-26`:
   *"a cluster that was merged … fail[s] too, because their rows are now
   stale"*. Verified on the branch: the size-254 row
   `orca_opt_freq_opi.py::OrcaOptFreqOpiAdapter.execute` and the size-254 row
   `orca_relspin_opi.py::build_zfs_input` are both still recorded, while the
   code no longer contains them (`_execute_chain_job` ×4,
   `_build_relspin_input` present). Nothing red lands.
2. **Its relspin test compares against a golden directory the branch does not
   carry.** `tests/test_the_relspin_input_builders_share_one_body.py:39`
   points at `tests/fixtures/relspin_builder_goldens`, and
   `git ls-tree -r` over a1 finds no such directory — so the byte-identity
   claim its docstring makes is not backed by anything on the branch.
3. **Its xTB merge collides with the one that lands.** Both arms changed
   `delfin/tools/adapters/xtb.py` (different shas: `eb8ac4ded` vs `b146666ce`)
   against the same census row 151. a2's is the one whose row is lowered and
   whose bytes are frozen; landing both would be two competing merges of one
   cluster.
4. **a1's branch carries no report of its own work.** `scratch/PR.md` on
   `wave/d-dedup-orca-adapters/doa-a1` is the *night-recall* report — an
   unrelated wave's text, left over from its base. So there is no report
   saying a1's three merges should land.

Item 5 of the integrator's own list agrees on the environment: capturing those
bodies byte-for-byte needs a machine with `opi` installed, and
`python3 -c "import opi"` here answers `ModuleNotFoundError`.

## What I predicted, and what I measured

| claim | predicted before measuring | measured |
|---|---|---|
| the landing tree equals a2 for what it takes | the four code/fixture/test files come out byte-identical to a2 | `git diff --stat <landing tree> wave/…/doa-a2 -- <the 4 files>` → **empty** |
| exactly one census row disappears | the size-151 xTB row only, nothing else | `git diff origin/main...doa-a2 -- tests/fixtures/duplication_census.txt` → **1 deletion, 0 insertions** |
| the branch passes the repository's own commit-text gate | exit 0 | `PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD` → *no Agent: trailer, no personal path*, **exit 0** |
| the change is reached by a real entry point, not just a helper | yes: `cli_step.main` → `run_step` → `adapter.execute` | verified, see "Entry point" below |

**The `Agent:` trailer.** Every commit made through this cage comes back with
a second `Co-Authored-By:` and an `Agent:` line appended; I reproduced it in a
throwaway repository with `-F`. `.github/ci/pr_hygiene.py:15-17` states that
stripping it is the **land step's** job, so this branch's two commits carry
exactly one `Co-Authored-By:` line each (the agent account, address
`330454853+…`) and no `Agent:` line. Author and committer are the configured
identity on both.

## Entry point — nothing here is reachable only from a test

`delfin/cli_step.py:310-313` (its `main`) imports and calls
`delfin/tools/run_step`; `delfin/tools/_runner.py:15` resolves the adapter
through `delfin/tools/_registry.py` and calls
`adapter.execute(wdir, geometry=…, cores=…, **kwargs)`. The two adapters in
`delfin/tools/adapters/xtb.py` are registered at `:168-169`, and their
`execute` are now three-line calls to `_run_xtb_job`. The same `run_step` is
called from `delfin/dashboard/tab_agent.py` and
`delfin/dashboard/local_runner.py`. So the merged body is on a path a person
reaches by running the step, not only a path a test reaches.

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
`tox.ini`, and no pytest section of `pyproject.toml` is touched by this
branch (`git diff --name-only origin/main..HEAD` lists exactly four files:
`delfin/tools/adapters/xtb.py`, `tests/fixtures/duplication_census.txt`,
`tests/fixtures/xtb_execute_golden.json`,
`tests/test_xtb_execute_paths_share_one_run_path.py`).

## Checks I ran on this tree

Run by me, on the finished branch HEAD, with their output:

```
PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
→ pull request hygiene: no Agent: trailer, no personal path     EXIT=0

python3 -m ruff check delfin/tools/adapters/xtb.py \
    tests/test_xtb_execute_paths_share_one_run_path.py \
    --select F821,F811,F601,F402,F823
→ All checks passed!

python3 -c "import ast; ast.parse(open('delfin/tools/adapters/xtb.py').read()); \
            ast.parse(open('tests/test_xtb_execute_paths_share_one_run_path.py').read())"
→ syntax OK
```

**Not run by me, and not claimed:** the test suites. The land stage's test
duty measures them outside this cage (`scratch/landtest.json`), and I did not
run a hand-picked selection in its place. The numbers a2 measured on its own
tree — a base copy at **2 failed, 34 passed**, the branch at **36 passed**, and
consumer suites at **343 passed / 53 skipped / 0 failed** against a control of
**336 / 53 / 0** — are quoted from `scratch/arms/doa-int/PR.md` and from a2's
report, **attributed, not re-measured here**.

## Predictions for the real runs

Written before the runs. Each probe is run on `origin/main` and on this
branch HEAD, same prompt, fresh HOME.

| probe | base (`origin/main`) prediction | branch prediction |
|---|---|---|
| `xtb-one-path` | reports two full `execute` bodies in `XtbOptAdapter` and `XtbGoatAdapter`, each building its own input, writing its own three files and calling `run_orca`; no shared helper exists | names `_run_xtb_job` at `delfin/tools/adapters/xtb.py:70` and says both `execute` call it, with keyword/stem/result-name/failure-note passed as data |
| `xtb-census-row` | finds the row `clone-size 151 … xtb.py::XtbGoatAdapter.execute` in `tests/fixtures/duplication_census.txt` | the 151 xTB row is gone from that file |
| `xtb-new-test` | `tests/test_xtb_execute_paths_share_one_run_path.py` does not exist, so the run cannot collect it | the file exists and its cases pass |

Each of the three reaches a file this branch changed
(`delfin/tools/adapters/xtb.py`, `tests/fixtures/duplication_census.txt`,
`tests/test_xtb_execute_paths_share_one_run_path.py`), so a probe that only
answers in chat without reading one of them is a refusal, not evidence.

## The self-check

`scratch/landtest.json` asks the land stage's test duty for
`{"base": "origin/main"}`. Its numbers and control land in
`scratch/landtest/result.json`, which does not exist yet; this section is
filled from it, not from anything I wrote.

## The full suite is CI's

The full test suite runs on the pull request this branch becomes, in CI's
shards; it is deliberately not run here. Only the tests and checks named above
were run, on this tree.
