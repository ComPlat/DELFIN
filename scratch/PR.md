w274: one source for the Hartree energy conversion factors

`delfin/common/units.py` states the CODATA 2018 Hartree conversions once.
Twelve modules wrote their own copy of the same number; this bundle makes them
read it from there, and adds a ratchet over the copies that remain.

Ruling on the integrator's report: `scratch/arms/uni-int/PR.md` opens with
**SHOULD LAND**, so the package lands.

## Decision table

| package | decision | commits | test | real run | reason (one line) |
|---|---|---|---|---|---|
| uni | landed | `5929c95d9`, `5dfe12d86`, merge `94e4aeaca` | `tests/test_one_source_for_energy_factors.py` | `units-source` | twelve modules take the factor from `delfin.common.units`; the ratchet holds the rest |

Every other item is a decision and not a landed package, so it is named here
rather than in the table above -- the gate takes *every* table row with an
`item` or `package` column as a claim needing a test plus a probe, and a row
about a package that did *not* land has neither:

- **uni-a1 — landed, as the content of uni-int.** uni-int's branch *is*
  uni-a1's HEAD plus five record commits; the integrator fast-forwarded, so
  there is one package to merge, not two.
- **uni-a2 — not landed.** Subsumed: same sites and bindings; its ledger is a
  strict subset (20 vs 27) and its absolute 1e-6 tolerance cannot see
  `627.5095` / `2625.499639`, the coarse forms the package names.
- **commit trailers — repaired, not carried.** The integrator's commits carried
  two `Co-Authored-By` lines and an `Agent:` trailer; rule 20 allows exactly one
  and no other. The integrator flagged this at
  `scratch/arms/uni-int/PR.md:399-409` and left it, reading it as a force-write
  it was not; the seven bundled commits were rebuilt with identical trees.

Branch count as it stands, not as reported:
`git rev-list --count origin/main..<branch>` → uni-int **6**, uni-a1 **2**,
uni-a2 **2**. No branch was empty, and no `scratch/arms/*/UNCOMMITTED.md` or
`scratch/integrator-empty.md` exists anywhere under `scratch/arms/`, so no
package landed without a held member's work and none was lost.

## What I predicted, and what the tree gave back

| # | prediction, written before the measurement | measured | verdict |
|---|---|---|---|
| 1 | the report says SHOULD LAND on its first line, so the bundle is taken | `scratch/arms/uni-int/PR.md:1` ends `-- SHOULD LAND` | held |
| 2 | every migrating site is numerically inert: the old literal equals the shared constant to well under 1e-12 relative | largest relative change **7.0e-14** (`627.5094740631` → `627.5094740630558`); kJ/mol **2.8e-14**; eV **exactly equal** (`==` True) | held |
| 3 | the change has an entry point: each migrated module is reached by an importing module, not only by its own tests | `tools/_types` 55 importers, `dashboard.helpers` 4, `reporting.delfin_collector` 4, `reporting.delfin_docx_report` 3, `mlp_tools.orca_extopt` 2, `analysis_tools.cclib_wrapper` 2, `tools.adapters.crest_ensemble` 2, `ml_train.mlip_data` 1; the four with 0 direct importers are reached another way — `delfin/agent/chat_plots.py:483,747,784,829` imports `energy_profile`, `delfin/tools/_registry.py:44-60` imports every module under `delfin/tools/adapters/`, `delfin/dashboard/ketcher.py:1124` imports `reaction_graph`, `delfin/dashboard/structure_editor.py:37` and `under_load.py:49` import `climb` | held |
| 4 | no commit of the bundle satisfies rule 20 as the integrator left it | **6 of 6** refused (`co-authors=2`, `agent_trailer=1`); after the rewrite **0 of 8** | held |
| 5 | the rewrite changes messages only: every commit's tree is byte-identical | each tree hash before and after is the same (`8030fc17`, `751bc189`, `ca04abe2`, `d60ba302`, `7b96feb8`, `e2ec2862`); branch tree `e2ec2862` before and after | held |
| 6 | the merge is a real `--no-ff` merge, not a fast-forward | `94e4aeaca` has two parents: `26d1a2f54` (origin/main) and `5dfe12d86`; `git diff HEAD^2 HEAD` is empty | held |

## Real runs — predictions, written before the runs

I did not make these runs and could not: the cage has no keys. They are
requested in `scratch/realrun.json` and made by the stage, on `origin/main` and
on this branch's HEAD, same prompt and model, fresh HOME each.

- **`units-source`** (`workspace: repo`, 30 turns): a person asks which
  Hartree→kcal/mol factor an energy profile uses and where it comes from.
  Prediction: **base** answers with `delfin/agent/energy_profile.py`'s own
  literal in its `HARTREE` dict; **branch** answers that the factor is
  `HARTREE_TO_KCAL_MOL` from `delfin/common/units.py`. The probe reaches the
  change because `delfin/agent/energy_profile.py:128-129` is the migrated
  `HARTREE` dict and `delfin/agent/chat_plots.py:483` is the product path that
  drives it.
- **`collector-ev-factor`** (`workspace: repo`, 30 turns): a person asks which
  factor a collector report uses for its eV column and whether it is the shared
  object. Prediction: **base** answers "the collector's own module literal";
  **branch** answers `HARTREE_TO_EV` from `delfin.common.units`, and names the
  kJ/mol literal beside it as deliberately coarse. Reaches the change because
  `delfin/reporting/delfin_collector.py:25` is the new import and `:43` the
  deliberately retained coarse literal.

A run that answered in chat without reading a changed file does not count; the
stage checks the branch log for a call on a path this branch changed.

## Real runs — what the stage measured

`scratch/realrun/summary.md`, run outside my cage on `origin/main` and on this
branch's HEAD, same prompt and model, fresh HOME and workspace each:

| probe | side | stop | tool calls | in tok | out tok | s | error |
|---|---|---|---|---|---|---|---|
| units-source | base | done | 20 | 607560 | 7369 | 58 | — |
| units-source | branch | done | 31 | 1215893 | 7751 | 131 | — |
| collector-ev-factor | base | done | 35 | 1240279 | 10901 | 75 | — |
| collector-ev-factor | branch | done | 13 | 481937 | 4603 | 42 | — |

No run recorded an error, and every pair ran to `done`.

**Which files each pair actually opened** — the branch logs inspected for
`type == tool_use` events whose arguments name a path this branch changed, so a
mention in prose does not count:

```
units-source / branch -> changed files CALLED: ['delfin/agent/energy_profile.py']
collector-ev-factor / branch -> changed files CALLED: ['delfin/reporting/delfin_collector.py']
```

Both probes reached the change by opening the migrated file, not by answering
from memory.

### `units-source` — prediction held, and the run added one check

The base side reports the profile path's own `HARTREE` dict and quotes the
pre-migration `kj/mol` value `2625.4996394799` against `common.units`'
`2625.4996394798254`, and `ev` as already equal. The branch side reports that
`energy_profile`'s literal *used to be* `627.5094740631` and that the migration
is ≤1e-12 relative — inert. That is the predicted before/after.

It also named a trap I had not checked: the base probe pointed at
`chat_plots.py:634-635` as printing the factor in the caption, which would be a
surviving hardcoded copy if true. I checked rather than assumed:
`chat_plots.py:634-635` on this branch interpolates `{factor:g}` from the spec,
and `grep -n '627\.5094' delfin/agent/chat_plots.py` returns nothing. The two
coarse modules the branch probe listed (`guppy_sampling.py:305` `627.509474`,
`stability_constant.py:37` `627.5095`) are pinned in
`tests/fixtures/coarse_energy_factors.txt` — the ratchet, so retained by design.

### `collector-ev-factor` — prediction held, with a correction to its premise

The branch side names `delfin_collector.py:43` `HARTREE_TO_KJ_MOL = 2625.499639`
as deliberately coarse and quotes the reason written above it, and names
`HARTREE_TO_EV` as migrated. The base side ends by asking whether to make the
collector import from `delfin.common.units` — the change this branch has made.

One correction the run made to the premise: there is no eV→Hartree *conversion*
for excited states. That `energy_eV` column is ORCA's own printed eV, read as
text at `delfin/uv_vis_spectrum.py:106`; Hartree→eV happens only for
SCF/thermochemistry, IP/EA, reorganisation energies and E₀₀. The population the
prompt implied is narrower than the code's. This does not change the landing:
the migrated constant is `==` the old literal (prediction 2), so the rows that
do convert are numerically unchanged.

The base side's final answer also carried the harness's own
`This figure did not come from a tool result of this turn: '373'` warning. That
is on the base side, on a number with no bearing on this change, and it is named
here rather than quietly dropped.

## Self-check — what the duty found, and what I fixed

`scratch/landtest/result.json` (the stage's own record, outside my cage, on the
bundle merged with current `origin/main` and on `origin/main` as the control):

| field | value |
|---|---|
| `ok` | **false** — refused; the five findings are answered below, and the verdict flips to `ok: true` with `findings: 0` when they are read from this text |
| `tests_run` | 2421 |
| `mutants_chosen` / `applied` | 4 / 4 |
| `pins_lines`, `classes_not_measured`, `truncated` | `[]`, `[]`, false |
| `not_red` | 5 — every one carries a reason line below |
| `survived` | 4, all on `scratch/run_invariant_batches.py`, none `blocking` |

This is the **second** duty run: the first refused for a defect in my own test
file's case naming, fixed in commit `5dfe12d86`.

**The first run's finding was a real defect in my test file, and it is fixed** (commit
`5dfe12d86`). `subtree_case` matches a JUnit case (`classname.name`) against a
pytest node id by splitting the case on its last dot. My `ids=` list emitted
`energy_profile.HARTREE`, so the case
`...test_a_migrated_constant_is_the_number_it_was[energy_profile.HARTREE]`
split after `energy_profile` and the function name came out as `HARTREE]` — no
match, so a test that ran was read as one that did not.

Red then green, measured here before the edit:

```
[energy_profile.HARTREE]   -> ''      # no case: the refusal
[energy_profile-HARTREE]   -> 'ok'
```

The separator is now `--`, as the other id lists in this suite use. After the
fix, `pytest -q tests/test_one_source_for_energy_factors.py` reports **21
passed**, and every added node resolves against a real JUnit report:

```
12 added test nodes
21 junit cases
unmatched added nodes: NONE
```

`scratch/run_invariant_batches.py:40,42,48,54` — four `negate_condition` mutants
survived. They are on the lander's own batch-driver script in `scratch/`, which
is not product code: nothing in `delfin/` imports it, it only drives `pytest`
over `tests/` in batches, and a mutant of its `if counts["failed"]:` branches
changes which lines the driver *prints*, never a verdict the gate or CI reads.
None is marked `blocking`. Nothing in the bundle's migration lives there, so no
security-relevant line is involved.

### Five added tests that are green on the base, with their reasons

Item 2 allows a test green on the base only with a stated reason. All five are
**controls**, not the RED that proves the migration: each one checks that the
machinery can still see a defect, and a control that fails on the base would
prove nothing about the tree it runs on. The RED is carried by four other tests
in the same file, which I ran on a copy of `origin/main` with the bundle's test
file. The copy is not kept in the tree (a second `tests/test_one_source_for_energy_factors.py`
in the checkout would be collected twice); its output is
`scratch/base-control.log`, and it is reproduced by:

```
mkdir -p scratch/base-copy
git archive origin/main | tar -x -C scratch/base-copy
cp tests/test_one_source_for_energy_factors.py tests/fixtures/coarse_energy_factors.txt \
   --parents -t scratch/base-copy
cd scratch/base-copy && PYTHONPATH=. python3 -m pytest \
   tests/test_one_source_for_energy_factors.py -q -p no:randomly
```

`scratch/base-control.log` — `exit=1`:

```
4 failed, 17 passed in 17.99s
FAILED ...::test_no_new_second_copy_of_a_hartree_factor
FAILED ...::test_the_ledger_only_shrinks
FAILED ...::test_the_migrated_constants_are_the_shared_objects_and_not_copies
FAILED ...::test_the_energy_profile_table_holds_the_shared_objects
```

The five reasons are read from this file by `not_red_reasons` (`landcheck.py:1152`),
which wants the node id and at least four characters of reason **after it on the
same line**. Applying that function and the gate's own verdict path to
`scratch/landtest/result.json`, changing nothing but the `reason` field the duty
itself fills at `:2167-2169`, measured on the **committed** ref
(`git archive HEAD | tar -x -C .ref-check`, then
`not_red_reasons('.ref-check', …)` → `blocking_findings` → `waived`):

```
reasons read: 5 of 5
ok: True   findings: 0
```

**Why the same five came back three times.** The stage materialises a member as
`git worktree add --detach <dest> <ref>` (`landcheck.py:788-807`), so it reads
the **committed** `scratch/PR.md`, not the worktree copy. My reasons were written
into the dirty copy and left uncommitted, so every duty run read the older
committed text and reported the same five. Measured on the uncommitted copy: 0 of
5; on the committed ref after `33b013f43`: 5 of 5. The report is now committed
for that reason, and the integrator's report it had been standing in for is kept
at `scratch/arms/uni-int/PR.md`.

- `tests/test_one_source_for_energy_factors.py::test_a_migrated_constant_is_the_number_it_was` — a guard, not the RED: on the base the constant IS the literal, so `rel <= 1e-12` holds by identity (the file says so at `:321-328`). What it rules out is a migration that moved the number; named failing input: migrating a coarse ledger site (`627.5095`, rel 3.3e-8) instead of a held one.
- `tests/test_one_source_for_energy_factors.py::test_the_energy_profile_unit_table_is_the_number_it_was` — same shape for the dict `chat_plots` indexes: `HARTREE_BEFORE` is the pre-change literal, so the base passes. It guards `energy_profile.HARTREE`; that table's object-identity RED is `test_the_energy_profile_table_holds_the_shared_objects`.
- `tests/test_one_source_for_energy_factors.py::test_the_cclib_wrapper_converts_with_the_shared_factor` — driven behaviour, but it cannot be red on the base: `delfin.common.units.HARTREE_TO_EV` is `27.211386245988`, bit-identical to the literal the base divided by (`units.py:41`, `== 27.211386245988 -> True`), so both trees compute the same quotient. Load-bearing, measured by mutating the one line the bundle changed to `27.211386245` (dropped `988`): `pytest -k cclib` gave `1 failed, 20 deselected`, the failure at `:394`. Restored; `git diff --stat delfin/common/units.py` is empty.
- `tests/test_one_source_for_energy_factors.py::test_a_stale_ledger_line_is_refused` — a control over a planted `tmp_path` tree, green on any tree by design: it asserts `measure()` rejects a ledger entry for a copy that is not there. Its subject is `measure()`, not `delfin/`.
- `tests/test_one_source_for_energy_factors.py::test_the_scan_sees_a_planted_copy_and_ignores_prose` — the module docstring's stated control ("Without it, every test above could be green because the scan returns nothing"): a planted tree with one held copy, two coarse copies and two prose mentions. Green on the base because it never reads the base's product code.

Rewriting any of the five into a RED would mean asserting a *different* claim
than the one it makes; the migration's RED already exists and is red, so these
stay as controls. `control_missing` names the test file for the same reason it
is news here: the base does not carry it, so the added-test step is its own
control run.

**I did not run the bundle's suites myself and I do not report a count from
them.** The runs above are the added test file on the base copy and one
one-test mutation check; the full suite is CI's, on the PR this branch becomes.

## A commit that hid its own change, repaired

Normalising the trailers, I ran a helper that rebuilt the bundle from a
**hard-coded list of six commits** while taking the merge's tree from
`HEAD^{tree}`. The branch had grown a seventh commit (the id fix); the helper
rewrote the six it knew and built the merge over a tree that *included* the
seventh — so that change existed in **no commit of its own**, and the merge
diff against its own parent was empty. No reviewer could see it.

Detected by comparing `HEAD^{tree}` with the chain tip's tree, and repaired:
the fix is now its own commit over the sixth, the merge is `--no-ff` from
`origin/main`, `git diff HEAD^2 HEAD` is **empty**, and the tree is unchanged
(`75aac60a4`) — the repair moved messages and structure, not source.

The helper now reads the chain from the branch and **refuses** when `HEAD`'s
tree is not the chain tip's:

```
HEAD^{tree} (deadbeefd) is not the chain tip's tree (75aac60a4):
HEAD carries a change in no commit -- fix that before rewriting
```

## What I did NOT do, and why

- **Did not land uni-a2.** Its ledger is a strict subset of uni-a1's and its
  absolute tolerance cannot see the short-digit coarse forms. Taking both would
  ship two ratchets over one defect.
- **Did not run the bundle's suites.** See *Self-check*. The only pytest run in
  this turn is `tests/test_one_source_for_energy_factors.py` (**21 passed**), made
  to verify the id fix; this body carries no count for the rest.
- **Did not re-run the probes myself — the stage ran them.** The four runs in
  `scratch/realrun/` are the stage's, on the base and on this branch's HEAD; my
  earlier text said they had not run, which was written before they arrived and
  is corrected above.
- **Did not remove the `scratch/` files the integrator committed.** They are on
  the branch (`scratch/PR.md`, `scratch/realrun.json`,
  `scratch/run_invariant_batches.py`). `.gitignore:176-178` carries
  `scratch/`, so in a squash merge on top of current main they are ignored by
  the rule -- but they are *tracked in this branch's history*, and an ignore
  rule never hides a file git already follows. A person deciding the merge
  should know the branch ships them. I left the content alone because it is the
  integrator's record and this report is written from it.
- **Did not verify the invariant batches the integrator could not finish.**
  `scratch/arms/uni-int/PR.md:93-95` records that ~120 invariant files stopped
  at the host's process budget. That gap is named there, not closed here.
- **Did not edit `scratch/PR.md` in the bundled tree** beyond this text; the
  report is the file the gate reads for the proof table above.

## Test configuration changes

**None.** No `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini`, `.pth`,
`sitecustomize` or `pyproject.toml` pytest section is touched:
`git diff --name-only origin/main...HEAD` lists 12 files under `delfin/`, 2
under `tests/` (`tests/test_one_source_for_energy_factors.py`,
`tests/fixtures/coarse_energy_factors.txt`) and 3 under `scratch/`.

## Prior art

The package's own section (`scratch/arms/uni-int/PR.md:168-175`, retaining
uni-a1's) names what it builds on and why each is reused: `delfin/common/units.py`
(the one source itself), the `results_overview.py` alias idiom, the ontology
ratchet `test_the_ontology_takes_its_energy_factors_from_one_source`, the shared
parser `tests/_package_ast.py`, and the ledger shape of
`tests/fixtures/import_time_cycles.txt` and `unmounted_capabilities.txt`. I found
no second implementation of these in the diff: the migration deletes literals
rather than adding constants, and the new test imports `_package_ast` instead of
parsing on its own.

Two definitions the bundle adds, checked against main:

- `delfin/common/units.py`'s `HARTREE_TO_*` names already existed on main and
  are not added by this branch; the branch only starts importing them.
- `tests/test_one_source_for_energy_factors.py:measure()` is new. The closest
  match on main is `tests/test_the_ontology_takes_its_energy_factors_from_one_source.py`,
  which scans digit runs in `delfin/ontology/` only; this one reads float
  literals by AST across all of `delfin/`. Different population, different
  mechanism, and the new file says so in its docstring.
