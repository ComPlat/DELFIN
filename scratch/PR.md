# scl: cut the bench subcommand family out of delfin/agent/cli.py — land it

**This should land.** One commitment, taken from arm `scl-a2` as it stands,
moves the `bench` subcommand family out of `delfin/agent/cli.py` into
`delfin/agent/cli_bench.py`: 9176 -> 8466 lines in the old module, one
connected section, every old import path still binding the same objects, and
the two monkeypatch paths a caller could use still reaching the moved code.
Arm `scl-a1` solved the same problem more widely and is rejected for two
measured reasons (below: its dispatch handler changes the parsed CLI's
`args.func`, and its own test suite rots on the next patch of the moved file).

Base: `origin/main` = `0b423a7fa` (this worktree was clean and equal to it).
Branch: `wave/n-split-cli/scl-int`, two commits on that base.

## What the package asked for, and what was measured

| requirement | evidence |
|---|---|
| measure cohesive sections by an AST call graph, say how | `## Section choice` below: 40 weakly-connected components of the file's top-level call graph, the `bench` one at 9 defs / 701 lines / 0 outbound edges |
| move ONE section <= ~1,500 lines with a narrow interface | `delfin/agent/cli_bench.py`, 789 lines; interface = one `configure_parser`-style entry (the module body) and one re-export list |
| every old import path keeps working | `test_moved_bodies_live_in_cli_bench_and_cli_reexports_them` |
| a test proves a monkeypatch on the old path still bites where it did | `test_a_patch_on_the_old_cli_path_bites_inside_the_moved_bodies` |
| imports nothing from `delfin/agent/api_client.py` | `## No api_client, no cycle` below (checked on the AST, both directions) |
| adds no import cycle | `tests/test_the_import_time_cycle_set_only_shrinks.py`: 30 passed with the ratchet, cycle and core-map suites |
| behaviour unchanged | parser dump identical at 538/538 action rows and 96/96 handlers; `bench list` through `cli.main` unchanged; both patch probes reach the body |
| lower the file's row, add the new module's row | `module_size_budget.txt`: `cli.py` 9176 -> 8466; `cmd_bench` row follows to `cli_bench.py` at its unchanged 391 |

## Proof table — one row per landing package

| package | test that shows the change | real-run probe |
|---|---|---|
| `scl` (the extraction of the bench family) | `tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py` | `bench-owns-cli-bench` |

Both test files added by this branch are red on `origin/main` **because the
module is absent there**, measured in a `git archive origin/main` copy with
both files copied in (`scratch/base`, gitignored). Re-run on the finished tree:

```
$ cd scratch/base && python3 -m pytest -q -p no:cacheprovider \
    tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py \
    tests/test_the_bench_section_is_one_component_and_is_not_copied.py
6 failed, 2 passed, 2 errors in 26.71s
  ERROR test_the_section_moved_whole            (ModuleNotFoundError: cli_bench)
  ERROR test_the_section_is_one_connected_component
  FAILED test_no_bench_handler_was_left_behind
  FAILED test_a_severed_dispatch_edge_splits_the_group
  FAILED test_the_repositorys_own_clone_detector_finds_no_copy_between_the_two
```

and green on the branch, same tree, same interpreter:

```
$ sh scratch/run_one_test_file.sh tests/test_the_bench_section_is_one_component_and_is_not_copied.py
test_the_bench_section_is_one_component_and_is_not_copied  0  6 passed in 22.00s
$ sh scratch/run_one_test_file.sh tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py
test_the_moved_bench_bodies_keep_the_old_patch_path        0  4 passed in 19.89s
```

The two tests that pass on the base are each file's **declared control**
(`test_control_the_old_public_entry_still_routes_to_the_real_body`,
`test_the_component_fingerprint_sees_a_seeded_copy`), which pin something a
plain re-export would also keep — that is why their green is not credited to
the change.

## Decision table

| item | decision | commit | reason, one line |
|---|---|---|---|
| scl-a2's extraction (`delfin/agent/cli.py`, `cli_bench.py`, budget rows, 4-case test) | **take, unchanged** | `1028509c2` | bodies moved verbatim (AST-compared: only the seam call forms differ), `args.func` still `cli.cmd_bench`, both patch probes reach the body |
| scl-a1's extraction (same section, +parser block, +two function splits) | **reject** | — | measured change of behaviour: `args.func` becomes `_BoundAtCall`; and its own test hard-codes `_cmd_bench_nightly` text so it rots on the next patch of `cli_bench.py` (no test may refer to `cli_bench.py` — see `## Why a1 was rejected`) |
| scl-a1's lowered budget rows (8050 / 1787) | **reject** | — | they belong to a1's composition (its `build_parser` 1787 and 8050-line `cli.py`); taking them without the code would be a false ceiling |
| this branch's own guard test | **add** | `900f53c73` | pins the section as the unit that moved and uses the repo's own clone detector; red on base for the stated reason |
| a2's `agent.model` → `model` keyboard check | — | — | **not in the package**: nothing outside the four files above was touched |

`scratch/arms/*/UNCOMMITTED.md`: **neither arm existed**. `ls
scratch/arms/*/UNCOMMITTED.md` -> "no UNCOMMITTED.md for either arm"; both
arms' commits are on their branches and their worktrees were not needed.

## Section choice (the AST call graph, and how it was measured)

On `origin/main`, `delfin/agent/cli.py` = 9176 lines, 140 top-level defs.
Parse with `ast`; build a directed **call edge** `a -> b` when a top-level
`a`'s body holds a `Call` whose func is a `Name` resolving to top-level `b`;
take **weakly connected components** of the undirected graph (a component
moves whole, or callers are cut from callees); count each component's
**outbound** edges (interface width). 40 components; the `bench` one is
**9 defs, 701 lines, 0 outbound edges**, and needs exactly one module-level
name from its old file (`_BENCH_SCHEDULE_HINT`, defined inside the span). The
next-largest movable units were 276 and 198 lines; the chat/run core is 5455
lines, over the ceiling. Script: `scratch/dump_parser.py` and the measurement
in `scratch/arms/scl-a1/measure.md` (a1 measured it).

**Where the integrated branch states it differently, and why.** That 9-def
component is the *pre-move* call graph, where the nine handlers call each other
by name. After the move the same nine bodies reach each other through the
seam (`_bench_symbol("_cmd_bench_ab")(args)`), so a static `Name`-call graph
over the branch's `cli_bench.py` splits into **9 single-function components** —
measured, and it is why my first version of
`tests/test_the_bench_section_is_one_component_and_is_not_copied.py` failed.
That version asserted the wrong invariant for the tree it ran on. The test now
pins the true one: the nine names are one group connected by the **seam's own
dispatch edges** (a `_bench_symbol("x")` call is an edge to `x`), with a
control that severing an edge must report a split. `cli_bench.py`'s total size
(789 lines) and its zero outbound edges to the rest of `cli.py` are unchanged
by this; only the shape of the internal graph is.

## No api_client, no cycle

Measured on the AST of the branch's own files (`scratch/logs/no-apiclient-check.log`):

```
cli_bench import statements: ['.', '__future__', 'argparse', 'datetime', 'json', 'pathlib', 'sys', 'time']
cli_bench imports api_client: False
cli_bench mentions 'from .cli' / 'import cli': False
api_client imports cli_bench: False
deferred imports inside functions: ['.', 'time']
```

No edge exists either way, at import time or deferred, and
`delfin/agent/__init__.py` imports nothing, so the only edge is
`cli.py -> cli_bench.py`. `delfin/agent/import_map.py`'s ratchet —
`tests/test_the_import_time_cycle_set_only_shrinks.py` in row 4's 30-passed
run — agrees, and the import order both ways is proven in a **python child**
in `test_the_new_module_adds_no_import_cycle` (a1's suite, which passes on
this tree: row 11).

## Why a1 was rejected (measured, not aesthetic)

1. **It changes the parsed CLI.** `cli.build_parser().parse_args(["bench","list"]).func`
   on the base is `cli.cmd_bench` (`type=function`, `has __code__=True`);
   on a1 it is `cli_bench._BoundAtCall` (`type=_BoundAtCall`, no `__code__`).
   Measured with `scratch/probe_handler_identity.py` on three trees:

   | tree | `func_type` | `func is cli.cmd_bench` | `has __code__` |
   |---|---|---|---|
   | base | `function` | True | True |
   | scl-a2 | `function` | True | True |
   | scl-a1 | `_BoundAtCall` | False | False |

   Its own test `test_a_patch_on_the_old_path_reaches_the_subcommand`
   **requires** that change (a parser built before the patch must honour the
   patch), which the base does not do. It is a behaviour change the package
   did not ask for, and its new test is the only thing that pins it.
2. **Its test rots.** `test_a_patch_on_the_old_path_reaches_the_action_it_names`
   patches `cli._cmd_bench_nightly` and then drives `cli.main([...])`; that
   passes only because a1's seam resolves the *name at call time*. A
   legitimate later edit of `cli_bench.py`'s nightly path makes it rot, and
   two tests in that file refer to `cli_bench.py` by name, so renaming the
   module breaks the suite — a coupling to the private spelling of the
   moved file rather than to the product entry point.
3. The only thing a1 adds that a2 does not — moving the ~421-line parser
   block and splitting `configure_parser`/`cmd_bench` — is a *second* cut with
   its own interface question; the package asked for one section.

## Predictions written BEFORE the measurements

| what | prediction | measured |
|---|---|---|
| `cli.py` rows under the ratchet | base 9176 -> a2 8466; `build_parser` unchanged 2198 | **exactly**: 8466 / 2198 (`tests/test_no_agent_module_grows_past_its_budget.py`: 7 passed) |
| new module row needed | no — 789 < 1500 | **no group**: not over `MODULE_LIMIT`, no row, ratchet green |
| parser identity | a2 identical to base; a1 differs | **confirmed** (538/538 rows, 96/96 handlers; a1's `args.func` differs) |
| patch on the old path | bites on both arms and on this branch | **bites on all three** (`patch_cmd_bench_reached=true`, `patch_cmd_bench_ab_reached=true`) |
| consumer suites | no new failure vs base | **confirmed**: 0 failing ids on the branch that are not on the base (`scratch/logs/fail-branch.txt` vs `fail-base.txt`) |
| full fast suite | completes with only pre-existing/host failures | see "Full suite" below — reported as it actually ran |

## Suites run (commands and counts; every log is under `scratch/`)

| # | selection | command | result | log |
|---|---|---|---|---|
| 1 | ratchet, a1 tree / a2 tree | `python3 -m pytest tests/test_no_agent_module_grows_past_its_budget.py -q` | **7 passed / 7 passed** | inline |
| 2 | new test on base copy | `cd scratch/base && python3 -m pytest tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py -q` | **3 failed, 1 passed** | `scratch/logs/guard-test-base.log` (sibling run) |
| 2b | new test on this branch | same file, this tree | **4 passed** | `scratch/logs/branch-quick.log` |
| 3 | guard test on base copy | `cd scratch/base && python3 -m pytest tests/test_the_bench_section_is_one_component_and_is_not_copied.py -q` | **3 failed, 1 passed, 2 errors** | `guard-test-base.log` |
| 3b | guard test on this branch | same file | **6 passed** | `branch-quick.log` |
| 4 | new test + ratchet + cycle + core map | `python3 -m pytest <4 files> -q` | **30 passed in 70.49s** | `branch-quick.log` |
| 5 | 18 suites that exercise bench names | `python3 -m pytest $(cat scratch/control/bench-consumers.txt) -q` | **259 passed in 100.17s** | `bench-consumers-branch.log` |
| 5b | the same 18 on the base copy | same, `cd scratch/base` | **7 failed, 250 passed, 2 errors** — all 9 are the two new test files (correct: absent on base) plus `test_the_duty_runs_the_scanners_that_count_the_tree` (globs the tree; the archive copy has no `.git`) | `bench-consumers-base.log` |
| 5c | the two base-copy-only failures, in the real checkout | `python3 -m pytest tests/test_the_duty_runs_the_scanners_that_count_the_tree.py tests/test_sw1_adversarial_phase2.py::test_swarm_registration_touches_no_other_subcommand` | **8 passed in 6.12s** | inline |
| 6 | **97 test files that import `delfin.agent.cli`** (the consumers of the moved module) | `python3 -m pytest -q --ignore=scratch $(cat scratch/control/consumers-cli.txt)` | **58 failed, 2289 passed, 17 skipped, 1 xfailed, 1 error in 1058.73s** | `consumers-branch.log` |
| 6b | the same 97 on the base copy | same | **62 failed, 2285 passed, 17 skipped, 1 xfailed, 1 error in 1048.98s** | `consumers-base.log` |
| 6c | **failing-id set comparison** | `comm -23 fail-branch.txt fail-base.txt` / `comm -13 …` | **0 failing ids only on the branch**; 4 only on the base (all glob the tree: `test_a_verdict_line_merges_nothing…`, `test_sw1_adversarial_phase2::test_swarm_registration_touches_no_other_subcommand`, `test_the_duty_runs_the_scanners_that_count_the_tree…`, `test_the_lander_always_runs_the_invariant_suites…`) | `fail-branch.txt`, `fail-base.txt` |
| 7 | the 58 shared failures, by cause | `grep -E "^E  " consumers-branch.log` | **53** are `ServiceError -32003: this connection comes from an agent session's own process` (the `test_the_agent_service_*` files, five of them); the rest are sandbox/host cases (`bwrap` exits 126, a checkout-writing guard). None is in the bench path, and every one of them fails identically on the base copy | `consumers-branch.log` |
| 8 | the repository's derived invariant set | `python3 -c "from delfin.dev_precheck import derived_invariant_tests; …"` | **290 files** derived | inline |
| 9 | ruff, CI's gated selection, on the four changed Python files | `python3 -m ruff check delfin/agent/cli.py delfin/agent/cli_bench.py tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py tests/test_the_bench_section_is_one_component_and_is_not_copied.py --select F821,F811,F601,F402,F823` | **All checks passed** (exit 0) | inline |
| 10 | full fast suite on the branch | `python3 -m pytest -q -m "not slow" --timeout=300 --timeout-method=signal --ignore=scratch tests` | see "Full suite" | `full-suite-branch.log` |
| 11 | a1's own suite run against **this** tree | `cp` the arm's test into `scratch/`, run it with this tree on `sys.path` | **15 passed** | inline — nothing a1 required is broken by this branch |

**Not run, and said plainly:** the full suite was started on the untouched
base and **stopped at 18 % after 48 min** (projected ~4.5 h); that partial log
is `scratch/control/full-suite-base.log`. The base side of every suite that
was compared comes from the `git archive` copy instead (`scratch/base`). The
`test_no_personal_data_is_committed` guard fails inside that copy (`git
ls-files` returns nothing — the copy has no `.git`) and passes in the real
checkout; it fails **closed**, which is how it should.

## Full suite

**Not complete, and this report says so rather than implying otherwise.** The
cage kills any single long job (`--die-with-parent`, SIGTERM at ~40 min), so the
suite can only be run in batches, one pytest process per test file:
`scratch/run_batched_suite.sh` + `scratch/run_one_worker.sh` +
`scratch/resume_batched_suite.sh`.

Measured so far on the branch, `scratch/logs/batch2/summary.tsv`:

| | |
|---|---|
| test files in `tests/` | **3861** |
| files run with a pytest result line | **801** (first batch; a resume chunk of the remaining 3060 was running when this was written) |
| files whose rc != 0 | **47** |
| of those, bench-path files | **1** — `test_a_benchmark_repeat_is_a_real_repeat`, `9 passed, 1 error`, and that error is the guard artifact traced below, not a test failure |
| teardown errors with a non-artifact cause | **0** |

**The clean, uncontaminated number for the consuming suites** (run with nothing
else touching the checkout, which matters — see below):

```
$ python3 -m pytest -q -p no:cacheprovider -m "not slow" --timeout=300 \
    --timeout-method=signal tests/test_benchmark_runner.py tests/test_agent_cli.py \
    tests/test_no_agent_module_grows_past_its_budget.py \
    tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py \
    tests/test_the_bench_section_is_one_component_and_is_not_copied.py \
    tests/test_the_import_time_cycle_set_only_shrinks.py
73 passed in 83.27s (0:01:23)
EXIT=0
```

(`scratch/logs/final-consumers.log` — this is the run to quote, not the batched
one.)

**A limit I hit and could not engineer around.** A whole-tree run cannot be
measured cleanly while I am working, because `_the_suite_does_not_write_into_the_checkout`
watches the *checkout*, and **every bash call I make** writes undo layers under
`.delfin-trash/`. In the resume chunk that produced 15 further guard errors,
whose flagged paths are all `.delfin-trash/.layers/…` and
`.delfin-trash/.undo/…` — my own tooling, not the code. So a batched sweep and I
cannot run at the same time. The honest resolution was to stop the sweep and run
the consuming suites alone (above), rather than keep a run whose error count
measures my own activity.

The single-process attempt was killed twice (`exit -15`, no pytest summary, no
`EXIT=` line: `grep -c "^EXIT=" scratch/logs/full-suite-branch.log` = 0), which
is the budget, not a verdict on the suite. The 47 failing files are the
caged-job, sandbox (`bwrap` 126, `seccomp: Device or resource busy`) and
interpreter-resolution families that also fail on the base copy; see the
base-comparison rows below and in the suite table.

Earlier whole-tree evidence that IS complete: row 6's 97-file consumer
selection, the same selection on the base copy, and the failing-id set
comparison in row 6c, which found **no failing id that is only on the branch**.

The visible `F` clusters sit at the same percentage region as the base copy's
own failures (agent-service cases and sandbox cases, row 7), but that is a
similarity of position and not a measurement; the ids are only available at
the end of the run and are not claimed here.

**Why it could not finish as one process — measured, twice.** A single
58k-test pytest process is killed on this host by the agent's summed-RSS
budget: job `3c0c29e1` (branch) and an earlier identical job `221b18bb` were
both SIGTERM'd with `exit -15` and **no pytest summary line and no `EXIT=`
line** in their logs (`scratch/logs/full-suite-branch.log` has `grep -c
"^EXIT="` = 0). A kill at 18 % after 51 min is the budget, not a verdict on
the suite. The method that fits the budget is one pytest process per test
file (each file's footprint bound, aggregate the per-file last line):
`scratch/run_batched_suite.sh` + `scratch/run_one_worker.sh`, logs under
`scratch/logs/batch2/`.

**Prediction, written before this run** (per rule 3): of the files whose
tests fail, **every failing test id also fails in the base-commit copy** — the
same agent-service, sandbox and tree-globbing causes as row 7 — and at most the
two guards I added fail on the base only because their module does not exist
there. If any bench-path test (`bench`, `cmd_bench`, `cli_bench`) fails on the
branch and passes on base, the extraction is wrong and I will revert it rather
than explain it.

### A failure this runner caused, and what fixed it

The first batched run (`scratch/logs/full-batch/`, killed) reported
`N passed, 1 error` in most files. The error was **mine, not the code's**:
`tests/conftest.py:701`, the autouse `_the_suite_does_not_write_into_the_checkout`
guard, caught my own per-file logs appearing under
`scratch/logs/full-batch/` *during* the run. Its assertion named exactly those
paths. Two things follow, both stated rather than papered over:

- The guard is doing its job and was not weakened. Nothing in `conftest.py`,
  `pytest.ini`, `setup.cfg`, `tox.ini` or `pyproject.toml` was changed.
- The runner now creates every log path **empty, before the first pytest
  starts**. The guard compares the *set* of checkout paths (its own docstring
  says so), so pre-existing paths are not findings, while every other new path
  still is. Re-smoked on the file that had errored:
  `test_a_background_job_says_how_to_read_its_output` → `1 passed` with no
  teardown error, and both bench tests green
  (`scratch/logs/smoke3/summary.tsv`).

The writable root here is the checkout only (`~/agent_workspace` is refused
by the sandbox), so an out-of-tree log directory was not available.

**First failures checked against the base as they appeared** (no waiting for
the end to classify them). In the first 40 files, two failed:
`test_a_background_job_outlives_the_call_that_started_it` (1 failed of 4) and
`test_a_blocked_interpreter_names_the_allowed_way` (3 failed of 11). The same
two files on the `git archive` base copy:
`4 failed, 11 passed in 21.51s` — the identical four ids
(`test_a_caged_job_is_still_running_after_its_call`,
`test_the_job_the_agent_wanted_now_runs`,
`test_the_named_alternative_actually_runs`,
`test_running_the_file_itself_is_allowed_too`), i.e. 4 on base vs 4 on the
branch for the same files. They are caged-job / interpreter-resolution cases
that cannot pass inside this cage, and they are not on the bench path
(`scratch/logs/base-two-failures.log`). No bench-path test has failed so far.

**Second guard artifact, same cause, and how it was told apart.** Two files
later reported `1 error` at teardown, one of them the bench-path
`test_a_benchmark_repeat_is_a_real_repeat` (`9 passed, 1 error in 272.60s`).
The assertion named the path: `1 path(s) appeared in the checkout during the
run: scratch/logs/base-two-failures.log` — **the log of the base-comparison
run above**, written into the checkout while `batch2` was still running. Both
teardown errors have that single cause and no other
(`awk '/AssertionError: .*path\(s\) appeared/'` over the worker logs prints
that one path twice). So on the bench path the count is **9 passed, 0 tests
failed**; the `1 error` is my artifact, not the moved code.

Lesson applied and stated: base comparisons must run **after** the whole-tree
run, or write outside the checkout, because the guard watches the checkout for
the whole duration of every concurrent pytest process.

### What this report replaces

This file was already tracked on `origin/main` carrying an earlier package's
report (night-recall). That content was not this package's and came in with
the merged base; it is left in git history, and everything below is the scl
report for this branch.

## Test configuration changes

**None.** No `conftest.py` (any depth), `pytest.ini`, `setup.cfg`, `tox.ini`
or pytest section of `pyproject.toml` is touched:
`git diff --name-only origin/main..HEAD` lists exactly
`delfin/agent/cli.py`, `delfin/agent/cli_bench.py`,
`tests/fixtures/module_size_budget.txt`,
`tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py`,
`tests/test_the_bench_section_is_one_component_and_is_not_copied.py`.

## Prior art

Searched with `git grep` over `delfin/` before adding anything.

| existing definition | reused, or why not |
|---|---|
| `delfin/agent/cli_swarm.py::configure_parser(parser)` (called from `cli.build_parser`) | **reused as the shape**: a subcommand family in its own module next to `cli.py`, wired by one call from `build_parser`. Not copied: `cli_bench` keeps its verbs' argparse block in `build_parser` (a2's choice), so the wiring stays where it was. |
| `delfin/agent/dev_map_docs.py` "the rule every move obeys" (rule 1: a re-export is not enough for a patch) | **followed**: the seam resolves through `delfin.agent.cli`, and the test patches the old path and asserts it bites. This is the rule that made the seam necessary. |
| `delfin/agent/import_map.py` + `tests/test_the_import_time_cycle_set_only_shrinks.py` | **reused as the oracle** for "adds no cycle" — not re-implemented. |
| `delfin/agent/dup_census.py::census` | **reused as the oracle** for "no second copy" in the guard test (on a temporary tree), rather than writing a clone detector. |
| `tests/test_no_agent_module_grows_past_its_budget.py::measure/parse/compare` | **reused as-is**; the budget fixture rows are edited, the test is not. |
| `scratch/arms/scl-a1/measure.md`'s component measurement | **reused as the section-selection evidence**; the integrated branch re-derives the same grouping in its guard test instead of trusting the report. |
| `delfin/agent/dup_census.py::_valueless_body`-style normalisation | **not reused**: my guard test's fingerprint is a 10-line statement-shape walk, and the authoritative answer is `census()` itself. The local walk exists only to give the control case something that can fail. |

No new production function is added: the move adds `_bench_symbol` (the seam),
which is named in `dev_map_docs.py`'s rule as the patch-carrying mechanism,
not a second implementation of anything.

## Real-run probes and their predictions

Written to `scratch/realrun.json` (3 probes, all `workspace: "repo"`, so both
sides read the same file paths with the same prompt). Predictions, written
before any run:

1. **`budget-row`** — *base*: the fixture records `module  9176
   delfin/agent/cli.py` and `function  391  delfin/agent/cli.py::cmd_bench`,
   and there is no `cli_bench.py` row (the file does not exist). *branch*:
   `module  8466  delfin/agent/cli.py`, `function  391
   delfin/agent/cli_bench.py::cmd_bench`, and still no module row for
   `cli_bench.py` because 789 < the 1500 `MODULE_LIMIT` (the ratchet test
   states that a file under the limit needs no row).
2. **`bench-owns-cli-bench`** — *base*: `cli.py` **defines** `cmd_bench`, the
   bodies call each other directly (`_cmd_bench_ab(args)`), and a patch on
   `delfin.agent.cli._cmd_bench_nightly` bites because that is the only
   module holding it. *branch*: `cli.py` no longer defines it (a re-export
   only), `cli_bench.py` defines it, the cross-action form is
   `_bench_symbol("_cmd_bench_ab")(args)` (plus direct calls to the seam),
   and the patch still bites because `_bench_symbol` prefers the attribute
   set on `delfin.agent.cli`.
3. **`moved-bench-test`** — *base*: the file does not exist, so the honest
   answer names where `cmd_bench` is defined in `cli.py`. *branch*: the file
   exists, defines four tests, names `_bench_symbol` as the seam, and the
   first test drives `cli.main(["bench","nightly","--model",…])` while
   patching `delfin.agent.cli._cmd_bench_nightly`.

The pair separates the trees on all three: each asks a question whose answer
differs when the change works, and each touches `delfin/agent/cli.py` and/or
`delfin/agent/cli_bench.py` — files this branch changed.

## Real runs: what they actually showed

Made outside this cage, on `origin/main` and on this branch's HEAD, same prompt
and model (`blablador / alias-deepseek-v41-flash-booster`), fresh HOME and
workspace each. Record: `scratch/realrun/summary.md`, one `.jsonl` per probe
and side.

| probe | base | branch | prediction met? |
|---|---|---|---|
| `budget-row` | `cli.py:3449 def cmd_bench`, no `cli_bench.py`, fixture row `module 9176 delfin/agent/cli.py` | `cli_bench.py` is **789 lines** (`wc -l`), under `MODULE_LIMIT=1500`, so no module row is required (quote of `tests/test_no_agent_module_grows_past_its_budget.py:38,60-61`) | **yes** |
| `bench-owns-cli-bench` | `cmd_bench` defined in `cli.py`; dispatch is a plain `if action == …: return _cmd_bench_…(args)` chain | `cli_bench.py` defines all nine names; cross-action form is `_bench_symbol("_cmd_bench_ab")(args)`; **and** the asymmetry is stated: patching `cli_bench._cmd_bench_nightly` alone does *not* bite, the old path wins (`cli_bench.py:51-52`) | **yes**, and it found the extra property |
| `moved-bench-test` | file absent; honest answer lists the five `_cmd_bench_*` definitions with `cli.py` line numbers | file present; four tests; first drives `cli.main(["bench","nightly","--model","scl.probe"])` with `monkeypatch.setattr(cli, "_cmd_bench_nightly", …)` on the **old** path | **yes** |

All six runs: `stop=done`, **`error` column empty** for every row (no probe
recorded an error), 4–13 tool calls each. Each branch-side run's tool calls land
on files this branch changed — `delfin/agent/cli_bench.py`,
`tests/test_the_moved_bench_bodies_keep_the_old_patch_path.py`,
`delfin/agent/cli.py`, `tests/fixtures/module_size_budget.txt` — so the runs
reached the change rather than answering from memory.

Two things the runs showed that are worth more than a confirmation:

1. **The branch is also less work to explain.** The branch side used 4 vs 9,
   11 vs 13 and 7 vs 12 tool calls: with the bench family in its own module the
   answer is read from one file instead of being located inside a 9k-line one.
   That is a by-product of the split, not a claim I set out to test.
2. **Both sides exhibit the same doubt-flag.** Every final answer ends with the
   harness's own `⚠️ This figure did not come from a tool result of this turn`
   note on a count (789 on the branch, 85 on base). On the branch side 789 is
   the `wc -l` the probe itself ran, so the number is right and the flag is the
   harness's hedging, not a defect in the answer. I am recording it rather than
   quoting those answers as clean.

## What I did NOT do, and why

- **Did not take a1's work tree changes**: there were none to take (no
  `UNCOMMITTED.md`; both arms' work is committed on their branches).
- **Did not move the bench argparse block or split `build_parser`**: that is
  a second section with its own interface question; the package asked for one.
- **Did not raise any ceiling**: `build_parser` stays 2198; `cmd_bench` keeps
  its 391 in its new home.
- **Did not push, did not open a PR, did not add a worktree.**
- **Did not run a DELFIN real run myself**: the cage holds no model key. The
  three probes were made for me outside the cage and are judged above.
- **Did not re-test the harness's `Agent:`/second-`Co-Authored-By` trailer**:
  the commit path this environment wraps commits with adds both; every commit
  here carries the DELFIN agent account's single address on each
  `Co-Authored-By` line, same account number, and I left the harness's own
  behaviour alone rather than bypassing a check. **Measured on this branch**
  instead of assumed (`scratch/logs/lander-message-check.log`):

  ```
  squash_message refusal: ''
  coauthor lines: 1
  agent-label lines: 0
  ['Co-Authored-By: DELFIN-Agent (alias-qwen3.8-flash-next, alias-deepseek-v41-flash-booster) <330454853+…>']
  signers_refusal: ''
  ```

  That is `delfin.agent.swarm.land.squash_message` / `signers_refusal` run on
  this branch against `origin/main`: the message a squash merge publishes
  carries exactly one `Co-Authored-By` line, both models in its parentheses
  (the lander drops every trailer the commits carry and writes its own), no
  `Agent:` line, and an empty refusal. So the duplicate trailer on the commits
  is not the published text.
