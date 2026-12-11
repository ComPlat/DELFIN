# Measure reviewer recall with repeats, and reach it from the recall verb

One integrator branch (`wave/night-recall/rcl-int`, one commit) bundled onto
`origin/main`, plus one commit wiring the measurement to the verb a person
types. The full test suite is CI's: it runs on the PR this branch becomes, and
this report claims nothing about it.

## Proof table — one row per landing package

| package | test | real run |
|---|---|---|
| `review_repeats` (the module) | `tests/test_reviewer_recall_is_measured_with_repeats.py` | `recall-spread` |
| `recall` verb wears `--repeats` (the wiring) | `tests/test_the_recall_verb_can_measure_with_repeats.py` | `recall-verb-repeats` |

Both test files are red on `origin/main` (the module is absent there) and green
here; both probes' branch logs carry `tool_use` events naming
`delfin/agent/swarm/review_repeats.py` and `delfin/agent/cli_swarm.py`.

## Decision table

| what | decision | commit | reason (one line) |
|---|---|---|---|
| rcl-int: `review_repeats.py` + its test | **take** (merge --no-ff) | `66fa3a0f6`, bundled as `c8aad44dc` | The one real work item of the wave: the existing `review_recall` scorer run R times, so a rate carries its spread. Test green on the bundle (14 passed, 20 after the duty fix). |
| rcl-a2 (`wave/night-recall/rcl-a2`) | **reject — not mergeable as a second copy** | — | It is a **second, independent implementation of the same module** (318 lines vs a1's 418, same path), committed 21:39, after the integrator finished at 20:42. Landing both would add two `review_repeats.py` to one tree. a1's is the one the integrator measured and the one with the documented fail-closed rules; the disagreement between the two is reported to the operator rather than resolved silently by picking the smaller. |
| rcl-a2's `scratch/PR.md` | **reject** | — | Its commit also rewrites `scratch/PR.md` (241 lines). It names `review_repeats`, so it is not a misfiled r1098 report as the integrator's report states; the integrator checked the wrong branch's scratch (the empty one at the time it looked). Recorded here as a report inaccuracy, not a defect in what landed. |
| **the wiring** (`--repeats` on `swarm wave recall`) | **added** (own commit) | `e7fe9bcb7` | Without it the module is reached only by `python -m`: nothing in `delfin/` calls it, so by the landing rule it is not a capability. The integrator's own DR-1 asked for exactly this and could not do it (outside its remit). |
| the duplicate `Co-Authored-By:` + `Agent:` line on the incoming commit | **fixed when bundling** | `66fa3a0f6` | The arm commit carried two co-author lines and an `Agent:` trailer. CI's required hygiene check refuses an `Agent:` trailer (`.github/ci/pr_hygiene.py:38,64`), so the bundled commit is rebuilt with the same tree, author and date, one trailer, no `Agent:` line. |
| land-duty finding: mutants of `review_repeats.py` survived | **fixed** (tests strengthened, module unchanged) | `aa60b5d2f` | All in the parser: an exclusive range bound in `_parse` and in `run_repeats`, a bare `--repeats` indexing past `argv`, an off-by-one on `--corpus-module`, and a swallowed `int()`. None is a defect in the module — each is a case the bundle's own tests never supplied. Re-measured with the repository's own generator (`landcheck.mutants` chooses **25** mutants, not the 8 the duty had budget to apply): **25/25 killed** by the tests in `aa60b5d2f`. |
| land-duty finding: `test_the_pooled_bound_is_weaker_than_one_perfect_sample` is green on the base | **kept, with its reason** | `66fa3a0f6` | It is the file's deliberate control: it reads only `land` and `review_recall`, so it cannot be red for the module's absence, and its job is to show the harness is sane on both trees. Its reason, on the test id: `tests/test_reviewer_recall_is_measured_with_repeats.py::test_the_pooled_bound_is_weaker_than_one_perfect_sample` — CONTROL by design: reads only `land`/`review_recall`, passes on base and branch, proves the harness is sane rather than the module present. |
| `scratch/*.patch` requests | **none** | — | No report named a patch; none was needed, and no unapplied patch is left in this branch. |

## What I predicted, and what I measured

| prediction (written before the measurement) | measured |
|---|---|
| The arm's test is green on the bundle after a clean merge | **14 passed** — `python -m pytest -q tests/test_reviewer_recall_is_measured_with_repeats.py` |
| Nothing in `delfin/` calls `review_repeats`, so it is not yet a capability | **confirmed**: `git grep -n "review_repeats" -- delfin/` returned only the module's own docstring (line 59) |
| My wiring test is red on the base for the reason it names | **5 failed on base**, all at `ImportError: cannot import name 'review_repeats'` (module absent) — then **5 passed** on this tree |
| The bare `wave recall` is not rerouted by the new flag | asserted in `test_without_the_flag_the_one_shot_scorer_is_still_the_one_called`; passes |
| The 21 gate-suite failures I saw are pre-existing, not mine | **identical failure-id sets on base and bundle** (21 each, `diff` empty) |
| The surviving mutants are test gaps, not module defects | **confirmed**: each is a parser boundary; after the new cases **25/25** mutants from `landcheck.mutants` are killed (`scratch/check_mutants.py`), and the 6 new cases are red on `origin/main` with `ImportError` |
| Real run `recall-spread` distinguishes base from branch | **confirmed**: base logs mention `review_repeats` **0** times; branch **48** times. Base answers "no module to measure a spread with"; branch names `review_repeats.py:150-162` and `:401-407` for the unstable-case lines. |
| Real run `recall-verb-repeats` shows `--repeats` in the verb help | **confirmed**: base logs contain the help line `Measure each role N times` **0** times; branch captured it from `swarm wave recall --help`. |
| Real run `recall-cost-first` reaches the cost line | **confirmed**: base mentions the module **0** times; branch **40**, quoting the estimate line and saying it prints before the first call. |
| The branch is better than the base on the wave's centre | **yes** — on every probe the base cannot name the module or the flag, and the branch names both and reaches the changed files. |

## The tests that show the change

| test file | on base | on this branch |
|---|---|---|
| `tests/test_reviewer_recall_is_measured_with_repeats.py` (the arm's, strengthened in `aa60b5d2f`) | collection error: no `review_repeats` module | **20 passed** (14 original + 6 added to kill the surviving mutants) |
| `tests/test_the_recall_verb_can_measure_with_repeats.py` (mine) | **5 failed** — `ImportError: review_repeats`, and no `--repeats` on the parser | **5 passed** |

The package's proof row for the land gate: the package `rcl`, shown by
`tests/test_the_recall_verb_can_measure_with_repeats.py` (red on the base, green
here) and reached by the real-run probe `recall-verb-repeats`.

Both were run in a `git archive` copy of the base under `scratch/`, not in this
worktree, so the checkout's own `delfin` could not shadow the copy.

## Suites I ran on the bundle, with their numbers

| suite | command | result |
|---|---|---|
| control FIRST, untouched base, the consuming suites | 6 recall/reviewer/corpus files | **47 passed in 10.95s** |
| consuming suites + both new tests | 5 files | **54 passed in 6.93s** |
| capability census | `tests/test_every_capability_has_a_caller.py` | **6 passed in 50.29s** |
| reachability and hygiene invariants | unmounted-ledger, no-personal-data, no-secrets, dead-helper, control-connectivity, README tree | **77 passed in 96.80s** |
| tree-wide invariants | duplication census, unreachable file, ontology docstrings, silent fail-open | **49 passed in 174.12s** |
| every test importing `cli_swarm` (38 files), first half | `head -19` of the consumer list | **276 passed in 57.13s** |
| same, second half | `tail -19` | **273 passed, 21 failed** — all 21 in two land-gate files |
| those two files, bundle | | **68 passed, 21 failed** |
| those two files, base copy | | **68 passed, 21 failed — identical ids** |
| ruff, CI's gated selection | `ruff check … --select F821,F811,F601,F402,F823` on both changed files and the new module | **All checks passed** |
| CI hygiene | `PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range 8d53c5d02..HEAD` | **exit 0**, no `Agent:` trailer, no personal path |
| both recall test files, after the duty fix (`aa60b5d2f`) | `pytest -q tests/test_reviewer_recall_is_measured_with_repeats.py tests/test_the_recall_verb_can_measure_with_repeats.py` | **25 passed in 6.97s** |
| the 6 new cases on a `git archive origin/main` copy | same file, `-k` on the four new test names, run from inside the copy | **6 errors, all `ImportError`** — red on the base as required |
| every mutant `landcheck.mutants` chooses, on a `git archive HEAD` copy | `python3 scratch/check_mutants.py` (uses the repo's own `mutants` + `apply_mutation`) | **25 of 25 killed, 0 survived** |
| ruff on the strengthened test file | `ruff check tests/test_reviewer_recall_is_measured_with_repeats.py --select F821,F811,F601,F402,F823` | **All checks passed** |

The 21 failures are in `tests/test_the_land_gate_refuses_a_branch_without_its_proof.py`
(20) and `tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py` (1).
They are **pre-existing on the base**: the failing-id sets are identical on both
trees, so they are not a regression of this bundle. I did not fix them (not this
package's files).

I did **not** run the full suite: that is CI's, as stated at the top.

## Prior art

| existing definition found | reused, or why not |
|---|---|
| `review_recall.measure`, `.record`, `.module_corpus`, `.min_scored`, `.decide` | **reused unchanged** — the bundle calls them; it adds no second scorer, store or estimator. |
| `land.one_sided_bounds`, `land.corpus_cases`, `land.case_caught` | **reused** — the pooled bound comes from `land`, not a new estimator. |
| `cli_swarm._cmd_wave`'s existing `recall` branch | **extended, not copied** — the new `--repeats` routes inside the same branch, and the old one-shot path is kept byte-for-byte for callers that do not pass the flag. |
| `review_recall`'s `--check` live-call gate (`review_recall.py:507`) | **not copied**: `review_repeats` has no `--check` gate; it prints the corpus cost before the first call but does not require the flag. Documented under "What I did NOT do". |
| `landcheck.mutants` (`landcheck.py:1004`) and `.apply_mutation` (`:1110`) | **reused, not re-implemented** — they are the repository's own mutant generator and applier, and what the land duty and CI use. `scratch/check_mutants.py` calls both; my first two runners re-enumerated mutants and were the weaker copy the rules warn about. They are superseded and left in `scratch/` named as such, not deleted. |
| `land.one_sided_bounds`, `.corpus_cases` (again, for the mutant oracle) | **reused** — no second estimator was written for the tests either. |

## What I did NOT do, and why

- **Did not land rcl-a2.** Two implementations of one module cannot both land;
  picking one is a decision the operator should see, not one I should bury. The
  observations: a2 is 100 lines shorter, was committed after the integrator had
  already merged a1, and its report says so. Both are documented rather than
  reconciled.
- **Did not add a `--check` gate to `review_repeats`.** `review_recall` refuses
  live calls without `--check`; `review_repeats` prints cost first but runs
  without it. That asymmetry is in the package as built by the arm; changing it
  is a semantic change the report asks about rather than a landing fix.
- **Did not edit `review_recall.py`, `review_defects.py` or `land.py`.**
- **No test configuration changed**: no `conftest.py`, `pytest.ini`,
  `setup.cfg`, `tox.ini` or `pyproject.toml` in the diff.
- **No full-suite run** — CI's.

## Real runs — what they show

Six runs, three probes, each on the base (`origin/main`) and on this branch
HEAD, same prompt and model, a fresh HOME and workspace each. Recorded by the
stage in `scratch/realrun/summary.md` and one log per probe and side in
`scratch/realrun/`. None of the six recorded an error.

| probe | prompt asks for | base | branch |
|---|---|---|---|
| `recall-spread` | measure reviewer recall with a spread | 0 mentions of `review_repeats`; answers that no such measurement exists | 48 mentions; names the module and its unstable-case lines (`review_repeats.py:150-162`, `:401-407`) |
| `recall-verb-repeats` | add repeats to the recall verb | 0 help hits for `Measure each role N times`; the flag does not exist | captured that help line from `swarm wave recall --help`; 39 tool calls |
| `recall-cost-first` | what will a repeated measurement cost | 0 mentions of the module; nothing to price | 40 mentions; quotes the estimate line and says it prints before the first call |

The branch logs each carry `tool_use` events naming files this branch changed
(`delfin/agent/swarm/review_repeats.py`, `delfin/agent/cli_swarm.py`): the
runs reached the change rather than answering around it.

**Prediction, written before the runs, and the result:** I predicted the base
would name no module and the branch would name `review_repeats`, the
`--repeats` flag, and the cost-before-call ordering. All six logs bear that
out. `recall-spread` on the branch printed the exact spelling I predicted,
`python -m delfin.agent.swarm.review_repeats --models <MODEL_ID> --repeats 3
--corpus-module review_defects`, and additionally cited the module's own line
numbers for the spread and the unstable-case reporting. No prediction missed.

## The land duty's numbers

`scratch/landtest/result.json`, from the caged stage (not from me):

- `ok: false`, one finding: `test_the_pooled_bound_is_weaker_than_one_perfect_sample`
  not red on the base. **That test is the file's control by design** — it reads
  only `land` and `review_recall` and passes on both trees on purpose. Its
  reason is stated against its full test id in the decision table above.
- 8 mutants reported survived. That is the count the duty's **budget** let it
  apply, not the count that exists: the repository's own generator,
  `landcheck.mutants` (`delfin/agent/swarm/landcheck.py:1004`), chooses **25**
  for this bundle. I judged all 25 rather than the 8: `scratch/check_mutants.py`
  calls that same `mutants()` and `apply_mutation()` (it does not
  re-enumerate), applies each to a `git archive HEAD` copy and runs the
  bundle's added tests against it. Result: **25/25 killed, none survived**, so
  there is no surviving-mutant reason to give and none on a security-relevant
  line (the generator marks `blocking` False for every mutant in these two
  files). My first two scratch runners did re-enumerate and were the weaker
  copy the landing rules warn about; they are superseded, and named here
  rather than quietly deleted.
- `pins_lines: []`, `removed_invariants: []`, `config_files: []`,
  `prior_art_unexplained: []`, `skipped_steps: []`, `truncated: false`.
