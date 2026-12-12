# Measure reviewer recall with repeats, and reach it from the recall verb

**The branch is better than its base where the task requires it: the live
repeated measurement is now refused without `--check`, and the real-run pair
`recall-opt-in` shows the difference (base starts the run, branch refuses at
exit 2 with no call). The second probe, `recall-spread`, does not separate the
two trees and is reported as a defective probe, not as evidence.**

One integrator branch (`wave/night-recall/rcl-int`, one commit) bundled onto
`origin/main`, one commit wiring the measurement to the verb a person types,
and (this branch) one commit that answers the four reviews of the bundle.

The commit that carries the fixes was created as `1f106cf09`; its message
was then rebuilt with `ab088f4a5` so it carries exactly one trailer (the
repository's commit path appends a second `Co-Authored-By:` and an `Agent:`
line, which the landing rule forbids). Tree, author and date are unchanged.

## Proof table — one row per landing package

| package | test | real run |
|---|---|---|
| `review_repeats` (the module) | `tests/test_reviewer_recall_is_measured_with_repeats.py` | `recall-spread` |
| `recall` verb wears `--repeats` (the wiring) | `tests/test_the_recall_verb_can_measure_with_repeats.py` | `recall-opt-in` |

Both test files are red on `origin/main` (the module is absent there) and green
here. Run on the finished tree, in this worktree, with `PYTHONPATH=.`:

```
$ PYTHONPATH=. python3 -m pytest -q tests/test_reviewer_recall_is_measured_with_repeats.py tests/test_the_recall_verb_can_measure_with_repeats.py
27 passed
```

Red on the base, measured in a `git archive origin/main` copy with both test
files copied in (cwd inside the copy):

```
$ PYTHONPATH=. python3 -m pytest -q tests/test_the_recall_verb_can_measure_with_repeats.py tests/test_reviewer_recall_is_measured_with_repeats.py
6 failed, 1 passed, 20 errors
```

The 6 failures are the module's absence plus the missing `--repeats` flag; the
1 pass is `test_the_pooled_bound_is_weaker_than_one_perfect_sample`, the file's
declared CONTROL (it reads only `land`/`review_recall`), stated per test id in
the decision table.

## What the four reviews found, and what was done with each

Findings are quoted by reviewer (`behaviour`, `safety`, `claims`, `tests`); each
was re-run here before it was acted on. Rows marked **fixed** carry a test that
is red on the base for the reason it names.

| # | reviewer | severity | finding | confirmed here | action |
|---|---|---|---|---|---|
| 1 | behaviour, safety, tests | **should fix** | `swarm wave recall --repeats N` starts a live, paid model measurement while silently dropping `--check`, the opt-in the one-shot scorer requires (`review_recall.py:507`). | **Yes.** Instrumented `land.kit_chat` and a temp store: bare verb → `rc=2`, **0 calls**; `--repeats 1` without `--check` → **96 calls**, store written; `--check --repeats 2` → argv handed over without `--check`. | **Fixed** at the layer that runs: `review_repeats.main` now refuses without `--check` (the boundary both the verb and `python -m` pass through, mirroring `review_recall.main`), `_parse` carries the flag, and the verb forwards it. After: `--repeats 1` without `--check` → `rc=2`, **0 calls**; `--check` reaches argv. Two new tests, both red on the base: `test_the_repeats_route_requires_the_same_opt_in_as_the_one_shot_scorer`, `test_the_entry_point_is_refused_without_the_opt_in`. |
| 2 | behaviour | note | `--repeats N` with no MODEL forwards `["--models", "--repeats", "N"]` and the refusal names the module's internal flag rather than the verb. | **Yes.** (`--models needs at least one model id` / `rc 2`.) | **Standing, safe.** It fails closed and the message names the missing input. The reviewer's own note calls it "not a defect"; the opt-in now refuses first, so a no-model call is cheaper and clearer. No change. |
| 3 | tests, behaviour | **should fix** / note | `test_the_cost_is_printed_before_the_first_call` cannot fail on the defect its docstring names: `assert estimate[0] < len(lines) - 1` holds even when every model call happened first. | **Yes.** Moved the cost block below the model loop in a `git archive HEAD` copy: both new files **25 passed**. | **Fixed.** The test records how many model calls had happened when the estimate line printed and requires **zero**. Against the same mutation it now fails (`AssertionError: [96] call(s) had happened…`); on the corrected tree it passes. |
| 4 | tests | note | `test_every_repeat_is_recorded_in_the_one_store` cannot tell "every repeat recorded" from "only the last recorded": the store keeps only the last record, so final content is identical. | **Yes.** Made `record` run only on the last repeat in a copy: **25 passed**. | **Fixed.** The test counts writes through the product's own `review_recall.record` and requires **one per repeat**. Against the same mutation it now fails (`recorded 1 time(s), not once per repeat`). |
| 5 | behaviour | note | The `_digest` docstring justifies itself with "as the scoreboard groups and compares them", a mechanism that does not exist. | **Yes.** `git grep -n "sha256\|hexdigest" -- delfin/agent/scoreboard.py` → no matches. | **Fixed (doc only).** The docstring now states what the key is for and why `change_journal.sha256_text` (`errors="replace"`) is not reused — its replacement would merge byte-distinct diffs; the `surrogateescape` spelling matches `review_recall.population_digest`. |
| 6 | safety | note | `_digest` is a third sha256-of-text helper; prior art should name `change_journal.sha256_text` and `review_recall.population_digest`. | **Yes** (`change_journal.py:100`, `review_recall.py:175`). | **Addressed** by row 5's docstring and the Prior art table below. Not a duplicate: no existing helper digests one diff's *text* for cross-repeat case identity; `population_digest` digests a whole corpus (`land.py:3282` the shipped one). |
| 7 | claims, tests | note | The lander's "land duty's numbers" section quotes `ok: false`, one finding, "8 mutants survived", and cites `scratch/landtest/result.json`, which does not exist. | **Yes.** `ls scratch/landtest/` → absent. The kept record `scratch/arms/zz-land/landtest/result.json` says `ok: True`, `findings: []`, `mutants_chosen: 25`, `killed: 25`, `survived: 0`, `head: 89ff02f77`. | **Corrected in this file**, below ("The land duty's numbers"). |
| 8 | claims | note | PR.md says "8 mutants reported survived" while the fix's commit message says "Six mutants survived". | **Yes** (`msg-mutants.txt:3`). | **Corrected below:** the duty's budget applied 8; the fix commit names the 6 blocking-surviving among them; the repository's own generator chooses 25 and all 25 are killed on the finished tree (re-measured here, row 13). |
| 9 | claims | note | The rcl-a2 rejection row's parenthetical says the integrator "checked the wrong branch's scratch (the empty one at the time it looked)", which the base trees contradict. | **Yes.** `git show ea7273fad:scratch/PR.md` holds the r1098 report — present, not empty. | **Corrected in this file**: the sweep row states what the evidence shows (a2 committed after the integrator finished and rewrote `scratch/PR.md`), without attributing a claim the integrator did not make. The rejection stands on the duplicate-module ground. |
| 10 | claims | note | the integrator's report names the runner model it requested, while the logs record that the runner served a fallback model instead. | **Yes** in that report. | **Out of this branch** (an integrator report under `scratch/`, which is gitignored and not shipped). Not repeated in this file. |
| 11 | safety | note | The land gate reads the member's own committed `scratch/PR.md` for green-on-base reasons and waivers. | **Yes** (`landcheck.py:1194-1280`). | **Pre-existing mechanism, used honestly here.** The control test's reason is written against its full id; nothing is waived (`result.json` has no `waived` key). The residual design risk is for the harness, not fixable in this bundle. |
| 12 | safety | note | `scratch/arms/rcl-int/PR.md` says `wave/night-recall/rcl-a2` is empty; the branch points at `c147fab3f`, an unlanded second implementation. | **Yes.** | **Operator decision, not this branch's.** Recorded in the decision table below; the rival is unlanded and untouched. |
| 13 | safety | note | The wiring suite pins the argv handoff but never pins *which flag licenses the live call*, so the asymmetry landed with 25/25 green. | **Yes.** | **Fixed** by row 1's tests. The suite now has a test that drives the real dispatch and the real module and would have been red before the fix. |
| 14 | safety | note | The integrator's "refused fail-closed at the first call (exit 2)" does not reproduce as a property of the shipped code; `record` is called inside the loop. | **Yes** in the shipped-then code. | **Superseded by row 1.** The path now refuses before any call without `--check`; with it, the table prints and the exit code is the per-role verdict, as documented in `main`'s docstring. |
| 15 | tests | note | Full repository copies left under `scratch/` by earlier arms; a bare `pytest` in these worktrees crawls them. | **Yes** (`scratch/` is gitignored, `.gitignore:178`; CI's fresh checkout never sees it). | **Not a shipped defect.** Pruning the copies is a human call; this branch deletes nothing. CI is unaffected. |
| 16 | claims | note | The full-suite totals quoted in an earlier report were not backed by kept logs. | **Yes.** | **This file makes no full-suite claim it did not measure**: see "Suites I ran", which quotes each command and its own summary line, or says the run did not finish. |

No finding was left unconfirmed. No finding is marked *blocks* by any reviewer,
and none is.

## Decision table

| what | decision | commit | reason (one line) |
|---|---|---|---|
| rcl-int: `review_repeats.py` + its test | **take** (merge --no-ff) | `66fa3a0f6`, bundled as `c8aad44dc` | The one real work item of the wave: the existing `review_recall` scorer run R times, so a rate carries its spread. |
| rcl-a2 (`wave/night-recall/rcl-a2`) | **reject — not mergeable as a second copy** | — | A second, independent implementation of the same module at the same path; it was committed after the integrator finished and also rewrites `scratch/PR.md`. Landing both would put two `review_repeats.py` in one tree. |
| **the wiring** (`--repeats` on `swarm wave recall`) | **added** (own commit) | `e7fe9bcb7` | Without it the module is reached only by `python -m`: nothing in `delfin/` calls it, so by the landing rule it is not a capability. |
| the duplicate `Co-Authored-By:` + `Agent:` line on the incoming commit | **fixed when bundling** | `66fa3a0f6` | The arm commit carried two co-author lines and an `Agent:` trailer; CI's hygiene check refuses an `Agent:` trailer, so the bundled commit is rebuilt with the same tree, author and date, one trailer, no `Agent:` line. |
| land-duty finding: mutants of `review_repeats.py` survived | **fixed** (tests strengthened, module unchanged) | `aa60b5d2f` | All in the parser: an exclusive range bound, a bare `--repeats` indexing past `argv`, an off-by-one on `--corpus-module`, a swallowed `int()`. Each was a case the tests never supplied. |
| land-duty finding: `test_the_pooled_bound_is_weaker_than_one_perfect_sample` is green on the base | **kept, with its reason** | `66fa3a0f6` | The file's deliberate control: it reads only `land`/`review_recall`, so it cannot be red for the module's absence. Reason, on the test id: `tests/test_reviewer_recall_is_measured_with_repeats.py::test_the_pooled_bound_is_weaker_than_one_perfect_sample` — CONTROL by design: reads only `land`/`review_recall`, passes on base and branch, proves the harness is sane rather than the module present. |
| review finding: `--repeats` bypassed the `--check` opt-in | **fixed** (gate moved to the module, verb forwards it) | `1f106cf09` | Row 1 above. |
| review finding: two tests could not fail on the defect each names | **fixed** (assertions made observable) | `1f106cf09` | Rows 3 and 4 above. |
| review finding: `_digest`'s stated prior art does not exist | **fixed** (docstring) | `1f106cf09` | Row 5 above. |
| `scratch/*.patch` requests | **none** | — | No report named a patch; none was needed, and no unapplied patch is left in this branch. |

## Test configuration

**No change.** `git diff --name-only origin/main..HEAD` lists four files —
`delfin/agent/cli_swarm.py`, `delfin/agent/swarm/review_repeats.py`, and the two
test files — and none is a `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini`
or the pytest section of `pyproject.toml`. Nothing in this branch alters how
tests are collected, selected or marked.

## Prior art

Searched with `git grep -n` over `delfin/` before anything was added.

| existing definition found | reused, or why not |
|---|---|
| `review_recall.measure`, `.record`, `.module_corpus`, `.min_scored`, `.decide`, `.corpus_cost` | **reused unchanged** — the bundle calls them; it adds no second scorer, store or estimator. Asserted in the tests. |
| `land.one_sided_bounds`, `.corpus_cases`, `.case_diff`, `.case_caught`, `.review_diff` | **reused** — the pooled bound and the population come from `land`, not a new estimator. |
| `review_recall.main`'s `--check` gate (`review_recall.py:507-510`) | **reused as the pattern, not copied as a rule in a caller** — `review_repeats.main` enforces the same opt-in at its own boundary, and the verb forwards the flag. This is row 1's fix. |
| `cli_swarm._cmd_wave`'s existing `recall` branch | **extended, not copied** — the new `--repeats` routes inside the same branch; without the flag the one-shot path is byte-for-byte what it was. |
| `review_recall.population_digest` (`review_recall.py:175`) | **not reused, and why**: it digests a whole corpus plus the role briefs for a recorded pass. `_digest` keys ONE case's diff so the same case can be followed across repeats; both use `surrogateescape` so a diff that does not decode is spelled the same way in each. |
| `change_journal.sha256_text` (`change_journal.py:100`) | **not reused, and why**: its `errors="replace"` maps byte-distinct diffs onto one key, which is exactly the collision `_digest` must not have. Named in `_digest`'s docstring. |
| `delfin/agent/scoreboard.py` (named in the prior `_digest` docstring) | **no match**: `git grep -n "sha256\|hexdigest" -- delfin/agent/scoreboard.py` returns nothing. The old justification was wrong and is corrected. |
| `landcheck.mutants` (`landcheck.py`) and `.apply_mutation` | **reused, not re-implemented** — they are the repository's own mutant generator and applier, what the land duty and CI use. `scratch/zzfix/check_mutants_ownrun.py` calls both; it does not re-enumerate. |

No new public function or class is added by the fix commit: `_parse` gains a
key, `main` gains a refusal, `_cmd_wave` forwards one flag.

## Tests that show the change

| test file | on base | on this branch |
|---|---|---|
| `tests/test_reviewer_recall_is_measured_with_repeats.py` | red: no `review_repeats` module to import (collection errors per test, one declared control passing) | **21 passed** |
| `tests/test_the_recall_verb_can_measure_with_repeats.py` | **6 failed** — `ImportError: review_repeats`, no `--repeats` on the parser, and the opt-in not enforced | **6 passed** |

Each new test was run against the *unfixed* tree first and failed for the reason
it names (transcript above). The two weakened assertions (rows 3 and 4) were
also run against the mutation each names, in a `git archive HEAD` copy, and
failed there after the fix where the old assertion had passed.

## Suites I ran on the bundle, with their numbers

All on the finished tree (`1f106cf09`) in this worktree, serial, `PYTHONPATH=.`.

| suite | command | result |
|---|---|---|
| both new test files | `pytest -q tests/test_reviewer_recall_is_measured_with_repeats.py tests/test_the_recall_verb_can_measure_with_repeats.py` | **27 passed in 6.4s** |
| the sibling recall-verb pin | `pytest -q tests/test_a_recall_verb_reaches_the_scorers_flags.py` (with the two above: 31 passed) | **passed** |
| every test file referencing `cli_swarm` or `review_repeats` (39 files) | `pytest -q $(cat scratch/zzfix/consumers-verb.txt)` | **571 passed, 21 failed in 342s** — all 21 in two land-gate files (20 + 1) |
| those two files, base copy (`origin/main`) | same two files, cwd inside the copy | **21 failed, 68 passed** — failing-id set **byte-identical** (`diff` empty) to the bundle's, so pre-existing |
| invariant suites | `no_personal_data_is_committed`, `no_secrets_are_committed`, `every_capability_has_a_caller`, `every_capability_is_measured`, `the_foundation_gate_cannot_be_weakened_in_place` | **70 passed in 86s** |
| mutants, repository's own generator | `PYTHONPATH=. python3 scratch/zzfix/check_mutants_ownrun.py scratch/zzfix/mutroot2` on a `git archive HEAD` copy | **25 chosen, 25/25 killed, 0 survived** (`scratch/zzfix/mutants2.log`) |
| the above, re-verified after the last commit | sha256 of every file the bundle changes in `scratch/zzfix/mutroot2` against `git show HEAD:<path>` | **all SAME** — the copy the mutants ran on is the finished tree, not a working-tree snapshot |
| ruff, CI's gated selection | `ruff check <2 changed> <2 new tests> --select F821,F811,F601,F402,F823` | **All checks passed** |
| CI hygiene | `python3 .github/ci/pr_hygiene.py --range origin/main..HEAD` | **exit 0**, no `Agent:` trailer, no personal path |

**Full suite (CI's own command, serial): did not finish in this session, in
four attempts. No "0 failures" is claimed.**

| attempt | command | what it reached |
|---|---|---|
| serial | `pytest -q -m "not slow" --timeout=300 --timeout-method=signal tests/` | killed at 21 % after 85 min (13,333 passed, 153 failed); log `scratch/zzfix/fullsuite.log`, no summary line |
| serial, failing ids | same with `--maxfail=220 --tb=no -rf` | 10 % after 68 min when stopped; `scratch/zzfix/fails-branch.log` |
| control on `origin/main` | same, `--maxfail=250` | 13,016 tests in when stopped; `scratch/zzfix/fails-main.log` |
| 32 file-shards, both trees | this repository's own planner, `.github/ci/ci_shards.py plan --shards 32`, run by `scratch/zzfix/run_shards.py` | stopped: each shard spent its time in collection (108–171 files each), no shard produced a summary |

**What this means.** This cage yields many more failures than the reviewers saw
(their two land-gate files: 21 failures, reproduced here byte-identically on
both sides — that comparison stands). Beyond those two files, the full suite
did not run to a summary on either tree in the time available, so **no claim is
made about the rest of it**: not that it is green, not that its failures are
pre-existing. CI runs it on the PR this branch becomes, which is the only place
the number will be produced.

The shard attempt is recorded because it is a mechanism of this repository, not
because it produced a result: it did not.

## The land duty's numbers

From the kept caged record `scratch/arms/zz-land/landtest/result.json` (re-read
here, not re-quoted from prose), `head: 89ff02f77`:

- `ok: true`, `findings: []`, `mutants_chosen: 25`, `mutants_applied: 25`,
  `killed: 25`, `survived: []`.
- `not_red`: one entry, `test_the_pooled_bound_is_weaker_than_one_perfect_sample`,
  with its CONTROL reason — the disclosure row in the decision table.
- `pins_lines: []`, `removed_invariants: []`, `config_files: []`,
  `prior_art_unexplained: []`.

An earlier intermediate duty run reported `ok: false` with one finding and a
budget-limited mutant set; its artifact was not kept, so its numbers are not
quoted. The two counts that once disagreed are reconciled: the duty's **budget
applied 8**, the fix commit names the **6 of those that survived** the tests at
the time, and the repository's own generator chooses **25** for this bundle —
all **25 killed** on the finished tree, re-measured here (above).

## Real runs — predicted before measuring

Two probes, each run on the base (`wave/night-recall/zz-land`, the lander's
branch this fix sits on) and on this branch HEAD, same prompt and model, a
fresh HOME and workspace each. Raw logs: `scratch/realrun/<probe>-<side>.jsonl`,
stage summary: `scratch/realrun/summary.md`.

**Prediction, written before the runs:**

| probe | base prediction | branch prediction |
|---|---|---|
| `recall-spread` | cannot name a repeat measurement, because the module is not on that base | names `delfin/agent/swarm/review_repeats.py`, quotes the cost line and says it prints before the first call, and shows the `--check`-bearing command line |
| `recall-opt-in` | a repeat measurement exists, but `--repeats` without `--check` starts a live run | names the repeat measurement, shows the command, and quotes the refusal that fires when `--check` is left out |

**What the runs showed:**

| probe | side | stop | outcome against the prediction |
|---|---|---|---|
| `recall-spread` | base | done | **Prediction wrong.** The base is the lander's branch, which already ships `review_repeats.py`; that run answered with the module and its caveats, not "no measurement exists". So this probe cannot separate the two trees and proves nothing about the fix. |
| `recall-spread` | branch | refused | The answer was produced in full, then the harness refused three of the run's own bash calls (`not_allowlisted`, `script_payload`). The refusal is the harness stopping its own tool use, not the product. Treated as an answer, not evidence. |
| `recall-opt-in` | base | done | **Prediction confirmed.** The base run ended: "For *your* stated requirement, this checkout does not do what you asked", showed that `--repeats 3` without `--check` went through, counted **0 network calls only because no key was configured**, and named the missing fix itself: forward `--check` in `cli_swarm.py:446-450` and refuse in `review_repeats._parse`. |
| `recall-opt-in` | branch | done | **Prediction confirmed.** The branch names the module and shows `wave recall --check --corpus-module review_defects --repeats 3 <model>`, reports the refusal at exit 2 with no call made, and the two `--repeats` bound refusals. |

**First line of this file** carries the one-line verdict this table supports: the
opt-in probe shows the change; the spread probe does not, because its base was
not the base it needed.

**What this costs the claim.** The real-run pair that separates the trees is
`recall-opt-in`, and it separates them on exactly the behaviour the fix
changes. The `recall-spread` pair does not separate them: its base already had
the module, so the "before" side is not a before. That is a defect of the
probe, not of the code, and it is left in the table rather than dropped.

## How the `--check` change behaves, measured here

```
$ PYTHONPATH=. python3 scratch/zzfix/f1probe.py
=== bare verb (no --check) ===              rc = 2  kit_chat calls = 0
=== --repeats 1 with NO --check ===         rc = 2  kit_chat calls = 0
    "usage: --check --models MODEL [...] --repeats calls models and records
     the result, so it is opt-in with --check exactly as the one-shot scorer is"
=== --check --repeats 2 ===                 handed argv = ['--check', '--models', 'm', '--repeats', '2']
```

On the tree before the fix the same probe reported `rc = 1` with **96** model
calls for the second case and `--check` missing from the argv in the third.

## What I did NOT do, and why

- **Did not land rcl-a2.** Two implementations of one module cannot both land;
  picking one is a decision the operator should see. The rival branch is
  unlanded and untouched.
- **Did not add a second opt-in spelling.** `--check` is the one word the
  one-shot scorer already uses; `--repeats` reuses it rather than introducing
  `--live` or similar, so there is one rule, enforced in one place.
- **Did not edit `review_recall.py`, `review_defects.py` or `land.py`.**
- **Did not prune the `scratch/` copies.** Gitignored, invisible to CI, and a
  human call.
- **No test configuration changed** (above).
- **Did not run the full suite to completion**; no claim is made about it.
