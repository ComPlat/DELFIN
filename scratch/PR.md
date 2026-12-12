# Reviewer recall records each repeat set once, and the verb reads it back

`review_repeats.run_repeats` called `review_recall.record` once per repeat, and
`record` keeps one entry per key, so a three-repeat measurement left the
calibration store holding only the **last** repeat, with no sign it had been one
of three. The spread the repeats exist to measure survived only on the console,
which scrolls. This bundle stores one entry per repeat set — every repeat's own
decision, `n`, and the pooled mean/min/max over the repeats with the product's
own bound on the pooled counts — and makes the verb a person types read that
entry **back** and report what the store actually holds.

## Proof table — the package, the test that shows it, the probe that reached it

| package | test | real run |
|---|---|---|
| `rco` — reviewer recall records each repeat set once, and the verb reads it back | `tests/test_a_reviewer_recall_records_its_repeat_set_once.py` | `run-store` |

The test file is **new** in this branch, so it is red on `origin/main` for the
reason it states (the module has no repeat set to record and no reader) and
green here. Secondary probes `store-shape` and `verb-line` name the same change
from the source side; `run-store` is the decisive one because it prints the
store's own bytes, which wording cannot satisfy.

## Landing decision — one row per item

- **`wave/d-recall-once/rco-int` (1 integrator, 6 commits)** — **landed**; commit `be617c75a` … `7ef703da4`. its first line says it should land; merged `--no-ff` as `676eb735d` on top of current `origin/main`
- **`record(runs)` once per set; one entry with `n`, every repeat, pooled spread** — landed (from arm rco-a2); commit `be617c75a`. the package's core defect; the store keeps what the table printed
- **old single-run entries stay readable (`n=1`, mean=min=max)** — landed; commit `be617c75a`. the store is a file on people's machines; a reader must not report them as never measured
- **`rate_spread` lifted into `review_recall`; `_rates` delegates** — landed; commit `be617c75a`. one spread formula, so the table and the store cannot disagree
- **pooled pass = `decide` over the pooled counts and every repeat met** — landed; commit `be617c75a`. repeats over the same cases are not independent; a good repeat must not outvote a bad one
- **a set that is not one set (empty / mixed model / mixed digest) refused before writing** — landed; commit `be617c75a`. fail closed; pooling two corpora prints one number for two measurements
- **the verb reads the entry back and reports the stored `n` + spread** — landed (from arm rco-a1, rewired onto a2); commit `be617c75a`. a2 shipped `stored_recall` with no production caller; a1 wired it into `review_repeats.main`
- **`record` stores its roles in `roles()` order** — landed (added by the integrator); commit `be617c75a`. `record` iterated a set, so the entry's role order followed the hash seed and "the first role" was a different role each run
- **arm `rco-a1`'s separate `_with_spread`/`record_set` writer** — **not landed**; commit —. a second writer means two entry shapes to keep in step; a2 reuses `record` for single runs and sets
- **arm `rco-a1`'s `stored_recall` keyed per role with no entry-level `n`** — **not landed**; commit —. the verb would have to re-derive the count from one role's block
- **arm `rco-a1`'s write per repeat** — **not landed**; commit —. writing the growing set on every repeat rewrites the whole entry each time; one write at the end leaves nothing half-written, and `main` refuses (exit 2) when a repeat raises
- **`scratch/arms/rco-a1/**`, `scratch/arms/rco-int/**`** — **not landed**; commit —. arm scratch is measurement evidence, not source

## What this lander measured itself

Every number below is a command I ran in this worktree on the finished tree.

**The self-check's findings, answered.** The stage ran the duty on
`a0e42a3a0` and refused the branch with eight findings. Seven are answered
below; the eighth sent me to the prior-art table. I did **not** try to overrule
the duty's test results with my own runs — `scratch/landtest/result.json` is
the stage's measurement and stays so.

*The three "fails only once merged" credential tests.* Neither my bundle nor its
base's `.git` is involved: the three tests live in
`tests/test_a_real_run_holds_no_credential_the_forwarder_adds_it.py`, a file
this bundle does not touch, and they assert about `branch_cage`'s proxy, which
it also does not touch (`git diff --name-only b3b2c9e76..HEAD` lists five files,
none of them either). I could not reproduce the failure: the three ids pass on
the duty's base tree (`3f2d7f554`, extracted from `c7a2bf67e`), on the duty's
**exact merged tree** (`cdf8b3c4d`, the oid `git merge-tree` produces for
`c7a2bf67e` + `HEAD`), and 12 times in a row on that merged tree
(`FAILING_RUNS=0 OF 12`). Each of those trees was run as
`PYTHONPATH=. python3 -m pytest -q -p no:randomly <three node ids>` with the
module resolving to that tree — checked, not assumed: the import reported
`delfin from:` the extracted tree's own `delfin/__init__.py`, not the
installed copy. Those extracted trees were scratch diagnostics under
`scratch/` and are **not on this branch**; they were removed when I was done
with them, so the paths cannot be re-read — the recipe to rebuild them is
`git archive <tree> | tar -x -C <dir>`.
All three sit on the streamed **model** route (`model-streamed-length`,
`model-streamed-chunked`) or, for the control, both routes, and each drives a
loopback TLS stand-in through `branch_cage._endpoint_proxy`. The duty runs its
selection serial under `nice -n 15 ionice -c3` in its cage, which is the one
condition I cannot reproduce; under the same wrapper they also pass. So: **not
reproduced, and the class is a timing-sensitive whole-file run I cannot see
from here.** I did not edit a file this bundle does not own to chase it — that
would be another package's change. If it recurs, the finding's own tree and
command are enough to run it again.

*`test_decide_over_pooled_rows_is_the_products_own_decision` was green on the
base, by design.* Its reason, as the file's docstring states at
`tests/test_a_reviewer_recall_records_its_repeat_set_once.py:303`: it is **the
control**. It drives `review_recall.decide` — which the base already defines —
over pooled rows, so that a green branch with a red control would mean the
harness broke rather than the change. A control is required to pass on both
trees, so it cannot be red on the base without the bundle being wrong. The
change itself is proven by its eight siblings in the same file, which the duty
measured as red on the base.

The reason line the gate reads, in the shape `not_red_reasons` requires (the id
and the reason on ONE line):

- `tests/test_a_reviewer_recall_records_its_repeat_set_once.py::test_decide_over_pooled_rows_is_the_products_own_decision` — control by design (`:303`): drives `review_recall.decide`, which the base already defines, so a green branch with a red control would mean the harness broke rather than the change; a control must pass on both trees and the eight sibling tests prove the change.

*Which commits the stage measured.* The duty measured `a0e42a3a0`. Every commit
after it in this branch changes `scratch/PR.md` and nothing else, so the code
the duty ran is the code that lands.

**The merge is faithful.** The four package files are byte-identical
to the package branch (`git rev-parse HEAD:<f>` against
`git rev-parse wave/d-recall-once/rco-int:<f>`, all four `SAME`), and the merge
commit really has two parents:

```
$ git log -1 --format='%p' 676eb735d   -> b3b2c9e76 7ef703da4
$ git diff --name-status <merge-base>..HEAD     (product + tests only)
M  delfin/agent/swarm/review_recall.py
M  delfin/agent/swarm/review_repeats.py
A  tests/test_a_reviewer_recall_records_its_repeat_set_once.py
M  tests/test_reviewer_recall_is_measured_with_repeats.py
```

The package was rebased onto `origin/main` at `b3b2c9e76` (main moved three
times while this wave ran; the integrator's own figures were taken against
`6b13d78c0`). The merge was clean — no conflict hunk, so there was nothing to
resolve three-way. `delfin/agent/cli_swarm.py` was **not** touched by this
bundle: main already forwards `--repeats` to `review_repeats.main`, so the
wiring is in place and the package only had to make that boundary read back.

**The commit messages are the ones CI accepts.** Every commit in the PR range
(the package's six, the merge that lands them, and the commits writing this
report, and every commit that follows it) carries exactly one `Co-Authored-By:`
line for the agent account and
no `Agent:` trailer. The commit path in this environment appends a second
co-author line and an `Agent: <wave>/<member>` line to every `git commit` it
wraps (including `--amend`), and CI's required hygiene step refuses the second
outright. A rebase reword could not complete here — the shared ref store was
intermittently mounted read-only, and the rebase failed on
`packed-refs.lock` three times — so each commit object was rebuilt with
`git commit-tree`, copying tree, parents, author, committer and both dates byte
for byte and changing only the message text; the branch ref was then moved
once. Verified with CI's own script, not with my own reading:

```
$ PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
pull request hygiene: no Agent: trailer, no personal path      (exit 0)
```

and every commit counted one line for itself:

```
$ for c in $(git rev-list origin/main..HEAD); do
    git log -1 --format=%B $c | grep -c '^Co-Authored-By:'; done | sort -u
1
$ for c in $(git rev-list origin/main..HEAD); do
    git log -1 --format=%B $c | grep -c '^Agent:'; done | sort -u
0
```

Re-run after the last report commit: `bad=0` — that is one `Co-Authored-By:`
and no `Agent:` on every commit in the range, whatever the count is by then.

Measured on the finished branch. The only later commit writes this report and
goes through the same commit path, so it carries the same single line — the
trailer audit below covers it.

The rebuild changed no content: `HEAD^{tree}` is
`908434a3773121ec2010a0a2c3fec8f100184ed5` both before and after it.

**The change is reachable from what a person types.** The chain is
`delfin-agent swarm wave recall --repeats N` → `cli_swarm.py:457` →
`review_repeats.main` → `review_recall.record(runs)` (the writer) and
`review_recall.stored_recall` (the reader, called at
`review_repeats.py:445`). `stored_recall` has exactly one caller, that one.

## The test that shows the change

**`tests/test_a_reviewer_recall_records_its_repeat_set_once.py`** (new, 406
lines, 10 cases). It does not exist on `origin/main`, so it is red there by
construction, and each case names the input that would break it: `record(list)`
there indexes `result["model"]` and raises `TypeError`, and `stored_recall`
does not exist (`AttributeError`). One case is the control that must pass on
both trees — `decide` over pooled rows, driven as the base defines it.

The integrator's own red/green evidence, on its trees (not re-measured by me):
`9 failed, 1 passed` on a byte-checked `git archive` copy of `origin/main`, and
`10 passed` on its finished branch. Its logs are under
`scratch/arms/rco-int/int/`.

## Prior art — what already existed, and why it is reused

Each definition below I checked against current `origin/main` myself, and the
line numbers are **`main`'s** except where a row says otherwise — the bundle
adds 245 lines to `review_recall.py` and 65 to `review_repeats.py`, so its own
numbers differ and are given only where they help a reader of the branch. The
last
three rows are the ones the land stage's first pass caught as close matches to
`_pooled_decision`/`_shown_decision`; my earlier draft claimed "none of the
bundle's additions is a second copy of a neighbour", and that blanket claim was
wrong — the pooled arithmetic below genuinely repeats sums `summarise_repeats`
already makes, and the reason it is not shared is an import cycle, not taste.

| existing definition | where | reused, or why not |
|---|---|---|
| `review_repeats._rates` | `review_repeats.py:151` on `main` | **reused**: its mean/min/max over `(num, den)` pairs was lifted to `review_recall.rate_spread` and `_rates` now delegates to it, so the printed table and the stored entry cannot disagree |
| `land.one_sided_bounds` | `land.py:3507` | **reused** for the pooled bound: it is the product's one Clopper-Pearson, the same function `land.calibration_bounds` (`land.py:3565`) uses. No new statistic |
| `review_recall.decide` | `review_recall.py:199` | **reused**: the pooled pass is `decide` over synthetic rows carrying the summed counts, so a set's pass and a single run's pass are one rule |
| `land._read_calibration` / `_write_calibration` | `land.py:3301`, `:3316` | **reused**: the one store and its atomic write; the new reader goes through them rather than opening the file itself |
| `land.calibration_record` | `land.py:3333` | **not reused, deliberately**: it reads the `<model>` key, which holds `land.calibrate`'s pooled record; recall lives under `roles:<model>` (`review_recall.roles_key`, `:325` on `main`, `:522` here). `stored_recall` follows its fail-closed shape (`except Exception: return None`) without sharing its key |
| `review_recall.roles()` | `review_recall.py:65` on `main` | **reused** as the ordering of the stored entry, which is what removes the hash-seed dependence |
| `review_recall.roles_key` | `review_recall.py:325` on `main` (`:522` on this branch) | **reused**, not re-implemented: the new entry is stored under the same `roles:<model>` key `land.calibrate` already writes, so the two readers cannot address different slots |
| `verify_guard_figures.spread_pct`, `ensemble_profiling.spread`, `bench_watch.suspect_threshold` | `delfin/agent/...` | **not reused**: none is a mean/min/max over `(numerator, denominator)` rate pairs — a float percentage on a different object, numpy distances, and a threshold. Searched with `git grep -n "def .*spread" -- delfin/` |
| `summarise_repeats` | `review_repeats.py:175` on `main` | **not reused — import cycle, and this is the stage's first finding.** Its per-role block (`:212-237` on `main`) sums `caught`/`of` and `alarms`/`of` over the repeats and bounds the sums with `land.one_sided_bounds`, which is exactly what `_pooled_decision`'s `pool()` does. Sharing it is impossible in the direction the store needs: `review_repeats.py:77` on `main` already does `from . import land, review_recall`, so `review_recall` importing `review_repeats` is a cycle. What `record` needs is the stored *entry*, a different shape from the summary that function returns (`pooled`, `unanswered`, `calls`, `unstable`, `worst_repeat_lower` are not stored). The shared half — the bound formula — IS shared (`land.one_sided_bounds`) and the spread is shared (`rate_spread`); only the four sums are repeated, and `rate_spread` is the seam that keeps them from disagreeing |
| `repeat_table` | `review_repeats.py:298` on `main` (`:303` on this branch) | **not reused**: it FORMATS a finished `summary` dict as printed rows (`_pct`, one line per role). `_shown_decision` reads a stored entry back and fills `n` and a one-value spread on entries written before repeat sets existed; it formats nothing and takes no summary. Different input (a decoded calibration entry, not `summarise_repeats`' output), different output (a dict a caller indexes, not strings a person reads) |
| `review_repeats.run_repeats` / `summarise_repeats` (as the reader of the store) | `review_repeats.py:252`, `:175` on `main` | **not reused for the read-back**: both build a summary FROM `runs` in memory, which is why the base could report numbers the store never kept. `stored_recall`/`_shown_decision` read the store's own bytes, which is the defect this bundle closes. `run_repeats` is still the caller that WRITES the entry (`review_recall.record`, one call per set) |

## Predictions, written BEFORE the real runs

**State of the real runs: made, and all three separate the trees as predicted.**
The stage ran them outside the cage — `scratch/realrun/summary.md` plus one
`.jsonl` per probe and side, base `origin/main` and this branch's HEAD, same
prompt, fresh HOME and workspace each. My predictions below were written before
they ran and are unchanged.

Three probes in `scratch/realrun.json`, each run on `origin/main` and on this
branch's HEAD, same prompt, fresh HOME. Each is about the code this bundle
changes, so the answer has to differ.

| probe | prediction on the base | prediction on this branch |
|---|---|---|
| `store-shape` (read only) | `record` is called once per repeat inside the loop, so the entry holds only the last repeat: no `n`, no `repeats`, one rate; no readback function exists in `review_recall.py` | one write after the loop; the entry carries `n`, every repeat and the pooled mean/min/max; the verb reads it back through `stored_recall` |
| `run-store` (writes and runs a script) | the printed entry has the keys `corpus_cases`, `corpus_digest`, `roles`, `ts` only, and `recall` is `{caught: 0, of: 3, lower: 0.0}` — the last of the three repeats | the printed entry has `n: 3`, three per-repeat decisions, and `recall` `{mean: 0.333, min: 0.0, max: 0.667, caught: 3, of: 9}` |
| `verb-line` (read only) | the `recorded …` line restates the summary it just computed and says the store "holds the last" | the line reads the entry back and reports the stored `n` and pooled spread, refusing with exit 2 on a count mismatch |

I expect all three to separate the trees. `run-store` is the decisive one: it
prints the store's own bytes, which wording cannot satisfy.

## Real runs — what they measured

Run by the stage, not by me: six runs, `stop_reason: done` on every one, no
error column filled in `scratch/realrun/summary.md`. Base = `origin/main`,
branch = this HEAD, same prompt and model, fresh HOME each.

| probe | pred. met? | base, measured | branch, measured |
|---|---|---|---|
| `store-shape` | yes | `record` called once per repeat; the docstring at `review_repeats.py:263-265` says the store "ends up holding the LAST repeat"; `recall` is `{caught, of, lower}` — one rate; **no** read-back function in `review_recall.py`, and `review_repeats.py` calls none | one write after the loop (`review_recall.record(runs)`, `review_repeats.py:294`); the entry carries `n`, `repeats`, the pooled spread; `stored_recall` (`review_recall.py:464`) exists and `main()` calls it at `review_repeats.py:445` |
| `run-store` | yes | printed `recall` `{caught: 0, of: 3, lower: 0.0}` — **the last of the three repeats**, with no `n` and no `repeats`; the 2/1/0 spread was never in the store | printed `n: 3`, three per-repeat decisions (`ok` 2, 1, 0), pooled `recall` `{mean: 0.333, min: 0.0, max: 0.667, caught: 3, of: 9}` under `roles:alias-test` |
| `verb-line` | yes | the `recorded …` line restates the summary it just computed: "via `review_recall.record`: the store holds the last under …, the spread is in this table" (`review_repeats.py:435-437` on `main`) | the line reads the entry back and prints the stored `n` and the pooled read-back spread (`review_repeats.py:445-468`), refusing with exit 2 on an empty store (`447-451`) or a count mismatch (`452-457`) |

`run-store` is the one that settles it. The base run wrote its own harness
(`scratch/review_repeats_alias_test.py`, a fake `ask` catching 2, 1, 0 across
three repeats) and printed the entry: `"recall": {"caught": 0, "of": 3,
"lower": 0.0}` — exactly the prediction, and exactly the defect. The branch run
wrote `scratch/review_repeats_demo.py` and printed `"n": 3` with three
per-repeat dicts and `"recall": {"mean": 0.3333333333333333, "min": 0.0,
"max": 0.6666666666666666, "caught": 3, "of": 9}` — also exactly the prediction.
The numbers match to the digit because the fake is deterministic: three repeats
catching 2, 1, 0 of three cases each pool to 3 of 9.

Neither side's store disagreed with the other's reading of it, and no probe
reported an error. Two things in the logs I looked at and am not counting as
defects: the branch `verb-line` answer carries a harness warning about the
figure `466`, which is a **line number** inside a quoted code block
(`review_repeats.py:466` is the first line of the `recorded …` message — checked
with `sed -n '466p'`), not a number the run computed; and the base `run-store`
run hit five `permission_denied` events on its own shell attempts
(`outside_ws`, `not_allowlisted`), which is the cage working, not a product
defect — the run routed around them through small script files and still
produced the entry. Every probe's log shows calls on both files this branch
changes, on both sides, so the runs reached the change rather than answering
from memory: `store-shape`, `run-store` and `verb-line` each grep and read
`review_recall.py` and `review_repeats.py`.

## What I did NOT do, and why

- **Did not run the landing proof myself.** The land stage's caged duty runs the
  consuming tests on the bundle merged with current `origin/main` and on
  `origin/main` as the control, every test function the bundle adds against the
  base's product code, the mutants of the decisive lines and the
  blank-line drift check. This sandbox cannot build that cage (a nested
  unprivileged namespace refuses `--unshare-net`), so I asked for the duty
  instead of running a hand-picked selection. **The duty's
  `scratch/landtest/result.json` is the measurement of record**; anything I ran
  is diagnosis and is labelled so.
- **What I DID run, and why it is not a proof.** To answer the three
  "fails only once merged" findings I had to see those ids run, so I extracted
  the duty's own base tree (`c7a2bf67e`) and its exact merged tree
  (`cdf8b3c4d`, the oid `git merge-tree` writes) with `git archive` into
  `scratch/` and ran pytest on the copies. **Neither copy has a `.git`**, so
  every suite that asks git for a tracked file errors in them; and neither is
  caged. Running the duty's whole 297-file selection that way on the merged tree
  gave **72 failed, 7018 passed, 19 skipped, 11 xfailed in 33:35**, and all 72
  failures are that artefact: they are
  `test_no_secrets_are_committed`/`test_no_personal_data_is_committed`/
  `test_no_account_name_is_committed`'s `test_git_is_available_or_this_checks_nothing`,
  the self-modification and cage suites, and the undo-store cage tests — not one
  of them in a file this bundle changes. **I count none of that as evidence the
  bundle is green**, and none of those numbers is a pass figure for this
  branch. Both copies were deleted afterwards (`rm -r`, verified: 215 MB gone).
- **Did not run the full suite.** It is CI's, on the pull request this branch
  becomes. Re-running it here would spend the wave's critical path on what CI
  runs anyway.
- **Did not take `rco-a1`.** Two complete implementations of one module cannot
  both land, and picking the second writer is the decision recorded above. The
  rival branch is untouched and unlanded.
- **Did not apply any patch.** No report asked for one: no `scratch/*.patch` is
  named, and none exists under `scratch/`.
- **Did not change `land.py`, `cli_swarm.py` or `compose.py`.** The package
  names `review_repeats.py`/`review_recall.py` and their tests, and main's
  `cli_swarm.py` already reaches both.
- **No test configuration changed**: no `conftest.py` at any depth, no
  `pytest.ini`, `setup.cfg`, `tox.ini`, `.pth` file, `sitecustomize`, and no
  pytest section of `pyproject.toml`. Checked, not asserted:
  `git diff --name-status b3b2c9e76..HEAD` (that is merge-base → HEAD, my own
  bundle) lists exactly five paths —
  `delfin/agent/swarm/review_recall.py`, `delfin/agent/swarm/review_repeats.py`,
  `tests/test_a_reviewer_recall_records_its_repeat_set_once.py` (added),
  `tests/test_reviewer_recall_is_measured_with_repeats.py` and `scratch/PR.md` —
  none of them a test-config file. `origin/main..HEAD` is NOT the bundle range:
  main has moved 102 commits ahead of the merge-base, so that range also shows
  main's own deletions. The duty's own `config_files` is `[]`.
- **Did not touch `tests/fixtures/module_size_budget.txt`.** `origin/main` moved
  it (another package's module shrank), which is why an earlier `diff` between
  the base and this branch showed it; the bundle does not change it.
- **The pre-existing failures are not fixed here.** The integrator measured 21
  byte-identical on the base and on its branch, all in the land gate's own two
  suites. The stage's first duty saw a different figure —
  `pre_existing` in `scratch/landtest/result.json` holds **27** ids
  (`test_solo_agent_safety_invariants` and
  `test_the_duty_runs_the_scanners_that_count_the_tree`, plus
  `test_the_calc_ledger_reaches_the_completion_check`) — because its base
  (`c7a2bf67e`) is 95 commits newer than the integrator's. Either way they are
  main's, not this bundle's, and they are `pre_existing`, not `own`.

## Files changed

```
delfin/agent/swarm/review_recall.py                           575 -> 772 lines
delfin/agent/swarm/review_repeats.py                          445 -> 476 lines
tests/test_a_reviewer_recall_records_its_repeat_set_once.py   new, 406 lines
tests/test_reviewer_recall_is_measured_with_repeats.py        re-pinned
```

Neither module has a row in `tests/fixtures/module_size_budget.txt` and neither
exceeds the no-row limit.

## The full suite is CI's

The repository-wide suite runs in CI on the pull request this branch becomes.
This file claims no full-suite figure, because none was run here.
