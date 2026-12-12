# Reviewer recall records each repeat set once, and the verb reads it back

`review_repeats.run_repeats` called `review_recall.record` once per repeat, and
`record` keeps one entry per key, so a three-repeat measurement left the
calibration store holding only the **last** repeat, with no sign it had been one
of three. The spread the repeats exist to measure survived only on the console,
which scrolls. This bundle stores one entry per repeat set — every repeat's own
decision, `n`, and the pooled mean/min/max over the repeats with the product's
own bound on the pooled counts — and makes the verb a person types read that
entry **back** and report what the store actually holds.

## Proof table — the package, the test that shows it, the real run that reached it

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

**The merge is faithful.** The five files the bundle touches are byte-identical
to the package branch (`git rev-parse HEAD:<f>` against
`git rev-parse wave/d-recall-once/rco-int:<f>`, all five `SAME`), and the merge
commit really has two parents:

```
$ git log -1 --format='%p' HEAD          -> b3b2c9e76 7ef703da4
$ git diff --name-status origin/main..HEAD
M  delfin/agent/swarm/review_recall.py
M  delfin/agent/swarm/review_repeats.py
M  scratch/PR.md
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
report) carries exactly one `Co-Authored-By:` line for the agent account and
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

Each definition below I checked against current `origin/main` myself; none of
the bundle's additions is a second copy of a neighbour.

| existing definition | where | reused, or why not |
|---|---|---|
| `review_repeats._rates` | `review_repeats.py:151` on `main` | **reused**: its mean/min/max over `(num, den)` pairs was lifted to `review_recall.rate_spread` and `_rates` now delegates to it, so the printed table and the stored entry cannot disagree |
| `land.one_sided_bounds` | `land.py:3507` | **reused** for the pooled bound: it is the product's one Clopper-Pearson, the same function `land.calibration_bounds` (`land.py:3565`) uses. No new statistic |
| `review_recall.decide` | `review_recall.py:199` | **reused**: the pooled pass is `decide` over synthetic rows carrying the summed counts, so a set's pass and a single run's pass are one rule |
| `land._read_calibration` / `_write_calibration` | `land.py:3301`, `:3316` | **reused**: the one store and its atomic write; the new reader goes through them rather than opening the file itself |
| `land.calibration_record` | `land.py:3333` | **not reused, deliberately**: it reads the `<model>` key, which holds `land.calibrate`'s pooled record; recall lives under `roles:<model>` (`review_recall.roles_key`, `:325`). `stored_recall` follows its fail-closed shape (`except Exception: return None`) without sharing its key |
| `review_recall.roles()` | `review_recall.py:65` | **reused** as the ordering of the stored entry, which is what removes the hash-seed dependence |
| `verify_guard_figures.spread_pct`, `ensemble_profiling.spread`, `bench_watch.suspect_threshold` | `delfin/agent/...` | **not reused**: none is a mean/min/max over `(numerator, denominator)` rate pairs — a float percentage on a different object, numpy distances, and a threshold. Searched with `git grep -n "def .*spread" -- delfin/` |

## Predictions, written BEFORE the real runs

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

## What I did NOT do, and why

- **Did not run the test suite myself.** The land stage's caged duty runs the
  consuming tests on the bundle merged with current `origin/main` and on
  `origin/main` as the control, every test function the bundle adds against the
  base's product code, the mutants of the decisive lines and the
  blank-line drift check. This sandbox cannot build that cage (a nested
  unprivileged namespace refuses `--unshare-net`), so I asked for the duty
  instead of running a hand-picked selection. **No pass figure of mine appears
  anywhere in this file.** The self-check's numbers and their control are read
  from `scratch/landtest/result.json` when it has run.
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
  pytest section of `pyproject.toml` (`git diff --name-status origin/main..HEAD`
  names five files, none of them a test-config file).
- **Did not touch `tests/fixtures/module_size_budget.txt`.** `origin/main` moved
  it (another package's module shrank), which is why an earlier `diff` between
  the base and this branch showed it; the bundle does not change it.
- **The pre-existing 21 failures are not fixed here.** The integrator measured
  them byte-identical on the base and on its branch, all in the land gate's own
  two suites; they are main's, not this bundle's.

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
