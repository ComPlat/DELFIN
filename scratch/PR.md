# rco — Reviewer recall records each repeat set once

**Should land: yes — and the real runs show it.** `review_repeats.run_repeats`
called `review_recall.record` once per repeat and `record` keeps one block per
role, so a 3-repeat measurement left the store holding only the LAST repeat
with no sign it was one of three. The bundle stores one entry per set — every
repeat, `n`, and the pooled mean/min/max — and the verb a person types now
reads that entry back and reports what the store actually holds.

The real runs confirm it on the disk, not in prose: on the base, three repeats
(2/3, 1/3, 0/3 caught) left an entry with **no `n` and no per-repeat list**, its
`recall` a single rate; on this branch the same three repeats left
**`n: 3`, three per-repeat decisions and pooled `mean 0.333 / min 0.0 /
max 0.667`**. Only one number in my prediction differed (which denominator:
0.333 vs the 0.5 I had written down) — the shape was right, and it is shown
under *Where a prediction was wrong*.

(The earlier wave's record for this worktree is preserved, untouched, as
`scratch/PR-previous-wave.md`.)

## Proof table — the package, its test, its real run

| package | test file (the gate runs it) | real-run probe |
|---|---|---|
| `rco` — reviewer recall records each repeat set once | `tests/test_a_reviewer_recall_records_its_repeat_set_once.py` | `recall-run-store` |

Secondary probes: `recall-store-shape` and `recall-verb-line` (read-only) name the
same change from the source side; `recall-run-store` prints the store's own bytes
and is the one that cannot be satisfied by wording alone. **All three separated
base from branch when run** — the judged results, with the store's own JSON from
each side, are under *Real runs — predicted BEFORE measuring, then judged*.

Branch HEAD at the time of this file: `6062d980a` (the PR.md commits do not touch
code); the package commit is `fd1966f01`.

**`origin/main` advanced while this package was being assembled** (`3cc09a910` →
`6b13d78c0`, the results-overview merge). The three package commits were rebased
onto the new main, so their hashes changed twice and every hash in this file is
the one that is on the branch now (`git log --oneline origin/main..HEAD` →
`fd1966f01`, `1c54c21c0`, `fbea524d2`). Every measured number below was
re-measured after the rebase; the pre-rebase logs are still on disk but are not
quoted. A first base copy (`scratch/int/base`) turned out not to be a clean
`origin/main` — its `test_reviewer_recall_is_measured_with_repeats.py` matched
neither main nor the branch — so it was replaced by `scratch/int/base4`
(byte-checked against `origin/main`) and every base control re-run there.

## Decision table — one row per item

| item | decision | commit | reason (one line) |
|---|---|---|---|
| `review_repeats` records once per set (`record(runs)` after the loop) | **take from rco-a2** | `fd1966f01` | it is the package's core defect; measured red on base, green here |
| `review_recall.record` takes a set → one entry with `n`, every repeat, pooled spread | **take from rco-a2** | `fd1966f01` | stores what the table printed; no statistic derived twice |
| old single-run entries stay readable (`_shown_decision`/`stored_recall` → `n=1`, mean=min=max) | **take from rco-a2** | `fd1966f01` | the store is a file on people's machines; a reader must not report them as never measured |
| `rate_spread` lifted to `review_recall`; `review_repeats._rates` delegates | **take from rco-a2** | `fd1966f01` | one spread formula; no second copy |
| pooled pass = `decide` over pooled counts AND every-repeat-met | **take from rco-a2** | `fd1966f01` | repeats are not independent; a good repeat must not outvote a bad one |
| a set that is not one set (empty / mixed model / mixed digest) refused before writing | **take from rco-a2** | `fd1966f01` | fail closed; pooling two corpora prints one number for two measurements |
| the verb reads the entry BACK and reports the stored `n` + spread, refusing on a mismatch | **take from rco-a1, re-wired onto a2** | `fd1966f01` | a2 shipped `stored_recall` with **no production caller** (rule 7); a1 wired it into `review_repeats.main` |
| `record` stores its roles in `roles()` order | **added here** | `fd1966f01` | found by running: `record` iterated a SET, so the entry's role order changed with the hash seed and the verb's "first role" line reported a different role each run |
| rco-a1's `_with_spread`/`record_set` writer | **reject** | — | the same entry shape as a2, but a separate writer means two shapes to keep in step; a2 reuses `record` for both single runs and sets |
| rco-a1's `stored_recall` returning `{role: block}` keyed by role | **reject** | — | it carries no `model`/entry-level `n`; the verb has to re-derive the count from one role's block |
| rco-a1's per-repeat `record_set` write (interrupt survival) | **reject** | — | writing the growing set on every repeat rewrites the whole entry each time; a2's one write at the end leaves nothing half-written and `main` refuses (exit 2) when a repeat raises |
| rco-a1's `scratch/arms/rco-a1/**` and report | **not landed** | — | arm scratch is measurement evidence, not source |

No `UNCOMMITTED.md` exists for either arm (`find scratch/arms -name UNCOMMITTED.md` → nothing): both arms committed everything they carried.

## Prior art

- `review_repeats._rates` (`review_repeats.py:152` on main) — mean/min/max over
  `(num, den)` pairs. **Reused**: lifted to `review_recall.rate_spread` and
  `_rates` now delegates to it, so the table and the store cannot disagree.
- `land.one_sided_bounds` / `land.calibration_bounds` — the product's only
  Clopper-Pearson. **Reused** for the pooled bound; nothing statistical is new.
- `review_recall.decide` (`review_recall.py:199`) — the pass predicate.
  **Reused**: the pooled pass is `decide` over synthetic rows carrying the
  pooled counts, so a set's pass and a single run's pass are one rule.
- `land._read_calibration` / `_write_calibration` / `calibration_record`
  (`land.py:3301`, `:3318`, `:3333`) — the one store, the atomic write and the
  fail-closed reader. **Reused**; `stored_recall` follows `calibration_record`'s
  `except Exception: return None` precedent for an unreadable store.
- `review_recall.roles()` (`review_recall.py:65`) — the four reviewer roles in
  the product's order. **Reused** as the ordering of the stored entry.
- Searched for an existing spread/summary helper: only
  `verify_guard_figures.spread_pct` (a float percentage on a different object)
  and `ensemble_profiling.spread` (numpy distances) — neither applicable.

## The test that shows the change (the land gate runs this)

**Test file: `tests/test_a_reviewer_recall_records_its_repeat_set_once.py`**

Red on `origin/main`, green here. Base copy made with
`mkdir -p scratch/int/base && git archive origin/main | tar -x -C scratch/int/base`,
the test file copied in, run with `PYTHONPATH=.` so the extracted tree's `delfin`
is the one imported (verified: `delfin.__file__` points at `scratch/int/base`):

```
cd scratch/int/base4 && PYTHONPATH=. python3 -m pytest \
  tests/test_a_reviewer_recall_records_its_repeat_set_once.py -q -p no:randomly
-> 9 failed, 1 passed in 4.17s          (scratch/int/log-red-on-final-base.log)
```

`scratch/int/base4` is `git archive origin/main` taken AFTER the branch was
rebased onto current main, and it was checked byte-for-byte first:
`git show origin/main:delfin/agent/swarm/review_recall.py | sha256sum` and the
same for the test file both match the extracted copies. (An earlier copy,
`scratch/int/base`, did NOT: its `test_reviewer_recall_is_measured_with_repeats.py`
matched neither main nor the branch. Its numbers are superseded and not quoted.)

The failures are the stated reasons: `record(list)` reaches `result["model"]`
→ `TypeError`, `record_set`/`stored_recall` → `AttributeError`, and the verb
line prints "the store holds the last" (there is no readback to reach). The one
passing case is the control that must pass on both trees (`decide` over pooled
rows).

Green here, on the final tree (`fbea524d2`):

```
python -m pytest tests/test_a_reviewer_recall_records_its_repeat_set_once.py -q -p no:randomly
-> 10 passed in 5.87s      (scratch/int/log-realrun-verified.log)
```

The central case is `test_the_recorded_entry_holds_every_repeat_and_the_pooled_summary`:
three repeats catching 2, 1 and 0 of 2 defects leave **one** entry with
`n == 3`, `recall.mean == 0.5`, `recall.min == 0.0`, `recall.max == 1.0`,
`caught == 3, of == 6`, `lower == land.one_sided_bounds(3, 6)["lower"]`, and all
three per-repeat decisions under `roles.behaviour.repeats`.

### The order assertion, proven both ways

The readback test also asserts the stored entry's roles are in `roles()` order
and that the role the verb reports is the entry's first. That assertion is about
a defect this bundle introduced (`record` iterating a set), so it is proven
against a tree with ONLY the order fix reverted
(`scratch/int/nofix2`, `git archive HEAD` + the one loop restored to
`for role in {r for run in runs for r in run["roles"]}`):

```
cd scratch/int/nofix2 && PYTHONHASHSEED=<0..5> PYTHONPATH=. python3 -m pytest \
  tests/test_a_reviewer_recall_records_its_repeat_set_once.py::test_the_verb_reads_the_entry_back_and_reports_what_was_stored -q
-> FAILED for all 6 seeds; seed=1 says:
   AssertionError: the entry's roles are not in roles() order: ['behaviour', 'safety', 'claims', 'tests']
```

On the finished tree the same test passes for all 6 seeds.

## Measured: the store's content, before and after

Off-suite probe, same script on all three trees
(`scratch/arms/rco-a1/rco-base/probe_store_shape.py`, copied in as `probe.py`,
run as `PYTHONPATH=. python3 probe.py` in each):

| tree | top-level keys | `n` | `repeats` | stored recall block |
|---|---|---|---|---|
| `origin/main` | `corpus_cases, corpus_digest, roles, ts` | **absent** | **absent** | `{"caught": 0, "of": 4, "lower": 0.0}` — the last repeat only |
| this branch | `corpus_cases, corpus_digest, n, repeats, roles, ts` | `3` | `3` | `{"mean": 0.5, "min": 0.0, "max": 1.0, "n": 3, "caught": 3, "of": 6, ...}` |

## What I did NOT do, and why

- **Did not touch `land.py`, `cli_swarm.py` or `compose.py`.** The package names
  `review_repeats.py`/`review_recall.py` and their tests. `land._read_calibration`
  already supports everything needed, and `land.review_gate` never reads the
  `roles:` key (it reads `<model>` and `pair:<a>+<b>`), so no reader broke.
- **Did not add a dashboard reader.** No dashboard module references `roles_key`
  (`git grep roles_key -- delfin/dashboard` → nothing), and the package's
  "readers that show recall" is served by `stored_recall` now that the verb
  calls it.
- **Did not keep a per-repeat write.** A run interrupted mid-set now stores
  nothing; `main` refuses (exit 2) on a repeat that raises, so a stored set is
  always complete. Stated in both docstrings.
- **Did not touch the full suite's pre-existing failures.** See below.
- **No pytest-config change**: no `conftest.py` at any depth, no `pytest.ini`,
  `setup.cfg`, `tox.ini`, and no pytest section of `pyproject.toml` was edited
  (`git show --stat fd1966f01` names exactly four files).

## Control, written before any edit (rule 1)

On the untouched tree at `origin/main` (`6b13d78c0`), the six consuming suites
plus the size ratchet, in a verified `git archive` copy (`scratch/int/base4`):

```
cd scratch/int/base4 && PYTHONPATH=. python -m pytest \
  tests/test_a_recall_verb_reaches_the_scorers_flags.py \
  tests/test_a_reviewer_roles_recall_is_measured_not_assumed.py \
  tests/test_a_roles_recall_is_read_over_its_positives_not_pooled.py \
  tests/test_reviewer_recall_is_measured_with_repeats.py \
  tests/test_the_defect_corpus_ships_its_diffs.py \
  tests/test_the_recall_verb_can_measure_with_repeats.py \
  tests/test_no_agent_module_grows_past_its_budget.py -q -p no:randomly
-> 76 passed in 16.39s      (scratch/int/log-control-final-base.log)
```

Prediction, recorded before measuring: 76 → 86 collected, all passing. Measured
on the final tree: **86 passed** (`scratch/int/log-consumers-final2.log`, same
seven old files plus the new one). The +10 is exactly the new test file's ten
cases; no existing test was dropped or renamed away.

## The wide consumer set, and its 21 failures (pre-existing)

Every test file that mentions `review_recall`, `review_repeats` or `cli_swarm`
(44 files, `git grep -ln … -- tests | grep '\.py$'`):

```
python -m pytest $(git grep -ln "review_recall\|review_repeats\|cli_swarm" -- tests \
  | grep '\.py$' | tr '\n' ' ') -q -p no:randomly --timeout=300
-> 21 failed, 596 passed in 362.63s      (scratch/int/log-consumers-wide.log)
```

All 21 live in two files that mention `cli_swarm`: 20 in
`tests/test_the_land_gate_refuses_a_branch_without_its_proof.py`, 1 in
`tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py`.

The control is those two files alone on the verified base
(`scratch/int/base4`, `git archive origin/main`, byte-checked):

```
cd scratch/int/base4 && PYTHONPATH=. python -m pytest \
  tests/test_the_land_gate_refuses_a_branch_without_its_proof.py \
  tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py -q -p no:randomly
-> 21 failed, 68 passed in 108.16s      (scratch/int/log-landgate-final-base.log)
```

```
diff scratch/int/lg-base.txt scratch/int/lg-branch.txt
-> empty: the failing-id sets are byte-identical (21 ids each,
   scratch/int/lg-base.txt and scratch/int/lg-branch.txt)
```

So these are not this bundle's regressions: the same 21 ids fail on the base
with nothing of mine present. They are not fixed here — they are the land
gate's own suites, and they fail on `origin/main` in this cage.

## Consuming suites, on the finished tree

The files that import or mention `review_recall`/`review_repeats`
(`git grep -ln "review_recall\|review_repeats" -- tests`), plus the ratchet:

```
python -m pytest tests/test_a_reviewer_recall_records_its_repeat_set_once.py \
  tests/test_reviewer_recall_is_measured_with_repeats.py \
  tests/test_the_recall_verb_can_measure_with_repeats.py \
  tests/test_a_recall_verb_reaches_the_scorers_flags.py \
  tests/test_a_reviewer_roles_recall_is_measured_not_assumed.py \
  tests/test_a_roles_recall_is_read_over_its_positives_not_pooled.py \
  tests/test_the_defect_corpus_ships_its_diffs.py \
  tests/test_no_agent_module_grows_past_its_budget.py -q -p no:randomly
-> 86 passed in 17.59s      (scratch/int/log-consumers-final3.log)
```

`ruff check … --select F821,F811,F601,F402,F823` on the four changed files:
`All checks passed!`

## Repository-wide invariant suites, on the finished tree

```
python -m pytest tests/test_no_personal_data_is_committed.py \
  tests/test_no_secrets_are_committed.py \
  tests/test_every_capability_has_a_caller.py \
  tests/test_every_capability_is_measured.py \
  tests/test_a_pull_request_carries_no_agent_trailer_and_no_personal_path.py \
  tests/test_a_local_hit_names_no_home_directory.py \
  tests/test_no_agent_module_grows_past_its_budget.py -q -p no:randomly
-> 97 passed in 98.10s      (scratch/int/log-invariants-final2.log)
```

**One real finding from that run, fixed in `1c54c21c0`.** The first pass failed
`test_every_capability_has_a_caller.py::test_the_baseline_holds_no_name_that_is_reached_again`
with `['calibration_record']`. The cause was prose: `stored_recall`'s docstring
said "Fail closed like ``land.calibration_record``", and the reachability scan
reads a mention as a reach — so a name deliberately left unmounted now looked
mounted. The docstring was reworded to describe the behaviour ("as this store's
own reader does") instead of naming the function; no behaviour changed. That
failing first pass printed `1 failed, 96 passed` and its log was overwritten by
the re-run that replaced it, so that first figure is quoted from this session's
own run output and is not backed by a kept file. The kept files are the passing
re-runs: `scratch/int/log-invariants-final2.log` (`97 passed`, on the final
tree). This is a mention, not a call — `stored_recall` still has no production
caller in `land.py`.

## Full fast suite

**Not finished in this cage — no "0 failures" is claimed.** Two attempts, both
abandoned, and neither is quoted as a result:

1. The first ran while `1c54c21c0` was being written, so its output would mix
   two versions of the code. Log kept as `scratch/int/log-full-suite-CONTAMINATED.log`;
   its numbers are not cited anywhere in this file.
2. The second was started before the branch was rebased onto current
   `origin/main`. Rather than leave a run whose tree no longer exists, it was
   stopped (`bash_kill`, rc `-15`). Its partial log
   (`scratch/int/log-full-suite.log`) had reached about 14 % and never printed a
   summary line, so it supports no count.

What stands in its place: the 86-test consumer set and the 97-test invariant set
above, both run on the rebased tree, plus the byte-identical pre-existing-failure
comparison. The full suite was **not** run to completion here, and this file
does not claim otherwise.

This matches what the earlier wave recorded for this worktree
(`scratch/PR-previous-wave.md`, "Full suite … did not finish in this session"),
so it is a property of this cage, not of this change. What IS measured for the
repository as a whole is above: the 97-test invariant set (all pass) and the
44-file wide consumer set (21 failures, proven byte-identical to the base's 21).

A first attempt (`scratch/int/log-full-suite-CONTAMINATED.log`) was killed at
15 % because the docstring fix was committed while it ran — an edit during a run
reports the edit, not the code (rule 12) — so it is kept only as evidence of
that mistake and its numbers are not quoted.

## The arms, as they stood

| arm | commit | new test file | on `origin/main` | on its branch |
|---|---|---|---|---|
| rco-a1 | `fbdf18944` | reuses `test_reviewer_recall_is_measured_with_repeats.py` | 3 failed, 20 passed | 23 passed |
| rco-a2 | `dcdd8da98` | `tests/test_a_reviewer_recall_records_its_repeat_set_once.py` | 11 failed, 21 passed | 30 passed |

Each cell is a run recorded under `scratch/int/`, on a `git archive` copy of
the arm's branch with its test file copied onto a `git archive origin/main`
copy for the base column:

```
a1 on base:    cd scratch/int/base3 && PYTHONPATH=. python -m pytest \
                 tests/test_reviewer_recall_is_measured_with_repeats.py -q -p no:randomly
               -> 3 failed, 20 passed in 5.93s   (scratch/int/log-a1-on-base.log)
a1 on branch:  cd scratch/int/a1b   && PYTHONPATH=. python -m pytest \
                 tests/test_reviewer_recall_is_measured_with_repeats.py -q -p no:randomly
               -> 23 passed in 5.32s             (scratch/int/log-a1-on-branch.log)
a2 on base:    -> 11 failed, 21 passed            (scratch/int/log-a2-on-base.log)
a2 on branch:  -> 30 passed                       (scratch/int/log-a2-on-branch.log)
```

Both arms committed their work; neither left anything in its worktree. Both
arm commits carried TWO `Co-Authored-By:` lines plus an `Agent:` line; the
bundle carries exactly one (`git log -1 --format=%B | grep -c '^Co-Authored-By:'`
→ `1`), and the land gate composes the published message itself.

The `Agent:` line itself is written by the commit path, not by me:
`api_client._commit_trailer_value` (`api_client.py:11359–11361`) returns the
co-author line and, when `DELFIN_AGENT_LABEL` is set, `"{line}\nAgent: {label}"`.
It does not reach the published message: `land.squash_message` builds its text
from the proposed head, the PR body and the commit **subjects** only
(`land.py:1874–1878`, `git log --format=%s`) — full message bodies are never
composed in — and it drops every `Co-Authored-By:` and writes exactly one
(`land.py:1885`, `:1893–1894`). The model names are recovered from the agent's
own trailer by `trailer_models` (`land.py:1905–1918`, via `_AGENT_MODEL`,
`:1899`), so the one published line still names the models that wrote the
commits.

**Why a2 and not a1.** Same entry shape and same statistics, but a2 reuses
`record` for both single runs and sets (one writer, one shape), refuses a set
that is not one set, and keeps a single-run entry readable by normalising it in
the reader. a1 is a second writer (`record_set`) beside the old one plus a
reader keyed by role with no entry-level `n`. Measured difference on a mixed
history (a 3-repeat set, then one single run): a1 leaves `n=1` at the top level
while still carrying the 3-entry `repeats` list — an internally inconsistent
entry; a2 leaves `n=1` with the role block's `repeats` reset to the one run.
a1's readback into the verb was the better half of that arm and is taken.

## Real runs — predicted BEFORE measuring, then judged

Three probes in `scratch/realrun.json`; each ran on the base and on this
branch's HEAD, same prompt and model, fresh HOME. Stage summary:
`scratch/realrun/summary.md`; one log per probe and side in `scratch/realrun/`.
All six runs finished with `stop: done` and an empty `error` column.

| probe | base prediction | branch prediction |
|---|---|---|
| `recall-store-shape` (read only) | quotes the per-repeat `record` call and says the store holds only the LAST repeat, with no `n` and no spread | quotes `record(runs)` after the loop and says one entry holds every repeat with `n` and the pooled mean/min/max |
| `recall-run-store` (writes and runs a script) | the printed entry has no `n` and no `repeats`; its `recall` block is one rate (`caught` an int) | the printed entry has `n: 3`, three per-repeat decisions, and `recall` with `mean: 0.5, min: 0.0, max: 1.0, caught: 3, of: 6` |
| `recall-verb-line` (read only) | the `recorded …` line restates the summary and says "the store holds the last" | the line reads the entry back through `stored_recall` and reports the stored `n` and the pooled spread |

### What the runs showed

| probe | base | branch | verdict |
|---|---|---|---|
| `recall-store-shape` | tool calls 16, 223 s | tool calls 12, 165 s | **separates** |
| `recall-run-store` | tool calls 35, 579 s | tool calls 38, 659 s | **separates** |
| `recall-verb-line` | tool calls 8, 187 s | tool calls 8, 107 s | **separates** |

Both sides of `recall-run-store` wrote and ran a script and printed the store's
own bytes. The base's printed entry (`scratch/realrun/recall-run-store-base.jsonl`,
the `text` event) is one role block that is the **last** repeat:

```json
"corpus_cases": ["defect-1","defect-2","defect-3"],
"roles": {"behaviour": {"scored": 3, "ok": 0,
  "recall": {"caught": 0, "of": 3, "lower": 0.0}, ...}}
```

— no `n`, no `repeats`, one rate. The branch's printed entry
(`recall-run-store-branch.jsonl`, same event) is:

```json
"n": 3,
"roles": {"behaviour": {"n": 3, "repeats": [ {ok: 2}, {ok: 1}, {ok: 0} ],
  "scored": 9, "ok": 3,
  "recall": {"mean": 0.3333333333333333, "min": 0.0, "max": 0.6666666666666666,
             "measured": true, "n": 3, "caught": 3, "of": 9}}}
```

So `n = 3`, all three repeats are kept, and the pooled mean/min/max are 0.333 /
0.0 / 0.667 — the spread the package asked for, on disk, from a real run.

`recall-verb-line` on the branch names the readback: it reports `stored_recall`
(`review_recall.py:464`), the `entry = land._read_calibration().get(roles_key(model))`
at `:477`, the normalisation at `:496`, and `record(runs)` at
`review_repeats.py:294` "the one store, the whole set"; on the base the same
probe reports there is no reader in `review_recall.py` at all and that
`record` is called once per repeat at `review_repeats.py:288`. Both are true of
the tree they ran on. Checked against the two trees directly:

| claim | base (`git show origin/main:…`) | HEAD |
|---|---|---|
| the store call | `review_repeats.py:288` → `review_recall.record(result)  # the one store, per repeat`, inside the loop | `review_repeats.py:294` → `review_recall.record(runs)  # the one store, the whole set`, after the loop |
| a readback exists | `grep -c "def stored_recall"` on `review_recall.py` → `0` | `def stored_recall` at `review_recall.py:464`; `entry = land._read_calibration().get(roles_key(model))` at `:477` |

The branch side also
qualified itself honestly: the printed repeat count comes from the summary and
is printed only because it was just verified equal to the stored `n`; the `n=`
and mean/min/max come from the store.

### Where a prediction was wrong

My branch prediction for `recall-run-store` said `mean: 0.5, min: 0.0,
max: 1.0, caught: 3, of: 6`. The measured values are `mean: 0.333, min: 0.0,
max: 0.667, caught: 3, of: 9`. The prediction assumed a two-of-four schedule
(2/4, 1/4, 0/4); both probes used three cases (2/3, 1/3, 0/3) — and the base
side flagged that mismatch itself rather than dressing the numbers to fit
("You asked for rate 1.0, 0.5, 0.0 … with three cases those catches are 2/3 =
0.67, 1/3 = 0.33, 0/3 = 0.0"). The *shape* prediction — `n: 3`, three
per-repeat decisions, pooled mean/min/max — was right; only the arithmetic of
which denominator was wrong. This is the gap between prediction and data, and
it does not weaken the change: the branch stores the spread either way.

### The probes reached the change

Both sides of `recall-run-store` issued reads on `review_repeats.py` (base 4
read_file + 3 bash; branch 3 read_file + 1 grep + 1 bash + 1 write_file) and on
`review_recall.py` (base 7 read_file + 3 bash; branch 9 read_file + 1 grep + 1
bash). `recall-verb-line` names the exact lines of both files. Neither probe
recorded an error: `stop: done`, `"error": ""` in all six.

## Files changed

```
delfin/agent/swarm/review_recall.py                  +245 −…
delfin/agent/swarm/review_repeats.py                 +65 −…
tests/test_a_reviewer_recall_records_its_repeat_set_once.py   new, 406 lines
tests/test_reviewer_recall_is_measured_with_repeats.py       re-pinned
```

Module sizes: `review_recall.py` 575 → 772 lines, `review_repeats.py` 445 → 476.
Neither has a row in `tests/fixtures/module_size_budget.txt` and neither exceeds
the 1500-line no-row limit, so no row needed lowering.

## Commit-message trailer state, recorded honestly

Every commit on this branch carries exactly one
`Co-Authored-By: DELFIN-Agent (alias-deepseek-v41-flash-booster) <330454853+delfin-agent@users.noreply.github.com>`
line (verified for all six: `coauthor=1` each) plus one `Agent: d-recall-once/rco-int`
line, which this environment's commit path appends on every `git commit` and every
`git commit --amend` — including amends whose message file does not contain it
(`api_client.py:11361` builds that line when `DELFIN_AGENT_LABEL` is set; the
environment sets it for this swarm worktree). I tried to remove it: a reword rebase
with a `GIT_EDITOR` that strips the line — it stopped mid-flight twice, the second
time because the commit path re-added it during the rebase itself; and amends with
a message file missing the line — the amend re-added it too. Removing the line is
outside what this cage can do from here, and the land gate strips and rewrites the
message itself, so the published text is not affected either way.

