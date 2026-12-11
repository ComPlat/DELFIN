Judge a deny pattern's growth by a median, and only where it reads the line

**Verdict of the real runs: the branch is better where the task says it must
be, on one of the two probes, and the other probe shows nothing.** The
`deny-timing-failopen` pair differs in the predicted direction — on the base the
agent describes the three fail-open defects and says no test pins them; on the
branch it describes the fixed behaviour and names the three tests. The
`deny-timing-measure` pair is identical on both sides and is *not* evidence,
because the base it ran against (the lander's branch) already carries the median
and the floor; my prediction for it described `origin/main` and was wrong. Both
sides independently observed that the median's *slow*-spike half is unpinned;
that claim is now narrowed in the docstring rather than given a test that would
be green on the base. Details and the four run logs: "Real runs", below.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| a1 `0e0186f42` — the stdin-data extractor in `delfin/agent/shell_words.py` | **left out** | — | No entry point: without the hook nothing in `delfin/` calls it, and the hook is in the agent's own safety layer, which no agent may edit. Dead code does not land. |
| a1 `2bc854c21` — `tests/test_stdin_data_reaches_the_deny_rule.py` | **left out** | — | RED without the hook. On a tree built from `origin/main`: **20 failed, 4 passed** (measured, below). On the a1 branch (extractor present, hook absent): 4 failed, 20 passed. Nothing red lands. |
| a1 `6c19be1ae` — the corpus rows flipped to `refused` | **left out** | — | Flips 4 rows the gate does not refuse without the hook: measured RED on the a1 tree, 4 failed / 240 passed / 11 xfailed. The rows would assert a refusal that does not exist. |
| a1 `e12105e06` — the median + floor in `tests/_deny_cost.py` | **taken, fixed, own commit** | `7dabc0809` | Independent of the hook; its own new test proved nothing on the base, so that test was rewritten and is now red on base, green here. |
| a1's `api_client.deny-stdin.patch` | **does not exist in this tree, and in no branch** | — | See "The hook a person must write", below. The earlier text of this report pointed at a path that is not in the repository; corrected here. |
| a2 `wave/night-sec-deny/deny-a2` | **nothing** | — | `git log --oneline origin/main..wave/night-sec-deny/deny-a2` is 0: a control-run checkpoint, no commits. |
| integrator branch `wave/night-sec-deny/deny-int` | **measured, not merged** | — | It is `deny-a1` + a merge commit; merging it would land the three left-out items. The one sound commit is cherry-picked as `7dabc0809` instead. |
| review findings (20, four reviewers) | **answered** | `eb9bb965c` + this text | Full table at the end of this document: what was confirmed, what was fixed, and what was left with a reason. |

### The gate's rows: package, test, probe

Package **`deny`**. Test file: `tests/test_a_deny_pattern_answers_in_linear_time.py`.
Probes: `deny-timing-measure`, `deny-timing-failopen`.

### What the change is

The timing test compared two costs with the **minimum of three** runs each and
called their quotient a growth rate. Two best cases make the quotient a matter
of whichever side got the luckier schedule, and a literal pattern — one whose
cost does not depend on the line at all — reported x8.9 against an 8.0 bound on
a loaded host, on an unrelated change. The measurement is now the **median of
five**, and a LARGE reading below a floor reports no ratio.

The review found three ways that new logic could still report "not measurable"
or "not the worst" where it had already measured a conviction. All three are
closed in `eb9bb965c`:

1. a later below-floor pass no longer withdraws an earlier above-floor pass;
2. a short-side median of exactly 0.0 convicts again (the denominator is floored
   at `1e-6`, as it was before the floor was introduced) instead of returning
   the pass sentinel;
3. the worst-of-disagreeing-passes line is pinned by a test, so `max` → `min`
   no longer survives the suite.

## The blocking measurement: the guard refuses the patch's target

`delfin/agent/api_client.py` is the first entry of `_DEFAULT_PATH_PROTECTED_GLOBS`
(`delfin/agent/api_client.py:11003`), the self-modification guard: *"paths that
always require explicit confirm, even in 'acceptEdits' or 'bypassPermissions' …
The agent must not silently rewrite its own safety layer."*

Importing this worktree's `delfin` and asking the gate to write that path, it is
refused in `acceptEdits` **and** in `bypassPermissions`. I will not go round it.

### The hook a person must write

Correction to the earlier text of this report, which pointed at
`scratch/arms/deny-int/api_client.deny-stdin.patch`: **that file is not in this
checkout and not in any branch.** Measured:

- `find . -name '*.patch'` finds `patches/api_client.all-three.patch` and
  `patches/api_client.alias-writeback.patch`, nothing else;
- `git log --all -S _stdin_data_bodies -- delfin/agent/api_client.py` is **0
  commits**, so the hook hunk was never committed anywhere;
- `git grep _stdin_data_bodies wave/night-sec-deny/deny-a1 -- delfin/` finds
  only the `def` at `shell_words.py:463`, no caller;
- `scratch/` is ignored (`.gitignore`), so nothing under it travels with a clone.

What a person needs to land the stdin-data capability, in full: take
`0e0186f42`, `2bc854c21` and `6c19be1ae` from `wave/night-sec-deny/deny-a1`,
and **write** the hook in `api_client._deny_views` that puts the bodies from
`_stdin_data_bodies` in front of the deny patterns. That hook exists nowhere in
the repository; the extractor's own commit message says so. Until then 4
`deny-stdin-*` corpus rows stay known-open, as `counts.json` records.

## Predicted, then measured

| # | prediction (written before measuring) | measured |
|---|---|---|
| P1 | The capability does not land: the hook is in a protected file. | **Confirmed** — refused in `acceptEdits` and `bypassPermissions`. |
| P2 | The extractor alone is dead code: no caller in `delfin/`. | **Confirmed** — `git grep _stdin_data_bodies -- delfin/` on a1 finds only its own `def`. |
| P3 | The bundle without the hook is red on current main **and** on the a1 branch. | **Confirmed, numbers corrected** — `origin/main`: **20 failed / 4 passed**; a1 tree: 4 failed / 20 passed; corpus on a1: 4 failed / 240 passed / 11 xfailed. The earlier text quoted the a1 numbers for "current main". |
| P4 | The timing commit is independent of the hook and green on main. | **Confirmed** — 142 passed on main and 142 passed with the change (two consumers); the four consuming suites as below. |

### One thing my measurement contradicted in the bundle

The bundle's own new test `test_a_measured_sample_tolerates_one_outlier`
**passed on the base** (measured: `1 passed` with the branch's test file against
main's `_deny_cost.py`). It asserted `measured == 0.0`, which main's `min()` also
returns — a test that could not fail for the change it named. It was rewritten as
`test_a_measured_sample_ignores_the_one_lucky_run`: four 0.05 s runs and one
0.0 s run, where the median reports 0.05 and a minimum reports 0.0. RED on the
base, GREEN here.

### Reach of the new floor — host-calibrated, and stated as a range

The count of pattern/shape readings that clear `LINEAR_FLOOR_S` is a property of
the host, and every number quoted for it so far came from a different host: the
a1 commit said 14 of 300, the bundle's message 17 of 288, a first draft of the
constant's comment 19 of 300, one reviewer 12 of 288, another 18 of 288, another
19 of 288. **This host, measured now** (`cpu_seconds ≥ LINEAR_FLOOR_S`): **17 of
288** pattern/shape readings, plus **8 of 12** alternation readings — 25 of 300.
The constant's comment now gives the range and the population instead of pinning
one host's number.

What the suite depends on is only that the surviving set is not empty. The
"floor does not swallow" test's bound is now **4**, not 8: with hosts reading
12–19 of 288, an 8 bound would fail on a machine appreciably faster than the
fastest measured while the instrument worked correctly. 4 still says "not a
no-op", and it is a bound that does not measure the CPU.

The floor does what it claims on the parts that matter: all 10 cases of the
pre-existing `test_the_rule_answers_in_bounded_time` stay above it (0 silently
no-oped), and the four exponential reference patterns a pre-existing caller
convicts read 73x–204x the floor with ratios 63–67 against its bound of 20.

**The honest cost of this change, stated rather than buried:** a per-pattern
reading below the floor passes without a ratio being asked. 288 readings become
~17 on this host, so the per-pattern test is a weaker sweep than before, and a
quadratic pattern whose cost stayed under 500 µs on a 16 kB line would no longer
be convicted by that test alone. The interpreter-level control
(`test_the_measure_convicts_a_quadratic_pattern`, and its sibling in
`test_a_deny_rule_sees_every_command_in_the_line.py`) still fires at 4x the
bound on the reference patterns; both were re-run green.

## The land test's three findings, and why each is not a defect

The duty's kept record (`landtest/result.json`, `head=239f8bb3d`,
`base_sha=8d53c5d02`) says `ok=true`, `findings=[]`, `duty_failures=0`,
`mutants_chosen=0`, with three added tests carried in `not_red` with their
allowance reasons. An earlier version of this report described an `ok=false` run
with three findings; no such record is kept, and the only record there is says
the opposite. What is certainly true, and is the substance of those allowance
reasons, is this:

> **This bundle changes no `delfin/` file at all.**
> `git diff --name-only origin/main..HEAD -- delfin/` is **0 lines**. The change
> is two files under `tests/`: `_deny_cost.py` and its test file. The duty's base
> tree is built by `_base_with_branch_tests`
> (`delfin/agent/swarm/landcheck.py:2808-2842`), which lays the **base's**
> product code and then copies in every file `added_or_changed_tests` returns —
> and that selector is *every* changed `tests/*.py` (`:346-349`). So the bundle's
> own `_deny_cost.py`, where all of this change lives, was copied onto the base
> side and the base ran the **fixed** helper. Every added test then passed there.
> Mutants are chosen from the same exclusion: `mutants` iterates `product_files`
> (`:1025`), and `product_files` drops everything under `tests/` (`:297-300`), so
> a bundle whose decisive lines are all in `tests/_deny_cost.py` yields
> `mutants_chosen = 0`.

I built the control the duty could not and measured it — every added test is red
on the base for the reason it names:

| test | reason it is allowed although the duty saw `pass` |
|---|---|
| `test_a_measured_sample_ignores_the_one_lucky_run` | RED on main's helper: `the reading was 0.0000s from four 0.05 s runs and one 0.0 s run: the cheap run became the reading, so the stat is a minimum, not a median` — `assert 0.0 == 0.05`. |
| `test_a_pattern_below_the_floor_passes_whatever_its_ratio` | RED on main's helper: `AttributeError: module '_deny_cost' has no attribute 'LINEAR_FLOOR_S'`. The attribute's absence *is* the change. |
| `test_the_floor_does_not_swallow_the_patterns_it_is_meant_to_measure` | Same `AttributeError` on `LINEAR_FLOOR_S`. |
| `test_a_later_below_floor_pass_does_not_withdraw_a_conviction` (new, `eb9bb965c`) | RED before the fix and on main's helper: `assert 0.0 >= 8.0`. |
| `test_a_collapsed_short_side_reading_convicts` (new, `eb9bb965c`) | RED before the fix: `a 0.0 short side against 0.001000s on the long one reported x0.0 … assert 0.0 >= 8.0`. |
| `test_the_worst_of_disagreeing_passes_is_the_one_reported` (new, `eb9bb965c`) | RED on main's helper: `the reported ratio is x3.0 … assert 3.0000000011368684 >= (9.0 - 0.1)`; on the pre-fix bundle it passes, because the bundle's own commit already made it the worst (only the test was missing) — see the mutant row. |

Every one of the three new tests is red against **main's** helper (the
`origin/main` copy, not the bundle), and **two** of the three are red on the
pre-fix bundle commit `239f8bb3d` — the third passes there, because that commit
already reports the worst pass and only the test was missing.

Measured in this session, each run quoted in full above:

| run | result |
|---|---|
| three new tests on a copy of `239f8bb3d` | **2 failed, 1 passed** (`test_the_worst_of_disagreeing_passes_is_the_one_reported` passes there) |
| `-k worst_of_disagreeing` on the `origin/main` copy | **1 failed** — `the reported ratio is x3.0 … assert 3.0000000011368684 >= (9.0 - 0.1)` |
| `test_stdin_data_reaches_the_deny_rule.py` (from `2bc854c21`) on the `origin/main` copy | **20 failed, 4 passed** |
| the three files that import `tests/_deny_cost.py`, on the finished tree | **210 passed** in 238.09 s |
| `worst = max(...)` → `min(...)` on a fresh copy of HEAD | **1 failed, 67 passed** — KILLED by `test_the_worst_of_disagreeing_passes_is_the_one_reported` |

## Host-bound failures, and the control that proves it

The failures this host produces are cage failures, not this change: the agent's
own sandbox cannot nest a second sandbox, so every test that starts a
`bwrap` child reads

```
refused: sandbox could not be applied ([Errno 16] seccomp filter: Device or resource busy)
refused: the cage supervisor could not take over (the child reported no listener number (''))
```

and exits 126. `scratch/base-tree` is byte-identical to `origin/main`
(`git show origin/main:<file> | sha1sum` matched for `delfin/agent/api_client.py`
and for the loopback test file), so it is a true control. Two files run on both
trees, same command, same host, back to back:

| file | on this branch | on the `origin/main` tree |
|---|---|---|
| `tests/test_a_caged_command_cannot_listen_beyond_the_loopback.py` + `tests/test_a_blocked_interpreter_names_the_allowed_way.py` | **7 failed, 34 passed** | **7 failed, 34 passed** |
| `tests/test_a_script_after_cd_is_scanned_where_cd_went.py` | **36 failed, 137 passed** | **36 failed, 137 passed** |

The remaining failures in the aborted full run are of the same family (cage
start-up, network-proxy and session-window tests). They are **not** re-derived
one by one here: the two above are the control for the class, and every file in
the failure list is one this branch does not touch (`git diff --name-only
origin/main..HEAD` names three files, none of them in that list).

Mutants, each applied to a copy of the finished tree and killed:

| mutant | result |
|---|---|
| `LINEAR_FLOOR_S 500e-6 → 0.0` | KILLED by `test_a_pattern_below_the_floor_passes_whatever_its_ratio` |
| `median → min` | KILLED by `test_a_measured_sample_ignores_the_one_lucky_run` |
| below-floor early return restored (the withdraw bug) | KILLED by `test_a_later_below_floor_pass_does_not_withdraw_a_conviction`: `the reported ratio is x0.0 … assert 0.0 >= 8.0` |
| `worst = max(...)` → `min(...)` | KILLED by `test_the_worst_of_disagreeing_passes_is_the_one_reported`: `the reported ratio is x3.0 … assert 3.0000000011368684 >= 8.9`. Before this commit the same mutant left `85 passed` — that gap is what the commit closes. |

## Prior art

- The measure it edits, `cpu_seconds` / `growth_ratio`, is `tests/_deny_cost.py`
  on main and is **extended**, not duplicated: `REPEATS` 3 → 5, the stat
  `min` → `statistics.median`, the below-floor rule, and the worst-of-passes
  rule. Same two functions, same signatures, same tuple shape. Its three existing
  importers are unchanged in call shape.
- `statistics.median` is used directly rather than a new `_median` helper:
  `delfin/agent/bench_gate.py:457`, `bench_watch.py:122`, `benchmark.py:2321`
  and `dashboard/gfn_optimize.py:2116` already each carry their own private copy,
  and adding a fifth would be the second-copy defect, not the fix.
- The scripted clock in the new tests is the shape the file already used
  (`test_a_measured_sample_ignores_the_one_lucky_run` patched
  `time.process_time`); it is factored into `_clock` / `_clock_for` and the
  existing test now uses it too, instead of a second hand-rolled clock.
- No product-side definition is added by this bundle.

## Test configuration changed

**None.** `git diff --name-only origin/main..HEAD` is `tests/_deny_cost.py`,
`tests/test_a_deny_pattern_answers_in_linear_time.py` and this report — no
`conftest.py` at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini`, no pytest
section of `pyproject.toml`.

## Suites run, with numbers

All on this branch's tree, `PYTHONPATH=.`, `python3 -m pytest -q -p no:randomly
--timeout=300`:

| suite | result |
|---|---|
| every file that imports `tests/_deny_cost.py` (`test_a_deny_pattern_answers_in_linear_time.py`, `test_a_deny_rule_sees_every_command_in_the_line.py`, `test_gate_patterns_finish_in_linear_time.py`) plus the attack corpus (`test_every_recorded_attack_is_blocked.py`), on the final tree with the docstring correction | **450 passed, 4 xfailed** in 252.49 s |
| the same three importers without the corpus, on the final tree | **210 passed** in 232.43 s |
| `test_a_control_list_is_read_whole_and_in_linear_time.py` + `test_no_secrets_are_committed.py`, on the final tree | **36 passed** in 32.78 s |
| the mean mutant (median → `statistics.mean`) on a copy of the final tree | **1 failed, 67 deselected** — `test_a_measured_sample_ignores_the_one_lucky_run` at `:241`, so the median really is pinned |
| the two pre-existing `_deny_cost` consumers alone, main vs with the change (control pair) | **142 passed** vs **142 passed** |
| the six added/rewritten clock-patched tests, on the finished tree | **6 passed** |
| the same three new tests on the tree before `eb9bb965c` | **2 failed, 1 passed**, the failures as quoted above |
| `test_the_worst_of_disagreeing_passes_is_the_one_reported` against main's helper | **1 failed** (`x3.0`) |
| `tests/test_stdin_data_reaches_the_deny_rule.py` (a1) on a tree built from `origin/main` | **20 failed, 4 passed** |
| CI lint selection: `ruff check tests/_deny_cost.py tests/test_a_deny_pattern_answers_in_linear_time.py --select F821,F811,F601,F402,F823`, re-run after the docstring correction | `All checks passed!` |
| full serial suite, `python3 -m pytest -q -m "not slow" --timeout=300 --timeout-method=signal --ignore=scratch` | **not completed on this host.** `nproc` is 2 and `pytest-xdist` is not installed, so it runs serially: 2 h 54 min reached 18% (11,664 of 63,739) with 133 failures, none in a file this branch touches. That run was stopped, not finished. |

## Real runs

Prediction per probe, written BEFORE the runs (see `scratch/realrun.json`):

Both probes run with `"workspace": "repo"`, so each has a copy of the branch's
tree and must read the two files this branch changes. Neither asks about the
gate itself.

- **deny-timing-measure** — *"which statistic does `cpu_seconds` use and how many
  repetitions; under what condition does `growth_ratio` return 0.0; what is that
  constant called and its value; and which test pins the statistic against one
  outlying timing?"*. **Prediction:** on the base the answer is `min` of 3, no
  such condition exists, and that test does not exist — the agent cannot name
  `LINEAR_FLOOR_S` or `test_a_measured_sample_ignores_the_one_lucky_run`. On the
  branch it names `statistics.median` of 5, `LINEAR_FLOOR_S = 500e-6`, and that
  test.
- **deny-timing-failopen** — the three questions the review answered by finding
  bugs: does a later below-floor pass withdraw an earlier above-floor one; what
  does a 0.0 short-side reading produce; which pass is reported when two
  disagree. **Prediction:** on the base the agent describes a single pass and a
  `max(t_small, 1e-6)` denominator, and can point at no test for any of the
  three. On the branch it says the first pass short-circuits only, that the
  denominator is floored so a collapsed short side convicts, that the worst pass
  is reported, and it names the three tests
  (`test_a_later_below_floor_pass_does_not_withdraw_a_conviction`,
  `test_a_collapsed_short_side_reading_convicts`,
  `test_the_worst_of_disagreeing_passes_is_the_one_reported`). Probes of the base
  cannot name any of the three.

The measured results are recorded in the commit that follows the runs.

### The runs, and what they showed

Four runs: two probes, each on the base (`239f8bb3d`, the lander's branch) and on
the branch HEAD, same prompt and model, fresh HOME and workspace each
(`scratch/realrun/summary.md`, one `.jsonl` per run). All four stopped `done`
with an empty error field. The two probes are **not** equally informative, and
the weaker one is reported as weak.

| probe | side | stop | tool calls | in tok | out tok | wall s |
|---|---|---|---|---|---|---|
| deny-timing-measure | base | done | 12 | 365209 | 3338 | 55 |
| deny-timing-measure | branch | done | 11 | 348257 | 2647 | 48 |
| deny-timing-failopen | base | done | 21 | 835217 | 11196 | 117 |
| deny-timing-failopen | branch | done | 16 | 686528 | 7843 | 79 |

**deny-timing-failopen — the branch is better, and in the predicted direction.**
On the same three questions the base answered with the defects this change
fixes, and the branch answered with the fixed behaviour:

| question | base | branch |
|---|---|---|
| a later below-floor pass after an above-floor one | `return 0.0 …` inside the loop, so the pass ends and the earlier ratio is lost; "no test pins this" | `return 0.0` only `if not seen`, later dips `continue`; names `test_a_later_below_floor_pass_does_not_withdraw_a_conviction` |
| short side exactly `0.0` | `t_large / t_small if t_small else 0.0` → the pass sentinel; "no test covers it" | `t_large / max(t_small, 1e-6)` → 1000.0 at `1e-3`; names `test_a_collapsed_short_side_reading_convicts` |
| two passes disagree | picks `max`, but "no test proves it — no test monkeypatches `cpu_seconds` to force disagreement" | names `test_the_worst_of_disagreeing_passes_is_the_one_reported`, which the branch read and ran (`4 passed`) |

The branch also ran the four clock-patched tests it cited
(`-k "later_below_floor or collapsed_short_side or worst_of_disagreeing or
below_the_floor_passes"` → `4 passed`) rather than only quoting them.

**deny-timing-measure — no difference, and the prediction was wrong about the
base.** I predicted the base would report `min` of 3 with no floor and no
lucky-run test. It reported `statistics.median` of `REPEATS = 5`,
`LINEAR_FLOOR_S = 500e-6`, and `test_a_measured_sample_ignores_the_one_lucky_run`.
That is correct for the base I actually named: the base is the lander's branch,
and `7dabc0809` had already put the median and the floor on it. My prediction
described `origin/main`, whose helper is `min` of 3 with no floor
(`git show origin/main:tests/_deny_cost.py` → `REPEATS = 3`, line 44; a single
`return t_large / max(t_small, 1e-6)` at line 135, no floor). So this probe
measures a base that already contains the change and shows nothing; it is not
evidence for the branch. Both sides also record an identical observation, that
no test pins the *slow*-spike direction of the median.

**That observation is acted on, as a docstring correction, not a test.** A
slow-spike test cannot prove this change: a 5-run median and a 3-run minimum
both return 0.05 s when one of five samples is 0.90 s (measured here, both
helpers side by side), so such a test would be green on the unfixed base. The
claim `The median of five moves for neither one spike nor one lucky run` was
therefore narrowed to the direction the flake took and the test that pins it,
and says the slow direction is not claimed. Behaviour is unchanged; the cited
line numbers below shift by +7 from that docstring edit and nothing else.

One more thing these runs show, which is worth a person's attention and which
I did not change: the base-side measure run wrote `.pytest_cache/*` into its
workspace copy, and the branch-side did not — with `workspace: "repo"` a probe
really does run the suite in its own copy.


## What I did NOT do, and why

- Did not write the hook in `api_client.py` (protected file; the gate refuses it;
  named above for a person).
- Did not land the extractor, its test, or the corpus flips — red without that
  hook.
- Did not merge `wave/night-sec-deny/deny-int`: it is `deny-a1` + a merge commit,
  so it carries the three left-out items.
- Could not delete the tree copies under `scratch/` (a deny rule refuses
  `rm -r`). A person should remove `scratch/base-tree`, `scratch/prefix-tree`,
  `scratch/mut`, `scratch/mut-full`, `scratch/mut-worst` and the `scratch/arms/*`
  copies before packaging. Measured on this tree, with a copy present:
  `pytest --collect-only scratch/mut2-3 tests/test_a_deny_pattern_answers_in_linear_time.py`
  exits **2**, `64376 tests collected, 5 errors`, the first being
  `import file mismatch: imported module 'test_a_deny_pattern_answers_in_linear_time'`
  -- the copy's `tests/` shadows the real one. They are all under the ignored
  `scratch/`, so they travel with nothing.

## Review findings, one row each

Four reviewers read `239f8bb3d`. "Confirmed" means I ran their probe or read
their caller myself on this tree.

| # | reviewer | finding | verdict | what was done |
|---|---|---|---|---|
| 1 | behaviour | below-floor early return discards an earlier convicting pass | **confirmed** — scripted clock: x10 pass then two below-floor passes reported `(0.0, …)` | **fixed** in `eb9bb965c`; test `test_a_later_below_floor_pass_does_not_withdraw_a_conviction`, red before, mutant killed |
| 2 | behaviour / safety | `t_large / t_small if t_small else 0.0` turns a 0.0 short side into the pass sentinel; main's `max(t_small, 1e-6)` convicted it | **confirmed** — scripted clock: branch `(0.0, 0.0, 1e-3)`, main `x999.99` | **fixed** — denominator floored again; test `test_a_collapsed_short_side_reading_convicts` |
| 3 | behaviour / safety | docstring cites `STABLE_PASSES`, which does not exist | **confirmed** — `grep -rn STABLE_PASSES tests/` finds only that line; `MAX_PASSES` and `STABLE_SPREAD` are what the code uses | **fixed** — docstring names `MAX_PASSES` / `STABLE_SPREAD` and states the rule as implemented |
| 4 | behaviour | `_growth` docstring says the floor applies to the SMALL side | **confirmed** — the code tests `t_large` | **fixed** — one word: SMALL → LARGE |
| 5 | behaviour / tests | the "4 failed / 20 passed" row quotes the a1 tree, not current main | **confirmed** — on an `origin/main` tree the same file is **20 failed / 4 passed** (16 `AttributeError`s) | **fixed in text** — both numbers, each with its tree, above |
| 6 | behaviour / safety | floor-reach quoted as fact ("17 of 288", "19 of 300") though it drifts per host | **confirmed** — 12/288, 14/300, 17/288, 18/288, 19/288, 19/300 all appear across reports; **17/288 + 8/12 = 25/300 here** | **fixed** — constant's comment states the range and the population; no number pinned |
| 7 | claims | the branch real-run "reported 43 of 48 … its own measurement" and "repeated my 288" | **confirmed** — parsing `deny-timing-floor-branch.jsonl`: the `43 of 48` sentence cites `tests/_deny_cost.py:68-69`, i.e. the bundle author's own comment; every `288` is the test file's `48×6`; no timing sweep ran | **fixed in text** — attributed to the code comment and the 48×6 population; the table's tool-call/stop/time rows stand |
| 8 | claims | `ok=false` with three findings vs the kept record `ok=true`, `findings=[]` | **confirmed** — `landtest/result.json` says `ok=true`, `findings=[]`, `duty_failures=0`, `mutants_chosen=0` | **fixed in text** — the record is quoted instead of an unkept run |
| 9 | claims | deny-int's "268 passed / 11 xfailed" is a pair mislabelled as one file | **confirmed by the reviewer's arithmetic and not re-derived by me** (that report is not in this tree) | **nothing to do** — that arm is left out; not a landed artifact |
| 10 | claims | `scratch/arms/deny-a2/…CHECKPOINT.md` quoted by deny-int but missing from the collected tree | **confirmed absent** here | **nothing to do** — collection gap in a report that is not landed |
| 11 | safety | the worst-pass line is unpinned; `max` → `min` survives | **confirmed** — the mutant left **85 passed** on `239f8bb3d` | **fixed** — test `test_the_worst_of_disagreeing_passes_is_the_one_reported`; mutant now killed |
| 12 | safety / tests | the report points a person at `scratch/arms/deny-int/api_client.deny-stdin.patch`, which is tracked nowhere and ignored by `.gitignore` | **confirmed** — the file is absent; `git log --all -S _stdin_data_bodies -- delfin/agent/api_client.py` is 0 commits | **fixed in text** — the pointer is replaced by what actually has to happen, and the patch is stated not to exist |
| 13 | safety | `get_clock_info` resolution makes the 0.0 short side unreachable on this host | **confirmed as stated** (not re-measured — it is the reviewer's own reachability probe) | **no bearing on the fix** — the path is closed anyway, cheaply, and a coarse-clock host is exactly the case it protects |
| 14 | tests | two new tests assert absolute CPU-time positions with ~2x margin | **confirmed as a risk** — thanks to the reviewer's margins; not observed red on any host | **partly fixed** — the ≥8 bound is now 4 (the risk they named as most likely to bite); the literal-below-the-floor assertion stays, because it is the test's subject, and its margin is recorded here |
| 15 | tests | the report's "4 failed / 20 passed … on current main" does not reproduce on main | **confirmed** — same as #5 (two reviewers found it independently) | **fixed in text**, as #5 |
| 16 | tests | three different "measured" floor-reach numbers for one quantity | **confirmed** — same as #6 | **fixed**, as #6 |
| 17 | tests | a bare `pytest` from the root aborts on copies under `scratch/` | **confirmed, with the real mechanism** — collection errors with `import file mismatch`, exit 2, when a copy's `tests/` is collected alongside the real one. A bare `pytest` from the root on this tree did *not* abort within 120 s (it was still collecting), so the claim as the reviewer worded it is not reproduced; the mismatch is. | **named, not fixed** — a deny rule refuses my `rm`; the cleanup list is under "What I did NOT do" |
| 18 | tests | the land test's `not_red` rows are the control's construction, not weak tests | **confirmed** — it verified `landcheck.py:297-300`, `:346-349`, `:2808+` and I re-verified the same lines | **no change** — the explanation stands and is quoted above |
| 19 | claims | 4-suite run 447/4 and the control pair 142/142 reproduce | **confirmed** — 450 passed / 4 xfailed now (three tests added), 142/142 unchanged | **no change** — superseded by the larger count above |
| 20 | all four | no test-configuration file changed; the diff is code-in-`tests` only | **confirmed** — `git diff --name-only origin/main..HEAD` | **no change** — stated under "Test configuration changed" |
| 21 | the real runs (both sides) | the median's docstring claims it "moves for neither one spike nor one lucky run", but only the lucky-run half is pinned | **confirmed by me too** — `grep` finds the claim only at `_deny_cost.py:175`; no test feeds a slow spike. And a slow-spike test *cannot* prove this change: a 5-run median and a 3-run minimum both return 0.05 s when one of five samples is 0.90 s (measured, both helpers side by side) | **fixed in text** — the claim is narrowed to the pinned direction and says the slow one is not claimed; a test would have been green on the base |
