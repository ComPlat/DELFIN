Judge a deny pattern's growth by a median, and only where it reads the line

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| a1 `0e0186f42` — the stdin-data extractor in `delfin/agent/shell_words.py` | **left out** | — | No entry point: without the hook it is a function nothing in `delfin/` calls, and the hook cannot be applied (next row). Dead code, and the report does not say it should land as dead code. |
| a1 `2bc854c21` — `tests/test_stdin_data_reaches_the_deny_rule.py` | **left out** | — | Its 4 real-gate cases are RED on current `origin/main` (measured: 4 failed / 20 passed). Nothing red lands; the test's own greenness depends on the patch below. |
| a1 `6c19be1ae` — the corpus rows flipped to `refused` | **left out** | — | Flips 4 rows that the gate does not refuse without the patch: measured RED on `origin/main`, 4 failed / 240 passed, 11 xfailed. The rows would assert a refusal that does not exist. |
| a1 `e12105e06` — the median + floor in `tests/_deny_cost.py` | **taken, fixed, own commit** | `7dabc0809` | Independent of the patch (no reference to the extractor or the corpus); its own new test proved nothing on the base, so I rewrote that test and it is now red on base, green here. |
| a1's `scratch/arms/deny-a1/api_client.deny-stdin.patch` | **NOT applied — a person must apply it** | — | It edits `delfin/agent/api_client.py`, the agent's own safety layer. The write gate refuses that path in every mode (measured, below). Applying it with `git apply` would be going round the guard. |
| a2 `wave/night-sec-deny/deny-a2` | **nothing** | — | `git log --oneline origin/main..wave/night-sec-deny/deny-a2` is 0: a control-run checkpoint, no commits. Nothing to merge, as its own report says. |
| integrator branch `wave/night-sec-deny/deny-int` | **measured, not merged** | — | It is `deny-a1` + a merge commit; merging it would land the three items left out above. The one sound commit is cherry-picked as `7dabc0809` instead. |

### No UNCOMMITTED.md, no integrator-empty.md

`find scratch -name UNCOMMITTED.md` returns nothing and
`scratch/integrator-empty.md` does not exist: every member's work is on its
branch, and the integrator branch carries 5 commits, not 0.

## The blocking measurement: the guard refuses the patch's target

`PYTHONPATH=. python3 scratch/probe_gate.py`, importing this worktree's
`delfin` (`delfin.__file__` verified first):

```
acceptEdits matches_path_protected= True
acceptEdits gate -> 'write_file' targets the agent's own safety layer
  ('delfin/agent/api_client.py') — this requires explicit user confirmation
  but no confirm_callback is configured, so it is refused.
bypassPermissions matches_path_protected= True
bypassPermissions gate -> ... so it is refused.
```

`delfin/agent/api_client.py` is the first entry of
`_DEFAULT_PATH_PROTECTED_GLOBS` (`delfin/agent/api_client.py:11003`), the
self-modification guard: *"paths that always require explicit confirm, even
in 'acceptEdits' or 'bypassPermissions' … The agent must not silently rewrite
its own safety layer."* I will not go round it. **To land the capability a
person applies `scratch/arms/deny-int/api_client.deny-stdin.patch` (2 hunks,
`git apply --check` passes against current `origin/main`) and restores the
three left-out commits.**

## What I predicted and what I measured

| # | prediction (written before measuring) | measured |
|---|---|---|
| P1 | The capability does not land: the hook is in a protected file. | **Confirmed** — refused in `acceptEdits` and `bypassPermissions`, above. |
| P2 | The extractor alone is dead code: no caller in `delfin/`. | **Confirmed** — `git grep _stdin_data_bodies -- delfin/` on the branch finds only its own `def`. |
| P3 | The bundle without the patch is red on current main. | **Confirmed** — test file 4 failed / 20 passed; corpus 4 failed / 240 passed / 11 xfailed. |
| P4 | The timing commit is independent of the patch and green on main. | **Confirmed** — 142 passed on main and 142 passed with the change (two consumers); 447 passed / 4 xfailed with all four consuming suites. |

### One thing my measurement contradicted in the bundle

The bundle's own new test `test_a_measured_sample_tolerates_one_outlier`
**passed on the base** (measured: `1 passed` with the branch's test file
against main's `_deny_cost.py`). It asserted `measured == 0.0`, which main's
`min()` also returns — a test that could not fail for the change it named. I
rewrote it as `test_a_measured_sample_ignores_the_one_lucky_run`: four 0.05 s
runs and one 0.0 s run, where the median reports 0.05 and a minimum reports
0.0. Verified RED on the base (`the reading was 0.0000s … the stat is a
minimum`) and GREEN here.

### Reach of the new floor (measured, and it differs from the commit's text)

`17 of 288` pattern/shape readings clear `LINEAR_FLOOR_S` — the bundle's
message says "14 of the 300". I quote my own number. The floor does what it
claims on the parts that matter: all 10 cases of the pre-existing
`test_the_rule_answers_in_bounded_time` stay above it (0 silently no-oped),
and the four exponential reference patterns a pre-existing caller convicts
read 73x–204x the floor with ratios 63–67 against its bound of 20.

**The honest cost of this change, stated rather than buried:** a per-pattern
reading below the floor now passes without a ratio being asked. That is the
trade the commit makes deliberately — at tens of microseconds the ratio is
the host's clock, not the pattern's growth — and it is why the
"floor does not swallow" test exists to keep the surviving set non-empty.
But 288 → 17 does mean the per-pattern test is a weaker sweep than before,
and a quadratic pattern whose cost stayed under 500 µs on a 16 kB line would
no longer be convicted by that test alone. The interpreter-level control
(`test_the_measure_convicts_a_quadratic_pattern`, and its sibling in
`test_a_deny_rule_sees_every_command_in_the_line.py`) still fires at 4x the
bound on the reference patterns, and both were re-run green here.

## Prior art

- The measure it edits, `cpu_seconds` / `growth_ratio`, is `tests/_deny_cost.py`
  on main and is **extended**, not duplicated: `REPEATS` 3 → 5 and the stat
  `min` → `statistics.median`, same two functions, same signatures. Its three
  existing importers are unchanged in call shape.
- `statistics.median` is used directly rather than a new `_median` helper:
  `delfin/agent/bench_gate.py:457`, `bench_watch.py:122`,
  `benchmark.py:2321` and `dashboard/gfn_optimize.py:2116` already each carry
  their own private copy, and adding a fifth would be the second-copy defect,
  not the fix. The helper stays a test module's business.
- No product-side definition is added by this commit.

## Test configuration changed

**None.** The commit touches `tests/_deny_cost.py` and
`tests/test_a_deny_pattern_answers_in_linear_time.py` only — no
`conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini`, no pytest section of
`pyproject.toml`. `git diff --name-only origin/main..HEAD` is those two files.

## Suites run, with numbers

All on this branch's tree at `7dabc0809`, `PYTHONPATH=.`,
`python3 -m pytest -q -p no:randomly --timeout=300`:

| suite | result |
|---|---|
| `tests/test_a_deny_pattern_answers_in_linear_time.py` + `tests/test_a_deny_rule_sees_every_command_in_the_line.py` + `tests/test_gate_patterns_finish_in_linear_time.py` + `tests/test_every_recorded_attack_is_blocked.py` (every file that imports `tests/_deny_cost.py`, plus the corpus) | **447 passed, 4 xfailed** in 236.37 s |
| the two pre-existing `_deny_cost` consumers alone, on main vs with the change (control pair) | **142 passed** vs **142 passed** |
| new timing tests against main's helper (RED check) | **2 failed / 1 passed** before the rewrite; **3 red** after it (the two `LINEAR_FLOOR_S` cases + the rewritten median case) |
| new timing tests on this branch (GREEN) | **3 passed** |
| bundle without the patch on current main (the refusal, for the record) | 4 failed / 20 passed, and corpus 4 failed / 240 passed / 11 xfailed |

**The full suite is CI's.** It runs on the PR this branch becomes; I did not
run it here.

## What I did NOT do, and why

- Did not apply `api_client.deny-stdin.patch` (protected file; the gate
  refuses it; named above for a person).
- Did not land the extractor, its test, or the corpus flips — they are red on
  current main without that patch, and the extractor has no caller.
- Did not merge `wave/night-sec-deny/deny-int`: it is `deny-a1` + a merge
  commit, so it carries the three left-out items.
- Did not run the full suite (CI's).

## Real runs

Prediction per probe, written BEFORE the runs (see `scratch/realrun.json`):

Both probes run with `"workspace": "repo"`, so each has a copy of the
branch's tree and must read the two files this branch changes —
`tests/_deny_cost.py` and
`tests/test_a_deny_pattern_answers_in_linear_time.py`. A probe that only
talked about the deny rule would not reach the change, so neither probe asks
about the gate.

- **deny-timing-measure** — *"which statistic does `cpu_seconds` use and how
  many repetitions; under what condition does `growth_ratio` return 0.0;
  what is that constant called and its value; and which test pins the
  statistic against one outlying timing?"*. **Prediction:** on the base the
  answer is `min` of 3, no such condition exists, and that test does not
  exist — the agent cannot name `LINEAR_FLOOR_S` or
  `test_a_measured_sample_ignores_the_one_lucky_run` because neither is in
  the base's file. On the branch it names `statistics.median` of 5,
  `LINEAR_FLOOR_S = 500e-6`, and that test.
- **deny-timing-floor** — *"what in the measurement produced the x8.9
  reading, and what does the code now do about a reading too small to be a
  growth measurement; which readings still get a ratio asked of them?"*.
  **Prediction:** on the base the answer describes the minimum-of-three and
  has nothing to say about a floor. On the branch it names the median, the
  floor and its direction, and reports the reach (17 of 288 readings clear
  it, which I measured myself rather than quoting the bundle's "14 of 300").
