# PACKAGE fmh (w259/fmh-a2): flaky, machine-bound and slow tests fixed at their cause

Branch `wave/w259/fmh-a2`. Base at the start of this run: `8739066b8`.

## Correction to an earlier draft of this file

An earlier version of this PR.md claimed the branch was "0 behind
`origin/main`". **That was false and I wrote it from memory without
running the check.** Measured:

```
$ git rev-list --count HEAD..origin/main
205
$ git log --oneline -1 origin/main
2d24ee89b Merge pull request #1134 from ComPlat/bundle/o6
```

`origin/main` was merged during this run (`84806f9b6`), which is what the
package rules asked for. That merge **changed the answer for items 1 and
9** — see below. Everything else in this file is measured on the merged
tree.

## Items 1 and 9 are already fixed on origin/main — this branch's product work was dropped

This is the most important finding of the run. `origin/main` fixes both
product bugs, and better than this branch did:

- `delfin/dashboard/under_load.py:415 settle_the_load_off` — settles from
  **two** starts (the loaded end and the last level still bonded) and picks
  between them by `settled_pieces`, not by energy, with a docstring that
  records why (a product minimum is higher than the relaxed reactant it
  came from). It publishes only a settle whose `converged` is true
  (`under_load.py:706`).
- `delfin/dashboard/under_load.py:379 _rise_in_kcal` — carries the exact
  "a reference that failed is 0.0" convention item 9 asks for, in one
  helper that both the levels and the settle call.

This branch had implemented the same two fixes independently
(`relax_under_load` reporting `converged`, a single retry, an inline
`if first is not None`). After the merge those two sides conflicted, and
mine lost — correctly: it was **a second, weaker copy of an existing
mechanism**, exactly the rework reason the wave rules name. Main's version
was taken whole (`git checkout --theirs`), my `SETTLE` retry and the
editor hunk that read its `settled_said` key were dropped, and the test
that drove my version was deleted (`3e208ef17`) because it stood in for a
function main removed — two of its four cases failed on the merged tree for
that reason alone, i.e. it would have been a test of the fake.

**So on the merged tree this package contains no product change.** What
survives is six test-side fixes, each extending an existing guard.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| 1 — settle convergence | **superseded by main** | `84806f9b6` | `settle_the_load_off` + `converged` gate already on `origin/main`, and better (two starts, `settled_pieces`). Branch's copy dropped. |
| 9 — `first is None` deref | **superseded by main** | `84806f9b6` | `_rise_in_kcal` (main line 379) already returns 0.0 for a failed reference and both sites call it. Branch's inline guard dropped. |
| 3 — `importorskip` spelling | **done** | `b5705c76a` | `_SKIPIF` matched `skipif(` text only; `pytest.importorskip` is a call and was invisible. One pattern (`_SKIPS`) over both spellings, used by `_machine_bound`. |
| 4 — pulling test precondition | **done** | `b5705c76a` | `< 1.8 Å` is a threshold on a continuous number (it passed for 1.75 Å — 0.22 Å of surviving strain). Now "the length it started from, ±0.05 Å", with the far end's separation stated as the precondition. |
| 5 — prime `_package_ast` | **done** | `b5705c76a` | `prime()` at collection instead of on the first consumer's first file, which parsed that file, then the whole package, then the file again. |
| CI red — `cmd8` 1.8 s > 1.0 s | **done** | `754fdc3a2` | A 1.0 s budget measured the runner. 10 s "does not hang" ceiling + a new ratio test that catches the super-linear regression the fixture exists for. |
| CI red — provider-cap resume | **done** | `754fdc3a2` | The drain launched the resume with a 20 ms brief and the next line sampled liveness, reading the launch as absent. The relaunch's brief is lengthened in the run's state before the tick. |
| 6 — wall-clock bounds into the registry | **done** | `a6364516e` | Same scan, same fixture list, no second registry. 53 elapsed bounds measured, 14 under 2 s over 10 files; all 10 listed with owner/reproduction/expiry. |
| 2 — `requires_a_working_sandbox` on 102 files | **NOT DONE** | — | 102-file mechanical sweep; out of budget and highest collision risk with the arms working the same `tests/` tree. The fixture already exists (`tests/conftest.py:1734`). |
| 7 — split `determinism[Fe(CO)3(NHC)2]` | **NOT DONE** | — | Needs the 66 s entry moved to a new file with `_BUILD_CACHE` re-verified across the split. Not attempted. |
| 8 — one workspace per (mode, asker) | **NOT DONE (measured)** | — | `tests/test_capabilities_and_gate_explain.py`: **29 passed in 46.65 s**, the eight `test_explain_agrees_with_the_executor` parametrisations at **6.30 / 6.24 / 5.41 / 4.94 / 3.85 / 3.81 / 2.75 / 2.52 s**. The cost is `_workspace()` per command per parametrisation; each command needs its own workspace because the executor mutates it, so a shared one needs a per-command reset. Not a drop-in. Not attempted. |
| 10 — WHITEBOX registry | **NOT DONE** | — | Size L and it changes a registry another arm may be extending. |
| `test_a_session_record_is_written_whole` | **NOT DONE** | — | Belongs with the WHITEBOX registry item so that property has one place, not two. |

## Prediction vs measurement

| change | predicted | measured |
|---|---|---|
| fix 1/9 (before the merge) | 4 red on base, 4 green after | base: **3 failed, 1 passed** — `AssertionError: a settle that did not converge was published as settled`, and `TypeError: unsupported operand type(s) for -: 'float' and 'NoneType'` at `under_load.py:580`; after: **4 passed in 1.14 s**. All of this was then made moot by main's own fix. |
| fix 3 | new test red on base (`NameError: _SKIPS`) | exactly that, on a base copy holding the base file plus the new test |
| fix 4 | green both sides, tighter | green after (`1 passed, 31 deselected in 22.96 s`); the base assertion is strictly weaker, so it is green there by construction — this fix changes what is asserted, not what passes |
| fix 5 | the named id's call time disappears, setup absorbs the prime | **before: `5.31 s call` on `test_file_parses[delfin/__init__.py]`**, plus 4.13 s and 3.47 s of setup on *other* ids (the second prime). **after: `5.72 s setup` on that id, no call time, no other id above 0.03 s.** File total 18.01 s → 16.77 s |
| CI red cmd8 | flake gone, 5/5 | **122 passed × 5** (4.19/3.18/3.21/3.13/3.10 s) |
| CI red provider cap | flake gone, 8/8 random order | **5 passed × 8** (2.46/2.32/2.37/2.38/2.37/2.49/2.37/2.42 s) |
| fix 6 | a handful of new offenders, all legitimate "did not block" bounds | **14 bounds under 2 s over 10 files**; guard red until each was registered, green after (`4 passed in 2.97 s`) |

## The two CI reds — how each was shown to be the stated cause

**cmd8** (`test_the_rule_answers_in_bounded_time[cmd8]`, `nohup` + 100000
spaces), measured directly against the product object:

```
p.matches_bash_deny(cmd); p.matches_bash_deny("echo\n"+cmd)
nohup spaces n= 10000  two calls    26.33 ms
nohup spaces n= 20000  two calls    45.16 ms
nohup spaces n= 40000  two calls    86.49 ms
nohup spaces n= 80000  two calls   167.20 ms
```

Linear — so the 1.0 s budget was measuring the runner, and 1.8 s on a
loaded one is not a regression. The new
`test_the_rule_scales_with_the_line` compares 40000 against 80000
(86 ms → 167 ms, ratio **1.9**; bound 3.0; the two-way option read this
fixture exists for is 4.0).

**provider-cap resume**: a process-lifetime race, reproducible on demand.
A probe copy of the test with the drained member's brief at `sleep:0`
fails exactly as CI reported:

```
E       AssertionError: ['c']
E       assert ['c'] == ['a', 'c']
```

i.e. the launch happened and `assert _live("r") == ["a", "c"]` sampled
after the process ended. With the relaunch's brief lengthened in the run's
state (the key `_launch_resume` reads: `agents[tid]['task']['brief']`) the
window closes and the assertion is unchanged.

**Caveat, stated plainly:** the original 20 ms brief did **not** reproduce
on this host in 6/6 runs — it is CI-load dependent. The proof offered is
the sensitivity probe above (the assertion does fail when the process is
gone), not a base-run red.

## Prior art (searched before adding anything)

- `relax_under_load` / `walk_under_load` / **`settle_the_load_off`** /
  **`_rise_in_kcal`** / `settled_pieces` — main's own implementations of
  items 1 and 9. Extended, not reimplemented: this branch's duplicate was
  given up in the merge for exactly this reason.
- `_turned_onto`, `past_the_minimum`, `deforming_part`, `_one_blas_thread`
  — the file's existing helpers; main's settle reuses them.
- `_SKIPIF` / `_HOST` / `_machine_bound` in
  `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` — extended
  (`_SKIPS` replaces `_SKIPIF` at the one call site). No second skip reader.
- `_DURATION_WAIT` / `_listed_paths` / `tests/fixtures/timing_dependent_tests.txt`
  in `tests/test_no_new_timing_patterns.py` — extended with
  `_ELAPSED_BOUND` / `_tight_elapsed_bounds` in the same scan and the same
  fixture file. No second registry, no second fixture.
- `_package_ast._prime` — renamed to public `prime` (one implementation),
  called from `tests/conftest.py`'s existing `pytest_collection_finish`,
  not from a new fixture.
- `wave._state_lock` / `load_state` / `_save_state` — the new test helper
  `_longer_brief` uses these rather than writing JSON directly.
- `_task` / `_one_cap` / `_live` / `_plant` in
  `tests/test_resumed_members_respect_the_provider_caps.py` — reused;
  `_longer_brief` is the only addition.

## Test configuration changes (required disclosure)

- **`tests/conftest.py`** — `pytest_collection_finish` calls
  `_package_ast.prime()` when a consumer is collected. This is the only
  test-configuration change in the package. No `pytest.ini`, no
  `setup.cfg`, no `tox.ini`, no `[tool.pytest]` change.
- `tests/fixtures/timing_dependent_tests.txt` — ten rows added.
- No new fixture, no new conftest, no skip added, no assertion deleted.
  (The one deleted *file* is the product test explained above.)

## Suites run on the merged tree, with numbers

| suite | command | result |
|---|---|---|
| the four fix suites | `pytest tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_no_new_timing_patterns.py tests/test_resumed_members_respect_the_provider_caps.py tests/test_a_deny_rule_sees_every_command_in_the_line.py -q -p no:randomly` | **135 passed in 8.09 s** |
| `_package_ast` consumers + the pulling test (main's +447-line version included) | `pytest tests/test_syntax_integrity.py tests/test_the_guards_share_one_parse_of_the_package.py tests/test_pulling_on_a_structure.py -q -p no:randomly` | **1433 passed, 55 warnings in 309.75 s** |

Before the merge, on the branch's own tree: product fix + pulling + BLAS
`40 passed in 215.63 s`; every `_package_ast` consumer (10 files)
`1486 passed, 3 skipped in 41.55 s`; the deny rule `122 passed × 5`; the
provider caps `5 passed × 8`.

### Not run, and said plainly

- **The full suite was not run**, here or anywhere: the wave rules forbid
  it on the shared host and the run budget did not allow it. The
  repository-wide invariant tests were run only where they are
  `_package_ast` consumers (`test_solo_agent_safety_invariants.py`,
  `test_no_module_carries_a_syntax_warning.py`,
  `test_the_guards_share_one_parse_of_the_package.py` were in the pre-merge
  block; the first two are **not** in the post-merge block above, so treat
  them as pre-merge). **A reviewer must run `pytest -q -m "not slow"`
  before this lands.**
- The 40-file shard-1 order block the audit used was **not** run.
- Items 2, 7, 8, 10 and the session-record test are not done (reasons
  above, item 8 with its measurement).

## Probes for the integrator

I cannot run a real model; the cage strips keys. `name` must match
`[a-z0-9-]{1,40}`. Note that only probe 3 exercises a file this branch
still changes — probes 1 and 2 targeted the product fix that main already
owns, and would now show **no** difference.

1. `name`: `fmh-a2-machine-guard-importorskip` — **the one that reaches
   this branch's change.**
   `prompt`: ask the agent to review a test file that gates on an installed
   binary with `pytest.importorskip`.
   `workspace`: `tests/` from this branch.
   `expected difference`: on `main` the machine-binding ratchet names no
   file; on this branch it names the file (`_SKIPS`).

2. The task-message path that this package does **not** change — no probe
   proposed, to avoid a probe that touches nothing changed.

## Files changed (against the merge base with main)

See `git diff --stat $(git merge-base HEAD origin/main) HEAD`. The
substance is: `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py`,
`tests/test_no_new_timing_patterns.py`,
`tests/fixtures/timing_dependent_tests.txt`, `tests/_package_ast.py`,
`tests/conftest.py`, `tests/test_pulling_on_a_structure.py`,
`tests/test_resumed_members_respect_the_provider_caps.py`,
`tests/test_a_deny_rule_sees_every_command_in_the_line.py`. No `delfin/`
product file is changed on the merged tree.

Commits: `b5705c76a` (fixes 3, 4, 5 + the now-superseded product work),
`754fdc3a2` (the two CI reds), `a6364516e` (fix 6), `84806f9b6` (merge
origin/main, taking main's settle fix), `3e208ef17` (delete the product
test main replaced).
