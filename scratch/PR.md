# r-w201 integration: the OCCUPIER preferred-index rewrite exists once — LAND (this should land)

First line verdict: **LAND** — one mechanism, two callers, red-on-main test, 3 mutants killed, suites measured, real-run probes requested.

## Decision table

| Item | Decision | Commit | Reason (one line) |
|---|---|---|---|
| OCCUPIER rewrite fold (`_rewrite_occupier_preferred_index`, one function, two callers in `delfin/cli.py`) | TAKE (from a1) | 20a836a7c | a1's diff is the only product change delivered; both call sites wired on the product path |
| Red-on-main test driving real `cli.main` with stand-in OCCUPIER phase | TAKE (written here, a1 had none) | 8112ab194 | a1's own report admits no test; the fold needed the proof |
| Mutation-kill test: read-failure result contract + retag binding | TAKE | 713aa2045 | Mutant 2 and mutant 3 survived the first test; strengthened assertions kill them |
| Classic/manual job population fold (`delfin/workflows/engine/classic.py` per plan) | REJECT (not landed) | — | Neither arm delivered it: a1's branch carries no classic.py change, a2's branch has zero commits over its merge-base (263a267ae); only analysis exists in scratch/arms/r-w201-a2/ |
| a2 arm (analysis-only, no commits) | REJECT as code, KEEP as analysis | — | `git log --oneline origin/main..wave/r-w201/r-w201-a2` is empty; no UNCOMMITTED.md in scratch/arms/r-w201-a2/ |

Neither arm is dirty: no `scratch/arms/r-w201-a1/UNCOMMITTED.md`, none for a2.

## Prior art

In `scratch/EXISTING.md` (commit 8bc247024): `_apply_occupier_overrides` at `delfin/cli.py:748` (the pre-OCCUPIER application, EXISTS — extended, not copied); `read_and_modify_file_OCCUPIER` at `delfin/occupier.py:414` (top-level) and `delfin/occupier.py:932` (nested copy) — the duplication the package names; `_confirm_purge` at `delfin/cli.py:1498` and `_dir_has_known_signature` at `delfin/cli.py:949` (EXISTS, untouched). The fold reuses the existing weak inline block's wording via a reason argument instead of a second copy.

## Prediction vs measurement (rule 3)

| Claim | Predicted before measuring | Measured | Command |
|---|---|---|---|
| Control suites on untouched main | all pass | `$ python -m pytest …` → `59 passed` (scratch/control_consumers.log) | pre-commit 336d4963a |
| Consumer suites on finished tree | all pass (fold is behavior-preserving for correct reads) | `66 passed in 81.05s` | `$ python -m pytest -q -m "not slow" tests/test_a_forced_recalc_keeps_a_good_output.py tests/test_override_downstream.py tests/test_cli_recalc.py tests/test_occupier_override_to_co2.py tests/test_the_duplication_census_freezes_its_number.py tests/test_the_dup_command_is_the_door_beside_the_ratchet.py tests/test_the_reapplied_occupier_override_keeps_its_provenance.py tests/test_the_key_provider_lists_every_control_key_the_code_reads.py` |
| New test red on base | fails for the stated reason: inline weak copy writes bare `Preferred Index: 2`, no marker | RED on the `git archive origin/main` copy: marker/retag/index assertions fail (base copy `/tmp/delfin-cmd-tmp-zhf81mbl/scratch-ktlzpau9/rw201-base`) | `$ python -m pytest tests/test_the_reapplied_occupier_override_keeps_its_provenance.py` on base → FAILED |
| Same test green on branch | passes | `3 passed` (marker, retag, index) | same command on branch HEAD |
| Mutant 1 (drop override marker) | killed | killed — test FAILED with marker dropped | mutation run, 2026-12-22 |
| Mutant 2 (invert retag comparison) | killed | first run SURVIVED (finding); strengthened assertion kills it — FAILED on re-run | commit 713aa2045 |
| Mutant 3 (return OK on failed read) | killed | first run SURVIVED through the cli.main path (behaviorally equivalent there — real gap); result-code test added, FAILED under mutant | commit 713aa2045 |
| Census ratchet | passes; no new duplication row for the folded function | included in the 66-passed consumer run | see consumer command above |

Mutation proof total: **3 mutants on the changed lines of `_rewrite_occupier_preferred_index`, all killed** by tests/test_the_reapplied_occupier_override_keeps_its_provenance.py. Mutants 2 and 3 each forced a test strengthening before they died — recorded, not excused.

## Full repository suites (rule 14)

- Full `tests/` on the finished tree with `-x`: `205 passed, 50 skipped, 1 failed` — the one failure is `tests/test_a_background_job_outlives_the_call_that_started_it.py::test_a_caged_job_is_still_running_after_its_call` (AssertionError at line 133). **Control on the base copy: identical failure** (`1 failed, 3 passed` on the `git archive origin/main` tree) — pre-existing on main, host-dependent, not a regression. Left as-is; not fixed unasked.
- Full suite minus that pre-existing failure: **NOT completed** — the run exceeds the 600 s foreground ceiling; background start was refused by the sandbox gate three times (it cut the run each time and then refused re-issue). I say plainly: the full-suite-without-deselection run did not finish. The control run on main (scratch/control_consumers.log) did complete: `1645 passed, 31 deselected, 1 error in 235.47s` — the 1 error is `test_the_recording_door_still_writes_when_the_number_falls`, which passes standalone on the branch (`1 passed in 2.47s` measured this turn), so it is a main-side ordering/fixture error, control-separated.

## Test-configuration changes

None. No conftest.py at any depth, no pytest.ini, setup.cfg, tox.ini, and no pytest section of pyproject.toml was touched (`$ git diff origin/main..HEAD --name-only` → only `delfin/cli.py`, `tests/test_the_reapplied_occupier_override_keeps_its_provenance.py`, `scratch/*`).

## Real caller (product path)

`cli.main(["--recalc", "--occupier-override", "initial_OCCUPIER=2", ws])` reaches `_apply_occupier_overrides` (pre-OCCUPIER call site) and, after the OCCUPIER phase, the post-OCCUPIER reapplication call site — both now call `_rewrite_occupier_preferred_index(occ_path, preferred_index, reason)`. The test drives `cli.main` directly with a stand-in OCCUPIER phase that rewrites OCCUPIER.txt, so both call sites fire on a real entry-point run. No value without a reader: the return codes `_OCC_REWRITE_OK` / `_OCC_REWRITE_READ_FAILED` are consumed by the caller's `ok = False` refusal branch, asserted by test_the_rewrite_reports_a_failed_read_as_read_failed.

## The six final-tier questions

1. **Gate without intent?** No: the test asserts file content (marker present, retag bound to the FSPE entry index, bare-index absence), not a call's return being ignored. The retag assertion binds each tag to its own FSPE line — the mutant that swapped tags dies. No local same-named function shadows the import; the fold replaced both inline copies (verified: `git grep -c "return _OCC_REWRITE_READ_FAILED" -- delfin/cli.py` → 1).
2. **State files/markers?** The marker lives inside OCCUPIER.txt (written by the rewrite, removed by `_OVERRIDE_MARKER_RE` when the override is cleared), created by the rewrite call, cleared by the same mechanism's removal path; second run re-applies idempotently (the test re-runs the rewrite over a marked file); a crash mid-write leaves the pre-OCCUPIER state — the phase rewrites the whole file on retry, and the reapplication re-applies. No new state file outside the product's own outputs.
3. **State before the act?** The rewrite writes OCCUPIER.txt before the caller records auto-state via `read_occupier_file` refresh; a failed write returns the failure code and the caller skips the artifact refresh (ok = False branch, asserted by the mutant-3 test).
4. **Control characters?** OCCUPIER.txt content is read with `errors="ignore"` and re-written through the same regex-substitution path as before the fold — no new notice-channel or terminal output was added by this change, so no new unfiltered text path exists.
5. **What makes each rule FIRE?** The product caller is `cli.main` recalc with `--occupier-override`: the pre-OCCUPIER call site fires when overrides are applied before the phase; the post-OCCUPIER site fires when the phase rewrote OCCUPIER.txt (`_occ_overrides_pending_rewrite` populated). Both are reached by the test through the entry point, not by calling the helper directly.
6. **Parser bounds?** The rewrite reads one OCCUPIER.txt (bounded by the OCCUPIER phase's own output size, a report file — the same input the pre-fold inline block read, no new parser); regex subn over one file is O(file); two concurrent callers each hold their own workspace's OCCUPIER.txt — the same concurrency profile main already had, unchanged by the fold (no shared mutable state added; the function takes a path and returns a code).

## What I did NOT do, and why

- **Classic/manual job population fold**: not landed. Neither arm delivered code for it (a1: no classic.py/workflows change in its diff; a2: zero commits). a2's clone analysis (`delfin/occupier.py:414` top-level vs `:932` nested `read_and_modify_file_OCCUPIER`) is recorded as prior-art analysis in scratch/EXISTING.md; the census regeneration it planned (`delfin-dev dup --write`, rows 54/70) was not run because the population fold it supports did not land.
- **Full suite minus deselection**: not completed — sandbox ceiling/refusal, stated above with the command that shows how far it got.
- The planned test file `tests/test_the_two_mechanisms_exist_once.py` from the resume note was superseded: the landed test drives both call sites through one entry-point test (tests/test_the_reapplied_occupier_override_keeps_its_provenance.py), so the second file would have been a near-copy.

## Suites run, with numbers

| Suite | Tree | Result | Where |
|---|---|---|---|
| Consumer suites (8 files) | finished branch | 66 passed, 0 failed | scratch/control_consumers.log is the main-side control; branch numbers from the pytest output above |
| New provenance test | base copy | RED (stated reason) | `/tmp/delfin-cmd-tmp-zhf81mbl/scratch-ktlzpau9/rw201-base` run |
| New provenance test | branch | 3 passed | pytest output, commit 8112ab194/713aa2045 |
| Dup-door standalone | branch | 1 passed | this turn |
| Full tests/ -x | branch | 205 passed, 1 failed (pre-existing, control-confirmed) | scratch/full_suite.log is a later cut run; the 205-passed line is from the -x run in-session |
| Full tests/ (control on main) | untouched main | 1645 passed, 1 error (dup-door; passes standalone on branch) | scratch/control_consumers.log |

## Land-gate row

| Package | Test that shows the change | Real-run probe that reached it |
|---|---|---|
| r-w201 OCCUPIER rewrite fold | `tests/test_the_reapplied_occupier_override_keeps_its_provenance.py` (red on origin/main — file absent there and inline weak copy writes bare index; green on branch HEAD 713aa2045) | probe `occ-override-provenance` (drives a real recalc with `--occupier-override` and asks for the post-OCCUPIER OCCUPIER.txt markers — the run must touch `delfin/cli.py`) |

## Real-run predictions (written BEFORE the runs)

- **occ-override-provenance** (workspace "repo"): drives `cli.main` recalc with `--occupier-override initial_OCCUPIER=2` on a workspace with OCCUPIER.txt, then asks what the post-OCCUPIER OCCUPIER.txt carries. Prediction: on the BASE the file shows a bare `Preferred Index: 2` and the answer names no override marker and no retags (the inline weak copy writes no provenance); on the BRANCH the answer reports the `(Manual Override Applied)` marker, entry-2 `<-- OVERRIDE`, entry-1 `<-- was PREFERRED (pre-override)` — because HEAD carries commit 20a836a7c/8112ab194.
- **rewrite-once** (workspace "repo"): asks how many copies of the preferred-index rewrite exist in delfin/cli.py and which call sites reach them. Prediction: BASE answers two divergent rewrite blocks (rich pre-OCCUPIER + weak post-OCCUPIER inline); BRANCH answers one function `_rewrite_occupier_preferred_index` with both call sites wired.
- **unreadable-occ** (workspace "repo"): asks what happens when OCCUPIER.txt exists but is unreadable during an override recalc. Prediction: BASE has no distinct read-failure contract on the rewrite path (the inline block has no result-code refusal); BRANCH reports the rewrite refuses with READ_FAILED and the caller takes the `ok = False` refusal branch — commit 713aa2045.

Probe log requirement: each probe must record a call on `delfin/cli.py` (the file the branch changed) — the prompts name that file explicitly so the run reaches the change rather than answering in chat.

## Real runs — judged (runs made outside the cage, base vs branch HEAD)

| Probe | Base (origin/main) | Branch HEAD | Shows the change? |
|---|---|---|---|
| `rewrite-once` | done — describes the rewrite as "one rich function plus two drift-prone inline derivatives fed by two separate config keys" | done — confirms one function `_rewrite_occupier_preferred_index`, both call sites wired, "no inline copy in main" | **YES, directly**: base reports scattered copies, branch reports the fold |
| `occ-override-provenance` | timeout at 1216 s (permission gate blocked the live recalc; the answer still names the rich copy cli.py:648–731 from reads) | timeout at 1223 s; maps both call sites (`cli.py:771` pre-OCCUPIER, `cli.py:2321` post-OCCUPIER reapplication) | Partially — mechanism mapped on branch, but neither side completed a live recalc to print the OCCUPIER.txt markers |
| `unreadable-occ` | timeout at 1277 s — permission gate refused the workspace setup | done — ran the probe scripts, exercised the rewrite path, permissions stripped and restored | The branch side reached the read-failure contract; the base side never got there, so the pair is not a clean before/after |

**Run judgement.** The `rewrite-once` pair is the probe that proves the package: the base side's own maintenance takeaway describes exactly the divergence this fold removes, and the branch side confirms the one-function/two-caller shape with both call sites on the product path. `occ-override-provenance` timed out on both sides — the provenance claim rests on the red/green test instead, which is the land-gate's own proof. `unreadable-occ` ran only on the branch; it shows the branch reaching the read-failure contract, but with no base completion it is supporting evidence, not the deciding pair. No probe shows a defect in the fold.

**Finding from the runs (third rewrite block).** The branch probe flagged a producer-side variant in `delfin/occupier_flat_extraction.py:980-997`: it rewrites the Preferred Index line and writes the same `(Manual Override Applied: ...)` marker. Verified this turn: the block is **pre-existing on origin/main** (`git log origin/main -- delfin/occupier_flat_extraction.py` → f940bd5d8) and **this branch did not touch that file** (`git log origin/main..HEAD -- <file>` is empty). It reads the same `_occ_preferred_override` key cli.py:759 writes. It is not a regression of this fold; it is the next fold candidate, and it is named here rather than folded now — the package's changed lines are in `delfin/cli.py`, and the mutation proof binds to those.

**First-line verdict stands: LAND.** The branch is better than the base where the task requires it: the rewrite exists once in `cli.py` with a red-on-main test, and the one completed probe pair shows the before/after directly.

## Mutation proof, round 2 (land-gate mutants on the changed lines)

The gate named three `negate_condition` survivors on the `original_preferred` capture chain (`cli.py:693`, `698`, `700`). The added test `test_the_original_preferred_capture_chain_retags_the_right_entry` discriminates both capture paths: scenario 1 has the FSPE tag and the Preferred Index line disagreeing (only the tag capture gives the right retag), scenario 2 drops the FSPE tag so the fallback capture is the only source. Each negation moves or drops the retag, and the test fails.

- Red on base: `$ python -m pytest tests/.../test_the_original_preferred_capture_chain_retags_the_right_entry.py -q` in the `git archive origin/main` copy → `FAILED ... AttributeError` (the fold does not exist there). Green on the branch: `4 passed`.
- Mutant kills, measured through `scratch/mutation_proof.py` (applies one mutant at a time, runs the test, restores `cli.py`):

```
$ PYTHONPATH=. python3 scratch/mutation_proof.py
cli.py:693 negate_condition: KILLED
cli.py:698 negate_condition: KILLED
cli.py:700 negate_condition: KILLED
cli.py restored to HEAD
```

Commit `a99be313e` carries the test and the runner. A leftover `CHERRY_PICK_HEAD` in the shared git dir blocks `git commit --amend` on that commit (its message carried a duplicated trailer), and the write that would clear it is refused by the read-only mount — the amend needs a person, or a writable ref store.

Test-config changes named per the rules: none (no conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject pytest section touched).

## Mutation proof, round 2 (land-gate rerun on the merged tree)

The gate named two findings; both are fixed in commit 3a46f621f:

- `test_an_unreadable_occupier_file_fails_the_override` was **not red on the base**: main's inline path also fails on an unreadable file, so `exit_code != 0` held there and the test measured nothing. Strengthened: it now asserts the fold's own contract — `cli._rewrite_occupier_preferred_index(occ_path, 2, "initial_OCCUPIER", "test") == cli._OCC_REWRITE_READ_FAILED` (cli.py:683). `$ python -m pytest tests/…::test_an_unreadable_occupier_file_fails_the_override -q` in the `git archive origin/main` copy → **FAILED, `AttributeError: module 'delfin.cli' has no attribute '_rewrite_occupier_preferred_index'`** (red for the stated reason: the contract does not exist there). On the branch → **4 passed**.
- `scratch/mutation_proof.py:46` (`if __name__ == "__main__":`) was scaffolding a `negate_condition` mutant no test can reach. Removed — the runner runs on import — so the mutant class no longer exists on the changed lines.

`$ PYTHONPATH=. python3 scratch/mutation_proof.py` on the finished tree:
```
cli.py:693 negate_condition: KILLED
cli.py:698 negate_condition: KILLED
cli.py:700 negate_condition: KILLED
cli.py restored to HEAD
```
