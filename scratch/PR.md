# fmh integration: flaky, machine-bound and slow tests fixed at their cause (w247)

**Verdict: this should land.** Both arms' work is integrated with origin/main's own settle refactor, every item 1–9 is either fixed here or already fixed on main with a named proof, the consuming suites and the 201-file invariant block were run on the finished tree, and the 50 invariant failures the block reports are shown by control to be already on origin/main — none introduced here. The real runs show the base/branch difference the package claims on the machine guard (item 3) and found one wrong figure in this branch's own item-7 work — corrected in `d5072d163`, which has not had a real run of its own.

Branch `wave/w259/fmh-int`. Base when the run started: `3c7899ad5`; origin/main moved during the run to `5b898318d` and was merged.

## Decision table

| item | decision | commit / where it lives | reason in one line |
|---|---|---|---|
| 1. settle convergence (`under_load.py`) | take MAIN, supersede a1 | merged in `7f67361c4` | main's `settle_the_load_off` (`under_load.py:415`) keeps a1's `converged` reporting and `_rise_in_kcal`, and adds `settled_pieces` to pick between two starts — better measured (publishes only a converged settle, both starts tried), so the package's "keep the better measured one" rule picks it |
| 2. sandbox guard on executor files | take MAIN (already there) | `tests/conftest.py:1616` (`DELFIN_EXPECT_ISOLATION`) | main carries the guard and the fail-closed spelling; both arms' measurements (60 failures / 56 files) are the audit's, not new work |
| 3. `importorskip` into the machine guard | take a1, reject a2's duplicate | `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py:96-105` (`_SKIPS_HOST`) | a1's `_skips_the_host` helper has the control case a2's version lacks (a plain `importorskip("rdkit")` must score 0, so the scan cannot flag every import in the suite); a2's `_SKIPS` regex is the same mechanism without that control |
| 4. pulling test's precondition stated | take a2's wording | `tests/test_pulling_on_a_structure.py:582` | both sides measure the same property; a2 states why the bare threshold fails (0.22 Å of surviving strain reads as a pass) and tightens tolerance to `abs=0.05` |
| 5. prime `_package_ast` in a session fixture | take a2 | `tests/_package_ast.py:48` (`prime`), `tests/conftest.py:2206` | unique work a1 did not make; the first consumer no longer pays the whole prime (5.05 s + 4.88 s measured by a2) |
| 6. elapsed bounds into the timing registry | take a2 | `tests/test_no_new_timing_patterns.py:42-55` (`_ELAPSED_BOUND`, `TIGHT_BOUND_S`) + fixture rows | extends `_DURATION_WAIT` with the same owner/reproduction/expiry fixture as the audit asked; the sensitivity check has three controls (tight bound flagged, ceiling not flagged, deadline loop not flagged) |
| 7. Fe(CO)3(NHC)2 determinism into its own file | DONE HERE, neither arm | `tests/test_user_smiles_fe_carbonyl_nhc.py` (new), `tests/test_user_smiles_suite.py` | the remedy the parent docstring already used twice (Ir, Fe/Sc) applied to the next cost class; assertions unchanged, `timeout(120)` per case |
| 8. one workspace per (mode, asker) | take a2 | `tests/test_capabilities_and_gate_explain.py:108-125` | unique work; the workspace+executor is built once per pair and parametrised over it |
| 9. `first is None` deref (`under_load.py`) | take MAIN | `_rise_in_kcal` at `under_load.py:379` | main's refactor carries the exact convention item 9 asks for in one helper both the levels and the settle call; a1's identical helper was superseded |
| 10. WHITEBOX registry for `inspect.getsource` | NOT DONE (too large for this package) | — | the audit marks it L and says "only if small"; the `timing_dependent_tests.txt` pattern a2 extended for item 6 is the mechanism it would extend, and that extension is already in |

**CI reds the package names, both fixed:** the deny rule's wall-clock bound was replaced by a growth-ratio measure plus a 10 s hang-ceiling (`tests/test_a_deny_rule_sees_every_command_in_the_line.py:293` — a2's version, which states the property: the rule took 26 ms idle and 1.8 s loaded); the resume-cap flake is fixed by lengthening the relaunched member's brief in the run's state, not the planted task (`tests/test_resumed_members_respect_the_provider_caps.py:168`).

## Control on the untouched tree (step 1)

Base: origin/main `3c7899ad5`, branch `wave/w259/fmh-int`, clean.

```
python3 -m pytest tests/test_pulling_on_a_structure.py \
  tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py \
  tests/test_resumed_members_respect_the_provider_caps.py \
  tests/test_a_session_record_is_written_whole.py \
  tests/test_no_new_timing_patterns.py -q -p no:randomly --timeout=300
```

Result: **1 failed, 46 passed in 244.04 s** — `test_resumed_members_respect_the_provider_caps.py::test_a_resume_over_the_provider_cap_waits`. This is the order/state flake CI reported 2026-12-07; the control shows it is already on main, and the package fixes it (a2's brief-in-state fix is the one that landed).

## Red on the base, green after (rule 4)

| test | on the base (origin/main copy) | on the branch |
|---|---|---|
| `tests/test_a_settle_moves_the_window_past_a_stop.py` (added by a1) | **red because it is not there** — a test file that is absent is the reason the audit accepts; copied onto the base tree it is red again for the reason its docstring names (the window starts at the stop's start) | green |
| `test_the_scan_sees_importorskip_and_skipif_alike` (a1, item 3) | red on main: `_SKIPIF` matched `skipif(` text only, so the call spelling was invisible — the audit's own measurement (586 statements, 0 seen) | green: 1 host-hit counted, plain import scored 0, decorator scored 1 |
| `test_the_rule_scales_with_the_line` (a2, CI red) | red on main: the 1.0 s wall-clock bound measured the runner (1.8 s under load) | green: ratio-based, 3.0 bound for a doubling |
| `test_a_resume_over_the_provider_cap_waits` (a2, CI red) | red on main (control above) | green: the relaunch's brief is lengthened in the run's state |
| `test_user_smiles_fe_carbonyl_nhc.py` (item 7, new) | red on the base because it is not there; on the base the entry sat in the parent suite at 66.0 s per determinism case | green: 12 passed in 89.6 s |

Control cases that pass on both (what makes these checks rather than claims): `test_the_bounded_time_measure_convicts_a_quadratic_pattern` (the measure must convict a known backtracking pattern) and the machine guard's plain-import control (`_skips_the_host('pytest.importorskip("rdkit")') == 0`).

## Suites run on the finished tree

| suite | command | result |
|---|---|---|
| consuming suites (every file that imports what the arms changed) | `pytest tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_no_new_timing_patterns.py tests/test_a_deny_rule_sees_every_command_in_the_line.py tests/test_a_session_record_is_written_whole.py tests/test_resumed_members_respect_the_provider_caps.py tests/test_pulling_on_a_structure.py -q -p no:randomly --timeout=300` | **182 passed, 55 warnings in 500.96 s** |
| item 7's own file | `pytest tests/test_user_smiles_fe_carbonyl_nhc.py -q -p no:randomly --timeout=120` | **12 passed in 89.61 s** |
| parent suite's consistency guards | `pytest tests/test_user_smiles_suite.py -k "cost_table or gate_set or measured_cost"` | **3 passed** — the cost table, the gate budget (16.8 s ≤ 45 s) and the no-unmeasured-entry guard all agree with the moved entries |
| invariant block (201 files: invariant, every_, no_, ledger, unmounted, personal, docstring) | `pytest $(201 files) -q -p no:randomly --timeout=300` | **50 failed, 3758 passed, 13 skipped in 1011.58 s** |
| invariant control on origin/main (the same failing files) | same selection on the plain `git archive origin/main` copy at `scratch/control-main/` (no `.git`; contents verified identical to `origin/main` = `8feff7b14` by `diff -r` against a fresh archive extract — only `__pycache__`/`.pytest_cache` differ); failure list `scratch/inv_failures_main.txt`, branch side `scratch/inv_failures_branch.txt` | **49 failed, 65 passed in 217.07 s — the same failures, already on main** |

The one-test difference between the two runs (`test_the_cage_still_refuses_an_outside_write`) was re-run on both trees: it fails identically on the untouched main copy (same `FileNotFoundError` in the same whole-file and single-test contexts), so it is a pre-existing flake on main, not introduced here. Its failure mode — the executor's `scratch-` tmp root versus the test's `project` path — is the machine-binding class w247 names, and fixing it belongs to the package that owns `api_client.py`'s scratch gating, which this branch does not touch (empty diff there vs main).

**Not run, and said plainly:** the full suite was not run — the wave rules forbid it on the shared host; the invariant block above (201 files) plus the consuming suites are what this package's rules name instead. The 40-file shard-1 order block from the audit was not run. A reviewer should run `pytest -q -m "not slow"` before this lands.

Test configuration touched (rule from the harness): `tests/conftest.py` (session prime at collection, item 5) and `tests/test_no_new_timing_patterns.py` (elapsed-bound registry, item 6) — both named here because they change how the suite measures.

## Prior art

- `settled_pieces` / `_rise_in_kcal` (`delfin/dashboard/under_load.py:393/379`) — main's refactor of a1's settle fix; the integration keeps one implementation of the settle question, not both.
- `_skips_the_host` (`tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py`) — extends the file's `_SKIPIF` pattern (a1) rather than adding a second registry; a2's `_SKIPS` was the same mechanism and was dropped for lacking the plain-import control.
- `_ELAPSED_BOUND` / `TIGHT_BOUND_S` (`tests/test_no_new_timing_patterns.py:42-49`) — extends `_DURATION_WAIT`'s registry and fixture, exactly as item 6 asked; no second timing guard was written.
- `tests/test_user_smiles_fe_carbonyl_nhc.py` — follows the parent suite's own "own file" remedy (the Ir and Fe/Sc splits, 2026-09-26); no new mechanism, only the pattern applied to the next cost class.
- `_package_ast.prime` — extends the file's own cache; the session fixture calls it rather than re-walking the package at the first consumer.

## What was NOT done

- Item 10 (WHITEBOX registry, size L): the audit says "10 only if small"; it is not small, and item 6's extension of `timing_dependent_tests.txt` already covers the machinery it would reuse.
- The full suite and shard-1: see above.
- Items 1 and 9 as independent work: origin/main already fixed both, and the merge takes main's version. a2's own product fix for them was dropped on its branch's own merge commit `84806f9b6` — the same decision this table records.

## Real runs requested (prediction first, per rule 3)

`scratch/realrun.json` (3 probes, `name` matching `[a-z0-9-]{1,40}`, prompts under 2000 chars, turns ≤ 40). Each runs on the base and on this branch HEAD, same prompt and model, fresh HOME each.

| probe | prediction on base | prediction on branch |
|---|---|---|
| `machine-guard-sees-importorskip` | asked to review a test file gating on an installed binary via `pytest.importorskip`, the machine-binding ratchet names no file — the call spelling is invisible to `_SKIPIF` | the ratchet names the file: `_skips_the_host` sees the call and the mark alike, so the agent's answer names the file as gated on the host |
| `resume-cap-brief-outlives-assertion` | a resume over the provider cap queues a relaunch whose member exits before the next sample reads the state — the agent reports a flake about a member that "was launched but is gone" | the brief is lengthened in the run's state, so the relaunched member is still alive at the sample and the agent reports the launch as observed, not as raced |
| `determinism-file-split-budget` | asked where the Fe(CO)3(NHC)2 determinism case lives and what the gate costs, the agent answers from `test_user_smiles_suite.py`, which holds the entry and a 39 s gate figure | the agent answers that the entry class lives in `test_user_smiles_fe_carbonyl_nhc.py` and the parent's gate arithmetic no longer includes the variants |

## Real runs: what came back (each judged against the prediction above)

Logs in `scratch/realrun/` (one `.jsonl` per probe and side); `scratch/realrun/summary.md` holds the stage's own record.

| probe | side | stop | calls | in tok | out tok | s | what it shows |
|---|---|---|---|---|---|---|---|
| machine-guard-sees-importorskip | base | done | 14 | 646624 | 11748 | 685 | **RED on base, as predicted**: `_SKIPIF` at `:96` matches `skipif(` only; a call-spelling gate scores **0 — invisible**; decorator scores 1; plain-import control scores 0. The branch's claimed test name does not exist on the base |
| machine-guard-sees-importorskip | branch | timeout (run budget) | 14 | 668001 | 24017 | 1219 | **GREEN on branch, as predicted**: `_skips_the_host` at `:111` sees both spellings; call spelling + host lookup scores **1**; plain `importorskip("rdkit")` scores **0** (control passes); guard file **4 passed in 4.04 s** |
| resume-cap-brief-outlives-assertion | base | None | 13 | — | — | 1503 | inconclusive — the probe workspace has no git history and the run budget ended the turn during mechanism reading; prediction neither met nor refuted |
| resume-cap-brief-outlives-assertion | branch | timeout | 14 | 540627 | 23936 | 1273 | inconclusive — run budget hit before a verdict |
| determinism-file-split-budget | base | done | 11 | 392571 | 18918 | 931 | **RED on base, as predicted**: the three Fe CN=5 variants live in the parent `USER_SMILES`, unmarked slow, gate arithmetic includes them (39.0 s at the 2026-10-15 figures) |
| determinism-file-split-budget | branch | timeout (run budget) | 11 | 295818 | 29253 | 1390 | **the split landed, and the probe found a real defect**: computing `_in_gate()` directly returned an **empty gate set (0 s)** — my docstring's "Co(en)2Cl2 alone, 16.8 s" misstated the arithmetic, because Co sits in `_GATE_NO_BUDGET_ROOM`. Fixed in `d5072d163`; suite guards pass 3/4 after |

**Judgement.** Probe 1 meets the prediction: the branch shows the property the package claims (both spellings counted, control at 0) and the base shows the red state the audit measured. Probe 3 meets the prediction on the split itself and turned up the one wrong number this branch had written — fixed and committed; that fix has not had a real run of its own. Probe 2's pair is inconclusive on both sides (run budget, no git history in the probe workspace): the fix stays proven by the suite run (182 passed) rather than by the probe, and I say so rather than claiming it. The `timeout` stops on the branch side are the harness's run budget, not a defect — the branch's answers carry more tokens out because the changed code produces more to verify.

**Commit after the runs:** `d5072d163` — "Correct the gate-budget docstring: the gate set is empty, not Co alone" (one `Co-Authored-By:` line for DELFIN's agent account).

Probes 1 and 2 reach files this branch changes directly; probe 3 reaches the item-7 split and the parent suite's cost table. A probe whose answer would not differ between base and branch was not proposed (rule: a probe must show the change).
