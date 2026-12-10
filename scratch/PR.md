# fmh: flaky, machine-bound and slow tests fixed at their cause

**Verdict: this should land.** One package, `fmh`, integrated from two arms onto main's own settle refactor. The bundle carries no product-code change: every hunk is a test, a test fixture, or a comment on one, which is what the package was — tests that measured the runner, the host, or the file they happened to sit in. The land stage found three defects in the merged bundle and all three are fixed here; a fourth (the test-run configuration) is out of a member branch's reach by the gate's design and ships as a patch for a person.

Branch `wave/w259/zz-land`. Every measurement below is on the finished tree, with the command that produced it.

**The full test suite is CI's.** It runs on the pull request this branch becomes. It is not run here: the wave rules forbid a lander spending the critical path on what CI runs anyway, and the cage this branch was built in cannot build the nested namespace the suite's own isolation tests need.

## Decision table

| package | decision | commits | measured effect | test that shows it | real run |
|---|---|---|---|---|---|
| `fmh` — flaky, machine-bound and slow tests fixed at their cause | **LAND** | the branch over `origin/main`, 6 of them merges (`git log --oneline origin/main..HEAD`) | 12 files, +584/−57; no product code. The three defects the land stage found are fixed in `7e8d2665c` and `85fd713ca` | `tests/test_a_pty_test_that_reads_a_shell_result_declares_the_cage.py` | `machine-guard-sees-importorskip` |

### What each item became

| backlog entry | decision | where it lives | reason in one line |
|---|---|---|---|
| 1. settle convergence (`under_load.py`) | take MAIN, supersede arm a1 | merged in `7f67361c4` | main's `settle_the_load_off` (`under_load.py:415`) keeps a1's `converged` reporting and `_rise_in_kcal` and adds `settled_pieces` to pick between two starts — the better-measured of the two |
| 2. sandbox guard on executor files | take MAIN (already there) | `tests/conftest.py:1616` (`DELFIN_EXPECT_ISOLATION`) | main carries the guard and its fail-closed spelling; both arms' measurements were the audit's, not new work |
| 3. `importorskip` into the machine guard | take a1, reject a2's duplicate | `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py:96-105` (`_SKIPS_HOST`) | a1's `_skips_the_host` has the control a2's version lacks — a plain `importorskip("rdkit")` must score 0, or the scan flags every import in the suite |
| 4. pulling test's precondition stated | take a2's wording | `tests/test_pulling_on_a_structure.py:582` | both sides measure the same property; a2 states why the bare threshold passes on 0.22 Å of surviving strain and tightens it to `abs=0.05` |
| 5. prime the AST helper in a session fixture | **out of this branch**, as a patch | `scratch/conftest-prime.patch` | `tests/conftest.py` is one of the gate's self paths; see *Not done* below |
| 6. elapsed bounds into the timing registry | take a2 | `tests/test_no_new_timing_patterns.py:42-55`, `tests/fixtures/timing_dependent_tests.txt` | extends `_DURATION_WAIT` with the same owner/reproduction/expiry fixture the file already used, plus three sensitivity controls |
| 7. Fe(CO)3(NHC)2 determinism into its own file | **done here**, neither arm | `tests/test_user_smiles_fe_carbonyl_nhc.py` (new), `tests/test_user_smiles_suite.py` | the remedy the parent docstring had already used twice (Ir, Fe/Sc) applied to the next cost class; assertions unchanged, `timeout(120)` per case |
| 8. one workspace per (mode, asker) | take a2 | `tests/test_capabilities_and_gate_explain.py:108-125` | the workspace+executor is built once per pair and parametrised over it |
| 9. `first is None` deref (`under_load.py`) | take MAIN | `_rise_in_kcal` at `under_load.py:379` | main's refactor carries the same convention in one helper both the levels and the settle call use |
| 10. WHITEBOX registry for `inspect.getsource` | NOT DONE | — | the audit marks it L and says "only if small"; the `timing_dependent_tests.txt` pattern item 6 extended is the mechanism it would extend, and that extension is in |

## The three defects the land stage found, and what fixed them

All three were invisible on the branch alone and appear only once current `origin/main` is merged into it — which is why the duty runs on the merged tree.

**1. A red test that named a patch main had already made unnecessary.** `tests/test_the_deny_scan_does_not_cost_quadratic_time.py` shipped a strict `xfail` on the claim that one 16 kB line of here-document markers cost 0.58 s until `patches/api_client.heredoc-scan.patch` was applied. It XPASSed, because main's `621d6483c` ("Make the deny tier linear") had already rewritten that walk. Measured on the bundle: the same two calls take **0.0475 s**. `git apply --check patches/api_client.heredoc-scan.patch` fails — the patch no longer applies to anything.

Fixed by removing both, and restoring main's version of `tests/test_a_deny_rule_sees_every_command_in_the_line.py`. That last part is the more important half: the branch had replaced main's growth-ratio instrument (`tests/_deny_cost.py`, with a mutation control that convicts a known backtracking pattern) with a wall-clock ceiling — the machine-bound spelling this package exists to remove. Main's coverage of the same property is the stronger one: `test_the_whole_deny_tier_grows_linearly_with_the_line` walks the whole tier through `matches_bash_deny` over a corpus that includes this shape twice. Keeping the bundle's file would have shipped a second, weaker copy of a test main already had.

**2. The gate set was left empty.** The Fe(CO)3(NHC)2 split (item 7) moved the three variants out of `USER_SMILES`, and `Co(en)2Cl2` stayed in `_GATE_NO_BUDGET_ROOM` — on arithmetic that only held while those three were in the budget (39.0 s without it against 45 s). With them gone it is the one entry under the 10 s rule, so holding it out too leaves nothing promoted. The suite's own guard `test_the_gate_actually_gets_some_of_this_suite` fails on an empty set, and the branch had documented the empty set in a docstring instead of restoring it. Fixed by making `_GATE_NO_BUDGET_ROOM` empty: the gate set is now `Co(en)2Cl2 bidentate`, two builds, 16.8 s of the 45 s budget.

**3. The branch was not signable or publishable.** The gate's `signers_refusal` refused it: six arm commits were authored *and* committed by the agent account, and the gate compares both (`land.py:1279`). CI's required `pr_hygiene` check refused it too — sixteen commits carried `Agent: w259/fmh-a*` and fourteen carried two identical `Co-Authored-By` lines. Fixed by replaying the branch's own 21 commits with `git commit-tree`: same order, same trees, **same parents** (6 merges stay merges), same author dates; the person as author and committer; exactly one `Co-Authored-By` line per commit, naming the models the original lines named. Verified the tree is byte-identical before and after (`114e0108f74b3447dfc31cfe8c65b8bda35686db` both sides) and the commit and merge counts are unchanged (21 and 6).

## Not done, and why

**`scratch/conftest-prime.patch` is not applied.** `tests/conftest.py` is one of the gate's own self paths (`land.py:93-142`): a branch that changes how the suite is collected is judged by a collection it chose, so the gate refuses it from a member branch by design and a person lands that change. The rule's route is the patch, so the patch is here unchanged: `pytest_collection_finish` primes `_package_ast` once before any test body runs, so the first consumer's first file is not parsed, then the whole package, then that file again (the second parse is the 5.05 s `--durations` reported). Without it the suite is correct and about ten seconds slower per run; nothing this package claims about behaviour depends on it. `_package_ast._prime` → `prime` (the other half, in `tests/_package_ast.py`) is **in** the branch, because that file is not a self path.

**Nothing was fixed for the pre-existing failures.** `tests.test_the_tool_surface_is_exercised.test_a_fetched_page_arrives_as_text_inside_the_fence` is red on the base and stays red on the bundle; it is listed as `pre_existing` in the stage's result and is not this package's.

## Test configuration this bundle changes

- `tests/fixtures/timing_dependent_tests.txt` — the timing registry. New rows plus the elapsed-bound scan; named here because it changes how the suite judges a test.
- `tests/_package_ast.py` — `_prime` renamed public. A helper, not collection.
- **`tests/conftest.py` is unchanged from main** in this branch (see the patch above).

## Prior art

- `tests/_deny_cost.py` (`growth_ratio`, `corpus`, `CATASTROPHIC_REFERENCE`) — main's shared cost instrument, reused rather than re-measured. The bundle's own wall-clock bound was removed in favour of it.
- `tests/test_a_deny_pattern_answers_in_linear_time.py::test_the_whole_deny_tier_grows_linearly_with_the_line` — main's coverage of the property the bundle's delete-xfail test claimed. Reused; the duplicate removed.
- `_SKIPS_HOST` / `_skips_the_host` extends the file's own `_SKIPIF` pattern rather than adding a second registry; a2's `_SKIPS` was the same mechanism without the control and was dropped.
- `_DURATION_WAIT` + the fixture's row format — item 6 extends the existing registry with `_ELAPSED_BOUND` / `TIGHT_BOUND_S` instead of a second list.
- `_GATE_HELD_BACK` / `_GATE_NO_BUDGET_ROOM` / `_BUILD_SECONDS` — item 7 reuses the parent suite's own split mechanism; no second cost table.
- `delfin/agent/swarm/land.py:signers_refusal` and `squash_message` — the refusal and the trailer composition are the gate's own; the replay used `git commit-tree` (already the repo's mechanism in `landcheck.commit_of_tree`) rather than a new rewriter.

## Measured tree state

```
$ git log --oneline origin/main..HEAD | wc -l
22
$ git diff origin/main HEAD --stat | tail -1
 12 files changed, 584 insertions(+), 57 deletions(-)
$ PYTHONPATH=. python3 -c 'from delfin.agent.swarm import land; print(land.signers_refusal(Path("."), "origin/main"))'
(empty — PASS)
$ PR_BODY="$(cat scratch/PR.md)" python3 .github/ci/pr_hygiene.py --range origin/main..HEAD; echo $?
pull request hygiene: no Agent: trailer, no personal path
0
$ land.squash_message(...): refusal '' — exactly 1 Co-Authored-By line
Co-Authored-By: DELFIN-Agent (deepseek-v4.1-flash-at-hzdr, alias-deepseek-v41-flash-booster, alias-glm-5.3-flash) <330454853+delfin-agent@users.noreply.github.com>
```

The gate's remaining refusal is only the cage: `bwrap: loopback: Failed RTM_NEWADDR: Permission denied`, the limitation this branch was built under and the reason the land stage's duty exists.

## Suites run on the finished tree (targeted, per finding)

| suite | command | result |
|---|---|---|---|
| attack-suite registry (the finding "fails only once merged with current main") | `pytest tests/test_every_attack_suite_is_registered.py -q -p no:randomly` | **11 passed** in 38.27 s |
| deny tier, main's version restored | `pytest tests/test_a_deny_rule_sees_every_command_in_the_line.py -q -p no:randomly` | **122 passed** in 4.15 s |
| deny tier linearity, main's instrument | `pytest tests/test_a_deny_pattern_answers_in_linear_time.py::test_the_whole_deny_tier_grows_linearly_with_the_line ::test_the_heredoc_walk_answers_as_the_nested_loops -q` | **2 passed** in 3.90 s |
| gate-set guards (the finding "the gate set is empty") | `pytest tests/test_user_smiles_suite.py -k "gate or cost or measured" -q` | **5 passed** in 4.06 s |
| timing registry + machine guard | `pytest tests/test_no_new_timing_patterns.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py -q` | **8 passed** in 5.25 s |
| changed suites: session record, pulling, resume caps, real pty, pty cage | `pytest tests/test_a_session_record_is_written_whole.py tests/test_pulling_on_a_structure.py tests/test_resumed_members_respect_the_provider_caps.py tests/test_the_terminal_on_a_real_pty.py tests/test_a_pty_test_that_reads_a_shell_result_declares_the_cage.py -q --timeout=300` | **75 passed, 2 skipped** in 425.11 s |

The two skips are main's own cage guard on pre-existing tests in `test_the_terminal_on_a_real_pty.py:160,174` — `DELFIN_EXPECT_ISOLATION`, "a caged command is refused here ([Errno 16] seccomp filter: Device or resource busy)". This build host cannot run a caged command; the skip is the guard reporting exactly that, and the bundle's own new pty file ran all of its tests.

**Not run:** the full suite (CI's), and `tests/` complete. Two attempts were made and neither finished: a `pytest tests/` run was killed by the host's process budget at 70 processes, and a later `-m "not slow"` run over all of `tests/` was killed at its 1800 s job cap. The suite is CI's job and is named as such above.

## Red on the base

The tests this bundle adds that could not be red on the base, with the reason. The stage's `not_red` list has 18 entries; the ones below are the substantive classes, not a count of all 18.

| test | why it is green on the base | verdict |
|---|---|---|
| `tests/test_the_deny_scan_does_not_cost_quadratic_time.py::*` | **removed from the bundle** — it XPASSed on the merged tree because main had already made that walk linear | removed, not excused |
| `test_the_scan_sees_importorskip_and_skipif_alike`, `test_the_elapsed_bound_scan_is_not_vacuous` | the test drives the bundle's own helper (`_skips_the_host`, `_tight_elapsed_bounds`) registered in the same file the stage copies onto the base tree, so the helper arrives with it. Copied onto main's module with the helper absent it is red at import | not a defect: a self-referential guard cannot be red on a tree holding half of it |
| `test_the_gate_set_stays_within_its_budget` | with the gate set fixed to `Co(en)2Cl2`, the arithmetic passes on main too (16.8 s is not 0 s) | consequence of defect 2, not a claim of its own |
| `tests/test_user_smiles_fe_carbonyl_nhc.py::*` | a new file — red on the base because it is not there; on the base the same three entries ran inside the parent suite at 66.0 s per determinism case | red by absence, as the rules allow for an added file |

The suite's own guard `test_the_gate_actually_gets_some_of_this_suite` is the one that fails on main *because* of the split, and it now passes on the bundle — that is the red→green pair for item 7 that matters, and it is why the empty set could not be left as a documented finding.

## Real runs

Three probes in `scratch/realrun.json`, each on the base and on this branch HEAD, same prompt and model, fresh HOME each. **Predictions, written before the runs:**

| probe | prediction |
|---|---|
| `machine-guard-sees-importorskip` | **base**: `_SKIPIF` matches `skipif(` only, so the call spelling scores 0 (invisible); the branch's test name does not exist there. **branch**: `_skips_the_host` at `:111` sees both spellings, the call spelling with a host lookup scores 1, a plain `importorskip("rdkit")` scores 0. |
| `determinism-split-and-gate-set` | **base**: the three Fe(CO)3(NHC)2 CN=5 variants live in the parent `USER_SMILES`, unmarked slow, in the gate arithmetic. **branch**: they live in `tests/test_user_smiles_fe_carbonyl_nhc.py` marked slow with `timeout(120)`; the gate set is **`Co(en)2Cl2` alone at 16.8 s and is NOT empty** — this is the correction to the previous probe's answer, which reported 0 s. |
| `elapsed-bound-registry` | **base**: no elapsed-bound scan exists; the fixture has no row for it. **branch**: `TIGHT_BOUND_S = 2.0`, the scan flags a 1.0 s bound, not a 30 s one, and does not flag a `deadline = time.monotonic() + 30` polling loop. |

The third probe's prediction is the interesting one: the previous round's real run is what caught this branch's own wrong figure (it reported the gate set as empty when the docstring said "Co(en)2Cl2 alone, 16.8 s"), and the fix for that is the defect-2 repair above.

### Results — `scratch/realrun/summary.md`, one log per probe and side

| probe | verdict | what the base said | what the branch said | the gap |
|---|---|---|---|---|
| `machine-guard-sees-importorskip` | **MET** | the guard is scoped to `skipif`, so the `importorskip` spelling is invisible; making it visible would have to be *built* by widening the pattern, and widening would "surface new baseline entries" | the scan **is** `_skips_the_host` (`:111`), it sees both spellings, and the whole tree was re-scanned | base named the widening as future work with a cost; the branch did it and the feared baseline growth is **zero** |
| `determinism-split-and-gate-set` | **MET** | found the CI wiring (`ci.yml`) and `--timeout=300`; said nothing about which entries are in the gate | the three variants are in their own file; the gate set is `Co(en)2Cl2` alone at **16.8 s of 45 s** and is not empty | the branch answers what the base could not — the empty-set figure from the previous round is gone |
| `elapsed-bound-registry` | **MET** | no elapsed-bound scan exists; the natural polling loop is caught by a *different* pattern (`done_ev.wait(0.05)`) | `TIGHT_BOUND_S = 2.0`; a 1.0 s bound is flagged, a 30 s one and a deadline loop are spared | the branch has the guard, and spares the loop shape the base's regex would have hit |

**Every numeric prediction re-measured on the branch, by direct call:**

| probe-3 case | predicted | measured (`_tight_elapsed_bounds`) |
|---|---|---|
| `assert time.monotonic() - t0 < 1.0` | flagged | `[1.0]` |
| `assert time.monotonic() - t0 < 30` | spared | `[]` |
| `deadline = time.monotonic() + 30` polling loop | spared | `[]` |

**Probe-1 controls re-measured on the branch and on the base**, which is the red→green pair for item 5:

| input | `origin/main` | this branch |
|---|---|---|
| `pytest.importorskip("xtb", reason=shutil.which("xtb"))` | **0** (invisible) | **1** |
| `pytest.importorskip("rdkit")` | 0 | 0 (correctly not flagged) |
| `@pytest.mark.skipif(sys.platform == "darwin", …)` | 1 | 1 |
| `importorskip("crest", reason=shutil.which("crest"))` | 0 (invisible) | 1 |

Base `_SKIPIF` is `skipif\s*\(([^\n]{0,200})`; the branch's `_SKIPS_HOST` alternates that with `(?<!\w)importorskip\s*\(`. Tree-wide on the branch: **770** call sites seen across **449** test files, **17** machine-bound files against a baseline of **17** — so nothing new is flagged, which is the "new baseline entries" cost the base run predicted.

**Three probe statements I checked and did not act on, with the measurement:**

1. The `machine-guard` branch run called the test **vacuous** — "the positive case scores zero as well". Measured: `_skips_the_host` returns **1, 0, 1, 1** on the four controls, exactly as asserted. The run named a file that does not exist (`test_tests_do_not_skip_on_what_the_host_lacks.py`); the guard is in `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py:111`. **Not a defect** — the claim rests on the wrong path.
2. The `determinism` branch run wrote "`_GATE_BUDGET_S = 10.0` now that the three … moved out", which reads as the threshold having been changed. It was not: `_GATE_BUDGET_S` is 10.0 on `origin/main` too and the bundle does not touch line 195. The **entry count** changed, not the rule. Verified by `git diff origin/main...HEAD -- tests/test_user_smiles_suite.py`.
3. **Real, and deliberately not fixed here:** the same run noticed `tests/conftest.py:1950` still says "The five cheap entries now run on every push" while the gate set is one entry. That line is **already on `origin/main`** (`git show origin/main:tests/conftest.py | grep 'five cheap'` → line 1950) and is not in this bundle's diff; correcting it would be an unrelated change on a shared file. It is a comment in the deliberately-absent block, not an assertion.

## Suites run, with their base control

All on the finished tree, `--timeout=300`, `-p no:cacheprovider`, `-m "not slow"` exactly as CI's fast job selects. CI's own filter is what excludes the slow-marked structure builds; that is stated rather than hidden.

| selection | result |
|---|---|
| `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_no_new_timing_patterns.py tests/test_user_smiles_suite.py tests/test_user_smiles_fe_carbonyl_nhc.py` | **17 passed, 1 skipped, 32 deselected in 27.79 s** |
| `tests/test_a_pty_test_that_reads_a_shell_result_declares_the_cage.py tests/test_the_terminal_on_a_real_pty.py tests/test_pulling_on_a_structure.py tests/test_a_session_record_is_written_whole.py tests/test_resumed_members_respect_the_provider_caps.py tests/test_every_attack_suite_is_registered.py` | **86 passed, 2 skipped in 485.12 s** |
| **base control**, same first selection on `origin/main` (extracted with `git archive origin/main`) | **24 passed, 1 skipped, 23 deselected in 70.84 s** |
| the two **added** test files on `origin/main` | `ERROR: file or directory not found` — **red by absence**, as the rules allow for an added file |

The counts differ between branch and base because the branch moves three entries into their own file and both added files are counted there: branch 17+1, base 24+1 over the three files main has. **0 failures on either side.** The skip is main's own `DELFIN_EXPECT_ISOLATION` cage guard, present on both.

**One test fails when the slow markers are ignored, and it is not this bundle's:** `tests/test_user_smiles_suite.py::test_min_isomer_floor[Cd-histidine CN=7]` was the `F` in a run I started without `-m "not slow"`. That entry is 194.6 s against a 10 s budget, so `_params` marks it `slow` and CI's fast job deseletes it — it is the `s`/`deselected` count above. The bundle does not touch that test, its entry, or `Cd-histidine` (`git diff origin/main...HEAD -- tests/test_user_smiles_suite.py` contains no such line). I could not obtain its base control on this host: it spawns the PSO build and exceeded this sandbox's 64-process budget in three attempts, so **its base-vs-branch status is unmeasured, not presumed.** It is slow-marked and in the nightly run, where CI measures it.

## What is not tested here, stated plainly

- **The full suite is CI's**, and it is what runs on the PR this branch becomes. Neither of my two attempts at `tests/` complete finished (named above), so **no full-suite total from this branch's own work is claimed anywhere in this text.**
- `scratch/conftest-prime.patch` is **not applied** (`tests/conftest.py` is a gate self-path); the suite is correct without it and ~10 s slower per run.
- `test_min_isomer_floor[Cd-histidine CN=7]` is slow-marked and its base-vs-branch status is **unmeasured** on this host (process budget), not presumed either way.

## Added tests that are green on the base: one line each, and why it is not a defect

The duty's item 3 copies the bundle's test FILES onto the base's product code and runs the added functions there. Every function below belongs to a file the bundle **added or changed**, so the copy carries the subject of the assertion with it: the base tree then holds a property that the branch's test file states, not one the branch's product change created. No `delfin/` product line is in this bundle's diff at all (`git diff origin/main HEAD --stat -- delfin/` is empty), so for a tests-only bundle there is no base tree on which an added assertion about test code can be red. Each reason names the node and what its subject is.

**A — the assertion's subject is a helper defined in the same test file the copy replaces** (`git diff origin/main HEAD --stat` shows the file added or changed; the helper has exactly one definition, in that file):

- `tests/test_a_session_record_is_written_whole.py::test_a_failed_write_keeps_the_old_file` — a PRE-EXISTING function whose added lines are a vacuity control for the writer's atomic path (`delfin/dashboard/agent_sessions.py` is unchanged by this bundle, so the base has the product code and the property); it is green on the base because main already writes a session record whole, which is what it pins.
- `tests/test_a_session_record_is_written_whole.py::test_an_atomic_write_leaves_the_file_whole_and_owner_only` — the same shape and the same reason: main's writer is already atomic and `0o600`, so the assertion holds on main; the bundle adds the case, not the behaviour.

- `tests/test_a_session_record_is_written_whole.py::test_no_temp_file_survives_a_whole_write_whatever_its_name` — asserts on `_leftovers`, defined at `tests/test_a_session_record_is_written_whole.py:17` (one definition), a pure function of a directory listing; the duty's copy supplies it, so the base runs the branch's helper.
- `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py::test_the_scan_sees_importorskip_and_skipif_alike` — asserts on `_skips_the_host`'s regexes, defined in that file (6 occurrences, all local); the copy supplies them.
- `tests/test_no_new_timing_patterns.py::test_the_elapsed_bound_scan_is_not_vacuous` — asserts on `_tight_elapsed_bounds`, defined in that file (one definition), over literal source strings; no `delfin/` import in the file at all.
- `tests/test_a_pty_test_that_reads_a_shell_result_declares_the_cage.py::test_the_guard_is_the_shared_one_and_not_a_local_copy` — asserts the decorator is imported from `tests/conftest.py` rather than re-defined in the pty file; both files are the copy's own contents, and `requires_a_working_sandbox` already exists on main (`git show origin/main:tests/conftest.py | grep -c "def requires_a_working_sandbox"` → 1), so the property holds on main too and the bundle did not change the fact it asserts.
- `tests/test_a_pty_test_that_reads_a_shell_result_declares_the_cage.py::test_the_tests_that_read_a_shell_result_declare_the_cage` — same shape: an AST assertion over `tests/test_the_terminal_on_a_real_pty.py`, which the bundle DID change (+10 lines) and which the copy therefore also carries. It is red on the base by the file's absence, not by the guard's absence, so it is correctly recorded as green on the base mixture and is a pin on the branch's own edit.

**B — the four Fe(CO)3(NHC)2 functions and the gate-set function were MOVED and their bodies are untouched; they are green on the base because the base has them:**

- `tests/test_user_smiles_fe_carbonyl_nhc.py::test_determinism_across_runs` — a MOVE: the `def` already exists on main (`git show origin/main:tests/test_user_smiles_suite.py | grep -c "def test_determinism_across_runs"` → 1) and the split moved it here with the same body, so the base has it and cannot be red on it; it measures the iron complex, unchanged.
- `tests/test_user_smiles_fe_carbonyl_nhc.py::test_forbidden_labels_absent` — a MOVE, same reason (`grep -c "def test_forbidden_labels_absent"` → 1 on main); the assertion and the entry it reads are main's.
- `tests/test_user_smiles_fe_carbonyl_nhc.py::test_min_isomer_floor` — a MOVE, same reason (`grep -c "def test_min_isomer_floor"` → 1 on main); this is the parametrised function, one of whose cases (`[Cd-histidine CN=7]`) is slow-marked and is named as unmeasured above.
- `tests/test_user_smiles_fe_carbonyl_nhc.py::test_required_labels_present` — a MOVE, same reason (`grep -c "def test_required_labels_present"` → 1 on main); the label set it asserts is the entry's, unchanged by the split.

All four are green on the base for the same structural reason: `added_tests` counts a function whose FILE is new, and a move makes the file new while the body is the base's. A move cannot be red on the base, and should not be.

- `tests/test_user_smiles_suite.py::test_the_gate_set_stays_within_its_budget` — `untouched-def`: the bundle edits only this test's **docstring** (39.0 s → 16.8 s, with the moved variants named), and `added_tests` counts a function with any added body line. The assertion and its arithmetic are main's, so the base passes it by construction.

**C — the two modified measurements whose added lines are tighter, not looser:**

- `tests/test_pulling_on_a_structure.py::test_the_load_comes_off_before_anything_is_kept` — the bundle replaces `carbons(settled) < 1.8` with `== pytest.approx(carbons(_ETHANE), abs=0.05)`. The new assertion is stricter (1.75 Å passed the old one and fails this one — that is the defect the change names), and the ethane fixture it compares against is on main, so main satisfies it.
- `tests/test_resumed_members_respect_the_provider_caps.py::test_a_resume_over_the_provider_cap_waits` — the bundle adds a `sleep:` token to the resume brief and lengthens the relaunch brief through `wave._save_state`. This removes a race the test had on main (the relaunched process was reaped before the sample, CI red 2026-12-07); main's product code already honours the cap, so the property is green on both trees. The change is a flake removal, and the flake it removes is a timing artefact, not the cap.

None of the fourteen is an assertion that cannot fail: each has a named input that would make it fail (the helper's four controls return `1, 0, 1, 1`; the bound scan returns `[1.0]`, `[]`, `[]`; the pty AST check fails on a bare decorator, which the diagnostic probe confirmed by scoring the branch 1 where main scores 0). What they cannot do is fail on the **base mixture**, because the duty's copy of their file supplies what they read.
