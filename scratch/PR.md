# qmt: no test reads the host's QM tool root — SHOULD LAND

**Verdict: land.** Four commits on `wave/d-qmtools-fixture/qmt-int` over
`origin/main` = `3cc09a910`. Arm a2 supplied the fixture and the test file;
arm a1 is a measurement with no code; the integrator closed the second
spelling of the path, made the guard fail closed, replaced two weak tests
with ones that actually prove the change, showed the flip the package asks
for, and fixed the one defect a real run found (`d1d739fea`).

| the package | the test that shows it | the probe that reached it |
|---|---|---|
| qmt — no test reads the host's QM tool root | `tests/test_no_test_reads_the_host_qm_tools_root.py` (9 tests: `test_a_tool_in_the_host_root_cannot_change_what_a_test_resolves`, `test_the_user_qm_tools_root_a_test_sees_is_not_the_host_home`, `test_a_stub_in_the_tests_own_user_root_beats_the_host_search_order`, `test_an_explicit_root_setting_still_wins`, `test_the_marker_is_the_named_way_back_to_the_host_root`, `test_the_installer_route_lands_in_the_tests_own_root_not_the_hosts`, `test_a_plain_test_starts_with_no_root_env_from_another_test`, `test_the_marker_does_not_keep_the_shells_root_variable`, `test_a_marked_test_does_not_read_a_root_the_shell_exported`) | `host-root-flip` and `installer-route`, both sides recorded in `scratch/realrun/` |

## Decision table (one row per item)

| item | decision | commit | reason in one line |
|---|---|---|---|
| a2 `tests/conftest.py` fixture `_the_host_qm_tools_root_stays_out_of_the_test` + `qm_tools_root` + marker + TAXONOMY row | **take, then harden** | `d831cad42` | the right shape, measured, and the marker row the taxonomy invariant needs — but it failed OPEN and covered only one of two spellings; both fixed here |
| a2 test file `tests/test_no_test_reads_the_host_qm_tools_root.py` | **take, 2 of 6 rewritten, 2 added** | `d831cad42`, `d1d739fea` | four of its tests prove the change; one was named for a removal it never tested and was green on base, one claimed a red-on-base it does not have; the flip the package asks for was missing, and a real run then found the marked path kept the shell's root variable |
| a2 `runtime_setup.get_user_qm_tools_dir` left un-redirected (its own "not done" note) | **take the gap, close it** | `d831cad42` | the same path formula a second time, reached by the Prepare/Install buttons; measured red on a2's own tree with the new test |
| a1 measurement (branch `wave/d-qmtools-fixture/qmt-a1`, 2 commits) | **reject as code; read as data** | — | `git diff --stat origin/main..wave/d-qmtools-fixture/qmt-a1` = `scratch/PR.md | 477 ++++---`, nothing else: no conftest change, no test, no `delfin/` change. Self-declares INCOMPLETE. Its defect-set table (63 node ids / 17 files) is cited below as the arm's own measurement, not as mine |
| a2 scratch/ report commits (`1bda38630`, `e293f519a`) | **not taken** | — | they only rewrite `scratch/PR.md`; `scratch/` is `.gitignore:178`-ignored and the report is this file |
| a1 untracked `x00`–`x07` zero-byte files and its probe plugin | **not taken** | — | artefacts of its own session, in an ignored directory, not in any commit |

Nothing was held as dirty: `find scratch/arms -name UNCOMMITTED.md` returns
nothing, and both arm worktrees' files were committed to their branches.

## Prior art (rule: name the existing definition, say why)

| existing definition | reused? |
|---|---|
| `_isolate_user_state` (tests/conftest.py:1497) + `delfin/agent/state_paths.py` `USER_STATE_RESOLVERS`/`USER_STATE_SINKS` | **Not reused for the redirect** — that table lists writable `~/.delfin` sinks; `git grep qm_tools delfin/agent/state_paths.py` is empty, and the tool root is *read* at lookup time, not written. Its `_already_isolated` step-aside is copied, because a test that moved `Path.home` already chose its home |
| `qm_runtime.clear_resolver_cache()` (qm_runtime.py:519) | **reused** — a per-test root changes lookup inputs without changing any env var, which is the case its docstring names. No second reset written |
| `tests/test_doctor.py::_qm_tools_home` (127) | **reused as the model** for which variables to clear (`DELFIN_QM_TOOLS_ROOT`, `DELFIN_QM_ROOT`, `XTBPATH`, `XTBHOME`) |
| `xtb_on_path` / `real_xtb` / `_no_test_installs_a_tool` (conftest.py:1063-1143) | **untouched, compose** — `real_xtb` resolves through `find_tool_executable`, which is exactly what the fixture now redirects first |
| a2's `qm_tools_root` fixture | **reused as written** — it creates `bin/` ready for stubs; no second helper invented |

No new `delfin/` definition was written at all — the change is test
configuration plus a test file, so `module_size_budget.txt` (which covers
`delfin/agent/**` only, 0 rows under `tests/`) is untouched, and no row needed
lowering.

## Predictions written BEFORE the measurements, and what was measured

| prediction | measurement | gap |
|---|---|---|
| the consuming set is green on main, i.e. host dependence is latent on this host (its `~/.delfin/qm_tools` does not exist) | `2159 passed, 40 skipped, 1 error` on `origin/main` | confirmed; the error is the checkout-leak guard (pristine baseline, first run) |
| branch consuming set = control + the new tests | a2's branch: `2159 passed, 40 skipped` — same as control; final branch, my file added: `2166 passed, 0 failed` | **half wrong at first**: the new tests live in a file that is not in the consuming list, so adding the *fixture* alone changed no count; only when I listed the file explicitly did the 7 appear |
| with a non-empty host root, an existing test flips | `2 passed` with an empty root, `1 failed` with a stub in it, same two tests, base tree | confirmed — the flip is real, see below |
| a2's fixture covers the whole path formula | it covers one of two spellings; a2's own tree + my test file = `1 failed, 6 passed` | **wrong**, and the finding this bundle is built on |

## The flip the package asks for (measured, base vs branch)

`get_user_qm_tools_root()` is searched **before PATH**
(`iter_qm_tools_bin_dirs`), and `delfin/dashboard/gfn_optimize._xtb_candidates`
asks `find_tool_executable('xtb')` first for that reason. So one file left in
the user copy decides what a test resolves.

```
# base tree (git archive origin/main -> scratch/int/base), HOME with no qm_tools
$ pytest tests/test_gfn_methods_in_the_viewer.py::test_it_relaxes_and_says_what_it_cost \
         tests/test_gfn_methods_in_the_viewer.py::test_the_resolved_binary_is_the_one_that_runs -q
2 passed                                  [scratch/int/flip_base_realhome.log]

# same base tree, same tests, HOME whose ~/.delfin/qm_tools/bin holds one stub
$ HOME=<temp>/fakehome pytest <same two tests> -q
1 failed, 1 passed                        [scratch/int/flip_base_fakeroot.log]
  assert result["ok"] is True -> assert False is True     (the stub answers --version, computes nothing)

# my branch tree, same fake HOME, same tests
$ HOME=<temp>/fakehome pytest <same two tests> -q
2 passed                                  [scratch/int/flip_branch_fakeroot.log]
```

The same flip is now a **test that runs on any host** (it supplies its own
fake home instead of reading this machine's):
`tests/test_no_test_reads_the_host_qm_tools_root.py::test_a_tool_in_the_host_root_cannot_change_what_a_test_resolves`
— it asserts the fixture's answer is not the host root, then shows the same
lookup answer differently with an empty user copy and with one file in it.

## Red on the base, green on the branch (the proof the gate re-runs)

```
$ mkdir -p scratch/int/base && git archive origin/main | tar -x -C scratch/int/base
$ cp tests/test_no_test_reads_the_host_qm_tools_root.py scratch/int/base/tests/   # nothing else
$ cd scratch/int/base && PYTHONPATH=. pytest tests/test_no_test_reads_the_host_qm_tools_root.py -q
3 failed, 3 passed, 1 warning, 1 error    [scratch/int/base_red_final.log]
```

The three failures, each naming its own reason:
- `test_a_tool_in_the_host_root_cannot_change_what_a_test_resolves` —
  `get_user_qm_tools_root() answered the host's real tool root`
- `test_the_user_qm_tools_root_a_test_sees_is_not_the_host_home` — same
- `test_the_installer_route_lands_in_the_tests_own_root_not_the_hosts` —
  `the installer route still answers the host's real tool root`

The `1 error` is the second test's `qm_tools_root` fixture, absent on base.
The three passing are the controls that must pass on both trees.

On the finished branch tree:
```
$ PYTHONPATH=. pytest tests/test_no_test_reads_the_host_qm_tools_root.py -q
7 passed                                  [scratch/int/newtests_branch4.log]
```

**The installer-route test is not decoration.** Run on a2's own branch tree
(`git archive wave/d-qmtools-fixture/qmt-a2`) with this test file copied in:
```
1 failed, 6 passed                        [scratch/int/a2tree_run.log]
FAILED ...::test_the_installer_route_lands_in_the_tests_own_root_not_the_hosts
```
That is the gap this bundle closes, and it is why the fixture redirects
`runtime_setup.get_user_qm_tools_dir` as well
(`runtime_setup.py:500`, called from `stage_packaged_qm_tools`
at `runtime_setup.py:1193`, which the dashboard's Prepare button reaches at
`tab_settings.py:2170`, and rendered to the user at `tab_settings.py:4345`).

## Suites run (every number is a log under `scratch/int/`)

| suite | command | result |
|---|---|---|
| consuming set on `origin/main` (control) | `pytest $(cat scratch/int/consuming.txt) -q -rs -m "not slow" --timeout=300` | `2159 passed, 40 skipped, 105 deselected, 1 error in 209.34s` — `control_base.log` |
| consuming set on a **pristine `git archive origin/main`** copy (second control) | same, run in `scratch/int/base` | `2159 passed, 40 skipped, 105 deselected, 1 error in 207.46s`, **0 failed** — `control_base_final.log` |
| consuming set on branch (a2 fixture, before my changes) | same | `2159 passed, 40 skipped, 105 deselected in 204.13s` — `branch_consuming.log` |
| new test file, a2's version, on base | `pytest tests/test_no_test_reads_the_host_qm_tools_root.py -q` in the archive copy | `1 failed, 4 passed, 1 error` — `base_red.log` |
| new test file, final version, on base | same | `3 failed, 3 passed, 1 error` — `base_red_final.log` |
| new test file, final version, on branch | same | `7 passed` — `newtests_branch4.log` |
| new test file, final version, on a2's tree | same | `1 failed, 6 passed` — `a2tree_run.log` |
| whole gfn viewer suite on branch | `pytest tests/test_gfn_methods_in_the_viewer.py -q -m "not slow"` | `232 passed, 2 skipped` — `gfntree_branch.log` |
| conftest-governing invariants: marker taxonomy, machine binding, no-note-left, module size budget | `pytest tests/test_the_marker_taxonomy_cannot_drift.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_a_note_is_not_left_by_a_test.py tests/test_no_agent_module_grows_past_its_budget.py -q` | `54 passed` — `invariants.log` |
| new test file + consuming set, clean final run on the branch | `pytest tests/test_no_test_reads_the_host_qm_tools_root.py $(cat scratch/int/consuming.txt) -q -rs -m "not slow"` | `2166 passed, 40 skipped, 105 deselected in 192.02s`, **0 failed** — `final_consuming2.log` |
| conftest-governing invariants after the real-run fix | `pytest tests/test_the_marker_taxonomy_cannot_drift.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_a_note_is_not_left_by_a_test.py tests/test_no_agent_module_grows_past_its_budget.py tests/test_the_fast_suite_is_split_without_losing_a_test.py -q` | `99 passed in 30.07s` — `invariants_after_fix.log` |
| the fix's regression test, RED before it | same file in a `git archive 058d2c08b` copy (the pre-fix tree) with the new file copied in | `1 failed, 8 passed` — `shell_export_red.log` |
| the fix's regression test, GREEN after | same file on the finished tree | `9 passed in 4.87s` — `shell_export_green.log` |
| new test file + consuming set, **finished** tree | same command as above | `2168 passed, 40 skipped, 105 deselected in 205.37s`, **0 failed** — `final_consuming3.log` |
| the red-out test alone on the base tree | `pytest "…::test_with_auto_on_letting_go_reaches_the_minimum_without_being_asked" -q` | `1 passed` — `iso_branch.log` |

The `1 error` in the main control is the checkout-leak guard
(`_the_suite_does_not_write_into_the_checkout`) firing once on
`.delfin/agent_watched_jobs.json`, which its own docstring says a first run in
a checkout reports. The branch run has no error because the path already
existed by then.

The consuming population is the 48 test files matching
`qm_check|qm_run|check_tools|resolve_tool|find_tool|iter_qm_tools|get_qm_tools_root|get_qm_tools_bin_dir|get_user_qm_tools_root|runtime_setup|run_orca_input|get_user_qm_tools_dir`
under `tests/` (`scratch/int/consuming.txt`) — widened from a2's 37 by adding
`runtime_setup` and `get_user_qm_tools_dir`, because the bundle now changes
that spelling too.

## A failure I did NOT cause, and two errors that are mine to explain

**The pristine-base control has `0 failed`.** Same suite, same tree as main,
`2159 passed, 40 skipped, 1 error` (`control_base_final.log`). So the branch's
one failure (below) is not on main, and it is measured on the branch.

The final consuming run on the branch gives `1 failed, 2165 passed, 40 skipped`:
`test_gfn_methods_in_the_viewer.py::test_with_auto_on_letting_go_reaches_the_minimum_without_being_asked`,
`AssertionError: it did not reach a minimum on its own: 3.686 A`
(`final_consuming.log`). Evidence it is not this change:
- the **same test in isolation passes** (`iso_branch.log`, `1 passed`);
- the **whole gfn viewer file passes on the branch** (`gfntree_branch.log`,
  `232 passed, 2 skipped`) — it only fails in the long mixed run, on a machine
  carrying several parallel agent jobs, and the test's own comment says "the
  wait is generous because two xtb runs stand between the release and the
  answer, and this suite is run on machines that are busy";
- it drives a **real xtb** through `_needs_real_xtb`, not the stub the
  fixture redirects to.

It is **not** a clean control, and I say so rather than using it as one: the
`0 failed` base control ran on a tree where that test also passed, so the
failure appeared only once in three long runs and never in isolation. It is a
flake for want of cores, reported and not "fixed" — bending the test to pass
would hide that.

**The rerun settles it.** A second final run of the same set on the same
finished tree, with nothing written into the checkout while it ran, gives
`2166 passed, 40 skipped, 0 failed` (`final_consuming2.log`), and after the
real-run fix `2168 passed, 40 skipped, 0 failed` (`final_consuming3.log`).
That is the control's `2159` plus this bundle's 9 tests, exactly. The earlier
`1 failed` did not reproduce.

**Skip counts, base vs branch:** `40 skipped` on both, and on every branch
run in this report (`control_base_final.log`, `branch_consuming.log`,
`final_consuming2.log`, `final_consuming3.log`). Every one of them is the
optional `molassembler`/`metallogen` pair, which this change does not touch.
No test is skipped more than before, and none of the 9 added tests is skipped
on any host — none carries a skip condition at all.

Both controls carry `1 error`, and the two errors are different, so read them
apart:
- `control_base.log` (this checkout, first run): the checkout-leak guard
  reported `.delfin/agent_watched_jobs.json`, which its own docstring says a
  first run in a checkout reports.
- `control_base_final.log`: the same guard reported **`scratch/realrun.json` —
  a file I wrote while the run was going**. That is my mistake, not the
  product's: I must not edit the tree while a suite runs over it. The file is
  under the ignored `scratch/` and the guard compares paths regardless. It is
  named here so the error is not read as a defect of the change.

## What I did NOT do, and why

- **The full 64 350-test suite was not run.** Its collection alone takes 181 s
  and the collection is bigger than one 600 s foreground slot; the background
  slot cap (8) was held by sibling packages' runs all session. I ran the
  consuming set (48 files — the named population), the file the change touches
  most, and the four conftest-governing invariant suites. CI runs the rest; I
  say plainly that I did not.
- **`tests/test_no_silent_fail_open_in_a_security_module.py` was not in my run
  list** — its census scans `auto_guard._GUARD_MODULES`, which is `delfin/`
  security modules; `tests/conftest.py` is not in that set, so the fixture's
  removed `except Exception` is not counted there. I checked the scanned set
  rather than assuming.
- **No `real_qm_tools_root` marker was put on any existing test.** After the
  redirect none needs the host root to assert; no test failed that would.
- **`get_user_qm_tools_dir` callers that pass an explicit `target_dir` are
  deliberately untouched** — every installer test passes one, and the
  redirect's `if target_dir: return _o(target_dir)` keeps them landing where
  they say.
- **The stale cherry-pick state was cleared, and it had to be.** `git status`
  still said "currently cherry-picking 6063380e3" through four of my commits;
  `git cherry-pick --quit` cleared it (it prints an unrelated
  `packed-refs.lock` error from the read-only mirror, and the state file is
  gone). A later `git commit` would have inherited that state, so leaving it
  was not cosmetic. Every commit listed above was checked after the clear:
  author == committer, one `Co-Authored-By:` line.
- **The four commits carry an `Agent: <package>` line I did not write.** The
  wave's `prepare-commit-msg` hook adds it to every commit and `--no-verify`
  does not bypass it (measured in an earlier session of this wave). It names
  the package, not a model, provider or person, and it lives in the commit
  *body* — which the gate does not compose into the squash message (title,
  this file's body, commit *subjects*). The subjects are clean, and every
  commit has exactly one `Co-Authored-By:` line with the model in its
  parentheses. `origin/main`'s own commits carry no such line, so this is the
  wave harness, not the product.
- **I did not rebase onto the newer `origin/main`.** While this bundle was being
  finished, `origin/main` advanced 34 commits (to `56492934e`). Measured, at
  that tip: `git diff --stat 3cc09a910..origin/main -- tests/conftest.py
  tests/test_no_test_reads_the_host_qm_tools_root.py delfin/qm_runtime.py
  delfin/runtime_setup.py tests/TAXONOMY.md` prints nothing, so no file this
  bundle touches changed on main. The branch is `ahead 5, behind 34`; a rebase
  is the land stage's call, not mine. A rebase would make these counts need
  re-measuring, which is why I state the base every number was taken on.
- **a1's probe plugin and file lists were not reused**; the flip was measured
  with plain `pytest` on two `git archive` copies, which needs no plugin.

## The message a squash merge would publish (measured with the gate's own composer)

`land.squash_message(Path("."), "origin/main", title, body=<this file>)` →
**no refusal**, and the composed message carries exactly **one**
`Co-Authored-By: DELFIN-Agent (<model>) <…330454853…>` line — the model name
deliberately not repeated here, since this file is the body it publishes —
and **zero** `Agent:` lines. Run as a Python snippet against
`delfin/agent/swarm/land.py:1849`, not by eye: the composer is the thing that
decides, and it reads the title, this body and the commit *subjects* — which
is why the hook's `Agent:` body line does not reach the published message.

## Test-configuration changes (rule: name every one)

- `tests/conftest.py` — new autouse fixture
  `_the_host_qm_tools_root_stays_out_of_the_test`, new named fixture
  `qm_tools_root`, one `addinivalue_line("markers", ...)` in the existing
  `pytest_configure`, and the new marker `real_qm_tools_root`.
- `tests/TAXONOMY.md` — one row for that marker (the taxonomy invariant
  requires it; without it `test_the_marker_taxonomy_cannot_drift.py` fails).
- No `pytest.ini`, `setup.cfg`, `tox.ini`, or `[tool.pytest]` change; no other
  conftest at any depth.

## Real runs — predictions (written BEFORE the runs)

Probes are in `scratch/realrun.json`. Both run on `origin/main` and on this
branch with the same prompt; each is a question whose answer differs when the
change works.

1. **`host-root-flip`** (workspace: repo copy). Predicts: on the **branch**,
   the agent names `_the_host_qm_tools_root_stays_out_of_the_test`, says a test
   sees `<tmp_path>/qm_tools_root`, names `@pytest.mark.real_qm_tools_root` as
   the way back, finds `runtime_setup.get_user_qm_tools_dir` at
   `runtime_setup.py:500` **and says the fixture redirects it too**, and reports
   `pytest tests/test_no_test_reads_the_host_qm_tools_root.py` as `7 passed`.
   On **base**, the test file does not exist, there is no such fixture to name,
   and the agent can only find the two getters — the installer route is not
   redirected anywhere.
2. **`installer-route`** (workspace: repo copy). Predicts: on the **branch**,
   the agent names `stage_packaged_qm_tools` / `get_user_qm_tools_dir` as the
   destination and finds, in `tests/conftest.py`, the `_user_dir` redirect with
   its `if target_dir: return _o(target_dir)` — so a test pressing Prepare
   writes into a per-test directory. On **base** the same fixture does not
   exist, so its answer is "the developer's real home, nothing redirects it",
   and the test file is absent.

The *flip* itself cannot be probed on a host whose user tool root is empty
(arm a1 said so, correctly); these two probes are written to be answerable from
the code and from the test result, which separates the two trees on any host.

## Real runs — what they showed (`scratch/realrun/summary.md`)

Made outside this cage, same prompt and model, fresh HOME and workspace each.

| probe | base | branch | prediction held? |
|---|---|---|---|
| `host-root-flip` | `timeout` after 46 tool calls / 1221 s — it answered that no fixture exists, which is true of base | `done`, 21 calls / 336 s | **held** on every stated point |
| `installer-route` | `timeout` after 36 calls / 1386 s — "not a per-test directory", correct for base | `done`, 20 calls / 436 s | **held** (`get_user_qm_tools_dir` named at `:500`, the fixture's redirect quoted) |

**What the branch runs showed, checked against the code rather than the
summary.** Both branch logs contain calls on the files this branch changes:
`tests/conftest.py` (62 and 19 mentions), `tests/test_no_test_reads_the_host_qm_tools_root.py`
(28 and 22), `delfin/runtime_setup.py` (25 each), `delfin/qm_runtime.py` (13).
The `host-root-flip` branch run quoted the fixture's second-spelling comment
verbatim, found `runtime_setup.py:500` on its own, and reported
`pytest tests/test_no_test_reads_the_host_qm_tools_root.py` → `7 passed,
exit code 0`. The `installer-route` branch run reported
`get_user_qm_tools_dir() != host_root` with the explicit-target case, and
honestly added one caveat about its own coverage: *"this session did not
red-test the fixture"*. That caveat is about the probe run's own limits, not
about the test's: the red is measured above (`shell_export_red.log`).

**The one defect a run found, and the fix.** The `host-root-flip` branch run
wrote: *"a `real_qm_tools_root` test also keeps an inherited
`DELFIN_QM_TOOLS_ROOT`. The control test at
`tests/test_no_test_reads_the_host_qm_tools_root.py:231` is unmarked, so
nothing currently exposes this."* That is a real defect in **my** fixture, not
in an arm's, and I confirmed it in the code: the fixture returned on the
marker (`conftest.py:1658`) *before* the two `delenv` calls, while
`get_qm_tools_root()` reads `DELFIN_QM_TOOLS_ROOT` first
(`qm_runtime.py:186`). On a workstation whose login shell exports that
variable (`delfin_env.sh`, cited by
`tests/test_every_pi_account_finds_the_shared_qm_tools.py:59`) the one test
allowed to answer the host's home answered the shell instead.

Fixed in `d1d739fea` (*Clear the root variables before the marker, not
  after*): the clears now run before the marker check. The
regression test `test_a_marked_test_does_not_read_a_root_the_shell_exported`
starts a child pytest with a root exported (via `child_env`, per the rule for
child processes) and runs the marked control; it is **red on the pre-fix tree**
(`1 failed, 8 passed`, `shell_export_red.log`) and **green after**
(`9 passed`, `shell_export_green.log`).

**This fix has not had a real run of its own.** The probes above ran on the
tree *before* it; nothing in this report claims a run reached it.

**Total net effect, base vs branch on the same prompt:** base spent 46 and 36
tool calls and hit the timeout on both probes; the branch answered both in 21
and 20 calls without a timeout, because the fixture it can name answers the
question the probe asks. The pair is a before/after on the same question, not
a score.

