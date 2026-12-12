# qmt: no test reads the host's QM tool root — SHOULD LAND

**Verdict: land.** One commit (`d831cad42`) on `wave/d-qmtools-fixture/qmt-int`
over `origin/main` = `3cc09a910`. Arm a2 supplied the fixture and the test
file; arm a1 is a measurement with no code; the integrator closed the second
spelling of the path, made the guard fail closed, replaced two weak tests with
one that actually proves the change, and showed the flip the package asks for.

## Decision table (one row per item)

| item | decision | commit | reason in one line |
|---|---|---|---|
| a2 `tests/conftest.py` fixture `_the_host_qm_tools_root_stays_out_of_the_test` + `qm_tools_root` + marker + TAXONOMY row | **take, then harden** | `d831cad42` | the right shape, measured, and the marker row the taxonomy invariant needs — but it failed OPEN and covered only one of two spellings; both fixed here |
| a2 test file `tests/test_no_test_reads_the_host_qm_tools_root.py` | **take, 2 of 6 rewritten, 1 added** | `d831cad42` | four of its tests prove the change; one was named for a removal it never tested and was green on base, one claimed a red-on-base it does not have; the flip the package asks for was missing |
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
`2166 passed, 40 skipped, 0 failed` (`final_consuming2.log`). That is the
control's `2159` plus this bundle's 7 tests, exactly. The earlier `1 failed`
did not reproduce.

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
- **The stale cherry-pick marker** (`git status` still says "currently
  cherry-picking 6063380e3"): the mirror's `packed-refs` is read-only, so
  `cherry-pick --quit` cannot clear the state file, and `--abort` would
  discard the bundle. It is cosmetic — the tree is clean and the branch is
  correct — and it is recorded here rather than hidden.
- **a1's probe plugin and file lists were not reused**; the flip was measured
  with plain `pytest` on two `git archive` copies, which needs no plugin.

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
