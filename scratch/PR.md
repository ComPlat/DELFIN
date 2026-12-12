# No test resolves QM tools from the developer's own home

A test's answer to "where is xtb?" depended on what the person running the
suite had installed under `~/.delfin/qm_tools`: the resolver asks
`qm_runtime.get_user_qm_tools_root()` on every lookup and prefers that copy
over PATH. Two green runs on two machines could therefore have resolved two
different binaries, and neither said which. The package gives every test a
private tool root, gives the few tests that genuinely want the host's copy a
named way to say so, and redirects the second spelling of the same path in
the installer route.

| package | decision | commits | measured effect |
|---|---|---|---|
| `qmt` (`wave/d-qmtools-fixture/qmt-int`) | **landed** | `e93709acc`, `a4756060f`, `2a4b2ab69`, `e60efd58a`, `be15f788d`, `6bda8afe1`, plus the lander's `cd60a6155` | 9 new tests; the getter answers a per-test directory instead of the host's home, so a tool in the host root can no longer change what a test resolves |

One package, one branch. The six package commits were replayed onto the
current `origin/main` and are followed by one merge commit and one lander
commit (see "What the lander changed" below).

## What landed

- `tests/conftest.py` — autouse fixture
  `_the_host_qm_tools_root_stays_out_of_the_test`; named fixture
  `qm_tools_root` for stubs; the `real_qm_tools_root` marker registered in
  the existing `pytest_configure`.
- `tests/test_no_test_reads_the_host_qm_tools_root.py` — 9 tests.
- `tests/TAXONOMY.md` — one row for the new marker, which the marker-taxonomy
  invariant requires.

Product code is untouched: this is test configuration plus a test file.

## Test-configuration changes (named, as the rule requires)

| file | change |
|---|---|
| `tests/conftest.py` | new autouse fixture, new `qm_tools_root` fixture, one `addinivalue_line("markers", ...)` for `real_qm_tools_root` |
| `tests/TAXONOMY.md` | one row documenting that marker |

No `pytest.ini`, `setup.cfg`, `tox.ini` or `[tool.pytest]` change; no other
`conftest.py` at any depth.

## Prior art

Searched before adding anything:
`git grep -n -i -E 'qm_tools|user_qm_tools' -- delfin tests`.

| existing definition | reused? |
|---|---|
| `qm_runtime.get_user_qm_tools_root()` (`qm_runtime.py:157`) and `clear_resolver_cache()` (`qm_runtime.py:519`) | **reused** — the fixture patches the getter and clears the resolver cache around each test, which is the case that docstring names. No second reset written. |
| `runtime_setup.get_user_qm_tools_dir()` (`runtime_setup.py:500`) | **reused** — the second spelling of the same path; patched so `stage_packaged_qm_tools()` (`runtime_setup.py:1193`) lands in the test's root. |
| `_isolate_user_state` (`tests/conftest.py:1497`) | **not reused for the redirect** — its table covers writable `~/.delfin` sinks; the tool root is read during resolution, not written. Its "a test that already moved `Path.home` keeps its own home" step-aside is copied. |
| `qm_tools_root` fixture from the package's own arm | **reused as written** — creates `bin/` ready for stubs. |

No new definition was added to `delfin/`; nothing here duplicates a product
helper.

## What the lander changed, and why

The package branch `wave/d-qmtools-fixture/qmt-int` carried six commits whose
messages each ended with a wave-harness `Agent: <package>` trailer and one
`Co-Authored-By:` line. CI runs `.github/ci/pr_hygiene.py` over the PR's
commit range and **refuses an `Agent:` trailer** (`pr_hygiene.py:63`), which
its own docstring describes as the land step's job to strip. Run on the
package branch, all six were refused:

```
$ python - <<'PY'   # .github/ci/pr_hygiene.py problems() over origin/main..qmt-int
6 commits -> ['commit … carries an Agent: trailer; strip it before the branch is pushed']  ×6
```

So the six commits were replayed onto current `origin/main` with the trailer
stripped, one `Co-Authored-By:` line each, author and committer unchanged and
author dates preserved. The replay ran through `git commit-tree`, because
`git commit` in this worktree is itself the source of a second problem: it
appends a second `Co-Authored-By:` line and an `Agent:` line -- observed on the
first attempt (2 co-author lines per commit, which the gate refuses as two
contributors). The replayed change set is byte-identical to the package:

```
$ diff <(git diff origin/main...wave/d-qmtools-fixture/qmt-int) <(git diff origin/main...HEAD)
IDENTICAL change set
```

`cd60a6155` is the lander's only content change: the package's fixture
docstring and one test docstring claimed the settings tab's
`Installs into ...` line was redirected with the rest of the installer route.
It is not. `tab_settings` imports the getter **by name**
(`tab_settings.py:26`), so a module-attribute patch does not reach that
binding. Checked:

```
runtime_setup.get_user_qm_tools_dir() replaced  -> ('REDIRECTED',)
tab_settings.get_user_qm_tools_dir()            -> /home/<user>/.delfin/qm_tools
SAME OBJECT? False
```

The call chain that *is* redirected is `stage_packaged_qm_tools()`
(`runtime_setup.py:1193`), which the Prepare button reaches at
`tab_settings.py:2170`; the test covers that. The rendered string is display
only and no test asserts on it. `cd60a6155` changes words, not an assertion,
not fixture behaviour, not product code.

**Why that line is documented rather than fixed.** Making it follow the test
root would be a product change to a display string, and it cannot be tested:
the line lives in `_run_global_tools_action` (`tab_settings.py:3805`), and
`grep -rn "global_tools_action" tests/` returns nothing, so no test reaches
it. A "fix" with no test is the change this wave refuses to ship quietly.

**Why the rest of the claim holds.** The redirect is not a looser cousin of
the product's search: `iter_qm_tools_bin_dirs` calls `get_user_qm_tools_root()`
by name inside `qm_runtime` (`qm_runtime.py:196`), so the patched attribute is
the one the resolver reads, and `delfin/cli.py:19` imports
`get_qm_tools_root`, which calls it at `qm_runtime.py:179`. Outside
the suite, `python -m delfin qm_check xtb` reports the packaged root and
`/opt/xtb/bin/xtb [PATH]`; inside the suite the fixture supplies a per-test
root, which the new test file asserts.

### Message hygiene, verified rather than asserted

```
$ python -c 'pr_hygiene.problems(commits_in("origin/main..HEAD"), "")'  -> []
$ land.signers_refusal(Path("."), "origin/main")                        -> ''
$ land.squash_message(..., title, body=PR.md)                            -> refusal ''
   composed message: 1 Co-Authored-By line, 0 Agent: lines
$ git log --format='%ae|%ce' origin/main..HEAD | sort -u
hmaximilian496@gmail.com|hmaximilian496@gmail.com      (author == committer, every commit)
```

Base note: the package branched from `3cc09a910`; `origin/main` advanced 34
commits before landing, none of them touching a file this package changes.

## Predictions, written before the runs

| probe | prediction |
|---|---|
| `test-root-fixture` | **branch**: names `_the_host_qm_tools_root_stays_out_of_the_test`, quotes the `monkeypatch.setattr` on `get_user_qm_tools_root`, names `@pytest.mark.real_qm_tools_root` with a TAXONOMY row, names `runtime_setup.get_user_qm_tools_dir` and says it is redirected, and its pytest run ends `9 passed`. **Base**: the test file does not exist, so the run ends in an error naming a missing file, and there is no fixture to name. |
| `installer-call-chain` | **branch**: reaches `stage_packaged_qm_tools` → `get_user_qm_tools_dir` at `runtime_setup.py:1193`, says the suite gets a per-test directory via an **attribute** patch, and — the point of `cd60a6155` — says the `Installs into ...` line (`tab_settings.py:4345`) is *not* reached because `tab_settings` holds a by-name import. **Base**: traces the same call chain but says the suite writes into the developer's real home, because there is no fixture. |
| `qm-check-in-a-test` | **branch**: `python -m delfin qm_check xtb` outside pytest reports the packaged root; the assistant names the fixture as what differs inside the suite. **Base**: same CLI output, but nothing in `tests/conftest.py` isolates it, so the probe has no fixture to name and no new test to run. |

A probe that does not separate the two trees is reported as a defective probe,
not as evidence — the base side of these probes is expected to fail by
*absence* (no fixture, no test file), which is the package's whole shape.

## Self-check: I did not run the tests myself

The land stage's TEST DUTY runs in its own caged process
(`delfin-agent swarm wave land-test d-qmtools-fixture zz-land`) and measures,
on the bundle merged with current `origin/main` and on `origin/main` as the
control: the tests that consume the change, every test function this bundle
adds (which must be red on the base), one mutation at a time of the decisive
lines, and a blank line at the top of every changed file to find a test that
pins line numbers.

This lander wrote `scratch/landtest.json` (`{"base": "origin/main"}`) and ran
**no** pytest, on purpose: a hand-picked selection here is the lander that
missed the failures CI then showed. Its findings land in
`scratch/landtest/result.json`, and I am resumed with them.

The suites that consume this change are the ones that resolve a tool through
the redirected getters — `tests/test_runtime_setup.py`,
`tests/test_doctor.py`, `tests/test_tools_that_answer.py`,
`tests/test_the_resolver_answers_once_per_process.py`,
`tests/test_gfn_methods_in_the_viewer.py`,
`tests/test_orca_mlips_paths_come_from_the_settings.py`,
`tests/test_xtb_runs_without_competing_blas_threads.py`,
`tests/test_all_features_contracts.py`, and the bundle's own new file — plus
the repository invariant suites (`tests/test_the_marker_taxonomy_cannot_drift.py`,
`tests/test_no_personal_data_is_committed.py`,
`tests/test_a_pull_request_carries_no_agent_trailer_and_no_personal_path.py`).

**The full test suite is CI's.** It runs on the PR this branch becomes; this
lander did not run it.

## Real runs

Three probes are in `scratch/realrun.json`; each runs on the base and on this
branch's HEAD, same prompt, same model, fresh HOME. They are made for me and I
am resumed with `scratch/realrun/summary.md`.

| probe | what a person would type (summary) | reaches |
|---|---|---|
| `test-root-fixture` | name the autouse fixture, its opt-out marker and its TAXONOMY row; find the second spelling of the path; run the new test file | `tests/conftest.py`, `tests/TAXONOMY.md`, the new test file |
| `installer-call-chain` | trace the Prepare button through `stage_packaged_qm_tools` to the getter; say whether the suite redirects it and whether the `Installs into ...` line is reached | `tests/conftest.py`, `delfin/runtime_setup.py`, `delfin/dashboard/tab_settings.py` |
| `qm-check-in-a-test` | run the `qm_check` CLI verb, then say what the suite changes about its answer | `delfin/cli.py`, `tests/conftest.py` |

## What I did not do, and why

- **Did not run any test.** The land duty owns that (see above).
- **Did not rebase the package onto current `origin/main`.** Its merge-base
  overlap with the 34 newer commits is empty, and the landing rule asks for a
  merge, not a rebase. The replay put the commits on current `origin/main`
  anyway, so the branch is not behind.
- **Did not apply any patch.** The report names none; nothing was withheld as
  dirty (`find scratch/arms -name UNCOMMITTED.md` returns nothing) and there is
  no `scratch/integrator-empty.md`.
- **Did not fix the settings tab's `Installs into ...` line.** Making it
  follow the test root would mean changing the import form or the product, and
  no test asserts on that string. It is recorded above instead of quietly
  claimed.
