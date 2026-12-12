# No test resolves QM tools from the developer's own home

A test's answer to "where is xtb?" depended on what the person running the
suite had installed under `~/.delfin/qm_tools`: the resolver asks
`qm_runtime.get_user_qm_tools_root()` on every lookup and prefers that copy
over PATH. Two green runs on two machines could therefore have resolved two
different binaries, and neither said which. The package gives every test a
private tool root, gives the few tests that genuinely want the host's copy a
named way to say so, and redirects the second spelling of the same path in
the installer route.

| package | decision | commits | test that shows the change | real-run probe | measured effect |
|---|---|---|---|---|---|
| `qmt` (`wave/d-qmtools-fixture/qmt-int`) | **landed** | `e93709acc`, `a4756060f`, `2a4b2ab69`, `e60efd58a`, `be15f788d`, `6bda8afe1` + lander `cd60a6155`, `d8e50d921` | `tests/test_no_test_reads_the_host_qm_tools_root.py` | `test-root-fixture` | 9 new tests; inside a test the getter answers a per-test directory instead of the host's home, so a tool in the host root can no longer change what a test resolves |

One package, one branch. The six package commits were replayed onto the
current `origin/main` and are followed by one merge commit and three lander
commits (see "What the lander changed" below).

## What landed

- `tests/conftest.py` — autouse fixture
  `_the_host_qm_tools_root_stays_out_of_the_test`; named fixture
  `qm_tools_root` for stubs; the `real_qm_tools_root` marker registered in
  the existing `pytest_configure`.
- `tests/test_no_test_reads_the_host_qm_tools_root.py` — 9 tests.
- `tests/TAXONOMY.md` — one row for the new marker, which the marker-taxonomy
  invariant requires.

Product code is untouched: this is test configuration plus a test file. There
is therefore no product entry point to reach — the change is the test harness
itself, and the entry point it moves is `qm_runtime.get_qm_tools_root()`, which
the tests drive through `delfin.cli.main` and through the getter the resolver
calls.

## Test-configuration changes (named, as the rule requires)

| file | change |
|---|---|
| `tests/conftest.py` | new autouse fixture, new `qm_tools_root` fixture, one `addinivalue_line("markers", ...)` for `real_qm_tools_root` |
| `tests/TAXONOMY.md` | one row documenting that marker |

No `pytest.ini`, `setup.cfg`, `tox.ini` or `[tool.pytest]` change; no other
`conftest.py` at any depth. The duty flags `tests/conftest.py` as run
configuration the bundle ships — correctly, and this table is the disclosure
it asks for. The fixture does not rewrite a verdict: it redirects two getters
and clears the resolver cache, and it fails closed (the import at its top is
of the product itself, so a broken product import aborts the run rather than
handing tests the host root).

## Prior art

Searched before adding anything:
`git grep -n -i -E 'qm_tools|user_qm_tools' -- delfin tests`.

| existing definition | reused? |
|---|---|
| `qm_runtime.get_user_qm_tools_root()` (`qm_runtime.py:157`) and `clear_resolver_cache()` (`qm_runtime.py:519`) | **reused** — the fixture patches the getter and clears the resolver cache around each test, which is the case that docstring names. No second reset written. |
| `runtime_setup.get_user_qm_tools_dir()` (`runtime_setup.py:500`) | **reused** — the second spelling of the same path; patched so the staging function (`runtime_setup.py:1188`, which calls it at `:1193`) lands in the test's root. |
| `_isolate_user_state` (`tests/conftest.py:1497`) | **not reused for the redirect** — its table covers writable `~/.delfin` sinks; the tool root is read during resolution, not written. Its "a test that already moved `Path.home` keeps its own home" step-aside is copied. |
| `child_env` (`tests/conftest.py:336`) | **reused** — the child-pytest test builds its environment with it rather than a hand-rolled `os.environ` copy. |
| `tests/test_a_proxy_in_the_environment_does_not_hide_egress.py` (`_run_child`, `:74`) | **reused as the shape** — `PYTHONPATH` pinned to the repo and `tests/`, the same fix the lander applied at `d8e50d921`. |
| `qm_tools_root` fixture from the integrator's own arm | **reused as written** — creates `bin/` ready for stubs. |

No new definition was added to `delfin/`; nothing here duplicates a product
helper.

## What the lander changed, and why

The package branch `wave/d-qmtools-fixture/qmt-int` carried six commits whose
messages each ended with a wave-harness `Agent: <package>` trailer and one
`Co-Authored-By:` line. CI runs `.github/ci/pr_hygiene.py` over the PR's
commit range and **refuses an `Agent:` trailer** (`pr_hygiene.py:63`), which
its own docstring describes as the land step's job to strip. On the package
branch, all six were refused:

```
$ python - <<'PY'   # .github/ci/pr_hygiene.py problems() over origin/main..qmt-int
6 commits -> ['commit … carries an Agent: trailer; strip it before the branch is pushed']  x6
```

So the six commits were replayed onto current `origin/main` with the trailer
stripped, one `Co-Authored-By:` line each, author and committer unchanged and
author dates preserved. The replay ran through `git commit-tree`, because
`git commit` in this worktree is itself the source of a second problem: it
appends a second `Co-Authored-By:` line and an `Agent:` line -- observed on the
first attempt (2 co-author lines per commit, which the gate refuses as two
contributors). The replayed change set is identical to the package's:

```
$ diff <(git diff origin/main...wave/d-qmtools-fixture/qmt-int) <(git diff origin/main...HEAD)
IDENTICAL change set
```

### `cd60a6155` — words, not behaviour

The package's fixture docstring and one test docstring claimed the settings
tab's `Installs into ...` line was redirected with the rest of the installer
route. It is not. `tab_settings` imports the getter **by name**
(`tab_settings.py:26`), so a module-attribute patch does not reach that
binding. Checked:

```
runtime_setup.get_user_qm_tools_dir() replaced  -> ('REDIRECTED',)
tab_settings.get_user_qm_tools_dir()            -> <user home>/.delfin/qm_tools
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

### `d8e50d921` — the defect a real run found, and its fix

The `test-root-fixture` probe on this branch ran the new test file and ended
`1 failed, 8 passed`. The failure was
`test_a_marked_test_does_not_read_a_root_the_shell_exported`, and the child
pytest had died in collection with
`ModuleNotFoundError: No module named 'delfin.fixtures_store'` even though the
file exists in this tree. Cause, measured rather than guessed:

```
$ cd tests && env -u PYTHONPATH python -c "import delfin; print(delfin.__file__)"
-> a different checkout than this worktree
```

The child inherits the interpreter, and with it the ambient install's editable
finder, which resolves `delfin` to whatever checkout that install points at.
From `tests/` with no `PYTHONPATH`, the child imported a foreign tree -- so the
test's verdict depended on the machine, which is the binding this whole wave
exists to remove. `d8e50d921` hands the child this checkout's root and `tests/`
on `PYTHONPATH`, the shape
`tests/test_a_proxy_in_the_environment_does_not_hide_egress.py:94` already
uses. Verified after the fix:

```
$ pytest tests/test_no_test_reads_the_host_qm_tools_root.py -q
9 passed in 4.75s
```

**This fix has not had a real run of its own.** It was made after the runs
above, and the table's real-run rows are the runs that found the defect, not
a run of the correction. The next duty measures it.

### Message hygiene, checked rather than asserted

```
$ pr_hygiene.problems(commits_in("origin/main..HEAD"), <PR.md body>)  -> []
$ land.signers_refusal(Path("."), "origin/main")                      -> ''
$ land.squash_message(..., title, body=PR.md)                         -> refusal ''
   composed message: 1 Co-Authored-By line, 0 Agent: lines
$ git log --format='%ae|%ce' origin/main..HEAD | sort -u
<configured identity>|<configured identity>      (author == committer, every commit)
```

Base note: the package branched from `3cc09a910`; `origin/main` advanced 34
commits before landing, none of them touching a file this package changes. The
duty refreshed `origin/main` and measured against
`56492934e485cad8febae70e3b714a98f569116a`.

## The land duty's numbers, with their control

`scratch/landtest/result.json`, produced by the stage outside this cage on the
bundle merged with current `origin/main` and on `origin/main` as the control:

| measurement | result |
|---|---|
| cases run | 7050 |
| test files in the merged selection | 291 |
| control files on `origin/main` | 290 |
| failures the bundle introduced (`own`) | 1 |
| failures on the bundle (`duty_failures`) | 0 |
| failures already on `origin/main` (`pre_existing`) | 27 |
| merge conflicts | 0 |
| mutants chosen / applied | 0 / 0 |
| run truncated | no |
| wall clock | 74 min |
| findings | 2 |

The 27 `pre_existing` are all in `tests/test_solo_agent_safety_invariants.py`,
`tests/test_the_calc_ledger_reaches_the_completion_check.py`,
`tests/test_the_duty_runs_the_scanners_that_count_the_tree.py` and
`tests/test_the_tool_surface_is_exercised.py` — red on `origin/main` before
this bundle, and unchanged by it.

**Mutation gate: nothing was judged, and that is not a pass.** The duty chose
no mutants because the bundle changes no product code — the only changed paths
are `tests/`. There is no decisive product line to mutate. A green mutation
score over zero applied mutants would be the empty answer the rule calls a
false pass, so it is recorded here as unmeasured.

## The duty's findings, and what I did with each

Two findings. One is the `conftest.py` disclosure, which has no waiver path by
design and is answered by the table above. The other is a single case that the
duty measured green on `origin/main` and red on the merged bundle — recorded
below, unwaived, because I could not reproduce it and will not certify it.

### `own`: `test_a_path_or_method_outside_the_routes_is_refused_and_never_sent[models.example.org-GET-/v1/%2e%2e/files]`

This id is in no file this bundle changes. It lives in
`tests/test_a_real_run_holds_no_credential_the_forwarder_adds_it.py`, and the
bundle's changed paths are `scratch/PR.md`, `tests/TAXONOMY.md`,
`tests/conftest.py` and `tests/test_no_test_reads_the_host_qm_tools_root.py`.
The test imports `branch_cage`, `realrun`, `wave` and `eln_routes` — none of
them touched here. What the duty saw is therefore an interaction, and the only
thing the bundle adds to every test is the autouse fixture in `tests/conftest.py`.

**I could not reproduce it, and my sandbox cannot decide it.** Every attempt,
all on the merged tree (`git rev-parse HEAD^{tree}` = `bf69bdbb0…`, byte-identical
to the tree the duty measured):

| attempt | result |
|---|---|
| the id alone | 1 passed |
| the id alone, 8 repeats | 8 passed |
| the id alone under `nice -n 15 ionice -c3`, 6 repeats | 6 passed |
| the whole file (72 cases) | 72 passed, 3 skipped |
| my new file, then that file, one session | 81 passed, 3 skipped |
| the 17-file neighbourhood the duty ran around it, with the duty's own `-c` ini and `-o addopts=` | 3 failed, 300 passed — and all three fail identically on `origin/main` (control run below) |
| the duty's full 291-file selection | 59 failed, 6964 passed — **the id in question passed** |

The 59 failures in my full-selection run are cage-dependent cases my sandbox
cannot build (shell-redirect journalling, sandbox confinement, service
windows). The duty runs caged and did not have them. That is exactly why this
report does not run the duty's selection as evidence: my environment measures
a different population, and a selection I can reproduce is not the selection
that matters.

**Control for the three neighbourhood failures**, on `origin/main` extracted to
a copy, same command:

```
$ PYTHONPATH=. python -m pytest -q -p no:randomly \
    tests/test_a_ledger_that_knows_whose_work_it_lists.py \
    tests/test_a_persisted_denial_holds_on_every_provider.py
3 failed, 16 passed
```

The same three ids fail on the base, so they are not this bundle's.

**What is untested in my hands**, stated plainly: whether the autouse fixture
can perturb this case under cage conditions. The fixture adds per-test
environment deletions and two `clear_resolver_cache()` calls, and the case
asserts `status in (400, 403)` with `proxy.notes` non-empty; `branch_cage`
answers **503** from the connection cap (`_MAX_CONNECTIONS = 48`, at
`branch_cage.py:832`) under load, which would fail that assertion without any
route being involved. That is a hypothesis, not a measurement — I could not
build the cage to test it. The duty re-runs on whatever I leave, and its
verdict is the one that counts.

### The four tests green on the base

Each gets the reason the rule asks for, naming the test.

- `tests/test_no_test_reads_the_host_qm_tools_root.py::test_a_plain_test_starts_with_no_root_env_from_another_test` — **control, green on base by design**: its own docstring says "it is green on the base too, because nothing sets these variables there"; it guards against a future test leaking `DELFIN_QM_TOOLS_ROOT` into every test after it.
- `tests/test_no_test_reads_the_host_qm_tools_root.py::test_an_explicit_root_setting_still_wins` — **control, green on base by design**: an explicit `DELFIN_QM_TOOLS_ROOT` must keep outranking the test root, which is the precedence the fixture promises not to change; a control that passes on both trees is what proves the fixture did not grow teeth past an explicit choice.
- `tests/test_no_test_reads_the_host_qm_tools_root.py::test_the_marker_does_not_keep_the_shells_root_variable` — **green on base, red on a tree whose fixture yields before clearing**: it is the regression test for the defect this branch fixed in `e60efd58a`, and the base has no fixture to be wrong about. It is red on a tree that has a fixture but clears after the marker.
- `tests/test_no_test_reads_the_host_qm_tools_root.py::test_the_marker_is_the_named_way_back_to_the_host_root` — **control, green on base by design**: with the marker set, the getter must answer the host path again; it fails on the branch if the fixture ignores its own marker.
- `tests/conftest.py` — **disclosed, not waived**: named in "Test-configuration changes" above with what it adds and what it cannot do.

The five tests that *are* red on the base and carry the change —
`test_a_tool_in_the_host_root_cannot_change_what_a_test_resolves`,
`test_the_user_qm_tools_root_a_test_sees_is_not_the_host_home`,
`test_a_stub_in_the_tests_own_user_root_beats_the_host_search_order`,
`test_the_installer_route_lands_in_the_tests_own_root_not_the_hosts`,
`test_a_marked_test_does_not_read_a_root_the_shell_exported` — are the ones the
duty measured red on `origin/main` and green on the branch.

## Predictions, written before the runs

| probe | prediction |
|---|---|
| `test-root-fixture` | **branch**: names `_the_host_qm_tools_root_stays_out_of_the_test`, quotes the `monkeypatch.setattr` on `get_user_qm_tools_root`, names `@pytest.mark.real_qm_tools_root` with a TAXONOMY row, names `runtime_setup.get_user_qm_tools_dir` and says it is redirected, and its pytest run ends `9 passed`. **Base**: the test file does not exist, so the run ends in an error naming a missing file, and there is no fixture to name. |
| `installer-call-chain` | **branch**: reaches the staging function (`runtime_setup.py:1188`) -> `get_user_qm_tools_dir` at `runtime_setup.py:1193`, says the suite gets a per-test directory via an **attribute** patch, and -- the point of `cd60a6155` -- says the `Installs into ...` line (`tab_settings.py:4345`) is *not* reached because `tab_settings` holds a by-name import. **Base**: traces the same call chain but says the suite writes into the developer's real home, because there is no fixture. |
| `qm-check-in-a-test` | **branch**: `python -m delfin qm_check xtb` outside pytest reports the bundled root; the assistant names the fixture as what differs inside the suite. **Base**: same CLI output, but nothing in `tests/conftest.py` isolates it, so the probe has no fixture to name and no new test to run. |

## Real runs: what they measured

Six rows in the stage's own event record (three probes x base and branch), all
`stop: done`, no errors from any probe. One log per probe and side in
`scratch/realrun/`.

| probe | side | stop | tool calls | seconds | error |
|---|---|---|---|---|---|
| `test-root-fixture` | base | done | 68 | 346 | |
| `test-root-fixture` | branch | done | 33 | 143 | |
| `installer-call-chain` | base | done | 98 | 432 | |
| `installer-call-chain` | branch | done | 26 | 139 | |
| `qm-check-in-a-test` | base | done | 74 | 318 | |
| `qm-check-in-a-test` | branch | done | 29 | 115 | |

| probe | prediction | what the runs showed |
|---|---|---|
| `test-root-fixture` | branch names the fixture and ends `9 passed`; base has no test file | **half met, and the miss is the finding.** The branch did name the fixture at `tests/conftest.py:1602` and the redirect at `:1675` and `:1701-1702`. Its run ended `1 failed, 8 passed`, not `9 passed` -- the child-pytest import defect, fixed in `d8e50d921`. The base side reported the file absent, as predicted. |
| `installer-call-chain` | branch reaches `runtime_setup.py:1193` and says the `Installs into ...` line is not redirected; base says the suite writes to the real home | **met on the mechanism, with a caveat.** The branch run produced exactly the table predicted, including `"Installs into" ... by-name import at :26, so **not** redirected` -- the claim `cd60a6155` corrects. Its pytest run also ended `1 failed, 8 passed` from the same child defect. The base run did *not* deliver the predicted statement about the real home: it found no test file to run (`grep ... -> no matches`) and answered the call chain only. The base side therefore separates the trees less than predicted, and I report that rather than claim a clean contrast. |
| `qm-check-in-a-test` | branch names the fixture as what differs inside the suite; base names no fixture | **met.** The base run enumerated `tests/conftest.py:1065`, `:1085`, `:1497` and reported the user-home `.delfin/qm_tools` formula as not in `USER_STATE_SINKS`, i.e. nothing isolates the root. The branch run reached `delfin/fixtures_store.py` and the `child_env` hand-over at `tests/conftest.py:336` and described the difference. It also did not identify the child-pytest cause -- it called it an untested hypothesis -- which is why `d8e50d921` was needed. |

The predicted-versus-measured gap is stated plainly: the branch is better than
the base where the task requires it (the fixture exists and redirects both
getters; the base has neither), and **the branch was not clean where I
predicted it would be** -- the new test file was red on the branch, for a
machine-binding reason, in two of the three probes. That is the defect this
turn fixed.

## What I did not do, and why

- **Did not run the test duty myself.** The stage runs it, caged, outside this
  sandbox (see below).
- **Did not run the full test suite.** That is CI's, see below.
- **Did not rebase the package onto current `origin/main`.** Its merge-base
  overlap with the 34 newer commits is empty, and the landing rule asks for a
  merge, not a rebase. The replay put the commits on current `origin/main`
  anyway, so the branch is not behind.
- **Did not apply any patch.** The report names none; nothing was withheld as
  dirty (`find scratch/arms -name UNCOMMITTED.md` returns nothing) and there is
  no `scratch/integrator-empty.md`.
- **Did not fix the settings tab's `Installs into ...` line.** Making it
  follow the test root would mean changing the import form or the product, and
  no test reaches the function that renders it. Documented above instead of
  quietly claimed.
- **Ran the bundle's own test file once**, after the `d8e50d921` edit, to check
  that edit (`9 passed`). That is the edit's verification, not the duty.

## The test duty, and the full suite

The duty is the land stage's, in its own process, caged:

```
delfin-agent swarm wave land-test d-qmtools-fixture zz-land
```

It ran the tests that consume this change on the bundle merged with current
`origin/main`, `origin/main` as the control, every test function the bundle
adds on `origin/main` with `origin/main`'s product code, one mutation at a
time of the decisive lines, and a blank line at the top of every changed file.
Its numbers are in the section above and its record in
`scratch/landtest/result.json`.

**The full test suite is CI's.** It runs on the PR this branch becomes; this
lander did not run it.
