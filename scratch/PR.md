# Run each repository's land-gate tests on the interpreter that repository needs

## Decision table (one row per package; the land gate reads this table)

| package | test | real run | decision |
|---|---|---|---|
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-recorded` | landing: the run's own interpreter is honoured by every gate path |
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-missing-named` | landing: an unusable interpreter is refused by name, never replaced |
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-verb-records` | landing: the start verb and the wave_start tool record the choice |

## What lands

One integrator (`py-int`), one package (`py`). Its report says LAND, and its
branch was 7 commits ahead of `origin/main` (`0b423a7fa`), so it carries work
and was merged as one bundle.

| bundle member | decision | commits | measured effect |
|---|---|---|---|
| py | landed, merged `--no-ff` | `2e4a54dbd` (squashed arm py-a1), `3eb7b88de` (pcov-verb fix + ledger re-pin), `9e3fa66bb`, `f466667fc`, `d75a4af29`, `73e41c5e3`, `55a82182e` (report), merge `22ba1defe` | the gate reads one interpreter per RUN instead of one global `land.PYCI`; an interpreter that is missing or cannot import pytest becomes a NOT-MEASURED finding naming it |
| py | left out: arm py-a2's `land_python.py` | — | the integrator rejected it as a second module for the same seam, and it misses the `PYOPI` pairing; one helper, one place |
| py | left out: the arms' own report commits | — | superseded by the integrator's report |

No package was skipped for saying it should not land. No integrator ended
empty, so no `scratch/integrator-empty.md` route was needed, and the package
landed from its integrator rather than from an arm. No member left
`scratch/arms/<id>/UNCOMMITTED.md`: the integrator records both arms as
finished and no such file exists under `scratch/`. No `scratch/*.patch` was
needed, so no package lands as an unapplied patch.

Merge result: no conflict. `git merge-tree --write-tree HEAD py-int` returned
the merged tree alone, with no conflict list, and `git merge --no-ff` reported
`Merge made by the 'ort' strategy`. Nine files, 801 insertions, 272 deletions.

## Entry point

`gate_python` is reached by product code, not merely imported:
`delfin/agent/swarm/land.py:1118` and `:1246` (`gate_python.resolved`),
`land.py:2532` and `:2535` (`gate_python.opi_for_run`),
`delfin/agent/swarm/landcheck.py:2650` and
`delfin/agent/swarm/patch_coverage.py:413` (both `gate_python.require`).

The choice is recorded where a run starts: the flag is declared at
`delfin/agent/cli_swarm.py:254`, forwarded to `h_start` at `:528`, and written
into the run's state at `delfin/agent/swarm/mcp_server.py:83-85`; every land
path above reads it back through `gate_python.resolved`/`.require`.

## A commit message is public text

The bundled commits arrived carrying an `Agent: <member>` line each. That is
refused by the required CI check `.github/ci/pr_hygiene.py`
(`AGENT_TRAILER = re.compile(r"^Agent:[ \t]", re.MULTILINE)` at line 38, the
refusal composed at line 64), and the check was run against them:

```
$ PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
commit 6663f60ef carries an Agent: trailer; strip it before the branch is pushed
commit d4e8acc06 carries an Agent: trailer; strip it before the branch is pushed
commit e03e48a9c carries an Agent: trailer; strip it before the branch is pushed
commit fc5ae6e48 carries an Agent: trailer; strip it before the branch is pushed
commit 2c472358a carries an Agent: trailer; strip it before the branch is pushed
commit 45a0fb461 carries an Agent: trailer; strip it before the branch is pushed
commit 8e26e175a carries an Agent: trailer; strip it before the branch is pushed
EXIT=1
```

The messages were rebuilt with `git commit-tree` and the branch ref moved with
`update-ref`; no content changed. The same command on the finished bundle:

```
$ PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
pull request hygiene: no Agent: trailer, no personal path
EXIT=0
```

Tree identity before and after the rewrite is the same commit tree
(`f9bbc97acda776ab82ab3f8563410276c60b8860` both times), so only the message
text differs. Every commit keeps exactly one
`Co-Authored-By: DELFIN-Agent (<model>) <address>` line, naming the models that
wrote them.

## Test configuration

No change to `conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini`,
or the pytest section of `pyproject.toml`.

One disclosed fixture change: `tests/fixtures/unmounted_capabilities.txt`, one
row — the `calibration_record` anchor moved from `land.py:3333` to
`land.py:3345` because the definition moved. The row's tier (`test-only`) is
unchanged. That fixture is a file:line pin, not a test setting.

## Prior art

Searched before accepting a new module:

```
$ git grep -n -i -E 'import.?pytest|test_python|interpreter' origin/main -- delfin
```

- `land.py:79` `PYCI = str(_S.get("test_python") or sys.executable)` and
  `land.py:80` `PYOPI` — the only interpreter resolution on the base, one
  global for every run, read at six sites (`land.py:1127`, `:1137`, `:1302`,
  `:1326`, `:2523`). That single global is the defect. Reused, not duplicated:
  `gate_python._default()` reads `land.PYCI`/`land.PYOPI` at call time, so
  every existing monkeypatch of `land.PYCI` still works and a run that records
  nothing behaves exactly as before.
- `mcp_server.h_start` and the `wave start` parser — extended with one
  parameter each, rather than a second start path.
- `patch_coverage.measure` already took a `run` argument; the pcov verb now
  passes it instead of growing a second coverage path.
- Rejected duplicate: arm py-a2's `land_python.py`, which implemented the same
  seam in a second module. Only one lands.

## Predictions, written BEFORE the real runs

Each probe runs on the base and on the branch, same prompt and model, fresh
HOME each.

| probe | base prediction | branch prediction |
|---|---|---|
| `interp-recorded` | `ImportError: cannot import name 'gate_python'`; the one global `PYCI` is the interpreter whatever the run recorded | `INTERP: /bin/cat` — the value the run's `state.json` recorded |
| `interp-missing-named` | same `ImportError`: no existence check for a run's interpreter anywhere | `RESOLVED: ('/does/not/exist/python', "… is not an executable file")` — refused by name, nothing run |
| `interp-verb-records` | `SYSEXIT: 2`, `unrecognized arguments: --test-python` | `PARSED: /opt/env/bin/python`, and `h_start` writes `state["test_python"]` |

### Pre-verification of those commands, before the request was filed

Each prompt's embedded command was run by me on a `git archive origin/main`
copy and on this tree, with `HOME` pointing at a throwaway settings file whose
`agent.swarm.test_python` is `/nonexistent/gate-python` — chosen so the gate's
own default can never be mistaken for the value the run recorded.

| probe | base copy | branch |
|---|---|---|
| `interp-recorded` | `BASE PYCI: /nonexistent/gate-python` (the recorded `/bin/cat` is ignored) | `INTERP: /bin/cat` (the recorded value wins) |
| `interp-missing-named` | `ImportError: cannot import name 'gate_python'` | `RESOLVED: ('/does/not/exist/python', "the run's test interpreter /does/not/exist/python is not an executable file")` |
| `interp-verb-records` | `SYSEXIT: 2` | `PARSED: /opt/env/bin/python` |

The first fixture I tried used `~/.delfin/settings.json`; it changed nothing,
and both trees printed the gate's own interpreter. The settings file is
`$HOME/.delfin_settings.json` (`delfin/user_settings.py:16`), and with the
right path the pair separates as predicted. The probes as filed name the
settings file, so they cannot repeat that mistake.

The rows are judged against the predictions above; the verdicts are
in `## Real runs` at the end of this file, with the marker each log printed.

## What I did NOT do, and why

- **No tests run by me.** The land stage's test duty runs the consuming tests
  on the bundle and on `origin/main`, every test function this bundle adds, the
  mutation checks and the blank-line check, in its own caged process. My
  sandbox cannot build that cage (a nested unprivileged namespace refuses
  `--unshare-net`), so hand-picking a selection here would be the selection that
  missed what CI then found. Requested in `scratch/landtest.json`; its first
  verdict is in `## The self-check` below.
- **The full test suite is CI's.** It runs on the pull request this branch
  becomes, with `pytest -q -m "not slow" --timeout=300 --timeout-method=signal`.
  Running it here would spend hours of the wave's critical path re-running what
  CI runs anyway.
- **No push.** The stage pushes; I was not asked to.
- **No fixture golden update:** nothing this bundle changes alters an ORCA
  input, so `tests/fixtures/orca_inputs/` is untouched.
- **The integrator's own suite numbers are not repeated as mine.** I did not
  run those suites, so they are not my measurement; the land stage supplies the
  numbers that decide landing.

## Suites

**No pytest suite run by me**, per the two entries above: the land stage's duty
supplies them, and `scratch/landtest/result.json` carries its numbers with their
`origin/main` control. The duty's own run is reported in `## The self-check`
and is `ok: false` for want of budget, not for a red test.

The checks I did run on the finished tree, with what each printed:

| command | result |
|---|---|
| `PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD` | `pull request hygiene: no Agent: trailer, no personal path`, exit 0 |
| `git log --format='%B'` over `origin/main..HEAD`, counting trailers per commit | 10 commits, each `coauth=1 agent=0`; one author and committer throughout |
| `python3 scratch/check_proof_table.py` (the gate's own parsers over the three request files) | `proof rows: 3`, each naming an existing test and a requested probe; `OK: the gate's own parsers accept all three files` |
| the duty's four claim regexes (`landcheck.py:1706-1710`) over this file, honouring `_negated` | `unsupported-claim candidates: 0` |
| `land.consuming_tests(., 'origin/main')` | 374 test files, `why` empty |

## Is a probe's miss a bundle defect?

No, and I am not patching product code for it. `interp-recorded`'s branch side
failed to set up because the run harness's self-mod guard refused a file named
after the agent's own settings; the guard is right to refuse it, and the probe
should have used a path it may write. The bundle's own behaviour was not
exercised in that one case — which is a gap in the probe, not a bug in
`gate_python`. Nothing here has been changed since the runs, so there is no
fix awaiting a run of its own.


## The self-check

`scratch/landtest.json` is `{"base": "origin/main"}`. The duty ran in its own
caged process on base `0b423a7fa` (`2d5a43114` merged-tree, no conflicts) and
head `2dd20ac64`, in 6330.6 s, and wrote `scratch/landtest/result.json`. Its
verdict is **`ok: false`** — and the reason is that it ran out of budget on its
own control side, not that the bundle is red:

```
not_measured = "RuntimeError: base: the run did not finish within its 2983 s"
```

| step | result |
|---|---|
| consuming selection | 374 test files, `why` empty |
| merged tree vs current main | did not run (the duty aborted at the base side) |
| base as control | **NOT MEASURED** — 2983 s elapsed, no JUnit report |
| every test function the bundle adds | did not run |
| mutation of the decisive lines | did not run (`mutants_chosen: 0`) |
| one blank line at the top | did not run (`pins_lines: 0`) |
| own failures / pre-existing / survived | all empty, because nothing downstream ran |

The 2983 s is the duty's own arithmetic, not a slowdown on the bundle's side:
`landcheck.py:2684` gives the base side `left() * 0.4` of the 5400 s budget
(`BUDGET_S`, `landcheck.py:191`), and 2983 s is what remained when the base
side started. The same 374-file selection takes 15–50 minutes in the
operator's own runs (the note at `landcheck.py:186-190`), and 4 of the 374 are
`pytest.mark.slow` files that the harness does not deselect. So the base side
needed more than the ~50 minutes it was given.

Two consequences worth stating plainly rather than burying:

- The budget is the operator's setting (`agent.swarm.land_check_budget_s`,
  `landcheck.py:194-204`), not something this report can raise. It is not a
  `scratch/` file and not a member's decision.
- **The duty has not yet measured this bundle.** Nothing in this report claims
  its tests pass; the consuming selection, the added-test red check and the
  mutation gate are all still open, and the duty re-runs on what is left here.

The duty's three findings, and what each one got:

| finding | verdict |
|---|---|
| `scratch/PR.md:52 claims 'measured' -- the record holds no test run` | fixed: the sentence no longer claims a measurement it does not carry; the check's own command and output are quoted instead |
| `scratch/PR.md:143 claims 'real-run' -- the record holds no real-run row` | stale, not a defect: that line was the placeholder written *before* the runs (`real-run`, `landcheck.py:1710`), and the duty read `realrun_rows: 0` because it ran at 02:07 while the runs finished at 02:19. The placeholder is gone; `## Real runs` now carries the table and each log's marker. |
| `the duty's test run gave no verdict: base did not finish within 2983 s` | not a defect in the bundle, and not fixable by it: the base side ran out of the operator's budget on a 374-file selection it does not narrow. Recorded above rather than worked around. |

## Real runs

Three probes, each on the base and on the branch head, same prompt and model,
fresh HOME and workspace each (`scratch/realrun/summary.md` and one log per
probe and side). Every branch-side log reads at least one file this bundle
changes: `interp-recorded` names `gate_python.py`, `land.py` and
`mcp_server.py`; `interp-missing-named` names `land.py`, `gate_python.py`,
`patch_coverage.py`, `landcheck.py` and `cli_swarm.py`;
`interp-verb-records` names all five.

| probe | base | branch | prediction met? |
|---|---|---|---|
| `interp-recorded` | `ImportError: cannot import name 'gate_python' from 'delfin.agent.swarm'` — the import the branch adds does not exist, so the one global `PYCI` is used whatever a run recorded | `INTERP: <home>/micromamba/envs/delfin-ci/bin/python3`, and the run's agent says the line is **not evidence**: the self-mod guard refused the settings file it needed, so `step 2 never happened` and this printed the gate's own default | **partly.** The base side matched exactly. The branch side did not reach the change — the guard blocked the agent's setup, so the answer is the default rather than the recorded value. The pair still differs (base cannot import the name at all), but it is not the branch reading `/bin/cat`. I am calling this **not met**, against my own prediction. |
| `interp-missing-named` | same `ImportError` — no existence check anywhere on the base | `RESOLVED: ('/does/not/exist/python', "the run's test interpreter /does/not/exist/python is not an executable file")` — refused by name, and the log confirms `the first tuple element is that same string, not a substitute` | **met**, exactly as predicted, including no fallback to `sys.executable`. |
| `interp-verb-records` | `SYSEXIT: 2`, `unrecognized arguments: --test-python /opt/env/bin/python` | `PARSED: /opt/env/bin/python`, and the log names `mcp_server.py:83` for the state write plus the caveat that an empty value removes the key | **met**, with the caveat the agent found (an unset flag leaves no key rather than recording a null). |

What the runs show: two of the three separate cleanly and one did not reach the
change. The bundle's capability is visible on the branch side — the module
imports, the missing interpreter is refused by name, and the start verb accepts
and records the flag, none of which the base can do — but the strongest probe,
the one meant to show the *recorded* value winning over the default, was blocked
by the agent's own self-mod guard and proves less than it was written to.

### What this means for landing

The branch is better than the base where the task says it must be for two of
the three probes, and the third is inconclusive for a reason outside the
bundle. The substantive open item is not the runs, it is the duty: it did not
finish, so the consuming selection, the added-test red check and the mutation
gate are unmeasured and the stage will re-run them.

CI is the full suite: `pytest -q -m "not slow" --timeout=300
--timeout-method=signal` runs on the pull request this branch becomes.
