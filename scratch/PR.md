# Package py: the land gate runs each repository's tests with that repository's interpreter — LAND (arm py-a1 taken, arm py-a2 rejected, one gap closed by the integrator)

Branch `wave/day-gate-python/py-int`, commits over `origin/main` (`0b423a7fa`):
`8e26e175a` (squash of py-a1's `0447a9e60`+`e50ed427a`+`c45095960`),
`45a0fb461` (pcov-verb gap + ledger re-pin), then this report. Proof test file:
`tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py`
(9 tests; red on the base, green on the branch). Real-run probe names:
`interp-recorded`, `interp-missing-named`, `interp-verb-records` (requested in
`scratch/realrun.json`; predictions below, judged on resume).

## Proof table (one row per package; the land gate reads this table)

| package | test | real run | decision |
|---|---|---|---|
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-recorded` | take: arm py-a1 squashed + integrator gap fix |
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-missing-named` | take: unusable interpreter reported, never replaced |
| py | `tests/test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | `interp-verb-records` | take: the start verb and MCP tool record the choice |

## Item decisions (detail; the gate parses only the table above)

| component | decision | commit | reason (one line) |
|---|---|---|---|
| py-a1: `gate_python.py` (`for_run`/`opi_for_run`/`refusal`/`resolved`/`require`) + rewiring of all 7 PYCI/PYOPI use sites + `h_start(test_python=…)` + `wave start --test-python` + `wave_start` MCP param + 7-test proof file | **take** (squashed) | 8e26e175a | better measured of the two: covers every PYCI **and** PYOPI site incl. OPI pairing, drives product entry points (CLI flag + MCP handler), and carries a scan test no land path reads `PYCI` directly; verified red/green myself (below) |
| py-a2: `land_python.py` + rewiring + `record()` + task-field lookup + public-text-helper extraction | **reject** | — | same problem, competing second module; misses `proof_refusal`'s and `check`'s PYOPI pairing; its extras move personal-data helpers out of `land.py` — out of scope here, and a second copy of the same seam is exactly what one-helper forbids. Measured no better: 6F/1P red, 7P green — same as a1 |
| integrator gap: `land-pcov` verb called `patch_coverage.measure` without `run` | **take** (new fix + 2 tests) | 45a0fb461 | rule 8: the verb holds `args.run` and would still measure a recorded run on the gate's interpreter; the scan test only reads the three swarm modules, not `cli_swarm.py` |
| ledger anchor `calibration_record` land.py:3333→3345 | **take** (re-pin) | 45a0fb461 | the squash hoisted duplicate in-function imports, the definition moved, and `tests/test_the_unmounted_ledger_points_at_live_code.py` (repo-wide invariant) failed ONLY on my tree — fixed, 14 passed after |
| arms' scratch/PR.md commits (f359969bf, 8415b0ad7, f1bdf36a4) | reject | — | report text of the arms, superseded by this file |

Both arms ended finished (no `UNCOMMITTED.md` for either).

## Control first, on the untouched tree (origin/main, before any edit)

- 20 suites importing land/landcheck/patch_coverage (`scratch/int/consumers.txt`):
  `python -m pytest <20 files> -q -p no:cacheprovider` → **1 failed, 320 passed** in 543 s
  (`scratch/int/control-consumers.txt`). The one failure, re-run alone:
  `test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash` — host cannot
  build the cage (`bwrap: loopback: Failed RTM_NEWADDR: Permission denied`),
  pre-existing on main (`scratch/int/control-retry-failing.txt`).

## Red on the base, green on the branch (re-measured, not the arms' numbers)

Base copy = `git archive origin/main | tar -x -C scratch/int/base`, test file copied in
(the copy lives under `scratch/int/`, untracked; a repo-wide collect with it inside
errors — arm py-a1's note — so it is never in a whole-repo run):

| suite | base copy | branch |
|---|---|---|
| a1's `test_the_land_gate_runs_a_runs_tests_on_that_runs_interpreter.py` | **6 failed, 1 passed** (control) — red for its named reasons, e.g. `land.py:2523 reads PYCI; …:1127 reads PYCI` | **7 passed** |
| a2's `test_the_land_gate_tests_a_run_on_the_runs_own_interpreter.py` | **6 failed, 1 passed** — `measure() got an unexpected keyword argument 'run'` etc. | **7 passed** (its own branch) |
| same file + the 2 new pcov tests (9 total) | **7 failed, 2 passed** — the gap test fails for the argv it names: `the coverage step ran on ['…delfin-ci/bin/python', …], not on the run's interpreter …-- the verb dropped the run` | **9 passed** |
| `test_no_agent_module_grows_past_its_budget.py` | green on both (control) | 7 passed; `land.py` stays at its 4500 ceiling, `landcheck.py` exactly 3020, `gate_python.py` 133 lines (new modules are capped by the suite's 1500 rule — green with it present) |

## Suites run on the finished tree (exact commands in the logs under scratch/int/)

- **Final battery** (24 consumer/proof/ratchet/repo-scanner suites + 4 invariant
  suites that import `cli_swarm`, list `scratch/int/final-battery.txt`):
  **1 failed, 407 passed** in 591 s (`scratch/int/final-battery-result.txt`) — the one
  failure is the same host-bwrap test that fails on the base control, byte-identical id.
- **Repo-wide invariant suites** (the lander's own derivation,
  `pre_pr_check.whole_tree_guard_tests()`, 290 suites, CI's `--timeout=300
  --timeout-method=signal`): **54 failed, 6891 passed, 16 skipped, 11 xfailed** in
  2376 s (`scratch/int/invariant-result.txt`).
- **Base control for those failures**: the 15 suites that failed, run on the pristine
  base copy: **53 failed, 106 passed, 3 skipped** — `comm -13` of the FAILED-id sets
  (branch minus ledger) is **empty**: all 53 are host-bound (bwrap/sandbox/service
  session), pre-existing on main. The 54th (ledger anchor) WAS mine and is fixed by
  the re-pin; that suite alone now: **14 passed**.
- **cli_swarm consumers** after the pcov fix: 5 suites incl.
  `test_the_reviewer_prompt_carries_uncovered_lines.py`, `test_sw1_cli.py`,
  ratchet: **48 passed**.
- **Lint**: `ruff check delfin/ tests/ --select F821,F811,F601,F402,F823` →
  All checks passed! (one pre-existing noqa-format warning, also on base).
- **`delfin-dev precheck`** (project gate: changed files + pin tests + lint +
  protocol pin) on the finished tree, `python -m delfin.dev_cli precheck`:
  **53 failed, 6892 passed, 16 skipped, 11 xfailed** in 2405 s, plus the pin
  set **9 passed** (`scratch/int/precheck.txt`). The 53 failure ids are
  **set-identical** to the pristine-base control above
  (`comm -23` of the two FAILED lists: empty) — every one pre-existing and
  host-bound; none is this branch's.

## Real runs (arrived after the request; judged against the predictions below)

All six runs (3 probes x base/branch, fresh HOME each) finished with
`stop=done` and an empty error column in `scratch/realrun/summary.md`; each
log's own `result` event carries `"error": ""`. An independent verifier
sub-agent re-derived all three verdicts from the logs (sa 6c6f6c19):
**CONFIRMED, no overstatement found beyond the two deviations it names below,
which I report here.** (The predictions they were judged against are the
`## Predictions written BEFORE the real runs` section that follows, which was
committed unchanged from before the runs — `git log -p scratch/PR.md` shows
it predates `scratch/realrun/`.) Evidence-shape note the verifier forced: the
harness logs record
`tool_use` + the run's reported output, not raw stdout events, so the quoted
marker lines are what each run executed (matching `tool_use` command in the
same log) and reported; the branch-side strings additionally exist verbatim
in this tree (`gate_python.py:73`, `cli_swarm.py:254/528`, `mcp_server.py:84-85`).

| probe | base log (predicted: ImportError / SYSEXIT 2 / no check) | branch log (predicted: the recorded behaviour) | verdict |
|---|---|---|---|
| `interp-recorded` | probe command run; reported `ImportError: cannot import name 'gate_python'`, no `INTERP:` line; answer: PYCI "is one global interpreter for every run, not a per-run value" | wrote `state.json` = `{"test_python": "/bin/cat"}`, ran the command, answer prints `INTERP: /bin/cat`; read `gate_python.py` (4x), `land.py` (4x), `wave.py` (4x) | PREDICTION MET |
| `interp-missing-named` | reported ImportError, "No `RESOLVED:` line was printed at all"; answer: "no per-run recording, and no existence check on the global one" | untouched env: `RESOLVED: ('<delfin-ci python>', '')` (state unreadable -> gate fallback, expected); with the state visible: `RESOLVED: ('/does/not/exist/python', "the run's test interpreter /does/not/exist/python is not an executable file")` — named refusal, no substitution; touches `gate_python.py`, `land.py`, `wave.py` | PREDICTION MET (deviation below) |
| `interp-verb-records` | reported `SYSEXIT: 2`, `unrecognized arguments: --test-python`; h_start has no such parameter | reported `PARSED: /opt/env/bin/python`; answer cites `cli_swarm.py:254` flag, `:526-528` forwarding to `h_start`, `mcp_server.py:84-85` writing `state["test_python"]`; touches both files | PREDICTION MET |

Deviations the runs recorded themselves (both reported here, not hidden):
in both HOME-sensitive probes the sandbox refused the literal `~/delfin-waves/`
path, so the run placed the state file inside its own workspace and re-ran
with `HOME=<workspace>` — the run labels the re-run as such. What it still
proves is the change: same code path (`wave.root()` = `~` expanded per the
environment), recorded interpreter honoured on the branch, ignored on base.
No product defect appeared in any run; no fix was therefore needed, so no
fix is claimed.

**Lands on the evidence: yes.** Each probe pair differs exactly in the way the
package names (per-run interpreter honoured / named refusal / flag recorded),
each branch-side log contains calls on files this branch changed, and the
proof test is red on the base and green on the branch (table above).

## Predictions written BEFORE the real runs

Probe `interp-recorded` (repo workspace): base answer — `gate_python.py` does not
exist, the gate picks one fixed `PYCI` for every run; branch answer —
`gate_python.for_run` returns the interpreter recorded in the run's `state.json`.
Probe `interp-missing-named`: base — no such check exists anywhere (ImportError);
branch — `resolved()` returns a refusal naming the missing interpreter, and nothing
runs. Probe `interp-verb-records`: base — `wave start` has no `--test-python` flag
and `h_start` records nothing; branch — both exist and write `state["test_python"]`.
Any probe whose branch-side log shows no call touching a file this branch changed is
a refusal for this package, as the rules state.

**Pre-verification of the probe commands themselves** (each prompt's embedded
command run by me on the archive-base copy and on this branch, fresh `HOME`,
before the request was filed — this sharpens the prediction, it does not replace
the real runs, which go through DELFIN and the model):

| probe | base copy output | branch output |
|---|---|---|
| `interp-recorded` | `ImportError: cannot import name 'gate_python'` | `INTERP: /bin/cat` (the recorded value) |
| `interp-missing-named` | same ImportError | `RESOLVED: ('/does/not/exist/python', "the run's test interpreter /does/not/exist/python is not an executable file")` |
| `interp-verb-records` | `SYSEXIT: 2` (`unrecognized arguments: --test-python`) | `PARSED: /opt/env/bin/python` |

(The first draft of probe 3 passed a positional `/tmp/nope/repo` the parser has no
slot for — it died at SystemExit 2 on BOTH trees and would have been a defective
probe; caught by this pre-verification and fixed before filing. Prompts also each
name the changed files to read — `gate_python.py`, `land.py`, `mcp_server.py`,
`cli_swarm.py` — so a branch-side run that executes them leaves a log touch on
files this branch changed.)

## Test-config changes

None: no `conftest.py` (any depth), `pytest.ini`, `setup.cfg`, `tox.ini`, pytest
section of `pyproject.toml` touched. Disclosed fixture change:
`tests/fixtures/unmounted_capabilities.txt` one line — the `calibration_record`
anchor followed the definition from line 3333 to 3345 (the invariant suite pins
file:line pointers; the row's tier is unchanged).

## Prior art (each definition added, compared with main)

- `gate_python.for_run`/`resolved`/`require`/`refusal`/`opi_for_run` — searched
  `git grep -n -i -E "import.?pytest|test_python|interpreter"` on main: the ONLY
  interpreter resolution is `land.PYCI = _S.get("test_python") or sys.executable`
  (land.py:79), one global for every run — the defect itself. `for_run` REUSES that
  value as its default through `_default()`, read from `land` at call time, so every
  existing monkeypatch of `land.PYCI` keeps working and a field-less run is unchanged.
- `mcp_server.h_start(..., test_python="")` — EXTENDS the existing start handler both
  entry points already reach; no second start path.
- `_cmd_wave --test-python` — EXTENDS the existing `wave start` parser.
- Rejected duplicate: py-a2's `land_python.py` implemented the same seam; only ONE
  of the two lands (rule: one helper, one place).
- Nothing new in `cli_swarm.py` beyond passing `run=` — `patch_coverage.measure`'s
  `run` parameter (from the taken commit) is what the verb now uses.

## What I did NOT do, and why

- **Not the whole `tests/` (~55k tests)**: one consumer control alone took 9 min;
  CI shards the full suite. I ran instead: the 290-suite repo-wide invariant
  derivation (the scans for personal data, machine binding, reachability, catalogue
  drift), the 27-suite consumer+proof battery, and a pristine-base control for every
  failure. Full-suite totals are NOT claimed.
- **No push** (not asked; the land stage pushes).
- **`scratch/int/base`, `scratch/int/py-a1`, `scratch/int/py-a2`** (git-archive
  copies used for the red/green proofs) stay on disk untracked; they are never
  inside a whole-repo collection. Not deleted so the logs stay re-checkable.
- a2's task-field reading of `test_python` (member `task.test_python`) not taken:
  a1's start-time recording covers the same use from the product entry; carrying
  two lookup paths would split "chosen once where the run is started".

## Note on the test-file edits (tamper-gate record)

Both recorded edits to the proof file are ADDITIONS by me (the 2 pcov tests) plus one
fix to a helper I had just added: its first version imported `gate_python`, so on the
base it failed with ImportError, not for the behavioural reason it names. The TEST was
wrong (bound to the new module's existence); it was fixed to resolve the default
without that import, and now fails on the base with the argv evidence quoted above
and passes the control on both trees. No existing expectation was rewritten.
