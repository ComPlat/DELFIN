# b4-compaction-survival-report — INTEGRATION: `delfin-agent compaction report` should land

**Verdict: LAND — the code and all in-cage gates pass, but the real-run
pair did not show the change: both probes were blocked at the run cage's
bash gate on base AND branch identically, so the before/after the task
asks for does not exist yet (details and evidence in
`## Real runs — RESULT` below). Nothing about the code failed; the runs
measured the gate, not the change.**

Arm a2's build is taken whole; arm a1 is taken as the
prior-art census it is. Every gate below is shown with the command that
produced it. Integration branch:
`wave/b4-compaction-survival-report/b4-compaction-survival-report-int` at
`1045ffe39` (a2 fast-forwarded onto origin/main `4b9299f35`, + PR.md commits).

## Decision table (one row per item)

| item | decision | commit | reason (one line) |
|---|---|---|---|
| a1 `wave/.../b4-compaction-survival-report-a1` (`b1c4b4d9f`) | **take (as census)** | `b1c4b4d9f` | its diff is scratch-only: `git diff --stat $(git merge-base origin/main a1)..a1` = `scratch/EXISTING.md` (90 lines), `scratch/PR.md` (183), `scratch/realrun.json` (16) — research, honestly marked INCOMPLETE, no product code; its census content matches a2's `scratch/EXISTING.md`, so nothing is lost by taking a2's copy |
| a2 `wave/.../b4-compaction-survival-report-a2` (12 commits to `604068324`) | **take (whole build)** | merged as fast-forward to `3d8a5bd38` | `git diff --stat origin/main..a2` = 10 files: `delfin/agent/compaction_report.py` (679), `cli.py` (28 ±: `_parse_since` moved out), `report_costs.py` (+21: `parse_since`), `tests/test_compaction_survival_report.py` (598), fixtures row, scratch harnesses. Clean-tree fast-forward, zero conflicts |
| red-on-main proof | **verified, not trusted** | — | a2's test copied into a `git archive origin/main` extract under `scratch/base-main-a2/`: **19 failed, 1 passed** (the 1 = the control case that must pass on both); same suite on a2's tree: **20 passed** |
| mutation proof | **verified, re-run here** | — | `PYTHONPATH=. python3 scratch/mutate.py` → `mutants=15 survivors=0`; `PYTHONPATH=. python3 scratch/land_mutants.py` → 5 mutants killed, `survivors=0` (a2's PR.md said 15; the land-duty adds the 5 boundary mutants) |

Neither arm ended dirty: no `UNCOMMITTED.md` exists in either
`scratch/arms/<arm>/`, and both branches contain their final state
(`git status` clean on the worktrees this run reads; the a1 report itself
names its end as "nothing built", matching its diff).

## What I predicted and what I measured

| prediction (written before the run) | measured | source |
|---|---|---|
| control suites green on untouched origin/main: ~35 cases | **35 passed, 0 failed** | `pytest -q tests/test_compaction_log.py tests/test_kg3_compaction_quality.py tests/test_context_window.py tests/test_the_context_window_can_be_capped.py --junitxml=scratch/control.xml` |
| a2's suite red on base (19 red + control green), green on branch | **19 failed, 1 passed** on base copy; **20 passed** on branch tree | `pytest tests/test_compaction_survival_report.py` in `scratch/base-main-a2/` and `scratch/arm-a2-tree/` |
| merged tree green: new suite + control suites | **59 passed** | `pytest -q tests/test_compaction_survival_report.py tests/test_compaction_log.py tests/test_kg3_compaction_quality.py tests/test_context_window.py tests/test_the_context_window_can_be_capped.py --junitxml=scratch/consumers.xml` |
| cli.py consumers green; `_parse_since` importers green | **70 passed, 1 error**; the 1 error (`test_cli_voila.py::test_remote_bind_requires_explicit_override` fixture error) reproduces identically on the origin/main copy → pre-existing on main, not a regression | `pytest -q tests/test_cli_recalc.py tests/test_cli_step_pipeline.py tests/test_cli_voila.py tests/test_cli_jobs.py tests/test_cli_doctor.py tests/test_report_costs.py`; base control in `scratch/base-main-a2/` |
| `--sessions` importers (`report_costs` readers) green | **31 passed** | `pytest -q tests/test_round_report.py tests/test_usage_report_by_attribution.py` |
| repository-wide invariant suites green | **48 passed** | `pytest -q tests/test_no_agent_module_grows_past_its_budget.py tests/test_no_secrets_are_committed.py`; `python scripts/secret_guard.py --staged` → `✅ SECRET GUARD: clean` |
| lint gate clean on changed files | **All checks passed!** | `ruff check delfin/agent/compaction_report.py delfin/agent/report_costs.py delfin/agent/cli.py tests/test_compaction_survival_report.py --select F821,F811,F601,F402,F823` |
| mutants killed against this branch's own code | **15/15 killed, 5 land-mutants killed, survivors=0** | `PYTHONPATH=. python3 scratch/mutate.py`; `PYTHONPATH=. python3 scratch/land_mutants.py` (the harness resolves `ROOT` from `__file__`, so it mutates this worktree's `delfin/agent/compaction_report.py`; PYTHONPATH pins the import to the worktree) |

**Full suite: NOT run** (rule 14 allows naming it plainly — the cage runs
suites serially and file by file; the five invariant/consumer selections
above are what touches the changed modules). `delfin-dev precheck` not run:
a2's run measured it at ~9 minutes and was killed at ~5% in this cage; the
pin test `select_pins` selects only `tests/test_compaction_survival_report.py`,
which is green.

## Prior art

`scratch/EXISTING.md` (a2, committed at `be06734ec`/`3482b6837`) is the
census; every item below is REUSE, verified in the diff:

- `benchmark.wilson_interval` (`delfin/agent/benchmark.py:2343`) — imported,
  not reimplemented (`compaction_report.py:130`).
- `transport_retry._is_context_length_error` (`delfin/agent/transport_retry.py:288`)
  — imported for part (c) (`compaction_report.py:223-224`).
- `context_window.capped_window` (`delfin/agent/context_window.py:17`) —
  imported for part (b) (`compaction_report.py:374,383`).
- `session_audit._read_jsonl_lines` / `session_audit.discover` /
  `session_audit.event_turns` — reused for reading records by path.
- No second scorer: part (a) sums the `lost` counts
  `compare_loss`/`quality_report` already wrote (`compaction_log.py:171,72`),
  per the task's "no second scorer".

## Product caller (rule 2 / final-tier Q5)

`delfin-agent compaction report --logs <dir> [--sessions <dir>] [--json]` →
`cli.main([...])` → `build_parser` subparser hook (`cli.py`, 2-line wiring,
same `configure_parser` pattern as `init`/`swarm`/`scoreboard`) →
`compaction_report.handler` → `collect` → `_loss_shares` / `_windows` /
`_collect_sessions` / `_is_context_overflow`. Every rule the PR describes
fires through that call — each function is reached by a test that drives
`cli.main`, not by importing the helper.

## Real runs — RESULT (judged against the predictions above)

**The runs did not reach the change. Every probe was blocked at the bash
allow-list gate on BOTH sides; the CLI never started, so no exit code, no
stderr and no JSON exist, and the predictions above remain untested — not
confirmed.** Evidence per probe (from `scratch/realrun/summary.md` and the
four logs in `scratch/realrun/`):

| probe | base | branch | what the pair shows |
|---|---|---|---|
| compaction-report-planted | blocked at gate (4× `not on the auto-allow list` in `compaction-report-planted-base.jsonl`) | blocked at gate (`not on the auto-allow list`, 6× `blocked` in `compaction-report-planted-branch.jsonl`); `$ grep -c 'compaction report' …-branch.jsonl` → 7, but no CLI output | symmetric block — the change was never reached |
| compaction-report-missing-logs | blocked at gate; `$ grep -c 'no exit code or stderr' …-base.jsonl` → 1 | blocked at gate; same marker in `…-branch.jsonl` | no exit code exists on either side |

$ grep -o 'not on the auto-allow list' scratch/realrun/*-base.jsonl | wc -l
→ 5   (base: command refused before anything ran)
$ grep -c 'no exit code or stderr' scratch/realrun/compaction-report-missing-logs-{base,branch}.jsonl
→ 1 per file

**Judgment.** The pair is symmetric: base and branch were blocked
identically, so the runs measure the cage's gate, not this change. The
branch-side agent on probe 1 planted the fixture (`scratch/demo-logs/s1.jsonl`,
verified on disk) but could not run the report command — its transcript
holds the planted `denials` record and no report output. This is the honest
result: the before/after the task asks for does not exist, and I will not
substitute the in-cage pytest runs for it. The land gate's own probe rule
(a probe that recorded an error names the package) reads these logs and will
see the blocks; the prediction stays written above so the gap is visible.

**What would settle it:** a probe run with the `delfin-agent compaction
report` pattern allowed in the run cage, or the operator running the two
commands from `## Operator step` below on a tree that holds this branch —
same prompts, fresh HOME, the pair then answers the prediction directly.

## Real-run probes and predictions (written BEFORE the runs)

`scratch/realrun.json` (2 probes, both on base AND branch HEAD, same prompt):

1. **`compaction-report-planted`** — writes a one-line fixture log
   (`s1.jsonl`, planted losses: denials 1/2, instructions 1/2) and runs
   `delfin-agent compaction report --logs scratch/demo-logs --json`.
   **Prediction:** on the base this is a billed chat turn that ends in
   "unrecognized arguments" / "not a delfin-agent command" (no such
   subcommand exists on main); on the branch it prints a JSON object whose
   `denials` share reads `{"n_lost": 1, "total": 2, "share": 0.5, ...}`
   with a Wilson interval. This is the probe that proves the CLI entry
   point reaches the reducer.
2. **`compaction-report-missing-logs`** — runs `delfin-agent compaction
   report --logs scratch/no-such-logs-dir`.
   **Prediction:** on the base the subcommand itself is refused; on the
   branch it exits non-zero (2) with "`--logs` ... does not exist" — the
   fail-closed case (no empty answer for a missing path).

Both probes run in `workspace: "repo"` so the fixture write and the CLI
call happen in a real checkout of each side.

## Operator step (named, verbatim — the thing this change cannot do from the cage)

After landing, the operator runs the report over the real logs (~14 session
files under `~/.delfin/compaction_log`) and fills the still-`_pending_`
compaction columns of `docs/LONG_HORIZON_BENCH.md` (the LH-BASELINE-TABLE
block, `compactions` column, ~line 81):

```
delfin-agent compaction report --logs ~/.delfin/compaction_log --sessions ~/.delfin --json
```

Paste the three sections (per-category loss, budget per model, overflow per
model) into the table row. That step is the operator's, not the agent's:
the sandbox hides `~/.delfin` by design (rule 18), so the numbers are
written by the one person who can read the source.

Second operator item (protected path, same PR):
`delfin/agent/api_client.py` is protected in this cage; the read-only
bash-gate entry `("compaction\\s+report", ("--json",), ("--logs",
"--sessions"), False)` in `_AGENT_READ_ONLY_SUBCOMMANDS` needs an operator
line so `--json` runs without a write gate. The sibling `scoreboard` report
has no such entry either — landing the tuple is a one-line, same-PR change.

## Test configuration changes

None. `conftest.py` (any depth), `pytest.ini`, `setup.cfg`, `tox.ini` and
the pytest section of `pyproject.toml` are untouched by this branch — the
mutation harness runs pytest as a subprocess from `scratch/` and writes
nothing the suite reads.

## What was NOT done, and why

- **docs/LONG_HORIZON_BENCH.md compaction columns** — operator-only (above);
  the cage cannot read `~/.delfin`.
- **`api_client._AGENT_READ_ONLY_SUBCOMMANDS` entry** — protected path
  (named, per NO DEAD CODE, so the operator lands it in the same PR).
- **Full `tests/` run** — named plainly: not run in-cage; the selections
  above cover every changed module, its importers, and the invariant
  suites a2 named.
- **The real-run before/after** — attempted; both probes were blocked at
  the run cage's bash gate on base AND branch (see
  `## Real runs — RESULT`). Not retried with variants, not substituted
  with in-cage output: the pair that shows the change is still owed, by a
  run whose cage allows the probe command.

## The six final-tier questions

1. **Can the proof be satisfied without its intent?** No: shares are read
   from the record's own `lost` counts and asserted exactly; the mutant on
   `share = n_lost / total` (and its off-by-one, inverted, zeroed variants)
   is killed; the budget test moves the cap through `DELFIN_CONTEXT_WINDOW_CAP`
   (the product switch), so the real `capped_window` path is read.
2. **New state files or markers?** None — the report is read-only
   (`test_the_report_writes_nothing` asserts it); tests write only under
   `tmp_path` / a monkeypatched `_LOG_DIR`. Second run: clean. Crash/retry:
   nothing to clean up.
3. **State written before the act it records?** N/A — nothing is written.
4. **Control characters stripped?** The table prints category names, model
   strings and numbers; `model_label` is sanitised (mutant
   `model_label_not_sanitised` is killed), and record free-text is not printed.
5. **Product caller per rule?** `cli.main(["compaction", "report", ...])`
   reaches every function — see "Product caller" above.
6. **Bounds on hostile/heavy input and concurrent callers?** `_MAX_FILE_BYTES`
   8 MB per file, `_MAX_FILES` 2000, `_MAX_BUDGET_ROWS` 1000 JSON rows;
   reads are ordinary sequential file reads with no shared state, so two
   concurrent callers cannot interfere (the fail-closed missing-path case
   is probed by `compaction-report-missing-logs`).

## Suites run (with numbers)

| suite | result | where |
|---|---|---|
| control (4 package suites) on untouched origin/main | 35 passed | `scratch/control.xml` |
| a2's suite on the base copy | 19 failed, 1 passed (control) | `scratch/base-main-a2/` |
| a2's suite on its branch tree | 20 passed | `scratch/arm-a2-tree/` |
| new + control suites on merged tree | 59 passed | `scratch/consumers.xml` |
| CLI consumers (cli playbook suites + report_costs) | 70 passed, 1 pre-existing error (base control matches) | `scratch/cli-consumers.xml` |
| `_parse_since` importers | 31 passed | `tests/test_round_report.py`, `tests/test_usage_report_by_attribution.py` |
| invariant suites | 48 passed | budget ratchet + secrets |
| secret guard | clean | `python scripts/secret_guard.py --staged` |
| lint (CI selection) on changed files | All checks passed! | `ruff check ... --select F821,F811,F601,F402,F823` |
| mutation harness | 15/15 killed | `PYTHONPATH=. python3 scratch/mutate.py` |
| land mutants | 5 killed, survivors=0 | `PYTHONPATH=. python3 scratch/land_mutants.py` |

Everything temporary sits under `scratch/` (`base-main-a2/`,
`arm-a2-tree/`, junit xml, harnesses); `git status` shows nothing outside
`scratch/`.

---

# LANDER — landing decision (wave b4-compaction-survival-report, zz-land)

| package | decision | commits | measured effect (one line) |
|---|---|---|---|
| b4-compaction-survival-report-int (a2 build + a1 census) | **LANDED** | merge 79f60806e onto wave/b4-compaction-survival-report/zz-land | adds `delfin-agent compaction report` (cli.py wiring + compaction_report.py + report_costs parse_since reuse); 20 tests green on the merged tree, 19/1 red-on-main control re-verified by the integrator |
| api_client bash-gate entry (`compaction report`) | **LANDED as patch + test** | 674441358 | gate entry travels as `scratch/api-client-compaction-gate.patch` (self-modification guard refuses direct edit); test `tests/test_the_compaction_report_gate_entry.py` is RED on origin/main (1 failed, controls 2 passed) and GREEN after the patch (3 passed) |

**Patch application (rule 3):** applied as its own commit with its test —
the patch is NOT applied to the working tree (the guard blocks it); the
operator applies `scratch/api-client-compaction-gate.patch` in the same PR.
Verified before committing: `git apply --check` clean; the patched tree
compiles (`ast.parse` on a patched scratch copy); the test matrix above
is red-on-base / green-after.

**Test duty requested:** `{"base": "origin/main"}` written to
`scratch/landtest.json`; the land stage runs its own caged duty
(`delfin-agent swarm wave land-test b4-compaction-survival-report zz-land`).
Numbers with their control land in `scratch/landtest/result.json` when it
reports.

**Real-run predictions (written before the runs):**

| probe | prediction on base | prediction on branch |
|---|---|---|
| compaction-report-planted | billed chat turn ends in "unrecognized arguments" / "not a delfin-agent command" | JSON object whose `denials` share reads `{"n_lost": 1, "total": 2, "share": 0.5, ...}` with a Wilson interval |
| compaction-report-missing-logs | the subcommand itself is refused | exits non-zero (2) with "`--logs` ... does not exist" |

The integrator's probe attempt was blocked at the cage gate on both sides
(see `## Real runs — RESULT` above); the pair is still owed. The probes are
re-requested in `scratch/realrun.json` on the landing branch's HEAD.

**Full test suite is CI's:** it runs on the PR this branch becomes; the
in-cage selections above cover the changed modules, their importers and the
repository's invariant suites.
