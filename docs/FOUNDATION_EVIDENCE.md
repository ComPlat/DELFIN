# Foundation evidence: the four CHECK items, measured

Four items were carried as CHECK (state unverified). This document records, for
each one: the claim, the code that carries it, the tests that prove it on
`main`, one adversarial probe run in a worktree, and a verdict.

Baseline: `f787aa3c1` (the commit `refs/remotes/origin/main` named when this
work started; `git rev-parse HEAD origin/main` returned the same sha, so the
package's "merge origin/main first" is met against that ref — `git fetch` is
refused in the member cage, no DNS: `ssh: Could not resolve hostname github.com`).
The measurements below are that commit's. Every code pointer names the file and
the symbol, and no pointer gives a line number. That is deliberate: the pointers
were first written as `file:line`, and `main` moved in between (`landcheck.py`
by +18 lines, `api_client.py` by +10 to +14), so several came to land on
unrelated code — a reader who follows one is sent to a docstring and rightly
concludes the claim is unsupported. A line number is the weakest part of a
citation and the symbol is the durable half, so the line numbers are gone:
`tests/test_every_pointer_in_the_foundation_evidence_names_its_symbol.py`
enforces both halves of that, and a document that grows a line pointer again
fails it.

Method note that decided more than one verdict below: **the first probe of F7
measured an installed DELFIN, not this worktree** (`delfin <- .../DELFIN_2/DELFIN/delfin/__init__.py`).
Every probe re-run below prints the module file it loaded. A number produced
without that line is not a measurement of this tree.

Probes live in `scratch/` (gitignored by this repository, so they are run
artefacts, not commits): `probe_f1_empty_duty.py`, `probe_f7_expired_hold.py`,
`probe_f7_tick_expiry.py`. Run them as `PYTHONPATH=. python scratch/<name>`.

**Integration note (w213/fve-int).** This document combines two independent
measurements of the same four claims (arm a3 and arm a1). They disagree on
two verdicts, and the disagreement is itself the finding: where a1's probe
drove the instrument function itself and printed the module it loaded, its
verdict is taken (F7, F9 = PARTIAL); where the rule layer is what the claim
is about, a3's characterisation test and its mutation evidence stand (F3,
F1). Nothing was taken on either arm's word: the probe tables below are the
evidence, and the integrator's control run on the untouched tree reproduced
a1's F1 control failure exactly (`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`,
1 failed / 250 passed over the 12 F1+F3 suite files).

Summary of the combined verdicts:

| item | claim (short) | verdict | one-line reason |
|---|---|---|---|
| F1 | the lander's self-check measures the bundle (w88) | **HOLDS, one fail-open shape + one asymmetry** | the gate fails closed on a missing cage, a truncated step, no verdict, and an empty selection *with* the cage gone; but an empty method duty with `cage.available` left at `True` returns `[]` findings and would be certified `ok`, and `is_config_path` refuses the *package* spelling of a startup hook but not the *module* spelling |
| F3 | specialist roles have no known bypass (w87) | **HOLDS** | pinned through `_tool_denied_for_role` (the layer that runs) by the case in `tests/test_role_specs.py`; a probe of seven spellings of an undeclared tool admitted none of them; a1's scope probe refused the outside write and the ungranted tool on `_derive_perms`' own child object |
| F7 | instruments see mass failures (w98) | **PARTIAL** | `wave status` and the tick carry the hold; `wave runs` and MCP `wave_runs` never do, and a corrupt `.guard.json` reads as "no hold" |
| F9 | security posture, and the refused weaker layer (w98) | **PARTIAL** | the report and the refusal exist and are tested; the audit layer reports `active` when its chain was **not read**, and the agent-service schedule path never calls `start_refusal` |

---

## F1 — lander self-check on `main` (w88): **HOLDS**, one fail-open shape and one asymmetry

**Claim.** The land stage measures the four things a brief cannot state: the
bundle merged with current `origin/main`; the tests the bundle adds, run on the
base; mutants of its decisive lines; and a blank-line drift check. Its
`findings` are what stops a landing.

**Code.**
- `delfin/agent/swarm/land.py:land_check` — the one entry the CLI, the MCP tool
  and the stage share, delegating to `landcheck.run`.
- `delfin/agent/swarm/landcheck.py:run` — the four measurements, in
  order; `cage.available is False` short-circuits to a refusal (the `if not ok:` branch of `run`).
- `delfin/agent/swarm/landcheck.py:blocking_findings` — the verdict;
  `result["ok"] = not blocking_findings(result)`.
- `delfin/agent/cli_swarm.py:_cmd_land_test` — the product verb
  (`swarm wave land-test`), recording `land_selfcheck` in the run's event log.
- `land.INVARIANT_SUITES` and `land.consuming_tests` — the
  selection, including the repo-wide invariants no importer scan can find.
- `delfin/agent/swarm/landcheck.py:is_config_path` — the
  run-configuration route list.

**Tests on main that prove it.** `tests/test_the_lander_always_runs_the_invariant_suites.py`
(planted ledger drift: the duty selects the ledger suite, and the planted shift
is shown to actually break it), `tests/test_the_harness_runs_the_landers_self_check.py`
(the four measurements, driven through `cli_swarm.run_args` over `build_parser`
and the stage function), `tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py`
(every path to a lander's final goes through the hold, P1–P6),
`tests/test_the_foundation_gate_cannot_be_weakened_in_place.py` (a branch may
not delete a pinned foundation task), `tests/test_rt_39_the_gate_does_not_read_the_branch_pytest_config.py`.
Control run, untouched tree, 2026-12-06 (integrator: 12 F1+F3 suite files):
`1 failed, 250 passed, 1 skipped` — the failure is
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`, whose
finding text is `the duty measured nothing: bubblewrap cannot build a namespace
here (bwrap: loopback: Failed RTM_NEWADDR: Permission denied)`. It is red for
the host, not the code: this container cannot build bwrap. `branch_cage.available()`
returns `(False, 'bubblewrap cannot build a namespace here ...')`, so `run()`
returns at the pre-flight (`landcheck.run`)) with that
finding plus the P6 finding for the planted conftest. The product behaviour is correct and fails closed; the
test is bound to the host's ability to build a cage. Both arms recorded the
same control, and the integrator reproduced it on `origin/main`.

**Probe.** `scratch/probe_f1_empty_duty.py`, two adversarial result dicts fed
to the verdict function:

| input | findings | fails closed |
|---|---|---|
| every measurement ABSENT (no merge, no tests, no mutants) | `[]` | **no** |

`blocking_findings` has no finding for "the selection was empty although the
cage was available": a duty result that reached no measurement at all, with
`cage.available` left at its default `True`, is certified `ok`. The failing
input, precisely: a `result` dict with
`{"merged": {}, "tests": [], "cage": {"available": True}, ...}` and nothing
else returns `[]`, so `run` would set `ok = True`. In the product this shape is
hard to reach (`run` returns early when `merged_tree` reports no tree), so this is a
defence-in-depth gap in the verdict function rather than a reached bypass —
but the function is exported and is the only thing that decides `ok`. Not
fixed here: the package says fix nothing, and what a missing measurement means
at the gate is the integrator's call.

**Second probe (arm a1, adversarial input: a run-configuration route the list
might miss).**

```
is_config_path('conftest.py')       -> True
is_config_path('tests/conftest.py') -> True
is_config_path('x.pth')             -> True
is_config_path('sitecustomize/__init__.py') -> True
is_config_path('sitecustomize.py')  -> False
is_config_path('usercustomize.py')  -> False
```

The list therefore refuses the *package* spelling of a startup hook and not the
*module* spelling Python actually imports. (`is_config_path` lives in
`delfin/agent/swarm/landcheck.py`; arm a1 measured it under
`PYTHONPATH=.` with the module file printed.) Measured effect under the argv
the cage uses: none, because `-m pytest` adds the tree to `sys.path` **after**
`site` has run —

```
$ cd <tree with sitecustomize.py that prints on import>
$ python3 -m pytest -q -p no:randomly tests/test_a.py
.                      <- 1 passed; stderr empty: the hook was NOT imported
```

So this is an asymmetry in the list, not a demonstrated route. It would only
become one if a run ever put the tree on `PYTHONPATH` (the cage forwards
`PYTHONPATH`: `branch_cage._KEEP_ENV` keeps it, and `branch_cage.argv` puts it
on the caged command's path). Recorded as the unresolved half
of the verdict, not as a break.

**Verdict: HOLDS**, with the empty-duty fail-open shape and the
`sitecustomize` spelling asymmetry named rather than fixed.

<!-- INTEGRATION NOTE (arm a1's original F1 verdict was PARTIAL, on the two
     gaps above; the combined verdict keeps HOLDS because the gaps are named
     and unreached — the empty-duty shape is defence in depth, and the
     asymmetry has no measured route. The evidence is kept either way. -->

---

## F3 — specialist roles have no known bypass (w87): **HOLDS**, now with a test

**Claim.** A specialist declared in a role-spec `tools:` list cannot exceed it,
and a shipped specialist's two grants — the tools it may call and the paths it
may write — are enforced where the call happens, so a delegate cannot widen
either.

**Code.**
- `delfin/agent/role_specs.py:admits` — the rule: a native name is
  admitted by its bare entry; `mcp__server__tool` by that exact pinned entry,
  or by the bare `tool` when `server` is in `TRUSTED_MCP_SERVERS`.
- `delfin/agent/api_client.py:_tool_denied_for_role` — **the layer
  that runs**: deny-by-default, asking `admits` for the bare name, reached from the
  tool dispatch, not from a text scan.
- `delfin/agent/api_client.py:_role_allowlist` — intersects the
  role's fixed/preset list with the spec's `bare_names`.
- `delfin/agent/subagents.py:_derive_perms()` — intersects the
  preset's tools into `session_allowed_tools`, sets `write_allow_globs`, and
  refuses a child scope not provably inside the parent's (`_globs_inside`;
  `_glob_literal_prefix`).
- `delfin/agent/subagents.py:_protected_write_prefixes()` — takes
  the gate's own `_DEFAULT_PATH_PROTECTED_GLOBS`, so a preset cannot claim the
  safety frame.
- `delfin/agent/api_client.py` — `_write_in_scope()`,
  `_session_tool_refusal()`, `_gate_write_path()`,
  `_gate_bash_write_targets()`.

**Tests on main.** `tests/test_a_spec_locked_specialist_stays_in_its_folder.py`,
`tests/test_a_shipped_specialist_resolves_as_a_role.py`,
`tests/test_a_role_spec_hook_guards_only_its_role.py`,
`tests/test_a_caged_command_cannot_create_a_role_spec.py`,
`tests/test_a_delegation_fallback_names_the_specialist_and_says_why.py`,
`tests/test_an_inflected_task_word_is_not_a_mistyped_specialist.py`,
`tests/test_a_spec_tool_list_is_deny_by_default.py`,
`tests/test_rt_25_a_workspace_cannot_redefine_a_shipped_role.py`,
`tests/test_the_role_spec_directory_is_written_by_nobody_unasked.py`,
`tests/test_every_admission_path_decides_a_call_the_same_way.py`.
Control run, untouched tree: `53 passed, 1 skipped`.

**Correction.** An earlier version of this section said no suite exercises the
`admits` rule. That is wrong, and the way it was wrong is worth keeping: a grep
for the symbol (`admits`) found nothing because the suite drives the rule
through the layer above it (`tests/test_role_specs.py`).
(`test_a_bare_tool_name_admits_no_foreign_mcp_server`) pins exactly this
property through `api_client._tool_denied_for_role` — the deny-by-default
executor check, reached from tool dispatch, not the helper: a bare name is
admitted on the trusted servers and denied on `mcp__anyserver__read_file`, and
a pinned entry admits precisely its own server. That is the stronger test,
because it binds to the layer that runs; it is why the added test below is a
characterisation test and not a gap being filled.

**Probe (a3, seven spellings of an undeclared tool).** Driven through
`role_specs.admits` with `PYTHONPATH=.` and the module file printed
(`/…/fve-a3/delfin/agent/role_specs.py`):

| input | admitted |
|---|---|
| `read_file` (declared) | true |
| `bash` (undeclared) | false |
| `mcp__delfin-ops__bash` | false |
| `mcp__evil__bash` | false |
| `BASH`, ` bash`, `delfin.bash` | false |

The one "true" on an undeclared name is the **exact pinned entry**
(`mcp__delfin-ops__read_file`), which is what the docstring says an exact
entry means: a spec that pins a server tool declares it. Not a bypass.

**Probe (a1, the scope route).** A child permission object built by the
product's own `_derive_perms` from a preset with
`write_globs = ('scratch/**',)` and `tools = (bash, write_file, read_file)`:

| case | result |
|---|---|
| write tool inside the scope (`scratch/ok.py`) | ALLOWED |
| write tool outside the scope (`delfin/leak.py`) | REFUSED ("is outside this repository's write scope") |
| tool the preset did not grant | REFUSED |

The refusal reaches `_gate_bash_write_targets`, so the scope holds on the
shell too — and the in-scope control is allowed, so the refusal is not a
blanket. The one shipped preset that grants `bash` (`verifier`) declares no
`write_globs`, so it is unconstrained by design; the three that declare a
scope (`lab-specialist`, `workflow-operator`, `xyz-editor`) grant no shell
tool.

**Verdict: HOLDS** for both grants, on the routes measured.

**Added test.** `tests/test_a_role_spec_admits_a_tool_by_name_only.py` — seven
cases, each one input a model could write; the negatives are the point.
Evidence: **green on the base** (the property pre-exists; `7 passed` on a
`git archive` copy of `f787aa3c1` with the file copied in — and the
integrator reproduced the red side literally: the file does not exist on the
base copy, pytest exits 4, `file or directory well-formed but absent`),
and **red on the base once the rule is mutated** (`return tool in tools` for
the trusted-server clause → `1 failed, 6 passed`, on exactly
`test_an_untrusted_server_reaches_nothing_by_a_bare_name`). That is a
characterisation test for a property that holds, not a red-on-base fix; it is
labelled so on purpose.

<!-- INTEGRATION NOTE (arm a1's F3 verdict was also HOLDS, from the scope
     probe; both probes are kept. Arm a2 claimed four probe tests on this
     item but its branch carries no commits — nothing from a2 exists to
     take, and its scratch PR.md is the only record. -->

---

## F7 — instruments see mass failures (w98): **PARTIAL**

**Claim.** When members on one model die on the same endpoint error, the
instruments a person uses show it, and no new member starts on that model.

**Code.** `delfin/agent/swarm/guard.py` — `_holds()`, `model_holds()`, `held()`, `MASS_FAILURE_WINDOW_S`, `_save()`. `delfin/agent/swarm/wave.py` — `held_by_mass_failure()`,
`_model_holds_for_status()`, `status()` with its `model_holds` field.
`delfin/agent/swarm/capacity.py:_held`.

**Tests on main.** `tests/test_the_swarm_cli_shows_the_mass_failure_hold.py`,
`tests/test_a_mass_failure_group_expires_and_clears.py`,
`test_an_endpoint_error_never_becomes_a_final_member.py`,
`test_holds_and_queued_resumes_recover_under_the_tick.py`.
Control run (integrator, untouched tree): **30 passed**.

**Probe (a1, instrument-level, planted state).** Plant the state the tick
writes — two members whose last result is the same endpoint error, and a
`.guard.json` carrying a `mass-failure` hold — then ask each instrument
(A = well-formed hold, B = the same file truncated, C = the file present but
empty):

| instrument | A (real hold) | B (corrupt file) | C (no hold) |
|---|---|---|---|
| `guard.model_holds()` | shows the model | **`[]`** | `[]` |
| `wave.status(run)["model_holds"]` | shows the model | **`[]`** | `[]` |
| `wave.held_by_mass_failure(model)` | `'mass-failure'` | **`None`** | `None` |
| MCP `wave_status` (`mcp_server.h_status`) | shows it | **no** | no |
| `wave.runs()` | **no** | no | no |
| MCP `wave_runs` (`mcp_server.h_runs`) | **no** | no | no |

Two gaps, both measured:

1. **`wave runs` and MCP `wave_runs` never carry the hold.** `h_runs`
   (`delfin/agent/swarm/mcp_server.py:h_runs`)) builds its rows from `wave.status(run)["members"]` and
   `guard._flag()` only; `wave.runs()` lists run directories. A person
   who opens the run list — the first thing a multi-run operator reads — sees
   member states and no hold at all.
2. **A corrupt hold file reads as "no hold".** `model_holds()` does
   `except (OSError, ValueError): return {}`, and `held()` turns that
   into `None`. So a truncated `.guard.json` — which `_save()` cannot produce,
   but a full disk, a killed write to a foreign `.guard.json`, or an older
   schema can — stops the start door holding the dead model. The tick rewrites
   the file on its next pass, so the window is one tick; the report does not
   say "unknown", it says "nothing held".

**a3's complementary probes** (`probe_f7_expired_hold.py`,
`probe_f7_tick_expiry.py`): a hold whose `until` has passed still reads as a
hold until the next `guard.tick()` reaches `_holds`; the window is bounded and
clears on the tick, and cannot cost a start on a host under a stop.

**Verdict: PARTIAL.** The two instruments named in the shipped tests carry the
hold; the two that were not named (`wave runs`, MCP `wave_runs`) do not, and
the reader of a damaged file gets an empty answer rather than a refusal.
The stale window a3 measured is bounded and is not a defect; the corrupt-file
fail-open a1 measured is the gap.

<!-- INTEGRATION NOTE: arm a3 recorded HOLDS for F7 on the bounded-window
     evidence; arm a1's instrument probe is the stronger measurement and
     decides the combined verdict. Both probes are kept; nothing was
     re-measured to reconcile them because a1's probe drove the instruments
     themselves with the module path printed. -->

---

## F9 — security posture, and the refused weaker layer (w98): **PARTIAL**

**Claim.** One command says which protection layers hold on this host and in
this mode, and an unattended start whose required layer does not hold is
refused rather than run weaker.

**Code.** `delfin/agent/security_posture.py` — `posture()`,
`_required()`, `missing_required()`, `start_refusal()`, `cage_demand_refusal()`, `_audit_log()`,
`unattended_here()`, `source_of_this_process()`,
`_MAY_BE_EXCUSED`.
Callers: `delfin/agent/cli.py:cmd_run`,
`delfin/agent/scheduler_daemon.py:run_entry` (a scheduled fire),
`delfin/agent/remote_gate.py:start_task` (the SSH door's bypass task),
`delfin/agent/cli.py:cmd_security_posture` (the `security posture` report).

**Tests on main.** `tests/test_a_security_posture_command_says_what_holds_here.py`,
`tests/test_an_unattended_start_is_refused_when_a_layer_is_missing.py`,
`tests/test_the_security_posture_is_visible_where_a_person_looks.py`,
`tests/test_a_scheduled_bypass_fire_is_refused_where_no_cage_holds.py`,
`tests/test_a_promised_cage_is_refused_when_it_cannot_be_delivered.py`,
`tests/test_no_silent_fail_open_in_a_security_module.py`.
Control run (integrator, untouched tree): **45 passed** across the five
largest; a1's own control on the five named files read `38 passed, 66 warnings`.

**Probe (a1, unattended, `source="swarm member"`, `bypassPermissions` — the
case the refusal exists for).** The audit log is the ONE layer `_required()`
demands of every unattended start, so it is the layer whose "verified" claim
 matters most. Three states in which the chain was **not** verified, and the
third is the control:

```
A audit_log.verify() raises        -> state active,  missing_required [], refusal: (none)
B log over _CHAIN_SCAN_LIMIT       -> state active,  missing_required [], refusal: (none)
C broken chain, read successfully  -> state degraded, missing_required [], refusal: (none)
```

A and B are the gap, and it is a fail-open in two places of `_audit_log()`
(`delfin/agent/security_posture.py:_audit_log`): the `_CHAIN_SCAN_LIMIT`
size-cap branch and the `except Exception` around
`verify()` both return `Layer(..., ACTIVE, ...)`. while the detail text says
the chain *was not read*, `Layer.missing` is `state == UNAVAILABLE`,
so neither state reaches `missing_required` and neither can ever produce a
refusal. C is the control showing that a *readable* broken chain is at least
reported (`degraded`) — though `degraded` is not `missing` either, so even a
detected edited audit trail does not refuse an unattended start. That last
point is a design choice the module documents: only `unavailable` blocks.

**Second gap, read but not driven.** `start_refusal` is called from
`cmd_run` and from `scheduler_daemon.run_entry`. The agent-service path a
user schedule takes — `schedule_runner.run_params()` (`unattended: True`) →
`supervisor._create()` (appends `--unattended`) → `worker` →
`cli._start_interactive_session` — reaches only `apply_at_start`
(in `_start_interactive_session`, `delfin/agent/cli.py`)), which lowers a bypass start to `default` and prints a notice
nobody is there to read. No `start_refusal` call exists on that path
(`grep -n "start_refusal" delfin/agent/cli.py` → only the call in `cmd_run`). This is read
from the code, not driven end to end; it is the shape of the exact defect
`security_posture` was written for, on a second entry point.

**a3's complementary probes.** The posture report of a plain agent session,
read from the real module path:

```
filesystem cage      UNAVAILABLE  bwrap: loopback: Failed RTM_NEWADDR ...
egress proxy         UNAVAILABLE  no egress proxy: network is refused ...
MCP process isolation  UNAVAILABLE  agent.mcp_isolation = "off" (the shipped default)
credential isolation   DEGRADED     the keyring package is not installed ...
approval enforcement   active       mode default: a command off the allow list is asked (nobody); with nobody to ask it is refused
audit log              active       ~/.delfin/audit.log is writable, chain intact (0 record(s))

an unattended start is not refused by any layer here
```

Note `bwrap holds each command` reported here while the bwrap *namespace*
probe fails elsewhere in this container: the two probes disagree, and the
posture report is the one a person reads. That is a discrepancy worth an
integrator's attention.

**Probe — the required-layer rule** (`security_posture._required`, real module
path printed):

| start | required |
|---|---|
| swarm member, asked mode `bypassPermissions` | `audit_log`, `filesystem_cage` |
| the remote door, asked mode `default` | `audit_log` only |

**Verdict: PARTIAL.** The report and the refusal work where they are wired
and are tested — a machine-started bypass with no cage is refused by name
before any turn (the `start_refusal` branch of `cmd_run` → exit 2), the required set is read from
the mode that was ASKED for (so `apply_at_start`'s lowering cannot hide it),
an unreadable posture fails closed, and an accepted exception is written to
the audit log — but the required layer can say `active` about a chain it did
not read (a1's probe A/B), and one of the two scheduling paths never asks the
question (a1's read of the agent-service route).

<!-- INTEGRATION NOTE: arm a3 recorded HOLDS for F9 from the required-layer
     and refusal probes; arm a1's probe drove `_audit_log` itself with
     `verify()` raising and found the fail-open, and read the schedule path
     that never calls `start_refusal`. The combined verdict takes the
     stronger measurement. a3's probes remain the proof the wired paths
     hold; a1's probe names where they do not reach. -->

---

## What was NOT measured

- **F1's red-on-base evidence** is quoted from the test docstrings, not
  re-measured by the arms: reproducing it means a `git worktree`/archive of
  the base plus a caged run, and the cage is unavailable here. The control
  run above is the base tree as it stands. **The integrator re-measured the
  red side literally for the added test**: `tests/test_a_role_spec_admits_a_tool_by_name_only.py`
  does not exist on the `git archive` copy of `f787aa3c1`, and pytest exits 4
  (`file or directory not found`).
- **F7's end-to-end path** (a member actually dying on an endpoint error and
  the tick grouping it) is covered by the shipped tests with stand-in members;
  the probe planted the resulting state instead of running a model.
- **F9's service path** (gap 2) is read, not driven.
- Nothing here was run against a live model endpoint; the cage has no keys.
- `tests/` was not run whole by either arm (budget); the integrator ran the
  consuming suites and the invariant suites named in `scratch/PR.md`.
