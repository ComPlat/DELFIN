# Foundation evidence: the four CHECK items, measured

Four items were carried as CHECK (state unverified). This document records, for
each one: the claim, the code that carries it, the tests that prove it on
`main`, one adversarial probe run in a worktree, and a verdict.

Baseline: `f787aa3c1` (the commit `refs/remotes/origin/main` named when this
work started; `git rev-parse HEAD origin/main` returned the same sha, so the
package's "merge origin/main first" is met against that ref — `git fetch` is
refused in the member cage, no DNS: `ssh: Could not resolve hostname github.com`).

Method note that decided more than one verdict below: **the first probe of F7
measured an installed DELFIN, not this worktree** (`delfin <-
.../DELFIN_2/DELFIN/delfin/__init__.py`). Every probe re-run below prints the
module file it loaded. A number produced without that line is not a
measurement of this tree.

Probes live in `scratch/` (gitignored by this repository, so they are run
artefacts, not commits): `probe_f1_empty_duty.py`, `probe_f7_expired_hold.py`,
`probe_f7_tick_expiry.py`. Run them as `PYTHONPATH=. python scratch/<name>`.

---

## F1 — lander self-check on `main` (w88): **HOLDS**, one fail-open shape

**Claim.** The land stage measures the four things a brief cannot state: the
bundle merged with current `origin/main`; the tests the bundle adds, run on the
base; mutants of its decisive lines; and a blank-line drift check. Its
`findings` are what stops a landing.

**Code.**
- `delfin/agent/swarm/land.py:land_check` — the one entry the CLI, the MCP tool
  and the stage share (`land.py:1101`), delegating to `landcheck.run`.
- `delfin/agent/swarm/landcheck.py:run` (`:1023`) — the four measurements, in
  order; `cage.available is False` short-circuits to a refusal (`:1099-1106`).
- `delfin/agent/swarm/landcheck.py:blocking_findings` (`:934`) — the verdict;
  `result["ok"] = not blocking_findings(result)` (`:1145`).
- `delfin/agent/cli_swarm.py:_cmd_land_test` — the product verb
  (`swarm wave land-test`), recording `land_selfcheck` in the run's event log.
- `land.INVARIANT_SUITES` (`land.py:482`) and `consuming_tests` (`:547`) — the
  selection, including the repo-wide invariants no importer scan can find.

**Tests on main that prove it.** `tests/test_the_lander_always_runs_the_invariant_suites.py`
(planted ledger drift: the duty selects the ledger suite, and the planted shift
is shown to actually break it), `tests/test_the_harness_runs_the_landers_self_check.py`,
`tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py`,
`tests/test_rt_39_the_gate_does_not_read_the_branch_pytest_config.py`.
Control run, untouched tree, 2026-12-06:
`4 files: 102 passed, 1 failed` — the failure is
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`, whose
finding text is `the duty measured nothing: bubblewrap cannot build a namespace
here (bwrap: loopback: Failed RTM_NEWADDR: Permission denied)`. It is red for
the host, not the code: this container cannot build bwrap.

**Probe.** `scratch/probe_f1_empty_duty.py`, two adversarial result dicts fed to
the verdict function:

| input | findings | fails closed |
|---|---|---|
| every measurement ABSENT (no merge, no tests, no mutants) | `[]` | **no** |
| the same, with `cage.available = False` | `the duty measured nothing: bwrap cannot build a namespace` | yes |

**Verdict: HOLDS with one gap.** The gate fails closed where the cage is
missing, where a step was truncated (`:995`), where a run gave no verdict
(`:1004`), and where the selection was empty *and* the cage was unavailable
(`:984`). But `blocking_findings` has no finding for "the selection was empty
although the cage was available": a duty result that reached no measurement at
all, with `cage.available` left at its default `True`, is certified `ok`.

**The failing input, precisely.** A `result` dict with
`{"merged": {}, "tests": [], "cage": {"available": True}, ...}` and nothing
else: `blocking_findings` returns `[]`, so `run` would set `ok = True`. In the
product this shape is hard to reach (`run` returns early on a failed merge at
`:1108`), so this is a defence-in-depth gap in the verdict function rather than
a reached bypass — but the function is exported and is the only thing that
decides `ok`. Not fixed here: the package says fix nothing, and what a missing
measurement means at the gate is the integrator's call.

---

## F3 — specialist roles have no known bypass (w87): **HOLDS**, now with a test

**Claim.** A specialist declared in a role-spec `tools:` list cannot exceed it.

**Code.**
- `delfin/agent/role_specs.py:admits` (`:256`) — the rule: a native name is
  admitted by its bare entry; `mcp__server__tool` by that exact pinned entry,
  or by the bare `tool` when `server` is in `TRUSTED_MCP_SERVERS`.
- `delfin/agent/api_client.py:_tool_denied_for_role` (`:10001`) — **the layer
  that runs**: deny-by-default, asking `admits` at `:10028`, reached from the
  tool dispatch, not from a text scan.
- `delfin/agent/api_client.py:_role_allowlist` (`:8138`) — intersects the
  role's fixed/preset list with the spec's `bare_names`.

**Tests on main.** `tests/test_a_spec_locked_specialist_stays_in_its_folder.py`,
`tests/test_a_shipped_specialist_resolves_as_a_role.py`,
`tests/test_a_role_spec_hook_guards_only_its_role.py`,
`tests/test_a_caged_command_cannot_create_a_role_spec.py`,
`tests/test_a_delegation_fallback_names_the_specialist_and_says_why.py`,
`tests/test_an_inflected_task_word_is_not_a_mistyped_specialist.py`.
Control run, untouched tree: `53 passed, 1 skipped`.

**Correction.** An earlier version of this section said no suite exercises the
`admits` rule. That is wrong, and the way it was wrong is worth keeping: a grep
for the symbol (`admits`) found nothing because the suite drives the rule
through the layer above it. `tests/test_role_specs.py:380`
(`test_a_bare_tool_name_admits_no_foreign_mcp_server`) pins exactly this
property through `api_client._tool_denied_for_role` — the deny-by-default
executor check, reached from tool dispatch, not the helper: a bare name is
admitted on the trusted servers and denied on `mcp__anyserver__read_file`, and a
pinned entry admits precisely its own server. That is the stronger test, because
it binds to the layer that runs; it is why the added test below is a
characterisation test and not a gap being filled.

**Probe.** Seven spellings of an undeclared tool (`bash`) against a spec that
declares `read_file`, driven through `role_specs.admits` with
`PYTHONPATH=.` and the module file printed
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

**Added test.** `tests/test_a_role_spec_admits_a_tool_by_name_only.py` — seven
cases, each one input a model could write; the negatives are the point.
Evidence: **green on the base** (the property pre-exists; `7 passed` on a
`git archive` copy of `f787aa3c1` with the file copied in), and **red on the
base once the rule is mutated** (`return tool in tools` for the trusted-server
clause → `1 failed, 6 passed`, on exactly
`test_an_untrusted_server_reaches_nothing_by_a_bare_name`). That is a
characterisation test for a property that holds, not a red-on-base fix; it is
labelled so on purpose.

---

## F7 — instruments see mass failures (w98): **HOLDS**, bounded stale window

**Claim.** Two or more members of any run ending on the same endpoint error
within the window (same model, same normalised message) is ONE mass failure: a
hold, one event, one attention notice — and no instrument shows it per member.

**Code.**
- `delfin/agent/swarm/guard.py:_holds` (`:1019`) — the grouping
  (`MASS_FAILURE_WINDOW_S = 3600.0`, `:173`; the window check at `:1041`),
  the hold record, `wave.record(..., "mass_failure", ...)` (`:1060`) and one
  `_attention` notice per outage (`:1067`). Expiry at `:1149-1152`.
- `guard.py:_endpoint_failures` (`:989`) — who counts: a member whose last
  result is an error and that **never received a single tool call**.
- `delfin/agent/swarm/wave.py:held_by_mass_failure` (`:1676`) → `guard.held`
  (`:1165`) — the refusal that stops a new member starting on that model.
- `wave.py:_model_holds_for_status` (`:1688`) — what `wave status` shows
  (`status()` at `:1923` puts it in `model_holds`, `:2017`).
- `delfin/agent/swarm/capacity.py:566-576` — the cap path reads the same hold.

**Tests on main.** `tests/test_a_mass_failure_group_expires_and_clears.py`
(the hour, tool-call exclusion, the attention notice, the way out),
`tests/test_the_swarm_cli_shows_the_mass_failure_hold.py`,
`tests/test_an_endpoint_error_never_becomes_a_final_member.py`,
`tests/test_a_drifting_instrument_is_not_read_as_an_effect.py`.
Control run, untouched tree: `18 passed`.

**Probe 1** (`scratch/probe_f7_expired_hold.py`): a hand-written `.guard.json`
holding a `mass-failure` whose `until` passed two hours ago.
`guard.held("some/model-a")` → `"mass-failure"`; `wave._model_holds_for_status()`
→ the model with reason and members. Both instruments act on a hold whose
window has passed.

**Probe 2** (`scratch/probe_f7_tick_expiry.py`): the same state, then the
product's real `guard.tick()`.
`before: {"held": "mass-failure", "status": ["some/model-a"]}` →
`tick_model_holds: {}` → `after: {"held": null, "status": []}`.

**Verdict: HOLDS.** The stale window is real but bounded: it lasts until the
next tick that reaches `_holds` (`guard.py:650`). The tick has earlier returns
that never reach it (emergency-stop flag `:588-592`, host envelope twice
`:602-609`, loopback stop `:621-626`, honeytoken hit `:634-642`), so on a host
under a stop an expired hold stays in the file — but on such a host nothing is
started at all, so the hold cannot cost a start. What the instruments refuse,
they refuse visibly: the reason, the members and the `until` are all in the row.

---

## F9 — security posture per host/mode, weaker unattended layer refused: **HOLDS**

**Claim.** The posture is reported per host and per mode from the functions the
product decides with, and an unattended start whose required layer does not
hold is refused — it does not proceed at a weaker layer.

**Code.**
- `delfin/agent/security_posture.py:posture` (`:331`) — the six layers, in
  order, each read from the product's own probe (module docstring, `:1-75`).
- `security_posture.py:_required` (`:362`) — the required set: `audit_log`
  always for an unattended start; `filesystem_cage` additionally when the
  start ASKED for bypass and was not started by a person.
- `security_posture.py:start_refusal` (`:485`) — the refusal, failing closed
  when the posture cannot be read (`:506-511`); accepted exceptions recorded
  (`:515-519`).
- Callers, i.e. the layers that run: `cli.py:1464-1482` (`cmd_run`, which
  `cmd_chat -p` goes through), `cli.py:5968` (`security posture` verb),
  `scheduler_daemon.py:238` (a scheduled fire), `remote_gate.py:444`
  (`cage_demand_refusal` for the door's bypass task).
- `delfin/agent/isolation_posture.py:apply_at_start` (`:139`) plus
  `api_client._unisolated_fallback_verdict` (`:24141`, applied at
  `:25382`) — what happens when the cage is missing: the mode is lowered,
  every command off the auto-allow list is refused whatever a classifier says,
  and the refusal is recorded.

**Tests on main.** `tests/test_an_unattended_start_is_refused_when_a_layer_is_missing.py`
(drives `cli.main`; refusal exit 2, no turn made, the person's own run as the
control, the settings exception recorded, a scheduled fire failing),
`tests/test_a_security_posture_command_says_what_holds_here.py`,
`tests/test_the_security_posture_is_visible_where_a_person_looks.py`,
`tests/test_every_agent_start_gets_the_security_environment.py`,
`tests/test_a_one_shot_run_takes_the_interactive_posture.py`,
`tests/test_an_unattended_run_without_isolation_runs_only_the_auto_allow_list.py`.
Control run, untouched tree: `2 failed, 70 passed`. Both failures are in
`test_an_unattended_run_without_isolation_runs_only_the_auto_allow_list.py`
and both are the host: the cage the test's positive cases need cannot be built
in this container (`refused: sandbox could not be applied ([Errno 16] seccomp
filter: Device or resource busy)`; the same `bwrap … Permission denied` F1
hit). Red for the environment, not for the claim — and worth naming as a
host-bound test the package's own rules forbid.

**Probe — the product verb, on this host** (`HOME=$(mktemp -d) python -m
delfin.agent.cli security posture`, exit 0):

```
security posture of this host, mode default (this process was started by: swarm member -- nobody at it)
filesystem cage        active       bwrap holds each command a shell starts
command network        active       socket guard: network only through the egress proxy
MCP process isolation  UNAVAILABLE  agent.mcp_isolation = "off" (the shipped default)
credential isolation   DEGRADED     the keyring package is not installed …; this process is readable by its own commands
approval enforcement   active       mode default: a command off the allow list is asked (nobody); with nobody to ask it is refused
audit log              active       ~/.delfin/audit.log is writable, chain intact (0 record(s))

an unattended start is not refused by any layer here
```

Note `bwrap holds each command` reported here while the bwrap *namespace* probe
fails elsewhere in this container: the two probes disagree, and the posture
report is the one a person reads. That is a discrepancy worth an integrator's
attention.

**Probe — the required-layer rule** (`security_posture._required`, real module
path printed):

| start | required |
|---|---|
| swarm member, asked mode `bypassPermissions` | `audit_log`, `filesystem_cage` |
| the remote door, asked mode `default` | `audit_log` only |

**Verdict: HOLDS.** A machine-started bypass start with no cage is refused by
name before any turn (`cli.py:1480-1482` → exit 2), the required set is read
from the mode that was ASKED for (so `apply_at_start`'s lowering cannot hide
it), an unreadable posture fails closed, and an accepted exception is written
to the audit log. The four non-required layers are reported with their reason,
not silently dropped.

**Not covered:** the door path's `default`-mode start requires only the audit
log, which is the documented design (the approval layer refuses instead of
asking when nobody can answer). I did not find a route that starts a
machine-initiated bypass session while bypassing `start_refusal`; that is an
absence of evidence, not proof — the live mode switches
(`repl_commands.py:458`, `posture_cycle.enter_bypass`, `worker.py:1651`,
`tab_agent.py:9738`) each have their own guard, and I verified the two REPL
ones by reading, not by running.

---

## What this package did NOT do

- **Fixed nothing.** Two gaps are named and left: F1's fail-open verdict for an
  empty-but-caged result, and the host-bound F9 test. Both are the integrator's
  call; the package says a claim that does not hold is the finding.
- **F1 and F7 got no new test.** F1's gap needs a decision about what the gate
  should say, not a test asserting current behaviour; F7's would pin a bounded
  window that is not a defect.
- **One test added**, for F3, on a property that already holds — marked as a
  characterisation test, with its base-green and mutation-red evidence above.
- **No real run.** No model call, no ORCA, no network: `scratch/realrun.json`
  is not written; what real runs would show is listed for the integrator.
- **`tests/` not run whole** (budget): the suites named above were run. The
  repo-wide invariants the package lists (`invariant`, `every_`, `no_`,
  `ledger`, `unmounted`, `personal`, `docstring`) were NOT run to completion
  here and must be, since a new test file changes the tree.
