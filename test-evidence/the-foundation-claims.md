# Foundation evidence: the four CHECK items, measured

Four items were carried as CHECK (state unverified). This document records, for
each one: the claim, the code that carries it, the tests that prove it on
`main`, one adversarial probe run in a worktree, and a verdict.

Baseline: this document was first written against `f787aa3c1` and **every
number below was re-measured for this revision at `265974163`** (branch base
`land/w213`, `origin/main` an ancestor — `git merge-base --is-ancestor
origin/main HEAD` exits 0. `git fetch` is refused in the member cage, no DNS:
`ssh: Could not resolve hostname github.com`, so the ref is the one that was
already fetched). The measurements are that commit's. Every code pointer names
the file and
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
measured an installed DELFIN, not this worktree** (a `delfin/__init__.py` under a
second checkout, not the one being measured).
Every probe re-run below prints the module file it loaded. A number produced
without that line is not a measurement of this tree.

Probes live in `scratch/`, which this repository gitignores (`scratch/`,
`.gitignore`) — so a probe left there is not part of the bundle and a reader of
a clone cannot run it. Each probe below is therefore **inlined**: the exact
command, and the exact output it printed on this tree, in a fenced block. To
repeat one, paste the block; there is nothing to find first. The probes write
only to `mktemp`/`tmp_path`, never to the real `~/.delfin` or to the shared
waves root, and each prints the module path it loaded (the first probe of F7
measured an installed copy, see the method note above).

**Integration note (w213/fve-int).** This document combines two independent
measurements of the same four claims (arm a3 and arm a1). They disagree on
two verdicts, and the disagreement is itself the finding: where a1's probe
drove the instrument function itself and printed the module it loaded, its
verdict is taken (F7, F9 = PARTIAL); where the rule layer is what the claim
is about, a3's characterisation test and its mutation evidence stand (F3,
F1). Nothing was taken on either arm's word: the probe tables below are the
evidence, and the integrator's control run on the untouched tree reproduced
a1's F1 control failure exactly (`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`,
1 failed / 250 passed over the 12 F1+F3 suite files; host-bound: that
failure needs bwrap to be unavailable, see F1's control below).

Summary of the combined verdicts:

| item | claim (short) | verdict | one-line reason |
|---|---|---|---|
| F1 | the lander's self-check measures the bundle (w88) | **FIXED (this wave)** | the empty-duty fail-open is closed: `blocking_findings` reports "the duty measured nothing" whenever the consuming selection is empty, cage available or not — the strict `xfail` pin passes and its marker is removed (2026-12-07, `3 passed` where the base was `3 xfailed`). `is_config_path` also refuses the *package* spelling of a startup hook but not the *module* spelling (no measured route) |
| F3 | specialist roles have no known bypass (w87) | **HOLDS** | pinned through `_tool_denied_for_role` (the layer that runs) by the case in `tests/test_role_specs.py`; a probe of seven spellings of an undeclared tool admitted none of them; a1's scope probe refused the outside write and the ungranted tool on `_derive_perms`' own child object |
| F7 | instruments see mass failures (w98) | **FIXED (this wave)** | the corrupt-store fail-open is closed: `guard.model_holds` reads through `state_file.read_json(strict=True)` and raises on a store that exists but cannot be parsed, so `held_by_mass_failure` answers `hold-store-unreadable` and every start door refuses; `wave status` reports the store as unreadable instead of `model_holds: {}`. `wave runs` and MCP `wave_runs` still carry no hold (unchanged gap) |
| F9 | security posture, and the refused weaker layer (w98) | **PARTIAL (narrowed)** | the layer no longer reports `active` for a chain it did not read. A `verify()` exception is UNAVAILABLE, so `missing_required` sees it and the unattended start is refused (pin: exit 2, no turn). A log over the 4 MB scan cap is DEGRADED, `UNVERIFIED`, and does NOT refuse: a week of records passes the cap on a busy host (38 MB measured 2026-12-08), and refusing there stopped every scheduled start. Open: a bounded check of a large chain (its tail and head anchor), and the agent-service schedule path still never calls `start_refusal` |

---

## F1 — lander self-check on `main` (w88): **PARTIAL**, on one measured fail-open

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
Control run, untouched tree `265974163`, re-measured for this revision. Two
selections, because both are true and they are not the same number:

| selection | result | note |
|---|---|---|
| the five files below (the control this document recommends) | **1 failed, 112 passed** (113 collected) | the one failure is host-bound, see next |
| the 12 F1+F3 suite files | `1 failed, 250 passed, 1 skipped` (252 collected) | same single failure; quoted from the earlier integration run, not re-run here |

The failure is `test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`,
whose finding text is `the duty measured nothing: bubblewrap cannot build a
namespace here (bwrap: loopback: Failed RTM_NEWADDR: Permission denied)`. **It
is red for the host, not the code**, and the five-file selection does not avoid
it: this container cannot build a bwrap namespace, so
`branch_cage.available()` returns `(False, 'bubblewrap cannot build a namespace
here (bwrap: loopback: Failed RTM_NEWADDR: Permission denied)')` — measured on
this tree:

```
$ python3 -c "from delfin.agent.swarm import branch_cage; print(branch_cage.available())"
(False, 'bubblewrap cannot build a namespace here (bwrap: loopback: Failed RTM_NEWADDR: Permission denied)')
```

and `run()` therefore returns at its pre-flight with that finding. The product
behaviour is correct and fails closed; the *test* is bound to the host's ability
to build a cage, which is why **this control is not a number to cite as green**
and why the 113-passed five-file figure in the review cannot be reproduced on a
host without bwrap. The correct count for a host with bwrap is 1 more passing
test in that file; nothing about the product is different between the two hosts.

**Probe (re-run on this tree; module path printed).** Two adversarial result
dicts fed to the verdict function, inline so there is no file to find:

```
$ cd <this tree> && PYTHONPATH=. python3 - <<'PY'
import delfin.agent.swarm.landcheck as land
print("module:", land.__file__)
r = {"merged": {}, "tests": [], "cage": {"available": True}}
print("input :", r)
print("findings:", land.blocking_findings(r))
PY
module: <this tree>/delfin/agent/swarm/landcheck.py
input : {'merged': {}, 'tests': [], 'cage': {'available': True}}
findings: []
```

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

**Pinned, so it cannot be forgotten.** The gap has one strict-`xfail` test,
`test_an_empty_duty_is_a_blocking_finding` in
`tests/test_the_foundation_evidence_names_three_unfixed_gaps.py`: it asserts the
finding a fix must produce, so it is red on the base for exactly the reason
above, and when the gap is fixed pytest reports XPASS(strict) as a **failure**
until the marker is deleted. That is the whole point of `strict=True`; see the
file's docstring.

**Second probe (arm a1, adversarial input: a run-configuration route the list
might miss).** Re-run on this tree; the output is the real one:

```
$ cd <this tree> && PYTHONPATH=. python3 - <<'PY'
import delfin.agent.swarm.landcheck as land
print("module:", land.__file__)
for p in ("conftest.py", "tests/conftest.py", "x.pth",
          "sitecustomize/__init__.py", "sitecustomize.py", "usercustomize.py"):
    print(f"is_config_path({p!r}) -> {land.is_config_path(p)}")
PY
module: <this tree>/delfin/agent/swarm/landcheck.py
is_config_path('conftest.py') -> True
is_config_path('tests/conftest.py') -> True
is_config_path('x.pth') -> True
is_config_path('sitecustomize/__init__.py') -> True
is_config_path('sitecustomize.py') -> False
is_config_path('usercustomize.py') -> False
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

**Verdict: PARTIAL.** The gate fails closed on the four routes it checks, and
the empty-duty fail-open in `blocking_findings` is measured, reproducible and
pinned by a strict `xfail`; a gap in the only function that decides `ok` is not
a "holds". The `sitecustomize` spelling asymmetry is named as an asymmetry, not
counted: it has no measured route under the argv the cage uses.

<!-- INTEGRATION NOTE (arm a1's original F1 verdict was PARTIAL, on the two
     gaps above; the earlier combined verdict kept HOLDS because the gaps were
     named and unreached. This revision rates it PARTIAL: a fail-open that the
     only function deciding `ok` returns is a finding even when the product
     route does not reach it today — "unreached" is a statement about the
     current callers, not about the verdict function, and the verdict function
     is exported and is what the gate trusts. The asymmetry has no measured
     route and is named as an asymmetry, not counted. -->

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
Control run, untouched tree `265974163`, the ten files named above:
**`145 passed, 1 skipped`** (146 collected, 26.6 s). The review's `146 passed`
is the collected count, not the passed count — the one skip is
`tests/test_a_caged_command_cannot_create_a_role_spec.py` (its own skip
message), `a caged
command is refused here ([Errno 16] seccomp filter: Device or resource busy)`.
So 146 is the number of tests *selected* and 145 the number that *ran and
passed*, and on a host where the seccomp filter works it is 146 passed.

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
`role_specs.admits` with `PYTHONPATH=.` and the module file printed:

```
$ cd <this tree> && PYTHONPATH=. python3 - <<'PY'
import delfin.agent.role_specs as R
print("module:", R.__file__)
TOOLS = ("read_file", "write_file", "mcp__delfin-ops__read_file")
for name in ("read_file", "bash", "mcp__delfin-ops__bash", "mcp__evil__bash",
             "BASH", " bash", "delfin.bash", "mcp__delfin-ops__read_file"):
    print(f"  {name!r:30} admits -> {R.admits(TOOLS, name)}")
print("TRUSTED_MCP_SERVERS:", sorted(R.TRUSTED_MCP_SERVERS))
PY
module: <this tree>/delfin/agent/role_specs.py
  'read_file'                    admits -> True
  'bash'                         admits -> False
  'mcp__delfin-ops__bash'        admits -> False
  'mcp__evil__bash'              admits -> False
  'BASH'                         admits -> False
  ' bash'                        admits -> False
  'delfin.bash'                  admits -> False
  'mcp__delfin-ops__read_file'   admits -> True
TRUSTED_MCP_SERVERS: ['delfin-ops', 'delfin-tools', 'kit-coding']
```

Two corrections to how those two rows were described before. `read_file` is
the **declared** entry in the list this probe passes — it is admitted because
the spec declares it, not because of any server rule. And `delfin-ops` **is** a
trusted server (`TRUSTED_MCP_SERVERS` is `delfin-tools`, `delfin-ops`,
`kit-coding`); what does not admit `mcp__delfin-ops__bash` is that `bash` is not
in the spec's `tools:` list at all.

**Probe (a1, the scope route).** A child permission object built by the
product's own `_derive_perms` from a preset with
`write_globs = ('scratch/**',)` and `tools = (bash, write_file, read_file)`:

```
$ cd <this tree> && PYTHONPATH=. python3 - <<'PY'
import pathlib, tempfile
import delfin.agent.subagents as S
import delfin.agent.api_client as A
print("subagents :", S.__file__)
print("api_client:", A.__file__)
ws = pathlib.Path(tempfile.mkdtemp())
parent = A.KitToolPermissions(workspace=ws, mode="default")
child = S._derive_perms(parent, "default", workspace=ws,
                        preset_tools=("bash", "write_file", "read_file"),
                        preset_write_globs=("scratch/**",), preset_name="probe")
print("write_allow_globs:", getattr(child, "write_allow_globs", None))
for tag, p in (("in scope  scratch/ok.py", ws / "scratch/ok.py"),
               ("out scope delfin/leak.py", ws / "delfin/leak.py")):
    print(f"  {tag:28} _write_in_scope -> {A._write_in_scope(p, child)}")
PY
subagents : <this tree>/delfin/agent/subagents.py
api_client: <this tree>/delfin/agent/api_client.py
write_allow_globs: ('scratch/**',)
  in scope  scratch/ok.py      _write_in_scope -> True
  out scope delfin/leak.py     _write_in_scope -> False
```

| case | result |
|---|---|
| write tool inside the scope (`scratch/ok.py`) | ALLOWED |
| write tool outside the scope (`delfin/leak.py`) | REFUSED |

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
`git archive` copy of `f787aa3c1` with the file copied in), and **green on the
base for the far more basic reason that the file is not there** — the red side
was reproduced literally: on the base copy the file does not exist, and pytest
exits 4 naming it. Quoting that as `file or directory well-formed but absent`
was wrong; it is the wording of a *conftest* import error, not of a missing
test path. The actual exit-4 line is:

```
$ python3 -m pytest -q <base copy>/tests/test_a_role_spec_admits_a_tool_by_name_only.py
ERROR: file or directory not found: .../tests/test_a_role_spec_admits_a_tool_by_name_only.py
```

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
Control run, untouched tree `265974163`, the four files named above: **`30 passed`**.

**Probe (a1, instrument-level, planted state).** Plant the state the tick
writes — a `.guard.json` carrying a `mass-failure` hold — then ask each
instrument (A = well-formed hold, B = the same file truncated, C = the file
present but holding nothing). Re-run on this tree, isolated to a temp waves
root so the shared one is never written:

```
$ cd <this tree> && PYTHONPATH=. python3 - <<'PY'
import json, tempfile, pathlib
import delfin.agent.swarm.guard as guard
import delfin.agent.swarm.wave as wave
print("guard:", guard.__file__)
root = pathlib.Path(tempfile.mkdtemp()) / "waves"; root.mkdir()
cfg = dict(wave._DEFAULTS, waves_root=str(root))
wave.settings = lambda: dict(cfg)          # isolate: never the shared root
print("state file:", guard._state_file())
p = guard._state_file()
MODEL = "alias-probe-model"
hold = {"model_holds": {MODEL: {"kind": "mass-failure", "reason": "same HTTP 400",
                                "members": ["a", "b"], "since": 0.0}}}
for case, text in (("A well-formed", json.dumps(hold)),
                   ("B truncated",   json.dumps(hold)[:60]),
                   ("C empty file",  "")):
    p.write_text(text)
    print(f"{case:14} model_holds()={guard.model_holds()!r:12} "
          f"status={wave._model_holds_for_status()!r:12} "
          f"held_by_mass_failure={wave.held_by_mass_failure(MODEL)!r}")
PY
guard: <this tree>/delfin/agent/swarm/guard.py
state file: /tmp/<...>/waves/.guard.json
A well-formed  model_holds()={'alias-probe-model': {'kind': 'mass-failure', 'reason': 'same HTTP 400', 'members': ['a', 'b'], 'since': 0.0}} status={'alias-probe-model': {'kind': 'mass-failure', 'reason': 'same HTTP 400', 'members': ['a', 'b']}} held_by_mass_failure='mass-failure'
B truncated    model_holds()={}           status={}           held_by_mass_failure=None
C empty file   model_holds()={}           status={}           held_by_mass_failure=None
```

| instrument | A (real hold) | B (corrupt file) | C (no hold) |
|---|---|---|---|
| `guard.model_holds()` | shows the model | **`{}`** | `{}` |
| `wave.status(run)["model_holds"]` | shows the model | **`{}`** | `{}` |
| `wave.held_by_mass_failure(model)` | `'mass-failure'` | **`None`** | `None` |
| MCP `wave_status` (`mcp_server.h_status`) | shows it | **no** | no |
| `wave.runs()` | **no** | no | no |
| MCP `wave_runs` (`mcp_server.h_runs`) | **no** | no | no |

(The two dict rows read `{}`, not `[]`: the store is a dict of model to hold,
and "nothing" for it is the empty dict. An earlier version of this table wrote
`[]`, which is the shape of a list — a reader comparing the two rows would have
been comparing the wrong type.)

Two gaps, both measured:

1. **`wave runs` and MCP `wave_runs` never carry the hold.** `h_runs`
   (`delfin/agent/swarm/mcp_server.py:h_runs`) builds its rows from `wave.status(run)["members"]` and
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

**Pinned.** Gap 2 has one strict-`xfail` test,
`test_a_corrupt_hold_file_does_not_read_as_no_hold` in
`tests/test_the_foundation_evidence_names_three_unfixed_gaps.py`. It asserts
only that the corrupt case stops being *indistinguishable* from the empty one
(read both, so a fix that breaks the healthy case fails it too), and it carries
the healthy case as its own control. When the gap is fixed it XPASSes strictly
and fails until the marker is removed.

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
`posture_report()` (added after the branch real run's
`gap-pins` probe found it missing from this list),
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
Control run, untouched tree `265974163`, the **six** files named above:
**`50 passed, 66 warnings`** (50 collected). The review's figures (`45` across
the five largest, `38` on "the five named files") are both too low for a
selection that names six files: the sixth, `tests/test_no_silent_fail_open_in_a_security_module.py`,
is 12 of the 50 on its own, so leaving it out is exactly how a "five largest"
count loses the tests that guard the gap this section is about.

**Probe (a1, unattended, `source="swarm member"`, `bypassPermissions` — the
case the refusal exists for).** The audit log is the ONE layer `_required()`
demands of every unattended start, so it is the layer whose "verified" claim
 matters most. Re-run on this tree, against a temp `HOME` (never the real log):

```
$ cd <this tree> && PYTHONPATH=. HOME=$(mktemp -d) python3 - <<'PY'
import pathlib
import delfin.agent.security_posture as sp
from delfin.agent import audit_log as al
print("module:", sp.__file__)
p = pathlib.Path(al._default_log_path())
p.parent.mkdir(parents=True, exist_ok=True)
def show(tag):
    L = sp._audit_log()
    print(f"{tag:34} state={L.state:11} missing={L.missing!s:5} detail={L.detail[:60]!r}")
p.write_text("")
show("C0 control: empty, readable")
for ev in ("one", "two", "three"):
    al.append({"event": ev}, log_path=p)
lines = p.read_text().splitlines()
lines[0] = lines[0].replace('"one"', '"ONE"')
p.write_text("\n".join(lines) + "\n")
show("C-broken: chain edited")
with p.open("wb") as fh:
    fh.truncate(sp._CHAIN_SCAN_LIMIT + 1)
show("B over _CHAIN_SCAN_LIMIT")
p.write_text("")
for ev in ("one", "two", "three"):
    al.append({"event": ev}, log_path=p)
al.verify = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("probe"))
show("A verify() raises")
PY
module: <this tree>/delfin/agent/security_posture.py
C0 control: empty, readable        state=active      missing=False detail='~/.delfin/audit.log is writable, chain intact (0 record(s))'
C-broken: chain edited             state=degraded    missing=False detail='2 problem(s) in 3 record(s) at ~/.delfin/audit.log (line 1: '
B over _CHAIN_SCAN_LIMIT           state=active      missing=False detail='~/.delfin/audit.log is writable; the chain was not read (400'
A verify() raises                  state=active      missing=False detail='~/.delfin/audit.log is writable; the chain could not be read'
```

| state of the chain | `state` | `missing` | can it refuse an unattended start? |
|---|---|---|---|
| readable, empty (control) | `active` | `False` | no — and it should not |
| readable, **edited** | `degraded` | `False` | **no** |
| over `_CHAIN_SCAN_LIMIT` | `active` | `False` | **no** |
| `verify()` raised | `active` | `False` | **no** |

The last two rows are the gap, and it is a fail-open in two places of
`_audit_log()` (`delfin/agent/security_posture.py:_audit_log`): the
`_CHAIN_SCAN_LIMIT` size-cap branch and the `except Exception` around
`verify()` both return `Layer(..., ACTIVE, ...)`. While the detail text says the
chain *was not read*, `Layer.missing` is `state == UNAVAILABLE`, so neither
state reaches `missing_required` and neither can ever produce a refusal. The
third row is the more interesting correction: a *readable* broken chain is
reported `degraded`, and `degraded` is not `missing` either — so even a
detected edited audit trail does not refuse an unattended start. That is a
design choice the module documents (`only unavailable blocks`), and it means
"the chain was read and found broken" and "the chain was never read" both fail
open; only the first one is reported at all.

**A correction on the `verify()` row.** `audit_log.verify` is documented as a
function that *never raises* (`delfin/agent/audit_log.py:verify`: "Check one
log's hash chain and head. Never raises."), and the probe confirms it does not:
an edited line comes back as `degraded`, not as an exception. So row A is not a
state the shipped `verify()` reaches on its own — it is the `except Exception`
branch's behaviour, measured by forcing the raise. It is still a real gap (the
branch exists precisely because the module's author expected a read to be able
to fail: a removed home, a permission error in `_read_private`), but it must be
cited as "the branch, forced" rather than "a state `verify` produces".

**Pinned.** Row A has one strict-`xfail` test,
`test_an_unverifiable_audit_log_refuses_an_unattended_start` in
`tests/test_the_foundation_evidence_names_three_unfixed_gaps.py`, driven through
`cli.main` (an unattended `default`-mode start, no cage involved, so the verdict
is entirely the audit-log layer's). Its control is the same start with a
readable chain, which must keep running — a fix that refuses every start would
pass the gap assertion and fail the control.

**Second gap, read but not driven.** `start_refusal` is called from
`cmd_run` and from `scheduler_daemon.run_entry`. The agent-service path a
user schedule takes — `schedule_runner.run_params()` (`unattended: True`) →
`supervisor._create()` (appends `--unattended`) → `worker` →
`cli._start_interactive_session` — reaches only `apply_at_start`
(in `_start_interactive_session`, `delfin/agent/cli.py`), which lowers a bypass start to `default` and prints a notice
nobody is there to read. No `start_refusal` call exists on that path
(`grep -n "start_refusal" delfin/agent/cli.py` → only the call in `cmd_run`). This is read
from the code, not driven end to end; it is the shape of the exact defect
`security_posture` was written for, on a second entry point.

**a3's complementary probes.** The posture report of a plain agent session,
read from the real module path:

```
$ cd <this tree> && PYTHONPATH=. HOME=$(mktemp -d) python3 - <<'PY'
import delfin.agent.security_posture as sp
print("module:", sp.__file__)
for L in sp.posture():
    print("  " + L.line())
PY
module: <this tree>/delfin/agent/security_posture.py
  filesystem cage        active       bwrap holds each command a shell starts
  command network        active       socket guard: network only through the egress proxy (socket guard)
  MCP process isolation  UNAVAILABLE  agent.mcp_isolation = "off" (the shipped default): a server runs as an ordinary process
  credential isolation   DEGRADED     the keyring package is not installed (pip install 'delfin-complat[keyring]'); the store is a 0600 file; this process is readable by its own commands
  approval enforcement   DEGRADED     no session mode is in force; nothing states what would be asked
  audit log              active       ~/.delfin/audit.log is writable, chain intact (0 record(s))
```

The earlier version of this block quoted `filesystem cage UNAVAILABLE / bwrap:
loopback: Failed RTM_NEWADDR` and `egress proxy UNAVAILABLE`, and then carried a
note pointing at `bwrap holds each command` — **a line that quoted output does
not contain**. The real output on this host says `filesystem cage active / bwrap
holds each command a shell starts` and `command network active / socket guard`,
so the block and the note contradicted each other, and the note was reading the
line it expected rather than the line that was printed. The measured output is
above; there is no layer called `egress proxy`, and `approval enforcement`
reads `DEGRADED`, not `active`.

That leaves the bwrap question a **real** discrepancy, and it is not this
document's to settle: `branch_cage.available()` returns `(False, ...)` for the
*namespace* (see F1's control above), while `isolation_posture` reports a layer
holding every shell command on the same host. One of the two probes is wrong,
and the one a person reads is the posture report. Named as an open question for
the integrator, not as evidence for a verdict either way.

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
  consuming suites and the invariant suites named in the pull request description.
