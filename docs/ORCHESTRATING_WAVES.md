# Orchestrating waves of DELFIN agents

This is for whoever runs many DELFIN agents at once: a person at the
terminal, a DELFIN lead session, or another coding agent connected over
MCP. It describes how waves have been run on this project since
2026-11-05, and what each step guards against. Every rule below was
written after a measured defect.

## When a wave pays off

Run a wave when the work splits into packages that touch different files,
each small enough for one session, each with a measurable result. Do it
yourself when the work is one change in shared files, smaller than the
coordination it needs, or a question one measurement answers.

Give well-specified work to the wave and keep the expensive reasoning for
yourself: finding the root cause where members failed, and checking what
they produced.

## Connecting

`delfin-agent swarm wave mcp` serves every verb over MCP on stdio (server
name `delfin-swarm`). Register that command with your client once; the
same verbs exist on the command line as `delfin-agent swarm wave VERB`.

Settings (`agent.swarm` in the DELFIN settings):

| key | meaning | default |
|---|---|---|
| `waves_root` | where runs, worktrees and logs live (never under `~/.delfin`) | `~/delfin-waves` |
| `harness` | a separate checkout members run DELFIN from, kept on `origin/main` | the installed DELFIN |
| `max_parallel` | members at once per run | 4 |
| `provider_caps` | members at once per provider, across all runs, e.g. `{"kit": 3}` | none |
| `model_caps` | members at once per model, across all runs, e.g. `{"<model id>": 8}`. The endpoint limits per key **and** per model, so this is the cap a provider cap cannot express. Enforced where members start, as `provider_caps` is: a model at its cap queues its starts. A cap belongs to a **(provider, model) pair**: two keys serving one model id draw on two separate allowances | none |
| `model_siblings` | other deployments of the same model: `{"<model id>": ["<sibling id>"]}`. A start queued for a model at its cap goes to a sibling that has room, and the run records a `rerouted` event naming both ids. A person's statement, never inferred from a name | none |
| `capacity` | decide each model's cap from what its members measured: `{"min": 1, "max": 100, "interval_s": 300}`. The refused share is refusals over **requests** (request records plus the retries the members logged), not over tool calls. Above 12.5 % it lowers the model's cap to one step below the LIVE count, and a cap already at or under the live count is not lowered again -- so a cap can sit BELOW its live count (the members that are running are not killed to meet it). A model with no live member keeps its cap. Below 8 %, with the cap actually binding (`live >= cap`), it raises one step on trial, and a raise is kept only if it pays x1.1 in `calls + 20 * finals`; a model's trial and its two-hour hold apply to that model alone. Unset is off, and off means the caps a decision left behind stop binding | none |
| `autoscale` | decide the swarm-wide live allowance from what the members measured: `{"min": 1, "max": 100, "interval_s": 300, "per_key": 8, "slow_s": 120, "stall_share_max": 0.10, "min_records": 20}`. Each provider is judged on its own evidence and the worst provider decides. Stalls count once per **member** and are divided by that provider's live members (the members seen only when none of its members is live); slow answers are divided by its answers (request records, plus the turn records of a member that wrote none). The larger share is the provider's: at or under `stall_share_max` it is clean; above twice that, or with a third of its members (at least 2) stalled -- the bound `capacity` uses -- it takes one step down (-4 below 24 live, -8 at or above); in between it holds and resets the clean streak. A provider with fewer than `min_records` records is no sample: any stall or slow answer there is bad. A provider with live members and no record holds. A clean interval with fewer than `min_records` records in all holds with the streak kept and carries its records into the next interval; the interval that brings the carried total to `min_records` counts clean, and anything not clean drops the carry (`carried_records` in the audit row). A rate-limit error is bad at any share. Two clean intervals in a row, with the allowance in use, raise one step, up to `max`, the provider caps and `per_key` members per key; a host outside the guard's envelope holds. `stall_share_max` is clamped to [0, 0.25] (a `5` meant as 5 % reads as 0.25); `0` is the rule that any stall is bad. Every decision is a row in `<waves_root>/autoscale.jsonl` with its counts, `bad_share` and each provider's `judged` evidence. Unset is off: `max_live` alone decides | none |
| `member_cpu`, `member_memory`, `member_tasks` | each member's scope ceilings | 200 %, 6G, 1024 |
| `git_identity` | `{"name", "email"}` every landed commit must carry | the swarm job identity |
| `test_python` | interpreter a landed branch's tests run on | this one |
| `test_python_by_repo` | `{repository path: interpreter}`: the interpreter for the worktrees of one repository | `test_python` |
| `test_env_by_repo` | `{repository path: {"prefix": "SQC_", "env": {VAR: value}}}`: variables bwrap sets for the caged land tests of that repository's worktrees (not in bwrap's own environment), and no other repository's. The repository is the run's (`state["repo"]`), never the one a member's worktree names: with the mapping set (this one or `test_python_by_repo`), a call with no run, or a run whose state names no repository, refuses. Every name carries the declared prefix; a reserved prefix (PYTHON, PYTEST, LD, GIT, XDG, DELFIN, SSL, the proxy and libc families, ...) and any name holding KEY, TOKEN, SECRET or PASSWORD or read as a secret's name (AUTH, CREDENTIALS, PASSWD, COOKIE, ...) are refused. A value is a non-empty string; one that looks like a path must be absolute, exist, and be a regular file or a directory that is not a home directory, does not contain one, and is not equal to, under or containing a secret the cage masks, `~/.delfin` or `~/.ssh`; a directory, and the prefix a program is bound with, may hold no socket, fifo or device anywhere below it (a bounded walk; past its limits it refuses); it is resolved once and bound read-only (a program with its environment's prefix). Anything else refuses the run | none |
| `github_repo`, `land_base` | where PRs are opened | the repository's own, `main` |
| `rework_roster` | the models a rework wave runs on: `arms` (a list, default two from the roles), `integrator`, `lander`, `reviewer`, `fixer`, each `{provider, model}` | none; a rework wave is refused until this is set. The reviewer's model family must be known and differ from every author's (arms, integrator, lander, fixer) |
| `rework_repo` | the repository the tick starts a rework wave in (the tick's own working directory is never used) | none; the tick starts no rework wave until this is set |
| `land_hold_deadline_h` | how many hours a **held lander** stays silent before a person is told, once per hold. The hold itself is recorded once, in `<tid>.held`, however many ticks pass; at the deadline one attention item says which run and member is held, on how many findings, and offers release after a waiver, rework or close. A clean result, a new HEAD or a different findings set ends the hold and records `land_selfcheck_released` once. `0` turns the telling off | `6` |

## The shape of a wave

`wave_compose` (Python: `delfin.agent.swarm.compose.compose`) turns a
list of packages into the whole task list. It starts nothing:

1. **Arms**: every package is worked on by members of *different* model
   families, independently. Where they agree, the result is robust; where
   they differ, the difference is the finding.
2. **Integrator**, one per package: it starts when its arms have ended, or
   when a quorum has ended and waited. It re-runs every arm's tests on the
   base (they must fail there) and on the branch (they must pass), keeps
   the better-measured work item by item, and asks for real runs.
3. **Lander**: bundles the landing branches into one branch for one full
   CI run. A serial lander starves every other merger.
4. **Reviewers**: five, of another family than the lander. They are
   read-only, each with one focus: behaviour, tests, safety, claims,
   adversary.
5. **Fixer**: works through every confirmed finding and writes the final
   pull-request text.

A package is `{"id", "title", "body"}`. The body says:

- what to do, and which files to touch;
- which suites to run before and after;
- what to measure;
- which real-run probes would show the change.

The delivery rules (`compose.DELIVERY_RULES`) are appended to every
member's brief.

## Per-model sizing: what an operator changes when it is switched on

The endpoint limits **per key and per model**, so the swarm's size is a
number per model, not one for all of them. Three settings, all off as
shipped:

1. `agent.swarm.model_caps` -- the bound per model, e.g.
   `{"<model id>": 8}`. This is the number an operator KNOWS, and it is
   the one to start from: set it for the models you run.
2. `agent.swarm.model_siblings` -- which ids are other deployments of the
   same model, e.g. `{"<alias id>": ["<direct id>"]}`. Only a person can
   say this; nothing is inferred from a name. A start queued for a model
   at its cap moves to a sibling that has room and is recorded as a
   `rerouted` event, and a sibling the tick holds for a mass failure is
   never chosen.
3. `agent.swarm.capacity` -- `{"min": 1, "max": 100, "interval_s": 300}`
   lets the tick adjust each model's cap from what its members measured.
   Leave it unset until the numbers above look right; switched off, the
   caps a decision left behind stop binding, which is the settings as
   before.

Also set `agent.swarm.provider_caps` if the KEY has a bound: it applies
across models, and while a state file is unreadable and cannot be rebuilt
it is what a model's cap falls back to. With no provider cap set, that
fallback is `capacity.max` (100 by default) -- the largest cap a decision
could have set, which is no bound at all for a swarm smaller than that.

A model live on two providers at once is measured as one row (the records
name the model, not the deployment), so its cap is not decided; the
provider caps bind it. The decision's row says so.

Watch it with `delfin-agent swarm wave capacity` (or the `wave_capacity`
tool of the swarm's MCP server): one row per model with live, cap, refused share,
give-ups and the reason its cap is what it is. The refused share is
refusals over REQUESTS, counted from the request records plus the retries
the members logged -- so it sees a 429 the member survived, which is the
shape a saturated endpoint actually has.

**Retiring an external stepper.** A host that runs its own script to set
sizes must keep running it until `capacity` is measured to act on REAL
member logs, not just on fixtures: run one wave with `capacity` on and
`model_caps` set to the values the script would pick, then compare the
`capacity.jsonl` rows against the script's own log for the same hours. The
two must agree on direction (lower on a saturated model, hold on a binding
cap) before the script is switched off. Until then the script is the
authority and the decision is a second opinion; running both is safe --
`model_caps` is a hard bound and a decided cap can only lower it.

## Running and watching

1. `wave_start(run, tasks, repo)` starts what is ready.
2. `wave_guard_install(systemd=true)` runs the tick every minute as a
   systemd user service, which restarts when it fails and comes back after a
   reboot. Without systemd, `wave_guard_install()` makes it an entry of the
   scheduler daemon, and `delfin-agent swarm wave tick --every 60` runs it
   under any supervisor (tmux on a login node, a batch job). The tick:
   - starts tasks as their dependencies end;
   - runs the stage: real runs outside the member's cage, the resume that
     reads them, the final mark;
   - resumes members an endpoint outage ended;
   - records events;
   - guards the host.
3. `wave_watch(runs, timeout_s, cursors)` blocks until something happens:
   a member ended (and how), went silent, left a traceback, or became
   final. Loop on it and pass the cursors back.
4. `wave_status`, `wave_log` and `wave_review` show what a member did and
   wrote.
5. `wave_resume(run, member, note)` steers a member with your review.
   `wave_add_tasks` appends a later stage.

Capacity is shared. Every orchestrator on an account sees the same runs,
and the provider caps count all of them. Agree on a split with the others
before you raise a limit, and never touch another orchestrator's runs or
worktrees.

## Your review: the members' reports are not evidence

Before anything lands, check it yourself:

- Re-run each new test without its fix: it must fail for the reason it
  names. Then run it with the fix: it must pass.
- Re-measure every number that is claimed.
- Read the code. A test that calls a helper instead of the product entry
  point proves that the helper exists.
- Compare the real-run table with what the text says it shows.
- Search the diff and the PR text for account names, home paths, host
  names and keys.

## Landing

`wave_land()` is a dry run:

1. the branch checks: commits, identity, home paths, forbidden paths;
2. the tests the branch adds, on `test_python`;
3. an independent review by a calibrated pair of reviewers from another
   model family.

`wave_land(push=True)` then pushes the ready branches and opens their
PRs. The reviewers are calibrated first: `delfin-agent swarm wave land
--calibrate`, then `--calibrate-pair`. An uncalibrated reviewer refuses
every branch. That is the design: a review that did not happen is never
reported as one.

Merging stays with a person.

## A review verdict: the rework wave

A review that answers REWORK has its wave composed and STAGED -- by the minute
tick, or by the verb below -- and nothing starts until a person approves the
wave they read. The review is written where the harness owns it, and the
recipe reads it from there:

```bash
delfin-agent swarm wave review-record 1058 --verdict REWORK \
    --branch land/w163 --findings review.json
delfin-agent swarm wave rework 1058 --dry-run   # compose it, write nothing
delfin-agent swarm wave rework 1058             # compose and STAGE it
delfin-agent swarm wave approve 1058            # a person, at a terminal: it starts
```

**Why a person and not the tick.** A rework wave is DELFIN reworking its own
work, and starting one unattended is the self-requeue the operator rule
forbids. `approve` writes the decision under the waves root's `.operator/`
directory -- dot-prefixed, so no run name can reach it, and outside every
member-writable tree -- 0600, bound to the staged
`tasks.json` by sha256, and refuses without a terminal (there is no person
behind a pipe or a service). A task file edited after the approval no longer
matches its digest, so the approval is stale and the run is held again.
`wave.start` itself refuses a staged run that is held, so no other caller --
the MCP `wave_start`, a script, a resume -- can start it either.

**A later stage on an approved wave is a re-composition.** `wave add` /
`wave_add_tasks` append to a run's task list, which is what the approval
digests. Appending to an already-approved wave would make that approval stale
and hold every launch of it, which is why `wave.add_tasks` refuses an approved
run and names the act: re-stage the wave and have its approval given again.
A staged-but-unapproved run is still a draft and takes the append as before.

The record is `<waves_root>/reviews/<pr>.json`, written 0600 through a
temporary and renamed, validated by the reader. Its shape:

```json
{
 "pr": 1058,
 "branch": "land/w163",
 "verdicts": ["MERGE AFTER SMALL FIXES", "REWORK"],
 "priority": 12,
 "probes": "def test_the_brief_carries_the_preamble(): ...",
 "findings": [
  {"id": "f1", "severity": "blocks", "file": "delfin/agent/swarm/rework.py",
   "line": 151, "failure": "the roster is hard-wired to one provider",
   "fix": "read it from agent.swarm.rework_roster", "verdict": "REWORK"}
 ]
}
```

- `pr` (an integer) and `branch` name the wave's base: `origin/<branch>`.
- `verdicts` is the PR's reviews in order; the attempt count is its length,
  and the review-record verb APPENDS to it. Two REWORK verdicts are what the
  recipe's second-failure rule is about.
- `findings`: `id`, `severity` (`blocks` / `should fix` / `note`), `file`,
  `line` (optional), `failure` (what happens) and `fix` (what to do about it).
  Both halves are required -- a finding with no fix asked is one a member
  cannot work, and the verb refuses it rather than writing it.
- `probes` (optional) is the reviewer's probe code, carried verbatim into
  every package brief.
- `priority` (optional) is this PR's, else 12. A `blocks` finding on a
  containment file (`credential`, `sandbox`, `cage`, `guard`, `policy`, `auth`
  …) raises the floor to 14; a higher number is never lowered. A finding can
  say `"security": true` itself.

The wave is 2 arms + an integrator per package, the lander, five reviewers
and a fixer, on the models `agent.swarm.rework_roster` names -- there is no
fallback model id in the recipe, so an unset roster refuses with the key
named. Packages hold at most 4 findings, grouped by file, and each brief
starts with what the item is about: the PR and its branch as the base, a test
RED on the base and GREEN after, machine-independent tests, keep the PR's
scope; then every finding with its failure and its fix, then the probes.

A PR that fails its **second** review is not closed by the tick. The tick
records a recommendation -- an event in the run's log and a row of
`wave_status` (`rework_close_recommended`) naming the PR and its verdicts --
and stops. Closing it is outward and hard to undo, so it takes a person:

```bash
delfin-agent swarm wave rework 1058 --close
```

That command refuses a PR whose record has not collected its second REWORK
verdict, closes it through `gh pr close --comment`, keeps the branch, and
records that it was closed.

## Safety

- Members run caged: no keys in their shell, no push URL, outbound traffic
  only through the egress proxy, and every socket they bind on the
  loopback.
- The tick checks this every minute. If a member's process listens beyond
  the loopback, or the host leaves its envelope on two ticks, every running
  member is stopped. The swarm then holds until a person runs
  `wave_clear_stop`.
- The envelope is memory and load. Memory under the floor always stops.
  A load over the line stops only when the swarm's own processes used at
  least `agent.swarm.guard_min_own_cpu_share` (default 0.5) of the host's
  busy CPU since the last tick (measured on the swarm slice's cgroup, which
  holds the members, their children and the tick's real runs; on a host
  without one, on the members' process trees; a time that cannot be read
  counts as unmeasured and stops like the load alone); below that the load
  is other people's work,
  the tick raises one "host busy with other work" item, and the start gate
  holds new members while the running ones go on.
- A stop marks only the members it found running, identified by their
  process's start time and not by the pid number alone (a pid is handed out
  again once its process ends). `wave_clear_stop` queues the resume of every
  member the host envelope stopped; the tick launches them under the caps
  and the host's room. Members stopped for any other reason stay stopped
  until resumed one by one (`wave_resume` with `after_stop`).
- `wave_emergency_stop(why)` stops every running member by hand. Use it on
  any doubt; worktrees, commits and logs stay.

## Real-run grants

A real run runs the member's branch code, so it holds no credential at
all -- not the model key, not a granted one. The cage's forwarder holds
them: the child is given the credential's name with a placeholder value,
and the forwarder answers the model endpoint (and each granted host)
itself, drops whatever credential header the child sent, adds the real
one, and sends the request on over TLS of its own that verifies the
upstream certificate. Only the listed API calls pass: for the model, chat
completions and the model list (POST, GET); for the ELN, the routes the
ELN tools use -- never the token, user, admin or deleting endpoints. A
response that carries the value back (in any spelling `secret_in` knows)
is not relayed; a streamed model answer is cut there. The child trusts the
forwarder's CA for this one run and nothing else; the CA's key never
leaves the harness process.

A probe that must reach one more service (an ELN test instance) asks for
an operator's grant by name in `scratch/realrun.json`
(`"grants": ["eln-test"]`). The grant itself lives only in the operator's
settings, `agent.swarm.realrun_grants`:

```json
{"agent": {"swarm": {"realrun_grants": {"eln-test": {
  "waves": ["w155", "w156"],
  "members": ["eln1", "p2-*"],
  "credentials": ["CHEMOTION_API_TOKEN"],
  "hosts": ["eln.example.org"],
  "env": {"DELFIN_ELN_URL": "https://eln.example.org"}}}}}}
```

Limits:

- Honoured only for the runs named in `waves` and, when `members` is
  given, only for those members (an exact task id, or a prefix written
  with a trailing `*`); whole or not at all. The prefix is plain text:
  `p2*` also names `p20` and `p2x`, so end it with a separator (`p2-*`).
  A grant a member writes into
  its own files is never read; the summary says why a grant was not
  given, and the probes then run without it.
- One credential per grant, from a fixed table in code
  (`realrun.GRANTABLE_CREDENTIALS`: `CHEMOTION_API_TOKEN`, spent as
  `Authorization: Bearer`). Model keys, GitHub tokens and SSH material
  can never be granted. Values are read from the operator's credential
  store and stay in the harness process.
- `hosts`: exact names (optionally `name:port`, default 443; port 0 and an
  empty port are refused), no wildcards, no scheme or path; an IP literal
  only as written. Upstream is https only, and the forwarder still refuses
  private and loopback addresses. A grant cannot name the model endpoint.
- `env`: only `realrun.GRANTABLE_ENV` names, and never a value that holds
  a granted credential.
- Each grant given or refused is an event (`realrun_grant`) with its name,
  the credential names and the hosts, and never a value.

What holds, and what does not. The child never has a secret, so nothing
it prints, encodes or commits can carry one. The run's output is still
redacted (`credential_forms`, `secret_in`) and so is a refusal the stage
passes to the member, but only as a second line: redaction cannot
recognise every encoding (a review on 2026-12-04 got a value through 19 of
22 encodings when the child did hold it), so it is not what keeps a key
in. What the design does not prevent: a run may SPEND a granted credential
on the routes listed, including the ELN writes the tools make -- grant a
test instance, not a production one.

A run's HOME, workspace and code copies live in `<tmp>/delfin-realrun-*`
and are removed when it ends. A harness killed mid-run leaves them; each
wave start and each tick removes such trees once they are older than six
hours and no process uses them (`realrun.sweep_stale_run_dirs`).

## Lessons the tools now carry

- A member whose launcher has not reaped it is a zombie: it has ended.
  Count it as ended.
- Take the state lock for each change, not for a starter's whole life. A
  lifetime lock deadlocked the stage.
- Never edit a tree while a suite runs over it.
- Never use `git stash` in a shared checkout.
- Never run two writing agents in one tree.
- Commit before every validation run, so its code state is known.
- A real run imports DELFIN from its code copy (`python -P`). Without
  that, a repository-copy workspace imports itself.

## The start gate and the queue verb

`delfin/agent/swarm/start_gate.py` is the repo's home for the operator
start script's refusal table. `delfin-agent swarm wave start` asks it
first (`check(spec, run)`), before any member is launched; a refusal
exits with the table's code: rc 10 the host light (not GRUEN or older
than 300 s — FORCE does not bypass it), rc 9 load1 above 1.1 × cores,
rc 2 the landing jam (finals without a merged PR over 15 or one older
than 3 days; another owner's lane is judged by unfinished runs ≤ 4),
rc 6 orphan runs (the `run_orphans` rule), rc 3 a `swarm-ops` spec
while ops runs are ≥ 1/4 of the running runs, rc 8 a path another
session claims, rc 4 a package body without a `MUST::` line of the
rules tail. `--force` needs a recorded person approval
(`swarm wave force-approve`) and is logged; without one rc 1. A
light that cannot be read refuses — never an empty pass.

`delfin-agent swarm queue start-next` starts at most one queued run
per call through the same gate: the queue file, the kill switch and
`MAXQ` come from settings, a lock keeps two calls from overlapping,
and the start is detached (`start_new_session=True`), never tied to
the caller's terminal. The quiet window is a setting
(`start_gate_quiet_window`, empty by default on other machines; the
server's own value in its settings), not a constant in the code.
