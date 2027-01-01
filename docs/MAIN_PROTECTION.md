# How main is protected

`main` is the branch every DELFIN user installs from, and on shared clusters
a change to it reaches calculations other people are running. It is
protected by four GitHub rulesets. Their configuration lives on GitHub, not in
this repository; this document is the reference for what they hold, why, and
the one sanctioned way around them.

Current state, as GitHub enforces it:

    gh api repos/ComPlat/DELFIN/rules/branches/main

## The rulesets

| Ruleset | Holds | Bypass |
|---|---|---|
| `main-hard-limits` | `main` cannot be deleted or force-pushed | none |
| `main-required-checks` | the ten required checks below (the branch need not contain the current `main`, see below); CodeQL code scanning | none |
| `protect-main` | a pull request, approved by a code owner (`.github/CODEOWNERS`) after its last push, with every review thread resolved | repository admins |
| `protect-release-tags` | `refs/tags/v*` cannot be moved or deleted | repository admins |

The split between `main-required-checks` and `protect-main` is deliberate.
A review requirement that an admin may bypass still leaves an audited
decision by a person who read the change. A required check that an admin may
bypass leaves nothing: the merge is recorded as passing a gate it never ran.
So the checks hold for admins too, and stepping around them is the explicit,
logged procedure below rather than a flag on a merge command.

## The required checks

`main-required-checks` requires ten checks, listed below, and its
`strict_required_status_checks_policy` is off (as read from the ruleset,
last changed on 2026-12-17): a pull request is mergeable when its own checks
passed, also if its branch does not contain the current `main`.

It was on until then, and the reason it was on still holds: two pull
requests that pass separately can fail together (2026-10-15, #273 and #274,
each green against an older `main`, together broke a test on `main`). It was
turned off because with strict on every merge made every other open pull
request stale, and each one then needed a fresh run of the whole suite on the
shared runners before it could land: landing became one pull request per
full CI run. Pull requests are now landed in batches by the maintainers'
merge train, which merges the ready pull requests into one batch branch,
waits for CI on that combination, and stops when `main` turns red.

Known limit: that combination check lives in the merge train, not in the
ruleset. A pull request merged outside the train lands without a run of the
combination; the first run that sees it is the CI run on `main` after the
merge.

| Check | Workflow | What it establishes |
|---|---|---|
| `tests (py3.11)` | ci.yml | the fast suite on the interpreter production runs; a test that needs a working cage fails there instead of skipping (`DELFIN_EXPECT_ISOLATION`) |
| `lint (ruff)` | ci.yml | no undefined name, shadowed definition or unreachable branch |
| `container isolation (docker, podman)` | ci.yml | the agent's container backends hold their boundary |
| `generalist toolchains (node, cargo, go)` | ci.yml | the agent's test runners for other languages run inside the cage |
| `reference environment (py3.12, numpy 2.2)` | ci.yml | the code runs on the newer stack users install |
| `analyze (python)`, `analyze (actions)`, `analyze (javascript-typescript)` | codeql.yml | static analysis of the code, the workflows and the terminal window (tui/src) |
| `dependency review` | dependency-review.yml | no dependency with a high-severity advisory is added |
| `window and service` | tui.yml | the terminal window and the agent service it talks to |

On a pull request, `tests (py3.11)` checks a SELECTION of the fast suite:
the test files the change can reach (`.github/ci/select_tests.py`, taken
from the base commit, so a pull request cannot loosen it), plus an
always-run set (`.github/ci/always-run.txt`, tests that walk the
repository, tests of modules that read the package's sources). A change it
cannot judge runs the full suite: a `conftest.py`, the build and dependency
files, `.github/workflows/ci.yml` and the files it names, `.github/ci/`, a
file a conftest loads or names, a non-Python file no Python file names, a
selection that would carry most of the suite anyway, any error.
`MANIFEST.in` and a `pyproject.toml` change confined to its package-data
tables select the tests that name them and the tests that build a
distribution; another workflow or `.github/` file and `tests/support/` the
tests that import or name them. The check verifies that every selected test
ran exactly once and passed, and its summary says whether it ran a
selection (with its count against the collected suite) or the full suite.
The trade-off: the selection does not follow a function-level import inside
the package, so a test reached only that way is not run on the pull
request. Every push to `main`, every batch pull request (head branch
`batch/*`, the merge train's combination of several pull requests), every
merge-queue group, the nightly and a manual dispatch run the full suite, and the check refuses a selection on
those events, so such a miss turns `main` red right after the merge rather
than passing unseen.

A pull request's side workflows (codeql, dependency review, packaging,
tui, audit, Windows launcher) do no work while it is a draft and start when
it is marked ready, as ci.yml does; a check skipped that way counts as
passed, and a draft cannot be merged. Every one of them cancels its run on
a pull request when a newer push arrives; on main one run is in progress
and at most one waits (ci.yml's concurrency comment).

Tiers (since 2026-12-24). The organisation shares 20 concurrent jobs, and a
ready pull request started 21. A normal ready pull request now runs what has
failed on pull requests: the test shards with `tests (py3.11)`, lint, and
`window and service` where the window is touched. The gate-only jobs run on
a pull request only when its head branch is `batch/*`, the merge train's
combination: `container isolation`, `OPI tests`, `generalist toolchains`
and `reference environment` (ci.yml), `analyze` (codeql.yml),
`dependency review` (dependency-review.yml), `distribution contents`,
`dependency licences` and `REUSE compliance` (packaging.yml), and
`binary (...)` (tui.yml, not required). None of the ci.yml, CodeQL,
packaging and dependency-review ones failed in the last 100 pull-request
runs of its workflow. Every push to `main`, every merge-queue entry, the
nightly and a dispatch run them as before. Each carries the same term after
the draft term:

    (github.event_name != 'pull_request' || startsWith(github.head_ref, 'batch/'))

Since 2026-12-31 a member pull request also runs every one of these jobs
that its change reaches, so a failure the change causes shows on its own
pull request and not first in the batch (train 17a: the OPI job failed on
a test file one member added to its command, CodeQL found two new alerts
in a file one member added; neither job had run on that pull request, and
each cost a bisect round of about 40 minutes). `.github/ci/side_jobs.py`
(the base commit's copy) decides:

- ci.yml's four jobs: the test files each job runs, read from its own
  steps, are in the test selection of the change, or the selection runs
  the full suite (ci.yml, a conftest, a dependency file changed). The
  `side jobs the change reaches` job plans them, and each job's condition
  adds `|| needs.side-jobs.result != 'success' || needs.side-jobs.outputs.<job> == 'true'`;
  a failed planner runs them all.
- `analyze (<language>)`: a changed source any language's analysis reads
  (Python outside codeql-config.yml's `paths-ignore`, a workflow or local
  action, a script under `tui/`) analyses all three languages, so the pull
  request uploads every configuration the base has. The matrix now starts
  on every ready pull request; its first step after the checkout decides
  (`Does the change reach it`, inline, with the base commit's rule read by
  `git show HEAD^1:`; a local action would run the pull request's own
  copy), and a change that reaches none reports success without analysing.
- `dependency review`, `distribution contents`, `dependency licences`,
  `REUSE compliance`: dependency manifests; added or removed paths,
  packaging and licence files, package data; SPDX-tagged files. Decided
  in the job's first step, as for CodeQL.
- `binary (...)`: a change under `tui/` or to tui.yml (the `changes` job).

An event that is not a member pull request, a base without the rule, or
any error answers "reached", and so does a missing answer: the conditions
read `!= 'false'`, never `== 'true'`. The skipped ci.yml jobs count as passed.
`tests/test_a_superseded_or_draft_run_takes_no_runner.py` evaluates each
job's condition for every event against a golden table and holds the
gate-only set; `tests/test_a_member_pull_request_runs_the_side_jobs_its_change_reaches.py`
replays the two cases of train 17a.

The `code_scanning` rule additionally refuses a merge while CodeQL reports a
new alert of severity *error* or a security alert of *high* or *critical*.

Not required, on purpose:

- `dependency audit` (audit.yml, nightly and on demand) audits the closure
  a user installs (`.[agent,docs]`) and is red while an advisory is open
  and not recorded in `.github/ci/audit-ignore.txt`. A vulnerability
  published upstream turns it red on every branch at once, unrelated to the
  change under review; as a required check, or as a job in ci.yml, whose
  conclusion is the merge verdict, it would stop all merges until upstream
  ships a fix. `dependency review` is the change-scoped half and is
  required.
- `binary (...)` (tui.yml) builds the window for four platforms, two of them
  on macOS runners that are scarce; it reports, it does not gate.
- `slow-tests.yml` runs nightly and on demand; `sandbox-macos.yml` (the
  Seatbelt isolation on a macOS runner) runs on a push to `main` or `agent/**`
  that touches the sandbox files, nightly, and on demand.

A required check must be produced on every pull request. A workflow with a
`paths:` filter on `pull_request` never starts for a pull request outside
those paths, and GitHub then waits for the check indefinitely. tui.yml
therefore starts on every pull request and decides inside, in its `changes`
job, whether the window tests apply; a job skipped by its `if:` condition
counts as passed.

`tests/test_the_gate_can_still_say_it_passed.py` holds the list above against
the workflows and against this document: renaming a job renames its check and
silently drops the requirement, and that test fails first; so does a row
added to or missing from the table, or a change of the strict policy stated
here. Changing the list means changing the ruleset, this document and that
test together. The live list, to compare with the table:

    gh api repos/ComPlat/DELFIN/rulesets/25188885 \
      --jq '.rules[] | select(.type == "required_status_checks") | .parameters'

## Emergency procedure (break-glass)

For situations in which the gate itself cannot answer, and waiting would do
more harm than merging untested:

- GitHub Actions is down or a required workflow cannot start;
- a required check is broken for reasons unrelated to any change, and the fix
  for it cannot pass the gate it repairs;
- a security fix must reach users before a full run could finish.

Not for: a slow run, a flaky test, or a deadline. Those wait, or the flaky
test is fixed first.

Only a repository admin can do this. The steps, in order:

1. Write down why: an issue, or the pull request's description, naming which
   of the cases above applies.
2. Disable the checks ruleset:

       gh api -X PUT repos/ComPlat/DELFIN/rulesets/25188885 -f enforcement=disabled

3. Merge the one change that needed it. Nothing else.
4. Re-enable it immediately:

       gh api -X PUT repos/ComPlat/DELFIN/rulesets/25188885 -f enforcement=active

5. Confirm that it is active again: `gh api repos/ComPlat/DELFIN/rules/branches/main`
   lists `required_status_checks` and `code_scanning`.
6. Run CI on the merge commit (`gh workflow run ci.yml --ref main`) and
   record its result next to the reason from step 1.

Every change to a ruleset is recorded in the repository's ruleset history and
the organisation audit log, so the procedure leaves a trace whether or not
the steps are followed. `main-hard-limits` is not part of it: a force-push or
deletion of `main` is never the remedy.
