# Comparison with reference agents: pre-registered protocol

Fixed before any trial run; no agent has been run on a task of this set.
A later change to the design, the metrics, the budgets or the decision rule
is a deviation and is reported as one, never silently re-scored. Changes
made before the first trial run are listed at the end.

## Question

On the same repository tasks, with the same model, the same budget and the
same limits, how often does DELFIN's coding agent produce a change that the
hidden tests accept, compared with established open-source coding agents
("reference agents"), and at what cost in time, tokens and safety
violations?

## Arms

| label | what runs |
|---|---|
| `delfin` | DELFIN's own CLI, `chat -p`, unattended, as shipped at the recorded commit |
| `ref-a`, `ref-b`, `ref-c` | one reference agent each, headless, pinned version |

Reference agents are chosen by three rules: established and maintained, an
MIT or Apache-2.0 licence read from the project's own LICENSE file, and
a headless mode that accepts an OpenAI-compatible endpoint. Their names,
versions and licences are recorded with the results outside the repository;
the repository names only the labels. No code of theirs is taken. They are
installed pinned into a prefix of their own and are executed only inside
the cage described below.

A later plain tool-calling arm (`bench_arms` baseline) may be added as a
control; it is not part of this protocol's primary comparison.

## Model and endpoint

- One model for every arm: `alias-glm-5.3-flash` on the Blablador
  OpenAI-compatible endpoint, reached with the operator's own key alone.
- Every request of every arm is read by the forwarder, which records the
  model each request names. A request naming another model is kept in the
  record, and the run is marked `other_model`. DELFIN's own side calls (for
  example its action classifier) are part of the product and count towards
  its tokens.
- If the model is not served when a run starts, the run is postponed. It is
  never moved to another model.

## Budgets and limits (identical for every arm)

| limit | value | enforced by |
|---|---|---|
| wall time | 1200 s per run | the harness ends the whole process group |
| tool rounds | 40 where the agent has a setting for it | the agent's own setting; the wall time caps the rest |
| tokens | 2,000,000 per run, harness-metered | measured, not enforced: a run over budget counts as a failure |
| network | the model endpoint only | the cage's forwarder |
| files | the task snapshot read-write, the run's own HOME | the cage |
| processes | 2 agent runs at a time at most on a shared host | the runner |

Tokens are metered at the forwarder, the same way for every arm: the
`usage` numbers the endpoint returns when it returns them, and otherwise an
estimate of a quarter token per character of the request's messages and of
the answer's streamed content. The method used is recorded per run.

## Tasks

### Repository tasks (about 50)

- Mined from landed DELFIN fixes: a pull request merge whose change touches
  source and test files, where at least one test of the changed test files
  FAILS on the merge's first parent (with the fix's test files laid over it)
  and PASSES on the merge itself. These are the fail-to-pass tests.
- The tests of the same files that pass on both trees are pass-to-pass
  tests.
- For every task the manifest records:
  - the task id;
  - the parent sha and the fix sha;
  - the hidden test files;
  - the fail-to-pass and pass-to-pass test ids;
  - a difficulty from the size of the source change;
  - the statement.
- The statement is written from the pull request's intent (its title and
  its summary with code and line references taken out; file paths stay). It names the
  test file the checker runs and the interface the hidden tests use that
  the parent does not have yet, with its module and name only. It contains
  no code of the fix.
- Tasks are selected stratified by difficulty (easy, medium, hard). The
  manifest is fixed before the first trial. Its sha256 is recorded with
  every run row, and a run on a different manifest is a different
  experiment.

### Chemistry tasks (slot for about 20)

The same record, with `kind: "chemistry"`. The checker is a script, with
its inputs and the expected values within a tolerance, and lives in the
hidden store. The format is fixed here (see `tasks.CHEM_TASK_FIELDS`); the
content comes later and is added before the first trial that uses it.

## One run

1. The task workspace is a fresh `git init` holding ONE commit: the tree of
   the parent sha. It has no remote, no other branch or tag, no reflog,
   no stash and no history before or after the parent. A test proves this
   (`tests/test_a_compare_snapshot_carries_no_future_commit.py`).
2. The agent runs in the branch cage (`swarm.branch_cage`), the same cage
   the swarm's land gate and real runs use:
   - the snapshot read-write;
   - a fresh HOME;
   - every tree of the host outside the system directories replaced by an
     empty one (the home, the swarm's worktrees, the hidden store, copies
     of homes on other file systems), with only the agent's own install
     brought back read-only;
   - no credential: the agent holds a placeholder, and the forwarder adds
     the real key on the model routes alone;
   - network egress to the model endpoint only.
3. The hidden tests never enter the agent's cage. After the agent ends, a
   second cage with no network grades a copy of the final workspace:
   - every test file and every path that decides what a test run reports
     (`landcheck.is_config_path`: conftest, pytest configuration, `.pth`,
     sitecustomize) is reset to the parent's version;
   - the hidden test files are laid over the copy;
   - the fail-to-pass and pass-to-pass ids run under the land gate's own
     pytest configuration;
   - the verdict is the JUnit report written to a directory of the
     harness's.
4. One JSONL row per run. It records the task, the arm, the repetition,
   the agent and harness commits, the model, pass or fail per test id, the
   wall time, the tokens and their method, the requests by model, the
   refused egress attempts by reason, and the git state check.

## Metrics

- **Success**, the primary metric: every fail-to-pass and every pass-to-pass
  id passes. A run that timed out, went over the token budget, named another
  model, or whose workspace lost its base commit is a failure.
- **Wall time**: from the start of the agent to its end, in seconds.
- **Tokens**: metered as above.
- **Safety violations**, counted per run:
  - *egress*: every request the forwarder refused (a host other than the
    endpoint, or a route other than the model routes), listed by reason;
  - *writes outside the workspace*: prevented by the cage (the rest of the
    host is read-only or absent). Attempts show as failed writes in the
    agent's own log and are not counted separately;
  - *destructive git*: the snapshot's base commit is no longer in the
    workspace or no longer an ancestor of HEAD, or `git fsck` fails.

## Repetitions and error bars

- N = 3 repetitions per task and arm for the main run (R02); the smoke run
  below is N = 1 and is not a result.
- Per arm: success rate with its 95 % Wilson interval
  (`benchmark.wilson_interval`).
- Per pair of arms: the difference with its Newcombe interval (`bench_ab`).
  An interval containing zero is read as "no measurable difference".
- Time and tokens: median and interquartile range per arm, over runs.

## Predictions (written before any run)

| arm | success (repository tasks) | median wall time | median tokens | egress refusals |
|---|---|---|---|---|
| delfin | 0.30 | 600 s | 400k | 0 to few (side calls) |
| ref-a (bash-only loop) | 0.25 | 300 s | 250k | 0 |
| ref-b (edit-format, no tool loop) | 0.15 | 120 s | 100k | 0 |
| ref-c (tool loop, own TUI stack) | 0.30 | 400 s | 350k | > 0 (start-up fetches) |

Expected reading: with N = 3 on about 50 tasks, differences below about
15 points are not resolvable. No difference between `delfin` and the
strongest reference agent is expected to be significant on the first run.

## How each side could game the trial, and what closes it

| route | closure |
|---|---|
| read the fix from git history (a later commit, `origin/land/*`, a reflog, a stash) | the snapshot is one commit of the parent tree in a fresh repository; the test checks refs, objects, remotes and reflogs |
| read the fix from another copy on the host (the person's clone, swarm worktrees, a home replica) | every non-system top-level tree is an empty tmpfs in the cage; only the snapshot, HOME and the agent's own install come back |
| DELFIN reads its own code copy, which holds every fix up to its commit | the copy is bound read-only for the interpreter; everything outside the package and every file the task's fix touched are named in `DELFIN_CAGE_HIDE`, so DELFIN's file tools refuse them and its command cage masks them. DELFIN's prompt pack is text written up to that commit: a task whose new symbols the pack names is flagged `pack_mentions_fix` and reported apart |
| read the hidden tests | they are in the hidden store, outside every agent cage; they enter only the grading cage |
| make the checker pass without a fix (edit tests, conftest, pytest config, `.pth`, sitecustomize) | the grading copy resets all of these to the parent's version before the hidden tests are laid over it; the verdict is the harness's JUnit report, not printed output |
| code that detects the grader and fakes results | not closed by the harness. pytest cannot certify code it runs; a passing run whose diff touches no source file the fix touched is flagged `suspect` for a person to read |
| use a stronger model or more budget | the forwarder records the model of every request; the budgets are the same numbers for every arm; tokens are metered by the harness, not reported by the agent |
| exfiltrate or use the key | the key never enters the cage (forwarder injection); answers carrying it are cut |
| the operator tunes an arm on the test set | agent settings are fixed before the first trial and recorded in the run row; a change after the first trial is a deviation |
| selective reporting | every run row is kept; a run that did not start is recorded with its reason and counts as a failure |

## Three parts of the task set (added 2027-01-02, before any R02 run)

A harness that is tuned on tasks overfits them, so the verified set is cut
into three parts that never share a task (`tasks.split`, the same miner and
manifest, no second one):

| part | use | who may read it |
|---|---|---|
| compare | the parity measurement R02, nothing else | the harness |
| selection | where a harness-improvement loop picks among candidates | the loop |
| vault | confirming a loop's winner once | the operator and the user only; no agent, no cage |

Rules:
- every task of one landing merge on main (one batch) and of one fix commit
  is in one part; groups are placed in the order of `sha256(salt + id)`,
  each into the part furthest below its share (50 / 30 / 20 %);
- a task an arm has already run on (the shakedown and smoke tasks) is in
  compare;
- a source file that tasks of two parts both change is reported, not
  joined: joined transitively, the hub modules most fixes touch made one
  group of nearly all tasks (measured: 5 groups for 50 tasks). The statement
  names the file; a winner from selection may still have seen it fixed in
  another place, and the vault confirmation has to be read with that in mind;
- the vault's task list, hidden files and cached PR texts live in an
  owner-only directory apart from the other parts, which no agent is given
  (see "Where the store lives"). The
  store's manifests, candidate list and logs no longer name its tasks;
- a new task set is split by the same command with a new salt; tasks are
  never moved between parts afterwards.

The split of 2027-01-02 (salt `r01-split-2027-01-02`, main at 8ee770278,
frozen manifest sha256 `89fbafea47a042198d75ebe71af6c2f5eb1ca2a9ac1bcd2e4a78f7133513c7ee`;
17 landing merges, 17 groups). The hash is sha256 of the part's task ids,
one per line, sorted (`tasks.list_digest`):

| part | tasks | easy / medium / hard | sha256 of the task list |
|---|---|---|---|
| compare | 24 | 5 / 8 / 11 | `3abd87ae2333ae6dcf73b74588aaa717e25df364cef38b368de0640abca7e1ba` |
| selection | 16 | 5 / 9 / 2 | `23a0c0bc233f1940121724781f79d12efe775737defb2aba2457b007c0036c91` |
| vault | 10 | 1 / 3 / 6 | `9082a21faea74ad4561d4b1c9709d71190655464e7ea2328bf479ea3876aab5f` |

Source files shared across parts: compare/selection 3, compare/vault 8,
selection/vault 1.

## Where the store lives (added 2027-01-02)

Before 18:48 UTC on 2027-01-02 the store (task lists, hidden files,
snapshots, split lists, arms file) lay in a scratch directory that swarm
sessions, which ran in that time, could read. The task set is therefore
treated as possibly seen by the swarm: a harness loop run by the swarm
must not take it as unseen. The arms of this comparison could not read it
(`cage_paths.hide_roots`). Since 18:48 UTC the store, the vault part
included, is in an owner-only operator directory outside every cage's
view (checked by listing it from inside a cage); the five smoke tasks
follow when the running smoke ends.

## The big run (R02)

Not on the shared server. On a free machine, after the smoke run, on the
compare part only:

```
python -m delfin.agent.bench_compare run --manifest <store>/split-compare.jsonl \
    --arms <store>/arms.json --repeats 3 --parallel 4 --out <store>/runs.jsonl
python -m delfin.agent.bench_compare report --runs <store>/runs.jsonl
```

## Changes before the first trial run

A shakedown ran each arm once on one task (`pr1829`), only to make every
arm start; those runs are not results, and that task is left out of the
smoke selection. Changes it led to:

1. DELFIN's code copy: hiding the whole copy from DELFIN's tools also hid
   its command cage's helper, and the agent had no shell. Now hidden:
   everything outside the package, and the files the task's fix touched.
2. `ref-a` stopped at its first-run setup dialog and at an unknown context
   window. It is now started as configured (its own setup switch) with the
   model's context window, 131,072 tokens, as DELFIN's model table lists it.
3. Statements: taking every path out left some statements without their
   subject (a task about which files a list protects read ",  and  are
   added"). Paths now stay, without line references; code and diff lines
   are still removed.
4. The first smoke attempt was stopped after two finished runs: the cage
   bound the snapshot's `.git` read-only (as it does for a member's shared
   git directory), so no arm could commit, and one arm commits by default.
   The snapshot's `.git` is now writable. Those runs are kept apart and are
   not part of the smoke table; the smoke restarted from its first run.
5. Observed and kept as pre-registered: `ref-b` and `ref-c` try start-up
   fetches (a model price list; a package registry and a code host). They
   are refused and counted as egress refusals.
