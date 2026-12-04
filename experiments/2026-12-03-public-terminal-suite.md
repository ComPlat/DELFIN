# Public terminal-task suite — protocol

Status: PROTOCOL ONLY. No score from this harness exists yet and none is
recorded here; the first measured run gets a dated addendum to this file,
per `experiments/README.md`.

## 1. The question

When DELFIN's agent is installed inside a public terminal-task container
and scored by that task's own `tests/`, does it pass a preregistered
subset of tasks — and does the plain-loop control arm (`--arm plain`,
added by its own package) answer the same question through the same
harness? Falsifier for the adapter itself: a task whose container tests
fail is scored 0, or an infrastructure fault (no runtime, missing image,
runtime exit 125) is scored as a model failure instead of UNMEASURED.
Either falsifies the instrument, and then no pass rate from it means
anything.

## 2. The one factor that varies

The arm (agent vs plain loop). Same task subset, same seed, same wheel
(`$DELFIN_AGENT_WHEEL`, the agent-only build), same container images,
same endpoint and model, `agent.bash_isolation="auto"` on both sides — the
value the product actually keeps (a written `"off"` is rewritten to it by
`user_settings._apply_security_updates`, so an arm claiming `"off"` would have
measured `"auto"` while the file said otherwise), with
`permissions.allow: ["bash"]` and `--permission-mode acceptEdits`: inside the
container there is no layer to isolate a command, so the bash gate admits only
the auto-allow list, and a task's own build and test commands are not on it.
Not `bypassPermissions`: with no layer the product refuses EVERY command of a
bypass run (`api_client._REFUSAL_BYPASS`), `ls` included. The container IS the
cage, and the container is what confines the grant. Nothing else may differ;
an arm that could not run is UNMEASURED on both sides, never imputed.

## 3. The sample

`load_tasks(root)` over the task-directory root given at run time (the
dataset is INPUT and stays out of the repository), then
`select_subset(seed, n)` with the seed and n stated in the launch record
before any task runs. The seed, not a person, chooses the subset; the
commit the wheel was built from is recorded with it.

## 4. The endpoints

- **primary:** tasks passed / tasks MEASURED (a task is measured when
  its tests ran inside its container and exited; the denominator shrinks
  only when the runtime itself could not run).
- **secondary:** per-task reward (0/1 from the tests' exit code), wall
  time and cost per attempt, count of UNMEASURED rows with their reasons.

## 5. What scores zero

A measured task whose `tests/` exit non-zero scores 0. An agent run that
crashes mid-task still gets its container tested — the tests decide.
Refusing to run an arm scores nothing; it is reported as not run.

## 6. N, stated in advance

N is the subset size at launch (typical first application: 20–40 tasks).
At N=20 this instrument cannot detect a difference smaller than about
±20 percentage points between arms; it is a capability check, not a
fine-grained comparison. Any subset-size change after launch is an
addendum.

## 7. What will not be measured, and why

- Scores of other agent frameworks on the same tasks: their names and
  results stay out of this repository by rule, so a comparison entered
  here could not be cited anyway.
- Per-task identity in anything committed: task names are dataset
  content; only aggregate numbers with the seed go into a record.
- Any run on the shared server: the suite executes task code with its
  dependencies installed; it runs only on the dedicated docker machine
  (owner decision D2), so its numbers carry that machine's label.
