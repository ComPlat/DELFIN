---
name: method-development
description: Build and evaluate XC method-development experiments through DELFIN's native workflow and swarm contracts; fixed instrument, candidate lineage, selected data, compute budgets and evidence
domains: research, code, workflow, agent-orchestration
---
# Method development: a fixed instrument, separately proposed candidates

The goal is a fast, accurate, compact method. This playbook prepares and uses
infrastructure; it does not authorize an open-ended search or a compute campaign.
The current numerical fixture reproduces PBE. It is not a discovered improvement.

1. Inspect `docs/xc_method_development_architecture.md` and the existing catalog:
   `delfin.tools.describe("xc_evaluate")`,
   `delfin.tools.workflows.list_workflows()` and
   `delfin.tools.platform.describe_application("xc_development_trial")`.
   Reuse the registered block. Do not invent a tool name or a second scheduler.
2. Record the hypothesis, parent candidate hashes, fixed data/version/split,
   basis/grid/SCF protocol, accuracy and runtime criteria, and compute budget
   before a run. Keep candidate proposals separate from the evaluator and test
   population. A proposer cannot improve a result by changing its measurement.
3. Prepare one request with `python -m delfin.xcfit.prepare --help`.
   Export only train or validation rows; no held-out test data in agent worktrees.
   Preparation starts no computation. The request's implementation hash makes
   evaluator changes a new experiment, not a silent continuation of the old one.
4. Execute the checked request via the existing platform, for example
   `run_application("xc_development_trial", request=<absolute JSON path>,
   cores=<allocated cores>, work_dir=<fresh trial directory>)` from
   `delfin.tools.platform`. For background work use DELFIN's existing job/submit
   interface and completion events. There is no separate XC daemon to start.
5. Read the resulting StepResult and `xc_trial/trial.json`, not a model's summary.
   Failed/timeout trials remain failures. Reuse of a completed trial is marked
   and is not a new speed measurement. Incomplete directories require inspection;
   a retry gets a new directory and keeps the previous attempt as evidence.
6. For swarm implementation work, use the existing `swarm-orchestrate` playbook.
   `examples/xcfit/swarm.yaml` is a plan with disjoint data/form/validation scopes.
   Validate/dry-run it through the native swarm command; planning starts no agents.
   Keep shared-contract edits with the integrator. Per-trial budgets do not bound
   the whole swarm: set the swarm/session limits before any authorized launch.
7. Accept extensions only after native discovery and dispatch tests plus scientific
   parity/derivative checks. Quote actual results with their artifacts. MAE is not
   WTMAD-2; frozen-density success is not self-consistent success; a short formula
   is not a measured runtime improvement. No merge or scientific claim follows
   merely from a reviewer approving a branch.

For parallel evaluation use `xc_development_batch` with one shared allocation.
Budget workers times threads, trial RSS, warmups/repeats and fallback attempts.
Do not launch unrelated batches assuming their limits are globally shared.
Preserve raw timing, solver histories and partial species reports on failure.
Declare family ingredients, spin, derivative order, cost and conditions in a
reviewed `Family` plugin; proposals cannot alter the fixed evaluator.

Current boundaries: custom PBE exchange is closed-shell GGA with first/second
density derivatives; optional Libxc GPU DIIS needs hardware parity validation.
No D4, meta-GGA template, full GMTKN55 importer or PySR/LLM search.
These are extension points to build and validate, not capabilities to promise.
