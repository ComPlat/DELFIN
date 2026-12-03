# Method-development foundation inside DELFIN

Status: draft infrastructure. The target is a **very fast, accurate, lightweight
DFT functional**; this change prepares the framework in which DELFIN's swarm can
build and test such methods. It does not launch a swarm, fit a new functional,
introduce a new agent runtime, or claim a competitive method.

## What the reference implementations teach us

Sources inspected on 2026-12-02; design conclusions below are our interpretation,
not performance claims about DELFIN.

| Reference | Observed foundation | Decision for DELFIN |
|---|---|---|
| [SyFES](https://github.com/google-research/google-research/tree/master/symbolic_functionals/syfes) | Separate dataset, SCF, XC, symbolic and evolution modules; explicit individual/population objects and queued work in [regularized_evolution.py](https://github.com/google-research/google-research/blob/master/symbolic_functionals/syfes/evolution/regularized_evolution.py). Parsed reference computations can be saved before search. | Separate proposal identity, dataset snapshot, evaluation protocol and search. Reuse DELFIN dispatch instead of importing a second evolution server. |
| [GradDFT Functional](https://github.com/XanaduAI/GradDFT/blob/main/grad_dft/functional.py) | The functional contract separates coefficients, energy-density ingredients, differentiable/non-differentiable ingredients and derivative contributions. | Keep numerical ingredients and derivative capabilities explicit. The initial PBE template is a control; future symbolic/meta-GGA forms need declared descriptors, spin/derivative support and independent parity tests. |
| [QCArchive datasets](https://docs.qcarchive.molssi.org/user_guide/datasets/basics.html) | Entries, computation specifications and records are distinct; a dataset references the resulting records. | A proposal is not a calculation or a score. Bind immutable inputs to a concrete trial and keep failed records. Do not equate an LLM's suggestion with a measured result. |
| [AiiDA caching](https://aiida.readthedocs.io/projects/aiida-core/en/stable/topics/provenance/caching.html) | Reuse is tied to process/input hashes and provenance, with failed/invalid results excluded from valid cache sources. | Same path is insufficient for reuse. Check request content, evaluator revision and software environment. Interrupted trials remain visible. No AiiDA service is added. |
| [Skala timing protocol](https://microsoft.github.io/skala/benchmarks/index.html) | Measures XC evaluation, quadrature, J/K construction and whole SCF separately, distinguishes CPU/GPU and startup/first-evaluation overhead. | Track accuracy, runtime and complexity separately. Current end-to-end cold CPU timing is exploratory; future warm-kernel measurements must be a separate protocol, not quietly substituted into a speed claim. |

## Use the framework's actual interfaces

```mermaid
flowchart LR
    S[DELFIN swarm: builders and reviewers] --> P[Candidate proposal and hypothesis]
    D[Versioned development data] --> R[Prepared trial request]
    P --> R
    R --> A[Registered xc_development_trial application]
    A --> E[Native xc_evaluate step]
    E --> W[Bounded numerical child]
    W --> T[Trial artifacts and StepResult]
    T --> V[Independent validation and integration]
    V --> P
```

The registration path is the existing one:

- `delfin.tools.describe("xc_evaluate")` discovers the step through the adapter
  registry's normal directory discovery. Its contract declares the request input,
  named data outputs, `json_report` port and PySCF requirement.
- `delfin.tools.workflows.list_workflows()` and `build_manifest()` expose the
  `xc_development_trial` descriptor together with other workflows.
- `delfin.tools.platform.run_application(...)` builds and runs a normal DELFIN
  pipeline. Its step returns `StepResult`, including failure classification and
  artifact paths. Existing jobs, chain state and result inspection remain usable.
- The built-in `method-development` skill is discoverable in research, workflow,
  code and agent-orchestration sessions. It points to the callable contracts.
- `examples/xcfit/swarm.yaml` uses the shipped swarm spec, roles and disjoint write
  scopes. Native `swarm plan` validates it; it starts nothing.

Two integration defects were exposed by this path: the workflow catalog skipped
all registered `WorkflowDescriptor` instances, even non-classic ones, and the
round-trip loader dropped their input/output declarations. The narrow fixes keep
non-classic descriptors visible and preserve their inherited Application contract.

## Frozen request, isolated attempt, evidence

A request contains a schema version, study/proposal IDs, a hypothesis, parent
candidate hashes, the candidate, a snapshot of one train/validation population,
all numerical settings, resource bounds, and an implementation hash. `prepare`
exports only the selected population, including only the species it needs.
Held-out test rows and geometries are never included in this agent-facing request.
This does not prevent an agent from reading other files it was independently given:
keep held-out source data outside proposal-agent worktrees.

Three identities answer different questions:

| Identity | Meaning |
|---|---|
| candidate SHA256 | Which mathematical method/parameters? Display names excluded. |
| protocol SHA256 in `trial.json` | Which data, split, numerical settings and evaluator? Candidate excluded so variants can be compared under one instrument. |
| trial ID | Which entire request, including hypothesis, lineage and bounds? |

The nested legacy evaluation report also has its own `protocol_sha256`, which
includes the candidate; it identifies that exact evaluation rather than a common
comparison instrument. Use the outer trial protocol for comparisons, plus matching
environment and explicit timing conditions. Parent hashes are declared lineage,
not proof that parent artifacts exist; the integrator must resolve them.

Each step atomically reserves `work_dir/xc_trial/`, then writes:

- `request.json`: the exact evaluated request;
- `worker.log`: numerical child stdout/stderr;
- `evaluation.json`: numerical outcomes, if the worker could finish;
- `trial.json`: final success/failure, lineage, hashes, environment and nested
  evaluation. Timeout and worker failures are persisted too.

A second concurrent caller cannot acquire the same directory. Reading a finished
identical trial is allowed and marked `reused`; it is not another timing sample.
An incomplete directory is refused, rather than silently rerun. Inspect it and
use a new work directory for a new attempt; the previous evidence remains.
There is no automatic lease expiry, global queue or new scheduling daemon.
A different work directory is a different attempt and may intentionally repeat a
calculation; there is no cross-worktree global deduplication in this draft.

The generic step cache hashes path arguments rather than their contents, so it
cannot validate this scientific request. `StepAdapter.cacheable` defaults to the
existing behavior; `xc_evaluate` opts out and uses its own stricter same-directory
reuse. This avoids returning a stale score after a request file changes.

## Resource and scientific boundaries

The request bounds distinct species and child wall time. The step checks requested
threads against allocated DELFIN cores and passes thread limits to the CPU worker.
PySCF/JAX are imported only in the numerical worker, whose process is terminated
on timeout. These are **per-trial** limits, not a global budget for a swarm.
The existing swarm/session and job limits must bound total concurrent work. No
GPU-memory scheduler or cluster-wide accounting is claimed here.

The hash detects evaluator changes between preparation and execution. This is a
reproducibility check, not an adversarial security boundary: editing both the
request and evaluator can define a new experiment. Candidate builders therefore
must not own the measurement code/data or final-test workspace. The integrator
reviews changes to that contract as changes to the instrument, then reruns both
control and candidate. No numerical improvement is comparable across changed
instruments unless explicitly designed as a separate experiment.

The initial template intentionally has only two exchange parameters and no exact
exchange. It establishes the derivative/evaluation path. The foundation must later
support other compact forms via a reviewed contract, not assume all future
methods have the PBE form. Future descriptors should declare required ingredients,
spin support, derivative orders, mathematical constraints, expression size,
parameter count and expensive operations. These are not implemented as a generic
symbolic plugin interface yet.

## Prepare and execute through the native platform

Install the optional numerical requirements from the repository root as described
in `xc_functional_discovery.md`, then:

```sh
python -m delfin.xcfit.prepare \
  --dataset examples/xcfit/smoke.json --candidate examples/xcfit/pbe_x.json \
  --study foundation --proposal pbe-control \
  --hypothesis 'Reproduce PBE before extending the functional family' \
  --max-species 2 --wall-seconds 90 --output /tmp/xc-request.json
```

```python
from pathlib import Path
from delfin.tools.platform import run_application

result = run_application(
    "xc_development_trial",
    request="/tmp/xc-request.json",
    cores=1,
    work_dir=Path("/tmp/xc-native-trial"),
)
print(result.ok, result.outputs)
```

Paths above are disposable examples. Use a fresh output request path and trial
folder. Put non-default numerical settings in a JSON file and pass `--settings`;
those settings are then fixed in the request. The identity smoke dataset remains
an infrastructure test and establishes no chemical accuracy.

For swarm preparation:

```sh
delfin-agent swarm plan 'Method-development foundation' --spec examples/xcfit/swarm.yaml
```

The three packages are data, functional-form contracts and independent validation.
They have disjoint write scopes and use the actual builder/reviewer roles. They
produce additions against the shared contract; an integrator owns registration
and shared-schema changes. This blueprint is for **building the foundation**, not
launching many parameter searches. The existing wave composer can consume the
same package briefs when an orchestrator explicitly selects models and budgets.
No provider/model credentials or launch defaults are introduced by this draft.

## Acceptance and scope

Framework tests use the real catalog, manifest, native application dispatch,
StepResult, skill loader and swarm plan. Expensive child execution is replaced only
in lifecycle tests for deterministic timeout/race/reuse cases. The numerical CI
additionally executes the real native application with PySCF/JAX, alongside the
Libxc/finite-difference and SCF parity tests.

Still separate future work: real benchmark curation, stronger physical acceptance,
spin-polarized custom exchange, D4, meta-GGA/symbolic families, PySR/LLM proposal
loops, parameter optimizers, density caching and GPU/native compiled kernels.
The current scope ends at a usable and testable method-development foundation.
