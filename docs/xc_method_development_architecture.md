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
| [Skala timing protocol](https://microsoft.github.io/skala/benchmarks/index.html) | Measures XC evaluation, quadrature, J/K construction and whole SCF separately, distinguishes CPU/GPU and startup/first-evaluation overhead. | Track accuracy, runtime and complexity separately. Record nested XC/quadrature/J-K/SCF timers, fresh-SCF warmups and repeated samples separately from batch throughput. Timings remain exploratory until repeated on controlled hardware. |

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

The request bounds distinct species, child wall time, process workers, threads,
and total trial RSS. `workers * threads` must fit the DELFIN core allocation;
`memory_mb` must fit an injected `cores * maxcore` allocation when one is present.
PySCF's per-worker working-memory hint is separate from the RSS ceiling.
The existing `delfin.agent.process_budget.BudgetGuard` watches the whole worker
process group on Linux. Memory/process/CPU breaches and wall timeout terminate
the entire group, including spawned molecule workers. RSS sampling is every
0.1 seconds and is conservative about shared pages; it is not an instantaneous
kernel-enforced memory limit. Use scheduler/cgroup limits for that.

`xc_development_batch` admits a finite list through native `run_application`
calls under shared CPU/RAM limits. Concurrent trials receive disjoint CPU affinity
IDs. Each trial can independently distribute molecules over spawned processes;
BLAS/OpenMP thread counts and worker affinity bound nested CPU parallelism. The
batch serializes trials targeting the same GPU device index. There is one GPU
worker per trial. Devices are indices within the inherited CUDA allocation.
This bounds **one allocation/batch**, not unrelated concurrent batches or users.
Cluster allocation, global accounting, cancellation and job dispatch stay with
DELFIN's existing platform/runtime and the scheduler. No new daemon is added.
GPU VRAM is not an RSS budget: GPU allocations must be exclusive/sized by the
external scheduler. GPU4PySCF OOM remains a recorded failed trial.

Individual species results are published atomically under `xc_trial/species/`
as they complete. A timeout does not erase those records. Completion order does
not change aggregation order. Candidate scores require all relevant species;
failed or incomplete repetitions never become a successful score.

The hash detects evaluator changes between preparation and execution. This is a
reproducibility check, not an adversarial security boundary: editing both the
request and evaluator can define a new experiment. Candidate builders therefore
must not own the measurement code/data or final-test workspace. The integrator
reviews changes to that contract as changes to the instrument, then reruns both
control and candidate. No numerical improvement is comparable across changed
instruments unless explicitly designed as a separate experiment.

The initial template intentionally has two exchange parameters and no exact
exchange. It establishes the derivative/evaluation path, not a new functional.
Reviewed Python modules under `delfin/xcfit/families/` export a `Family` descriptor:
required ingredients/units, restricted/unrestricted support, derivative order,
backend support, mathematical conditions, parameter names, cost metadata,
parameter validator and XC callback factory. A candidate JSON selects a family
and supplies `parameters`; it cannot import arbitrary modules or execute code.
The original `pbe_x` mu/kappa representation remains supported. All family source
files enter the implementation digest and are discovered in spawned workers.
Adding a family is an integrator-reviewed source change, followed by independent
parity, derivative and constraint tests; metadata alone proves no physics.

The PBE control supplies first and second density derivatives (JAX float64),
including the GGA Hessian expected by PySCF. Kernel compilation is cached per
parameter tuple within a process. Custom families declare which derivative orders
are available: Newton/stability require order two. Libxc's derivative availability
is checked when selecting Newton. Analytic density derivatives are not nuclear
forces or nuclear Hessians.

`Settings` specifies DIIS/EDIIS/ADIIS/Newton, initial guess, gradient and energy
tolerances, damping, level shift, optional density fitting/auxiliary basis, and
an optional ADIIS or Newton fallback. The policy makes at most two attempts;
the fallback reuses the failed attempt's density when available. It never loosens
tolerances. Iteration histories and both attempts remain in the report. Optional
internal stability analysis rejects unstable solutions rather than presenting
convergence as proof of the ground state. It does not search all spin states or
perform external stability analysis. The GPU path supports Libxc DIIS only in
this draft; unsupported custom-XC/GPU or solver combinations fail preflight.

`warmup_runs` and `repeats` create fresh SCF objects/grids from the same declared
initial guess. They reuse process/JIT caches, never the previous sample's density.
All warmups and samples must converge and agree in energy. Per-species summaries
report median/min/max; raw samples contain nested inclusive XC, quadrature,
J/K, effective-potential, SCF and optional stability measurements. Do not add
nested timers. GPU instrumentation synchronizes and adds overhead. Total trial
wall time includes preparation, all samples and process-pool overhead; batch
throughput is a different metric from isolated kernel latency. There are no
hardcoded speedup thresholds or claims based on one smoke molecule.

Cross-split checks use both IDs and a rotation/translation/permutation-invariant
labeled-distance fingerprint (rounded to 1e-6 Angstrom). Optional species `group`
labels prevent related conformers/reactions from crossing splits. Importers must
assign these chemical groups: the distance fingerprint is a conservative overlap
check, not a complete molecular graph or reaction-family classifier.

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
loops, parameter optimizers, persistent density caching, custom-XC GPU/native compiled kernels and verified GPU parity.
The current scope ends at a usable and testable method-development foundation.

## Parallel execution example

Prepare requests using `--settings examples/xcfit/parallel-settings.json` (adjust
threads/workers/memory to the allocation). Write a JSON list of absolute request
paths to `requests.json`. Then use the registered application:

```python
from pathlib import Path
from delfin.tools.platform import run_application
result = run_application(
    "xc_development_batch", requests=str(Path("requests.json").resolve()),
    cores=8, memory_mb=16384, max_parallel=2,
    work_dir=Path("batch-output"),
)
assert result.ok, result.outputs
```

This reserves at most eight cores and 16 GiB across this batch. The example
settings use two molecule workers with two threads each and 8 GiB per trial.
For a cluster CPU allocation, submit the same application through existing
`platform.submit_application`, with matching `cores`, `maxcore`, `backend` and
wall time. The generic submit API does not request GPUs: acquire a GPU allocation
through the site's existing scheduler configuration before using the GPU backend.
Do not launch a separate batch per agent and assume the limits are shared.

The solver choices follow [PySCF SCF](https://pyscf.org/user/scf.html);
the optional backend follows [GPU4PySCF](https://pyscf.org/user/gpu.html).
The November 2026 [agent-guided discovery preprint](https://arxiv.org/abs/2611.13329)
also separates proposal/fitting from self-consistent and external validation;
its scientific claims are not acceptance evidence for DELFIN.
