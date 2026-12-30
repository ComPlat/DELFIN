"""MCP server exposing the DELFIN tools platform.

Lets the agent system, an IDE, or any MCP client bind to DELFIN's building
blocks and applications over a standard protocol — discover capabilities and
applications, read the central key vocabulary, validate and run workflows, and
probe / plan tool installation — without any Python coupling.

The request handlers are plain module-level functions returning JSON strings, so
they are testable without the optional ``mcp`` dependency; ``run_server`` (which
imports ``mcp``) only wires them to the stdio transport, mirroring
``delfin/doc_server/server.py``.

Consent over MCP comes from the host, never from a tool argument
(``delfin.mcp_host_grant``). Two grants exist, both read from the
environment of this process:

* ``DELFIN_TOOLS_ALLOW_MUTATE`` -- ``register_module`` (writes Python source
  and imports it) and ``save_application`` (persists a workflow). Without
  it neither tool is listed, and a call to either is refused.
* ``DELFIN_TOOLS_ALLOW_COMPUTE`` -- ``run_application`` and
  ``submit_application``, which start quantum-chemistry jobs, and
  ``cancel_run``, which stops one. Without it they are refused with the
  reason. A granted value (``1``) admits a run only when
  ``calc_policy.judge_application_run`` admits it, and accepts only the
  inputs the application declares or calc_policy judges; runner keys
  (``work_dir``, ``backend``, ``slurm_time``, ...) are refused by name.
  ``host-gated`` is the value for a host whose own per-call gate already
  shows the whole call to a person and applies that policy (DELFIN's
  agent): the verdict is recorded without repeating the refusal, and
  runner keys pass with each one named, with its value, in the record.

Every call to these five tools, refused or allowed, is written to the
audit log with the client identity the MCP handshake reported. The record
is best-effort, as ``delfin.agent.audit_log.append`` is: a failed write
does not block the call and raises an ``audit_write_failed`` security
event instead. The
handlers below stay ungated for in-process callers, which make their own
decision.
"""

from __future__ import annotations

import argparse
import json
from typing import Any, Callable, Dict, Optional

from delfin import mcp_host_grant as host_grant
from delfin.tools import platform
from delfin.tools._application import get_application
from delfin.tools._keys import get_key, list_keys
from delfin.tools.manifest import manifest_json


def _dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, ensure_ascii=False, default=str)


# --- capabilities ---------------------------------------------------------


def h_get_manifest() -> str:
    return manifest_json()


def h_get_guide() -> str:
    from delfin.tools.manifest import build_guide
    return _dumps(build_guide())


def h_resolve_spec(spec: Dict[str, Any]) -> str:
    try:
        return _dumps(platform.resolve_spec(spec))
    except Exception as exc:  # noqa: BLE001
        return _dumps({"error": str(exc)})


def h_scientific_lint(spec: Dict[str, Any]) -> str:
    try:
        return _dumps(platform.scientific_lint(spec))
    except Exception as exc:  # noqa: BLE001
        return _dumps({"error": str(exc)})


def h_list_capabilities() -> str:
    return _dumps(platform.list_capabilities())


def h_describe_capability(name: str) -> str:
    from delfin.tools.manifest import contract_to_dict
    c = platform.describe_capability(name)
    if c is None:
        return _dumps({"error": f"unknown capability {name!r}"})
    return _dumps(contract_to_dict(c))


def h_catalog(by: str = "category") -> str:
    grouped = platform.catalog(by=by)
    return _dumps({k: [c.name for c in v] for k, v in grouped.items()})


def h_bio_backends(task: Optional[str] = None) -> str:
    from delfin.tools.bio.workflows import backend_catalog
    try:
        return _dumps(backend_catalog(task=task))
    except ValueError as exc:
        return _dumps({"error": str(exc)})


def h_bio_plan(plan: Optional[dict] = None, template: Optional[str] = None) -> str:
    from delfin.tools.bio.workflows import validate_plan, workflow_template
    try:
        if (plan is None) == (template is None):
            raise ValueError("exactly one of plan or template is required")
        selected = plan if template is None else workflow_template(template)
        return _dumps({"plan": selected, "validation": validate_plan(selected)})
    except (ValueError, TypeError) as exc:
        return _dumps({"error": str(exc)})


def h_compatible_successors(name: str) -> str:
    if platform.describe_capability(name) is None:
        return _dumps({"error": f"unknown capability {name!r}"})
    return _dumps(platform.compatible_successors(name))


def h_new_capability_template(name: str, category: str = "meta") -> str:
    return platform.new_capability_template(name, category=category)


def h_register_module(name: str, code: str) -> str:
    return _dumps(platform.register_module(name, code))


# --- keys -----------------------------------------------------------------


def h_list_keys() -> str:
    from delfin.tools.manifest import _keyspec_to_dict
    return _dumps([_keyspec_to_dict(ks) for _, ks in sorted(list_keys().items())])


def h_describe_key(name: str) -> str:
    from delfin.tools.manifest import _keyspec_to_dict
    ks = get_key(name)
    if ks is None:
        return _dumps({"error": f"unknown key {name!r}"})
    return _dumps(_keyspec_to_dict(ks))


# --- applications ---------------------------------------------------------


def h_list_applications() -> str:
    return _dumps(platform.list_applications())


def h_describe_application(name: str) -> str:
    app = get_application(name)
    if app is None:
        return _dumps({"error": f"unknown application {name!r}"})
    return _dumps(app.to_dict())


def h_validate_application(
    name: str, inputs: Optional[Dict[str, Any]] = None, geometry: bool = False,
) -> str:
    inputs = inputs or {}
    rep = platform.validate_application(name, geometry=geometry, **inputs)
    if rep is None:
        return _dumps({"error": f"unknown application {name!r}"})
    return _dumps({
        "ok": rep.ok,
        "diagnostics": [
            {
                "step": d.step_name,
                "label": d.label,
                "level": d.level.value,
                "location": d.location,
                "missing_params": list(d.missing_params),
                "missing_inputs": list(d.missing_inputs),
                "messages": list(d.messages),
            }
            for d in rep.diagnostics
        ],
    })


#: The agent session id travels WITH EACH tools/call request (operator
#: route, JC2 target 2): the dispatching session puts its id into the
#: request's `_meta` under the "delfin/agent_session_id" key (MCP's
#: reserved per-request metadata field; mcp_client.call_tool writes it,
#: only for DELFIN's own builtin server).  It is read ONLY here — the
#: one handler that must know whose session a run belongs to — never
#: from the spawn environment and never from a model-supplied argument
#: (a model-passed agent_session_id input is removed below; identity is
#: never model-supplied).  Absent meta means "no agent session": the
#: run still completes and the chain records with no session id.
SESSION_ID_META_KEY = "delfin/agent_session_id"

#: The MCP SDK's per-request Context class, bound by run_server() before
#: the tools are registered (see there).  None until then.
_McpContext: Any = None


def h_run_application(
    name: str, inputs: Optional[Dict[str, Any]] = None, cores: int = 1,
    agent_session_id: Optional[str] = None,
) -> str:
    inputs = dict(inputs or {})
    # Identity is never model-supplied: a value the model put into the
    # tool arguments is removed — the _meta value wins.
    inputs.pop("agent_session_id", None)
    res = platform.run_application(
        name, cores=cores, agent_session_id=agent_session_id, **inputs)
    return _dumps({
        "name": res.name,
        "ok": res.ok,
        "outputs": res.outputs,
        "error": res.error,
    })


def h_validate_spec(
    spec: Dict[str, Any], inputs: Optional[Dict[str, Any]] = None, geometry: bool = False,
) -> str:
    try:
        rep = platform.validate_spec(spec, inputs=inputs, geometry=geometry)
    except Exception as exc:  # noqa: BLE001
        return _dumps({"error": str(exc)})
    return _dumps({
        "ok": rep.ok,
        "diagnostics": [
            {
                "step": d.step_name, "label": d.label, "level": d.level.value,
                "location": d.location, "missing_params": list(d.missing_params),
                "missing_inputs": list(d.missing_inputs), "messages": list(d.messages),
            }
            for d in rep.diagnostics
        ],
    })


def h_save_application(app: Dict[str, Any]) -> str:
    try:
        path = platform.save_application(app)
    except Exception as exc:  # noqa: BLE001
        return _dumps({"error": str(exc)})
    return _dumps({"saved": path})


def h_run_diagnostics(run_id: str) -> str:
    return _dumps(platform.run_diagnostics(run_id))


# --- runs (async execution) -----------------------------------------------


def h_submit_application(
    name: str, inputs: Optional[Dict[str, Any]] = None, cores: int = 1,
) -> str:
    inputs = inputs or {}
    run_id = platform.submit_application(name, cores=cores, **inputs)
    return _dumps({"run_id": run_id})


def h_run_status(run_id: str) -> str:
    from dataclasses import asdict
    rec = platform.run_record(run_id)
    if rec is None:
        return _dumps({"error": f"unknown run {run_id!r}"})
    return _dumps(asdict(rec))


def h_list_runs() -> str:
    out = [
        {"id": r.id, "name": r.name, "status": r.status,
         "created_at": r.created_at, "outputs": r.outputs}
        for r in platform.list_runs()
    ]
    return _dumps(out)


def h_cancel_run(run_id: str) -> str:
    return _dumps({"cancelled": platform.cancel_run(run_id)})


def h_run_metrics() -> str:
    return _dumps(platform.run_metrics())


# --- environment ----------------------------------------------------------


def h_probe() -> str:
    out = []
    for cr in platform.probe():
        out.append({
            "capability": cr.step_name,
            "ready": cr.ready,
            "missing": [
                {
                    "name": r.name, "kind": r.kind, "policy": r.policy,
                    "source": r.source, "hint": r.install_hint,
                }
                for r in cr.missing
            ],
        })
    return _dumps(out)


def h_install_plan() -> str:
    return _dumps(platform.install_plan())


# --- host grants ----------------------------------------------------------

SERVER_NAME = "delfin-tools"
MUTATION_ENV = "DELFIN_TOOLS_ALLOW_MUTATE"
COMPUTE_ENV = "DELFIN_TOOLS_ALLOW_COMPUTE"
#: Grant value for a host whose own per-call gate applies calc_policy.
HOST_GATED = "host-gated"
#: Tools that change state; hidden from the listing without the grant.
MUTATING_TOOLS = frozenset({"register_module", "save_application"})


def gate_mutation(tool: str, target: Dict[str, Any], ctx: Any,
                  act: Callable[[], str]) -> str:
    """Run *act* for a state-changing tool only under the host's grant."""
    if not host_grant.host_grants(MUTATION_ENV):
        reason = (f"'{tool}' changes state and the host did not grant "
                  "mutation to this server")
        host_grant.audit(SERVER_NAME, tool, "denied", ctx=ctx,
                         reason=reason, target=target)
        return host_grant.refusal(
            tool, "mutation_blocked",
            reason + ". Ask the person who runs this server; there is no "
            "argument that turns it on.")
    host_grant.audit(SERVER_NAME, tool, "auto", ctx=ctx,
                     reason=f"host grant {MUTATION_ENV}", target=target)
    return act()


#: Input keys calc_policy.judge_application_run reads from a call.
JUDGED_INPUTS = frozenset({"smiles", "charge", "mult"})


def _runner_keywords() -> frozenset:
    """Keyword parameters of the platform runners (placement, resources)."""
    import inspect
    names: set = set()
    for fn in (platform.run_application, platform.submit_application):
        names.update(n for n, p in inspect.signature(fn).parameters.items()
                     if p.kind is p.KEYWORD_ONLY)
    return frozenset(names)


#: Runner arguments an ``inputs`` key would otherwise reach (``work_dir``,
#: ``geometry``, ``backend``, ``slurm_time``, ``maxcore``, ``validate``,
#: ...). Read once at import, from the runners' own signatures.
RUNNER_KEYWORDS = _runner_keywords()


def unjudged_inputs(name: str, inputs: Optional[Dict[str, Any]]) -> list:
    """Keys of *inputs* outside the allow-list for application *name*.

    Allowed: the inputs the application declares and the keys calc_policy
    judges, never a runner keyword. ``inputs`` is splatted into the
    runner's keyword arguments, so any other key would choose the run's
    directory, backend, wall time or memory without calc_policy seeing it.
    """
    app = get_application(str(name))
    declared = {p.name for p in app.inputs} if app is not None else set()
    allowed = (declared | JUDGED_INPUTS) - RUNNER_KEYWORDS
    return sorted(str(k) for k in (inputs or {}) if k not in allowed)


def _compute_refusal(tool: str, ctx: Any, target: Dict[str, Any]) -> str:
    """The audited refusal for *tool* when compute is not granted, else ""."""
    grant = host_grant.grant_value(COMPUTE_ENV)
    if grant == HOST_GATED or grant in host_grant.GRANTED_VALUES:
        return ""
    reason = (f"'{tool}' acts on calculations and the host did not grant "
              "compute to this server")
    host_grant.audit(SERVER_NAME, tool, "denied", ctx=ctx, reason=reason,
                     target=target)
    return host_grant.refusal(
        tool, "compute_blocked",
        reason + ". Ask the person who runs this server; there is no "
        "argument that turns it on.")


def gate_compute(tool: str, name: str, inputs: Optional[Dict[str, Any]],
                 cores: int, ctx: Any, act: Callable[[], str]) -> str:
    """Run *act* for a job-starting tool under the host grant and calc_policy.

    The verdict is the one the agent's own gate applies to the same call
    (``calc_policy.judge_application_run``): resources against the host's
    unasked core limit, known steps, and the molecule's charge and spin
    where the inputs give them. An application it cannot read has no
    verdict, and no verdict is not an admission. Under grant ``1`` inputs
    outside the allow-list of :func:`unjudged_inputs` are refused, so
    nothing the verdict did not read reaches the runner. Under
    ``host-gated`` the host's gate showed them to the person who approved
    the call; they pass, and the audit record lists each with its value.
    """
    target = {"application": str(name), "cores": cores}
    refused = _compute_refusal(tool, ctx, target)
    if refused:
        return refused
    grant = host_grant.grant_value(COMPUTE_ENV)
    extra = unjudged_inputs(name, inputs)
    if extra and grant != HOST_GATED:
        reason = (f"{name}: input(s) {', '.join(extra)} are neither declared "
                  "by the application nor judged by calc_policy")
        host_grant.audit(SERVER_NAME, tool, "denied", ctx=ctx,
                         reason=reason, target=target)
        return host_grant.refusal(tool, "input_not_allowed", reason)
    if extra:
        # The host's gate showed the whole call, these keys included, to
        # the person who approved it; the record names each one.
        target["unjudged_inputs"] = {k: (inputs or {})[k] for k in extra}
    from delfin.agent import calc_policy
    verdict = calc_policy.judge_application_run(name, cores, inputs=inputs)
    if verdict is None:
        judged = (f"{name}: calc_policy could not read the application, "
                  "so the run was not judged")
    else:
        judged = verdict.summary if verdict.admit else verdict.reason
    if grant != HOST_GATED and (verdict is None or not verdict.admit):
        host_grant.audit(SERVER_NAME, tool, "denied", ctx=ctx,
                         reason=judged, target=target)
        return host_grant.refusal(tool, "calc_policy_refused", judged)
    host_grant.audit(SERVER_NAME, tool, "auto", ctx=ctx,
                     reason=f"host grant {COMPUTE_ENV}={grant}; {judged}",
                     target=target)
    return act()


def gate_cancel(run_id: str, ctx: Any) -> str:
    """Cancel a run only under the compute grant; audited either way.

    A cancel stops a local run or cancels its SLURM job, so it needs the
    same grant as starting one.
    """
    target = {"run_id": str(run_id)}
    refused = _compute_refusal("cancel_run", ctx, target)
    if refused:
        return refused
    host_grant.audit(SERVER_NAME, "cancel_run", "auto", ctx=ctx,
                     reason=f"host grant {COMPUTE_ENV}="
                            f"{host_grant.grant_value(COMPUTE_ENV)}",
                     target=target)
    return h_cancel_run(run_id)


# --- server wiring --------------------------------------------------------


def run_server(argv: Optional[list[str]] = None) -> None:
    """Start the MCP server on stdio."""
    argparse.ArgumentParser(prog="delfin-tools-server").parse_args(argv)

    from ..mcp_compat import load_context_class, load_server_class, request_meta

    # The SDK injects a tool's request context into the parameter annotated
    # with its Context class.  This module never imports mcp at the top and
    # its annotations are strings (``from __future__ import annotations``),
    # which the SDK resolves in this module's globals -- so the name is
    # bound here, before any tool is registered.  mcp 2.x removed
    # ``server.get_context()``; this injection is the route both lines share.
    global _McpContext
    _McpContext = load_context_class()

    hidden = (frozenset() if host_grant.host_grants(MUTATION_ENV)
              else MUTATING_TOOLS)
    mcp = host_grant.listing_without(load_server_class(), hidden)(
        SERVER_NAME,
        instructions=(
            "DELFIN tools platform. Discover computational-chemistry building "
            "blocks (capabilities) and applications (named workflows with typed "
            "inputs/outputs), read the central key vocabulary (functional, basis, "
            "solvent, … with allowed values), validate and run workflows, and "
            "probe / plan tool installation. License-restricted tools (ORCA, "
            "Turbomole) are never auto-installed — guidance is returned instead."
        ),
    )

    @mcp.tool()
    def get_manifest() -> str:
        """Full machine-readable manifest: guide, capabilities, applications, keys, schemas."""
        return h_get_manifest()

    @mcp.tool()
    def get_guide() -> str:
        """Read this first: the short recipe for building, validating, running and
        extending a pipeline, with the tool to use at each step."""
        return h_get_guide()

    @mcp.tool()
    def resolve_spec(spec: dict) -> str:
        """Fill a minimal spec to the full one that will run: injects each step's
        default params and flags which inputs get auto-wired from upstream."""
        return h_resolve_spec(spec)

    @mcp.tool()
    def scientific_lint(spec: dict) -> str:
        """Physics-plausibility review of a spec beyond structural validation:
        composite-method/basis/dispersion redundancy, relativity without a
        relativistic basis, solvent model with no solvent, impossible
        multiplicity. Returns {step, level, rule, message} findings."""
        return h_scientific_lint(spec)

    @mcp.tool()
    def list_capabilities() -> str:
        """List all registered building blocks (tool names)."""
        return h_list_capabilities()

    @mcp.tool()
    def describe_capability(name: str) -> str:
        """Full contract (params, ports, requirements) for one capability."""
        return h_describe_capability(name)

    @mcp.tool()
    def catalog(by: str = "category") -> str:
        """Capabilities grouped by 'category', 'produces', or 'consumes'."""
        return h_catalog(by)

    @mcp.tool()
    def bio_backends(task: Optional[str] = None) -> str:
        """Read biomolecular tool contracts, including AlphaFold and docking.
        Planned backends are not executable integrations. Does no probing."""
        return h_bio_backends(task)

    @mcp.tool()
    def bio_plan(plan: Optional[dict] = None, template: Optional[str] = None) -> str:
        """Read a docking/medchem/md/predictor template or validate a typed
        biomolecular plan. Returns missing integrations; never runs a job."""
        return h_bio_plan(plan, template)

    @mcp.tool()
    def compatible_successors(name: str) -> str:
        """Which building blocks can run AFTER this one — the blocks whose
        inputs its outputs satisfy. Use it to order steps in a pipeline."""
        return h_compatible_successors(name)

    @mcp.tool()
    def new_capability_template(name: str, category: str = "meta") -> str:
        """A Python skeleton for a NEW building block (StepAdapter), for when no
        existing tool fits. Save it to ~/.delfin/adapters/<name>.py to register it."""
        return h_new_capability_template(name, category)

    @mcp.tool()
    def register_module(name: str, code: str, ctx: _McpContext = None) -> str:
        """Build a NEW building block from source and integrate it: writes the
        adapter, loads it, verifies it registered a working capability, and
        returns its contract (or the build error). Use when no existing tool fits
        — the new block is then usable in pipelines like any built-in."""
        return gate_mutation("register_module", {"module": str(name)}, ctx,
                             lambda: h_register_module(name, code))

    @mcp.tool()
    def list_keys() -> str:
        """List the central key vocabulary (functional, basis, solvent, …) with allowed values."""
        return h_list_keys()

    @mcp.tool()
    def describe_key(name: str) -> str:
        """Type, default and allowed values for one well-known key (e.g. 'functional')."""
        return h_describe_key(name)

    @mcp.tool()
    def list_applications() -> str:
        """List all registered applications (named workflows)."""
        return h_list_applications()

    @mcp.tool()
    def describe_application(name: str) -> str:
        """An application's full definition: inputs, outputs, and pipeline spec."""
        return h_describe_application(name)

    @mcp.tool()
    def validate_application(name: str, inputs: dict | None = None,
                             geometry: bool = False) -> str:
        """Statically validate an application's inputs + pipeline (no execution)."""
        return h_validate_application(name, inputs, geometry)

    @mcp.tool()
    def run_application(name: str, inputs: dict | None = None, cores: int = 1,
                        ctx: _McpContext = None) -> str:
        """Run a named application with named inputs; returns named outputs.

        Note: this can be long-running (it executes real QM jobs).
        """
        # JC2 target 2: the dispatching session's id arrives in the
        # request's `_meta` (see SESSION_ID_META_KEY).  The SDK injects the
        # request context into `ctx` (annotated with its own Context class,
        # see _McpContext; both SDK lines leave that parameter out of the
        # tool's schema, so the model cannot supply identity through it).
        # No context or no meta (plain CLI, tests, another client) means
        # "no agent session": the chain is recorded with no id and the run
        # still completes.
        value = request_meta(ctx).get(SESSION_ID_META_KEY)
        meta_id = str(value) if value else None
        return gate_compute(
            "run_application", name, inputs, cores, ctx,
            lambda: h_run_application(name, inputs, cores,
                                      agent_session_id=meta_id))

    @mcp.tool()
    def validate_spec(spec: dict, inputs: dict | None = None, geometry: bool = False) -> str:
        """Validate a DRAFT pipeline spec / application dict without registering it.

        Build-loop feedback for assembling a workflow: returns per-step
        diagnostics (missing params/inputs, unknown steps). Use the schemas from
        get_manifest to author the spec.
        """
        return h_validate_spec(spec, inputs, geometry)

    @mcp.tool()
    def save_application(app: dict, ctx: _McpContext = None) -> str:
        """Register + persist an application dict (to ~/.delfin/applications).

        Makes a workflow you built permanent so it appears in the Pipelines tab,
        delfin-app, and here.
        """
        return gate_mutation("save_application",
                             {"application": str(app.get("name", ""))}, ctx,
                             lambda: h_save_application(app))

    @mcp.tool()
    def run_diagnostics(run_id: str) -> str:
        """A run's status, error, recent events and log files (in its ~/calc work
        dir) — to study what a pipeline did wrong and iterate."""
        return h_run_diagnostics(run_id)

    @mcp.tool()
    def submit_application(name: str, inputs: dict | None = None, cores: int = 1,
                           ctx: _McpContext = None) -> str:
        """Submit an application run in the background; returns a run_id immediately."""
        return gate_compute("submit_application", name, inputs, cores, ctx,
                            lambda: h_submit_application(name, inputs, cores))

    @mcp.tool()
    def run_status(run_id: str) -> str:
        """Status, outputs, events and metrics of a submitted run."""
        return h_run_status(run_id)

    @mcp.tool()
    def list_runs() -> str:
        """List submitted runs (newest first) with status and outputs."""
        return h_list_runs()

    @mcp.tool()
    def cancel_run(run_id: str, ctx: _McpContext = None) -> str:
        """Request cooperative cancellation of a running run."""
        return gate_cancel(run_id, ctx)

    @mcp.tool()
    def run_metrics() -> str:
        """Aggregate run history: counts by status, success rate and timing per application."""
        return h_run_metrics()

    @mcp.tool()
    def probe() -> str:
        """Readiness of every capability against its required tools, with install hints."""
        return h_probe()

    @mcp.tool()
    def install_plan() -> str:
        """Which missing tools are auto-installable vs. manual (license-restricted)."""
        return h_install_plan()

    mcp.run(transport="stdio")


def main(argv: Optional[list[str]] = None) -> int:
    from delfin.hpc_guard import exit_on_login_node
    exit_on_login_node("the DELFIN tools server", "it starts with an agent session inside a SLURM job")
    run_server(argv)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
