"""A workflow document for the simulator, judged before anything runs.

Input: a validated :class:`~delfin.lab.manifest.Manifest` and a workflow
document of the shape :mod:`delfin.lab.workflow` executes. Output: a
:class:`Proposal` -- every structural problem found, the kernel's own verdict
on every write the plan contains, and the steps that ask a person.

WHY THIS EXISTS. ``Kernel.plan_check`` is a dry run of *writes*: it reads
``step["device"]`` and ``step["channel"]`` and answers a ``set``-shaped
verdict for each entry. Give it a real workflow's own steps and every
operation that is not a ``set`` comes back wrong. Measured on the demo
manifest, on a seven-step plan of which four are writes:

    hood  set       ok=True
    stir  set       ok=True
    hp    set       ok=True
    heat  set       ok=True
    hot   wait      ok=False not_writable  hotplate_probe has no writable
                                            channel 'temperature'
    move  transfer  ok=False unknown_device no device None in the manifest
    uv    measure   ok=False not_writable  uvvis has no writable channel None

Three of three, all fabricated: the coordinator drives ``uvvis.run`` for a
measurement, reads a probe for a wait and moves a sample for a transfer, and
none of those is a write of the shape this check models. And an EMPTY step
list reports ``ok: true``. A planner told "the kernel refused this" for a
plan the kernel would run perfectly is being taught to distrust the one
component that must be trusted -- and told a plan with no steps is fine.

So the structural half is judged here, against the manifest the kernel pins,
and the write half is still judged by the kernel itself -- ``Proposal``
carries ``Kernel.plan_check``'s own answer for every kernel write the plan
causes (the ``set`` steps, a ``measure`` trigger and a ``transfer``'s carrier
write, each shaped into the set-shape ``plan_check`` judges) and copying that
answer is never done. Two judges, each on what it can see.

Nothing in this module writes a device, takes a lock or touches the kernel's
state: :func:`validate` is pure and :func:`run` hands a document it has
already judged to :class:`~delfin.lab.workflow.Coordinator`, which is the one
runner. There is no second scheduler here.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Optional

OPS = ("set", "wait", "transfer", "measure", "hold")
CMP_OPS = (">=", "<=", ">", "<", "==", "!=")

#: Keys a step may carry, per operation. A closed set for the same reason the
#: manifest's keys are closed: a key nobody reads is a plan that says
#: something the run will not do, and silently dropping it is how a
#: ``value`` meant for one channel ends up applied to another.
STEP_KEYS = {
    "set": {"id", "op", "device", "channel", "value", "unit", "after",
            "module", "note"},
    "wait": {"id", "op", "device", "channel", "cmp", "value", "unit",
             "timeout_s", "poll_s", "after", "module", "note"},
    "transfer": {"id", "op", "sample", "from", "to", "position", "after",
                 "module", "note"},
    "measure": {"id", "op", "device", "sample", "reader", "after", "module",
                "note"},
    "hold": {"id", "op", "seconds", "poll_s", "after", "module", "note"},
}


@dataclass
class Proposal:
    """A judged workflow document. Nothing here has been executed."""

    ok: bool
    workflow: dict
    problems: list[str] = field(default_factory=list)
    #: Kernel.plan_check's own answer for every kernel write the plan
    #: causes (set, measure trigger, transfer carrier write), in plan order.
    write_check: dict = field(default_factory=dict)
    #: ``{(step id or index): reason}`` for steps the kernel says need a person.
    needs_approval: dict = field(default_factory=dict)
    #: Devices the plan names, and the ones it must never reach.
    devices: list[str] = field(default_factory=list)
    forbidden_touched: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"ok": self.ok, "problems": list(self.problems),
                "needs_approval": dict(self.needs_approval),
                "devices": list(self.devices),
                "forbidden_touched": list(self.forbidden_touched),
                "write_check": self.write_check,
                "touched_hardware": False}


def _step_ids(steps: list) -> tuple[dict, list[str]]:
    """Each step's id (falling back to its index) and the problems found."""
    seen: dict = {}
    problems: list[str] = []
    for i, st in enumerate(steps):
        if not isinstance(st, dict):
            problems.append(f"step {i}: is {type(st).__name__}, not an object")
            continue
        sid = str(st.get("id") or "")
        if not sid:
            problems.append(f"step {i}: no id; a step is named so a resume "
                            "can say which one it stopped at")
            sid = f"step-{i}"
        if sid in seen:
            problems.append(f"step {i}: id {sid!r} is used twice; a resume "
                            "addresses a step by its id")
        seen[sid] = st
    return seen, problems


def _check_set(st, manifest, where: str, problems: list) -> Optional[dict]:
    """The ``set`` step as the kernel's dry run wants it, or None."""
    dev = manifest.devices.get(str(st.get("device") or ""))
    if dev is None:
        problems.append(f"{where}: device {st.get('device')!r} is not in the "
                        f"manifest (known: {', '.join(sorted(manifest.devices))})")
        return None
    ch = dev.writes.get(str(st.get("channel") or ""))
    if ch is None:
        writable = ", ".join(sorted(dev.writes)) or "nothing"
        problems.append(f"{where}: {dev.id} has no writable channel "
                        f"{st.get('channel')!r} (writable: {writable})")
        return None
    if "value" not in st:
        problems.append(f"{where}: no value for {dev.id}.{ch.name}")
        return None
    return {"device": dev.id, "channel": ch.name, "value": st.get("value"),
            "unit": st.get("unit")}


def _check_wait(st, manifest, where: str, problems: list) -> None:
    dev = manifest.devices.get(str(st.get("device") or ""))
    if dev is None:
        problems.append(f"{where}: device {st.get('device')!r} is not in the "
                        "manifest")
        return
    name = str(st.get("channel") or "")
    if dev.channel(name) is None:
        readable = ", ".join(sorted(set(dev.reads) | set(dev.writes))) or "nothing"
        problems.append(f"{where}: {dev.id} has no channel {name!r} "
                        f"(has: {readable})")
    if str(st.get("cmp") or "") not in CMP_OPS:
        problems.append(f"{where}: cmp {st.get('cmp')!r} is not one of "
                        f"{', '.join(CMP_OPS)}")
    if "value" not in st:
        problems.append(f"{where}: no value to compare against")
    try:
        timeout = float(st.get("timeout_s", 600))
    except (TypeError, ValueError):
        problems.append(f"{where}: timeout_s {st.get('timeout_s')!r} is not a "
                        "number of seconds")
    else:
        if not 0 < timeout < float("inf"):      # NaN fails it too
            problems.append(f"{where}: timeout_s must be positive and finite")


def _expected_source(workflow, st) -> str:
    """Where the sample IS when this transfer runs, from the document itself.

    The sample's declared ``module`` is where it STARTS. A campaign hands a
    sample through several modules, so for every transfer after the first the
    `from` is the previous transfer's `to`, not the declaration. Comparing
    against the declaration only would refuse every second-stage hand-over of
    a document the coordinator runs perfectly -- measured on the four-module
    campaign, whose 12 hand-overs chain storage -> synthesis -> purification
    -> analysis.

    Unknown (no declaration, or this step is not in the document) returns ""
    and the caller then checks the shape alone.
    """
    sid = str(st.get("sample") or "")
    declared = str(((workflow.get("samples") or {}).get(sid) or {}).get("module")
                   or "")
    previous = ""
    for other in workflow.get("steps") or []:
        if other is st:
            return previous or declared
        if (isinstance(other, dict) and other.get("op") == "transfer"
                and str(other.get("sample") or "") == sid):
            previous = str(other.get("to") or "") or previous
    return declared


def _check_transfer(st, manifest, workflow, where: str,
                    problems: list) -> Optional[dict]:
    """The ``transfer`` step's structural check, plus the kernel write the
    coordinator will make: the destination carrier's ``container`` slot.

    Returns the shaped write, or None when the hand-over writes nothing the
    kernel can judge. The carrier is chosen by :func:`delfin.lab.workflow
    .carrier_device` -- the SAME rule the runner uses -- so the judge shapes
    the very write the runner will make; a module whose positions have no
    carrier is a registry-only hand-over and contributes no write. Handing
    the raw step to ``plan_check`` instead gave the fabricated
    ``unknown_device: no device None in the manifest`` (plan.py, module
    docstring): a transfer declares no device, and the write is real anyway.
    """
    from .workflow import carrier_device
    sid = str(st.get("sample") or "")
    samples = workflow.get("samples") or {}
    if sid not in samples:
        problems.append(f"{where}: sample {sid!r} is not declared in the "
                        f"document's samples ({', '.join(sorted(samples)) or 'none'})")
    frm, to = str(st.get("from") or ""), str(st.get("to") or "")
    for side, mod in (("from", frm), ("to", to)):
        if mod not in manifest.modules:
            problems.append(f"{where}: {side} {mod!r} is not a module of the "
                            f"manifest (modules: {', '.join(sorted(manifest.modules))})")
    if sid in samples and frm:
        expected = _expected_source(workflow, st)
        if expected and expected != frm:
            problems.append(f"{where}: sample {sid} is in {expected!r} at this "
                            f"step, not {frm!r}")
    if to in manifest.modules:
        positions = manifest.modules[to].positions
        if str(st.get("position") or "") not in positions:
            problems.append(f"{where}: position {st.get('position')!r} is not "
                            f"declared in module {to} "
                            f"(positions: {', '.join(positions) or 'none'})")
            return None
    carrier = carrier_device(manifest, to, str(st.get("position") or ""))
    if carrier is None:
        return None                      # registry-only hand-over: no write
    # The runner writes the sample's container name to the carrier slot. An
    # UNDECLARED container is the plan's own gap (the sample says nothing
    # about what moves), so it is a structural problem here; a DECLARED
    # value the kernel would refuse (an empty name, safety.py _normalise)
    # still goes to the kernel, which says it in its own words.
    declared = (samples.get(sid) or {}).get("container")
    if declared is None or not str(declared).strip():
        problems.append(f"{where}: the hand-over writes the container of "
                        f"sample {sid!r} to {carrier.id}.container, but the "
                        f"document declares no container for it")
        return None
    return {"device": carrier.id, "channel": "container",
            "value": str(declared)}


def _check_hold(st, where: str, problems: list) -> None:
    """A dwell: the only thing it can get wrong is a duration nobody can run."""
    try:
        seconds = float(st.get("seconds", 0))
    except (TypeError, ValueError):
        problems.append(f"{where}: seconds {st.get('seconds')!r} is not a "
                        "number of seconds")
        return
    if not seconds >= 0:
        problems.append(f"{where}: seconds must be >= 0, not {seconds!r}")
    for key in ("poll_s",):
        if key in st:
            try:
                if float(st[key]) <= 0:
                    problems.append(f"{where}: {key} must be positive")
            except (TypeError, ValueError):
                problems.append(f"{where}: {key} {st.get(key)!r} is not a "
                                "number of seconds")


def _check_measure(st, manifest, where: str, problems: list) -> Optional[dict]:
    """The ``measure`` step's structural check, plus the kernel write the
    coordinator will make on the instrument: ``run = measure``.

    Returns the shaped write (or None when it cannot be shaped). The write
    half goes to the kernel's dry run like a ``set`` does: measured on the
    demo manifest, handing the raw steps to ``plan_check`` instead gave the
    fabricated ``not_writable: uvvis has no writable channel None`` -- the
    coordinator drives ``uvvis.run``, which is not a channel named in the
    step.
    """
    sid = str(st.get("sample") or "")
    if not sid:
        problems.append(f"{where}: no sample named")
    dev = manifest.devices.get(str(st.get("device") or ""))
    if dev is None:
        problems.append(f"{where}: device {st.get('device')!r} is not in the "
                        "manifest")
        return None
    if "run" not in dev.writes:
        problems.append(f"{where}: {dev.id} has no 'run' channel, so the "
                        "coordinator cannot trigger a measurement on it "
                        f"(writable: {', '.join(sorted(dev.writes)) or 'nothing'})")
        return None
    reader = str(st.get("reader") or st.get("device") or "")
    rdev = manifest.devices.get(reader)
    if not reader:
        problems.append(f"{where}: no reader: a measurement checks the "
                        "container's barcode at the module first")
    elif rdev is None:
        problems.append(f"{where}: reader {reader!r} is not in the manifest")
    elif rdev.module != dev.module:
        problems.append(f"{where}: reader {reader} is in {rdev.module}, the "
                        f"analyser {dev.id} in {dev.module}; a barcode is read "
                        "at the module that holds the sample")
    return {"device": dev.id, "channel": "run", "value": "measure"}


def validate(manifest, workflow, kernel=None) -> Proposal:
    """Judge *workflow* against *manifest*. Pure: nothing is written.

    ``kernel`` is optional and only supplies the write half: when given, its
    ``plan_check`` decides every kernel write the plan causes -- the ``set``
    steps, the ``measure`` trigger (``run = measure``) and a ``transfer``'s
    carrier write (``container`` at the destination) -- ranges, units,
    ``max_step``, interlocks, e-stop; ``min_interval_s`` depends on when the
    write runs and is judged by ``Kernel.set``) and this function copies that
    answer verbatim. Without
    one the proposal says so in ``write_check`` rather than guessing.
    """
    workflow = workflow if isinstance(workflow, dict) else {}
    problems: list[str] = []
    steps = workflow.get("steps")
    if not isinstance(steps, list) or not steps:
        problems.append("the document has no steps; a run with nothing to do "
                        "is not a run")
        steps = []
    if not str(workflow.get("id") or "").strip():
        problems.append("the document has no id; the run record is filed "
                        "under it")
    samples = workflow.get("samples") or {}
    if not isinstance(samples, dict):
        problems.append("samples must be an object {sample id: {container, "
                        "module, position}}")
        samples = {}

    named, id_problems = _step_ids(steps)
    problems.extend(id_problems)
    seen_ids = {st.get("id") for st in steps if isinstance(st, dict) and st.get("id")}

    ordered: list[tuple[str, dict]] = []
    write_steps: list[tuple[str, dict]] = []
    for i, st in enumerate(steps):
        if not isinstance(st, dict):
            continue
        op = str(st.get("op") or "")
        sid = str(st.get("id") or f"step-{i}")
        where = f"step {sid!r}"
        if op not in OPS:
            problems.append(f"{where}: op {op!r} is not one of "
                            f"{', '.join(OPS)}")
            continue
        ordered.append((sid, st))
        unknown = sorted(set(st) - STEP_KEYS[op])
        if unknown:
            problems.append(f"{where}: {op} does not take "
                            f"{', '.join(unknown)}; a key nothing reads is a "
                            "plan that says what the run will not do")
        for prev in st.get("after") or []:
            if prev not in seen_ids:
                problems.append(f"{where}: after names {prev!r}, which is not "
                                "a step of this document")
        if op == "set":
            shaped = _check_set(st, manifest, where, problems)
            if shaped is not None:
                write_steps.append((sid, shaped))
        elif op == "wait":
            _check_wait(st, manifest, where, problems)
        elif op == "transfer":
            shaped = _check_transfer(st, manifest, workflow, where, problems)
            if shaped is not None:
                write_steps.append((sid, shaped))
        elif op == "measure":
            shaped = _check_measure(st, manifest, where, problems)
            if shaped is not None:
                write_steps.append((sid, shaped))
        elif op == "hold":
            _check_hold(st, where, problems)

    # The write half: the kernel judges it, and its answer is copied, not
    # summarised. A plan whose writes the kernel would refuse is not a plan.
    write_check: dict = {}
    needs_approval: dict = {}
    if write_steps:
        if kernel is None or getattr(kernel, "manifest", None) is None:
            problems.append("the write steps were not judged: no pinned "
                            "manifest is loaded, and a plan is not checked "
                            "against a guess")
        else:
            write_check = kernel.plan_check(
                None, [shaped for _sid, shaped in write_steps])
            for (sid, _shaped), verdict in zip(write_steps,
                                              write_check.get("steps") or []):
                if not verdict.get("ok"):
                    problems.append(
                        f"step {sid!r}: the kernel refuses this write "
                        f"({verdict.get('code')}): {verdict.get('reason')}")
                elif verdict.get("needs_approval"):
                    needs_approval[sid] = (
                        f"{verdict.get('level')}: a person approves exactly "
                        "this action")
            # The kernel's own reason its writes would be refused. It judges
            # every step `ok` and then withholds the whole run on this field,
            # so a judge that copied only the steps answered `ok: true` for a
            # campaign on an installation where nothing can be written.
            manifest_problem = write_check.get("manifest_problem")
            if manifest_problem:
                problems.append("the kernel would refuse every write: "
                                f"{manifest_problem}")

    devices: list[str] = []
    for _sid, st in ordered:
        for key in ("device", "reader"):
            d = str(st.get(key) or "")
            if d and d not in devices:
                devices.append(d)
        if str(st.get("op")) == "measure" and st.get("reader") is None:
            d = str(st.get("device") or "")
            if d and d not in devices:
                devices.append(d)
    forbidden = [d for d in devices
                 if any(c.level == "forbidden"
                        for c in (manifest.devices[d].writes.values()
                                  if d in manifest.devices else ()))]
    if forbidden:
        problems.append("the plan names a device with a forbidden channel: "
                        + ", ".join(sorted(forbidden)))

    return Proposal(ok=not problems, workflow=workflow, problems=problems,
                    write_check=write_check, needs_approval=needs_approval,
                    devices=devices, forbidden_touched=forbidden)


def load(path) -> dict:
    """Read a workflow document from *path*, or raise ``ValueError``."""
    from pathlib import Path
    p = Path(path)
    try:
        text = p.read_text(encoding="utf-8")
    except OSError as exc:
        raise ValueError(f"cannot read {p.name}: {exc}") from None
    try:
        doc = json.loads(text)
    except ValueError as exc:
        raise ValueError(f"{p.name} is not JSON: {exc}") from None
    if not isinstance(doc, dict):
        raise ValueError(f"{p.name} must hold one JSON object, not "
                         f"{type(doc).__name__}")
    return doc


def clients_for(manifest, *, coordinator: str, clock=None,
                nodes: Optional[list] = None) -> dict:
    """One in-process :class:`EdgeClient` per node the manifest declares.

    The same in-process transport :mod:`delfin.lab.edge` documents for phase
    2 (one host, the simulator): the edge's own kernel still verifies the
    envelope, its manifest pin and its replay window, so this is a transport
    choice and not a way round a check.
    """
    import time as _time
    from . import edge as _edge
    clock = clock or _time.time
    from .safety import Kernel
    out: dict = {}
    for node in (nodes or sorted({m.node for m in manifest.modules.values()})):
        kernel = Kernel.load(node=node, clock=clock)
        if kernel.manifest is None:
            raise ValueError(f"node {node} has no pinned manifest: "
                             f"{kernel.load_error}")
        key = _edge.provision_key(node)
        edge_node = _edge.EdgeNode(node, kernel=kernel, key=key, clock=clock)
        out[node] = _edge.EdgeClient(
            node, key, transport=edge_node.handle,
            manifest_checksum=manifest.checksum, coordinator=coordinator,
            clock=clock)
    return out


def run(manifest, proposal: Proposal, run_id: str, *, person: str,
        coordinator: str = "lab-specialist", nodes=None, clock=None,
        sleep=None, parallel: int = 1) -> dict:
    """Run a proposal that was judged. Refuses one that was not.

    The refusal is the point of the separate call: a runner that accepts an
    unjudged document makes :func:`validate` advisory, and an advisory check
    on the path to a hotplate is a comment.

    And a judged plan is not a run either: a person's approval of exactly
    this plan's digest must exist first (GESAMTPLAN L4 -- a person approves
    the whole plan and the approved plan cannot change). The gate files the
    plan's approval request when none exists (so the id the person needs is
    in the refusal), checks the grant before step 1, and stamps the run's
    checkpoint with the approval it ran under, which the record links.
    """
    if not isinstance(proposal, Proposal):
        raise ValueError("run() needs a Proposal; call validate() first")
    if not proposal.ok:
        raise ValueError("this plan was not judged valid, so it is not run: "
                         + "; ".join(proposal.problems))
    # The run id names the run directory and is a caller-supplied argument
    # (the model's `run_id` or `--run-id`): refuse one that is not one plain
    # name BEFORE the approval gate files a request for a run that could
    # never start. run_path is the one validator (workflow.py) -- no second
    # copy of the rule here.
    from .workflow import run_path as _run_path
    _run_path(run_id)
    from . import approvals as _approvals
    from . import audit as _audit
    from . import store as _store
    binding = _approvals.plan_binding(manifest, proposal.workflow,
                                      person=person, run_id=run_id)
    with _store.state() as doc:
        rec = _approvals.file_plan_request(doc, digest_=binding, person=person,
                                           run_id=run_id, now=_store.now())
        _audit.record("approval_requested", id=rec["id"], device="",
                      channel="plan", value=binding[:12],
                      session=rec["session"], person=person)
        grant, why = _approvals.plan_approval_for(doc, binding, person=person,
                                                  now=_store.now())
    if grant is None:
        raise ValueError(why)
    from .workflow import Coordinator
    clients = clients_for(manifest, coordinator=coordinator, clock=clock,
                          nodes=nodes)
    coord = Coordinator(manifest, clients, person=person, name=coordinator,
                        **({"clock": clock} if clock else {}),
                        **({"sleep": sleep} if sleep else {}))
    cp = coord.run(proposal.workflow, run_id, parallel=max(1, int(parallel)))
    # The record links the approval the run ran under -- but only once the
    # run FINISHED. A run parked at waiting_approval has not finished and
    # its contract is that no record exists; stamping one would rewrite it.
    if cp.get("status") == "completed":
        # The stamp lives on the checkpoint the coordinator wrote (its own
        # _save), then the record is rebuilt from it: state before the act
        # it describes, and a failed record write cannot lose the stamp (the
        # checkpoint holds it) nor the grant (which lives in the store and
        # outlives the run).
        cp["plan_approval"] = {"id": grant["id"],
                               "approver": grant["approver"],
                               "digest": grant["digest"]}
        try:
            from .workflow import _save
            _save(run_id, cp)
            from . import record as _record
            _record.write(cp, manifest)
        except Exception:          # noqa: BLE001 - the record is derived
            import logging
            logging.getLogger(__name__).error(
                "run %s: gate held, but the record was not rewritten with "
                "the plan-approval stamp", run_id)
    return cp


__all__ = ["CMP_OPS", "OPS", "Proposal", "STEP_KEYS", "clients_for", "load",
           "run", "validate"]
