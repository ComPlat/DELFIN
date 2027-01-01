"""The lab tools an agent calls: single writes, and a whole planned run.

Input: a tool name, its arguments as the model sent them, and the
session's ``KitToolPermissions``. Output: a JSON string.

=================  ==========================================================
lab_devices        devices, capabilities, levels, fresh state, lock, latch
lab_read           one device's readings with their age
lab_set            one write through ``Kernel.set``; a refusal carries its
                   ``code`` and exact ``reason`` (and ``approval_request``)
lab_plan_check     a list of steps judged like ``lab_set`` with no write
lab_estop          global or one module; clearing is not a tool
lab_run            a whole workflow document: judged by ``lab.plan``, then
                   run by the ONE coordinator; nothing is written by this
                   tool itself
=================  ==========================================================

THE TWO HALVES, AND WHY THEY ARE TOOLS RATHER THAN ONE. ``lab_plan_check``
answers what the kernel would say about a list of *writes*. A workflow is
more than its writes -- it transfers a sample between modules and measures
it -- and a run cannot be judged by the write check alone (see
``delfin/lab/plan.py`` for the measured reason). So ``lab_run`` with
``dry_run`` true is the planner's check, and ``lab_run`` without it runs
what that check passed. The validation happens in BOTH cases and the run
refuses a document that did not pass, because an advisory check on the path
to a hotplate is a comment.

The actor is the person (``store.person``) and the session
(``permissions.task_session_id``, else this process). Every call is a
heartbeat for that actor. Arguments the schema does not name are ignored:
nothing in a call (``override``, ``max``, ``force``, a claimed approval)
reaches a limit, because the kernel reads limits from the pinned manifest
only. The permission mode is not passed on. ``lab_run`` does not bypass the
kernel either: the coordinator reaches every device through an edge whose
own kernel verifies the envelope, the manifest pin and its replay window.
"""

from __future__ import annotations

import json
import os

from . import store as _store

TOOL_NAMES = frozenset({"lab_devices", "lab_read", "lab_set",
                        "lab_plan_check", "lab_estop", "lab_run"})

#: The lab tools that only REPORT state: they read the manifest, the fresh
#: readings and an e-stop's own latch, and move nothing. ``lab_estop`` is a
#: report on purpose -- it moves devices toward their safe state, and asking
#: a dialog to approve an emergency stop is the wrong question.
REPORTING_TOOLS = frozenset({"lab_devices", "lab_read", "lab_plan_check",
                             "lab_estop"})

#: The reports a read-only role may still call. The emergency stop is not
#: here: a literature-reading role never operates the lab, and the role
#: tests pin ``lab_estop`` as denied to it.
ROLE_REPORTING_TOOLS = REPORTING_TOOLS - {"lab_estop"}

#: The lab tools that write (a device setpoint or a whole-lab run): every
#: name in ``TOOL_NAMES`` that is not a report. These are the names the
#: side-effect gate asks about, both audit chains record, and a read-only
#: role is denied -- derived here once so the lists cannot disagree about
#: what a lab write is. A lab tool added to ``TOOL_NAMES`` next month lands
#: in this set (and so is gated) from the moment it exists, until somebody
#: deliberately names it a report above.
DEVICE_WRITE_TOOLS = TOOL_NAMES - REPORTING_TOOLS


def _actor(permissions):
    from .safety import Actor
    sid = str(getattr(permissions, "task_session_id", "") or "") \
        or f"engine-{os.getpid()}"
    return Actor.here(sid)


def _lab_run(kernel, actor: dict, args: dict) -> dict:
    """Judge a workflow document, and run it when ``dry_run`` is false."""
    from . import plan as _plan
    doc = args.get("workflow")
    if isinstance(doc, str):
        try:
            doc = json.loads(doc)
        except ValueError:
            return {"error": "workflow must be a JSON object (or the path to "
                             "one, as `path`)"}
    if doc is None and args.get("path"):
        try:
            doc = _plan.load(str(args["path"]))
        except ValueError as exc:
            return {"error": str(exc)}
    if not isinstance(doc, dict):
        return {"error": "lab_run needs a workflow document: an object with "
                         "`id`, `samples` and `steps`"}
    if kernel.manifest is None:
        return {"error": kernel.load_error or "no pinned manifest"}

    proposal = _plan.validate(kernel.manifest, doc, kernel)
    out = proposal.as_dict()
    if args.get("dry_run", True):
        out["ran"] = False
        out["note"] = ("nothing was written: this is the plan check. Call "
                       "again with dry_run=false to run it.")
        return out
    if not proposal.ok:
        out["ran"] = False
        out["note"] = "the plan was refused, so nothing ran"
        return out

    run_id = str(args.get("run_id") or "").strip() \
        or f"run-{os.urandom(4).hex()}"
    out["run_id"] = run_id
    try:
        cp = _plan.run(kernel.manifest, proposal, run_id,
                       person=actor["person"], coordinator=actor["session"])
    except ValueError as exc:                    # the refusal just described
        out["ran"] = False
        out["error"] = str(exc)
        return out
    out["ran"] = True
    out["status"] = cp.get("status")
    out["done"] = cp.get("done")
    out["deviations"] = cp.get("deviations")
    out["measurements"] = cp.get("measurements")
    # Where the run's own record is. `record.json` and the Chemotion export
    # are written when a run ENDS (completed, failed, abandoned) -- a run
    # stopped for a person has a checkpoint and nothing else, which is what
    # `checkpoint.json` says rather than the record being silently absent.
    from .workflow import run_dir
    here = run_dir(run_id)
    out["run_dir"] = str(here)
    out["record_written"] = (here / "record.json").is_file()
    # A run that stopped for a person is reported as stopped, with the id
    # that person needs. Saying "done" here would be the one lie that
    # matters: a hazardous step has NOT happened.
    pend = cp.get("pending") or {}
    if cp.get("status") == "waiting_approval" and pend.get("approval"):
        out["approval_request"] = pend["approval"]
        out["waiting_step"] = pend.get("step")
        out["ask"] = (f"step {pend.get('step')!r} needs a person: they run "
                      f"`delfin-agent lab approve {pend['approval']}` and then "
                      "the run is resumed")
        out["note"] = ("NOT finished: the hazardous step has not happened, so "
                       "no run record exists yet. Only the checkpoint does.")
    return out


def upload_run(actor: dict, args: dict) -> dict:
    """Take one finished run's record to the ELN, as drafts a person approves.

    The tool a model reaches is ``eln_upload_run`` (registered on the ops
    server beside ``eln_draft``); the person's command is
    ``delfin-agent lab upload RUN_ID``. Both land HERE, so the two entry points
    build one sequence and file one approval.

    ``dry_run`` defaults to TRUE, the same posture as ``lab_run``: the model
    reads the request sequence before anything is filed. Without ``approval``
    the call FILES one request and answers with its id and the person's
    command; only ``approval`` -- which no tool argument can mint, because
    ``eln_write.grant`` refuses an agent session -- sends.

    ``transport`` is a callable on ``arguments`` only when it IS one, exactly
    as ``eln_tools.execute`` takes its fake server: an in-process function a
    test can pass, never something a model can send over the wire.
    """
    from . import eln_api, eln_upload, eln_write

    run_id = str(args.get("run_id") or "").strip()
    if not run_id:
        return {"error": "the ELN upload needs the run_id of a finished run: "
                         "its record is what is sent (`lab_run` answers with "
                         "the id it wrote)."}
    transport = args.get("_transport")
    if not callable(transport):
        transport = None
    try:
        collection = max(1, int(args.get("collection_id") or 1))
    except (TypeError, ValueError):
        # A model can send any string here. A ValueError escaping this tool is
        # answered by the MCP layer as "Error executing tool" -- no reason, and
        # the run's sequence is not shown. The refusal names the value.
        return {"error": f"collection_id must be a whole number, the ELN "
                         f"collection the run goes into; "
                         f"{args.get('collection_id')!r} is not one. Nothing "
                         "was built and nothing was sent.",
                "code": "refused_bad_collection"}
    try:
        return eln_upload.upload(
            run_id,
            collection_id=collection,
            approval=str(args.get("approval") or ""),
            dry_run=bool(args.get("dry_run", True)),
            person=actor.get("person") or "",
            session=actor.get("session") or "",
            transport=transport)
    except eln_api.ClientError as exc:
        return {"error": str(exc), "status": exc.status, "route": exc.route}
    except eln_write.WriteRefused as exc:
        # The person's grant was invalidated (a re-plan, a consumed request):
        # a refusal to report, not a traceback out of the tool.
        return {"error": str(exc), "code": getattr(exc, "code", "")}
    except eln_upload.UploadRefused as exc:
        out = {"error": str(exc), "code": exc.code}
        doc = exc.doc or {}
        if doc.get("requests"):
            out["entries"] = eln_upload.describe(doc)
            out["digest"] = str(doc.get("digest") or "")[:12]
            out["collection_id"] = doc.get("collection_id")
        if exc.code == "needs_approval" and doc.get("request_id"):
            rid = doc["request_id"]
            out["request_id"] = rid
            out["approve_with"] = f"delfin-agent eln approve {rid}"
            out["note"] = (
                "this is not decided by the permission mode, by a prompt or by "
                "a claimed approval: only the person's "
                f"`delfin-agent eln approve {rid}` makes it sendable, and the "
                "sequence is sent once.")
        return out


def execute(name: str, arguments: dict, permissions=None) -> str:
    from .safety import Kernel
    args = arguments if isinstance(arguments, dict) else {}
    if not _store.lab_configured():
        return json.dumps({"error": "no lab manifest on this installation "
                           f"({_store.manifest_path().name} is missing)"})
    kernel = Kernel.load()
    actor = _actor(permissions)
    if name == "lab_estop":
        # The operator tab's stop answer, so a stop that reached no device
        # (unreadable manifest, nothing in scope) is a refusal here too and
        # not ``ok: true, stopped: []``.
        from . import operator as _operator
        module = args.get("module") or None
        reason = str(args.get("reason") or "agent e-stop")
        if module:
            out = _operator.module_stop(module, reason=reason,
                                        by=actor.person, kernel=kernel)
        else:
            out = _operator.global_stop(reason=reason, by=actor.person,
                                        kernel=kernel)
        if out.get("code") != "unknown_module":
            # the flag is written even when no device was reached
            out["note"] = ("writes are refused until a person runs "
                           "`delfin-agent lab estop --clear`")
        return json.dumps(out)
    if kernel.manifest is None:
        return json.dumps({"error": kernel.load_error})
    kernel.heartbeat(actor)
    if name == "lab_devices":
        from . import estop
        # The operator's view (delfin/lab/operator.py) is the same read: one
        # definition, so what the model sees and what the Lab tab shows cannot
        # drift. `device_rows` carries the per-device state, current step,
        # last readback, interlocks and pending approvals; `devices` keeps the
        # shape callers already read.
        from . import operator as _operator
        doc = _operator.view(kernel=kernel)
        # ``kernel.devices`` is FORMATTED from the readings the view already
        # took, never re-read: passing no readings drove every device a second
        # time (12 driver calls for 6 devices), and a Shelly read can block for
        # five seconds -- on the model's own path, in a conversation.
        return json.dumps({"devices": kernel.devices(doc.get("readings") or {}),
                           "estop": estop.status(),
                           "device_rows": doc.get("devices") or [],
                           "modules": doc.get("modules") or [],
                           "pinned": doc.get("pinned"),
                           "error": doc.get("error")}, default=str)
    if name == "lab_read":
        return json.dumps(kernel.read(str(args.get("device") or ""), actor),
                          default=str)
    if name == "lab_set":
        out = kernel.set(actor, str(args.get("device") or ""),
                         str(args.get("channel") or ""), args.get("value"),
                         args.get("unit"), args.get("approval") or None)
        if not out.get("ok"):
            out = {"error": f"refused ({out['code']}): {out['reason']}", **out}
        return json.dumps(out, default=str)
    if name == "lab_plan_check":
        steps = args.get("steps")
        if isinstance(steps, str):
            try:
                steps = json.loads(steps)
            except ValueError:
                return json.dumps({"error": "steps must be a list of "
                                   "{device, channel, value, unit}"})
        return json.dumps(kernel.plan_check(actor, steps or []), default=str)
    if name == "lab_run":
        return json.dumps(_lab_run(kernel, actor.as_dict(), args), default=str)
    return json.dumps({"error": f"unknown lab tool {name!r}"})

