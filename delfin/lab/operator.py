"""The operator's view of a lab installation, and the stop that needs no model.

Input: the installation's own files only -- the pinned manifest, the shared
``state.json``, ``runs/<run_id>/checkpoint.json`` and ``audit.log``. Output:
one row per DEVICE of the manifest, grouped by module, carrying

* ``state`` -- the device's current readings, marked stale where they are;
* ``step`` -- the step of the run that holds the device's module, from the
  coordinator's own checkpoint (``pending.step`` while it waits for a person,
  else the last ``log`` entry), and the run's status and id;
* ``last_readback`` -- the last ``readback`` record the KERNEL wrote for that
  device, so the number a person sees is the device's answer to a real
  write and not something re-derived here;
* ``interlocks`` -- every interlock of the manifest that names the device,
  evaluated now against fresh readings (``yes`` / ``no`` / ``unknown``; an
  unreadable or stale reading is ``unknown``, and the kernel refuses on
  ``unknown`` just as it does on ``no``);
* ``approvals`` -- the pending requests of that device;
* ``record`` -- the path of the run's record, or its checkpoint while the run
  has not ended yet.

The handlers are what the dashboard's buttons call, in the BUTTON's own
process:

* :func:`global_stop` and :func:`module_stop` are :func:`delfin.lab.estop
  .trigger` with nothing in between -- the same call ``delfin-agent lab
  estop`` makes, so a stop works while the agent is busy, hung or absent.
  Neither imports ``delfin.agent`` on any path: measured with the package
  made unimportable, a global stop still puts every module safe
  (``tests/test_the_operator_sees_every_lab_module_and_stops_them.py``).
* :func:`reset` lifts the flag through :func:`delfin.lab.estop.clear` and
  NOTHING else. It cannot restart a run: no run is started from here, and
  the checkpoint of every run is left exactly as it was (lab-control.md
  section 6: a reset permits restarting, it does not restart).
* :func:`approve` is :func:`delfin.lab.approvals.grant`, the one approval
  path, so the grant carries the person's MAC, is audited as
  ``approval_granted``, and is refused in a process an agent session
  started.

Rejected: a view that recomputes state from the manifest's safe values (a
device in its safe state and a device nobody has read look identical); a
view that holds the kernel in the tab process (a tab started before the lab
was configured would show an empty lab forever); a stop that goes through
the tool dispatch (the point of the operator's button is that it does not
need the agent, which may be the thing that hangs).
"""

from __future__ import annotations

import html
import threading
import time
from pathlib import Path
from typing import Optional

from . import audit as _audit
from . import expr as _expr
from . import store as _store

#: Run statuses that mean "this run is live" -- used to find the run a module
#: belongs to when no module lock names it.
_LIVE = ("new", "running", "waiting_approval")

#: How many audit lines back the view looks for a device's last readback.
_AUDIT_SCAN = 4000


# -- reading the coordinator's records ---------------------------------------

def _runs_dir() -> Path:
    return _store.lab_dir() / "runs"


def _checkpoints() -> list[dict]:
    """Every readable run checkpoint, newest file first."""
    out = []
    root = _runs_dir()
    try:
        paths = sorted((p for p in root.glob("*/checkpoint.json")),
                       key=lambda p: p.stat().st_mtime, reverse=True)
    except OSError:
        return out
    import json
    for path in paths:
        try:
            cp = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(cp, dict):
            cp.setdefault("run_id", path.parent.name)
            out.append(cp)
    return out


def _modules_of(cp: dict, manifest) -> set:
    """The modules a run's workflow touches (steps, and their devices)."""
    mods = set()
    steps = ((cp.get("workflow") or {}).get("steps")) or []
    for st in steps:
        for name in (st.get("module"), st.get("from"), st.get("to")):
            if name:
                mods.add(name)
        d = manifest.devices.get(st.get("device") or "") if manifest else None
        if d is not None:
            mods.add(d.module)
    return mods


def _run_for(module: str, snap: dict, checkpoints: list[dict], manifest):
    """The run that holds ``module``, from the coordinator's own records.

    A module lock is written by the coordinator before its first step and
    carries the run id as the session, so a held module names its run
    exactly. Without a lock the newest live run whose workflow touches the
    module is reported, and ``source`` says which of the two answered.
    """
    holder = (snap.get("module_locks") or {}).get(module)
    by_id = {cp["run_id"]: cp for cp in checkpoints}
    if holder:
        run_id = str(holder.get("session") or "")
        cp = by_id.get(run_id)
        if cp is not None:
            return cp, "module lock"
        return {"run_id": run_id, "status": "unknown",
                "log": [], "done": [], "pending": None}, "module lock"
    for cp in checkpoints:
        if cp.get("status") not in _LIVE:
            continue
        # A run whose workflow touches this module is this module's run: a
        # run that waits for a person has not done the step it stopped at,
        # and a run that has not reached this module shows nothing here.
        if module in _modules_of(cp, manifest):
            return cp, "newest live run"
    return None, ""


def _step_of(cp: Optional[dict]) -> dict:
    """What the run is doing with this module, as short fields."""
    if not cp:
        return {"run_id": "", "status": "", "step": "", "detail": "",
                "done": 0, "steps": 0, "record": ""}
    steps = ((cp.get("workflow") or {}).get("steps")) or []
    pending = cp.get("pending") or {}
    log = cp.get("log") or []
    if pending.get("step"):
        step, detail = pending["step"], "waiting for a person"
    elif log:
        last = log[-1]
        step = str(last.get("step") or "")
        detail = str(last.get("op") or "")
    else:
        step, detail = "", ""
    run_id = str(cp.get("run_id") or "")
    if not run_id:
        return {"run_id": "", "status": "", "step": "", "detail": "",
                "done": 0, "steps": 0, "record": ""}
    here = _runs_dir() / run_id
    record = here / "record.json"
    return {"run_id": run_id, "status": str(cp.get("status") or ""),
            "step": step, "detail": detail,
            "done": len(cp.get("done") or []), "steps": len(steps),
            "record": str(record if record.is_file() else
                          here / "checkpoint.json")}


def _last_readbacks() -> dict:
    """``{device: readback record}`` from the kernel's own audit trail."""
    out = {}
    try:
        lines = _audit.read_all()[-_AUDIT_SCAN:]
    except Exception:
        return out
    for rec in lines:
        if rec.get("event") == "readback" and rec.get("device"):
            out[rec["device"]] = rec
    return out


# -- the view -----------------------------------------------------------------

#: How long the operator view may spend reading devices before it reports the
#: rest as unread. A Shelly read can block for 5 s and an MQTT connect for 10 s,
#: all of it on the thread that handles the E-STOP click; with ten devices the
#: unbounded read was 3 s at 0.3 s each and far longer on a wedged driver. The
#: bound is per VIEW, not per device, because what a person waits for is the
#: whole table.
VIEW_READ_BUDGET_S = 2.0


#: The reader of the last view, while it still runs: one driver read hanging
#: past its view's budget must not let the next refresh start a second reader
#: on the same devices.
_READER: dict = {"thread": None}
_READER_LOCK = threading.Lock()


def _readings(kernel, devices, *, budget_s: Optional[float] = None) -> dict:
    """``{device_id: {channel: {value, unit, fresh}}}``, read once, bounded.

    The budget is a DEADLINE over all devices, and it holds even while one
    read hangs: the reads run one after the other (a driver on a shared bus
    is not asked twice at once) on a reader thread, and the caller waits for
    it at most ``budget_s``. Checking the clock only BETWEEN reads let a single
    hanging read hold the view -- and the thread the e-stop click is handled
    on -- for a whole driver timeout (measured: 4.01 s against a 2 s budget).
    A device not read in time is reported as UNREADABLE
    (``{"__unread__": reason}``) rather than silently missing from the table:
    "the read did not finish" is information the operator needs, and an
    absent row looks like a device that is fine. While a previous view's
    reader still runs, no second one starts and every device says so.
    """
    limit = VIEW_READ_BUDGET_S if budget_s is None else float(budget_s)
    results: dict = {}
    stop = threading.Event()

    def read_all() -> None:
        for dev in devices:
            if stop.is_set():
                return
            try:
                got = kernel.read(dev.id)
            except Exception as exc:                # a broken driver is a row
                results[dev.id] = {"__unread__": f"{type(exc).__name__}: {exc}"}
                continue
            results[dev.id] = (got["readings"] if got.get("ok") else
                               {"__unread__": str(got.get("reason") or "unreadable")})

    with _READER_LOCK:
        busy = _READER["thread"] is not None and _READER["thread"].is_alive()
        if not busy:
            reader = threading.Thread(target=read_all, name="lab-view-read",
                                      daemon=True)
            _READER["thread"] = reader
            reader.start()
    if busy:
        return {dev.id: {"__unread__": ("the previous view's read is still "
                                        "running; not read again")}
                for dev in devices}
    reader.join(limit)
    stop.set()
    return {dev.id: (dict(results[dev.id]) if dev.id in results else
                     {"__unread__": f"not read within the view's {limit:g} s budget"})
            for dev in devices}


def _interlock_status(manifest, readings: dict, device_id: str) -> list[dict]:
    """Every interlock naming ``device_id``, evaluated against ``readings``."""
    if manifest is None:
        return []

    def lookup(ref):
        got = (readings.get(ref.device) or {}).get(ref.channel)
        if not got or not got.get("fresh"):
            return _expr.UNKNOWN
        return (got["value"], got.get("unit"))

    out = []
    for il in manifest.interlocks():
        refs = _expr.refs(_expr.parse(il.when)) | \
            _expr.refs(_expr.parse(il.requires))
        if device_id not in {r.device for r in refs} and il.device != device_id:
            continue
        # What the interlock WOULD require now: the `when` side is evaluated
        # against the readings, and the requirement beside it. `fires` is the
        # kernel's question ("is this interlock active"), `holds` the
        # requirement's own answer.
        when = _expr.evaluate(_expr.parse(il.when), lookup)
        holds = _expr.evaluate(_expr.parse(il.requires), lookup)
        state = ("unknown" if (when is _expr.UNKNOWN or holds is _expr.UNKNOWN)
                 else ("no" if when is True and holds is False else "yes"))
        out.append({"when": il.when, "requires": il.requires,
                    "fires": when is True, "holds": state})
    return out


def view(*, kernel=None, read_now: bool = True) -> dict:
    """Every module, every device, from the installation's own files.

    ``read_now=False`` renders everything the installation's FILES know and
    reports each device's state as ``not read``. A caller that has just
    stopped the lab uses it: the click must not wait on the drivers, and after
    an e-stop the readings are the least informative thing on the screen.
    """
    from .safety import Kernel
    kernel = kernel or Kernel.load()
    if kernel.manifest is None:
        return {"ok": False, "error": kernel.load_error or
                "no lab manifest on this installation",
                "modules": [], "devices": [], "approvals": [],
                "readings": {}, "estop": {"global": None, "modules": {}}}
    manifest = kernel.manifest
    snap = _store.snapshot()
    checkpoints = _checkpoints()
    devices = list(manifest.devices.values())
    readings = (_readings(kernel, devices) if read_now else
                {d.id: {"__unread__": "not read: this view was redrawn "
                                      "without reading the devices"}
                 for d in devices})
    readbacks = _last_readbacks()
    pending = [rec for rec in (snap.get("approvals") or {}).values()
               if rec.get("status") == "pending"]
    from .safety import pinned
    pin = pinned()

    rows, modules = [], []
    for mod_id, mod in manifest.modules.items():
        cp, source = _run_for(mod_id, snap, checkpoints, manifest)
        step = _step_of(cp)
        holder = (snap.get("module_locks") or {}).get(mod_id) or {}
        modules.append({
            "id": mod_id, "node": mod.node, "min_level": mod.min_level,
            "positions": list(mod.positions), "devices": list(mod.devices),
            "estop": (snap["estop"]["modules"] or {}).get(mod_id),
            "lock": holder.get("person") or "",
            "run": step, "run_source": source,
        })
        for dev_id in mod.devices:
            dev = manifest.devices.get(dev_id)
            if dev is None:
                continue
            got = readings.get(dev_id) or {}
            if "__unread__" in got:
                # The read did not finish or threw. The row still exists: a
                # device missing from the table reads as a device that is fine.
                state = {"unreadable": str(got["__unread__"])}
            else:
                state = {ch: ("unknown (stale)" if not r.get("fresh")
                              else r["value"]) for ch, r in got.items()}
            rows.append({
                "id": dev_id, "module": mod_id, "node": dev.node,
                "driver": dev.driver, "model": dev.model,
                "hazardous": dev.hazardous,
                "state": state,
                "estop": (snap["estop"]["modules"] or {}).get(mod_id),
                "latched": (snap["latched"].get(dev_id) or {}).get("reason", ""),
                "lock": (snap["locks"].get(dev_id) or {}).get("person", ""),
                "step": step,
                "last_readback": readbacks.get(dev_id),
                "interlocks": _interlock_status(manifest, readings, dev_id),
                "approvals": [r for r in pending if r.get("device") == dev_id],
            })
    return {
        "ok": True,
        "installation": manifest.installation,
        "version": manifest.version,
        "checksum": manifest.checksum,
        "pinned": pin.get("checksum") == manifest.checksum,
        "estop": {"global": snap["estop"].get("global"),
                  "modules": snap["estop"].get("modules") or {}},
        "modules": modules,
        "devices": rows,
        # The readings this view was built FROM. Returned so a caller that
        # also wants the kernel's own device shape (``lab_devices``) formats
        # these instead of driving every device a second time. Not part of the
        # JSON a model is sent -- ``tools.lab_devices`` names its keys.
        "readings": readings,
        "approvals": pending,
        "runs": [{"run_id": cp["run_id"], "status": cp.get("status")}
                 for cp in checkpoints],
    }


# -- what the buttons do ------------------------------------------------------

def _who(by: Optional[str]) -> str:
    return by or _store.person()


def _stop_answer(out: dict, *, scope: str, who: str) -> dict:
    """Attach the sentence a person reads, and make a stop that reached
    nothing say so.

    ``estop.trigger`` answers ``ok`` about the devices it TRIED: with no
    readable manifest it has nothing in scope, so it returned ``ok: True``,
    ``stopped: []``, and the operator was told "0 device(s) safe" in GREEN.
    A stop that reached no device is not a success -- the devices are exactly
    as they were -- so it is turned into a refusal here, with the reason the
    manifest could not be read. ``stopped`` and ``not_confirmed`` are kept so a
    caller that already reads them still can.
    """
    stopped = list(out.get("stopped") or [])
    failed = list(out.get("not_confirmed") or [])
    out["ok"] = bool(out.get("ok")) and bool(stopped)
    if out.get("load_error") or not stopped:
        problem = out.get("load_error") or (
            "no device of the manifest was in scope"
            if out.get("ok") else "no safe-state write succeeded")
        out["code"] = out.get("code") or "estop_no_device"
        out["error"] = problem
        out["message"] = (
            f"{scope} e-stop by {who} REACHED NO DEVICE ({problem}): "
            f"{len(stopped)} device(s) put in their safe state, "
            f"{len(failed)} not confirmed. The devices may still be running — "
            "use the HARDWARE STOP, and check the lab manifest "
            "(`delfin-agent lab manifest show`).")
        return out
    out["message"] = (
        f"{scope} e-stop by {who}: {len(stopped)} device(s) safe"
        + ("; NOT CONFIRMED: " + ", ".join(failed) if failed else ""))
    return out


def global_stop(*, reason: str = "operator e-stop", by: Optional[str] = None,
                kernel=None) -> dict:
    """Stop every module, in this process, through the one e-stop path."""
    from . import estop
    who = _who(by)
    out = estop.trigger(module=None, reason=reason, by=who, kernel=kernel)
    return _stop_answer(out, scope="global", who=who)


def module_stop(module: str, *, reason: str = "operator e-stop",
                by: Optional[str] = None, kernel=None) -> dict:
    """Stop one module; the other modules keep running."""
    from . import estop
    out = estop.trigger(module=str(module or ""), reason=reason,
                        by=_who(by), kernel=kernel)
    if out.get("code") == "unknown_module":
        out["message"] = str(out.get("error") or "no such module")
        return out
    return _stop_answer(out, scope=str(module), who=_who(by))


def reset(*, module: Optional[str] = None, by: Optional[str] = None) -> dict:
    """Lift an e-stop. Permits restarting; starts nothing.

    The sentence above is the guarantee, so the answer says it and the
    runs whose checkpoint is not ``completed`` are named: after a reset
    they are still exactly where they stopped.
    """
    from . import estop
    out = estop.clear(module=module, by=_who(by))
    stopped = [{"run_id": cp["run_id"], "status": cp.get("status")}
               for cp in _checkpoints()
               if cp.get("status") in ("waiting_approval", "failed",
                                       "refused", "abandoned", "running")]
    out["still_stopped"] = stopped
    out["message"] = (
        f"{'module ' + module if module else 'global'} e-stop cleared by "
        f"{_who(by)}; nothing was restarted"
        + (f"; {len(stopped)} run(s) still where they stopped: "
           + ", ".join(r["run_id"] for r in stopped) if stopped else ""))
    return out


def approve(request_id: str, *, approver: Optional[str] = None) -> dict:
    """The person's grant, through the one approval path (audited)."""
    from . import approvals
    try:
        rec = approvals.grant(request_id, approver=approver)
    except approvals.ApprovalError as exc:
        return {"ok": False, "error": str(exc),
                "message": f"refused: {exc}"}
    return {"ok": True, "id": rec["id"], "device": rec["device"],
            "channel": rec["channel"], "value": rec["value"],
            "unit": rec["unit"],
            "message": (f"approved {rec['id']}: {rec['device']}."
                        f"{rec['channel']} = {rec['value']} "
                        f"{rec['unit'] or ''}".strip())}


# -- the table a person reads -------------------------------------------------

def _esc(value) -> str:
    return html.escape("" if value is None else str(value))


def _state_text(state: dict) -> str:
    """``channel=value`` pairs, BOTH halves escaped.

    The channel name used to go in raw: it comes from the manifest, a file a
    person edits, and this string is put inside the tab's HTML. A channel
    named ``x<script>...`` was markup on the operator's screen, beside an
    E-STOP button.
    """
    return ", ".join(f"{_esc(ch)}={_esc(val)}"
                     for ch, val in state.items()) or "-"


def _readback_text(rec: Optional[dict]) -> str:
    if not rec:
        return "no write yet"
    got = "unknown" if rec.get("got") is None else rec["got"]
    flag = "" if rec.get("ok") else " <b>(mismatch)</b>"
    return (f"{_esc(rec.get('channel'))}: commanded {_esc(rec.get('expected'))}"
            f", device reports {_esc(got)}{flag}")


def _interlock_text(items: list) -> str:
    if not items:
        return "-"
    out = []
    for il in items:
        state = il["holds"]
        colour = {"yes": "#15803d", "no": "#b91c1c"}.get(state, "#a16207")
        out.append(f"<span style='color:{colour}'>{_esc(state)}</span> "
                   f"{_esc(il['when'])} &rarr; {_esc(il['requires'])}")
    return "<br>".join(out)


def _step_text(step: dict) -> str:
    if not step.get("run_id"):
        return "no run"
    where = f"{_esc(step['step'])}" if step.get("step") else "no step yet"
    return (f"{where} ({_esc(step.get('detail'))})<br>"
            f"run {_esc(step['run_id'])}: {_esc(step.get('status'))}, "
            f"{step.get('done', 0)}/{step.get('steps', 0)} steps<br>"
            f"<a href='{_esc(step.get('record'))}'>{_esc(step.get('record'))}"
            "</a>")


def table_html(doc: dict) -> str:
    """The operator table, every row of every module -- no display cap."""
    if not doc.get("ok"):
        return (f"<p style='color:#b91c1c'>Lab unavailable: "
                f"{_esc(doc.get('error'))}</p>")
    rows = doc.get("devices") or []
    by_module = {}
    for row in rows:
        by_module.setdefault(row["module"], []).append(row)
    head = ("<tr><th align='left'>device</th><th align='left'>state</th>"
            "<th align='left'>current step</th><th align='left'>last readback"
            "</th><th align='left'>interlock</th>"
            "<th align='left'>pending approval</th>"
            "<th align='left'>flags</th></tr>")
    parts = [f"<p><b>{_esc(doc.get('installation'))}</b> v"
             f"{_esc(doc.get('version'))} · checksum "
             f"{_esc(str(doc.get('checksum'))[:16])} · "
             + ("pinned" if doc.get("pinned") else "<b>NOT PINNED</b>")
             + f" · {len(rows)} device(s) in {len(by_module)} module(s)</p>"]
    g = doc["estop"].get("global")
    parts.append("<p>global e-stop: "
                 + (f"<b style='color:#b91c1c'>SET</b> by {_esc(g.get('by'))}"
                    f" ({_esc(g.get('reason'))})" if g else "clear")
                 + "</p>")
    for mod in doc.get("modules") or []:
        stop = mod.get("estop")
        parts.append(
            f"<h4>{_esc(mod['id'])} · {_esc(mod['node'])} · floor "
            f"{_esc(mod['min_level'])} · "
            + (f"<b style='color:#b91c1c'>e-stopped</b> by "
               f"{_esc(stop.get('by'))}" if stop else "running permitted")
            + f" · run: {_esc((mod.get('run') or {}).get('run_id') or 'none')}"
              f" ({_esc(mod.get('run_source') or 'no run')})</h4>")
        body = []
        for row in by_module.get(mod["id"], []):
            flags = []
            if row["hazardous"]:
                flags.append("hazardous")
            if row["latched"]:
                flags.append(f"latched: {_esc(row['latched'])}")
            if row["lock"]:
                flags.append(f"held by {_esc(row['lock'])}")
            approvals = "".join(
                f"{_esc(a['channel'])} = {_esc(a['value'])} "
                f"{_esc(a['unit'] or '')} "
                f"<a href='#' data-approve='{_esc(a['id'])}'>{_esc(a['id'])}"
                "</a><br>" for a in row["approvals"]) or "-"
            body.append(
                f"<tr><td><b>{_esc(row['id'])}</b><br>"
                f"<small>{_esc(row['driver'])}/{_esc(row['model'])}</small></td>"
                f"<td>{_state_text(row['state'])}</td>"
                f"<td>{_step_text(row['step'])}</td>"
                f"<td>{_readback_text(row['last_readback'])}</td>"
                f"<td>{_interlock_text(row['interlocks'])}</td>"
                f"<td>{approvals}</td>"
                f"<td>{', '.join(flags) or '-'}</td></tr>")
        parts.append("<table>" + head + "".join(body) + "</table>")
    if doc.get("approvals"):
        parts.append("<p><b>pending approvals:</b> "
                     + ", ".join(_esc(r["id"]) for r in doc["approvals"])
                     + " &mdash; a person grants one with Approve, which "
                       "audits <i>approval_granted</i></p>")
    return "".join(parts)


__all__ = ["view", "table_html", "global_stop", "module_stop", "reset",
           "approve"]
