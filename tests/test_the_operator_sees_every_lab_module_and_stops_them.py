"""The operator sees every lab module and stops any of them without the model.

Phase 5 of ``docs/design/lab-control.md``: the coordinator, the edge kernel,
the dead-man and the e-stop existed; there was no operator view. This is the
Lab tab -- every module of the manifest, its state, the run's current step,
the last readback, the interlocks, the pending approvals and the run record's
path, refreshed from the installation's own files -- with the stops beside it.

RED on the base for the reason each test names: no Lab tab exists there
(``delfin.dashboard.tab_lab`` is absent, and no tab reaches an e-stop), and
``delfin.lab.operator`` does not exist either.

Numbers this file pins, none of them a style question:

* a global e-stop from the tab lands inside the dead-man bound -- the devices
  declare ``deadman_s = 30`` and the measured wall clock is compared with it,
  not with a number chosen here;
* a module e-stop stops THAT module: the heated device of the other module
  still reads 60 degC with its power on;
* a reset leaves the run stopped: the whole checkpoint file is compared, so
  a reset that quietly re-ran or re-wrote anything fails;
* an approval clicked here is audited as ``approval_granted``;
* the e-stop handler path runs with ``delfin.agent`` made unimportable, and
  the blocker is proven live in the same process before the click -- without
  that control a blocker that never fires would make the test pass for the
  wrong reason;
* the table has no display cap: 40 devices render as 40 rows.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

from _lab_support import (FakeClock, call, lab_fixture,  # noqa: F401
                          prepare_heating, sim)

from conftest import child_env

REPO = Path(__file__).resolve().parents[1]

pytest.importorskip("ipywidgets")


def _tab():
    from delfin.dashboard import tab_lab
    return tab_lab


def _buttons(refs: dict) -> dict:
    return refs["lab_module_stops"]


def _row(doc: dict, device: str) -> dict:
    return next(r for r in doc["devices"] if r["id"] == device)


def _kernel(clock=None):
    from delfin.lab.safety import Kernel
    return Kernel.load(clock=clock or time.time)


def _heat_synthesis(kernel):
    """A hazardous write through the kernel: the hotplate at 60 degC."""
    from delfin.lab import approvals
    from delfin.lab.safety import Actor
    me = Actor.here("s1")
    for dev in ("stirrer", "fume_hood", "hotplate"):
        assert kernel.set(me, dev, "power", "on")["ok"]
    r = kernel.set(me, "hotplate", "setpoint", 60, "degC")
    approvals.grant(r["approval_request"], now=kernel.clock())
    out = kernel.set(me, "hotplate", "setpoint", 60, "degC",
                     approval=r["approval_request"])
    assert out["ok"], out
    return me


def _switch_analysis_on(kernel):
    from delfin.lab.safety import Actor
    me = Actor.here("s1")
    for dev, ch, value in (("uvvis", "run", "measure"),
                           ("lamp", "power", "on")):
        assert kernel.set(me, dev, ch, value)["ok"]


# -- the view ----------------------------------------------------------------

def test_the_tab_shows_every_device_of_the_manifest(lab):
    """Every device of the pinned manifest, in its module, with its own row.

    RED on the base: there is no Lab tab and no operator view. The population
    is the whole manifest (10 devices over 2 modules), asserted against the
    manifest itself rather than a count typed here.
    """
    from delfin.lab.safety import Kernel
    widget, refs = _tab().create_tab(None)
    doc = refs["lab_state"]["doc"]
    manifest = Kernel.load().manifest
    assert doc["ok"] and doc["pinned"]
    shown = {r["id"] for r in doc["devices"]}
    assert shown == set(manifest.devices), (
        f"the tab shows {sorted(shown)}, the manifest has "
        f"{sorted(manifest.devices)}")
    assert {m["id"] for m in doc["modules"]} == set(manifest.modules)
    for row in doc["devices"]:
        assert manifest.devices[row["id"]].module == row["module"]
    rendered = refs["lab_out"].value
    for dev_id in manifest.devices:
        assert dev_id in rendered, f"{dev_id} is not in the table"


def test_a_row_carries_the_state_the_step_the_readback_and_the_record(lab):
    """The five things a person needs, each from the installation's record.

    ``last_readback`` is compared with the audit line the KERNEL wrote for
    the same write -- a view that re-derived the number would not match it.
    """
    from delfin.lab import audit
    k = _kernel()
    _heat_synthesis(k)
    widget, refs = _tab().create_tab(None)
    doc = refs["lab_state"]["doc"]
    hot = _row(doc, "hotplate")
    assert hot["state"]["setpoint"] == 60
    assert hot["state"]["power"] == "on"
    assert hot["hazardous"] is True
    readback = hot["last_readback"]
    assert readback is not None, "no readback reached the view"
    written = [r for r in audit.read_all()
               if r.get("event") == "readback" and r.get("device") == "hotplate"]
    assert written, "the kernel wrote no readback line for the write"
    last = written[-1]
    for field in ("channel", "expected", "got", "ok"):
        assert readback[field] == last[field], f"{field} differs from the audit"
    assert hot["interlocks"], "the hotplate's interlocks are not shown"
    assert {i["holds"] for i in hot["interlocks"]} <= {"yes", "no", "unknown"}
    # no run has started: the row says so instead of inventing a step
    assert hot["step"]["run_id"] == ""


def test_the_current_step_and_the_record_link_come_from_the_checkpoint(lab):
    """A run that stopped for a person: the tab names the step and the record.

    The coordinator's checkpoint is the only source, so the tab cannot show
    a step the coordinator did not record.
    """
    from delfin.lab.workflow import run_dir
    (run_dir("run-tab") / "checkpoint.json").write_text(json.dumps({
        "run_id": "run-tab", "status": "waiting_approval",
        "workflow": {"id": "wf", "steps": [
            {"id": "heat", "op": "set", "device": "hotplate"},
            {"id": "hot", "op": "wait", "device": "hotplate_probe"}]},
        "done": ["stir"], "log": [{"step": "stir", "op": "set", "ts": 1.0}],
        "pending": {"step": "heat", "approval": "lab-abc"},
        "samples": {}, "measurements": [], "deviations": [],
    }), encoding="utf-8")
    from delfin.lab import store
    with store.state() as doc:
        doc["module_locks"]["synthesis"] = {"person": "alice",
                                            "session": "run-tab"}
    widget, refs = _tab().create_tab(None)
    hot = _row(refs["lab_state"]["doc"], "hotplate")
    assert hot["step"]["run_id"] == "run-tab"
    assert hot["step"]["status"] == "waiting_approval"
    assert hot["step"]["step"] == "heat"
    assert hot["step"]["done"] == 1 and hot["step"]["steps"] == 2
    assert hot["step"]["record"].endswith("checkpoint.json"), (
        "a run that has not ended has a checkpoint, not a record")
    # a module this run never touched shows no run, even though the run is
    # live and the module is in the manifest
    assert _row(refs["lab_state"]["doc"], "lamp")["step"]["run_id"] == ""


# -- the stops ---------------------------------------------------------------

def test_the_global_estop_button_stops_every_module_within_the_deadman(lab):
    """One click, every module safe, inside the bound the devices declare.

    The bound is the manifest's own ``deadman_s`` (30 s here), so the
    assertion is the device contract, not a number chosen for the test.
    ``watchdog.sweep`` afterwards must find nothing left to trip: the stop
    did the work, not the dead-man.
    """
    from delfin.lab import estop, watchdog
    k = _kernel()
    _heat_synthesis(k)
    _switch_analysis_on(k)
    assert sim("hotplate")["setpoint"] == 60          # control: really hot
    assert sim("lamp")["power"] == "on"
    widget, refs = _tab().create_tab(None)
    bound = max(d.deadman_s for d in k.manifest.devices.values())
    started = time.monotonic()
    result = refs["lab_stop_all_handler"]()
    elapsed = time.monotonic() - started
    assert result["ok"], result
    assert elapsed < bound, f"the stop took {elapsed:.2f} s, bound {bound:g} s"
    assert set(result["stopped"]) >= {"hotplate", "stirrer", "uvvis", "lamp"}
    assert sim("hotplate") == {"setpoint": 20, "power": "off"}
    assert sim("lamp")["power"] == "off"
    assert sim("uvvis")["run"] == "idle"
    assert estop.status()["global"], "the flag is not set for the other paths"
    assert watchdog.sweep(k) == [], "the dead-man still had work to do"
    assert "e-stop" in refs["lab_note"].value.lower()


def test_a_module_estop_stops_only_that_module(lab):
    """The analysis module stops; the heated synthesis module does not."""
    from delfin.lab import estop
    k = _kernel()
    _heat_synthesis(k)
    _switch_analysis_on(k)
    widget, refs = _tab().create_tab(None)
    assert set(_buttons(refs)) == {"synthesis", "analysis"}, (
        "one stop per module of the manifest")
    result = _buttons(refs)["analysis"].click()
    del result                                    # the handler's own answer
    doc = refs["lab_state"]["doc"]
    status = estop.status()
    assert status["global"] is None, "a module stop must not stop the lab"
    assert set(status["modules"]) == {"analysis"}
    assert sim("uvvis")["run"] == "idle"
    assert sim("lamp")["power"] == "off"
    # the other module is untouched: this is the whole point of a scope
    assert sim("hotplate")["setpoint"] == 60
    assert sim("hotplate")["power"] == "on"
    assert sim("stirrer")["power"] == "on"
    assert _row(doc, "hotplate")["estop"] is None
    assert _row(doc, "lamp")["estop"]["by"] == "alice"


def test_the_reset_lifts_the_flag_and_restarts_nothing(lab):
    """``reset`` permits restarting; it does not restart (lab-control.md 6).

    The run is put in ``waiting_approval`` first, so "nothing changed" is a
    claim about a real run: the whole checkpoint file is compared, and every
    device is still in its safe state afterwards.
    """
    from delfin.lab.workflow import run_dir
    from delfin.lab import estop
    path = run_dir("run-reset") / "checkpoint.json"
    path.write_text(json.dumps({
        "run_id": "run-reset", "status": "waiting_approval",
        "workflow": {"id": "wf", "steps": [
            {"id": "heat", "op": "set", "device": "hotplate"}]},
        "done": [], "log": [{"step": "heat", "op": "set", "ts": 2.0}],
        "pending": {"step": "heat", "approval": "lab-xyz"},
        "samples": {}, "measurements": [], "deviations": [],
    }), encoding="utf-8")
    k = _kernel()
    _heat_synthesis(k)
    widget, refs = _tab().create_tab(None)
    refs["lab_stop_all_handler"]()
    assert estop.status()["global"], "control: the stop is set before the reset"
    before = path.read_bytes()
    result = refs["lab_reset_handler"]()
    assert result["ok"] and estop.status()["global"] is None
    assert path.read_bytes() == before, (
        "the reset changed the run's checkpoint -- a reset starts nothing")
    assert "nothing was restarted" in result["message"]
    assert [r["run_id"] for r in result["still_stopped"]] == ["run-reset"]
    # the devices stay in their safe state: a reset is a permission, not a
    # restoration
    assert sim("hotplate") == {"setpoint": 20, "power": "off"}
    assert sim("lamp")["power"] == "off"


def test_an_approval_clicked_on_the_tab_is_audited(lab):
    """The Approve button goes through the one approval path, which audits."""
    from delfin.lab import audit, approvals, store
    from delfin.lab.safety import Actor, Kernel
    k = Kernel.load()
    me = Actor.here("s1")
    for dev in ("stirrer", "fume_hood", "hotplate"):
        assert k.set(me, dev, "power", "on")["ok"]
    first = k.set(me, "hotplate", "setpoint", 60, "degC")
    assert first["code"] == "approval_required", first
    widget, refs = _tab().create_tab(None)
    pending = refs["lab_state"]["doc"]["approvals"]
    assert [r["id"] for r in pending] == [first["approval_request"]]
    assert not [r for r in audit.read_all()
                if r.get("event") == "approval_granted"
                and r.get("id") == first["approval_request"]], (
        "control: nothing is granted before the click")
    result = refs["lab_approve_buttons"][first["approval_request"]].click()
    del result
    granted = [r for r in audit.read_all()
               if r.get("event") == "approval_granted"
               and r.get("id") == first["approval_request"]]
    assert granted, "no approval_granted line was audited"
    assert granted[-1]["approver"] == store.person()
    rec = store.snapshot()["approvals"][first["approval_request"]]
    assert rec["status"] == "granted"
    # the grant is still bound to the action: it carries the write through
    out = k.set(me, "hotplate", "setpoint", 60, "degC",
                approval=first["approval_request"])
    assert out["ok"], out


def test_an_approval_of_another_person_is_refused_on_the_tab(lab):
    """The negative case: a request filed for bob is not alice's to approve."""
    from delfin.lab import approvals, store
    from delfin.lab.safety import Actor, Kernel
    k = Kernel.load()
    bob = Actor.here("s2", person="bob")
    for dev in ("stirrer", "fume_hood", "hotplate"):
        assert k.set(bob, dev, "power", "on")["ok"]
    first = k.set(bob, "hotplate", "setpoint", 60, "degC")
    assert first["code"] == "approval_required", first
    widget, refs = _tab().create_tab(None)
    approve = refs["lab_approve_buttons"][first["approval_request"]]
    approve.click()
    assert "refused" in refs["lab_note"].value
    rec = store.snapshot()["approvals"][first["approval_request"]]
    assert rec["status"] == "pending", "another person's request was granted"


@pytest.mark.person_side
def test_the_estop_handler_needs_no_agent(lab, tmp_path):
    """With ``delfin.agent`` impossible to import, the stop still lands.

    The child proves the blocker is live (``import delfin.agent`` raises)
    BEFORE it clicks: a blocker that never fires would let this pass for the
    wrong reason.
    """
    child = textwrap.dedent("""
        import builtins, json, sys, time
        from delfin.lab import approvals, manifest, store
        from delfin.lab.safety import Actor, Kernel, pin
        path = store.manifest_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(manifest.demo_text(), encoding="utf-8")
        pin(manifest.load(path), by="alice")
        k = Kernel.load()
        me = Actor.here("s1")
        for dev in ("stirrer", "fume_hood", "hotplate"):
            assert k.set(me, dev, "power", "on")["ok"]
        r = k.set(me, "hotplate", "setpoint", 60, "degC")
        approvals.grant(r["approval_request"])
        assert k.set(me, "hotplate", "setpoint", 60, "degC",
                     approval=r["approval_request"])["ok"]
        # Every delfin.agent module that was loaded on the way here goes, so
        # the blocker is not shadowed by sys.modules.
        for name in [m for m in sys.modules if m.startswith("delfin.agent")]:
            del sys.modules[name]
        real = builtins.__import__
        def blocked(name, *a, **kw):
            if name == "delfin.agent" or name.startswith("delfin.agent."):
                raise ImportError("delfin.agent is not importable here")
            return real(name, *a, **kw)
        builtins.__import__ = blocked
        from delfin.dashboard import tab_lab
        _widget, refs = tab_lab.create_tab(None)
        try:
            import delfin.agent                     # noqa: F401
        except ImportError as exc:
            print("control ok:", exc)
        else:
            print("CONTROL BROKEN: delfin.agent imported")
            raise SystemExit(9)
        result = refs["lab_stop_all_handler"]()
        from delfin.lab.drivers import simulator
        print(json.dumps({
            "ok": result["ok"],
            "stopped": sorted(result["stopped"]),
            "hotplate": simulator.raw("hotplate")["values"],
            "lamp": simulator.raw("lamp")["values"],
            "uvvis": simulator.raw("uvvis")["values"],
            "agent_loaded": [m for m in sys.modules
                             if m.startswith("delfin.agent")],
        }))
    """)
    home = tmp_path / "child_home"
    home.mkdir(exist_ok=True)
    env = child_env(tmp_path)
    env["DELFIN_LAB_DIR"] = str(tmp_path / "child_lab")
    env["DELFIN_PERSON"] = "alice"
    env.pop("DELFIN_AGENT_SESSION", None)
    done = subprocess.run([sys.executable, "-c", child], cwd=str(REPO),
                          capture_output=True, text=True, env=env, timeout=300)
    assert done.returncode == 0, (done.stdout[-2000:], done.stderr[-2000:])
    assert "control ok:" in done.stdout, done.stdout[-800:]
    payload = json.loads(done.stdout.strip().splitlines()[-1])
    assert payload["ok"] is True
    assert {"hotplate", "lamp", "uvvis"} <= set(payload["stopped"])
    assert payload["hotplate"] == {"setpoint": 20, "power": "off"}
    assert payload["lamp"]["power"] == "off"
    assert payload["uvvis"]["run"] == "idle"
    assert payload["agent_loaded"] == [], (
        "the stop pulled part of delfin.agent in after all: "
        f"{payload['agent_loaded']}")


def test_a_misspelled_module_stops_nothing_and_says_so(lab):
    """The negative case for the scope: an unknown module is refused."""
    from delfin.lab import estop
    k = _kernel()
    _heat_synthesis(k)
    widget, refs = _tab().create_tab(None)
    result = refs["lab_stop_module_handler"]("synthasis")
    assert result["ok"] is False and result["code"] == "unknown_module"
    assert sim("hotplate")["setpoint"] == 60, "a wrong name stopped something"
    assert estop.status()["global"] is None and not estop.status()["modules"]


# -- no display cap, and the real dashboard -----------------------------------

def _wide_manifest(tmp_path: Path, devices: int = 40) -> Path:
    """A manifest with ``devices`` devices over two modules, pinned."""
    import yaml
    from delfin.lab import store
    from delfin.lab.safety import pin
    doc = {
        "lab_manifest": 1, "installation": "wide-lab", "version": 1,
        "nodes": [{"id": "edge_a"}, {"id": "edge_b"}],
        "modules": [
            {"id": "alpha", "node": "edge_a", "min_level": "benign",
             "positions": ["A1"],
             "devices": [{"id": f"a{i}", "driver": "simulator",
                          "model": "relay",
                          "writes": {"power": {"states": ["on", "off"],
                                               "level": "benign"}},
                          "safe_state": {"power": "off"}}
                         for i in range(devices // 2)]},
            {"id": "beta", "node": "edge_b", "min_level": "benign",
             "positions": ["B1"],
             "devices": [{"id": f"b{i}", "driver": "simulator",
                          "model": "relay",
                          "writes": {"power": {"states": ["on", "off"],
                                               "level": "benign"}},
                          "safe_state": {"power": "off"}}
                         for i in range(devices // 2)]},
        ],
    }
    path = store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(doc), encoding="utf-8")
    pin(store and __import__("delfin.lab.manifest", fromlist=["load"]
                             ).load(path), by="alice")
    return path


def test_the_table_shows_more_rows_than_any_display_cap(lab, tmp_path):
    """40 devices render as 40 rows, and every id is in the HTML.

    A count shown to a person needs more rows than the smallest cap
    anywhere; this table has no cap at all, which the 40 rows demonstrate
    against the 20-row cap the dashboard's browser uses.
    """
    _wide_manifest(tmp_path, devices=40)
    widget, refs = _tab().create_tab(None)
    doc = refs["lab_state"]["doc"]
    assert len(doc["devices"]) == 40
    assert len(_buttons(refs)) == 2
    rendered = refs["lab_out"].value
    missing = [r["id"] for r in doc["devices"] if r["id"] not in rendered]
    assert not missing, f"{len(missing)} of 40 rows are not in the table"
    assert rendered.count("<tr>") == 40 + 2, (
        "one header row per module plus one row per device")


def test_the_model_reads_the_same_view_through_the_tool_dispatch(lab):
    """``lab_devices`` -- the model's way in -- answers with the same rows.

    One definition, so the model's answer and the tab's table cannot drift.
    The call goes through ``_DocToolExecutor.execute``, the path a model's
    tool call takes (as ``_lab_support.call`` does), not into the kernel.
    """
    from delfin.lab.safety import Kernel
    widget, refs = _tab().create_tab(None)
    shown = {r["id"]: r for r in refs["lab_state"]["doc"]["devices"]}
    out = call(lab, "lab_devices", {})
    rows = {r["id"]: r for r in out["device_rows"]}
    assert set(rows) == set(Kernel.load().manifest.devices)
    hot = rows["hotplate"]
    assert hot["step"] == shown["hotplate"]["step"]
    assert hot["interlocks"] == shown["hotplate"]["interlocks"]
    assert hot["last_readback"] == shown["hotplate"]["last_readback"]
    assert {m["id"] for m in out["modules"]} == {"synthesis", "analysis"}
    assert out["pinned"] is True
    # the shape callers already read is still there
    assert {d["id"] for d in out["devices"]} == set(rows)


def test_the_dashboard_carries_the_lab_tab(lab):
    """``create_dashboard`` builds it: the tab is on the real dashboard.

    The registration is the product's own (tab_registry), not a call this
    test makes, so a tab that forgot to register is caught here.
    """
    from delfin.dashboard import tab_registry
    ids = {t.id for t in tab_registry.registered_tabs()}
    assert "lab" in ids, f"the Lab tab is not registered: {sorted(ids)}"
    import IPython.display as ipy_display
    import delfin.dashboard as dashboard
    real = ipy_display.display
    ipy_display.display = lambda *a, **k: None
    before = dict(os.environ)
    try:
        ctx = dashboard.create_dashboard(backend="local")
    finally:
        ipy_display.display = real
        # create_dashboard sets DELFIN_SHARED_CHECKOUT and DELFIN_ORCA_BASE
        # for the page it renders; they belong to that call, not to the rest
        # of the suite.
        for key in [k for k in os.environ if k not in before]:
            del os.environ[key]
        os.environ.update({k: v for k, v in before.items()
                           if os.environ.get(k) != v})
    spec = next((s for s in ctx.tab_specs if s["id"] == "lab"), None)
    assert spec is not None, "the dashboard's tab list has no Lab tab"
    assert spec["widget"] is not None, spec.get("reason")
    assert spec["title"] == "Lab"
