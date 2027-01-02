"""The four lab-kernel gaps, each driven through the product entry points.

What this file pins, and why each assertion can fail on the base:

* A hazardous instrument cannot be STARTED by ``measure`` without a grant.
  On the base the trigger write (workflow.py, ``run=measure``) carried no
  ``approval`` argument, so the kernel never filed a request: the run
  measured on a hazardous channel with no person in the loop. RED on the
  base because ``Coordinator.run`` returns ``completed`` with a
  measurement instead of ``waiting_approval``.
* ``plan.validate`` gives the kernel's verdict for EVERY write a step
  causes: a ``measure`` trigger (``run=measure``) and a ``transfer``'s
  carrier write (``container`` at the destination) join the ``set`` steps
  in ``write_check``. On the base both went unjudged, so the write half
  stayed empty and a hazardous trigger was not named as needing a person.
* A resume with a document that differs from the checkpointed one is
  refused with both digests. On the base ``Coordinator.run`` took
  whatever document was passed and ran its steps over the checkpoint.
* Two parallel transfers into one module serialise: ``_step_devices``
  gives a transfer its source and destination modules, so the second
  cannot start while the first holds the destination. On the base the
  transfer claimed no resource and both started together.

Every test drives a real component (the coordinator through
``Coordinator.run``, the judge through ``plan.validate``, the scheduler
through ``Coordinator.run(parallel=2)``); the simulator and the fake ELN
only, no real device.
"""

from __future__ import annotations

import copy
import time

import pytest

from _lab_support import FakeClock, lab_fixture  # noqa: F401


# ---------------------------------------------------------------------------
# a two-module manifest whose ANALYSIS module floor makes every write there
# hazardous -- the shape X6 39 describes: an instrument whose run channel is
# hazardous cannot be started without a grant.
# ---------------------------------------------------------------------------
def _hazard_manifest_text() -> str:
    from delfin.lab import manifest
    import yaml
    doc = yaml.safe_load(manifest.demo_text())
    for m in doc["modules"]:
        if m["id"] == "analysis":
            m["min_level"] = "hazardous"
    return yaml.safe_dump(doc, sort_keys=False)


def _install(tmp_path, text: str):
    """Write and pin *text* as the installation manifest; return it."""
    from delfin.lab import edge, manifest, store
    from delfin.lab.safety import pin
    path = store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    man = manifest.load(path)
    pin(man, by="alice")
    for node in man.nodes:
        edge.provision_key(node)
    return man


def _edges(man, clock):
    from delfin.lab import edge
    from delfin.lab.safety import Kernel
    edges, clients = {}, {}
    for node in ("edge_synth", "edge_analysis"):
        key = edge.provision_key(node)
        edges[node] = edge.EdgeNode(node, key=key, clock=clock)
        clients[node] = edge.EdgeClient(node, key, transport=edges[node].handle,
                                        manifest_checksum=Kernel.load(
                                            node=node).manifest.checksum,
                                        coordinator="c1", clock=clock)
    return edges, clients


WF = {
    "id": "wf-gaps",
    "samples": {"S-001": {"container": "vial-7", "module": "analysis",
                          "position": "A1"}},
    "steps": [
        {"id": "uv", "op": "measure", "device": "uvvis", "sample": "S-001",
         "reader": "reader"},
    ],
}


def _coordinator(man, clients, clk, person="alice", name="c1"):
    from delfin.lab.workflow import Coordinator
    return Coordinator(man, clients, person=person, name=name,
                       clock=clk, sleep=clk.sleep)


def _place_vial(clients, barcode="vial-7"):
    from delfin.lab.drivers import simulator
    clients["edge_analysis"].call("read", {"person": "alice",
                                           "session": "probe"},
                                  device="reader")
    clients["edge_analysis"].call("read", {"person": "alice",
                                           "session": "probe"},
                                  device="uvvis")
    simulator.place("reader", barcode=barcode)
    simulator.place("uvvis", signal_next=0.42)


# ---------------------------------------------------------------------------
# A: measure needs a grant on a hazardous run channel
# ---------------------------------------------------------------------------
def test_a_hazardous_measure_is_not_started_without_a_grant(lab, tmp_path):
    """The run parks at the measure step with a request id, and the
    instrument was NOT triggered (its run channel is still idle)."""
    from delfin.lab import approvals
    from delfin.lab.drivers import simulator
    clk = FakeClock(time.time())
    man = _install(tmp_path, _hazard_manifest_text())
    edges, clients = _edges(man, clk)
    _place_vial(clients)
    cp = _coordinator(man, clients, clk).run(WF, "run-haz")
    assert cp["status"] == "waiting_approval", cp
    assert cp["pending"]["step"] == "uv", cp["pending"]
    rid = cp["pending"]["approval"]
    rec = approvals._store.snapshot()["approvals"][rid]
    assert rec["device"] == "uvvis" and rec["channel"] == "run", rec
    assert rec["value"] == "measure", rec
    # The world says the instrument was NOT started.
    assert simulator.raw("uvvis")["values"]["run"] == "idle"
    assert cp["measurements"] == []


def test_the_granted_measure_is_measured_and_the_idle_reset_needs_no_new_grant(
        lab, tmp_path):
    """Control for the point above, on the same hazardous manifest: a person
    grants the request, the resume carries it, the measurement lands. The
    idle reset after the signal is the channel's own safe value, so it does
    not park the run a second time (the kernel exempts a safe value).

    The precondition (the run parked with a request) is asserted before the
    grant, so on the base this fails AT the missing park -- the reason this
    test names -- and not later at an approval that does not exist."""
    from delfin.lab import approvals
    from delfin.lab.drivers import simulator
    clk = FakeClock(time.time())
    man = _install(tmp_path, _hazard_manifest_text())
    edges, clients = _edges(man, clk)
    _place_vial(clients)
    cp = _coordinator(man, clients, clk).run(WF, "run-haz2")
    assert cp["status"] == "waiting_approval", cp
    assert cp["pending"]["step"] == "uv"
    approvals.grant(cp["pending"]["approval"], now=clk())
    cp = _coordinator(man, clients, clk).run(WF, "run-haz2")
    assert cp["status"] == "completed", cp.get("deviations")
    assert cp["measurements"][0]["value"] == 0.42
    assert simulator.raw("uvvis")["values"]["run"] == "idle"


def test_a_benign_measure_is_still_started_without_a_grant(lab):
    """Control on the other side: the shipped demo manifest's analysis floor
    is benign, so the same measure step runs with no person. A change that
    refused every measure would pass the two tests above and fail here."""
    from delfin.lab import manifest as _manifest
    from delfin.lab.safety import Kernel
    clk = FakeClock(time.time())
    from delfin.lab import store
    path = store.manifest_path()
    _manifest.load  # imported for the reader; the fixture already pinned it
    man = Kernel.load().manifest
    edges, clients = _edges(man, clk)
    _place_vial(clients)
    cp = _coordinator(man, clients, clk).run(WF, "run-benign")
    assert cp["status"] == "completed", cp.get("deviations")
    assert cp["measurements"][0]["value"] == 0.42


# ---------------------------------------------------------------------------
# B: plan.validate judges every write a step causes
# ---------------------------------------------------------------------------
def test_validate_names_the_measure_write_and_its_hazard(lab, tmp_path):
    """The measure trigger is in the write half, with the kernel's own
    verdict: on a hazardous-floor manifest the kernel says the write needs
    a person, and the proposal copies that sentence."""
    from delfin.lab import plan
    from delfin.lab.safety import Kernel
    _install(tmp_path, _hazard_manifest_text())
    k = Kernel.load()
    p = plan.validate(k.manifest, WF, k)
    assert len(p.write_check["steps"]) == 1, p.write_check
    verdict = p.write_check["steps"][0]
    assert verdict["ok"] is True and verdict["level"] == "hazardous", verdict
    assert verdict["needs_approval"] is True, verdict
    assert "uv" in p.needs_approval, p.needs_approval


def test_validate_judges_the_transfer_carrier_write(lab, tmp_path):
    """A transfer writes the destination's carrier slot: the judge shapes
    that write (the carrier at the position, same rule the runner uses) and
    the kernel answers for it. On the base the transfer contributed no
    verdict at all. The manifest is the demo's with a carrier at the
    destination position -- without one the hand-over is registry-only and
    there is no write to judge (the next test pins that)."""
    from delfin.lab import plan
    from delfin.lab.safety import Kernel
    _install(tmp_path, _carrier_manifest_text())
    k = Kernel.load()
    doc = {"id": "wf-t", "samples": {"S-001": {"container": "vial-7",
                                               "module": "synthesis",
                                               "position": "S1"}},
           "steps": [{"id": "mv", "op": "transfer", "sample": "S-001",
                      "from": "synthesis", "to": "analysis",
                      "position": "A1"}]}
    p = plan.validate(k.manifest, doc, k)
    assert len(p.write_check["steps"]) == 1, p.write_check
    verdict = p.write_check["steps"][0]
    # The carrier's container channel is benign and writable: the kernel
    # judges it ok, and the judge carried that verdict into the proposal.
    assert verdict["ok"] is True, verdict
    assert verdict.get("needs_approval") is False, verdict
    assert p.ok, p.problems


def test_a_registry_only_hand_over_contributes_no_write(lab):
    """Control: a destination position with no carrier device is a
    registry-only hand-over -- the runner writes nothing there, so the judge
    shapes no write for it either (and the plan is not refused for it)."""
    from delfin.lab import plan
    from delfin.lab.safety import Kernel
    man = Kernel.load().manifest          # the demo manifest, benign floors
    doc = {"id": "wf-r", "samples": {"S-001": {"container": "vial-7",
                                               "module": "synthesis",
                                               "position": "S1"}},
           "steps": [{"id": "mv", "op": "transfer", "sample": "S-001",
                      "from": "synthesis", "to": "analysis",
                      "position": "A1"}]}
    p = plan.validate(man, doc, Kernel.load())
    # demo analysis holds no carrier (reader/uvvis/lamp declare no writable
    # container), so the hand-over is registry-only: no verdict, no problem.
    assert p.write_check.get("steps", []) == [], p.write_check
    assert p.ok, p.problems


# ---------------------------------------------------------------------------
# C: resume pins the document
# ---------------------------------------------------------------------------
WF_PAUSE = {
    "id": "wf-pause",
    "samples": {"S-001": {"container": "vial-7", "module": "analysis",
                          "position": "A1"}},
    "steps": [
        {"id": "p1", "op": "hold", "seconds": 0},
        {"id": "uv", "op": "measure", "device": "uvvis", "sample": "S-001",
         "reader": "reader"},
    ],
}


def _parked_run(tmp_path, run_id="run-pin", wf=None):
    """A run PARKED at its measure step.

    The manifest is the hazardous-floor one of point A, so the measure
    trigger files its request and the run parks there without a grant --
    exactly the state a resume happens from (``lab approve`` then
    ``--resume``). Returns (man, clients, clk, cp)."""
    from delfin.lab import approvals
    clk = FakeClock(time.time())
    man = _install(tmp_path, _hazard_manifest_text())
    edges, clients = _edges(man, clk)
    _place_vial(clients)
    cp = _coordinator(man, clients, clk).run(wf or WF_PAUSE, run_id)
    assert cp["status"] == "waiting_approval", cp
    return man, clients, clk, cp


def test_a_resume_with_an_edited_document_is_refused_with_both_digests(
        lab, tmp_path):
    """One edit away -- a second hold step added -- the resume is refused,
    and the refusal names BOTH digests. On the base no pin exists: the
    edited document runs its new step over the checkpoint's history and
    the run completes (or fails on the new step), and neither digest is
    ever named."""
    from delfin.lab import workflow
    from delfin.lab.record import plan_digest
    man, clients, clk, cp = _parked_run(tmp_path)
    edited = copy.deepcopy(WF_PAUSE)
    edited["steps"].append({"id": "extra", "op": "hold", "seconds": 1})
    out = _coordinator(man, clients, clk).run(edited, "run-pin")
    assert out["status"] == "refused", out
    reason = out["deviations"][-1]["reason"]
    assert plan_digest(WF_PAUSE)[:12] in reason, reason
    assert plan_digest(edited)[:12] in reason, reason
    # The checkpoint on disk keeps its history AND its pinned digest: the
    # refusal is recorded as a deviation, the done steps and the parked
    # request survive (a resume must be able to go on with the right
    # document after the person reads why this one was refused).
    on_disk = workflow.load_checkpoint("run-pin")
    assert on_disk["plan_digest"] == plan_digest(WF_PAUSE)
    assert on_disk["pending"]["step"] == "uv"
    assert any("differs from the one run" in d["reason"]
               for d in on_disk["deviations"]), on_disk["deviations"]


def test_a_resume_with_the_same_document_is_not_refused(lab, tmp_path):
    """Control: the identical document (a fresh copy, same digest) is not
    refused by the pin -- the run goes on from its parked step and, with the
    grant a person gave it, completes. A refusal here would mean the pin
    blocks every resume, not just a different document."""
    from delfin.lab import approvals
    man, clients, clk, cp = _parked_run(tmp_path, run_id="run-pin2")
    approvals.grant(cp["pending"]["approval"], now=clk())
    out = _coordinator(man, clients, clk).run(copy.deepcopy(WF_PAUSE),
                                              "run-pin2")
    assert out["status"] == "completed", out.get("deviations")
    assert out["measurements"][0]["value"] == 0.42


# ---------------------------------------------------------------------------
# D: two parallel transfers into one module serialise
# ---------------------------------------------------------------------------
def _carrier_manifest_text() -> str:
    """The demo manifest with a carrier (a writable container slot) at the
    analysis position A1 -- the shape the campaign's racks have. Without a
    carrier the destination hand-over is registry-only and the runner makes
    no write there for the judge to shape."""
    from delfin.lab import manifest
    import yaml
    doc = yaml.safe_load(manifest.demo_text())
    for m in doc["modules"]:
        if m["id"] == "analysis":
            m["devices"].append({
                "id": "rack_a1", "driver": "simulator", "simulated": True,
                "model": "reader", "address": {"position": "A1"},
                "reads": {"barcode": {"text": True}},
                "writes": {"container": {"text": True, "level": "benign"}},
                "safe_state": {"container": "empty"}})
    return yaml.safe_dump(doc, sort_keys=False)


def _two_transfer_manifest_text() -> str:
    """The demo manifest with a second analysis position A2 (no carrier
    there: both hand-overs are registry-only, so the claim is about the
    scheduler and needs no world fixture)."""
    from delfin.lab import manifest
    import yaml
    doc = yaml.safe_load(manifest.demo_text())
    for m in doc["modules"]:
        if m["id"] == "analysis":
            m["positions"] = ["A1", "A2"]
    return yaml.safe_dump(doc, sort_keys=False)


def test_two_parallel_transfers_into_one_module_serialise(lab, tmp_path):
    """Two hand-overs into one module serialise, and the ordering is
    recorded.

    The mechanism is asserted first and it is what fails on the base: the
    busy set a transfer claims must contain its source AND destination
    module (``module:<id>`` tokens), so two transfers sharing a module
    cannot both be startable. On the base ``_step_devices`` collected
    nothing for a transfer -- it declares no device -- so both started
    together.

    The run then records the ordering: t1 and t2 both hold
    ``module:analysis``, so t2 can only start after t1 is done; the
    checkpoint log must read t1 then t2. Both hand-overs are
    registry-only (no carrier at either position), so nothing touches the
    simulated world and the claim is about the scheduler alone.
    """
    clk = FakeClock(time.time())
    man = _install(tmp_path, _two_transfer_manifest_text())
    edges, clients = _edges(man, clk)
    wf = {"id": "wf-two", "samples": {
              "S-001": {"container": "vial-7", "module": "synthesis",
                        "position": "S1"},
              "S-002": {"container": "vial-8", "module": "synthesis",
                        "position": "S2"}},
          "steps": [
              {"id": "t1", "op": "transfer", "sample": "S-001",
               "from": "synthesis", "to": "analysis", "position": "A1"},
              {"id": "t2", "op": "transfer", "sample": "S-002",
               "from": "synthesis", "to": "analysis", "position": "A2"},
          ]}
    coord = _coordinator(man, clients, clk)
    busy_t1 = coord._step_devices(wf["steps"][0])
    busy_t2 = coord._step_devices(wf["steps"][1])
    assert "module:analysis" in busy_t1, busy_t1
    assert "module:synthesis" in busy_t1, busy_t1
    assert "module:analysis" in busy_t2 and "module:synthesis" in busy_t2, \
        busy_t2
    assert busy_t1 & busy_t2, (busy_t1, busy_t2)
    # The run: the second hand-over could only start once the first was
    # done, so the recorded order is the document's, not a race's.
    cp = coord.run(wf, "run-serial", parallel=2)
    assert cp["status"] == "completed", cp.get("deviations")
    order = [e["step"] for e in cp["log"] if e["op"] == "transfer"]
    assert order == ["t1", "t2"], order

# ---------------------------------------------------------------------------
# E: a hand-over onto a carrier that needs a person parks with a grantable
#    id, and the granted resume places the container
# ---------------------------------------------------------------------------
def _hazard_carrier_manifest_text() -> str:
    """The carrier manifest with the rack's container slot hazardous: the
    hand-over write then needs a person's grant, like any hazardous write."""
    import yaml
    doc = yaml.safe_load(_carrier_manifest_text())
    for m in doc["modules"]:
        for d in m["devices"]:
            if d["id"] == "rack_a1":
                d["writes"]["container"]["level"] = "hazardous"
    return yaml.safe_dump(doc, sort_keys=False)


WF_MOVE = {"id": "wf-move", "samples": {"S-001": {
               "container": "vial-7", "module": "synthesis",
               "position": "S1"}},
           "steps": [{"id": "mv", "op": "transfer", "sample": "S-001",
                      "from": "synthesis", "to": "analysis",
                      "position": "A1"}]}


@pytest.mark.parametrize("parallel", [1, 2])
def test_a_hand_over_that_needs_a_grant_parks_and_the_grant_places_it(
        lab, tmp_path, parallel):
    """The run parks at the transfer with the kernel's request id, the
    registry still has the sample at its source, and the resume with the
    granted id places the container and completes.

    Red before the fix: the carrier write carried no grant and the refusal
    dropped the request id, so the run parked on ``approval: None`` (no id a
    person could grant), and the registry had already moved the sample, so
    the resume failed at "sample is in analysis, not synthesis"."""
    from delfin.lab import approvals
    from delfin.lab.drivers import simulator
    from delfin.lab.workflow import Coordinator
    clk = FakeClock(time.time())
    man = _install(tmp_path, _hazard_carrier_manifest_text())
    edges, clients = _edges(man, clk)
    run_id = f"run-move-{parallel}"

    def coord():
        # The parallel scheduler polls with sleep(0.01) while a worker runs;
        # on the fake clock every poll would age the request towards its
        # TTL, so the scheduler sleeps in real time and the clock stands.
        return Coordinator(man, clients, person="alice", name="c1",
                           clock=clk, sleep=time.sleep)
    cp = coord().run(WF_MOVE, run_id, parallel=parallel)
    assert cp["status"] == "waiting_approval", cp
    rid = cp["pending"]["approval"]
    assert rid, cp["pending"]
    rec = approvals._store.snapshot()["approvals"][rid]
    assert rec["device"] == "rack_a1" and rec["channel"] == "container", rec
    assert cp["samples"]["S-001"]["module"] == "synthesis", cp["samples"]
    approvals.grant(rid, now=clk())
    cp = coord().run(WF_MOVE, run_id, parallel=parallel)
    assert cp["status"] == "completed", cp.get("deviations")
    assert cp["samples"]["S-001"]["module"] == "analysis"
    assert simulator.raw("rack_a1")["values"]["container"] == "vial-7"


def test_a_refused_idle_reset_is_a_deviation_not_a_silent_ok(lab, tmp_path):
    """The measurement is kept, but a reset to idle the kernel refused is
    written down as a deviation: the instrument was left running and the
    record says so. Red before the fix: the reset's answer was dropped and
    the step returned ok with nothing recorded."""
    from delfin.lab import approvals
    from delfin.lab.safety import Kernel
    clk = FakeClock(time.time())
    man = _install(tmp_path, _hazard_manifest_text())
    edges, clients = _edges(man, clk)
    _place_vial(clients)
    cp = _coordinator(man, clients, clk).run(WF, "run-reset")
    approvals.grant(cp["pending"]["approval"], now=clk())
    real_set = Kernel.set

    def refuse_idle(self, actor, device, channel, value, *a, **kw):
        if channel == "run" and value == "idle":
            return {"ok": False, "code": "approval_required",
                    "reason": "real hardware: a person approves the reset"}
        return real_set(self, actor, device, channel, value, *a, **kw)

    from unittest import mock
    with mock.patch.object(Kernel, "set", refuse_idle):
        cp = _coordinator(man, clients, clk).run(WF, "run-reset")
    assert cp["measurements"] and cp["measurements"][0]["value"] == 0.42
    devs = [d for d in cp.get("deviations") or [] if d.get("step") == "uv"]
    assert devs and "idle" in devs[0]["reason"], cp.get("deviations")
