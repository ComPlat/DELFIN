"""A person-signed plan digest is checked before the first step.

On origin/main, ``plan.run`` refuses an unjudged plan but asks no person:
a judged plan runs without any approval of it (GESAMTPLAN L4 -- a person
approves the whole plan and the approved plan cannot change). This file
binds the gate on the product entry points:

* ``plan.run`` refuses a plan whose digest no person approved -- and the
  refusal files the request, so the id the person needs is in it;
* one byte of the plan changed after the approval refuses the run;
* the approved plan runs, and the record links the approval id;
* the refusal reaches the model's own tool (``lab_run``) and the person's
  CLI verb (``delfin-agent lab run``).

RED on origin/main 6a571ec0b: there ``plan.run`` has no gate, so every
test here that drives a real run completes instead of refusing, and
``approvals.plan_binding``/``file_plan_request``/``plan_approval_for`` do
not exist (ImportError / AttributeError for the reason named). The
control (a judged plan is judged) passes on both trees.

The approval is stated in each test's setup through the product mechanism
(``approvals.file_plan_request`` + ``approvals.grant``, the same calls the
CLI's ``lab approve`` verb makes), never inside the code under test.
"""

from __future__ import annotations

import json

import pytest

from _lab_support import call, lab_fixture  # noqa: F401


def _wf():
    """The demo campaign's first three steps: benign, judged runnable."""
    return {"id": "wf-signed", "samples": {}, "steps": [
        {"id": "hood", "op": "set", "device": "fume_hood",
         "channel": "power", "value": "on"},
        {"id": "stir", "op": "set", "device": "stirrer",
         "channel": "power", "value": "on"},
    ]}


def _kernel():
    from delfin.lab.safety import Kernel
    return Kernel.load()


def _place_the_vial():
    """The person's part: the container is read into the drivers first.

    The demo manifest's reader/uvvis are enrolling devices: ``simulator.place``
    needs the device state the enrolling read creates (the same order the
    existing campaign tests use).
    """
    from delfin.lab.safety import Actor, Kernel
    k = Kernel.load()
    me = Actor.here("s-place")
    for dev in ("reader", "uvvis"):
        k.read(dev, me)
    from delfin.lab.drivers import simulator
    simulator.place("reader", barcode="vial-7")
    simulator.place("uvvis", signal_next=0.42)


def _approve(man, wf, run_id, *, person="alice"):
    """The person's approval, stated in the setup: file, then grant."""
    from delfin.lab import approvals, store
    binding = approvals.plan_binding(man, wf, person=person, run_id=run_id)
    with store.state() as doc:
        rec = approvals.file_plan_request(doc, digest_=binding, person=person,
                                          run_id=run_id, now=store.now())
    approvals.grant(rec["id"], approver=person)
    return rec


# -- the control: passes on the base and on the branch ------------------------

def test_a_judged_plan_is_judged(lab):
    """The control: validation is unchanged by the gate."""
    from delfin.lab import plan
    p = plan.validate(_kernel().manifest, _wf(), _kernel())
    assert p.ok, p.problems


# -- the gate itself -----------------------------------------------------------

def test_a_plan_without_a_person_signature_is_refused(lab):
    """plan.run refuses a plan no person approved, and files the request."""
    from delfin.lab import approvals, plan, store
    k = _kernel()
    p = plan.validate(k.manifest, _wf(), k)
    with pytest.raises(ValueError, match="approval"):
        plan.run(k.manifest, p, "run-nosign", person="alice")
    # the refusal filed the request: the person has an id to grant
    pending = [r for r in store.snapshot()["approvals"].values()
               if r.get("kind") == "plan" and r["status"] == "pending"]
    assert len(pending) == 1, pending
    assert pending[0]["id"].startswith("lab-plan-")
    # and nothing ran: no checkpoint exists for the refused run
    from delfin.lab.workflow import run_path
    assert not run_path("run-nosign").exists()


def test_one_byte_of_the_plan_after_approval_refuses(lab):
    """The approved plan cannot change: one byte later, the run refuses."""
    from delfin.lab import plan
    k = _kernel()
    wf = _wf()
    _approve(k.manifest, wf, "run-changed")
    wf["steps"][1]["value"] = "off"          # one byte of the plan
    p = plan.validate(k.manifest, wf, k)
    with pytest.raises(ValueError, match="changed"):
        plan.run(k.manifest, p, "run-changed", person="alice")


def test_an_approved_plan_runs_and_the_record_links_it(lab):
    """The positive case: the signed plan runs; the record links the id."""
    from delfin.lab import plan
    from delfin.lab.workflow import run_dir
    _place_the_vial()
    k = _kernel()
    wf = _wf()
    rec = _approve(k.manifest, wf, "run-signed")
    p = plan.validate(k.manifest, wf, k)
    cp = plan.run(k.manifest, p, "run-signed", person="alice")
    assert cp["status"] == "completed", cp["deviations"]
    record = json.loads((run_dir("run-signed") / "record.json").read_text())
    assert record["plan_approval"]["id"] == rec["id"]
    assert record["plan_approval"]["approver"] == "alice"
    assert record["plan_approval"]["digest"] == rec["digest"]


def test_the_tool_refuses_an_unsigned_plan_and_names_the_verb(lab):
    """The model's own entrance: lab_run refuses, the refusal is actionable."""
    _place_the_vial()
    out = call(lab, "lab_run", {"workflow": _wf(), "dry_run": False,
                                "run_id": "run-tool-nosign"})
    assert out["ran"] is False
    assert "approval" in out["error"]


def test_the_cli_refuses_an_unsigned_plan(lab, tmp_path, capsys):
    """The person's entrance: lab run refuses, the refusal names the steps."""
    from delfin.lab import cli
    import yaml
    _place_the_vial()
    path = tmp_path / "wf.yml"
    path.write_text(yaml.safe_dump(_wf()), encoding="utf-8")
    rc = cli.main(["run", str(path), "--run-id", "run-cli-nosign"])
    err = capsys.readouterr().err
    assert rc == 1
    assert "approval" in err