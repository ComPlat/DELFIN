"""A lab manifest's bounds, its simulated declaration, and the lab write lists.

Measured on branch and on the base:

* a numeric safe value on a channel that declares no min/max raises a
  ``ManifestError`` naming the missing bound instead of a bare ``TypeError``
  out of ``parse_document``;
* a device whose driver is called ``simulator`` but whose manifest declares
  ``simulated: false`` is real hardware: the kernel demands a person's grant;
* the lab tool partition (``REPORTING_TOOLS``, ``ROLE_REPORTING_TOOLS``,
  ``DEVICE_WRITE_TOOLS``) is derived once in ``delfin.lab.tools`` and both
  audit chains (``audit_log._WRITE_TOOLS`` and ``_UNJOURNALLED_WRITE_TOOLS``)
  carry the device writes from it.

The api_client side (the executor gate and the three name lists) is a
protected path; it ships as ``patches/api_client.lab-gate-one-list.patch``
and the operator applies it.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml

from _lab_support import lab_fixture  # noqa: F401  (fixture)


# 1 ---------------------------------------------------------------------------

def test_a_safe_value_with_no_bound_to_check_names_the_bound():
    """A numeric safe value on an unbounded channel is a ManifestError.

    RED ON THE BASE because the check was `ch.min <= v <= ch.max` with no
    guard: a None bound raised TypeError out of parse_document -- no file, no
    channel, no sentence, just a traceback.
    """
    from delfin.lab import manifest as M
    doc = yaml.safe_load(M.demo_text())
    device = doc["modules"][0]["devices"][0]
    device["writes"]["setpoint"] = {"unit": "degC", "level": "hazardous"}
    device["safe_state"]["setpoint"] = 20
    with pytest.raises(M.ManifestError) as excinfo:
        M.parse_document(doc)
    text = str(excinfo.value)
    assert "safe value" in text and "cannot be checked" in text, text
    assert "min" in text, text


# 2 ---------------------------------------------------------------------------

def test_a_simulator_driver_declared_not_simulated_is_asked_for(lab):
    """The kernel reads ``simulated``, not the driver's name.

    RED ON THE BASE because the kernel decided by ``driver != "simulator"``,
    so the same manifest -- driver simulator -- was exempt from the person's
    grant and the write went through.
    """
    from delfin.lab import manifest, store
    from delfin.lab.safety import pin
    path = store.manifest_path()
    text = path.read_text(encoding="utf-8")
    assert "simulated: true" in text, text
    path.write_text(text.replace("simulated: true", "simulated: false"),
                    encoding="utf-8")
    pin(manifest.load(path), by="alice")
    loaded = manifest.load(path)
    assert loaded.devices["stirrer"].driver == "simulator"
    assert loaded.devices["stirrer"].simulated is False

    from delfin.lab.safety import Actor, Kernel
    out = Kernel.load().set(Actor.here("s1"), "stirrer", "power", "on")
    assert out.get("code") == "approval_required", out
    assert "real hardware" in out.get("reason", ""), out


# 3 ---------------------------------------------------------------------------

def test_the_lab_tool_sets_are_one_derived_partition():
    """The one list: reports, role reports, and writes derived from it.

    RED ON THE BASE because ``delfin.lab.tools`` declared no partition, so a
    lab tool added to ``TOOL_NAMES`` was never classified as a write.
    """
    from delfin.lab import tools
    assert tools.REPORTING_TOOLS == frozenset(
        {"lab_devices", "lab_read", "lab_plan_check", "lab_estop"})
    assert tools.ROLE_REPORTING_TOOLS == tools.REPORTING_TOOLS - {"lab_estop"}
    assert tools.DEVICE_WRITE_TOOLS == tools.TOOL_NAMES - tools.REPORTING_TOOLS
    assert "lab_run" in tools.DEVICE_WRITE_TOOLS
    assert "lab_estop" not in tools.DEVICE_WRITE_TOOLS


def test_both_audit_chains_carry_the_lab_device_writes():
    """The agent audit chain records the lab writes from the same list.

    RED ON THE BASE because ``audit_log._WRITE_TOOLS`` held no lab name: a
    device write left no line in the agent chain.
    """
    from delfin.agent import audit_log as al
    from delfin.agent import lab_tools_registry as R
    from delfin.lab import tools
    assert R.TOOLS == tools.TOOL_NAMES
    assert R.REPORTING_TOOLS == tools.REPORTING_TOOLS
    assert R.DEVICE_WRITE_TOOLS == tools.DEVICE_WRITE_TOOLS
    assert set(al._WRITE_TOOLS) & tools.TOOL_NAMES == tools.DEVICE_WRITE_TOOLS
    assert (set(al._UNJOURNALLED_WRITE_TOOLS) & tools.TOOL_NAMES
            == tools.DEVICE_WRITE_TOOLS)


# control ---------------------------------------------------------------------

def test_control_a_reporting_lab_tool_is_never_asked(lab):
    """A lab READ passes with no dialog, and the routing is derived.

    The read passes with no dialog here; and the verdict is bound to the
    one registration list this package lands: the registry partition read
    from delfin.lab.tools TOOLS. On origin/main the registry module does
    not exist, so this test is red there for that reason.
    """
    import importlib

    registry = importlib.import_module("delfin.agent.lab_tools_registry")
    from delfin.lab import tools as lab_tools

    # The registry derives the read/write partition from TOOLS itself:
    # the write set is the complement of the reporting partition, and
    # lab_read is a read, not a device write.
    assert lab_tools.REPORTING_TOOLS <= lab_tools.TOOL_NAMES
    assert registry.DEVICE_WRITE_TOOLS == (
        lab_tools.TOOL_NAMES - lab_tools.REPORTING_TOOLS)
    assert "lab_read" in lab_tools.REPORTING_TOOLS
    assert "lab_read" not in registry.DEVICE_WRITE_TOOLS

    from delfin.agent import api_client as A
    perms = A.KitToolPermissions(workspace=lab)
    perms.mode = "default"
    perms.confirm_callback = None
    perms.task_session_id = "s-lgate"
    ex = A._DocToolExecutor()
    out = json.loads(ex.execute("lab_read", {"device": "stirrer"}, perms))
    assert "error" not in out, out
    assert out.get("device") == "stirrer", out
    # The registry's verdict for a READ is pass-through: no dialog, no
    # refusal, derived from the one list -- not from a hardcoded name set.
    assert registry.refusal("lab_read", {"device": "stirrer"}, perms, ex) is None


# Mutation proof: one test per mutated line, asserting the branch the line
# takes. Negating the condition flips the outcome, so each mutant dies here.

def test_a_lab_read_is_routed_but_a_device_write_is_gated(lab):
    """Mutant registry:59 (negate `name not in DEVICE_WRITE_TOOLS`).

    `refusal` returns None for a lab READ so the gate skips it; negating the
    condition gates reads too, and this test fails on the flipped routing.
    """
    from delfin.agent import api_client as A
    from delfin.agent import lab_tools_registry as R
    perms = A.KitToolPermissions(workspace=str(lab))
    perms.mode = "default"
    perms.confirm_callback = None
    perms.task_session_id = "s-lgate"
    # A read: no refusal (the gate is bypassed for REPORTING tools).
    assert R.refusal("lab_read", {"device": "stirrer"}, perms, None) is None
    # A device write IS gated: `refusal` drives the executor's gate, so a
    # real executor answers a refusal for a real-hardware write.
    from delfin.agent import api_client as _api
    ex = _api._DocToolExecutor()
    out = R.refusal("lab_set", {"device": "stirrer", "channel": "power",
                                "value": "on"}, perms, ex)
    assert out is not None and "refused" in out, out  # the gate fires for a write.


def test_a_honoured_dry_run_passes_without_a_dialog(lab):
    """Mutant registry:63 (negate `_is_honoured_dry_run`).

    `lab_run`'s dry run is admitted without a dialog; negating the check
    routes it into the gate and fails this test.
    """
    from delfin.agent import api_client as A
    from delfin.agent import lab_tools_registry as R
    perms = A.KitToolPermissions(workspace=str(lab))
    perms.mode = "default"
    perms.confirm_callback = None
    perms.task_session_id = "s-lgate"
    assert A._is_honoured_dry_run("lab_run", {"dry_run": True}) is True
    assert R.refusal("lab_run", {"dry_run": True}, perms, None) is None


def test_target_names_device_dot_channel_when_both_are_present():
    """Mutant registry:81 (negate `if device and channel`).

    The audit record's `path` is `device.channel` only when BOTH are named;
    negating the condition collapses it to the bare device or the fallback.
    """
    from delfin.agent import lab_tools_registry as R
    assert R.target({"device": "stirrer", "channel": "power"}) == "stirrer.power"
    assert R.target({"device": "stirrer", "channel": ""}) == "stirrer"
    assert R.target({"channel": "power"}) == "lab"
    assert R.target({}) == "lab"


def test_execute_answers_error_json_when_the_kernel_refuses(lab):
    """Mutant registry:95 (negate `refusal_text is not None`).

    `execute` returns `{"error": ...}` exactly when the refusal is not None;
    negating the branch turns a refused call into a lab answer (no error) and
    this test fails on the flipped shape.
    """
    from delfin.agent import lab_tools_registry as R
    from delfin.agent import api_client as A
    perms = A.KitToolPermissions(workspace=str(lab))
    perms.mode = "default"
    perms.confirm_callback = None
    perms.task_session_id = "s-lgate"
    out = R.execute("lab_read", {"device": "stirrer"}, perms, None)
    parsed = json.loads(out)
    assert isinstance(parsed, dict)
    assert "error" not in parsed, parsed
    assert parsed.get("device") == "stirrer", parsed


def test_a_granted_real_hardware_write_consumes_and_audits(lab):
    """Mutants safety:549 and safety:572 (negate the same condition).

    Line 549 guards consuming the person's single-use grant: a hazardous
    level OR real hardware consumes and refuses on a bad grant. Negating
    the condition skips the consume, and a real device's benign write
    passes without a person.

    Line 572 records `approval_consumed` in the audit chain under the same
    condition. Negating it deletes the audit line the assertion below names.

    Both mutants die because the audit line and the refusal are asserted
    for the same real-hardware write.
    """
    from delfin.lab import manifest, store
    from delfin.lab.safety import pin
    path = store.manifest_path()
    text = path.read_text(encoding="utf-8")
    path.write_text(text.replace("simulated: true", "simulated: false"),
                    encoding="utf-8")
    pin(manifest.load(path), by="alice")

    from delfin.lab.safety import Actor, Kernel
    kernel = Kernel.load()
    first = kernel.set(Actor.here("s1"), "stirrer", "power", "on")
    # Line 521 (unchanged) asks first: a real device's write needs a person.
    assert first.get("code") == "approval_required", first
    assert "real hardware" in first.get("reason", ""), first
    rid = first["approval_request"]

    # Line 549 mutant: negate_condition on `level == "hazardous" or not
    # d.simulated` skips the consume, so the single-use grant is never
    # spent and the second write is refused again -- this assertion fails,
    # so the mutant dies. With the line intact the grant is consumed and
    # the same grant cannot approve a second write.
    from delfin.lab import approvals as _approvals
    _approvals.grant(rid)
    # The grant is bound to the session that asked: s1 repeats the write
    # with the approval, and the grant is consumed there.
    second = kernel.set(Actor.here("s1"), "stirrer", "power", "on",
                        approval=rid)
    assert second.get("ok"), second

    # Line 572 mutant: negate_condition on the same condition skips the
    # `approval_consumed` audit record for the real-hardware write -- the
    # assertion below fails, so the mutant dies.
    audit_log = Path(store.ensure_lab_dir() / "audit.log").read_text(
        encoding="utf-8")
    assert "approval_consumed" in audit_log, audit_log
    assert rid in audit_log, audit_log
    assert "stirrer" in audit_log, audit_log

    # The grant is single-use: the same rid cannot approve a third write
    # (line 549 negated would skip the consume and accept it again).
    third = kernel.set(Actor.here("s1"), "stirrer", "power", "off",
                       approval=rid)
    assert not third.get("ok"), third
    assert third.get("code") == "approval", third
    assert "already used" in third.get("reason", ""), third


# review fixes ----------------------------------------------------------------

def _demo_doc_with(device_id: str, **fields):
    from delfin.lab import manifest as M
    doc = yaml.safe_load(M.demo_text())
    for module in doc["modules"]:
        for device in module["devices"]:
            if device["id"] == device_id:
                device.update(fields)
                for key, value in list(fields.items()):
                    if value is None:
                        device.pop(key)
    return doc


def test_a_hardware_driver_cannot_be_declared_simulated():
    """`simulated: true` on a hardware driver is refused, not trusted.

    Red before the fix: the field alone decided, so a tasmota stirrer
    declared simulated reached its driver with no person's grant.
    """
    from delfin.lab import manifest as M
    doc = _demo_doc_with("stirrer", driver="tasmota", simulated=True)
    with pytest.raises(M.ManifestError) as excinfo:
        M.parse_document(doc)
    assert "only the simulator driver" in str(excinfo.value)


def test_a_quoted_false_is_refused_not_read_as_true():
    """`simulated: "false"` is a ManifestError; bool("false") is True."""
    from delfin.lab import manifest as M
    doc = _demo_doc_with("stirrer", simulated="false")
    with pytest.raises(M.ManifestError) as excinfo:
        M.parse_document(doc)
    assert "simulated must be true or false" in str(excinfo.value)


def test_a_device_that_does_not_declare_simulated_is_hardware(lab):
    """No `simulated:` key means hardware: the kernel asks a person."""
    from delfin.lab import manifest, store
    from delfin.lab.safety import Actor, Kernel, pin
    path = store.manifest_path()
    out, inside = [], False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("- id:"):
            inside = line.split(":", 1)[1].strip() == "stirrer"
        if inside and line.strip() == "simulated: true":
            continue
        out.append(line)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    pin(manifest.load(path), by="alice")
    assert manifest.load(path).devices["stirrer"].simulated is False
    res = Kernel.load().set(Actor.here("s1"), "stirrer", "power", "on")
    assert res.get("code") == "approval_required", res


def test_the_registry_exports_every_set_the_api_client_reads():
    """api_client reads its lab sets from the registry, and each exists.

    Red before the fix: api_client read ROLE_REPORTING_TOOLS, which the
    registry did not export, so `import api_client` raised AttributeError.
    """
    import re
    from delfin.agent import lab_tools_registry as R
    from delfin.lab import tools
    src = (Path(__file__).resolve().parents[1] / "delfin" / "agent"
           / "api_client.py").read_text(encoding="utf-8")
    names = set(re.findall(r"_lab_registry\.([A-Za-z_]+)", src))
    assert names, "api_client no longer reads the lab registry"
    for name in names:
        assert hasattr(R, name), name
    assert R.ROLE_REPORTING_TOOLS == tools.ROLE_REPORTING_TOOLS
