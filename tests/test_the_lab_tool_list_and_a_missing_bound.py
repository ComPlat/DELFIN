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
    """A lab READ passes with no dialog, on both trees.

    Passes on the base and here: the new gate judges WRITES and did not turn
    the lab's own reads into dialogs.
    """
    from delfin.agent import api_client as A
    perms = A.KitToolPermissions(workspace=lab)
    perms.mode = "default"
    perms.confirm_callback = None
    perms.task_session_id = "s-lgate"
    ex = A._DocToolExecutor()
    out = json.loads(ex.execute("lab_read", {"device": "stirrer"}, perms))
    assert "error" not in out, out
    assert out.get("device") == "stirrer", out
