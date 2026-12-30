"""Every write to a device that is not the simulator needs a person's
single-use grant, whatever its level and whatever the permission mode;
the simulator keeps its own levels (decided with the maintainer,
2026-11-26: open slowly)."""
from __future__ import annotations

import pytest

from _lab_support import call, lab_fixture, sim  # noqa: F401  (fixture)


def _make_real(device: str) -> None:
    """Turn one demo device into hardware, declaring it so.

    The manifest's ``simulated:`` field is what the kernel reads, so
    flipping the driver alone would leave a device whose transport says
    ``tasmota`` while its declaration still says simulated -- exactly the
    confusion the field removes.
    """
    from delfin.lab import manifest, store
    from delfin.lab.safety import pin
    path = store.manifest_path()
    doc = manifest.load(path)
    text = path.read_text(encoding="utf-8")
    lines, out, inside = text.splitlines(), [], False
    for line in lines:
        if line.strip().startswith("- id:"):
            inside = line.split(":", 1)[1].strip() == device
        if inside and line.strip() == "driver: simulator":
            line = line.replace("driver: simulator", "driver: tasmota")
        elif inside and line.strip() == "simulated: true":
            line = line.replace("simulated: true", "simulated: false")
            inside = False
        out.append(line)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    pin(manifest.load(path), by="alice")
    real = manifest.load(path).devices[device]
    assert real.driver == "tasmota", doc
    assert real.simulated is False, doc


@pytest.mark.parametrize("mode", ["bypassPermissions", "default"])
def test_a_harmless_step_on_real_hardware_waits_for_a_person(lab, mode):
    _make_real("stirrer")
    out = call(lab, "lab_set", {"device": "stirrer", "channel": "power", "value": "on"}, mode=mode)
    assert out.get("code") == "approval_required", out
    assert "real hardware" in out.get("reason", ""), out


def test_the_simulator_keeps_its_own_levels(lab):
    out = call(lab, "lab_set", {"device": "stirrer", "channel": "power", "value": "on"})
    assert out.get("ok"), out
    assert sim("stirrer")["power"] == "on"


@pytest.mark.parametrize("mode", ["bypassPermissions", "default"])
def test_a_made_up_approval_does_not_open_real_hardware(lab, mode):
    """The grant is checked, not merely present: a string no person granted
    is refused before any driver is reached."""
    _make_real("stirrer")
    args = {"device": "stirrer", "channel": "power", "value": "on"}
    first = call(lab, "lab_set", args, mode=mode)
    assert first.get("code") == "approval_required", first
    for forged in ("yes", "lab-00000000", first["approval_request"]):
        out = call(lab, "lab_set", {**args, "approval": forged}, mode=mode)
        assert out.get("code") == "approval", (forged, out)


def test_a_real_hardware_grant_is_single_use(lab):
    """A granted write is consumed by the one call it was granted for; the
    same id a second time is a replay and is refused."""
    from delfin.lab import approvals
    _make_real("stirrer")
    args = {"device": "stirrer", "channel": "power", "value": "on"}
    first = call(lab, "lab_set", args)
    rid = first["approval_request"]
    approvals.grant(rid)
    call(lab, "lab_set", {**args, "approval": rid})   # consumes the grant
    from delfin.lab import store
    assert store.snapshot()["approvals"][rid]["status"] == "consumed"
