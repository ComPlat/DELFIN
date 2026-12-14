"""A lab driver declares itself once; every view follows.

Adding a driver used to mean editing three lists: the driver package's
REGISTRY, the manifest's DRIVERS_IMPLEMENTED and the device-watchdog
table. These tests declare a driver the NEW way -- one class carrying a
name and a watchdog note, passed to ``delfin.lab.drivers.register`` --
and show the declaration alone is enough: the driver appears in all
three views without any list being edited, the manifest accepts it, and a
conflicting declaration is refused.

RED ON THE BASE REVISION on purpose: ``delfin.lab.drivers.register``
does not exist there, so every test that declares a driver fails with
ImportError (imported INSIDE the test, so the module still collects and
the control test at the bottom -- which passes on both revisions --
still runs).
"""

from __future__ import annotations

import pytest

from delfin.lab import drivers as D
from delfin.lab import manifest as M
from delfin.lab.drivers.base import Driver, DriverCapabilities


class ProbePumpDriver(Driver):
    """A driver written the new way: nothing but the class declaration."""

    name = "probe_pump"
    capabilities = DriverCapabilities(device_watchdog=True, readback=True)
    watchdog_support = "yes: probe timer (test driver)"

    def read(self, device):
        return {}

    def write(self, device, channel, value):
        return "probe-1"


def _declare_probe():
    """Register the probe driver through the NEW seam. Importing
    ``register`` inside the call is what makes these tests red on the
    base revision instead of the whole module uncollectable."""
    from delfin.lab.drivers import register
    register(ProbePumpDriver)     # idempotent for the same class


def test_a_declared_driver_is_in_the_registry_make_can_build_it():
    _declare_probe()
    assert "probe_pump" in D.REGISTRY
    assert D.make("probe_pump").name == "probe_pump"


def test_a_declared_driver_is_in_the_drivers_the_manifest_accepts():
    _declare_probe()
    assert "probe_pump" in M.DRIVERS_IMPLEMENTED
    doc = {
        "lab_manifest": 1, "installation": "probe", "version": 1,
        "nodes": [{"id": "edge"}],
        "modules": [{"id": "m", "node": "edge", "devices": [{
            "id": "pump", "driver": "probe_pump", "model": "x",
            "address": {}, "reads": {}, "writes": {
                "power": {"states": ["on", "off"]}},
            "safe_state": {"power": "off"}}]}],
    }
    parsed = M.parse_document(doc)          # the manifest accepts the name
    assert parsed.devices["pump"].driver == "probe_pump"


def test_a_declared_driver_is_in_the_device_watchdog_table():
    _declare_probe()
    assert D.DEVICE_WATCHDOG_SUPPORT["probe_pump"] == \
        "yes: probe timer (test driver)"


def test_a_second_declaration_of_one_name_is_refused():
    _declare_probe()

    class Clashed(ProbePumpDriver):
        watchdog_support = "no: would overwrite the first"

    from delfin.lab.drivers import register
    with pytest.raises(RuntimeError, match="declared twice"):
        register(Clashed)
    # the first declaration still stands
    assert D.REGISTRY["probe_pump"] is ProbePumpDriver


def test_a_declaration_without_its_note_is_refused():
    class Noteless(Driver):
        name = "noteless_probe"

        def read(self, device):
            return {}

        def write(self, device, channel, value):
            return "n-1"

    from delfin.lab.drivers import register
    with pytest.raises(RuntimeError, match="watchdog_support"):
        register(Noteless)
    assert "noteless_probe" not in D.REGISTRY


# -- control: the shipped drivers satisfy all three views (both revisions) --
SHIPPED = {
    "simulator": "yes (deadline in the simulated device)",
    "shelly_rpc": "yes: Switch.Set toggle_after",
    "tasmota": "yes: PulseTime",
    "mqtt": "yes when the firmware has a timer",
    "gpiod": "no: a line keeps its value",
    "opcua_lads": "yes when the FunctionalUnit has a WatchdogTimeout",
}


def test_control_the_shipped_drivers_are_in_every_view():
    implemented_names = set(M.DRIVERS_IMPLEMENTED)
    watchdog = set(D.DEVICE_WATCHDOG_SUPPORT)
    for name, note_start in SHIPPED.items():
        assert name in implemented_names, f"{name} missing from manifest"
        assert name in watchdog, f"{name} missing from watchdog table"
        assert D.DEVICE_WATCHDOG_SUPPORT[name].startswith(note_start)
        D.make(name)                        # make() builds every shipped one
    for planned in ("home_assistant", "sila2"):
        assert planned in watchdog          # planned rows stay in the table
