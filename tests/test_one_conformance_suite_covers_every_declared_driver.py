"""One conformance suite over every driver the declaration lists.

Adding a driver is one row in :data:`delfin.lab.drivers.declared.DECLARED`. This
suite walks that table, so a newly declared driver is exercised without editing
this file -- there is no second list of "drivers that have conformance tests".

The cases, per declared driver:

* **build**  -- the row's factory builds a ``Driver`` whose ``name`` and
  ``capabilities`` agree with the row.
* **read**   -- a reading for every channel the manifest declares as ``reads``.
* **write**  -- a write inside the manifest's envelope is accepted (a command
  id comes back) and the device reads back what was written.
* **bounds** -- a value outside the manifest's envelope is refused, and the
  device does not move.
* **refuse** -- an undeclared channel is refused.
* **close**  -- ``close()`` returns without raising.

Two facts made the bounds and refuse cases what they are, and both were
measured before this file was written:

* No driver checks ``min``/``max`` itself. The envelope is enforced by
  ``delfin.lab.safety.Kernel.set`` -> ``_normalise``, which refuses before a
  driver is ever called. The bounds case therefore drives the KERNEL -- the
  path a setpoint really takes -- with the driver under test installed as the
  kernel's driver. A driver-only assertion here would test nothing: it would
  stay green no matter what a driver did.
* ``mqtt`` has no undeclared-channel check: it publishes on a topic derived
  from the channel name and never consults ``device.channel()``. That is
  pre-existing behaviour and out of scope to change, so :data:`GAPS` records it
  and the refuse case asserts the gap still exists -- a driver that starts
  refusing makes the row stale and turns the case red, instead of the gap
  being hidden behind a skip.

The doubles are the ones the per-driver suites already use; this module imports
them rather than writing a second, weaker copy. Nothing here touches hardware
or a network.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from delfin.lab import manifest as _manifest

# The single declaration is new on this branch. On the base the module does
# not exist, and a module-level import kills COLLECTION there (pytest exit 4,
# no run at all) instead of failing the tests that need it. Import lazily so
# the suite always finishes: on the base the declaration tests fail red with
# that reason, and the conformance cases over the base's own drivers still run.
try:
    from delfin.lab.drivers import declared as _declared
except ImportError:
    _declared = None
from delfin.lab.drivers.base import Driver, DriverError


def _require_declaration():
    """Fail a test RED with its reason instead of dying in collection."""
    if _declared is None:
        pytest.fail("delfin.lab.drivers.declared does not exist on this tree: "
                    "adding a driver is not one row here, so this suite has "
                    "no declaration to walk (red on the base for that reason)")

_TESTS = Path(__file__).resolve().parent
if str(_TESTS) not in sys.path:
    sys.path.insert(0, str(_TESTS))


def _device(doc: dict) -> dict:
    """A one-device, one-module manifest holding ``doc``."""
    return {"lab_manifest": 1, "installation": "conformance", "version": 1,
            "nodes": [{"id": "edge"}],
            "modules": [{"id": "bench", "node": "edge", "min_level": "benign",
                         "devices": [doc]}]}


#: driver name -> the manifest document its conformance device is declared in.
DEVICES = {
    "simulator": _device({
        "id": "pump", "driver": "simulator", "model": "pump", "address": {},
        "stale_after_s": 5, "deadman_s": 30,
        "reads": {"power": {"states": ["on", "off"]}},
        "writes": {"power": {"states": ["on", "off"], "level": "benign"}},
        "safe_state": {"power": "off"}}),
    "shelly_rpc": _device({
        "id": "plug_shelly", "driver": "shelly_rpc",
        "model": "shelly_plus_plug_s",
        "address": {"host": "192.0.2.10", "slot": 0,
                    "secret_ref": "cred:plug-shelly"},
        "stale_after_s": 5, "deadman_s": 30,
        "reads": {"output": {"states": ["on", "off"]},
                  "apower": {"unit": "W"}},
        "writes": {"power": {"states": ["on", "off"], "level": "benign",
                             "readback": "output"}},
        "safe_state": {"power": "off"}, "device_watchdog": True}),
    "tasmota": _device({
        "id": "plug_tasmota", "driver": "tasmota", "model": "tasmota_plug",
        "address": {"host": "192.0.2.11", "secret_ref": "cred:plug-tasmota"},
        "stale_after_s": 5, "deadman_s": 30,
        "reads": {"power": {"states": ["on", "off"]}},
        "writes": {"power": {"states": ["on", "off"], "level": "benign"}},
        "safe_state": {"power": "off"}, "device_watchdog": True}),
    "mqtt": _device({
        "id": "relay1", "driver": "mqtt", "model": "generic-relay",
        "address": {"host": "192.0.2.50", "port": 8883,
                    "topic_base": "lab/relay1", "secret_ref": "cred:mqtt_1"},
        "stale_after_s": 5, "deadman_s": 30,
        "reads": {"power": {"states": ["on", "off"]}},
        "writes": {"power": {"states": ["on", "off"], "level": "benign"}},
        "safe_state": {"power": "off"}}),
    "opcua_lads": _device({
        "id": "pump", "driver": "opcua_lads", "model": "pump",
        "address": {"endpoint": "opc.tcp://127.0.0.1:4840",
                    "security": "SignAndEncrypt", "timeout_s": 1.0,
                    "secret_ref": "cred:opcua_test"},
        "stale_after_s": 30, "deadman_s": 60,
        "reads": {"flow": {"unit": "mL/min"}},
        "writes": {"flow": {"unit": "mL/min", "min": 0, "max": 10,
                            "max_step": 5, "tolerance": 1e-6}},
        "safe_state": {"flow": 0}}),
    "gpiod": _device({
        "id": "heater", "driver": "gpiod", "model": "relay",
        "address": {"chip_label": "pinctrl-rp1", "power": 17,
                    "power_active_low": True},
        "stale_after_s": 5, "deadman_s": 15,
        "reads": {"power": {"states": ["on", "off"]}},
        "writes": {"power": {"states": ["on", "off"], "level": "benign"}},
        "safe_state": {"power": "off"}}),
}

#: A value INSIDE the declared envelope, and the channel it is written on.
WRITES = {
    "simulator": ("power", "on"),
    "shelly_rpc": ("power", "on"),
    "tasmota": ("power", "on"),
    "mqtt": ("power", "on"),
    "opcua_lads": ("flow", 5.0),
    "gpiod": ("power", "on"),
}

#: A state value OUTSIDE a two-state channel's domain: the set of states IS the
#: domain, so "sideways" is out of bounds exactly as 40 mL/min is for a 0..10
#: range. Written straight to the DRIVER, so the DRIVER's own check refuses.
#: Measured: these three check it; the others do not (see :data:`DOMAIN_GAPS`).
DRIVER_REFUSES = {
    "shelly_rpc": ("power", "sideways"),
    "tasmota": ("power", "sideways"),
    "gpiod": ("power", "sideways"),
}

#: Drivers that do NOT enforce a value's domain at the driver layer, with the
#: measured reason and the probe that shows it: ``(reason, channel, value)``.
#: The case asserts the gap is still there, so a change is reported.
DOMAIN_GAPS = {
    "simulator": ("write() refuses an undeclared CHANNEL but stores any value "
                  "on a declared one (delfin/lab/drivers/simulator.py, "
                  "write())", "power", "sideways"),
    "mqtt": ("no channel or value check: the payload is published on a topic "
             "built from the channel name (delfin/lab/drivers/mqtt.py, "
             "write())", "power", "sideways"),
    "opcua_lads": ("no range check: the value goes straight to the transport, "
                   "so 40 mL/min on a channel declared 0..10 is accepted "
                   "(delfin/lab/drivers/opcua_lads.py, write())",
                   "flow", 40.0),
}

#: A numeric value outside the declared range, written through the KERNEL (the
#: layer that enforces min/max -- no driver checks its own range).
KERNEL_REFUSES = {
    "opcua_lads": ("flow", 40.0, "mL/min", "out_of_range"),   # min 0, max 10
}

#: What a driver honestly does NOT check, and why. The refuse case asserts the
#: gap rather than skipping past it, so a change is reported, not hidden.
GAPS = {
    "mqtt": ("the driver publishes on a topic derived from the channel name and "
             "never consults device.channel(), so an undeclared channel is not "
             "refused at driver level (delfin/lab/drivers/mqtt.py, write())"),
}


# --------------------------------------------------------------------------- #
# Builders: the existing doubles, imported, never duplicated.
# --------------------------------------------------------------------------- #
def _simulator():
    from delfin.lab.drivers.simulator import SimulatorDriver
    return SimulatorDriver(clock=lambda: 1000.0)


def _gpiod():
    import test_lab_drivers_gpio as gpio_double
    import delfin.lab.drivers.gpio as _gpio
    gpio_double._install_fake_gpiod()
    _gpio.iglob = lambda pattern: ["/dev/gpiochip0"]
    from delfin.lab.drivers.gpio import GpioDriver
    return GpioDriver(chip_label="pinctrl-rp1", device_dir="/dev",
                      timeout_s=0.5, clock=lambda: 1000.0)


def _mqtt():
    import test_drivers_mqtt as mqtt_double
    from delfin.lab.drivers.mqtt import MqttDriver
    clock = mqtt_double._Clock()
    broker = mqtt_double.FakeBroker(clock)
    # An MQTT read IS the device's retained state message, and there is none
    # until the device has reported once. Seed the safe value it reports.
    broker.publish("lab/relay1/cmd/power", "off")
    return MqttDriver(clock=clock, transport=broker)


def _opcua():
    import test_lab_opcua_lads as opcua_double
    from delfin.lab.drivers.opcua_lads import OpcUaLadsDriver
    return OpcUaLadsDriver(transport=opcua_double.FakeOpcUaServer(),
                           clock=lambda: 1000.0)


def _plug_double():
    """The Shelly/Tasmota HTTP double, wired into the module's transport hook."""
    import test_lab_shelly_tasmota_driver as plug_double
    import delfin.lab.drivers.shelly_tasmota as _st
    transport = plug_double.FakeTransport()
    transport.fake.credential = (plug_double.SHELLY_USER,
                                 plug_double.SHELLY_PASS)
    transport.fake.scheme = "Digest"
    transport.fake.tasmota_credential = (plug_double.TASMOTA_USER,
                                         plug_double.TASMOTA_PASS)
    _st.TRANSPORT = transport
    return plug_double


def _shelly():
    _plug_double()
    from delfin.lab.drivers.shelly_tasmota import ShellyDriver
    return ShellyDriver(clock=lambda: 1000.0)


def _tasmota():
    _plug_double()
    from delfin.lab.drivers.shelly_tasmota import TasmotaDriver
    return TasmotaDriver(clock=lambda: 1000.0)


BUILDERS = {
    "simulator": _simulator,
    "shelly_rpc": _shelly,
    "tasmota": _tasmota,
    "mqtt": _mqtt,
    "opcua_lads": _opcua,
    "gpiod": _gpiod,
}


@pytest.fixture(name="lab_env")
def lab_env_fixture(tmp_path, monkeypatch):
    """A scratch HOME and lab dir, so no driver touches this installation."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "conformance")
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.delenv("DELFIN_LAB_MANIFEST", raising=False)
    # The builders below swap module-level hooks (gpio's iglob, the plug
    # driver's TRANSPORT); register their originals so each is restored
    # after the test instead of leaking into the rest of the session.
    import delfin.lab.drivers.gpio as _gpio
    import delfin.lab.drivers.shelly_tasmota as _st
    monkeypatch.setattr(_gpio, "iglob", _gpio.iglob)
    monkeypatch.setattr(_st, "TRANSPORT", _st.TRANSPORT)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    return tmp_path


def _seed_credentials():
    """The plug double only accepts these; a real run resolves them by ref."""
    import test_lab_shelly_tasmota_driver as plug_double
    from delfin.agent import credentials as _cred
    _cred.set_credential("plug-shelly",
                         f"{plug_double.SHELLY_USER}:{plug_double.SHELLY_PASS}",
                         store="file")
    _cred.set_credential("plug-tasmota",
                         f"{plug_double.TASMOTA_USER}:{plug_double.TASMOTA_PASS}",
                         store="file")


def _pin_manifest(doc: dict):
    """Write ``doc`` as this installation's manifest and pin it."""
    import yaml
    from delfin.lab import store
    from delfin.lab.safety import pin
    path = store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(doc), encoding="utf-8")
    loaded = _manifest.load(path)
    pin(loaded, by="conformance")
    return loaded


def _device_for(name: str):
    """``(device, driver)`` for one declaration, built against its double."""
    if name in ("shelly_rpc", "tasmota"):
        _seed_credentials()
    loaded = _pin_manifest(DEVICES[name])
    device = loaded.devices[next(iter(loaded.devices))]
    return device, BUILDERS[name]()


#: The names the suite runs over, read from the single declaration. Empty on
#: the base, where there is no declaration; the per-driver cases then cannot be
#: parametrised, and test_the_single_declaration_exists reports the gap.
IMPLEMENTED_NAMES = (_declared.implemented() if _declared is not None else ())

#: Test function name -> the drivers it is parametrised over. Derived from the
#: declaration, so every new driver lands in every case it can support, and
#: generated only for the drivers that have the property, so none is skipped.
CASES = {
    "test_build": IMPLEMENTED_NAMES,
    "test_read": IMPLEMENTED_NAMES,
    "test_write_inside_the_envelope_is_accepted": IMPLEMENTED_NAMES,
    "test_an_undeclared_channel_is_refused": IMPLEMENTED_NAMES,
    "test_close": IMPLEMENTED_NAMES,
    # Only the drivers that check a channel domain of their own.
    "test_the_driver_refuses_a_value_outside_the_channels_domain":
        tuple(DRIVER_REFUSES),
    # Only the drivers measured NOT to check one, where the gap is asserted.
    "test_the_domain_gap_is_still_the_one_measured": tuple(DOMAIN_GAPS),
    # Only the drivers with a numeric envelope the kernel enforces.
    "test_the_kernel_refuses_a_value_outside_the_declared_range":
        tuple(KERNEL_REFUSES),
}


def pytest_generate_tests(metafunc):
    """Parametrise each case over exactly the drivers it applies to.

    The declaration and the tables are read at collection time, so a driver
    added to the table is picked up here without editing this file -- and no
    case skips, because it is generated only for drivers that have the
    property it tests.
    """
    case = metafunc.function.__name__
    if "driver_name" in metafunc.fixturenames and case in CASES:
        # An empty case table (the base: no declaration) is not parametrised --
        # pytest refuses an empty parameter set, which would be exit 4 again.
        if CASES[case]:
            metafunc.parametrize("driver_name", CASES[case])
    elif "driver_name" in metafunc.fixturenames:
        raise AssertionError(
            f"{case} takes driver_name but is not in CASES; every case that "
            "runs per driver must say which drivers it runs over")


# --------------------------------------------------------------------------- #
# The declaration and the derived views
# --------------------------------------------------------------------------- #
def test_every_declared_driver_has_a_conformance_case():
    """A declared driver nobody exercises would be the old bug, one file over."""
    missing = [n for n in IMPLEMENTED_NAMES
               if n not in DEVICES or n not in BUILDERS or n not in WRITES]
    assert missing == [], f"declared drivers with no conformance case: {missing}"


def test_every_declared_driver_is_classified_for_its_domain_check():
    """Every driver is in exactly one of the two domain tables.

    A driver in neither is a driver whose domain behaviour nobody measured --
    the state a new driver would land in if these tables were not checked.
    """
    both = sorted(set(DRIVER_REFUSES) & set(DOMAIN_GAPS))
    neither = sorted(set(IMPLEMENTED_NAMES)
                     - set(DRIVER_REFUSES) - set(DOMAIN_GAPS))
    assert both == [], f"drivers in both domain tables: {both}"
    assert neither == [], f"drivers with no measured domain behaviour: {neither}"


def test_the_case_tables_name_only_declared_drivers():
    """Every table the cases parametrise from names a declared driver.

    A table entry for a driver that is not declared is stale data for a case
    that no longer runs; it would silently stop protecting anything.
    """
    declared = set(_declared.names())
    for label, table in (("DEVICES", DEVICES), ("BUILDERS", BUILDERS),
                         ("WRITES", WRITES),
                         ("DRIVER_REFUSES", DRIVER_REFUSES),
                         ("DOMAIN_GAPS", DOMAIN_GAPS),
                         ("KERNEL_REFUSES", KERNEL_REFUSES),
                         ("GAPS", GAPS)):
        extra = sorted(set(table) - declared)
        assert extra == [], f"{label} names undeclared drivers: {extra}"


def test_no_conformance_case_names_an_undeclared_driver():
    """The reverse: a case for a name the table does not list is stale."""
    stale = sorted(set(DEVICES) - set(_declared.names()))
    assert stale == [], f"conformance cases for undeclared drivers: {stale}"


def test_every_view_reports_exactly_the_declaration():
    """The three views agree with the table, name for name and in order.

    Read from the real tables the kernel and the manifest use, not a copy.
    """
    from delfin.lab import drivers as _pkg
    implemented = _declared.implemented()
    assert tuple(_pkg.REGISTRY) == implemented, "REGISTRY is not derived"
    assert tuple(_manifest.DRIVERS_IMPLEMENTED) == implemented
    assert tuple(_manifest.DRIVERS_PLANNED) == _declared.planned()
    assert set(_pkg.DEVICE_WATCHDOG_SUPPORT) == set(_declared.names())
    for name in _declared.planned():
        assert name not in _pkg.REGISTRY, f"{name} is planned but buildable"


def test_no_view_module_spells_a_driver_name_itself():
    """The views are computed, not a second hand-kept list.

    The one-row test below re-derives each view by hand, so it cannot see
    a view module that went back to a literal tuple with the same names.
    This reads the two view modules' string constants: none may be a
    declared driver name.
    """
    import ast
    root = Path(__file__).resolve().parents[1] / "delfin" / "lab"
    declared = set(_declared.names())
    for rel in ("manifest.py", "drivers/__init__.py"):
        tree = ast.parse((root / rel).read_text(encoding="utf-8"))
        spelled = sorted({n.value for n in ast.walk(tree)
                          if isinstance(n, ast.Constant)
                          and isinstance(n.value, str)
                          and n.value in declared})
        assert spelled == [], f"{rel} spells driver names itself: {spelled}"


def test_a_driver_added_by_one_row_appears_in_all_three_views(monkeypatch):
    """The acceptance claim, driven the way an author adds a driver.

    One row is appended to the declaration; every view and the manifest's own
    validation are then re-read. RED on the base: there is no single table to
    append to there, so the three lists cannot be changed by one edit at all.
    """
    from delfin.lab import drivers as _pkg

    added = _declared.DriverDeclaration(
        name="bench_probe", status=_declared.IMPLEMENTED,
        module=".simulator", factory="SimulatorDriver",
        device_watchdog="yes (a bench probe with a device-side deadline)")
    monkeypatch.setattr(_declared, "DECLARED", _declared.DECLARED + (added,))
    monkeypatch.setattr(_pkg, "REGISTRY", _declared.factories())
    monkeypatch.setattr(_pkg, "DEVICE_WATCHDOG_SUPPORT",
                        _declared.watchdog_support())
    monkeypatch.setattr(_manifest, "DRIVERS_IMPLEMENTED",
                        _declared.implemented())
    monkeypatch.setattr(_manifest, "DRIVERS_PLANNED", _declared.planned())

    # 1. the registry
    assert "bench_probe" in _pkg.REGISTRY
    assert type(_pkg.REGISTRY["bench_probe"]()).__name__ == "SimulatorDriver"
    # 2. the manifest's implemented list -- and its validation accepting it
    assert "bench_probe" in _manifest.DRIVERS_IMPLEMENTED
    doc = _device({"id": "probe", "driver": "bench_probe",
                   "model": "pump", "address": {}, "deadman_s": 30,
                   "reads": {"power": {"states": ["on", "off"]}},
                   "writes": {"power": {"states": ["on", "off"],
                                        "level": "benign"}},
                   "safe_state": {"power": "off"}})
    assert "probe" in _manifest.parse_document(doc).devices
    # 3. the watchdog table the operator reads
    assert "bench_probe" in _pkg.DEVICE_WATCHDOG_SUPPORT
    # and the suite's own parametrisation picks it up from the table
    assert "bench_probe" in _declared.names()


def test_a_planned_row_cannot_carry_a_module():
    """A name with no code behind it must not be importable.

    Kills the drop-raise mutants of ``__post_init__``'s remaining checks:
    an IMPLEMENTED row with no module/factory, and a planned row with one.
    """
    with pytest.raises(ValueError):
        _declared.DriverDeclaration(name="ghost", status=_declared.PLANNED,
                                device_watchdog="no (planned)",
                                    module=".simulator",
                                    factory="SimulatorDriver")
    with pytest.raises(ValueError):
        _declared.DriverDeclaration(name="ghost", status=_declared.IMPLEMENTED,
                                    device_watchdog="no (planned)")


def test_the_registry_refuses_an_unknown_driver():
    """``drivers.make`` refuses a name with no registry entry.

    Kills the negate_condition mutant of ``make``'s guard
    (delfin/lab/drivers/__init__.py:28, ``if factory is None``): if the guard
    flips, ``None`` is accepted as a builder -- or a known driver refused --
    and this test fails on the branch.
    """
    from delfin.lab import drivers as _pkg
    with pytest.raises(DriverError, match="no driver"):
        _pkg.make("bench_probe_never_declared")


def test_a_planned_row_cannot_be_built():
    """``build()`` refuses a planned row: no code behind the name.

    Kills the drop-raise mutant of ``DriverDeclaration.build``
    (delfin/lab/drivers/declared.py:64): without the check, ``build`` would
    import ``None`` for a planned row -- or worse, construct it if a module
    were ever named -- instead of refusing.
    """
    _require_declaration()
    row = _declared.DriverDeclaration(name="ghost", status=_declared.PLANNED,
                              device_watchdog="no (planned)")
    with pytest.raises(ValueError, match="planned|not"):
        row.build()


def test_a_row_with_a_bad_status_is_refused():
    """Status validation refuses anything but the two declared values.

    Kills the drop-raise mutant of ``__post_init__``'s status check
    (delfin/lab/drivers/declared.py:50): without it, "experimental" or any
    free string becomes a row status and the manifest's split between
    implemented and planned loses its meaning.
    """
    _require_declaration()
    with pytest.raises(ValueError, match="status"):
        _declared.DriverDeclaration(name="ghost2", status="experimental",
                              device_watchdog="no")


def test_a_planned_driver_is_refused_by_the_manifest():
    """A planned name is refused with the reason, not accepted silently."""
    for name in _declared.planned():
        doc = _device({"id": "ghost", "driver": name, "model": "x",
                       "address": {}, "deadman_s": 30,
                       "reads": {"power": {"states": ["on", "off"]}},
                       "writes": {"power": {"states": ["on", "off"],
                                            "level": "benign"}},
                       "safe_state": {"power": "off"}})
        with pytest.raises(_manifest.ManifestError) as err:
            _manifest.parse_document(doc)
        assert "planned" in str(err.value), name


# --------------------------------------------------------------------------- #
# The conformance cases, per declared driver
# --------------------------------------------------------------------------- #
def test_build(lab_env, driver_name):
    """The row's factory builds a Driver whose identity matches the row."""
    device, driver = _device_for(driver_name)
    row = _declared.by_name(driver_name)
    assert isinstance(driver, Driver), (driver_name, type(driver))
    assert driver.name == device.driver == row.name
    # The row's own module/factory names the class the double built: a row
    # pointing at the wrong module or class is caught here, not at first use.
    from importlib import import_module
    module = import_module(row.module, _declared.__package__)
    assert getattr(module, row.factory) is type(driver), (driver_name, row)
    assert isinstance(driver.capabilities.device_watchdog, bool)


def test_read(lab_env, driver_name):
    """A reading for every channel the manifest declares as ``reads``."""
    device, driver = _device_for(driver_name)
    got = driver.read(device)
    assert set(device.reads) <= set(got), (driver_name, sorted(got))
    for channel, reading in got.items():
        assert hasattr(reading, "value"), (channel, reading)
        assert float(reading.ts) == float(reading.ts)      # not NaN


def test_write_inside_the_envelope_is_accepted(lab_env, driver_name):
    """A write the manifest allows returns a command id and reads back."""
    device, driver = _device_for(driver_name)
    channel, value = WRITES[driver_name]
    command = driver.write(device, channel, value)
    assert isinstance(command, str) and command, (driver_name, command)
    readback = getattr(device.writes[channel], "readback", None) or channel
    assert driver.read(device)[readback].value == value, driver_name


def test_the_driver_refuses_a_value_outside_the_channels_domain(lab_env,
                                                              driver_name):
    """The DRIVER itself refuses a value the channel does not admit.

    Only the drivers that check their own channel domain appear here (the
    table says which); the mutant that removes such a check is what this case
    exists to catch. ``mqtt`` is absent because it has no such check -- see
    :data:`GAPS`.
    """
    if driver_name not in DRIVER_REFUSES:
        raise AssertionError(
            f"{driver_name} was parametrised into the domain case but names no "
            "domain value; add it to DRIVER_REFUSES")
    channel, value = DRIVER_REFUSES[driver_name]
    device, driver = _device_for(driver_name)
    # shelly_rpc reads its state back on the channel it declares in `readback`
    readback = getattr(device.writes[channel], "readback", None) or channel
    before = driver.read(device)[readback].value
    with pytest.raises(DriverError):
        driver.write(device, channel, value)
    assert driver.read(device)[readback].value == before, driver_name


def test_the_domain_gap_is_still_the_one_measured(lab_env, driver_name):
    """A driver named in :data:`DOMAIN_GAPS` still accepts an out-of-domain value.

    Asserted, not skipped: the day the driver starts refusing, this fails and
    the row is removed -- so the documented gap cannot silently become a
    stale claim.
    """
    if driver_name not in DOMAIN_GAPS:
        raise AssertionError(
            f"{driver_name} was parametrised into the gap case but is not in "
            "DOMAIN_GAPS")
    device, driver = _device_for(driver_name)
    _reason, channel, value = DOMAIN_GAPS[driver_name]
    driver.write(device, channel, value)      # no refusal: the gap, measured


def test_the_kernel_refuses_a_value_outside_the_declared_range(lab_env,
                                                              driver_name,
                                                              monkeypatch):
    """A setpoint outside ``min``/``max`` is refused and the device holds.

    Driven through ``Kernel.set``: no driver checks its own numeric range, the
    kernel does in ``_normalise``, so a driver-only assertion here would be
    green whatever the driver did. The driver under test is installed as the
    kernel's own, so the refusal is measured with the real device under it.
    """
    if driver_name not in KERNEL_REFUSES:
        raise AssertionError(
            f"{driver_name} was parametrised into the range case but names no "
            "out-of-range value; add it to KERNEL_REFUSES")
    channel, value, unit, code = KERNEL_REFUSES[driver_name]
    device, driver = _device_for(driver_name)
    from delfin.lab.drivers import REGISTRY
    monkeypatch.setitem(REGISTRY, driver_name, lambda: driver)
    from delfin.lab.safety import Actor, Kernel
    kernel = Kernel.load(clock=lambda: 1000.0)
    before = driver.read(device)[channel].value

    out = kernel.set(Actor.here("conf-1", person="conformance"),
                     device.id, channel, value, unit)

    assert out.get("ok") is not True, out
    assert out.get("code") == code, out
    assert driver.read(device)[channel].value == before, driver_name


def test_an_undeclared_channel_is_refused(lab_env, driver_name):
    """An undeclared channel is refused -- or is the gap :data:`GAPS` names."""
    device, driver = _device_for(driver_name)
    if driver_name in GAPS:
        # Asserted, not skipped: the day a driver starts refusing, this fails
        # and the GAPS row is removed instead of a gap being quietly kept.
        driver.write(device, "not_a_channel", "on")
        return
    with pytest.raises(DriverError):
        driver.write(device, "not_a_channel", "on")


def test_close(lab_env, driver_name):
    """``close()`` returns without raising (no handle outlives the test)."""
    device, driver = _device_for(driver_name)
    if hasattr(driver, "close"):
        assert driver.close() is None
