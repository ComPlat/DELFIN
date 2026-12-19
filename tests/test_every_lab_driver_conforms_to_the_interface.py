"""One conformance suite over every driver the registry lists.

The driver interface (delfin/lab/drivers/base.py) promises: reach the
device on first use, ``read`` the device's own values, ``write`` inside
the manifest's bounds, REFUSE or fail when a value is outside them, and
``close`` cleanly. Each driver had its own bespoke tests; nothing checked
that every registered driver answers the same five questions the same
way. This suite asks them, once per driver.

Writes go through the real tool path a model's call takes
(``_lab_support.call`` -> ``_DocToolExecutor`` -> ``Kernel.set``), so the
system-level refusal of an out-of-bounds value is measured end to end,
and each driver's OWN bound check is measured by driving the driver
directly with a value the kernel would never send -- that direct case is
what a mutant that deletes a driver's bound check turns red.

No network, no hardware: each driver runs against the same in-process
fake its own suite uses, imported from there (one fake per mechanism).
Every driver gets a pump with a numeric channel (0..10 mL/min) and a
state channel (on/off), so "refuse out of bounds" is the same question for
all of them.

This suite PASSES on the base revision and on the branch: it pins the
existing behaviour while the registration lists collapse into one
declaration per driver. Delete a driver's bound check and the refuse test
for that driver goes red -- that is the mutant it is built to catch.
"""

from __future__ import annotations

import pytest

import _lab_support as L
from _lab_support import lab_fixture  # noqa: F401  (registers the lab fixture)
from delfin.lab import manifest as M
from delfin.lab.drivers import REGISTRY, make
from delfin.lab.drivers.base import DriverError

try:
    from delfin.lab.drivers import implemented as _impl
except ImportError:      # base revision: the manifest list is the same set
    _impl = lambda: M.DRIVERS_IMPLEMENTED  # noqa: E731


def implemented():
    return list(_impl())

FLOW = {"unit": "mL/min", "min": 0, "max": 10, "level": "benign",
        "tolerance": 0.05}
POWER = {"states": ["on", "off"], "level": "benign"}

#: per driver: the channels that driver can drive at all (measured on the
#: base revision's driver code -- the kernel is the bounds gate for every
#: driver; the flags say which drivers ALSO refuse out of bounds at the
#: driver level, which is the line the mutant test deletes).
SPEC = {
    "simulator":  {"kind": "pump", "writes": {"flow": FLOW, "power": POWER},
                   "reads": {"flow": {"unit": "mL/min"}},
                   "safe": {"flow": 0, "power": "off"},
                   "in": ("flow", 4.0), "out": ("flow", 11.0),
                   "out_code": "out_of_range", "read_ch": "flow",
                   "self_bound": False},
    "mqtt":       {"kind": "relay", "writes": {"flow": FLOW, "power": POWER},
                   "reads": {"flow": {"unit": "mL/min"}},
                   "safe": {"flow": 0, "power": "off"},
                   "in": ("flow", 4.0), "out": ("flow", 11.0),
                   "out_code": "out_of_range", "read_ch": "flow",
                   "self_bound": False},
    "opcua_lads": {"kind": "pump", "writes": {"flow": FLOW},
                   "reads": {"flow": {"unit": "mL/min"}},
                   "safe": {"flow": 0},
                   "in": ("flow", 4.0), "out": ("flow", 11.0),
                   "out_code": "out_of_range", "read_ch": "flow",
                   "self_bound": False},
    "shelly_rpc": {"kind": "plug", "writes": {"power": dict(POWER, readback="output")},
                   "reads": {"output": {"states": ["on", "off"]}},
                   "safe": {"power": "off"},
                   "in": ("power", "on"), "out": ("power", "purple"),
                   "out_code": "bad_state", "read_ch": "output",
                   "self_bound": True},
    "tasmota":    {"kind": "plug", "writes": {"power": POWER},
                   "reads": {"power": {"states": ["on", "off"]}},
                   "safe": {"power": "off"},
                   "in": ("power", "on"), "out": ("power", "purple"),
                   "out_code": "bad_state", "read_ch": "power",
                   "self_bound": True},
    "gpiod":      {"kind": "relay", "writes": {"power": POWER},
                   "reads": {}, "safe": {"power": "off"},
                   "in": ("power", "on"), "out": ("power", "purple"),
                   "out_code": "bad_state", "read_ch": "power",
                   "self_bound": True},
}


def _address(drv: str) -> dict:
    if drv == "mqtt":
        return {"host": "192.0.2.50", "port": 8883, "topic_base": "lab/pump",
                "settle_s": 0.0}
    if drv in ("shelly_rpc", "tasmota"):
        return {"host": "192.0.2.10", "port": 80, "slot": 0}
    if drv == "opcua_lads":
        return {"endpoint": "opc.tcp://127.0.0.1:4840",
                "security": "SignAndEncrypt", "timeout_s": 1.0,
                "functional_unit": "pump"}
    if drv == "gpiod":
        return {"power": 17}
    return {}


def _manifest_doc(drv: str) -> dict:
    spec = SPEC[drv]
    return {
        "lab_manifest": 1, "installation": "conform-lab", "version": 1,
        "nodes": [{"id": "edge"}],
        "modules": [{"id": "bench", "node": "edge", "devices": [{
            "id": "pump", "driver": drv, "model": spec["kind"],
            "address": _address(drv),
            "reads": spec["reads"], "writes": spec["writes"],
            "safe_state": spec["safe"],
            "stale_after_s": 3600.0, "deadman_s": 30.0}]}],
    }


# -- per-driver fake backends (the fakes the driver suites already trust) --
def _fake_mqtt(monkeypatch):
    import time

    from test_drivers_mqtt import FakeBroker
    import delfin.lab.drivers.mqtt as mqtt

    fake = FakeBroker(time.time)
    monkeypatch.setattr(mqtt, "broker_factory", lambda device, **kw: fake)
    fake.publish("lab/pump/cmd/flow", "0")
    fake.publish("lab/pump/cmd/power", "off")
    return fake


def _fake_plug(monkeypatch):
    from test_lab_shelly_tasmota_driver import FakeTransport
    import delfin.lab.drivers.shelly_tasmota as st

    transport = FakeTransport()          # credential None: no auth asked
    monkeypatch.setattr(st, "TRANSPORT", transport)
    return transport


def _fake_opcua(monkeypatch):
    from test_lab_opcua_lads import FakeOpcUaServer
    from delfin.lab.drivers.opcua_lads import OpcUaLadsDriver

    server = FakeOpcUaServer()
    monkeypatch.setitem(REGISTRY, "opcua_lads",
                        lambda: OpcUaLadsDriver(transport=server))
    return server


def _fake_gpio(monkeypatch):
    import sys

    from test_lab_drivers_gpio import _FakeGpiod
    import delfin.lab.drivers.gpio as gpio

    _FakeGpiod.clear()
    monkeypatch.setitem(sys.modules, "gpiod", _FakeGpiod)
    monkeypatch.setattr(gpio, "iglob", lambda pattern: ["/dev/gpiochip0"])
    return _FakeGpiod


_FAKE = {"simulator": lambda mp: None, "mqtt": _fake_mqtt,
         "shelly_rpc": _fake_plug, "tasmota": _fake_plug,
         "opcua_lads": _fake_opcua, "gpiod": _fake_gpio}


@pytest.fixture(name="conf")
def conf_fixture(request, lab, monkeypatch):   # noqa: F811 (lab: _lab_support)
    """The driver under test wired to its fake; manifest pinned."""
    drv = request.param
    import yaml

    from delfin.lab import manifest, store
    from delfin.lab.safety import pin

    _FAKE[drv](monkeypatch)
    path = store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(_manifest_doc(drv)), encoding="utf-8")
    pinned = manifest.load(path)
    pin(pinned, by="alice")
    return drv, lab, pinned


def _set_args(channel: str, value) -> dict:
    """One lab_set argument set; a numeric channel needs its unit, the
    kernel refuses a unitless setpoint on a channel that declares one."""
    args = {"device": "pump", "channel": channel, "value": value}
    if isinstance(value, (int, float)):
        args["unit"] = "mL/min"
    return args


def _set_ok(drv: str, lab, channel: str, value) -> dict:
    """One accepted write through the real tool path (a grant first for
    every driver that is not the simulator)."""
    args = _set_args(channel, value)
    if drv == "simulator":
        out = L.call(lab, "lab_set", args)
    else:
        out = L.approve_and_set(lab, args)
    assert out.get("ok"), out
    return out


@pytest.mark.parametrize("conf", implemented(), indirect=True,
                         ids=list(implemented()))
def test_make_and_kernel_read_reach_the_device(conf):
    """connect + read: make() builds it; the kernel reads real values."""
    drv, lab, _ = conf
    d = make(drv)                       # the registration seam itself
    assert d.name == drv
    out = L.call(lab, "lab_read", {"device": "pump"})
    assert out.get("ok"), out
    ch = SPEC[drv]["read_ch"]
    assert ch in out["readings"] and out["readings"][ch]["value"] is not None


@pytest.mark.parametrize("conf", implemented(), indirect=True,
                         ids=list(implemented()))
def test_write_within_manifest_bounds_lands(conf):
    """write inside min..max / inside states: accepted, and read back."""
    drv, lab, _ = conf
    ch, value = SPEC[drv]["in"]
    _set_ok(drv, lab, ch, value)
    out = L.call(lab, "lab_read", {"device": "pump"})
    got = out["readings"][SPEC[drv]["read_ch"]]["value"]
    if isinstance(value, (int, float)):
        assert float(got) == pytest.approx(value)
    else:
        assert str(got).lower() == "on"


@pytest.mark.parametrize("conf", implemented(), indirect=True,
                         ids=list(implemented()))
def test_out_of_bounds_write_is_refused_and_never_lands(conf):
    """System level: the kernel refuses, the device keeps its old value."""
    drv, lab, _ = conf
    spec = SPEC[drv]
    ch_in, v_in = spec["in"]
    _set_ok(drv, lab, ch_in, v_in)              # a known good value first
    ch, bad = spec["out"]
    out = L.call(lab, "lab_set", _set_args(ch, bad))
    assert out.get("ok") is not True, out
    assert out.get("code") == spec["out_code"], out
    back = L.call(lab, "lab_read", {"device": "pump"})
    got = back["readings"][spec["read_ch"]]["value"]
    if isinstance(v_in, (int, float)):
        assert float(got) == pytest.approx(v_in)
    else:
        assert str(got).lower() == "on"


@pytest.mark.parametrize("conf", implemented(), indirect=True,
                         ids=list(implemented()))
def test_driver_own_bounds_gate(conf):
    """Driver level: the driver's OWN bound check, past the kernel.

    ``self_bound`` records, measured on the base revision's code, which
    drivers refuse an illegal value themselves (Shelly/Tasmota match the
    manifest states; the GPIO line refuses to map a non-state value; the
    simulator, MQTT and OPC UA drivers store/publish what they are given
    and are bounded by the kernel alone). Deleting a self-checking
    driver's bound check turns this red for that driver; the drivers
    without one keep documenting where their bound lives.
    """
    drv, _lab, pinned = conf
    spec = SPEC[drv]
    dev = pinned.devices["pump"]
    d = make(drv)
    ch = spec["out"][0]
    if spec["self_bound"]:
        with pytest.raises(DriverError):
            d.write(dev, ch, "purple")
    else:
        # documented outcome at the base revision: no driver-level bound
        # check exists for this channel; only the kernel's does. The write
        # the driver IS built for must still land.
        good = spec["in"][1] if spec["in"][0] == ch else spec["safe"].get(ch)
        d.write(dev, ch, good)


@pytest.mark.parametrize("conf", implemented(), indirect=True,
                         ids=list(implemented()))
def test_close_is_available_and_clean(conf):
    """close: every driver can be closed, twice, and still work after."""
    drv, lab, _ = conf
    d = make(drv)
    d.close()
    d.close()
    out = L.call(lab, "lab_read", {"device": "pump"})
    assert out.get("ok"), out
