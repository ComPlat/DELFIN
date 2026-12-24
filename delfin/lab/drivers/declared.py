"""One declaration per lab driver; every other view is derived from it.

Adding a driver used to mean three edits in three files (a ``setdefault`` in
``drivers._register_builtin``, a name in ``manifest.DRIVERS_IMPLEMENTED`` and a
row in ``drivers.DEVICE_WATCHDOG_SUPPORT``), and forgetting one failed late:
a name in the registry but not in the manifest was "unknown driver" at
manifest load, a row without a registry entry was a stale doc. This module is
the single declaration; the three views are computed from :data:`DECLARED`.

A row carries **no import**: ``module`` and ``factory`` are names, resolved
only when a driver is actually built. That keeps ``manifest`` (imported by
``Kernel.load`` on every call) free of ``numpy``, which the simulator module
pulls in through ``surface``; measured before the change, importing every
driver module costs 0.146 s and imports numpy, while ``manifest`` alone is
0.044 s and does not.

``status`` is ``"implemented"`` or ``"planned"``. A planned row is a name the
design doc admits and the manifest still refuses; it needs no module.
``device_watchdog`` is the sentence §5 of the design doc shows the operator:
whether the DEVICE holds the safe state itself.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from typing import Any, Callable, Dict, Optional, Tuple

IMPLEMENTED = "implemented"
PLANNED = "planned"


@dataclass(frozen=True)
class DriverDeclaration:
    """One driver, declared once.

    ``module`` is relative to this package (``".simulator"``) or absolute;
    ``factory`` is the attribute in it that builds an instance. Both are
    ``None`` for a planned driver, which no manifest may name yet.
    """

    name: str
    status: str
    device_watchdog: str
    module: Optional[str] = None
    factory: Optional[str] = None
    #: True only for a driver that reaches no instrument; a manifest may
    #: declare a device ``simulated: true`` only on such a driver.
    simulated: bool = False

    def __post_init__(self) -> None:
        if self.status not in (IMPLEMENTED, PLANNED):
            raise ValueError(f"driver {self.name!r}: status must be "
                             f"{IMPLEMENTED!r} or {PLANNED!r}, not "
                             f"{self.status!r}")
        if self.status == IMPLEMENTED and not (self.module and self.factory):
            raise ValueError(f"driver {self.name!r} is {IMPLEMENTED} but names "
                             "no module/factory to build it from")
        if self.status == PLANNED and (self.module or self.factory):
            raise ValueError(f"driver {self.name!r} is {PLANNED} but names a "
                             "module/factory; a name with no code behind it "
                             "must not be importable")

    def build(self) -> Any:
        """Import the driver and construct it. Only called to USE a driver."""
        if self.status != IMPLEMENTED:
            raise ValueError(f"driver {self.name!r} is {self.status}, not "
                             f"{IMPLEMENTED}")
        module = import_module(self.module, __package__) \
            if self.module.startswith(".") else import_module(self.module)
        return getattr(module, self.factory)()


#: The single declaration. Order is the order the views report.
DECLARED: Tuple[DriverDeclaration, ...] = (
    DriverDeclaration(
        name="simulator", status=IMPLEMENTED,
        module=".simulator", factory="SimulatorDriver",
        device_watchdog="yes (deadline in the simulated device)",
        simulated=True),
    DriverDeclaration(
        name="shelly_rpc", status=IMPLEMENTED,
        module=".shelly_tasmota", factory="ShellyDriver",
        device_watchdog="yes: Switch.Set toggle_after"),
    DriverDeclaration(
        name="tasmota", status=IMPLEMENTED,
        module=".shelly_tasmota", factory="TasmotaDriver",
        device_watchdog="yes: PulseTime"),
    DriverDeclaration(
        name="mqtt", status=IMPLEMENTED,
        module=".mqtt", factory="MqttDriver",
        device_watchdog="yes when the firmware has a timer (Tasmota PulseTime "
                        "reached via address.arm_topic); generic Zigbee plugs "
                        "mostly no (use the kernel dead-man and a hardware "
                        "watchdog relay)"),
    DriverDeclaration(
        name="opcua_lads", status=IMPLEMENTED,
        module=".opcua_lads", factory="OpcUaLadsDriver",
        device_watchdog="yes when the FunctionalUnit has a WatchdogTimeout "
                        "variable (a server-side deadline)"),
    DriverDeclaration(
        name="gpiod", status=IMPLEMENTED,
        module=".gpio", factory="GpioDriver",
        device_watchdog="no: a line keeps its value while the chip is powered; "
                        "use a hardware watchdog relay"),
    # Named in the interface and the design doc; refused until written.
    DriverDeclaration(
        name="home_assistant", status=PLANNED,
        device_watchdog="no: HA automations run on the HA host, not on the "
                        "device (planned)"),
    DriverDeclaration(
        name="sila2", status=PLANNED,
        device_watchdog="lock timeout yes; safe state on timeout depends on "
                        "the server (planned)"),
    DriverDeclaration(name="serial", status=PLANNED,
                      device_watchdog="no device-side timer assumed (planned)"),
    DriverDeclaration(name="modbus", status=PLANNED,
                      device_watchdog="no device-side timer assumed (planned)"),
)


def declarations() -> Tuple[DriverDeclaration, ...]:
    """The declaration as it stands now (patched tables included)."""
    return DECLARED


def by_name(name: str) -> Optional[DriverDeclaration]:
    for decl in declarations():
        if decl.name == name:
            return decl
    return None


def names(status: Optional[str] = None) -> Tuple[str, ...]:
    """Every declared name, or those of one ``status``, in table order."""
    return tuple(d.name for d in declarations()
                 if status is None or d.status == status)


def implemented() -> Tuple[str, ...]:
    """The names a manifest may name (``DRIVERS_IMPLEMENTED``)."""
    return names(IMPLEMENTED)


def simulated() -> Tuple[str, ...]:
    """The implemented drivers that reach no instrument."""
    return tuple(d.name for d in DECLARED
                 if d.status == IMPLEMENTED and d.simulated)


def planned() -> Tuple[str, ...]:
    """The names the manifest refuses with "planned, not implemented"."""
    return names(PLANNED)


def watchdog_support() -> Dict[str, str]:
    """``DEVICE_WATCHDOG_SUPPORT``: name -> what the device itself can do."""
    return {d.name: d.device_watchdog for d in declarations()}


def factories() -> Dict[str, Callable[[], Any]]:
    """``{name: builder}`` for the implemented drivers, without importing them.

    Each value imports its module on the first call, so building one driver
    never pays for the other five.
    """
    return {d.name: d.build for d in declarations() if d.status == IMPLEMENTED}
