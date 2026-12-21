"""Device drivers. Implemented: simulator, Shelly Gen2 RPC, Tasmota, MQTT,
OPC UA, GPIO (libgpiod).

Each driver is declared ONCE, in :mod:`delfin.lab.drivers.declared`; the three
views this package serves — :data:`REGISTRY` (name -> builder),
:data:`DEVICE_WATCHDOG_SUPPORT` (name -> what the device itself can do) and the
manifest's ``DRIVERS_IMPLEMENTED`` / ``DRIVERS_PLANNED`` — are derived from that
one table, so adding a driver is one row and cannot land in two views only.
"""

from __future__ import annotations

from . import declared as _declared
from .base import (Driver, DriverCapabilities, DriverError, Health,  # noqa: F401
                   Reading)

#: driver name -> a zero-argument builder for it. Derived from
#: :data:`delfin.lab.drivers.declared.DECLARED`; a driver module is imported
#: only when its builder is called. A test may replace an entry (the OPC UA
#: suite injects its fake transport this way), so read the live dict.
REGISTRY: dict = _declared.factories()


def make(name: str) -> Driver:
    # The live dict, not the declaration: a test replaces an entry to inject a
    # fake transport (tests/test_lab_opcua_lads.py), and that must keep working.
    factory = REGISTRY.get(name)
    if factory is None:
        raise DriverError(f"no driver {name!r} on this node")
    return factory()


#: What each driver class can do on the device itself (design doc, §5).
#: Derived from the same single declaration.
DEVICE_WATCHDOG_SUPPORT = _declared.watchdog_support()
