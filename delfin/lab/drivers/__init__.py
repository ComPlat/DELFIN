"""Device drivers. A driver declares itself ONCE: the ``@register``
decorator (from :mod:`.base`) on the driver class, which carries the
driver's ``name`` and its ``watchdog_support`` note. The three views that
used to be hand-maintained lists -- this package's ``REGISTRY``, the
manifest's ``DRIVERS_IMPLEMENTED`` and ``DEVICE_WATCHDOG_SUPPORT`` below --
are all DERIVED from those declarations. Adding a driver means writing one
module and decorating one class; no list is edited.

Driver modules are imported lazily (the first ``make``/``implemented``
call), so optional dependencies (paho-mqtt, asyncua, gpiod) are never
imported until a device actually needs them.
"""

from __future__ import annotations

import importlib
import pkgutil

from .base import (Driver, DriverCapabilities, DriverError, Health,  # noqa: F401
                   Reading, register)

#: driver name -> class. The registration seam: tests replace an entry to
#: inject a fake; the built-in drivers fill it when their modules load.
REGISTRY: dict = {}

#: name -> the declared class, whether or not REGISTRY's entry for that
#: name was later replaced by an injected fake.
_DECLARED: dict = {}

#: declaration order, so the derived views are stable.
_ORDER: list = []

#: Planned drivers named in the interface and the design doc; refused by
#: the manifest until written. Not derived -- they have no class yet.
_WATCHDOG_PLANNED = {
    "home_assistant": "no: HA automations run on the HA host, not on the "
                      "device (planned)",
    "sila2": "lock timeout yes; safe state on timeout depends on the "
             "server (planned)",
}


def _declare(cls) -> None:
    """Record one declared driver; called by :func:`base.register`.

    Fail closed on an empty name, a missing watchdog note, or two classes
    declaring one name. A REGISTRY entry that is not a class (a test's
    injected factory) keeps its place -- the registry is the fake seam.
    """
    name = cls.name
    if not name:
        raise RuntimeError(f"{cls.__name__}: a driver needs a name")
    if not getattr(cls, "watchdog_support", ""):
        raise RuntimeError(f"{cls.__name__}: a driver needs a "
                           f"watchdog_support note for the device table")
    twin = _DECLARED.get(name)
    if twin is not None and twin is not cls:
        raise RuntimeError(f"driver {name!r} is declared twice "
                           f"({twin.__name__} and {cls.__name__})")
    _DECLARED[name] = cls
    if name not in _ORDER:
        _ORDER.append(name)
    REGISTRY.setdefault(name, cls)


_loaded = False


def _load_builtins() -> None:
    """Import every driver module of this package once; each module's
    ``@register`` decorator is what registers its driver."""
    global _loaded
    if _loaded:
        return
    _loaded = True
    for mod in pkgutil.iter_modules(__path__):
        if mod.name.startswith("_") or mod.name == "base":
            continue
        importlib.import_module(f"{__name__}.{mod.name}")


def make(name: str) -> Driver:
    _load_builtins()
    cls = REGISTRY.get(name)
    if cls is None:
        raise DriverError(f"no driver {name!r} on this node")
    return cls()


def implemented() -> tuple:
    """The derived ``DRIVERS_IMPLEMENTED``: names the manifest may use."""
    _load_builtins()
    return tuple(_ORDER)


def _watchdog_table() -> dict:
    _load_builtins()
    table = {n: _DECLARED[n].watchdog_support for n in _ORDER}
    table.update(_WATCHDOG_PLANNED)
    return table


class _WatchdogTable(dict):
    """``DEVICE_WATCHDOG_SUPPORT`` built from the declarations.

    Derived and live: a driver registered after this module was imported
    (an extension package) appears in the table the first time it is read.
    """

    def _refresh(self) -> None:
        self.clear()
        self.update(_watchdog_table())

    def __getitem__(self, key):
        self._refresh()
        return super().__getitem__(key)

    def get(self, key, default=None):
        self._refresh()
        return super().get(key, default)

    def __contains__(self, key):
        self._refresh()
        return super().__contains__(key)

    def __iter__(self):
        self._refresh()
        return super().__iter__()

    def items(self):
        self._refresh()
        return super().items()

    def keys(self):
        self._refresh()
        return super().keys()


DEVICE_WATCHDOG_SUPPORT = _WatchdogTable()
