"""One registry each: a new operator, oracle or selector is one class.

A contributor adds a class and a decorator; nothing else in the package
learns its name. Every registry iterates in **sorted name order**, which is
part of the determinism guarantee: a seeded run must not depend on the order
Python happened to import modules in.

Extension points, by what they change:

``register_operator``
    A mutation (one parent) or a crossover (two or more) -- the RDKit
    reaction-SMARTS ones in :mod:`delfin.chemdarwin.operators` are the two
    shipped, and a hand-written graph edit is the next one.
``register_oracle``
    A scoring function. The shipped two are RDKit descriptors; an xTB or
    DFT oracle is registered the same way and inherits the budget, the
    cache and the failure handling from the run (see
    :class:`delfin.chemdarwin.oracles.BudgetedOracle`).
``register_selector``
    Which scored candidates become the next generation's parents.

Each ``register_*`` refuses a duplicate name instead of silently replacing:
two operators with one name would make a run record ambiguous.
"""

from __future__ import annotations

from typing import Callable, TypeVar

from .types import Oracle, Operator, Selector

__all__ = [
    "OPERATORS",
    "ORACLES",
    "SELECTORS",
    "get_operator",
    "get_oracle",
    "get_selector",
    "register_operator",
    "register_oracle",
    "register_selector",
    "unregister_operator",
]

OPERATORS: dict[str, type] = {}
ORACLES: dict[str, type] = {}
SELECTORS: dict[str, type] = {}

T = TypeVar("T")


def _register(store: dict[str, type], kind: str, cls: type[T]) -> None:
    name = getattr(cls, "name", "")
    if not name:
        raise ValueError(f"{cls.__name__} has no 'name' attribute, so it "
                         f"cannot be registered as a ChemDarwin {kind}")
    if name in store:
        raise ValueError(
            f"a ChemDarwin {kind} named {name!r} is already registered as "
            f"{store[name].__name__}; a duplicate would make a run record "
            f"ambiguous, so give it another name"
        )
    store[name] = cls


def register_operator(cls: type[T]) -> type[T]:
    """Class decorator: make *cls* an operator under its ``name``."""
    _register(OPERATORS, "operator", cls)
    return cls


def unregister_operator(name: str) -> bool:
    """Remove an operator again; True when there was one to remove.

    The registry is process-global, which is what makes a run record
    unambiguous -- and what makes a registration that was meant for ONE
    run outlive it. A caller that registered rules for a run (the
    ``--rules`` flag, a test) takes them out again with this; nothing
    here removes an operator the package itself shipped unless the caller
    names it.
    """
    return OPERATORS.pop(name, None) is not None


def register_oracle(cls: type[T]) -> type[T]:
    """Class decorator: make *cls* an oracle under its ``name``."""
    _register(ORACLES, "oracle", cls)
    return cls


def register_selector(cls: type[T]) -> type[T]:
    """Class decorator: make *cls* a selector under its ``name``."""
    _register(SELECTORS, "selector", cls)
    return cls


def get_operator(name: str) -> "Operator":
    """An operator instance by name, or ``KeyError`` naming what exists."""
    if name not in OPERATORS:
        raise KeyError(f"no ChemDarwin operator {name!r}; registered: "
                       f"{sorted(OPERATORS)}")
    cls = OPERATORS[name]
    return cls() if isinstance(cls, type) else cls


def get_oracle(name: str) -> "Oracle":
    """An oracle instance by name, or ``KeyError`` naming what exists."""
    if name not in ORACLES:
        raise KeyError(f"no ChemDarwin oracle {name!r}; registered: "
                       f"{sorted(ORACLES)}")
    cls = ORACLES[name]
    return cls() if isinstance(cls, type) else cls


def get_selector(name: str) -> "Selector":
    """A selector instance by name, or ``KeyError`` naming what exists."""
    if name not in SELECTORS:
        raise KeyError(f"no ChemDarwin selector {name!r}; registered: "
                       f"{sorted(SELECTORS)}")
    cls = SELECTORS[name]
    return cls() if isinstance(cls, type) else cls


def check_registrations(stores: dict[str, dict[str, type]] | None = None) -> None:
    """Refuse a store whose key disagrees with the class's own ``name``.

    Called at the end of this module, so a mis-registered class cannot survive
    ``import``. The base had a ``_self_check`` with exactly this body and no
    caller -- a guard nothing ran is not a guard.

    Args:
        stores: ``{kind: store}`` to check. ``None`` checks the three real
            stores; the test passes a scratch one to show it can object.

    Raises:
        RuntimeError: naming the class, the key it sits under and its own name.
    """
    if stores is None:
        stores = {"operator": OPERATORS, "oracle": ORACLES,
                  "selector": SELECTORS}
    for kind, store in stores.items():
        for name, cls in store.items():
            if getattr(cls, "name", "") != name:
                raise RuntimeError(
                    f"{kind} {cls.__name__} is registered under {name!r} but "
                    f"its own name is {getattr(cls, 'name', '')!r}")


# The check itself is called from the package's __init__, after the modules
# that register classes have been imported. Calling it here would inspect
# three empty stores and report success, which is the kind of guard the base
# already had.
