"""Reviewed, importable XC family plugins; requests contain data, never code.

Add a module here with a module-level ``FAMILY`` descriptor. Discovery is local
source code discovery, so spawned workers see the same reviewed implementations.
"""

from collections.abc import Callable
from dataclasses import asdict, dataclass
from functools import lru_cache
from importlib import import_module
from pkgutil import iter_modules


@dataclass(frozen=True)
class Family:
    name: str
    ingredients: tuple[str, ...]
    spin: tuple[int, ...]  # 0=restricted, 1=unrestricted
    derivative_order: int
    backends: tuple[str, ...]
    constraints: tuple[str, ...]
    parameter_names: tuple[str, ...]
    expression_cost: dict
    validate: Callable
    callback: Callable
    xctype: str = "GGA"
    energy_convention: str = "Hartree per electron; derivatives of energy per bohr^3"

    def record(self):
        data = asdict(self)
        data.pop("validate")
        data.pop("callback")
        return data


@lru_cache(maxsize=1)
def registry():
    families = {}
    for module in sorted(iter_modules(__path__), key=lambda m: m.name):
        if module.name.startswith("_"):
            continue
        spec = getattr(import_module(f"{__name__}.{module.name}"), "FAMILY", None)
        if not isinstance(spec, Family):
            raise ValueError(f"Family module {module.name} must declare FAMILY")
        if spec.name in families or spec.name == "libxc":
            raise ValueError(f"Duplicate/reserved family: {spec.name}")
        if not 1 <= spec.derivative_order <= 3 or not spec.ingredients:
            raise ValueError(f"Invalid family capabilities: {spec.name}")
        families[spec.name] = spec
    return families


def get_family(name):
    try:
        return registry()[name]
    except KeyError:
        raise ValueError(f"Unsupported family: {name}") from None


def capabilities(candidate):
    if candidate.family == "libxc":
        # Actual functional derivative availability is checked by the engine.
        return {
            "name": "libxc",
            "ingredients": ["resolved by Libxc"],
            "spin": [0, 1],
            "derivative_order": None,
            "backends": ["cpu", "gpu"],
            "constraints": ["defined by selected functional"],
            "parameter_names": [],
            "expression_cost": {"known": False},
        }
    return get_family(candidate.family).record()


def validate_execution(candidate, settings, species):
    if candidate.family != "libxc":
        spec = get_family(candidate.family)
        if settings.backend not in spec.backends:
            raise ValueError(f"{candidate.family} does not support {settings.backend}")
        if any((1 if s["spin"] else 0) not in spec.spin for s in species):
            raise ValueError(f"{candidate.family} does not support requested spin")
        if (
            (
                settings.solver == "newton"
                or settings.fallback == "newton"
                or settings.stability
            )
            and settings.mode == "scf"
            and spec.derivative_order < 2
        ):
            raise ValueError("Newton/stability requires second XC derivatives")
    if settings.backend == "gpu" and (
        settings.solver != "diis" or settings.fallback != "none" or settings.stability
    ):
        raise ValueError("GPU draft supports DIIS without fallback/stability only")
