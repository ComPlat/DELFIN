"""Step adapter registry with lazy discovery."""

from __future__ import annotations

from typing import Dict, Optional

from delfin.common.logging import get_logger
from delfin.tools._base import StepAdapter

logger = get_logger(__name__)

_REGISTRY: Dict[str, StepAdapter] = {}
_DISCOVERED = False

#: Every adapter ``register()`` has ever seen, by step name.  Discovery
#: re-populates an EMPTY registry from this record instead of re-executing
#: the adapter modules (see ``_reexec_module``'s docstring for why re-exec
#: is wrong: it overwrites attributes a test set on an already-imported
#: module before the first ``get()``/``run_step()``).
_RECORDED: Dict[str, StepAdapter] = {}

# Modules kept for backwards compatibility that the directory walk cannot
# reach (currently none — every adapter lives as <stem>.py under adapters/).
# Kept as a hook so a renamed/legacy module still loads after discovery.
_LEGACY_ADAPTER_MODULES: tuple = ()


def _origin(adapter: StepAdapter) -> tuple:
    cls = type(adapter)
    return (cls.__module__, cls.__qualname__)


def register(adapter: StepAdapter) -> StepAdapter:
    """Register a step adapter instance.

    A step name names one adapter.  Re-registering the same class (a module
    re-executed by discovery) replaces it; two different built-in classes
    under one name are refused, because which one ran would depend on import
    order.  A user adapter may override a built-in one, and that is logged.
    """
    if not adapter.name:
        raise ValueError(f"Adapter {adapter!r} has no 'name'")
    held = _REGISTRY.get(adapter.name)
    if held is not None and _origin(held) != _origin(adapter):
        new_mod, held_mod = _origin(adapter)[0], _origin(held)[0]
        if new_mod.startswith("delfin.") and held_mod.startswith("delfin."):
            raise ValueError(
                f"step name {adapter.name!r} is already registered by "
                f"{'.'.join(_origin(held))}; refusing {'.'.join(_origin(adapter))}"
            )
        logger.warning(
            "Step adapter %r from %s replaces %s",
            adapter.name, new_mod, held_mod,
        )
    _REGISTRY[adapter.name] = adapter
    # The record discovery re-populates an empty registry from, so a second
    # discovery never has to re-execute an already-imported module body.
    _RECORDED.setdefault(adapter.name, adapter)
    logger.debug("Registered step adapter: %s", adapter.name)
    return adapter


def get(name: str) -> Optional[StepAdapter]:
    """Look up a step adapter by name.  Triggers lazy discovery."""
    if not _DISCOVERED:
        _discover_builtin_adapters()
    return _REGISTRY.get(name)


def list_steps() -> Dict[str, StepAdapter]:
    """Return all registered step adapters."""
    if not _DISCOVERED:
        _discover_builtin_adapters()
    return dict(_REGISTRY)


def _discover_builtin_adapters() -> None:
    """Lazy-import built-in adapter modules to populate the registry.

    Every module file under ``delfin/tools/adapters/`` is imported, so a new
    adapter that registers itself on import is reachable without editing
    this list (the wave-20 OR1 defect: three adapters registered on import
    but their module names were missing from a hardcoded tuple and nothing
    imported them).  The explicit tuple below is kept ONLY for modules whose
    names no longer match their file (legacy); prefer the directory walk.

    Rule (the e-opi-artefacts package, point C): a module that is ALREADY in
    ``sys.modules`` is not re-executed.  Its body ran once and its
    ``register()`` calls ran; re-executing it here would rebind its module
    attributes and overwrite anything a test (or any consumer) set on the
    imported module before the first ``get()``/``run_step()``.  Re-populating
    an empty registry -- the wave-20 batch-order case -- is served from the
    ``_RECORDED`` table instead, which every ``register()`` feeds.
    """
    global _DISCOVERED
    _DISCOVERED = True
    from pathlib import Path

    adapters_dir = Path(__file__).parent / "adapters"
    if adapters_dir.is_dir():
        for path in sorted(adapters_dir.glob("*.py")):
            if path.stem == "__init__":
                continue
            mod_name = f"{__name__.rsplit('.', 1)[0]}.adapters.{path.stem}"
            _import_module_once(mod_name)
    # Re-populate from the record: covers a registry that was cleared in a
    # process whose adapter modules are already imported (the wave-20
    # batch-order leak) without re-executing any module body.  A recorded
    # adapter is re-served ONLY if it lives in a shipped adapters/<stem>.py
    # file: a test-registered fake (whose __module__ is spoofed into the
    # delfin.tools.adapters namespace, e.g. test_one_step_name_one_adapter's
    # "_collision_probe") must not be resurrected as a shipped adapter, or a
    # later discovery inflates the shipped count and reports an uncategorized
    # entry (the measured defect: the count and contract guards went red under
    # the full-suite order once _RECORDED existed).
    shipped_mods = {
        f"{__name__.rsplit('.', 1)[0]}.adapters.{path.stem}"
        for path in (adapters_dir.glob("*.py") if adapters_dir.is_dir() else [])
        if path.stem != "__init__"
    }
    for name, adapter in _RECORDED.items():
        if adapter.__class__.__module__ in shipped_mods:
            _REGISTRY.setdefault(name, adapter)
    for mod in _LEGACY_ADAPTER_MODULES:
        _try_import(mod)
    _load_user_adapters()


def _import_module_once(mod_name: str) -> None:
    """Import an adapter module unless this process already imported it.

    An already-imported module registered itself on its first import; its
    registration is restored from ``_RECORDED`` by the discovery walk when
    the registry was cleared.  Re-executing the module body here is exactly
    what this function refuses to do: it would clobber attributes set on the
    imported module (the measured defect: a test's ``monkeypatch.setattr``
    before the first ``get()`` was overwritten by discovery).
    """
    import sys

    if mod_name in sys.modules:
        return
    _try_import(mod_name)


def _user_adapter_dirs():
    import os
    from pathlib import Path

    dirs = []
    env = os.environ.get("DELFIN_ADAPTERS_DIR")
    if env:
        dirs.append(Path(env))
    dirs.append(Path.home() / ".delfin" / "adapters")
    return dirs


def load_user_adapter_file(path) -> None:
    """Execute a single user adapter file (it calls ``register(...)`` itself).

    Raises on any import/exec error so callers that want feedback (e.g. the
    agent integrating a freshly built module) can surface it.
    """
    import importlib.util
    from pathlib import Path

    path = Path(path)
    spec = importlib.util.spec_from_file_location(f"delfin_user_adapter_{path.stem}", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load adapter file {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)


def _load_user_adapters() -> None:
    """Load user-defined building blocks from ~/.delfin/adapters/*.py.

    Each file is a normal adapter module that calls ``register(...)``; drop one
    there and it becomes a registered capability without editing the package.
    Failures per file are skipped so one bad file never blocks discovery.
    """
    for directory in _user_adapter_dirs():
        try:
            if not directory.is_dir():
                continue
            for f in sorted(directory.glob("*.py")):
                try:
                    load_user_adapter_file(f)
                except Exception:
                    logger.debug("Failed to load user adapter %s", f, exc_info=True)
        except Exception:
            continue


def _try_import(module_path: str) -> None:
    try:
        __import__(module_path)
    except ImportError:
        logger.debug("Optional adapter module not available: %s", module_path)
