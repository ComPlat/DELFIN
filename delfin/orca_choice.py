"""Which ORCA a calculation runs: the choice in the settings.

The setting is ``runtime.orca_choice`` in ~/.delfin_settings.json:

``"default"`` (or absent, or empty)
    DELFIN decides as it always has:
    :func:`delfin.runtime_setup.chosen_orca_base` answers exactly what it
    answered before this setting existed. No version is read.
``"highest"``
    The ORCA install with the highest version among
    :func:`delfin.tool_registry.tool_installs` ``("orca")``. The version is
    read from each binary (:mod:`delfin.tool_versions`); an install whose
    version cannot be read never wins. A later ORCA 7.1 found beside 7.0
    is taken without changing the setting. If no version can be read,
    the default applies and a warning is logged.
an absolute path
    That ORCA directory, or the directory of that ``orca`` binary. It must
    be an ORCA directory (:func:`delfin.qm_runtime.is_orca_dir`); if not,
    :class:`OrcaChoiceError` names the installs that were found and where
    DELFIN looks.

:func:`orca_choices` is what a settings page shows: every choice with a
label, the selected one and the ORCA in effect.
"""
from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Optional

logger = logging.getLogger(__name__)

SETTING = "orca_choice"
DEFAULT = "default"
HIGHEST = "highest"


class OrcaChoiceError(ValueError):
    """``runtime.orca_choice`` names something that is not an ORCA install."""


def normalize_choice(value) -> str:
    """``"default"``, ``"highest"`` or the path as given (``~`` expanded)."""
    text = str(value or "").strip()
    if not text or text.lower() == DEFAULT:
        return DEFAULT
    if text.lower() == HIGHEST:
        return HIGHEST
    return str(Path(text).expanduser())


def choice_setting(runtime: Optional[dict] = None) -> str:
    """The normalized ``runtime.orca_choice`` of *runtime*, or of the settings file."""
    if runtime is None:
        from delfin.qm_runtime import runtime_settings

        runtime = runtime_settings()
    raw = runtime.get(SETTING) if isinstance(runtime, dict) else None
    return normalize_choice(raw)


def _home_short(path: str) -> str:
    home = str(Path.home())
    if home not in ("", "/") and (path == home or path.startswith(home + os.sep)):
        return "~" + path[len(home):]
    return path


def orca_installs() -> list:
    """The ORCA installs found, in the registry's order: ORCA directories only."""
    from delfin.qm_runtime import is_orca_dir
    from delfin.tool_registry import tool_installs

    return [i for i in tool_installs("orca") if is_orca_dir(Path(i.path).parent)]


def _padded(version: tuple) -> tuple:
    return tuple(version) + (0,) * (8 - len(version))


def highest_install(installs: Optional[list] = None):
    """The install with the highest known version; the first of equals; or None."""
    known = [i for i in (orca_installs() if installs is None else installs)
             if i.version is not None]
    if not known:
        return None
    return max(known, key=lambda i: _padded(i.version))


def _looked_in() -> str:
    from delfin.tool_registry import where_tool_is_looked_for

    return ", ".join(where_tool_is_looked_for("orca", min_version=0))


def not_an_orca_message(choice: str) -> str:
    """Why *choice* cannot be used, what was found and where DELFIN looks."""
    installs = orca_installs()
    found = "; ".join(i.describe() for i in installs) if installs else "no ORCA install"
    return (f"runtime.orca_choice {choice!r} is not an ORCA directory "
            f"(it needs orca and orca_plot or orca_mdci); found: {found}; "
            f"looked in: {_looked_in()}")


def chosen_orca_dir(choice: Optional[str] = None, *,
                    runtime: Optional[dict] = None) -> str:
    """The ORCA directory the choice names, or ``""`` for the default.

    ``""`` means the caller decides as it did before the setting existed:
    for ``"default"``, and for ``"highest"`` when no version can be read.
    An explicit path that is not an ORCA directory raises
    :class:`OrcaChoiceError`.
    """
    from delfin.qm_runtime import is_orca_dir

    choice = choice_setting(runtime) if choice is None else normalize_choice(choice)
    if choice == DEFAULT:
        return ""
    if choice == HIGHEST:
        best = highest_install()
        if best is None:
            logger.warning("runtime.orca_choice is 'highest', but no ORCA version "
                           "could be read; the default ORCA is used. Looked in: %s",
                           _looked_in())
            return ""
        return str(Path(best.path).parent)
    path = Path(choice)
    if not path.is_absolute():
        raise OrcaChoiceError(f"runtime.orca_choice {choice!r} is not an absolute path")
    base = path.parent if path.is_file() else path
    if not is_orca_dir(base):
        raise OrcaChoiceError(not_an_orca_message(choice))
    return str(base.resolve())


def _entry(value: str, label: str, directory: str = "", version=None) -> dict:
    from delfin.tool_versions import version_text

    return {"value": value, "label": label, "path": directory,
            "version": version_text(version) if directory else ""}


def _describe(directory: str, installs: list) -> tuple[str, Optional[tuple]]:
    """``"7.0.0 (~/software/orca_7_0_0)"`` and the version, for an ORCA directory."""
    from delfin.tool_versions import read_version, version_text

    version = None
    for install in installs:
        if str(Path(install.path).parent) == directory:
            version = install.version
            break
    else:
        if directory:
            version = read_version(str(Path(directory) / "orca"), "orca")
    return f"{version_text(version)} ({_home_short(directory)})", version


def orca_choices(runtime: Optional[dict] = None, backend: str = "local") -> dict:
    """Everything a settings page needs to offer the ORCA choice.

    Returns ``{"setting", "selected", "choices", "in_effect", "error"}``:

    - ``choices``: ``{"value", "label", "path", "version"}`` for
      ``"default"``, ``"highest"`` and each ORCA install found (its
      directory is the value to store), in the registry's order. A stored
      path that is no longer found is listed too, marked as not found.
    - ``selected``: the stored choice, normalized.
    - ``in_effect``: ``{"path", "version", "label"}`` of the ORCA a
      *backend* job runs now (``runtime_setup.chosen_orca_base``).
    - ``error``: why the stored choice cannot be used, or ``""``.
    """
    from delfin.qm_runtime import runtime_settings
    from delfin.runtime_setup import chosen_orca_base

    runtime = runtime_settings() if runtime is None else dict(runtime)
    selected = choice_setting(runtime)
    installs = orca_installs()

    as_before = {k: v for k, v in runtime.items() if k != SETTING}
    default_dir = chosen_orca_base(as_before, backend)
    default_label, default_version = _describe(default_dir, installs)
    best = highest_install(installs)
    best_dir = str(Path(best.path).parent) if best else ""
    best_label, _ = _describe(best_dir, installs)

    choices = [
        _entry(DEFAULT, "Standard: " + (default_label if default_dir else "no ORCA found"),
               default_dir, default_version),
        _entry(HIGHEST, "Highest version (automatic): "
               + (best_label if best else "no ORCA version could be read"),
               best_dir, best.version if best else None),
    ]
    listed = set()
    for install in installs:
        directory = str(Path(install.path).parent)
        if directory in listed:
            continue
        listed.add(directory)
        label, version = _describe(directory, installs)
        choices.append(_entry(directory, label, directory, version))

    error = ""
    if selected not in (DEFAULT, HIGHEST):
        known = selected in listed or str(Path(selected).resolve()) in listed
        if not known:
            choices.append(_entry(selected, f"{_home_short(selected)} (not found)"))
    try:
        effect_dir = chosen_orca_base(runtime, backend)
    except OrcaChoiceError as exc:
        error, effect_dir = str(exc), ""
    effect_label, effect_version = _describe(effect_dir, installs)
    from delfin.tool_versions import version_text

    return {
        "setting": "runtime." + SETTING,
        "selected": selected,
        "choices": choices,
        "in_effect": {"path": effect_dir,
                      "version": version_text(effect_version) if effect_dir else "",
                      "label": effect_label if effect_dir else "no ORCA"},
        "error": error,
    }
