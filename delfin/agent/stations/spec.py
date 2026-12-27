"""The station file format v1: one specialists linear station declaration.

A station file (``delfin/agent/pack/stations/<id>.yaml``) declares the
linear list of stations one specialist run moves through, and for each
station what the HARNESS does there: delegate to a registered preset
(``preset:``) or run/read a job itself (``harness: run | read``). It is
data the harness reads; it is never a prompt and never code.

What this module is responsible for
-----------------------------------

* :func:`load_station_file` -- read one file (regular file inside root,
  size-bounded, ``yaml.safe_load`` only, through the SAME containment and
  YAML reader ``cli_plugins`` uses) and return a frozen
  :class:`StationSpec`, or a list of errors. Fail closed: any error means
  no StationSpec.
* :func:`check_station_document` -- the extra rules over the decoded
  mapping, called by ``plugin_contract.validate("station", ...)`` (its
  ``_EXTRA_CHECKS`` entry). ONE place holds those rules; the JSON schema
  in ``plugin_contract.STATION_SCHEMA`` pins the shape (types, required
  fields, enums) and the subset validator does not enforce unknown keys,
  station count or the one-of rule, so they live here.

Fail-closed defaults
--------------------

* ``result:`` absent reads as ``scientific`` -- a station whose result is
  not checkable is never silently downgraded to free text (Goodhart #12).
* No numeric default exists anywhere in this format: a check parameter the
  file does not give is *not supplied*; nothing here fills in a number
  (Goodhart #6). Thresholds belong to the check registry (step S2), never
  to the schema.
* Unknown keys are errors: a misspelled key would otherwise be ignored by
  the reader and the rule it was meant to add would silently not apply.

Rule A2 (depth 1)
-----------------

A ``preset:`` station may name a registered preset. A preset whose
``may_delegate_to`` is non-empty is a department manager; a station may
name it only when the preset IS its departments manager -- the name
``<department>-department`` (the shipped ``reactivity-department`` with
``department: reactivity``). Experts (empty ``may_delegate_to``) are
always allowed. There is no station kind that writes the final answer:
the main session always reports, and an unknown key (``report``,
``final`` ...) is an unknown-key error.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field as _dc_field
from pathlib import Path
from types import MappingProxyType
from typing import Any, Mapping, Optional

#: id pattern shared with role_specs (imported, never copied).
from ..plugin_contract import ROLE_ID_PATTERN  # noqa: E402
from ..plugin_contract import name_ok  # noqa: E402

#: The approved limit for declared station graphs (S1 frame spec).
MAX_STATIONS = 7

#: The keys one station object may carry. Anything else is an error --
#: including a ``report``/``final`` kind, which does not exist.
STATION_KEYS = frozenset({"name", "preset", "harness",
                          "checks", "result", "params"})
#: The keys a station file's top level may carry.
TOP_KEYS = frozenset({"id", "version", "description", "stations"})

#: The deterministic harness steps with no delegate.
HARNESS_STEPS = ("run", "read")

#: The known result classes; the absent default is SCIENTIFIC.
RESULT_CLASSES = ("scientific", "text")
RESULT_DEFAULT = "scientific"

#: A station name is a short identifier (reuse the role-id rule).
_NAME_RE = re.compile(r"^[a-z][a-z0-9_-]{0,63}$")

#: A check name: the names step S2 will register. In S1 only the shape is
#: validated (a non-empty string); registration is S2's rule.
_CHECK_NAME_RE = re.compile(r"^[a-z][a-z0-9_-]{0,63}$")


@dataclass(frozen=True)
class Station:
    """One station of a linear graph.

    ``preset`` and ``harness`` are mutually exclusive (exactly one is
    set). ``params`` is an OPAQUE mapping of per-check parameters: a
    parameter the file does not give is not supplied, and no default
    number is filled in here. ``result`` is ``scientific`` unless the file
    says ``text``.
    """

    name: str
    preset: str = ""
    harness: str = ""
    checks: tuple[str, ...] = ()
    result: str = RESULT_DEFAULT
    params: Mapping[str, Any] = _dc_field(
        default_factory=lambda: MappingProxyType({}))


@dataclass(frozen=True)
class StationSpec:
    """One parsed, validated station file: a frozen linear declaration."""

    id: str
    version: int
    description: str
    stations: tuple[Station, ...]
    path: str = ""

    def presets(self) -> "tuple[str, ...]":
        """The preset ids this graph names, in station order."""
        return tuple(s.preset for s in self.stations if s.preset)


class _StationErrors:
    """Accumulator that prefixes each error with its JSON path."""

    def __init__(self) -> None:
        self.items: list[str] = []

    def add(self, path: str, message: str) -> None:
        self.items.append(f"{path}: {message}")


def _valid_name(value: object) -> bool:
    return isinstance(value, str) and bool(_NAME_RE.match(value))


def _preset_registry() -> Mapping[str, Any]:
    """The live preset registry (imported lazily: subagents imports far)."""
    try:
        from .. import subagents as SA
        return SA.SUBAGENT_PRESETS
    except Exception:  # fail closed: no registry -> every preset name unknown
        return {}


def _is_department_manager(preset: Any) -> bool:
    """True when a preset is its departments manager (rule A2, depth 1).

    The repository carries no boolean manager field; the convention is the
    department's own manager preset named ``<department>-department``
    (``reactivity-department`` with ``department: reactivity``).
    """
    dept = str(getattr(preset, "department", "") or "").strip()
    name = str(getattr(preset, "name", "") or "").strip()
    return bool(dept) and name == f"{dept}-department"


def _check_station_object(index: int, obj: object,
                          errs: _StationErrors) -> Optional[Station]:
    """Validate one station mapping; return its Station or None."""
    path = f"$.stations[{index}]"
    if not isinstance(obj, dict):
        errs.add(path, f"must be a mapping, got {type(obj).__name__}")
        return None
    unknown = sorted(set(obj) - STATION_KEYS)
    for key in unknown:
        errs.add(f"{path}.{key}", "unknown key (a station carries only: "
                 + ", ".join(sorted(STATION_KEYS)) + ")")
    ok = not unknown

    name = obj.get("name")
    if not _valid_name(name):
        errs.add(f"{path}.name", "must be a station name matching "
                 f"{_NAME_RE.pattern!r}, got {name!r}")
        ok = False

    has_preset = "preset" in obj and obj.get("preset") not in (None, "")
    has_harness = "harness" in obj and obj.get("harness") not in (None, "")
    if has_preset and has_harness:
        errs.add(path, "carries both 'preset' and 'harness'; exactly one "
                 "is allowed")
        ok = False
    elif not has_preset and not has_harness:
        errs.add(path, "carries neither 'preset' nor 'harness'; exactly one "
                 "is required")
        ok = False

    preset_id = ""
    harness = ""
    if has_preset:
        raw = obj.get("preset")
        if not _valid_name(raw):
            errs.add(f"{path}.preset", f"must be a preset id, got {raw!r}")
            ok = False
        else:
            preset_id = raw
            registry = _preset_registry()
            preset = registry.get(preset_id)
            if preset is None:
                errs.add(f"{path}.preset", f"unknown preset {preset_id!r} "
                         "(not a registered preset)")
                ok = False
            else:
                delegates = tuple(getattr(preset, "may_delegate_to", ())
                                  or ())
                if delegates and not _is_department_manager(preset):
                    errs.add(
                        f"{path}.preset",
                        f"preset {preset_id!r} has a non-empty "
                        "may_delegate_to and is not a department manager "
                        "(rule A2: only an expert or a department's own "
                        "manager may be a station)")
                    ok = False
    if has_harness:
        raw = obj.get("harness")
        if raw not in HARNESS_STEPS:
            errs.add(f"{path}.harness", f"must be one of "
                     f"{list(HARNESS_STEPS)}, got {raw!r}")
            ok = False
        else:
            harness = str(raw)

    checks: tuple[str, ...] = ()
    if "checks" in obj:
        raw = obj.get("checks")
        if not isinstance(raw, list):
            errs.add(f"{path}.checks", "must be a list of check names")
            ok = False
        else:
            seen: list[str] = []
            for j, c in enumerate(raw):
                if not isinstance(c, str) or not c:
                    errs.add(f"{path}.checks[{j}]",
                             f"must be a non-empty string, got {c!r}")
                    ok = False
                elif not _CHECK_NAME_RE.match(c):
                    errs.add(f"{path}.checks[{j}]",
                             f"check name {c!r} does not match "
                             f"{_CHECK_NAME_RE.pattern!r}")
                    ok = False
                elif c in seen:
                    errs.add(f"{path}.checks[{j}]",
                             f"duplicate check name {c!r}")
                    ok = False
                else:
                    seen.append(c)
            checks = tuple(seen)

    result = RESULT_DEFAULT
    if "result" in obj and obj.get("result") is not None:
        raw = obj.get("result")
        if raw not in RESULT_CLASSES:
            errs.add(f"{path}.result", f"must be one of "
                     f"{list(RESULT_CLASSES)}, got {raw!r}")
            ok = False
        else:
            result = str(raw)

    params: Mapping[str, Any] = MappingProxyType({})
    if "params" in obj and obj.get("params") is not None:
        raw = obj.get("params")
        if not isinstance(raw, dict):
            errs.add(f"{path}.params", "must be an opaque mapping of "
                     "parameter name -> value")
            ok = False
        else:
            params = MappingProxyType(dict(raw))

    if not ok:
        return None
    return Station(name=name, preset=preset_id, harness=harness,
                   checks=checks, result=result, params=params)


def check_station_document(data: object) -> list[str]:
    """The extra rules over a decoded station mapping (the shared one).

    Called by ``plugin_contract.validate("station", data)`` through its
    ``_EXTRA_CHECKS`` entry AND by :func:`load_station_file` -- ONE place
    holds the rules. Returns messages with the JSON path; empty = valid.
    The file-stem id rule is file-level and lives in
    :func:`load_station_file` (there is no stem in a document).
    """
    errs = _StationErrors()
    if not isinstance(data, dict):
        return [f"$: must be a mapping, got {type(data).__name__}"]
    for key in sorted(set(data) - TOP_KEYS):
        errs.add(f"$.{key}", "unknown key (a station file carries only: "
                 + ", ".join(sorted(TOP_KEYS)) + ")")
    sid = data.get("id")
    if not isinstance(sid, str) or not name_ok(ROLE_ID_PATTERN, sid):
        errs.add("$.id", f"must match {ROLE_ID_PATTERN!r}, got {sid!r}")
    version = data.get("version")
    if isinstance(version, bool) or not isinstance(version, int) \
            or version < 1:
        errs.add("$.version", f"must be an integer >= 1, got {version!r}")
    desc = data.get("description")
    if not isinstance(desc, str) or not desc.strip():
        errs.add("$.description", "must be a non-empty string")
    stations = data.get("stations")
    if not isinstance(stations, list):
        errs.add("$.stations", "must be a linear list of stations")
        return errs.items
    if not 1 <= len(stations) <= MAX_STATIONS:
        errs.add("$.stations", f"must hold 1..{MAX_STATIONS} stations, got "
                 f"{len(stations)}")
    seen_names: list[str] = []
    for i, obj in enumerate(stations):
        station = _check_station_object(i, obj, errs)
        if station is None:
            continue
        if station.name in seen_names:
            errs.add(f"$.stations[{i}].name",
                     f"duplicate station name {station.name!r}")
        else:
            seen_names.append(station.name)
    return errs.items


def _build_spec(data: dict, path: Path) -> StationSpec:
    """Turn a validated mapping into the frozen StationSpec."""
    stations: list[Station] = []
    for obj in data["stations"]:
        raw_params = obj.get("params")
        params: Mapping[str, Any] = (
            MappingProxyType(dict(raw_params))
            if isinstance(raw_params, dict) else MappingProxyType({}))
        checks_raw = obj.get("checks")
        checks = tuple(checks_raw) if isinstance(checks_raw, list) else ()
        result = (obj.get("result")
                  if obj.get("result") in RESULT_CLASSES else RESULT_DEFAULT)
        stations.append(Station(
            name=str(obj["name"]),
            preset=str(obj.get("preset") or ""),
            harness=str(obj.get("harness") or ""),
            checks=checks,
            result=result,
            params=params,
        ))
    return StationSpec(
        id=str(data["id"]),
        version=int(data["version"]),
        description=str(data["description"]),
        stations=tuple(stations),
        path=str(path),
    )


def load_station_file(path: "str | Path", root: "str | Path"
                      ) -> "StationSpec | list[str]":
    """Read one station file inside ``root``; StationSpec or error list.

    Reads only a regular file inside ``root`` through ``cli_plugins``'
    own containment and bounded inode read (``_read_plugin_file``,
    ``O_NOFOLLOW`` on the resolved path, ``MAX_FILE_BYTES`` cap) and its
    YAML reader (``prompt_loader.yaml.safe_load``), never a copy. Fail
    closed: any error -- a symlink out of the root, a non-YAML file, a
    rule violation, an unreadable path -- returns the error list and NO
    StationSpec.
    """
    path = Path(path)
    root = Path(root)
    from .. import cli_plugins as _cp

    try:
        text = _cp._read_plugin_file(path, root)
    except _cp.Unreadable as exc:
        return [f"{path.name}: {exc}"]
    try:
        from ..prompt_loader import yaml as _yaml
        if _yaml is None:
            raise ImportError("pyyaml is not installed")
        data = _yaml.safe_load(text)
    except ImportError:
        return [f"{path.name}: pyyaml is required to validate a station file"]
    except Exception as exc:            # malformed YAML
        return [f"{path.name}: not valid YAML: {exc}"]
    if not isinstance(data, dict):
        return [f"{path.name}: station file must be a mapping"]
    errors = check_station_document(data)
    if not errors:
        sid = data.get("id")
        if isinstance(sid, str) and sid != path.stem:
            errors.append(f"$.id: {sid!r} differs from the file stem "
                          f"{path.stem!r} (a role id equals its file stem)")
    if errors:
        return [f"{path.name}: {e}" for e in errors]
    return _build_spec(data, path)
