"""The ``gibbs_profile`` agent tool: propose, export, check.

The same three actions as ``delfin gibbs-profile`` (:mod:`.cli`), called
through the same functions, so the tool and the command line cannot drift
apart. What this module adds is the agent's side of a call:

* every path is resolved against the session's *workspace* when it is
  relative, and handed to the caller's gates before anything is read or
  written: ``may_read(path)`` for the outputs folder and the route,
  ``may_write(path)`` for the route ``propose`` writes and for each file
  ``export`` writes. A gate returns ``None`` to admit the path or the
  refusal text; the executor in ``delfin.agent`` passes its own read and
  write gates, so this module never decides on its own what may be touched;
* a refusal comes back as ``{"ok": False, "error": ...}``, never as an
  exception, because a model reads the result and an exception it cannot.

Nothing here starts a calculation.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Dict, Optional

from .types import GibbsProfileError

__all__ = ["TOOL_NAME", "TOOL_SCHEMA", "run_tool"]

TOOL_NAME = "gibbs_profile"

TOOL_SCHEMA: Dict[str, Any] = {
    "name": TOOL_NAME,
    "description": (
        "Gibbs free-energy profile of one reaction from FINISHED ORCA/xtb "
        "outputs (nothing is computed). action=propose: read the folder "
        "'root' and write a proposed route file 'route' (default "
        "route.yaml) for the user to check. action=check: list what is "
        "wrong with 'route'. action=export: build the profile of 'route' "
        "and write it into 'out_dir' as json/csv/xlsx/latex; returns the "
        "state table with its unit and the files written. Quote numbers "
        "with the unit and the summary line the result gives (temperature, "
        "standard state, entropy model); an 'electronic' route gives dE, "
        "never call it dG."),
    "input_schema": {
        "type": "object",
        "properties": {
            "action": {"type": "string",
                       "enum": ["propose", "check", "export"]},
            "root": {"type": "string",
                     "description": "propose: folder of finished outputs"},
            "route": {"type": "string",
                      "description": "route file (default route.yaml)"},
            "title": {"type": "string",
                      "description": "propose: title of the route"},
            "out_dir": {"type": "string",
                        "description": "export: folder to write into "
                                       "(default gibbs_profile)"},
            "formats": {"type": "array",
                        "items": {"type": "string",
                                  "enum": ["json", "csv", "xlsx", "latex"]},
                        "description": "export: default all four"},
            "units": {"type": "string", "enum": ["kcal/mol", "kJ/mol"],
                      "description": "export: default the route's unit"},
            "allow_missing": {
                "type": "boolean",
                "description": "export: leave out and name a state whose "
                               "energy cannot be read instead of refusing"},
        },
        "required": ["action"],
    },
}

Gate = Optional[Callable[[Path], Optional[str]]]


def _path(workspace: Path, given: Any, default: str) -> Path:
    text = str(given or "").strip() or default
    path = Path(text).expanduser()
    return path if path.is_absolute() else workspace / path


def _admit(gate: Gate, path: Path, what: str) -> None:
    if gate is None:
        return
    refusal = gate(path)
    if refusal:
        raise GibbsProfileError(f"{what} {path}: {refusal}")


def _route_root(route_path: Path) -> Path:
    """The outputs folder a route file points at (read without building)."""
    from .route import load_route
    return Path(load_route(route_path).root)


def run_tool(args: Dict[str, Any], *, workspace: Any,
             may_read: Gate = None, may_write: Gate = None) -> Dict[str, Any]:
    """Run one ``gibbs_profile`` call; always returns a dict with ``ok``."""
    from . import cli

    action = str((args or {}).get("action") or "")
    ws = Path(workspace)
    try:
        if action == "propose":
            if not str(args.get("root") or "").strip():
                raise GibbsProfileError("propose needs 'root', the folder "
                                        "of finished outputs")
            root = _path(ws, args.get("root"), "")
            out = _path(ws, args.get("route"), "route.yaml")
            _admit(may_read, root, "reading")
            _admit(may_write, out, "writing")
            result = cli.propose(root, out, title=str(args.get("title") or ""))
        elif action == "check":
            route = _path(ws, args.get("route"), "route.yaml")
            _admit(may_read, route, "reading")
            _admit(may_read, _route_root(route), "reading")
            result = cli.check(route)
        elif action == "export":
            route = _path(ws, args.get("route"), "route.yaml")
            out_dir = _path(ws, args.get("out_dir"), "gibbs_profile")
            _admit(may_read, route, "reading")
            _admit(may_read, _route_root(route), "reading")
            formats = cli._split_formats(args.get("formats"))
            from .export import FORMATS
            for name in formats:
                if name in FORMATS:       # an unknown one is refused by export
                    _admit(may_write, out_dir / FORMATS[name], "writing")
            result = cli.export(
                route, out_dir,
                formats=formats,
                units=(str(args["units"]) if args.get("units") else None),
                allow_missing=bool(args.get("allow_missing")))
        else:
            raise GibbsProfileError(
                f"unknown action {action!r}; the actions are propose, "
                f"check, export")
    except GibbsProfileError as exc:
        return {"ok": False, "action": action, "error": str(exc)}
    return {"ok": True, "action": action, **result}
