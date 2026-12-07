"""The gibbs_profile agent tool: propose, draw, check."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

from delfin.gibbs_profile.types import GibbsProfileError

__all__ = ["TOOL_SCHEMA", "run_tool"]

TOOL_SCHEMA: Dict[str, Any] = {
    "name": "gibbs_profile",
    "description": "Build a Gibbs free-energy profile from finished calculations: propose reads outputs and writes route.yaml; draw builds the profile and exports JSON, CSV, figure and SI table; check validates a route.",
    "input_schema": {
        "type": "object",
        "properties": {
            "action": {"type": "string", "enum": ["propose", "draw", "check"]},
            "root": {"type": "string"},
            "route": {"type": "string"},
            "title": {"type": "string"},
            "out_dir": {"type": "string"},
            "formats": {"type": "array", "items": {"type": "string"}},
            "standard_state": {"type": "string", "enum": ["1atm", "1M"]},
            "units": {"type": "string", "enum": ["kcal/mol", "kJ/mol"]},
            "allow_missing": {"type": "boolean"},
        },
        "required": ["action"],
    },
}

def _workspace_path(workspace: Path, given: str, what: str) -> Path:
    """Resolve inside the workspace or the calculations directory, nowhere else."""
    candidate = Path(given or "")
    if candidate.is_absolute():
        from delfin.config import get_calc_directory
        calc_dir = Path(get_calc_directory())
        if not str(candidate).startswith(str(calc_dir)):
            raise GibbsProfileError(f"{what} {given!r} is outside the workspace and the calculations directory")
        return candidate
    resolved = (workspace / candidate).resolve()
    if not str(resolved).startswith(str(workspace.resolve())):
        raise GibbsProfileError(f"{what} {given!r} resolves outside the workspace")
    return resolved

def _fmt_dg(profile) -> List[str]:
    "Numbers with their unit and standard state, the text a model quotes."
    unit = profile.route.units
    standard = {"1M": "1 M", "1atm": "1 atm"}.get(
        profile.route.standard_state, profile.route.standard_state)
    out = []
    for point in profile.points:
        if point.dg_kcal is None:
            out.append(f"{point.state}: not computed")
        else:
            out.append(f"{point.state}: {point.dg_kcal:.2f} {unit} ({standard})")
    return out

_load_route = None
_with = None

def run_tool(args: Dict[str, Any], *, workspace: Path) -> Dict[str, Any]:
    """Dispatch gibbs_profile tool calls; refusals come back as {"ok": False}."""
    if _load_route is None:
        import delfin.gibbs_profile.cli as _cli_mod
        globals()["_load_route"] = _cli_mod._load_route
        globals()["_with"] = _cli_mod._with
    action = str(args.get("action") or "")
    workspace = Path(workspace)
    try:
        if action == "propose":
            return _propose(args, workspace)
        if action == "draw":
            return _draw(args, workspace)
        if action == "check":
            return _check(args, workspace)
        raise GibbsProfileError(f"unknown gibbs_profile action {action!r}")
    except GibbsProfileError as exc:
        return {"ok": False, "action": action, "error": str(exc)}

def _propose(args: Dict[str, Any], workspace: Path) -> Dict[str, Any]:
    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.route_io import propose_route, dump_route
    root = _workspace_path(workspace, str(args.get("root") or ""), "root")
    records = discover_records(root)
    route = propose_route(records, root=root, title=str(args.get("title") or root.name))
    out = dump_route(route, workspace / "route.yaml")
    return {"ok": True, "action": "propose", "route": out.name,
            "root": str(root), "states": [s.name for s in route.states],
                                   "warnings": list(route.warnings or ())}

def _draw(args: Dict[str, Any], workspace: Path) -> Dict[str, Any]:
    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.energies import build_profile
    from delfin.gibbs_profile.analysis import analyse
    from delfin.gibbs_profile.export import write_all
    route_path = _workspace_path(workspace, str(args.get("route") or "route.yaml"), "route")
    route = _load_route(route_path)
    if args.get("standard_state"):
        route = _with(route, standard_state=str(args["standard_state"]))
    if args.get("units"):
        route = _with(route, units=str(args["units"]))
    records = discover_records(Path(route.root))
    profile = build_profile(route, records, allow_missing=bool(args.get("allow_missing")))
    profile = analyse(profile)
    formats = args.get("formats") or ["json", "csv", "png", "svg", "si.csv"]
    out_dir = workspace / str(args.get("out_dir") or "profile")
    written = [str(p) for p in write_all(profile, out_dir, formats=formats)]
    return {"ok": True, "action": "draw", "delta_g": _fmt_dg(profile),
            "spans": [s.to_dict() for s in profile.spans],
            "selectivities": [s.to_dict() for s in profile.selectivities],
            "warnings": list(profile.warnings), "missing": list(profile.missing),
            "written": written, "units": profile.route.units,
            "standard_state": profile.route.standard_state}

def _check(args: Dict[str, Any], workspace: Path) -> Dict[str, Any]:
    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.energies import build_profile
    route_path = _workspace_path(workspace, str(args.get("route") or "route.yaml"), "route")
    route = _load_route(route_path)
    try:
        records = discover_records(Path(route.root))
        build_profile(route, records, allow_missing=False)
    except GibbsProfileError as exc:
        return {"ok": False, "action": "check", "problems": [str(exc)]}
    return {"ok": True, "action": "check", "route": route_path.name,
            "states": [s.name for s in route.states]}
