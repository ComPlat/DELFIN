"""One funnel behind every constructor: build -> SELECTION -> screen -> opt -> refine.

``smiles_converter=MANTA`` with only the older MANTA_* keys keeps its own route
(``pipeline._run_guppy_for_smiles`` -> ``guppy_sampling.run_sampling``), byte
for byte as before.  This module runs when a CONTROL file asks for something
that route never did:

* ``smiles_converter=AUTO`` -- the measured pair, MANTA2 + Molassembler, each
  building its full ensemble; WEDDELL picks (:mod:`delfin.common.auto_builder`);
* ``smiles_converter=BEST`` -- whatever the best-version resolver names
  (``cli_manta.best_construction``; today MANTA2);
* any constructor (MANTA included) with ``SELECTION``, ``PRESET`` or one of the
  funnel keys new with this module (``MANTA_SCREEN_ORDER``, ``MANTA_SPIN_CARRY``,
  ``MANTA_SPIN_WINDOW``, ``MANTA_BRANCHES``, ``MANTA_OPT=xtb_held_shell``,
  ``AUTO_THOROUGH``).

The older MANTA_* keys alone never switch a non-MANTA constructor onto the
funnel: CONTROL files written from the template carry them for every
converter, where they did nothing, and they must keep doing nothing there.

Folders: ``SELECT/`` (the WEDDELL selection and its report), ``GUPPY/`` (the
funnel, the same folder and files as the MANTA route), and with
``MANTA_BRANCHES`` > 1 ``BRANCH_NN_isoX_cY[_HARD]/``, one ready-to-run job per
survivor.  The job folder itself continues with the winner, as always.

GUPPY = geometry, OCCUPIER = spin.  The funnel hands on coordinates and
nothing else: no multiplicity list, order, pruning or broken-symmetry hint
reaches OCCUPIER, which keeps its own parity-based sequences and selection
rules.  ``MANTA_SPIN_CARRY`` only writes the advisory ``GUPPY/spin_carry.json``.
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

logger = logging.getLogger(__name__)

__all__ = ["FunnelPlan", "funnel_plan", "run_constructor_funnel", "build_pool",
           "write_branches", "branch_folder_name"]

_TRUE = {"yes", "y", "true", "1", "on"}


def _key_text(config: Mapping[str, Any], key: str) -> str:
    value = config.get(key)
    text = "" if value is None else str(value).strip()
    if text.startswith("[") and text.endswith("]"):
        return ""
    return text


@dataclass
class FunnelPlan:
    """What the constructor funnel will do, read from CONTROL once."""
    converter: str
    tools: List[str] = field(default_factory=list)
    substitutable: bool = False
    selection: Any = None                     # selection.SelectionSettings
    screen_order: str = "energy"
    spin_carry: Optional[int] = None
    spin_window_kcal: Optional[float] = None
    branches: int = 1
    thorough: bool = False
    multiplicity_override: Optional[int] = None
    best: Optional[Dict[str, Any]] = None
    notes: List[str] = field(default_factory=list)
    left_out: List[str] = field(default_factory=list)   # AUTO: no route member, no fallback


def _positive_int(config: Mapping[str, Any], key: str) -> Optional[int]:
    text = _key_text(config, key)
    if not text:
        return None
    try:
        value = int(float(text))
    except (TypeError, ValueError):
        return None
    return value if value >= 1 else None


def _funnel_multiplicity_override(config: Mapping[str, Any]) -> Optional[int]:
    """A multiplicity CONTROL names for the structure: multiplicity_global_opt,
    else multiplicity_0.  On the funnel it overrides MANTA_MULTIPLICITIES."""
    for key in ("multiplicity_global_opt", "multiplicity_0"):
        value = _positive_int(config, key)
        if value is not None:
            return value
    return None


def funnel_plan(config: Mapping[str, Any], converter: str, smiles: str = "") -> FunnelPlan:
    """The plan for *converter* under *config*; resolves AUTO's tools and BEST."""
    from delfin.workflows.selection import selection_settings

    plan = FunnelPlan(converter=converter)
    plan.thorough = _key_text(config, "AUTO_THOROUGH").lower() in _TRUE
    route_converter = converter
    if converter == "BEST":
        from delfin.common.best_version import best_construction
        plan.best = best_construction(smiles)
        named = str(plan.best.get("constructor") or "manta").strip().lower()
        plan.notes.append(f"BEST resolved by {plan.best.get('resolver')}: {named}")
        if named == "auto":
            route_converter = "AUTO"
        else:
            plan.tools = ["manta2"]
    if route_converter == "AUTO":
        from delfin.common import auto_builder
        if plan.best is None:
            from delfin.common.best_version import best_construction
            plan.best = best_construction(smiles)
        installed = auto_builder.installed_tools()
        route_keys = {key: _key_text(config, key)
                      for key in ("AUTO_ORGANIC_ROUTE", "ETKDG_CONFORMERS")}
        plan.tools = auto_builder.route(smiles, installed, thorough=plan.thorough,
                                        note=plan.notes.append, environ=route_keys)
        # what the route left out is no fallback either (auto_builder.organic_left_out)
        plan.left_out = list(auto_builder.organic_left_out(smiles, route_keys))
        plan.substitutable = True
        plan.notes.append(f"AUTO ({auto_builder.RULE_TABLE_VERSION}): "
                          f"{' + '.join(plan.tools)} build; installed: {', '.join(installed)}")
    elif converter != "BEST":
        plan.tools = [converter.lower()]

    sel = selection_settings(config)
    if converter in ("AUTO", "BEST") and not _key_text(config, "SELECTION"):
        # AUTO means "WEDDELL picks"; an explicit SELECTION=NONE still wins.
        sel.mode = "WEDDELL"
    plan.selection = sel
    order = _key_text(config, "MANTA_SCREEN_ORDER").lower()
    if order:
        plan.screen_order = order if order in ("energy", "weddell") else "energy"
    else:
        # Unset: the selection decides.  WEDDELL ranked the isomers, and the
        # measured basis says GFN2 does not pick the crystal isomer (lowest
        # GFN2 58.8 % vs WEDDELL top-1 60.4 %), so the screen keeps WEDDELL's
        # order and ranks only inside one isomer.  An explicit
        # MANTA_SCREEN_ORDER=ENERGY still wins.
        plan.screen_order = "weddell" if sel.is_weddell else "energy"
        if sel.is_weddell:
            plan.notes.append("MANTA_SCREEN_ORDER unset: the screen keeps WEDDELL's "
                              "isomer order and orders by energy only inside one "
                              "isomer -- GFN2 does not pick the crystal isomer "
                              "(lowest GFN2 58.8 % vs WEDDELL top-1 60.4 %)")
    if plan.screen_order == "weddell" and not sel.is_weddell:
        plan.notes.append("MANTA_SCREEN_ORDER=WEDDELL needs SELECTION=WEDDELL for an "
                          "isomer order; the screen orders by energy")
        plan.screen_order = "energy"
    plan.spin_carry = _positive_int(config, "MANTA_SPIN_CARRY")
    window = _key_text(config, "MANTA_SPIN_WINDOW")
    try:
        plan.spin_window_kcal = float(window) if window else None
    except ValueError:
        plan.spin_window_kcal = None
    plan.branches = _positive_int(config, "MANTA_BRANCHES") or 1
    plan.multiplicity_override = _funnel_multiplicity_override(config)
    return plan


# --------------------------------------------------------------------------
# Building the pool
# --------------------------------------------------------------------------

def _coord_rows_of(body: str) -> List[str]:
    return [ln.rstrip() for ln in str(body or "").splitlines() if ln.strip()]


def _build_one(tool: str, smiles: str, settings: Mapping[str, Any],
               config: Mapping[str, Any], best: Optional[Mapping[str, Any]]
               ) -> Tuple[List[Tuple[List[str], str]], Optional[str], Optional[Dict[str, Any]]]:
    """``([(coord_rows, label), ...], error, deadline_cut)`` for one tool's full ensemble.

    ``deadline_cut`` is ``None`` unless a time limit cut the ensemble short
    (an external builder's report, :func:`external_builders.build_frames`),
    also when the limit left no frame; the frames it did build come back
    either way."""
    from delfin import guppy_sampling as sampling

    if tool == "manta":
        starts = sampling._collect_start_geometries(
            smiles, runs=settings["runs"], seed=settings["seed"],
            prephase_parallel_jobs=max(1, min(settings["parallel_jobs"], settings["pal"])),
            start_strategy=settings["start_strategy"], max_isomers=settings["max_isomers"],
            builder_options=settings["build_options"])
        frames = [(list(s[1]), s[2] or s[3]) for s in starts if s[1]]
        return frames, (None if frames else "MANTA built no frame"), None
    if tool == "manta2":
        from delfin.cli_manta import construction_env
        from delfin.common.manta_build import build_isomers_isolated
        b = dict(best or {})
        kwargs: Dict[str, Any] = {
            "max_isomers": int(b.get("max_isomers") or 100000),
            "collapse_label_variants": bool(b.get("collapse", False)),
            "quality_mode": b.get("quality_mode") or "extreme",
            "apply_uff": bool(b.get("apply_uff", True)),
            "deterministic": bool(b.get("deterministic", True)),
            "include_binding_mode_isomers": True,
        }
        for key in ("seeds_override", "num_confs"):
            if b.get(key) is not None:
                kwargs[key] = b[key]
        env = construction_env(str(b.get("construction") or "champion"),
                               manta2=bool(b.get("manta2_rebuild", True)))
        results, error = build_isomers_isolated(smiles, kwargs,
                                                timeout=sampling._manta_build_timeout(),
                                                env=env)
        frames = [(_coord_rows_of(x), f"MANTA2 {label or ''}".strip())
                  for x, label in results or [] if _coord_rows_of(x)]
        if error and not frames:
            return [], str(error), None
        return frames, (None if frames else "MANTA2 built no frame"), None
    if tool in ("quick", "normal"):
        from delfin.smiles_converter import smiles_to_xyz, smiles_to_xyz_quick
        xyz, error = (smiles_to_xyz_quick(smiles) if tool == "quick" else smiles_to_xyz(smiles))
        if error and tool == "normal":
            xyz, error = smiles_to_xyz_quick(smiles)
        if error or not xyz:
            return [], str(error or f"{tool.upper()} built no frame"), None
        return [(_coord_rows_of(xyz), tool.upper())], None, None
    from delfin.common import external_builders
    options = None
    if tool == "mecobi" and _key_text(config, "MECOBI_RELAX").lower() in ("no", "false", "0", "off"):
        options = {"relax": False}
    if tool == "etkdg" and _key_text(config, "ETKDG_CONFORMERS"):
        options = {"conformers": _key_text(config, "ETKDG_CONFORMERS")}
    cut: Dict[str, Any] = {}
    frames, error = external_builders.build_frames(tool, smiles, options=options, report=cut)
    out = [(_coord_rows_of(body), label) for body, _n, label in frames or []
           if _coord_rows_of(body)]
    if error and not out:
        return [], str(error), (cut or None)
    return out, (None if out else f"{tool} built no frame"), (cut or None)


def build_pool(smiles: str, plan: FunnelPlan, settings: Mapping[str, Any],
               config: Mapping[str, Any], deadline_cuts: Optional[List[Dict[str, Any]]] = None):
    """Every planned tool's ensemble, pooled; substitutes a failed tool under AUTO.

    Returns ``(candidates, log)``: selection :class:`Candidate` objects in pool
    order (tool preference, then each tool's emitted order) and one line per
    build, failure and substitution.  A build a time limit cut short keeps its
    frames (if any), logs one WARNING and is appended to *deadline_cuts* (when
    given); one the limit left without a frame also fails and is substituted
    as before.
    """
    from delfin.common.auto_builder import TOOL_PREFERENCE, installed_tools, substitute_for
    from delfin.workflows.selection import Candidate, deadline_cut_line

    log: List[str] = []
    planned = list(plan.tools)
    built: Dict[str, List[Tuple[List[str], str]]] = {}
    queue = list(planned)
    installed = installed_tools() if plan.substitutable else []
    while queue:
        tool = queue.pop(0)
        cut = None
        try:
            frames, error, *more = _build_one(tool, smiles, settings, config, plan.best)
            cut = more[0] if more else None
        except Exception as exc:                    # noqa: BLE001 - logged, substituted
            frames, error = [], f"{type(exc).__name__}: {exc}"
        if frames:
            built[tool] = frames
            log.append(f"{tool}: {len(frames)} frame(s)")
            from delfin.common.external_builders import partial_ensemble_note
            note = partial_ensemble_note(label for _rows, label in frames)
            if note:
                log.append(f"{tool}: {note}")
            logger.info("Constructor funnel: %s built %d frame(s).", tool, len(frames))
        if cut:
            # A cut build is recorded whether it kept frames or the limit left
            # none (then it failed because of the limit, said below too).
            # deadline_truncated is the run's flag, not part of an entry.
            entry = {k: v for k, v in cut.items() if k != "deadline_truncated"}
            logger.warning("Constructor funnel: %s", deadline_cut_line(entry))
            if deadline_cuts is not None:
                deadline_cuts.append(entry)
        if frames:
            continue
        log.append(f"{tool} failed: {error}")
        logger.warning("Constructor funnel: %s failed on this molecule: %s", tool, error)
        if plan.substitutable:
            sub = substitute_for(tool, planned, installed, plan.left_out)
            if sub is not None:
                planned.append(sub)
                queue.append(sub)
                log.append(f"{tool} -> {sub} (fallback)")
                logger.warning("Constructor funnel: %s takes over from %s.", sub, tool)
    if not built and plan.substitutable and "normal" not in planned:
        planned.append("normal")
        log.append("no tool built a frame -> normal (last resort)")
        logger.warning("Constructor funnel: no constructor built a frame; NORMAL is the "
                       "last resort.")
        frames, error, *_more = _build_one("normal", smiles, settings, config, plan.best)
        if frames:
            built["normal"] = frames
            log.append(f"normal: {len(frames)} frame(s)")
        else:
            log.append(f"normal failed: {error}")

    def _preference(tool: str) -> int:
        name = "manta2" if tool == "manta" else tool
        return TOOL_PREFERENCE.index(name) if name in TOOL_PREFERENCE else len(TOOL_PREFERENCE)

    candidates: List[Any] = []
    for tool in sorted(built, key=lambda t: (_preference(t), planned.index(t))):
        for emitted, (rows, label) in enumerate(built[tool]):
            candidates.append(Candidate(index=len(candidates), coords=rows, label=label,
                                        tool=tool, tool_rank=_preference(tool), emitted=emitted))
    return candidates, log


# --------------------------------------------------------------------------
# Branches
# --------------------------------------------------------------------------

def branch_folder_name(number: int, isomer: Optional[int], conformer: Optional[int],
                       hard: bool) -> str:
    """``BRANCH_NN_isoX_cY`` with ``_HARD`` when the frame carries a hard finding."""
    name = (f"BRANCH_{int(number):02d}_iso{isomer if isomer else 0}"
            f"_c{conformer if conformer else 0}")
    return name + ("_HARD" if hard else "")


_KEY_LINE = re.compile(r"^(\s*)([A-Za-z0-9_]+)(\s*=)(.*)$")


def _branch_control(control_text: str) -> str:
    """The job's CONTROL for one branch: the same file -- charge, method and
    every other key unchanged -- except that the geometry comes from the
    branch's input.txt (coordinates, so nothing is built again) and the branch
    does not branch again."""
    out: List[str] = []
    seen = set()
    for line in control_text.splitlines():
        match = _KEY_LINE.match(line)
        key = match.group(2) if match else None
        if key == "input_file":
            line = f"{match.group(1)}input_file{match.group(3)}input.txt"
        elif key == "SMILES":
            line = f"{match.group(1)}SMILES{match.group(3)}"
        elif key == "MANTA_BRANCHES":
            line = f"{match.group(1)}MANTA_BRANCHES{match.group(3)}1"
        if key:
            seen.add(key)
        out.append(line)
    if "input_file" not in seen:
        out.insert(0, "input_file=input.txt")
    return "\n".join(out) + "\n"


def write_branches(job: Path, survivors: Sequence[Dict[str, Any]], control_text: str) -> List[Path]:
    """One ready-to-run job folder per survivor (``delfin`` runs it as it is).

    Each *survivor* is ``{coords, label, isomer_rank, conformer_rank, hard,
    energy_eh, multiplicity}``.  Branch 01 is the geometry the job folder
    itself continues with.  ``multiplicity`` in ``branch.json`` records the
    spin state the geometry was optimised at; the branch's CONTROL is the
    job's own, so OCCUPIER decides the spin there as everywhere else.
    """
    folders: List[Path] = []
    for number, surv in enumerate(survivors, start=1):
        folder = job / branch_folder_name(number, surv.get("isomer_rank"),
                                          surv.get("conformer_rank"), bool(surv.get("hard")))
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "CONTROL.txt").write_text(_branch_control(control_text), encoding="utf-8")
        (folder / "input.txt").write_text("\n".join(surv["coords"]) + "\n", encoding="utf-8")
        record = {k: v for k, v in surv.items() if k != "coords"}
        record["branch"] = number
        record["continues_in_job_folder"] = number == 1
        (folder / "branch.json").write_text(json.dumps(record, indent=2, default=str) + "\n",
                                            encoding="utf-8")
        folders.append(folder)
    return folders


# --------------------------------------------------------------------------
# The run
# --------------------------------------------------------------------------

def winner_frame_identity(cand) -> Dict[str, Any]:
    """The built frame a winner came from: pool place, tool, emitted order and a
    hash of its coordinates as built (before the funnel's optimisation).

    A label does not name one frame (MANTA2 emits several frames under one
    label), so this is how a cut run's winner is compared with an uncut run's.
    """
    import hashlib
    rows = "\n".join(" ".join(str(r).split()) for r in (cand.coords or []))
    return {"pool_index": cand.index, "tool": cand.tool, "emitted": cand.emitted,
            "label": cand.label,
            "geometry_sha256_16": hashlib.sha256(rows.encode("utf-8")).hexdigest()[:16]}
def _selection_energy_context(smiles, plan, funnel_cfg, settings, candidates):
    """SELECTION_ENERGY's charge and multiplicities: the screen's own (None when off)."""
    if plan.selection.energy_method in ("", "none") or not candidates:
        return None
    from delfin.workflows.selection_energy import funnel_energy_context
    return funnel_energy_context(
        smiles, candidates[0].coords, multiplicities=funnel_cfg["multiplicities"] or (),
        override=plan.multiplicity_override, rank_multiplicity=funnel_cfg["multiplicity"],
        solvent=settings["manta_solvent"])


def _energy_summary(record):
    if record is None:
        return None
    from delfin.workflows.selection_energy import energy_summary
    return energy_summary(record)


def _write_funnel_start_info(smiles, start_path, *, survivors,
                            isomer_rank, settings, versions, deadline_cuts=None,
                            selection_energy=None) -> None:
    """Write start_info.json beside the winner frame (best-effort, never raises).

    Every value comes from what actually ran: the tool that built the winner,
    its judge reading (the WEDDELL verdict), the funnel's screen/opt/refine
    settings, the winner frame's energy, the multiplicity the geometry was
    made at -- recorded as geometry-only, OCCUPIER decides the spin.  A
    failure to build the info file must never fail the geometry: the frame
    in start.txt is the result, the info file is its provenance.
    """
    try:
        from delfin.workflows.pipeline import write_start_info_json, _refine_that_ran

        winner, item = survivors[0][0], survivors[0][1]
        judge = getattr(winner, "judge", {}) or {}
        n_hard = judge.get("n_hard")
        n_findings = judge.get("n_findings")
        if n_hard is not None and n_findings is not None:
            verdict = {"hard": int(n_hard),
                       "soft": max(0, int(n_findings) - int(n_hard))}
        else:
            verdict = None

        geometry_mult = None
        if item is not None and len(item) > 4:
            geometry_mult = survivors[0][2]
        energy = None
        if item is not None and item[0] is not None:
            energy = {"value": item[0], "method": settings.get("method")}

        payload = {
            "constructor": (winner.tool if winner else None) or "normal",
            "constructor_version": versions.get("manta") or None
                                   if versions else None,
            "frame_label": winner.label if winner else None,
            "isomer_key": winner.isomer_key if winner else None,
            # The winner's own rank.  isomer_rank maps run index ->
            # rank, and run 1 is not necessarily the winner; the winner's
            # run index lives in survivors[0][1][3] (guppy_sampling sorts
            # the survivors by the winner's rank).
            # The winner's own rank: the dict maps run position -> rank,
            # so the lookup key is the winner's position
            # (survivors[0][1][3]); when it is absent -- energy mode, the
            # ranks_nothing path (survivors carry None), or a rank the
            # funnel never screened -- the Candidate's own rank is the
            # honest value.  Never run 1's rank: run 1 is not necessarily
            # the winner.
            "isomer_rank": (winner.isomer_rank if winner else None)
                           if isomer_rank is None
                           else isomer_rank.get(
                               survivors[0][1][3]
                               if survivors[0][1] is not None else None,
                               winner.isomer_rank if winner else None),
              "weddell_verdict": verdict,
              "weddell_config": versions.get("weddell_config") or None
                                if versions else None,
              "methods": {
                "screen": str(settings["selection"]["screen"]),
                "opt": settings["selection"]["optimise"],
                # What actually ran, through the one shared helper the
                # pipeline writer uses: the funnel's refine signal is
                # goat_topk (selection's refine_topk), and the GOAT
                # summary -- when one exists -- carries winner_source.
                "refine": _refine_that_ran(
                              settings["selection"],
                              _goat_summary(start_path)),
            },
            "energy": energy,
            "multiplicity": {
                "value": geometry_mult,
                "note": "geometry-only; OCCUPIER decides the spin",
            },
            "point_group": _frame_point_group(start_path),
            "smiles": smiles,
        }
        if deadline_cuts:
            # Only a run a time limit cut carries these keys: an uncut run's
            # file is byte-identical to before.
            payload["deadline_truncated"] = True
            payload["deadline_cuts"] = [dict(c) for c in deadline_cuts]
            if winner is not None:
                # Which built frame won, beyond its label (one label can name
                # several frames): the frame to compare with an uncut run.
                payload["winner_frame"] = winner_frame_identity(winner)
        if selection_energy:
            payload["methods"]["selection_energy"] = selection_energy
        write_start_info_json(start_path, payload)
    except Exception as exc:                          # noqa: BLE001
        logger.warning("Constructor funnel: start_info.json not written (%s).",
                      type(exc).__name__)


def _frame_point_group(start_path: Path) -> Dict[str, Any]:
    """Forward to pipeline._frame_point_group (both routes share it)."""
    from delfin.workflows.pipeline import _frame_point_group as _pg
    return _pg(start_path)


def _goat_summary(start_path: Path) -> Dict[str, Any] | None:
    """The GOAT summary beside start.txt, or None when it does not exist.

    Shared by both writers through ``_refine_that_ran``: a missing summary
    means no refinement ran, which the provenance records as "none".
    """
    summary_path = start_path.parent / "GUPPY" / "guppy_goat_summary.json"
    if not summary_path.exists():
        return None
    try:
        return json.loads(summary_path.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return None


def run_constructor_funnel(smiles: str, start_path: Path, config: Dict[str, Any],
                           converter: str) -> None:
    """Build, select, funnel; write the winner to *start_path*.

    Raises ``RuntimeError`` when nothing could be built or ranked.
    """
    from delfin import guppy_sampling as sampling
    from delfin.workflows import pipeline

    job = start_path.parent
    workdir = job / "GUPPY"
    guppy_input = job / "guppy_input.txt"
    guppy_output = workdir / "GUPPY_try.xyz"
    best_coord = workdir / "best_coordniation.xyz"
    guppy_input.write_text(smiles + "\n", encoding="utf-8")

    settings = pipeline._manta_run_settings(config)
    plan = funnel_plan(config, converter, smiles)
    for note in plan.notes:
        logger.info("Constructor funnel: %s", note)
    funnel_cfg = settings["selection"]
    missing = sampling.orca_missing_for_optimise(funnel_cfg["optimise"], settings["method"])
    if missing:
        raise RuntimeError(missing)

    # Every stage a time limit cut short (a build, the WEDDELL judge): empty
    # unless one was, and then it goes into start_info.json and the report.
    deadline_cuts: List[Dict[str, Any]] = []
    candidates, build_log = build_pool(smiles, plan, settings, config,
                                       deadline_cuts=deadline_cuts)
    if not candidates:
        raise RuntimeError("no constructor built a frame: " + "; ".join(build_log))

    versions: Dict[str, Any] = {}
    if plan.selection.is_weddell or converter in ("AUTO", "BEST"):
        from delfin.common.best_version import resolved_versions
        versions = resolved_versions(smiles)

    energy_record = None
    if plan.selection.is_weddell:
        from delfin.workflows.selection import run_selection
        result = run_selection(candidates, smiles=smiles, settings=plan.selection,
                               workdir=job / "SELECT", versions=versions,
                               weddell_config=versions.get("weddell_config", "default"),
                               notes=plan.notes + build_log, deadline_cuts=deadline_cuts,
                               energy_context=_selection_energy_context(
                                   smiles, plan, funnel_cfg, settings, candidates))
        chosen, energy_record = result.selected, result.energy
    else:
        chosen = list(candidates)
        if plan.branches > 1:
            # Branch folders name the isomer; without a selection the same
            # identity numbers them in the builder's order.
            from delfin.workflows.selection import isomer_identity
            identity, _name = isomer_identity()
            seen: Dict[Any, int] = {}
            per: Dict[Any, int] = {}
            for cand in chosen:
                key = identity(cand.coords)
                key = key if key is not None else ("<no isomer key>",)
                seen.setdefault(key, len(seen) + 1)
                per[key] = per.get(key, 0) + 1
                cand.isomer_key = key
                cand.isomer_rank, cand.conformer_rank = seen[key], per[key]

    by_run: Dict[int, Any] = {}
    start_geometries = []
    for run_idx, cand in enumerate(chosen, start=1):
        start_geometries.append((run_idx, list(cand.coords), cand.label, cand.tool))
        by_run[run_idx] = cand
    isomer_rank = ({run_idx: (c.isomer_rank or 10 ** 6) for run_idx, c in by_run.items()}
                   if plan.screen_order == "weddell" else None)

    multiplicities = funnel_cfg["multiplicities"]
    if plan.multiplicity_override is not None:
        logger.info("Constructor funnel: CONTROL multiplicity %d overrides "
                    "MANTA_MULTIPLICITIES.", plan.multiplicity_override)
        multiplicities = [plan.multiplicity_override]

    screen = str(funnel_cfg["screen"] or "none").lower()
    optimise = str(funnel_cfg["optimise"] or "xtb").lower()
    ranks_nothing = screen in ("none", "clash") and optimise == "none"
    resolved_charge = sampling._derive_charge_from_smiles(smiles)
    config["_guppy_goat_completed"] = "no"
    outcome: Dict[str, Any] = {}

    guppy_settings = {
        "source": "CONTROL.txt",
        "mode": "constructor_funnel",
        "converter": converter,
        "smiles": smiles,
        "tools": plan.tools,
        "build_log": build_log,
        "notes": plan.notes,
        "resolved_versions": versions,
        "selection": {"mode": plan.selection.mode, "ranking": plan.selection.ranking,
                      "scope": plan.selection.scope, "top_k": plan.selection.top_k,
                      "conformers_per_isomer": plan.selection.conformers_per_isomer,
                      "keep_hard": plan.selection.keep_hard,
                      "max_frames": plan.selection.max_frames},
        "funnel": dict(funnel_cfg),
        "screen_order": plan.screen_order,
        "spin_carry": plan.spin_carry,
        "spin_window_kcal": plan.spin_window_kcal,
        "branches": plan.branches,
        "multiplicities": list(multiplicities or []),
        "frames_built": len(candidates),
        "frames_into_funnel": len(start_geometries),
        "pal": settings["pal"], "maxcore": settings["maxcore"],
        "method": settings["method"],
        "solvation": settings["manta_solvation"] or "gas phase",
        "start_file": start_path.name,
    }
    if energy_record is not None:
        guppy_settings["selection_energy"] = _energy_summary(energy_record)
    (job / "guppy_settings.json").write_text(json.dumps(guppy_settings, indent=2, default=str),
                                             encoding="utf-8")

    if ranks_nothing:
        # Nothing measures an energy: WEDDELL's (or the builder's) first frame
        # is the answer, and the run says so rather than failing.
        logger.info("Constructor funnel: MANTA_SCREEN=%s and MANTA_OPT=none rank nothing; "
                    "the first selected frame goes on.", screen)
        workdir.mkdir(parents=True, exist_ok=True)
        first = chosen[0]
        best_coord.write_text(f"{len(first.coords)}\n{first.tool} {first.label}\n"
                              + "\n".join(first.coords) + "\n", encoding="utf-8")
        survivors = [(c, None, None) for c in chosen]
    else:
        mol_template = None
        if sampling.RDKIT_AVAILABLE and smiles:
            try:
                mol_template = sampling._prepare_mol_for_embedding(smiles)
            except Exception:                       # noqa: BLE001
                mol_template = None
        ret = sampling.run_funnel(
            start_geometries,
            smiles=smiles, resolved_charge=resolved_charge, mol_template=mol_template,
            input_file=guppy_input, runs=settings["runs"], pal=settings["pal"],
            maxcore=settings["maxcore"], parallel_jobs=settings["parallel_jobs"],
            prephase_parallel_jobs=max(1, min(settings["parallel_jobs"], settings["pal"])),
            method=settings["method"], output_file=guppy_output, workdir=workdir,
            seed=settings["seed"], allow_partial=True, goat_topk=settings["goat_topk"],
            goat_parallel_jobs=settings["goat_parallel_jobs"],
            start_strategy=settings["start_strategy"], max_isomers=settings["max_isomers"],
            rmsd_cutoff=settings["rmsd_cutoff"],
            energy_window_kcal=settings["energy_window_kcal"],
            rank_multiplicity=funnel_cfg["multiplicity"],
            keep_frames=funnel_cfg["screen_keep"], screen_method=funnel_cfg["screen"],
            screen_explicit=funnel_cfg["screen_explicit"],
            screen_above=funnel_cfg["screen_above"], multiplicities=multiplicities,
            optimise=funnel_cfg["optimise"], refine=funnel_cfg["refine"],
            solvent=settings["manta_solvent"], solvation=settings["manta_solvation"],
            screen_order=plan.screen_order, isomer_rank=isomer_rank,
            spin_carry=plan.spin_carry, spin_window_kcal=plan.spin_window_kcal,
            outcome=outcome)
        if ret != 0:
            raise RuntimeError("the constructor funnel ranked nothing (see GUPPY/)")
        sampling._recorded_screen_method_writeback(
                                                job / "guppy_settings.json")
        origin = outcome.get("origin_of_run", {})
        survivors = []
        for item in outcome.get("survivors", []):
            cand = by_run.get(origin.get(item[3], item[3]))
            survivors.append((cand, item, sampling.multiplicity_of_label(
                item[4], outcome.get("multiplicity", 1))))
        summary_path = workdir / "guppy_goat_summary.json"
        if summary_path.exists():
            try:
                summary = json.loads(summary_path.read_text(encoding="utf-8"))
                if str(summary.get("winner_source", "")).strip().lower() == "goat":
                    config["_guppy_goat_completed"] = "yes"
            except Exception as exc:                # noqa: BLE001
                logger.warning("Failed to parse the GOAT summary (%s): %s", summary_path, exc)

    if not best_coord.exists():
        raise RuntimeError("the constructor funnel wrote no best_coordniation.xyz")
    lines = best_coord.read_text(encoding="utf-8").splitlines()
    coord_lines = [ln for ln in lines[2:] if ln.strip()]
    start_path.write_text("\n".join(coord_lines) + "\n", encoding="utf-8")
    logger.info("Constructor funnel: winner written to %s (%d atoms).", start_path.name,
                len(coord_lines))
    _write_funnel_start_info(smiles, start_path,
                             survivors=survivors, isomer_rank=isomer_rank,
                             settings=settings, versions=versions,
                             deadline_cuts=deadline_cuts,
                             selection_energy=_energy_summary(energy_record))

    if plan.branches > 1:
        rows = []
        for cand, item, mult in survivors[:plan.branches]:
            coords = list(item[2][:item[1]]) if item is not None else list(cand.coords)
            rows.append({
                "coords": coords,
                "label": item[4] if item is not None else (cand.label if cand else ""),
                "tool": cand.tool if cand else None,
                "isomer_rank": cand.isomer_rank if cand else None,
                "conformer_rank": cand.conformer_rank if cand else None,
                "hard": bool(cand.hard) if cand else False,
                "energy_eh": item[0] if item is not None else None,
                "multiplicity": mult,
            })
        control_path = job / "CONTROL.txt"
        control_text = control_path.read_text(encoding="utf-8") if control_path.exists() else ""
        folders = write_branches(job, rows, control_text)
        logger.info("Constructor funnel: %d branch folder(s) written (%s); the job folder "
                    "continues with branch 01. Run delfin in each of the others to follow "
                    "them.", len(folders), ", ".join(f.name for f in folders))
