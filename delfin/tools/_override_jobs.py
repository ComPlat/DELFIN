"""The step a CONTROL ``keyword:<job>=`` override becomes in the science gate.

An override changes the level of ONE job (``orca_overrides.override_groups``
merges a named entry into the job of that name only). The chain rules can
compare it only as the kind of step the job really is:

* a job whose simple line optimises and runs frequencies is an Opt+Freq
  term of an energy difference (``orca_opt_freq``); one that only
  optimises is an ``orca_opt``. The redox steps and OCCUPIER candidates
  are such jobs, and so are the ESD state jobs: ``esd_input_generator``
  (``_create_state_input_delta_scf``, ``_hybrid1``, ``_tddft``) gives
  S1, T1, S2, ... the CONTROL's ``geom_opt`` plus FREQ/numFREQ when
  ``ESD_frequency`` is on (the default). ``calculate_dele_cm1`` builds the
  adiabatic DELE = E(S1) - E(S0) at the two optimised geometries, and the
  state Hessians go into ESD(FLUOR/PHOSP/ISC/IC) beside the S0 one, so a
  state job at another level than ESD's S0 is a warning, not an info;
* an ESD rate job (``S1_T1_ISC_msp1``, ``S1_S0_FLUOR``, ``T1_S0_PHOSP``,
  ``S1_S0_IC``: ``ESD(...)`` on its simple line) reads the Hessians of its
  two states and must share their level;
* only a truly vertical job -- a TD-DFT check on a fixed geometry, no OPT
  on its line (``S1_TDDFT``) -- is an ``orca_tddft`` step, an info.

The job's own simple line decides where the run folder already holds the
job's input; otherwise the job's name and the CONTROL keys the generator
reads (``geom_opt``, ``ESD_frequency``) do.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

from delfin.common.orca_input import keyword_family
from delfin.common.orca_overrides import is_excited_state_job

#: The label of the reference step that stands for ESD's own S0 job (and the
#: state jobs no override moves) at the CONTROL's base level.
ESD_S0 = "CONTROL/ESD S0"

_RATE_TOKENS = frozenset({"isc", "ic", "fluor", "phosp"})
_STATE = re.compile(r"^[st]\d+$")


def _on(value: Any, default: str = "yes") -> bool:
    return str(value if value is not None else default).strip().lower() in (
        "yes", "true", "1", "on")


def _kind_of_line(line: str, esd: bool) -> str:
    """The step kind a job's own ``!`` simple line says it is."""
    tokens = line.lstrip().lstrip("!").split()
    if any(t.upper().startswith("ESD(") for t in tokens):
        return "orca_esd_rate"
    fams = {keyword_family(t) for t in tokens}
    if "optimisation level" in fams:
        return "orca_opt_freq" if "frequency" in fams else "orca_opt"
    return "orca_tddft" if esd else "orca_sp"


def _kind_of_name(target: str, cfg: Mapping[str, Any]) -> str:
    """The step kind by the job's name, the generator's own rules."""
    parts = target.lower().split("_")
    if _RATE_TOKENS & set(parts[1:]):
        return "orca_esd_rate"
    if len(parts) == 2 and parts[1] == "tddft":
        return "orca_tddft"                 # {state}_TDDFT: the vertical check
    if parts[1:] == ["first", "tddft"]:
        return "orca_opt"                   # hybrid1 step 1: OPT without FREQ
    freq = _on(cfg.get("ESD_frequency")) or (
        parts[0] == "s0" and bool(cfg.get("oxidation_steps") or cfg.get("reduction_steps")))
    return "orca_opt_freq" if freq else "orca_opt"


def job_simple_lines(base_dir: Optional[Path], targets: List[str]) -> Dict[str, str]:
    """The ``!`` line of each target's input already in the run folder
    (``<base>/ESD/<job>.inp`` or ``<base>/<job>.inp``), by lower-case name."""
    out: Dict[str, str] = {}
    if base_dir is None:
        return out
    for folder in (Path(base_dir) / "ESD", Path(base_dir)):
        try:
            inputs = {p.stem.lower(): p for p in folder.glob("*.inp")}
        except OSError:
            continue
        for target in targets:
            path = inputs.get(target.lower())
            if target.lower() in out or path is None:
                continue
            try:
                for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
                    if line.lstrip().startswith("!"):
                        out[target.lower()] = line
                        break
            except OSError:
                continue
    return out


def override_steps(cfg: Mapping[str, Any], kwargs: Dict[str, Any],
                   freq_kwargs: Dict[str, Any], deltas: List[Dict[str, Any]],
                   job_lines: Optional[Mapping[str, str]] = None) -> List[Dict[str, Any]]:
    """One step per level override, of the kind its job is (module doc)."""
    job_lines = job_lines or {}
    planned: List[Tuple[str, str, Dict[str, Any]]] = []
    for delta in deltas:
        delta = dict(delta)
        target = delta.pop("_target", "")
        esd = is_excited_state_job(target)
        line = job_lines.get(target.lower())
        if line is not None:
            kind = _kind_of_line(line, esd)
        elif esd:
            kind = _kind_of_name(target, cfg)
        else:
            kind = "orca_opt_freq"           # a redox step / OCCUPIER candidate
        planned.append((target, kind, delta))

    label_of = {t.split("_")[0]: f"CONTROL/keyword:{t}" for t, k, _ in planned
                if _STATE.match(t) and k in ("orca_opt_freq", "orca_opt")}
    steps: List[Dict[str, Any]] = []
    esd_jobs = [t for t, _, _ in planned if is_excited_state_job(t)]
    if esd_jobs and "s0" not in label_of and _on(cfg.get("ESD_modul"), "no"):
        s0_kind = _kind_of_name("s0", cfg)
        steps.append({"step": s0_kind, "label": ESD_S0,
                      "kwargs": dict(freq_kwargs if s0_kind == "orca_opt_freq" else kwargs)})
    for target, kind, delta in planned:
        base = freq_kwargs if kind == "orca_opt_freq" else kwargs
        over = dict(base)
        over.update(delta)
        step: Dict[str, Any] = {"step": kind, "label": f"CONTROL/keyword:{target}",
                                "kwargs": over}
        if is_excited_state_job(target) and kind in ("orca_opt_freq", "orca_opt") \
                and target.split("_")[0] != "s0":
            step["pairs_with"] = [label_of.get("s0", ESD_S0)]
            step["pairs_why"] = ("is an optimised excited state whose energy and "
                                 "Hessian pair with")
        elif kind == "orca_esd_rate":
            states = target.split("_")[:2]
            step["pairs_with"] = list(dict.fromkeys(
                label_of.get(s, ESD_S0) for s in states))
            step["pairs_why"] = "reads the Hessian of"
        steps.append(step)
    return steps


__all__ = ["ESD_S0", "job_simple_lines", "override_steps"]
