"""An MLIP GOAT in a GPU job of its own; the rest of the workflow on CPUs.

A CONTROL.txt with ``global_opt_method=mlip:<backend>`` on cuda ran the whole
workflow in one job on a GPU node: GOAT took minutes of it, the DFT after it
(OCCUPIER, frequencies, IMAG, ...) held the GPU for the rest while it idled,
and the job waited in the GPU queue for all of it. The job submission
(``SlurmJobBackend.submit_delfin``) now sends two jobs:

1. ``DELFIN_WORKFLOW_STAGE=global-opt`` on a GPU: the workflow runs up to and
   including GOAT, records its result in :data:`MARKER` and ends (exit 0);
2. ``DELFIN_WORKFLOW_STAGE=after-global-opt`` on the CPU partitions,
   ``--dependency=afterok`` on the first: the workflow keeps the structure
   GOAT left in ``start.txt`` -- the way a recalc keeps a built structure --
   and runs everything after it.

The marker holds a fingerprint of what GOAT was computed from (the input
file and the CONTROL keys that reach GOAT) and of the ``start.txt`` it left.
The second job refuses to start from a structure whose fingerprint does not
match: a CONTROL edited between the jobs in a key that reaches GOAT, or a
``start.txt`` changed by hand, stops it with the reason instead of running
the DFT on a structure that is not GOAT's result for this CONTROL.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Mapping, Optional

from delfin.mlp_tools.goat_gpu_submit import control_values, mlip_goat_method

STAGE_ENV = "DELFIN_WORKFLOW_STAGE"
GLOBAL_OPT = "global-opt"
AFTER_GLOBAL_OPT = "after-global-opt"
MARKER = "GLOBAL_OPT_STAGE.json"
#: CONTROL: ``yes`` (default) splits an MLIP GOAT run, ``no`` keeps one GPU job.
SPLIT_KEY = "global_opt_gpu_stage"
#: CONTROL: time limit of the GPU job; empty = :data:`DEFAULT_STAGE_TIME`.
TIME_KEY = "global_opt_time_limit"
#: The GPU job's time limit when CONTROL sets none. A cluster's 30-minute
#: GPU partitions start a job within hours, when longer jobs wait for weeks
#: (measured 2026-12-08: 30 min jobs within a day, longer ones 10 days and
#: more). GOAT of 17 atoms with aimnet2 took 10 min; a GOAT that needs
#: longer ends the GPU job, and its log says to set ``global_opt_time_limit``.
DEFAULT_STAGE_TIME = "00:30:00"

#: The CONTROL keys whose value reaches GOAT or the structure it starts from.
_GOAT_INPUT_KEYS = (
    "input_file", "charge", "method", "multiplicity_global_opt", "multiplicity_0",
    "smiles_converter", "mlp_preopt", "xTB_method", "XTB_OPT", "XTB_preOPT",
    "XTB_GOAT", "global_optimizer", "global_opt_method", "global_opt_mlip_model",
    "global_opt_mlip_provider", "global_opt_mlip_device", "goat_max_workers",
)
#: The workflow methods whose phases stop after GOAT (delfin/workflows/pipeline.py).
_SPLIT_METHODS = {"classic", "manually", "occupier"}


class GlobalOptStageDone(Exception):
    """The GPU job's part is done: GOAT finished and its result is recorded."""


def current_stage(env: Optional[Mapping[str, str]] = None) -> str:
    """:data:`GLOBAL_OPT`, :data:`AFTER_GLOBAL_OPT` or "" (one job runs it all)."""
    value = str((os.environ if env is None else env).get(STAGE_ENV, "")).strip().lower()
    return value if value in (GLOBAL_OPT, AFTER_GLOBAL_OPT) else ""


def _input_name(values: Mapping[str, str]) -> str:
    return values.get("input_file") or "input.txt"


def split_applies(control_text: str) -> str:
    """``mlip:<backend>`` when this CONTROL's run is sent as a GPU and a CPU job, else "".

    Only an MLIP GOAT on cuda (delfin.mlp_tools.goat_gpu_submit) in the
    classic, manually or OCCUPIER workflow, whose phases stop after GOAT.
    Not with ``global_opt_gpu_stage=no``; not with a stability constant,
    which runs GOATs of its own later in the workflow; not when the input
    file is ``start.txt``, the file GOAT writes its result to.
    """
    method = mlip_goat_method(control_text)
    if not method:
        return ""
    values = control_values(control_text)
    if values.get(SPLIT_KEY, "").lower() in ("no", "false", "off", "0"):
        return ""
    if values.get("method", "").lower() not in _SPLIT_METHODS:
        return ""
    if values.get("stability_constant", "").lower() == "yes":
        return ""
    if Path(_input_name(values)).name == "start.txt":
        return ""
    return method


def _seconds(limit: str) -> Optional[int]:
    """A SLURM time limit in seconds; None when it is unlimited or unreadable."""
    from delfin.slurm_submit import normalize_time_limit

    try:
        text = normalize_time_limit(limit)
    except ValueError:
        return None
    if text in ("UNLIMITED", "INFINITE"):
        return None
    days = 0
    if "-" in text:
        head, text = text.split("-", 1)
        days = int(head)
        # days-hours, days-hours:minutes, days-hours:minutes:seconds
        parts = [int(part) for part in text.split(":")] + [0, 0]
        hours, minutes, seconds = parts[:3]
    else:
        # minutes, minutes:seconds, hours:minutes:seconds
        parts = [int(part) for part in text.split(":")]
        if len(parts) == 3:
            hours, minutes, seconds = parts
        else:
            hours, minutes, seconds = 0, parts[0], (parts[1] if len(parts) > 1 else 0)
    return days * 86400 + hours * 3600 + minutes * 60 + seconds


def stage_time_limit(control_text: str, workflow_time_limit: str) -> str:
    """The GPU job's time limit.

    ``global_opt_time_limit`` when CONTROL sets one, else
    :data:`DEFAULT_STAGE_TIME`, or the workflow's own limit when that is
    shorter still.
    """
    configured = control_values(control_text).get(TIME_KEY)
    if configured:
        return configured
    workflow = _seconds(workflow_time_limit)
    default = _seconds(DEFAULT_STAGE_TIME)
    if workflow is not None and default is not None and workflow < default:
        return workflow_time_limit
    return DEFAULT_STAGE_TIME


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _stereo_gate_inputs(values: dict) -> dict:
    """The stereo-gate keys that reach GOAT's result, only where switched on.

    ``goat_freeze_cistrans=yes`` changes the GOAT input;
    ``global_opt_stereo_gate=report|pick`` changes which structure the stage
    hands on, and then the SMILES decides it too. With both off or absent
    this adds nothing, so a marker written before the keys existed, or with
    them off, stays valid.
    """
    from delfin.common.control_validator import (
        _as_freeze_cistrans,
        _as_stereo_gate_mode,
    )

    out: dict = {}
    try:
        gate = _as_stereo_gate_mode(values.get("global_opt_stereo_gate"))
    except ValueError:
        gate = str(values.get("global_opt_stereo_gate"))
    try:
        freeze = _as_freeze_cistrans(values.get("goat_freeze_cistrans") or "no")
    except ValueError:
        freeze = str(values.get("goat_freeze_cistrans"))
    if gate != "off":
        out["global_opt_stereo_gate"] = gate
        out["SMILES"] = values.get("SMILES", "")
    if freeze != "no":
        out["goat_freeze_cistrans"] = freeze
    return out


def inputs_fingerprint(control_text: str, workdir: Path) -> str:
    """What GOAT was computed from: the input file's bytes and the keys that reach GOAT."""
    values = control_values(control_text)
    keys = {key: values.get(key, "") for key in _GOAT_INPUT_KEYS}
    keys.update(_stereo_gate_inputs(values))
    digest = hashlib.sha256(json.dumps(keys, sort_keys=True).encode("utf-8"))
    input_path = Path(workdir) / _input_name(values)
    try:
        digest.update(input_path.read_bytes())
    except OSError:
        digest.update(b"<no input file>")
    return digest.hexdigest()


def _marker_problem(control_text: str, workdir: Path) -> str:
    """Why the marker does not vouch for ``start.txt`` ("" when it does)."""
    workdir = Path(workdir)
    marker = workdir / MARKER
    try:
        record = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return f"{MARKER} is missing or unreadable"
    if not isinstance(record, dict):
        return f"{MARKER} is not a record"
    if record.get("inputs") != inputs_fingerprint(control_text, workdir):
        return ("the input file or a CONTROL key that reaches GOAT changed since the "
                "GPU job ran GOAT")
    try:
        start = _sha256(workdir / "start.txt")
    except OSError:
        return "start.txt is missing"
    if record.get("start_sha256") != start:
        return "start.txt is not the structure the GPU job's GOAT left"
    return ""


def reusable(control_text: str, workdir: Path) -> bool:
    """True when ``start.txt`` is GOAT's result for this CONTROL, recorded by a GPU job."""
    return not _marker_problem(control_text, workdir)


def kept_structure(control_text: str, workdir: Path,
                   env: Optional[Mapping[str, str]] = None) -> str:
    """The reason the CPU job keeps ``start.txt`` ("" outside that job).

    Raises RuntimeError in the CPU job when the marker does not vouch for
    ``start.txt``: the workflow would otherwise build the structure again
    and run an MLIP GOAT on a node without a GPU.
    """
    if current_stage(env) != AFTER_GLOBAL_OPT:
        return ""
    problem = _marker_problem(control_text, workdir)
    if problem:
        raise RuntimeError(
            f"The workflow's CPU job starts after its GPU job's GOAT, but {problem}. "
            "Submit the calculation again: DELFIN then runs GOAT again on a GPU.")
    return f"GOAT ran in the GPU job before this one ({MARKER})."


def stop_after_global_opt(control_file: Path, config: Mapping[str, object],
                          env: Optional[Mapping[str, str]] = None) -> None:
    """In the GPU job, after GOAT: record its result and end the run.

    Called by each workflow phase right after its GOAT step; a no-op in any
    other job. Raises :class:`GlobalOptStageDone` when GOAT finished (the
    run ends with exit 0, the CPU job starts), RuntimeError when it did not
    (exit 1: ``afterok`` is never met and SLURM removes the CPU job).
    """
    if current_stage(env) != GLOBAL_OPT:
        return
    control_file = Path(control_file)
    workdir = control_file.parent
    if str(config.get("XTB_GOAT", "no")).lower() != "yes":
        raise RuntimeError("The workflow's GPU job runs GOAT only, and this run has no GOAT step.")
    goat_dir = workdir / f"{config.get('xTB_method') or 'XTB2'}_GOAT"
    out = goat_dir / "output_XTB_GOAT.out"
    minimum = goat_dir / "XTB_GOAT.globalminimum.xyz"
    try:
        finished = "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="replace")
    except OSError:
        finished = False
    start = workdir / "start.txt"
    if not (finished and minimum.is_file() and start.is_file()):
        raise RuntimeError(
            f"GOAT did not finish in the workflow's GPU job ({out.name} without "
            "'ORCA TERMINATED NORMALLY', or no global minimum); the CPU job will not start.")
    control_text = control_file.read_text(encoding="utf-8", errors="replace")
    record = {
        "inputs": inputs_fingerprint(control_text, workdir),
        "start_sha256": _sha256(start),
        "global_opt_method": control_values(control_text).get("global_opt_method", ""),
        "gpu_job": (env if env is not None else os.environ).get("SLURM_JOB_ID", ""),
    }
    (workdir / MARKER).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    raise GlobalOptStageDone(
        f"GOAT finished in the GPU job; the result is in start.txt and {MARKER}. "
        "The rest of the workflow runs in the CPU job after this one.")
