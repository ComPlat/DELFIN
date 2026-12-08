"""CLI entry point for ``delfin-step`` — run a single tool step.

Usage::

    delfin-step xtb_opt --geometry mol.xyz --charge 0 --cores 4
    delfin-step orca_sp --geometry mol.xyz --charge 0 --method B3LYP --basis def2-SVP
    delfin-step smiles_to_xyz --smiles "CCO"
    delfin-step --list              # show all available steps

Output is a one-line JSON summary printed to stdout.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="delfin-step",
        description="Run a single DELFIN tool step.",
    )
    parser.add_argument(
        "step_name",
        nargs="?",
        help="Registered step name (e.g. xtb_opt, orca_sp, smiles_to_xyz)",
    )
    parser.add_argument(
        "--list", "-l",
        action="store_true",
        dest="list_steps",
        help="List all available steps and exit",
    )
    parser.add_argument(
        "--describe",
        action="store_true",
        dest="describe_step",
        help="Print the contract (params, ports, requirements) for the given step and exit",
    )
    parser.add_argument(
        "--geometry", "-g",
        type=str,
        default=None,
        help="Path to input XYZ file",
    )
    parser.add_argument(
        "--cores", "-j",
        type=str,
        default="1",
        help='CPU cores (default: 1). Use "auto" to detect from cluster/system.',
    )
    parser.add_argument(
        "--work-dir", "-d",
        type=str,
        default=None,
        help="Working directory (default: auto-created temp dir)",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        dest="json_output",
        help="Full JSON output instead of summary line",
    )
    parser.add_argument(
        "--slurm",
        action="store_true",
        help="Submit as SLURM job instead of running locally",
    )
    parser.add_argument(
        "--slurm-time",
        type=str,
        default="24:00:00",
        help="Time limit of the SLURM job: HH:MM:SS, D-HH:MM:SS, or e.g. 48h, 2d (default: 24:00:00)",
    )
    parser.add_argument('--params-file', help='JSON object of adapter parameters; explicit CLI parameters override these values')
    parser.add_argument('--slurm-memory-mb', type=int, help='Total job memory in MB, independent of adapter parameters')
    parser.add_argument('--slurm-gpus', type=int, default=0, help='Number of GPUs to allocate; requires an explicit partition')
    parser.add_argument('--slurm-partition', help='Explicit Slurm partition(s), comma-separated')
    return parser


def _parse_extra_kwargs(remaining: list[str]) -> dict:
    """Parse --key=value or --key value pairs into a dict.

    Tries to coerce values to int, then float, then leaves as str.
    Handles --flag (no value) as True.
    """
    kwargs = {}
    i = 0
    while i < len(remaining):
        arg = remaining[i]
        if not arg.startswith("--"):
            i += 1
            continue

        key = arg[2:].replace("-", "_")

        if "=" in key:
            key, val_str = key.split("=", 1)
        elif i + 1 < len(remaining) and not remaining[i + 1].startswith("--"):
            val_str = remaining[i + 1]
            i += 1
        else:
            # --flag with no value
            kwargs[key] = True
            i += 1
            continue

        # Type coercion
        kwargs[key] = _coerce(val_str)
        i += 1

    return kwargs


def _coerce(val: str):
    """Try int → float → str."""
    try:
        return int(val)
    except ValueError:
        pass
    try:
        return float(val)
    except ValueError:
        pass
    # Boolean strings
    if val.lower() in ("true", "yes"):
        return True
    if val.lower() in ("false", "no"):
        return False
    return val


def _result_to_dict(result) -> dict:
    """Convert StepResult to a JSON-serializable dict."""
    return {
        "step_name": result.step_name,
        "status": result.status.value,
        "ok": result.ok,
        "geometry": str(result.geometry) if result.geometry else None,
        "output_file": str(result.output_file) if result.output_file else None,
        "work_dir": str(result.work_dir) if result.work_dir else None,
        "data": result.data,
        "artifacts": {k: str(v) for k, v in result.artifacts.items()},
        "error": result.error,
        "elapsed_seconds": round(result.elapsed_seconds, 2),
    }


def _resolve_cores_arg(cores_str: str) -> int:
    """Resolve --cores argument: integer or 'auto'."""
    if cores_str.lower() == "auto":
        from delfin.cluster_utils import detect_cluster_environment
        info = detect_cluster_environment()
        detected = info.get("cpus_available") or 1
        print(f"Auto-detected {detected} cores ({info.get('scheduler', 'system')})")
        return detected
    return int(cores_str)


def _submit_step_slurm(args, cores: int, extra: dict) -> int:
    """Submit a single step as a SLURM job."""
    import shutil
    import subprocess
    import shlex
    import re
    import uuid

    memory = getattr(args, 'slurm_memory_mb', None)
    gpus = getattr(args, 'slurm_gpus', 0)
    partition = getattr(args, 'slurm_partition', None)
    if type(cores) is not int or cores < 1 or type(gpus) is not int or gpus < 0 or (memory is not None and (type(memory) is not int or memory < 1)):
        print('Error: invalid CPU, memory or GPU request', file=sys.stderr)
        return 1
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.step_name) or (partition is not None and not re.fullmatch(r'[A-Za-z0-9_.-]+(?:,[A-Za-z0-9_.-]+)*', partition)):
        print('Error: invalid step or partition name', file=sys.stderr)
        return 1
    if gpus and not partition:
        print('Error: GPU jobs require --slurm-partition', file=sys.stderr)
        return 1

    sbatch = shutil.which("sbatch")
    if not sbatch:
        print("Error: sbatch not found. Is SLURM installed?", file=sys.stderr)
        return 1

    # Preserve nested dictionaries/lists and literal strings in a JSON snapshot.
    job_name = f"delfin-{args.step_name}"
    directory = Path(args.work_dir or '.').resolve()
    # Submission files and scheduler logs must never populate the adapter's
    # directory: prediction and dynamics adapters require a fresh directory.
    submission_parent = directory.parent if args.work_dir else directory
    submission = submission_parent / '.delfin-submissions' / f'{job_name}_{uuid.uuid4().hex}'
    script_path = submission / f'{job_name}_slurm.sh'
    parameters = script_path.with_suffix('.params.json')
    try:
        payload = json.dumps(extra, indent=2, allow_nan=False)
    except (ValueError, TypeError) as problem:
        print(f'Error: invalid adapter parameters: {problem}', file=sys.stderr)
        return 1
    cmd_parts = [sys.executable, '-m', 'delfin.cli_step', args.step_name, f'--cores={cores}', f'--params-file={parameters}']
    if args.geometry:
        cmd_parts.append(f"--geometry={args.geometry}")
    if args.work_dir:
        cmd_parts.append(f"--work-dir={directory}")
    if getattr(args, 'json_output', False):
        cmd_parts.append('--json')

    step_cmd = shlex.join(cmd_parts)

    from delfin.slurm_submit import normalize_time_limit, sbatch_command

    try:
        time_limit = normalize_time_limit(getattr(args, "slurm_time", None) or "24:00:00")
    except ValueError as problem:
        print(f"Error: invalid --slurm-time: {problem}", file=sys.stderr)
        return 1
    # --cores are cores: without --threads-per-core=1 SLURM counts hardware
    # threads, and 40 "CPUs" were 20 cores for 40 processes.
    # A step given a maxcore gets the memory it will use. Without --mem the
    # partition default applies -- 2000 MB per CPU on bwUniCluster -- and an
    # ORCA step at 6000 MB per core runs out of memory.
    memory_line = ""
    if isinstance(extra.get("maxcore"), (int, float)) and extra["maxcore"] > 0:
        from delfin.slurm_submit import job_memory_mb
        memory_line = f"#SBATCH --mem={job_memory_mb(cores, extra['maxcore'])}M\n"
    if memory is not None:
        memory_line = f'#SBATCH --mem={memory}M\n'
    resource_lines = (f'#SBATCH --gres=gpu:{gpus}\n' if gpus else '') + (f'#SBATCH --partition={partition}\n' if partition else '')

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={cores}
#SBATCH --threads-per-core=1
#SBATCH --time={time_limit}
{memory_line}{resource_lines}

set -euo pipefail
cd {shlex.quote(str(Path.cwd()))}
export OMP_NUM_THREADS={cores} OPENBLAS_NUM_THREADS={cores} MKL_NUM_THREADS={cores}
exec {step_cmd}
"""
    submission.mkdir(parents=True, exist_ok=False)
    with parameters.open('x') as stream:
        stream.write(payload)
    with script_path.open('x') as stream:
        stream.write(script)

    # Without a partition the job is refused on a cluster that has no default
    # one, bwUniCluster among them; with several it starts where there is room
    # first.
    cmd = sbatch_command(sbatch, script_path)
    cmd[1:1] = [f'--output={submission / (job_name + "_%j.out")}',
                f'--error={submission / (job_name + "_%j.err")}']
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode == 0:
        print(f"SLURM job submitted: {result.stdout.strip()}")
        print(f"Script: {script_path}")
        partitions = [part for part in cmd if part.startswith("--partition=")]
        if partitions:
            print(f"Partitions: {partitions[0].split('=', 1)[1]}")
        return 0
    else:
        print(f"SLURM submission failed: {result.stderr}", file=sys.stderr)
        return 1


def _print_contract(c) -> None:
    """Pretty-print a StepContract for `delfin-step <step> --describe`."""
    print(f"{c.name}  [{c.category or 'uncategorized'}]")
    if c.description:
        print(f"  {c.description}")
    if c.params:
        print("  params:")
        for p in c.params:
            req = "required" if p.required else f"default={p.default!r}"
            unit = f" [{p.unit}]" if p.unit else ""
            enum = f" enum={list(p.enum)}" if p.enum else ""
            desc = f" — {p.description}" if p.description else ""
            print(f"    {p.name} ({p.type}, {req}){unit}{enum}{desc}")
    if c.consumes:
        print(f"  consumes: {', '.join(sorted(c.consumes))}")
    if c.produces:
        print(f"  produces: {', '.join(sorted(c.produces))}")
    if c.data_keys:
        keys = ", ".join(
            d.name + (f" [{d.unit}]" if d.unit else "") for d in c.data_keys
        )
        print(f"  data keys: {keys}")
    if c.requires_binaries:
        print(f"  requires binaries: {', '.join(sorted(c.requires_binaries))}")
    if c.requires_python:
        print(f"  requires python: {', '.join(sorted(c.requires_python))}")


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args, remaining = parser.parse_known_args(argv)

    # --list: show available steps
    if args.list_steps:
        from delfin.tools import list_steps
        steps = list_steps()
        if not steps:
            print("No steps registered.")
            return 0
        max_name = max(len(n) for n in steps)
        for name, adapter in sorted(steps.items()):
            geom = "→ XYZ" if adapter.produces_geometry else "      "
            print(f"  {name:<{max_name}}  {geom}  {adapter.description}")
        return 0

    # --describe: print a single step's contract
    if args.describe_step:
        from delfin.tools import describe
        if not args.step_name:
            print("Usage: delfin-step <step_name> --describe", file=sys.stderr)
            return 1
        contract = describe(args.step_name)
        if contract is None:
            print(f"Unknown step: {args.step_name}", file=sys.stderr)
            return 1
        _print_contract(contract)
        return 0

    if not args.step_name:
        parser.print_help()
        return 1

    # Parse extra kwargs from remaining args
    extra = _parse_extra_kwargs(remaining)
    if args.params_file:
        try:
            loaded = json.loads(Path(args.params_file).read_text())
            if not isinstance(loaded, dict) or set(loaded) & {'cores', 'geometry', 'work_dir'}:
                raise ValueError('parameter file must be an object without cores, geometry or work_dir')
            json.dumps(loaded, allow_nan=False)
            extra = {**loaded, **extra}
        except (ValueError, OSError) as problem:
            print(f'Error: invalid --params-file: {problem}', file=sys.stderr)
            return 1

    # Resolve cores (supports "auto" for cluster detection)
    cores = _resolve_cores_arg(args.cores)

    # SLURM submission
    if args.slurm:
        return _submit_step_slurm(args, cores, extra)

    from delfin.tools import run_step

    try:
        result = run_step(
            args.step_name,
            geometry=args.geometry,
            cores=cores,
            work_dir=Path(args.work_dir) if args.work_dir else None,
            **extra,
        )
    except (ValueError, FileNotFoundError) as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    if args.json_output:
        print(json.dumps(_result_to_dict(result), indent=2))
    else:
        status = "OK" if result.ok else "FAILED"
        elapsed = f"{result.elapsed_seconds:.1f}s"
        parts = [f"[{status}] {result.step_name} ({elapsed})"]
        if result.geometry:
            parts.append(f"geometry={result.geometry}")
        if result.data:
            for k, v in result.data.items():
                if isinstance(v, float):
                    parts.append(f"{k}={v:.6f}")
                else:
                    parts.append(f"{k}={v}")
        if result.error:
            parts.append(f"error={result.error}")
        print("  ".join(parts))

    return 0 if result.ok else 1


if __name__ == "__main__":
    sys.exit(main())
