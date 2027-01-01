import glob
import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from .global_manager import get_global_manager
from .common.staged_paths import is_staged, unmap_staged
from .orca import run_orca
from .qm_runtime import find_tool_executable, run_tool
from .agent.run_evidence import crest_terminated_normally
from .xyz_io import modify_file2
from . import smart_recalc


def _resolve_work_input(config) -> Path:
    raw = None
    if isinstance(config, dict):
        raw = config.get('input_file')
    if not raw:
        raw = 'start.txt'
    path = Path(raw)
    if not path.is_absolute():
        path = Path.cwd() / path
    return path


def _resolve_global_job_limits(requested_cores: int, requested_maxcore: int | None = None) -> tuple[int, int]:
    manager = get_global_manager()
    try:
        if manager.is_initialized():
            return manager.resolve_job_resources(
                requested_cores=requested_cores,
                requested_maxcore=requested_maxcore,
            )
    except Exception:
        pass

    fallback_cores = max(1, int(requested_cores))
    fallback_maxcore = max(256, int(requested_maxcore if requested_maxcore is not None else 1000))
    return fallback_cores, fallback_maxcore

OK_MARKER = "ORCA TERMINATED NORMALLY"

#: The line CREST writes as it ends by itself (CREST 2.x and 3.x, the last line
#: of its output).  A run that was killed or crashed never writes it, but it has
#: already written an intermediate crest_best.xyz -- so that file alone does not
#: say a run finished.
CREST_NORMAL_END = "CREST terminated normally."
#: How much of the end of CREST.out is read for it (the line is the last one;
#: the output of a long search runs to megabytes).
_CREST_TAIL_BYTES = 64 * 1024


def _crest_ended_normally(crest_out: Path) -> bool:
    """True when the end of *crest_out* carries CREST's normal-termination line.

    A CREST version (or a run type) that ends without this line reads as not
    finished, so a recalc runs it again: the safe side -- it costs a search,
    it never takes an unfinished result as the stage's result.
    """
    try:
        with Path(crest_out).open("rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - _CREST_TAIL_BYTES))
            tail = fh.read().decode("utf-8", errors="ignore")
    except OSError:
        return False
    return CREST_NORMAL_END in tail


#: The files of a CREST run that are its result; a run that did not end
#: normally leaves intermediate ones, set aside before CREST runs again.
_CREST_RESULT_FILES = ("crest_best.xyz", "crest_conformers.xyz", "CREST.out")


def _set_aside_unfinished_crest(work: Path) -> list:
    """Rename the result files of an unfinished CREST run in *work* to
    ``<stem>_aborted_<n><suffix>`` (n the first number free for all of them)
    so a second run that also fails leaves no foreign crest_best.xyz behind.
    Nothing is deleted.  Returns the new paths."""
    present = [work / name for name in _CREST_RESULT_FILES if (work / name).exists()]
    if not present:
        return []
    n = 1
    while any((work / f"{p.stem}_aborted_{n}{p.suffix}").exists() for p in present):
        n += 1
    moved = []
    for p in present:
        target = work / f"{p.stem}_aborted_{n}{p.suffix}"
        p.rename(target)
        moved.append(target)
    return moved


def crest_result_unfinished(input_file="start.txt", crest_dir="CREST") -> bool:
    """True when the CREST folder next to *input_file* holds a crest_best.xyz
    but its CREST.out has no normal end (the run was killed or crashed).
    Paths resolve as in :func:`run_crest_workflow`."""
    input_path = Path(input_file)
    if not input_path.is_absolute():
        input_path = Path.cwd() / input_path
    work = input_path.parent / crest_dir
    return (work / "crest_best.xyz").exists() and not _crest_ended_normally(work / "CREST.out")

_XYZ_COORD_LINE_RE = re.compile(
    r"^\s*[A-Za-z]{1,2}[A-Za-z0-9()]*\s+"      # Atom label, optional index
    r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"  # X coordinate
    r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"  # Y coordinate
    r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?"      # Z coordinate
)

def _recalc_on() -> bool:
    return str(os.environ.get("DELFIN_RECALC", "0")).lower() in ("1", "true", "yes", "on", "y")

def _orca_ok(out_path: str | Path) -> bool:
    candidate = Path(out_path)
    try:
        with candidate.open("r", errors="ignore") as f:
            return OK_MARKER in f.read()
    except Exception:
        return False

def _strip_xyz_header(src_path: str | Path, dst_path: str | Path):
    """Copy src to dst, dropping the 2-line XYZ header (count + comment).

    The header is stripped ONLY when line 1 is an integer atom count — a
    headerless xyz is copied unchanged, so a file that is already bare
    coordinates does not lose its first two atoms (package brief, point B;
    the same guard cli_manta._atom_lines and cli_fukui._strip_xyz_header use).
    """
    src = Path(src_path)
    dst = Path(dst_path)
    with src.open("r", encoding="utf-8") as sf:
        lines = sf.readlines()
    with dst.open("w", encoding="utf-8") as df:
        if len(lines) >= 2 and lines[0].strip().isdigit():
            df.writelines(lines[2:])
        else:
            # headerless xyz: no atom-count line — keep every atom
            df.writelines(lines)


def _count_coordinate_atoms(path: str | Path) -> int:
    candidate = Path(path)
    try:
        with candidate.open("r", encoding="utf-8", errors="replace") as handle:
            return sum(1 for line in handle if _XYZ_COORD_LINE_RE.match(line))
    except Exception:
        return 0


def _bootstrap_fingerprint_from_complete_output(
    inp: Path,
    out: Path,
    result_path: Path,
    label: str,
) -> bool:
    """Reuse legacy completed outputs once by creating the missing fingerprint.

    Older workspaces can contain a fully completed GOAT/XTB run without the
    ``.fprint`` sidecar introduced for smart recalc. In that case we bootstrap
    the fingerprint once so future smart recalc runs can skip deterministically.
    """
    if not _recalc_on() or not smart_recalc.smart_mode_enabled():
        return False
    if inp.with_suffix(inp.suffix + ".fprint").exists():
        return False
    if not result_path.exists() or not smart_recalc.has_ok_marker(out):
        return False

    smart_recalc.store_fingerprint(inp)
    logging.info(
        "[smart_recalc] skipping %s; complete output found without fingerprint, "
        "bootstrapped %s.",
        label,
        inp.with_suffix(inp.suffix + ".fprint").name,
    )
    return True

def XTB(multiplicity, charge, config):
    print("\nstarting xTB\n")
    cores_limit, _ = _resolve_global_job_limits(
        int(config.get('PAL', 1) or 1),
        int(config.get('maxcore', 1000) or 1000),
    )
    folder_name = config['xTB_method']
    work_input = _resolve_work_input(config)
    cwd = work_input.parent
    work = cwd / folder_name
    work.mkdir(parents=True, exist_ok=True)
    src_input = work_input
    if not src_input.exists():
        print(f"{src_input.name} not found!")
        return

    inp = work / "XTB.inp"
    out = work / "output_XTB.out"
    xyz = work / "XTB.xyz"

    # never move – always copy (idempotent)
    shutil.copyfile(src_input, inp)
    atom_count = _count_coordinate_atoms(src_input)
    job_tokens = [str(config['xTB_method'])]
    if atom_count != 1:
        job_tokens.append("OPT")
    modify_file2(
        str(inp),
        f"!{' '.join(job_tokens)}\n%pal nprocs {cores_limit} end\n*xyz {charge} {multiplicity}\n",
        "\n*\n",
    )
    print("File was successfully updated.")

    if smart_recalc.should_skip(inp, out) and xyz.exists():
        logging.info("[smart_recalc] skipping xTB; inp+deps unchanged and output complete.")
    else:
        run_orca(str(inp), str(out), working_dir=work)
    if not xyz.exists():
        print("XTB.xyz not found!")
        return

    # mirror the result up one level (strip header)
    tmp_xyz = cwd / "_tmp_xtb.xyz"
    shutil.copyfile(xyz, tmp_xyz)
    _strip_xyz_header(tmp_xyz, work_input)
    tmp_xyz.unlink(missing_ok=True)
    print(f"xTB geometry updated and copied back to {work_input.name}.")

def _gpu_visible() -> bool:
    """Whether this process can see an NVIDIA GPU.

    ``CUDA_VISIBLE_DEVICES`` set to "", "-1" or "NoDevFiles" hides every
    GPU (CUDA semantics; Slurm sets the variable for a --gres job);
    otherwise a ``/dev/nvidia<N>`` device node must exist.  Rejected: an
    import of torch (seconds, and not installed where DELFIN itself runs)
    and ``nvidia-smi`` (absent in many containers that do see the GPU).
    """
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES")
    if cvd is not None and cvd.strip() in ("", "-1", "NoDevFiles"):
        return False
    return bool(glob.glob("/dev/nvidia[0-9]*"))


def _global_opt_mlip_choice(config) -> dict | None:
    """The MLIP GOAT settings from CONTROL, or None for the classic xTB GOAT.

    Reads global_opt_method / global_opt_mlip_model / global_opt_mlip_device
    / refuse_noncommercial_weights through the validator's own field
    functions, so an unvalidated config means the same as a validated one.
    """
    from delfin.common.control_validator import (
        _GLOBAL_OPT_MLIP_BACKENDS,
        _as_global_opt_method,
        _as_global_opt_mlip_device,
        _as_global_opt_mlip_model,
        _as_global_opt_mlip_provider,
        _as_goat_max_workers,
        _as_mlip_fast_client,
        _as_yes_no,
    )

    if not isinstance(config, dict):
        return None
    method = _as_global_opt_method(config.get("global_opt_method"))
    if not method or not method.startswith("mlip:"):
        # "" / none / xtb keep the classic xTB GOAT; an ORCA keyword
        # (XTB2, XTB1, XTB0, XTBFF, GXTB) swaps the Hamiltonian in the
        # input line, not the GOAT backend -- still the classic xTB GOAT.
        return None
    backend = method.split(":", 1)[1]
    if backend not in _GLOBAL_OPT_MLIP_BACKENDS:
        return None
    return {
        "global_opt_method": method,
        "backend": backend,
        "model": _as_global_opt_mlip_model(config.get("global_opt_mlip_model")),
        "device": _as_global_opt_mlip_device(config.get("global_opt_mlip_device")),
        "provider": _as_global_opt_mlip_provider(config.get("global_opt_mlip_provider")),
        "max_workers": _as_goat_max_workers(config.get("goat_max_workers")),
        "fast_client": _as_mlip_fast_client(config.get("mlip_fast_client")),
        "refuse_noncommercial_weights":
            _as_yes_no(config.get("refuse_noncommercial_weights", "no")) == "yes",
    }


def _read_start_geometry(path: Path) -> tuple[list[str], list[list[float]]]:
    """Element symbols and Cartesian coordinates (Angstrom) of a start file."""
    elements: list[str] = []
    coords: list[list[float]] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not _XYZ_COORD_LINE_RE.match(line):
                continue
            parts = line.split()
            elements.append(parts[0])
            coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return elements, coords


def _write_if_changed(path: Path, text: str) -> None:
    """Write ``text`` unless ``path`` already holds exactly it (mtime kept)."""
    try:
        if path.read_text(encoding="utf-8") == text:
            return
    except OSError:
        pass
    path.write_text(text, encoding="utf-8")


def _replace_if_changed(src: Path, dst: Path) -> None:
    """Move ``src`` over ``dst``, keeping ``dst``'s mtime when nothing changed.

    ``dst`` is the input ORCA runs, so it has to name THIS job's staged trees:
    yesterday's ``delfin_xtb_env_9403825`` is deleted with yesterday's job, and
    leaving it there would make ORCA fail on a path that no longer exists.  It
    is therefore always written when the bytes differ.

    What must not change is what a reader concludes from it.  Two inputs that
    differ only in the job id inside a staged path ask for the same run, so
    the mtime of the old file is put back: nothing that watches the input --
    the smart-recalc fingerprint's dependencies, a user's ``ls -l`` -- sees a
    change that did not happen.  The content itself is normalised by the
    fingerprint (``unmap_staged``), which is what keeps a finished GOAT from
    being rerun.
    """
    try:
        same_thing = _comparable(dst) == _comparable(src)
        times = dst.stat()
    except OSError:
        shutil.copyfile(src, dst)
        return
    if same_thing and dst.read_bytes() == src.read_bytes():
        return
    shutil.copyfile(src, dst)
    if same_thing:
        try:
            os.utime(dst, ns=(times.st_atime_ns, times.st_mtime_ns))
        except OSError:
            pass


def _comparable(path: Path) -> str:
    """``path`` as the request it makes, whatever job wrote it.

    ``comparable_text`` folds the staged tool paths back to their source and
    the job id inside a staged tree name to ``JOBID``; byte-faithful decoding
    (``surrogateescape``, ``newline=""``) keeps everything else -- a changed
    line ending is a change, as the byte comparison it replaces decided.
    """
    from delfin.common.rewrite_inp_tool_paths import comparable_text

    with open(path, encoding="utf-8", errors="surrogateescape", newline="") as handle:
        return comparable_text(handle.read())


def _xtb_goat_mlip(multiplicity, charge, config, choice: dict):
    """GOAT with an MLIP through ORCA's ExtOpt (global_opt_method=mlip:*).

    The provider -- orca-external-tools with one model server for the job,
    or orca-mlips with its GOAT workers capped -- and the worker count come
    from :func:`delfin.mlp_tools.mlip_goat.plan_goat`.

    Same folder and file names as the xTB GOAT (``<xTB_method>_GOAT/
    XTB_GOAT.inp``, ``output_XTB_GOAT.out``, ``XTB_GOAT.globalminimum.xyz``),
    so every later step reads what it always read.  The start geometry is
    written to ``XTB_GOAT_start.xyz`` (named in ``*xyzfile``), not to
    ``XTB_GOAT.xyz``, a name ORCA itself writes.  The method is recorded in
    ``XTB_GOAT.method.json``.  Stops (RuntimeError) before ORCA starts when
    device=cuda and no GPU is visible, or when the weights are
    non-commercial and refuse_noncommercial_weights=yes.
    """
    from delfin.mlp_tools.mlip_goat import gpu_status, plan_goat
    from delfin.mlp_tools.oet import client_wrapper as oet_client_wrapper
    from delfin.mlp_tools.oet import detect_oet, oet_server
    from delfin.mlp_tools.oet import ext_params as oet_ext_params
    from delfin.mlp_tools.orca_mlips import (
        build_orca_mlips_input,
        mlips_weight_licence,
        resolve_progext,
    )

    backend = choice["backend"]
    licence = mlips_weight_licence(backend)
    if choice["refuse_noncommercial_weights"] and licence.get("non_commercial"):
        raise RuntimeError(
            f"GOAT: global_opt_method={choice['global_opt_method']} uses "
            f"non-commercial model weights ({licence['name']}); "
            "refuse_noncommercial_weights=yes refuses them"
        )
    if choice["device"] == "cuda" and not _gpu_visible():
        raise RuntimeError(
            f"GOAT: global_opt_method={choice['global_opt_method']} with "
            "global_opt_mlip_device=cuda, but this process sees no GPU "
            "(CUDA_VISIBLE_DEVICES / /dev/nvidia*). Run the workflow on a GPU "
            "node, or set global_opt_mlip_device=cpu explicitly; there is no "
            "silent CPU fallback."
        )
    cores_limit, _ = _resolve_global_job_limits(
        int(config.get('PAL', 1) or 1),
        int(config.get('maxcore', 1000) or 1000),
    )
    folder_name = f"{config['xTB_method']}_GOAT"
    work_input = _resolve_work_input(config)
    cwd = work_input.parent
    work = cwd / folder_name
    work.mkdir(parents=True, exist_ok=True)
    if not work_input.exists():
        print(f"{work_input.name} not found!")
        return

    inp = work / "XTB_GOAT.inp"
    out = work / "output_XTB_GOAT.out"
    xyz = work / "XTB_GOAT.globalminimum.xyz"

    elements, coordinates = _read_start_geometry(work_input)
    # Provider and workers (delfin/mlp_tools/mlip_goat.py): orca-external-tools
    # (one model server per job) when installed with this backend, else
    # orca-mlips with its workers capped -- it loads one model per worker.
    plan = plan_goat(backend, int(cores_limit), forced=choice["provider"],
                     max_workers=choice["max_workers"],
                     fast_client=choice["fast_client"],
                     gpu_gib=None if choice["device"] == "cuda" else 0.0)
    print(f"GOAT provider: {plan.provider} ({plan.reason}).")
    if choice["device"] == "cuda":
        print(f"GOAT GPU before the run: {gpu_status() or 'not readable'}.")
    goat_options = {"nworkers": plan.nworkers} if plan.nworkers else None
    if str(config.get("goat_freeze_cistrans") or "no").strip().lower() == "yes":
        goat_options = dict(goat_options or {})
        goat_options["freezecistrans"] = True
    oet_info = None
    if plan.provider == "oet":
        oet_info = detect_oet()
        progext = oet_client_wrapper(oet_info, fast=plan.fast_client)
        provider_args = dict(wrapper_path=progext, ext_params_text=oet_ext_params(
            backend, model=choice["model"] or None, device=choice["device"]))
    else:
        progext = resolve_progext(backend)
        provider_args = {}
    # Built in a scratch folder and moved in only where the bytes differ:
    # the smart-recalc fingerprint holds the mtime of the *xyzfile
    # geometry, and a rewrite of an unchanged file would rerun a finished
    # GOAT on every recalc.
    build_dir = Path(tempfile.mkdtemp(prefix=".mlip_goat_", dir=work))
    try:
        build_orca_mlips_input(
            "goat", elements=elements, coordinates=coordinates,
            charge=int(charge), mult=int(multiplicity), backend=backend,
            model=choice["model"] or None, device=choice["device"],
            ncores=int(plan.nprocs or cores_limit), base_name="XTB_GOAT", work_dir=build_dir,
            xyz_name="XTB_GOAT_start.xyz", goat_options=goat_options,
            **provider_args,
        )
        for name in ("XTB_GOAT_start.xyz", "XTB_GOAT.inp"):
            _replace_if_changed(build_dir / name, work / name)
    finally:
        shutil.rmtree(build_dir, ignore_errors=True)
    _write_if_changed(work / "XTB_GOAT.method.json", json.dumps({
        "global_opt_method": choice["global_opt_method"],
        "provider": plan.provider,
        # The source path, not the staged copy: the staged tree is named after
        # the job and is gone once it ends, so a record naming it says nothing
        # a later reader can check.  staged_from_ssd says the run used a staged
        # copy, which is the part that is true and useful.
        "progext": unmap_staged(progext),
        "progext_staged_from_ssd": is_staged(progext),
        "model": choice["model"],
        "device": choice["device"],
        "goat_workers": plan.workers,
        "server_processes": plan.server_processes if plan.provider == "oet" else None,
        "weight_licence": licence.get("name", ""),
        "energies": "mlip-screen",
    }, indent=2) + "\n")
    print(f"GOAT input written for {choice['global_opt_method']} ({progext}).")

    # No legacy-output bootstrap here: an MLIP GOAT never ran without a
    # fingerprint, and a finished xTB GOAT in the same folder must not be
    # taken for it.
    if smart_recalc.should_skip(inp, out) and xyz.exists():
        logging.info("[smart_recalc] skipping MLIP GOAT; inp+deps unchanged and output complete.")
    elif plan.provider == "oet":
        # One server for every GOAT worker, started before ORCA and stopped
        # with it, whatever ends the run.
        with oet_server(backend, work, processes=plan.server_processes, info=oet_info):
            run_orca(str(inp), str(out), working_dir=work)
            # What the resident models held, measured before the server stops.
            print(f"GOAT GPU after the run: {gpu_status() or 'not readable'}.")
    else:
        run_orca(str(inp), str(out), working_dir=work)
    if not xyz.exists():
        print("XTB_GOAT.globalminimum.xyz not found!")
        return

    result_xyz = _stereo_gated_result(config, work, _find_goat_ensemble(work),
                                      xyz, work_input, "MLIP GOAT")
    tmp_xyz = cwd / "_tmp_goat.xyz"
    shutil.copyfile(result_xyz, tmp_xyz)
    _strip_xyz_header(tmp_xyz, work_input)
    tmp_xyz.unlink(missing_ok=True)
    print(f"GOAT geometry updated and copied back to {work_input.name}.")


def _stereo_gated_result(config, work: Path, ensemble: Path, minimum: Path,
                         start_path: Path, label: str) -> Path:
    """The structure a global-optimiser stage continues with.

    ``global_opt_stereo_gate`` off (the default, also when the key is
    absent or holds anything but report or pick): *minimum*, nothing else
    is read or written. report: *minimum*; a warning when its E/Z or R/S is
    not the one the SMILES orders, ``stereo_gate.json`` either way. pick:
    when *minimum* is flipped, the lowest frame of *ensemble* that is the
    ordered molecule, else the start structure (*start_path*) when its own
    stereo is confirmed, else *minimum* with a loud warning
    (delfin/common/stereo_gate.py: apply_gate). A result the gate cannot
    judge -- the SMILES of another species, as a stability-constant
    species run inherits it, an unreadable ensemble, no graph mapping --
    stays *minimum*. The optimiser's own files are never rewritten, and no
    gate failure ends the stage.
    """
    gate_mode = str((config or {}).get("global_opt_stereo_gate") or "off").strip().lower()
    if gate_mode not in ("report", "pick"):
        return minimum
    smiles = str((config or {}).get("SMILES") or "").strip()
    try:
        from delfin.common.stereo_gate import apply_gate
        gate_result = apply_gate(smiles, ensemble, gate_mode, work, label,
                                 minimum_path=minimum, start_path=start_path)
    except Exception as exc:  # noqa: BLE001 - the gate never ends a stage
        logging.warning("%s: stereo gate failed (%s); the minimum is used "
                        "as today.", label, exc)
        return minimum
    if gate_result is None or gate_result[0] is None:
        return minimum
    return gate_result[0]


def _find_gxtb_for_goat():
    """The g-xTB binary for a GXTB GOAT, or None when it is not installed."""
    from delfin.dashboard.gfn_optimize import find_gxtb
    return find_gxtb()


def XTB_GOAT(multiplicity, charge, config):
    print("\nstarting GOAT\n")
    mlip = _global_opt_mlip_choice(config)
    if mlip is not None:
        return _xtb_goat_mlip(multiplicity, charge, config, mlip)
    if str(config.get("global_opt_method") or "").strip().upper() == "GXTB":
        if not _find_gxtb_for_goat():
            raise RuntimeError(
                "GOAT: global_opt_method=GXTB needs the separate g-xTB "
                                   "build (xtb-gxtb); an ordinary xtb accepts "
                "the flag and silently runs GFN2.  Install it or set "
                "DELFIN_GXTB_BINARY.")
    cores_limit, _ = _resolve_global_job_limits(
        int(config.get('PAL', 1) or 1),
        int(config.get('maxcore', 1000) or 1000),
    )
    folder_name = f"{config['xTB_method']}_GOAT"
    work_input = _resolve_work_input(config)
    cwd = work_input.parent
    work = cwd / folder_name
    work.mkdir(parents=True, exist_ok=True)
    src_input = work_input
    if not src_input.exists():
        print(f"{src_input.name} not found!")
        return

    inp = work / "XTB_GOAT.inp"
    out = work / "output_XTB_GOAT.out"
    xyz = work / "XTB_GOAT.globalminimum.xyz"

    shutil.copyfile(src_input, inp)
    from delfin.common.control_validator import _as_global_opt_method

    _goat_keyword = _as_global_opt_method(config.get("global_opt_method"))
    _method_token = _goat_keyword or config["xTB_method"]
    freeze = str(config.get("goat_freeze_cistrans") or "no").strip().lower()
    freeze_block = ""
    if freeze == "yes":
        # the one writer of a %goat block, the same text the MLIP path gets
        from delfin.mlp_tools.orca_mlips import goat_block_text
        freeze_block = goat_block_text({"freezecistrans": True}) + "\n"
    modify_file2(str(inp),
                 f"!{_method_token} GOAT \n{freeze_block}%pal nprocs {cores_limit} end\n*xyz {charge} {multiplicity}\n",
                 "\n*\n")
    print("File was successfully updated.")

    if smart_recalc.should_skip(inp, out) and xyz.exists():
        logging.info("[smart_recalc] skipping GOAT; inp+deps unchanged and output complete.")
    elif _bootstrap_fingerprint_from_complete_output(inp, out, xyz, "GOAT"):
        pass
    else:
        run_orca(str(inp), str(out), working_dir=work)
    if not xyz.exists():
        print("XTB_GOAT.globalminimum.xyz not found!")
        return

    result_xyz = _stereo_gated_result(config, work, _find_goat_ensemble(work),
                                      xyz, work_input, "GOAT")
    tmp_xyz = cwd / "_tmp_goat.xyz"
    shutil.copyfile(result_xyz, tmp_xyz)
    _strip_xyz_header(tmp_xyz, work_input)
    tmp_xyz.unlink(missing_ok=True)
    print(f"GOAT geometry updated and copied back to {work_input.name}.")


def _find_goat_ensemble(work: Path) -> Path:
    """The GOAT ensemble to gate: ORCA's ``*.finalensemble.xyz`` when the
    run wrote one (lowest frames first), else the minimum as a 1-frame
    ensemble."""
    for candidate in sorted(work.glob("*.finalensemble.xyz")):
        return candidate
    return work / "XTB_GOAT.globalminimum.xyz"


def _find_crest_ensemble(work: Path, crest_best: Path) -> Path:
    """The CREST ensemble to gate: ``crest_conformers.xyz`` (CREST's ranked
    conformers, lowest first, the first one is ``crest_best.xyz``) when the
    stage continues with CREST's own best; else the single structure the
    stage continues with (a CENSO pick is not the first CREST conformer, so
    the CREST order says nothing about it)."""
    conformers = work / "crest_conformers.xyz"
    if crest_best.name == "crest_best.xyz" and conformers.exists():
        return conformers
    return crest_best


def run_crest_workflow(PAL, solvent, charge, multiplicity, input_file="start.txt", crest_dir="CREST", config=None):
    print("\nstarting CREST\n")
    crest_cores, _ = _resolve_global_job_limits(PAL)
    input_path = Path(input_file)
    if not input_path.is_absolute():
        input_path = Path.cwd() / input_path
    cwd = input_path.parent
    work = cwd / crest_dir
    work.mkdir(parents=True, exist_ok=True)

    src_input = input_path
    if not src_input.exists():
        print(f"{src_input.name} not found!")
        return

    # write initial_opt.xyz in the CREST folder (without moving input.txt)
    initial_xyz = work / "initial_opt.xyz"
    with src_input.open("r", encoding="utf-8") as f:
        coords = f.readlines()
    atom_count = sum(1 for line in coords if _XYZ_COORD_LINE_RE.match(line))
    with initial_xyz.open("w", encoding="utf-8") as f:
        f.write(f"{atom_count}\n\n")
        f.writelines(coords)

    crest_out = work / "CREST.out"
    crest_best = work / "crest_best.xyz"

    # recalc skip: reuse a result only when CREST finished it.  CREST.out is
    # opened before the run and crest_best.xyz is written during it, so after a
    # killed run both are there; the normal-termination line is not.
    if _recalc_on() and crest_best.exists() and _crest_ended_normally(crest_out):
        logging.info("[recalc] skipping CREST; CREST.out ended normally and crest_best.xyz is present.")
    else:
        if _recalc_on() and crest_best.exists():
            logging.info("[recalc] CREST.out has no normal end (%s); running CREST again.",
                         CREST_NORMAL_END)
        if crest_best.exists() and not _crest_ended_normally(crest_out):
            moved = _set_aside_unfinished_crest(work)
            logging.info("CREST: the files of the unfinished earlier run are kept as %s.",
                         ", ".join(p.name for p in moved))
        # run CREST
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(crest_cores)
        crest_executable = find_tool_executable("crest")
        if not crest_executable:
            logging.error("CREST executable not found via DELFIN QM runtime.")
            return
        try:
            with crest_out.open("w", encoding="utf-8") as log_file:
                run_tool(
                    "crest",
                    [
                        "initial_opt.xyz",
                        "--chrg", str(charge),
                        "--uhf", str(max(0, multiplicity - 1)),
                        "--gbsa", solvent,
                    ],
                    check=True,
                    env=env,
                    cwd=str(work),
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                )
        except subprocess.CalledProcessError as e:
            logging.error("CREST failed: %s", e)
            return

        if not crest_best.exists():
            print("crest_best.xyz not found!")
            return

    # Optional: CENSO conformer ensemble sorting
    crest_conformers = work / "crest_conformers.xyz"
    censo_enabled = str(os.environ.get("DELFIN_CENSO", "0")).lower() in ("1", "true", "yes", "on")
    if censo_enabled and crest_conformers.exists():
        try:
            from delfin.analysis_tools import censo_available

            if censo_available():
                from delfin.analysis_tools.censo_wrapper import run_censo

                print("\nstarting CENSO conformer sorting\n")
                censo_solvent = solvent if solvent and solvent.lower() not in ("none", "") else ""
                censo_result = run_censo(
                    crest_conformers,
                    charge=charge,
                    uhf=max(0, multiplicity - 1),
                    solvent=censo_solvent,
                    prescreening=True,
                    screening=True,
                    optimization=False,
                    nprocs=max(1, crest_cores // 2),
                    omp=2,
                    working_dir=work,
                )
                if censo_result["returncode"] == 0:
                    print("CENSO sorting completed.")
                    # Use CENSO best structure if available
                    censo_best = work / "censo_best.xyz"
                    if censo_best.exists():
                        crest_best = censo_best
                        logging.info("Using CENSO best conformer instead of CREST best.")
                else:
                    logging.warning("CENSO returned exit code %d, using CREST best.", censo_result["returncode"])
            else:
                logging.info("CENSO not installed, skipping conformer sorting.")
        except Exception as exc:
            logging.warning("CENSO post-processing failed: %s. Using CREST best.", exc)

    # mirror the result up one level (strip header)
    crest_best = _stereo_gated_result(
        config, work, _find_crest_ensemble(work, crest_best), crest_best,
        input_path, "CREST")
    tmp_xyz = cwd / "_tmp_crest.xyz"
    shutil.copyfile(crest_best, tmp_xyz)
    _strip_xyz_header(tmp_xyz, input_path)
    tmp_xyz.unlink(missing_ok=True)
    print("CREST workflow completed.")

def XTB_SOLVATOR(source_file, multiplicity, charge, solvent, number_explicit_solv_molecules, config):
    print("\nstarting XTB_SOLVATOR\n")
    cores_limit, _ = _resolve_global_job_limits(
        int(config.get('PAL', 1) or 1),
        int(config.get('maxcore', 1000) or 1000),
    )
    folder_name = "XTB_SOLVATOR"
    cwd = Path.cwd()
    work = cwd / folder_name
    work.mkdir(parents=True, exist_ok=True)

    abs_source = Path(source_file).expanduser().resolve()
    if not abs_source.exists():
        print(f"{source_file} not found!")
        return

    inp = work / "XTB_SOLVATOR.inp"
    out = work / "output_XTB_SOLVATOR.out"  # <-- bugfix: dedicated out-file name
    xyz = work / "XTB_SOLVATOR.solvator.xyz"

    # copy the source into the working file (strip the XYZ header only
    # when line 1 is an integer atom count — a headerless xyz keeps all
    # its atoms, package brief point B)
    if abs_source.suffix.lower() == ".xyz":
        _strip_xyz_header(abs_source, inp)
    else:
        shutil.copyfile(abs_source, inp)

    modify_file2(
        str(inp),
        f"!{config['xTB_method']} ALPB({solvent})\n%SOLVATOR NSOLV {number_explicit_solv_molecules} END\n%pal nprocs {cores_limit} end\n*xyz {charge} {multiplicity}\n",
        "\n*\n"
    )
    print("File was successfully updated.")

    try:
        os.chdir(work)
        if smart_recalc.should_skip(inp, out) and Path("XTB_SOLVATOR.solvator.xyz").exists():
            logging.info("[smart_recalc] skipping XTB_SOLVATOR; inp+deps unchanged and output complete.")
        else:
            run_orca("XTB_SOLVATOR.inp", "output_XTB_SOLVATOR.out")
        if not Path("XTB_SOLVATOR.solvator.xyz").exists():
            print("XTB_SOLVATOR.solvator.xyz not found!")
            return
    finally:
        os.chdir(cwd)

    # mirror the result up one level (strip header)
    work_input = _resolve_work_input(config)
    tmp_xyz = cwd / "_tmp_solvator.xyz"
    shutil.copyfile(xyz, tmp_xyz)
    _strip_xyz_header(tmp_xyz, work_input)
    tmp_xyz.unlink(missing_ok=True)
    print(f"SOLVATOR geometry updated and copied back to {work_input.name}.")
