import os
import re
import signal
import subprocess
import sys
import threading
import time
import socket
import shutil
import uuid
from pathlib import Path
from shutil import which
import tempfile
from typing import Any, Dict, Iterable, List, Optional, Tuple

try:
    import psutil
except ImportError:
    psutil = None  # type: ignore

from delfin.common import orca_input, orca_overrides
from delfin.common.logging import get_logger
from delfin.common.progress_display import ProgressDisplay
from delfin.global_manager import get_global_manager
from delfin.inbound_guard import guarded
from .qm_runtime import find_tool_executable
from delfin.orca_recovery import (
    OrcaErrorDetector,
    OrcaErrorType,
    OrcaInputModifier,
    RecoveryStrategy,
    RetryStateTracker,
)
from . import smart_recalc

logger = get_logger(__name__)

_RETRY_STEM_RE = re.compile(r"\.retry\d+$", re.IGNORECASE)
_BASE_LINE_RE = re.compile(r'^\s*%base\s+"([^"]+)"', re.IGNORECASE)
_BASE_LINE_FALLBACK_RE = re.compile(r"^\s*%base\s+(\S+)", re.IGNORECASE)
_CONTROL_OVERRIDE_CACHE: Dict[Path, Tuple[Tuple[int, int], Dict[str, List[str]], Dict[str, List[str]]]] = {}
_CONTROL_OVERRIDE_LOCK = threading.Lock()
_CONTROL_FILE_LOCATION_CACHE: Dict[str, Optional[Path]] = {}

# Compile regex patterns at module level for performance
_CPHF_PATTERN = re.compile(r'ITERATION\s+(\d+):.*?\(\s*[\d.]+\s+sec\s+(\d+)/(\d+)\s+done\)')
_FREQ_PATTERN = re.compile(r'(\d+)\s+\(of\s+(\d+)\)')

# ORCA asks for NMR shieldings in one of four ways (ORCA 7.0 manual, 5.22.1,
# 5.22.11 and the %eprnmr keyword list 5.22.12; 6.1: 5.21.1, 5.21.10,
# 5.21.11): the simple keyword "! NMR", "NMRShielding 1|2" in %eprnmr, the
# "shift" flag on a "Nuclei = ... { }" line, or the "srot" flag there (spin-
# rotation constants make ORCA compute the GIAO shieldings as well).  An
# %eprnmr block on its own may hold only EPR requests (gtensor, aiso/adip,
# DTensor), which give no shieldings to report.
_NMR_SHIELDING_KEYWORD_RE = re.compile(r"\bnmrshielding\b\s*=?\s*([^\s#]*)", re.IGNORECASE)
_NUCLEI_FLAGS_RE = re.compile(r"\bnuclei\b[^{}]*\{([^}]*)\}", re.IGNORECASE)
_NMR_SHIELDING_NUCLEI_FLAGS = frozenset({"shift", "srot"})
# An ORCA comment runs from "#" to the end of the line, or to a second "#"
# (manual 7.0, 2.1.1).
_CLOSED_COMMENT_RE = re.compile(r"#[^#\n]*#")


def _strip_orca_comments(line: str) -> str:
    return _CLOSED_COMMENT_RE.sub(" ", line).split("#", 1)[0]


def _nmr_shielding_requested(text: str) -> bool:
    """True when an ORCA input asks for NMR shieldings (see the patterns above)."""
    lines = [_strip_orca_comments(line) for line in text.splitlines()]
    for line in lines:
        if line.lstrip().startswith("!"):
            if "NMR" in line.replace("!", " ").upper().split():
                return True
    body = "\n".join(lines)
    for match in _NMR_SHIELDING_KEYWORD_RE.finditer(body):
        if match.group(1).lower() not in ("0", "false"):
            return True
    for match in _NUCLEI_FLAGS_RE.finditer(body):
        flags = re.split(r"[\s,]+", match.group(1).strip().lower())
        if _NMR_SHIELDING_NUCLEI_FLAGS.intersection(flags):
            return True
    return False


def _is_nmr_input_file(input_path: Path) -> bool:
    """True for an %eprnmr input that requests NMR shieldings.

    Only such a job can be turned into an NMR report.  An EPR-only %eprnmr
    job (g-tensor, hyperfine, D-tensor) is not an NMR job.
    """
    try:
        text = input_path.read_text(encoding="utf-8", errors="replace")
        return "EPRNMR" in text.upper() and _nmr_shielding_requested(text)
    except Exception:
        logger.exception("Failed to inspect ORCA input for NMR markers: %s", input_path)
        return False


def _auto_generate_nmr_report(input_path: Path, output_path: Path) -> bool:
    if not _is_nmr_input_file(input_path):
        return True

    png_path = output_path.parent / f"NMR_{output_path.stem}.png"
    if png_path.is_file():
        logger.info("NMR report already present: %s", png_path)
        return True

    if not output_path.is_file():
        logger.error("Cannot generate NMR report; ORCA output is missing: %s", output_path)
        return False

    try:
        os.environ.setdefault("MPLBACKEND", "Agg")
        from delfin.nmr_spectrum import parse_nmr_orca
        from delfin.reporting.nmr_report import create_nmr_report

        result = parse_nmr_orca(output_path)
        if not result.h_shieldings:
            logger.error("Automatic NMR report generation found no H shieldings in %s", output_path)
            return False

        title = output_path.stem.replace("_", " ")
        create_nmr_report(
            result,
            output_png=png_path,
            title=f"Calculated 1H NMR: {title}",
        )
        if not png_path.is_file():
            logger.error("Automatic NMR report generation finished without PNG: %s", png_path)
            return False
        logger.info("NMR report saved to %s", png_path)
        return True
    except Exception:
        logger.exception("Automatic NMR report generation failed for %s", output_path)
        return False


def _target_aliases(raw: str) -> List[str]:
    """Return aliases to make OCCUPIER name matching robust."""
    return orca_overrides.target_aliases(raw)


def _find_control_file(start_dir: Path) -> Optional[Path]:
    """Find CONTROL.txt by walking from start_dir to parent directories.

    Results are cached for the lifetime of the process since CONTROL.txt
    does not move during a delfin run.
    """
    key = str(start_dir)
    if key in _CONTROL_FILE_LOCATION_CACHE:
        return _CONTROL_FILE_LOCATION_CACHE[key]

    current = start_dir.resolve()
    result: Optional[Path] = None
    for _ in range(10):
        candidate = current / "CONTROL.txt"
        if candidate.exists():
            result = candidate
            break
        parent = current.parent
        if parent == current:
            break
        current = parent

    _CONTROL_FILE_LOCATION_CACHE[key] = result
    return result


def _parse_control_overrides(control_path: Path) -> Tuple[Dict[str, List[str]], Dict[str, List[str]]]:
    """Parse keyword:/addition: overrides from CONTROL.txt."""
    try:
        stat = control_path.stat()
        mtime = (stat.st_mtime_ns, stat.st_size)
    except Exception:
        return {}, {}

    with _CONTROL_OVERRIDE_LOCK:
        cached = _CONTROL_OVERRIDE_CACHE.get(control_path)
        if cached and cached[0] == mtime:
            return cached[1], cached[2]

    try:
        text = control_path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return {}, {}

    keyword_map, addition_map, _ = orca_overrides.parse_override_text(text)

    with _CONTROL_OVERRIDE_LOCK:
        _CONTROL_OVERRIDE_CACHE[control_path] = (mtime, keyword_map, addition_map)

    return keyword_map, addition_map


def _extract_base_label(section_lines: List[str]) -> Optional[str]:
    """Extract %base label from one ORCA job section."""
    for line in section_lines:
        m = _BASE_LINE_RE.match(line)
        if m:
            return m.group(1).strip()
        m = _BASE_LINE_FALLBACK_RE.match(line)
        if m:
            return m.group(1).strip().strip('"').strip("'")
    return None


def _split_job_sections(lines: List[str]) -> List[Tuple[List[str], Optional[str]]]:
    """Split ORCA input into job sections and $new_job separators."""
    parts: List[Tuple[List[str], Optional[str]]] = []
    current: List[str] = []
    for line in lines:
        if line.strip().lower() == "$new_job":
            parts.append((current, None))
            parts.append(([line], "$new_job"))
            current = []
        else:
            current.append(line)
    parts.append((current, None))
    return parts


def _bases_for_a_hamiltonian_override(before: str, after: str,
                                      control_path: Optional[Path]) -> Tuple[str, Optional[str]]:
    """utils.bases_for_a_hamiltonian_override with the run's CONTROL, read only when needed."""
    from delfin.utils import bases_for_a_hamiltonian_override, hamiltonian_of_job

    if not hamiltonian_of_job(after) or "def2-ecp" not in after.lower():
        return after, None
    from delfin.config import _load_template_defaults, read_control_file

    try:
        config = read_control_file(str(control_path)) if control_path else _load_template_defaults()
    except Exception:  # noqa: BLE001 - the run reads it the same way; fall back to the template
        config = _load_template_defaults()
    return bases_for_a_hamiltonian_override(before, after, config)


def _apply_overrides_to_section(
    section_lines: List[str],
    *,
    file_stem: str,
    keyword_map: Dict[str, List[str]],
    addition_map: Dict[str, List[str]],
    folder: str = "",
    control_path: Optional[Path] = None,
) -> Tuple[List[str], bool]:
    """Merge the matching keyword:/additions: values into one ORCA job section.

    The merge follows the ORCA manual (see delfin.common.orca_input): a
    keyword takes the place of the member of its family the job has
    (VeryTightSCF for TightSCF), a block variable replaces the job's own or is
    added to the block, and what DELFIN must decide per job (%pal, %maxcore,
    %base, %moinp, coordinates, the ESD module's %tddft roots) is left alone.
    Merging twice changes nothing, so a rerun of the same input is stable.
    """
    if not section_lines:
        return section_lines, False

    base_label = _extract_base_label(section_lines)
    # Prefer %base-scoped overrides whenever a base label is present.
    # Fall back to file-stem matching only for sections without %base.
    names = _target_aliases(base_label) if base_label else _target_aliases(file_stem)
    groups = orca_overrides.override_groups(names, folder, keyword_map, addition_map)
    if not groups:
        return section_lines, False

    text = "".join(section_lines)
    updated = text
    notes: List[str] = []
    for many, keywords, additions in groups:
        updated, more = orca_input.apply_to_job(updated, keywords=keywords, additions=additions, many_jobs=many)
        notes.extend(more)
    label = base_label or file_stem
    updated, swap_note = _bases_for_a_hamiltonian_override(text, updated, control_path)
    if swap_note:
        notes.append(swap_note)
    for note in dict.fromkeys(notes):
        logger.warning("CONTROL override for %s: %s", label, note)
    if updated == text:
        return section_lines, False
    return updated.splitlines(keepends=True), True


def _apply_control_overrides_to_input(input_path: Path, working_dir: Optional[Path]) -> None:
    """
    Apply CONTROL-based keyword/addition overrides directly to an ORCA input file.

    Supported keys in CONTROL.txt:
    - keyword:<BASE_OR_NAME> = [...]
    - addition:<BASE_OR_NAME> = [...]

    A recovery retry (``<job>.retryN.inp``) is written from the input these
    were already merged into, and carries the recovery's own changes, which
    merging again would undo (a MaxIter the retry raised, set back).
    """
    if not input_path.exists():
        return
    if _RETRY_STEM_RE.search(input_path.stem):
        return

    search_start = (working_dir or input_path.parent) if isinstance(working_dir, Path) else input_path.parent
    control_path = _find_control_file(search_start)
    if not control_path:
        return

    keyword_map, addition_map = _parse_control_overrides(control_path)
    if not keyword_map and not addition_map:
        return

    try:
        lines = input_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
    except Exception as exc:  # noqa: BLE001
        logger.debug("Failed to read %s for override patching: %s", input_path, exc)
        return

    parts = _split_job_sections(lines)
    updated_lines: List[str] = []
    changed_any = False
    file_stem = input_path.stem

    for part_lines, marker in parts:
        if marker == "$new_job":
            updated_lines.extend(part_lines)
            continue
        updated_part, changed = _apply_overrides_to_section(
            part_lines,
            file_stem=file_stem,
            keyword_map=keyword_map,
            addition_map=addition_map,
            folder=input_path.parent.name,
            control_path=control_path,
        )
        updated_lines.extend(updated_part)
        changed_any = changed_any or changed

    if not changed_any:
        return

    try:
        input_path.write_text("".join(updated_lines), encoding="utf-8")
        logger.info("Applied CONTROL input overrides to %s", input_path.name)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Failed to write overrides for %s: %s", input_path, exc)


def _env_truthy(value: Optional[str]) -> Optional[bool]:
    if value is None:
        return None
    normalized = value.strip().lower()
    if normalized in {"1", "true", "yes", "on"}:
        return True
    if normalized in {"0", "false", "no", "off"}:
        return False
    return None


def _should_monitor_orca_progress() -> bool:
    """Decide if ORCA progress monitoring should run.

    Defaults to disabled in batch environments to avoid extra filesystem I/O.
    """
    override = _env_truthy(os.getenv("DELFIN_ORCA_PROGRESS"))
    if override is not None:
        return override
    if os.getenv("SLURM_JOB_ID") or os.getenv("PBS_JOBID") or os.getenv("LSB_JOBID"):
        return False
    return True

_RUN_SCRATCH_DIR: Optional[Path] = None



def _ensure_openmpi_subdir(base_path: Path) -> None:
    """Create the OpenMPI-specific scratch subdirectory expected by ORCA."""
    if base_path is None:
        return
    try:
        hostname = os.environ.get("ORCA_MPI_HOST") or socket.gethostname()
    except Exception:
        hostname = "localhost"
    uid = None
    if hasattr(os, "getuid"):
        try:
            uid = os.getuid()
        except Exception:
            uid = None
    if uid is None:
        uid = os.environ.get("ORCA_MPI_UID") or os.environ.get("UID")
    if uid is None:
        uid = os.getpid()
    subdir = base_path / f"ompi.{hostname}.{uid}"
    try:
        subdir.mkdir(parents=True, exist_ok=True)
    except Exception:
        logger.debug("Could not create OpenMPI scratch subdir %s", subdir, exc_info=True)


def _user_scratch_name() -> str:
    """The default scratch directory's name, one per user.

    It was ``delfin_orca_scratch`` for everybody. On a shared node the first
    user to run creates it with their umask (0755), and every other user's
    ORCA run then failed with "Permission denied" creating its run folder
    inside -- seen on a login node where it belonged to another account.
    """
    try:
        import getpass
        user = getpass.getuser()
    except Exception:
        user = str(os.getuid()) if hasattr(os, "getuid") else "user"
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in user)
    return f"delfin_orca_scratch-{safe or 'user'}"


def _make_run_dir(base_path: Path, run_label: str) -> Path:
    """Create ``base_path/run_label``; OSError when the base cannot hold it."""
    base_path.mkdir(parents=True, exist_ok=True)
    scratch_dir = base_path / run_label
    scratch_dir.mkdir(parents=True, exist_ok=True)
    return scratch_dir


def _ensure_orca_scratch_dir() -> Path:
    """Create (once) and return a run-specific scratch directory for ORCA."""
    global _RUN_SCRATCH_DIR
    if _RUN_SCRATCH_DIR is not None:
        return _RUN_SCRATCH_DIR

    slurm_tmp = os.environ.get("SLURM_TMPDIR")
    slurm_job = os.environ.get("SLURM_JOB_ID")
    slurm_fallback = None
    if slurm_job:
        candidate = Path(f"/scratch/slurm_tmpdir/job_{slurm_job}")
        if candidate.exists():
            slurm_fallback = str(candidate)

    # Inside an agent session's command cage the session's scratch
    # directory is exported as DELFIN_SESSION_SCRATCH (the cage also
    # points TMPDIR at it) and bound read-write into the cage
    # (api_client._session_scratch_dir), while the SLURM job's node-local
    # tmp directory is mounted read-only. A calculation started from a
    # command of such a session therefore puts its scratch on the
    # session's scratch -- node-local storage that is writable there --
    # instead of failing over to the final fallback after every SLURM
    # candidate. Outside the cage the variable does not exist and nothing
    # changes. An explicitly writable DELFIN_SCRATCH still keeps its
    # place above it.
    cage_marker = os.environ.get("DELFIN_AGENT_SESSION", "").strip()
    session_scratch = os.environ.get("DELFIN_SESSION_SCRATCH") if cage_marker else None

    base_candidates = [
        os.environ.get("ORCA_SCRDIR"),
        os.environ.get("ORCA_TMPDIR"),
        os.environ.get("DELFIN_SCRATCH"),
        session_scratch,
        slurm_tmp,
        slurm_fallback,
    ]

    run_label = os.environ.get("DELFIN_RUN_TOKEN")
    if not run_label:
        timestamp = time.strftime("%Y%m%d_%H%M%S")
        cwd_name = Path.cwd().name or "delfin"
        run_label = f"{cwd_name}_{os.getpid()}_{timestamp}"

    # A base that cannot hold the run folder is passed over: an agent
    # session's command sandbox mounts the job's tmp directory read-only,
    # and every ORCA step started there failed before ORCA ran. The user's
    # own directory under the system temp directory is the last resort;
    # if that fails too, its error is raised as before.
    scratch_dir = None
    for candidate in base_candidates:
        if not candidate:
            continue
        try:
            scratch_dir = _make_run_dir(Path(candidate).expanduser(), run_label)
            break
        except OSError as exc:
            logger.warning("ORCA scratch base %s is not writable here (%s); trying the next one",
                           candidate, exc)
    if scratch_dir is None:
        scratch_dir = _make_run_dir(
            Path(tempfile.gettempdir()).joinpath(_user_scratch_name()), run_label)
    _ensure_openmpi_subdir(scratch_dir)
    _RUN_SCRATCH_DIR = scratch_dir
    return scratch_dir


#: What OpenMPI prints when it cannot open a single network socket: the
#: sandbox of an agent's commands allows none (seen 2026-11-14,
#: "opal_ifinit: socket() failed with errno=13").
_MPI_NO_SOCKET_MARKS = (
    "opal_ifinit: socket() failed",
    "No network interfaces were found for out-of-band",
)


def mpi_cannot_start_note(output_log: Any) -> Optional[str]:
    """A plain explanation when ORCA's MPI could not start for lack of
    sockets, else None.

    Inside an agent's command sandbox no network socket may be opened, so
    an ORCA run with more than one process stops at once with OpenMPI's
    "No network interfaces were found" -- and the step said only "ORCA
    calculation failed". The cause and the two ways that work are named
    instead. Reads the last 64 KiB of the output; never raises.
    """
    try:
        with open(output_log, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 65536))
            tail = fh.read().decode("utf-8", "replace")
    except Exception:
        return None
    if not any(mark in tail for mark in _MPI_NO_SOCKET_MARKS):
        return None
    return ("ORCA's parallel (MPI) processes could not start: OpenMPI found no "
            "network socket it may use. An agent's command sandbox allows "
            "none, so a multi-process ORCA run cannot start there. Run the "
            "step with cores=1 in the sandbox, or submit it as a job through "
            "the scheduler, where it runs on a compute node with all its "
            "cores. Retrying with the same cores fails the same way.")


def get_orca_scratch_dir() -> Optional[Path]:
    """Return the active ORCA scratch directory for this run, if any."""
    return _RUN_SCRATCH_DIR


def cleanup_orca_scratch_dir() -> Optional[Path]:
    """Remove the active ORCA scratch directory created for this run."""
    global _RUN_SCRATCH_DIR
    target = _RUN_SCRATCH_DIR
    _RUN_SCRATCH_DIR = None
    if target is None:
        return None

    try:
        if target.exists():
            shutil.rmtree(target)
            logger.info("Removed ORCA scratch directory %s", target)
    except Exception:
        logger.warning("Failed to remove ORCA scratch directory %s", target, exc_info=True)
    return target


def _prepare_orca_environment(extra_scratch: Optional[Path] = None) -> Dict[str, str]:
    """Return a subprocess environment with isolated ORCA scratch settings.

    Args:
        extra_scratch: Optional subdirectory appended to the run scratch path.
    """
    env = os.environ.copy()
    scratch_dir = _ensure_orca_scratch_dir()
    if extra_scratch is not None:
        scratch_dir = scratch_dir / extra_scratch
        scratch_dir.mkdir(parents=True, exist_ok=True)
        _ensure_openmpi_subdir(scratch_dir)

    scratch_str = str(scratch_dir)
    env["ORCA_SCRDIR"] = scratch_str
    env["ORCA_TMPDIR"] = scratch_str
    env.setdefault("TMPDIR", scratch_str)
    env.setdefault("DELFIN_RUN_TOKEN", scratch_dir.name)
    return env

def _validate_candidate(candidate: str) -> Optional[str]:
    """Return a usable executable path when candidate points to a file."""
    if not candidate:
        return None

    expanded = Path(candidate.strip()).expanduser()
    if not expanded.is_file():
        return None

    if not os.access(expanded, os.X_OK):
        return None

    return str(expanded.resolve())


def _iter_orca_candidates() -> Iterable[str]:
    """Yield potential ORCA paths from environment and helper tools."""
    env_keys = ("ORCA_BINARY", "ORCA_PATH")
    for key in env_keys:
        value = os.environ.get(key)
        if value:
            yield value

    which_targets = ["orca"]
    if sys.platform.startswith("win"):
        which_targets.append("orca.exe")

    for target in which_targets:
        located = which(target)
        if located:
            yield located

    locator = which("orca_locate")
    if locator:
        try:
            result = subprocess.run([locator], check=False, capture_output=True, text=True)
        except Exception as exc:
            logger.debug(f"Failed to query orca_locate: {exc}")
        else:
            if result.returncode != 0:
                logger.debug(
                    "orca_locate returned non-zero exit status %s with stderr: %s",
                    result.returncode,
                    result.stderr.strip(),
                )
            else:
                for line in result.stdout.splitlines():
                    stripped = line.strip()
                    if stripped:
                        yield stripped


def find_orca_executable() -> Optional[str]:
    """Locate ORCA using the shared DELFIN QM runtime resolver."""
    valid_path = find_tool_executable("orca")
    if valid_path:
        return valid_path
    logger.error("ORCA executable not found. Please ensure ORCA is installed and in your PATH.")
    return None


def _run_orca_subprocess(
    orca_path: str,
    input_file_path: str,
    output_log: str,
    timeout: Optional[int] = None,
    scratch_subdir: Optional[Path] = None,
    working_dir: Optional[Path] = None,
    extra_env: Optional[Dict[str, str]] = None,
) -> bool:
    """Run ORCA subprocess and capture output. Returns True when successful."""
    process = None
    monitor_thread = None
    stop_event = threading.Event()
    manager = None
    registration_token: Optional[str] = None

    # Get manager early so we can check shutdown status
    try:
        manager = get_global_manager()
    except Exception:
        logger.debug("Failed to get global manager", exc_info=True)

    try:
        with open(output_log, "w") as output_file:
            # Use Popen with process group to ensure all child processes can be killed
            # start_new_session creates a new process group, making cleanup easier
            run_env = {**_prepare_orca_environment(scratch_subdir),
                       # variables for this run only: a recovery's MPI settings
                       **{str(k): str(v) for k, v in (extra_env or {}).items()}}
            process = subprocess.Popen(
                # MPI listens for its ranks on the loopback only, not on
                # every interface of the host (delfin.inbound_guard).
                guarded([orca_path, input_file_path], run_env),
                stdout=output_file,
                stderr=output_file,
                env=run_env,
                start_new_session=True,  # Create new process group
                cwd=str(working_dir) if working_dir is not None else None,
            )

            # Register subprocess for signal-based cleanup
            if manager:
                try:
                    try:
                        cwd_hint = Path(input_file_path).resolve().parent
                    except Exception:
                        cwd_hint = Path.cwd()
                    registration_token = manager.register_subprocess(
                        process,
                        label=input_file_path,
                        cwd=str(cwd_hint),
                    )
                except Exception:
                    logger.debug("Failed to register ORCA subprocess for tracking", exc_info=True)

            # Start progress monitoring thread (disabled by default in batch jobs)
            if _should_monitor_orca_progress():
                input_name = Path(input_file_path).stem
                monitor_thread = threading.Thread(
                    target=_monitor_orca_progress,
                    args=(output_log, stop_event, input_name),
                    daemon=True,
                )
                monitor_thread.start()

            # Wait for completion (check for shutdown request periodically)
            # This allows Ctrl+C to interrupt even when waiting for ORCA
            shutdown_check_interval = 0.5  # Check every 500ms
            remaining_timeout = timeout if timeout else float('inf')
            start_time = time.time()

            while True:
                try:
                    # Check if shutdown was requested (e.g., Ctrl+C)
                    if manager and manager._shutdown_requested.is_set():
                        logger.info("Shutdown requested - terminating ORCA process")
                        _kill_process_group(process)
                        raise KeyboardInterrupt("Shutdown requested")

                    # Wait for process with short timeout
                    wait_timeout = min(shutdown_check_interval, remaining_timeout) if timeout else shutdown_check_interval
                    return_code = process.wait(timeout=wait_timeout)
                    break  # Process finished
                except subprocess.TimeoutExpired:
                    # Process still running, check if we should keep waiting
                    if timeout:
                        elapsed = time.time() - start_time
                        remaining_timeout = timeout - elapsed
                        if remaining_timeout <= 0:
                            # Overall timeout expired
                            raise
                    # Otherwise, loop and check again
                    continue

            # Stop progress monitor
            stop_event.set()
            if monitor_thread:
                monitor_thread.join(timeout=2)

            # Always ensure MPI processes are terminated, even on failure
            def _cleanup_process_group():
                time.sleep(0.5)  # Brief grace period for clean MPI shutdown
                try:
                    _ensure_process_group_terminated(process, grace_timeout=2.0)
                except Exception as e:
                    logger.debug(f"Process cleanup: {e}")

            if return_code != 0:
                _SIGNAL_NAMES = {
                    6: 'SIGABRT', 9: 'SIGKILL (likely OOM-killer)',
                    11: 'SIGSEGV (segfault)', 15: 'SIGTERM (timeout/cancelled)',
                }
                # Detect OOM-kill: SIGKILL via cgroup OOM-killer surfaces as
                # exit code 137 (= 128 + 9) for the wrapped process or as
                # negative -9 if Python observes the signal directly.
                signal_num = None
                if return_code > 128:
                    signal_num = return_code - 128
                    sig_name = _SIGNAL_NAMES.get(signal_num, f'signal {signal_num}')
                    logger.error(f"ORCA killed by {sig_name} (exit code {return_code}) for {input_file_path}")
                elif return_code < 0:
                    signal_num = -return_code
                    sig_name = _SIGNAL_NAMES.get(signal_num, f'signal {signal_num}')
                    logger.error(f"ORCA killed by {sig_name} for {input_file_path}")
                else:
                    logger.error(f"ORCA failed with exit code {return_code} for {input_file_path}")
                logger.error(f"Check {output_log} for details")

                # OOM hint: if the kill looks like cgroup-OOM (SIGKILL/9), tell
                # the user how to lower the SLURM memory headroom in the
                # Dashboard Settings tab → "Scheduling" so the next run doesn't
                # repeat the same crash.
                if signal_num == 9:
                    try:
                        from delfin.workflows.scheduling.manager import _resolve_slurm_mem_headroom
                        current_headroom = _resolve_slurm_mem_headroom()
                        suggested = max(0.50, round(current_headroom - 0.05, 2))
                        logger.warning(
                            "OOM-HINT: ORCA was SIGKILL'd — most likely the Linux "
                            "cgroup OOM-killer (SLURM allocation exceeded). Current "
                            "SLURM memory headroom is %.0f%% of SLURM_MEM_PER_NODE; "
                            "lowering it to %.0f%% in Dashboard Settings → "
                            "'Scheduling (SLURM memory headroom)' will sequence "
                            "parallel jobs more aggressively and prevent repeated "
                            "OOM-kills. (Or set env DELFIN_SLURM_MEM_HEADROOM=%.2f "
                            "for a one-shot override.)",
                            current_headroom * 100, suggested * 100, suggested,
                        )
                    except Exception:  # noqa: BLE001
                        logger.debug("Could not emit OOM hint", exc_info=True)

                _cleanup_process_group()
                return False

            # Check if ORCA actually terminated normally
            success_marker = _check_orca_success(output_log)
            if not success_marker:
                logger.error(f"ORCA did not terminate normally for {input_file_path}")
                logger.error(f"Check {output_log} for error messages")
                _cleanup_process_group()
                return False

            _copy_densitiesinfo(input_file_path, scratch_subdir, working_dir)

            _cleanup_process_group()

            return True

    except subprocess.TimeoutExpired:
        logger.error(f"ORCA timeout after {timeout}s")
        stop_event.set()
        if process:
            _kill_process_group(process)
        return False
    except KeyboardInterrupt:
        logger.warning("ORCA interrupted by user (Ctrl+C)")
        stop_event.set()
        if process:
            _kill_process_group(process)
        raise
    except Exception as e:
        logger.error(f"ORCA subprocess error: {e}")
        stop_event.set()
        if process:
            _kill_process_group(process)
        return False
    finally:
        # Ensure monitor thread is stopped
        stop_event.set()
        if monitor_thread and monitor_thread.is_alive():
            monitor_thread.join(timeout=1)
        if manager and registration_token:
            try:
                manager.unregister_subprocess(registration_token)
            except Exception:
                logger.debug("Failed to unregister ORCA subprocess %s", registration_token, exc_info=True)


def _copy_densitiesinfo(input_file_path: str, scratch_subdir: Optional[Path], working_dir: Optional[Path]) -> None:
    """Copy ORCA .densitiesinfo from scratch to the working directory if available."""
    try:
        scratch_dir = get_orca_scratch_dir()
        if scratch_dir is None:
            return
        if scratch_subdir is not None:
            scratch_dir = scratch_dir / scratch_subdir
        input_path = Path(input_file_path)
        target_dir = Path(working_dir) if working_dir is not None else input_path.parent
        src = scratch_dir / f"{input_path.stem}.densitiesinfo"
        dest = target_dir / src.name
        if src.exists() and not dest.exists():
            try:
                shutil.copy2(src, dest)
                logger.info("Copied %s to %s", src.name, target_dir)
            except Exception as exc:  # noqa: BLE001
                logger.debug("Failed to copy %s: %s", src, exc)
    except Exception as exc:  # noqa: BLE001
        logger.debug("Failed to copy densitiesinfo: %s", exc)


def _check_orca_success(output_file: str) -> bool:
    """Check if ORCA terminated normally by looking for success marker.

    Only reads the last 8 KB since the marker always appears near the end.
    """
    try:
        size = os.path.getsize(output_file)
        with open(output_file, 'r', errors='replace') as f:
            if size > 8192:
                f.seek(size - 8192)
            return 'ORCA TERMINATED NORMALLY' in f.read()
    except Exception as e:
        logger.debug(f"Could not check ORCA success marker: {e}")
        return False


def _monitor_orca_progress(output_file: str, stop_event: threading.Event, input_name: str):
    """Monitor ORCA output file and display progress updates.

    Runs in a background thread and displays/logs interesting progress markers:
    - CPHF/POPLE solver iterations (numerical frequencies)
    - Numerical frequency displacements
    - Convergence markers

    Automatically detects TTY and uses live updates when available,
    falls back to logging in batch environments (SLURM, PBS, etc.).

    Args:
        output_file: Path to ORCA output file to monitor
        stop_event: Threading event to signal monitoring should stop
        input_name: Name of input file (for display purposes)
    """
    # Initialize progress display (auto-detects TTY)
    progress = ProgressDisplay()

    last_size = 0
    last_update_time = time.time()
    update_interval = 300  # Update every 5 minutes (optimized for cluster I/O)

    # Track last displayed progress to avoid redundant updates
    last_progress_state = None

    while not stop_event.is_set():
        try:
            # Wait for output file to exist
            if not os.path.exists(output_file):
                time.sleep(30)
                continue

            current_size = os.path.getsize(output_file)
            current_time = time.time()

            # Check if file is growing
            if current_size > last_size:
                # Only check for updates if enough time has passed
                if (current_time - last_update_time) >= update_interval:
                    try:
                        with open(output_file, 'r', errors='replace') as f:
                            # Read last 5000 bytes for recent activity
                            f.seek(max(0, current_size - 5000))
                            recent_content = f.read()
                            recent_lines = recent_content.split('\n')[-50:]

                            progress_message = None
                            progress_key = None  # To detect duplicates
                            is_persistent = False

                            # Check patterns in priority order (most specific first)
                            # Process lines in reverse to get most recent match
                            for line in reversed(recent_lines):

                                # Priority 1: CPHF/POPLE solver progress (numerical frequencies)
                                # Example: "ITERATION   5:  (  3.47 sec  162/162 done)"
                                if 'ITERATION' in line and 'done)' in line:
                                    match = _CPHF_PATTERN.search(line)
                                    if match:
                                        iteration, current, total = match.groups()
                                        percent = (int(current) / int(total)) * 100
                                        progress_message = (
                                            f"[{input_name}] CPHF/POPLE iteration {iteration}: "
                                            f"{current}/{total} ({percent:.1f}%)"
                                        )
                                        progress_key = f"cphf_{iteration}_{current}"
                                        break

                                # Priority 2: Frequency displacement progress
                                # Example: "Calculating gradient on displaced geometry 24 (of 162)"
                                elif 'displaced geometry' in line:
                                    match = _FREQ_PATTERN.search(line)
                                    if match:
                                        current, total = match.groups()
                                        percent = (int(current) / int(total)) * 100
                                        progress_message = (
                                            f"[{input_name}] Frequency calculation: "
                                            f"displaced geometry {current}/{total} ({percent:.1f}%)"
                                        )
                                        progress_key = f"freq_{current}"
                                        break

                                # Priority 3: Optimization convergence (persistent message)
                                elif 'THE OPTIMIZATION HAS CONVERGED' in line:
                                    progress_message = f"[{input_name}] Geometry optimization converged"
                                    progress_key = "opt_converged"
                                    is_persistent = True
                                    break

                                # Priority 4: SCF convergence (persistent message)
                                elif 'SCF CONVERGED' in line:
                                    progress_message = f"[{input_name}] SCF converged"
                                    progress_key = "scf_converged"
                                    is_persistent = True
                                    break

                            # Only update display if we found NEW progress (different from last state)
                            # This ensures no output when nothing has changed
                            if progress_message and progress_key and progress_key != last_progress_state:
                                progress.update(progress_message, persistent=is_persistent)
                                last_update_time = current_time
                                last_progress_state = progress_key

                    except OSError as e:
                        logger.debug(f"Could not read ORCA output file {output_file}: {e}")
                    except Exception as e:
                        logger.debug(f"Error processing ORCA output: {e}")

                # Always update last_size when file grows
                last_size = current_size

            # Sleep between checks
            time.sleep(60)

        except Exception as e:
            logger.debug(f"Progress monitor error: {e}")
            time.sleep(60)

    # Finalize progress display when stopping
    # This ensures clean output (newline in TTY mode)
    progress.finalize()


def _ensure_process_group_terminated(process: subprocess.Popen, grace_timeout: float = 2.0) -> None:
    """Ensure all processes in the process group are terminated, even orphaned children.

    ORCA sometimes leaves MPI worker processes running even after the main process exits.
    This function checks for such orphans and cleans them up.
    """
    try:
        pgid = os.getpgid(process.pid)
    except (ProcessLookupError, OSError):
        # Process group already gone
        return

    if psutil is None:
        # psutil not available, use fallback
        logger.debug("psutil not available, using process group kill fallback")
        try:
            os.killpg(pgid, signal.SIGTERM)
            time.sleep(grace_timeout)
            os.killpg(pgid, signal.SIGKILL)
        except (ProcessLookupError, OSError):
            pass
        return

    try:
        # Find all processes in this process group
        orphans = []
        for proc in psutil.process_iter(['pid', 'name', 'status']):
            try:
                if os.getpgid(proc.pid) == pgid and proc.pid != process.pid:
                    orphans.append(proc)
            except (psutil.NoSuchProcess, ProcessLookupError, OSError):
                continue

        if not orphans:
            return  # All clean

        logger.debug(f"Found {len(orphans)} orphaned processes in group {pgid}")

        # Try graceful termination first
        for proc in orphans:
            try:
                proc.terminate()
            except (psutil.NoSuchProcess, ProcessLookupError):
                pass

        # Wait for grace period
        gone, alive = psutil.wait_procs(orphans, timeout=grace_timeout)

        # Force kill any survivors
        for proc in alive:
            try:
                logger.warning(f"Force killing orphaned ORCA process {proc.pid} ({proc.name()})")
                proc.kill()
            except (psutil.NoSuchProcess, ProcessLookupError):
                pass

    except Exception as e:
        # If psutil fails, fall back to process group kill
        logger.debug(f"Orphan cleanup via psutil failed: {e}, using fallback")
        try:
            os.killpg(pgid, signal.SIGTERM)
            # `time` is imported at module level. Importing it again here made
            # it a local name for the whole function, so the psutil-less branch
            # above raised UnboundLocalError on its own time.sleep and never
            # reached its SIGKILL — the orphaned MPI workers it exists to
            # remove kept running and holding cores.
            time.sleep(grace_timeout)
            os.killpg(pgid, signal.SIGKILL)
        except (ProcessLookupError, OSError):
            pass


def _kill_process_group(process: subprocess.Popen) -> None:
    """Kill entire process group including all child processes (like mpirun)."""
    if process.poll() is None:  # Process still running
        try:
            # Send SIGTERM to entire process group
            os.killpg(os.getpgid(process.pid), signal.SIGTERM)
            logger.info(f"Sent SIGTERM to process group {os.getpgid(process.pid)}")

            # Wait a bit for graceful shutdown
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                # Force kill if still running
                os.killpg(os.getpgid(process.pid), signal.SIGKILL)
                logger.warning(f"Sent SIGKILL to process group {os.getpgid(process.pid)}")
                process.wait()
        except ProcessLookupError:
            # Process already terminated
            pass
        except Exception as e:
            logger.error(f"Error killing process group: {e}")


_RESUME_BASE_RE = re.compile(r'^[^\S\n]*%base[^\S\n]+"?([^"\s]+)"?', re.IGNORECASE | re.MULTILINE)
_RESUME_KEYWORD_RE = re.compile(r"^[^\S\n]*!(.*)$", re.MULTILINE)
_RESUME_COORD_RE = re.compile(
    r"^([^\S\n]*\*[^\S\n]*xyz[^\S\n]+\S+[^\S\n]+\S+[^\S\n]*\n)(.*?)(^[^\S\n]*\*[^\S\n]*$)",
    re.IGNORECASE | re.MULTILINE | re.DOTALL,
)
_RESUME_XYZFILE_RE = re.compile(
    r"^([^\S\n]*\*[^\S\n]*xyzfile[^\S\n]+\S+[^\S\n]+\S+[^\S\n]+)(\S+)",
    re.IGNORECASE | re.MULTILINE,
)
_RESUME_FREQ_BLOCK_RE = re.compile(
    r"^[^\S\n]*%freq\b(.*?)^[^\S\n]*end[^\S\n]*$",
    re.IGNORECASE | re.MULTILINE | re.DOTALL,
)
_RESUME_FREQ_KEYWORDS = {"FREQ", "NUMFREQ", "ANFREQ"}


def _read_xyz_atoms(path: Path) -> Optional[List[str]]:
    """Return the atom lines of an XYZ file, or None if it is not usable."""
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    if len(lines) < 3:
        return None
    try:
        count = int(lines[0].split()[0])
    except (ValueError, IndexError):
        return None
    atoms = [line.rstrip() for line in lines[2:2 + count] if line.strip()]
    if len(atoms) != count or count == 0:
        return None
    return atoms


def _ended_in_error(out_path: Path) -> bool:
    """Whether ORCA stopped on an error rather than being cut off mid-run.

    A job killed by the walltime simply stops writing; one that failed says so.
    The distinction matters for resuming: continuing from the last geometry of
    a run that blew up on that very geometry would just reproduce the failure,
    and would spend the recovery attempts doing it.
    """
    try:
        size = out_path.stat().st_size
        with out_path.open(encoding="utf-8", errors="replace") as handle:
            if size > 8192:
                handle.seek(size - 8192)
            tail = handle.read().lower()
    except OSError:
        return False
    return (
        "error termination" in tail
        or "aborting the run" in tail
        or "orca finished by error" in tail
    )


def _atom_elements(atom_lines: Iterable[str]) -> List[str]:
    """Element symbols of coordinate lines, upper-cased for comparison."""
    elements = []
    for line in atom_lines:
        parts = line.split()
        if len(parts) >= 4:
            elements.append(parts[0].upper())
    return elements


def _resume_partial_orca_run(
    content: str,
    input_path: Path,
    parent_dir: Path,
    output_path: Path,
    work_dir: Optional[Path] = None,
) -> Tuple[str, List[str]]:
    """Let a re-submitted ORCA job continue where the previous attempt died.

    When a job is killed — walltime, OOM, scancel — ORCA leaves behind exactly
    two things this can build on, and both are ORCA's own restart mechanisms:

    * ``<base>.xyz``, rewritten after every completed optimisation cycle, so a
      geometry optimisation can start from the last accepted structure instead
      of from the original input geometry.
    * ``<base>.hess``, which ORCA reads back under ``%freq restart true``.
      Verified against ORCA 6.1.1: it reports "<<<RESTART CALCULATION>>> /
      Found Hessian file" and recomputes none of the displacements. Note that
      ORCA writes this file only once the Hessian is complete — a numerical
      frequency run killed midway leaves no partial Hessian and unavoidably
      starts over.

    Nothing about the calculation itself changes: same keywords, same method,
    same basis. Only the starting coordinates move forward, to the point ORCA
    would itself have continued from. The edit is applied to the isolated copy
    of the input, so the file in the job directory stays exactly as written.

    Resuming is gated on the element sequence still matching, which is what
    catches the case of a job directory reused for a different molecule. The
    stored fingerprint cannot serve as that gate: it is only written on
    success, so a killed job never has one.

    Returns the (possibly rewritten) input text and a list of human-readable
    notes describing what was reused — empty when nothing was.
    """
    notes: List[str] = []
    try:
        if not output_path.exists() or smart_recalc.has_ok_marker(output_path):
            # Either a fresh run, or one that finished — smart_recalc decides.
            return content, notes

        new_job = re.search(r"\$new_job", content, re.IGNORECASE)
        split_at = new_job.start() if new_job else len(content)
        first_job, rest = content[:split_at], content[split_at:]

        keywords = {
            token.upper()
            for line in _RESUME_KEYWORD_RE.findall(first_job)
            for token in line.split()
        }
        wants_opt = any(kw.startswith("OPT") for kw in keywords)
        wants_freq = bool(keywords & _RESUME_FREQ_KEYWORDS)

        base_match = _RESUME_BASE_RE.search(first_job)
        base = base_match.group(1) if base_match else input_path.stem

        if wants_opt and not _ended_in_error(output_path):
            geom_path = parent_dir / f"{base}.xyz"
            resumed = _read_xyz_atoms(geom_path)
            if resumed:
                coord_match = _RESUME_COORD_RE.search(first_job)
                xyzfile_match = _RESUME_XYZFILE_RE.search(first_job)
                if coord_match:
                    current = [
                        line for line in coord_match.group(2).splitlines() if line.strip()
                    ]
                    if _atom_elements(current) == _atom_elements(resumed):
                        first_job = (
                            first_job[:coord_match.start(2)]
                            + "\n".join(resumed)
                            + "\n"
                            + first_job[coord_match.end(2):]
                        )
                        notes.append(
                            f"geometry continued from {geom_path.name} "
                            f"({len(resumed)} atoms)"
                        )
                elif xyzfile_match:
                    current_path = Path(xyzfile_match.group(2))
                    if not current_path.is_absolute():
                        current_path = parent_dir / current_path
                    current = _read_xyz_atoms(current_path) or []
                    if (
                        current
                        and current_path != geom_path
                        and _atom_elements(current) == _atom_elements(resumed)
                    ):
                        first_job = (
                            first_job[:xyzfile_match.start(2)]
                            + str(geom_path)
                            + first_job[xyzfile_match.end(2):]
                        )
                        notes.append(f"geometry continued from {geom_path.name}")

        hess_path = parent_dir / f"{base}.hess"
        if wants_freq and hess_path.is_file():
            # ORCA derives the restart file from %base and looks for it in its
            # working directory, not next to the input. Running isolated, that
            # directory is empty, and ORCA answers with "No Restart data found
            # - Restarting from scratch" while still reporting a restart — so
            # the Hessian has to travel with the job or the flag is a lie.
            if work_dir is not None and work_dir != parent_dir:
                try:
                    shutil.copy2(hess_path, work_dir / hess_path.name)
                except OSError as exc:
                    logger.debug(f"Could not stage {hess_path.name} for restart: {exc}")
                    return (first_job + rest, notes) if notes else (content, notes)

            freq_block = _RESUME_FREQ_BLOCK_RE.search(first_job)
            if freq_block:
                if not re.search(r"\brestart\b", freq_block.group(1), re.IGNORECASE):
                    insert_at = freq_block.start(1)
                    first_job = (
                        first_job[:insert_at]
                        + "\n  restart true"
                        + first_job[insert_at:]
                    )
                    notes.append(f"Hessian restart enabled from {base}.hess")
            else:
                anchor = _RESUME_COORD_RE.search(first_job) or _RESUME_XYZFILE_RE.search(first_job)
                insert_at = anchor.start() if anchor else len(first_job)
                first_job = (
                    first_job[:insert_at]
                    + "%freq\n  restart true\nend\n"
                    + first_job[insert_at:]
                )
                notes.append(f"Hessian restart enabled from {base}.hess")

        if notes:
            return first_job + rest, notes
        return content, notes
    except Exception as exc:  # noqa: BLE001
        # Resuming is an optimisation, never a precondition: any surprise here
        # must leave the job running exactly as it would have without it.
        logger.debug(f"Could not prepare resume for {input_path.name}: {exc}")
        return content, []


def _path_is_within(candidate: Path, root: Path) -> bool:
    """Return True when *candidate* lies inside *root*.

    Both paths are resolved first so a symlinked scratch mount (common on
    clusters, e.g. /scratch -> /mnt/local) still compares equal. A path that
    cannot be resolved is treated as "outside", which keeps the caller on its
    previous, more conservative behaviour.
    """
    # One containment check for the package; it also answers False on a
    # symlink loop, where Path.resolve raises RuntimeError on Python <= 3.12.
    from delfin.common.paths import is_within
    return is_within(candidate, root)


def _isolation_base(parent_dir: Path, scratch_env: Optional[str]) -> Path:
    """Where the isolated ORCA directory goes: the scratch, or the job folder.

    The scratch from DELFIN_SCRATCH / ORCA_SCRDIR is used unless the job
    folder already lies on it.  A scratch that cannot be created or used (a
    symlink loop, no permission, a file in the way) does not crash the run:
    the isolated directory then stays in the job folder, the same place as
    without a scratch, and a warning names the scratch path.
    """
    if not scratch_env or _path_is_within(parent_dir, Path(scratch_env)):
        return parent_dir
    base = Path(scratch_env)
    try:
        base.mkdir(parents=True, exist_ok=True)
        if not base.is_dir():
            raise NotADirectoryError(str(base))
    except (OSError, RuntimeError) as exc:
        logger.warning("ORCA scratch %s cannot be used (%s); the isolated run "
                       "stays in %s", base, exc, parent_dir)
        return parent_dir
    return base


def _run_orca_isolated(
    orca_path: str,
    input_path: Path,
    output_path: Path,
    timeout: Optional[int] = None,
    *,
    scratch_subdir: Optional[Path] = None,
    copy_files: Optional[Iterable[str]] = None,
    extra_env: Optional[Dict[str, str]] = None,
) -> bool:
    """Run ORCA in an isolated subdirectory to prevent race conditions.

    Creates a temporary subdirectory, copies necessary files there, runs ORCA,
    and copies results back. This is essential for parallel ORCA execution on
    distributed filesystems like Lustre where file operations have latency.

    Args:
        orca_path: Path to ORCA executable
        input_path: Absolute path to input file
        output_path: Absolute path for output file
        timeout: Optional timeout in seconds
        scratch_subdir: Optional scratch subdirectory
        copy_files: Specific files to copy (e.g., ["S1.gbw", "T1.xyz"]).
                   If None, copies files with same basename as input.

    Returns:
        bool: True if successful, False otherwise
    """
    basename = input_path.stem
    parent_dir = input_path.parent

    # Remove legacy empty isolation directory names from older releases
    # (e.g. ".orca_iso_initial") so they don't accumulate in work folders.
    legacy_iso_dir = parent_dir / f".orca_iso_{basename}"
    if legacy_iso_dir.exists():
        try:
            if legacy_iso_dir.is_dir() and not any(legacy_iso_dir.iterdir()):
                legacy_iso_dir.rmdir()
                logger.debug(f"Removed legacy empty isolation directory: {legacy_iso_dir}")
        except Exception as exc:  # noqa: BLE001
            logger.debug(f"Could not remove legacy isolation directory {legacy_iso_dir}: {exc}")

    # Verify all required dependency files exist before creating isolated directory
    if copy_files:
        missing_files = [f for f in copy_files if not (parent_dir / f).exists()]
        if missing_files:
            logger.error(
                f"Cannot run isolated ORCA for '{input_path.name}': "
                f"missing dependency files: {missing_files}"
            )
            return False

    # Place iso_dir on scratch when available to avoid HOME filesystem I/O.
    #
    # When parent_dir already lives on that scratch, keep the isolated
    # directory next to it instead of parking it at the scratch root. The job
    # wrapper only walks its own RUN_DIR ($DELFIN_SCRATCH/run) when it rescues
    # and syncs results, so an iso_dir one level above RUN_DIR is invisible to
    # it: everything inside (.gbw, .hess, .opt, .engrad) then exists only until
    # the copy-back at the end of this function runs. If the job is killed
    # first — walltime, OOM, scancel — the whole run is unrecoverable even
    # though the wrapper performed a full backup. Keeping iso_dir under
    # parent_dir also gives the wrapper the correct destination for free,
    # because it restores each rescued file to dirname(iso_dir).
    scratch_env = os.environ.get("DELFIN_SCRATCH") or os.environ.get("ORCA_SCRDIR")
    iso_base = _isolation_base(parent_dir, scratch_env)

    # Ensure uniqueness even when multiple jobs run in parallel threads.
    run_token = uuid.uuid4().hex[:8]
    thread_id = threading.get_ident()
    iso_dir = iso_base / f".orca_iso_{basename}_{os.getpid()}_{thread_id}_{run_token}"

    try:
        # Create isolated directory
        iso_dir.mkdir(parents=True, exist_ok=True)
        logger.debug(f"Created isolated ORCA directory: {iso_dir}")

        # Copy input file only (dependencies are accessed via ../ paths)
        iso_input = iso_dir / input_path.name
        shutil.copy2(input_path, iso_input)

        # Rewrite file references in the copied input to use absolute paths.
        # This avoids copying large files (GBW can be GB!) while maintaining
        # isolation — and works regardless of where iso_dir is located
        # (scratch or parent_dir subdirectory).
        try:
            iso_inp_content = iso_input.read_text(encoding='utf-8', errors='replace')
            modified = False

            # Rewrite %moinp paths to absolute
            # - Already absolute paths (/scratch/...) stay unchanged
            # - Relative paths (file.gbw) become absolute to parent_dir
            def rewrite_moinp(m):
                filename = m.group(1)
                if filename.startswith('/'):
                    return m.group(0)
                abs_path = str(parent_dir / filename)
                return f'%moinp "{abs_path}"'
            new_content, n = re.subn(r'%moinp\s+"([^"]+)"', rewrite_moinp, iso_inp_content, flags=re.IGNORECASE)
            if n > 0:
                iso_inp_content = new_content
                modified = True
                logger.debug(f"Rewrote {n} %moinp reference(s) to absolute path")

            # Rewrite "* xyzfile charge mult file.xyz" to an absolute path
            # in every job.  ORCA runs with cwd=iso_dir, where only the input
            # was copied, so a relative name there resolves to nothing.  The
            # exception is a later job that reads the geometry an EARLIER
            # job of the same input wrote into iso_dir: ORCA names it after
            # the input stem, or after that job's %base (an OPT followed by
            # "* xyzfile ... <stem>.xyz").  Such a name stays relative.
            job_texts = re.split(r'(?im)^(?=[ \t]*\$new_job)', iso_inp_content)
            produced_here = {f"{input_path.stem}.xyz"}
            rewritten_jobs = []
            n_xyz = 0
            for job_index, job_text in enumerate(job_texts):
                def rewrite_xyzfile(m, _later=job_index > 0):
                    prefix, charge, mult, filename = m.group(1), m.group(2), m.group(3), m.group(4)
                    if filename.startswith('/'):
                        return m.group(0)
                    if _later and filename in produced_here:
                        return m.group(0)
                    abs_path = str(parent_dir / filename)
                    return f'{prefix}xyzfile {charge} {mult} {abs_path}'
                new_job_text, n = re.subn(r'(\*\s*)xyzfile\s+(\S+)\s+(\S+)\s+(\S+)', rewrite_xyzfile, job_text, flags=re.IGNORECASE)
                n_xyz += n
                rewritten_jobs.append(new_job_text)
                job_base = _extract_base_label(job_text.splitlines())
                if job_base:
                    produced_here.add(f"{job_base}.xyz")
            new_content = "".join(rewritten_jobs)
            if n_xyz > 0 and new_content != iso_inp_content:
                iso_inp_content = new_content
                modified = True
                logger.debug("Rewrote xyzfile reference(s) to absolute path")

            # Rewrite "file.hess" -> absolute path
            def rewrite_hess(m):
                filename = m.group(1)
                if filename.startswith('/'):
                    return m.group(0)
                abs_path = str(parent_dir / filename)
                return f'"{abs_path}"'
            new_content, n = re.subn(r'"([^"]+\.hess)"', rewrite_hess, iso_inp_content, flags=re.IGNORECASE)
            if n > 0:
                iso_inp_content = new_content
                modified = True
                logger.debug(f"Rewrote {n} .hess reference(s) to absolute path")

            # Continue a previous attempt that was killed before ORCA could
            # terminate normally, rather than repeating work it already did.
            resumed_content, resume_notes = _resume_partial_orca_run(
                iso_inp_content, input_path, parent_dir, output_path, work_dir=iso_dir
            )
            if resume_notes:
                iso_inp_content = resumed_content
                modified = True
                for note in resume_notes:
                    logger.info("[resume] %s: %s", input_path.name, note)

            # Write back if modified
            if modified:
                iso_input.write_text(iso_inp_content, encoding='utf-8')
        except Exception as e:
            logger.debug(f"Could not rewrite paths in input: {e}")

        # Run ORCA in the isolated directory.
        # Each isolated job gets its own scratch subdirectory to prevent
        # temp file collisions (e.g., V-matrix) between parallel ORCA jobs.
        #
        # IMPORTANT: ORCA's main output (.out) is written DIRECTLY to
        # parent_dir/<output_name>, NOT to iso_dir. This way:
        #   1. The output file is visible in /calc/ via periodic sync from
        #      the very first ORCA write (header, basis-set echo, SCF iters).
        #   2. If iso_dir disappears mid-run (ORCA's own scratch cleanup,
        #      Lustre/NFS glitch, MPI fault), the captured stdout/stderr
        #      survives — we have a real diagnosis instead of "[Errno 2]
        #      No such file or directory" with nothing to look at.
        # Temp files (.gbw, .tmp, .densities, scratch artefacts) still land
        # in iso_dir via working_dir, preserving the race-condition isolation
        # between parallel ORCA jobs that the iso_dir was designed for.
        # output_path is unique per workflow job (S0.out, S1.out, …) so writing
        # directly to it cannot create a cross-job race.
        try:
            output_path.parent.mkdir(parents=True, exist_ok=True)
        except Exception as mkdir_exc:  # noqa: BLE001
            logger.debug(f"Could not pre-create parent dir {output_path.parent}: {mkdir_exc}")
        effective_scratch = scratch_subdir if scratch_subdir else Path(iso_dir.name)
        success = _run_orca_subprocess(
            orca_path,
            str(iso_input),
            str(output_path),
            timeout,
            scratch_subdir=effective_scratch,
            working_dir=iso_dir,
            extra_env=extra_env,
        )

        # Copy auxiliary files (.gbw, .densities, .opt, .engrad, .hess, …)
        # from iso_dir back to parent_dir. The .out file is already there
        # (written directly above). Defensive against iso_dir disappearing
        # mid-iteration: each file copy is independently try/excepted, and
        # the iterdir() itself is wrapped — if iso_dir is gone we still
        # have the main .out from the direct write above.
        try:
            iso_entries = list(iso_dir.iterdir())
        except OSError as iter_exc:
            logger.debug(f"Could not list isolated dir {iso_dir} for aux-file copy: {iter_exc}")
            iso_entries = []
        for src in iso_entries:
            try:
                if not src.is_file():
                    continue
            except OSError:
                continue
            if src == iso_input:
                continue
            dest = parent_dir / src.name
            try:
                _replace_shared_file(dest)
                shutil.copy2(src, dest)
                logger.debug(f"Copied result {src.name} back from isolated directory")
            except Exception as exc:  # noqa: BLE001
                logger.debug(f"Could not copy {src} back to {dest}: {exc}")

        if success:
            logger.info(f"ORCA run successful for '{input_path.name}' (isolated)")

        return success

    except Exception as e:
        logger.error(f"Error in isolated ORCA execution: {e}")
        return False

    finally:
        # ORCA stdout is now written directly to output_path (parent_dir),
        # so no separate rescue copy is needed before cleanup. The aux-file
        # copy-back above is best-effort and tolerates iso_dir vanishing.
        _cleanup_isolated_dir(iso_dir)


def _replace_shared_file(dest: Path) -> None:
    """Make *dest* a file of its own before a result is copied onto it.

    An OCCUPIER stage starts its first configuration from the orbitals of the
    stage before it, handed over as ``input.gbw`` -> ``../<parent>/inputN.gbw``
    (a symlink, or a hard link where symlinks fail).  Copying the result onto
    that name wrote through the link: the stage's own orbitals went into the
    parent's file.  In the archive every one of the 898 parent orbital files a
    later stage linked to was rewritten after its own job had ended.
    """
    try:
        if dest.is_symlink() or (dest.exists() and dest.stat().st_nlink > 1):
            dest.unlink()
    except OSError as exc:
        logger.debug("Could not unlink shared result file %s: %s", dest, exc)


def _cleanup_isolated_dir(iso_dir: Path, initial_delay: float = 0.5) -> None:
    """Remove an isolated ORCA working directory.

    Uses multiple retry attempts with increasing delays to handle
    distributed filesystems (Lustre, NFS) where file handles may
    not be released immediately after process termination.

    Args:
        iso_dir: Path to the isolated directory to remove.
        initial_delay: Seconds to wait before first deletion attempt,
                       allowing MPI processes and file handles to close.
    """
    if not iso_dir.exists():
        return

    # Initial delay to let MPI processes and file handles close
    if initial_delay > 0:
        time.sleep(initial_delay)

    last_exc: Optional[Exception] = None
    # More attempts with longer delays for distributed filesystems
    max_attempts = 5
    for attempt in range(max_attempts):
        try:
            shutil.rmtree(iso_dir)
            logger.debug(f"Cleaned up isolated directory: {iso_dir}")
            return
        except Exception as exc:  # noqa: BLE001
            last_exc = exc
            # Try to fix permissions before next attempt
            try:
                for root, dirs, files in os.walk(iso_dir, topdown=False):
                    for name in files:
                        try:
                            os.chmod(Path(root) / name, 0o600)
                        except Exception:
                            pass
                    for name in dirs:
                        try:
                            os.chmod(Path(root) / name, 0o700)
                        except Exception:
                            pass
                try:
                    os.chmod(iso_dir, 0o700)
                except Exception:
                    pass
            except Exception:
                pass
            if attempt < max_attempts - 1:
                # Exponential backoff: 1s, 2s, 4s, 8s
                delay = min(1.0 * (2 ** attempt), 10.0)
                logger.debug(
                    f"Cleanup attempt {attempt + 1} failed for {iso_dir}, "
                    f"retrying in {delay:.1f}s: {exc}"
                )
                time.sleep(delay)

    # Some filesystems intermittently fail rmtree but leave an empty directory.
    # In that case, try a final plain rmdir so no empty .orca_iso_* folder remains.
    try:
        if iso_dir.exists() and iso_dir.is_dir() and not any(iso_dir.iterdir()):
            iso_dir.rmdir()
            logger.debug(f"Removed empty isolated directory via fallback rmdir: {iso_dir}")
            return
    except Exception as exc:  # noqa: BLE001
        last_exc = exc

    if last_exc is not None:
        logger.warning(f"Could not clean up isolated directory {iso_dir}: {last_exc}")


def _check_input_before_start(input_path: Path, *, working_dir: Optional[Path], isolate: bool) -> None:
    """delfin.common.orca_input_precheck on the input ORCA is about to read; never raises.

    Relative file names are looked up where ORCA will look for them: next to
    the input for an isolated run (its copy names them by absolute path), in
    ``working_dir`` otherwise, else in the current directory.
    """
    try:
        from delfin.common.orca_input_precheck import check_before_start

        if isolate:
            base_dir = input_path.parent
        elif working_dir is not None:
            base_dir = Path(working_dir)
        else:
            base_dir = Path.cwd()
        check_before_start(input_path, base_dir=base_dir)
    except Exception as exc:  # noqa: BLE001 - the check never stops a start
        logger.info("[input_check] %s not checked: %s: %s", input_path.name, type(exc).__name__, exc)


def run_orca(
    input_file_path: str,
    output_log: str,
    timeout: Optional[int] = None,
    *,
    scratch_subdir: Optional[Path] = None,
    working_dir: Optional[Path] = None,
    isolate: bool = False,
    copy_files: Optional[Iterable[str]] = None,
    extra_env: Optional[Dict[str, str]] = None,
) -> bool:
    """Execute ORCA calculation with specified input file.

    Runs ORCA subprocess with input file and captures output to log file.
    Logs success/failure and handles subprocess errors.

    Args:
        input_file_path: Path to ORCA input file (.inp)
        output_log: Path for ORCA output file (.out)
        timeout: Optional timeout in seconds for ORCA calculation
        scratch_subdir: Optional subdirectory for ORCA scratch files
        working_dir: Optional working directory for ORCA execution
        isolate: If True, run ORCA in an isolated temporary subdirectory.
                 This prevents race conditions when multiple ORCA jobs run
                 in parallel (e.g., on Lustre filesystems). Input files are
                 copied to the isolated directory, ORCA runs there, and
                 results are copied back.
        copy_files: When isolate=True, specific dependency files to copy
                   (e.g., ["S1.gbw", "T1.xyz"]). If None, copies files with
                   same basename as input.

    Returns:
        bool: True if ORCA completed successfully, False otherwise
    """
    orca_path = find_orca_executable()
    if not orca_path:
        return False

    input_path = Path(input_file_path)
    output_path = Path(output_log)

    if working_dir is not None:
        working_dir = Path(working_dir)
        if not input_path.is_absolute():
            input_path = (Path.cwd() / input_path).resolve()
        if not output_path.is_absolute():
            output_path = (Path.cwd() / output_path).resolve()
    else:
        if not input_path.is_absolute():
            input_path = input_path.resolve()
        if not output_path.is_absolute():
            output_path = output_path.resolve()

    # Apply CONTROL overrides like keyword:<base>=... / addition:<base>=...
    _apply_control_overrides_to_input(input_path, working_dir)

    extra_deps = []
    if copy_files:
        for dep in copy_files:
            try:
                dep_path = Path(dep)
                if not dep_path.is_absolute():
                    dep_path = input_path.parent / dep_path
                extra_deps.append(dep_path)
            except Exception:
                continue

    # Smart recalc: skip execution when inp+deps are unchanged and output is complete.
    # The check runs *after* overrides are applied so any override-induced change is
    # captured in the fingerprint.
    if smart_recalc.should_skip(input_path, output_path, extra_deps=extra_deps):
        logger.info(
            "[smart_recalc] Skipping ORCA for '%s'; inp+deps unchanged and output complete.",
            input_file_path,
        )
        return _auto_generate_nmr_report(input_path, output_path)

    # Legacy completed runs may predate the .fprint sidecar. Bootstrap it here so
    # recalc can resume deterministically for xTB/GOAT/GUPPY and regular ORCA jobs.
    #
    # A complete output is not on its own evidence that it belongs to the input
    # beside it, and this branch used to treat it as such — then stamp the
    # current input as the one that produced it. Change a functional and
    # resubmit after a walltime kill and the finished jobs are skipped, their
    # old numbers reported under the new settings, with the fresh fingerprint
    # asserting that everything agrees. ORCA copies its input into the head of
    # the output, so that claim can simply be checked. Where it cannot be —
    # output without an echo, e.g. a raw xTB log — the previous behaviour
    # stands, since there is nothing to contradict.
    fp_path = input_path.with_suffix(input_path.suffix + ".fprint")
    required_outputs = smart_recalc.required_orca_outputs(inp_path=input_path, out_path=output_path)
    if (
        smart_recalc.recalc_enabled()
        and smart_recalc.smart_mode_enabled()
        and not fp_path.exists()
        and smart_recalc.output_belongs_to_job(input_path, output_path)
        and smart_recalc.outputs_complete(
            input_path,
            output_path,
            required_outputs=required_outputs,
        )
    ):
        smart_recalc.store_fingerprint(input_path, extra_deps=extra_deps)
        logger.info(
            "[smart_recalc] Skipping ORCA for '%s'; complete output found and missing fingerprint bootstrapped.",
            input_file_path,
        )
        return _auto_generate_nmr_report(input_path, output_path)

    # ORCA starts now: read the input with DELFIN's own parser first and say
    # what looks wrong (log + <base>.input_check.txt).  Warn only -- the input
    # is not changed and nothing here can stop the start (orca.input_check).
    _check_input_before_start(input_path, working_dir=working_dir, isolate=isolate)

    # Isolated execution: run ORCA in a separate subdirectory to avoid
    # race conditions on parallel filesystems (Lustre)
    if isolate:
        result = _run_orca_isolated(
            orca_path,
            input_path,
            output_path,
            timeout,
            scratch_subdir=scratch_subdir,
            copy_files=copy_files,
            extra_env=extra_env,
        )
        if result:
            smart_recalc.store_fingerprint(input_path, extra_deps=extra_deps)
            return _auto_generate_nmr_report(input_path, output_path)
        return False

    try:
        output_path.parent.mkdir(parents=True, exist_ok=True)
    except Exception:
        # Directory might already exist or creation could fail due to permissions;
        # defer handling to the subprocess call / open().
        pass

    if _run_orca_subprocess(
        orca_path,
        str(input_path),
        str(output_path),
        timeout,
        scratch_subdir=scratch_subdir,
        working_dir=working_dir,
        extra_env=extra_env,
    ):
        logger.info(f"ORCA run successful for '{input_file_path}'")
        smart_recalc.store_fingerprint(input_path, extra_deps=extra_deps)
        return _auto_generate_nmr_report(input_path, output_path)
    return False




def run_orca_with_intelligent_recovery(
    input_file_path: str,
    output_log: str,
    timeout: Optional[int] = None,
    *,
    scratch_subdir: Optional[Path] = None,
    working_dir: Optional[Path] = None,
    isolate: bool = False,
    copy_files: Optional[Iterable[str]] = None,
    config: Optional[Dict] = None,
) -> bool:
    """Execute ORCA with intelligent error detection and automatic recovery.

    This function combines transient error retry logic with intelligent
    error-specific recovery strategies. It detects specific ORCA failures
    (SCF convergence, TRAH crashes, etc.) and automatically modifies the
    input file with appropriate fixes, using MOREAD to continue from the
    last successful state.

    Recovery features:
    - Automatic error classification (SCF, TRAH, geometry, MPI, etc.)
    - Progressive escalation of fixes across retry attempts
    - MOREAD-based continuation from last .gbw state
    - Preservation of basis sets and geometry
    - State tracking to prevent infinite loops

    Args:
        input_file_path: Path to ORCA input file (.inp)
        output_log: Path for ORCA output file (.out)
        timeout: Optional timeout in seconds
        scratch_subdir: Optional scratch subdirectory
        working_dir: Optional working directory
        isolate: If True, run ORCA in isolated subdirectory (for parallel execution)
        copy_files: When isolate=True, specific dependency files to copy
        config: Configuration dict with recovery settings

    Returns:
        bool: True if ORCA completed successfully, False otherwise

    Configuration options (in CONTROL.txt):
        enable_auto_recovery: Enable intelligent error recovery (yes/no, default: yes)
        max_recovery_attempts: Maximum recovery attempts per error type (default: 3)
    """
    config = config or {}

    # Check if intelligent recovery is enabled
    # Support both new and old config parameter names for backward compatibility
    recovery_enabled = (
        _parse_bool_config(config.get('enable_auto_recovery', 'no'))
        or _parse_bool_config(config.get('orca_retry_enabled', 'no'))  # Old parameter
    )

    manager = get_global_manager()

    def _shutdown_requested() -> bool:
        try:
            return bool(getattr(manager, "_shutdown_requested", None) and manager._shutdown_requested.is_set())
        except Exception:
            return False

    if not recovery_enabled:
        # Fall back to direct ORCA execution (no retry, no recovery)
        return run_orca(
            input_file_path,
            output_log,
            timeout,
            scratch_subdir=scratch_subdir,
            working_dir=working_dir,
            isolate=isolate,
            copy_files=copy_files,
        )

    # Intelligent recovery is enabled
    inp_path = Path(input_file_path)
    out_path = Path(output_log)
    work_dir = working_dir or inp_path.parent

    # Initialize recovery components
    detector = OrcaErrorDetector()
    state_file = work_dir / ".delfin_recovery_state.json"
    tracker = RetryStateTracker(state_file)

    # Support both new and old config parameter names
    max_recovery_attempts = int(
        config.get('max_recovery_attempts')
        or config.get('orca_retry_max_attempts', 3)  # Old parameter
    )

    job_name = inp_path.stem
    current_inp = inp_path

    logger.info(f"Starting ORCA with intelligent recovery enabled for {job_name}")

    # Track all attempted error types to prevent loops
    attempted_errors = set()
    # Environment a strategy asked for (MPI transport settings); kept for
    # every later attempt of this job.
    retry_env: Dict[str, str] = {}

    for overall_attempt in range(1, max_recovery_attempts + 2):  # +1 for initial attempt
        if _shutdown_requested():
            logger.warning("Shutdown requested; aborting recovery for %s", job_name)
            raise KeyboardInterrupt

        # Run ORCA
        before = _output_stamp(out_path)
        success = run_orca(
            str(current_inp),
            output_log,
            timeout,
            scratch_subdir=scratch_subdir,
            working_dir=working_dir,
            isolate=isolate,
            copy_files=copy_files,
            extra_env=retry_env or None,
        )

        unusable = None
        if success and _output_stamp(out_path) == before:
            # recalc kept a finished output: it is judged by the report, not
            # rerun here -- a kept ISC of a large emitter took days
            return True
        if success:
            # "ORCA TERMINATED NORMALLY" also ends an optimisation that ran out
            # of cycles, a collapsed TD-DFT root and a negative or cut-off ESD
            # rate; those are retried like a failure.
            unusable = detector.unusable_result(out_path, current_inp)
            if unusable is None:
                if overall_attempt > 1:
                    logger.info(
                        f"✓ ORCA succeeded after {overall_attempt - 1} recovery attempt(s) for {job_name}"
                    )
                return True
            error_type, problem_job, reason = unusable
            logger.warning("ORCA ended normally for %s, but %s", job_name, reason)
        else:
            # Job failed - analyze error
            if _shutdown_requested():
                logger.warning("Shutdown requested after failure; aborting recovery for %s", job_name)
                raise KeyboardInterrupt

            error_type = detector.analyze_output(out_path)
            problem_job = None

            if error_type == OrcaErrorType.INPUT_ERROR:
                logger.error("ORCA refused the input of %s, which no retry changes: %s",
                             job_name, _first_error_line(out_path))
                return False
            if not error_type or error_type == OrcaErrorType.UNKNOWN:
                logger.error(f"ORCA failed with unrecoverable error for {job_name}")
                return False

        # The same error type recurring is the normal case, not a reason to
        # give up: recovery strategies deliberately escalate across attempts
        # (e.g. TDA, then TDA + tighter SCF). The retry budget is enforced by
        # tracker.should_retry() below, which counts per (job, error_type)
        # and persists across runs. Bailing out here on the second occurrence
        # made max_recovery_attempts effectively 1 and turned every
        # `attempt >= 2` branch of every strategy into dead code.
        error_key = f"{job_name}_{error_type.value}"
        if error_key in attempted_errors:
            logger.info(
                f"Error type {error_type.value} recurred for {job_name}; "
                f"escalating recovery strategy"
            )

        # Check if we should attempt recovery
        if not tracker.should_retry(job_name, error_type, max_recovery_attempts):
            logger.error(
                f"Max recovery attempts ({max_recovery_attempts}) reached "
                f"for {error_type.value} in {job_name}"
            )
            # a run that ended normally keeps its result, as before; the
            # report says what is wrong with it
            return unusable is not None

        # Get recovery strategy
        attempt = tracker.get_attempt(job_name, error_type) + 1
        strategy = RecoveryStrategy(error_type, attempt, config)
        # Let the strategy read what ORCA actually reported. The memory fix
        # uses it to retry with the MaxCore ORCA named rather than a guess.
        strategy.output_file = Path(output_log)
        strategy.job_index = problem_job

        # Get modifications to check for backoff delay
        mods = strategy.get_modifications()

        logger.warning(
            f"⚠ ORCA failed with {error_type.value} for {job_name}. "
            f"Applying recovery strategy (attempt {attempt}/{max_recovery_attempts})..."
        )

        # Handle exponential backoff for transient errors
        if "backoff_delay" in mods:
            delay = mods["backoff_delay"]
            logger.warning(
                f"Transient system error detected. Waiting {delay}s before retry (exponential backoff)..."
            )
            time.sleep(delay)

        if mods.get("env_vars"):
            retry_env.update(mods["env_vars"])

        # Modify input file
        modifier = OrcaInputModifier(current_inp, config)
        new_inp = modifier.apply_recovery(strategy)

        if new_inp == current_inp:
            logger.error(f"Failed to create recovery input for {job_name}")
            return unusable is not None

        # Prepare the new input for continuation (update geometry from xyz, ensure GBW backup)
        # This is already done by OrcaInputModifier, but we ensure it's applied
        # Note: The modifier already calls _update_geometry_from_xyz and _add_moread internally

        # Update tracking
        tracker.increment_attempt(job_name, error_type)
        attempted_errors.add(error_key)

        # Backup the failed output file before retry (for debugging).  Numbered
        # by the run, not by the attempt at this error type: an optimisation
        # that ran out of cycles and then an SCF failure were both attempt 1,
        # and the second backup replaced the first.
        if out_path.exists():
            backup_num = overall_attempt
            backup_path = out_path.with_suffix(f'.old{backup_num}.out')
            try:
                shutil.copy2(out_path, backup_path)
                logger.info(f"Backed up failed output: {backup_path.name}")
            except Exception as e:
                logger.warning(f"Failed to backup output file: {e}")

        # Use modified input for next attempt
        current_inp = new_inp

        logger.info(f"Retrying with recovery input: {new_inp.name}")

    # All recovery attempts exhausted
    logger.error(
        f"ORCA failed after {max_recovery_attempts} recovery attempts for {job_name}"
    )
    return unusable is not None




def _first_error_line(path: Path) -> str:
    try:
        for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
            if re.search(r"error|impossible|unknown identifier|unrecognized", line, re.IGNORECASE) and "|" not in line[:6]:
                return line.strip()[:200]
    except OSError:
        pass
    return "(see the output)"


def _output_stamp(path: Path) -> Optional[Tuple[int, int]]:
    try:
        stat = Path(path).stat()
    except OSError:
        return None
    return stat.st_mtime_ns, stat.st_size


def _parse_bool_config(value) -> bool:
    """Parse boolean value from config."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.lower() in ('yes', 'true', '1', 'on')
    return bool(value)
