"""Whether a calculation may start without a dialog.

Input: a shell command (or the arguments of a submission tool) that starts
a quantum-chemistry program -- ``xtb``, ``crest``, ``orca`` -- or submits a
batch job with ``sbatch``, plus the host it would run on.

Output: a :class:`Verdict`. ``calculation`` says whether the command starts
a calculation at all; ``admit`` whether it may start without asking;
``summary`` what runs where (for the security-event panel), ``reason`` why
it was not admitted (for the dialog, or the refusal when nobody can be
asked).

The rule (user decision 2026-10-22): a calculation runs without a dialog
when its setup passes the check below and its resources are moderate and
compliant with the host. Everything else keeps the dialog.

Setup check
    The input file exists and is read. Charge and spin are taken from where
    the program takes them (xtb/CREST: ``--chrg``/``--uhf``, an xcontrol
    ``$chrg``/``$spin``, the ``.CHRG``/``.UHF`` files; ORCA: the ``* xyz``
    or ``* xyzfile`` line). The electron count of the geometry must allow
    that spin: ``(electrons - unpaired) % 2 == 0``. An element the table
    does not know, a geometry format this module does not read, or an input
    that names no charge/spin line is ``not checked``, which is not a pass.
    ORCA inputs also pass ``delfin.api.validate_orca_input`` without an
    error.

Resources
    ``login_node``: Slurm's client is installed and this process is not in
    a job. Locally at most :data:`LOGIN_LOCAL_CORES` cores and
    :data:`LOGIN_LOCAL_SECONDS` of wall time (a ``timeout`` wrapper, or the
    bash tool's own limit for a foreground run). Anything bigger goes
    through ``sbatch``.

    ``slurm_job``: inside an allocation, its cores
    (``SLURM_CPUS_PER_TASK``/``SLURM_CPUS_ON_NODE``).

    ``workstation``: at most half of the cores this process may use, and
    for ORCA at most half of the memory (``pal * maxcore``).

    ``sbatch``: the requested wall time and nodes within the partition's
    limits (``scontrol show partition``), the cores the job's ORCA input
    asks for within the cores it requests, and at most
    :data:`MAX_QUEUED_JOBS` of the user's jobs pending or running with the
    new one.

Information calls
    ``xtb --version``, ``crest --cite``, ``orca -v``, ``sbatch --usage``,
    ``command -v xtb`` (:func:`information_call`,
    :data:`INFORMATION_FLAGS`) start nothing and are not checked as a
    calculation: the verdict has ``information`` set and admits when the
    command's other segments are auto-allowed. Only a bare name that the
    session's PATH resolves outside its roots and temp dirs
    (:func:`trusted_program`), with no prefix but a numeric thread count
    and ``time``/``nice``/``timeout`` (:func:`_information_words`).

Rejected: a regular expression per program on the auto-allow list (what
``xtb <file>.xyz`` had). It admits ``-P 64`` on a login node and an odd
electron count as readily as a correct run.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

LOGIN_LOCAL_CORES = 2
LOGIN_LOCAL_SECONDS = 1800
MAX_QUEUED_JOBS = 4

LOCAL_PROGRAMS = ("xtb", "crest", "orca", "delfin")
# The forms of `delfin` that run the pipeline on the CONTROL.txt of the
# directory they start in. Every other form (--define, --purge, cleanup,
# a subcommand) is not a calculation here and keeps its own decision.
_DELFIN_RUN_FORMS = ((), ("--recalc",))
_WRAPPERS = ("time", "nice", "nohup", "setsid", "timeout")
_GEOMETRY_SUFFIXES = (".xyz", ".coord", ".sdf", ".mol", ".tmol")

# The flags with which each program prints information and exits without
# reading an input: its version, help, citation or licence. Spelled as the
# program spells them (measured: xtb 6.7/3.0 `--help`; CREST 3.0.2 `--help`;
# ORCA 6.1.1 prints its header and stops for each of the four; sbatch and
# delfin per their argparse/getopt tables). Not here: xtb `-v` and CREST
# `-v` (xtb's is --verbose and needs an input; CREST's aborts), and any
# flag a program would read as an input name. CREST without an input reads
# `coord` from the directory, so an unknown flag there is a run, which is
# why the sets are exact and every word must be in them.
INFORMATION_FLAGS = {
    "xtb": ("--version", "--help", "-h", "--citation", "--license"),
    "crest": ("--version", "--help", "-h", "--cite"),
    "orca": ("--version", "-v", "--help", "-h"),
    "delfin": ("--version", "-V", "--help", "-h"),
    "sbatch": ("--version", "-V", "--help", "-h", "--usage"),
}
# `crest --help <section>` prints that section of the help.
_CREST_HELP_SECTIONS = ("general", "compare", "conf", "thermo", "qcg",
                        "other")


@dataclass
class Verdict:
    """``information``: the command only asks the programs for their
    version, help or location (information_call) and starts nothing;
    ``calculation`` is then False."""
    calculation: bool = False
    admit: bool = False
    summary: str = ""
    reason: str = ""
    notes: list = field(default_factory=list)
    information: bool = False


@dataclass
class _Run:
    """One calculation command, taken apart."""
    program: str
    argv: list
    env: dict
    wall_s: Optional[float]
    detached: bool


# --------------------------------------------------------------------------
# Host
# --------------------------------------------------------------------------

#: The kinds a person may name for this host instead of the guess.
HOST_KINDS = ("login_node", "workstation", "slurm_job")


def _declared_host_kind(env: dict) -> str:
    """The kind the person named: ``DELFIN_HOST_KIND``, else the user
    setting ``hpc.host_kind``; "" for "guess" (``auto``, unset, unknown).

    The guess only sees that SLURM's client is installed. A group server
    or a workstation can have it too and is not a shared login node: there
    the login-node limits (one agent session, tests to SLURM, two cores)
    would take functionality for nothing. Naming the host fixes that.
    """
    named = str(env.get("DELFIN_HOST_KIND", "")).strip().lower()
    if not named:
        try:
            import json as _json
            from delfin.user_settings import get_settings_path
            data = _json.loads(Path(get_settings_path()).read_text(
                encoding="utf-8"))
            hpc = data.get("hpc") if isinstance(data, dict) else None
            named = str((hpc or {}).get("host_kind") or "").strip().lower()
        except Exception:
            named = ""
    return named if named in HOST_KINDS else ""


def host_kind(env: Optional[dict] = None) -> str:
    """``slurm_job``, ``login_node`` or ``workstation``.

    Inside a SLURM allocation always ``slurm_job``. Otherwise the kind the
    person named (``_declared_host_kind``), else the guess: SLURM's client
    on PATH means a cluster login node, anything else a workstation.
    """
    env = os.environ if env is None else env
    if str(env.get("SLURM_JOB_ID", "")).strip():
        return "slurm_job"
    named = _declared_host_kind(env)
    if named and named != "slurm_job":
        return named
    if shutil.which("sbatch") and shutil.which("squeue"):
        return "login_node"
    return "workstation"


def _available_cpus() -> int:
    from .bash_jobs import _available_cpus as _cpus
    return max(1, int(_cpus()))


def local_core_limit(kind: str) -> int:
    if kind == "login_node":
        return LOGIN_LOCAL_CORES
    if kind == "slurm_job":
        return _available_cpus()
    return max(1, _available_cpus() // 2)


#: The most threads a command that names none gets outside a Slurm job.
DEFAULT_THREADS_CAP = 4


def default_threads(kind: str, env: Optional[dict] = None) -> int:
    """The thread count a program gets when its command names none.

    Input: the host kind and the environment (default ``os.environ``).
    Output: the user's own ``OMP_NUM_THREADS`` when set (kept, and judged
    like an explicit count); else ``SLURM_CPUS_PER_TASK``; else the unasked
    local limit (``local_core_limit``), capped at
    :data:`DEFAULT_THREADS_CAP` outside a Slurm job.

    The one source of this number: the agent's shell environment sets it
    (``api_client._scrubbed_bash_env``) and the calculation check assumes
    it, so the two cannot disagree. It used to be ``min(4, os.cpu_count())``
    on a workstation, against a limit of half the available CPUs: on a
    4-core machine every command without ``-P`` asked for 4 cores where 2
    run unasked, and was refused. Rejected: raising the limit to the
    default -- the limit is the share of the user's own machine a command
    may take without asking, the default has to fit inside it.
    """
    env = os.environ if env is None else env
    own = str(env.get("OMP_NUM_THREADS", "")).strip()
    if own.isdigit() and int(own) > 0:
        return int(own)          # the user's own setting is kept
    cap = str(env.get("SLURM_CPUS_PER_TASK", "")).strip()
    if cap.isdigit() and int(cap) > 0:
        return int(cap)
    limit = local_core_limit(kind)
    if kind == "slurm_job":
        return max(1, limit)     # the allocation
    return max(1, min(DEFAULT_THREADS_CAP, limit))


def unasked_cpu_set(kind: Optional[str] = None) -> Optional[list]:
    """The CPUs a command run without a dialog is bound to, or None.

    On a login node: LOGIN_LOCAL_CORES CPUs drawn at random from this
    process's own set, so concurrent sessions spread over the node instead
    of all sharing the first two. Elsewhere None: a workstation is the
    user's own machine, and a Slurm allocation is bound by its cgroup.
    None also where the affinity call does not exist, or where the process
    already holds no more than that many CPUs.
    """
    kind = kind or host_kind()
    if kind != "login_node":
        return None
    getter = getattr(os, "sched_getaffinity", None)
    if getter is None:
        return None
    try:
        allowed = sorted(getter(0))
    except OSError:
        return None
    if len(allowed) <= LOGIN_LOCAL_CORES:
        return None
    import random
    return sorted(random.sample(allowed, LOGIN_LOCAL_CORES))


def bound_argv(argv: list, cpus: Optional[list]) -> list:
    """``argv`` started on ``cpus``: taskset where installed, else the
    cpu_share launcher. Unchanged when ``cpus`` is empty."""
    if not cpus:
        return list(argv)
    spec = ",".join(str(c) for c in cpus)
    taskset = shutil.which("taskset")
    if taskset:
        return [taskset, "-c", spec, *argv]
    import sys
    return [sys.executable, "-m", "delfin.agent.cpu_share", spec, *argv]


def _memory_mb() -> Optional[int]:
    try:
        with open("/proc/meminfo", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) // 1024
    except OSError:
        return None
    return None


# --------------------------------------------------------------------------
# Chemistry: electrons and spin
# --------------------------------------------------------------------------

def _atomic_number(symbol: str) -> Optional[int]:
    sym = re.sub(r"[^A-Za-z]", "", symbol or "")
    if not sym or len(sym) > 3:
        return None
    sym = sym[0].upper() + sym[1:].lower()
    try:
        from rdkit import Chem
        z = int(Chem.GetPeriodicTable().GetAtomicNumber(sym))
    except Exception:
        return None
    return z if z > 0 else None


def electrons_of(symbols) -> Optional[int]:
    """Sum of atomic numbers, or None when any symbol is unknown."""
    total = 0
    n = 0
    for s in symbols:
        z = _atomic_number(s)
        if z is None:
            return None
        total += z
        n += 1
    return total if n else None


def _xyz_symbols(text: str) -> Optional[list]:
    lines = [l for l in text.splitlines()]
    if not lines:
        return None
    try:
        count = int(lines[0].split()[0])
        body = lines[2:2 + count]
    except (ValueError, IndexError):
        body = [l for l in lines if l.strip()]
        count = len(body)
    symbols = []
    for line in body:
        parts = line.split()
        if len(parts) < 4:
            return None
        symbols.append(parts[0])
    return symbols if symbols and len(symbols) == count else None


def _coord_symbols(text: str) -> Optional[list]:
    out, inside = [], False
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("$coord"):
            inside = True
            continue
        if inside and s.startswith("$"):
            break
        if inside and s:
            parts = s.split()
            if len(parts) < 4:
                return None
            out.append(parts[3])
    return out or None


def _molfile_symbols(text: str) -> Optional[list]:
    lines = text.splitlines()
    if len(lines) < 4 or "V2000" not in lines[3]:
        return None
    try:
        n = int(lines[3][:3])
    except ValueError:
        return None
    out = []
    for line in lines[4:4 + n]:
        parts = line.split()
        if len(parts) < 4:
            return None
        out.append(parts[3])
    return out or None


def geometry_symbols(path: Path) -> Optional[list]:
    """Element symbols of a geometry file, or None when it cannot be read."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    name = path.name.lower()
    if name.endswith(".xyz"):
        return _xyz_symbols(text)
    if name.endswith((".sdf", ".mol")):
        return _molfile_symbols(text)
    if name.endswith((".coord", ".tmol")) or name == "coord" or "$coord" in text:
        return _coord_symbols(text)
    return None


def spin_allowed(electrons: int, unpaired: int) -> bool:
    return unpaired >= 0 and electrons >= unpaired and (
        electrons - unpaired) % 2 == 0


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------

def _duration_s(text: str) -> Optional[float]:
    m = re.fullmatch(r"(\d+(?:\.\d+)?)([smhd]?)", text.strip())
    if not m:
        return None
    return float(m.group(1)) * {"": 1, "s": 1, "m": 60, "h": 3600,
                                "d": 86400}[m.group(2)]


def _segment_words(segment: str) -> Optional[tuple]:
    """``(words, env, wall_s, detached)`` of one shell segment: the
    command's words after its leading assignments and launch wrappers
    (time, nice, nohup, setsid, timeout), or None when it names no
    command or does not tokenise."""
    text = segment.strip()
    detached = text.endswith("&") and not text.endswith("&&")
    if detached:
        text = text[:-1].strip()
    try:
        words = shlex.split(text)
    except ValueError:
        return None
    env, wall = {}, None
    while words and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*=.*", words[0]):
        k, v = words.pop(0).split("=", 1)
        env[k] = v
    while words and words[0] in _WRAPPERS:
        w = words.pop(0)
        if w in ("nohup", "setsid"):
            detached = True
        elif w == "time":
            if words and words[0] == "-p":
                words.pop(0)
        elif w == "nice":
            if words and words[0] == "-n" and len(words) > 1:
                del words[:2]
            elif words and re.fullmatch(r"-\d+", words[0]):
                words.pop(0)
        elif w == "timeout":
            while words and words[0].startswith("-"):
                opt = words.pop(0)
                if opt in ("-s", "-k", "--signal", "--kill-after") and words:
                    words.pop(0)
            if not words:
                return None
            wall = _duration_s(words.pop(0))
    if not words:
        return None
    return words, env, wall, detached


def _without_redirections(words: list) -> list:
    """``words`` without the shell's redirections and their targets."""
    argv = []
    skip = False
    for w in words:
        if skip:
            skip = False
            continue
        if re.fullmatch(r"\d*>>?|\d*<|&>>?|>&|<<<?", w):
            skip = True
            continue
        if re.match(r"^(\d*>>?|\d*<|&>>?)\S", w) or re.fullmatch(r"\d*>&\d+", w):
            continue
        argv.append(w)
    return argv


#: The only assignments an information call may carry: a thread count.
_INFORMATION_ENV = ("OMP_NUM_THREADS", "MKL_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS")


def _writable_temp_dirs() -> tuple:
    """The temp dirs any process of the account can write (system and
    session ``TMPDIR``): a program found there is not an installation."""
    import tempfile
    dirs = {tempfile.gettempdir(), "/tmp", "/var/tmp", "/dev/shm"}
    for name in ("TMPDIR", "TMP", "TEMP"):
        value = str(os.environ.get(name, "") or "").strip()
        if value:
            dirs.add(value)
    return tuple(dirs)


def trusted_program(name: str, *, path: Optional[str] = None,
                    untrusted=()) -> Optional[str]:
    """The installed file a bare program name runs, or None.

    Input: ``name`` (no slash), the ``PATH`` the command's shell gets
    (default ``os.environ``), and directories the agent can write
    (``untrusted``: the session's roots, its working and scratch dirs).
    Output: the resolved real path of the first match on ``PATH``, None
    when the name has a slash, the ``PATH`` has an empty or relative entry
    (the shell would search the working directory or one below it), no
    entry holds it, or it lies in ``untrusted`` or a temp dir
    (:func:`_writable_temp_dirs`): a script the agent wrote and named
    ``xtb`` is not the program.
    """
    if not name or "/" in name:
        return None
    path = os.environ.get("PATH", "") if path is None else path
    entries = path.split(os.pathsep)
    if not path or any(not e or not os.path.isabs(e) for e in entries):
        return None
    found = shutil.which(name, path=path)
    if not found:
        return None
    real = os.path.realpath(found)
    for d in tuple(untrusted) + _writable_temp_dirs():
        try:
            base = os.path.realpath(str(d))
        except (OSError, ValueError):
            continue
        if real == base or real.startswith(base.rstrip(os.sep) + os.sep):
            return None
    return real


def _information_words(segment: str) -> Optional[list]:
    """The words of a segment that may be an information call: what is
    left after the prefixes such a call may carry, or None.

    Allowed in front: assignments of :data:`_INFORMATION_ENV` to a number;
    ``time`` (``-p``), ``nice`` (``-n N`` / ``-N``) and ``timeout DURATION``
    with numeric arguments. Refused: any other assignment (``LD_PRELOAD``,
    ``PATH``, ``PYTHON*``, ``BASH_ENV``, ``ENV``, ``IFS``), any other
    wrapper (``nohup``, ``setsid``, ``env``, ``exec``), a trailing ``&``,
    and ``$``, a backtick or a process substitution anywhere, which run
    something of their own (a redirection target included).
    """
    text = segment.strip()
    if text.endswith("&") or any(c in text for c in ("$", "`", "<(", ">(")):
        return None
    try:
        words = shlex.split(text)
    except ValueError:
        return None
    while words and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*=.*", words[0]):
        name, value = words.pop(0).split("=", 1)
        if name not in _INFORMATION_ENV or not value.isdigit():
            return None
    while words and words[0] in ("time", "nice", "timeout"):
        wrapper = words.pop(0)
        if wrapper == "time":
            if words and words[0] == "-p":
                words.pop(0)
        elif wrapper == "nice":
            if words and words[0] == "-n":
                if len(words) < 2 or not re.fullmatch(r"-?\d+", words[1]):
                    return None
                del words[:2]
            elif words and re.fullmatch(r"-\d+", words[0]):
                words.pop(0)
        else:
            if not words or _duration_s(words[0]) is None:
                return None
            words.pop(0)
    return words or None


def information_call(segment: str,
                     trusted: Optional[Callable[[str], bool]] = None,
                     ) -> Optional[str]:
    """The program a segment only asks for information, else None.

    Input: one shell segment (no ``;``/``&&``/``|``) and ``trusted``, the
    test that a bare name runs the installed program (default:
    :func:`trusted_program` on this process's ``PATH``). Output: the
    program's name when the segment is ``<program> <information flags>``
    with every word in :data:`INFORMATION_FLAGS` for that program, the
    program a bare name that ``trusted`` accepts, and nothing in front but
    what :func:`_information_words` allows (redirections are left to the
    write path gate); or ``command -v``/``-V`` naming programs of that
    table; else None.

    Such a call reads no input and starts no calculation, so the setup
    check does not apply. It refused ``xtb --version 2>&1 | head -3`` with
    "no input file named on the command line" before. Anything else
    stays with the check: a path-qualified program (``./xtb``), one the
    PATH finds in a root of the session, an information flag next to an
    input name, a flag outside the set, the bare program.
    """
    words = _information_words(segment)
    if not words:
        return None
    program = words[0]
    if "/" in program:
        return None
    argv = _without_redirections(words[1:])
    if program == "command":
        # A lookup; the shell runs nothing.
        if len(argv) >= 2 and argv[0] in ("-v", "-V") and all(
                w in INFORMATION_FLAGS for w in argv[1:]):
            return argv[1]
        return None
    flags = INFORMATION_FLAGS.get(program)
    if not flags or not argv:
        return None
    if not (program == "crest" and len(argv) == 2 and argv[0] == "--help"
            and argv[1] in _CREST_HELP_SECTIONS) and not all(
                w in flags for w in argv):
        return None
    if trusted is None:
        def trusted(name: str) -> bool:
            return trusted_program(name) is not None
    return program if trusted(program) else None


def _parse_run(segment: str) -> Optional[_Run]:
    """The calculation in one shell segment, or None if it starts none."""
    parsed = _segment_words(segment)
    if parsed is None:
        return None
    words, env, wall, detached = parsed
    program = os.path.basename(words[0])
    if program not in LOCAL_PROGRAMS + ("sbatch",):
        return None
    if program == "delfin" and tuple(
            w for w in words[1:]
            if not re.fullmatch(r"\d*>>?|\d*>&\d+|&>>?|\S*>\S*", w)
    ) not in _DELFIN_RUN_FORMS:
        return None
    return _Run(program, _without_redirections(words[1:]), env, wall,
                detached)


def _flag_value(argv: list, *names: str) -> Optional[str]:
    for i, w in enumerate(argv):
        for n in names:
            if w == n and i + 1 < len(argv):
                return argv[i + 1]
            if n.startswith("--") and w.startswith(n + "="):
                return w.split("=", 1)[1]
    return None


def _int(value) -> Optional[int]:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


def _resolve(cwd: Path, name: str) -> Path:
    """Lexical: a directory a preceding `mkdir` makes does not exist yet."""
    p = Path(os.path.expanduser(name))
    return Path(os.path.normpath(p if p.is_absolute() else cwd / p))


# xtb and CREST options that take a value, so it is not read as the input.
_XTB_VALUED = (
    "-c", "--chrg", "-u", "--uhf", "-P", "--parallel", "-T", "--threads",
    "--gfn", "--alpb", "--gbsa", "--cosmo", "--cpcmx", "--input", "-I",
    "--namespace", "--cycles", "--acc", "--etemp", "--ewin", "--temp",
    "--len", "--mdlen", "--tstep", "--cinp", "--json", "--copy",
    "--iterations", "--vparam", "--xparam", "--rthr", "--ethr", "--bthr",
)
_XTB_LEVELS = {"crude", "sloppy", "loose", "lax", "normal", "tight",
               "vtight", "extreme"}


def _geometry_argument(argv: list, cwd: Path) -> Optional[Path]:
    """The first positional argument that is an existing geometry file."""
    i = 0
    while i < len(argv):
        w = argv[i]
        if w.startswith("-"):
            i += 2 if w in _XTB_VALUED else 1
            continue
        if w.lower() in _XTB_LEVELS:
            i += 1
            continue
        return _resolve(cwd, w)
    return None


def _first_int(path: Path) -> Optional[int]:
    try:
        words = path.read_text(encoding="utf-8", errors="replace").split()
    except OSError:
        return None
    return _int(words[0]) if words else None


def _xcontrol_charge_spin(path: Path) -> tuple:
    charge = unpaired = None
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None, None
    m = re.search(r"^\s*\$chrg\s+(-?\d+)", text, re.M)
    if m:
        charge = int(m.group(1))
    m = re.search(r"^\s*\$spin\s+(\d+)", text, re.M)
    if m:
        unpaired = int(m.group(1))
    return charge, unpaired


def _check_xtb_like(run: _Run, cwd: Path, kind: str) -> tuple:
    """(cores, problem) for an xtb or CREST command."""
    geom = _geometry_argument(run.argv, cwd)
    if geom is None:
        return 0, f"{run.program}: no input file named on the command line"
    if not geom.is_file():
        return 0, f"{run.program}: input {geom.name} does not exist"
    if geom.suffix.lower() in (".toml",):
        return 0, f"{run.program}: a TOML input is not checked here"
    symbols = geometry_symbols(geom)
    if symbols is None:
        return 0, (f"{run.program}: the geometry {geom.name} could not be "
                   "read (format not checked here)")
    electrons = electrons_of(symbols)
    if electrons is None:
        return 0, f"{run.program}: {geom.name} contains an unknown element"
    charge = _int(_flag_value(run.argv, "--chrg", "-c"))
    unpaired = _int(_flag_value(run.argv, "--uhf", "-u"))
    xc = _flag_value(run.argv, "--input", "-I")
    if xc:
        c2, u2 = _xcontrol_charge_spin(_resolve(cwd, xc))
        charge = c2 if charge is None else charge
        unpaired = u2 if unpaired is None else unpaired
    # xtb reads .CHRG and .UHF from the directory it runs in.
    if charge is None:
        charge = _first_int(cwd / ".CHRG")
    if unpaired is None:
        unpaired = _first_int(cwd / ".UHF")
    charge = 0 if charge is None else charge
    unpaired = 0 if unpaired is None else unpaired
    n = electrons - charge
    if not spin_allowed(n, unpaired):
        return 0, (f"{run.program}: {geom.name} has {n} electrons at charge "
                   f"{charge}, which cannot have {unpaired} unpaired "
                   "electron(s) (set --uhf or .UHF to match the parity)")
    cores = (_int(_flag_value(run.argv, "-P", "--parallel", "-T",
                              "--threads"))
             or _int(run.env.get("OMP_NUM_THREADS"))
             or default_threads(kind))
    return cores, ""


_ORCA_GEOM_RE = re.compile(
    r"^[ \t]*\*[ \t]*(xyz|xyzfile|int|gzmtfile|pdbfile)[ \t]+(-?\d+)[ \t]+"
    r"(\d+)[ \t]*(\S*)",
    re.I | re.M)


def orca_resources(text: str) -> tuple:
    """(cores, maxcore MB) an ORCA input asks for."""
    cores = 1
    m = re.search(r"%\s*pal\b.*?\bnprocs\s+(\d+)", text, re.I | re.S)
    if m:
        cores = int(m.group(1))
    for kw in re.findall(r"^\s*!.*$", text, re.M):
        for m2 in re.finditer(r"\bPAL(\d+)\b", kw, re.I):
            cores = max(cores, int(m2.group(1)))
    m = re.search(r"%\s*maxcore\s+(\d+)", text, re.I)
    maxcore = int(m.group(1)) if m else None
    return cores, maxcore


def stated_pal(text: str) -> Optional[int]:
    """The cores an ORCA input states (%pal nprocs or PALn), else None."""
    stated = re.search(r"%\s*pal\b.*?\bnprocs\s+\d+", text, re.I | re.S) or \
        any(re.search(r"\bPAL\d+\b", kw, re.I)
            for kw in re.findall(r"^\s*!.*$", text, re.M))
    return orca_resources(text)[0] if stated else None


def check_orca_input(path: Path) -> tuple:
    """(cores, maxcore, problem) for one ORCA input file."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return 0, None, f"orca: input {path.name} does not exist"
    return check_orca_text(text, path.parent, path.name)


def check_orca_text(text: str, base_dir: Path, name: str) -> tuple:
    """(cores, maxcore, problem) for an ORCA input given as text;
    ``base_dir`` resolves an ``* xyzfile`` reference."""
    path = Path(base_dir) / name
    try:
        from delfin.api import validate_orca_input
        errors = [i for i in validate_orca_input(text)
                  if getattr(i, "severity", "") == "error"]
    except Exception:
        errors = []
    if errors:
        return 0, None, ("orca: " + path.name + ": "
                         + "; ".join(str(getattr(e, "message", e))
                                     for e in errors[:3]))
    m = _ORCA_GEOM_RE.search(text)
    if not m:
        return 0, None, (f"orca: {path.name} names no '* xyz' or "
                         "'* xyzfile' line, so charge and spin are not "
                         "checked here")
    kind, charge, mult, ref = m.group(1).lower(), int(m.group(2)), \
        int(m.group(3)), m.group(4)
    if kind == "xyz":
        block = text[m.end():]
        end = re.search(r"^\s*\*\s*$", block, re.M)
        lines = (block[:end.start()] if end else "").splitlines()
        symbols = [l.split()[0] for l in lines if len(l.split()) >= 4]
    elif kind == "xyzfile":
        symbols = geometry_symbols(path.parent / ref) if ref else None
    else:
        symbols = None
    if not symbols:
        return 0, None, (f"orca: the geometry of {path.name} could not be "
                         "read (format not checked here)")
    electrons = electrons_of(symbols)
    if electrons is None:
        return 0, None, f"orca: {path.name} contains an unknown element"
    n = electrons - charge
    if mult < 1 or not spin_allowed(n, mult - 1):
        return 0, None, (f"orca: {path.name} has {n} electrons at charge "
                         f"{charge}, which cannot have multiplicity {mult}")
    cores, maxcore = orca_resources(text)
    return cores, maxcore, ""


# --------------------------------------------------------------------------
# Inputs that start programs of their own
# --------------------------------------------------------------------------
#
# The checks above judge what a calculation ASKS FOR (cores, memory, time,
# charge and spin). A command whose input came from somewhere untrusted (a
# received reproducibility bundle) also needs the other question: can the
# input make the program start a program of its own, or read a file outside
# the directory it runs in? ORCA can (``! ExtOpt`` with ``%method ProgExt``,
# a compound script's ``sys_cmd``, ``%include`` of another input); xtb can
# (``--orca``/``--tm``/``--driver`` drive an external program, a detailed
# input's ``$external`` names its binary). The answer is an allow-list for
# xtb's command line and a deny-list of the ORCA/xtb input constructs that
# reach outside, both judged on the files in ``cwd``.

#: xtb flags a self-contained calculation needs, and nothing else. Valued
#: flags take exactly one following word; the value is checked by kind.
_XTB_SAFE_FLAGS = {
    "--sp", "--grad", "--hess", "--scc", "--vip", "--vea", "--vipea",
    "--vfukui", "--vomega", "--gfnff", "--norestart", "--strict",
    "--verbose", "--silent", "--pop", "--molden", "--lmo",
}
_XTB_SAFE_OPTIONAL_LEVEL = {"--opt", "--ohess"}
_XTB_SAFE_VALUED = {
    "-c": "int", "--chrg": "int", "-u": "int", "--uhf": "int",
    "-P": "int", "--parallel": "int", "-T": "int", "--threads": "int",
    "--gfn": "int", "--alpb": "word", "--gbsa": "word", "--acc": "float",
    "--etemp": "float", "--iterations": "int", "--cycles": "int",
}
_SAFE_WORD = re.compile(r"[A-Za-z0-9_.+-]+")
_SAFE_FILE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*")

#: Detailed-input (xcontrol / Turbomole data group) blocks that name a
#: program or a command.
_XTB_PROGRAM_BLOCKS = re.compile(r"^\s*\$(external|cmd|exec)\b", re.I | re.M)

#: ORCA constructs that start a program, run a command or read another
#: input.
_ORCA_PROGRAM_WORDS = re.compile(
    r"\b(ExtOpt|ProgExt|Ext[_ ]?Params|sys_cmd)\b|%\s*(include|compound)\b",
    re.I)
_ORCA_QUOTED = re.compile(r'"([^"]*)"')
_ORCA_FILE_REFS = re.compile(
    r"^[ \t]*\*[ \t]*(?:xyzfile|gzmtfile|pdbfile)[ \t]+-?\d+[ \t]+\d+[ \t]+(\S+)"
    r"|%\s*moinp[ \t]+(\S+)",
    re.I | re.M)


def _value_ok(kind: str, value: str) -> bool:
    if kind == "int":
        return re.fullmatch(r"-?\d+", value) is not None
    if kind == "float":
        return re.fullmatch(r"-?\d+(\.\d*)?([eE]-?\d+)?", value) is not None
    return _SAFE_WORD.fullmatch(value) is not None


def _local_file_name(word: str) -> bool:
    """A plain file name in the run directory: no separator, no ``..``."""
    return bool(_SAFE_FILE.fullmatch(word)) and ".." not in word


def _xtb_input_reaches_out(argv: list, cwd: Path) -> str:
    geometry = None
    i = 0
    while i < len(argv):
        w = argv[i]
        if w in _XTB_SAFE_FLAGS:
            i += 1
            continue
        if w in _XTB_SAFE_OPTIONAL_LEVEL:
            i += 1
            if i < len(argv) and argv[i].lower() in _XTB_LEVELS:
                i += 1
            continue
        if w in _XTB_SAFE_VALUED:
            if i + 1 >= len(argv) or not _value_ok(_XTB_SAFE_VALUED[w],
                                                   argv[i + 1]):
                return f"xtb: {w} needs a plain {_XTB_SAFE_VALUED[w]} value"
            i += 2
            continue
        if w.startswith("-"):
            return (f"xtb: the flag {w} is not on the list of flags a "
                    "self-contained calculation uses")
        if geometry is not None:
            return f"xtb: a second positional argument {w!r}"
        if not _local_file_name(w):
            return f"xtb: {w!r} is not a file name in the run directory"
        geometry = w
        i += 1
    if geometry is None:
        return "xtb: no input file named on the command line"
    for f in sorted(Path(cwd).iterdir()):
        if not f.is_file():
            continue
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return f"xtb: {f.name} cannot be read"
        m = _XTB_PROGRAM_BLOCKS.search(text)
        if m:
            return (f"xtb: {f.name} holds a ${m.group(1)} block, which names "
                    "a program to run")
    return ""


def _orca_input_reaches_out(argv: list, cwd: Path) -> str:
    if len(argv) != 1 or not _local_file_name(argv[0]):
        return "orca: exactly one input file name in the run directory"
    try:
        text = (Path(cwd) / argv[0]).read_text(encoding="utf-8",
                                                errors="replace")
    except OSError:
        return f"orca: input {argv[0]} cannot be read"
    body = "\n".join(line.split("#", 1)[0] for line in text.splitlines())
    m = _ORCA_PROGRAM_WORDS.search(body)
    if m:
        return (f"orca: {argv[0]} uses {m.group(0).strip()}, which starts a "
                "program or reads another input")
    for q in _ORCA_QUOTED.findall(body):
        if "/" in q or ".." in q or q.startswith("~"):
            return f"orca: {argv[0]} names the path {q!r} outside its directory"
    for a, b in _ORCA_FILE_REFS.findall(body):
        ref = (a or b).strip('"')
        if not _local_file_name(ref):
            return f"orca: {argv[0]} reads {ref!r}, not a file in its directory"
    return ""


def input_reaches_out(program: str, argv: list, cwd: Path) -> str:
    """Why this calculation's input could run or read beyond ``cwd``, or "".

    For a command whose input files are untrusted. ``program`` is the bare
    name, ``argv`` its arguments without redirections, ``cwd`` the
    directory it runs in and holds its inputs. xtb gets a flag allow-list
    and its files a ``$external``/``$cmd`` deny; ORCA gets one input name
    and a deny of ExtOpt/ProgExt, compound ``sys_cmd``, ``%include`` and
    any quoted or referenced path leaving ``cwd``. Any other program is
    not judged here and is refused.
    """
    if program == "xtb":
        return _xtb_input_reaches_out(list(argv), Path(cwd))
    if program == "orca":
        return _orca_input_reaches_out(list(argv), Path(cwd))
    return f"{program}: its inputs are not judged here"


def _orca_input_argument(run: _Run, cwd: Path) -> Optional[Path]:
    for w in run.argv:
        if not w.startswith("-"):
            return _resolve(cwd, w)
    return None


def _check_local(run: _Run, cwd: Path, kind: str, tool_wall_s: float,
                 ) -> tuple:
    """(summary, problem) for a calculation run on this host."""
    maxcore = None
    if run.program == "orca":
        inp = _orca_input_argument(run, cwd)
        if inp is None:
            return "", "orca: no input file named"
        cores, maxcore, problem = check_orca_input(inp)
        name = inp.name
    elif run.program == "delfin":
        cores, maxcore, problem = check_delfin_folder(cwd)
        name = "(CONTROL.txt)"
    else:
        cores, problem = _check_xtb_like(run, cwd, kind)
        geom = _geometry_argument(run.argv, cwd)
        name = geom.name if geom else "?"
    if problem:
        return "", problem
    limit = local_core_limit(kind)
    where = {"login_node": "on this login node", "slurm_job":
             "in this Slurm allocation", "workstation": "on this machine"}[kind]
    if cores > limit:
        hint = (" Submit it with sbatch instead." if kind == "login_node"
                else "")
        return "", (f"{run.program} {name} asks for {cores} cores; at most "
                    f"{limit} run {where} without asking.{hint}")
    if run.program in ("orca", "delfin") and maxcore:
        total = _memory_mb()
        share = (total // 2) if total else None
        if kind == "login_node":
            share = min(share or 8000, LOGIN_LOCAL_CORES * 4000)
        if share and cores * maxcore > share:
            return "", (f"{run.program} {name} asks for {cores * maxcore} MB "
                        f"({cores} x %maxcore {maxcore}); at most {share} MB "
                        f"run {where} without asking.")
    if kind == "login_node":
        wall = run.wall_s
        if wall is None and not run.detached:
            wall = tool_wall_s
        if wall is None or wall > LOGIN_LOCAL_SECONDS:
            return "", (f"{run.program} {name} has no wall-time limit of "
                        f"{LOGIN_LOCAL_SECONDS // 60} min; on a login node "
                        f"a local run needs one (`timeout "
                        f"{LOGIN_LOCAL_SECONDS} {run.program} ...`) or goes "
                        "through sbatch.")
    return f"{run.program} {name}, {cores} core(s) {where}", ""


# --------------------------------------------------------------------------
# sbatch
# --------------------------------------------------------------------------

def slurm_seconds(text: str) -> Optional[int]:
    """Slurm's time formats: M, M:S, H:M:S, D-H, D-H:M, D-H:M:S."""
    try:
        return _slurm_seconds(text)
    except (TypeError, ValueError):
        return None


def _slurm_seconds(text: str) -> Optional[int]:
    t = (text or "").strip()
    if not t or t.upper() in ("UNLIMITED", "INFINITE"):
        return None
    days = 0
    if "-" in t:
        d, t = t.split("-", 1)
        days = int(d)
        parts = [int(p) for p in t.split(":")]
        while len(parts) < 3:
            parts.append(0)
        h, m, s = parts[:3]
    else:
        parts = [int(p) for p in t.split(":")]
        if len(parts) == 1:
            h, m, s = 0, parts[0], 0
        elif len(parts) == 2:
            h, m, s = 0, parts[0], parts[1]
        else:
            h, m, s = parts[:3]
    return ((days * 24 + h) * 60 + m) * 60 + s


_SBATCH_VALUED = {"-t", "--time", "-N", "--nodes", "-n", "--ntasks",
                  "-c", "--cpus-per-task", "-p", "--partition", "-D",
                  "--chdir", "-J", "--job-name", "-o", "--output", "-e",
                  "--error", "-A", "--account", "--mem", "--mem-per-cpu",
                  "-q", "--qos", "--gres", "-C", "--constraint"}

_SBATCH_SHORT = {"-t": "--time", "-N": "--nodes", "-n": "--ntasks",
                 "-c": "--cpus-per-task", "-p": "--partition",
                 "-D": "--chdir"}


def sbatch_options(script_text: str, argv: list) -> dict:
    """``#SBATCH`` directives, overridden by command-line options."""
    opts: dict = {}

    def take(words):
        i = 0
        while i < len(words):
            w = words[i]
            key, val = w, None
            if "=" in w and w.startswith("--"):
                key, val = w.split("=", 1)
            if val is None and key in _SBATCH_VALUED and i + 1 < len(words):
                val = words[i + 1]
                i += 1
            key = _SBATCH_SHORT.get(key, key)
            if key.startswith("--"):
                opts[key] = val
            i += 1

    for line in script_text.splitlines():
        s = line.strip()
        if s.startswith("#SBATCH"):
            try:
                take(shlex.split(s[len("#SBATCH"):], comments=True))
            except ValueError:
                pass
        elif s and not s.startswith("#"):
            break
    take(list(argv))
    return opts


def _ask_scheduler(argv: list) -> Optional[str]:
    """The scheduler's answer through delfin.scheduler_client.

    The client lets one query of a kind reach the scheduler per interval
    and shares its cache across the process. While the gate is closed
    the last cached answer to this same question is used (a queue count
    or a partition limit a few seconds old); without one, None, and the
    check reads as "could not be read", which keeps the dialog.
    """
    from delfin import scheduler_client as _sc
    kind = _sc.kind_of_argv(argv)
    out = _sc.query(kind, argv)
    if out is _sc.THROTTLED:
        out = _sc.default_client.last_result(kind, argv)
    if out is _sc.THROTTLED or out is None:
        return None
    return str(out)


def partition_limits(name: Optional[str]) -> Optional[dict]:
    """``scontrol show partition`` as key=value pairs, or None."""
    argv = ["scontrol", "show", "partition", "-o"] + ([name] if name else [])
    out = _ask_scheduler(argv)
    if not out:
        return None
    rows = []
    for line in out.splitlines():
        pairs = dict(p.split("=", 1) for p in line.split() if "=" in p)
        if pairs:
            rows.append(pairs)
    if name:
        return rows[0] if rows else None
    for r in rows:
        if r.get("Default", "").upper() == "YES":
            return r
    return None


def queued_jobs() -> Optional[int]:
    argv = ["squeue", "-h", "-u", os.environ.get("USER", ""),
            "-t", "PENDING,RUNNING", "-o", "%i"]
    out = _ask_scheduler(argv)
    if out is None:
        return None
    return len([l for l in out.splitlines() if l.strip()])


def _script_calculations(text: str, cwd: Path) -> list:
    """ORCA/xtb/CREST lines of a job script, with the directory they run in."""
    runs = []
    here = cwd
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        for seg in re.split(r"&&|;|\|\|", line):
            seg = seg.strip()
            m = re.fullmatch(r"cd\s+(\S+)", seg)
            if m:
                target = m.group(1).strip("\"'")
                if target in ("$SLURM_SUBMIT_DIR", "${SLURM_SUBMIT_DIR}"):
                    here = cwd
                elif "$" not in target:
                    here = _resolve(here, target)
                else:
                    here = None
                continue
            run = _parse_run(seg)
            if run is not None and run.program in LOCAL_PROGRAMS:
                runs.append((run, here))
    return runs


def check_sbatch(run: _Run, cwd: Path,
                 limits_of: Optional[Callable] = None,
                 jobs_now: Optional[Callable] = None) -> tuple:
    """(summary, problem) for an sbatch submission."""
    limits_of = limits_of or partition_limits
    jobs_now = jobs_now or queued_jobs
    # sbatch's own options come first; the first word that is no option and
    # no option's value is the script, and the words after it are its own.
    script, before, i = None, [], 0
    while i < len(run.argv):
        w = run.argv[i]
        if w.startswith("-"):
            before.append(w)
            if "=" not in w and w in _SBATCH_VALUED and i + 1 < len(run.argv):
                before.append(run.argv[i + 1])
                i += 1
            i += 1
            continue
        script = _resolve(cwd, w)
        break
    if any(w.startswith("--wrap") for w in before):
        return "", "sbatch: a --wrap command is not checked here"
    if script is None or not script.is_file():
        return "", "sbatch: no job script file named"
    text = script.read_text(encoding="utf-8", errors="replace")
    opts = sbatch_options(text, before)
    chdir = opts.get("--chdir")
    job_cwd = _resolve(cwd, chdir) if chdir and "$" not in chdir else cwd
    limits = limits_of(opts.get("--partition"))
    if limits is None:
        return "", ("sbatch: the partition's limits could not be read "
                    "(scontrol), so the request is not checked")
    want_s = slurm_seconds(opts.get("--time") or "") if opts.get(
        "--time") else None
    max_s = slurm_seconds(limits.get("MaxTime", ""))
    if want_s is not None and max_s is not None and want_s > max_s:
        return "", (f"sbatch: --time {opts['--time']} exceeds the partition "
                    f"limit {limits.get('MaxTime')}")
    nodes = _int((opts.get("--nodes") or "1").split("-")[0]) or 1
    max_nodes = _int(limits.get("MaxNodes", ""))
    if max_nodes and nodes > max_nodes:
        return "", (f"sbatch: {nodes} nodes exceed the partition limit "
                    f"{max_nodes}")
    tasks = _int(opts.get("--ntasks")) or 1
    per_task = _int(opts.get("--cpus-per-task")) or 1
    job_cores = tasks * per_task
    max_cpn = _int(limits.get("MaxCPUsPerNode", ""))
    if max_cpn and job_cores > max_cpn * nodes:
        return "", (f"sbatch: {job_cores} cores exceed the partition limit "
                    f"of {max_cpn} per node")
    calcs = _script_calculations(text, job_cwd)
    for crun, here in calcs:
        if here is None:
            return "", ("sbatch: the job script changes into a directory "
                        "named by a variable, so its inputs are not checked")
        if crun.program == "orca":
            inp = _orca_input_argument(crun, here)
            if inp is None:
                return "", "sbatch: the job's orca line names no input"
            cores, _mc, problem = check_orca_input(inp)
            if not problem and cores > job_cores:
                problem = (f"orca {inp.name} asks for {cores} cores and the "
                           f"job requests {job_cores}")
        elif crun.program == "delfin":
            cores, _mc, problem = check_delfin_folder(here)
            if not problem and cores > job_cores:
                problem = (f"CONTROL.txt asks for {cores} cores and the job "
                           f"requests {job_cores} (PAL in CONTROL.txt)")
        else:
            cores, problem = _check_xtb_like(crun, here, "slurm_job")
        if problem:
            return "", "sbatch: " + problem
    if not calcs:
        return "", ("sbatch: the job script runs no orca, xtb, crest or "
                    "delfin line this check can read")
    queued = jobs_now()
    if queued is None:
        return "", "sbatch: the queue could not be read (squeue)"
    if queued + 1 > MAX_QUEUED_JOBS:
        return "", (f"sbatch: {queued} of your jobs are pending or running; "
                    f"at most {MAX_QUEUED_JOBS} are submitted without asking")
    part = limits.get("PartitionName", opts.get("--partition") or "default")
    return (f"sbatch {script.name}: {job_cores} core(s), "
            f"{opts.get('--time') or 'default time'} on {part}"), ""


# --------------------------------------------------------------------------
# The verdict
# --------------------------------------------------------------------------

def login_node_heavy(command: str, kind: Optional[str] = None) -> str:
    """The refusal for what is too large for a cluster login node, or "".

    The rule (proportional since 16.12.) lives in
    :func:`delfin.hpc_guard.command_refusal`; the host is decided here.
    """
    from delfin.hpc_guard import command_refusal
    return command_refusal(command or "", kind or host_kind())


def judge_command(segments: list, cwd: Path,
                  segment_allowed: Callable[[str], bool],
                  *, tool_wall_s: Optional[float] = None,
                  kind: Optional[str] = None,
                  limits_of: Optional[Callable] = None,
                  jobs_now: Optional[Callable] = None,
                  program_trusted: Optional[Callable[[str], bool]] = None,
                  ) -> Verdict:
    """The verdict for a shell command given as its segments.

    ``segment_allowed`` is the gate's own auto-allow test for a segment
    that starts no calculation (``cd``, ``mkdir``...); a compound admits
    only when every other segment passes it. ``program_trusted`` decides
    whether a bare program name of an information call runs the installed
    program (the gate passes the session's PATH and roots); default
    :func:`trusted_program` on this process's PATH with ``cwd`` untrusted.
    """
    limits_of = limits_of or partition_limits
    jobs_now = jobs_now or queued_jobs
    kind = kind or host_kind()
    if program_trusted is None:
        def program_trusted(name: str) -> bool:
            return trusted_program(name, untrusted=(str(cwd),)) is not None
    here: Optional[Path] = Path(cwd)
    summaries, problems, found = [], [], False
    asked: list = []
    for seg in segments:
        program = information_call(seg, program_trusted)
        if program:
            asked.append(seg.strip()[:60])
            continue
        run = _parse_run(seg)
        if run is None:
            m = re.fullmatch(r"\s*cd\s+(\S+)\s*", seg)
            if m:
                target = m.group(1).strip("\"'")
                here = None if "$" in target or here is None else \
                    _resolve(here, target)
            elif not segment_allowed(seg):
                problems.append(f"'{seg.strip()[:60]}' is not a calculation "
                                "and is not auto-allowed")
            continue
        found = True
        if here is None:
            problems.append(f"{run.program}: runs in a directory named by a "
                            "variable, so its input is not checked")
            continue
        if run.program == "sbatch":
            summary, problem = check_sbatch(run, here, limits_of, jobs_now)
        else:
            summary, problem = _check_local(run, here, kind, tool_wall_s)
        if problem:
            problems.append(problem)
        else:
            summaries.append(summary)
    if not found:
        # Only information calls besides auto-allowed segments: admitted as
        # such, never named as a calculation that was started. A segment
        # off the list leaves it to the ordinary gate (Verdict()).
        if asked and not problems:
            return Verdict(admit=True, information=True,
                           summary="information only: " + "; ".join(asked))
        return Verdict()
    if problems:
        return Verdict(True, False, "", "; ".join(problems))
    return Verdict(True, True, "; ".join(summaries), "")


def judge_orca_job(text: str, pal: int, maxcore: int, time_limit: str, *,
                   base_dir: Path, name: str, kind: Optional[str] = None,
                   pal_is_the_request: bool = False,
                   limits_of: Optional[Callable] = None,
                   jobs_now: Optional[Callable] = None) -> Verdict:
    """The verdict for one ORCA input sent as a job.

    The cores are the input's own PAL where it states one, else ``pal``
    (the ORCA Builder submits that way). With ``pal_is_the_request`` the
    job requests ``pal`` cores whatever the input says (the ops
    submit_calculation), and an input asking for more is a setup error.
    On a workstation the job runs locally; elsewhere it goes to Slurm.
    """
    limits_of = limits_of or partition_limits
    jobs_now = jobs_now or queued_jobs
    kind = kind or host_kind()
    _cores, _mc, problem = check_orca_text(text, base_dir, name)
    if problem:
        return Verdict(True, False, "", problem)
    stated = stated_pal(text)
    if pal_is_the_request and stated and stated > int(pal):
        return Verdict(True, False, "", (
            f"{name} asks for {stated} cores and the job requests {pal}"))
    cores = int(pal) if pal_is_the_request else (stated or int(pal))
    return _judge_job_resources(name, cores, time_limit, kind,
                                limits_of, jobs_now)


def _judge_job_resources(name: str, cores: int, time_limit: str, kind: str,
                         limits_of: Callable, jobs_now: Callable) -> Verdict:
    """The resource half of a job verdict, its setup already checked.

    On a workstation the job runs locally (at most local_core_limit
    cores); elsewhere it goes to Slurm: the partition's time and per-node
    cores, and the queue cap.
    """
    if kind == "workstation":
        limit = local_core_limit(kind)
        if cores > limit:
            return Verdict(True, False, "", (
                f"{name}: {cores} cores exceed the {limit} that run on this "
                "machine without asking"))
        return Verdict(True, True, f"{name}: {cores} core(s) on this machine",
                       "")
    limits = limits_of(None)
    if limits is None:
        return Verdict(True, False, "", (
            f"{name}: the partition's limits could not be read (scontrol)"))
    want_s, max_s = slurm_seconds(time_limit), slurm_seconds(
        limits.get("MaxTime", ""))
    if want_s is not None and max_s is not None and want_s > max_s:
        return Verdict(True, False, "", (
            f"{name}: time {time_limit} exceeds the partition limit "
            f"{limits.get('MaxTime')}"))
    max_cpn = _int(limits.get("MaxCPUsPerNode", ""))
    if max_cpn and cores > max_cpn:
        return Verdict(True, False, "", (
            f"{name}: {cores} cores exceed the partition limit of {max_cpn} "
            "per node"))
    queued = jobs_now()
    if queued is None:
        return Verdict(True, False, "", f"{name}: the queue could not be read")
    if queued + 1 > MAX_QUEUED_JOBS:
        return Verdict(True, False, "", (
            f"{name}: {queued} of your jobs are pending or running; at most "
            f"{MAX_QUEUED_JOBS} are submitted without asking"))
    return Verdict(True, True, (f"{name}: {cores} core(s), {time_limit} via "
                                "Slurm"), "")


def judge_orca_submission(folder: Path, pal: int, maxcore: int,
                          time_limit: str, *, kind: Optional[str] = None,
                          limits_of: Optional[Callable] = None,
                          jobs_now: Optional[Callable] = None) -> Verdict:
    """The verdict for the ops ``submit_calculation`` in ORCA mode."""
    inputs = sorted(Path(folder).glob("*.inp"))
    if len(inputs) != 1:
        return Verdict(True, False, "", (
            f"submit_calculation: {len(inputs)} .inp files in the folder; "
            "exactly one is checked"))
    try:
        text = inputs[0].read_text(encoding="utf-8", errors="replace")
    except OSError:
        return Verdict(True, False, "", f"{inputs[0].name} cannot be read")
    return judge_orca_job(text, pal, maxcore, time_limit,
                          base_dir=Path(folder), name=inputs[0].name,
                          kind=kind, pal_is_the_request=True,
                          limits_of=limits_of, jobs_now=jobs_now)


# --------------------------------------------------------------------------
# The DELFIN pipeline (CONTROL.txt)
# --------------------------------------------------------------------------

def _smiles_symbols(smiles: str) -> Optional[list]:
    """Element symbols of a SMILES with its hydrogens, or None."""
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(smiles.strip())
        if mol is None:
            return None
        mol = Chem.AddHs(mol)
        return [a.GetSymbol() for a in mol.GetAtoms()]
    except Exception:
        return None


def geometry_text_symbols(text: str) -> Optional[list]:
    """Element symbols of DELFIN's geometry text: coordinate lines (with or
    without the xyz header), or a SMILES on its own."""
    lines = [l for l in (text or "").splitlines() if l.strip()]
    if not lines:
        return None
    if len(lines) == 1 and len(lines[0].split()) == 1:
        return _smiles_symbols(lines[0])
    return _xyz_symbols("\n".join(lines))


def check_delfin_control(text: str, base_dir: Path,
                         geometry_text: Optional[str] = None) -> tuple:
    """(cores, maxcore, problem) for a DELFIN job given by its CONTROL text.

    Read with DELFIN's own functions, as the pipeline reads it:
    validate_control_text and, for OCCUPIER, occupier_sequence_problems.
    The geometry is ``geometry_text`` (the Submit tab's input), else the
    CONTROL's SMILES, else its input_file under ``base_dir``. For classic
    and manually, a multiplicity_0 that is set must fit the electrons at
    `charge`; OCCUPIER takes its multiplicities from the sequence of the
    electron count's parity, which occupier_sequence_problems checks.
    """
    try:
        from delfin.config import (occupier_sequence_problems,
                                   parse_control_text, validate_control_text)
    except Exception:
        return 0, None, "CONTROL.txt: DELFIN's CONTROL reader is not available"
    if geometry_text is not None:
        converts = len([l for l in geometry_text.splitlines()
                        if l.strip()]) == 1 and len(
                            geometry_text.split()) == 1
        errors = validate_control_text(text, converts_smiles=converts)
    else:
        errors = validate_control_text(text)
    if errors:
        return 0, None, "CONTROL.txt: " + "; ".join(errors[:3])
    try:
        cfg = parse_control_text(text)
    except Exception as exc:
        return 0, None, f"CONTROL.txt cannot be read: {exc}"
    method = str(cfg.get("method") or "").strip().lower()
    if method == "occupier":
        problems = occupier_sequence_problems(cfg)
        if problems:
            return 0, None, "OCCUPIER: " + "; ".join(problems[:2])
    if geometry_text is None:
        smiles = str(cfg.get("SMILES") or "").strip()
        if smiles:
            geometry_text = smiles
        else:
            name = str(cfg.get("input_file") or "input.txt").strip()
            try:
                geometry_text = _resolve(Path(base_dir), name).read_text(
                    encoding="utf-8", errors="replace")
            except OSError:
                return 0, None, f"CONTROL.txt: input_file {name} does not exist"
    symbols = geometry_text_symbols(geometry_text)
    if not symbols:
        return 0, None, ("the DELFIN job's geometry could not be read "
                         "(format not checked here)")
    electrons = electrons_of(symbols)
    if electrons is None:
        return 0, None, "the DELFIN job's geometry contains an unknown element"
    charge = _int(cfg.get("charge"))
    if charge is None:
        return 0, None, "CONTROL.txt: charge is not a whole number"
    n = electrons - charge
    mult = _int(cfg.get("multiplicity_0"))
    if method in ("classic", "manually") and mult is not None and (
            mult < 1 or not spin_allowed(n, mult - 1)):
        return 0, None, (f"CONTROL.txt: {n} electrons at charge {charge} "
                         f"cannot have multiplicity {mult}")
    return (_int(cfg.get("PAL")) or 1), _int(cfg.get("maxcore")), ""


def check_delfin_folder(folder: Path) -> tuple:
    """(cores, maxcore, problem) for the CONTROL.txt in ``folder``."""
    control = Path(folder) / "CONTROL.txt"
    try:
        text = control.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return 0, None, f"no CONTROL.txt in {Path(folder).name or folder}"
    return check_delfin_control(text, Path(folder))


def judge_delfin_job(text: str, pal: int, maxcore: int, time_limit: str, *,
                     base_dir: Path, name: str,
                     geometry_text: Optional[str] = None,
                     pal_is_the_request: bool = False,
                     kind: Optional[str] = None,
                     limits_of: Optional[Callable] = None,
                     jobs_now: Optional[Callable] = None) -> Verdict:
    """The verdict for one DELFIN job sent to run (Submit tab, ops).

    The cores are the CONTROL's PAL. With ``pal_is_the_request`` the job
    requests ``pal`` cores, and a PAL above it is a setup error.
    """
    limits_of = limits_of or partition_limits
    jobs_now = jobs_now or queued_jobs
    kind = kind or host_kind()
    cores, _mc, problem = check_delfin_control(text, base_dir, geometry_text)
    if problem:
        return Verdict(True, False, "", problem)
    if pal_is_the_request and cores > int(pal):
        return Verdict(True, False, "", (
            f"{name} asks for {cores} cores and the job requests {pal} "
            "(PAL in CONTROL.txt)"))
    if pal_is_the_request:
        cores = int(pal)
    return _judge_job_resources(name, cores, time_limit, kind, limits_of,
                                jobs_now)


def judge_delfin_submission(folder: Path, pal: int, maxcore: int,
                            time_limit: str, *, kind: Optional[str] = None,
                            limits_of: Optional[Callable] = None,
                            jobs_now: Optional[Callable] = None,
                            budget=None, job: Optional[dict] = None,
                            client=None, run_fn=None) -> Verdict:
    """The verdict for the ops ``submit_calculation`` in DELFIN mode.

    When ``budget`` (a :class:`delfin.agent.calc_budget.Budget`) and ``job``
    (a dict carrying ``n_atoms``, ``basis_functions`` and ``method``) are
    given and the existing setup/resource checks would admit the job, the
    session budget rides on top: ``estimate(job)`` + ``budget.decision()``
    flips the verdict to "over budget -> ask the person".  The job is never
    silently re-sized (PAL/maxcore/wall time stay as requested); an over-
    budget submission keeps the dialog so a person decides.
    """
    control = Path(folder) / "CONTROL.txt"
    try:
        text = control.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return Verdict(True, False, "", f"no CONTROL.txt in {folder}")
    verdict = judge_delfin_job(text, pal, maxcore, time_limit,
                               base_dir=Path(folder), name="CONTROL.txt",
                               pal_is_the_request=True, kind=kind,
                               limits_of=limits_of, jobs_now=jobs_now)
    if budget is not None and job is not None and verdict.admit:
        from delfin.agent import calc_budget
        est = calc_budget.estimate(job, client=client, run_fn=run_fn)
        decide, reason = budget.decision(est)
        if decide == "ask":
            verdict = Verdict(
                True, False, verdict.summary,
                "over budget -> ask the person: " + reason)
    return verdict


def judge_delfin_run(folder: Path, *, kind: Optional[str] = None) -> Verdict:
    """The verdict for the ops ``pipeline_run`` (a local pipeline run)."""
    run = _Run("delfin", [], {}, None, False)
    kind = kind or host_kind()
    # The ops tool has no wall-time limit of its own.
    summary, problem = _check_local(run, Path(folder), kind, None)
    if problem:
        return Verdict(True, False, "", problem)
    return Verdict(True, True, summary, "")


def judge_orca_run(input_file: Path, *, kind: Optional[str] = None) -> Verdict:
    """The verdict for the ops ``run_orca_input`` (a local ORCA run)."""
    run = _Run("orca", [str(input_file)], {}, None, False)
    kind = kind or host_kind()
    # The ops tool has no wall-time limit of its own.
    summary, problem = _check_local(run, Path(input_file).parent, kind, None)
    if problem:
        return Verdict(True, False, "", problem)
    return Verdict(True, True, summary, "")

def _application_spec(name: str) -> "Optional[dict]":
    """The saved application's serialized pipeline, or None.

    Read from DISK -- the built-in catalogue and
    ``~/.delfin/applications/*.json`` -- never through the MCP server.
    A gate that had to spawn a subprocess to decide would be a gate that
    fails when the subprocess does, and this one is in front of every
    call.
    """
    try:
        from delfin.tools import applications as _apps
    except Exception:                                   # noqa: BLE001
        return None
    # KEEP LOOKING. Two module attributes carry the same ``name``: the
    # PipelineTemplate (`conformer_dG`) and the Application built from
    # it (`conformer_dG_app`), and only the second has a serialized
    # spec. dir() is alphabetical, so the template comes first --
    # returning on the first name match found the one without a spec and
    # read as "no such application", which silently kept every
    # application on the dialog path.
    for attr in dir(_apps):
        if attr.startswith("_"):
            continue
        obj = getattr(_apps, attr, None)
        if getattr(obj, "name", None) != name:
            continue
        spec = getattr(obj, "spec", None)
        if isinstance(spec, dict) and spec.get("steps"):
            return spec
    try:
        import json as _json
        from pathlib import Path as _P
        for f in sorted((_P.home() / ".delfin" / "applications").glob("*.json")):
            data = _json.loads(f.read_text(encoding="utf-8"))
            if str(data.get("name") or f.stem) == name:
                spec = data.get("spec") if isinstance(data.get("spec"), dict) \
                    else data
                return spec if isinstance(spec, dict) else None
    except Exception:                                   # noqa: BLE001
        return None
    return None


def judge_application_run(name: str, cores: int, *,
                          inputs: Optional[dict] = None,
                          kind: Optional[str] = None) -> Optional[Verdict]:
    """The verdict for delfin-tools ``run_application``/``submit_application``.

    Input: the application name, the cores the call asks for, and the
    call's own ``inputs``. Output: a Verdict, or None where the
    application cannot be read -- which keeps today's behaviour exactly
    (the dialog stays, and without a dialog the call is refused).

    WHY THIS EXISTS. The checked route was the expensive one. Measured
    in this gate: ``bash orca job.inp`` is admitted with no dialog once
    the setup and the resources pass, and ``run_application`` returned
    None here by design -- so in an unattended default-mode session the
    ADAPTER route was refused while the hand route ran free, and
    solo_agent.md told the model never to launch from bash. Three
    mechanisms, three answers, and the model took the one that worked.
    On a real 33-minute run that was 20 hand-written inputs, 46 bash
    calls and 12 of 14 calculations abandoned.

    WHAT IS CHECKED, and what is not:

    * the RESOURCE request, against the same unasked limit the bash
      path uses (``local_core_limit``). This is the dimension this
      module exists for and the one a call carries directly.
    * the STEPS, which must all name a capability the platform knows. A
      spec naming something else is not judged here.
    * the setup -- charge, spin, geometry -- only where the call's
      ``inputs`` fill the spec's placeholders with values this can read.
      Where they do not, the summary SAYS the setup was not read rather
      than implying it passed. An unread check is never a pass; that
      rule is the whole reason this module is trusted.
    """
    spec = _application_spec(str(name or ""))
    if not spec:
        return None
    steps = spec.get("steps") if isinstance(spec.get("steps"), list) else None
    if not steps:
        return None

    kind = kind or host_kind()
    limit = local_core_limit(kind)
    asked = max(1, int(cores or 1))
    if asked > limit:
        return Verdict(True, False, "", (
            f"{name}: {asked} cores asked and this host gives {limit} "
            f"without a dialog ({kind})"))

    labels = [str(s.get("step") or "") for s in steps
              if isinstance(s, dict)]
    if not all(labels):
        return None

    # The setup: the molecule, its charge and -- where the application
    # takes one -- its multiplicity, checked with the SAME functions the
    # CONTROL.txt route uses (electrons_of, spin_allowed). One policy for
    # every route; an unread check is not a pass, so whatever cannot be
    # read sends the call to the dialog with the reason, and without a
    # dialog it is refused -- exactly as an unreadable geometry is there.
    given = dict(inputs or {})
    smiles = str(given.get("smiles") or "").strip()
    if not smiles:
        return Verdict(True, False, "", (
            f"{name}: no molecule was given (inputs.smiles), so its "
            f"electrons -- and the spin parity the check requires -- "
            f"could not be counted"))
    symbols = _smiles_symbols(smiles)
    if symbols is None:
        return Verdict(True, False, "", (
            f"{name}: the molecule {smiles!r} could not be read, so its "
            f"electrons could not be counted"))
    nuclear = electrons_of(symbols)
    if nuclear is None:
        return Verdict(True, False, "", (
            f"{name}: the molecule {smiles!r} contains an element this "
            f"check does not know"))
    charge = _int(given.get("charge"))
    if charge is None:
        return Verdict(True, False, "", (
            f"{name}: no whole-number charge was given (inputs.charge), "
            f"so the electron count is not known"))
    # Electrons are the nuclear charge minus the DECLARED charge, as on
    # the bash route. The SMILES' own formal charge is deliberately not
    # compared: a redox workflow passes the neutral molecule's SMILES with
    # charge=+1, mult=2 for its radical cation, and that is correct.
    n = nuclear - charge
    if n < 0:
        return Verdict(True, False, "", (
            f"{name}: charge {charge} exceeds the molecule's nuclear "
            f"charge {nuclear}"))
    if "{mult}" in json.dumps(spec):
        mult = _int(given.get("mult"))
        if mult is None:
            return Verdict(True, False, "", (
                f"{name}: no whole-number multiplicity was given "
                f"(inputs.mult), so spin parity could not be checked"))
        if mult < 1 or not spin_allowed(n, mult - 1):
            return Verdict(True, False, "", (
                f"{name}: {n} electrons at charge {charge} cannot have "
                f"multiplicity {mult}"))
        spin = f"{n} electrons at charge {charge}, multiplicity {mult}"
    else:
        # The application takes no {mult}: the multiplicity is not an
        # input, so it is not an unread check either -- and the summary
        # does not claim a parity it did not test.
        spin = (f"{n} electrons at charge {charge}; multiplicity chosen "
                f"by the application")
    summary = (f"{name}: {len(labels)} step(s) "
               f"({', '.join(labels[:4])}{'...' if len(labels) > 4 else ''}), "
               f"{asked} core(s) of {limit} unasked on this {kind}; {spin}")
    return Verdict(True, True, summary, "")


def _smiles_symbols(smiles: str) -> Optional[list]:
    """Element symbols of a SMILES with its hydrogens made explicit.

    None when it cannot be parsed, or when RDKit is not installed -- in
    both cases the electrons are not known, and the caller treats that as
    an unread check rather than as a pass.
    """
    try:
        from rdkit import Chem, RDLogger
    except Exception:
        return None
    RDLogger.DisableLog("rdApp.*")
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        return [a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms()]
    except Exception:
        return None


#: What a hand-started engine run is told about the route it bypassed.
#:
#: NOT a refusal. A probe no adapter covers, a bisection to find the
#: keyword that broke a convergence and a one-off somebody asked for by
#: hand are all real work, and a gate that blocks them is a gate people
#: route around. What the run carries instead is the ONE fact the model
#: could not otherwise know: that a checked route exists and what it
#: would have added.
#:
#: Measured on a real 33-minute run (bench17 t13, 2026-11-23): the agent
#: called write_file 20 times and bash 46 times to assemble and start
#: ORCA by hand, 12 of its 14 calculations were abandoned, and the 26
#: tools of the delfin-tools server -- offered on that request -- were
#: called zero times. The tools were on the table and nothing said they
#: were the way.
_ADAPTER_ROUTE_NOTE = (
    "started by hand: delfin-tools would run this with checked "
    "parameters (resolve_spec fills the defaults and shows them, "
    "validate_spec and scientific_lint judge the spec, run_application "
    "runs it), and the workflow-operator sub-agent or `--mode workflow` "
    "is that route. A by-hand run carries no declared parameters and "
    "cannot be re-derived from a spec -- which is a cost, not a "
    "prohibition, and yours to weigh"
)


def adapter_route_note(verdict: "Verdict") -> str:
    """The note for *verdict*, or "" where it does not apply.

    ONE QUESTION: did this start a calculation. An information call
    (``orca --version`` asks a program what it is and starts nothing)
    carries ``calculation = False`` by construction -- the Verdict's own
    rule, "``information``: ... ``calculation`` is then False" -- so a
    second check for it would be a guard no test can reach. This
    function had one until a positive control showed that removing it
    changed nothing: the whole suite stayed green, which is what a dead
    guard looks like from the outside.
    """
    if verdict is None:
        return ""
    if not getattr(verdict, "calculation", False):
        return ""
    return _ADAPTER_ROUTE_NOTE
