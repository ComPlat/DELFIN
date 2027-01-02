"""Smart recalculation: skip ORCA when inp+dependencies are unchanged and output is complete.

Uses a SHA-256 fingerprint of:
 - The ORCA input file content (after all overrides have been applied)
 - Referenced dependency files from the input (e.g. ``%moinp``, ``* xyzfile``,
   Hessian references in ESD blocks, and other quoted file references)
 - Optional extra dependencies passed by the caller (e.g. ``copy_files``)

The fingerprint is persisted as a ``.fprint`` sidecar file next to the input file.

The fingerprint also covers the program that will run the job -- ``program=<name>
version=<version>`` (e.g. ``orca``/``7.0.0``) -- and each dependency by the
SHA-256 of its content, not by path, size and mtime.  A program upgrade
therefore changes every fingerprint and every finished job runs again, while a
dependency file merely touched (new mtime, same content) does not.

Version rule for sidecars written before the version field existed (a bare
hex digest, no ``program=`` line): such a sidecar is stale ONLY when the
version recorded in that output's ``PROVENANCE.json`` differs from the
version of the program that would run now; when it matches, the sidecar is
upgraded in place once, on the first recalc that skips the job -- deploying
this change does not recompute every finished job.  A program whose version
cannot be read is stamped ``version=unknown``, and a job is then never skipped
against a fingerprint written with a known version.

Modes:
 - Smart recalc (default): ``DELFIN_SMART_RECALC=1`` (or unset)
 - Classic recalc: ``DELFIN_SMART_RECALC=0`` (skip by marker only)

On ``delfin --recalc`` (``DELFIN_RECALC=1``), ``should_skip()`` returns:
 - Smart mode: True only when fingerprint matches and output is complete.
 - Classic mode: True when output is complete.
"""

import hashlib
import logging
import os
import re
from pathlib import Path
from typing import Iterable, List, Optional

from delfin.common.staged_paths import unmap_staged, without_job_id

logger = logging.getLogger(__name__)

OK_MARKER = "ORCA TERMINATED NORMALLY"

# Explicit dependency patterns commonly used in ORCA/DELFIN inputs.
_MOINP_RE = re.compile(
    r'^\s*%?moinp\s+(?:"([^"]+)"|(\S+))',
    re.IGNORECASE | re.MULTILINE,
)
_XYZFILE_RE = re.compile(
    r'^\s*\*\s*xyzfile\s+\S+\s+\S+\s+(?:"([^"]+)"|(\S+))',
    re.IGNORECASE | re.MULTILINE,
)
_HESS_DIRECTIVE_RE = re.compile(
    r'^\s*(?:gshessian|eshessian|tshessian|iscishess|iscfshess|inhess(?:ian)?|inhessname)\s+'
    r'(?:"([^"]+)"|(\S+))',
    re.IGNORECASE | re.MULTILINE,
)

# Broad fallback: quoted tokens that look like file paths.
_QUOTED_TOKEN_RE = re.compile(r'"([^"\n]+)"')
_PATHLIKE_EXT_RE = re.compile(r'.+\.[A-Za-z0-9]{1,12}$')
_BASE_DIRECTIVE_RE = re.compile(
    r'^\s*%base\s+(?:"([^"]+)"|(\S+))',
    re.IGNORECASE | re.MULTILINE,
)
_ORCA_BANG_RE = re.compile(r'^\s*!', re.MULTILINE)
_ORCA_BLOCK_RE = re.compile(r'^\s*%(?:pal|scf|base|moinp)\b', re.IGNORECASE | re.MULTILINE)
_ORCA_XYZFILE_RE = re.compile(r'^\s*\*\s*xyzfile\b', re.IGNORECASE | re.MULTILINE)
_SPECIAL_REQUIRED_OUTPUTS = {
    "xtb.inp": ("XTB.xyz",),
    "xtb_goat.inp": ("XTB_GOAT.globalminimum.xyz",),
    "xtb_solvator.inp": ("XTB_SOLVATOR.solvator.xyz",),
}


# ---------------------------------------------------------------------------
# Public helpers
# ---------------------------------------------------------------------------

def recalc_enabled() -> bool:
    """Return True when the ``DELFIN_RECALC`` environment variable is set."""
    return str(os.environ.get("DELFIN_RECALC", "0")).lower() in (
        "1", "true", "yes", "on", "y"
    )


def smart_mode_enabled() -> bool:
    """Return True when smart dependency-aware recalc logic is enabled."""
    return str(os.environ.get("DELFIN_SMART_RECALC", "1")).lower() not in (
        "0", "false", "no", "off", "n"
    )


def has_ok_marker(out_path) -> bool:
    """Return True when *out_path* exists and contains ``ORCA TERMINATED NORMALLY``.

    Only reads the last 8 KB of the file since the marker always appears
    near the end, avoiding full reads of large (100–500 MB) output files.
    """
    try:
        p = Path(out_path)
        size = p.stat().st_size
        with p.open(encoding="utf-8", errors="replace") as f:
            if size > 8192:
                f.seek(size - 8192)
            return OK_MARKER in f.read()
    except Exception:
        return False


def _looks_like_orca_job(inp_path: Path) -> bool:
    """Heuristically detect ORCA inputs without affecting xTB marker files."""
    try:
        text = inp_path.read_text(encoding="utf-8", errors="replace")
    except Exception:
        return False
    return bool(
        _ORCA_BANG_RE.search(text)
        or _ORCA_BLOCK_RE.search(text)
        or _ORCA_XYZFILE_RE.search(text)
    )


def required_orca_outputs(inp_path=None, out_path=None) -> List[Path]:
    """Return generated artifacts required for a calculation to count as complete.

    Generic ORCA jobs only require a normal `.out` terminator marker. Extra
    side products like `.gbw` are workflow-specific and should be enforced by
    callers via `required_outputs` when a downstream step truly depends on
    them. This keeps legacy completed outputs recalc-skippable.
    """
    inp = Path(inp_path) if inp_path is not None else None
    out = Path(out_path) if out_path is not None else None

    if inp is None and out is None:
        return []

    if inp is not None:
        special_outputs = _SPECIAL_REQUIRED_OUTPUTS.get(inp.name.lower())
        if special_outputs is not None:
            return [inp.parent / name for name in special_outputs]

    if inp is not None and not _looks_like_orca_job(inp):
        return []
    return []


#: How far back from the end of an output the optimiser's verdict is looked
#: for. ORCA prints it before the final energy evaluation, the property
#: section and any frequency job that follows, so it can sit well before the
#: end — measured at 1 MB in a real ESD run. Bounded because these outputs
#: reach hundreds of MB and this is consulted for every job on every recalc.
_OPT_VERDICT_TAIL_BYTES = 8 * 1024 * 1024

#: ORCA's own words when an optimisation runs out of cycles. Testing for this
#: rather than for the absence of "THE OPTIMIZATION HAS CONVERGED" keeps job
#: types that never print a convergence banner — single points, frequency-only
#: runs, compound inputs — out of it entirely.
_OPT_GAVE_UP_MARKER = "The optimization did not converge"


def optimization_gave_up(out_path) -> bool:
    """True when ORCA reported an optimisation that ran out of cycles.

    Such a run still ends with ``ORCA TERMINATED NORMALLY``, so on the marker
    alone it is indistinguishable from a finished one. Left at that, recalc
    skips it on every resubmission — the job can never finish — and dependent
    jobs go on to use a geometry that is not a stationary point.
    """
    try:
        p = Path(out_path)
        size = p.stat().st_size
        with p.open(encoding="utf-8", errors="replace") as f:
            if size > _OPT_VERDICT_TAIL_BYTES:
                f.seek(size - _OPT_VERDICT_TAIL_BYTES)
            return _OPT_GAVE_UP_MARKER in f.read()
    except Exception:
        return False


#: ORCA copies the input it was given into the head of its output, one line at
#: a time behind a `|  12> ` marker. That echo is the only self-contained
#: record of which input produced a given output.
_ECHOED_INPUT_RE = re.compile(r"^\|\s*\d+>\s?(.*)$")

#: The echo sits just after the banner. Reading the first megabyte finds it in
#: any real output without pulling a hundreds-of-MB file into memory.
_ECHO_SCAN_HEAD_BYTES = 1024 * 1024


def _normalise_input_lines(lines: Iterable[str]) -> List[str]:
    """Reduce input lines to what has to match for an output to be reusable.

    Blank lines and comments go, whitespace collapses, and anything that looks
    like a path keeps only its final component. That last part matters: ORCA is
    run in an isolated directory, and the copy it actually sees has its
    %moinp/xyzfile/hess references rewritten to absolute paths. Comparing those
    verbatim would report a difference on every single job.
    """
    out: List[str] = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        line = " ".join(line.split())
        line = re.sub(r'(?<=[\s"])/\S+/([^/\s"]+)', r"\1", line)
        out.append(line)
    return out


def echoed_input(out_path) -> Optional[List[str]]:
    """The input ORCA recorded in *out_path*, or None when it recorded none."""
    echoed: List[str] = []
    try:
        with Path(out_path).open(encoding="utf-8", errors="replace") as f:
            # Line by line, and stopping at ORCA's own end marker: the echo is
            # in the first pages, and nothing here should scale with the size
            # of an output that can run to hundreds of megabytes.
            budget = _ECHO_SCAN_HEAD_BYTES
            for line in f:
                budget -= len(line)
                if budget <= 0:
                    break
                m = _ECHOED_INPUT_RE.match(line.rstrip("\n"))
                if m is None:
                    continue
                body = m.group(1)
                if "END OF INPUT" in body:
                    break
                echoed.append(body)
    except OSError:
        return None
    return echoed or None


def output_matches_input(inp_path, out_path) -> Optional[bool]:
    """Whether *out_path* was produced by the input currently in *inp_path*.

    Returns None when the output carries no echo — an xTB run driven through a
    wrapper, a truncated file — because then there is nothing to compare and
    the caller has to fall back on its own judgement.

    This exists because a complete output is not evidence that it belongs to
    the input sitting next to it. Recalc used to treat it as such whenever the
    fingerprint sidecar was missing, and would then stamp the current input as
    the one that produced it. Change a functional, resubmit after a walltime
    kill, and the finished jobs are skipped and reported under settings they
    were never computed with.
    """
    echoed = echoed_input(out_path)
    if echoed is None:
        return None
    try:
        current = Path(inp_path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    return _normalise_input_lines(echoed) == _normalise_input_lines(current)


_ORCA_GEOMETRY_COMMENT = re.compile(r"^\s*Coordinates from ORCA-job\s+(?:\S*/)?(\S+?)\s+E\b")


def geometry_written_by(xyz_path, job: str) -> bool:
    """True when ORCA wrote *xyz_path* for the job named *job* (its comment line says so).

    ORCA names the job on the second line, "Coordinates from ORCA-job input E
    -56.43", the directory included when it ran isolated.
    """
    try:
        with Path(xyz_path).open(encoding="utf-8", errors="replace") as fh:
            fh.readline()
            m = _ORCA_GEOMETRY_COMMENT.match(fh.readline())
    except OSError:
        return False
    return m is not None and m.group(1) == job


def first_configuration_finished(stage_dir) -> bool:
    """Whether an OCCUPIER stage's first configuration ran to its end and left its own geometry.

    Its products are ``input.xyz`` and ``input.gbw`` -- the names the stage's
    setup also uses to hand the stage its starting point.  A later run that
    sets the stage up again must not hand over on top of them.
    """
    stage = Path(stage_dir)
    return has_ok_marker(stage / "output.out") and geometry_written_by(stage / "input.xyz", "input")


_EDITED_ENV = "DELFIN_RECALC_CONTROL_EDITED"


def mark_control_edited(edited: bool) -> None:
    """Tell this run's recalc checks that CONTROL was edited since the last completed run."""
    if edited:
        os.environ[_EDITED_ENV] = "1"
    else:
        os.environ.pop(_EDITED_ENV, None)


def control_edited() -> bool:
    """Whether CONTROL was edited, in a way that reaches the calculations, since the last completed run."""
    return os.environ.get(_EDITED_ENV) == "1"


def output_belongs_to_job(inp_path, out_path) -> bool:
    """Whether *out_path* can have come from the job whose input is *inp_path*.

    Its echo matches the input, or one of the job's recovery retries (a
    retry writes to the job's own output), or there is no echo to go by
    (xTB driven through a wrapper).  A complete output alone is no evidence:
    stamped with the input beside it, a finished job computed with another
    functional is kept and reported under the new one.
    """
    inp = Path(inp_path)
    verdict = output_matches_input(inp, out_path)
    if verdict is not False:
        return True
    return any(output_matches_input(retry, out_path)
               for retry in inp.parent.glob(f"{inp.stem}.retry*.inp"))


def outputs_complete(inp_path, out_path, required_outputs: Optional[Iterable] = None) -> bool:
    """Return True when the main output and required generated files all exist."""
    if not has_ok_marker(out_path):
        return False

    if optimization_gave_up(out_path):
        return False

    if required_outputs is None:
        outputs = required_orca_outputs(inp_path=inp_path, out_path=out_path)
    else:
        outputs = [Path(path) for path in required_outputs]

    return all(path.exists() for path in outputs)


# ---------------------------------------------------------------------------
# Fingerprint logic
# ---------------------------------------------------------------------------

def _looks_like_file_reference(token: str) -> bool:
    """Heuristic filter for path-like tokens found in ORCA input text."""
    value = str(token or "").strip().strip('"').strip("'").rstrip(",;")
    if not value:
        return False
    low = value.lower()
    if low in {"true", "false", "none", "null", "auto"}:
        return False
    if "/" in value or "\\" in value:
        return True
    return bool(_PATHLIKE_EXT_RE.match(value))


def _resolve_dep_path(raw_dep: str, inp_path: Path) -> Path:
    dep = Path(str(raw_dep).strip().strip('"').strip("'").rstrip(",;"))
    if not dep.is_absolute():
        dep = inp_path.parent / dep
    try:
        return dep.resolve()
    except Exception:
        return dep


def _collect_input_dependencies(inp_path: Path) -> List[Path]:
    """Return resolved absolute dependency paths referenced by the ORCA input."""
    try:
        text = inp_path.read_text(encoding="utf-8", errors="replace")
    except Exception:
        return []

    raw_candidates: list[str] = []
    for match in _MOINP_RE.finditer(text):
        raw = match.group(1) or match.group(2)
        if raw:
            raw_candidates.append(raw)
    for match in _XYZFILE_RE.finditer(text):
        raw = match.group(1) or match.group(2)
        if raw:
            raw_candidates.append(raw)
    for match in _HESS_DIRECTIVE_RE.finditer(text):
        raw = match.group(1) or match.group(2)
        if raw:
            raw_candidates.append(raw)
    for match in _QUOTED_TOKEN_RE.finditer(text):
        raw = match.group(1)
        if raw:
            raw_candidates.append(raw)

    deps: list[Path] = []
    seen: set[str] = set()
    for raw in raw_candidates:
        if not _looks_like_file_reference(raw):
            continue
        dep = _resolve_dep_path(raw, inp_path)
        key = str(dep)
        if key in seen:
            continue
        seen.add(key)
        deps.append(dep)
    return deps


def _normalize_extra_dependencies(inp_path: Path, extra_deps: Optional[Iterable]) -> List[Path]:
    if not extra_deps:
        return []
    deps: list[Path] = []
    seen: set[str] = set()
    for raw in extra_deps:
        if raw is None:
            continue
        dep = Path(raw)
        if not dep.is_absolute():
            dep = inp_path.parent / dep
        try:
            dep = dep.resolve()
        except Exception:
            pass
        key = str(dep)
        if key in seen:
            continue
        seen.add(key)
        deps.append(dep)
    return deps


#: Lines a job's result does not depend on: the cores the scheduler gave it
#: and the memory per core.  A recalc gives a job whatever cores are free, and
#: with these in the fingerprint a finished job ran again for having got 6
#: cores instead of 4.
_RESOURCE_LINE = re.compile(r"(?im)^\s*%(?:pal\b[^\n]*\bend|maxcore\s+\S+)\s*$\n?")
_RESOURCE_BLOCK = re.compile(r"(?ims)^\s*%pal\s*$.*?^\s*end\s*$\n?")


def _fingerprint_text(inp: Path) -> Optional[bytes]:
    try:
        text = inp.read_text(encoding="utf-8", errors="surrogateescape")
    except Exception:
        return None
    text = _RESOURCE_BLOCK.sub("", _RESOURCE_LINE.sub("", text))
    # The staged tool paths normalise back to the trees they were staged from
    # (delfin/common/staged_paths.py).  A staged tree is named after the job
    # (delfin_xtb_env_9403825), so the raw text of an unchanged input differs
    # between two jobs and every finished MLIP job was rerun once -- the
    # fingerprint has to hold what the input asks for, not where this job's
    # copy of it happened to live.  Unset map (a local run, a job that staged
    # nothing): the text passes through unchanged.
    text = unmap_staged_text(text)
    return text.encode("utf-8", errors="surrogateescape")


def unmap_staged_text(text: str) -> str:
    """``text`` with every staged tool path named back to its source tree.

    Only the two path shapes the map is written for are touched -- the
    ``ProgExt "..."`` argument and the ``--xtb-cmd`` token -- through the same
    :func:`delfin.common.rewrite_inp_tool_paths.rewrite_line` the job script
    uses in the forward direction.  Everything else in the input passes
    through byte-identical, which matters because this text is hashed.
    """
    from delfin.common.rewrite_inp_tool_paths import unrewrite_text

    return unrewrite_text(text)


def _dependency_id(dep: Path, inp: Path) -> str:
    """A dependency named relative to the job's input, so a job folder that moved keeps its fingerprint.

    Three normalisations, all for one reason: what the fingerprint holds is
    what the input asks for, not where this job's copy of it lived.

    ``unmap_staged`` on the absolute path first -- a dependency that is a
    staged tool tree has to name its source tree, and the staged name carries
    this job's id.  Before ``relpath``, because that strips the absolute
    prefix the map matches on.  ``relpath`` next, so a moved job folder keeps
    its fingerprint.  ``without_job_id`` last, as a net for a dependency id
    that is not a path at all: the input scanner also yields the Ext_Params
    tail as a "file reference", and a staged path embedded in that string is
    not at its start, so the map cannot see it.
    """
    dep_id = str(dep)
    absolute = unmap_staged(dep_id)
    if absolute == dep_id and ("--xtb-cmd" in dep_id or "ProgExt" in dep_id):
        # Not a path at all: the input scanner also yields the Ext_Params tail
        # as a "file reference", joined onto the input's folder
        # ("<cwd>/--model x --xtb-cmd ... --solvent water").  The staged
        # --xtb-cmd path sits in the middle of it, where unmap_staged cannot
        # see it.  unrewrite_text knows the two argument positions the map is
        # written for, so the embedded path is mapped back without a regex
        # that would rewrite a path mentioned in an unrelated argument.
        return without_job_id(unmap_staged_text(dep_id))
    try:
        return without_job_id(os.path.relpath(absolute, str(inp.parent.resolve())))
    except ValueError:  # another drive
        return without_job_id(absolute)


def _dependencies(inp: Path, extra_deps: Optional[Iterable]) -> List[Path]:
    deps: list[Path] = []
    deps.extend(_collect_input_dependencies(inp))
    deps.extend(_normalize_extra_dependencies(inp, extra_deps))
    # Stable ordering independent of discovery order.
    return sorted({str(dep): dep for dep in deps}.values(), key=lambda p: str(p))


def _job_text(text: str) -> List[str]:
    """What an input says, without the cores and memory the scheduler gave it."""
    text = _RESOURCE_BLOCK.sub("", _RESOURCE_LINE.sub("", text))
    return _normalise_input_lines(text.splitlines())


def snapshot_input(inp_path) -> Optional[tuple]:
    """The bytes and times of an input about to be written anew (None when there is none)."""
    inp = Path(inp_path)
    try:
        st = inp.stat()
        return inp.read_bytes(), (st.st_atime_ns, st.st_mtime_ns)
    except OSError:
        return None


def settle_rewritten_input(inp_path, previous: Optional[tuple], working_dir=None) -> Optional[bool]:
    """After an input was written anew: True, with the old file put back, when it says the same.

    False when it says something else; None when there was no old input to
    compare with (some archived jobs kept only their outputs).

    The CONTROL overrides are merged first, as ORCA's run merges them into the
    input before it starts, so the comparison is between what the finished
    job ran and what would run now.  Cores and memory do not count.  Putting
    the old bytes back keeps every fingerprint written for them valid.
    """
    inp = Path(inp_path)
    if previous is None:
        return None
    if not inp.exists():
        return False
    try:
        from delfin.orca import _apply_control_overrides_to_input
        _apply_control_overrides_to_input(inp, Path(working_dir) if working_dir else inp.parent)
    except Exception as exc:  # noqa: BLE001 - the comparison then counts it as changed
        logger.debug("[smart_recalc] Could not merge overrides into %s: %s", inp, exc)
    old_bytes, times = previous
    try:
        new_text = inp.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    if _job_text(old_bytes.decode("utf-8", errors="replace")) != _job_text(new_text):
        return False
    try:
        inp.write_bytes(old_bytes)
        os.utime(inp, ns=times)
    except OSError as exc:
        logger.debug("[smart_recalc] Could not put %s back: %s", inp, exc)
    return True


def forget_earlier_attempts(inp_path) -> None:
    """An input that changed is a new calculation: its old retries and retry counts go."""
    inp = Path(inp_path)
    for old in list(inp.parent.glob(f"{inp.stem}.retry*.inp")):
        for path in (old, old.with_suffix(old.suffix + ".fprint")):
            try:
                path.unlink()
            except OSError:
                pass
    try:
        from delfin.orca_recovery import RetryStateTracker
        state = inp.parent / ".delfin_recovery_state.json"
        if state.exists():
            RetryStateTracker(state).reset_job(inp.stem)
    except Exception as exc:  # noqa: BLE001
        logger.debug("[smart_recalc] Could not reset retry counts of %s: %s", inp, exc)


def compute_fingerprint(inp_path, extra_deps: Optional[Iterable] = None) -> str:
    """Return a hex-digest fingerprint for *inp_path* and its dependencies.

    The fingerprint covers:
    - The program that will run the job: ``program=<name> version=<version>``
      (:func:`program_version_stamp`), resolved once per process and cached,
      so a program upgrade changes every fingerprint.
    - The input file, without its %pal and %maxcore lines (the cores and
      memory a job gets do not change its result).
    - For each dependency: ``<path relative to the input>`` and the SHA-256
      of its content (input-referenced dependencies + optional ``extra_deps``)
      -- a dependency touched with the same content keeps its fingerprint.

    Returns an empty string when the input file cannot be read.
    """
    inp = Path(inp_path)
    content = _fingerprint_text(inp)
    if content is None:
        return ""
    h = hashlib.sha256(b"delfin-fprint-3\n")
    h.update(program_version_stamp().encode("ascii"))
    h.update(b"\n")
    h.update(content)
    for dep in sorted(_dependencies(inp, extra_deps), key=lambda d: _dependency_id(d, inp)):
        dep_id = _dependency_id(dep, inp)
        try:
            # The bytes come from the file the input ASKS FOR, not from this
            # job's staged copy of it.  A dependency that is a staged tool tree
            # is unpacked anew for every job (Section 7b names the copy after
            # the job), so its bytes' hash is new each time: two jobs with
            # one unchanged input would hash differently and every finished
            # MLIP job would run again once.  ``unmap_staged`` names the source
            # tree -- the same normalisation ``_dependency_id`` already applies
            # to the id -- and is the identity when no map is set.  Content,
            # not size:mtime: a file merely touched (new mtime, same bytes)
            # keeps its fingerprint.  Chunked read, reusing the helper
            # PROVENANCE.json hashes its input files with (imported lazily:
            # this module sits on every recalc path).
            from delfin.cluster_bench.provenance import cbatch_sha256_file
            h.update(f"{dep_id}:{cbatch_sha256_file(unmap_staged(str(dep)))}".encode())
        except Exception:
            # Dependency missing — include a marker so the fingerprint differs
            # from a previous run where it existed.
            h.update(f"{dep_id}:missing".encode())
    return h.hexdigest()


#: The program + version stamp of this process, resolved once (None = not
#: asked yet).  ``orca -v`` costs ~0.1 s and answers the same all run, and a
#: recalc walks every finished job's fingerprint.
_PROGRAM_STAMP: Optional[str] = None

#: A program whose version cannot be read is stamped unknown, never guessed.
_VERSION_UNKNOWN = "unknown"


def _ask_version(name: str) -> str:
    """The version *name*'s program states about itself, or ``unknown``.

    ORCA through :func:`delfin.qm_runtime.orca_version` -- the one place that
    detects the ORCA version (branch feat/orca-version-one-place), never
    re-parsed here.  xtb and CREST print their version on ``--version``; the
    first non-blank line is the stamp, read by ``delfin.gxtb.binary_version``
    (the one ``--version`` read).  Anything unreadable is ``unknown``.
    """
    if name == "orca":
        from delfin.qm_runtime import orca_version
        try:
            version = orca_version()
        except Exception:
            # Any failure to read -- a probe that cannot start, a header that
            # does not parse -- is the "cannot be read" case this module
            # documents: version=unknown, never a guess, never a crash on the
            # recalc path (the fingerprint calls this on every recalc).
            version = None
        return ".".join(str(part) for part in version) if version else _VERSION_UNKNOWN
    from delfin.gxtb import binary_version
    from delfin.qm_runtime import find_tool_executable
    try:
        binary = find_tool_executable(name)
    except Exception:
        return _VERSION_UNKNOWN
    if not binary:
        return _VERSION_UNKNOWN
    try:
        line = binary_version(binary, timeout=20.0).strip()
    except Exception:
        return _VERSION_UNKNOWN
    return line or _VERSION_UNKNOWN


def program_version_stamp(program: Optional[str] = None) -> str:
    """``program=<name> version=<version>`` of the program that runs the jobs.

    Resolved once per process and cached (``_PROGRAM_STAMP``).  Without
    *program* the stamp names orca: every job the recalc path fingerprints is
    an ORCA job -- ``run_orca`` drives the ORCA inputs, and the xtb inputs are
    ORCA syntax too (``! GFN2 OPT`` / ``* xyz``), run through it -- so the
    program whose version reaches the fingerprint is the one DELFIN will
    actually run.  *program* names any other tool (xtb, crest): its version is
    read with ``--version``, the read ``delfin.gxtb.binary_version`` applies.
    A version that cannot be read is ``unknown``.  Only the orca stamp (the
    product path's) is cached; a named other program is asked each call, so
    it never answers with another program's stamp.
    """
    global _PROGRAM_STAMP
    name = program or "orca"
    if name != "orca":
        return f"program={name} version={_ask_version(name)}"
    if _PROGRAM_STAMP is None:
        _PROGRAM_STAMP = f"program=orca version={_ask_version('orca')}"
    return _PROGRAM_STAMP


def set_program_version_stamp(stamp: Optional[str]) -> None:
    """Set the process's program+version stamp (None resets it to "ask again").

    The product path leaves the stamp alone; tests and any caller that knows
    which program runs the jobs use this instead of parsing versions.
    """
    global _PROGRAM_STAMP
    _PROGRAM_STAMP = stamp


def _legacy_fingerprint(inp_path, extra_deps: Optional[Iterable] = None) -> str:
    """The fingerprint written before 2026-09-11: every input byte, absolute dependency paths."""
    inp = Path(inp_path)
    h = hashlib.sha256()
    try:
        h.update(inp.read_bytes())
    except Exception:
        return ""
    for dep in _dependencies(inp, extra_deps):
        dep_id = str(dep)
        try:
            st = dep.stat()
            h.update(f"{dep_id}:{st.st_size}:{st.st_mtime_ns}".encode())
        except Exception:
            h.update(f"{dep_id}:missing".encode())
    return h.hexdigest()


def _pre_version_fingerprint(inp_path, extra_deps: Optional[Iterable] = None) -> str:
    """The fingerprint an earlier DELFIN wrote: no program+version field, dependencies by size:mtime.

    The form before the program-version field existed (salt ``delfin-fprint-2``,
    ``<dep_id>:<size>:<mtime_ns>`` per dependency).  Reconstructable from the
    input and the current stat of the dependencies, which is what makes an old
    sidecar recognisable: a bare hex digest that matches THIS is one the
    previous DELFIN wrote, and the version rule below applies to it.
    """
    inp = Path(inp_path)
    content = _fingerprint_text(inp)
    if content is None:
        return ""
    h = hashlib.sha256(b"delfin-fprint-2\n")
    h.update(content)
    for dep in sorted(_dependencies(inp, extra_deps), key=lambda d: _dependency_id(d, inp)):
        dep_id = _dependency_id(dep, inp)
        try:
            st = Path(unmap_staged(str(dep))).stat()
            h.update(f"{dep_id}:{st.st_size}:{st.st_mtime_ns}".encode())
        except Exception:
            h.update(f"{dep_id}:missing".encode())
    return h.hexdigest()


def _fprint_path(inp_path: Path) -> Path:
    return inp_path.with_suffix(inp_path.suffix + ".fprint")


def _recorded_program_version(inp_path, out_path) -> str:
    """The program version the output's PROVENANCE.json records, or "".

    "" means no record was readable (no PROVENANCE.json, unexpected schema,
    no version field): then there is no recorded version to differ from, and
    the rule -- stale ONLY on a differing recorded version -- keeps the
    sidecar; nothing is guessed.
    """
    import json

    from delfin.provenance_record import PROVENANCE_FILE
    record_path = Path(out_path).resolve().parent / PROVENANCE_FILE if out_path else None
    if record_path is None or not record_path.is_file():
        return ""
    try:
        record = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, ValueError, UnicodeDecodeError):
        return ""
    if not isinstance(record, dict):
        return ""
    version = record.get("program_version")
    return str(version) if version else ""


def fingerprint_unchanged(inp_path, out_path=None, extra_deps: Optional[Iterable] = None) -> bool:
    """Return True when the stored ``.fprint`` sidecar matches the current fingerprint.

    *out_path*, when given, is the output beside the input: a sidecar written
    before the program-version field existed is stale ONLY when the version
    recorded in that output's PROVENANCE.json differs from the version that
    would run now (the rule in this module's docstring); without *out_path*
    there is no record to compare against and the sidecar keeps the legacy
    treatment: it counts, as it did before the version field existed (the
    read-only dashboard check passes the output when it has one).
    """
    inp = Path(inp_path)
    fp_file = _fprint_path(inp)
    if not fp_file.exists():
        return False
    try:
        stored = fp_file.read_text(encoding="utf-8").strip()
    except Exception:
        return False
    current = compute_fingerprint(inp, extra_deps=extra_deps)
    if current and stored == current:
        return True
    # A sidecar of the pre-version form: the program-version rule.  Stale ONLY
    # when the version recorded in the output's PROVENANCE.json differs from
    # the version that would run now; when it matches -- or no record says
    # otherwise -- the sidecar counts and the first recalc that skips upgrades
    # it in place (no mass recompute after deploying this change).
    if stored == _pre_version_fingerprint(inp, extra_deps=extra_deps):
        recorded = _recorded_program_version(inp, out_path)
        if recorded:
            known = program_version_stamp().rsplit("version=", 1)[-1]
            # An unreadable version on either side cannot show the two agree.
            return recorded == known and _VERSION_UNKNOWN not in (recorded, known)
        logger.info("[smart_recalc] %s: pre-version fingerprint kept; no "
                    "PROVENANCE record to check the program version against", inp)
        return True
    # a fingerprint an earlier DELFIN wrote still counts, or the first recalc
    # after an update would compute every finished job again
    legacy = _legacy_fingerprint(inp, extra_deps=extra_deps)
    return bool(legacy) and stored == legacy


def store_fingerprint(inp_path, extra_deps: Optional[Iterable] = None) -> None:
    """Persist the current fingerprint of *inp_path* as a ``.fprint`` sidecar file."""
    inp = Path(inp_path)
    fp = compute_fingerprint(inp, extra_deps=extra_deps)
    if not fp:
        return
    try:
        _fprint_path(inp).write_text(fp + "\n", encoding="utf-8")
    except Exception as exc:
        logger.debug("[smart_recalc] Could not store fingerprint for %s: %s", inp, exc)


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def should_skip(
    inp_path,
    out_path,
    extra_deps: Optional[Iterable] = None,
    required_outputs: Optional[Iterable] = None,
) -> bool:
    """Return True when ORCA execution can safely be skipped.

    All three conditions must hold:
    1. ``DELFIN_RECALC`` is enabled in the environment.
    2. *out_path* exists, contains ``ORCA TERMINATED NORMALLY``, and the
       required generated artifacts for dependent jobs are present.
    3. Smart mode only: the ``.fprint`` sidecar of *inp_path* matches the
       current fingerprint (i.e. neither inp content nor dependencies changed).
    """
    if not recalc_enabled():
        return False
    if not outputs_complete(inp_path, out_path, required_outputs=required_outputs):
        return False
    if not smart_mode_enabled():
        return True
    if not fingerprint_unchanged(inp_path, out_path, extra_deps=extra_deps):
        return False
    _upgrade_legacy_fingerprint(Path(inp_path), out_path, extra_deps)
    return True


def _upgrade_legacy_fingerprint(inp: Path, out_path, extra_deps: Optional[Iterable]) -> None:
    """Rewrite a matching fingerprint an earlier DELFIN wrote in the current form.

    A skipped job keeps its sidecar, and the old form holds absolute paths: a
    job folder that moved after its first recalc would have computed every
    job again.  A sidecar of the pre-version form is rewritten for the same
    reason once the version rule has let it count (the rule in this module's
    docstring): the upgrade happens once, on the first recalc that skips.
    Done here, in a running recalc, and not in fingerprint_unchanged(), which
    the dashboard calls on folders it only shows.
    """
    current = compute_fingerprint(inp, extra_deps=extra_deps)
    try:
        if current and _fprint_path(inp).read_text(encoding="utf-8").strip() != current:
            _fprint_path(inp).write_text(current + "\n", encoding="utf-8")
    except OSError as exc:
        logger.debug("[smart_recalc] Could not rewrite fingerprint for %s: %s", inp, exc)


def can_precomplete(
    inp_path,
    out_path,
    extra_deps: Optional[Iterable] = None,
    required_outputs: Optional[Iterable] = None,
) -> bool:
    """Return True when a recalc job can be marked complete before scheduling.

    In smart mode this mirrors ``should_skip()`` and also bootstraps a missing
    fingerprint once for legacy completed outputs.
    """
    if not recalc_enabled():
        return False

    inp = Path(inp_path) if inp_path is not None else None
    out = Path(out_path)

    if smart_mode_enabled():
        if inp is not None and should_skip(
            inp,
            out,
            extra_deps=extra_deps,
            required_outputs=required_outputs,
        ):
            return True

        if inp is None:
            return False

        if not outputs_complete(inp, out, required_outputs=required_outputs):
            return False

        fp_path = _fprint_path(inp)
        if not fp_path.exists():
            store_fingerprint(inp, extra_deps=extra_deps)
            return fp_path.exists()
        return fingerprint_unchanged(inp, out, extra_deps=extra_deps)

    return outputs_complete(inp, out, required_outputs=required_outputs)
