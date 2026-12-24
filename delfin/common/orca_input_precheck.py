"""Read every ORCA input with DELFIN's own parser just before ORCA starts.

Warn, never block: what this module finds goes to the log as one warning and,
only when there is something, into ``<base>.input_check.txt`` next to the
input.  The input itself is never changed, and ORCA starts whatever happens
here -- a crash of the check, a timeout or an oversized input each cost one
log line and nothing else.

What is checked, per ``$new_job`` section:

* the job's structure, read by :func:`delfin.common.orca_input.parse_job`
  (a block without ``end``, coordinates without the closing ``*``);
* the coordinates: multiplicity >= 1, and the parity of the electron count
  against the multiplicity (sum of atomic numbers minus the charge; an ECP
  removes an even number of electrons, so it cannot change the parity).
  Inputs whose composition this cannot know for sure (QM/MM, ghost atoms,
  point charges, dummy atoms) are not judged, nor tight-binding jobs (xTB,
  GFN): ORCA runs those with fractional occupations at any multiplicity;
* ``* xyzfile`` and ``%moinp`` of the FIRST job name files that exist (a later
  job may read a file the earlier one writes, so it is not judged);

and once for the whole file, :func:`delfin.common.orca_input_checks.check_all`
(keywords against the ORCA knowledge catalog, block names and options, scan
blocks).  The ORCA parser probe is not used: it would start ORCA.

Switch: ``orca.input_check`` in ``~/.delfin_settings.json``, ``"warn"``
(default) or ``"off"`` -- next to ``orca.reader``.
"""
from __future__ import annotations

import re
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from delfin.common import orca_input
from delfin.common.logging import get_logger

logger = get_logger(__name__)

__all__ = [
    "Finding", "MODES", "check_mode", "check_text", "report_text",
    "sidecar_path", "check_before_start",
]

MODES = ("warn", "off")

#: Inputs larger than this are not read (point-charge files pasted inline,
#: huge QM/MM systems): the check would cost more than it can tell.
MAX_INPUT_BYTES = 2_000_000

#: Wall time the check may take before ORCA starts without its verdict.
TIME_LIMIT_SECONDS = 10.0

#: An xyz file read for the parity check is read only up to this size.
_MAX_XYZ_BYTES = 5_000_000

_SIDECAR_SUFFIX = ".input_check.txt"
_NEW_JOB_LINE = re.compile(r"^\s*\$new_job[^\n]*\n?", re.IGNORECASE)
_MOINP = re.compile(r'^\s*%moinp\s+"?([^"\s]+)"?', re.IGNORECASE | re.MULTILINE)
_LABEL = re.compile(r"^([A-Za-z]{1,2})(\(\d+\))?$")
_NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$")
#: Keywords that make the charge/multiplicity of the coordinate line refer to
#: a region rather than the whole system (QM/MM, ONIOM) -- not judged.
_REGION_KEYWORDS = re.compile(r"^(qm/|qmmm|oniom|mm$|l-opt$|l-md$|ioniccrystalqmmm)", re.IGNORECASE)
#: Tight-binding methods (XTB, XTB2, GFN2-xTB, native-GFN-xTB ...): ORCA runs
#: them with fractional occupations whatever the multiplicity -- measured on
#: archived XTB2 OPT runs with an odd electron count and multiplicity 1 that
#: ended normally -- so the parity says nothing ORCA would refuse.
_TIGHT_BINDING = re.compile(r"xtb|gfn", re.IGNORECASE)


@dataclass(frozen=True)
class Finding:
    severity: str          # "error" | "warning"
    code: str
    message: str
    job: int = 0           # 1-based $new_job section, 0 = the whole file
    suggestion: str = ""


# --------------------------------------------------------------------- switch

def check_mode() -> str:
    """``orca.input_check`` from the user settings: "warn" (default) or "off".

    Read with ``load_declared_settings``, which never writes: the check runs
    at every ORCA start and must leave nothing behind but its own report
    (``load_settings`` rewrites the settings file when it fills in defaults).
    """
    try:
        from delfin.user_settings import load_declared_settings

        settings = load_declared_settings()
        mode = str((settings.get("orca") or {}).get("input_check") or "warn").strip().lower()
    except Exception:  # noqa: BLE001 - settings unreadable: the default
        return "warn"
    return mode if mode in MODES else "warn"


# --------------------------------------------------------------------- checks

def _atomic_numbers() -> dict:
    from delfin.orca_read import _ATOMIC_NUMBERS

    return _ATOMIC_NUMBERS


def _composition(rows: List[str]) -> Optional[List[int]]:
    """Atomic numbers of coordinate rows, or None when any row is not a plain atom."""
    table = _atomic_numbers()
    numbers: List[int] = []
    for row in rows:
        parts = row.split("#", 1)[0].split()
        if not parts:
            continue
        match = _LABEL.match(parts[0])
        if match is None or len(parts) < 4 or not all(_NUMBER.match(p) for p in parts[1:4]):
            return None  # ghost atom ("H :"), point charge (Q), dummy (DA), embedding (">") ...
        z = table.get(match.group(1).upper())
        if z is None:
            return None
        numbers.append(z)
    return numbers or None


def _xyz_file_rows(path: Path) -> Optional[List[str]]:
    try:
        if path.stat().st_size > _MAX_XYZ_BYTES:
            return None
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    if not lines:
        return None
    try:
        count = int(lines[0].split()[0])
    except (ValueError, IndexError):
        return None
    rows = [line for line in lines[2:2 + count] if line.strip()]
    return rows if len(rows) == count else None


def _in_run_dir(name: str, base_dir: Optional[Path]) -> Optional[Path]:
    """The file ORCA opens for ``name`` when it runs in ``base_dir`` (None: unknown)."""
    path = Path(name).expanduser()
    if path.is_absolute():
        return path
    return (base_dir / path) if base_dir is not None else None


def _region_job(items) -> bool:
    if orca_input.has_block(items, "qmmm"):
        return True
    return any(_REGION_KEYWORDS.match(word) or _TIGHT_BINDING.search(word)
               for word in orca_input.job_keywords(items))


def _coordinate_findings(items, job: int, base_dir: Optional[Path]) -> List[Finding]:
    geom = next((it for it in items if it.kind == "geometry"), None)
    if geom is None:
        return []
    head = geom.lines[0].strip().lstrip("*").split()
    if not head:
        return []
    kind = head[0].lower()
    if kind not in ("xyz", "xyzfile"):
        return []  # internal coordinates, gzmt, pdbfile ...: not judged
    try:
        charge, mult = int(head[1]), int(head[2])
    except (ValueError, IndexError):
        return [Finding("error", "coordinates_header",
                        f"`{geom.lines[0].strip()}` does not give an integer charge and multiplicity.",
                        job, "Write `* xyz <charge> <multiplicity>`.")]
    found: List[Finding] = []
    if mult < 1:
        found.append(Finding("error", "bad_multiplicity",
                             f"Multiplicity {mult} is below 1.", job,
                             "Multiplicity = 2S+1: 1 singlet, 2 doublet, ..."))
        return found
    rows: Optional[List[str]] = None
    if kind == "xyz":
        rows = [line for line in geom.lines[1:] if line.strip() and line.strip() != "*"]
        if rows and rows[-1].rstrip().endswith("*"):
            rows[-1] = rows[-1].rstrip()[:-1]
    else:
        if len(head) < 4:
            found.append(Finding("error", "xyzfile_without_name",
                                 "`* xyzfile` names no file.", job,
                                 "Write `* xyzfile <charge> <multiplicity> <file.xyz>`."))
            return found
        path = _in_run_dir(head[3], base_dir)
        if path is not None and path.is_file():
            rows = _xyz_file_rows(path)
        elif job == 1 and path is not None:
            found.append(Finding("error", "xyzfile_missing",
                                 f"`* xyzfile` names `{head[3]}`, which does not exist.", job,
                                 "Put the xyz file next to the input or fix the name."))
    if rows and not _region_job(items):
        numbers = _composition(rows)
        if numbers is not None:
            electrons = sum(numbers) - charge
            if electrons < 0:
                found.append(Finding("error", "negative_electron_count",
                                     f"Charge {charge} leaves {electrons} electrons.", job))
            elif (electrons % 2 == 0) == (mult % 2 == 0):
                allowed = "1, 3, 5, ..." if electrons % 2 == 0 else "2, 4, 6, ..."
                found.append(Finding("error", "charge_multiplicity_parity",
                                     f"Charge {charge} gives {electrons} electrons, which cannot have "
                                     f"multiplicity {mult}.", job,
                                     f"With {electrons} electrons the multiplicity is one of {allowed}"))
    return found


def _moinp_findings(job_text: str, job: int, base_dir: Optional[Path]) -> List[Finding]:
    if job != 1 or base_dir is None:
        return []
    found: List[Finding] = []
    for match in _MOINP.finditer(job_text):
        path = _in_run_dir(match.group(1), base_dir)
        if path is not None and not path.exists():
            found.append(Finding("warning", "moinp_missing",
                                 f"`%moinp` names `{match.group(1)}`, which does not exist.", job,
                                 "ORCA needs this file for MORead."))
    return found


def check_text(text: str, *, base_dir: Optional[Path] = None) -> List[Finding]:
    """Everything this module finds in one input file's text.

    ``base_dir`` is the directory ORCA resolves relative file names against;
    without it no file is looked for.
    """
    from delfin.common.orca_input_checks import check_all

    findings: List[Finding] = []
    any_coordinates = False
    for number, job_text in enumerate(orca_input.split_jobs(text), start=1):
        body = _NEW_JOB_LINE.sub("", job_text, count=1) if number > 1 else job_text
        if not body.strip():
            continue
        try:
            items = orca_input.parse_job(body)
        except orca_input.OrcaInputError as exc:
            if "compound" in str(exc).lower():
                continue  # %compound scripts are their own language
            findings.append(Finding("error", "structure", str(exc), number,
                                    "Every %block ends with `end`, coordinates with `*`."))
            continue
        if any(it.kind == "geometry" for it in items) or orca_input.has_block(items, "coords"):
            any_coordinates = True
        findings += _coordinate_findings(items, number, base_dir)
        findings += _moinp_findings(body, number, base_dir)
    if not any_coordinates and not any(f.code == "structure" for f in findings) \
            and not re.search(r"^\s*%compound", text, re.IGNORECASE | re.MULTILINE):
        findings.append(Finding("error", "no_coordinates",
                                "No `* xyz` / `* xyzfile` coordinates in the input.", 0,
                                "Add `* xyz <charge> <multiplicity>` with the atoms and a closing `*`."))
    seen = set()
    for issue in check_all(text):
        key = (issue.severity, issue.code, issue.message)
        if key in seen:  # the same finding in every $new_job section: once
            continue
        seen.add(key)
        findings.append(Finding(issue.severity, issue.code, issue.message, 0, issue.suggestion))
    return findings


# ------------------------------------------------------------------- reporting

def sidecar_path(input_path: Path) -> Path:
    """``<base>.input_check.txt`` next to ``<base>.inp``."""
    return input_path.with_name(input_path.stem + _SIDECAR_SUFFIX)


def report_text(input_name: str, findings: List[Finding]) -> str:
    lines = [
        f"DELFIN read {input_name} before ORCA started and found the following.",
        "ORCA was started anyway; the input was not changed.",
        "Switch: orca.input_check in ~/.delfin_settings.json (warn | off).",
        "",
    ]
    for f in findings:
        where = f"job {f.job}: " if f.job else ""
        lines.append(f"{f.severity:<7} [{f.code}] {where}{f.message}")
        if f.suggestion:
            lines.append(f"        -> {f.suggestion}")
    return "\n".join(lines) + "\n"


def _limited_check(text: str, base_dir: Optional[Path], time_limit: float):
    """(findings, None) or (None, reason) -- the check in a thread with a wall-time limit."""
    box: dict = {}

    def work() -> None:
        try:
            box["findings"] = check_text(text, base_dir=base_dir)
        except Exception as exc:  # noqa: BLE001 - reported by the caller as one line
            box["error"] = f"{type(exc).__name__}: {exc}"

    worker = threading.Thread(target=work, name="orca-input-check", daemon=True)
    worker.start()
    worker.join(time_limit)
    if worker.is_alive():
        return None, f"not finished within {time_limit:g} s"
    if "error" in box:
        return None, box["error"]
    return box.get("findings", []), None


def check_before_start(
    input_path: Path,
    *,
    base_dir: Optional[Path] = None,
    time_limit: float = TIME_LIMIT_SECONDS,
    max_bytes: int = MAX_INPUT_BYTES,
) -> List[Finding]:
    """Check ``input_path`` before ORCA starts; log, write the sidecar, never raise.

    Returns the findings ([] when there are none, the check is off, or it
    could not run).  The input file is only read.
    """
    try:
        if check_mode() == "off":
            return []
        input_path = Path(input_path)
        size = input_path.stat().st_size
        if size > max_bytes:
            logger.info("[input_check] %s not checked: %d bytes (limit %d)", input_path.name, size, max_bytes)
            return []
        text = input_path.read_text(encoding="utf-8", errors="replace")
        findings, reason = _limited_check(text, base_dir, time_limit)
        if findings is None:
            logger.info("[input_check] %s not checked: %s", input_path.name, reason)
            return []
        sidecar = sidecar_path(input_path)
        if not findings:
            if sidecar.exists():  # from an earlier version of this input
                sidecar.unlink()
            return []
        errors = sum(1 for f in findings if f.severity == "error")
        first = findings[0]
        logger.warning(
            "[input_check] %s: %d error(s), %d other finding(s) -- ORCA starts anyway; "
            "details in %s. First: %s%s",
            input_path.name, errors, len(findings) - errors, sidecar.name,
            f"job {first.job}: " if first.job else "", first.message,
        )
        sidecar.write_text(report_text(input_path.name, findings), encoding="utf-8")
        return findings
    except Exception as exc:  # noqa: BLE001 - the check never stops a start
        logger.info("[input_check] %s not checked: %s: %s", getattr(input_path, "name", input_path),
                    type(exc).__name__, exc)
        return []
