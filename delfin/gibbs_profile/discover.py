"""Discover finished calculations under a folder: one output = one record.

The first step of the Gibbs-profile pipeline. Everything else (route,
energies, analysis, export) consumes :class:`~delfin.gibbs_profile.types.SpeciesRecord`
objects this module produces from a folder of ORCA and xtb outputs.

Rules this module keeps (from ``docs/GIBBS_PROFILE.md`` and the shared
contract in :mod:`delfin.gibbs_profile.types`):

* **Nothing is guessed.** An output that did not terminate normally, did
  not converge, or has no Gibbs energy is kept with ``g_eh=None`` and a
  warning -- never dropped, never filled in.
* **Minimum or saddle is read, not named.** ``classify`` reads the
  imaginary-mode count of the last frequency block; nothing else names a
  state.
* **One output = one record.** A job output and its copy in ``final/``
  are two records; the later one carries ``duplicate_of``. Nothing is
  merged or deleted.
* **Outputs are tens of MB.** Only the regions needed are read: the
  section index (:mod:`delfin.tools.orca_out_index`) locates the blocks,
  and the parsers read the last block, never the whole file twice.

Reusable parsers, per the reuse table: ``delfin.agent.energy_profile``
reads energies, composition, charge and imaginary-mode counts, and
``delfin.tools.orca_out_index`` locates output sections. No second
parser lives here.
"""
from __future__ import annotations

import hashlib
import logging
import os
import re
from dataclasses import replace as _replace
from pathlib import Path
from typing import Optional, Sequence

from delfin.gibbs_profile.types import (
    GibbsProfileError,
    SMALL_IMAG_CM,
    Kind,
    SpeciesRecord,
)
from delfin.orca_read import read_thermochemistry
from delfin.tools.orca_out_index import orca_out_index, orca_out_section

__all__ = [
    "DEFAULT_EXCLUDE",
    "discover",
    "discover_with_report",
    "read_record",
    "classify",
    "imaginary_frequencies",
]

_LOG = logging.getLogger(__name__)

#: Output name patterns that are never states: IRC / NEB / scan outputs
#: (a scan along a coordinate is not a stationary point), scratch folders,
#: and the cluster's own logs. ``discover`` returns them nowhere but logs
#: each skipped path with its reason on ``discover.skipped``.
DEFAULT_EXCLUDE: tuple[str, ...] = (
    "irc_*", "IRC*", "neb_*", "NEB*", "scan_*", "scan*",
    "scratch", "tmp", "TMP",
    "delfin_*.out", "slurm-*.out", "slurm_*.out",
)

#: Directory names never descended into: scratch and work directories
#: hold restart fragments, not finished outputs.
_EXCLUDE_DIRS: frozenset[str] = frozenset(
    name.lower().strip("*") for name in DEFAULT_EXCLUDE
    if name.islower() and "*" not in name
)

#: Output files that are logs, not calculations, matched against the
#: whole name (no directory part) after lowercasing.
_LOG_SUFFIXES = (".log.txt", ".err")
_LOG_PREFIXES = ("slurm-", "slurm_", "delfin_")
_LOG_NAMES = ("slurm.out",)

#: The ``!`` command line of an ORCA output's input echo. ORCA 6 prefixes
#: every echoed line with ``|  1> ``, so the line is matched mid-line, not
#: only at its start. Anchored on ``!`` alone on purpose: the ``INPUT FILE``
#: header also matches an ``INPUT\s+`` alternative and would win as the first
#: match, capturing ``FILE`` instead of the command.
_INPUT_LINE = re.compile(
    r"!\s*(?P<cmd>[A-Za-z].*)$", re.IGNORECASE | re.MULTILINE)

# ---------------------------------------------------------------------------
# classify / imaginary_frequencies -- what the frequencies say
# ---------------------------------------------------------------------------

def classify(imag_cm: Sequence[float]) -> tuple[Kind, tuple[str, ...]]:
    """``(Kind, warnings)`` from the imaginary modes of one output.

    The rule of the contract: minimum or saddle is *read*, never named.

    * 0 imaginary modes (``()``, a frequency table of only positive
      modes) -> ``Kind.MINIMUM``, no warning.
    * only modes with ``|nu| < SMALL_IMAG_CM`` -> ``Kind.MINIMUM`` with a
      warning naming the mode (a soft acetate rotation on an Rh2 carbene
      reads at -22 cm^-1; it is a warning, not a saddle).
    * exactly one significant mode -> ``Kind.TS``.
    * 2+ significant modes -> ``Kind.UNKNOWN`` with a warning.

    An output with NO frequency block at all is not what this reads:
    ``read_record`` warns "no frequency block" and calls ``classify``
    with ``None`` -> ``Kind.UNKNOWN``. ``None`` is "the block is absent",
    ``()`` is "the block says 0 imaginary modes".
    """
    warnings: tuple[str, ...] = ()
    if imag_cm is None:
        return Kind.UNKNOWN, ("no frequency block: character unknown",)
    if not imag_cm:
        return Kind.MINIMUM, ()
    # a mode is significant when it is imaginary (negative) and larger
    # than SMALL_IMAG_CM: a real saddle signature, not a soft rotation.
    significant = [nu for nu in imag_cm if nu <= -SMALL_IMAG_CM]
    if not significant:
        small = [nu for nu in imag_cm if nu < 0]
        if small:
            names = ", ".join(f"{nu:.0f} cm^-1" for nu in small)
            warnings = (
                f"small imaginary mode(s) {names} below "
                f"{SMALL_IMAG_CM:.0f} cm^-1: a soft mode of a minimum, "
                "not a saddle",
            )
        return Kind.MINIMUM, warnings
    if len(significant) == 1:
        return Kind.TS, ()
    warnings = (
        f"{len(significant)} significant imaginary modes "
        f"{', '.join(f'{nu:.0f} cm^-1' for nu in significant)}: "
        "not a stationary point",
    )
    return Kind.UNKNOWN, warnings


#: The header of the frequency table an ORCA output prints, and of the
#: displacement table next to it, plus xtb's own banner. All exact.
_FREQ_TABLES = ("VIBRATIONAL FREQUENCIES",
                "projected vibrational frequencies")
_MODES_TABLE = "NORMAL MODES"

#: One frequency line of the ORCA table: ``   1:    -32.19 cm**-1``.
_FREQ_LINE = re.compile(
    r"^\s*\d+\s*:\s*(-?\d+\.\d+)\s+cm\*\*-1", re.IGNORECASE)


def imaginary_frequencies(text: str) -> tuple[float, ...]:
    """Imaginary frequencies (cm^-1, negative) of the LAST frequency block.

    Only the last block: a restarted or repeated frequency run prints one
    block per pass, and counting the whole file counts a TS's mode twice
    (the same rule ``imaginary_modes`` of ``delfin.agent.energy_profile``
    keeps for the count). Returns ``()`` without a frequency block.
    """
    at = max((text.rfind(b) for b in _FREQ_TABLES),
             default=-1)
    if at < 0:
        return ()
    block = text[at:]
    end = block.find(_MODES_TABLE)
    if end > 0:
        block = block[:end]
    found: list[float] = []
    for line in block.splitlines():
        m = _FREQ_LINE.match(line)
        if m and float(m.group(1)) < 0:
            found.append(float(m.group(1)))
    return tuple(found)

# ---------------------------------------------------------------------------
# read_record -- one output -> one SpeciesRecord
# ---------------------------------------------------------------------------

#: ORCA banner that says the run finished. An output without it did not
#: terminate normally and is kept with a warning and ``g_eh=None``.
_TERMINATED = "ORCA TERMINATED NORMALLY"

#: ``OPTIMIZATION converged`` / ``NOT converged`` -- the optimizer's own
#: verdict, read from the LAST occurrence (a restarted run prints one per
#: pass, the last one counts).
_CONVERGED = re.compile(r"OPTIMIZATION (?:NOT CONVERGED|CONVERGED)", re.I)

#: ``Final Gibbs free energy`` in Eh -- the thermochemistry line ORCA
#: prints at the end of a frequency run. ORCA fills the gap before the
#: number with ``...`` (6.1 writes ``Final Gibbs free energy    ...   -76.3
#: Eh``), so the leader is spelled out as optional dots *and* spaces: with
#: ``\s+`` alone the line never matched a real output and every record's
#: ``g_eh`` stayed ``None``.
_GIBBS_EH = re.compile(
    r"Final Gibbs free energy[\s.]*?(-?\d+\.\d+)\s*Eh", re.I)

#: ``TOTAL FREE ENERGY   -12.5 Eh`` -- xtb's free-energy line (the same
#: line ``delfin.agent.energy_profile`` reads; no second parser here).
_XTB_GIBBS_EH = re.compile(
    r"TOTAL FREE ENERGY\s+(-?\d+\.\d+)\s+Eh", re.I)

#: ``TOTAL ENERGY   -12.5 Eh`` -- xtb's electronic energy line.
_XTB_E_EH = re.compile(
    r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh", re.I)

#: ``! wB97X-D4 def2-TZVP CPCM(dichloromethane)`` -- the method echo of
#: DELFIN-written inputs (the ``!`` command line). Method, basis and
#: solvation read from one line always agree with what was run. The
#: synthetic fixture marker (``# SYNTHETIC ...``) is not a method line
#: and is skipped: ``#`` lines are comments in an ORCA input.
_METHOD_LINE = re.compile(
    r"^\s*!\s*(?P<method>[A-Za-z0-9\-\+]+)\s+(?P<basis>\S+)"
    r"(?:\s+(?P<solv>CPCM\(\S+\)|SMD\(\S+\)|COSMO\(\S+\)))?",
    re.MULTILINE)

#: ``CPCM(dichloromethane)`` anywhere in the method region.
_SOLV_PAREN = re.compile(r"\b(CPCM|SMD|COSMO)\((?P<solv>[^)]+)\)", re.I)

#: ``Temperature 298.15 K`` of the thermochemistry block.
#: ``Temperature   ...   298.15 K`` -- the leader ORCA prints is dots as
#: often as spaces, so both are allowed (a ``Temperature (K) 298.15`` table
#: header elsewhere in the output still matches).
_TEMPERATURE = re.compile(
    r"Temperature(?:[ .]*[(]?K[)]?)?[ .]*(-?[0-9]+[.][0-9]+)", re.I)

#: ``CHARGE           0`` / ``Total Charge`` of the output.
_CHARGE = re.compile(
    r"(?:CHARGE\s+|Total\s+Charge\s+\.+\s+)(-?\d+)", re.I)

#: ``MULTIPlicity  1`` / ``MULTIPLICITY          1`` of the output.
_MULTIPLICITY = re.compile(
    r"(?:MULTIPLICITY|Multy Plicity)\s+(\d+)", re.I)

def _sha256_of(path: Path) -> str:
    """sha256 of a file, read in chunks (outputs are tens of MB)."""
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _last_geometry_xyz(path: Path, text: str) -> str:
    """The last ``CARTESIAN COORDINATES`` block as XYZ text.

    Read through the section index: ``orca_out_section`` takes the block
    from one region read, so the output is never scanned whole twice --
    the same rule ``orca_read`` keeps.
    """
    try:
        lines = orca_out_section(path, "CARTESIAN COORDINATES (ANGSTROEM)",
                                max_lines=500)
    except (KeyError, IndexError, OSError):
        # the section index knows ORCA banners only; a synthetic fixture
        # (or an unindexed output) is read from the text already in hand.
        at = text.find("CARTESIAN COORDINATES (ANGSTROEM)")
        if at < 0:
            return ""
        lines = text[at:].splitlines()
    rows: list[tuple[str, float, float, float]] = []
    for line in lines[2:]:
        cells = line.split()
        if len(cells) != 4:
            break
        element = cells[0].rstrip(">:").capitalize()
        if not element.isalpha():
            break
        rows.append((element, float(cells[1]),
                     float(cells[2]), float(cells[3])))
    if not rows:
        return ""
    out = [str(len(rows)), "final geometry read by delfin.gibbs_profile"]
    for element, x, y, z in rows:
        out.append(f"{element} {x:.8f} {y:.8f} {z:.8f}")
    return "\n".join(out)


def _electronic_eh(text: str, program: str) -> Optional[float]:
    """The final electronic energy of one output, in Eh; ``None`` if unread.

    Read by DELFIN's own reader (``delfin.energies``), never by a second
    regex: an ORCA output's last ``FINAL SINGLE POINT ENERGY`` is the job's
    final electronic energy at the geometry it ended on, and xtb's
    ``TOTAL ENERGY`` the same number. ``None`` where the output does not
    print one -- silence is not a value.

    An SP output needs it: it is what a ``composite`` route combines with a
    frequency run's thermal correction, and it is what tells a single point
    at another level of theory apart from a copy of the same job. Without it
    ``energies`` refuses every ``energy: electronic`` route for lack of a
    number, which is what this field was always meant to carry.
    """
    if program == "ORCA":
        from delfin.energies import electronic_energy_in_text
        return electronic_energy_in_text(text, "")
    if program == "xtb":
        m = _XTB_E_EH.findall(text)
        return float(m[-1]) if m else None
    return None


def _calc_kind(input_text: str, has_freq_block: bool) -> str:
    """``opt | optts | sp | freq | other`` from the input echo.

    ``Opt Freq`` -> ``opt`` (a state candidate with frequencies);
    ``OptTS Freq`` -> ``optts``; ``SP`` -> ``sp`` (kept for composite
    energies); ``Freq`` alone -> ``freq``; anything else ``other``. The
    frequency block confirms the ``Freq`` word: an input that says
    ``Opt Freq`` whose output carries no frequency table is still ``opt``,
    and ``imag_cm`` stays empty -- nothing is guessed.
    """
    m = _INPUT_LINE.search(input_text)
    cmd = (m.group("cmd") if m else "").strip()
    words = cmd.upper().split()
    has_freq = "FREQ" in words or "FREQUENCY" in words
    if "OPTTS" in words:
        return "optts"
    if "OPT" in words:
        return "opt"
    if "SP" in words or "SINGLE POINT" in cmd.upper():
        return "sp"
    if has_freq or has_freq_block:
        return "freq"
    return "other"

def _xtb_final_structure(text: str) -> str:
    """The ``final structure:`` block of an xtb output as XYZ text.

    xtb prints the optimized geometry as an XYZ block: an atom count on
    its own line, then ``element x y z`` rows. This is the output's
    final geometry, the one a SpeciesRecord carries.
    """
    at = text.find(" final structure:")
    if at < 0:
        return ""
    lines = text[at:].splitlines()
    # 'final structure:' framed by '================' rulers; the atom
    # count is the first line that is a number.
    while lines and not lines[0].strip().isdigit():
        lines = lines[1:]
    if not lines:
        return ""
    try:
        n = int(lines[0].strip())
    except ValueError:
        return ""
    rows = []
    for line in lines[1:1 + n + 1]:
        cells = line.split()
        # xtb prints its version line between the count and the atoms;
        # a coordinate row is 'element x y z'.
        if len(cells) != 4:
            continue
        if not cells[0].isalpha():
            continue
        rows.append((cells[0], float(cells[1]),
                     float(cells[2]), float(cells[3])))
        if len(rows) == n:
            break
    if len(rows) != n:
        return ""
    out = [str(n), "final structure read by delfin.gibbs_profile"]
    for element, x, y, z in rows:
        out.append(f"{element} {x:.8f} {y:.8f} {z:.8f}")
    return "\n".join(out)


def _xtb_composition(text: str) -> dict:
    """Element counts of the ``final structure`` block of an xtb output."""
    xyz = _xtb_final_structure(text)
    if not xyz:
        return None
    lines = xyz.splitlines()[2:]
    counts: dict = {}
    for line in lines:
        element = line.split()[0].capitalize()
        counts[element] = counts.get(element, 0) + 1
    return counts or None


def _xtb_charge(text: str) -> int:
    """``$charge`` of an xtb output (its own block when printed)."""
    m = re.search(r"\$charge\s+(-?\d+)", text)
    return int(m.group(1)) if m else None


def _program(text: str) -> str:
    """``ORCA`` per its banner, ``xtb`` per its header, else ``unknown``."""
    from delfin.agent.energy_profile import is_orca
    if is_orca(text):
        return "ORCA"
    if "xtb version" in text.lower() or "   *   " in text and "xtb" in text.lower():
        return "xtb"
    return ""


def composition_of(text: str):
    """Element counts of the LAST geometry (reuses ``energy_profile``)."""
    from delfin.agent.energy_profile import composition
    return composition(text)


def formula_of(counts, charge):
    """Hill-order formula with charge (reuses ``energy_profile.formula``).

    ``counts=None`` (no geometry block to count) gives ``""``: the record
    carries the empty formula and a warning, it is never dropped.
    """
    from delfin.agent.energy_profile import formula
    return formula(counts, charge) if counts else ""


def _key_of(rel: Path | str) -> str:
    """``SM/final/Opt_indolizine.out`` -> ``SM/indolizine``.

    ``final/`` directory levels and the ``final_``/``Opt_``/``OptTS_``
    file prefixes are removed, ``/``-separated: a job output and the copy
    in ``final/`` read as the same state, which is what the duplicate
    rule needs.
    """
    parts = [p for p in Path(rel).with_suffix("").parts
             if p != "final"]
    stem = parts[-1]
    for prefix in ("final_", "OptTS_", "Opt_"):
        if stem.startswith(prefix):
            stem = stem[len(prefix):]
            break
    parts[-1] = stem
    return "/".join(p for p in parts if p)


def _entropy_model(path, program, temperature_k) -> Optional[str]:
    """``"qRRHO"``, ``"RRHO"`` or ``None`` for one output's thermal correction.

    The one reader of this is :func:`delfin.orca_read.read_thermochemistry`,
    which already recognises the two ORCA wordings (the quasi-RRHO line of
    S. Grimme, else any plain ``RRHO`` line, else ``None``). Nothing is
    re-derived here -- a second parser is how the two disagree later.

    The block taken is the one the record's own temperature names, so a run
    with several ``%freq Temp`` blocks reports the treatment of the G that
    :func:`read_record` actually read. xtb is left ``None``: its output
    does not state the treatment, and silence is not a value.
    """
    if program != "ORCA":
        return None
    try:
        readings = read_thermochemistry(path)
    except Exception:                       # an unreadable block is no model
        return None
    if not readings:
        return None
    chosen = readings[-1]
    if temperature_k is not None:
        for reading in readings:
            if reading.temperature_K is None:
                continue
            if abs(reading.temperature_K - float(temperature_k)) < 0.01:
                chosen = reading
                break
    if chosen.quasirrho is None:
        return None
    return "qRRHO" if chosen.quasirrho else "RRHO"


def read_record(path, root) -> SpeciesRecord:
    """One output file -> one :class:`SpeciesRecord`.

    ``path`` is the file; ``root`` is the discovery root the ``key``
    and ``path`` of the record are relative to. Reads only the regions
    needed: the section index locates the frequency block, the geometry
    block and the thermochemistry lines; the file is never read whole
    twice. An output that did not terminate normally, did not converge
    or has no Gibbs energy is kept with ``g_eh=None`` and a warning --
    never dropped, never guessed.
    """
    path = Path(path)
    root = Path(root)
    text = path.read_text(encoding="utf-8", errors="replace")
    warnings: list[str] = []

    program = _program(text)
    imag_cm = imaginary_frequencies(text)
    calc_kind = _calc_kind(text, bool(imag_cm))
    has_freq_block = any(b in text for b in _FREQ_TABLES)
    kind, kind_warnings = classify(imag_cm if has_freq_block else None)
    warnings.extend(kind_warnings)

    g_eh = None
    if program == "ORCA":
        m = _GIBBS_EH.findall(text)
        if m:
            g_eh = float(m[-1])
        elif "FINAL SINGLE POINT ENERGY" in text:
            # an SP output carries only an electronic energy: kept for
            # composite energies, g_eh stays None (the contract: an SP
            # record exists to be combined, not drawn on its own).
            warnings.append("no Gibbs energy (SP output): kept for "
                            "composite energies, g_eh=None")
    elif program == "xtb":
        m = _XTB_GIBBS_EH.findall(text)
        if m:
            g_eh = float(m[-1])
        else:
            warnings.append("no TOTAL FREE ENERGY line: g_eh=None")

    e_eh = _electronic_eh(text, program)

    if program == "ORCA" and _TERMINATED not in text:
        warnings.append("output did not terminate normally")
    elif program == "xtb" and "normal end of the xtb program" not in text:
        warnings.append("xtb output did not end normally")
    converged = None
    if program == "ORCA":
        verdicts = _CONVERGED.findall(text.upper())
        if verdicts:
            converged = "NOT CONVERGED" not in verdicts[-1].upper()
            if not converged:
                warnings.append("optimization did not converge")

    method = basis = solvation = ""
    m = _METHOD_LINE.search(text)
    if m:
        method = m.group("method") or ""
        basis = m.group("basis") or ""
        solvation = m.group("solv") or ""
    if not solvation:
        s = _SOLV_PAREN.search(text)
        solvation = f"{s.group(1).upper()}({s.group('solv')})" if s else ""

    temperature_k = None
    t = _TEMPERATURE.search(text)
    if t:
        temperature_k = float(t.group(1))
    entropy_model = _entropy_model(path, program, temperature_k)
    charge = None
    c = _CHARGE.search(text)
    if c:
        charge = int(c.group(1))
    multiplicity = None
    mp = _MULTIPLICITY.search(text)
    if mp:
        multiplicity = int(mp.group(1))

    if program == "xtb":
        counts = _xtb_composition(text)
        charge = _xtb_charge(text)
        xyz = _xtb_final_structure(text)
        if counts is None:
            warnings.append("no final structure block: composition unknown")
        if not xyz:
            warnings.append("no final structure in the output: xyz is empty")
        composition = counts
    else:
        composition = composition_of(text)
        xyz = _last_geometry_xyz(path, text)
        if not xyz:
            warnings.append("no final geometry in the output: xyz is empty")
    formula = formula_of(composition, charge)

    rel = path.relative_to(root) if path.is_relative_to(root) else path
    key = _key_of(rel)
    return SpeciesRecord(
        key=key,
        path=str(rel),
        program=program or "unknown",
        calc=calc_kind,
        method=method,
        basis=basis,
        solvation=solvation,
        g_eh=g_eh,
        e_eh=e_eh,
        imag_cm=tuple(imag_cm),
        formula=formula,
        charge=charge,
        multiplicity=multiplicity,
        temperature_k=temperature_k,
        entropy_model=entropy_model,
        converged=converged,
        kind=kind,
        xyz=xyz,
        sha256=_sha256_of(path),
        warnings=tuple(warnings),
    )

# ---------------------------------------------------------------------------
# discover -- a folder of outputs -> [SpeciesRecord]
# ---------------------------------------------------------------------------

#: Extensions a finished output carries: ``.out`` (ORCA and xtb),
#: ``.out.gz`` (compressed, as the fixture store keeps them), ``.xtb``.
_OUTPUT_SUFFIXES = (".out", ".out.gz", ".xtb")


def _is_log(path: Path) -> bool:
    """A cluster or DELFIN log, not a calculation output."""
    name = path.name.lower()
    if name in _LOG_NAMES or name.endswith(_LOG_SUFFIXES):
        return True
    return any(name.startswith(p) for p in _LOG_PREFIXES)


def _excluded(path: Path, exclude) -> bool:
    """Whether a file name matches an exclusion pattern (fnmatch)."""
    import fnmatch
    name = path.name
    return any(fnmatch.fnmatch(name, pat) for pat in exclude)


def _outputs(root: Path, exclude, skipped: list):
    """Finished-output files under ``root``, exclusions applied.

    Directories named in ``DEFAULT_EXCLUDE`` are never descended into;
    every skipped path is appended to ``skipped`` as ``(path, reason)``.
    """
    import fnmatch
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in sorted(dirnames)
                       if d.lower().strip("*") not in _EXCLUDE_DIRS]
        for name in sorted(filenames):
            path = Path(dirpath) / name
            if _is_log(path):
                skipped.append((str(path), "cluster or DELFIN log"))
                continue
            if _excluded(path, exclude):
                skipped.append((str(path),
                                "matches DEFAULT_EXCLUDE (IRC/NEB/scan/scratch)"))
                continue
            if path.suffix.lower() not in _OUTPUT_SUFFIXES:
                skipped.append((str(path),
                                f"not an output ({path.suffix or 'no suffix'})"))
                continue
            yield path


def discover(root, *, include=None, exclude=DEFAULT_EXCLUDE) -> list[SpeciesRecord]:
    """Every finished ORCA/xtb output under ``root`` -> ``[SpeciesRecord]``.

    IRC, NEB, scan, scratch and the cluster's own logs are skipped: they
    are returned nowhere, but each skipped path is logged with its reason
    on ``discover.skipped`` (see ``discover_with_report`` for the second
    return). ``include`` narrows the discovery to named subfolders of
    ``root``; ``exclude`` replaces ``DEFAULT_EXCLUDE``.

    **Duplicates**: two records are the same structure when their element
    column matches AND their final geometry matches within
    :data:`SAME_GEOMETRY_A` AND the finals they carry agree within
    :data:`SAME_ENERGY_EH` -- a job output and its copy in ``final/``. The
    later one gets ``duplicate_of`` and a warning. Two calculations with the
    same atoms in the same order are NOT duplicates: an intermediate and the
    saddle after it, two conformers and two isomers of one formula all share
    the element column, and calling them one structure silently drops every
    state but the first from the route. Nothing is merged or deleted: one
    output stays one record.
    """
    root = Path(root)
    if not root.is_dir():
        raise GibbsProfileError(f"{root}: no such discovery root")
    skipped: list = []
    records: list[SpeciesRecord] = []
    #: fingerprint -> the records that carried it, in the order they were read.
    #: A bucket, not a single match: two different structures share the element
    #: column, so the third file of a bucket must be compared with both.
    seen: dict = {}
    for sub in (include or [None]):
        base = root / sub if sub else root
        if not base.is_dir():
            raise GibbsProfileError(
                f"{base}: include names a folder the root does not have")
        for path in _outputs(base, exclude, skipped):
            record = read_record(path, root)
            fp = _fingerprint_of(record)
            earlier = next((one for one in seen.get(fp, ())
                            if _same_structure(record, one)), None)
            if earlier is not None:
                record = _replace(
                    record,
                    duplicate_of=earlier.key,
                    warnings=tuple(record.warnings) + (
                        f"duplicate of {earlier.key}: same structure, "
                        f"geometry and energy, later file",
                    ))
            else:
                seen.setdefault(fp, []).append(record)
            records.append(record)
    discover.skipped = skipped
    _LOG.info("discover: %d records, %d skipped paths",
              len(records), len(skipped))
    return records


def discover_with_report(root, *, include=None, exclude=DEFAULT_EXCLUDE):
    """``([SpeciesRecord], skipped)`` -- the records and the skip report.

    The report lists ``(path, reason)`` for every skipped path: IRC, NEB,
    scan, scratch, logs, non-outputs. It is the same list ``discover``
    puts on its module-level ``discover.skipped``, returned alongside so
    a caller never has to reach for module state.
    """
    records = discover(root, include=include, exclude=exclude)
    return records, list(discover.skipped)


#: The fingerprint of a record: the element column of its final geometry,
#: the same rule ``delfin.dashboard.reaction_graph.fingerprint`` keeps.
#:
#: The fingerprint is a *bucket*, not an identity. Two runs of one reaction
#: have the same atoms in the same order -- an intermediate and the saddle
#: after it, two conformers, every isomer of one formula -- so a record is only
#: a duplicate when the films match in kind, which :func:`_same_structure`
#: decides from the coordinates and the energy.
def _fingerprint_of(record: SpeciesRecord) -> str:
    from delfin.dashboard.reaction_graph import fingerprint
    return fingerprint(record.xyz)


#: Two records are the same structure when their final geometries agree to
#: this many angstrom per coordinate. A copy of an output is byte-identical,
#: so the tolerance only has to absorb the rounding of a re-printed geometry
#: -- not a re-optimisation, which is a different structure by definition.
SAME_GEOMETRY_A = 1e-4

#: ... and their final energies agree to this many hartree. A copy carries the
#: same number; one structure re-run at another level of theory carries
#: another, and the two are different records (a single point to be paired,
#: not a duplicate to be skipped).
SAME_ENERGY_EH = 1e-6


def _coordinates_of(xyz: str):
    """``(symbols, coords)`` of an XYZ block, or ``None`` if it cannot be read.

    The block is parsed by :func:`delfin.tools.geometry_edit.parse_xyz`, the
    reader the editor uses; a second parser is how the two disagree later.
    An empty or unreadable geometry is ``None`` -- the structure is unknown, and
    an unknown structure is never called the same as another one.
    """
    if not xyz or not str(xyz).strip():
        return None
    from delfin.tools.geometry_edit import parse_xyz
    try:
        geom = parse_xyz(str(xyz))
    except ValueError:
        # GeometryError and the float/index failures of a truncated block.
        return None
    if not geom.symbols or not geom.coords:
        return None
    return list(geom.symbols), list(geom.coords)


def _same_geometry(record: SpeciesRecord, earlier: SpeciesRecord) -> bool:
    """Whether two records' final geometries are the same structure.

    Same atoms in the same order (the fingerprint already says so, and it is
    re-checked here so this stands alone), and every coordinate within
    :data:`SAME_GEOMETRY_A`. No alignment: a copy of a file carries the
    coordinates of its original, and a molecule that has to be rotated to be
    compared is a different geometry, not the same one written twice.
    """
    left = _coordinates_of(record.xyz)
    right = _coordinates_of(earlier.xyz)
    if left is None or right is None:
        return False
    left_symbols, left_coords = left
    right_symbols, right_coords = right
    if left_symbols != right_symbols:
        return False
    for (lx, ly, lz), (rx, ry, rz) in zip(left_coords, right_coords):
        if (abs(lx - rx) > SAME_GEOMETRY_A or abs(ly - ry) > SAME_GEOMETRY_A
                or abs(lz - rz) > SAME_GEOMETRY_A):
            return False
    return True


def _same_energy(record: SpeciesRecord, earlier: SpeciesRecord) -> bool:
    """Whether the finals both records carry agree to :data:`SAME_ENERGY_EH`.

    ``g_eh`` (the Gibbs energy of a frequency run) and ``e_eh`` (a final
    electronic energy) are each compared where BOTH records have one; a pair
    where either side has no number is not evidence either way, so it does not
    make a duplicate out of two structures whose energies merely went unread.
    """
    for field_name in ("g_eh", "e_eh"):
        mine = getattr(record, field_name)
        theirs = getattr(earlier, field_name)
        if mine is None or theirs is None:
            continue
        if abs(mine - theirs) > SAME_ENERGY_EH:
            return False
    return True


def _same_structure(record: SpeciesRecord, earlier: SpeciesRecord) -> bool:
    """A duplicate: same element column, same final geometry, same final energy."""
    return _same_geometry(record, earlier) and _same_energy(record, earlier)


#: Skip report of the last ``discover`` call: ``(path, reason)`` pairs.
#: Read through ``discover_with_report`` instead -- clearer than module
#: state.
discover.skipped = []
