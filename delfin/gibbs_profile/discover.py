"""Discover finished calculations under a folder: one output = one record.

The first step of the Gibbs-profile pipeline. Everything else (route,
energies, analysis, export) consumes :class:`~delfin.gibbs_profile.types.SpeciesRecord`
objects this module produces from a folder of ORCA and xtb outputs.

Rules this module keeps (from ``docs/GIBBS_PROFILE.md`` and the shared
contract in :mod:`delfin.gibbs_profile.types`):

* **Nothing is guessed.** An output that did not terminate normally, did
  not converge, or has no Gibbs energy is kept with ``g_eh=None`` and a
  warning -- never dropped, never filled in.
* **One block, one temperature.** G, T and the entropy treatment all come
  from ONE ``read_thermochemistry`` block: a run requested at several
  ``%freq Temp`` values prints one block per temperature, and taking the
  first ``Temperature`` line with the last ``Final Gibbs free energy``
  priced a 373 K enthalpy as a 298 K one.
* **Minimum or saddle is read, not named.** ``classify`` reads the
  imaginary-mode count of the last frequency block; nothing else names a
  state.
* **One output = one record.** A job output and its copy in ``final/``
  are two records; the later one carries ``duplicate_of``. Nothing is
  merged or deleted.
* **Outputs are tens of MB.** Only the regions needed are read: the
  section index (:mod:`delfin.tools.orca_out_index`) locates the blocks,
  and the parsers read the last block, never the whole file twice.

Reusable parsers, per the reuse table: ``delfin.orca_read`` reads the
thermochemistry blocks and the disposition of the run,
``delfin.energies`` the electronic energy, ``delfin.agent.energy_profile``
the composition, charge and imaginary-mode count. The only regions read
here are the ones no other reader hands over in this shape -- the input
echo and the NORMAL MODES table -- and those live in
:mod:`delfin.gibbs_profile.orca_text`. No second parser of a shared line
lives here.
"""
from __future__ import annotations

import hashlib
import logging
import os
import re
from dataclasses import replace as _replace
from pathlib import Path
from typing import Optional, Sequence

from delfin.agent.energy_profile import (
    _ELECTRONIC_LINES, _FREE_LINES, _last, frequency_block_cut_off,
    last_frequency_block,
)
from delfin.agent.run_evidence import (
    XTB_ABNORMAL_END as _XTB_ABNORMAL_END,
    XTB_NORMAL_END as _XTB_NORMAL_END,
)
from delfin.gibbs_profile.orca_text import (
    input_echo, level_of_theory, normal_mode,
)
from delfin.gibbs_profile.types import (
    GibbsProfileError,
    SMALL_IMAG_CM,
    Kind,
    SpeciesRecord,
)
from delfin.orca_knowledge.experience import _MULT
from delfin.orca_read import (
    _geometry_converged_text, read_thermochemistry,
)
from delfin.common.paths import is_within
from delfin.smart_recalc import OK_MARKER
from delfin.tools.orca_out_index import orca_out_section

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

#: The ``!`` command line is NOT matched here: ORCA 6 prints it behind a
#: ``|  1> `` gutter, and reading it is :func:`~.orca_text.level_of_theory`'s
#: one job. A line-anchored ``^\s*!`` missed every real output, which is why
#: every real record carried an empty method and basis.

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

#: One frequency line of the ORCA table, with the mode's ORCA index:
#: ``   6:    -32.19 cm**-1  ***imaginary mode***``. The index is what the
#: NORMAL MODES table's columns are numbered by, so the imaginary frequency
#: and its displacement are found by the same number.
_FREQ_LINE = re.compile(
    r"^\s*(?P<index>\d+)\s*:\s*(-?\d+\.\d+)\s+cm\*\*-1",
    re.IGNORECASE)


def imaginary_frequencies(text: str) -> Optional[tuple[float, ...]]:
    """Imaginary frequencies (cm^-1, negative) of the LAST frequency block.

    Only the last block: a restarted or repeated frequency run prints one
    block per pass, and counting the whole file counts a TS's mode twice
    (the same rule ``imaginary_modes`` of ``delfin.agent.energy_profile``
    keeps for the count). Returns ``()`` without a frequency block and
    ``None`` when the last ORCA block was cut off (unknown, not 0).
    """
    lines = _imaginary_lines(text)
    return None if lines is None else tuple(f for _, f in lines)


def _imaginary_lines(text: str) -> Optional[tuple[tuple[int, float], ...]]:
    """``(mode index, frequency)`` of every imaginary mode, negative first.

    The ORCA mode index is what links a frequency to its displacement: the
    NORMAL MODES table numbers its columns with the same index, so the
    animation is drawn from the column that belongs to THIS frequency rather
    than from whichever column came first. ``None`` when the last ORCA
    block was cut off (:func:`frequency_block_cut_off`).
    """
    if frequency_block_cut_off(text):
        return None
    block = last_frequency_block(text)
    if block is None:
        # xtb's hessian prints only its projected table
        at = text.rfind(_FREQ_TABLES[1])
        if at < 0:
            return ()
        block = text[at:]
        end = block.find(_MODES_TABLE)
        if end > 0:
            block = block[:end]
    found: list[tuple[int, float]] = []
    for line in block.splitlines():
        m = _FREQ_LINE.match(line)
        if m and float(m.group(2)) < 0:
            found.append((int(m.group("index")), float(m.group(2))))
    return tuple(found)

# ---------------------------------------------------------------------------
# read_record -- one output -> one SpeciesRecord
# ---------------------------------------------------------------------------

#: ORCA banner that says the run finished. An output without it did not
#: terminate normally: it was cut off, and nothing it printed after the last
#: SCF cycle belongs to a geometry the optimiser accepted.
_TERMINATED = OK_MARKER                  # delfin.smart_recalc's marker

#: ``Final Gibbs free energy ... -76.3 Eh``. NOT matched here any more: the
#: Gibbs line is read from ONE thermochemistry block by
#: :func:`delfin.orca_read.read_thermochemistry` (see :func:`_thermochemistry`).
#: A local regex takes the LAST such line while a local temperature regex
#: takes the FIRST temperature line, and an output with two ``%freq Temp``
#: blocks then reports G(373 K) as a 298.15 K value.

#: ``TOTAL FREE ENERGY   -12.5 Eh`` -- xtb's free-energy line, read from
#: ``delfin.agent.energy_profile._FREE_LINES`` (the same pattern object the
#: energy-profile path uses; no second copy here).
_XTB_GIBBS_EH = _FREE_LINES

#: ``TOTAL ENERGY   -12.5 Eh`` -- xtb's electronic energy line, read from
#: ``delfin.agent.energy_profile._ELECTRONIC_LINES`` like the free energy.
_XTB_E_EH = _ELECTRONIC_LINES

#: ``*** FAILED TO CONVERGE GEOMETRY OPTIMIZATION ***`` -- xtb's own verdict
#: when its optimiser gives up. Only the negative is read: a run without an
#: optimisation (``--hess``) prints no verdict, so the absence of
#: ``GEOMETRY OPTIMIZATION CONVERGED`` is not a failure.
_XTB_OPT_FAILED = "FAILED TO CONVERGE GEOMETRY OPTIMIZATION"

#: The line xtb prints when it ends normally, the marker
#: ``delfin.agent.run_evidence.XTB_TERMINATED_NORMALLY`` reads (the committed
#: real output tests/fixtures/energy_profile/xtb_BH3.out.gz carries it).
#: The reader used to look for "normal end of the xtb program", which xtb
#: never prints, so every real xtb record was warned as cut off.
#: Anchored to a whole line: "abnormal termination of xtb" contains the
#: plain phrase as a substring and must never read as a normal end.
#: The patterns live in delfin.agent.run_evidence (one place), imported
#: above as _XTB_NORMAL_END / _XTB_ABNORMAL_END.

#: xtb writes the (ab)normal-termination line to STDERR; an output saved
#: as ``xtb mol.xyz > out`` holds only stdout, whose last block is
#: `` * finished run on <date>``. That line is accepted as the end of a
#: finished run, but only when no abnormal-termination line and no failed
#: optimisation are in the text.
_XTB_FINISHED_RUN = re.compile(r"^\s*\*\s*finished run on\b", re.M)


def _xtb_terminated(text: str) -> bool:
    """True when the xtb output ended normally (stderr or stdout evidence)."""
    if _XTB_ABNORMAL_END.search(text):
        return False
    if _XTB_NORMAL_END.search(text):
        return True
    return (_XTB_FINISHED_RUN.search(text) is not None
            and _XTB_OPT_FAILED not in text)

#: ``Total Charge           Charge          ....    0`` is read by
#: :func:`delfin.agent.energy_profile.total_charge`;
#: ``Multiplicity          Mult            ....    1`` by the pattern
#: :mod:`delfin.orca_knowledge.experience` reads it with.
_MULTIPLICITY = _MULT


def _is_gzip(path: Path) -> bool:
    return path.name.lower().endswith(".gz")


def _output_text(path: Path) -> str:
    """The output's text; a ``.out.gz`` is decompressed in memory."""
    if _is_gzip(path):
        import gzip
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="replace")


def _sha256_of(path: Path) -> str:
    """sha256 of a file, read in chunks (outputs are tens of MB)."""
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _last_geometry_xyz(path: Path, text: str) -> str:
    """The last ``CARTESIAN COORDINATES`` block as XYZ text: the optimised
    geometry, not the input one an Opt+Freq output prints first.

    Read through the section index: ``orca_out_section`` takes the block
    from one region read, so the output is never scanned whole twice --
    the same rule ``orca_read`` keeps.
    """
    try:
        if _is_gzip(path):
            raise KeyError("the section index reads plain files only")
        lines = orca_out_section(path, "CARTESIAN COORDINATES (ANGSTROEM)",
                                n=-1, max_lines=500)
    except (KeyError, IndexError, OSError):
        # the section index knows ORCA banners only; a synthetic fixture
        # (or an unindexed output) is read from the text already in hand.
        at = text.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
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
        return _last(_XTB_E_EH, text)
    return None


def _calc_kind(input_text: str, has_freq_block: bool) -> str:
    """``opt | optts | sp | freq | other`` from the input echo.

    ``Opt Freq`` -> ``opt`` (a state candidate with frequencies);
    ``OptTS Freq`` -> ``optts``; ``SP`` -> ``sp`` (kept for composite
    energies); ``Freq`` alone -> ``freq``; anything else ``other``. The
    frequency block confirms the ``Freq`` word: an input that says
    ``Opt Freq`` whose output carries no frequency table is still ``opt``,
    and ``imag_cm`` stays empty -- nothing is guessed.

    The command comes from :func:`~.orca_text.input_echo`, which reads ORCA
    6's ``|  1> ! ...`` gutter; a bare ``^\\s*!`` line is still accepted
    because that is how ORCA 5 and older echoed the input.
    """
    echo = input_echo(input_text).lstrip("!")
    if not echo:
        bare = re.search(r"^\s*!\s*(?P<cmd>\S.*)$", input_text, re.M)
        echo = bare.group("cmd") if bare else ""
    words = echo.upper().split()
    has_freq = "FREQ" in words or "FREQUENCY" in words
    if "OPTTS" in words:
        return "optts"
    if "OPT" in words:
        return "opt"
    if "SP" in words or "SINGLE POINT" in echo.upper():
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


def _xtb_charge(text: str):
    """``$charge`` of an xtb output (its own block when printed)."""
    m = re.search(r"\$charge\s+(-?\d+)", text)
    return int(m.group(1)) if m else None


def _orca_charge(text: str):
    r"""``Total Charge           Charge          ....    0`` -> ``0``.

    Read by ``delfin.agent.energy_profile.total_charge``, the one parser of
    that line in the tree. A local ``Total\s+Charge\s+\.+`` pattern missed
    the two-column layout ORCA 6 prints (the second column's label sits
    between the dots and the number), so every real charge stayed ``None``.
    """
    from delfin.agent.energy_profile import total_charge
    return total_charge(text)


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
    rel = Path(rel)
    if rel.name.lower().endswith(".gz"):
        rel = rel.with_suffix("")                 # x.out.gz -> x.out
    parts = [p for p in rel.with_suffix("").parts
             if p != "final"]
    stem = parts[-1]
    for prefix in ("final_", "OptTS_", "Opt_"):
        if stem.startswith(prefix):
            stem = stem[len(prefix):]
            break
    parts[-1] = stem
    return "/".join(p for p in parts if p)


def _thermochemistry(path, program: str,
                     temperature_k: Optional[float] = None,
                     text: Optional[str] = None):
    """The ONE thermochemistry block a record is priced from, and all T seen.

    Returns ``(reading, temperatures)``: the block whose G, T and entropy
    treatment the record carries, and every temperature the output printed,
    in file order.

    Which block: the one at ``temperature_k`` when the caller passes the
    route's temperature, else the LAST block. One block for all three
    numbers is the point -- the old reader took the first ``Temperature``
    line and the last ``Final Gibbs free energy``, so an output with a
    298.15 K and a 373.15 K block reported G(373 K) as a 298.15 K value.

    ``temperatures`` is what the record reports: a run asked for several
    temperatures is a finding (the person has to pick one for the route),
    not something to hide behind a single number.

    xtb has no thermochemistry block: its free energy and electronic energy
    come from ``energy_profile._FREE_LINES`` and the record's temperature
    stays ``None`` -- silence is not a value.
    """
    if program != "ORCA":
        return None, ()
    try:
        if _is_gzip(Path(path)) and text is not None:
            # orca_read reads a plain file: hand it the decompressed text
            import tempfile
            with tempfile.TemporaryDirectory() as tmp:
                plain = Path(tmp) / "output.out"
                plain.write_text(text, encoding="utf-8")
                readings = read_thermochemistry(plain)
        else:
            readings = read_thermochemistry(path)
    except Exception:                    # an unreadable block prices nothing
        return None, ()
    if not readings:
        return None, ()
    temperatures = tuple(r.temperature_K for r in readings
                         if r.temperature_K is not None)
    chosen = readings[-1]
    if temperature_k is not None:
        for reading in readings:
            if reading.temperature_K is None:
                continue
            if abs(reading.temperature_K - float(temperature_k)) < 0.01:
                chosen = reading
                break
    return chosen, temperatures


def _entropy_model(reading) -> Optional[str]:
    """``"qRRHO"``, ``"RRHO"`` or ``None`` for ONE thermochemistry block.

    ``read_thermochemistry`` already recognises the two ORCA wordings (the
    quasi-RRHO line of S. Grimme, else any plain ``RRHO`` line, else
    ``None``), so nothing is re-derived here -- a second parser is how the
    two disagree later. ``None`` when the output does not say, which is a
    finding and not a reason to guess.
    """
    if reading is None or reading.quasirrho is None:
        return None
    return "qRRHO" if reading.quasirrho else "RRHO"


def _converged_verdict(text: str, terminated: bool) -> tuple[Optional[bool], str]:
    """``(converged, note)`` from the optimiser's own words.

    ``None`` when the output carries no verdict at all (an SP run never
    prints one, so it is not an un-converged optimisation). The verdict is
    :func:`delfin.orca_read._geometry_converged_text`, the one reading: an
    explicit negative outranks ``OPTIMIZATION RUN DONE`` (which ORCA prints
    after the cycle-limit warning too), and between explicit verdicts the
    LAST one decides, because a restarted run prints one per pass.

    Two things make a run unusable as a state even when a Gibbs line is
    there, and both are reported so ``g_eh`` can be dropped by the caller:
    the optimiser said it did not converge, or the output never reached
    ``ORCA TERMINATED NORMALLY`` (the run was cut off, and the last
    thermochemistry block belongs to a geometry the optimiser had not
    finished with).
    """
    converged = _geometry_converged_text(text)
    note = ""
    if converged is False:
        note = "optimization did not converge"
    elif not terminated:
        note = "output did not terminate normally"
    return converged, note


def read_record(path, root, temperature_k: Optional[float] = None) -> SpeciesRecord:
    """One output file -> one :class:`SpeciesRecord`.

    ``path`` is the file; ``root`` is the discovery root the ``key``
    and ``path`` of the record are relative to. ``temperature_k`` is the
    route's temperature when the caller has one: every number is then read
    from the thermochemistry block at that temperature, and an output that
    only carries another temperature keeps ``g_eh=None`` with a note naming
    both temperatures (pricing a 373 K enthalpy as a 298 K one is exactly
    the bug this parameter exists to close).

    Reads only the regions needed: the section index locates the geometry
    block, and the file is never read whole twice. An output that did not
    terminate normally, did not converge or has no Gibbs energy is kept with
    ``g_eh=None`` and a warning -- never dropped, never guessed.
    """
    path = Path(path)
    root = Path(root)
    text = _output_text(path)
    warnings: list[str] = []

    program = _program(text)
    imag_lines = _imaginary_lines(text)
    cut_off = imag_lines is None
    imag_lines = imag_lines or ()
    imag_cm = tuple(frequency for _, frequency in imag_lines)
    calc_kind = _calc_kind(text, bool(imag_cm))
    has_freq_block = any(b in text for b in _FREQ_TABLES)
    if cut_off:
        # the tail of a cut block is no count: unknown, never a minimum
        kind, kind_warnings = Kind.UNKNOWN, (
            "frequency block cut off (the job ended during the print): "
            "character unknown",)
    else:
        kind, kind_warnings = classify(imag_cm if has_freq_block else None)
    warnings.extend(kind_warnings)

    # ---- the disposition of the run: one verdict, wherever it is read ----
    if program == "xtb":
        terminated = _xtb_terminated(text)
    else:
        terminated = _TERMINATED in text
    converged: Optional[bool] = None
    if program == "ORCA":
        converged, note = _converged_verdict(text, terminated)
        if note:
            warnings.append(note)
    elif program == "xtb":
        if _XTB_OPT_FAILED in text:
            converged = False
            warnings.append("xtb optimization did not converge")
        elif _XTB_ABNORMAL_END.search(text):
            warnings.append("xtb output reports abnormal termination")
        elif not terminated:
            warnings.append("xtb output did not end normally")

    # ---- G, T and the entropy treatment: ONE block ----
    reading, temperatures = _thermochemistry(path, program, temperature_k,
                                             text=text)
    g_eh: Optional[float] = None
    temperature_out: Optional[float] = None
    entropy_model: Optional[str] = None
    if program == "ORCA":
        if reading is not None:
            g_eh = reading.g_Eh
            temperature_out = reading.temperature_K
            entropy_model = _entropy_model(reading)
        if len(temperatures) > 1:
            listed = ", ".join(f"{t:g} K" for t in temperatures)
            warnings.append(
                f"{len(temperatures)} thermochemistry blocks ({listed}): "
                f"G read from {temperature_out:g} K"
                if temperature_out is not None else
                f"{len(temperatures)} thermochemistry blocks ({listed}): "
                "none chosen")
        if (reading is not None and temperature_k is not None
                and temperature_out is not None
                and abs(temperature_out - float(temperature_k)) >= 0.01):
            warnings.append(
                f"no thermochemistry block at the route temperature "
                f"{float(temperature_k):g} K (output has "
                f"{temperature_out:g} K): g_eh=None")
            g_eh = None
        elif g_eh is None and "FINAL SINGLE POINT ENERGY" in text:
            # an SP output carries only an electronic energy: kept for
            # composite energies, g_eh stays None (the contract: an SP
            # record exists to be combined, not drawn on its own).
            warnings.append("no Gibbs energy (SP output): kept for "
                            "composite energies, g_eh=None")
    elif program == "xtb":
        m = _last(_XTB_GIBBS_EH, text)
        if m is not None:
            g_eh = m
        else:
            warnings.append("no TOTAL FREE ENERGY line: g_eh=None")

    # a run that never finished, or one the optimiser gave up on, has no
    # Gibbs energy to draw: the block prices a geometry it did not accept.
    # The warning above already said WHY it is not a state; this one says
    # what happened to the number, so a reader of g_eh=None finds the reason.
    # Both programs: an xtb run that ended abnormally, or shows neither
    # "normal termination of xtb" (stderr) nor " * finished run on"
    # (stdout), may print a TOTAL FREE ENERGY for a geometry it never
    # finished with.
    if (program in ("ORCA", "xtb") and g_eh is not None
            and (converged is False or not terminated)):
        why = ("the optimization did not converge" if converged is False
               else "the output did not terminate normally")
        warnings.append(f"g_eh=None although the block carries one: {why}")
        g_eh = None

    e_eh = _electronic_eh(text, program)

    method, basis, solvation = level_of_theory(text)
    if not method and program == "ORCA":
        warnings.append("no input echo in the output: method and basis "
                        "unknown")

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
        charge = _orca_charge(text)
        composition = composition_of(text)
        xyz = _last_geometry_xyz(path, text)
        if not xyz:
            warnings.append("no final geometry in the output: xyz is empty")
    formula = formula_of(composition, charge)

    # ---- the displacement of the imaginary mode (drives the TS animation) ----
    imag_mode: tuple = ()
    if program == "ORCA" and imag_lines:
        biggest_index = min(imag_lines, key=lambda pair: pair[1])[0]
        vector = normal_mode(text, biggest_index)
        if vector:
            n_atoms = len(xyz.strip().splitlines()) - 2 if xyz else 0
            if n_atoms and len(vector) != 3 * n_atoms:
                warnings.append(
                    f"normal mode {biggest_index} has {len(vector)} "
                    f"components for {n_atoms} atoms: imag_mode left empty")
            else:
                imag_mode = vector
        else:
            warnings.append(
                f"no NORMAL MODES column for imaginary mode {biggest_index}: "
                "imag_mode empty")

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
        temperature_k=temperature_out,
        entropy_model=entropy_model,
        converged=converged,
        kind=kind,
        xyz=xyz,
        imag_mode=imag_mode,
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


def _outputs(root: Path, exclude, skipped: list, inside: Path = None):
    """Finished-output files under ``root``, exclusions applied.

    Directories named in ``DEFAULT_EXCLUDE`` are never descended into;
    every skipped path is appended to ``skipped`` as ``(path, reason)``.
    A file whose real path lies outside *inside* (the discovery root) -- a
    symbolic link out of the folder the caller admitted -- is skipped, so
    a read gate on the root covers every file read.
    """
    fence = Path(inside or root).resolve()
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
            # by the name's ending: Path.suffix of "x.out.gz" is ".gz"
            if not name.lower().endswith(_OUTPUT_SUFFIXES):
                skipped.append((str(path),
                                f"not an output ({path.suffix or 'no suffix'})"))
                continue
            if not is_within(path, fence):
                skipped.append((str(path),
                                "links outside the discovery root"))
                continue
            yield path


def discover(root, *, include=None, exclude=DEFAULT_EXCLUDE,
             temperature_k: Optional[float] = None) -> list[SpeciesRecord]:
    """Every finished ORCA/xtb output under ``root`` -> ``[SpeciesRecord]``.

    IRC, NEB, scan, scratch and the cluster's own logs are skipped: they
    are returned nowhere, but each skipped path is logged with its reason
    on ``discover.skipped`` (see ``discover_with_report`` for the second
    return). ``include`` narrows the discovery to named subfolders of
    ``root``; ``exclude`` replaces ``DEFAULT_EXCLUDE``.

    ``temperature_k`` is the route's temperature. An output that ran its
    thermochemistry at several temperatures (``%freq Temp``) carries one
    block per temperature, and every record is then priced from the block
    AT that temperature -- G, T and the entropy model together, never G
    from one block under the temperature of another. Without it the last
    block is taken, and every temperature the output printed is listed in
    the record's warnings.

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
        if not is_within(base, root):
            raise GibbsProfileError(
                f"{sub}: include names a folder outside the root {root}")
        if not base.is_dir():
            raise GibbsProfileError(
                f"{base}: include names a folder the root does not have")
        for path in _outputs(base, exclude, skipped, inside=root):
            record = read_record(path, root, temperature_k=temperature_k)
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


def discover_with_report(root, *, include=None, exclude=DEFAULT_EXCLUDE,
                         temperature_k: Optional[float] = None):
    """``([SpeciesRecord], skipped)`` -- the records and the skip report.

    The report lists ``(path, reason)`` for every skipped path: IRC, NEB,
    scan, scratch, logs, non-outputs. It is the same list ``discover``
    puts on its module-level ``discover.skipped``, returned alongside so
    a caller never has to reach for module state.

    ``temperature_k`` is passed through to :func:`discover`.
    """
    records = discover(root, include=include, exclude=exclude,
                       temperature_k=temperature_k)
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
