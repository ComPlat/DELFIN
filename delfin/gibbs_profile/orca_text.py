"""Text regions of an ORCA 6 output that ``discover`` has to read itself.

Three things in this package are read from an output's own text because no
other reader in the tree hands them over in the shape a :class:`~.types.
SpeciesRecord` needs. Each has exactly ONE reader here, and the synthetic
fixtures of ``tests/fixtures/gibbs_profile/synthetic/`` are written by
:func:`orca_output` below, from the same constants this module reads with:
the fixture and the reader cannot drift apart into two formats that agree
only with each other's assumptions.

What is read, and why it cannot come from somewhere else:

* **The input echo** (``|  1> ! wB97X-D4 def2-TZVP Opt Freq``). ORCA 6 prints
  the input it ran inside a 5-character ``|  1> `` gutter, so a line-anchored
  ``^\\s*!`` never matches a real output -- the level of theory then stays
  empty for every real record. ``orca_read`` reads the sibling ``.inp``
  instead; a discovery folder often keeps only the ``.out``, so the echo is
  what is available.
* **The NORMAL MODES table.** ORCA prints one block of columns per 3N/6
  modes: per block one row of mode indices, then ``3N`` rows of one
  Cartesian component each. ORCA prints mass-weighted, normalised vectors
  (``M(i,i) = 1/sqrt(m_i)``), so a column is a dimensionless direction, not a
  displacement in bohr or Angstrom. ``SpeciesRecord.imag_mode`` is that
  column for the largest imaginary mode, unscaled, in the atom order of
  ``SpeciesRecord.xyz``; the dashboard's TS animation multiplies it by a
  fixed display amplitude.
* **The method, basis and solvation words** of that echo, as the record's
  ``method`` / ``basis`` / ``solvation``.

The block layout is spelled out in one place (:func:`normal_modes_table`
writes the layout :func:`normal_mode` reads), and :func:`orca_output` writes
fixtures from it, so a change here is a change to both sides at once.

What is deliberately NOT read here: the Gibbs energy, the temperature, the
entropy treatment (``delfin.orca_read.read_thermochemistry``), the charge
(``delfin.agent.energy_profile.total_charge``), the final geometry
(``delfin.orca_read`` / ``energy_profile``), the electronic energy and the
convergence verdict (``delfin.energies`` / ``delfin.orca_read``).
"""

from __future__ import annotations

import re
from typing import Iterable, Optional, Sequence, Tuple

#: The block header of an older, invented layout (``This is a block of N
#: vectors (columns):``). ORCA does not print it; the reader still accepts it
#: so a table in that shape is not misread, the writer never emits it.
MODES_HEADER = "This is a block of %d vectors (columns):"

#: What ORCA prints between the ``NORMAL MODES`` heading and the first block.
MODES_PREAMBLE = (
    "These modes are the Cartesian displacements weighted by the diagonal "
    "matrix\nM(i,i)=1/sqrt(m[i]) where m[i] is the mass of the displaced "
    "atom\nThus, these vectors are normalized but *not* orthogonal")

#: The ``NORMAL MODES`` heading a frequency run prints after the frequency
#: table. Everything between it and the next heading is the table.
MODES_TABLE = "NORMAL MODES"

#: ``|  1> ! wB97X-D4 def2-TZVP Opt Freq`` -- ORCA 6's input echo. The gutter
#: is one column of ``|``, at least one space, the input line number, ``>``,
#: and a space; the command itself is the rest of the line.
_ECHO_LINE = re.compile(r"^\|\s*\d+>\s*(?P<line>.*)$")

#: A NORMAL MODES block header carrying its column count.
_MODES_BLOCK_HEADER = re.compile(
    r"block of\s+(?P<count>\d+)\s+vectors", re.IGNORECASE)

#: One symmetry label row of the NORMAL MODES table (``B1  BU  A2  AG``).
#: A row of words with no digit anywhere: the mode-index row above it carries
#: the digits, the displacement rows carry floats.
_SYMMETRY_ROW = re.compile(r"^[A-Za-z][A-Za-z0-9'\"()+\-*]*(\s+[A-Za-z][A-Za-z0-9'\"()+\-*]*)*$")

#: A NORMAL MODES displacement row: 3N floats after the atom index.
_MODES_ROW = re.compile(r"^(?P<index>\d+)(?:\s+-?\d+\.\d+)+$")


def input_echo(text: str) -> str:
    """The ``!`` command line of an ORCA 6 input echo, or ``""``.

    The echo block is printed once per input line (``|  1> ! ...``,
    ``|  2> * xyz 0 1`` ...). The first echoed line that starts a ``!``
    command is the job's level of theory; an output with no echo (an older
    ORCA, or a run whose echo was truncated away) yields ``""``.
    """
    for line in text.splitlines():
        m = _ECHO_LINE.match(line)
        if not m:
            continue
        body = m.group("line").strip()
        if body.startswith("!"):
            return body
    return ""


#: A solvation keyword of the ``!`` line, with its solvent in parentheses.
_SOLV = re.compile(r"\b(CPCM|SMD|COSMO)\(([^)]+)\)", re.IGNORECASE)

#: Words the ORCA ``!`` line puts between method and basis that are not the
#: basis: ``D3BJ``/``D4`` are dispersion corrections (manual 3.4.1), ZORA is
#: the scalar-relativistic flag. A composite like ``B3LYP D3BJ def2-SVP``
#: would otherwise report ``D3BJ`` as the basis, and two records at
#: different bases would look like one basis to the mixed-level check.
_NOT_A_BASIS = frozenset({
    "D3", "D3BJ", "D3ZERO", "D3BJX", "D4", "D4BJ", "D3M", "D4M", "PC-D3",
    "PC-D4", "NJCV", "GD3", "GD3BJ", "GP23", "MVD", "DFT-D3",
    "RIJK", "RIJC", "JC/FIT", "GRID4",
    "ZORA", "DKH", "DKH2", "DKH3", "SARC", "SARC-DKH", "SARC-ZORA", "EHR",
    "DEFGRID1", "DEFGRID2", "DEFGRID3",
})
#: Job keywords with a digit, which the basis pattern below would take.
_NUMBERED_KEYWORD = re.compile(r"^(?:PAL|GRID|FINALGRID|DEFGRID)\d+$",
                               re.IGNORECASE)
#: What a basis-set name looks like. Besides the digit-bearing families
#: (def2-, cc-pVnZ, x2c-, Pople n-nnG, STO-nG) the digit-free Ahlrichs and
#: MINI names count too: a ``! B3LYP SVP`` line read as "no basis" would
#: make SVP and TZVP records look like one basis to the mixed-level check.
_BASIS_LIKE = re.compile(
    r"[A-Za-z]+\d|cc-p|cgth|def2|def6|\d-\d+|STO-|LANL|SARC|ANO|ma-\w|"
    r"aug-\w|^pc\w*-\d|^EPR-|^IGLO-|^(?:def-)?(?:SVP?|TZVP{0,2}|QZVP{0,2}|"
    r"DZP?)$|^MINI[XSM]?$", re.IGNORECASE)


def level_of_theory(text: str) -> Tuple[str, str, str]:
    """``(method, basis, solvation)`` from the input echo.

    The first two words after ``!`` are the method and the basis set
    (``! wB97X-D4 def2-TZVP CPCM(dichloromethane) Opt Freq``); every other
    word is a keyword. A solvation keyword is reported even when it does not
    sit directly after the basis (``! R2SCAN-3c CPCM(water) Opt``), because
    what a discovery needs to know is whether the box was in a solvent.

    All three are ``""`` when the echo is missing: an empty field is a
    warning on the record, never a guess.
    """
    echo = input_echo(text)
    if not echo:
        return "", "", ""
    words = echo[1:].split()
    method = words[0] if words else ""
    basis = ""
    for word in words[1:]:
        # The basis is the first word after the method that could be one:
        # a dispersion correction, relativistic flag or solvent keyword in
        # second position (``! B3LYP D3BJ def2-SVP``, ``! B3LYP ZORA
        # def2-SVP D4``) must not be reported as the basis.
        # An auxiliary set (``def2/J``, ``def2/JK``, ``cc-pVTZ/C``) is not
        # the orbital basis, wherever it stands.
        if (word.upper() in _NOT_A_BASIS or _SOLV.match(word)
                or _NUMBERED_KEYWORD.match(word) or "/" in word):
            continue
        if _BASIS_LIKE.search(word):
            basis = word
            break
    match = _SOLV.search(echo)
    solvation = (f"{match.group(1).upper()}({match.group(2)})"
                 if match else "")
    return method, basis, solvation


def last_modes_table(text: str) -> str:
    """The LAST ``NORMAL MODES`` table of an output, or ``""``.

    Only the last one: a restarted or repeated frequency run prints a table
    per pass, and the displacement of the geometry the record carries is the
    one from the last pass.
    """
    at = text.rfind(MODES_TABLE)
    if at < 0:
        return ""
    return text[at + len(MODES_TABLE):]


def _integer_row(line: str) -> list:
    """The integers of a row made only of integers, else ``[]``."""
    cells = line.split()
    if not cells or not all(c.lstrip("-").isdigit() for c in cells):
        return []
    return [int(c) for c in cells]


def _blocks(table: str) -> Iterable[Tuple[list, list]]:
    """``([mode indices], [rows])`` for every column block of a table.

    ORCA 6 writes the table as, per block::

        <one row of mode indices, up to 6 columns>
        <3N rows of: Cartesian component index, then one float per mode>

    The older layout this package's fixtures were first written in --
    a ``This is a block of N vectors (columns):`` line, wrapped index rows
    and a symmetry-label row before the floats -- is still read, so the
    committed fixtures keep working. The table ends at the next dashed
    ruler (``-----------`` above ``IR SPECTRUM``): an integer row after it
    is not a block.

    The blocks are yielded lazily so a caller that only wants the mode
    indices never builds the displacement rows.
    """
    lines = table.splitlines()
    i = 0
    seen_block = False
    while i < len(lines):
        stripped = lines[i].strip()
        if seen_block and stripped and set(stripped) == {"-"}:
            return
        header = _MODES_BLOCK_HEADER.search(lines[i])
        if header:
            count = int(header.group("count"))
            i += 1
            indices: list = []
            # the index row, until it stops yielding integers
            while i < len(lines) and len(indices) < count:
                row = _integer_row(lines[i])
                if not row:
                    break
                indices.extend(row)
                i += 1
            indices = indices[:count]
        else:
            indices = _integer_row(lines[i])
            i += 1
        if not indices:
            continue
        # symmetry labels (may wrap), then the displacement rows
        while i < len(lines) and _SYMMETRY_ROW.match(lines[i].strip()):
            i += 1
        rows: list = []
        while i < len(lines) and _MODES_ROW.match(lines[i].strip()):
            cells = lines[i].split()
            rows.append([float(c) for c in cells[1:1 + len(indices)]])
            i += 1
        if rows:
            seen_block = True
            yield indices, rows


def normal_mode(text: str, mode: int) -> Optional[Tuple[float, ...]]:
    """Column ``mode`` of the last NORMAL MODES table, as ORCA prints it.

    The values are a mass-weighted, normalised direction -- dimensionless,
    not bohr and not Angstrom -- and are returned unscaled; a viewer that
    animates the mode multiplies them by its own display amplitude.

    ``mode`` is ORCA's own mode index (its numbering starts at 0, so the
    first imaginary mode of a frequency table printed as ``6: -512.40`` is
    index 6). The result holds ``3 * n_atoms`` values, ``dx1 dy1 dz1 dx2 ...``,
    in the atom order of the ``CARTESIAN COORDINATES`` block -- the order
    ``SpeciesRecord.xyz`` is written in. ``None`` when the mode is not in the
    table (no table at all, or a truncated one): an empty displacement is a
    fact about the output and is reported, never invented.
    """
    for indices, rows in _blocks(last_modes_table(text)):
        if mode not in indices:
            continue
        column = indices.index(mode)
        vector = [row[column] for row in rows if column < len(row)]
        if not vector:
            return None
        return tuple(vector)
    return None


def normal_modes_table(n_atoms: int, modes: Sequence[Sequence[float]],
                       *, columns: int = 6) -> str:
    """One ``NORMAL MODES`` table in the layout ORCA 6 prints, for fixtures.

    ``modes[i][a]`` is mode ``i``'s component ``a`` (``a * 3``, ``a * 3 + 1``,
    ``a * 3 + 2`` are x, y, z of atom ``a``), a dimensionless entry of the
    mass-weighted normalised vector. Per block of up to six modes: one row of
    mode indices, then ``3N`` rows, one per Cartesian component, each the
    component's index and one value per mode -- the layout
    :func:`normal_mode` reads back.
    """
    rows: list = []
    n_modes = len(modes)
    for start in range(0, n_modes, columns):
        block = modes[start:start + columns]
        # ORCA's widths: indices right-aligned in 11 columns after 8
        # spaces; a row is the component in 7, the first value in 15, the
        # rest in 11 (the same as the NORMAL MODES table it prints).
        rows.append(" " * 8 + "".join(f"{start + i:>11}"
                                      for i in range(len(block))) + "    ")
        for component in range(3 * n_atoms):
            cells = [f"{mode[component]:.6f}" for mode in block]
            rows.append(f"{component:>7}" + f"{cells[0]:>15}" + "".join(
                f"{cell:>11}" for cell in cells[1:]))
    return "\n".join(rows)


# ---------------------------------------------------------------------------
# the fixture writer
# ---------------------------------------------------------------------------

#: The first line of every synthetic fixture (LICENSE_GUARD.md, rule family
#: 2). A file carrying it is exempt from the ORCA-signature scan as a whole.
SYNTHETIC_MARKER = ("# SYNTHETIC test fixture written for DELFIN "
                    "-- not ORCA output")

_BANNER = """\
                                 *****************
                                 * O   R   C   A *
                                 *****************

                        Program Version 6.1.1  -  RELEASE   -
"""

_THERMO = """\
------------------
THERMOCHEMISTRY AT {temperature:g}K
------------------
Temperature                         ...    {temperature:>7.2f} K
Pressure                            ...      1.00 atm

--------------------------------------------------
INNER ENERGY
--------------------------------------------------
Electronic energy                    ...    {e_el:.8f} Eh
Zero point energy                    ...    {zpe:.8f} Eh

--------------------------------------------------
ENTHALPY
--------------------------------------------------
Total Enthalpy                       ...    {enthalpy:.8f} Eh

--------------------------------------------------
ENTROPY
--------------------------------------------------
{entropy_line}
Total entropy correction             ...    {entropy_term:.8f} Eh

--------------------------------------------------
GIBBS FREE ENERGY
--------------------------------------------------
Thermal Gibbs free energy correction ...    {gibbs_correction:.8f} Eh
Final Gibbs free energy         ...    {gibbs:.8f} Eh
"""


def orca_output(*, name: str = "job.inp",
                command: str = "! wB97X-D4 def2-SVP Opt Freq TightSCF",
                charge: int = 0,
                multiplicity: int = 1,
                atoms: Sequence[Tuple[str, float, float, float]] = (),
                frequencies: Sequence[float] = (),
                imaginary_index: Optional[int] = None,
                imag_mode: Sequence[float] = (),
                thermochemistry: Sequence[dict] = (),
                converged: Optional[bool] = True,
                terminated: bool = True,
                spe: Optional[float] = None,
                no_freq_table: bool = False,
                program: str = "ORCA") -> str:
    """A synthetic ORCA 6 output, written for a test and nothing else.

    Every number is the caller's; this function invents no energy. The
    sections are only the ones a reader in this package needs, in the layout
    real outputs use:

    * the ``INPUT FILE`` echo (``|  1> ! ...``, ``|  2> * xyz <q> <mult>``),
    * ``CARTESIAN COORDINATES (ANGSTROEM)``,
    * ``Total Charge`` / ``Multiplicity`` (ORCA's ``....`` leader),
    * the convergence banner (``THE OPTIMIZATION HAS CONVERGED``, or ORCA's
      gave-up line when ``converged=False``),
    * ``VIBRATIONAL FREQUENCIES``, with ``***imaginary mode***`` on
      ``imaginary_index`` (ORCA's own numbering, 0-based) and the
      ``NORMAL MODES`` table carrying ``imag_mode`` (flat dx1 dy1 dz1 dx2
      ..., in bohr, the atom order of ``atoms``) in that column,
    * one ``THERMOCHEMISTRY AT <T>K`` block per entry of ``thermochemistry``
      (``{"temperature_k": ..., "gibbs": ..., ...}``, in file order),
    * ``FINAL SINGLE POINT ENERGY`` and, unless ``terminated=False``,
      ``****ORCA TERMINATED NORMALLY****``.

    ``program="xtb"`` writes xtb's own bare layout instead: the total energy,
    the free energy line, ``$charge`` and the ``final structure:`` block --
    enough for the xtb branch of ``discover``, with no ORCA sections at all.
    """
    if program == "xtb":
        return _xtb_output(name=name, charge=charge, atoms=atoms,
                           frequencies=frequencies,
                           thermochemistry=thermochemistry,
                           terminated=terminated)

    lines = [SYNTHETIC_MARKER,
             "",
             _BANNER,
             "=" * 80,
             "                                 INPUT FILE",
             "=" * 80,
             f"NAME = {name}",
             f"|  1> {command}",
             f"|  2> * xyz {charge} {multiplicity}"]
    for element, x, y, z in atoms:
        lines.append(f"|  3> {element} {x:.6f} {y:.6f} {z:.6f}")
    lines.append("|  4> *")
    lines.append("")

    if converged is None:
        pass                      # an SP run prints no optimizer banner
    elif converged:
        lines.extend([
            "                               ************************",
            "                               * GEOMETRY OPTIMIZATION *",
            "                               ************************",
            "                    **** THE OPTIMIZATION HAS CONVERGED ****",
            "",
        ])
    else:
        lines.extend([
            "                    The optimization did not converge but reached "
            "the maximum number of optimization cycles.",
            "",
        ])

    lines.extend([
        "",
        "--------------------------",
        "CARTESIAN COORDINATES (ANGSTROEM)",
        "--------------------------",
    ])
    for element, x, y, z in atoms:
        lines.append(f"  {element:<2} {x:>15.9f} {y:>15.9f} {z:>15.9f}")
    lines.extend([
        "",
        f"Total Charge           Charge          ....    {charge}",
        f"Multiplicity          Mult            ....    {multiplicity}",
        "",
        f"Total Number of Atoms          ....    {len(atoms)}",
        "",
    ])

    if not no_freq_table:
        lines.extend(["---------------------------",
                      "VIBRATIONAL FREQUENCIES",
                      "---------------------------",
                      "",
                      "Scaling factor for frequencies =  1.000000000  "
                      "(already applied!)"])
        for index, nu in enumerate(frequencies):
            tag = ("  ***imaginary mode***"
                   if index == imaginary_index else "")
            lines.append(f"{index:>4}: {nu:>12.2f} cm**-1{tag}")
        lines.append("")
        if imag_mode:
            n_atoms = len(atoms)
            if len(imag_mode) != 3 * n_atoms:
                raise ValueError(
                    f"imag_mode has {len(imag_mode)} values for {n_atoms} "
                    f"atoms: a mode is 3 * n_atoms")
            by_index = {index: [0.0] * (3 * n_atoms)
                        for index in range(len(frequencies))}
            if imaginary_index is not None:
                by_index[imaginary_index] = list(imag_mode)
            table = normal_modes_table(
                n_atoms, [by_index[i] for i in sorted(by_index)])
            lines.extend(["------------", MODES_TABLE, "------------", "",
                          MODES_PREAMBLE, "", table, "", ""])

    for block in thermochemistry:
        fields = dict(block)
        # the public key is temperature_k (what SpeciesRecord and the route
        # call it); the template spells the two places ORCA prints it.
        fields.setdefault("temperature", fields["temperature_k"])
        fields.setdefault("gibbs_correction", -fields["entropy_term"])
        # the block must SAY which treatment it used: ORCA prints that line,
        # and a fixture without one would claim nothing, so a reader could
        # not tell qRRHO from RRHO. Refused here rather than defaulted.
        if "entropy_line" not in fields:
            raise ValueError(
                "thermochemistry block without 'entropy_line': a real ORCA "
                "block names its entropy treatment (QRRHO of S. Grimme, or "
                "the standard RRHO); the fixture must say which")
        lines.append(_THERMO.format(**fields))

    if thermochemistry:
        lines.append("")

    e_el = (thermochemistry[-1]["e_el"] if thermochemistry else spe)
    if e_el is not None:
        lines.extend([f"FINAL SINGLE POINT ENERGY      {e_el:>16.8f}", ""])
    if terminated:
        lines.append("                              "
                     "****ORCA TERMINATED NORMALLY****")
        lines.append("TOTAL RUN TIME: 0 days 0 hours 0 minutes 12 "
                     "seconds 345 msec")
    return "\n".join(lines) + "\n"


def _xtb_output(*, name, charge, atoms, frequencies, thermochemistry,
                terminated) -> str:
    """xtb's own output layout (``TOTAL ENERGY`` / ``TOTAL FREE ENERGY``)."""
    lines = [SYNTHETIC_MARKER,
             "",
             "         -------------------------------------------------",
             "         |                   xTB version 6.7.1           |",
             "         -------------------------------------------------",
             f"$charge {charge}",
             ""]
    if frequencies:
        lines.append("         :::::::::::::::::::::::::::::::::::::::::::::")
        lines.append(".  frequencies")
        for nu in frequencies:
            lines.append(f"   {nu:>10.4f}")
    if thermochemistry:
        block = thermochemistry[-1]
        lines.append(f"   TOTAL ENERGY      {block['e_el']:>16.8f} Eh")
        lines.append(f"   TOTAL FREE ENERGY  {block['gibbs']:>16.8f} Eh")
    lines.extend(["", " final structure:"])
    lines.append(f"{len(atoms)}")
    lines.append(name)
    for element, x, y, z in atoms:
        lines.append(f"{element} {x:.6f} {y:.6f} {z:.6f}")
    if terminated:
        lines.append("")
        lines.append("           normal end of the xtb program")
    return "\n".join(lines) + "\n"
