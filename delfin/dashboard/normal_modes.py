"""Normal modes and the infrared spectrum, read from what ``xtb --hess`` writes.

A Hessian run of xtb leaves two files beside its output that the editor used to
throw away with the scratch folder: ``g98.out``, a table in the g98 format of
every vibration (frequency, reduced mass, IR intensity and the Cartesian
displacement of every atom), and ``vibspectrum``, the same frequencies with
the IR intensities to more digits.  The intensities are xtb's own: the
derivative of the dipole moment along each normal coordinate, taken during the
same finite-difference Hessian, in km/mol.

Everything here is arithmetic on those numbers and nothing is recomputed: the
frequencies are harmonic and unscaled, exactly as xtb printed them, and an
imaginary mode is kept as the negative number xtb writes for it.  The line
shape drawn over the sticks is a sum of Lorentzians of one width; it is a way
of looking at the sticks, not a measured band shape, and the caption says so.

Checked against ORCA's own numerical frequencies on the same xtb Hamiltonian
and against an independent reading of the same files; the protocol and its
pass criteria were written down before the numbers were looked at.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

#: Full width at half maximum of the drawn line shape, in cm-1.  A common
#: choice for a gas-phase picture of a harmonic spectrum; it decides how bands
#: merge on screen and nothing else.
FWHM = 20.0

#: Above this many wavenumbers the axis does not need to reach unless a mode
#: is there: every fundamental of a molecule without an X-H stretch beyond
#: 4000 cm-1 fits under it.
AXIS_TOP = 4000.0


def _floats(words: Sequence[str]) -> Optional[List[float]]:
    try:
        return [float(one) for one in words]
    except ValueError:
        return None


def read_g98(text: str) -> Optional[Dict[str, Any]]:
    """Every vibration in a ``g98.out`` written by xtb, or None.

    ``{'cm', 'ir', 'reduced_mass', 'ways', 'numbers', 'angstrom'}``: the
    frequencies in cm-1 as printed (negative for an imaginary mode), the IR
    intensities in km/mol, one list of per-atom ``[dx, dy, dz]`` per mode, and
    the atomic numbers and coordinates of the "Standard orientation" table the
    displacements are given in.
    """
    lines = str(text or '').splitlines()
    numbers: List[int] = []
    angstrom: List[List[float]] = []
    cm: List[float] = []
    ir: List[float] = []
    reduced: List[float] = []
    ways: List[List[List[float]]] = []
    n = 0
    while n < len(lines):
        line = lines[n]
        if 'Standard orientation' in line:
            numbers, angstrom = [], []
            dashes = 0
            n += 1
            while n < len(lines) and dashes < 3:
                row = lines[n]
                if row.strip().startswith('---'):
                    dashes += 1
                elif dashes == 2:
                    words = row.split()
                    values = _floats(words[3:6]) if len(words) >= 6 else None
                    if values is not None:
                        numbers.append(int(words[1]))
                        angstrom.append(values)
                n += 1
            continue
        stripped = line.strip()
        if stripped.startswith('Frequencies --'):
            block = _floats(stripped.split('--', 1)[1].split()) or []
            width = len(block)
            cm.extend(block)
            ir_block = [0.0] * width
            mass_block = [0.0] * width
            columns: List[List[List[float]]] = [[] for _ in range(width)]
            n += 1
            while n < len(lines):
                row = lines[n].strip()
                if row.startswith('IR Inten'):
                    ir_block = _floats(row.split('--', 1)[1].split()) or ir_block
                elif row.startswith('Red. masses'):
                    mass_block = (_floats(row.split('--', 1)[1].split())
                                  or mass_block)
                elif row.startswith('Atom'):
                    n += 1
                    while n < len(lines):
                        words = lines[n].split()
                        values = (_floats(words[2:]) if len(words)
                                  == 2 + 3 * width else None)
                        if values is None or not words[0].isdigit():
                            break
                        for k in range(width):
                            columns[k].append(values[3 * k:3 * k + 3])
                        n += 1
                    break
                elif not row or row[0].isdigit() and '--' not in row:
                    # The mode numbers of the next block, before its own
                    # "Frequencies" line: this block had no displacements.
                    break
                n += 1
            ir.extend(ir_block)
            reduced.extend(mass_block)
            ways.extend(columns)
            continue
        n += 1
    if not cm:
        return None
    return {'cm': cm, 'ir': ir, 'reduced_mass': reduced, 'ways': ways,
            'numbers': numbers, 'angstrom': angstrom}


def read_vibspectrum(text: str) -> Optional[Dict[str, Any]]:
    """The ``$vibrational spectrum`` block of xtb, or None.

    All ``3N`` rows, the six (five) translations and rotations included as
    the exact zeros xtb writes for them: ``{'cm', 'ir'}``.
    """
    cm: List[float] = []
    ir: List[float] = []
    inside = False
    for line in str(text or '').splitlines():
        stripped = line.strip()
        if stripped.startswith('$vibrational'):
            inside = True
            continue
        if stripped.startswith('$end'):
            break
        if not inside or not stripped or stripped.startswith('#'):
            continue
        words = stripped.split()
        values = []
        for word in words[1:]:
            try:
                values.append(float(word))
            except ValueError:
                continue
        if len(values) >= 2:
            cm.append(values[0])
            ir.append(values[1])
    return {'cm': cm, 'ir': ir} if cm else None


def read_folder(folder: Any) -> Optional[Dict[str, Any]]:
    """What an xtb Hessian run in *folder* says about its vibrations.

    From ``g98.out`` where it is there, because it carries the shapes as well
    as the numbers; from ``vibspectrum`` otherwise, without shapes, leaving
    out the translations and rotations it lists as exact zeros.  None when
    the run wrote neither.
    """
    where = Path(folder)
    got = None
    try:
        made = where / 'g98.out'
        if made.is_file():
            got = read_g98(made.read_text(encoding='utf-8', errors='replace'))
            if got is not None:
                got['source'] = 'g98.out'
        if got is None and (where / 'vibspectrum').is_file():
            told = read_vibspectrum((where / 'vibspectrum').read_text(
                encoding='utf-8', errors='replace'))
            if told is not None:
                kept = [(c, i) for c, i in zip(told['cm'], told['ir'])
                        if c != 0.0]
                got = {'cm': [c for c, _ in kept], 'ir': [i for _, i in kept],
                       'ways': None, 'numbers': [], 'angstrom': [],
                       'reduced_mass': [], 'source': 'vibspectrum'}
    except OSError:
        return None
    return got


def imaginary(cm: Sequence[float]) -> List[int]:
    """The modes xtb wrote as imaginary: its negative frequencies."""
    return [n for n, one in enumerate(cm) if float(one) < 0.0]


def mode_options(vib: Dict[str, Any]) -> List[tuple]:
    """``(label, index)`` for every mode, softest first, imaginary named."""
    out = []
    ir = list(vib.get('ir') or [])
    for n, one in enumerate(vib.get('cm') or []):
        strength = float(ir[n]) if n < len(ir) else 0.0
        if float(one) < 0.0:
            label = f'{n + 1}: {float(one):.1f} cm-1 imaginary'
        else:
            label = f'{n + 1}: {float(one):.1f} cm-1, {strength:.1f} km/mol'
        out.append((label, n))
    return out


def broadened(cm: Sequence[float], ir: Sequence[float], grid: Sequence[float],
              fwhm: float = FWHM) -> List[float]:
    """A sum of area-normalised Lorentzians, one per real mode, on *grid*.

    In km/mol per cm-1: each band integrates to its own intensity.
    Imaginary modes are left out -- a negative curvature is not an
    absorption.
    """
    gamma = max(1e-6, float(fwhm) / 2.0)
    bands = [(float(c), float(i)) for c, i in zip(cm, ir) if float(c) > 0.0]
    out = []
    for x in grid:
        total = 0.0
        for centre, strength in bands:
            total += strength * gamma / (math.pi * ((x - centre) ** 2 + gamma ** 2))
        out.append(total)
    return out


def axis_top(cm: Sequence[float]) -> float:
    """Where the wavenumber axis ends: :data:`AXIS_TOP`, or the next 500
    above the highest mode plus a band's room."""
    highest = max([float(one) for one in cm] or [0.0])
    return max(AXIS_TOP, 500.0 * math.ceil((highest + 200.0) / 500.0))


def spectrum_svg(vib: Dict[str, Any], chosen: Optional[int] = None,
                 fwhm: float = FWHM, width: int = 640,
                 height: int = 200) -> str:
    """The spectrum as an inline SVG: sticks, the broadened curve, axes.

    Wavenumber falls from left to right, the way an IR spectrum is read.
    Sticks are drawn relative to the strongest; the curve relative to its own
    maximum -- both are said in the caption rather than left to be guessed.
    The chosen mode's stick is drawn in another colour.
    """
    cm = [float(one) for one in vib.get('cm') or []]
    ir = [float(one) for one in vib.get('ir') or []] + [0.0] * len(cm)
    left, right, top, bottom = 48, 12, 10, 34
    inner_w, inner_h = width - left - right, height - top - bottom
    hi = axis_top(cm)

    def x_of(nu: float) -> float:
        return left + (hi - nu) / hi * inner_w

    def y_of(fraction: float) -> float:
        return top + inner_h * (1.0 - fraction)

    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
             f'height="{height}" viewBox="0 0 {width} {height}" '
             'style="font:11px sans-serif">',
             f'<rect x="{left}" y="{top}" width="{inner_w}" height="{inner_h}" '
             'fill="none" stroke="#888"/>']
    for tick in range(0, int(hi) + 1, 500):
        x = x_of(float(tick))
        parts.append(f'<line x1="{x:.1f}" y1="{top + inner_h}" x2="{x:.1f}" '
                     f'y2="{top + inner_h + 4}" stroke="#888"/>')
        parts.append(f'<text x="{x:.1f}" y="{top + inner_h + 15}" '
                     f'text-anchor="middle">{tick}</text>')
    parts.append(f'<text x="{left + inner_w / 2:.1f}" y="{height - 4}" '
                 'text-anchor="middle">wavenumber / cm-1 (harmonic, unscaled)'
                 '</text>')
    parts.append(f'<text x="12" y="{top + inner_h / 2:.1f}" '
                 'text-anchor="middle" transform="rotate(-90 12 '
                 f'{top + inner_h / 2:.1f})">relative intensity</text>')
    strongest = max([ir[n] for n, c in enumerate(cm) if c > 0.0] or [0.0])
    if strongest > 0.0:
        grid = [hi * k / 600.0 for k in range(601)]
        curve = broadened(cm, ir[:len(cm)], grid, fwhm)
        peak = max(curve) or 1.0
        points = ' '.join(f'{x_of(x):.1f},{y_of(v / peak):.1f}'
                          for x, v in zip(grid, curve))
        parts.append(f'<polyline points="{points}" fill="none" '
                     'stroke="#3b6fb6" stroke-width="1.2"/>')
        for n, c in enumerate(cm):
            if c <= 0.0:
                continue
            colour, thick = (('#d62728', 2.4) if n == chosen
                             else ('#222', 1.2))
            parts.append(f'<line x1="{x_of(c):.1f}" y1="{y_of(0):.1f}" '
                         f'x2="{x_of(c):.1f}" '
                         f'y2="{y_of(ir[n] / strongest):.1f}" '
                         f'stroke="{colour}" stroke-width="{thick}"/>')
    if chosen is not None and 0 <= chosen < len(cm) and cm[chosen] > 0.0 and (
            strongest <= 0.0 or ir[chosen] <= 0.0):
        # A mode with no intensity still has a place on the axis.
        parts.append(f'<line x1="{x_of(cm[chosen]):.1f}" y1="{top}" '
                     f'x2="{x_of(cm[chosen]):.1f}" y2="{top + inner_h}" '
                     'stroke="#d62728" stroke-dasharray="3,3"/>')
    parts.append('</svg>')
    return ''.join(parts)


def caption(vib: Dict[str, Any], method: str = '', solvent: str = '',
            fwhm: float = FWHM) -> str:
    """What the picture is, in one paragraph: method, units, line shape,
    what is left out, and that no temperature is in it."""
    cm = [float(one) for one in vib.get('cm') or []]
    ir = [float(one) for one in vib.get('ir') or []]
    real = [n for n, one in enumerate(cm) if one > 0.0]
    strongest = max([ir[n] for n in real if n < len(ir)] or [0.0])
    wrong = imaginary(cm)
    said = [f'{len(cm)} normal modes from the {method or "xtb"} Hessian, '
            + (f'with {solvent} as implicit solvent' if solvent
               else 'in the gas phase')
            + '. Frequencies are harmonic and unscaled, in cm-1.']
    if strongest > 0.0:
        said.append('Sticks: IR intensities from xtb\'s dipole derivatives, '
                    f'relative to the strongest ({strongest:.1f} km/mol). '
                    f'Curve: Lorentzians of FWHM {fwhm:.0f} cm-1, each with '
                    'the area of its stick, scaled to its own maximum.')
    else:
        said.append('xtb reported no IR intensity for any mode, so only the '
                    'positions can be shown.')
    if wrong:
        listed = ', '.join(f'{cm[n]:.1f}' for n in wrong)
        said.append(f'{len(wrong)} imaginary mode(s) ({listed} cm-1, written '
                    'negative) are listed and can be animated but are not in '
                    'the spectrum: a negative curvature is not an absorption.')
    said.append('No temperature enters a harmonic spectrum; the temperature '
                'on the row is for the free energy only.')
    return ' '.join(said)
