"""Reading what a finished xtb run says about warmth and wrong-way modes.

The thermo block of :func:`gfn_optimize.optimize_with_gfn` and the imaginary
modes beside it, moved here so the function that calls xtb stays readable:
this is the part that reads the run's own summary table, and it is one
question -- what did the Hessian pay for? -- with three answers, the free
energy, the enthalpy beside it and the modes that go the wrong way.
"""
from typing import Any, Dict, List, Optional, Tuple

import re

from . import normal_modes as _normal_modes

#: What xtb prints when it has been given a Hessian to work from.  The msRRHO
#: free energy at whatever temperature the $thermo block asked for.
_FREE_ENERGY_RE = re.compile(r'TOTAL FREE ENERGY\s+(-?\d+\.\d+)')
#: The rest of the same block, which was being thrown away.
#:
#: A Hessian is what a free energy costs, and once it has been paid for the
#: enthalpy and the zero-point energy are printed beside G in the same summary
#: -- reading three lines instead of one is free.  The entropy is not printed
#: as a total anywhere useful (xtb writes it per contribution, in cal/K/mol,
#: in a table whose columns move), so it is taken as ``T*S = H - G``: measured
#: on a methane at 298.15 K, H - G is 0.021114216337 Eh against the
#: 0.211142E-01 the table prints for T*S -- the same number to every digit
#: xtb gives.
_ENTHALPY_RE = re.compile(r'TOTAL ENTHALPY\s+(-?\d+\.\d+)')
_ZPE_RE = re.compile(r'zero point energy\s+(-?\d+\.\d+)')
#: How many modes go the wrong way, which is what says whether a structure is
#: a minimum, a transition state, or neither.  xtb counts them itself, against
#: a cutoff of its own, so this is read rather than worked out again.
#:
#: The cutoff is printed beside the count and is -20 cm-1 in 6.7.1, so a mode
#: at -11 is listed among the frequencies and not among the imaginary ones.
#: That is why both are handed on: the count is the engine's own answer, and
#: the modes are what it was counting.
_IMAGINARY_RE = re.compile(r'#\s*imaginary freq\.\s+(\d+)')
_EIGVAL_RE = re.compile(r'eigval\s*:\s*(.+)')
#: What xtb itself decided about symmetry for the thermo, from the SETUP table
#: of its "Thermodynamic Functions" block (xtb 6.7.1)::
#:
#:     :  linear?                             false      :
#:     :  symmetry                              c2v      :
#:     :  rotational number                       2      :
#:
#: The rotational number is the sigma in q(rot); the symmetry label is xtb's
#: three-letter Schoenflies spelling ('c2v', 'cin' for C-inf-v, 'din' for
#: D-inf-h).  Neither is in the summary block the free energy is read from.
_SYMMETRY_RE = re.compile(r':\s*symmetry\s+(\S+)\s*:')
_ROTATIONAL_NUMBER_RE = re.compile(r':\s*rotational number\s+(\d+)\s*:')
_LINEAR_RE = re.compile(r':\s*linear\?\s+(true|false)\s*:')

#: A real mode under this many wavenumbers is flat to the point of being
#: trivia rather than structure; see :func:`lowest_real_modes`.
_TRIVIAL_MODE = 0.005


def lowest_real_modes(output: Any, most: int = 4) -> List[float]:
    """The softest genuine vibrations of the last Hessian in *output*.

    The last one, because a run that took several -- a saddle search
    recalculates as it goes -- has left the geometries the earlier ones
    describe.

    Real rather than imaginary, because how flat a stationary point is in its
    remaining directions is a separate question from how many of them go the
    wrong way, and one that published searches ask: AutoMeKin, with its
    default ``tight_ts``, refuses a transition state when the two lowest real
    frequencies sum to less than 10 cm-1.  A structure that flat is on the
    edge of being a saddle point of higher order, and the number that says so
    is here rather than among the imaginary modes.
    """
    text = str(output or '')
    block = text.split('projected vibrational frequencies')[-1]
    seen: List[float] = []
    for row in _EIGVAL_RE.finditer(block):
        for word in row.group(1).split():
            try:
                seen.append(float(word))
            except ValueError:
                pass
        # The list is printed lowest first, so the soft end is at the front
        # and a big molecule's three hundred modes need not all be read.
        if len(seen) > 200:
            break
    return sorted(one for one in seen if one > _TRIVIAL_MODE)[:max(0, int(most))]


def xtb_group_name(raw: Any) -> Optional[str]:
    """xtb's thermo label in the spelling :mod:`point_group` answers in.

    'c2v' -> 'C2v', 'td' -> 'Td', 'cin' -> 'C-inf-v', 'din' -> 'D-inf-h';
    None for an empty label.
    """
    text = str(raw or '').strip().lower()
    if not text:
        return None
    if text in ('cin', 'cinfv'):
        return 'C-inf-v'
    if text in ('din', 'dinfh'):
        return 'D-inf-h'
    return text[0].upper() + text[1:]


def xtb_symmetry(output: Any) -> Dict[str, Any]:
    """``{'xtb_group', 'xtb_sigma', 'xtb_linear'}`` from the run's thermo
    SETUP table; each None when the run did not print it.  The last table,
    because a run that optimises first prints thermo for the final geometry.
    """
    text = str(output or '')

    def last(pattern):
        found = None
        for one in pattern.finditer(text):
            found = one.group(1)
        return found

    sigma = last(_ROTATIONAL_NUMBER_RE)
    linear = last(_LINEAR_RE)
    return {'xtb_group': xtb_group_name(last(_SYMMETRY_RE)),
            'xtb_sigma': int(sigma) if sigma is not None else None,
            'xtb_linear': None if linear is None else linear == 'true'}


def read_thermo(output: str, thermo_kelvin: float, folder: Any = None) -> Tuple[
        Optional[float], Optional[Dict[str, Any]], Optional[Dict[str, Any]]]:
    """Read free energy, thermochemistry and imaginary modes from *output*.

    Returns ``(free, thermo, wrong_way)``; each is None when the run did not
    print what it needs.  ``thermo_kelvin`` is the temperature the caller
    wants the entropy at, carried through as ``kelvin`` in the ``thermo``
    dict it produces.

    *folder*, where given, is the run's scratch folder: every normal mode and
    its IR intensity are read from the files the Hessian left there
    (:func:`normal_modes.read_folder`) into ``thermo['vibrations']``, before
    the folder is thrown away -- they are what the Hessian was paid for too.
    """
    free = None
    wrong_way = None
    thermo = None
    told = _FREE_ENERGY_RE.search(output)
    if told:
        try:
            free = float(told.group(1))
        except ValueError:
            free = None
    # And the rest of what the Hessian paid for.  H and the
    # zero-point energy are printed in the same block as G and were
    # being read past; T*S is the difference of the two totals, which
    # is what it is by definition and what xtb's own table agrees
    # with to every digit it prints.
    told_enthalpy = _ENTHALPY_RE.search(output)
    told_zpe = _ZPE_RE.search(output)
    enthalpy = zpe = None
    try:
        enthalpy = float(told_enthalpy.group(1)) if told_enthalpy else None
    except ValueError:
        enthalpy = None
    try:
        zpe = float(told_zpe.group(1)) if told_zpe else None
    except ValueError:
        zpe = None
    if free is not None or enthalpy is not None or zpe is not None:
        warmth = float(thermo_kelvin) if thermo_kelvin else 0.0
        ts = (enthalpy - free
              if (enthalpy is not None and free is not None) else None)
        thermo = {
            'kelvin': warmth,
            'free_energy': free,
            'enthalpy': enthalpy,
            'zpe': zpe,
            'ts': ts,
            # In Hartree per Kelvin, so every energy this module hands
            # back is in one unit and whoever shows it decides what a
            # chemist reads.
            'entropy': (ts / warmth if (ts is not None and warmth > 0)
                        else None),
            # The point group, sigma and linearity xtb used for this G, so
            # the free-energy line can name them and check them against the
            # geometry (point_group.point_group).
            **xtb_symmetry(output),
        }
        vibrations = _normal_modes.read_folder(folder) if folder else None
        if vibrations is not None:
            thermo['vibrations'] = vibrations
    counted = _IMAGINARY_RE.search(output)
    if counted:
        # And the modes themselves, most negative first: "one
        # imaginary frequency" is what a transition state has, and
        # *which* one is what says it is the right transition state.
        seen = []
        for row in _EIGVAL_RE.finditer(output):
            for word in row.group(1).split():
                try:
                    seen.append(float(word))
                except ValueError:
                    pass
        # Distinct values: xtb prints the list more than once, and
        # the same mode twice reads as two of them.  How many there
        # are is xtb's own count against its own cutoff, and is not
        # worked out again here.
        wrong_way = {
            'count': int(counted.group(1)),
            'modes': sorted({one for one in seen if one < -5.0})[:4],
            # And the softest real ones, which say how flat what is
            # left is.  One imaginary mode makes a transition state
            # only if the directions around it are directions; a
            # stationary point with a real mode of a few wavenumbers
            # is on the edge of being a saddle of higher order, and
            # published searches refuse it for that reason.
            'real': lowest_real_modes(output),
        }
    return free, thermo, wrong_way
