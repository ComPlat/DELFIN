"""What the climb says about what it reached, in the user's words.

Extracted from :mod:`climb` whole, with the sentences and the measurements
inside them moved along with the code.  These are the phrases the ladder and
the descent build their answers from -- how a Hessian's verdict is put into a
sentence (:func:`_named_landing`, :func:`_on_a_slope`, :func:`_why_not`), how
a held contact and the bonds it makes and breaks are named the way the viewer
numbers them (:func:`_contact`, :func:`_pair_named`, :func:`_bonds_said`), and
the small counts and pick-the-best-of-the-missed helpers around them.
:data:`GRADIENT_MAX` and :data:`GRADIENT_RMS` travel with :func:`_on_a_slope`,
which quotes both numbers in what it says.

:mod:`climb` re-exports every name here, so ``climb._why_not``,
``climb.GRADIENT_MAX`` and the rest keep working exactly as their callers and
tests already use them.
"""
from __future__ import annotations

from typing import Any, Dict, Optional, Sequence

import numpy as np

#: ORCA's ``TolMaxG`` and ``TolRMSG``, in Hartree per Bohr.  Converging on the


#: same numbers as the button next door means the two can be compared at all.


#: 3e-4 on the largest gradient component is also Baker's own and Gaussian's,


#: so it is the one number the field agrees on.
GRADIENT_MAX = 3.0e-4
GRADIENT_RMS = 1.0e-4


def _contact(symbols: Sequence[str], held: Optional[Sequence[int]]) -> str:
    """The pair the hand held, written the way the viewer numbers atoms.

    Zero-based, because that is what the ``#`` button draws on the atoms --
    ``addLabel(String(i))`` over ``selectedAtoms``, counting from nought -- and
    a sentence that numbers them differently from the picture is worse than
    one that does not number them at all.
    """
    if held is None:
        return 'the contact you dragged'
    one, two = int(held[0]), int(held[1])
    return f'{symbols[one]}{one}-{symbols[two]}{two}'


def _named_landing(shape: Optional[Dict[str, Any]]) -> str:
    """What a Hessian found, in a phrase that can be put inside a sentence."""
    if not shape:
        return 'what it reached could not be checked'
    if shape.get('still') is False:
        return _on_a_slope(shape, short=True)
    count = int(shape.get('count') or 0)
    modes = shape.get('modes') or []
    if count == 0:
        return 'it converged onto a minimum'
    if count == 1:
        return ('it converged onto a different saddle, at '
                f'{modes[0]:.0f} cm-1')
    return (f'it converged onto a saddle of order {count} ('
            + ', '.join(f'{one:.0f}' for one in modes[:3]) + ' cm-1)')


def _on_a_slope(shape: Dict[str, Any], short: bool = False) -> str:
    """A Hessian taken where nothing was standing still, said plainly.

    The modes are still computed and still reported -- they are what the walk
    was following, and hiding them would leave the user with nothing to read.
    What is not said is that they are the modes of a saddle or of a minimum,
    because at a point on a slope they are the modes of neither.

    *short* is for the second place in a sentence that has already said this
    once: the ladder prefixes every later line with why the first rung missed,
    so the long form twice over is one line saying one thing twice.
    """
    largest = shape.get('gmax')
    count = int(shape.get('count') or 0)
    modes = shape.get('modes') or []
    deepest = f'{modes[0]:.0f} cm-1' if count else ''
    if short:
        said = 'it too ran out of tries before anything stood still'
        if deepest:
            said += f', at {deepest}'
        if largest is not None:
            said += f' with the gradient still {largest:.1e}'
        return said
    said = ('it stopped where it had run out of tries rather than where the '
            'structure had stopped moving')
    if largest is not None:
        said += (f' -- the gradient there is still {largest:.1e} Hartree per '
                 f'Bohr against the {GRADIENT_MAX:.0e} it converges on')
    if count == 1:
        said += f', so the {deepest} there is not a saddle\'s'
    elif count:
        said += (', so the ' + ', '.join(f'{one:.0f}' for one in modes[:3])
                 + " cm-1 there are not a saddle's")
    else:
        said += ', so nothing there says it is a minimum'
    return said


def _why_not(shape: Dict[str, Any], contact: str,
             advise: bool = True) -> str:
    """Why the climb's answer was not taken, said in one sentence.

    *advise* is off when the ladder has rungs left to try: this sentence is
    prefixed to every later one, and advice inside it would be repeated
    against whatever the last rung ends up saying.
    """
    if shape.get('still') is False:
        return ('The climb did not converge: ' + _on_a_slope(shape) + '.'
                + (' Pressing again starts a fresh climb from where it got '
                   'to, with its tries counted from nought.' if advise
                   else ''))
    count = int(shape.get('count') or 0)
    modes = shape.get('modes') or []
    if count == 0:
        return ('The climb settled somewhere with no mode going the wrong '
                'way, so it is a minimum and not a transition state.')
    if count > 1:
        return (f'The climb settled on a saddle of order {count} ('
                + ', '.join(f'{one:.0f}' for one in modes[:3])
                + ' cm-1), and a transition state has exactly one mode going '
                  'the wrong way.')
    if shape.get('share') is None:
        return (f'The climb reached a saddle at {modes[0]:.0f} cm-1, but '
                'nothing named the contact you were dragging, so there is no '
                'way to tell whether it is the reaction you were pointing at.')
    return (f'The climb reached a saddle at {modes[0]:.0f} cm-1, but its '
            f'imaginary mode is only {shape["share"]:.2f} of the {contact} '
            'stretch -- it is a different reaction from the one you pointed '
            'at.')


def _closest(tried: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """Of the attempts that all missed, the one worth leaving on screen.

    A first-order saddle beats anything else even when it is the wrong
    reaction -- it is at least a structure the user can look at and move on
    from -- and the earliest attempt keeps a tie, because that is the one that
    was drawn while it walked.
    """
    def rank(got: Dict[str, Any]) -> int:
        return 1 if int((got.get('imaginary') or {}).get('count') or 0) == 1 \
            else 0

    best = tried[0]
    for got in tried[1:]:
        if got.get('xyz') and rank(got) > rank(best):
            best = got
    return best


def _pair_named(symbols: Sequence[str], pair: Sequence[int],
                angstrom: Any) -> str:
    """One bond, named the way the viewer numbers its atoms and measured.

    Zero-based, for the reason :func:`_contact` gives: the ``#`` button draws
    the index on the atom counting from nought, and a sentence that numbers
    them differently from the picture is worse than one that does not number
    them at all.
    """
    one, two = int(pair[0]), int(pair[1])
    rows = np.asarray(angstrom, dtype=float)
    apart = float(np.linalg.norm(rows[one] - rows[two]))
    return f'{symbols[one]}{one}-{symbols[two]}{two} at {apart:.2f} A'


def _bonds_said(symbols: Sequence[str], changed: Sequence[Sequence[int]],
                angstrom: Any, most: int = 3) -> str:
    """A list of bonds, as a phrase, with the long tail counted rather than
    printed."""
    listed = [_pair_named(symbols, pair, angstrom)
              for pair in list(changed)[:most]]
    rest = len(list(changed)) - len(listed)
    return ', '.join(listed) + (f' and {rest} more' if rest > 0 else '')


#: Small counts written out, because a sentence with a digit in the middle of


#: it reads as a measurement and these are not measurements.
_SPELT = ('no', 'one', 'two', 'three', 'four', 'five', 'six', 'seven',
          'eight', 'nine', 'ten')


def _many(count: int) -> str:
    """A small number in words, and a large one as itself."""
    return _SPELT[count] if 0 <= int(count) < len(_SPELT) else str(int(count))


def _pieces_said(count: int) -> str:
    """How many separate structures this is, as a phrase."""
    return 'one piece' if int(count) == 1 else f'{_many(count)} separate pieces'
