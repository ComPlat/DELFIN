"""Which presses read the temperature, so T/K is on screen exactly then.

One temperature box serves every press that computes at a temperature: the
thermal budget's ceiling, "What is it?" (its free energy, enthalpy and T*S),
a scan priced with G (three Hessians at that temperature), the free-energy
line a band or a path adds under a saddle it checked, and the walk's barrier
against the thermal ceiling.  It used to be shown only
with the budget switched on under a force hand, so the other three read a
number nobody could see or change.  The rule now: the box is on screen
whenever a press that reads it is offered, while a walk, chain or band that
reads it is running (it is read when the run gets there, so it has to be
seen and can be changed meanwhile), or a result computed with it is on
screen, and its tooltip names which.
"""
from __future__ import annotations

from typing import Any, Dict, List

from . import gfn_optimize as _gfn

#: How far an atom may have moved and still be the priced structure, in A.
_SAME = 1e-4

#: The running flags of the presses that read the box on the way: the walk
#: (its barrier against the thermal ceiling), the chain and the band (the
#: free-energy line under a checked saddle), "What is it?" (its G, H and
#: T*S), and MD (its bath follows a change of T while it runs).
RUNNING = ('path_run', 'chain_run', 'band_run', 'shape_run', 'imd_run',
           'imdcheck_run')

#: What a priced structure was priced by, when the caller names nothing.
_SADDLE_PRICE = 'the free energy under the saddle on screen'


def running(state: Dict[str, Any]) -> bool:
    """Whether a press that reads the temperature is running now."""
    return any(state.get(key) for key in RUNNING)


def note_priced(state: Dict[str, Any], xyz: str, priced: Any,
                by: str = _SADDLE_PRICE) -> None:
    """Remember that the structure *xyz* was priced at the box's temperature
    (*priced* is the free-energy lines; none means nothing read it), and
    *by* what, for the box's tooltip."""
    if priced and xyz:
        state['temperature_priced'] = xyz
        state['temperature_priced_by'] = by
    else:
        state.pop('temperature_priced', None)
        state.pop('temperature_priced_by', None)


def priced_here(state: Dict[str, Any], here: str) -> bool:
    """Whether the structure on screen carries a free energy at that T."""
    xyz = state.get('temperature_priced')
    if not xyz or not here:
        return False
    if len(_gfn.atom_lines(xyz)) != len(_gfn.atom_lines(here)):
        return False
    return _gfn.largest_shift(xyz, here) <= _SAME


def priced_by(state: Dict[str, Any], here: str) -> str:
    """What priced the structure on screen at that T; '' when nothing did."""
    if not priced_here(state, here):
        return ''
    return str(state.get('temperature_priced_by') or _SADDLE_PRICE)


def _shown(widget: Any) -> bool:
    return getattr(widget.layout, 'display', '') != 'none'


def readers(*, budget: Any, price: Any, scan_offered: bool,
            priced: Any, running: bool = False,
            md_offered: bool = False) -> List[str]:
    """The names of what reads the temperature now, in toolbar order.

    *budget* is the Thermal switch, *price* the scan's E/G box;
    *scan_offered* whether a scan can be run, and *priced* whether (or, as a
    string, by what) the structure on screen carries a free energy at T;
    *running* whether a walk, chain, band or "What is it?" that reads it
    runs; *md_offered* whether the MD toggle is on the row (MD always starts
    at T, so T has to be set before it is pressed).  Any other press that
    merely could read T is not counted: a box nothing on screen uses is a control that does nothing, so a press run without
    it reads the default and its result line names the temperature, after
    which the box is on screen to change and press again.
    """
    names = []
    if _shown(budget) and budget.value:
        names.append('the thermal budget')
    if scan_offered and str(price.value) == 'G':
        names.append('the scan priced with G')
    if md_offered:
        names.append('MD')
    if priced:
        names.append(priced if isinstance(priced, str) else _SADDLE_PRICE)
    if running:
        names.append('the calculation that is running')
    return names


def show(widget: Any, names: List[str]) -> None:
    """The box on screen exactly when something reads it, saying what."""
    widget.layout.display = '' if names else 'none'
    widget.tooltip = ('Temperature in kelvin, read by '
                      + ', '.join(names) + '.') if names else None
