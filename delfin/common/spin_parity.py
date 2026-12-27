"""Which multiplicities and broken-symmetry pairs an electron count allows.

One home for the parity law the CONTROL checks, the manual redox jobs and
the OCCUPIER sequence check share:

* N electrons with multiplicity M = 2S+1 need N - (M-1) paired electrons, so
  M is odd exactly when N is even (and M >= 1).
* ``BrokenSym NA,NB`` converges the high-spin state with NA+NB unpaired
  electrons and flips it to the broken-symmetry state of multiplicity
  |NA-NB|+1 (ORCA 6.1.1 manual, 5.27): NA+NB must have the parity of N,
  |NA-NB|+1 is the multiplicity, and site A carries the larger number.

The redox states of a CONTROL file sit at ``charge + delta``: multiplicity_0
at delta 0, multiplicity_oxN at +N, multiplicity_redN at -N, so the state of
key K has N_q = N_0 - (charge + delta) electrons, N_0 being the sum of the
atomic numbers of the structure.

Nothing here changes a value. A multiplicity that does not fit is reported
with its allowed neighbours, never replaced.
"""

from __future__ import annotations

import re
from typing import Any, List, Mapping, Optional, Tuple

#: (multiplicity key, BrokenSym key, charge delta) of every redox state a
#: CONTROL file can describe.
REDOX_STATE_KEYS: Tuple[Tuple[str, str, int], ...] = (
    ("multiplicity_0", "BrokenSym_0", 0),
    ("multiplicity_ox1", "BrokenSym_ox1", 1),
    ("multiplicity_ox2", "BrokenSym_ox2", 2),
    ("multiplicity_ox3", "BrokenSym_ox3", 3),
    ("multiplicity_red1", "BrokenSym_red1", -1),
    ("multiplicity_red2", "BrokenSym_red2", -2),
    ("multiplicity_red3", "BrokenSym_red3", -3),
)

_BS_PAIR = re.compile(
    r"\s*(?:%scf\s+)?(?:brokensym\s+)?(\d+)\s*,\s*(\d+)(?:\s+end)?\s*", re.IGNORECASE)


def parity_default_multiplicity(electrons: int) -> int:
    """The lowest multiplicity ``electrons`` allows: 1 when even, 2 when odd."""
    return 1 if int(electrons) % 2 == 0 else 2


def multiplicity_fits_electrons(multiplicity: int, electrons: int) -> bool:
    """Whether ``electrons`` can have ``multiplicity`` (M >= 1, M odd <=> N even)."""
    return multiplicity >= 1 and (multiplicity % 2 == 1) == (electrons % 2 == 0)


def multiplicity_neighbours(multiplicity: int, electrons: int) -> List[int]:
    """The allowed multiplicities next to a misfit one: M-1 (when >= 1) and M+1."""
    if multiplicity < 1:
        low = parity_default_multiplicity(electrons)
        return [low, low + 2]
    return [m for m in (multiplicity - 1, multiplicity + 1) if m >= 1]


def broken_symmetry_misfits(na: int, nb: int, multiplicity: Optional[int],
                            electron_parity: Optional[str]) -> List[str]:
    """The rules ``BrokenSym na,nb`` breaks, by name.

    ``"parity"``: NA+NB does not have the parity of the electron count
    (``electron_parity`` "even"/"odd"; ORCA stops such a run).
    ``"multiplicity"``: |NA-NB|+1 is not ``multiplicity`` (checked only when
    the parity holds and a multiplicity is given). ``"order"``: NA < NB.
    """
    misfits: List[str] = []
    if electron_parity in ("even", "odd") and (
            ((na + nb) % 2 == 0) != (electron_parity == "even")):
        misfits.append("parity")
    elif multiplicity is not None and abs(na - nb) + 1 != multiplicity:
        misfits.append("multiplicity")
    if na < nb:
        misfits.append("order")
    return misfits


def parse_broken_sym_pair(value: Any) -> Optional[Tuple[int, int]]:
    """``(NA, NB)`` of a BrokenSym value ("3,1", "BrokenSym 3,1", "%scf BrokenSym 3,1 end").

    The CONTROL parser reads ``1,1`` as the list ``['1', '1']`` and the
    validator keeps its text, so that spelling counts as the pair too. None
    for an empty value or any other text (a raw ORCA block is passed through
    by the manual jobs unchecked).
    """
    if isinstance(value, (list, tuple)) and len(value) == 2:
        value = f"{value[0]},{value[1]}"
    text = str(value or "")
    listed = re.fullmatch(r"\s*\[\s*'?(\d+)'?\s*,\s*'?(\d+)'?\s*\]\s*", text)
    if listed:
        return int(listed.group(1)), int(listed.group(2))
    match = _BS_PAIR.fullmatch(text)
    if match is None:
        return None
    return int(match.group(1)), int(match.group(2))


def _whole_number(value: Any) -> Optional[int]:
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, int):
        return value
    text = str(value).strip()
    if not re.fullmatch(r"[+-]?\d+", text):
        return None
    return int(text)


def _parity_word(number: int) -> str:
    return "even" if number % 2 == 0 else "odd"


def multiplicity_parity_error(key: str, multiplicity: int, charge: int,
                              electrons: int) -> str:
    """The error for ``key=multiplicity`` at ``charge`` with ``electrons``, naming the neighbours."""
    allowed = " or ".join(str(m) for m in multiplicity_neighbours(multiplicity, electrons))
    if multiplicity < 1:
        why = "is not a multiplicity (2S+1 is at least 1)"
    else:
        why = (f"is impossible: charge {charge:+d} leaves {electrons} electrons "
               f"({_parity_word(electrons)}), which cannot have multiplicity {multiplicity}")
    return (f"{key}={multiplicity} {why}. Use {allowed} "
            f"(DELFIN never changes a multiplicity you set)")


def redox_parity_errors(config: Mapping[str, Any],
                        neutral_electrons: Optional[int]) -> List[str]:
    """Errors for the set multiplicity_0/oxN/redN (and BrokenSym_* without one) that misfit the electrons.

    ``neutral_electrons`` is the sum of the atomic numbers of the structure;
    without it, or without a whole-number charge, nothing is said (the run
    checks again where DELFIN counts the electrons itself, cli.py).
    """
    charge = _whole_number(config.get("charge"))
    if charge is None or neutral_electrons is None or int(neutral_electrons) <= 0:
        return []
    errors: List[str] = []
    for mult_key, bs_key, delta in REDOX_STATE_KEYS:
        state_charge = charge + delta
        electrons = int(neutral_electrons) - state_charge
        mult = _whole_number(config.get(mult_key))
        if mult is not None:
            if not multiplicity_fits_electrons(mult, electrons):
                errors.append(multiplicity_parity_error(mult_key, mult, state_charge, electrons))
            continue
        pair = parse_broken_sym_pair(config.get(bs_key))
        if pair and "parity" in broken_symmetry_misfits(*pair, None, _parity_word(electrons)):
            na, nb = pair
            errors.append(
                f"{bs_key}={na},{nb} is impossible: BrokenSym {na},{nb} has {na + nb} "
                f"unpaired electrons and charge {state_charge:+d} leaves {electrons} "
                f"electrons ({_parity_word(electrons)}), ORCA stops such a run")
    return errors


def redox_broken_sym_findings(config: Mapping[str, Any]) -> Tuple[List[str], List[str]]:
    """(errors, warnings) for set BrokenSym_* keys against their multiplicity, no electrons needed.

    Error: the pair and the set multiplicity disagree in parity, so one of
    them misfits the electron count and ORCA stops the run. Warnings: the
    pair is a state of another multiplicity than the one set (|NA-NB|+1),
    or site A carries the smaller number.
    """
    errors: List[str] = []
    warnings: List[str] = []
    for mult_key, bs_key, _delta in REDOX_STATE_KEYS:
        pair = parse_broken_sym_pair(config.get(bs_key))
        if pair is None:
            continue
        na, nb = pair
        mult = _whole_number(config.get(mult_key))
        parity = _parity_word(mult - 1) if mult is not None and mult >= 1 else None
        misfits = broken_symmetry_misfits(na, nb, mult if parity else None, parity)
        if "parity" in misfits:
            errors.append(
                f"{bs_key}={na},{nb} and {mult_key}={mult} cannot both hold: BrokenSym "
                f"{na},{nb} has {na + nb} unpaired electrons and needs an "
                f"{_parity_word(na + nb)} electron count, multiplicity {mult} needs an "
                f"{parity} one, so ORCA stops the run")
        if "multiplicity" in misfits:
            warnings.append(
                f"{bs_key}={na},{nb} is a broken-symmetry state of multiplicity "
                f"{abs(na - nb) + 1} (|NA-NB|+1, ORCA 6.1.1 manual 5.27), "
                f"{mult_key}={mult} names another one")
        if "order" in misfits:
            warnings.append(
                f"{bs_key}={na},{nb}: ORCA wants site A to carry the larger number "
                f"(BrokenSym {nb},{na})")
    return errors, warnings


__all__ = [
    "REDOX_STATE_KEYS",
    "broken_symmetry_misfits",
    "multiplicity_fits_electrons",
    "multiplicity_neighbours",
    "multiplicity_parity_error",
    "parity_default_multiplicity",
    "parse_broken_sym_pair",
    "redox_broken_sym_findings",
    "redox_parity_errors",
]
