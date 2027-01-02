"""Which multiplicities and broken-symmetry pairs an electron count allows.

One home for the parity law the CONTROL checks, the manual redox jobs and
the OCCUPIER sequence check share:

* N electrons with multiplicity M = 2S+1 need N - (M-1) paired electrons, so
  M is odd exactly when N is even, M >= 1, and M - 1 <= N (no more
  unpaired electrons than electrons).
* ``BrokenSym NA,NB`` converges the high-spin state with NA+NB unpaired
  electrons and flips NB of them (ORCA 7.0 manual 5.28): NA+NB must have
  the parity of N, DELFIN's ladder writes m = NA-NB+1 next to the pair
  (brokensym_ladder_multiplicity), and site A carries the larger number.
  broken_symmetry_misfits is the one home of these three rules.

The redox states of a CONTROL file sit at ``charge + delta``: multiplicity_0
(and multiplicity_global_opt, the run's starting multiplicity)
at delta 0, multiplicity_oxN at +N, multiplicity_redN at -N, so the state of
key K has N_q = N_0 - (charge + delta) electrons, N_0 being the sum of the
atomic numbers of the structure.

Nothing here changes a value. A multiplicity that does not fit is reported
with its allowed neighbours, never replaced. It is an error only for a key
the run reads (redox_keys_the_run_reads) and an exact electron count (on
coordinates, or on a SMILES that names no metal: smiles_count_is_exact);
otherwise it is a warning. A BrokenSym pair against the multiplicity set
with it is an error only when the run reads both keys
(redox_broken_sym_findings; user decision 31.12.2026).

A pair whose NA+NB misfits the electron count does not always stop ORCA:
ORCA 6.1.1 ran Li2 with BrokenSym 2,1 and multiplicity 1 to a normal end
with 5 instead of 6 electrons (review 31.12.2026); older OCCUPIER runs
stopped on "multiplicity ... -> impossible". Hence ORCA_ON_A_PAIR_MISFIT.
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

#: What ORCA does with a BrokenSym pair whose NA+NB misfits the electron count.
ORCA_ON_A_PAIR_MISFIT = ("ORCA stops the run or, as measured on ORCA 6.1.1, ends normally "
                         "with a wrong number of electrons")

_BS_PAIR = re.compile(
    r"\s*(?:%scf\s+)?(?:brokensym\s+)?(\d+)\s*,\s*(\d+)(?:\s+end)?\s*", re.IGNORECASE)


def parity_default_multiplicity(electrons: int) -> int:
    """The lowest multiplicity ``electrons`` allows: 1 when even, 2 when odd."""
    return 1 if int(electrons) % 2 == 0 else 2


def multiplicity_fits_electrons(multiplicity: int, electrons: int) -> bool:
    """Whether ``electrons`` can have ``multiplicity``: M >= 1, M odd <=> N even, M - 1 <= N.

    M - 1 = 2S unpaired electrons cannot outnumber the N electrons there are
    (H2, N = 2, reaches at most the triplet).
    """
    return (multiplicity >= 1 and multiplicity - 1 <= electrons
            and (multiplicity % 2 == 1) == (electrons % 2 == 0))


def multiplicity_neighbours(multiplicity: int, electrons: int) -> List[int]:
    """The allowed multiplicities next to a misfit one: M-1 (when >= 1) and M+1.

    Above the highest one (M - 1 > N) they are the two highest, N - 1 and
    N + 1 (N - 1 only when >= 1); with no electron at all only M = 1.
    """
    if multiplicity < 1:
        low = parity_default_multiplicity(electrons)
        return [low, low + 2]
    if multiplicity - 1 > electrons:
        return [m for m in (electrons - 1, electrons + 1) if m >= 1]
    return [m for m in (multiplicity - 1, multiplicity + 1) if m >= 1]


def brokensym_ladder_multiplicity(na: int, nb: int) -> int:
    """The multiplicity DELFIN's ladder pairs with ``BrokenSym NA,NB``: m = NA - NB + 1.

    ORCA 7.0 manual 5.28: NA spin-up electrons on site A, NB spin-down
    electrons on site B, M_S = (NA - NB)/2 for the broken-symmetry state. The
    OCCUPIER template ladder (delfin/define.py, even_seq/odd_seq) writes the
    multiplicity of that M_S next to the pair (m=1 with 1,1; m=3 with 3,1).
    Which multiplicity belongs in the ORCA xyz line together with BrokenSym is
    not settled: the manual's 5.28 example writes the high-spin one
    (``BrokenSym 1,1`` with ``* xyz 0 3``), its 5.1.10 examples the
    broken-symmetry one (``brokensym 3,3`` with ``* xyz 0 1``). Every check of a
    multiplicity against a BrokenSym pair reads it from here
    (broken_symmetry_misfits), so a change of convention is this one line.
    """
    return na - nb + 1


def broken_symmetry_misfits(na: int, nb: int, multiplicity: Optional[int],
                            electron_parity: Optional[str]) -> List[str]:
    """The rules ``BrokenSym na,nb`` breaks, by name: the one home of the three rules.

    ``"parity"``: NA+NB does not have the parity of the electron count
    (``electron_parity`` "even"/"odd"; ORCA_ON_A_PAIR_MISFIT).
    ``"multiplicity"``: ``multiplicity`` is not the ladder multiplicity of
    the pair (brokensym_ladder_multiplicity, site A the larger number;
    checked only when the parity holds and a multiplicity is given).
    ``"order"``: NA < NB. The OCCUPIER sequence check
    (config.occupier_sequence_problems via brokensym_pair_texts) and the
    manual slots (redox_broken_sym_findings) both ask this function.
    """
    misfits: List[str] = []
    if electron_parity in ("even", "odd") and (
            ((na + nb) % 2 == 0) != (electron_parity == "even")):
        misfits.append("parity")
    elif (multiplicity is not None
          and brokensym_ladder_multiplicity(max(na, nb), min(na, nb)) != multiplicity):
        misfits.append("multiplicity")
    if na < nb:
        misfits.append("order")
    return misfits


def brokensym_pair_texts(na: int, nb: int, multiplicity: Optional[int],
                         electron_parity: Optional[str]) -> List[Tuple[str, str]]:
    """(rule, text) for every rule of broken_symmetry_misfits the pair breaks.

    The texts control_validator.brokensym_pair_problems gives (the OCCUPIER
    sequence check); one call of broken_symmetry_misfits.
    """
    found: List[Tuple[str, str]] = []
    for rule in broken_symmetry_misfits(na, nb, multiplicity, electron_parity):
        if rule == "parity":
            found.append((rule,
                f"BrokenSym {na},{nb} has {na + nb} unpaired electrons, impossible with an "
                f"{electron_parity} number of electrons; {ORCA_ON_A_PAIR_MISFIT} "
                f"(archived OCCUPIER runs stopped on 'multiplicity ... -> impossible')"))
        elif rule == "multiplicity":
            expected = brokensym_ladder_multiplicity(max(na, nb), min(na, nb))
            found.append((rule,
                f"multiplicity {multiplicity} does not match BrokenSym {na},{nb} under DELFIN's "
                f"ladder convention m=NA-NB+1 (= {expected})"))
        else:
            found.append((rule,
                f"BrokenSym {na},{nb}: ORCA wants site A to carry the larger number of unpaired "
                f"electrons (NA >= NB, ORCA 7.0 manual 5.28)"))
    return found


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
    elif electrons < 0:
        return (f"{key}={multiplicity} is impossible: charge {charge:+d} removes more "
                f"electrons than the structure has ({electrons}). Check charge")
    elif multiplicity - 1 > electrons:
        why = (f"is impossible: charge {charge:+d} leaves {electrons} electrons, so at most "
               f"{electrons} can be unpaired and the multiplicity is at most {electrons + 1}")
    else:
        why = (f"is impossible: charge {charge:+d} leaves {electrons} electrons "
               f"({_parity_word(electrons)}), which cannot have multiplicity {multiplicity}")
    return (f"{key}={multiplicity} {why}. Use {allowed} "
            f"(DELFIN never changes a multiplicity you set)")


def redox_parity_findings(config: Mapping[str, Any], neutral_electrons: Optional[int], *,
                          count_is_exact: bool = True,
                          inexact_note: Optional[str] = None,
                          keys_read: Optional[frozenset] = None,
                          converts_smiles: bool = False) -> Tuple[List[str], List[str]]:
    """(errors, warnings) for the set multiplicity_global_opt/0/oxN/redN (and BrokenSym_* without one) that misfit the electrons.

    ``neutral_electrons`` is the sum of the atomic numbers of the structure;
    without it, or without a whole-number charge, nothing is said (the run
    checks again where DELFIN counts the electrons itself, cli.py).

    A misfit is an error only when the count is exact (``count_is_exact``,
    see smiles_count_is_exact) and the run reads the key (``keys_read``,
    default redox_keys_the_run_reads of the config). An inexact count turns
    every parity misfit into a warning ending in ``inexact_note`` (default
    SMILES_COUNT_NOTE); a multiplicity below 1 needs no count and stays an
    error. co2_multiplicity (co2_coordination=on) is checked against the
    state of co2_species_delta. ``converts_smiles``: the run builds its structure
    from a SMILES, whose build reads multiplicity_0 when
    multiplicity_global_opt is empty (redox_keys_the_run_reads).
    """
    charge = _whole_number(config.get("charge"))
    if charge is None or neutral_electrons is None or int(neutral_electrons) <= 0:
        return [], []
    read = (keys_read if keys_read is not None
            else redox_keys_the_run_reads(config, converts_smiles=converts_smiles))
    found: List[str] = []
    start = _whole_number(config.get("multiplicity_global_opt"))
    if start is not None and not multiplicity_fits_electrons(
            start, int(neutral_electrons) - charge):
        found.append(multiplicity_parity_error(
            "multiplicity_global_opt", start, charge, int(neutral_electrons) - charge))
    for mult_key, bs_key, delta in REDOX_STATE_KEYS:
        state_charge = charge + delta
        electrons = int(neutral_electrons) - state_charge
        mult = _whole_number(config.get(mult_key))
        if mult is not None:
            if not multiplicity_fits_electrons(mult, electrons):
                found.append(multiplicity_parity_error(mult_key, mult, state_charge, electrons))
            # A pair the run reads without this multiplicity (IMAG, the CO2
            # module with co2_multiplicity) meets the electrons itself.
            if mult_key in read or bs_key not in read:
                continue
        pair = parse_broken_sym_pair(config.get(bs_key))
        if pair and "parity" in broken_symmetry_misfits(*pair, None, _parity_word(electrons)):
            na, nb = pair
            found.append(
                f"{bs_key}={na},{nb} is impossible: BrokenSym {na},{nb} has {na + nb} "
                f"unpaired electrons and charge {state_charge:+d} leaves {electrons} "
                f"electrons ({_parity_word(electrons)}), so {ORCA_ON_A_PAIR_MISFIT}")
    co2_mult = _co2_multiplicity_override(config)
    if co2_mult is not None and co2_mult >= 1:
        # The CO2 module runs co2_species_delta's state with CO2 added at
        # charge + co2_species_delta (co2/chain_setup.py); CO2 brings 22
        # electrons, so the adduct has the parity of that state.
        co2_charge = charge + (_whole_number(config.get("co2_species_delta")) or 0)
        electrons = int(neutral_electrons) - co2_charge
        if not multiplicity_fits_electrons(co2_mult, electrons):
            found.append(multiplicity_parity_error("co2_multiplicity", co2_mult,
                                                   co2_charge, electrons))
    if not count_is_exact:
        # A multiplicity below 1 is no spin state at any electron count: it
        # stays an error; only a parity misfit rests on the count.
        below_one = [text for text in found if " is not a multiplicity " in text]
        note = SMILES_COUNT_NOTE if inexact_note is None else inexact_note
        return _split_by_keys_read(config, below_one,
                                   [text + note for text in found if text not in below_one],
                                   read, converts_smiles)
    return _split_by_keys_read(config, found, [], read, converts_smiles)


#: What a misfit counted on a SMILES with a metal adds to its warning at Submit.
SMILES_COUNT_NOTE = (
    " (warning only: the electron count comes from a SMILES with a metal, with RDKit's "
    "hydrogens, and the structure DELFIN builds can carry other hydrogens (e.g. none on "
    "an unbracketed donor bound to the metal), and the run checks again on the built "
    "structure at its start)")

#: The same at the run start, where no built structure was found (no start.txt).
RUN_START_SMILES_NOTE = (
    " (warning only: no built structure was found, so the electron count comes from "
    "a SMILES with a metal, with RDKit's hydrogens, which the structure DELFIN builds "
    "can differ from, e.g. none on an unbracketed donor bound to the metal)")

#: The same where RDKit could not read the SMILES and only heavy atoms were counted.
HEAVY_ATOM_COUNT_NOTE = (
    " (warning only: RDKit could not read the SMILES, so the electron count holds "
    "its heavy atoms only and no hydrogens)")

#: The same where RDKit read the SMILES only unsanitised (e.g. a neutral
#: four-valent N): its hydrogens then follow no checked valence.
UNSANITISED_SMILES_NOTE = (
    " (warning only: RDKit could read the SMILES only without sanitising it, so its "
    "hydrogens follow no checked valence, and the run checks again on the built structure)")

#: The same where the coordinate lines name symbols DELFIN cannot count (D, Xx).
UNKNOWN_SYMBOL_COUNT_NOTE = (
    " (warning only: the coordinates name element symbols DELFIN cannot count, so the "
    "electron count leaves those atoms out)")

#: The count sources of utils.calculate_total_electrons_txt(with_source=True)
#: that give an exact electron count.
EXACT_COUNT_SOURCES = ("coordinates", "smiles")

#: Non-metals and metalloids. Every other element named in a SMILES is a metal here.
_PARITY_NON_METALS = frozenset({
    "H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar",
    "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I", "Xe", "At", "Rn",
})

#: The element of a bracket atom (isotope skipped; aromatic lower case allowed).
_SMILES_BRACKET_ATOM = re.compile(r"\[\d*([A-Z][a-z]?|[a-z]{1,2})")


def smiles_metal_atoms(smiles: Any) -> List[str]:
    """The metal elements a SMILES names, in order of first appearance.

    A metal can be written only as a bracket atom (outside brackets only the
    organic subset B C N O P S F Cl Br I is allowed), so the bracket atoms
    are read: [Au], [Fe+2], [Sn], [Na+] are metals; [nH], [se], [B-] are not.
    """
    found: List[str] = []
    for match in _SMILES_BRACKET_ATOM.finditer(str(smiles or "")):
        sym = match.group(1)
        sym = sym[0].upper() + sym[1:]
        if sym not in _PARITY_NON_METALS and sym not in found:
            found.append(sym)
    return found


def smiles_count_is_exact(smiles: Any) -> bool:
    """Whether an electron count taken from ``smiles`` alone (RDKit's hydrogens) is exact.

    The one rule for Submit, the run start and the agent's job check. RDKit
    fixes the hydrogens of an organic SMILES by its valence model, as the
    structure DELFIN builds does. Next to a metal that model is uncertain:
    RDKit gives an unbracketed donor bound to a metal the hydrogens of its
    free valence (one on the P of CP(C)(C)[Au]Cl, 139 electrons), the built
    Au(I) complex has none (138). So a count is exact unless the SMILES
    names a metal.
    """
    return not smiles_metal_atoms(smiles)


def run_start_parity_findings(config: Mapping[str, Any], neutral_electrons: Optional[int],
                              source: str, *,
                              converts_smiles: Optional[bool] = None) -> Tuple[List[str], List[str]]:
    """redox_parity_findings at the run start (cli.py) on DELFIN's own count.

    ``source`` is where utils.calculate_total_electrons_txt took the count
    (with_source): "coordinates" and "smiles" (no metal, sanitised by RDKit)
    are exact; "smiles_with_metal", "smiles_unsanitised",
    "smiles_heavy_atoms" and "coordinates_with_unknown_symbols" are not.
    ``converts_smiles`` (default: the count is a SMILES count) says whether
    the run builds its structure from a SMILES.
    """
    if converts_smiles is None:
        converts_smiles = str(source).startswith("smiles")
    if source == "smiles_heavy_atoms":
        note = HEAVY_ATOM_COUNT_NOTE
    elif source == "coordinates_with_unknown_symbols":
        note = UNKNOWN_SYMBOL_COUNT_NOTE
    elif source == "smiles_unsanitised":
        note = UNSANITISED_SMILES_NOTE
    else:
        note = RUN_START_SMILES_NOTE
    return redox_parity_findings(
        config, neutral_electrons,
        count_is_exact=source in EXACT_COUNT_SOURCES,
        inexact_note=note, converts_smiles=converts_smiles)


def _parent_multiplicity_of(config: Mapping[str, Any], delta: int) -> Tuple[str, Optional[int]]:
    """(key, set value) of the state one electron nearer the CONTROL's charge.

    For ox1/red1 that is multiplicity_0, else multiplicity_global_opt (the
    starting multiplicity) when multiplicity_0 is empty.
    """
    if abs(delta) > 1:
        step = abs(delta) - 1
        key = f"multiplicity_{'ox' if delta > 0 else 'red'}{step}"
        return key, _whole_number(config.get(key))
    start = _whole_number(config.get("multiplicity_0"))
    if start is not None:
        return "multiplicity_0", start
    return "multiplicity_global_opt", _whole_number(config.get("multiplicity_global_opt"))


#: Whether this process runs a recalc: set by the run itself
#: (cli._enter_recalc_mode, and reset by cli.main for a fresh run), never
#: read from the environment, so a dashboard or agent process is no recalc
#: unless its caller says so (validate_control_text(recalc=True)).
_RUN_IS_A_RECALC = [False]


def mark_this_run_a_recalc(recalc: bool) -> None:
    """Record whether this process runs a recalc (cli.py, at the start of the run)."""
    _RUN_IS_A_RECALC[0] = bool(recalc)


def this_run_is_a_recalc() -> bool:
    """Whether this process runs a recalc (mark_this_run_a_recalc)."""
    return _RUN_IS_A_RECALC[0]


def manual_empty_slot_errors(config: Mapping[str, Any]) -> List[str]:
    """Errors for every switched-on redox step of method=manually whose multiplicity is empty.

    method=manually is the mode in which the person sets multiplicity and
    broken symmetry of every state; filling a slot is classic's job (user
    decision 28.12.). So an empty slot is refused, never filled, at any
    parent multiplicity. A one-electron step changes S by 1/2: the message
    names the parent's neighbours M-1 / M+1 as a suggestion when the parent
    multiplicity is set. Any value of the right parity is accepted.
    """
    if _parity_method_of(config) != "manually":
        return []
    errors: List[str] = []
    for mult_key, _bs_key, delta in REDOX_STATE_KEYS:
        if delta == 0 or not _parity_steps_on_for(config, delta):
            continue
        if _whole_number(config.get(mult_key)) is not None:
            continue
        parent_key, parent = _parent_multiplicity_of(config, delta)
        if parent is not None and parent >= 1:
            hint = " or ".join(str(m) for m in (parent - 1, parent + 1) if m >= 1)
            suggestion = (f"one electron from {parent_key}={parent} gives {hint} "
                          f"(any multiplicity of the right parity is accepted)")
        else:
            suggestion = ("one electron from the parent state gives its multiplicity "
                          "M-1 or M+1 (any multiplicity of the right parity is accepted)")
        step = f"{'oxidation' if delta > 0 else 'reduction'} step {abs(delta)}"
        errors.append(
            f"{mult_key} is empty, but method=manually runs {step}: set its multiplicity, "
            f"{suggestion}. With method=manually you set M and BrokenSym yourself, "
            f"DELFIN never fills them (method=classic does)")
    return errors


def recalc_empty_slot_notes(config: Mapping[str, Any]) -> List[str]:
    """manual_empty_slot_errors as the warnings of a recalc.

    A recalc re-reads a folder that already ran, possibly before the rule:
    the empty slot then ran with the starting multiplicity DELFIN filled in,
    and the recalc keeps it. Every recalc path (the run, the Recalc tab, the
    agent's verdict on delfin --recalc) says the same.
    """
    return [error + " (warning only in a recalc: the folder already ran with the starting "
            "multiplicity DELFIN filled in then, and the recalc keeps it)"
            for error in manual_empty_slot_errors(config)]


_MULTIPLET_NAMES = {1: "singlet", 2: "doublet", 3: "triplet", 4: "quartet", 5: "quintet",
                    6: "sextet", 7: "septet", 8: "octet"}


def classic_start_spin_note(config: Mapping[str, Any], neutral_electrons: Optional[int] = None,
                            *, count_is_exact: bool = True,
                            skip_keys: Any = (),
                            converts_smiles: Optional[bool] = None) -> Optional[str]:
    """The one note for method=classic on a set spin that its DFT steps do not compute, or None.

    User decision 28.12.2026: classic computes every DFT state (initial, ox,
    red) at the lowest spin its electron parity allows, M=1 for an even and
    M=2 for an odd count; a set multiplicity_global_opt only shapes the
    geometry before DFT (structure build, xTB, GOAT, CREST, solvator), and a
    triplet or other high-spin ground state belongs to method=manually or
    OCCUPIER. One note names every such key the CONTROL sets:
    multiplicity_global_opt, and multiplicity_0, which classic's DFT steps
    do not read (a structure build from a SMILES does when
    multiplicity_global_opt is empty; read for the ESD S0 job it is left
    out). With ``neutral_electrons`` (an exact count) a value equal to the
    computed M says nothing, and a value of the wrong parity is left to its
    parity message; without a count only a value above 2 is named, since it
    is never the lowest spin. ``skip_keys``: keys another message names
    already. ``converts_smiles``: whether the run builds its structure from
    a SMILES (None: not known, the note says when a build reads it).
    """
    if _parity_method_of(config) != "classic":
        return None
    charge = _whole_number(config.get("charge"))
    electrons = None
    if (count_is_exact and charge is not None and neutral_electrons is not None
            and int(neutral_electrons) > 0):
        electrons = int(neutral_electrons) - charge
    computed = parity_default_multiplicity(electrons) if electrons is not None else None
    start_set = _whole_number(config.get("multiplicity_global_opt")) is not None
    read_for_esd = "multiplicity_0" in redox_keys_the_run_reads(config)
    parts: List[str] = []
    spins: List[int] = []
    for key in ("multiplicity_global_opt", "multiplicity_0"):
        value = _whole_number(config.get(key))
        if value is None or value < 1 or key in skip_keys:
            continue
        if key == "multiplicity_0" and read_for_esd:
            continue
        if computed is not None and (value == computed
                                     or not multiplicity_fits_electrons(value, electrons)):
            continue
        if computed is None and value <= 2:
            continue
        if key == "multiplicity_global_opt":
            parts.append(f"multiplicity_global_opt={value} only shapes the pre-DFT geometry "
                         f"(structure build, xTB, GOAT, CREST, solvator)")
        else:
            if start_set or converts_smiles is False:
                parts.append(f"multiplicity_0={value} is not read by classic")
            elif converts_smiles:
                parts.append(f"multiplicity_0={value} only shapes the structure built from "
                             f"the SMILES")
            else:
                parts.append(f"multiplicity_0={value} is not read by classic's DFT steps "
                             f"(a structure build from a SMILES reads it)")
        spins.append(value)
    if not parts:
        return None
    here = (f"here M={computed}" if computed is not None
            else "M=1 for an even, M=2 for an odd electron count")
    names = " or ".join(_MULTIPLET_NAMES.get(m, f"multiplicity-{m}")
                        for m in dict.fromkeys(spins))
    said = ", and ".join(parts)
    return (f"method=classic computes the DFT steps at M=1/2 ({here}), so {said}. "
            f"For a {names} ground state use method=manually or OCCUPIER")


def redox_parity_errors(config: Mapping[str, Any],
                        neutral_electrons: Optional[int]) -> List[str]:
    """The errors of redox_parity_findings on an exact count, for the keys the run reads."""
    return redox_parity_findings(config, neutral_electrons)[0]


def redox_broken_sym_findings(config: Mapping[str, Any],
                              keys_read: Optional[frozenset] = None) -> Tuple[List[str], List[str]]:
    """(errors, warnings) for the set BrokenSym_* slots against their multiplicity, no electrons needed.

    The one check of a manual slot (multiplicity_<slot> with BrokenSym_<slot>,
    slots 0, ox1-ox3, red1-red3), by broken_symmetry_misfits, the rules of
    the OCCUPIER sequence check; one message per contradiction:

    * error: the pair and the set multiplicity disagree in parity, so one of
      them misfits the electron count (ORCA_ON_A_PAIR_MISFIT); only when the
      run reads both keys (``keys_read`` as in redox_parity_findings; user
      decision 31.12.2026). Who reads which key, from the code: method=manually
      both, for the initial state and every switched-on step
      (workflows/engine/classic._populate_manual_jobs); the CO2 module both of
      co2_species_delta without OCCUPIER
      (co2/chain_setup._spin_from_control_manual), the pair only when a set
      co2_multiplicity replaces the multiplicity; IMAG the pair only, with
      the multiplicity of the .inp it re-runs (cli_imag._read_manual_broken_sym).
      A pair the run reads with an unused multiplicity is a warning that the
      multiplicity is not used and does not fit it; a pair the run does not
      read is a warning that says so;
    * warning: the multiplicity set is not the ladder multiplicity
      m=NA-NB+1, naming whether it is the high-spin spelling NA+NB+1, which
      runs the same in ORCA (_broken_sym_spelling_note);
    * warning: site A carries the smaller number.

    The warnings are control_validator.manual_spin_pair_notes; the Submit tab
    shows them under Multiplicity (config.get_multiplicity_hints), a run logs
    them at its start (validate_control_config).
    """
    read = keys_read if keys_read is not None else redox_keys_the_run_reads(config)
    errors: List[str] = []
    warnings: List[str] = []
    for mult_key, bs_key, _delta in REDOX_STATE_KEYS:
        pair = parse_broken_sym_pair(config.get(bs_key))
        if pair is None:
            continue
        na, nb = pair
        mult = _whole_number(config.get(mult_key))
        parity = _parity_word(mult - 1) if mult is not None and mult >= 1 else None
        where = (f"{mult_key}={mult}, {bs_key}={na},{nb}: " if parity
                 else f"{bs_key}={na},{nb}: ")
        for rule, text in brokensym_pair_texts(na, nb, mult if parity else None, parity):
            if rule == "parity":
                clash = (f"{bs_key}={na},{nb} and {mult_key}={mult} cannot both hold: BrokenSym "
                         f"{na},{nb} has {na + nb} unpaired electrons and needs an "
                         f"{_parity_word(na + nb)} electron count, multiplicity {mult} needs an "
                         f"{parity} one")
                if bs_key not in read:
                    warnings.append(f"{clash}, so {ORCA_ON_A_PAIR_MISFIT}"
                                    + _not_read_note(config, bs_key))
                elif mult_key not in read:
                    warnings.append(clash + _not_read_note(config, mult_key))
                else:
                    errors.append(f"{clash}, so {ORCA_ON_A_PAIR_MISFIT}")
            elif rule == "multiplicity":
                warnings.append(f"{where}{text}. {_broken_sym_spelling_note(na, nb, mult)}")
            else:
                warnings.append(f"{where}{text}")
    return errors, warnings


def _broken_sym_spelling_note(na: int, nb: int, mult: int) -> str:
    """What a multiplicity other than the ladder's means next to BrokenSym NA,NB.

    Two spellings are in use and run the same: the high-spin multiplicity
    NA+NB+1 (the spelling of the ORCA manual's 5.28 example) and DELFIN's
    ladder multiplicity NA-NB+1. The manual does not say that both run the
    same; the evidence is a measurement on ORCA 6.1.1 (review 31.12.2026):
    Li2 with BrokenSym 1,1 gives bit-identical energies with multiplicity 1
    and 3, ORCA itself setting NA+NB+1 for the high-spin step. ORCA 7 is not
    measured yet.
    """
    hs_mult = na + nb + 1
    runs = ("ORCA converges the high-spin state with NA+NB unpaired electrons first and "
            "then flips to the broken-symmetry state (measured on ORCA 6.1.1: Li2 with "
            "BrokenSym 1,1 gives bit-identical energies with multiplicity 1 and 3, "
            "not yet measured on ORCA 7)")
    if mult == hs_mult:
        return (f"{mult} is the high-spin spelling NA+NB+1, which runs the same in ORCA: "
                f"{runs}")
    return (f"{mult} is not the high-spin spelling NA+NB+1 (= {hs_mult}) either, so check "
            f"which state is meant. Both spellings run the same in ORCA: {runs}")


# --- which keys a run reads ---------------------------------------------------

#: The method spellings pipeline.interpret_method_alias accepts. The CONTROL
#: validator accepts only classic/manually/OCCUPIER/none today, so a
#: validated config never carries an alias; kept so a caller that reads a
#: CONTROL without validating it (the archive scripts, the science gate)
#: names the same method the pipeline would run.
_PARITY_METHOD_ALIASES = {"manual": "manually", "occ": "occupier", "occuper": "occupier"}


def _parity_method_of(config: Mapping[str, Any]) -> str:
    """The CONTROL's method, lower case, aliases resolved ("" when not set)."""
    method = str(config.get("method") or "").strip().lower()
    return _PARITY_METHOD_ALIASES.get(method, method)


def _parity_flag_on(value: Any) -> bool:
    return str(value or "").strip().lower() in ("yes", "true", "1", "on")


def _parity_step_on(raw: Any, step: int) -> bool:
    """Whether ``oxidation_steps`` / ``reduction_steps`` value ``raw`` lists ``step``.

    Read as the manual jobs read it (classic._step_enabled): tokens split on
    commas, semicolons and blanks, a list's items likewise.
    """
    if raw is None or raw == "":
        return False
    items = raw if isinstance(raw, (list, tuple, set)) else [raw]
    tokens = set()
    for item in items:
        if item is None:
            continue
        tokens.update(t.strip() for t in re.split(r"[;,\s\[\]'\"]+", str(item)) if t.strip())
    return str(step) in tokens


def _parity_steps_on_for(config: Mapping[str, Any], delta: int) -> bool:
    """Whether the state at ``delta`` is computed: always for 0, else its step is listed."""
    if delta == 0:
        return True
    steps = config.get("oxidation_steps" if delta > 0 else "reduction_steps")
    return _parity_step_on(steps, abs(delta))


def redox_keys_the_run_reads(config: Mapping[str, Any], *,
                             converts_smiles: bool = False) -> frozenset:
    """The multiplicity_* / BrokenSym_* keys the configured run reads for certain.

    * multiplicity_global_opt: every method starts from it when it is set
      (cli.py; the pre-optimisation, classic's states, the empty slots).
    * ``converts_smiles`` (the run builds its structure from a SMILES, any
      method): the constructor funnel reads multiplicity_global_opt, else
      multiplicity_0 (constructor_funnel._funnel_multiplicity_override).
      QUICK, NORMAL and the legacy MANTA path do not (pipeline.py routes
      only some converters through the funnel); counting multiplicity_0 as
      read for every SMILES build is deliberately conservative: the check
      does not follow the converter routing, which can change, and a value
      of the wrong parity is wrong for the state whoever reads it.
    * co2_coordination=on with a method other than OCCUPIER: the CO2 module
      reads multiplicity and BrokenSym of co2_species_delta for certain (no
      state JSON and no OCCUPIER.txt without the OCCUPIER phase,
      co2/chain_setup.py); a set co2_multiplicity (1 or more) replaces that
      multiplicity, so it is read instead, with every method.
    * method=manually: multiplicity_0 and BrokenSym_0 (its initial job and
      the neutral single point of the reorganisation energy run in the
      state they set) and the keys of every oxidation or reduction step
      that is switched on.
    * method=classic: its DFT states run at the lowest parity spin (1 or 2;
      multiplicity_global_opt shapes only the geometry before DFT);
      multiplicity_0 only for the ESD S0 IP/EA job
      (ESD_modul, calc_prop_of_interest and properties_of_interest set).
    * method=OCCUPIER: the sequence picks multiplicity and broken symmetry
      of every charge; multiplicity_0 is read for the reorganisation-energy
      single point of the neutral state (as a fallback when OCCUPIER has no
      result for it; calc_prop_of_interest on, reorganisation_energy set,
      ox1 or red1 switched on). Kept an error: the fallback reaches ORCA.
    * IMAG=yes (cli_imag, any method): the BrokenSym_* of every state it
      re-runs (initial with calc_initial, ox/red steps with IMAG_scope=all).

    Keys a run may read only on a fallback (OCCUPIER without OCCUPIER.txt,
    the CO2 module after an OCCUPIER run) are not in the set; _not_read_note
    names them.
    """
    method = _parity_method_of(config)
    keys = {"multiplicity_global_opt"}
    if converts_smiles and _whole_number(config.get("multiplicity_global_opt")) is None:
        keys.add("multiplicity_0")
    if method == "manually":
        for mult_key, bs_key, delta in REDOX_STATE_KEYS:
            # The state at the CONTROL's charge always runs (the initial job).
            if _parity_steps_on_for(config, delta):
                keys.update((mult_key, bs_key))
    elif method == "classic":
        if (_parity_flag_on(config.get("ESD_modul"))
                and _parity_flag_on(config.get("calc_prop_of_interest"))
                and str(config.get("properties_of_interest") or "").strip("[]' \"")):
            keys.add("multiplicity_0")
    elif method == "occupier":
        if (_parity_flag_on(config.get("calc_prop_of_interest"))
                and str(config.get("reorganisation_energy") or "").strip("[]' \"")
                and (_parity_steps_on_for(config, 1) or _parity_steps_on_for(config, -1))):
            keys.add("multiplicity_0")
    if _parity_flag_on(config.get("co2_coordination")) and method != "occupier":
        # co2/chain_setup.py: no state JSON and no OCCUPIER.txt without the
        # OCCUPIER phase, so it falls through to the CONTROL keys of
        # co2_species_delta (_MANUAL_KEY_MAP) for certain.
        # A set co2_multiplicity overrides the multiplicity it found there
        # (the key must still be set, or the setup aborts); BrokenSym stays.
        co2_delta = _whole_number(config.get("co2_species_delta")) or 0
        overridden = _co2_multiplicity_override(config) is not None
        for mult_key, bs_key, delta in REDOX_STATE_KEYS:
            if delta == co2_delta:
                keys.add(bs_key)
                if not overridden:
                    keys.add(mult_key)
    if _co2_multiplicity_override(config) is not None:
        # The override wins over the spin the CO2 module found, with every
        # method (OCCUPIER's state JSON included).
        keys.add("co2_multiplicity")
    if _parity_flag_on(config.get("IMAG")):
        scope = str(config.get("IMAG_scope") or "all").strip().lower()
        calc_initial = str(config.get("calc_initial") or "yes").strip().lower() == "yes"
        for _mult_key, bs_key, delta in REDOX_STATE_KEYS:
            if delta == 0:
                if calc_initial and scope in ("initial", "all"):
                    keys.add(bs_key)
            elif scope == "all" and _parity_steps_on_for(config, delta):
                keys.add(bs_key)
    return frozenset(keys)


def _co2_multiplicity_override(config: Mapping[str, Any]) -> Optional[int]:
    """co2_multiplicity as the CO2 module takes it (co2/chain_setup.py), or None.

    Only with co2_coordination=on. A value below 1 the module ignores (it
    keeps the spin it found and warns), so it is None here too.
    """
    if not _parity_flag_on(config.get("co2_coordination")):
        return None
    value = _whole_number(config.get("co2_multiplicity"))
    return value if value is not None and value >= 1 else None


def _delta_of_key(key: str) -> Optional[int]:
    for mult_key, bs_key, delta in REDOX_STATE_KEYS:
        if key in (mult_key, bs_key):
            return delta
    return None


def _not_read_note(config: Mapping[str, Any], key: str, converts_smiles: bool = False) -> str:
    """Why a misfit in ``key`` is only a warning: who does not read it, and who may."""
    method = _parity_method_of(config) or "not set"
    delta = _delta_of_key(key)
    may = []
    if key == "multiplicity_0" and not converts_smiles and _whole_number(
            config.get("multiplicity_global_opt")) is None:
        may.append("the structure build reads it when the input is a SMILES and "
                   "multiplicity_global_opt is empty")
    if method == "occupier" and delta is not None and _parity_steps_on_for(config, delta):
        may.append("OCCUPIER reads it in place of the sequence's winner when OCCUPIER.txt "
                   "of this state is missing")
    if _parity_flag_on(config.get("co2_coordination")) and delta is not None:
        co2_delta = _whole_number(config.get("co2_species_delta"))
        overridden = (key.startswith("multiplicity_")
                      and _co2_multiplicity_override(config) is not None)
        if delta == (co2_delta or 0) and overridden:
            may.append("the CO2 module needs it set and runs co2_multiplicity in its place")
        elif delta == (co2_delta or 0) and method == "occupier":
            may.append("the CO2 module reads it when it finds no OCCUPIER.txt")
        elif delta == (co2_delta or 0):
            may.append(f"the CO2 module always reads it with method={method}, which writes "
                       f"no OCCUPIER.txt")
    if key.startswith("BrokenSym_") and not _parity_flag_on(config.get("IMAG")):
        may.append("IMAG (IMAG=yes, --imag) reads it with any method")
    if method == "manually":
        why = "its step is not switched on"
    elif method == "classic":
        why = ("method=classic computes its DFT states with the lowest parity spin (1 or 2) "
               "and reads multiplicity_0 only for the ESD S0 IP/EA job")
    elif method == "occupier":
        why = ("OCCUPIER takes multiplicity and broken symmetry from its sequence "
               "(multiplicity_0 only for the reorganisation-energy single point, as a "
               "fallback when OCCUPIER has no result)")
    else:
        why = f"method={method} does not read it"
    if may:
        return f" (warning only: {why}, but {' and '.join(may)}. Check {key})"
    return f" (warning only: {why}, so this run does not use {key})"


def _split_by_keys_read(config: Mapping[str, Any], errors: List[str], warnings: List[str],
                        keys_read: Optional[frozenset],
                        converts_smiles: bool = False) -> Tuple[List[str], List[str]]:
    """Errors whose key the run does not read become warnings, saying why."""
    if keys_read is None:
        keys_read = redox_keys_the_run_reads(config, converts_smiles=converts_smiles)
    kept: List[str] = []
    for text in errors:
        key = text.split("=", 1)[0]
        if key in keys_read:
            kept.append(text)
        else:
            warnings = warnings + [text + _not_read_note(config, key, converts_smiles)]
    return kept, warnings


__all__ = [
    "REDOX_STATE_KEYS",
    "broken_symmetry_misfits",
    "brokensym_ladder_multiplicity",
    "brokensym_pair_texts",
    "classic_start_spin_note",
    "manual_empty_slot_errors",
    "mark_this_run_a_recalc",
    "recalc_empty_slot_notes",
    "this_run_is_a_recalc",
    "multiplicity_fits_electrons",
    "multiplicity_neighbours",
    "multiplicity_parity_error",
    "parity_default_multiplicity",
    "parse_broken_sym_pair",
    "EXACT_COUNT_SOURCES",
    "HEAVY_ATOM_COUNT_NOTE",
    "UNKNOWN_SYMBOL_COUNT_NOTE",
    "UNSANITISED_SMILES_NOTE",
    "RUN_START_SMILES_NOTE",
    "SMILES_COUNT_NOTE",
    "redox_broken_sym_findings",
    "redox_keys_the_run_reads",
    "redox_parity_errors",
    "redox_parity_findings",
    "run_start_parity_findings",
    "smiles_count_is_exact",
    "smiles_metal_atoms",
]
