"""Energies of a Gibbs profile: the route's states, priced from records.

``build_profile(route, records)`` turns a :class:`~.types.Route` and the
records a discovery produced into a :class:`~.types.Profile`: one ``dG`` per
state against the reference state, plus everything a reader must know to
trust it -- the warnings, the states that could not be priced, the records
that were used.

The arithmetic, and why each part of it exists:

* ``G(state) = sum G(fragments)``. A state is a sum of fragments ("SM =
  indolizine + Rh carbene"); the sum is in Hartree, and the conversion to
  kcal/mol happens once, at the end, so no rounding accumulates.
* ``dG = (G(state) - G(reference)) * HARTREE_TO_KCAL``.
* ``1M`` adds ``standard_state_shift_kcal`` per fragment and
  ``concentration_shift_kcal`` per fragment listed in
  ``route.concentrations`` -- each *relative to the reference state*, which
  is what makes a profile move only where the number of molecules or a
  concentration changes. A profile of the same molecule count shows the same
  shape in both conventions; a bimolecular step moves by one shift.
* ``units: kJ/mol`` multiplies every stored number by ``KCAL_TO_KJ`` at the
  very end.

Nothing is guessed: a state whose energy cannot be read is refused, or (with
``allow_missing``) named in ``Profile.missing`` and left out. A transition
state that was never computed has no fragments, no energy and no column --
it is drawn as a hump and is *not* missing.

The refusals are the acceptance rules of :mod:`delfin.gibbs_profile.types`;
each message names the state and the file, because the reader has to be able
to open it.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import replace
from typing import Dict, Iterable, Mapping, Optional, Sequence, Tuple

from .types import (
    HARTREE_TO_KCAL, KCAL_TO_KJ, SMALL_IMAG_CM, STANDARD_STATES,
    GibbsProfileError, Kind, Pathway, Profile, ProfilePoint, Route,
    SpeciesRecord, concentration_shift_kcal, ends_on_a_closing_repeat,
    standard_state_shift_kcal,
)

#: The route's ``energy`` values and what each one reads a fragment's G from.
ENERGIES = ("gibbs", "electronic", "composite")

#: Two records are at the same temperature within this distance (K). ORCA
#: prints 298.15; a route typed by hand says 298.15 too, so only a real
#: difference (a re-run at another T) is a refusal.
TEMPERATURE_TOL_K = 0.5

_FORMULA_PART = re.compile(r"([A-Z][a-z]?)\s*(\d*)")


def formula_counts(formula: str) -> Counter:
    """Element counts of a Hill-order formula string (``"C26 H29 N1 O10 Rh2"``).

    The same reading ``delfin.agent.energy_profile.formula`` writes and
    ``delfin.manta.ml_targets_derive`` parses. A charge suffix is not part of
    a formula here -- the charge is its own field of a record, because it is
    its own field of the balance check.
    """
    counts: Counter = Counter()
    for element, number in _FORMULA_PART.findall(str(formula or "")):
        counts[element] += int(number) if number else 1
    return counts


def records_by_key(records: Iterable[SpeciesRecord]) -> Dict[str, SpeciesRecord]:
    """The records by :attr:`SpeciesRecord.key`; the first of a clash wins.

    A key is unique within one discovery (a clash gets ``#2``), so a clash
    here means two discoveries were mixed -- which is worth a message and not
    a silent overwrite.
    """
    out: Dict[str, SpeciesRecord] = {}
    for record in records:
        out.setdefault(record.key, record)
    return out


def composition_of(record: SpeciesRecord) -> Tuple[Counter, Optional[int]]:
    """``(element counts, charge)`` of one record, charge ``None`` if unknown."""
    return formula_counts(record.formula), record.charge


def state_composition(state, by_key: Mapping[str, SpeciesRecord]
                      ) -> Tuple[Counter, Optional[int], Tuple[str, ...]]:
    """Composition of a state: the sum over its fragments.

    Returns ``(counts, charge, unknown)``; ``charge`` is ``None`` when any
    fragment's charge is unknown, and ``unknown`` names the fragments whose
    formula is not recorded at all -- a balance check against a state whose
    fragments have no formula would compare nothing and pass, which is the
    silent version of the error this check exists for.
    """
    counts: Counter = Counter()
    charge: Optional[int] = 0
    unknown = []
    for key in state.fragments:
        record = by_key.get(key)
        if record is None:
            continue
        if not record.formula:
            unknown.append(key)
        frag_counts, frag_charge = composition_of(record)
        counts.update(frag_counts)
        if frag_charge is None or charge is None:
            charge = None
        else:
            charge += int(frag_charge)
    return counts, charge, tuple(unknown)


# --------------------------------------------------------------------------
# what a state's G is read from

def _fragment_g(record: SpeciesRecord, route: Route,
                by_key: Mapping[str, SpeciesRecord], state: str) -> Optional[float]:
    """G of one fragment in Hartree, by the route's ``energy`` setting.

    ``gibbs`` is the record's own G. ``electronic`` its own E. ``composite``
    is ``E(single point) + (G - E)(freq)`` through
    :func:`delfin.agent.energy_profile.composite_output` -- which needs the
    two outputs' text, so a composite route reads them here rather than
    taking the arithmetic on trust. ``None`` when the number is not there;
    the caller decides whether that is a refusal or a missing state.
    """
    mode = route.energy
    if mode not in ENERGIES:
        raise GibbsProfileError(
            f"route energy {mode!r} is not one of {ENERGIES}")
    if mode == "gibbs":
        return record.g_eh
    if mode == "electronic":
        return record.e_eh
    sp_key = route.single_points.get(record.key)
    if not sp_key:
        return None
    sp_record = by_key.get(sp_key)
    if sp_record is None:
        return None
    from delfin.agent import energy_profile

    try:
        reading = energy_profile.composite_output(
            _text(sp_record.path, route.root), sp_record.path,
            _text(record.path, route.root), record.path)
    except (ValueError, OSError) as exc:
        raise GibbsProfileError(
            f"state {state!r}: composite energy of fragment {record.key!r} "
            f"cannot be built ({exc})") from exc
    return reading["eh"]


def _text(rel_path: str, root: str = "") -> str:
    """The text of an output named relative to the route's root.

    ``SpeciesRecord.path`` is relative to the discovery root by contract
    (see :class:`~.types.SpeciesRecord`), so it is resolved against *root* --
    the route's own ``root``, which is itself relative to the route file's
    folder. Reading ``Path(rel_path)`` alone made the answer depend on the
    directory the process happened to start in: the same route priced
    differently from a shell and from the dashboard.

    Patched in tests, and the one place a real read happens; a path that
    cannot be read is an empty text here so the refusal names the *route*,
    not an ``OSError`` from inside the arithmetic.
    """
    from pathlib import Path
    path = Path(rel_path)
    if root and not path.is_absolute():
        path = Path(root) / path
    try:
        return path.read_text(errors="replace")
    except OSError:
        return ""


def _state_g(state, route: Route, by_key: Mapping[str, SpeciesRecord]
             ) -> Optional[float]:
    """G of a state in Hartree, or ``None`` when a fragment has no energy."""
    total = 0.0
    for key in state.fragments:
        record = by_key.get(key)
        if record is None:
            return None
        one = _fragment_g(record, route, by_key, state.name)
        if one is None:
            return None
        total += one
    return total


def _standard_state_shift(state, reference, route: Route) -> float:
    """The 1 atm -> 1 M shift of one state's dG, in kcal/mol.

    Each fragment contributes ``standard_state_shift_kcal``; the reference
    state's fragments contribute theirs back, which is why the shift appears
    only where the number of molecules differs from the reference's. A
    concentration in ``route.concentrations`` adds ``RT ln c`` the same way,
    so a solvent molecule as reactant (water, 55.5 M) costs what it costs.
    """
    t = route.temperature_k

    def of(fragments: Sequence[str]) -> float:
        total = 0.0
        for key in fragments:
            total += standard_state_shift_kcal(t)
            molar = route.concentrations.get(key)
            if molar is not None:
                total += concentration_shift_kcal(t, molar)
        return total

    return of(state.fragments) - of(reference.fragments)


def _balance_refusal(state, reference, by_key: Mapping[str, SpeciesRecord],
                     route: Route) -> Optional[str]:
    """The message for a state whose composition is not the reference's."""
    from delfin.agent.energy_profile import balance_difference, formula

    ref_counts, ref_charge, ref_unknown = state_composition(reference, by_key)
    counts, charge, unknown = state_composition(state, by_key)
    for who, names in (("reference state", ref_unknown),
                       ("state", unknown)):
        if names:
            return (f"{who} {state.name if who == 'state' else reference.name!r}"
                    f" has fragment(s) without a formula ({', '.join(names)}), "
                    f"so the composition cannot be balanced")
    if ref_counts and counts:
        diff = balance_difference((counts, charge or 0), (ref_counts, ref_charge or 0))
        if diff:
            return (f"state {state.name!r} does not have the composition of "
                    f"the reference {reference.name!r}: {diff} "
                    f"({formula(counts, charge)} vs "
                    f"{formula(ref_counts, ref_charge)})")
    return None


# --------------------------------------------------------------------------
# refusals and warnings

def route_problems(route: Route, records: Iterable[SpeciesRecord]) -> list:
    """Every reason this route cannot be priced from these records; ``[]`` ok.

    One list, used twice: :func:`build_profile` turns it into a refusal (the
    first problem, raised), and ``route.validate_route`` hands it to the
    person who is editing the YAML. The rules live here and only here, so
    "the file is valid" and "the profile builds" cannot drift apart -- a
    second copy of these checks is how a route passes the check and then
    refuses to draw.

    Each problem is a route that would produce a *plausible* profile of a
    different question, which is why it is a refusal and not a warning.
    """
    problems: list[str] = []
    by_key = records_by_key(records)
    if not route.states:
        return ["route defines no states"]
    names = [state.name for state in route.states]
    if len(set(names)) != len(names):
        seen, dups = set(), []
        for name in names:
            if name in seen and name not in dups:
                dups.append(name)
            seen.add(name)
        problems.append(
            f"route defines state(s) twice: {', '.join(sorted(dups))}")

    reference = next((s for s in route.states
                      if s.name == route.reference), None)
    if reference is None:
        problems.append(
            f"route reference {route.reference!r} is not a state of the "
            f"route")
    elif not reference.computed:
        problems.append(
            f"route reference {reference.name!r} has no fragments; a "
            f"reference must be a computed state")

    for pathway in route.pathways:
        if not pathway.states:
            problems.append(f"pathway {pathway.label!r} has no states")
        for name in pathway.states:
            if name not in names:
                problems.append(
                    f"pathway {pathway.label!r} uses state {name!r}, which "
                    f"the route does not define")

    known = ", ".join(sorted(by_key)[:6]) + (", ..." if len(by_key) > 6 else "")
    for state in route.states:
        for key in state.fragments:
            if key not in by_key:
                problems.append(
                    f"state {state.name!r} names fragment {key!r}, which is "
                    f"not among the records read (known keys: {known})")
        if state.kind is Kind.TS and state.fragments:
            # "without exactly one TS fragment": the saddle is one of the
            # state's molecules. A bimolecular saddle is real -- a spectator
            # such as Rh2OAc4 rides along on the cyclisation TS -- so the
            # count is of saddle records, not of fragments. A state with no
            # fragments at all is the hump nobody computed, checked below.
            saddles = [k for k in state.fragments
                       if k in by_key and by_key[k].kind is Kind.TS]
            if len(saddles) != 1:
                problems.append(
                    f"transition state {state.name!r} has {len(saddles)} "
                    f"saddle fragment(s) among {len(state.fragments)} "
                    f"fragment(s); a ts state needs exactly one TS record")
        if state.kind is not Kind.TS and not state.fragments:
            problems.append(
                f"state {state.name!r} is a {state.kind.value} with no "
                f"fragments; only a transition state may be left uncomputed")

    if route.standard_state not in STANDARD_STATES:
        problems.append(
            f"route standard_state {route.standard_state!r} is not one of "
            f"{STANDARD_STATES}")
    if route.energy == "electronic" and route.standard_state == "1M":
        problems.append(
            "route energy is 'electronic' with standard_state '1M': the "
            "1 atm -> 1 M correction is a free-energy term (RT ln 24.46) and "
            "does not belong on electronic energies -- write "
            "standard_state: 1atm (no correction) or use energy: gibbs")
    if route.concentrations and route.standard_state != "1M":
        problems.append(
            f"route gives concentrations "
            f"({', '.join(sorted(route.concentrations))}) while "
            f"standard_state is {route.standard_state!r}; a concentration is "
            f"measured against 1 M, so it needs standard_state: 1M")
    for key in route.concentrations:
        if key not in by_key:
            problems.append(
                f"concentrations name fragment {key!r}, which is not among "
                f"the records read")
    if route.energy not in ENERGIES:
        problems.append(f"route energy {route.energy!r} is not one of {ENERGIES}")
    for key, single_point in route.single_points.items():
        if key not in by_key:
            problems.append(
                f"single_points name fragment {key!r}, which is not among "
                f"the records read")
        if single_point not in by_key:
            problems.append(
                f"single_points pair {key!r} with {single_point!r}, which is "
                f"not among the records read")
    return problems


def _check_route(route: Route, by_key: Mapping[str, SpeciesRecord]) -> None:
    """Refuse a route :func:`route_problems` has something to say about."""
    problems = route_problems(route, by_key.values())
    if problems:
        raise GibbsProfileError(problems[0])


def _check_temperatures(route: Route, used: Sequence[SpeciesRecord]) -> None:
    """Refuse a profile whose fragments were computed at different T."""
    seen: Dict[float, str] = {}
    for record in used:
        if record.temperature_k is None:
            continue
        seen.setdefault(round(float(record.temperature_k), 2), record.key)
    if len(seen) > 1:
        listed = ", ".join(f"{key} at {t} K" for t, key in
                           sorted(seen.items()))
        raise GibbsProfileError(
            f"fragments were computed at different temperatures ({listed}); "
            f"one profile is one temperature -- re-run the fractions at one "
            f"T or build two profiles")
    if len(seen) == 1:
        (record_t, key), = seen.items()
        if abs(record_t - float(route.temperature_k)) > TEMPERATURE_TOL_K:
            raise GibbsProfileError(
                f"fragment {key!r} was computed at {record_t} K but the "
                f"route says {route.temperature_k} K; the thermal correction "
                f"belongs to the temperature it was computed at")


def _check_programs(used: Sequence[SpeciesRecord]) -> None:
    """Refuse a profile whose fragments come from different programs.

    The rule of ``make_plot energy_profile`` (``delfin.agent.chat_plots``):
    energies of two programs are not on one surface, and the gap between
    them would read as a reaction step. An xtb record carries no method
    words, so the mixed-level warning cannot see this mix.
    """
    programs = sorted({r.program for r in used
                       if r.program and r.program != "unknown"})
    if len(programs) > 1:
        raise GibbsProfileError(
            f"the records come from different programs "
            f"({', '.join(programs)}): their energies are not on one "
            f"surface -- every state must be computed the same way")


def _level(record: SpeciesRecord) -> Tuple[str, str, str]:
    return (record.method, record.basis, record.solvation)


def _level_warnings(used: Sequence[SpeciesRecord]) -> Tuple[str, ...]:
    """Mixed method / basis / solvation: the commonest quiet error here."""
    out: list[str] = []
    for name, index in (("method", 0), ("basis set", 1),
                        ("solvation model", 2)):
        values = sorted({_level(r)[index] for r in used if _level(r)[index]})
        if len(values) > 1:
            out.append(
                f"mixed {name} across the records: {', '.join(values)} -- "
                f"one profile is one level of theory")
    return tuple(out)


def _entropy_warnings(used: Sequence[SpeciesRecord]) -> Tuple[str, ...]:
    """Mixed entropy treatment across the records: which G carries what.

    The same shape as :func:`_level_warnings`, for the same reason: a dG
    compared against another dG means nothing unless both thermal
    corrections were computed the same way. qRRHO and RRHO differ by
    several kcal/mol on a floppy molecule, so a profile that mixes them is
    warned about at the same grade as a mixed level of theory: the mixed
    model names itself in ``Profile.warnings`` and the summary reports the
    entropy as ``mixed`` -- the build still completes. A record that
    does not say which it used is named, because silence cannot be
    compared either.
    """
    out: list[str] = []
    named = {r.entropy_model for r in used if r.entropy_model}
    if len(named) > 1:
        by_model: dict = {}
        for record in used:
            if record.entropy_model:
                by_model.setdefault(record.entropy_model, []).append(record.key)
        detail = "; ".join(f"{model}: {', '.join(keys)}"
                           for model, keys in sorted(by_model.items()))
        out.append(
            f"mixed entropy model across the records ({detail}) -- one "
            f"profile is one entropy treatment: the quasi-RRHO of S. Grimme "
            f"and the plain RRHO give different thermal corrections, so the "
            f"dG values are not comparable")
    unknown = [r.key for r in used if r.entropy_model is None]
    if unknown:
        out.append(
            f"entropy model not stated by: {', '.join(sorted(unknown))} -- "
            f"their G carries a thermal correction of unknown treatment; "
            f"re-run with the entropy line in the output or state it")
    return tuple(out)


def _record_warnings(used: Sequence[SpeciesRecord]) -> Tuple[str, ...]:
    """Everything one record says about itself, named by its key."""
    out: list[str] = []
    for record in used:
        for warning in record.warnings:
            out.append(f"{record.key}: {warning}")
        small = [nu for nu in record.imag_cm
                 if abs(nu) < SMALL_IMAG_CM]
        if small and record.kind is Kind.MINIMUM:
            out.append(
                f"{record.key}: small imaginary mode(s) "
                f"{', '.join(f'{nu:.1f}' for nu in small)} cm^-1 on a "
                f"minimum -- a soft rotor, not a saddle")
    return tuple(out)


# --------------------------------------------------------------------------
# the profile

def _delfin_version() -> str:
    """The installed DELFIN version, or ``""`` where there is none."""
    try:
        from delfin import __version__
    except Exception:                      # pragma: no cover - no package
        return ""
    return str(__version__ or "")


def _unit_scale(route: Route) -> float:
    """kcal/mol -> the route's unit, applied once at the very end."""
    if route.units == "kcal/mol":
        return 1.0
    if route.units == "kJ/mol":
        return KCAL_TO_KJ
    raise GibbsProfileError(
        f"route units {route.units!r} is not one of ('kcal/mol', 'kJ/mol')")


def _close_cycles(route: Route) -> Route:
    """*route* with every pathway cut to one turnover of the cycle.

    ``close_cycle`` says the catalyst comes back. The *catalyst* is
    regenerated, the reaction is not undone: the state that closes the cycle
    is the start of the next turnover, at ``G(reference) + dg_r`` with
    ``dg_r`` the free energy of the catalysed reaction (catalyst + product
    minus catalyst + substrate), not at the reference's own 0. One name is
    one point, so a repeated reference can only be drawn and read at 0 -- a
    step uphill by ``|dg_r|`` that no reaction makes. The line therefore ends
    on the catalyst + product state, which already sits at ``dg_r``, and a
    reference written again at the end of a pathway after that minimum is
    dropped here (decided 27.12.2026). A reference right after a saddle is
    kept: it is the catalyst + product state itself, at ``dg_r = 0``. The
    rule is :func:`~.types.ends_on_a_closing_repeat`, shared with
    ``analysis``. ``analysis`` closes the cycle itself: the wrap-around term
    of the span carries ``dg_r``.
    """
    reference = route.reference
    kinds = {state.name: state.kind for state in route.states}

    def kind_of(name: str) -> Kind:
        return kinds.get(name, Kind.MINIMUM)

    closed: list[Pathway] = []
    for pathway in route.pathways:
        states = tuple(pathway.states)
        if ends_on_a_closing_repeat(states, kind_of, reference):
            states = states[:-1]
        closed.append(Pathway(label=pathway.label, states=states))
    return replace(route, pathways=tuple(closed))


def build_profile(route: Route, records: Iterable[SpeciesRecord], *,
                  allow_missing: bool = False) -> Profile:
    """Price every state of *route* from *records*; the profile of the route.

    Raises :class:`~.types.GibbsProfileError` naming the state and the file
    for a route that cannot be priced -- a foreign fragment, an unbalanced
    state, a saddle with two fragments, records at two temperatures, a
    fragment without the energy the route asks for, concentrations under
    ``1atm``, a pathway naming an undefined state. With *allow_missing*, a
    state whose energy cannot be read is left out and named in
    ``Profile.missing`` instead; everything else still refuses -- a missing
    number is a hole a reader can see, a wrong rule is not.

    An uncomputed transition state (no fragments) is neither: it has no
    energy by design, is drawn as a hump, and is left out of ``missing``,
    which is reserved for a number that should have been there.
    """
    by_key = records_by_key(records)
    _check_route(route, by_key)
    reference = route.state(route.reference)

    used: list[SpeciesRecord] = []
    for state in route.states:
        for key in state.fragments:
            used.append(by_key[key])
    _check_temperatures(route, used)
    _check_programs(used)

    scale = _unit_scale(route)
    reference_g = _state_g(reference, route, by_key)
    if reference_g is None:
        raise GibbsProfileError(
            f"reference state {reference.name!r} has no "
            f"{_what(route)} energy from fragment(s) "
            f"{', '.join(reference.fragments)}")

    points: list[ProfilePoint] = []
    missing: list[str] = []
    warnings: list[str] = list(_level_warnings(used))
    warnings.extend(_entropy_warnings(used))
    warnings.extend(_record_warnings(used))

    for state in route.states:
        if not state.computed:
            points.append(ProfilePoint(state=state.name, kind=state.kind,
                                       dg_kcal=None, g_total_eh=None,
                                       fragments=(), warnings=()))
            continue
        refusal = _balance_refusal(state, reference, by_key, route)
        if refusal:
            raise GibbsProfileError(refusal)
        total = _state_g(state, route, by_key)
        if total is None:
            message = (f"state {state.name!r} has no {_what(route)} energy: "
                       f"fragment(s) "
                       f"{', '.join(k for k in state.fragments if not _has(k, route, by_key))}"
                       f" carry none")
            if not allow_missing:
                raise GibbsProfileError(message)
            missing.append(state.name)
            warnings.append(message + " -- left out (allow_missing)")
            continue
        dg = (total - reference_g) * HARTREE_TO_KCAL
        if route.standard_state == "1M":
            dg += _standard_state_shift(state, reference, route)
        points.append(ProfilePoint(state=state.name, kind=state.kind,
                                   dg_kcal=dg * scale, g_total_eh=total,
                                   fragments=tuple(state.fragments),
                                   warnings=_state_warnings(state, by_key)))

    if route.close_cycle:
        route = _close_cycles(route)

    return Profile(route=route, points=tuple(points), records=tuple(used),
                   missing=tuple(missing), warnings=tuple(warnings),
                   delfin_version=_delfin_version())


def _what(route: Route) -> str:
    """What the route reads a fragment's energy from, for a message."""
    if route.energy == "composite":
        return "composite (single point + thermal correction)"
    return "gibbs" if route.energy == "gibbs" else "electronic"


def _has(key: str, route: Route, by_key: Mapping[str, SpeciesRecord]) -> bool:
    """Whether one fragment's energy is readable, as ``_fragment_g`` reads it."""
    record = by_key.get(key)
    if record is None:
        return False
    if route.energy == "gibbs":
        return record.g_eh is not None
    if route.energy == "electronic":
        return record.e_eh is not None
    return bool(route.single_points.get(key))


def _state_warnings(state, by_key: Mapping[str, SpeciesRecord]
                    ) -> Tuple[str, ...]:
    """Warnings about one state, from the records it is made of."""
    out: list[str] = []
    for key in state.fragments:
        record = by_key.get(key)
        if record is None:
            continue
        if state.kind is Kind.MINIMUM and record.kind is Kind.TS:
            out.append(
                f"state {state.name!r} is declared a minimum but its "
                f"fragment {key!r} is a saddle ({len(record.imag_cm)} "
                f"imaginary mode(s))")
    return tuple(out)
