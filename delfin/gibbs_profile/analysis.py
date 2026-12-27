"""The two numbers a profile exists to give: the span and the selectivity.

**Energetic span** (Kozuch & Shaik, Acc. Chem. Res. 2011, 44, 101). The rate
of a catalytic cycle is not set by its tallest barrier: a barrier is measured
from the state before it, the cycle is measured from where it starts, and a
low barrier reached from a high intermediate is slower than a high barrier
reached from a low one. The TOF-determining transition state and intermediate
are the pair with the largest difference, and that difference is the span:

* a step of the cycle: ``delta_e = G(TDTS) - G(TDI) + dg_r`` if the TDTS comes
  before the TDI in the cycle's order (the cycle closes, so the barrier is
  reached the long way round), otherwise just ``G(TDTS) - G(TDI)``;
* a pathway that is not a cycle: the largest rise from an intermediate to any
  later saddle, which is the same difference without the wrap-around.

**Selectivity.** Where pathways leave one shared state through different
saddles, the branch ratio is Boltzmann's over the difference of those saddles'
free energies at the route's temperature. It is a *ratio of rates from the
same starting point*, so it is only defined where the branches do start
together: two saddles with no shared state before them have no ratio, and
``selectivities`` reports none rather than a number measured from nothing.

An uncomputed transition state (a hump) has no energy: it never enters either
number, and a number that would need one is reported with a warning instead.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

from .types import (
    R_KCAL, GibbsProfileError, Kind, Pathway, Profile, Selectivity, Span,
    ends_on_a_closing_repeat,
)

#: A dG difference below this (kcal/mol) is not a difference: two saddles of a
#: branch point that differ by less than rounding are one saddle, and a
#: Boltzmann ratio over 1e-12 is not a prediction.
SAME_ENERGY_KCAL = 1e-9


def _energies(profile: Profile) -> Dict[str, Optional[float]]:
    """Each state's dG in kcal/mol, ``None`` where it has no number."""
    return {point.state: point.dg_kcal for point in profile.points}


def _pathway_states(profile: Profile, pathway: Pathway
                    ) -> List[Tuple[str, Optional[float], Kind]]:
    """``(state, dG, kind)`` along one pathway, in its own order."""
    values = _energies(profile)
    out = []
    for name in pathway.states:
        point = profile.point(name)          # raises for an undefined state
        out.append((name, values.get(name), point.kind))
    return out


def _in_kcal(profile: Profile, value: float) -> float:
    """A number already in the route's unit, returned unchanged.

    The span is a difference of the profile's own ``dg_kcal`` values, so it is
    in whatever unit the profile is in -- ``build_profile`` converts once, at
    the end, and every stored point carries that unit. Converting again here
    squared the factor: a kJ/mol profile reported 385.1 for a 22.0 kcal/mol
    barrier, because 22 * 4.184 * 4.184. The name is kept so a caller reading
    the code sees the unit was considered.
    """
    return value


def _to_kcal(profile: Profile, value: float) -> float:
    """A number in the route's unit, converted to kcal/mol for physics.

    ``build_profile`` puts every stored point in the route's unit, so a
    kJ/mol profile carries kJ. Every place that multiplies or divides by
    ``R_KCAL`` (kcal mol^-1 K^-1) must start from kcal/mol or the ratio is
    off by the 4.184 factor: a 2 kcal/mol gap read as 8.368 kJ/mol gave
    0.999999 / 1e-6 instead of the true 0.967 / 0.033.
    """
    if getattr(profile.route, "units", "kcal/mol") == "kcal/mol":
        return value
    from .types import KCAL_TO_KJ
    return value / KCAL_TO_KJ


def energetic_span(profile: Profile, pathway) -> Span:
    """The energetic span of one pathway (Kozuch & Shaik), in the route's unit.

    ``pathway`` is a :class:`~.types.Pathway` or its label. The TDTS and TDI
    are the pair maximising the span, over every intermediate before every
    saddle; for a cycle (``route.close_cycle``) the wrap-around is included
    with the pathway's reaction free energy ``dg_r``, which is what makes a
    step that is uphill overall the rate-determining one.

    Raises :class:`~.types.GibbsProfileError` when the pathway has no saddle
    with an energy, or fewer than two states with energies: there is no span
    of nothing, and a made-up zero would be quoted as a measured barrier.
    """
    # A pathway object or its label; the object is used as given, so a caller
    # that built one (the dashboard, a test) does not have to put it on the
    # route first.
    if isinstance(pathway, str):
        chosen = next((candidate for candidate in profile.route.pathways
                       if candidate.label == pathway), None)
        if chosen is None:
            raise GibbsProfileError(
                f"the route has no pathway {pathway!r}; it has "
                f"{', '.join(p.label for p in profile.route.pathways)}")
    else:
        chosen = pathway
    states_on = _pathway_states(profile, chosen)
    computed = [(name, dg, kind) for name, dg, kind in states_on
                if dg is not None]
    if len(computed) < 2:
        raise GibbsProfileError(
            f"pathway {chosen.label!r} has {len(computed)} state(s) with an "
            f"energy; a span needs an intermediate and a saddle")
    saddles = [(name, dg) for name, dg, kind in computed if kind is Kind.TS]
    minima = [(name, dg) for name, dg, kind in computed if kind is not Kind.TS]
    if not saddles or not minima:
        raise GibbsProfileError(
            f"pathway {chosen.label!r} has no "
            f"{'saddle' if not saddles else 'intermediate'} with an energy; "
            f"the span is a rise from an intermediate to a saddle")

    close = bool(profile.route.close_cycle)
    dg_r = _reaction_free_energy(
        _one_turnover(states_on, computed, close, profile.route.reference),
        profile, chosen)

    best: Optional[Tuple[float, str, str]] = None
    for index, (saddle_name, saddle_dg) in enumerate(saddles):
        for minimum_name, minimum_dg in minima:
            reachable = _reaches(profile, chosen, minimum_name, saddle_name,
                                 close)
            if not reachable:
                continue
            rise = saddle_dg - minimum_dg
            if reachable == "cycle":
                # The cycle closes: a saddle that comes before the
                # intermediate is reached the long way round, through dg_r.
                rise += dg_r
            if best is None or rise > best[0] + SAME_ENERGY_KCAL:
                best = (rise, saddle_name, minimum_name)
    if best is None or best[0] <= SAME_ENERGY_KCAL:
        raise GibbsProfileError(
            f"pathway {chosen.label!r} has no rise from an intermediate to a "
            f"later saddle that is above zero: every state is at or below the "
            f"one before it, so there is no barrier to report")

    delta_e, tdts, tdi = best
    return Span(pathway=chosen.label, tdts=tdts, tdi=tdi,
                delta_e=delta_e, dg_r=dg_r)


def _reaches(profile: Profile, pathway: Pathway, minimum_name: str,
             saddle_name: str, close: bool) -> Optional[str]:
    """How *saddle_name* is reached from *minimum_name*: ``"direct"``,
    ``"cycle"`` (the long way round, through ``dg_r``) or ``None``.

    An uncomputed saddle splits the pathway. It has no energy, so no number of
    its own, but its position is still known -- and it is a barrier:
    ``G(Int1)`` and ``G(TS2)`` on the two sides of it are not one rise, because
    the state between them is unknown. A span taken across the gap would report
    the later saddle's height over an earlier minimum as if that barrier had
    been computed, which is the one number this must never invent. The
    pathway's segments are therefore treated separately, and
    :func:`analyse` reports the ends that lost their span with a warning.
    """
    order = [name for name, _dg, _kind in _pathway_states(profile, pathway)]
    after = order.index(saddle_name) > order.index(minimum_name)
    if not after and not close:
        # Not a cycle: only a saddle that follows the intermediate can be
        # reached from it, and only a rise is a barrier.
        return None
    low, high = sorted((order.index(minimum_name), order.index(saddle_name)))
    # The states actually travelled: forward, the arc between the two; round
    # the cycle, from the intermediate to the end and from the start to the
    # saddle -- the complement of the direct arc, which is never crossed.
    travelled = (order[low + 1:high] if after
                 else order[high + 1:] + order[:low])
    for name in travelled:
        if _is_uncomputed(profile, pathway, name):
            return None
    return "cycle" if not after else "direct"


def _is_uncomputed(profile: Profile, pathway: Pathway, name: str) -> bool:
    """Whether *name* on *pathway* is a saddle nobody computed."""
    for state_name, dg, kind in _pathway_states(profile, pathway):
        if state_name == name:
            return dg is None and kind is Kind.TS
    return False


def _one_turnover(states_on: Sequence[Tuple[str, Optional[float], Kind]],
                  computed: Sequence[Tuple[str, float, Kind]], close: bool,
                  reference: str) -> Sequence[Tuple[str, float, Kind]]:
    """*computed* without the closing state of a closed cycle.

    ``build_profile`` already ends a closed pathway on its catalyst + product
    state; a pathway that still repeats the reference after that minimum (a
    profile built by hand, or read from an export made before 27.12.2026) is
    cut here. That repeated state is the start of the *next* turnover: its
    free energy is ``G(first) + dg_r``, not the stored point of the
    reference, which is the same name and therefore reads 0. Measuring
    ``dg_r`` to it gave 0 for every closed cycle, and the wrap-around term of
    the span (Kozuch & Shaik) dropped out.

    The rule is :func:`~.types.ends_on_a_closing_repeat` on the whole line
    (*states_on*, humps included): a reference right after a saddle is the
    catalyst + product state at ``dg_r = 0`` and stays.
    """
    names = [name for name, _dg, _kind in states_on]
    kinds = {name: kind for name, _dg, kind in states_on}
    if close and ends_on_a_closing_repeat(
            names, lambda name: kinds.get(name, Kind.MINIMUM), reference) \
            and computed and computed[-1][0] == reference:
        return computed[:-1]
    return computed


def _reaction_free_energy(computed: Sequence[Tuple[str, float, Kind]],
                          profile: Profile, pathway: Pathway) -> float:
    """The pathway's own dG: last minimum minus first state, in the route's unit.

    The *last minimum*, not the last state: a pathway that ends on a saddle
    (an uncomputed TS drawn as a hump, or a saddles-only route) would
    otherwise measure to the barrier and report a reaction energy that no
    product has. For a closed cycle the caller passes one turnover
    (:func:`_one_turnover`), so the last minimum is the catalyst + product
    state and not a repeated reference.
    """
    first = computed[0][1]
    minima = [dg for _name, dg, kind in computed if kind is not Kind.TS]
    last = minima[-1] if minima else computed[-1][1]
    return last - first


# --------------------------------------------------------------------------
# selectivity

def boltzmann_shares(ddg_kcal: Sequence[float], temperature_k: float
                     ) -> Tuple[float, ...]:
    """Boltzmann fractions over differences of free energy, at *temperature_k*.

    ``share_i = exp(-ddG_i / RT) / sum_j exp(-ddG_j / RT)``, computed against
    the lowest entry so the exponentials never overflow. Two saddles 2.0
    kcal/mol apart at 298.15 K give 0.967 / 0.033 -- a 30:1 branch ratio, which
    is why a profile is worth building for selectivity at all.
    """
    if not ddg_kcal:
        return ()
    t = float(temperature_k)
    if t <= 0:
        raise GibbsProfileError(
            f"temperature {t} K: a Boltzmann ratio needs a temperature above "
            f"zero")
    lowest = min(float(value) for value in ddg_kcal)
    weights = [math.exp(-(float(value) - lowest) / (R_KCAL * t))
               for value in ddg_kcal]
    # R_KCAL is kcal/(mol K), so every *value* above must be in kcal/mol.
    # The profile stores its points in the route's unit; callers convert
    # with :func:`_to_kcal` before calling here, and never pass kJ.
    total = sum(weights)
    return tuple(weight / total for weight in weights)


def _branch_points(profile: Profile) -> Dict[str, List[str]]:
    """The state each group of competing saddles leaves, and those saddles.

    Two saddles compete when the pathways through them share a state *before*
    them -- the same intermediate, the same educt -- and differ after it. The
    shared state is the branch point, and it is the last state the competing
    lines have in common: comparing two saddles that are reached from
    different intermediates compares two different reactions.
    """
    saddles = {point.state for point in profile.points
               if point.kind is Kind.TS and point.dg_kcal is not None}
    groups: Dict[Tuple[str, ...], List[str]] = {}
    for pathway in profile.route.pathways:
        competing = [name for name in pathway.states if name in saddles]
        if not competing:
            continue
        groups.setdefault(tuple(competing), []).extend(competing)

    out: Dict[str, List[str]] = {}
    for _key, names in groups.items():
        for name in dict.fromkeys(names):
            point = _branch_point_of(profile, name)
            if point is None:
                continue
            out.setdefault(point, [])
            if name not in out[point]:
                out[point].append(name)
    return {point: sorted(names) for point, names in out.items()
            if len(names) > 1}


def _branch_point_of(profile: Profile, saddle: str) -> Optional[str]:
    """The last state before *saddle* that every pathway through it shares."""
    shared: Optional[List[str]] = None
    for pathway in profile.route.pathways:
        if saddle not in pathway.states:
            continue
        before = list(pathway.states[:pathway.states.index(saddle)])
        if shared is None:
            shared = before
        else:
            shared = [name for name in shared if name in before]
    if not shared:
        return None
    return shared[-1]


def selectivities(profile: Profile) -> List[Selectivity]:
    """Branch ratios at every branch point, lowest saddle first.

    Only saddles that start from the same state are compared, and only those
    with an energy: an uncomputed saddle cannot compete, and a saddle reached
    from a different intermediate is a different reaction. A branch point with
    fewer than two priced saddles produces no row -- there is no ratio to
    report, and a ratio of one against nothing reads as "only one product".
    """
    values = _energies(profile)
    out: List[Selectivity] = []
    for point, names in sorted(_branch_points(profile).items()):
        priced = [name for name in names if values.get(name) is not None]
        if len(priced) < 2:
            continue
        priced.sort(key=lambda name: (values[name], name))
        lowest = values[priced[0]]
        ddg = tuple(float(values[name]) - float(lowest) for name in priced)
        # The stored values are in the route's unit; Boltzmann needs kcal/mol.
        shares = boltzmann_shares(tuple(_to_kcal(profile, d) for d in ddg),
                                  profile.route.temperature_k)
        out.append(Selectivity(branch_point=point, states=tuple(priced),
                               ddg=ddg, share=shares))
    return out


# --------------------------------------------------------------------------
# the whole analysis

def analyse(profile: Profile) -> Profile:
    """The profile with its spans and selectivities filled in.

    A span that cannot be computed -- a pathway whose every saddle is a hump,
    a pathway with no intermediate -- is *reported with a warning* and left
    out of ``spans``. The other numbers of the profile are still true, so the
    figure is still worth drawing; what must not happen is a span of zero,
    silently, where nothing was measured.
    """
    from dataclasses import replace

    spans: List[Span] = []
    warnings: List[str] = list(profile.warnings)
    for pathway in profile.route.pathways:
        # allow_missing left these states out of ``points``: no span runs
        # through a state that has no number, and none is claimed for it.
        absent = [name for name in pathway.states if name in profile.missing]
        if absent:
            warnings.append(
                f"pathway {pathway.label!r}: {', '.join(absent)} missing "
                f"(no energy read); no energetic span for this line")
            continue
        computed = [profile.point(name) for name in pathway.states]
        humps = [point.state for point in computed
                 if point.kind is Kind.TS and point.dg_kcal is None]
        if humps:
            warnings.append(
                f"pathway {pathway.label!r}: {', '.join(humps)} was never "
                f"computed; no span is drawn through it and any span quoted "
                f"for this line is a lower bound")
        if profile.route.close_cycle and computed \
                and computed[-1].kind is Kind.TS:
            # A closed cycle needs its catalyst + product state: dg_r is read
            # there. Without one after the last saddle it falls back to the
            # last minimum, which is an intermediate, not the product.
            minima = [point.state for point in computed
                      if point.kind is not Kind.TS
                      and point.dg_kcal is not None]
            warnings.append(
                f"pathway {pathway.label!r}: the closed cycle ends on the "
                f"saddle {computed[-1].state}, with no catalyst + product "
                f"state after it; dg_r is read from "
                f"{minima[-1] if minima else 'no minimum'} -- add the product "
                f"state, or the reference if the cycle is thermoneutral")
        try:
            spans.append(energetic_span(profile, pathway))
        except GibbsProfileError as exc:
            warnings.append(f"pathway {pathway.label!r}: no energetic span "
                            f"({exc})")
    # A saddle with no energy at a branch point that has a ratio: the ratio
    # is only over the priced channels, and the missing one may compete.
    branches = _branch_points(profile)
    for point in profile.points:
        if point.kind is not Kind.TS or point.dg_kcal is not None:
            continue
        at = _branch_point_of(profile, point.state)
        if at in branches:
            warnings.append(
                f"branch point {at!r}: {point.state} has no energy; the "
                f"selectivity compares only {', '.join(branches[at])} and "
                f"leaves out a channel that may compete")
    return replace(profile, spans=tuple(spans),
                   selectivities=tuple(selectivities(profile)),
                   warnings=tuple(dict.fromkeys(warnings)))
