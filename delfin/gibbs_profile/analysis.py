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
    """A kcal/mol number in the route's unit.

    The span is computed in kcal/mol (the constant in ``R_KCAL`` and every
    textbook value are) and reported in the unit the profile's other numbers
    are in, so a reader never has to convert one figure's axis in their head.
    """
    if profile.route.units == "kJ/mol":
        from .types import KCAL_TO_KJ
        return value * KCAL_TO_KJ
    return value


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
    states = profile.route.pathways if isinstance(pathway, str) else (pathway,)
    chosen = None
    for candidate in profile.route.pathways:
        if isinstance(pathway, str) and candidate.label == pathway:
            chosen = candidate
        elif not isinstance(pathway, str):
            chosen = pathway
    if isinstance(pathway, str) and chosen is None:
        raise GibbsProfileError(
            f"true route has no pathway {pathway!r}; it has "
            f"{', '.join(p.label for p in profile.route.pathways)}")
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

    dg_r = _reaction_free_energy(computed, profile, chosen)
    close = bool(profile.route.close_cycle)
    order = [name for name, dg, kind in computed]

    best: Optional[Tuple[float, str, str]] = None
    for index, (saddle_name, saddle_dg) in enumerate(saddles):
        for minimum_name, minimum_dg in minima:
            rise = saddle_dg - minimum_dg
            if close:
                # The cycle closes: a saddle that comes before the
                # intermediate is reached the long way round, through dg_r.
                if order.index(saddle_name) < order.index(minimum_name):
                    rise += dg_r
            else:
                # Not a cycle: only a saddle that follows the intermediate can
                # be reached from it, and only a rise is a barrier.
                if order.index(saddle_name) < order.index(minimum_name):
                    continue
            if best is None or rise > best[0] + SAME_ENERGY_KCAL:
                best = (rise, saddle_name, minimum_name)
    if best is None or best[0] <= SAME_ENERGY_KCAL:
        raise GibbsProfileError(
            f"pathway {chosen.label!r} has no rise from an intermediate to a "
            f"later saddle that is above zero: every state is at or below the "
            f"one before it, so there is no barrier to report")

    delta_e, tdts, tdi = best
    return Span(pathway=chosen.label, tdts=tdts, tdi=tdi,
                delta_e=_in_kcal(profile, delta_e),
                dg_r=_in_kcal(profile, dg_r))


def _reaction_free_energy(computed: Sequence[Tuple[str, float, Kind]],
                          profile: Profile, pathway: Pathway) -> float:
    """The pathway's own dG: last state minus first, in kcal/mol."""
    first = computed[0][1]
    last = computed[-1][1]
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
    values = _energies(profile)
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
        shares = boltzmann_shares(ddg, profile.route.temperature_k)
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
        computed = [profile.point(name) for name in pathway.states]
        priced = [point for point in computed if point.dg_kcal is not None]
        humps = [point.state for point in computed
                 if point.kind is Kind.TS and point.dg_kcal is None]
        if humps:
            warnings.append(
                f"pathway {pathway.label!r}: {', '.join(humps)} was never "
                f"computed; no span is drawn through it and any span quoted "
                f"for this line is a lower bound")
        try:
            spans.append(energetic_span(profile, pathway))
        except GibbsProfileError as exc:
            warnings.append(f"pathway {pathway.label!r}: no energetic span "
                            f"({exc})")
    return replace(profile, spans=tuple(spans),
                   selectivities=tuple(selectivities(profile)),
                   warnings=tuple(dict.fromkeys(warnings)))
