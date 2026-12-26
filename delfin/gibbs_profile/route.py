"""The route: which records are which state, in which order, on which line.

``propose_route(records)`` reads a folder of finished calculations and says
what the reaction probably is -- the full composition most candidates share
is the educt, smaller candidates are combined into states that add up to it,
the states are put in reaction order from the folder hints, and the saddles
of one index become branches of one pathway.

It is a *proposal*, not an answer: every heuristic that could be wrong is
written into the YAML as a comment next to the thing it decided, so the
person editing the file can see what was assumed and what to check. The two
that matter most:

* ``# CHECK`` on a state whose combination of records was not unique -- the
  same composition can be reached from two sets of fragments, and the route
  picked one;
* a ``ts`` state with no fragments, which is a step nobody computed: drawn as
  a hump, no energy, no column.

``load_route`` / ``dump_route`` are the YAML form of :class:`~.types.Route`,
``validate_route`` the problems a person should fix -- the same list
``energies.build_profile`` refuses on, held in
:func:`delfin.gibbs_profile.energies.route_problems` so the two cannot
disagree.
"""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .types import (
    SCHEMA, GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State,
)

#: A candidate for a state: an optimised structure with frequencies, not a
#: copy of one that was already read.
CANDIDATE_CALCS = ("opt", "optts")

#: Folder names that say what a record is, in the order a route reads.
#: Matched case-insensitively anywhere in the key, so both
#: ``indolizine/SM/indolizine`` and ``SM/rhodium-carbene`` are found.
HINTS = {
    "educt": 0, "sm": 0, "reactant": 0, "start": 0,
    "ts1": 10, "ts-1": 10, "ts_1": 10,
    "int1": 20, "int-1": 20, "int_1": 20, "intermediate1": 20,
    "ts2": 30, "ts-2": 30, "ts_2": 30,
    "int2": 40, "int-2": 40, "int_2": 40, "intermediate2": 40,
    "ts3": 50, "ts-3": 50, "ts_3": 50,
    "prod": 90, "product": 90, "produkt": 90, "final": 90,
}

#: How a state's name is written in the proposal.
_STATE_SUFFIXES = ("_ET", "_TS", "_MIN", ".out", ".xyz")
_DIGITS = re.compile(r"(\d+)")

#: A saddle named as its own token inside a folder segment: ``TS``, ``TS-2``,
#: ``ts_1``, ``TS1a``, ``1_TS`` (bounded by non-alphanumerics), ``OptTS``, or the
#: unambiguous prefixes ``saddle`` / ``transition``. See :func:`_is_ts`.
_TS_SEGMENT = re.compile(
    r"(?<![a-z0-9])(?:optts|ts)(?:[- _]?(?:\d+[a-z]{0,2}\d*|(?:opt|guess)\d*"
    r"|[a-z]{1,2}\d*))?(?![a-z0-9])"
    r"|(?<![a-z0-9])(?:saddle|transition)",
    re.IGNORECASE)


def _key_parts(key: str) -> List[str]:
    """The segments of a fragment key, lowercased, without a file prefix."""
    return [part for part in key.replace("\\", "/").split("/") if part]


def _hint_rank(key: str) -> Optional[float]:
    """Where in the reaction the key's folder hints put it; ``None`` unhinted.

    A ``TS`` folder first, then the ``SM``/``PROD`` word, then a bare number:
    ``TS-2-like-face-to-E`` is a saddle of the second step, and every saddle
    of the same index belongs to the same step. A folder that carries no hint
    gets no rank, so an unknown name never silently becomes step 1.

    Only a *whole* segment is read, never a substring of the file's name: a
    key whose last segment is ``final_OptTS_TS-2-E`` is hinted by its
    ``TS-2-E`` folder, and ``Int-1`` is a minimum between ``TS-1`` and
    ``TS-2``. Reading substrings put every optimum after every saddle, which
    turned a two-step route into a hump nobody computed.
    """
    for part in _key_parts(key)[:-1] or _key_parts(key):
        low = part.lower()
        if low in HINTS:
            return float(HINTS[low])
    for part in _key_parts(key)[:-1] or _key_parts(key):
        low = part.lower()
        if re.fullmatch(r"(?:ts|saddle)[-_ ]?(\d+).*", low):
            return 10.0 + 20.0 * (_index_of(low) - 1)
        if re.fullmatch(r"(?:int|intermediate)[-_ ]?(\d+).*", low):
            return 20.0 + 20.0 * (_index_of(low) - 1)
    # A branch's own folder: ``PROD-ba``, ``PROD-bb``, ``SM-cat``, ``educt-A``.
    # The branch suffix says which line of the route a state is on, never where
    # in the reaction it sits, so it is stripped before the hint table is read
    # a second time. Without this, ``PROD-ba`` matched no whole segment and got
    # the unhinted minimum's rank (45), which collides with every other product
    # and makes ``_sanity_check_order`` refuse a folder whose names are fine.
    for part in _key_parts(key)[:-1] or _key_parts(key):
        head = _branch_head(part.lower())
        if head is not None and head in HINTS:
            return float(HINTS[head])
    return None


#: A state folder's branch suffix: ``PROD-ba`` -> ``PROD``, ``TS-1-aa`` ->
#: ``TS-1``, ``PROD_bb`` -> ``PROD``. Two or more letters after the separator,
#: because ``TS-1`` and ``Int-1`` are the *step* number, not a branch: a
#: single-digit suffix is left alone so ``TS-1-aa`` still reads as step 1.
_BRANCH_SUFFIX = re.compile(r"^([a-z]+(?:[-_ ]\d+)?)[-_ ]([a-z]{2,})$")


def _branch_head(low: str) -> Optional[str]:
    """``PROD-ba`` -> ``PROD``; ``None`` when the segment carries no branch."""
    found = _BRANCH_SUFFIX.match(low)
    return found.group(1) if found else None


def _index_of(text: str) -> int:
    """The step number a name carries (``TS-2`` -> 2, ``TS-1-like`` -> 1)."""
    found = _DIGITS.search(text)
    return int(found.group(1)) if found else 1


def _is_ts(key: str) -> bool:
    """True when a *whole token* of a key segment names a saddle.

    The name says ``TS``, ``Saddle`` or ``Transition`` as its own token, with
    an optional step label: ``TS-2-E``, ``TS1a``, ``TS12ab``, ``TSopt``,
    ``TSguess``, ``TSa``, ``saddlepoint``, ``1_TS``. A bare
    substring test matched ``products``, ``reactants``, ``outputs``,
    ``results`` and ``paths`` -- folders that hold ordinary minima -- and
    typed their state as a transition state, which ``route_problems`` then
    refused. ``ts`` therefore counts only at a token boundary (so ``ucts``
    inside ``products`` does not); ``saddle`` and ``transition`` are long
    enough to be unambiguous as prefixes.
    """
    return any(_TS_SEGMENT.search(part) for part in _key_parts(key))


def _state_name(key: str) -> str:
    """A readable state name from a fragment key: its last segment.

    A discovery leaves the calculation's own file stub in the key
    (``.../TS-2-E/final/final_OptTS_TS-2-E`` once the ``final/`` level and the
    ``final_`` prefix are removed), and that stub repeats what the folder
    already says; the folder name is what a person calls the state.
    """
    parts = _key_parts(key)
    name = parts[-2] if len(parts) > 1 else (parts[-1] if parts else key)
    for suffix in _STATE_SUFFIXES:
        if name.lower().endswith(suffix.lower()):
            name = name[: -len(suffix)]
    leftover = name
    for prefix in ("final_", "OptTS_", "Opt_"):
        if leftover.lower().startswith(prefix.lower()):
            leftover = leftover[len(prefix):]
    return leftover or name or key


def _formula_counts(formula: str) -> Counter:
    """Element counts of a formula string; the reading energies.py uses."""
    from .energies import formula_counts
    return formula_counts(formula)


def _composition(records: Sequence[SpeciesRecord]) -> Tuple[Counter, int]:
    counts: Counter = Counter()
    charge = 0
    for record in records:
        counts.update(_formula_counts(record.formula))
        charge += int(record.charge or 0)
    return counts, charge


def _composition_key(records: Sequence[SpeciesRecord]) -> Tuple:
    counts, charge = _composition(records)
    return (tuple(sorted(counts.items())), charge)


# --------------------------------------------------------------------------
# proposing a route

def candidates(records: Iterable[SpeciesRecord]) -> List[SpeciesRecord]:
    """The records that can be a state: optimised, with frequencies, unique.

    A single point has no geometry of its own to be a state at, a duplicate is
    a copy of a structure that is already here, and a record the frequencies
    could not classify is not offered -- the person would have to guess what
    it is, which is the thing the package refuses to do.
    """
    out: List[SpeciesRecord] = []
    for record in records:
        if record.duplicate_of:
            continue
        if record.calc not in CANDIDATE_CALCS:
            continue
        if not record.imag_cm and not record.formula:
            continue
        out.append(record)
    return out


def _full_composition(pool: Sequence[SpeciesRecord]) -> Tuple[Counter, int]:
    """The composition most candidates share: the reaction's own stoichiometry.

    The educt complex is the biggest thing in the folder and it appears more
    than once (educt, intermediates, saddles, products are all the same total
    composition), so the mode of the compositions is the answer and a lone
    stray structure cannot move it.
    """
    counts = Counter(_composition_key([record]) for record in pool)
    if not counts:
        return Counter(), 0
    best = max(counts.items(), key=lambda item: (item[1], sum(dict(item[0][0]).values())))
    return Counter(dict(best[0][0])), best[0][1]


def _size(counts: Counter) -> int:
    return sum(int(v) for v in counts.values())


def _combinations(pool: Sequence[SpeciesRecord], target: Counter,
                  charge: int, limit: int = 40) -> List[Tuple[SpeciesRecord, ...]]:
    """Every set of pool records whose compositions add up to *target*.

    Small pool sizes (a folder has tens of records) make this a bounded
    search: the smallest fragment first, then the rest of the target, which
    finds the exact combinations without enumerating subsets. More than
    *limit* answers means the folder cannot distinguish them, and the caller
    flags the state ``# CHECK``.
    """
    usable = [r for r in pool if _formula_counts(r.formula)]
    found: List[Tuple[SpeciesRecord, ...]] = []
    seen: set = set()

    def walk(start: int, remaining: Counter, remaining_charge: int,
             chosen: Tuple[SpeciesRecord, ...]) -> None:
        if len(found) > limit:
            return
        if not +remaining:
            if remaining_charge == 0:
                tier = tuple(sorted(r.key for r in chosen))
                if tier not in seen:
                    seen.add(tier)
                    found.append(chosen)
            return
        for index in range(start, len(usable)):
            record = usable[index]
            counts = _formula_counts(record.formula)
            if any(counts[e] > remaining[e] for e in counts):
                continue
            walk(index + 1, remaining - counts,
                 remaining_charge - int(record.charge or 0), chosen + (record,))

    walk(0, Counter(target), charge, ())
    return found


def _single_fragment_states(pool: Sequence[SpeciesRecord], target: Counter,
                            charge: int) -> List[State]:
    """One state per record that already has the full composition."""
    out = []
    for record in pool:
        if _composition_key([record]) != (tuple(sorted(target.items())), charge):
            continue
        out.append(State(name=_state_name(record.key),
                         fragments=(record.key,),
                         kind=record.kind))
    return out


def _combined_states(pool: Sequence[SpeciesRecord], target: Counter,
                     charge: int, taken: set
                     ) -> Tuple[List[State], Dict[str, str]]:
    """States built from several smaller records, and their ``# CHECK`` notes.

    A folder is the hint: the records under one folder are the fragments of
    one state, and the folder's name is that state's name -- ``SM`` holds the
    educt's two molecules, ``PROD`` the products'. A folder whose records do
    not add up to the full composition is not made into a state of its own (it
    is one piece of the state) and is completed instead with the smallest
    exact solution that finishes it.

    Two equally short ways to complete the same state is exactly the case a
    person has to look at, so it is written as ``# CHECK`` beside the state
    rather than resolved silently.
    """
    small = [r for r in pool if r.key not in taken
             and _composition_key([r]) != (tuple(sorted(target.items())), charge)]
    if not small:
        return [], {}
    states: List[State] = []
    notes: Dict[str, str] = {}
    used: set = set()

    # A set of records is a state when it adds up to the full composition and
    # it is what one folder says it is (the folder is the state's name).
    by_folder: Dict[str, List[SpeciesRecord]] = defaultdict(list)
    for record in small:
        parts = _key_parts(record.key)
        folder = parts[1] if len(parts) > 1 else parts[0]
        by_folder[folder].append(record)

    for folder, group in sorted(by_folder.items()):
        keys = tuple(sorted(r.key for r in group))
        if any(key in used for key in keys):
            continue
        if _composition_key(group) == (tuple(sorted(target.items())), charge):
            states.append(State(name=folder, fragments=keys,
                                kind=Kind.TS if _is_ts(folder) else Kind.MINIMUM))
            used.update(keys)
            continue
        if len(group) == 1 and not _is_ts(folder):
            # One molecule of a bigger state: left to the pass below, which
            # completes it with the other piece and keeps the other piece's
            # folder as part of the state.
            continue
        remaining = Counter(target)
        for record in group:
            remaining.subtract(_formula_counts(record.formula))
        group_charge = sum(int(r.charge or 0) for r in group)
        rest = [r for r in small
                if r.key not in keys and r.key not in used]
        solutions = [s for s in _combinations(rest, remaining,
                                              charge - group_charge)
                     if not ({r.key for r in s} & (used | set(keys)))]
        if not solutions:
            continue
        solutions.sort(key=lambda s: (len(s), [r.key for r in s]))
        best = solutions[0]
        all_keys = tuple(sorted(keys + tuple(r.key for r in best)))
        states.append(State(name=folder, fragments=all_keys,
                            kind=Kind.TS if _is_ts(folder) else Kind.MINIMUM))
        used.update(all_keys)
        if len(solutions) > 1 and len(solutions[1]) == len(solutions[0]):
            other = ", ".join(sorted(r.key for r in solutions[1]))
            notes[folder] = (f"# CHECK: {folder} can also be completed by "
                             f"{other}; this proposal picked "
                             f"{', '.join(r.key for r in best)}")

    leftover = [r for r in small if r.key not in used]
    for record in leftover:
        if record.key in used:
            continue
        remaining = Counter(target) - _formula_counts(record.formula)
        solutions = [s for s in _combinations(leftover, remaining,
                                              charge - int(record.charge or 0))
                     if s and record.key in {r.key for r in s}
                     and not ({r.key for r in s} & used)]
        if not solutions:
            continue
        # The shortest combination first; two equally short ones are exactly
        # the case a person has to look at.
        solutions.sort(key=lambda s: (len(s), [r.key for r in s]))
        best = solutions[0]
        keys = tuple(sorted(r.key for r in best))
        name = _state_name(best[0].key)
        states.append(State(name=name, fragments=keys,
                            kind=Kind.TS if any(_is_ts(r.key) for r in best)
                            else Kind.MINIMUM))
        used.update(keys)
        if len(solutions) > 1 and len(solutions[1]) == len(solutions[0]):
            other = ", ".join(sorted(r.key for r in solutions[1]))
            notes[name] = (f"# CHECK: {target_text(target, charge)} can also "
                           f"be built from {other}; this proposal picked "
                           f"{', '.join(keys)}")
    return states, notes


def target_text(counts: Counter, charge: int) -> str:
    """A composition back as a formula string, for a comment."""
    from delfin.agent.energy_profile import formula
    return formula(counts, charge)


def _rank(state: State, records: Dict[str, SpeciesRecord]) -> float:
    """Where a state sits in the reaction, from the hints its fragments carry."""
    ranks = [r for r in (_hint_rank(key) for key in state.fragments) if r is not None]
    if ranks:
        return min(ranks)
    # A state nobody hinted: read its own name before giving up on the order.
    own = _hint_rank(state.name)
    if own is not None:
        return own
    # Nothing to go on: a saddle goes just after everything hinted (between
    # the last minimum and the products), a minimum after everything, never to
    # the front where it would be read as the educt.
    return 35.0 if state.kind is Kind.TS else 45.0


def _record_rank(state: State, records: Mapping[str, SpeciesRecord]) -> float:
    """The rank of the single record a state is, or :func:`_rank` if it is not one."""
    if len(state.fragments) == 1:
        hinted = _hint_rank(state.fragments[0])
        if hinted is not None:
            return hinted
    return _rank(state, records)


def _sanity_check_order(states: Sequence[State], records: Dict[str, SpeciesRecord]) -> None:
    """Refuse an order a person would have to unguess.

    Minima and saddles alternate along a route; a minimum whose rank is not
    between the saddles around it means the folder's hints were not enough to
    place it. Proposing it anyway puts the state in a column where it does not
    belong -- a figure that looks finished and is of another mechanism -- so
    the proposal says what it could not work out and the person names the
    order in the file.
    """
    ranks = [_record_rank(state, records) for state in states]
    if ranks != sorted(ranks):
        raise GibbsProfileError(
            "the folder's names do not put these states in one reaction "
            "order: " + ", ".join(f"{s.name} ({_record_rank(s, records):g})"
                                  for s in states)
            + ". Name the states in reaction order in the route file, or "
              "rename the folders to carry SM / TS-1 / Int-1 / TS-2 / PROD.")


def _derive_compositions(states: Sequence[State], target: Counter, charge: int,
                         records: Mapping[str, SpeciesRecord]) -> List[State]:
    """Put the composition a state does not have into its label.

    A state that is not made of the full composition -- a step that was never
    computed, a partial route of a bigger scheme -- is refused by
    ``energies.build_profile`` against the reference, and the person has to
    know that before they draw it. The label says what it is, on the figure
    and in every warning list.
    """
    from delfin.agent.energy_profile import formula

    out: List[State] = []
    for state in states:
        if not state.computed:
            out.append(state)
            continue
        counts: Counter = Counter()
        total_charge = 0
        for key in state.fragments:
            record = records.get(key)
            if record is None:
                continue
            counts.update(_formula_counts(record.formula))
            total_charge += int(record.charge or 0)
        if (tuple(sorted(counts.items())), total_charge) == (
                tuple(sorted(target.items())), charge):
            out.append(state)
            continue
        note = (f"# CHECK: pseudo-first-order, {formula(counts, total_charge)} "
                f"carries no new fragment; {formula(counts, total_charge)} is not the "
                f"composition of the reference ({formula(target, charge)}), "
                f"so this route does not close")
        label = f"{state.label}. {note}" if state.label else note
        out.append(State(state.name, state.fragments, state.kind, label))
    return out


def _separated(states: Sequence[State], records: Dict[str, SpeciesRecord]
               ) -> List[State]:
    """Give two states that would share a column distinct ranks.

    A minimum whose rank equals the saddle's around it (no ``Int-1`` folder,
    only ``TS-1`` and ``TS-2``) would sort beside the saddle and read as a
    second branch of it. It is placed just before the saddle it precedes,
    which is where a reaction with one intermediate puts it.
    """
    by_rank: Dict[float, List[State]] = defaultdict(list)
    for state in states:
        by_rank[_record_rank(state, records)].append(state)
    collision = {rank for rank, group in by_rank.items()
                 if len({s.kind for s in group}) > 1}
    if not collision:
        return list(states)
    out: List[State] = []
    for state in states:
        rank = _record_rank(state, records)
        if rank in collision and state.kind is not Kind.TS:
            out.append(State(state.name, state.fragments, Kind.MINIMUM,
                             state.label + (" # CHECK" if state.label else
                                            "# CHECK: no folder names this step; "
                                            "placed before the saddle "
                                            "after it")))
        else:
            out.append(state)

    def order(state: State) -> Tuple[float, int, str]:
        bump = 0.5 if (state.kind is not Kind.TS and
                       _record_rank(state, records) in collision) else 0.0
        return (_record_rank(state, records) + bump,
                0 if state.kind is not Kind.TS else 1, state.name)
    return sorted(out, key=order)


def _step(state: State, records: Mapping[str, SpeciesRecord]) -> int:
    """The reaction step a saddle belongs to; branches of one step share it."""
    for key in state.fragments:
        for part in _key_parts(key):
            low = part.lower()
            if re.fullmatch(r"(?:ts|saddle)[-_ ]?(\d+).*", low):
                return _index_of(low)
    return _index_of(state.name)


def _ordered(states: Sequence[State], records: Mapping[str, SpeciesRecord]
             ) -> List[State]:
    """States in reaction order -- the column order of the profile.

    Hints first, then minima before the saddle that follows them, then the
    name, so the order is stable for the same folder and a person's edit of
    the file is what changes it. Two states whose hints collide are separated
    first (:func:`_separated`), because a collision is a column the person
    would have to unguess.
    """
    return _separated(states, records)


def _siblings(before: State, after: State, saddles: Sequence[State],
              records: Dict[str, SpeciesRecord]) -> bool:
    """Whether two minima are branches of ONE branch point, not two steps.

    ``PROD-ba`` and ``PROD-bb`` sit at the same rank: they are where two lines
    of the route end, both reached through the same saddle. Nothing is missing
    between them, so no hump belongs there. Two minima of *different* ranks are
    two steps in a row, and a hump between them is the uncomputed barrier this
    function must not suppress.

    The branch point is the last saddle step ranked before them; a minimum
    with no saddle before it at all is not downstream of a branch. Earlier
    steps do not count: a route whose step 1 also branched (``TS-1-aa`` ..
    ``TS-1-ad`` into one ``Int-1``) still ends in two sibling products of
    step 2.
    """
    if _record_rank(before, records) != _record_rank(after, records):
        return False
    rank = _record_rank(before, records)
    upstream = [s for s in saddles if _record_rank(s, records) < rank]
    if not upstream:
        return False
    last = max(_record_rank(s, records) for s in upstream)
    # Both minima hang off the same (last) saddle step: that is a branch, and
    # both products of it are terminal states.
    return len({_step(s, records) for s in upstream
                if _record_rank(s, records) == last}) == 1


def _insert_missing_saddles(states: Sequence[State], records: Dict[str, SpeciesRecord]
                            ) -> Tuple[List[State], List[str]]:
    """Two minima in a row with no saddle between them: a step nobody computed.

    Every step of a route is a minimum, a saddle, a minimum. Where the ordered
    states go from a minimum straight to the next minimum, the barrier between
    them was never calculated -- the proposal writes it as a TS state without
    fragments, half way between the two, which is a hump on the figure and no
    number anywhere (``energies.build_profile`` gives it ``dg_kcal = None``).

    A step with two or more saddles is *not* this case: those are branches of
    one step and they are kept as they are.
    """
    out: List[State] = list(states)
    names: List[str] = []
    # In reaction order, never in the order they happened to be built.
    minima = sorted((state for state in out if state.kind is not Kind.TS),
                    key=lambda state: (_record_rank(state, records),
                                       state.name))
    saddles = [state for state in out if state.kind is Kind.TS]
    if len(minima) < 2:
        return out, names

    ranked = sorted(out, key=lambda state: (_record_rank(state, records),
                                            0 if state.kind is not Kind.TS else 1,
                                            state.name))
    humps: List[Tuple[float, State]] = []
    for step, (before, after) in enumerate(zip(minima, minima[1:]), start=1):
        low = _record_rank(before, records)
        high = _record_rank(after, records)
        if any(low < _record_rank(saddle, records) < high for saddle in saddles):
            continue
        if _siblings(before, after, saddles, records):
            # Two products of one branch point, not two steps in a row: one
            # line of the route ends at ``PROD-ba``, another at ``PROD-bb``,
            # and there is no step between them that anybody failed to
            # compute. A hump here is a barrier that does not exist, drawn on
            # the figure of a reaction that has none.
            continue
        name = f"TS-{step}-uncomputed"
        label = (f"no saddle was computed between {before.name} and "
                 f"{after.name}; drawn as a hump, with no energy")
        humps.append(((low + high) / 2.0,
                      State(name=name, fragments=(), kind=Kind.TS, label=label)))
        names.append(name)

    if not humps:
        return [state for state in ranked], names
    combined = [(_record_rank(state, records),
                  0 if state.kind is not Kind.TS else 1, state.name, state)
                for state in ranked]
    combined += [(rank, 1, state.name, state) for rank, state in humps]
    combined.sort(key=lambda item: (item[0], item[1], item[2]))
    return [item[3] for item in combined], names


def _pathways(states: Sequence[State], records: Dict[str, SpeciesRecord]
              ) -> List[Pathway]:
    """One pathway per branch: a step with several saddles splits the route.

    Every line runs through every state of the route in order, except that the
    branching step contributes one of its saddles: ``SM, TS-1, Int-1, TS-2-E,
    PROD`` and ``SM, TS-1, Int-1, TS-2-Z, PROD`` are two lines of one route
    whose second step branches. Keeping the rest of the trunk (and not just
    the states around the branch point) is what makes the two lines share the
    same columns on the figure -- a state named in two pathways is one column,
    the convention of :mod:`delfin.agent.energy_profile`.
    """
    ordered = list(states)
    if not ordered:
        return []
    by_step: Dict[int, List[State]] = defaultdict(list)
    for state in ordered:
        if state.kind is Kind.TS:
            by_step[_step(state, records)].append(state)
    branching = {step: group for step, group in by_step.items() if len(group) > 1}
    if not branching:
        return [Pathway("main", tuple(s.name for s in ordered))]

    shared = [s for s in ordered if not (s.kind is Kind.TS
                                         and _step(s, records) in branching)]
    trunks: List[Pathway] = [
        Pathway(saddle.name, tuple(s.name for s in shared))
        for step in sorted(branching) for saddle in branching[step]]
    if not trunks:
        return [Pathway("main", tuple(s.name for s in ordered))]
    # The branch lines must read in reaction order, so each saddle goes where
    # its rank puts it among the shared states.
    out: List[Pathway] = []
    for step in sorted(branching):
        for saddle in branching[step]:
            line = [s.name for s in shared
                    if _record_rank(s, records) < _record_rank(saddle, records)]
            line.append(saddle.name)
            line += [s.name for s in shared
                     if _record_rank(s, records) > _record_rank(saddle, records)]
            out.append(Pathway(saddle.name, tuple(line)))
    return out


def _single_points(pool: Sequence[SpeciesRecord],
                   all_records: Sequence[SpeciesRecord]) -> Dict[str, str]:
    """Pair every frequency record with the single point of the same structure.

    The pairing is by structure, never by name: the single point has to be the
    same molecule, which is what the element column of the geometry says
    (``reaction_graph.fingerprint``). A single point whose structure matches
    two frequency records is left unpaired rather than assigned to whichever
    came first.
    """
    from delfin.dashboard.reaction_graph import fingerprint

    points = [r for r in all_records if r.calc == "sp" and r.xyz]
    pairs: Dict[str, str] = {}
    for record in pool:
        if not record.xyz:
            continue
        want = fingerprint(record.xyz)
        matches = [p for p in points if fingerprint(p.xyz) == want]
        if len(matches) == 1:
            pairs[record.key] = matches[0].key
    return pairs


#: The group's file layout: one step per name ``<X>``, its three outputs
#: ``final_Opt_<X>_educt``, ``final_OptTS_<X>_TS`` and ``final_Opt_<X>_product``
#: (the discovery key keeps ``Opt_``/``OptTS_`` once ``final_`` is removed).
_STEP_FILE = re.compile(
    r"^(?:final_)?(?:optts|opt)_(?P<step>.+?)_(?P<role>educt|ts|product)$",
    re.IGNORECASE)

#: The order the three files of one step are read in.
_STEP_ROLES = ("educt", "ts", "product")


def _step_files(pool: Sequence[SpeciesRecord]
                ) -> Optional[Dict[str, Dict[str, SpeciesRecord]]]:
    """``{step: {role: record}}`` when every candidate is one step's file.

    ``None`` when any candidate does not follow the layout -- then the
    folder is read by composition and folder hints as before -- or when no
    step has a transition state (three minima are not a step).
    """
    steps: Dict[str, Dict[str, SpeciesRecord]] = defaultdict(dict)
    for record in pool:
        stem = _key_parts(record.key)[-1] if _key_parts(record.key) else ""
        found = _STEP_FILE.match(stem)
        if not found:
            return None
        role = found.group("role").lower()
        step = found.group("step")
        if role in steps[step]:
            return None                 # two files claim one role: ambiguous
        steps[step][role] = record
    if not any("ts" in roles for roles in steps.values()):
        return None
    return dict(steps)


def _step_order(step: str) -> Tuple[int, str]:
    return (_index_of(step), step.lower())


def _step_role(record: SpeciesRecord) -> Optional[Tuple[str, str]]:
    """``(step, role)`` of a file in the step layout, else ``None``."""
    parts = _key_parts(record.key)
    found = _STEP_FILE.match(parts[-1]) if parts else None
    if not found:
        return None
    return found.group("step"), found.group("role").lower()


def _composition_of(state: State, records: Mapping[str, SpeciesRecord]
                    ) -> Tuple:
    return _composition_key([records[k] for k in state.fragments
                             if k in records])


def _route_from_steps(steps: Dict[str, Dict[str, SpeciesRecord]],
                      everything: Sequence[SpeciesRecord] = ()
                      ) -> Tuple[List[State], List[Pathway]]:
    """The steps of a mechanism, one after another, as ONE pathway.

    The group's step layout (``final_Opt_<X>_educt``, ``final_OptTS_<X>_TS``,
    ``final_Opt_<X>_product``) holds the consecutive steps of one mechanism:
    TS1, TS2, TS3 of a folder are educt -> TS1 -> intermediate -> TS2 -> ...,
    the product of one step being the educt of the next. So the steps are
    chained in their numeric order into one pathway:

    * an educt that discovery found to be the SAME structure as the
      previous step's product (``duplicate_of``) is that product: the
      intermediate appears once;
    * a different educt of the same composition (another conformer) follows
      the previous product as its own minimum, joined by a dashed line;
    * an educt whose composition differs from the previous product cannot
      be joined by atom balance from the files of the step layout; it gets
      ``# CHECK`` saying so, and its step stays in the chain for the
      person to complete (``check`` names the imbalance).

    Competing channels are the exception: a step whose educt is the same
    structure as an EARLIER step's educt leaves from that state as a
    branch -- its own pathway, sharing the chain up to that educt.

    A step whose TS file is missing gets no invented hump; a TS file
    without an imaginary mode stays a ``ts`` state with ``# CHECK``.
    """
    by_key = {r.key: r for r in everything}
    for roles in steps.values():
        for record in roles.values():
            by_key.setdefault(record.key, record)
    # The duplicates candidates() dropped: (step, role) -> the key it copies.
    copies: Dict[Tuple[str, str], str] = {}
    for record in everything:
        where = _step_role(record) if record.duplicate_of else None
        if where is not None:
            copies[(where[0], where[1])] = record.duplicate_of

    states: List[State] = []
    state_of: Dict[str, str] = {}          # record key -> state name
    chain: List[str] = []
    branches: List[Pathway] = []
    for step in sorted(steps, key=_step_order):
        roles = steps[step]
        names: List[str] = []
        start = None
        if "educt" not in roles:
            start = state_of.get(copies.get((step, "educt"), ""))
        if start is not None:
            names.append(start)
        for role in _STEP_ROLES:
            record = roles.get(role)
            if record is None:
                continue
            if role == "ts":
                name, kind = step, Kind.TS
                label = ("" if record.kind is Kind.TS else
                         "# CHECK: the TS output has no imaginary mode")
            else:
                name, kind, label = f"{step}-{role}", Kind.MINIMUM, ""
                if record.kind is Kind.TS:
                    label = f"# CHECK: the {role} output is a saddle"
            state = State(name, (record.key,), kind, label)
            if (role == "educt" and chain and _composition_of(
                    state, by_key) != _composition_of(
                    next(s for s in states if s.name == chain[-1]), by_key)):
                state = State(name, state.fragments, kind,
                              "# CHECK: composition differs from "
                              f"{chain[-1]}; add the fragments that balance "
                              "it, or start a separate route")
            states.append(state)
            state_of[record.key] = name
            names.append(name)
        if "ts" not in roles and names:
            last = next(i for i, s in enumerate(states)
                        if s.name == names[-1])
            states[last] = State(states[last].name, states[last].fragments,
                                 states[last].kind,
                                 f"# CHECK: step {step} has no TS output")
        if start is not None and chain and start != chain[-1] \
                and start in chain:
            # Same educt as an earlier step: a competing channel.
            branches.append(Pathway(
                step, tuple(chain[:chain.index(start) + 1] + names[1:])))
            continue
        chain.extend(names[1:] if chain and names and names[0] == chain[-1]
                     else names)
    pathways = [Pathway("mechanism", tuple(chain))] if len(chain) >= 2 else []
    return states, pathways + branches


def propose_route(records: Iterable[SpeciesRecord], *, title: str = "") -> Route:
    """A route from what is in the folder, every decision written down.

    Every heuristic that could be wrong is recorded on the object it decided:
    a state whose combination was not unique carries ``# CHECK`` in its label,
    a step nobody computed is a TS state without fragments with a label saying
    so. The proposal is meant to be edited in the YAML, not trusted as it
    comes out.
    """
    everything = list(records)
    pool = candidates(everything)
    if not pool:
        raise GibbsProfileError(
            "no optimised structure with frequencies among the records; a "
            "route is built from opt/optts records, and there are none")
    steps = _step_files(pool)
    if steps is not None:
        return _proposed_from_steps(steps, pool, everything, title)
    target, charge = _full_composition(pool)
    if not target:
        raise GibbsProfileError(
            "no record carries a composition; without one nothing can be "
            "balanced against a reference")

    by_key = {r.key: r for r in everything}
    states = _single_fragment_states(pool, target, charge)
    taken = {key for state in states for key in state.fragments}
    combined, notes = _combined_states(pool, target, charge, taken)
    states = _derive_compositions(
        [State(s.name, s.fragments, s.kind,
               notes.get(s.name, s.label)) if s.name in notes else s
         for s in states + combined], target, charge, by_key)
    if not states:
        raise GibbsProfileError(
            "no state adds up to the composition "
            f"{target_text(target, charge)}; the folder holds records of "
            "different reactions, so there is no route through them")

    states = _ordered(states, by_key)
    states, _uncomputed = _insert_missing_saddles(states, by_key)

    educt = next((s for s in states if s.kind is not Kind.TS),
                 states[0])
    reference = next((s.name for s in states
                      if s.kind is not Kind.TS and _rank(s, by_key) == 0),
                     educt.name)

    _sanity_check_order(states, by_key)
    single_points = _single_points(pool, everything)
    energy = "composite" if all(
        any(key in single_points for key in state.fragments) for state in states
        if state.computed) else "gibbs"
    temperatures = [r.temperature_k for r in pool if r.temperature_k]
    temperature = float(temperatures[0]) if temperatures else 298.15

    return Route(
        title=title or "",
        root=".",
        reference=reference,
        states=tuple(states),
        pathways=tuple(_pathways(states, by_key)),
        temperature_k=temperature,
        standard_state="1M",
        energy=energy,
        single_points=single_points if energy == "composite" else {},
    )


def _proposed_from_steps(steps, pool, everything, title) -> Route:
    """The route of a folder in the step layout (see :data:`_STEP_FILE`)."""
    states, pathways = _route_from_steps(steps, everything)
    single_points = _single_points(pool, everything)
    energy = "composite" if all(
        any(key in single_points for key in state.fragments)
        for state in states if state.computed) else "gibbs"
    temperatures = [r.temperature_k for r in pool if r.temperature_k]
    return Route(
        title=title or "",
        root=".",
        reference=next(s.name for s in states if s.kind is not Kind.TS),
        states=tuple(states),
        pathways=tuple(pathways),
        temperature_k=float(temperatures[0]) if temperatures else 298.15,
        standard_state="1M",
        energy=energy,
        single_points=single_points if energy == "composite" else {},
    )


def unused_outputs(route: Route, records: Iterable[SpeciesRecord]) -> List[str]:
    """Keys of candidate outputs the route does not use, in key order.

    A folder holding outputs that no state names is either a route that
    forgot a step or a folder with extra conformers; either way the person
    should see them, and ``check`` must not call such a route sound.
    """
    used = {key for state in route.states for key in state.fragments}
    used.update(route.single_points.values())
    return sorted(r.key for r in candidates(records) if r.key not in used)


# --------------------------------------------------------------------------
# the YAML form

#: A record's own comment, kept stable so a re-dump of a loaded route does not
#: churn the file a person is editing.
_HEADER = """\
# A Gibbs profile of one reaction, from finished calculations.
# Built by `delfin gibbs-profile propose`, meant to be edited by hand:
# the order of `states` is the column order of the figure, `reference` is the
# state every dG is measured from, and an empty `fragments` on a `ts` state is
# a step nobody computed (drawn as a hump, no number).
"""


def load_route(path) -> Route:
    """A route from its YAML file, schema-checked.

    The file's ``root`` is stored relative to the route file's own folder, so
    that a route and its outputs travel together; it is resolved against that
    folder here and written back as an absolute path, which is what a caller
    reading outputs needs. A file that is not a route, or a route of another
    schema, is refused by :meth:`Route.from_dict` with the schema it found.
    """
    import yaml

    route_path = Path(path)
    try:
        text = route_path.read_text(encoding="utf-8")
    except OSError as exc:
        raise GibbsProfileError(f"{route_path}: cannot be read ({exc})") from exc
    try:
        raw = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        raise GibbsProfileError(f"{route_path}: not valid YAML ({exc})") from exc
    if not isinstance(raw, dict):
        raise GibbsProfileError(
            f"{route_path}: holds {type(raw).__name__}, not a route mapping")
    try:
        route = Route.from_dict(raw)
    except GibbsProfileError as exc:
        raise GibbsProfileError(f"{route_path}: {exc}") from exc
    except (KeyError, TypeError, ValueError) as exc:
        raise GibbsProfileError(
            f"{route_path}: a route needs {exc}") from exc

    root = str(route.root or ".")
    resolved = (route_path.parent / root).resolve() if not Path(root).is_absolute() \
        else Path(root)
    from dataclasses import replace
    return replace(route, root=str(resolved))


def dump_route(route: Route, path) -> None:
    """Write *route* as YAML: commented, stable order, readable by its person.

    A loaded route is written back the way it came in (its ``root`` relative
    to the file's folder), so saving it from the tab does not make the file
    depend on the machine it was saved on.
    """
    import yaml

    route_path = Path(path)
    root = str(route.root or ".")
    try:
        relative = Path(root).resolve().relative_to(route_path.parent.resolve())
        stored_root = str(relative) or "."
    except (ValueError, OSError):
        stored_root = root
    from dataclasses import replace
    stored = replace(route, root=stored_root)
    raw = _yaml_ready(stored.to_dict())

    route_path.parent.mkdir(parents=True, exist_ok=True)
    body = yaml.safe_dump(raw, sort_keys=False, default_flow_style=None,
                          width=100, allow_unicode=True)
    route_path.write_text(_HEADER + "\n" + body, encoding="utf-8")


def _yaml_ready(value):
    """Tuples as lists, so a tuple dumps as a list a person can read."""
    if isinstance(value, dict):
        return {key: _yaml_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_yaml_ready(item) for item in value]
    return value


def validate_route(route: Route, records: Iterable[SpeciesRecord]) -> List[str]:
    """What is wrong with this route for these records; ``[]`` when nothing is.

    The same list ``energies.build_profile`` refuses on
    (:func:`~delfin.gibbs_profile.energies.route_problems`), so a route that
    validates builds and a route that does not says why here instead of
    raising somewhere further along. A record set may be empty: then only the
    rules about the route itself are checked, which is what a person editing a
    file without the outputs at hand needs.
    """
    from .energies import route_problems
    return route_problems(route, records)
