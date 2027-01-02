"""One figure, two values: the conflict has to be owned.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from .verify_guard_evidence import _keyed_values


@dataclass(frozen=True)
class FigureConflict:
    """One record whose field came back with two different values."""

    record: str
    field: str
    values: tuple[float, ...]

    @property
    def spread_pct(self) -> float:
        lo, hi = min(self.values), max(self.values)
        base = max(abs(lo), abs(hi)) or 1.0
        return abs(hi - lo) / base * 100.0


def scan_for_conflicting_figures(max_flags: int = 5) -> list[FigureConflict]:
    """Fields this turn saw twice, with values that disagree.

    Tolerance is relative and generous — 0.5% — because the point is not
    rounding but a different METHOD. The field case disagreed by 5.5% on
    its mildest system and 47% on its worst, and would still be caught an
    order of magnitude tighter.

    Deterministic and order-stable: worst spread first, so a forced
    correction names the case hardest to explain away.
    """
    try:
        pool = _keyed_values.get() or {}
        out: list[FigureConflict] = []
        for (record, field), entries in pool.items():
            if len(entries) < 2:
                continue
            # Two witnesses, not two readings of one. See _witness_of.
            if len({w for _v, w in entries}) < 2:
                continue
            values = [v for v, _w in entries]
            # Both sides must be measurements. A setting an agent changed
            # mid-turn is an integer far more often than a measured value
            # is, and this is the cheap half of telling them apart — it
            # errs toward silence, which is the direction to err in.
            if any(float(v).is_integer() for v in values):
                continue
            lo, hi = min(values), max(values)
            base = max(abs(lo), abs(hi))
            if base == 0 or abs(hi - lo) / base <= 0.005:
                continue
            out.append(FigureConflict(record=record, field=field,
                                      values=(lo, hi)))
        out.sort(key=lambda f: (-f.spread_pct, f.record, f.field))
        return out[:max_flags]
    except Exception:  # best-effort: an observational scanner; [] is no conflict reported, and it blocks nothing either way
        return []


def conflicting_figure_feedback(flags: list[FigureConflict]) -> str:
    """What the model is told when its number fights the stored one.

    Written as a question of fact, not of style: two values exist, one of
    them is being delivered, and which one has to be decided rather than
    narrated. The last sentence is the one the field case needed — the
    agent explained a spread of -2.33% to +47.04% as a "convention",
    which a constant factor cannot produce.
    """
    if not flags:
        return ""
    lines = [
        f"'{f.field}' for {f.record}: {f.values[0]:.6g} and "
        f"{f.values[1]:.6g} ({f.spread_pct:.1f}% apart)"
        for f in flags
    ]
    return (
        "[Verify] This turn saw two different values for the same field of "
        "the same record: " + "; ".join(lines) + ". One of them is wrong, "
        "or they measure different things. If one came from the source and "
        "the other from your own computation, the source wins unless you "
        "can show why. Say which value you are delivering and on what "
        "basis. A deviation that VARIES between records is not a unit or "
        "convention difference — those are constant factors."
    )


# A number as written in prose: digits with an optional dot-decimal and
# an optional exponent. Signs are irrelevant here — the match below is
# sign-insensitive, as the old form.lstrip("-") substring test was.
_BODY_NUMBER = re.compile(r"\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def conflict_is_addressed(flag: FigureConflict, text: str) -> bool:
    """Did the correction pick a number, or just talk about the question?

    Satisfied only by one of the two VALUES appearing in the text, to the
    precision the conflict was reported at. Words cannot meet it — which
    is the point, because the field answer met every word-shaped standard
    while shipping the wrong column: it called a spread of -2.33% to
    +47.04% a "Formel-Konvention" and delivered its own figures anyway.

    Appearing means STATED, not contained: the old substring test was
    satisfied by a different number that merely carries the same digits,
    measured on the replay where a conflict between 2.5 and 2.52 eV was
    reported as resolved by "Der Wert ist 12.5 eV." — and the caveat the
    gate exists to append was skipped. So the text is read for whole
    number tokens, and a token counts when it equals a reported form of
    one value; 12.5 and 32.52 contain 2.5's digits without stating it,
    and 2.500 states 2.5.
    """
    body = " ".join(str(text or "").split())
    if not body:
        return False
    wanted: set[float] = set()
    for value in flag.values:
        for form in (f"{value:.6g}", f"{value:.4f}", f"{value:.2f}"):
            wanted.add(abs(float(form)))
    for m in _BODY_NUMBER.finditer(body):
        if abs(float(m.group(0))) in wanted:
            return True
    return False


def conflicting_figure_caveat(flags: list[FigureConflict]) -> str:
    """Appended when the correction turn did not resolve the conflict."""
    if not flags:
        return ""
    f = flags[0]
    return (
        f"\n\n[verify] Caveat: for '{f.field}' ({f.record}) there are two "
        f"values, {f.values[0]:.6g} and {f.values[1]:.6g} — "
        f"{f.spread_pct:.1f}% apart. Which one holds was not settled; "
        "please decide before passing it on."
    )
