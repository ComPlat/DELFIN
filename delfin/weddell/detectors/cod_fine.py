"""WEDDELL2 fine order: F, the mean COD coordinate surprise of a frame, as a place in both orders.

The COD coordinate likelihood (``cod_coord_likelihood``) reads every internal coordinate of a
frame (ML, LML, MDX, B, A, T) against COD crystals and gives it a surprise s = -ln q.  Its score
(``cod_coord_score``) uses s only beyond the calibrated p99.9 line.  F is the mean of the SAME
rows: about 1 on a crystal (s is Exp(1) there), higher for a frame whose coordinates are less
usual, and it does not saturate among clean frames, which is what a sort needs.

    F      mean of s over every coordinate read
    F_met  mean over the coordinates at the metal (ML, LML, MDX); None without a metal row
    max_s  the single most surprising coordinate
    n      the number of coordinates read

Switch ``WEDDELL2_FINE_ORDER=1`` (default off).  Read by ``full_verdict`` at import: on, every
reading carries ``cod_fine = [F, F_met, max_s, n]`` (3 decimals); the field is absent when the
frame cannot be scored (no readable table, a NaN/inf coordinate, no coordinate with a table
entry).  The rows come from the member's per-frame cache, so with the likelihood switched on as
well each frame is read once.  Off, this module is not imported by the judge and no reading
changes.

Both orders read F from the READINGS (:func:`fine_scored`), never from the environment of the
process that sorts, so they follow the configuration the judge ran with:

* SORT FRAMES (``dashboard.weddell_check.order_by_realism``): unreadable last, fewer hard
  findings, the excess score, the sort number with the dead zone (:func:`dead_zone`), then
  :func:`fine_key`, then the position;
* the funnel (``workflows.selection.rank_candidates``): hard, crystal frequency, clean, the excess
  score, then :func:`fine_key`, then the tool and the emitted order; the shortlist floor compares
  against the order without the excess score and without F.

What F never does: add a finding, change ``n_hard``, lift a hard frame, compare frames across
multiplicities or choose one.  The bench instrument of step A
(``delfin.weddell.bench``, the fine order there) reads its numbers from this module: one
implementation.
"""
from __future__ import annotations

import logging
import math
import os
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

SWITCH = "WEDDELL2_FINE_ORDER"
#: The reading field.
FIELD = "cod_fine"
#: The dead zone of the sort number in SORT FRAMES: a gate score up to this counts as 0.0, so F
#: decides among frames the battery reads as equally clean.  The 95th percentile of the sort
#: number of 382 clean COD dev crystals (frozen by the preregistration of 23.12.2026).
FINE_DEAD_ZONE = 0.087
#: Decimals of F in a reading and in a sort key, so floating-point noise never makes an order.
FINE_DECIMALS = 3
CHANNELS = ("ML", "LML", "MDX", "B", "A", "T")
METAL_CHANNELS = ("ML", "LML", "MDX")
LIGAND_CHANNELS = ("B", "A", "T")
#: The key of a frame without a fine record: behind every scored frame.
UNSCORED_KEY: Tuple = (1, 0.0, 0.0, 0.0)


def switch_on() -> bool:
    """Whether ``WEDDELL2_FINE_ORDER=1`` (read at call time)."""
    return os.environ.get(SWITCH, "0").strip() == "1"


def fine_mean(values: Sequence[float]) -> Optional[float]:
    """The exact mean (math.fsum), None for no value."""
    return math.fsum(values) / len(values) if values else None


def fine_symbol(sym: str) -> str:
    """An element symbol as the member reads it (letters only, first upper)."""
    letters = "".join(ch for ch in str(sym) if ch.isalpha())
    return letters[:1].upper() + letters[1:].lower()


def fine_summary(detail: Mapping[str, Any]) -> Optional[Dict[str, Any]]:
    """The numbers of F from the member's reading of one frame, or None without a row.

    *detail* is ``score_frame_detail``'s ``{rows, unjudged, ill_defined}``.  The record is
    ``{judged, F, F_met, F_lig, Z, max, n, unjudged, ill_defined, channels}``; ``max`` is
    ``{s, type, atoms, value}`` of the most surprising coordinate (ties broken by what the
    coordinate is, never by atom numbers)."""
    rows = detail["rows"]
    if not rows:
        return None
    by: Dict[str, List[float]] = {c: [] for c in CHANNELS}
    for typ, _atoms, _value, s, _level in rows:
        by[typ].append(float(s))
    every = [s for c in CHANNELS for s in by[c]]
    n = len(every)
    worst = max(rows, key=lambda r: (r[3], r[0], r[2]))
    return {
        "judged": True,
        "F": fine_mean(every),
        "F_met": fine_mean([s for c in METAL_CHANNELS for s in by[c]]),
        "F_lig": fine_mean([s for c in LIGAND_CHANNELS for s in by[c]]),
        "Z": (math.fsum(every) - n) / math.sqrt(n),
        "max": {"s": float(worst[3]), "type": worst[0], "atoms": list(worst[1]),
                "value": float(worst[2])},
        "n": n,
        "unjudged": int(detail["unjudged"]),
        "ill_defined": int(detail["ill_defined"]),
        "channels": {c: {"n": len(by[c]), "mean": fine_mean(by[c])} for c in CHANNELS},
    }


def key_of(f: float, f_met: Optional[float], max_s: float) -> Tuple:
    """The sort key of a scored frame: (0, F, F_met, max s), each to FINE_DECIMALS; F stands in
    for F_met when the frame has no metal coordinate."""
    met = f if f_met is None else f_met
    return (0, round(f, FINE_DECIMALS), round(met, FINE_DECIMALS), round(max_s, FINE_DECIMALS))


def fine_record(symbols: Sequence[str], coords: Any, table: Any = None) -> Optional[List[Any]]:
    """``[F, F_met, max_s, n]`` of one frame (3 decimals; F_met None without a metal row), or None
    when it cannot be scored: a NaN/inf coordinate, no readable table, no coordinate with a table
    entry.  *table* defaults to the member's lookup.  A table of another spec raises
    ``CodTableSpecError``."""
    import numpy as np

    from delfin.weddell.detectors import cod_coord_likelihood as _ccl

    pts = np.asarray(coords, float)
    if pts.size == 0:
        return None
    pts = pts.reshape(-1, 3)
    if not np.isfinite(pts).all():
        return None
    tab = _ccl.get_table() if table is None else table
    if tab is None:
        if table is None and not _ccl._resolve_table_path():
            _ccl._warn_no_table_once()
        return None
    syms = [fine_symbol(s) for s in symbols]
    rec = fine_summary(_ccl.cached_frame_detail(tab, syms, pts))
    if rec is None:
        return None
    met = rec["F_met"]
    return [round(rec["F"], FINE_DECIMALS), None if met is None else round(met, FINE_DECIMALS),
            round(rec["max"]["s"], FINE_DECIMALS), int(rec["n"])]


#: Set once this process has warned that F could not be computed (verdict_fine).
_WARNED_FAILED: set = set()


def _warn_failed_once(exc: BaseException) -> None:
    """ONE warning per process: F could not be computed for a frame, so that frame (and every
    other that fails the same way) is ordered without F."""
    if "failed" not in _WARNED_FAILED:
        _WARNED_FAILED.add("failed")
        logging.getLogger(__name__).warning(
            "cod_fine: the fine number F could not be computed (%s: %s); such frames carry no "
            "cod_fine and are ordered without F", type(exc).__name__, exc)


def verdict_fine(symbols: Sequence[str], coords: Any) -> Optional[List[Any]]:
    """The ``cod_fine`` field of a verdict (None: leave it out).  Only a table of another spec
    stops the verdict; anything else leaves the frame without a fine record and warns once per
    process (:func:`_warn_failed_once`)."""
    from delfin.weddell.detectors.cod_coord_likelihood import CodTableSpecError
    try:
        return fine_record(symbols, coords)
    except CodTableSpecError:
        raise
    except Exception as exc:                                # noqa: BLE001 - F never stops a verdict
        _warn_failed_once(exc)
        return None


def _finite(value: Any) -> Optional[float]:
    if isinstance(value, bool):
        return None
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def fine_values(reading: Any) -> Optional[Tuple[float, Optional[float], float]]:
    """``(F, F_met, max_s)`` of a reading's ``cod_fine``, or None when it has none (or a malformed
    one: not a list of at least three numbers, F or max_s not finite)."""
    if not isinstance(reading, Mapping):
        return None
    rec = reading.get(FIELD)
    if not isinstance(rec, (list, tuple)) or len(rec) < 3:
        return None
    f, max_s = _finite(rec[0]), _finite(rec[2])
    if f is None or max_s is None:
        return None
    return f, _finite(rec[1]), max_s


def fine_key(reading: Any) -> Tuple:
    """The fine part of a sort key: ``(0, F, F_met, max_s)`` for a reading with ``cod_fine``,
    :data:`UNSCORED_KEY` for one without (it goes behind every scored frame)."""
    vals = fine_values(reading)
    return UNSCORED_KEY if vals is None else key_of(*vals)


def fine_scored(readings: Iterable[Any]) -> bool:
    """Whether the judge read the frames with ``WEDDELL2_FINE_ORDER=1``: at least one reading
    carries ``cod_fine`` (full_verdict writes it only then)."""
    return any(isinstance(r, Mapping) and FIELD in r for r in readings)


def dead_zone(x: float) -> float:
    """The sort number with the dead zone: 0.0 up to :data:`FINE_DEAD_ZONE`, else itself."""
    return 0.0 if x <= FINE_DEAD_ZONE else x
