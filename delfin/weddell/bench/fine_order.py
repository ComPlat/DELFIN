"""Fine order of frames: a continuous number F per frame (bench instrument).

The COD coordinate likelihood (``detectors/cod_coord_likelihood.py``) gives
every internal coordinate of a frame a surprise s = -ln q, q being the share
of the COD density that is less likely than the value read.  The detector
uses s only beyond a threshold.  Here the SAME rows are averaged:

    F      mean of s over every coordinate (ML, LML, MDX, B, A, T)
    F_met  mean over the coordinates at the metal (ML, LML, MDX)
    F_lig  mean over the ligand coordinates (B, A, T)
    Z      (sum of s - n) / sqrt(n), the size-fair test value
    max    the single most surprising coordinate, with its atoms

A torsion whose inner angle is straighter than LINEAR_DEG has no defined value
(the member reads rounding noise there, which changed F under a rotation in 1
of 2000 COD dev crystals); such a torsion is left out and counted as
``ill_defined``.

For a crystal coordinate s is Exp(1) distributed, so F is about 1 on a
crystal; lower is not better without limit, higher is worse.  F does not
saturate among clean frames, which is what a sort needs.

What this module never does: emit a finding, touch n_hard, change a verdict,
choose a spin state.  Without a table it says "cannot judge", and so it does
when the likelihood member itself is not installed (then every frame reads
"cannot judge" and the order is the input order).  It is not read by any
selection, sort or detector of the package.

Command line:  python -m delfin.weddell.bench.fine_order ENSEMBLE.xyz [--table T]
prints one line per frame (frame index, rank, F, F_met, F_lig, Z, max, n).
"""
from __future__ import annotations

import argparse
import math
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

try:                                   # the member may not be installed yet: then F cannot judge
    from delfin.weddell.detectors import cod_coord_likelihood as _ccl
except ImportError:                    # pragma: no cover - depends on the installed detectors
    _ccl = None

CHANNELS = ("ML", "LML", "MDX", "B", "A", "T")
METAL_CHANNELS = ("ML", "LML", "MDX")
LIGAND_CHANNELS = ("B", "A", "T")
#: Decimals of F in a sort key, so floating-point noise never makes an order.
KEY_DECIMALS = 3
#: A torsion a-b-c-d is left out when the angle a-b-c or b-c-d is above this (degrees).
LINEAR_DEG = 179.0
NO_TABLE = "cannot judge: no COD coordinate table"
NO_COORDINATE = "cannot judge: no coordinate with a table entry"
NO_MEMBER = "cannot judge: the COD coordinate likelihood member is not installed"

Frame = Tuple[Sequence[str], Any]


def _fine_mean(values: Sequence[float]) -> Optional[float]:
    return math.fsum(values) / len(values) if values else None


def _fine_symbol(sym: str) -> str:
    letters = "".join(ch for ch in str(sym) if ch.isalpha())
    return letters[:1].upper() + letters[1:].lower()


def no_table_reason() -> str:
    """Why there is no table: the member is missing, or the member found none."""
    return NO_MEMBER if _ccl is None else NO_TABLE


def resolve_table(table: Any = None):
    """The table to read: an object as given, a path opened, None looked up.

    The lookup is the likelihood member's own (variable, crystal-tables
    folder); None when there is no table or no likelihood member.
    """
    if _ccl is None:
        return None
    if table is None:
        return _ccl.get_table()
    if isinstance(table, (str, bytes)) or hasattr(table, "__fspath__"):
        return _ccl.CodCoordTable(table)
    return table


def _fine_defined(row: Tuple, pts: np.ndarray) -> bool:
    """False for a torsion row over a linear fragment (its value is not defined)."""
    if row[0] != "T":
        return True
    a, b, c, d = row[1]
    return max(_ccl._ang(pts, a, b, c), _ccl._ang(pts, b, c, d)) <= LINEAR_DEG


def _fine_cannot(reason: str, unjudged: int = 0, ill_defined: int = 0) -> Dict[str, Any]:
    return {"judged": False, "reason": reason, "F": None, "F_met": None, "F_lig": None,
            "Z": None, "max": None, "n": 0, "unjudged": int(unjudged), "ill_defined": int(ill_defined),
            "channels": {c: {"n": 0, "mean": None} for c in CHANNELS}}


def fine_score(symbols: Sequence[str], coords: Any, table: Any = None) -> Dict[str, Any]:
    """The fine-order record of one frame.

    ``{judged, F, F_met, F_lig, Z, max, n, unjudged, ill_defined, channels}``; ``max`` is
    ``{s, type, atoms, value}`` of the most surprising coordinate, ``channels``
    maps each of ML, LML, MDX, B, A, T to ``{n, mean}``, ``n`` counts the
    coordinates read, ``unjudged`` those without a table entry and
    ``ill_defined`` the torsions over a linear fragment (not read).  When there
    is no table or no coordinate the record has ``judged`` False, a ``reason``
    that starts with "cannot judge", and None for every number.
    """
    tab = resolve_table(table)
    if tab is None:
        return _fine_cannot(no_table_reason())
    syms = [_fine_symbol(s) for s in symbols]
    pts = np.asarray(coords, float).reshape(-1, 3)
    every_row, unjudged = _ccl.score_frame(tab, syms, pts)
    rows = [r for r in every_row if _fine_defined(r, pts)]
    ill = len(every_row) - len(rows)
    if not rows:
        return _fine_cannot(NO_COORDINATE, unjudged, ill)
    by: Dict[str, List[float]] = {c: [] for c in CHANNELS}
    for typ, _atoms, _value, s, _level in rows:
        by[typ].append(float(s))
    every = [s for c in CHANNELS for s in by[c]]
    n = len(every)
    # the worst coordinate; ties are broken by what the coordinate IS, never by atom numbers
    worst = max(rows, key=lambda r: (r[3], r[0], r[2]))
    return {
        "judged": True,
        "F": _fine_mean(every),
        "F_met": _fine_mean([s for c in METAL_CHANNELS for s in by[c]]),
        "F_lig": _fine_mean([s for c in LIGAND_CHANNELS for s in by[c]]),
        "Z": (math.fsum(every) - n) / math.sqrt(n),
        "max": {"s": float(worst[3]), "type": worst[0], "atoms": list(worst[1]),
                "value": float(worst[2])},
        "n": n,
        "unjudged": int(unjudged),
        "ill_defined": ill,
        "channels": {c: {"n": len(by[c]), "mean": _fine_mean(by[c])} for c in CHANNELS},
    }


def fine_key(score: Dict[str, Any]) -> Tuple:
    """The sort key of one fine-order record: judged first, then the lower F."""
    if not score.get("judged"):
        return (1, 0.0, 0.0, 0.0)
    met = score["F_met"] if score["F_met"] is not None else score["F"]
    return (0, round(score["F"], KEY_DECIMALS), round(met, KEY_DECIMALS),
            round(score["max"]["s"], KEY_DECIMALS))


def order_frames_fine(frames: Sequence[Frame], table: Any = None,
                      readings: Optional[Sequence[Dict[str, Any]]] = None,
                      scores: Optional[Sequence[Dict[str, Any]]] = None) -> List[int]:
    """The frame indices, best first.

    *frames* are ``(symbols, coords)`` pairs.  The key is F (three decimals),
    then F at the metal, then the worst coordinate, then the position; a
    frame that cannot be judged goes after the judged ones.  *readings*, when
    given, are the judge's records of the same frames (``n_hard``, ``error``):
    an unreadable frame stays last and fewer hard findings stay first, so F
    only orders inside the verdict already given.  *scores* may pass records
    of :func:`fine_score` already computed.  The result depends on the frames,
    not on the order they arrive in (exact ties keep their position).
    """
    tab = resolve_table(table) if scores is None else None
    if scores is None:
        scores = [fine_score(s, p, tab) if tab is not None else _fine_cannot(no_table_reason())
                  for s, p in frames]

    def key(k: int):
        head: Tuple = ()
        if readings is not None:
            reading = readings[k] or {}
            head = (bool(reading.get("error")), int(reading.get("n_hard") or 0))
        return head + fine_key(scores[k]) + (k,)

    return sorted(range(len(frames)), key=key)


def frames_of_xyz(text: str) -> List[Tuple[str, List[str], np.ndarray]]:
    """``[(comment, symbols, coords)]`` of an xyz text (the judge's own reader)."""
    from delfin.common.weddell_judge import xyz_frames
    out = []
    for comment, rows in xyz_frames(text):
        parts = [r.split() for r in rows]
        out.append((comment, [_fine_symbol(p[0]) for p in parts],
                    np.array([[float(x) for x in p[1:4]] for p in parts], float)))
    return out


def format_line(index: int, rank: int, score: Dict[str, Any]) -> str:
    """One printed line of a frame."""
    if not score.get("judged"):
        return f"{index} {rank} {score.get('reason', NO_TABLE)}"

    def num(v):
        return "-" if v is None else f"{v:.3f}"

    worst = score["max"]
    where = "-".join(str(a) for a in worst["atoms"])
    return (f"{index} {rank} F={num(score['F'])} F_met={num(score['F_met'])} "
            f"F_lig={num(score['F_lig'])} Z={num(score['Z'])} "
            f"max={num(worst['s'])}:{worst['type']}:{where} n={score['n']} "
            f"unjudged={score['unjudged']}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="python -m delfin.weddell.bench.fine_order",
        description="Fine order of the frames of an xyz ensemble (COD coordinate surprise, "
                    "mean over all coordinates). Orders only; judges nothing.")
    ap.add_argument("ensemble", help="xyz file with one or more frames")
    ap.add_argument("--table", help="COD coordinate table (default: the likelihood member's lookup)")
    ap.add_argument("--sorted", action="store_true", help="print best first instead of in frame order")
    a = ap.parse_args(argv)
    with open(a.ensemble, encoding="utf-8", errors="replace") as fh:
        frames = frames_of_xyz(fh.read())
    tab = resolve_table(a.table)
    scores = [fine_score(s, p, tab) if tab is not None else _fine_cannot(no_table_reason())
              for _c, s, p in frames]
    order = order_frames_fine([(s, p) for _c, s, p in frames], scores=scores)
    rank = {k: r + 1 for r, k in enumerate(order)}
    print("# frame rank F F_met F_lig Z max:type:atoms n unjudged   (lower F first; orders, never judges)")
    for k in (order if a.sorted else range(len(frames))):
        print(format_line(k, rank[k], scores[k]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
