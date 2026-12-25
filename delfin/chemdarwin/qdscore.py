"""The grader: QD-score, coverage, and the area under the score-versus-budget curve.

This module grades a *reporting archive* — the record any ChemDarwin arm
produces while it searches — and answers the one question a terminal score
cannot: **how fast did the arm get there?**  It imports nothing but the
standard library and must never import an arm's own code: the party being
measured does not supply its own grader.

THE REPORTING ARCHIVE (the format graded here, defined by this module)
---------------------------------------------------------------------
A directory holding two files:

``archive_manifest.json``
    What the run was *asked* to do, written before any search started::

        {"schema_version": 1,
         "dims": [2, 2],            # the QD grid; declared cells = prod(dims)
         "budget_total": 100,       # the whole budget the AUC is taken over
         "normalisation": {"lo": 0.0, "hi": 1.0}}

``archive.jsonl``
    One JSON object per line, appended by the arm as it measures::

        {"cell": [0, 1], "value": 0.75, "budget_used": 20}

    ``budget_used`` is the arm's own spent-budget counter at the moment this
    cell elite was measured. A cell may appear many times; the elite at
    budget *b* is the best value among entries at or before *b*.

THE ENDPOINTS
-------------
``qd_score``      sum of the per-cell normalised elite scores over the
                  OCCUPIED cells, divided by the DECLARED cell count. An
                  unoccupied cell contributes 0, so an empty archive scores
                  0.0 — not an error — and the divisor is a declared number,
                  never a count the grader observed.
``coverage``      occupied cells / declared cells. Same rule: the denominator
                  comes from the manifest, so a one-cell archive cannot
                  divide by an observed zero.
``auc``           **the primary endpoint**: the area under the
                  QD-score-versus-budget curve, taken over ``[0,
                  budget_total]`` by the trapezoid rule, holding the terminal
                  score flat to the end of the declared budget. A terminal
                  value alone hides an arm that spent its whole budget to
                  arrive late; the area does not — filling the grid at
                  budget 40 of 100 earns four times the area of filling it
                  at 60..90 with the same terminal score.
``best_objective`` the single best raw value seen, and its cell.

``grade`` is the one product entry point: it reads the two files from an
archive directory and returns the scorecard as a plain dict.

THE NORMALISATION IS AN INPUT, NEVER A CONCLUSION
-------------------------------------------------
Per-cell scores are mapped to [0, 1] by the manifest's declared
``(lo, hi)`` window and clipped to it. The grader never infers the window
from the data it grades — inferring it from min/max of the archive makes
every score relative to the very run under test, which is how two arms
become incomparable. When a caller hands the grader a normalisation that
differs from the one recorded in the manifest, the grader **refuses**
(:class:`NormalisationMismatch`) rather than silently rescaling numbers
that were recorded under another ruler.

FAIL CLOSED
-----------
A malformed manifest, an entry outside the declared grid, an entry claiming
to have spent more than ``budget_total``, a non-finite value, an unknown
schema version: each raises :class:`ArchiveFormatError` naming the file,
line and reason. An absent manifest is not an empty archive. Bounds: at
most ``MAX_ARCHIVE_LINES`` entries and ``MAX_DECLARED_CELLS`` cells are
accepted, so a hostile file fails with a message, not with a full disk.

DETERMINISM
-----------
Entries are processed sorted by ``(budget_used, cell)`` and the trapezoid
sums segments in that fixed order, so the same two files always give the
same floats to the last digit — grade() can be diffed with ``repr``.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path

__all__ = [
    "ARCHIVE_FILENAME",
    "ArchiveFormatError",
    "MANIFEST_FILENAME",
    "Normalisation",
    "NormalisationMismatch",
    "grade",
    "load_archive",
    "load_manifest",
]

#: The two file names a reporting-archive directory is expected to hold.
ARCHIVE_FILENAME = "archive.jsonl"
MANIFEST_FILENAME = "archive_manifest.json"

#: Hard bounds on hostile input (question: what bounds CPU/memory/time).
#: Reading is line-by-line and grading is O(lines + declared cells) with
#: one float per occupied cell; nothing here re-reads or re-sorts the file
#: more than once, so a 100k-entry archive grades in well under a second.
MAX_ARCHIVE_LINES = 100_000
MAX_DECLARED_CELLS = 1_000_000

SCHEMA_VERSION = 1


class ArchiveFormatError(ValueError):
    """A reporting archive or manifest the grader refuses to score."""


class NormalisationMismatch(ArchiveFormatError):
    """The caller's normalisation differs from the recorded one.

    Rescaling silently would re-express one arm's numbers under another
    arm's ruler, so the answer is a refusal that names both windows.
    """


@dataclass(frozen=True)
class Normalisation:
    """The declared [lo, hi] window a raw objective maps into."""

    lo: float
    hi: float

    def apply(self, value: float) -> float:
        """Map *value* into [0, 1] under this window, clipped at the edges.

        Clipping keeps the QD-score bounded by the declared cell count even
        when an arm overshoots ``hi``; overshooting is visible in
        ``best_objective``, which reports the raw value, not the clipped one.
        """
        if value <= self.lo:
            return 0.0
        if value >= self.hi:
            return 1.0
        return (value - self.lo) / (self.hi - self.lo)


@dataclass(frozen=True)
class Manifest:
    """What the run declared before it started."""

    dims: tuple[int, ...]
    budget_total: int
    normalisation: Normalisation

    @property
    def cell_count(self) -> int:
        """Declared cells — the divisor of qd_score and coverage, always
        positive because a refused manifest cannot reach here."""
        count = 1
        for d in self.dims:
            count *= d
        return count


def load_manifest(path: Path | str) -> Manifest:
    """Read and validate ``archive_manifest.json`` at *path*.

    Refuses: a missing file, non-object JSON, an unknown ``schema_version``,
    missing or malformed ``dims`` / ``budget_total`` / ``normalisation``, a
    zero or negative dimension, a budget that is not a positive whole
    number, a non-finite or inverted (``hi <= lo``) window, a declared cell
    count above ``MAX_DECLARED_CELLS``.
    """
    path = Path(path)
    if not path.is_file():
        raise ArchiveFormatError(f"no manifest at {path}: an absent manifest "
                                 f"is not an empty archive")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ArchiveFormatError(f"manifest {path} cannot be read: {exc}") \
            from exc
    if not isinstance(data, dict):
        raise ArchiveFormatError(
            f"manifest {path} is a {type(data).__name__}, expected an object")
    version = data.get("schema_version")
    if version != SCHEMA_VERSION:
        raise ArchiveFormatError(
            f"manifest {path}: schema_version {version!r}, this grader "
            f"scores {SCHEMA_VERSION}")
    dims_raw = data.get("dims")
    if (not isinstance(dims_raw, list) or not dims_raw
            or any(isinstance(d, bool) or not isinstance(d, int) or d < 1
                   for d in dims_raw)):
        raise ArchiveFormatError(
            f"manifest {path}: 'dims' must be a non-empty list of positive "
            f"integers, got {dims_raw!r}")
    budget_raw = data.get("budget_total")
    if isinstance(budget_raw, bool) or not isinstance(budget_raw, int) \
            or budget_raw < 1:
        raise ArchiveFormatError(
            f"manifest {path}: 'budget_total' must be a positive integer, "
            f"got {budget_raw!r}")
    norm_raw = data.get("normalisation")
    if not isinstance(norm_raw, dict):
        raise ArchiveFormatError(
            f"manifest {path}: 'normalisation' must declare lo and hi — "
            f"the grader never infers the ruler from the data it grades")
    try:
        lo = float(norm_raw["lo"])
        hi = float(norm_raw["hi"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ArchiveFormatError(
            f"manifest {path}: 'normalisation' needs finite lo and hi "
            f"numbers: {exc}") from exc
    if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
        raise ArchiveFormatError(
            f"manifest {path}: normalisation window must be finite with "
            f"hi > lo, got lo={lo!r} hi={hi!r}")
    manifest = Manifest(dims=tuple(dims_raw), budget_total=budget_raw,
                        normalisation=Normalisation(lo=lo, hi=hi))
    if manifest.cell_count > MAX_DECLARED_CELLS:
        raise ArchiveFormatError(
            f"manifest {path}: declares {manifest.cell_count} cells, above "
            f"the {MAX_DECLARED_CELLS} the grader will hold in memory")
    return manifest


def load_archive(path: Path | str, manifest: Manifest) -> list[dict]:
    """Read ``archive.jsonl`` at *path*, validated against *manifest*.

    Returns the entries sorted by ``(budget_used, cell)`` — the fixed order
    the curve is built in. Blank lines are ignored. Refuses (fail closed,
    naming file and line number) any entry that is not an object, misses a
    key, carries a cell outside the declared grid, a value that is not a
    finite real number, or a ``budget_used`` that is not a whole number in
    ``[0, budget_total]`` — an entry claiming to have spent more than the
    declared budget means the archive and the manifest are not from the
    same run, and grading that quietly would mix two runs' numbers.
    """
    path = Path(path)
    if not path.is_file():
        raise ArchiveFormatError(f"no archive at {path}")
    entries: list[dict] = []
    with path.open(encoding="utf-8") as handle:
        for lineno, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            if len(entries) >= MAX_ARCHIVE_LINES:
                raise ArchiveFormatError(
                    f"{path}: more than {MAX_ARCHIVE_LINES} entries; the "
                    f"grader stops rather than trading memory for time")
            try:
                item = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ArchiveFormatError(
                    f"{path}:{lineno}: not JSON: {exc}") from exc
            if not isinstance(item, dict):
                raise ArchiveFormatError(
                    f"{path}:{lineno}: expected a JSON object")
            missing = {"cell", "value", "budget_used"} - set(item)
            if missing:
                raise ArchiveFormatError(
                    f"{path}:{lineno}: missing key(s) "
                    f"{sorted(missing)}")
            cell = item["cell"]
            if (not isinstance(cell, list) or len(cell) != len(manifest.dims)
                    or any(isinstance(c, bool) or not isinstance(c, int)
                           or c < 0 or c >= d
                           for c, d in zip(cell, manifest.dims))):
                raise ArchiveFormatError(
                    f"{path}:{lineno}: cell {cell!r} outside the declared "
                    f"grid {list(manifest.dims)}")
            value = item["value"]
            if (isinstance(value, bool)
                    or not isinstance(value, (int, float))
                    or not math.isfinite(value)):
                raise ArchiveFormatError(
                    f"{path}:{lineno}: value {value!r} is not a finite "
                    f"real number")
            spent = item["budget_used"]
            if (isinstance(spent, bool) or not isinstance(spent, int)
                    or spent < 0 or spent > manifest.budget_total):
                raise ArchiveFormatError(
                    f"{path}:{lineno}: budget_used {spent!r} is not a whole "
                    f"number in [0, {manifest.budget_total}] — the archive "
                    f"and the manifest are not from one run")
            entries.append({"cell": tuple(cell), "value": float(value),
                            "budget_used": spent})
    entries.sort(key=lambda e: (e["budget_used"], e["cell"]))
    return entries


def _curve(entries: list[dict], manifest: Manifest) -> list[tuple[int, float]]:
    """The QD-score-versus-budget curve as ``(budget, qd)`` points.

    One point per measured entry, holding the per-cell elite best-so-far; a
    later, worse entry for a cell leaves the curve where it was, because the
    archive's elite is the best the arm achieved by that budget.
    """
    points: list[tuple[int, float]] = []
    elites: dict[tuple[int, ...], float] = {}
    norm_sum = 0.0
    for budget, group in groupby(entries, key=lambda e: e["budget_used"]):
        for entry in group:
            cell = entry["cell"]
            norm = manifest.normalisation.apply(entry["value"])
            old = elites.get(cell)
            if old is None or norm > old:
                elites[cell] = norm
                norm_sum += norm - (old if old is not None else 0.0)
        points.append((budget, norm_sum / manifest.cell_count))
    return points


def area_under_curve(points: list[tuple[int, float]],
                     budget_total: int) -> float:
    """Trapezoid area under ``(budget, qd)`` points over [0, budget_total].

    The curve starts at (0, 0.0) — nothing measured, nothing earned — and
    the terminal score is held flat to ``budget_total``: budget the arm
    left unspent was still spent on the attempt, so it is inside the
    window the arm is graded over, not outside it. Sums segments in point
    order, which ``load_archive`` fixed; the same points always give the
    same bytes.
    """
    if not points:
        return 0.0
    walk = [(0, 0.0)] + list(points) + [(budget_total, points[-1][1])]
    area = 0.0
    for (x0, y0), (x1, y1) in zip(walk, walk[1:]):
        area += (y0 + y1) * (x1 - x0) / 2.0
    return area


def grade(archive_dir: Path | str,
          normalisation: Normalisation | None = None) -> dict:
    """Grade the reporting archive in *archive_dir*; return the scorecard.

    The product entry point the ``score`` verb calls; there is
    deliberately no second spelling of it.

    The primary endpoint is ``auc`` — the area under the QD-score-versus-
    budget curve. ``qd_score`` is the terminal value, reported alongside so
    a late arrival and an early one can be told apart. When
    *normalisation* is given it must equal the manifest's declared window
    exactly, or the grader refuses.
    """
    archive_dir = Path(archive_dir)
    manifest = load_manifest(archive_dir / MANIFEST_FILENAME)
    if normalisation is not None and normalisation != manifest.normalisation:
        raise NormalisationMismatch(
            f"the grader was run with normalisation lo="
            f"{normalisation.lo!r} hi={normalisation.hi!r}, but "
            f"{archive_dir / MANIFEST_FILENAME} records lo="
            f"{manifest.normalisation.lo!r} hi="
            f"{manifest.normalisation.hi!r}; refusing to rescale "
            f"numbers recorded under another ruler")
    entries = load_archive(archive_dir / ARCHIVE_FILENAME, manifest)
    points = _curve(entries, manifest)
    occupied = len({e["cell"] for e in entries})
    qd_terminal = points[-1][1] if points else 0.0
    best: dict | None = None
    for entry in entries:
        if best is None or entry["value"] > best["value"]:
            best = {"value": entry["value"], "cell": list(entry["cell"])}
    return {
        "schema_version": SCHEMA_VERSION,
        "auc": area_under_curve(points, manifest.budget_total),
        "budget_total": manifest.budget_total,
        "qd_score": qd_terminal,
        "coverage": occupied / manifest.cell_count,
        "cells_occupied": occupied,
        "cells_declared": manifest.cell_count,
        "best_objective": best,
        "normalisation": {"lo": manifest.normalisation.lo,
                          "hi": manifest.normalisation.hi},
        "entries": len(entries),
    }
