"""A quality-diversity niche archive: the best candidate per niche, and the
emptiness of the rest, implemented CLEAN-ROOM from the published description.

Reference: Jonas Verhellen and Jeriek Van den Abeele, "Illuminating elite
patches of chemical space", *Chem. Sci.* 2020, **11**, 8448,
DOI `10.1039/D0SC03544K` (open access). This module was written from that
paper's description of quality-diversity archive behaviour alone. The paper's
published implementations (Argenomic, Bayesian-Illumination) are AGPL-3.0
while DELFIN is LGPL-3.0, so neither was fetched, read or vendored — the
clean-room boundary is the licence guard, not a convenience (see
``LICENSE_GUARD.md`` and ``tests/test_the_agpl_boundary_holds.py``).

Which design decision came from which part of the paper:

* Bin the behavioural-space coordinates and keep one elite per cell
  (paper §"Quality-diversity" / MAP-Elites illumination: the space is
  discretised, and each bin of the resulting map stores the best behaviour
  found for it): ``NicheMap.cell_of`` and the elite slot of ``NicheMap.add``.
* Quality-diversity scores a candidate on ONE axis and bins it on the
  other(s) — the archive never re-reads fitness to decide where something
  goes, only to decide whether it wins its cell: ``descriptor_axes`` names
  the binning coordinates and the separate, single-valued fitness; ``add``
  compares the caller-supplied ``score`` and nothing else.
* The elite is the *best* candidate in the niche, and the elite patches
  illuminate the map — "what beat what, and by how much" is what makes the
  illumination readable afterwards: ``add`` returns a replacement event
  with the exact margin and keeps the beaten candidate as a runner-up in
  the same cell, and ``replacement_history()`` is the ordered log.
* An empty niche means only that search did not reach it under the rules
  and budget given (the paper reads the filled map as the result, cell by
  cell, not as a claim about chemistry): ``empties()`` states exactly
  that, and ``note_binned`` counts the proposals that fell into a cell but
  were rejected, per class, so a reader can tell an unreachable region
  from an unexplored one.

Kept continuous on purpose (the paper's motivation for patch illumination
is that coarse bins throw information away): every cell stores the
candidate's continuous coordinates alongside its bin, and ``near_edge``
says when a cell's elite sits within 10 % of its own bin width from a bin
boundary, so a winner one float away from changing niche can be seen to be
there.

What this module NEVER does: it does not score. No oracle call, no
descriptor recomputation of the fitness, no budget accounting — not a
second meter, cache or RNG (the run keeps the single ones). It decides
WHERE a scored candidate belongs and WHETHER it wins its cell, never WHAT
it is worth; the score arrives as an argument, produced and paid for by
:class:`~delfin.chemdarwin.oracles.BudgetedOracle` upstream.

Determinism: no RNG here at all. Every collection the record walks is a
list sorted by cell key or a count keyed by a sorted tuple, so the archive
section of a run record is a function of the proposals and their scores
only — ``--seed S`` twice gives the same bytes.
"""

from __future__ import annotations

from functools import lru_cache

from .molecule import mol_from_smiles
from .types import Candidate

__all__ = ["BINNED_REJECTION_CLASSES", "NicheMap", "descriptor_axes"]

#: The proposal-rejection classes that are counted PER CELL, because where a
#: rejected proposal fell is the evidence that distinguishes "the operator
#: set cannot produce chemistry in this region" from "nothing was proposed
#: here yet". Only classes whose rejection still HAS coordinates belong
#: here: a product that never became a describable molecule has no cell to
#: be counted in, and ``note_binned`` refuses one. ``operator_empty`` and
#: ``invalid_product`` are therefore counted run-wide in the run record,
#: and so is ``outside_grid`` (a describable proposal beyond the map has no
#: cell by definition).
BINNED_REJECTION_CLASSES = ("describable_unselected", "duplicate")


#: The axis names the grid can be built on. Named here, once, so a run can
#: REFUSE an unknown axis instead of binning every molecule as
#: undescribable and reporting an empty map as a measured result.
SUPPORTED_AXES = ("heavy_atoms", "mol_wt", "logp", "tpsa",
                  "molar_refractivity", "num_rings", "frac_csp3",
                  "conjugated_span", "backbone_twist")

#: The axes that read the conjugated core rather than the whole molecule
#: (:mod:``delfin.chemdarwin.descriptors``). They are the two a chromophore
#: campaign maps on, and they are NOT cheap in the way the RDKit ones are:
#: measured on this host, ``conjugated_span`` is under 10 ms, while
#: ``backbone_twist`` embeds 64 conformers and minimises them, which took
#: 1.4 s on 4-dimethylamino-4'-nitrostilbene and 1.7 s on its dicyanovinyl
#: analogue -- the same order as the beta measurement the run is spending
#: its budget on. A run asks for a candidate's coordinates up to three
#: times (placement, a sibling, a duplicate), so the value is cached below;
#: the descriptors are deterministic, which is what makes that safe.
SHAPE_AXES = ("conjugated_span", "backbone_twist")

#: How many (smiles, axis) pairs the shape cache keeps.
SHAPE_CACHE_SIZE = 4096


@lru_cache(maxsize=SHAPE_CACHE_SIZE)
def _shape_axis(smiles: str, axis: str) -> "float | None":
    """One shape axis for *smiles*, or ``None`` with the descriptor's reason
    discarded -- the caller counts it as undescribable either way.

    Cached because the two descriptors are a definition, not a measurement
    of the host: the same SMILES and the same embedding seed give the same
    number to the last digit (descriptors.py states and tests this), so a
    repeat inside one process cannot differ from the first call.
    """
    from .descriptors import backbone_twist, conjugated_span

    if axis == "conjugated_span":
        result = conjugated_span(smiles)
    elif axis == "backbone_twist":
        result = backbone_twist(smiles)
    else:  # pragma: no cover - guarded by SHAPE_AXES at both call sites
        raise KeyError(axis)
    return None if result.value is None else float(result.value)


def descriptor_axes(smiles: str, axes: tuple[str, ...]) -> tuple[float, ...]:
    """The archive's binning coordinates for *smiles*, from RDKit and shape.

    These are the *behavioural descriptors* the map is gridded on, and they
    are deliberately not the fitness: knowing a niche from a heavy-atom
    count must not cost an oracle call, which is why the archive's axes come
    from the structure while the score comes from the run's oracle. Returns
    ``None``-free floats, or ``None`` when *smiles* cannot be parsed, an axis
    is unknown, or a shape axis refuses the molecule (the caller records the
    reason).

    Supported axes: ``heavy_atoms``, ``mol_wt``, ``logp``, ``tpsa``,
    ``molar_refractivity``, ``num_rings``, ``frac_csp3`` -- RDKit
    descriptors, microseconds each -- and ``conjugated_span`` and
    ``backbone_twist``, which read the conjugated core itself
    (:mod:``delfin.chemdarwin.descriptors``). The span is as cheap as the
    rest; the twist embeds and minimises 64 conformers and cost 1.4-1.7 s
    per chromophore when measured, so a map gridded on it pays for its
    axes. That is the trade it exists for: a mass x logP grid moves a
    push-pull chromophore when an alkyl chain grows, which changes nothing
    about the chromophore, and barely moves it when the bridge changes,
    which changes everything.
    """
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

    getters = {
        "heavy_atoms": lambda m: float(m.GetNumHeavyAtoms()),
        "mol_wt": Descriptors.MolWt,
        "logp": Crippen.MolLogP,
        "tpsa": rdMolDescriptors.CalcTPSA,
        "molar_refractivity": Crippen.MolMR,
        "num_rings": rdMolDescriptors.CalcNumRings,
        "frac_csp3": rdMolDescriptors.CalcFractionCSP3,
    }
    # The package's own parser: its RDKit noise blocking is scoped, and a
    # GA proposes many invalid molecules on purpose.
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None
    values: list[float] = []
    for name in axes:
        if name in SHAPE_AXES:
            # A shape axis reads the conjugated core and can refuse: a
            # molecule with no donor-acceptor backbone has no span and no
            # twist, and the run counts that as undescribable rather than
            # inventing a zero that would bin it with the coplanar ones.
            shaped = _shape_axis(smiles, name)
            if shaped is None:
                return None
            values.append(shaped)
            continue
        getter = getters.get(name)
        if getter is None:
            return None
        values.append(float(getter(mol)))
    return tuple(values)


class NicheMap:
    """A grid over continuous descriptor space; one elite per cell.

    Args:
        axes: the binning coordinates, as :func:`descriptor_axes` names
            them. At least one.
        bins: one int (same count on every axis) or one int per axis. Each
            axis's range is divided into that many equal-width bins; the
            first observation on an axis fixes nothing — the grid is
            unbounded in neither direction: each axis has a fixed origin
            (zero for a quantity that cannot be negative, and the grid's
            lower half for one that can, so logP's negative range has
            cells too). The origin is fixed for the run's life and never
            shifted to the data, because a first candidate that later
            turns out to be an outlier would otherwise move every cell's
            key under the record that named them.
        max_runners: how many beaten candidates a cell keeps alongside its
            elite. Runners-up are kept, not discarded: they are what the
            elite had to beat.

    The cell key is ``bin_0 * bins[1] + bin_1`` in row-major order (for a
    1-D map, just ``bin_0``), so ``cells_defined()`` is the product of the
    bin counts and every cell has a stable numeric identity in the record.
    """

    def __init__(self, axes: tuple[str, ...], bins, max_runners: int = 2
                 ) -> None:
        axes = tuple(axes)
        if not axes:
            raise ValueError("a niche map needs at least one descriptor axis")
        if isinstance(bins, int):
            bins = [int(bins)] * len(axes)
        else:
            bins = [int(b) for b in bins]
        if len(bins) != len(axes):
            raise ValueError(
                f"{len(bins)} bin counts for {len(axes)} descriptor axes")
        if any(b < 1 for b in bins):
            raise ValueError(f"every bin count must be >= 1, got {bins}")
        if int(max_runners) < 0:
            raise ValueError(f"max_runners must be >= 0, got {max_runners}")
        self.axes = axes
        self.bins = tuple(bins)
        self.max_runners = int(max_runners)
        # Bin boundaries are anchored at zero (grid origin fixed for the
        # run's life), NOT at the first observation: a first candidate that
        # later turns out to be an outlier would otherwise shift every
        # cell's key under the record that named them.
        self._bin_width = self.default_widths(axes)
        self._origin = self._origins_for(axes, self.bins, self._bin_width)
        self._cells: dict[int, dict] = {}
        self._history: list[dict] = []
        self._empty_phrase = "not found under these rules and this budget"
        # Rejections that had coordinates, counted per cell: the paper's
        # map is only honest about a region if the map says what was tried
        # there and lost.
        self._binned_rejections: dict[tuple[int, str], int] = {}

    #: Default bin width per axis (descriptor units). Chosen per axis from
    #: the table below when the caller does not pass one; documented rather
    #: than tuned from a paper.
    BIN_WIDTH_DEFAULT = 1.0

    #: Sensible default widths per descriptor (heavy atoms: 1 atom; logP:
    #: 1.0 unit = the shipped oracle's distance-to-target scale). The paper
    #: does not prescribe bin widths for arbitrary descriptors — a grid that
    #: coarse or fine is THIS package's choice, stated so.
    _WIDTHS = {"heavy_atoms": 1.0, "mol_wt": 24.0, "logp": 1.0, "tpsa": 20.0,
               "molar_refractivity": 4.0, "num_rings": 1.0, "frac_csp3": 0.25,
               # One pi atom, and 5 degrees. The twist's width is chosen
               # above its own reproducibility: measured across four
               # embedding seeds, the worst seed-to-seed spread at 64
               # conformers is 2.8 degrees (descriptors.py), so a finer bin
               # would put neighbouring cells inside the noise of the
               # number that fills them.
               "conjugated_span": 1.0, "backbone_twist": 5.0}

    #: Descriptors whose value is an integer by construction. "Near the
    #: edge" is not a question for them: at a width of one unit every
    #: value sits exactly on a boundary, so the flag was true for every
    #: heavy-atom count a run ever produced and false only for the one
    #: fractional value a test passed it.
    _INTEGER_AXES = frozenset({"heavy_atoms", "num_rings",
                               "conjugated_span"})

    #: Descriptors that take negative values. Their grid is centred on
    #: zero instead of starting there; with an origin at zero every
    #: negative logP fell outside the map, which is most of what a polar
    #: push-pull system has.
    _SIGNED_AXES = frozenset({"logp"})

    @classmethod
    def _origins_for(cls, axes, bins, widths) -> list[float]:
        """The lower edge of each axis's first bin."""
        return [-(bins[i] * widths[i]) / 2.0
                if axis in cls._SIGNED_AXES else 0.0
                for i, axis in enumerate(axes)]

    def set_bin_widths(self, widths) -> None:
        """Per-axis bin widths (float or one per axis); default per-axis table."""
        if isinstance(widths, (int, float)):
            widths = [float(widths)] * len(self.axes)
        widths = [float(w) for w in widths]
        if len(widths) != len(self.axes):
            raise ValueError(
                f"{len(widths)} bin widths for {len(self.axes)} axes")
        if any(w <= 0 for w in widths):
            raise ValueError(f"every bin width must be > 0, got {widths}")
        self._bin_width = widths
        self._origin = self._origins_for(self.axes, self.bins, widths)

    @staticmethod
    def default_widths(axes: tuple[str, ...]) -> list[float]:
        """The shipped per-axis widths for *axes* (1.0 for unknown ones)."""
        return [NicheMap._WIDTHS.get(a, 1.0) for a in axes]

    # -- binning ---------------------------------------------------------
    def _bin_index(self, axis: int, value: float) -> int:
        # Floor division from an origin fixed at zero: bin k covers
        # [k*w, (k+1)*w). A value exactly on a boundary belongs to the
        # higher bin; that is a convention, and the continuous value stays
        # on the candidate so the convention is never the whole truth.
        return int((value - self._origin[axis]) // self._bin_width[axis])

    def cell_of(self, coords: tuple[float, ...]) -> int:
        """The cell key *coords* falls in. Values outside the grid's extent
        (beyond ``bins`` slices from the origin) land in no cell: -1."""
        key = 0
        for axis, value in enumerate(coords):
            index = self._bin_index(axis, float(value))
            if index < 0 or index >= self.bins[axis]:
                return -1
            key = key * self.bins[axis] + index
        return key

    # -- the map ---------------------------------------------------------
    def add(self, candidate: Candidate, coords: tuple[float, ...],
            score: float) -> dict | None:
        """Place a SCORED candidate; return the replacement event or None.

        Elitist replacement inside the cell, per the paper's one-elite-per-
        bin rule: the newcomer joins only if it outscores the cell's elite
        (ties go to the incumbent, broken by canonical SMILES so a repeat
        of the same molecule never churns the record). The displaced elite
        becomes a runner-up — kept, not discarded — down to
        ``max_runners``.

        ``score`` is used as GIVEN: this module never scores (see the
        module docstring). Returns:

        * ``None`` when the cell already held this molecule (a re-observed
          elite is neither an event nor a runner-up), or when the newcomer
          lost the cell and was not kept (cell full of better runners);
        * ``{"cell", "kind", "winner", "loser", "loser_score", "margin"}``
          — kind ``"first"`` for an empty cell's first elite, ``"replace"``
          when it displaced one. ``margin`` is winner minus loser (None on
          a first fill), both coordinates kept with the candidates.
        """
        if self.cell_of(coords) < 0:
            raise ValueError(
                f"coordinates {coords} fall outside the {self.bins} grid; "
                f"the caller must count this as an outside-grid rejection "
                f"instead of adding it")
        cell = self.cell_of(coords)
        entry = self._cells.get(cell)
        record = {"candidate": candidate, "score": float(score),
                  "coords": tuple(float(c) for c in coords)}
        if entry is None:
            self._cells[cell] = {"elite": record, "runners": []}
            event = self._event(cell, "first", record, None)
            self._history.append(event)
            return event
        if entry["elite"]["candidate"].smiles == candidate.smiles:
            # The same molecule re-scored (or a cache hit re-reported): the
            # cell keeps its one entry; no event, no runner, no history.
            return None
        if float(score) <= entry["elite"]["score"]:
            loser = {"candidate": candidate, "score": float(score),
                     "coords": tuple(float(c) for c in coords)}
            self._push_runner(cell, loser, winner=entry["elite"])
            return None
        beaten = entry["elite"]
        entry["runners"].insert(0, beaten)
        del entry["runners"][self.max_runners:]
        entry["elite"] = record
        event = self._event(cell, "replace", record, beaten)
        self._history.append(event)
        return event

    def _push_runner(self, cell: int, runner: dict, winner: dict) -> None:
        """Keep a lost candidate in its cell (a replacement-history note
        without an elite change) — the runners-up-are-kept rule also applies
        to a candidate that merely lost, not only to a dethroned elite."""
        entry = self._cells[cell]
        if any(r["candidate"].smiles == runner["candidate"].smiles
               for r in entry["runners"]):
            return
        entry["runners"].append(runner)
        entry["runners"].sort(key=lambda r: (-r["score"],
                                             r["candidate"].smiles))
        del entry["runners"][self.max_runners:]
        # The molecule that KEPT the cell is the winner of this event and
        # the runner is its loser. Passing them the other way round made
        # the exported history say the rejected candidate had won, with a
        # negative margin: the elite was right, the account of it was not.
        self._history.append(self._event(cell, "lost", winner, runner))

    @staticmethod
    def _event(cell: int, kind: str, winner: dict, loser: dict | None
               ) -> dict:
        return {
            "cell": cell,
            "kind": kind,
            "winner": winner["candidate"].smiles,
            "winner_score": winner["score"],
            "winner_coords": list(winner["coords"]),
            "loser": loser["candidate"].smiles if loser else None,
            "loser_score": loser["score"] if loser else None,
            "margin": (winner["score"] - loser["score"]) if loser else None,
        }

    def note_binned(self, coords: tuple[float, ...] | None,
                    reason_class: str) -> None:
        """Count a proposal that had coordinates but never became a candidate.

        Only the classes in :data:`BINNED_REJECTION_CLASSES` belong here;
        anything else raises, so a caller cannot quietly file a run-wide
        count under a cell. ``coords=None`` is refused too: a rejection
        without coordinates is not evidence about this cell.
        """
        if reason_class not in BINNED_REJECTION_CLASSES:
            raise ValueError(
                f"{reason_class!r} is not a binned rejection class; the "
                f"binned ones are {BINNED_REJECTION_CLASSES}")
        if coords is None:
            raise ValueError("a binned rejection needs its coordinates")
        key = (self.cell_of(tuple(coords)), reason_class)
        self._binned_rejections[key] = self._binned_rejections.get(key, 0) + 1

    # -- reading the map --------------------------------------------------
    def cells_defined(self) -> int:
        product = 1
        for b in self.bins:
            product *= b
        return product

    def occupancy(self) -> tuple[int, int]:
        """(cells filled, cells defined)."""
        return len(self._cells), self.cells_defined()

    def cells(self) -> list[dict]:
        """Every filled cell, sorted by cell key: elite, runners, coords."""
        out = []
        for cell in sorted(self._cells):
            entry = self._cells[cell]
            out.append({
                "cell": cell,
                "elite_smiles": entry["elite"]["candidate"].smiles,
                "elite_score": entry["elite"]["score"],
                "elite_coords": list(entry["elite"]["coords"]),
                "elite_provenance": list(
                    entry["elite"]["candidate"].provenance),
                "elite_near_edge": self.near_edge(entry["elite"]["coords"]),
                "runners": [{"smiles": r["candidate"].smiles,
                             "score": r["score"],
                             "coords": list(r["coords"])}
                            for r in entry["runners"]],
                "binned_rejections": self.binned_rejections(cell),
            })
        return out

    def empties(self) -> list[dict]:
        """Every defined cell that is empty, each saying what emptiness means.

        The sentence is the acceptance criterion's words: an empty cell is
        "not found under these rules and this budget" — a statement about
        the search, never about chemistry. Per-cell proposal counts ride
        along so the reader can see what was tried there.
        """
        out = []
        for cell in range(self.cells_defined()):
            if cell in self._cells:
                continue
            out.append({
                "cell": cell,
                "empty": True,
                "meaning": self._empty_phrase,
                "binned_rejections": self.binned_rejections(cell),
            })
        return out

    def binned_rejections(self, cell: int) -> dict[str, int]:
        """{class: count} of coordinate-carrying rejections that fell in
        *cell* — zero when nothing fell there, never a missing key."""
        out = {}
        for (c, reason_class), n in self._binned_rejections.items():
            if c == cell:
                out[reason_class] = n
        return {k: out[k] for k in sorted(out)}

    def near_edge(self, coords: tuple[float, ...]) -> bool:
        """True when any coordinate sits within 10 % of its bin width from
        its bin's nearer boundary — the candidate could change niche by a
        small float change, and the record should be read knowing that."""
        for axis, value in enumerate(coords):
            if self.axes[axis] in self._INTEGER_AXES:
                # An integer cannot drift by a small float change, and at
                # width 1.0 it always sits on a boundary: the question does
                # not apply, so it is not answered "yes" by default.
                continue
            width = self._bin_width[axis]
            offset = (float(value) - self._origin[axis]) % width
            if min(offset, width - offset) <= 0.1 * width:
                return True
        return False

    def replacement_history(self) -> list[dict]:
        """Every cell event in order: first fills, replacements, losses."""
        return [dict(event) for event in self._history]

    def top_scores(self, n: int = 10) -> list[float]:
        """The best elite scores on the map, best first, at most *n*.

        This is what a comparison harness averages per run ("top-10 mean"
        quality of the illuminated cells); the run's record reads it, so it
        is the map's quality face — the fitness axis the archive was handed,
        never recomputed here.
        """
        scores = sorted((e["elite"]["score"] for e in self._cells.values()),
                        reverse=True)[:max(1, int(n))]
        return list(scores)

    def elite_pairs(self) -> list[tuple[Candidate, float]]:
        """The map's elites as ``(candidate, score)`` pairs, cell order.

        This is the archive's face to the run: parents are drawn from the
        archive (the run's selector walks these pairs), never from a
        separately maintained list — one set of scored candidates, seen
        two ways.
        """
        return [(self._cells[c]["elite"]["candidate"],
                 self._cells[c]["elite"]["score"]) for c in sorted(self._cells)]

    def record(self) -> dict:
        """The archive section of a run record. Deterministic bytes: sorted
        keys upstream (``run_record``), lists in stable orders, no timestamps
        and no dict-iteration-order dependence anywhere."""
        filled, defined = self.occupancy()
        return {
            "axes": list(self.axes),
            "bins": list(self.bins),
            "bin_widths": list(self._bin_width),
            "cells_defined": defined,
            "cells_filled": filled,
            "occupancy": f"{filled} / {defined}",
            "cells": self.cells(),
            "empty_cells": self.empties(),
            "empty_cell_meaning": self._empty_phrase,
            "replacement_history": self.replacement_history(),
            "binned_rejection_classes": list(BINNED_REJECTION_CLASSES),
        }
