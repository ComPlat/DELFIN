"""The WEDDELL selection: which built frames go on into the funnel.

Stage order, fixed: build -> SELECTION -> MANTA_SCREEN -> MANTA_OPT ->
MANTA_REFINE -> OCCUPIER.  The selection judges every built frame with WEDDELL
(:mod:`delfin.common.weddell_judge`, ``full`` mode), puts them in WEDDELL's
order, drops frames with a hard finding (never all of them), and keeps the
frames the CONTROL scope asks for -- isomer-stratified, so the first K frames
are K different isomers before any isomer gets a second conformer.  Its output
is the ensemble MANTA_SCREEN sees.

Why the ranking and not the routing: WEDDELL's crystal-frequency order (R2)
lifts every constructor on "first frame = crystal isomer" -- by about 10
points with the shipped COD table (this selection, run on the held-out
frames of the evaluation: MANTA2 + Molassembler 45.7 -> 55.8 %), by about 15
with a CSD table; choosing the constructor per class adds at most about 2.
Stratification by isomer adds 7 points at K = 10 (85.7 % recall for the
MANTA2 + Molassembler pair).  Numbers: AUTO_BUILDER_1812, CRYSTAL_TABLES_1812
and CODRANK_1812 (aggregates only).

Two parts are pluggable because better versions are coming:

* **the isomer identity** (:func:`set_isomer_identity`): today WEDDELL's
  geometric coordination-isomer fingerprint (donor multiset + which donor
  pairs sit trans), which merges mirror images; WEDDELL2 will give a finer
  per-frame fingerprint;
* **the crystal table** (:func:`register_crystal_table_loader`): the R2 order
  reads the crystal-frequency table of :mod:`delfin.crystaltables.ranking` --
  the crystal-tables folder's ``ranking/crystal_frequency.tsv`` when there is
  one, else the shipped COD table.  Only when no loader answers does
  ``SELECTION_RANKING=CRYSTAL`` run the CLEAN order, and the report says so.

The R2 order of one frame (:func:`delfin.crystaltables.ranking.order_key`, the
one definition the offline evaluation shares): no hard finding first, then the
crystal frequency of the frame's arrangement under the system's coordination
pattern, then clean before not judged, then the tool preference and the
emitted order.  A pattern without a table row gives every frame frequency 0:
that system falls back to the CLEAN order (R1) by itself.  A frame WEDDELL
reads as broken (gate score >= 3) realises no arrangement, as in the eye's
isomer reading.

Every decision is written to ``SELECT/selection_report.json``: the frames, their
judge readings, the order, every frame the hard gate dropped and why, the
ranking that actually ran and the resolved versions.  No crystal structure is
read here; WEDDELL judges reference-free.
"""

from __future__ import annotations

import json
import logging
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import (Any, Callable, Dict, Hashable, List, Mapping, Optional, Protocol,
                    Sequence, Tuple)

logger = logging.getLogger(__name__)

__all__ = [
    "SELECTION_MODES", "RANKINGS", "SCOPES", "SelectionSettings", "Candidate",
    "CrystalTable", "selection_settings", "set_isomer_identity", "isomer_identity",
    "weddell_isomer_key", "register_crystal_table_loader", "load_crystal_table",
    "judge_candidates", "read_arrangements", "rank_candidates", "hard_gate", "apply_scope",
    "run_selection", "BROKEN_GATE", "codlik_scored", "codlik_floor", "codlik_floor_size",
    "CODLIK_FLOOR_SHARE", "cod_fine_scored",
]

SELECTION_MODES: Tuple[str, ...] = ("NONE", "WEDDELL")
RANKINGS: Tuple[str, ...] = ("CRYSTAL", "CLEAN")
SCOPES: Tuple[str, ...] = ("ONE", "BEST_ISOMER", "ALL_ISOMERS", "ISOMERS_CONFORMERS", "ALL")

#: Seconds one judge child may take per frame it holds.
JUDGE_SECONDS_PER_FRAME = 120.0
#: WEDDELL's broken cut (eye.validate, inclusive under the paper configuration).
BROKEN_GATE = 3.0


@dataclass
class SelectionSettings:
    """What CONTROL asks of the selection (absent keys: the defaults below)."""
    mode: str = "NONE"
    ranking: str = "CRYSTAL"
    scope: str = "ISOMERS_CONFORMERS"
    top_k: int = 10
    conformers_per_isomer: int = 1
    keep_hard: bool = False
    max_frames: int = 200
    judge_workers: int = 4
    # SELECTION_ENERGY (delfin.workflows.selection_energy); none = WEDDELL's order.
    energy_method: str = "none"
    energy_mode: str = "sp"
    energy_k: int = 10
    energy_tie_kcal: float = 0.0
    energy_timeout_s: float = 600.0

    @property
    def is_weddell(self) -> bool:
        return self.mode == "WEDDELL"


@dataclass
class Candidate:
    """One built frame on its way through the selection."""
    index: int                      # position in the pooled ensemble, 0-based
    coords: List[str]               # "<symbol> <x> <y> <z>" rows
    label: str
    tool: str                       # the constructor that built it
    tool_rank: int                  # its place in the tool preference
    emitted: int                    # its place in that tool's own output
    judge: Dict[str, Any] = field(default_factory=dict)
    isomer_key: Optional[Hashable] = None
    crystal_frequency: float = 0.0
    arrangement: Optional[str] = None   # the R2 key of the frame (crystal table)
    arrangement_read: bool = False
    isomer_rank: Optional[int] = None
    conformer_rank: Optional[int] = None

    @property
    def hard(self) -> bool:
        return bool(self.judge.get("n_hard")) and not self.judge.get("error")

    @property
    def has_reading(self) -> bool:
        return "n_hard" in self.judge and not self.judge.get("error")

    @property
    def broken(self) -> bool:
        """WEDDELL reads the frame as broken (gate score >= 3): it realises no isomer."""
        gate = self.judge.get("gate_score")
        if gate is None or self.judge.get("error"):
            return False
        try:
            return float(gate) >= BROKEN_GATE
        except (TypeError, ValueError):
            return False

    def cleanliness(self) -> int:
        """0 clean, 1 not judged (unknown), 2 a hard finding."""
        if not self.has_reading:
            return 1
        return 2 if self.hard else 0


def _setting_text(config: Mapping[str, Any], key: str) -> str:
    value = config.get(key)
    text = "" if value is None else str(value).strip()
    if text.startswith("[") and text.endswith("]"):
        return ""
    return text


def _setting_count(config: Mapping[str, Any], key: str, default: int, lo: int, hi: int) -> int:
    text = _setting_text(config, key)
    if not text:
        return default
    try:
        return max(lo, min(hi, int(float(text))))
    except (TypeError, ValueError):
        return default


def selection_settings(config: Mapping[str, Any]) -> SelectionSettings:
    """The selection CONTROL asks for; an absent key is its documented default."""
    mode = _setting_text(config, "SELECTION").upper() or "NONE"
    ranking = _setting_text(config, "SELECTION_RANKING").upper() or "CRYSTAL"
    scope = _setting_text(config, "SELECTION_SCOPE").upper() or "ISOMERS_CONFORMERS"
    keep_hard = _setting_text(config, "SELECTION_KEEP_HARD").lower() in (
        "yes", "y", "true", "1", "on")
    try:
        pal = int(float(str(config.get("PAL") or 4)))
    except (TypeError, ValueError):
        pal = 4
    from delfin.workflows.selection_energy import energy_method_of, energy_mode_of
    try:
        tie = float(_setting_text(config, "SELECTION_ENERGY_TIE") or 0.0)
        tie = tie if math.isfinite(tie) and tie > 0 else 0.0
    except ValueError:
        tie = 0.0
    return SelectionSettings(
        energy_method=energy_method_of(_setting_text(config, "SELECTION_ENERGY")),
        energy_mode=energy_mode_of(_setting_text(config, "SELECTION_ENERGY_MODE")),
        energy_k=_setting_count(config, "SELECTION_ENERGY_K", 10, 1, 200),
        energy_tie_kcal=tie,
        energy_timeout_s=float(_setting_count(config, "SELECTION_ENERGY_TIMEOUT", 600, 10, 86400)),
        mode=mode if mode in SELECTION_MODES else "NONE",
        ranking=ranking if ranking in RANKINGS else "CRYSTAL",
        scope=scope if scope in SCOPES else "ISOMERS_CONFORMERS",
        top_k=_setting_count(config, "SELECTION_TOP_K", 10, 1, 200),
        conformers_per_isomer=_setting_count(config, "SELECTION_CONFORMERS_PER_ISOMER", 1, 1, 50),
        keep_hard=keep_hard,
        max_frames=_setting_count(config, "SELECTION_MAX_FRAMES", 200, 1, 100000),
        judge_workers=max(1, min(8, pal)),
    )


# --------------------------------------------------------------------------
# The isomer identity (pluggable)
# --------------------------------------------------------------------------

#: ``(coord_rows) -> hashable key or None``.  None means "no identity": such
#: frames form one group of their own.
IsomerIdentity = Callable[[Sequence[str]], Optional[Hashable]]
_IDENTITY: Dict[str, Any] = {"fn": None, "name": "weddell.coord_isomer_fp"}


def weddell_isomer_key(coords: Sequence[str]) -> Optional[Hashable]:
    """WEDDELL's geometric coordination-isomer fingerprint of one frame.

    The donor-element multiset of the metal and the multiset of donor-element
    pairs that sit trans (about 180 degrees apart): it tells cis from trans and
    fac from mer, and merges mirror images.  Reference-free and independent of
    the atom order, so frames of different constructors compare.
    """
    try:
        import numpy as np
        from delfin.weddell.eye import _coord_isomer_fp
    except Exception:                               # noqa: BLE001
        return None
    syms: List[str] = []
    xyz: List[List[float]] = []
    for row in coords:
        parts = str(row).split()
        if len(parts) < 4:
            continue
        try:
            xyz.append([float(parts[1]), float(parts[2]), float(parts[3])])
        except ValueError:
            continue
        syms.append(parts[0])
    if not syms:
        return None
    try:
        return _coord_isomer_fp(syms, np.asarray(xyz, dtype=float))
    except Exception:                               # noqa: BLE001
        return None


def set_isomer_identity(fn: Optional[IsomerIdentity], name: str = "custom") -> None:
    """Plug in another isomer identity (``None`` restores WEDDELL's)."""
    _IDENTITY["fn"] = fn
    _IDENTITY["name"] = name if fn is not None else "weddell.coord_isomer_fp"


def isomer_identity() -> Tuple[IsomerIdentity, str]:
    """The identity in use and its name (recorded in the report)."""
    fn = _IDENTITY["fn"] or weddell_isomer_key
    return fn, str(_IDENTITY["name"])


# --------------------------------------------------------------------------
# The crystal table (R2), pluggable
# --------------------------------------------------------------------------

class CrystalTable(Protocol):
    """What the R2 order needs from a crystal-frequency table.

    ``frame_keys(frames, smiles, workers)`` gives ``(pattern, arrangement key per
    frame, errors)``; ``frequency(pattern, arrangement)`` how many crystals of that
    pattern show that arrangement (0: never or unknown); ``support(pattern)`` the
    crystals of the pattern (0: no row).  ``name``, ``version`` and
    ``provenance()`` go into the report.
    """
    name: str
    version: str

    def frame_keys(self, frames: Sequence[Sequence[str]], smiles: str,
                   workers: int = 1) -> Tuple[Optional[str], List[Optional[str]], List[str]]:
        ...

    def frequency(self, pattern: Optional[str], arrangement: Optional[str]) -> int:
        ...

    def support(self, pattern: Optional[str]) -> int:
        ...

    def provenance(self) -> Dict[str, Any]:
        ...


_TABLE_LOADERS: List[Callable[[], Optional[CrystalTable]]] = []


def register_crystal_table_loader(loader: Callable[[], Optional[CrystalTable]]) -> None:
    """Register a loader; the first one that returns a table is used."""
    if loader not in _TABLE_LOADERS:
        _TABLE_LOADERS.append(loader)


def _default_table_loader() -> Optional[CrystalTable]:
    """The crystal-frequency table of :mod:`delfin.crystaltables.ranking`: the
    crystal-tables folder's table, else the shipped COD table (``None`` when
    neither is there)."""
    from delfin.crystaltables.ranking import selection_table
    return selection_table()


def load_crystal_table() -> Tuple[Optional[CrystalTable], str]:
    """``(table, note)``: the table, or ``None`` and why there is none."""
    for loader in list(_TABLE_LOADERS) + [_default_table_loader]:
        try:
            table = loader()
        except Exception as exc:                    # noqa: BLE001
            logger.warning("Crystal table loader %r failed: %s", loader, exc)
            continue
        if table is not None:
            return table, (f"crystal table {getattr(table, 'name', '?')} "
                           f"{getattr(table, 'version', '?')}")
    return None, ("no crystal-frequency table (R2) is available in this DELFIN; "
                  "SELECTION_RANKING=CRYSTAL ran the CLEAN order instead")


# --------------------------------------------------------------------------
# Judging, ranking, gate, scope
# --------------------------------------------------------------------------

JudgeFn = Callable[[List["Candidate"], str], None]


def deadline_cut_line(cut: Mapping[str, Any]) -> str:
    """The one log line for a stage a time limit cut short, and what it reached.

    It names the limit that actually stopped the work: a Molassembler shape's
    time share, molSimplify's wall budget, else the stage's own limit."""
    tool, stage, limit = cut.get("tool"), cut.get("stage"), cut.get("deadline_s")
    if cut.get("share_deadline_s") is not None:
        where = (f"{tool} ({stage}) stopped at its time share of up to "
                 f"{cut['share_deadline_s']} s per shape combination ({limit} s build limit)")
    elif cut.get("wall_budget_s") is not None:
        where = (f"{tool} ({stage}) stopped at its wall budget of "
                 f"{cut['wall_budget_s']} s ({limit} s build limit)")
    elif stage == "judge" and cut.get("clock"):
        # The judge's idle limit names its clock: CPU time (a child that only
        # waits never reaches it), or the wall clock where /proc is missing;
        # every frame it stopped had one more try with retry_deadline_s.
        clock = "CPU-time" if cut["clock"] == "cpu_time" else "wall-clock"
        where = (f"{tool} ({stage}) stopped at its {limit} s {clock} limit per frame, "
                 f"{cut.get('retry_deadline_s')} s on the one retry")
        if cut.get("frames_stopped_by_wall_backstop"):
            where += (f" ({cut['frames_stopped_by_wall_backstop']} frame(s) by the "
                      f"{cut.get('wall_backstop_s')} s wall-clock backstop: no CPU used, "
                      "blocked or deadlocked)")
    else:
        where = f"{tool} ({stage}) stopped at its {limit} s limit"
    if cut.get("unit") == "isomers":
        reached = (f"{cut.get('isomers_embedded_in_cut_shapes')} of "
                   f"{cut.get('isomers_enumerated_in_cut_shapes')} isomers embedded in the "
                   f"{cut.get('shape_combinations_cut')} of "
                   f"{cut.get('shape_combinations_total')} shape combinations it cut")
        if cut.get("shape_combinations_without_result"):
            reached += (f" ({cut['shape_combinations_without_result']} of them stopped "
                        "before any result, their isomers not counted)")
    elif cut.get("unit") == "conformers":
        reached = (f"{cut.get('conformers_optimised')} of "
                   f"{cut.get('conformers_requested')} conformers optimised "
                   f"({cut.get('conformers_embedded')} embedded)")
    elif cut.get("unit") == "geometries":
        reached = (f"{cut.get('geometries_built')} of {cut.get('geometries_total')} "
                   f"geometries built ({cut.get('geometries_not_started')} not started, "
                   f"{cut.get('geometries_stopped')} stopped)")
    elif stage == "judge":
        reached = (f"{cut.get('frames_judged')} of {cut.get('frames_total')} frames judged; "
                   "a frame not judged is never dropped by the hard gate but ranks after "
                   "every judged frame")
    else:
        reached = "how many frames it would have built is not known"
    frames = cut.get("frames_returned")
    return (f"DEADLINE CUT: {where}: {reached}"
            + (f"; {frames} frame(s) returned" if frames is not None else "")
            + ". The result is incomplete: an uncut run may pick another frame.")


def judge_candidates(candidates: List[Candidate], smiles: str, *, config_name: str,
                     workers: int = 4,
                     deadline_cuts: Optional[List[Dict[str, Any]]] = None) -> List[str]:
    """Fill ``candidate.judge`` with WEDDELL's full reading of every frame; the notes.

    ``n_hard``, ``gate_score``, ``realism_score``, ``n_findings`` and the types
    of the hard findings; a frame the judge could not read carries ``error``
    and counts as not judged (it is never dropped by the gate for that).

    One call of the judge wrapper (``weddell_judge.judge_xyz``): it splits the
    frames over *workers* children (at most two on a login node), judges a
    repeated geometry once and stops a child that gives no answer for a frame
    in its time limit; a child that fails costs its own frames only. Each
    frame carries its place in *candidates* as its label and its reading is
    found by that label, so a frame the xyz reader drops (malformed
    coordinates) is that candidate's error and never shifts the others. The
    wrapper's notes (how many frames were not judged, and why) come back for
    the selection report. Frames its time limit left unjudged are a deadline
    cut: one WARNING, and an entry appended to *deadline_cuts* when given.
    """
    from delfin.common.weddell_judge import judge_xyz

    if not candidates:
        return []
    labels = [f"candidate {k}" for k in range(len(candidates))]
    text = "".join(f"{len(c.coords)}\n{label}\n" + "\n".join(c.coords) + "\n"
                   for label, c in zip(labels, candidates))
    record = judge_xyz(text, smiles, mode="full", config=config_name, frames="all",
                       workers=max(1, int(workers)),
                       seconds_per_frame=JUDGE_SECONDS_PER_FRAME)
    by_label = {str(f.get("label")): f for f in record.get("frames") or []}
    notes = [f"WEDDELL judge: {n}" for n in record.get("notes") or []
             if not str(n).startswith("no SMILES given")]
    cut = record.get("deadline_cut")
    if cut:
        entry = {"stage": "judge", "tool": "weddell", **cut}
        logger.warning("WEDDELL selection: %s", deadline_cut_line(entry))
        if deadline_cuts is not None:
            deadline_cuts.append(entry)
    unread = 0
    for label, cand in zip(labels, candidates):
        reading = by_label.get(label)
        if record.get("error") and reading is None:
            cand.judge = {"error": record["error"]}
            continue
        if reading is None:
            unread += 1
            cand.judge = {"error": "the frame could not be read as xyz coordinates"}
            continue
        if reading.get("error"):
            cand.judge = {"error": reading["error"]}
            continue
        cand.judge = {
            "n_hard": int(reading.get("n_hard") or 0),
            "n_findings": reading.get("n_findings"),
            "gate_score": reading.get("gate_score"),
            "realism_score": reading.get("realism_score"),
            "hard_types": sorted({str(f.get("type")) for f in reading.get("findings") or []
                                  if f.get("hard")}),
        }
        if "cod_coord_score" in reading:     # only with WEDDELL2_COD_LIKELIHOOD=1 (full_verdict)
            cand.judge["cod_coord_score"] = reading["cod_coord_score"]
        if "cod_fine" in reading:            # only with WEDDELL2_FINE_ORDER=1 (full_verdict)
            cand.judge["cod_fine"] = reading["cod_fine"]
    if record.get("error"):
        error = str(record["error"])
        notes.append("WEDDELL judge: " + (error if error.startswith("no frame was judged")
                                          else f"no frame was judged: {error}"))
    if unread:
        notes.append(f"WEDDELL judge: {unread} frame(s) could not be read as xyz "
                     "coordinates and were not judged")
    return notes


def read_arrangements(candidates: List[Candidate], table: CrystalTable, smiles: str,
                      workers: int = 1) -> Tuple[Optional[str], List[str]]:
    """Fill ``candidate.arrangement`` (the R2 key) of every frame not read yet;
    ``(pattern of the SMILES, errors)``."""
    todo = [c for c in candidates if not c.arrangement_read]
    if not todo:
        return None, []
    pattern, keys, errors = table.frame_keys([c.coords for c in todo], smiles, workers=workers)
    for cand, key in zip(todo, keys):
        cand.arrangement, cand.arrangement_read = key, True
    return pattern, list(errors)


def codlik_scored(candidates: List[Candidate]) -> bool:
    """Whether the judge read the frames with ``WEDDELL2_COD_LIKELIHOOD=1``: a reading carries
    ``cod_coord_score`` (full_verdict writes it only then)."""
    return any(cand.has_reading and "cod_coord_score" in cand.judge for cand in candidates)


def cod_fine_scored(candidates: List[Candidate]) -> bool:
    """Whether the judge read the frames with ``WEDDELL2_FINE_ORDER=1``: a reading carries
    ``cod_fine`` (:func:`delfin.weddell.detectors.cod_fine.fine_scored`)."""
    from delfin.weddell.detectors.cod_fine import fine_scored
    return fine_scored(cand.judge for cand in candidates if cand.has_reading)


def rank_candidates(candidates: List[Candidate], *, table: Optional[CrystalTable],
                    pattern: Optional[str], codlik: bool = True, fine: bool = True,
                    energy: Any = None) -> List[Candidate]:
    """WEDDELL's order (:func:`delfin.crystaltables.ranking.order_key`): every
    judged frame before every frame the judge gave no reading for, then no hard
    finding first, then the crystal frequency of the frame's arrangement under
    *pattern* (R2, when a table is given), then clean before not judged, then
    the tool preference (MANTA2 first among equals), then the tool's own
    emitted order.  A broken frame has no arrangement.  When the judge that
    read the frames had ``WEDDELL2_COD_LIKELIHOOD=1`` (its readings carry
    ``judge["cod_coord_score"]``), the frame's COD coordinate likelihood (the
    surprise beyond the calibrated p99.9 line; none read counts as 0) comes
    after clean and before the tool preference: a sort position, never a hard
    finding.  The order follows the readings, not this process's environment,
    so it is the order of the configuration the judge ran with.  When the judge
    had ``WEDDELL2_FINE_ORDER=1`` (readings carry ``judge["cod_fine"]``), the fine
    key (:func:`delfin.weddell.detectors.cod_fine.fine_key`: scored before not
    scored, then the lower F, F at the metal, the worst coordinate) follows the
    likelihood and comes before the tool preference.  ``codlik=False, fine=False``
    gives the order without either (the floor of :func:`codlik_floor`).

    A frame without a reading is unchecked: it is kept (the hard gate never
    drops it), but it never goes before a frame WEDDELL has read -- otherwise
    which frame wins would follow which frames a time limit happened to cut
    (user decision, 26.12.).  :func:`hard_gate` keeps that true after the
    gate: it drops a judged hard frame only while a judged clean frame stays
    ahead of every unjudged one, and when no judged frame is free of hard
    findings it drops none, so a judged frame still comes first and wins.
    Among themselves the frames without a
    reading keep the order above.  When every frame was judged, the order is
    the one of :func:`order_key`, unchanged.

    *energy* (a :class:`delfin.workflows.selection_energy.EnergyRequest`,
    SELECTION_ENERGY) puts the first K clean frames of that order in energy
    order, the order above breaking ties; the unjudged and hard frames go
    behind every clean one (in the order above, so a judged hard frame still
    goes before every unjudged one).  ``None`` or method none: the order above."""
    ordered = _weddell_order(candidates, table=table, pattern=pattern, codlik=codlik, fine=fine)
    if energy is None or not energy.on:
        return ordered
    from delfin.workflows.selection_energy import reorder_by_energy
    return reorder_by_energy(ordered, energy)


def _weddell_order(candidates: List[Candidate], *, table: Optional[CrystalTable],
                   pattern: Optional[str], codlik: bool = True,
                   fine: bool = True) -> List[Candidate]:
    """:func:`rank_candidates` without the energy."""
    from delfin.crystaltables.ranking import RankingTable, order_key

    class _Freq:
        def frequency(self, pat: Optional[str], arrangement: Optional[str]) -> int:
            if table is None or not arrangement:
                return 0
            try:
                return int(table.frequency(pat, arrangement) or 0)
            except Exception:                       # noqa: BLE001
                return 0

    freq = _Freq() if table is not None else RankingTable()
    value = None
    if codlik and codlik_scored(candidates):
        from delfin.weddell.detectors.cod_coord_likelihood import order_value as value
    fine_key = None
    if fine and cod_fine_scored(candidates):
        from delfin.weddell.detectors.cod_fine import UNSCORED_KEY, fine_key
    keys = {}
    for cand in candidates:
        arrangement = None if cand.broken else cand.arrangement
        key = order_key(freq, pattern or "", arrangement, cand.cleanliness() == 0,
                        (cand.tool_rank, cand.emitted, cand.index), hard=cand.hard)
        if value is not None:
            score = value(cand.judge.get("cod_coord_score")) if cand.has_reading else 0.0
            key = key[:3] + (score,) + key[3:]
        if fine_key is not None:
            cut = 3 if value is None else 4         # after clean and the likelihood, before the tool
            key = key[:cut] + (fine_key(cand.judge) if cand.has_reading else UNSCORED_KEY) + key[cut:]
        keys[cand.index] = key
        cand.crystal_frequency = float(-keys[cand.index][1])
    return sorted(candidates, key=lambda c: (0 if c.has_reading else 1, keys[c.index]))


def hard_gate(ordered: List[Candidate], keep_hard: bool
              ) -> Tuple[List[Candidate], List[Dict[str, Any]], str]:
    """Drop frames with a hard WEDDELL finding -- never all of them, and never
    all the judged ones while unjudged frames remain (those would then win
    unchecked: the gate keeps every frame instead, judged ones first).

    Returns ``(kept, drops, note)``; every dropped frame is in *drops* with the
    hard finding types that dropped it.
    """
    if keep_hard:
        return list(ordered), [], "SELECTION_KEEP_HARD=yes: no frame dropped"
    clean = [c for c in ordered if not c.hard]
    if not clean:
        return list(ordered), [], ("every frame has a hard finding: the gate keeps "
                                   "them all rather than drop the whole ensemble")
    if len(clean) < len(ordered) and not any(c.has_reading for c in clean):
        # Every frame WEDDELL read has a hard finding; the rest were not
        # judged.  Dropping the hard ones would let an unchecked frame win over
        # every frame WEDDELL read (user decision 26.12.: an unjudged frame is
        # kept but never beats a checked one).  So the gate keeps them all, as
        # when every frame is hard, in the ranked order: judged hard frames,
        # then the frames without a reading.
        return list(ordered), [], ("every judged frame has a hard finding and the rest "
                                   "were not judged: the gate keeps them all, the judged "
                                   "frames first, rather than let an unchecked frame win")
    drops = [{"index": c.index, "tool": c.tool, "label": c.label,
              "reason": "hard WEDDELL finding",
              "hard_types": c.judge.get("hard_types", [])}
             for c in ordered if c.hard]
    return clean, drops, f"{len(drops)} frame(s) with a hard finding dropped"


def apply_scope(ordered: List[Candidate], settings: SelectionSettings) -> List[Candidate]:
    """The frames the scope keeps, isomer-stratified.

    Isomer ranks follow the first appearance of each isomer in *ordered*;
    conformer ranks count inside an isomer.  The result is in stratified order:
    the best frame of each isomer first, then the second of each, and so on.
    """
    groups: Dict[Any, List[Candidate]] = {}
    order: List[Any] = []
    for cand in ordered:
        key = cand.isomer_key if cand.isomer_key is not None else ("<no isomer key>",)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(cand)
    for rank, key in enumerate(order, start=1):
        for conf, cand in enumerate(groups[key], start=1):
            cand.isomer_rank, cand.conformer_rank = rank, conf

    scope = settings.scope
    per_isomer = settings.conformers_per_isomer
    if scope == "ONE":
        return ordered[:1]
    if scope == "ALL":
        return ordered[:settings.max_frames]
    if scope == "BEST_ISOMER":
        return groups[order[0]][:per_isomer] if order else []
    if scope == "ALL_ISOMERS":
        isomers, per = order, 1
    else:                                           # ISOMERS_CONFORMERS
        isomers, per = order[:settings.top_k], per_isomer
    picked: List[Candidate] = []
    for round_ in range(per):
        for key in isomers:
            if round_ < len(groups[key]):
                picked.append(groups[key][round_])
    return picked[:settings.max_frames]


#: The share of the GUPPY shortlist (SELECTION_TOP_K isomers) the COD coordinate likelihood may
#: never displace: the first max(1, int(top_k * share)) frames of the order WITHOUT the likelihood
#: always stay in the shortlist, and the likelihood fills the rest.  Half: the frames today's order
#: would start from keep their places, the score decides the other half; at least 1, so the first
#: frame of today's order is always among the starts.  No energy exists where the shortlist is cut
#: (GUPPY's xTB runs after the selection), so "today's order" is the floor's measure, not an energy.
CODLIK_FLOOR_SHARE = 0.5


def codlik_floor_size(settings: SelectionSettings) -> int:
    """How many frames of the order without the likelihood always stay (at least 1)."""
    return max(1, int(settings.top_k * CODLIK_FLOOR_SHARE))


def codlik_floor(kept: List[Candidate], plain_kept: List[Candidate], settings: SelectionSettings
                 ) -> Tuple[List[Candidate], List[Candidate]]:
    """``(order, floor)``: *kept* (the order with the likelihood) rearranged so that
    :func:`apply_scope` keeps the floor -- the first :func:`codlik_floor_size` frames that
    apply_scope would keep from *plain_kept* (the same frames, ordered without the likelihood).

    Each floor frame leads its isomer, every floor isomer is among the SELECTION_TOP_K isomers,
    and the rest of the places go to the other isomers in the likelihood's order.  The isomers
    and frames inside the shortlist keep the likelihood's order.  Only for ISOMERS_CONFORMERS
    (the default scope); any other scope gets *kept* unchanged and an empty floor."""
    if settings.scope != "ISOMERS_CONFORMERS":
        return list(kept), []

    def _key(cand: Candidate) -> Any:
        return cand.isomer_key if cand.isomer_key is not None else ("<no isomer key>",)

    floor = apply_scope(plain_kept, settings)[:codlik_floor_size(settings)]
    floor_ids = {c.index for c in floor}
    floor_isomers = {_key(c) for c in floor}
    groups: Dict[Any, List[Candidate]] = {}
    order: List[Any] = []
    for cand in kept:
        key = _key(cand)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(cand)
    free = max(0, settings.top_k - len(floor_isomers))
    chosen = set(floor_isomers)
    for key in order:
        if free <= 0:
            break
        if key not in chosen:
            chosen.add(key)
            free -= 1
    front: List[Candidate] = []
    back: List[Candidate] = []
    for key in order:
        frames = groups[key]
        frames = [c for c in frames if c.index in floor_ids] + [c for c in frames if c.index not in floor_ids]
        (front if key in chosen else back).extend(frames)
    return front + back, floor


def _table_provenance(table: CrystalTable) -> Dict[str, Any]:
    out: Dict[str, Any] = {"name": getattr(table, "name", "?"),
                           "version": getattr(table, "version", "?")}
    try:
        out.update(table.provenance() or {})
    except Exception as exc:                        # noqa: BLE001
        out["provenance_error"] = f"{type(exc).__name__}: {exc}"
    return out


def _n_arrangements(table: CrystalTable, pattern: Optional[str]) -> Optional[int]:
    fn = getattr(table, "n_arrangements", None)
    try:
        return int(fn(pattern)) if callable(fn) else None
    except Exception:                               # noqa: BLE001
        return None


@dataclass
class SelectionResult:
    selected: List[Candidate]
    ranking_used: str
    report_path: Path
    notes: List[str]
    energy: Optional[Dict[str, Any]] = None     # what SELECTION_ENERGY did (None: off)


def _energy_request(settings: SelectionSettings, smiles: str, candidates: List[Candidate],
                    context: Any) -> Any:
    """The SELECTION_ENERGY request, or ``None`` when it is off."""
    if settings.energy_method in ("", "none"):
        return None
    from delfin.workflows import selection_energy as se
    if context is None:
        # Outside the funnel: its resolution with no multiplicity given.
        context = se.funnel_energy_context(
            smiles, candidates[0].coords if candidates else [], multiplicities=(),
            override=None, rank_multiplicity=None)
    return se.EnergyRequest(method=settings.energy_method, mode=settings.energy_mode,
                            k=settings.energy_k, tie_kcal=settings.energy_tie_kcal,
                            context=context, workers=settings.judge_workers,
                            timeout_s=settings.energy_timeout_s)


def run_selection(candidates: List[Candidate], *, smiles: str, settings: SelectionSettings,
                  workdir: Path, versions: Optional[Mapping[str, Any]] = None,
                  weddell_config: str = "default", judge: Optional[JudgeFn] = None,
                  notes: Sequence[str] = (),
                  deadline_cuts: Optional[List[Dict[str, Any]]] = None,
                  energy_context: Any = None) -> SelectionResult:
    """Judge, rank, gate and scope *candidates*; write SELECT/selection_report.json.

    *deadline_cuts*: the stages a time limit already cut short (the builds);
    a judge the time limit stopped on some frames is appended to it, and the
    report carries ``deadline_truncated`` and the cuts only when there is one.

    *energy_context* (:class:`delfin.workflows.selection_energy.EnergyContext`)
    is the charge and the multiplicities the funnel ranks the frames at; it
    is read only under SELECTION_ENERGY.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    report_notes = list(notes)
    if deadline_cuts is None:
        deadline_cuts = []
    if judge is None:
        report_notes.extend(judge_candidates(candidates, smiles, config_name=weddell_config,
                                             workers=settings.judge_workers,
                                             deadline_cuts=deadline_cuts))
    else:
        judge(candidates, smiles)
    identity, identity_name = isomer_identity()
    for cand in candidates:
        cand.isomer_key = identity(cand.coords)

    table, table_note = (None, "SELECTION_RANKING=CLEAN")
    ranking_used = "CLEAN"
    pattern: Optional[str] = None
    crystal: Dict[str, Any] = {}
    if settings.ranking == "CRYSTAL":
        table, table_note = load_crystal_table()
        ranking_used = "CRYSTAL" if table is not None else "CLEAN"
        if table is None:
            logger.warning("WEDDELL selection: %s.", table_note)
    report_notes.append(table_note)
    if table is not None:
        pattern, key_errors = read_arrangements(candidates, table, smiles,
                                                workers=settings.judge_workers)
        try:
            support = int(table.support(pattern) or 0)
        except Exception:                           # noqa: BLE001
            support = 0
        crystal = {"table": _table_provenance(table), "pattern": pattern,
                   "pattern_support": support,
                   "pattern_arrangements": _n_arrangements(table, pattern),
                   "frames_with_arrangement": sum(1 for c in candidates if c.arrangement),
                   "key_errors": key_errors}
        if support == 0:
            report_notes.append("no crystal-table row for this coordination pattern: the "
                                "frames keep the CLEAN order (R1)")

    energy = _energy_request(settings, smiles, candidates, energy_context)
    if energy is not None:
        report_notes.append(f"SELECTION_ENERGY={energy.method} ({energy.mode}): the first "
                            f"{energy.k} clean frames are in energy order")
    # WEDDELL's order (with the COD likelihood when the judge scored it), then the hard gate,
    # then the likelihood's floor, then the energy head over the kept frames.  The energy head
    # sees the same first K clean frames as over the whole order (the hard frames sort last and
    # are never clean), so without the likelihood this is rank_candidates(..., energy=energy).
    ordered = rank_candidates(candidates, table=table, pattern=pattern)
    kept, drops, gate_note = hard_gate(ordered, settings.keep_hard)
    report_notes.append(gate_note)
    fine_on = cod_fine_scored(candidates)
    if (codlik_scored(candidates) or fine_on) and settings.scope == "ISOMERS_CONFORMERS":
        # the likelihood and F may reorder isomers, but never displace the floor of today's
        # order: the order without the likelihood AND without F (user decision 27.12.: the
        # floor stays as shipped, a floor frame leads its isomer)
        plain_kept, _, _ = hard_gate(rank_candidates(candidates, table=table, pattern=pattern,
                                                     codlik=False, fine=False), settings.keep_hard)
        kept, floor = codlik_floor(kept, plain_kept, settings)
        if fine_on:
            report_notes.append(f"COD coordinate likelihood and fine order F: the first {len(floor)} "
                                "frame(s) of the order without them stay in the shortlist (floor), "
                                "they order the rest")
        else:
            report_notes.append(f"COD coordinate likelihood: the first {len(floor)} frame(s) of the "
                                "order without it stay in the shortlist (floor), it orders the rest")
    if energy is not None and energy.on:
        from delfin.workflows.selection_energy import reorder_by_energy
        kept = reorder_by_energy(kept, energy)
        in_kept = {c.index for c in kept}
        # Every judged frame stays before every frame without a reading, as in
        # rank_candidates: a judged frame the hard gate dropped is listed before an
        # unjudged frame it kept (stable sort, the energy order of the kept frames stays).
        ordered = sorted(kept + [c for c in ordered if c.index not in in_kept],
                         key=lambda c: 0 if c.has_reading else 1)
    selected = apply_scope(kept, settings)
    if not selected and ordered:
        selected = ordered[:1]
        report_notes.append("the scope kept nothing; the best frame goes on")
    chosen = {c.index for c in selected}
    logger.info("WEDDELL selection: %d frame(s) judged, %d dropped by the hard gate, "
                "%d selected (%s, scope %s, K=%d, m=%d).", len(candidates), len(drops),
                len(selected), ranking_used, settings.scope, settings.top_k,
                settings.conformers_per_isomer)

    report = {
        "selection": settings.mode,
        "ranking_requested": settings.ranking,
        "ranking_used": ranking_used,
        "scope": settings.scope,
        "top_k": settings.top_k,
        "conformers_per_isomer": settings.conformers_per_isomer,
        "keep_hard": settings.keep_hard,
        "max_frames": settings.max_frames,
        "isomer_identity": identity_name,
        "crystal_ranking": crystal or None,
        "weddell_config": weddell_config,
        "resolved_versions": dict(versions or {}),
        "notes": report_notes,
        "n_frames": len(candidates),
        "n_dropped": len(drops),
        "n_selected": len(selected),
        "dropped": drops,
        "frames": [
            {"index": c.index, "tool": c.tool, "label": c.label, "emitted": c.emitted,
             "judge": c.judge,
             "isomer_key": None if c.isomer_key is None else repr(c.isomer_key),
             "arrangement": c.arrangement, "broken": c.broken,
             "crystal_frequency": c.crystal_frequency, "isomer_rank": c.isomer_rank,
             "conformer_rank": c.conformer_rank, "selected": c.index in chosen,
             "order": pos}
            for pos, c in enumerate(ordered)
        ],
        "selected": [c.index for c in selected],
    }
    if deadline_cuts:
        # Only a run a time limit cut carries these keys.
        report["deadline_truncated"] = True
        report["deadline_cuts"] = [dict(c) for c in deadline_cuts]
    if energy is not None:
        report["selection_energy"] = energy.record
    if fine_on:
        # Only a run whose readings carry cod_fine (WEDDELL2_FINE_ORDER=1) has this key; the
        # dead zone of the sort number acts in SORT FRAMES only (the funnel has no sort number).
        from delfin.weddell.detectors.cod_fine import FINE_DEAD_ZONE
        report["fine"] = {"n_scored": sum(1 for c in candidates if c.has_reading
                                          and "cod_fine" in c.judge),
                          "dead_zone": FINE_DEAD_ZONE}
    report_path = workdir / "selection_report.json"
    report_path.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    with (workdir / "selected.xyz").open("w", encoding="utf-8") as handle:
        for c in selected:
            handle.write(f"{len(c.coords)}\niso{c.isomer_rank} c{c.conformer_rank} "
                         f"{'HARD ' if c.hard else ''}{c.tool} {c.label}\n")
            handle.write("\n".join(c.coords) + "\n")
    return SelectionResult(selected=selected, ranking_used=ranking_used,
                           report_path=report_path, notes=report_notes,
                           energy=energy.record if energy is not None else None)
