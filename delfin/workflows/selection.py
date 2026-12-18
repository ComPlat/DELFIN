"""The WEDDELL selection: which built frames go on into the funnel.

Stage order, fixed: build -> SELECTION -> MANTA_SCREEN -> MANTA_OPT ->
MANTA_REFINE -> OCCUPIER.  The selection judges every built frame with WEDDELL
(:mod:`delfin.common.weddell_judge`, ``full`` mode), puts them in WEDDELL's
order, drops frames with a hard finding (never all of them), and keeps the
frames the CONTROL scope asks for -- isomer-stratified, so the first K frames
are K different isomers before any isomer gets a second conformer.  Its output
is the ensemble MANTA_SCREEN sees.

Why the ranking and not the routing: WEDDELL's crystal-frequency order (R2)
lifts every constructor by about 15 points on "first frame = crystal isomer";
choosing the constructor per class adds at most about 2.  Stratification by
isomer adds 7 points at K = 10 (85.7 % recall for the MANTA2 + Molassembler
pair).  Numbers: AUTO_BUILDER_1812 (aggregates only).

Two parts are pluggable because better versions are coming:

* **the isomer identity** (:func:`set_isomer_identity`): today WEDDELL's
  geometric coordination-isomer fingerprint (donor multiset + which donor
  pairs sit trans), which merges mirror images; WEDDELL2 will give a finer
  per-frame fingerprint;
* **the crystal table** (:func:`register_crystal_table_loader`): the R2 order
  needs the crystal-frequency table, which a separate PR ships.  Until a loader
  answers, ``SELECTION_RANKING=CRYSTAL`` runs the CLEAN order and the report
  says so.

Every decision is written to ``SELECT/selection_report.json``: the frames, their
judge readings, the order, every frame the hard gate dropped and why, the
ranking that actually ran and the resolved versions.  No crystal structure is
read here; WEDDELL judges reference-free.
"""

from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import (Any, Callable, Dict, Hashable, List, Mapping, Optional, Protocol,
                    Sequence, Tuple)

logger = logging.getLogger(__name__)

__all__ = [
    "SELECTION_MODES", "RANKINGS", "SCOPES", "SelectionSettings", "Candidate",
    "CrystalTable", "selection_settings", "set_isomer_identity", "isomer_identity",
    "weddell_isomer_key", "register_crystal_table_loader", "load_crystal_table",
    "judge_candidates", "rank_candidates", "hard_gate", "apply_scope", "run_selection",
]

SELECTION_MODES: Tuple[str, ...] = ("NONE", "WEDDELL")
RANKINGS: Tuple[str, ...] = ("CRYSTAL", "CLEAN")
SCOPES: Tuple[str, ...] = ("ONE", "BEST_ISOMER", "ALL_ISOMERS", "ISOMERS_CONFORMERS", "ALL")

#: Frames per judge child; the children run side by side.
JUDGE_CHUNK = 12
#: Seconds one judge child may take per frame it holds.
JUDGE_SECONDS_PER_FRAME = 120.0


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
    isomer_rank: Optional[int] = None
    conformer_rank: Optional[int] = None

    @property
    def hard(self) -> bool:
        return bool(self.judge.get("n_hard")) and not self.judge.get("error")

    @property
    def has_reading(self) -> bool:
        return "n_hard" in self.judge and not self.judge.get("error")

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
    return SelectionSettings(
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

    ``frequency`` answers how often an isomer (by the identity in use) is seen
    in crystals of complexes like *smiles*; ``None`` or 0 for never or unknown.
    ``name`` and ``version`` go into the report.
    """
    name: str
    version: str

    def frequency(self, isomer_key: Hashable, smiles: str) -> Optional[float]:
        ...


_TABLE_LOADERS: List[Callable[[], Optional[CrystalTable]]] = []


def register_crystal_table_loader(loader: Callable[[], Optional[CrystalTable]]) -> None:
    """Register a loader; the first one that returns a table is used."""
    if loader not in _TABLE_LOADERS:
        _TABLE_LOADERS.append(loader)


def _default_table_loader() -> Optional[CrystalTable]:
    """The crystal-tables PR's loader, when that PR is in this DELFIN.

    Expected entry point: ``delfin.crystal_tables.load_r2_table()`` returning
    an object with the :class:`CrystalTable` interface (or ``None``).
    """
    try:
        import importlib
        module = importlib.import_module("delfin.crystal_tables")
    except Exception:                               # noqa: BLE001
        return None
    loader = getattr(module, "load_r2_table", None)
    return loader() if callable(loader) else None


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


def judge_candidates(candidates: List[Candidate], smiles: str, *, config_name: str,
                     workers: int = 4) -> None:
    """Fill ``candidate.judge`` with WEDDELL's full reading of every frame.

    ``n_hard``, ``gate_score``, ``realism_score``, ``n_findings`` and the types
    of the hard findings; a frame the judge could not read carries ``error``
    and counts as not judged (it is never dropped by the gate for that).
    """
    from delfin.common.weddell_judge import judge_xyz

    chunks = [candidates[i:i + JUDGE_CHUNK] for i in range(0, len(candidates), JUDGE_CHUNK)]

    def _judge_chunk(chunk: List[Candidate]) -> None:
        text = "".join(f"{len(c.coords)}\nframe {c.index}\n" + "\n".join(c.coords) + "\n"
                       for c in chunk)
        record = judge_xyz(text, smiles, mode="full", config=config_name, frames="all",
                           timeout=JUDGE_SECONDS_PER_FRAME * len(chunk))
        frames = record.get("frames") or []
        for k, cand in enumerate(chunk):
            if record.get("error") or k >= len(frames):
                cand.judge = {"error": record.get("error") or "no reading for this frame"}
                continue
            reading = frames[k]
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

    if not chunks:
        return
    with ThreadPoolExecutor(max_workers=max(1, min(int(workers), len(chunks)))) as pool:
        list(pool.map(_judge_chunk, chunks))


def rank_candidates(candidates: List[Candidate], *, table: Optional[CrystalTable],
                    smiles: str) -> List[Candidate]:
    """WEDDELL's order: crystal frequency of the isomer (R2, when a table is
    given), then clean before unknown before hard, then the tool preference
    (MANTA2 first among equals), then the tool's own emitted order."""
    for cand in candidates:
        freq = 0.0
        if table is not None and cand.isomer_key is not None:
            try:
                freq = float(table.frequency(cand.isomer_key, smiles) or 0.0)
            except Exception:                       # noqa: BLE001
                freq = 0.0
        cand.crystal_frequency = freq
    return sorted(candidates, key=lambda c: (-c.crystal_frequency, c.cleanliness(),
                                             c.tool_rank, c.emitted, c.index))


def hard_gate(ordered: List[Candidate], keep_hard: bool
              ) -> Tuple[List[Candidate], List[Dict[str, Any]], str]:
    """Drop frames with a hard WEDDELL finding -- never all of them.

    Returns ``(kept, drops, note)``; every dropped frame is in *drops* with the
    hard finding types that dropped it.
    """
    if keep_hard:
        return list(ordered), [], "SELECTION_KEEP_HARD=yes: no frame dropped"
    clean = [c for c in ordered if not c.hard]
    if not clean:
        return list(ordered), [], ("every frame has a hard finding: the gate keeps "
                                   "them all rather than drop the whole ensemble")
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


@dataclass
class SelectionResult:
    selected: List[Candidate]
    ranking_used: str
    report_path: Path
    notes: List[str]


def run_selection(candidates: List[Candidate], *, smiles: str, settings: SelectionSettings,
                  workdir: Path, versions: Optional[Mapping[str, Any]] = None,
                  weddell_config: str = "default", judge: Optional[JudgeFn] = None,
                  notes: Sequence[str] = ()) -> SelectionResult:
    """Judge, rank, gate and scope *candidates*; write SELECT/selection_report.json."""
    workdir.mkdir(parents=True, exist_ok=True)
    report_notes = list(notes)
    if judge is None:
        judge_candidates(candidates, smiles, config_name=weddell_config,
                         workers=settings.judge_workers)
    else:
        judge(candidates, smiles)
    identity, identity_name = isomer_identity()
    for cand in candidates:
        cand.isomer_key = identity(cand.coords)

    table, table_note = (None, "SELECTION_RANKING=CLEAN")
    ranking_used = "CLEAN"
    if settings.ranking == "CRYSTAL":
        table, table_note = load_crystal_table()
        ranking_used = "CRYSTAL" if table is not None else "CLEAN"
        if table is None:
            logger.warning("WEDDELL selection: %s.", table_note)
    report_notes.append(table_note)

    ordered = rank_candidates(candidates, table=table, smiles=smiles)
    kept, drops, gate_note = hard_gate(ordered, settings.keep_hard)
    report_notes.append(gate_note)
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
             "crystal_frequency": c.crystal_frequency, "isomer_rank": c.isomer_rank,
             "conformer_rank": c.conformer_rank, "selected": c.index in chosen,
             "order": pos}
            for pos, c in enumerate(ordered)
        ],
        "selected": [c.index for c in selected],
    }
    report_path = workdir / "selection_report.json"
    report_path.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    with (workdir / "selected.xyz").open("w", encoding="utf-8") as handle:
        for c in selected:
            handle.write(f"{len(c.coords)}\niso{c.isomer_rank} c{c.conformer_rank} "
                         f"{'HARD ' if c.hard else ''}{c.tool} {c.label}\n")
            handle.write("\n".join(c.coords) + "\n")
    return SelectionResult(selected=selected, ranking_used=ranking_used,
                           report_path=report_path, notes=report_notes)
