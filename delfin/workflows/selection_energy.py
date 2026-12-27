"""SELECTION_ENERGY: an energy after "no hard finding" in WEDDELL's order.

Off by default (``SELECTION_ENERGY`` empty or ``none``): nothing here runs and
the selection and SORT FRAMES order exactly as before.  Switched on, the first
``SELECTION_ENERGY_K`` clean frames of WEDDELL's order (no hard finding, judged)
are put in energy order, lowest first; WEDDELL's order breaks the ties (exact
ones, or inside ``SELECTION_ENERGY_TIE`` kcal/mol).  A clean frame that gets no
energy (a failed or timed-out call, a non-finite number) keeps its own place
in WEDDELL's order; the scored frames fill the other places.  The other clean
frames follow in WEDDELL's order, then the unjudged and the hard ones, also in
WEDDELL's order: an energy never lifts a frame with a hard finding.  When no
frame gets an energy at all, the head does nothing: WEDDELL's order stands
whole, and the record says why.

The method is a choice (``gfnff``, ``gfn2``, ``gxtb``) and so is the mode:
``sp`` is a single point on the frame as built, ``opt`` the energy after a
held-shell optimisation (metal and donors kept where the builder put them,
:func:`delfin.gxtb_optimise.optimise`, the MANTA_OPT stage's own held-shell
runner); the frame handed on stays the built one either way.  On raw builder
frames neither energy picks the crystal isomer more often than WEDDELL's order
(GFN2 is then the cheap choice); on relaxed ensembles g-xTB picks the
lowest-DFT frame far more often than GFN2 or WEDDELL's order.

The spin is never chosen here.  Each energy is computed at a multiplicity the
funnel ranks the frame at anyway -- every entry of the funnel's list, or the
parity rule when there is none (an assumption, and the record says so) -- and
frames are ordered inside one multiplicity only.  Several multiplicities are
dealt out in rounds with the screen's own rule
(:func:`delfin.guppy_sampling._rounds_by_multiplicity`).

The single points are the screen's own calls (same method, charge and
solvent), and every key the head reads or writes carries the spin (uhf): the
cache is shared with the screen whenever the screen keys by spin too (several
multiplicities, and every g-xTB call), and an energy at one multiplicity is
never handed out as another's.  GFN2 and GFN-FF single points run in the
screen's solvent (ALPB); g-xTB and the held-shell optimisation run in the gas
phase, and the record names the solvent of each multiplicity's method.  An
optimisation stops after ``SELECTION_ENERGY_TIMEOUT`` seconds (default 600)
and that frame has no energy.  A g-xTB frame that cannot be
had (no build, or the call fails) is computed with GFN2 instead; energies of
two methods are never compared, so that multiplicity is then ordered by GFN2
throughout, and the record names the frame and the reason.
"""

from __future__ import annotations

import hashlib
import math
import os
import shutil
import tempfile
import threading
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

METHODS: Tuple[str, ...] = ("none", "gfnff", "gfn2", "gxtb")
MODES: Tuple[str, ...] = ("sp", "opt")
#: The method a g-xTB frame falls back to.
FALLBACK_METHOD = "gfn2"
#: Entries the held-shell optimisation cache keeps (the single points live in
#: the screen's caches).
OPT_CACHE_MAX = 512
_OPT_CACHE: "OrderedDict[Tuple[Any, ...], float]" = OrderedDict()
_OPT_CACHE_LOCK = threading.Lock()
#: Seconds one held-shell optimisation may run (SELECTION_ENERGY_TIMEOUT).
OPT_TIMEOUT_S = 600.0


def _finite_energy(value: Any) -> Optional[float]:
    """*value* as a float, or ``None`` when it is missing, not a number or infinite."""
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _solvent_of(method: str, mode: str, solvent: str) -> str:
    """The solvent an energy of *method* / *mode* is really computed in."""
    if mode == "opt" or method == "gxtb" or not solvent:
        return "gas phase"
    return f"{solvent} (ALPB)"


@dataclass
class EnergyContext:
    """Charge and multiplicities the energies are computed at (never chosen here)."""
    charge: int = 0
    multiplicities: Tuple[int, ...] = (1,)
    first: int = 1
    source: str = "parity rule"
    assumed: bool = True
    solvent: str = ""

    def context_record(self) -> Dict[str, Any]:
        return {"charge": self.charge, "multiplicities": list(self.multiplicities),
                "first_multiplicity": self.first, "multiplicity_source": self.source,
                "multiplicity_assumed": self.assumed,
                "screen_solvent": self.solvent or "gas phase"}


@dataclass
class EnergyRequest:
    """What the energy head is asked to do, and (after it ran) what it did."""
    method: str
    mode: str = "sp"
    k: int = 10
    tie_kcal: float = 0.0
    context: EnergyContext = field(default_factory=EnergyContext)
    workers: int = 1
    record: Optional[Dict[str, Any]] = None
    timeout_s: float = OPT_TIMEOUT_S

    @property
    def on(self) -> bool:
        return self.method in METHODS and self.method != "none"


def energy_method_of(text: Any) -> str:
    """``SELECTION_ENERGY`` as one of :data:`METHODS` (anything else: none)."""
    value = str(text or "").strip().lower()
    return value if value in METHODS else "none"


def energy_mode_of(text: Any) -> str:
    """``SELECTION_ENERGY_MODE`` as one of :data:`MODES` (anything else: sp)."""
    value = str(text or "").strip().lower()
    return value if value in MODES else "sp"


# --------------------------------------------------------------------------
# Multiplicity and charge: read off the funnel, never chosen
# --------------------------------------------------------------------------

def funnel_energy_context(smiles: str, coords: Sequence[str], *,
                          multiplicities: Sequence[int], override: Optional[int],
                          rank_multiplicity: Optional[int],
                          solvent: str = "") -> EnergyContext:
    """The charge and multiplicities the funnel's screen will rank the frames at.

    The same resolution as :func:`delfin.guppy_sampling.run_funnel`: the CONTROL
    multiplicity when it names one, else ``MANTA_MULTIPLICITIES``, else
    ``MANTA_RANK_MULTIPLICITY``, else the parity rule on the electron count.
    The charge is the funnel's (from the SMILES).  Only the last case is an
    assumption.
    """
    from delfin import guppy_sampling as sampling

    charge = int(sampling._derive_charge_from_smiles(smiles))
    if override is not None:
        wanted, source = [int(override)], "CONTROL multiplicity"
    elif multiplicities:
        wanted, source = [int(m) for m in multiplicities if int(m) >= 1], "MANTA_MULTIPLICITIES"
    else:
        wanted = [sampling._resolve_pre_opt_multiplicity(rank_multiplicity, coords, charge)]
        source = "MANTA_RANK_MULTIPLICITY" if rank_multiplicity else "parity rule"
    wanted = sorted(dict.fromkeys(wanted)) or [1]
    first = sampling.continue_multiplicity(wanted, rank_multiplicity, coords, charge)
    return EnergyContext(charge=charge, multiplicities=tuple(wanted), first=int(first),
                         source=source, assumed=source == "parity rule",
                         solvent=str(solvent or ""))


def stated_energy_context(charge: int, multiplicity: int, source: str) -> EnergyContext:
    """One charge and multiplicity someone stated (the dashboard's q and M boxes)."""
    mult = max(1, int(multiplicity or 1))
    return EnergyContext(charge=int(charge or 0), multiplicities=(mult,), first=mult,
                         source=source, assumed=False)


# --------------------------------------------------------------------------
# One energy (kcal/mol), through the helpers the funnel already uses
# --------------------------------------------------------------------------

def _sp_energy_kcal(block: str, method: str, charge: int, multiplicity: int,
                    solvent: str, spin_key: bool) -> float:
    uhf = max(0, int(multiplicity) - 1)
    if method == "gxtb":
        # The screen's own g-xTB call (delfin.gxtb, gas phase, cached there).
        from delfin.common.units import HARTREE_TO_KCAL_MOL
        from delfin.guppy_sampling import gxtb_screen_energy
        return float(gxtb_screen_energy(block, charge=charge, uhf=uhf)) * HARTREE_TO_KCAL_MOL
    # The screen's own xtb call: same arguments, same coordinate-hash cache.
    from delfin.manta import _gfnff_rank as ranking
    if not ranking.available(method):
        raise RuntimeError(f"no verified xtb binary for {method}")
    kwargs = {"spin_in_cache_key": True} if spin_key else {}
    energy = ranking.gfnff_energy(block, charge=charge, uhf=uhf, method=method,
                                  solvent=solvent, **kwargs)
    if energy is None:
        raise RuntimeError(f"xtb ({method}) gave no energy")
    return float(energy)


def _held_shell_energy_kcal(coords: Sequence[str], method: str, charge: int,
                            multiplicity: int, timeout: float = OPT_TIMEOUT_S) -> float:
    block = "\n".join(coords)
    key = (hashlib.sha256(block.encode()).hexdigest(), method, "opt", int(charge),
           int(multiplicity))
    with _OPT_CACHE_LOCK:
        cached = _OPT_CACHE.get(key)
        if cached is not None:
            _OPT_CACHE.move_to_end(key)
    if cached is not None:
        return cached
    from delfin.common.units import HARTREE_TO_KCAL_MOL
    from delfin.guppy_sampling import held_shell_atoms
    from delfin.gxtb_optimise import optimise

    binary = flags = None
    if method != "gxtb":
        from delfin.manta import _gfnff_rank as ranking
        binary = ranking.binary_for(method)
        if binary is None:
            raise RuntimeError(f"no verified xtb binary for {method}")
        flags = list(ranking._METHOD_FLAGS[method])
    folder = tempfile.mkdtemp(prefix="delfin-selection-energy-")
    try:
        path = os.path.join(folder, "frame.xyz")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(f"{len(coords)}\n\n{block}\n")
        outcome = optimise(path, charge=int(charge), uhf=max(0, int(multiplicity) - 1),
                           held_atoms=held_shell_atoms(list(coords)) or None,
                           timeout=float(timeout), binary=binary, method_flags=flags)
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    energy = _finite_energy(outcome.get("energy"))
    if energy is None:
        raise RuntimeError(f"held-shell optimisation gave no finite energy ({method})")
    energy *= HARTREE_TO_KCAL_MOL
    with _OPT_CACHE_LOCK:
        _OPT_CACHE[key] = energy
        while len(_OPT_CACHE) > OPT_CACHE_MAX:
            _OPT_CACHE.popitem(last=False)
    return energy


def selection_frame_energy(coords: Sequence[str], *, method: str, mode: str, charge: int,
                           multiplicity: int, solvent: str = "",
                           spin_key: bool = True, timeout: float = OPT_TIMEOUT_S) -> float:
    """One frame's energy in kcal/mol; raises when it cannot be had.  *timeout*
    (seconds) bounds the held-shell optimisation of ``mode="opt"``."""
    if mode == "opt":
        return _held_shell_energy_kcal(coords, method, charge, multiplicity, timeout)
    return _sp_energy_kcal("\n".join(coords), method, charge, multiplicity, solvent, spin_key)


# --------------------------------------------------------------------------
# The order
# --------------------------------------------------------------------------

def selection_energy_order(head: Sequence[int],
                           energies: Mapping[Tuple[int, int], Optional[float]],
                           multiplicities: Sequence[int], first: int,
                           tie_kcal: float = 0.0) -> List[int]:
    """*head* (frame ids in WEDDELL's order) in energy order.

    Inside each multiplicity: lowest energy first, WEDDELL's place breaking
    ties (energies within *tie_kcal* of each other, counted from the lowest,
    share a bin).  A frame without a finite energy at that multiplicity keeps
    its own place in *head*; the scored frames fill the other places in energy
    order.  Several multiplicities are dealt out in rounds (the screen's rule)
    and every frame keeps its first place.
    """
    from delfin.guppy_sampling import _rounds_by_multiplicity

    place = {fid: pos for pos, fid in enumerate(head)}
    tie = _finite_energy(tie_kcal) or 0.0
    tie = tie if tie >= 1e-9 else 0.0          # a smaller window is no window
    items: List[Tuple[int, int]] = []
    for mult in multiplicities:
        value = {fid: _finite_energy(energies.get((fid, mult))) for fid in head}
        scored = [(value[fid], fid) for fid in head if value[fid] is not None]
        low = min((e for e, _ in scored), default=0.0)
        if tie > 0:
            # Float floor division: a huge spread gives a huge bin, never an error.
            scored.sort(key=lambda t: ((t[0] - low) // tie, place[t[1]]))
        else:
            scored.sort(key=lambda t: (t[0], place[t[1]]))
        fill = iter(fid for _, fid in scored)
        slots = [fid if value[fid] is None else next(fill) for fid in head]
        items.extend((fid, mult) for fid in slots)
    dealt = _rounds_by_multiplicity(items, mult_of=lambda t: t[1], first=first)
    out: List[int] = []
    for fid, _mult in dealt:
        if fid not in out:
            out.append(fid)
    return out


def compute_selection_energies(frames: Mapping[int, Sequence[str]], request: EnergyRequest,
                               energy_fn: Optional[Callable[..., float]] = None,
                               cancel=None):
    """Energies of *frames* (id -> coordinate rows) at every multiplicity.

    Returns ``(energies, per_frame, ranked_by, notes)``: ``energies[(id, m)]``
    in kcal/mol (``None``: none could be had), the per-frame record, the method
    each multiplicity is ordered by and the notes.
    """
    fn = energy_fn or selection_frame_energy
    ctx = request.context
    per_frame: Dict[int, Dict[str, Any]] = {
        fid: {"energy_kcal": {}, "method": {}, "notes": []} for fid in frames}
    # The optimisation's time limit goes only to the mode that has one.
    extra = {"timeout": float(request.timeout_s)} if request.mode == "opt" else {}

    def _energy_job(job):
        fid, mult, method = job
        if cancel is not None and cancel.is_set():
            return fid, mult, method, None, "stopped"
        try:
            # spin_key: uhf is in every cache key the head reads or writes, so
            # an energy at one multiplicity is never returned for another.
            raw = fn(frames[fid], method=method, mode=request.mode, charge=ctx.charge,
                     multiplicity=mult, solvent=ctx.solvent, spin_key=True, **extra)
        except Exception as exc:                    # noqa: BLE001 - recorded per frame
            return fid, mult, method, None, f"{type(exc).__name__}: {exc}"[:300]
        energy = _finite_energy(raw)
        if energy is None:
            return fid, mult, method, None, f"no finite energy ({raw!r})"[:300]
        return fid, mult, method, energy, None

    def _run_energy_jobs(jobs):
        if not jobs:
            return []
        workers = max(1, min(int(request.workers), len(jobs)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_energy_job, jobs))

    got: Dict[Tuple[int, int, str], Optional[float]] = {}
    failed: Dict[Tuple[int, int], str] = {}
    for fid, mult, method, energy, error in _run_energy_jobs(
            [(fid, m, request.method) for fid in frames for m in ctx.multiplicities]):
        got[(fid, mult, method)] = energy
        if error:
            failed[(fid, mult)] = error
    notes: List[str] = []
    ranked_by = {m: request.method for m in ctx.multiplicities}
    if request.method == "gxtb":
        fallback_mults = sorted({m for (_fid, m) in failed})
        for mult in fallback_mults:
            ranked_by[mult] = FALLBACK_METHOD
            for fid in frames:
                why = failed.get((fid, mult))
                if why:
                    per_frame[fid]["notes"].append(
                        f"M={mult}: g-xTB gave no energy ({why}); {FALLBACK_METHOD} instead")
            notes.append(f"M={mult}: g-xTB gave no energy for "
                         f"{sum(1 for (_f, m) in failed if m == mult)} frame(s); this "
                         f"multiplicity is ordered by {FALLBACK_METHOD} for every frame, so "
                         "energies of two methods are never compared ("
                         f"{FALLBACK_METHOD} in {_solvent_of(FALLBACK_METHOD, request.mode, ctx.solvent)}"
                         ", g-xTB in the gas phase)")
        jobs = [(fid, m, FALLBACK_METHOD) for m in fallback_mults for fid in frames]
        for fid, mult, method, energy, error in _run_energy_jobs(jobs):
            got[(fid, mult, method)] = energy
            if error:
                per_frame[fid]["notes"].append(
                    f"M={mult}: {FALLBACK_METHOD} failed too ({error}); keeps WEDDELL's place")
    elif failed:
        for (fid, mult), why in sorted(failed.items()):
            per_frame[fid]["notes"].append(f"M={mult}: no energy ({why}); keeps WEDDELL's place")
    energies: Dict[Tuple[int, int], Optional[float]] = {}
    for fid in frames:
        for mult in ctx.multiplicities:
            value = got.get((fid, mult, ranked_by[mult]))
            energies[(fid, mult)] = value
            per_frame[fid]["energy_kcal"][str(mult)] = value
            per_frame[fid]["method"][str(mult)] = ranked_by[mult]
    return energies, per_frame, ranked_by, notes


def energy_record(request: EnergyRequest, head_ids: Sequence[int], energies, per_frame,
                  ranked_by, notes, seconds: float) -> Dict[str, Any]:
    """What the energy head did, for selection_report.json and the panel."""
    ctx = request.context
    notes = list(notes)
    if ctx.assumed:
        notes.append(f"multiplicity {ctx.first} is an assumption (parity rule on the "
                     "electron count; no CONTROL multiplicity or MANTA_MULTIPLICITIES)")
    scored_mults = [m for m in ctx.multiplicities
                    if any(energies.get((fid, m)) is not None for fid in head_ids)]
    applied = bool(scored_mults)
    if not applied:
        notes.append("no frame got an energy: the head did nothing and WEDDELL's order "
                     "stands whole")
    else:
        notes.extend(f"M={m}: no frame got an energy; WEDDELL's order stands for this "
                     "multiplicity" for m in ctx.multiplicities if m not in scored_mults)
    return {
        "method": request.method, "mode": request.mode, "k": int(request.k),
        "tie_kcal": float(request.tie_kcal), **ctx.context_record(),
        "timeout_s": float(request.timeout_s) if request.mode == "opt" else None,
        "applied": applied,
        "ranked_by": {str(m): v for m, v in ranked_by.items()},
        "solvent": {str(m): _solvent_of(v, request.mode, ctx.solvent)
                    for m, v in ranked_by.items()},
        "frames": [{"index": fid, "weddell_order": pos, **per_frame[fid],
                    "multiplicity_assumed": ctx.assumed}
                   for pos, fid in enumerate(head_ids)],
        "fallbacks": [{"index": fid, "notes": per_frame[fid]["notes"]}
                      for fid in head_ids if per_frame[fid]["notes"]],
        "notes": notes,
        "n_frames_with_energy": sum(1 for fid in head_ids if any(
            energies.get((fid, m)) is not None for m in ctx.multiplicities)),
        "seconds": round(seconds, 3),
        "seconds_per_frame": round(seconds / max(1, len(head_ids)), 3),
    }


def reorder_by_energy(ordered: Sequence[Any], request: EnergyRequest,
                      energy_fn: Optional[Callable[..., float]] = None) -> List[Any]:
    """*ordered* (selection candidates in WEDDELL's order) under the energy head.

    Fills ``request.record``.  Off: *ordered* unchanged and no record.  On but
    no frame got an energy: *ordered* unchanged, and the record says so.
    """
    if not request.on:
        return list(ordered)
    started = time.monotonic()
    head = [c for c in ordered if c.cleanliness() == 0][:max(1, int(request.k))]
    head_ids = [c.index for c in head]
    energies, per_frame, ranked_by, notes = compute_selection_energies(
        {c.index: c.coords for c in head}, request, energy_fn)
    ctx = request.context
    request.record = energy_record(request, head_ids, energies, per_frame, ranked_by,
                                   notes, time.monotonic() - started)
    if not request.record["applied"]:
        return list(ordered)
    by_id = {c.index: c for c in head}
    moved = [by_id[i] for i in selection_energy_order(
        head_ids, energies, ctx.multiplicities, ctx.first, request.tie_kcal)]
    rest = [c for c in ordered if c.cleanliness() == 0 and c.index not in by_id]
    behind = [c for c in ordered if c.cleanliness() != 0]
    return moved + rest + behind


def energy_summary(record: Optional[Mapping[str, Any]]) -> Optional[Dict[str, Any]]:
    """The short form for guppy_settings.json and start_info.json."""
    if not record:
        return None
    keys = ("method", "mode", "k", "tie_kcal", "charge", "multiplicities",
            "first_multiplicity", "multiplicity_source", "multiplicity_assumed",
            "applied", "ranked_by", "solvent", "timeout_s", "fallbacks", "seconds_per_frame")
    return {k: record.get(k) for k in keys}
