"""Generate and rank multiple XTB-optimized structures from one SMILES input.

Workflow:
1. Read SMILES from input file (default: input.txt)
2. Convert SMILES to all found start structures (coordination isomers/conformers)
3. For every found start structure:
   - run ORCA XTB2 OPT in run_XX/XTB2/
   - extract energy from output_XTB.out
   - collect optimized geometry from XTB.xyz
4. Sort successful runs by energy
5. Write trajectories:
   - combined: GUPPY_try.xyz
   - isomer-only: GUPPY_try_isomer.xyz
   - random-only: GUPPY_try_random.xyz
   - energetically best single structure: best_coordniation.xyz

Comment line format in trajectory:
    run_XX <energy_in_Eh>
so the energy is the second column as requested.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import tempfile
import threading
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional, Sequence, Tuple

from delfin.common.logging import get_logger
from delfin import gxtb
from delfin.dynamic_pool import JobPriority, PoolJob, get_current_job_id
from delfin.global_manager import get_global_manager
from delfin.orca import run_orca
from delfin.smiles_converter import (
    RDKIT_AVAILABLE,
    _fragment_topology_ok,
    _fragment_topology_relaxed_fallback_ok,
    _no_spurious_bonds,
    _roundtrip_ring_count_ok,
    _xyz_passes_final_geometry_checks,
    smiles_to_xyz,
    smiles_to_xyz_isomers,
    smiles_to_xyz_quick,
)
from delfin.manta.topology_checks import ml_distance_edges_for_guppy  # 29.11.2026, DELFIN_MANTA_ML_DISTANCE_EDGES

if RDKIT_AVAILABLE:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from delfin.smiles_converter import _mol_to_xyz, _prepare_mol_for_embedding

logger = get_logger(__name__)

_TOTAL_ENERGY_RE = re.compile(
    r"total\s+energy\s+([+-]?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)\s+Eh\b",
    re.IGNORECASE,
)
_FINAL_SP_ENERGY_RE = re.compile(
    r"final\s+single\s+point\s+energy\s+([+-]?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)\b",
    re.IGNORECASE,
)
_BRACKET_TOKEN_RE = re.compile(r"\[([^\]]+)\]")

StartGeometry = Tuple[int, List[str], str, str]  # (run_idx, coords, label, source)
RunResult = Tuple[float, int, List[str], int, str, str]  # (energy, natoms, coords, run_idx, label, source)


def _derive_charge_from_smiles(smiles: str) -> int:
    """Derive total charge from full SMILES (metal + ligands).

    Examples:
    - [Fe+2] -> +2
    - [CH-]  -> -1
    - [N+]   -> +1
    - [Cu++] -> +2
    """
    if RDKIT_AVAILABLE:
        try:
            parser_params = Chem.SmilesParserParams()
            parser_params.sanitize = False
            parser_params.removeHs = False
            # `strictParsing` was renamed/removed in newer RDKit; set it only
            # when available so we stay compatible across RDKit versions.
            if hasattr(parser_params, "strictParsing"):
                parser_params.strictParsing = False
            mol = Chem.MolFromSmiles(smiles, parser_params)
            if mol is not None:
                contributions = [
                    (atom.GetSymbol(), int(atom.GetFormalCharge()))
                    for atom in mol.GetAtoms()
                    if int(atom.GetFormalCharge()) != 0
                ]
                total = int(sum(atom.GetFormalCharge() for atom in mol.GetAtoms()))
                if contributions:
                    summary = ", ".join(
                        f"{sym}{'+' if q > 0 else ''}{q}" for sym, q in contributions
                    )
                    logger.info(
                        "SMILES formal charges: %s -> total %+d", summary, total
                    )
                else:
                    logger.info("SMILES formal charges: all zero -> total 0")
                return total
        except Exception as exc:  # noqa: BLE001
            logger.debug("RDKit formal-charge extraction failed, falling back to token parser: %s", exc)

    # Fallback parser: explicit +/- annotations in bracket atoms.
    total = 0
    for token in _BRACKET_TOKEN_RE.findall(smiles):
        i = 0
        n = len(token)
        while i < n:
            ch = token[i]
            if ch not in "+-":
                i += 1
                continue

            sign = 1 if ch == "+" else -1

            # Handle repeated signs like "++" / "--"
            j = i
            while j < n and token[j] == ch:
                j += 1
            repeated = j - i

            # Handle optional magnitude digits after sign(s): +2 / -3
            k = j
            while k < n and token[k].isdigit():
                k += 1

            if k > j:
                magnitude = int(token[j:k])
                total += sign * magnitude
                i = k
            else:
                total += sign * repeated
                i = j
    return total


def _read_first_smiles_line(input_path: Path) -> str:
    """Return first non-empty, non-comment line from input file."""
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    for line in input_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#") or stripped.startswith("*"):
            continue
        return stripped
    raise ValueError(f"No SMILES line found in {input_path}")


def _read_smiles_lines(
    input_path: Path,
    *,
    smiles_column: int = 0,
    name_column: Optional[int] = None,
) -> List[Tuple[str, Optional[str]]]:
    """Read multiple SMILES entries from a .txt or .csv file.

    Returns a list of ``(smiles, name_or_None)`` tuples.

    - ``.txt`` / plain: one SMILES per line; ``#`` or ``*`` comment lines are
      skipped. Optional ``smiles<TAB>name`` or ``smiles name`` splits respected.
    - ``.csv``: first row may be a header with ``smiles`` and optional ``name``
      columns; otherwise column 0 is SMILES and column 1 is name. A charge
      column, if present, is **ignored** — GUPPY always derives charge from
      the SMILES itself.
    """
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    entries: List[Tuple[str, Optional[str]]] = []

    if input_path.suffix.lower() == ".csv":
        import csv as _csv
        with input_path.open("r", encoding="utf-8", errors="ignore", newline="") as handle:
            reader = _csv.reader(handle)
            rows = [r for r in reader if r and any(cell.strip() for cell in r)]
        if not rows:
            raise ValueError(f"No SMILES rows found in {input_path}")

        smi_col = smiles_column
        nam_col = name_column
        header = [cell.strip().lower() for cell in rows[0]]
        if any(h in header for h in ("smiles", "name")):
            if "smiles" in header:
                smi_col = header.index("smiles")
            if nam_col is None and "name" in header:
                nam_col = header.index("name")
            rows = rows[1:]

        for row in rows:
            if smi_col >= len(row):
                continue
            smi = row[smi_col].strip()
            if not smi or smi.startswith("#") or smi.startswith("*"):
                continue
            name: Optional[str] = None
            if nam_col is not None and nam_col < len(row):
                name_candidate = row[nam_col].strip()
                if name_candidate:
                    name = name_candidate
            entries.append((smi, name))
    else:
        for line in input_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or stripped.startswith("*"):
                continue
            # Optional 2nd whitespace-separated token = name
            parts = stripped.split(None, 1)
            smi = parts[0].strip()
            name = parts[1].strip() if len(parts) == 2 else None
            entries.append((smi, name))

    if not entries:
        raise ValueError(f"No SMILES entries parsed from {input_path}")
    return entries


def _convert_smiles_with_seed(smiles: str, seed: int) -> Tuple[Optional[str], Optional[str]]:
    """Convert SMILES to XYZ coordinates (DELFIN coordinate format, no header).

    Uses deterministic per-run seeds for diverse but reproducible starts.
    Falls back to regular smiles_to_xyz if seeded embedding is unavailable.
    """
    if RDKIT_AVAILABLE:
        try:
            mol = _prepare_mol_for_embedding(smiles)
        except Exception as exc:  # noqa: BLE001
            logger.debug("Seeded embedding prep failed: %s", exc)
            mol = None

        if mol is not None:
            try:
                mol.RemoveAllConformers()
                params = AllChem.ETKDGv3()
                params.useRandomCoords = True
                params.randomSeed = int(seed)
                params.enforceChirality = False
                result = AllChem.EmbedMolecule(mol, params)
                if result == 0:
                    return _mol_to_xyz(mol), None
            except Exception as exc:  # noqa: BLE001
                logger.debug("Seeded embedding failed: %s", exc)

    return smiles_to_xyz(smiles)


StartStrategy = Literal["isomers", "isomers+random", "full"]
_ALLOWED_START_STRATEGIES: Tuple[str, ...] = ("isomers", "isomers+random", "full")


_Z_BY_SYMBOL = {
    s: i for i, s in enumerate(
        "n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
        "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In "
        "Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf "
        "Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn".split())
}


def coord_lines_of_first(starts: List["StartGeometry"]) -> List[str]:
    """The coordinate block of the first start geometry, or an empty list."""
    for entry in starts or ():
        lines = entry[1]
        if lines:
            return list(lines)
    return []


def _resolve_pre_opt_multiplicity(requested: Optional[int],
                                  coord_lines: Sequence[str],
                                  charge: int) -> int:
    """The multiplicity to pre-optimise at.

    An explicit setting wins.  Otherwise it is read off the electron count: an
    even count is a closed-shell singlet, an odd one cannot be, and the lowest
    state it can be is a doublet.  That is not a spin-state prediction and is
    not meant to be -- it is the difference between "we chose 1" and "1 is
    impossible here and we used it anyway".
    """
    if requested and int(requested) >= 1:
        return int(requested)
    electrons = 0
    for line in coord_lines or ():
        parts = line.split()
        if len(parts) < 4:
            continue
        z = _Z_BY_SYMBOL.get(parts[0].strip().capitalize())
        if z is None:
            return 1
        electrons += z
    electrons -= int(charge)
    if electrons <= 0:
        return 1
    return 1 if electrons % 2 == 0 else 2


_KCAL_PER_HARTREE = 627.509474

MULTIPLICITY_IN_LABEL = re.compile(r"\bM=(\d+)\b")


def multiplicity_of_label(label: str, fallback: int) -> int:
    """The multiplicity a candidate carries in its own label.

    When several spin states are screened, the winner of the screen is a
    (frame, multiplicity) pair, and the pair is written into the label.  A
    later refinement stage has to read it back: refining a triplet winner as a
    singlet is refining a different molecule, and it would do so silently,
    because both are perfectly valid calculations.
    """
    found = MULTIPLICITY_IN_LABEL.search(str(label or ""))
    if not found:
        return int(fallback)
    try:
        return max(1, int(found.group(1)))
    except (TypeError, ValueError):
        return int(fallback)


def continue_multiplicity(wanted: Sequence[int], requested: Optional[int],
                          coord_lines: Sequence[str], charge: int) -> int:
    """The multiplicity whose best frame the job continues with.

    With one multiplicity that is the one.  With several it is the state the
    run would have used without the list -- ``MANTA_RANK_MULTIPLICITY`` when
    set, else the parity rule (even electron count 1, odd 2) -- when that state
    is in the list, else the lowest listed one.  Never an energy comparison
    between spin states: plain GFN2 puts a too-low multiplicity first in about
    half of all metal complexes (OCCUPIER archive, 3,795 runs), so it must not
    decide which spin state's geometry goes on.  OCCUPIER decides the spin.
    """
    states = [int(m) for m in wanted or ()] or [1]
    default = _resolve_pre_opt_multiplicity(requested, coord_lines, charge)
    return default if default in states else min(states)


def _rounds_by_multiplicity(items: Sequence[Any], *, mult_of, first: int,
                            group_of=None) -> List[Any]:
    """*items* (already in order inside each multiplicity) dealt out in rounds.

    Round r holds the r-th item of every multiplicity: *first* first, then the
    others in ascending order.  So an energy only ever orders frames of one
    spin state, and any cut of the list (a keep, a top-k) takes the same depth
    of every state.  With *group_of* (the WEDDELL isomer rank) the rounds run
    inside each group and the groups keep their order.  One multiplicity
    leaves the list as it is.
    """
    mults = {mult_of(item) for item in items}
    if len(mults) < 2:
        return list(items)
    order = {m: i for i, m in enumerate([first] + sorted(mults - {first}))}
    seen: Dict[Tuple[Any, int], int] = {}
    keyed = []
    for position, item in enumerate(items):
        group = group_of(item) if group_of is not None else 0
        mult = mult_of(item)
        rank = seen.get((group, mult), 0)
        seen[(group, mult)] = rank + 1
        keyed.append(((group, rank, order[mult], position), item))
    keyed.sort(key=lambda t: t[0])
    return [item for _, item in keyed]


def _record_screen_method(method: str) -> None:
    """Record which screen method actually ran, for GUPPY/guppy_settings.json.

    A screen asked for g-xTB and served by an ordinary xtb is a GFN2 screen
    wearing a g-xTB label; recording the method that answered makes the run
    summary say what really ran, not just what was requested.
    """
    global _SCREEN_METHOD_RUN
    _SCREEN_METHOD_RUN = method


def _recorded_screen_method() -> Optional[str]:
    """The screen method that actually ran, or None."""
    return _SCREEN_METHOD_RUN


def _recorded_screen_method_writeback(settings_path) -> None:
    """Write ``screen_method_run`` into an existing guppy_settings.json.

    ``pipeline.py`` serialises the settings before ``run_sampling``
    starts, so the key it carries there is computed too early and always
    reads ``none``.  This runs after the sampling returns and rewrites
    the one key from the recorder global -- the same value
    ``_record_screen_method`` set while the screen was running -- so the
    artifact names the method that actually ran.  A settings file that
    cannot be read or written is left alone: the record is a courtesy
    copy, not the run's result.
    """
    try:
        settings = json.loads(
            Path(settings_path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return
    settings["screen_method_run"] = _recorded_screen_method() or "none"
    try:
        from delfin.gxtb import binary_version
        settings["screen_binary_version"] = binary_version(
            gxtb_screen_energy_binary())
    except Exception:
        pass
    try:
        Path(settings_path).write_text(
            json.dumps(settings, indent=2), encoding="utf-8")
    except OSError:
        pass


_SCREEN_METHOD_RUN: Optional[str] = None


def gxtb_screen_energy_binary() -> str:
    """The g-xTB build the screen runs, or ``GxtbNotFoundError``.

    Route through the shared helper so the screen cannot silently fall back
    to GFN2: an absent build raises, it never ranks with the xtb beside it.
    """
    return gxtb.require()


#: g-xTB single points already computed in this process, keyed by
#: (build, coordinate sha256, charge, uhf): the selection's energy head
#: (SELECTION_ENERGY=gxtb) and this screen ask the same question of the same
#: frame, and the second asker gets the first answer.  Bounded, oldest out.
GXTB_SCREEN_CACHE_MAX = 2048
_GXTB_SCREEN_CACHE: Dict[Tuple[str, str, int, int], float] = {}
_GXTB_SCREEN_CACHE_LOCK = threading.Lock()


def gxtb_screen_energy(xyz: str, *, charge: int = 0, uhf: int = 0) -> float:
    """One g-xTB single point on ``xyz``, gas phase, through the shared helper.

    ``xyz`` may be the bare ``Sym x y z`` rows the screen holds: the build
    reads ``frame.xyz`` as an xyz file and stops ("abnormal termination")
    without the atom-count line, so the rows get one here.
    """
    binary = gxtb_screen_energy_binary()
    first = xyz.lstrip().split("\n", 1)[0].strip()
    if not first.isdigit():
        rows = [line for line in xyz.strip().splitlines() if line.strip()]
        xyz = f"{len(rows)}\n\n" + "\n".join(rows) + "\n"
    key = (binary, hashlib.sha256(xyz.encode()).hexdigest(), int(charge), int(uhf))
    with _GXTB_SCREEN_CACHE_LOCK:
        cached = _GXTB_SCREEN_CACHE.get(key)
    if cached is not None:
        return cached
    tmpdir = tempfile.mkdtemp(prefix="guppy-screen-gxtb-")
    try:
        xyz_path = os.path.join(tmpdir, "frame.xyz")
        with open(xyz_path, "w", encoding="utf-8") as handle:
            handle.write(xyz)
        energy, _ = gxtb.run(binary, xyz_path, timeout=3600.0,
                             charge=int(charge), uhf=int(uhf))
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    with _GXTB_SCREEN_CACHE_LOCK:
        _GXTB_SCREEN_CACHE[key] = energy
        while len(_GXTB_SCREEN_CACHE) > GXTB_SCREEN_CACHE_MAX:
            _GXTB_SCREEN_CACHE.pop(next(iter(_GXTB_SCREEN_CACHE)), None)
    return energy


def _screen_start_geometries(
    starts: List["StartGeometry"],
    *,
    method: str,
    keep: Optional[int],
    charge: int,
    multiplicities: Sequence[int],
    parallel_jobs: int = 1,
    solvent: str = "",
    first_multiplicity: Optional[int] = None,
) -> List[Tuple["StartGeometry", int, Optional[float]]]:
    """Order the frames by a cheap single point, and keep the head.

    This is the stage that decides which frames are worth a geometry
    optimisation.  Without it the choice falls to the builder's own ordering,
    which is least-steric-clash -- and its docstring records that on a clean
    ensemble 86 % of frames tie at the top score, so the delivered order is the
    enumeration order.  Cutting that at N is cutting an arbitrary list.

    One single point per frame, no geometry change, in-process through the xtb
    CLI and cached by coordinate hash.  ``method='none'`` or ``'clash'`` leaves
    the builder's order alone, which is the older behaviour and still the right
    thing when the frames are about to be optimised anyway.

    A frame whose energy cannot be had keeps its place rather than being
    dropped: a screen is for ordering, and a program that failed to answer is
    not evidence about the structure.

    **The unit being ordered is a (frame, multiplicity) pair, not a frame.**
    Which coordination isomer of a metal complex lies lowest depends on the spin
    state, so every frame is offered at every multiplicity asked for.  But the
    energy orders frames only *within* one multiplicity, never across: plain
    GFN2 puts a too-low multiplicity first in about half of all metal complexes
    (median spin-gap error 34 kcal/mol against OCCUPIER's DFT, 300 systems), so
    a cross-multiplicity order would let it prune and pick spin states.  With
    several multiplicities the ordered list is dealt out in rounds -- the best
    frame of every multiplicity, then the second best of each, ... -- starting
    with *first_multiplicity* (:func:`continue_multiplicity`), so a keep takes
    the same depth of every state.  One multiplicity: the plain energy order.

    The energy is handed back with the pair, not thrown away.  When nothing is
    going to be optimised afterwards this screen *is* the ranking, and it would
    otherwise be measured and then discarded.
    """
    pairs: List[Tuple["StartGeometry", int]] = [
        (entry, int(m)) for entry in starts for m in (multiplicities or (1,))]
    if not pairs:
        return []
    several = len({mult for _, mult in pairs}) > 1
    first = int(first_multiplicity) if first_multiplicity else min(
        mult for _, mult in pairs)
    name = (method or 'none').strip().lower()
    def _unscored(items):
        return [(entry, mult, None) for entry, mult in items]

    if several:
        # The builder order, frame by frame, with the multiplicity the job
        # continues at first in every round.
        pairs = _rounds_by_multiplicity(pairs, mult_of=lambda p: p[1], first=first)

    if name in ('', 'none', 'clash'):
        if keep and keep > 0 and len(pairs) > keep:
            logger.info("Keeping the first %d of %d (frame, multiplicity) pairs "
                        "in builder order (no energy screen requested).",
                        keep, len(pairs))
            return _unscored(pairs[:keep])
        return _unscored(pairs)

    if name == 'gxtb':
        # g-xTB runs through the shared helper, not the ranker's flag: an
        # ordinary xtb accepts --gxtb and silently runs GFN2, so a ranking
        # built on the flag is a GFN2 ranking wearing a g-xTB label.  The
        # build is gas phase, so no solvent is passed and none is simulated.
        binary = gxtb_screen_energy_binary()
        _record_screen_method('gxtb')
        scored: List[Tuple[float, int, Tuple["StartGeometry", int]]] = []
        unscored: List[Tuple[int, Tuple["StartGeometry", int]]] = []

        def _one_gxtb(item):
            position, pair = item
            entry, mult = pair
            block = "\n".join(entry[1])
            try:
                energy = gxtb_screen_energy(
                    block, charge=int(charge), uhf=max(0, mult - 1))
            except Exception:                  # noqa: BLE001
                return position, pair, None
            return position, pair, energy

        workers = max(1, min(int(parallel_jobs), len(pairs)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for position, pair, energy in pool.map(_one_gxtb, list(enumerate(pairs))):
                if energy is None:
                    unscored.append((position, pair))
                else:
                    scored.append((energy, position, pair))
        if not scored:
            logger.warning("Frame screen with gxtb produced no energies; "
                           "keeping builder order.")
            return _unscored(pairs[:keep] if (keep and keep > 0) else pairs)
        scored.sort(key=lambda t: (t[0], t[1]))
        ordered: List[Tuple["StartGeometry", int, Optional[float]]] = (
            [(pair[0], pair[1], energy) for energy, _, pair in scored]
            + [(pair[0], pair[1], None) for _, pair in unscored])
        if several:
            rounds = _rounds_by_multiplicity(
                [(p[2], p[0], p[1]) for p in ordered],
                mult_of=lambda t: t[1], first=first_multiplicity)
            ordered = [(g, m, e) for e, g, m in rounds]
        if keep and keep > 0 and len(ordered) > keep:
            return ordered[:keep]
        return ordered
    try:
        from delfin.manta import _gfnff_rank as ranking
    except Exception as exc:                       # noqa: BLE001
        logger.warning("Frame screen unavailable (%s); keeping builder order.", exc)
        return _unscored(pairs[:keep] if (keep and keep > 0) else pairs)

    if not ranking.available(name):
        logger.warning(
            "Frame screen asked for %s but no verified binary was found; "
            "keeping builder order rather than ranking with something else.",
            name)
        return _unscored(pairs[:keep] if (keep and keep > 0) else pairs)

    scored: List[Tuple[float, int, Tuple["StartGeometry", int]]] = []
    unscored: List[Tuple[int, Tuple["StartGeometry", int]]] = []

    def _one(item):
        position, pair = item
        entry, mult = pair
        block = "\n".join(entry[1])
        # The same frame at two spin states is two single points.  The ranking
        # cache keys on the coordinates, so with several multiplicities it has
        # to be told that the spin is part of the question; otherwise the
        # first state computed answers for every other one.
        spin_key = {"spin_in_cache_key": True} if several else {}
        try:
            return position, pair, ranking.gfnff_energy(
                block, charge=int(charge), uhf=max(0, mult - 1), method=name,
                solvent=solvent, **spin_key)
        except Exception:                          # noqa: BLE001
            return position, pair, None

    workers = max(1, min(int(parallel_jobs), len(pairs)))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for position, pair, energy in pool.map(_one, list(enumerate(pairs))):
            if energy is None:
                unscored.append((position, pair))
            else:
                scored.append((energy, position, pair))

    if not scored:
        logger.warning("Frame screen with %s produced no energies; "
                       "keeping builder order.", name)
        return _unscored(pairs[:keep] if (keep and keep > 0) else pairs)

    scored.sort(key=lambda t: (t[0], t[1]))
    ordered: List[Tuple["StartGeometry", int, Optional[float]]] = (
        [(pair[0], pair[1], energy) for energy, _, pair in scored]
        + [(pair[0], pair[1], None) for _, pair in unscored])
    if several:
        # Energy order inside each multiplicity (an unscored pair after the
        # scored ones of its state), then dealt out in rounds.
        ordered = _rounds_by_multiplicity(ordered, mult_of=lambda p: p[1], first=first)
        spreads = []
        for mult in sorted({m for _, _, (_, m) in scored}):
            values = [e for e, _, (_, m) in scored if m == mult]
            spreads.append(f"M={mult} {max(values) - min(values):.1f}")
        logger.info(
            "Frame screen (%s): %d of %d (frame, multiplicity) pairs scored over "
            "M=%s; frames are ranked within each multiplicity, never across "
            "(spread %s kcal/mol); M=%d leads every round.",
            name, len(scored), len(pairs),
            ",".join(str(m) for m in multiplicities), ", ".join(spreads), first)
    else:
        span = (scored[-1][0] - scored[0][0]) if len(scored) > 1 else 0.0
        best_mult = scored[0][2][1]
        logger.info(
            "Frame screen (%s): %d of %d (frame, multiplicity) pairs scored over "
            "M=%s, spread %.1f kcal/mol; lowest is M=%d.",
            name, len(scored), len(pairs),
            ",".join(str(m) for m in multiplicities), span, best_mult)
    if unscored:
        logger.info("  %d pair(s) gave no energy and keep their place.",
                    len(unscored))
    try:
        stats = ranking.cache_stats()
        logger.info("  single-point cache: %d hit(s), %d miss(es). The solvent "
                    "is part of the key, so changing it recomputes everything.",
                    stats["hits"], stats["misses"])
    except Exception:                              # noqa: BLE001
        pass
    if keep and keep > 0 and len(ordered) > keep:
        if several:
            logger.info("  keeping the first %d for optimisation: the lowest of "
                        "each multiplicity in turn.", keep)
        else:
            logger.info("  keeping the %d lowest for optimisation.", keep)
        return ordered[:keep]
    return ordered


def _manta_build_timeout():
    """The build budget in seconds from DELFIN_UI_ISOLATE_TIMEOUT (set from
    MANTA_TIME_BUDGET), or None -- unset, 0 or negative -- for no limit."""
    raw = os.environ.get("DELFIN_UI_ISOLATE_TIMEOUT", "").strip()
    try:
        seconds = int(float(raw)) if raw else 0
    except ValueError:
        seconds = 0
    return seconds if seconds > 0 else None


def _collect_start_geometries(
    smiles: str,
    *,
    runs: int,
    seed: int,
    prephase_parallel_jobs: int = 1,
    start_strategy: StartStrategy = "isomers",
    max_isomers: int = 100,
    builder_options: Optional[Dict[str, Any]] = None,
) -> List[StartGeometry]:
    """Collect start geometries from SMILES conversion.

    Strategies:
    - ``isomers`` (default): deterministic isomer enumeration only. Safety net:
      ``quick`` + up to 3 seeded conformers if the enumerator returns nothing.
    - ``isomers+random``: isomers first, then seeded random fill up to ``runs``.
    - ``full``: legacy behavior — quick + isomers + random fill up to ``runs``.
    """
    if start_strategy not in _ALLOWED_START_STRATEGIES:
        raise ValueError(
            f"Unknown start_strategy {start_strategy!r}; "
            f"allowed: {_ALLOWED_START_STRATEGIES}"
        )

    # 0 (or less) means the complete manifold, as documented for MANTA_MAX_ISOMERS
    # and as delfin-manta does -- not a silent cap of 100.
    iso_cap = int(max_isomers) if max_isomers and int(max_isomers) > 0 else 100000
    starts: List[StartGeometry] = []
    next_idx = 1

    include_quick_upfront = start_strategy in ("isomers+random", "full")

    # Quick single-conformer conversion as first start geometry (legacy paths).
    if include_quick_upfront:
        try:
            quick_xyz, quick_err = smiles_to_xyz_quick(smiles)
            if quick_xyz and not quick_err:
                coords_lines = [ln.rstrip() for ln in quick_xyz.splitlines() if ln.strip()]
                if coords_lines:
                    starts.append((next_idx, coords_lines, "quick", "quick"))
                    next_idx += 1
        except Exception as exc:  # noqa: BLE001
            logger.debug("Quick conversion failed: %s", exc)

    iso_count_before = len(starts)
    try:
        # Everything the builder can be told, told.  Without these it runs on
        # the library default profile -- 20 seeds where the CLI's own default is
        # 60 -- and the convergence study says 20 misses the GFN2 global minimum
        # by ~2.5 kcal/mol on multi-isomer systems.  The pipeline was asking for
        # a weaker search than the command line does and never said so.
        # num_confs is NOT set here any more: it used to be max(100, runs*10), so
        # the pipeline built a different manifold than delfin-manta for the same
        # SMILES.  MANTA_NUM_CONFS still sets it (builder_options), as --num-confs.
        iso_kwargs: Dict[str, Any] = {
            'max_isomers': iso_cap,
            'collapse_label_variants': False,
        }
        iso_kwargs.update(builder_options or {})
        # The same isolated runner as delfin-manta and the dashboard (fixed
        # PYTHONHASHSEED, shared hapto retry).  The construction env is already in
        # os.environ (cli.py applied it) and reaches the child from there;
        # MANTA_TIME_BUDGET (DELFIN_UI_ISOLATE_TIMEOUT) is the only wall clock.
        from delfin.common.manta_build import build_isomers_isolated
        iso_results, iso_error = build_isomers_isolated(
            smiles, iso_kwargs, timeout=_manta_build_timeout())
        if iso_error:
            logger.warning("MANTA build returned an error: %s", iso_error)
        if iso_results and not iso_error:
            for idx, (xyz_text, label) in enumerate(iso_results, start=1):
                coords_lines = [ln.rstrip() for ln in xyz_text.splitlines() if ln.strip()]
                if not coords_lines:
                    continue
                starts.append((next_idx, coords_lines, label or "", "isomer"))
                next_idx += 1
            if len(iso_results) >= iso_cap:
                logger.warning(
                    "Isomer enumeration hit cap (%d); raise --max-isomers if winner may be missed.",
                    iso_cap,
                )
    except Exception as exc:  # noqa: BLE001
        logger.warning("Isomer-based conversion failed: %s", exc)

    iso_added = len(starts) - iso_count_before
    logger.info(
        "Start-strategy=%s: %d isomer geometries collected (max_isomers=%d).",
        start_strategy,
        iso_added,
        iso_cap,
    )

    if start_strategy == "isomers":
        # Safety net: if isomer enumeration produced (almost) nothing, fall back
        # to quick + up to 3 seeded conformers so XTB has something to chew on.
        if len(starts) == 0:
            try:
                quick_xyz, quick_err = smiles_to_xyz_quick(smiles)
                if quick_xyz and not quick_err:
                    coords_lines = [ln.rstrip() for ln in quick_xyz.splitlines() if ln.strip()]
                    if coords_lines:
                        starts.append((next_idx, coords_lines, "quick", "quick"))
                        next_idx += 1
            except Exception as exc:  # noqa: BLE001
                logger.debug("Safety-net quick conversion failed: %s", exc)

        if len(starts) < 3:
            needed = 3 - len(starts)
            logger.info(
                "Isomer enumeration returned few starts (%d); adding %d seeded conformer(s) as safety net.",
                len(starts),
                needed,
            )
            safety_idx = 1
            for attempt in range(max(needed * 10, 10)):
                if len(starts) >= 3:
                    break
                run_seed = seed + attempt * 1009
                xyz_text, _error = _convert_smiles_with_seed(smiles, run_seed)
                if not xyz_text:
                    continue
                coords_lines = [ln.rstrip() for ln in xyz_text.splitlines() if ln.strip()]
                if not coords_lines:
                    continue
                starts.append((next_idx, coords_lines, f"safety-{safety_idx:02d}", "safety"))
                next_idx += 1
                safety_idx += 1
        return starts

    # Legacy / opt-in: seeded random fill up to `runs`.
    max_attempts = max(runs * 10, 200)
    random_needed = max(0, runs - len(starts))
    random_idx = 1
    if random_needed > 0:
        random_coords: List[List[str]] = []
        worker_count = max(1, int(prephase_parallel_jobs))

        def _coords_for_attempt(attempt_idx: int) -> Optional[List[str]]:
            run_seed = seed + attempt_idx * 1009
            xyz_text, _error = _convert_smiles_with_seed(smiles, run_seed)
            if not xyz_text:
                return None
            coords_lines = [ln.rstrip() for ln in xyz_text.splitlines() if ln.strip()]
            return coords_lines if coords_lines else None

        if worker_count <= 1:
            for attempt_idx in range(max_attempts):
                coords = _coords_for_attempt(attempt_idx)
                if coords:
                    random_coords.append(coords)
                if len(random_coords) >= random_needed:
                    break
        else:
            logger.info(
                "Prephase random fill: using %d worker(s) for up to %d seeded attempts.",
                worker_count,
                max_attempts,
            )
            pending: Dict[object, int] = {}
            resolved: Dict[int, Optional[List[str]]] = {}
            next_attempt = 0
            next_emit = 0

            with ThreadPoolExecutor(max_workers=worker_count, thread_name_prefix="guppy-pre") as executor:
                while next_attempt < max_attempts and len(pending) < worker_count:
                    future = executor.submit(_coords_for_attempt, next_attempt)
                    pending[future] = next_attempt
                    next_attempt += 1

                while pending and len(random_coords) < random_needed:
                    done, _ = wait(set(pending.keys()), return_when=FIRST_COMPLETED)
                    for future in done:
                        attempt_idx = pending.pop(future)
                        try:
                            resolved[attempt_idx] = future.result()
                        except Exception as exc:  # noqa: BLE001
                            logger.debug(
                                "Prephase seeded conversion failed (attempt %d): %s",
                                attempt_idx,
                                exc,
                            )
                            resolved[attempt_idx] = None

                    while next_attempt < max_attempts and len(pending) < worker_count:
                        future = executor.submit(_coords_for_attempt, next_attempt)
                        pending[future] = next_attempt
                        next_attempt += 1

                    while next_emit in resolved and len(random_coords) < random_needed:
                        coords = resolved.pop(next_emit)
                        if coords:
                            random_coords.append(coords)
                        next_emit += 1

                for future in pending:
                    future.cancel()

        for coords_lines in random_coords:
            if len(starts) >= runs:
                break
            starts.append((next_idx, coords_lines, f"random-{random_idx:02d}", "random"))
            next_idx += 1
            random_idx += 1

    return starts


def _write_xtb_input(
    inp_path: Path,
    coords_lines: List[str],
    *,
    charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    solvation: str = "",
    fixed_atoms: Optional[Sequence[int]] = None,
) -> None:
    """Write ORCA XTB optimization input file.

    ``solvation`` is the CONTROL solvation keyword (``CPCM(DMF)``), not a
    switch of its own.  Optimising the frames in the gas phase and then running
    everything downstream in solvent would rank the coordination isomers under
    a different Hamiltonian than the one that decides anything afterwards --
    and for a charged complex that is not a small difference.
    """
    head = f"!{method} OPT" + (f" {solvation}" if solvation else "")
    blocks = [
        head,
        f"%maxcore {maxcore}",
        f"%pal nprocs {pal} end",
    ]
    if fixed_atoms:
        # MANTA_OPT=xtb_held_shell: the metal and its donors keep their
        # Cartesian positions, so every metal-donor distance stays as built.
        blocks.append("%geom")
        blocks.append("  Constraints")
        blocks.extend(f"    {{ C {int(i)} C }}" for i in fixed_atoms)
        blocks.append("  end")
        blocks.append("end")
    blocks.append(f"*xyz {charge} {multiplicity}")
    blocks.extend(coords_lines)
    blocks.append("*")
    inp_path.write_text("\n".join(blocks) + "\n", encoding="utf-8")


def _write_xyz_frame(
    xyz_path: Path,
    *,
    natoms: int,
    coords: List[str],
    comment: str,
) -> None:
    """Write one XYZ frame with header."""
    with xyz_path.open("w", encoding="utf-8") as handle:
        handle.write(f"{natoms}\n")
        handle.write(f"{comment}\n")
        for line in coords[:natoms]:
            handle.write(f"{line}\n")


def _write_goat_input(
    inp_path: Path,
    *,
    xyz_file: Path,
    charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    solvation: str = "",
) -> None:
    """Write ORCA GOAT input for an XYZ file."""
    method_token = (method or "XTB2").strip() or "XTB2"
    head = method_token + (f" {solvation}" if solvation else "")
    content = (
        f"!{head} GOAT\n\n"
        f"%maxcore {maxcore}\n"
        f"%pal nprocs {pal} end\n\n"
        f"*xyzfile {charge} {multiplicity} {xyz_file.name}\n"
    )
    inp_path.write_text(content, encoding="utf-8")


def _extract_total_energy_eh(output_path: Path) -> Optional[float]:
    """Extract last energy value from ORCA output.

    Supports both:
    - '... total energy ... Eh ...' (XTB printout)
    - 'FINAL SINGLE POINT ENERGY ...' (ORCA summary)
    """
    if not output_path.exists():
        return None
    energy = None
    for line in output_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        for pattern in (_TOTAL_ENERGY_RE, _FINAL_SP_ENERGY_RE):
            match = pattern.search(line)
            if not match:
                continue
            try:
                energy = float(match.group(1))
            except ValueError:
                continue
    return energy


def _read_xyz_coordinates(xyz_path: Path) -> Tuple[int, List[str]]:
    """Read XYZ file and return (natoms, coordinate_lines_without_header)."""
    if not xyz_path.exists():
        raise FileNotFoundError(f"Missing XYZ file: {xyz_path}")

    lines = [ln.rstrip() for ln in xyz_path.read_text(encoding="utf-8", errors="ignore").splitlines()]
    non_empty = [ln for ln in lines if ln.strip()]
    if not non_empty:
        raise ValueError(f"Empty XYZ file: {xyz_path}")

    natoms = None
    coord_start = 0
    try:
        natoms = int(non_empty[0].split()[0])
        coord_start = 2
    except (ValueError, IndexError):
        natoms = None
        coord_start = 0

    coords = non_empty[coord_start:]
    if natoms is None:
        natoms = len(coords)
    else:
        coords = coords[:natoms]

    if natoms <= 0 or len(coords) < natoms:
        raise ValueError(f"Invalid XYZ content in {xyz_path}")

    return natoms, coords


def _extract_heavy_atom_coords(coords_lines: Sequence[str]) -> List[Tuple[str, float, float, float]]:
    """Return [(symbol, x, y, z), ...] for heavy atoms from DELFIN coord lines."""
    heavy: List[Tuple[str, float, float, float]] = []
    for line in coords_lines:
        parts = line.strip().split()
        if len(parts) < 4:
            continue
        sym = parts[0]
        if sym == "H" or sym == "h":
            continue
        try:
            x = float(parts[1])
            y = float(parts[2])
            z = float(parts[3])
        except ValueError:
            continue
        heavy.append((sym, x, y, z))
    return heavy


def _sorted_pair_distances(heavy: Sequence[Tuple[str, float, float, float]]) -> List[float]:
    """Sorted pairwise heavy-atom distances — translation/rotation invariant fingerprint."""
    n = len(heavy)
    if n < 2:
        return []
    dists: List[float] = []
    for i in range(n):
        _, xi, yi, zi = heavy[i]
        for j in range(i + 1, n):
            _, xj, yj, zj = heavy[j]
            dx = xi - xj
            dy = yi - yj
            dz = zi - zj
            dists.append(math.sqrt(dx * dx + dy * dy + dz * dz))
    dists.sort()
    return dists


def _distance_vector_rmsd(fp_a: Sequence[float], fp_b: Sequence[float]) -> float:
    """RMSD of two sorted pairwise-distance vectors; ``inf`` if lengths differ."""
    if len(fp_a) != len(fp_b) or not fp_a:
        return float("inf")
    sq = 0.0
    for a, b in zip(fp_a, fp_b):
        d = a - b
        sq += d * d
    return math.sqrt(sq / len(fp_a))


def _constitution_fingerprint_from_coords(
    mol_template,
    coords_lines: Sequence[str],
) -> Optional[tuple]:
    """Build a coordination-fingerprint for an XTB-optimized geometry.

    Copies ``mol_template`` (SMILES-based connectivity), attaches a conformer
    whose atom positions come from ``coords_lines`` (XTB output), then delegates
    to ``_compute_coordination_fingerprint``. Returns ``None`` if the mol cannot
    be reconstructed (e.g. atom-count mismatch) — caller should fall back to
    geometric RMSD.
    """
    if not RDKIT_AVAILABLE or mol_template is None:
        return None
    try:
        from rdkit import Chem as _Chem
        from rdkit.Geometry import Point3D
        from delfin.smiles_converter import (
            _compute_coordination_fingerprint,
            _donor_type_map,
        )

        natoms = mol_template.GetNumAtoms()
        # Parse coord lines; require same atom count as template.
        parsed: List[Tuple[str, float, float, float]] = []
        for line in coords_lines[:natoms]:
            parts = line.strip().split()
            if len(parts) < 4:
                continue
            try:
                parsed.append(
                    (parts[0], float(parts[1]), float(parts[2]), float(parts[3]))
                )
            except ValueError:
                continue
        if len(parsed) != natoms:
            return None

        # Sanity: heavy-atom symbols should match between template and XYZ.
        for idx, (sym, _, _, _) in enumerate(parsed):
            tpl_sym = mol_template.GetAtomWithIdx(idx).GetSymbol()
            if tpl_sym != sym and tpl_sym.upper() != sym.upper():
                return None

        mol = _Chem.RWMol(mol_template)
        conf = _Chem.Conformer(natoms)
        for idx, (_sym, x, y, z) in enumerate(parsed):
            conf.SetAtomPosition(idx, Point3D(x, y, z))
        cid = mol.AddConformer(conf, assignId=True)
        dtype_map = _donor_type_map(mol)
        return _compute_coordination_fingerprint(mol, cid, dtype_map=dtype_map)
    except Exception as exc:  # noqa: BLE001
        logger.debug("Constitution fingerprint failed: %s", exc)
        return None


def _filter_xtb_candidates(
    results: List["RunResult"],
    *,
    rmsd_cutoff: float,
    energy_window_eh: float,
    mol_template=None,
    constitution_dedup: bool = True,
) -> List["RunResult"]:
    """Prune XTB candidates before GOAT.

    Strategy:
    1. Drop candidates above ``min_energy + energy_window_eh``.
    2. If ``constitution_dedup`` and ``mol_template`` available: group by
       coordination fingerprint (Trans pairs + cis/trans pattern + Morgan-
       enriched donor types). Keep only the lowest-energy representative of
       each fingerprint — conformers of the same constitution collapse.
    3. For candidates where the fingerprint cannot be computed (no metal,
       mol reconstruction failed, RDKit missing): fall back to sorted-pair-
       distance RMSD < ``rmsd_cutoff`` (geometric duplicates only).

    Rationale: GOAT handles the conformational search itself, so feeding two
    conformers of the same constitution is wasted compute (both converge to
    the same minimum). Constitution-level dedup keeps exactly one entry per
    coordination isomer.

    Assumes ``results`` already sorted by ascending energy.
    """
    if not results:
        return results
    if energy_window_eh <= 0 and rmsd_cutoff <= 0 and not constitution_dedup:
        return list(results)

    min_energy = results[0][0]
    kept: List["RunResult"] = []
    seen_fingerprints: Dict[tuple, int] = {}  # fp -> idx in kept
    fallback_fps: List[List[float]] = []
    dropped_energy = 0
    dropped_constitution = 0
    dropped_rmsd = 0

    for item in results:
        energy, _natoms, coords, _run_idx, _label, _source = item
        if energy_window_eh > 0 and (energy - min_energy) > energy_window_eh:
            dropped_energy += 1
            continue

        constitution_fp: Optional[tuple] = None
        if constitution_dedup:
            constitution_fp = _constitution_fingerprint_from_coords(
                mol_template, coords
            )

        if constitution_fp is not None:
            if constitution_fp in seen_fingerprints:
                dropped_constitution += 1
                continue
            seen_fingerprints[constitution_fp] = len(kept)
            kept.append(item)
            fallback_fps.append([])  # placeholder
            continue

        # Fallback: geometric RMSD against previously-kept structures that
        # also lacked a constitution fingerprint.
        geom_fp = _sorted_pair_distances(_extract_heavy_atom_coords(coords))
        is_dup = False
        if rmsd_cutoff > 0 and geom_fp:
            for prev_fp in fallback_fps:
                if prev_fp and _distance_vector_rmsd(geom_fp, prev_fp) < rmsd_cutoff:
                    is_dup = True
                    break
        if is_dup:
            dropped_rmsd += 1
            continue
        kept.append(item)
        fallback_fps.append(geom_fp)

    logger.info(
        "Dedup: %d -> %d candidates (dropped: %d energy-window, "
        "%d same-constitution, %d geometric RMSD<%.3f A; unique constitutions: %d).",
        len(results),
        len(kept),
        dropped_energy,
        dropped_constitution,
        dropped_rmsd,
        rmsd_cutoff,
        len(seen_fingerprints),
    )
    return kept


def _write_ranked_trajectory(
    output_path: Path,
    ranked_results: List[RunResult],
) -> None:
    """Write sorted structures as multi-frame XYZ trajectory."""
    with output_path.open("w", encoding="utf-8") as handle:
        for energy, natoms, coords, run_idx, label, source in ranked_results:
            handle.write(f"{natoms}\n")
            comment = f"run_{run_idx:02d} {energy:.12f}"
            if label:
                comment += f" {label}"
            elif source:
                comment += f" {source}"
            handle.write(f"{comment}\n")
            for line in coords[:natoms]:
                handle.write(f"{line}\n")


def _write_best_structure(output_path: Path, best_result: RunResult) -> None:
    """Write lowest-energy structure as a single-frame XYZ."""
    energy, natoms, coords, run_idx, label, source = best_result
    comment = f"run_{run_idx:02d} {energy:.12f}"
    if label:
        comment += f" {label}"
    elif source:
        comment += f" {source}"

    with output_path.open("w", encoding="utf-8") as handle:
        handle.write(f"{natoms}\n")
        handle.write(f"{comment}\n")
        for line in coords[:natoms]:
            handle.write(f"{line}\n")


def _derived_output_path(base_output: Path, suffix: str) -> Path:
    """Build sibling trajectory path by suffixing basename before extension."""
    if base_output.suffix:
        return base_output.with_name(f"{base_output.stem}_{suffix}{base_output.suffix}")
    return base_output.with_name(f"{base_output.name}_{suffix}")


def _topology_checks_pass(
    *,
    xyz_delfin: str,
    smiles: str,
    mol_template,
    stage: str,
) -> Tuple[bool, Optional[str]]:
    """Validate sampled topology, including the relaxed fallback used elsewhere."""
    if not smiles:
        return True, None

    # 29.11.2026: with DELFIN_MANTA_ML_DISTANCE_EDGES=guppy|1 the component count joins metal-donor contacts by distance
    # (Open Babel misses e.g. every Fe-O of [Fe(OH2)6]); switch off = the call exactly as before
    _frag_ok = (_fragment_topology_ok(xyz_delfin, smiles, ml_distance_edges=True) if ml_distance_edges_for_guppy()
                else _fragment_topology_ok(xyz_delfin, smiles))
    if not _frag_ok:
        if not _fragment_topology_relaxed_fallback_ok(xyz_delfin, smiles):
            return False, f"Topology changed: fragment mismatch after {stage}"
        if not _xyz_passes_final_geometry_checks(xyz_delfin, mol_template):
            return False, f"Topology changed: final geometry checks failed after {stage}"
        logger.info("Accepting %s candidate via relaxed fragment fallback.", stage)

    if not _roundtrip_ring_count_ok(xyz_delfin, smiles):
        return False, f"Topology changed: ring count mismatch after {stage}"
    if not _no_spurious_bonds(xyz_delfin, smiles):
        return False, f"Topology changed: spurious bonds after {stage}"

    return True, None


def _execute_single_sampling_run(
    *,
    run_idx: int,
    start_coords: List[str],
    start_label: str,
    start_source: str,
    resolved_charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    workdir: Path,
    smiles: str = "",
    mol_template=None,
    solvation: str = "",
    fixed_atoms: Optional[Sequence[int]] = None,
) -> Tuple[bool, Optional[RunResult], Optional[str]]:
    """Execute one SMILES->XTB2 run and return (ok, result, error)."""
    run_dir = workdir / f"run_{run_idx:02d}"
    xtb_dir = run_dir / "XTB2"
    xtb_dir.mkdir(parents=True, exist_ok=True)

    if not start_coords:
        return False, None, "Converted XYZ is empty"

    start_xyz = run_dir / "start_converted.xyz"
    start_comment = f"run_{run_idx:02d} start"
    if start_label:
        start_comment += f" {start_label}"
    start_xyz.write_text(
        f"{len(start_coords)}\n{start_comment}\n" + "\n".join(start_coords) + "\n",
        encoding="utf-8",
    )

    # MANTA_OPT_METHOD=gxtb: ORCA has no gxtb keyword, so !gxtb OPT would
    # fail or be silently served by GFN2.  The build is driven through its
    # own CLI instead -- free or held shell, gas phase, same frame.
    if str(method).strip().lower() == "gxtb":
        from delfin.gxtb_optimise import optimise as _gxtb_optimise
        held = fixed_atoms or None
        try:
            outcome = _gxtb_optimise(
                                str(start_xyz),
                charge=int(resolved_charge),
                uhf=max(0, int(multiplicity) - 1),
                held_atoms=held,
            )
        except Exception as exc:
                                return False, None, f"g-xTB optimisation failed: {exc}"
        if not outcome.get("ok"):
                                return False, None, outcome.get("error") or "g-xTB optimisation failed"
        # The relaxed geometry is xtbopt.xyz written beside the frame by
        # the build's own --opt; the same parser the ORCA route uses reads
        # it back, so both routes return one shape.
        relaxed = Path(start_xyz).parent / "xtbopt.xyz"
        natoms, coords = _read_xyz_coordinates(relaxed)
        if smiles:
            xyz_delfin = "\n".join(coords[:natoms])
            topology_ok, topology_error = _topology_checks_pass(
                xyz_delfin=xyz_delfin,
                                smiles=smiles,
                mol_template=mol_template,
                stage="gxtb",
            )
            if not topology_ok:
                return False, None, topology_error
        return True, (
            outcome["energy"],
            natoms,
            coords,
            run_idx,
            start_label,
            start_source,
        ), None

    inp_path = xtb_dir / "XTB.inp"
    out_path = xtb_dir / "output_XTB.out"
    xyz_path = xtb_dir / "XTB.xyz"
    _write_xtb_input(
        inp_path,
        start_coords,
        charge=resolved_charge,
        multiplicity=multiplicity,
        pal=pal,
        maxcore=maxcore,
        method=method,
        solvation=solvation,
        **({"fixed_atoms": fixed_atoms} if fixed_atoms else {}),
    )

    ok = run_orca(
        str(inp_path),
        str(out_path),
        working_dir=xtb_dir,
        isolate=True,
    )
    if not ok:
        return False, None, "ORCA XTB run failed"

    energy = _extract_total_energy_eh(out_path)
    if energy is None:
        return False, None, f"Could not extract total energy from {out_path}"

    try:
        natoms, opt_coords = _read_xyz_coordinates(xyz_path)
    except Exception as exc:  # noqa: BLE001
        return False, None, f"Could not read optimized XYZ: {exc}"

    # Topology check: detect broken/formed bonds after XTB optimization
    if smiles:
        xyz_delfin = "\n".join(opt_coords[:natoms])
        topology_ok, topology_error = _topology_checks_pass(
            xyz_delfin=xyz_delfin,
            smiles=smiles,
            mol_template=mol_template,
            stage="XTB",
        )
        if not topology_ok:
            return False, None, topology_error

    return True, (energy, natoms, opt_coords, run_idx, start_label, start_source), None


def _execute_single_goat_run(
    *,
    candidate_rank: int,
    candidate: RunResult,
    resolved_charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    workdir: Path,
    smiles: str = "",
    mol_template=None,
    solvation: str = "",
) -> Tuple[bool, Optional[RunResult], Optional[str]]:
    """Run GOAT on one candidate and return refined geometry + energy."""
    xtb_energy, natoms, coords, run_idx, start_label, start_source = candidate
    goat_dir = workdir / "GOAT" / f"candidate_{candidate_rank:02d}_run_{run_idx:02d}"
    goat_dir.mkdir(parents=True, exist_ok=True)

    candidate_xyz = goat_dir / "candidate.xyz"
    _write_xyz_frame(
        candidate_xyz,
        natoms=natoms,
        coords=coords,
        comment=f"run_{run_idx:02d} xtb_energy={xtb_energy:.12f}",
    )

    goat_inp = goat_dir / "goat.inp"
    goat_out = goat_dir / "goat.out"
    goat_xyz = goat_dir / "goat.globalminimum.xyz"
    _write_goat_input(
        goat_inp,
        xyz_file=candidate_xyz,
        charge=resolved_charge,
        multiplicity=multiplicity,
        pal=pal,
        maxcore=maxcore,
        method=method,
        solvation=solvation,
    )

    ok = run_orca(
        str(goat_inp),
        str(goat_out),
        working_dir=goat_dir,
        isolate=True,
    )
    if not ok:
        return False, None, "ORCA GOAT run failed"

    if not goat_xyz.exists():
        return False, None, f"GOAT result file missing: {goat_xyz.name}"

    energy = _extract_total_energy_eh(goat_out)
    if energy is None:
        return False, None, f"Could not extract GOAT energy from {goat_out.name}"

    try:
        goat_natoms, goat_coords = _read_xyz_coordinates(goat_xyz)
    except Exception as exc:  # noqa: BLE001
        return False, None, f"Could not read GOAT geometry: {exc}"

    if smiles:
        xyz_delfin = "\n".join(goat_coords[:goat_natoms])
        topology_ok, topology_error = _topology_checks_pass(
            xyz_delfin=xyz_delfin,
            smiles=smiles,
            mol_template=mol_template,
            stage="GOAT",
        )
        if not topology_ok:
            return False, None, topology_error

    base_label = start_label or start_source
    goat_label = f"{base_label} goat".strip() if base_label else "goat"
    return True, (energy, goat_natoms, goat_coords, run_idx, goat_label, "goat"), None


def _crest_best_energy(crest_dir: Path) -> Optional[float]:
    """The energy CREST puts on the comment line of its winner.

    CREST writes the total energy in Hartree as the comment of
    ``crest_best.xyz`` and again as the first entry of ``crest.energies``.
    Either is read; if neither parses, the candidate is failed rather than
    given a made-up number, because the number is what the candidates are
    about to be sorted by.
    """
    best = crest_dir / "crest_best.xyz"
    if best.exists():
        try:
            lines = best.read_text(encoding="utf-8", errors="ignore").splitlines()
        except OSError:
            lines = []
        if len(lines) >= 2:
            for token in lines[1].split():
                try:
                    return float(token)
                except ValueError:
                    continue
    energies = crest_dir / "crest.energies"
    if energies.exists():
        try:
            for line in energies.read_text(encoding="utf-8", errors="ignore").splitlines():
                for token in reversed(line.split()):
                    try:
                        return float(token)
                    except ValueError:
                        continue
        except OSError:
            pass
    return None


def _execute_single_crest_run(
    *,
    candidate_rank: int,
    candidate: RunResult,
    resolved_charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    workdir: Path,
    smiles: str = "",
    mol_template=None,
    solvent: str = "",
) -> Tuple[bool, Optional[RunResult], Optional[str]]:
    """Run CREST on one candidate and return refined geometry + energy.

    The same contract as the GOAT refiner, so the two are interchangeable at
    the call site.  CREST searches conformers where GOAT searches the global
    minimum; which of the two a complex wants is a chemistry question, so
    CONTROL asks it instead of the code deciding.

    ``run_crest_workflow`` overwrites the coordinate file it is handed, which
    is why it is handed a copy inside the candidate directory and never the
    pipeline's ``start.txt``.
    """
    from delfin.xtb_crest import run_crest_workflow

    xtb_energy, natoms, coords, run_idx, start_label, start_source = candidate
    base = workdir / "CREST" / f"candidate_{candidate_rank:02d}_run_{run_idx:02d}"
    base.mkdir(parents=True, exist_ok=True)

    candidate_txt = base / "candidate.txt"
    candidate_txt.write_text("\n".join(coords[:natoms]) + "\n", encoding="utf-8")

    try:
        run_crest_workflow(
            max(1, int(pal)),
            solvent or "",
            int(resolved_charge),
            int(multiplicity),
            str(candidate_txt),
            "CREST",
        )
    except Exception as exc:                       # noqa: BLE001
        return False, None, f"CREST run failed: {exc}"

    crest_dir = base / "CREST"
    crest_best = crest_dir / "crest_best.xyz"
    if not crest_best.exists():
        return False, None, f"CREST result file missing: {crest_best.name}"

    energy = _crest_best_energy(crest_dir)
    if energy is None:
        return False, None, "Could not extract CREST energy"

    try:
        crest_natoms, crest_coords = _read_xyz_coordinates(crest_best)
    except Exception as exc:                       # noqa: BLE001
        return False, None, f"Could not read CREST geometry: {exc}"

    if smiles:
        xyz_delfin = "\n".join(crest_coords[:crest_natoms])
        topology_ok, topology_error = _topology_checks_pass(
            xyz_delfin=xyz_delfin,
            smiles=smiles,
            mol_template=mol_template,
            stage="CREST",
        )
        if not topology_ok:
            return False, None, topology_error

    base_label = start_label or start_source
    crest_label = f"{base_label} crest".strip() if base_label else "crest"
    return True, (energy, crest_natoms, crest_coords, run_idx, crest_label, "crest"), None


def _run_topk_refinement(
    *,
    ranked_results: List[RunResult],
    resolved_charge: int,
    multiplicity: int,
    pal: int,
    maxcore: int,
    method: str,
    workdir: Path,
    smiles: str,
    mol_template,
    topk: int,
    parallel_jobs: int,
    engine: str = "goat",
    solvent: str = "",
    solvation: str = "",
) -> Tuple[List[RunResult], List[str]]:
    """Refine the top-k ranked candidates with GOAT or CREST, in parallel.

    The two engines answer different questions -- GOAT looks for the global
    minimum, CREST for the conformer ensemble -- and which one a complex wants
    is a chemistry question, so ``MANTA_REFINE`` asks it rather than the code
    assuming.  Both keep the same contract, so everything below this line is
    the same for either.
    """
    engine = (engine or "goat").strip().lower()
    if engine not in ("goat", "crest"):
        engine = "goat"
    label = engine.upper()
    executor_fn = (_execute_single_crest_run if engine == "crest"
                   else _execute_single_goat_run)
    candidate_count = max(1, min(int(topk), len(ranked_results)))
    candidates = ranked_results[:candidate_count]
    resolved_parallel_jobs = max(1, min(int(parallel_jobs), candidate_count, pal))
    per_job_pal = max(1, pal // resolved_parallel_jobs)

    logger.info("%s refinement candidates: top %d", label, candidate_count)
    logger.info("%s parallel jobs: %d", label, resolved_parallel_jobs)
    logger.info("%s target PAL per run: %d", label, per_job_pal)

    goat_results: List[RunResult] = []
    goat_failed_runs: List[str] = []
    results_lock = threading.Lock()

    def _record_goat(candidate_rank: int, candidate: RunResult, assigned_pal: int) -> None:
        run_idx = candidate[3]
        kwargs = dict(
            candidate_rank=candidate_rank,
            candidate=candidate,
            resolved_charge=resolved_charge,
            # Refine at the spin state this candidate won at, not at a default.
            # The screen ranks (frame, multiplicity) pairs, so the winner names
            # its own multiplicity in its label; refining a triplet winner as a
            # singlet would silently refine a different molecule.
            multiplicity=multiplicity_of_label(candidate[4], multiplicity),
            pal=max(1, assigned_pal),
            maxcore=maxcore,
            method=method,
            workdir=workdir,
            smiles=smiles,
            mol_template=mol_template,
        )
        if engine == "crest":
            # CREST takes a GBSA solvent name; GOAT takes the ORCA keyword.
            kwargs["solvent"] = solvent
        else:
            kwargs["solvation"] = solvation
        try:
            ok, result, error = executor_fn(**kwargs)
            with results_lock:
                if ok and result is not None:
                    logger.info(
                        "[%s run %02d] energy = %.12f Eh (PAL=%d)",
                        engine,
                        run_idx,
                        result[0],
                        max(1, assigned_pal),
                    )
                    goat_results.append(result)
                else:
                    logger.error("[goat run %02d] %s", run_idx, error or "Unknown GOAT failure")
                    goat_failed_runs.append(f"{run_idx:02d}")
        except Exception as exc:  # noqa: BLE001
            with results_lock:
                logger.error("[goat run %02d] Unexpected error: %s", run_idx, exc)
                goat_failed_runs.append(f"{run_idx:02d}")

    nested_job_id = get_current_job_id()
    use_pool = False
    pool = None
    if nested_job_id is not None:
        logger.info(
            "Detected nested pool job %s during MANTA %s refinement; "
            "using local worker threads instead of the global pool.",
            nested_job_id, label,
        )
    else:
        try:
            manager = get_global_manager()
            manager.ensure_initialized(
                {
                    "PAL": pal,
                    "maxcore": maxcore,
                    "pal_jobs": resolved_parallel_jobs,
                    "parallel_workflows": "enable",
                }
            )
            pool = manager.get_pool()
            use_pool = True
            logger.info("Using global manager pool scheduling for MANTA %s refinement.", label)
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "Global manager unavailable for MANTA %s refinement (%s). "
                "Falling back to local worker threads.",
                label, exc,
            )

    if use_pool and pool is not None:
        estimated_runtime = float(max(300, int(os.environ.get("GUPPY_GOAT_EST_RUNTIME_S", "2400"))))
        refine_job_ids: list[str] = []
        refine_started: set = set()
        for rank, candidate in enumerate(candidates, start=1):
            run_idx = candidate[3]
            candidate_dir = workdir / label / f"candidate_{rank:02d}_run_{run_idx:02d}"

            def runner(
                *_args,
                cur_rank=rank,
                cur_candidate=candidate,
                **kwargs,
            ) -> None:
                refine_started.add(cur_rank)
                allocated = kwargs.get("cores", per_job_pal)
                try:
                    assigned = max(1, int(allocated))
                except (TypeError, ValueError):
                    assigned = per_job_pal
                _record_goat(cur_rank, cur_candidate, assigned)

            pool_job = PoolJob(
                job_id=f"MANTA_{label}_C{rank:02d}_R{run_idx:02d}",
                cores_min=1,
                cores_optimal=per_job_pal,
                cores_max=per_job_pal,
                memory_mb=max(256, per_job_pal * maxcore),
                priority=JobPriority.NORMAL,
                execute_func=runner,
                args=(),
                kwargs={},
                estimated_duration=estimated_runtime,
                working_dir=candidate_dir,
            )
            pool_job.suppress_pool_logs = True
            pool.submit_job(pool_job)
            refine_job_ids.append(pool_job.job_id)

        # Wait for these refinement jobs, not for every job on the shared pool.
        if not pool.wait_for_completion(job_ids=refine_job_ids):
            # A job the pool cancelled (shutdown, interrupt) never ran and left
            # no result: it is a failed run, so the ranking says it is partial.
            for rank, candidate in enumerate(candidates, start=1):
                if rank not in refine_started:
                    goat_failed_runs.append(f"{candidate[3]:02d}")
                    logger.error("MANTA %s refinement run %02d never ran (cancelled by the "
                                 "pool); the ranking is PARTIAL", label, candidate[3])
    else:
        with ThreadPoolExecutor(max_workers=resolved_parallel_jobs) as executor:
            futures = [
                executor.submit(_record_goat, rank, candidate, per_job_pal)
                for rank, candidate in enumerate(candidates, start=1)
            ]
            for future in futures:
                future.result()

    goat_results.sort(key=lambda item: (item[0], item[3]))
    return goat_results, goat_failed_runs


_run_topk_goat_refinement = _run_topk_refinement


def run_sampling(
    *,
    input_file: Path,
    runs: int,
    charge: Optional[int],
    pal: int,
    maxcore: int,
    parallel_jobs: int,
    method: str,
    output_file: Path,
    workdir: Path,
    seed: int,
    allow_partial: bool,
    goat_topk: int = 0,
    goat_parallel_jobs: Optional[int] = None,
    start_strategy: StartStrategy = "isomers",
    max_isomers: int = 100,
    rmsd_cutoff: float = 0.3,
    energy_window_kcal: float = 25.0,
    builder_options: Optional[Dict[str, Any]] = None,
    rank_multiplicity: Optional[int] = None,
    keep_frames: Optional[int] = None,
    screen_method: str = "none",
    multiplicities: Optional[Sequence[int]] = None,
    optimise: str = "xtb",
    refine: str = "goat",
    solvent: str = "",
    solvation: str = "",
    screen_explicit: bool = True,
    screen_above: int = 0,
) -> int:
    """Execute repeated SMILES->XTB2 workflow and write ranked trajectory."""
    smiles = _read_first_smiles_line(input_file)
    derived_charge = _derive_charge_from_smiles(smiles)
    if charge is not None and int(charge) != derived_charge:
        logger.warning(
            "Ignoring provided charge override (%d); using charge derived from SMILES (%d).",
            int(charge),
            derived_charge,
        )
    resolved_charge = derived_charge
    mol_template = _prepare_mol_for_embedding(smiles) if (RDKIT_AVAILABLE and smiles) else None
    prephase_parallel_jobs = max(1, min(parallel_jobs, pal))
    start_geometries = _collect_start_geometries(
        smiles,
        runs=runs,
        seed=seed,
        prephase_parallel_jobs=prephase_parallel_jobs,
        start_strategy=start_strategy,
        max_isomers=max_isomers,
        builder_options=builder_options,
    )
    if not start_geometries:
        logger.error("SMILES conversion produced no usable start geometries.")
        return 1

    return run_funnel(
        start_geometries,
        smiles=smiles,
        resolved_charge=resolved_charge,
        mol_template=mol_template,
        input_file=input_file,
        runs=runs,
        pal=pal,
        maxcore=maxcore,
        parallel_jobs=parallel_jobs,
        prephase_parallel_jobs=prephase_parallel_jobs,
        method=method,
        output_file=output_file,
        workdir=workdir,
        seed=seed,
        allow_partial=allow_partial,
        goat_topk=goat_topk,
        goat_parallel_jobs=goat_parallel_jobs,
        start_strategy=start_strategy,
        max_isomers=max_isomers,
        rmsd_cutoff=rmsd_cutoff,
        energy_window_kcal=energy_window_kcal,
        rank_multiplicity=rank_multiplicity,
        keep_frames=keep_frames,
        screen_method=screen_method,
        multiplicities=multiplicities,
        optimise=optimise,
        refine=refine,
        solvent=solvent,
        solvation=solvation,
        screen_explicit=screen_explicit,
        screen_above=screen_above,
    )


#: What MANTA_OPT may say beyond today's xtb / none: an xtb optimisation with
#: the metal and its donor atoms held in place (Cartesian constraints).
HELD_SHELL = "xtb_held_shell"

#: How the screened (frame, multiplicity) pairs are put in order.  ``energy``
#: is today's order (lowest single point first).  ``weddell`` keeps the isomer
#: order the WEDDELL selection gave and lets the energy order only the
#: conformers and spin states inside one isomer; a pair the screen could not
#: score is dropped then (never all of them).
SCREEN_ORDERS: Tuple[str, ...] = ("energy", "weddell")

# Covalent radii (Angstrom) for the held shell's donor search; the elements a
# coordination sphere is made of.  Unknown elements fall back to 1.5.
_COVALENT_RADIUS = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20,
    "Te": 1.38, "I": 1.39,
}
_NON_METALS = frozenset(("H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S",
                         "Cl", "Ar", "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I",
                         "Xe", "At", "Rn"))


def _held_shell_metal(symbol: str) -> bool:
    sym = str(symbol or "").strip().capitalize()
    return bool(sym) and sym in _Z_BY_SYMBOL and sym not in _NON_METALS


def _held_shell_gap(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def held_shell_atoms(coords_lines: Sequence[str], *, scale: float = 1.3) -> List[int]:
    """Zero-based indices of the metal atoms and their donor atoms.

    A donor is any atom closer to a metal than ``scale`` times the sum of the
    two covalent radii (metal radius 1.40 A, a generous mid-row value).  An H
    atom counts only as a hydride: bound to the metal and to no heavy atom.
    These are the atoms ``MANTA_OPT=xtb_held_shell`` keeps in place, so the
    metal-donor distances the builder made leave the optimisation unchanged.
    """
    atoms: List[Tuple[str, float, float, float]] = []
    for line in coords_lines or ():
        parts = str(line).split()
        if len(parts) < 4:
            continue
        try:
            atoms.append((parts[0].strip().capitalize(), float(parts[1]),
                          float(parts[2]), float(parts[3])))
        except ValueError:
            continue
    metals = [i for i, a in enumerate(atoms) if _held_shell_metal(a[0])]
    held = set(metals)
    for m in metals:
        for i, atom in enumerate(atoms):
            if i == m or i in metals:
                continue
            cutoff = scale * (1.40 + _COVALENT_RADIUS.get(atom[0], 1.5))
            if _held_shell_gap(atoms[m], atom) >= cutoff:
                continue
            if atom[0] == "H":
                bonded_heavy = any(
                    j != i and not _held_shell_metal(other[0]) and other[0] != "H"
                    and _held_shell_gap(atom, other)
                    < 1.25 * (0.31 + _COVALENT_RADIUS.get(other[0], 1.5))
                    for j, other in enumerate(atoms))
                if bonded_heavy:
                    continue
            held.add(i)
    return sorted(held)


def _weddell_screen_order(
    screened: List[Tuple["StartGeometry", int, Optional[float]]],
    isomer_rank: Dict[int, int],
    first_multiplicity: Optional[int] = None,
) -> List[Tuple["StartGeometry", int, Optional[float]]]:
    """The screened pairs in WEDDELL's isomer order, energy inside an isomer.

    The energy never moves one isomer ahead of another: WEDDELL decided that
    order.  Inside an isomer the lowest single point comes first -- within one
    multiplicity; several multiplicities take turns (see
    :func:`_rounds_by_multiplicity`).  A pair the screen could not score is
    dropped, unless no pair was scored at all, in which case the WEDDELL order
    is kept as it is.
    """
    if not any(energy is not None for _, _, energy in screened):
        return list(screened)
    kept = [(pos, item) for pos, item in enumerate(screened)]
    big = 10 ** 9
    no_energy_ranks = sorted({isomer_rank.get(p[0][0], big)
                              for p in screened if p[2] is None})
    for rank in no_energy_ranks:
        logger.warning(
            "MANTA_SCREEN_ORDER=WEDDELL: isomer rank %d has no screen "
                                "energy (single point failed); its pair keeps its rank "
            "position, last within its isomer.", rank)
    kept.sort(key=lambda t: (isomer_rank.get(t[1][0][0], big),
                              t[1][2] is None, t[1][2] or 0.0, t[0]))
    ordered = [item for _, item in kept]
    return _rounds_by_multiplicity(
        ordered, mult_of=lambda p: p[1],
        first=int(first_multiplicity or min(p[1] for p in ordered)),
        group_of=lambda p: isomer_rank.get(p[0][0], big))


#: What GUPPY/spin_carry.json says about itself.  GUPPY hands OCCUPIER only
#: geometry; the spin decision is OCCUPIER's own (parity-based sequences and
#: its selection rules).  Plain GFN2 orders spin states badly -- a too-low
#: multiplicity first in 53 % of 300 archived OCCUPIER systems, median gap
#: error 34 kcal/mol -- so this list is a report for a human, nothing more.
SPIN_CARRY_ADVISORY = ("Advisory only: a GFN2 spin-state order for the report. "
                       "OCCUPIER does not read it; nothing here is handed on. "
                       "GUPPY hands on geometry, OCCUPIER decides the spin.")


def _carried_spins(
    results: List["RunResult"],
    winner: "RunResult",
    origin_of_run: Dict[int, int],
    *,
    fallback: int,
    carry: int,
    window_kcal: float,
) -> List[Dict[str, Any]]:
    """The spin states of the winner's frame for the report, lowest energy first.

    Every (frame, multiplicity) pair that came from the same start frame as
    the winner competes; a state more than ``window_kcal`` above the lowest is
    not listed, and at most ``carry`` are.  The winner's own state is always
    among them.  Advisory (:data:`SPIN_CARRY_ADVISORY`): written to
    ``spin_carry.json`` and read by nothing -- OCCUPIER decides the spin.
    """
    origin = origin_of_run.get(winner[3], winner[3])
    best: Dict[int, float] = {}
    for item in results:
        if origin_of_run.get(item[3], item[3]) != origin:
            continue
        mult = multiplicity_of_label(item[4], fallback)
        if mult not in best or item[0] < best[mult]:
            best[mult] = item[0]
    winner_mult = multiplicity_of_label(winner[4], fallback)
    best.setdefault(winner_mult, winner[0])
    lowest = min(best.values())
    window_eh = max(0.0, float(window_kcal)) / _KCAL_PER_HARTREE
    ordered = sorted(best.items(), key=lambda kv: (kv[1], kv[0]))
    carried = [m for m, e in ordered if (e - lowest) <= window_eh][:max(1, int(carry))]
    if winner_mult not in carried:
        carried = [winner_mult] + carried[:max(0, int(carry) - 1)]
    return [{"multiplicity": m, "energy_eh": best[m],
             "relative_kcal": (best[m] - lowest) * _KCAL_PER_HARTREE}
            for m in carried]


def orca_missing_for_optimise(optimise: Optional[str], method: Optional[str]) -> Optional[str]:
    """Why the frame optimisation cannot run here, or None when it can.

    ``run_funnel`` optimises every frame through ORCA
    (``_execute_single_sampling_run``: ``!<method> OPT`` and ``run_orca``)
    unless ``optimise`` is ``none`` or the method is ``gxtb``, which runs its
    own program.  Without ORCA each of those runs fails on its own and the
    funnel ends with "ranked nothing"; asked before anything is built, the
    answer names the program and where DELFIN looked for it.  The lookup is
    the one ``run_orca`` uses (``qm_runtime.find_tool_executable``).
    """
    if str(optimise or "xtb").strip().lower() == "none":
        return None
    if str(method or "").strip().lower() == "gxtb":
        return None
    from delfin.qm_runtime import find_tool_executable, where_tool_is_looked_for
    if find_tool_executable("orca"):
        return None
    return (f"MANTA_OPT={str(optimise or 'xtb').strip().lower()} optimises every frame with "
            f"{method} through ORCA, and no ORCA was found. Looked in: "
            + "; ".join(where_tool_is_looked_for("orca"))
            + ". Set DELFIN_ORCA_BINARY to the orca program, or set MANTA_OPT=none.")


def run_funnel(
    start_geometries: List[StartGeometry],
    *,
    smiles: str,
    resolved_charge: int,
    mol_template,
    input_file: Path,
    runs: int,
    pal: int,
    maxcore: int,
    parallel_jobs: int,
    method: str,
    output_file: Path,
    workdir: Path,
    seed: int,
    allow_partial: bool,
    prephase_parallel_jobs: int = 1,
    goat_topk: int = 0,
    goat_parallel_jobs: Optional[int] = None,
    start_strategy: StartStrategy = "isomers",
    max_isomers: int = 100,
    rmsd_cutoff: float = 0.3,
    energy_window_kcal: float = 25.0,
    rank_multiplicity: Optional[int] = None,
    keep_frames: Optional[int] = None,
    screen_method: str = "none",
    multiplicities: Optional[Sequence[int]] = None,
    optimise: str = "xtb",
    refine: str = "goat",
    solvent: str = "",
    solvation: str = "",
    screen_explicit: bool = True,
    screen_above: int = 0,
    screen_order: str = "energy",
    isomer_rank: Optional[Dict[int, int]] = None,
    spin_carry: Optional[int] = None,
    spin_window_kcal: Optional[float] = None,
    outcome: Optional[Dict[str, Any]] = None,
) -> int:
    """Screen -> optimise -> refine a frame ensemble from any builder.

    *start_geometries* are ``(run_idx, coord_lines, label, source)`` in the
    builder's (or the selection's) order.  ``run_sampling`` builds them with
    MANTA and calls this exactly as before; the constructor funnel
    (:mod:`delfin.workflows.constructor_funnel`) hands in the ensemble of any
    other builder.  The keyword arguments after ``screen_above`` are new and
    each defaults to what the funnel did before it existed:

    * ``screen_order`` ``energy`` (today) or ``weddell`` (with *isomer_rank*,
      ``{run_idx: rank}``: the energy orders only inside one isomer);
    * ``optimise`` may also be ``xtb_held_shell``;
    * ``spin_carry`` / ``spin_window_kcal``: the GFN2 spin-state order of the
      winner's frame, written to ``spin_carry.json`` as an advisory report
      that nothing reads; ``None`` writes nothing;
    * *outcome*, a dict filled with the ranked survivors for the caller.

    With several *multiplicities* the frames are ranked within each one and
    never across; the job continues with the best frame at
    :func:`continue_multiplicity`, the best frame of every multiplicity is
    written as ``best_coordniation_M<m>.xyz``, and the survivors take turns
    by multiplicity.  Only geometry leaves this function: no spin state is
    handed to OCCUPIER.

    Returns 0 on success, 1 when nothing could be ranked.
    """
    weddell_order = (str(screen_order or "energy").strip().lower() == "weddell"
                     and bool(isomer_rank))
    # The brake.  On `extreme` with no isomer cap the builder routinely returns
    # 27 to 119 frames and a single sibling family can append 187, and every one
    # of them becomes an ORCA optimisation here.  `keep_frames` bounds that.
    # The frames arrive in the builder's own order -- least steric clash -- so
    # taking the head is taking its best guess, and the log says how many were
    # set aside so the number is never silently smaller than it looks.
    # Which multiplicities the frames are offered at.  A complex has to be tried
    # at more than one: the lowest coordination isomer and the lowest spin state
    # are not independent, and picking either first decides the other by
    # accident.  ``auto`` is the single parity-consistent state, which is what
    # this did when it had no choice.
    if multiplicities:
        wanted_mults = [int(m) for m in multiplicities if int(m) >= 1]
    else:
        wanted_mults = [_resolve_pre_opt_multiplicity(
            rank_multiplicity, coord_lines_of_first(start_geometries),
            resolved_charge)]
    wanted_mults = sorted(dict.fromkeys(wanted_mults)) or [1]
    logger.info("Multiplicities to test: %s",
                ", ".join(str(m) for m in wanted_mults))
    # Several multiplicities: frames are ranked within each one, never across
    # (plain GFN2 does not order spin states; OCCUPIER decides the spin), and
    # the job continues with the best frame of this one.
    several_mults = len(wanted_mults) > 1
    continue_mult = continue_multiplicity(
        wanted_mults, rank_multiplicity, coord_lines_of_first(start_geometries),
        resolved_charge)
    if several_mults:
        logger.info("Frames are ranked within each multiplicity, never across; "
                    "the job continues with the best frame at M=%d, and the best "
                    "frame of every multiplicity is written as "
                    "best_coordniation_M<m>.xyz.", continue_mult)

    # Whether to screen at all is a question about the manifold, and the
    # manifold does not exist until here.  Optimising everything is the right
    # answer for the median system -- measured over 5810 builds the median
    # manifold is 14 frames -- and the wrong one for its tail, where 4.1 % of
    # systems return more than 100 frames and the largest returns 399.  Each of
    # those is an ORCA optimisation.
    #
    # So the default is conditional on what the builder actually returned, and
    # an explicit MANTA_SCREEN always wins: this only fills in what CONTROL
    # left open.
    pair_count = len(start_geometries) * max(1, len(wanted_mults))
    if (not screen_explicit and screen_above and pair_count > int(screen_above)
            and str(screen_method or 'none').lower() in ('', 'none', 'clash')
            and str(optimise or 'xtb').lower() != 'none'):
        screen_method = 'gfn2'
        if keep_frames is None:
            keep_frames = int(screen_above)
        logger.info(
            "The builder returned %d (frame, multiplicity) pairs, above the "
            "%d that are worth optimising outright. Screening with gfn2 and "
            "optimising the best %d instead. Set MANTA_SCREEN explicitly to "
            "override, or MANTA_SCREEN_ABOVE to move the threshold.",
            pair_count, int(screen_above), keep_frames)

    screened = _screen_start_geometries(
        start_geometries,
        method=screen_method,
        # Under the WEDDELL order the keep cuts the reordered list, not the
        # energy-ordered one.
        keep=None if weddell_order else keep_frames,
        charge=resolved_charge,
        multiplicities=wanted_mults,
        # One core per single point, so the screen can use the whole node --
        # the frame-optimisation width would leave most of it idle here.
        parallel_jobs=max(1, int(pal)),
        solvent=solvent,
        first_multiplicity=continue_mult,
    )
    if weddell_order:
        screened = _weddell_screen_order(screened, isomer_rank or {},
                                         first_multiplicity=continue_mult)
        if keep_frames and keep_frames > 0 and len(screened) > keep_frames:
            logger.info("  keeping the first %d in WEDDELL order for optimisation.",
                        keep_frames)
            screened = screened[:keep_frames]
    # Renumber so each (frame, multiplicity) pair is its own run, and say which
    # multiplicity it is in the label -- the trajectory comment carries it, so
    # the winner names its own spin state.
    start_geometries = []
    job_multiplicity: Dict[int, int] = {}
    screen_energy: Dict[int, Optional[float]] = {}
    # Which start frame each run came from (the caller's run_idx), and that
    # frame's WEDDELL isomer rank when there is one.
    origin_of_run: Dict[int, int] = {}
    run_isomer_rank: Dict[int, int] = {}
    for position, (entry, mult, energy) in enumerate(screened, start=1):
        label = entry[2] or ""
        start_geometries.append((position, entry[1],
                                 f"{label} M={mult}".strip(), entry[3]))
        job_multiplicity[position] = mult
        screen_energy[position] = energy
        origin_of_run[position] = entry[0]
        if weddell_order:
            run_isomer_rank[position] = (isomer_rank or {}).get(entry[0], 10 ** 9)

    total_jobs = len(start_geometries)
    resolved_parallel_jobs = max(1, min(parallel_jobs, total_jobs, pal))
    per_job_pal = max(1, pal // resolved_parallel_jobs)

    logger.info("Using SMILES from %s", input_file)
    logger.info("Requested sampling runs: %d", runs)
    logger.info("Found start geometries from conversion: %d", total_jobs)
    logger.info("Using charge: %d (net charge from whole SMILES: metal + ligands)", resolved_charge)
    logger.info("Total PAL budget: %d", pal)
    logger.info("Maxcore per core: %d MB", maxcore)
    logger.info("Prephase parallel jobs: %d", prephase_parallel_jobs)
    logger.info("Parallel jobs: %d", resolved_parallel_jobs)
    logger.info("Target PAL per run: %d", per_job_pal)
    logger.info("Charge was auto-derived from whole SMILES formal charges.")

    workdir.mkdir(parents=True, exist_ok=True)
    results: List[RunResult] = []
    failed_runs: List[str] = []
    results_lock = threading.Lock()

    # The multiplicity the pre-optimisation runs at.  It was hard-coded to 1
    # here, so every XTB.inp in the archive reads ``*xyz <q> 1`` -- including
    # for the open-shell metal centres this pipeline exists to study.  For a
    # semiempirical pre-optimisation that is defensible, but it was silent, and
    # ranking coordination isomers of a d7 complex as closed-shell singlets is
    # not obviously harmless.  ``auto`` keeps the old behaviour where the
    # electron count is even and steps to the lowest open-shell state where it
    # is not, which is the least surprising thing to do without being told.
    multiplicity = wanted_mults[0]
    held_shell = str(optimise or "xtb").strip().lower() == HELD_SHELL
    if held_shell:
        logger.info("MANTA_OPT=xtb_held_shell: the metal and its donor atoms are "
                    "held in place in every frame optimisation.")

    def _record_run(
        run_idx: int,
        start_coords: List[str],
        start_label: str,
        start_source: str,
        assigned_pal: int,
        run_multiplicity: Optional[int] = None,
    ) -> None:
        try:
            extra: Dict[str, Any] = {}
            if held_shell:
                extra["fixed_atoms"] = held_shell_atoms(start_coords)
            ok, result, error = _execute_single_sampling_run(
                run_idx=run_idx,
                start_coords=start_coords,
                start_label=start_label,
                start_source=start_source,
                resolved_charge=resolved_charge,
                multiplicity=int(run_multiplicity or multiplicity),
                pal=max(1, assigned_pal),
                maxcore=maxcore,
                method=method,
                workdir=workdir,
                smiles=smiles,
                mol_template=mol_template,
                solvation=solvation,
                **extra,
            )
            with results_lock:
                if ok and result is not None:
                    energy = result[0]
                    source_suffix = f", source={start_source}" if start_source else ""
                    label_suffix = f", label={start_label}" if start_label else ""
                    logger.info(
                        "[run %02d] energy = %.12f Eh (PAL=%d%s%s)",
                        run_idx,
                        energy,
                        max(1, assigned_pal),
                        source_suffix,
                        label_suffix,
                    )
                    results.append(result)
                else:
                    logger.error("[run %02d] %s", run_idx, error or "Unknown run failure")
                    failed_runs.append(f"{run_idx:02d}")
        except Exception as exc:  # noqa: BLE001
            with results_lock:
                logger.error("[run %02d] Unexpected error: %s", run_idx, exc)
                failed_runs.append(f"{run_idx:02d}")

    # Optimise every survivor, or none of them.  ``MANTA_OPT=none`` means the
    # screen *is* the ranking: one single point per (frame, multiplicity) pair
    # and no geometry optimisation at all.  That is a real mode, not a
    # degenerate one -- it is how a run asks for a cheap look at a large
    # manifold before deciding what deserves ORCA -- but it only works if
    # something measured an energy, which is why the screen hands its energies
    # back instead of discarding them.
    if str(optimise or 'xtb').strip().lower() == 'none':
        for run_idx, start_coords, start_label, start_source in start_geometries:
            energy = screen_energy.get(run_idx)
            if energy is None:
                failed_runs.append(f"{run_idx:02d}")
                continue
            natoms = sum(1 for line in start_coords if line.split())
            # The screen answers in kcal/mol; every RunResult downstream --
            # the trajectory comments, the summaries, the energy window -- is
            # in Hartree.  Ordering would survive the mismatch, so nothing
            # would have looked wrong, but every printed number would have
            # been 627x too large and the energy window 627x too wide.
            results.append((float(energy) / _KCAL_PER_HARTREE, natoms,
                            list(start_coords), run_idx, start_label,
                            start_source))
        logger.info(
            "MANTA_OPT=none: ranking %d of %d pairs on the %s screen alone; "
            "no geometry optimisation was run.",
            len(results), total_jobs, screen_method)
        if failed_runs:
            logger.warning(
                "%d pair(s) had no screen energy and cannot be ranked without "
                "an optimisation: %s",
                len(failed_runs), ", ".join(failed_runs))
    else:
        nested_job_id = get_current_job_id()
        use_pool = False
        pool = None
        if nested_job_id is not None:
            logger.info(
                "Detected nested pool job %s during GUPPY sampling; "
                "using local worker threads instead of the global pool.",
                nested_job_id,
            )
        else:
            try:
                manager = get_global_manager()
                manager.ensure_initialized(
                    {
                        "PAL": pal,
                        "maxcore": maxcore,
                        "pal_jobs": resolved_parallel_jobs,
                        "parallel_workflows": "enable",
                    }
                )
                pool = manager.get_pool()
                use_pool = True
                logger.info("Using global manager pool scheduling for GUPPY runs.")
            except Exception as exc:  # noqa: BLE001
                logger.warning("Global manager unavailable for GUPPY (%s). Falling back to local worker threads.", exc)

        if use_pool and pool is not None:
            estimated_runtime = float(max(300, int(os.environ.get("GUPPY_EST_RUNTIME_S", "1800"))))
            run_job_ids: list[str] = []
            runs_started: set = set()
            for run_idx, start_coords, start_label, start_source in start_geometries:
                run_dir = workdir / f"run_{run_idx:02d}"

                def runner(
                    *_args,
                    cur_idx=run_idx,
                    cur_coords=start_coords,
                    cur_label=start_label,
                    cur_source=start_source,
                    cur_mult=job_multiplicity.get(run_idx),
                    **kwargs,
                ) -> None:
                    runs_started.add(cur_idx)
                    allocated = kwargs.get("cores", per_job_pal)
                    try:
                        assigned = max(1, int(allocated))
                    except (TypeError, ValueError):
                        assigned = per_job_pal
                    _record_run(cur_idx, cur_coords, cur_label, cur_source, assigned,
                                cur_mult)

                pool_job = PoolJob(
                    job_id=f"GUPPY_RUN_{run_idx:02d}",
                    cores_min=1,
                    cores_optimal=per_job_pal,
                    cores_max=per_job_pal,
                    memory_mb=max(256, per_job_pal * maxcore),
                    priority=JobPriority.NORMAL,
                    execute_func=runner,
                    args=(),
                    kwargs={},
                    estimated_duration=estimated_runtime,
                    working_dir=run_dir,
                )
                pool_job.suppress_pool_logs = True
                pool.submit_job(pool_job)
                run_job_ids.append(pool_job.job_id)

            # Wait for these runs, not for every job on the shared pool.
            if not pool.wait_for_completion(job_ids=run_job_ids):
                # A run the pool cancelled never ran: a failed run (allow_partial
                # decides what follows), never a silent gap in the ranking.
                for run_idx, *_rest in start_geometries:
                    if run_idx not in runs_started:
                        failed_runs.append(f"{run_idx:02d}")
                        logger.error("[run %02d] never ran (cancelled by the pool); the "
                                     "ranking is PARTIAL", run_idx)
        else:
            with ThreadPoolExecutor(max_workers=resolved_parallel_jobs) as executor:
                futures = [
                    executor.submit(_record_run, run_idx, start_coords, start_label,
                                    start_source, per_job_pal,
                                    job_multiplicity.get(run_idx))
                    for run_idx, start_coords, start_label, start_source in start_geometries
                ]
                for future in futures:
                    future.result()

    if not results:
        logger.error("No successful XTB runs. Nothing to write.")
        return 1

    if weddell_order:
        # WEDDELL's isomer order first; the energy orders inside an isomer.
        results.sort(key=lambda item: (run_isomer_rank.get(item[3], 10 ** 9),
                                       item[0], item[3]))
    else:
        results.sort(key=lambda item: (item[0], item[3]))

    def _mult_of(item) -> int:
        return job_multiplicity.get(item[3], multiplicity)

    def _isomer_of(item) -> int:
        return run_isomer_rank.get(item[3], 10 ** 9) if weddell_order else 0

    def _in_rounds(items):
        # One multiplicity: the order as it is.  Several: the energy orders
        # inside each one and they take turns, the continued one first.
        return _rounds_by_multiplicity(items, mult_of=_mult_of, first=continue_mult,
                                       group_of=_isomer_of if weddell_order else None)

    results = _in_rounds(results)
    best_structure_path = output_file.with_name("best_coordniation.xyz")
    best_pre_goat_path = output_file.with_name("best_coordniation_pre_goat.xyz")
    _write_best_structure(best_pre_goat_path, results[0])
    _write_ranked_trajectory(output_file, results)

    # Dedup + energy window before GOAT refinement to avoid wasted cycles on
    # near-identical or high-energy candidates.
    energy_window_eh = max(0.0, float(energy_window_kcal)) / _KCAL_PER_HARTREE
    if weddell_order or several_mults:
        # The window and the dedup work inside one isomer (WEDDELL order: an
        # isomer WEDDELL ranked ahead is not dropped for lying higher than
        # another one) and inside one multiplicity (a spin state is not
        # dropped for lying higher than another under GFN2, and the same
        # frame at two spin states is not a duplicate).
        m_order = {m: i for i, m in enumerate(
            [continue_mult] + [m for m in wanted_mults if m != continue_mult])}
        filtered_results = []
        for group in sorted(dict.fromkeys((_isomer_of(item), m_order.get(_mult_of(item), 10 ** 9))
                                          for item in results)):
            filtered_results.extend(_filter_xtb_candidates(
                [item for item in results
                 if (_isomer_of(item), m_order.get(_mult_of(item), 10 ** 9)) == group],
                rmsd_cutoff=max(0.0, float(rmsd_cutoff)),
                energy_window_eh=energy_window_eh,
                mol_template=mol_template,
                constitution_dedup=True,
            ))
        filtered_results = _in_rounds(filtered_results)
    else:
        filtered_results = _filter_xtb_candidates(
            results,
            rmsd_cutoff=max(0.0, float(rmsd_cutoff)),
            energy_window_eh=energy_window_eh,
            mol_template=mol_template,
            constitution_dedup=True,
        )

    winner_result = results[0]
    winner_source = "xtb"
    goat_results: List[RunResult] = []
    goat_failed_runs: List[str] = []
    goat_topk_resolved = max(0, int(goat_topk))
    refine_engine = (refine or "goat").strip().lower()
    if refine_engine not in ("none", "goat", "crest"):
        refine_engine = "goat"
    if refine_engine == "none":
        goat_topk_resolved = 0
    if goat_topk_resolved > 0 and method == "gxtb":
        goat_topk_resolved = 0
        logger.warning(
            "MANTA_OPT_METHOD=gxtb: skipping GOAT/CREST refinement -- "
            "ORCA has no g-xTB keyword, so the refinement would "
            "emit !gxtb GOAT.  The screen ranking stands.")
    if goat_topk_resolved > 0:
        goat_parallel = int(goat_parallel_jobs) if goat_parallel_jobs is not None else parallel_jobs
        goat_results, goat_failed_runs = _run_topk_refinement(
            ranked_results=filtered_results,
            resolved_charge=resolved_charge,
            multiplicity=multiplicity,
            pal=pal,
            maxcore=maxcore,
            method=method,
            workdir=workdir,
            smiles=smiles,
            mol_template=mol_template,
            topk=goat_topk_resolved,
            parallel_jobs=goat_parallel,
            engine=refine_engine,
            solvent=solvent,
            solvation=solvation,
        )
        if goat_results and weddell_order:
            # The refinement orders conformers; it does not overrule WEDDELL's
            # isomer order (each refined frame keeps the rank it came from).
            goat_results.sort(key=lambda item: (run_isomer_rank.get(item[3], 10 ** 9),
                                                item[0], item[3]))
        goat_results = _in_rounds(goat_results)
        # No refined frame at the continued multiplicity (its refinement
        # failed): the job keeps that multiplicity's optimised frame rather
        # than switching spin state because a refinement succeeded elsewhere.
        refined_elsewhere = bool(
            goat_results and several_mults and _mult_of(goat_results[0]) != continue_mult
            and _mult_of(results[0]) == continue_mult)
        if goat_results:
            goat_output = _derived_output_path(output_file, refine_engine)
            _write_ranked_trajectory(goat_output, goat_results)
            logger.info("Wrote %s-ranked trajectory: %s",
                        refine_engine.upper(), goat_output)
        if refined_elsewhere:
            logger.warning(
                "%s refined no frame at M=%d; the job continues with the best "
                "optimised frame at M=%d.", refine_engine.upper(), continue_mult,
                continue_mult)
        elif weddell_order and results:
            # WEDDELL ranked the isomers; the refinement only orders conformers
            # inside one.  The winner is the best refined frame of the top-ranked
            # isomer -- unless that isomer has no refined frame at the continued
            # multiplicity (its refinement failed, or it was not refined): then
            # the job continues with that isomer's best optimised frame rather
            # than a lower-ranked isomer's refined one.
            successful_ranks = {_isomer_of(item) for item in results
                                if _mult_of(item) == continue_mult}
            top_rank = (min(successful_ranks)
                        if successful_ranks else None)
            skipped = sorted(rank for rank in run_isomer_rank.values()
                             if top_rank is not None and rank < top_rank)
            if skipped:
                logger.warning(
                                "isomer rank %s skipped: no "
                                "successful run at the continued multiplicity "
                                "M=%d; the job skips them.",
                ", ".join(str(r) for r in skipped),
                                continue_mult)
            top_refined = [item for item in goat_results
                           if run_isomer_rank.get(item[3], 10 ** 9) == top_rank
                           and _mult_of(item) == continue_mult]
            if not top_refined:
                logger.warning(
                "%s refined no frame of the top-ranked isomer at M=%d; "
                "isomer rank %d wins with its UNREFINED frame.",
                    refine_engine.upper(), continue_mult, top_rank)
                winner_result = next((item for item in results if _isomer_of(item) == top_rank and _mult_of(item) == continue_mult), None)
                if winner_result is None:
                    winner_result = results[0]
            else:
                winner_result = top_refined[0]
                winner_source = refine_engine
            logger.info(
                                "Selected %s winner from top-%d candidates: "
                                "run_%02d %.12f Eh at M=%d (isomer rank %d, %s)",
                                refine_engine.upper(),
                max(1, min(goat_topk_resolved, len(results))),
                winner_result[3],
                                winner_result[0],
                                multiplicity_of_label(winner_result[4], multiplicity),
                                top_rank,
                                "refined" if winner_source == refine_engine else "unrefined",
                                )
        elif goat_results:
            winner_result = goat_results[0]
            winner_source = refine_engine
            logger.info("Selected %s winner: run_%02d %.12f Eh at M=%d",
                                refine_engine.upper(), winner_result[3],
                                                        winner_result[0],
        multiplicity_of_label(winner_result[4], multiplicity))
        else:
            logger.warning(
                "%s refinement produced no successful candidates; using the "
                "unrefined winner.", refine_engine.upper())
        summary_path = workdir / "guppy_goat_summary.json"
        summary = {
            "smiles": smiles,
            "resolved_charge": resolved_charge,
            "goat_topk_requested": goat_topk_resolved,
            "refine_engine": refine_engine,
            "winner_source": winner_source,
            "winner": {
                "run_idx": winner_result[3],
                "energy_eh": winner_result[0],
                "label": winner_result[4],
                "source": winner_result[5],
                # The spin state this was refined at.  The refinement takes it
                # from the candidate's own label, so the record has to say
                # which one that was -- otherwise the file that describes a
                # multi-multiplicity search is the one file that cannot name
                # the multiplicity it settled on.
                "multiplicity": multiplicity_of_label(winner_result[4],
                                                      multiplicity),
            },
            "xtb_candidates": [
                {
                    "rank": idx,
                    "run_idx": item[3],
                    "energy_eh": item[0],
                    "label": item[4],
                    "source": item[5],
                }
                for idx, item in enumerate(filtered_results[: max(1, min(goat_topk_resolved, len(filtered_results)))], start=1)
            ],
            "xtb_candidates_total": len(results),
            "xtb_candidates_after_dedup": len(filtered_results),
            "goat_candidates": [
                {
                    "rank": idx,
                    "run_idx": item[3],
                    "energy_eh": item[0],
                    "label": item[4],
                    "source": item[5],
                }
                for idx, item in enumerate(goat_results, start=1)
            ],
            "goat_failed_runs": goat_failed_runs,
        }
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        logger.info("Wrote GOAT summary: %s", summary_path)

    _write_best_structure(best_structure_path, winner_result)

    # Several multiplicities: the best frame of each one (the refined one when
    # that multiplicity was refined), for whoever wants to start from it --
    # the branches of the constructor funnel take them in this order.
    best_by_mult: Dict[int, RunResult] = {}
    if several_mults:
        for item in list(goat_results) + list(results):
            best_by_mult.setdefault(_mult_of(item), item)
        for mult, item in sorted(best_by_mult.items()):
            _write_best_structure(output_file.with_name(f"best_coordniation_M{mult}.xyz"), item)

    # Publication-grade run summary (always written, independent of GOAT).
    run_summary_path = workdir / "guppy_run_summary.json"
    run_summary = {
        "smiles": smiles,
        "resolved_charge": resolved_charge,
        "start_strategy": start_strategy,
        "max_isomers": max_isomers,
        "seed": seed,
        "method": method,
        "multiplicity": multiplicity,
        "multiplicities_tested": list(wanted_mults),
        "screen_method": screen_method,
        "solvation": solvation or "gas phase",
        "optimise": str(optimise or "xtb").strip().lower(),
        "refine": refine_engine,
        "rmsd_cutoff": rmsd_cutoff,
        "energy_window_kcal": energy_window_kcal,
        "runs_requested": runs,
        "start_geometries_found": total_jobs,
        "xtb_successful": len(results),
        "xtb_failed_runs": failed_runs,
        "xtb_candidates_after_dedup": len(filtered_results),
        "winner_source": winner_source,
        "winner": {
            "run_idx": winner_result[3],
            "energy_eh": winner_result[0],
            "label": winner_result[4],
            "source": winner_result[5],
            "multiplicity": multiplicity_of_label(winner_result[4], multiplicity),
        },
        "ranking": [
            {
                "rank": idx,
                "run_idx": item[3],
                "energy_eh": item[0],
                "label": item[4],
                "source": item[5],
            }
            for idx, item in enumerate(results, start=1)
        ],
    }
    if several_mults:
        run_summary.update({
            "ranked_within": "multiplicity",
            "ranking_note": ("Frames are ranked within each multiplicity, never across: "
                             "plain GFN2 does not order spin states, OCCUPIER decides the "
                             "spin. The ranking lists the multiplicities in rounds."),
            "continues_at_multiplicity": continue_mult,
            "best_by_multiplicity": {
                str(mult): {
                    "run_idx": item[3],
                    "energy_eh": item[0],
                    "label": item[4],
                    "source": item[5],
                    "file": f"best_coordniation_M{mult}.xyz",
                }
                for mult, item in sorted(best_by_mult.items())
            },
        })
    try:
        run_summary_path.write_text(json.dumps(run_summary, indent=2) + "\n", encoding="utf-8")
        logger.info("Wrote run summary: %s", run_summary_path)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Could not write run summary: %s", exc)

    isomer_results = [item for item in results if item[5] == "isomer"]
    random_results = [item for item in results if item[5] == "random"]
    if isomer_results:
        isomer_output = _derived_output_path(output_file, "isomer")
        _write_ranked_trajectory(isomer_output, isomer_results)
        logger.info("Wrote isomer-only trajectory: %s", isomer_output)
    if random_results:
        random_output = _derived_output_path(output_file, "random")
        _write_ranked_trajectory(random_output, random_results)
        logger.info("Wrote random-only trajectory: %s", random_output)

    logger.info("Wrote pre-GOAT best structure: %s", best_pre_goat_path)
    logger.info("Wrote best structure: %s", best_structure_path)
    logger.info("Wrote ranked trajectory: %s", output_file)
    logger.info("Successful runs: %d / %d", len(results), total_jobs)
    if failed_runs:
        logger.warning("Failed runs: %s", ", ".join(str(i) for i in failed_runs))

    if spin_carry is not None:
        carried = _carried_spins(
            results, winner_result, origin_of_run, fallback=multiplicity,
            carry=max(1, int(spin_carry)),
            window_kcal=25.0 if spin_window_kcal is None else float(spin_window_kcal))
        spin_path = workdir / "spin_carry.json"
        spin_path.write_text(json.dumps({
            "advisory": SPIN_CARRY_ADVISORY,
            "spin_carry": int(spin_carry),
            "spin_window_kcal": spin_window_kcal,
            "multiplicities_tested": list(wanted_mults),
            "winner_run_idx": winner_result[3],
            "carried": carried,
        }, indent=2) + "\n", encoding="utf-8")
        logger.info("Spin states in the report (MANTA_SPIN_CARRY=%d, advisory; OCCUPIER "
                    "does not read it): %s",
                    int(spin_carry), ", ".join(f"M={c['multiplicity']}" for c in carried))

    if outcome is not None:
        # The survivors, best first: the refined ones when a refinement ran,
        # then the rest of the deduplicated list.
        refined_origins = {item[3] for item in goat_results}
        survivors = list(goat_results) + [item for item in filtered_results
                                          if item[3] not in refined_origins]
        outcome.update({
            "winner": winner_result,
            "winner_source": winner_source,
            "survivors": survivors,
            "results": list(results),
            "origin_of_run": dict(origin_of_run),
            "multiplicity": multiplicity,
            "resolved_charge": resolved_charge,
        })

    if failed_runs and not allow_partial:
        logger.error("Partial result detected and --allow-partial not set.")
        return 1
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="delfin-guppy",
        description="Run repeated SMILES->XTB2 OPT sampling and rank structures by energy.",
    )
    parser.add_argument(
        "input_file",
        nargs="?",
        default="input.txt",
        help="Input file containing SMILES in first non-empty line (default: input.txt)",
    )
    parser.add_argument(
        "--runs",
        type=int,
        default=int(os.environ.get("GUPPY_RUNS", "20")),
        help="Conversion sampling depth (higher can find more start structures; default: 20)",
    )
    parser.add_argument(
        "--charge",
        type=int,
        default=(int(os.environ["GUPPY_CHARGE"]) if "GUPPY_CHARGE" in os.environ else None),
        help="Deprecated compatibility option; charge is always derived from full SMILES (metal + ligands).",
    )
    parser.add_argument(
        "--pal",
        type=int,
        default=int(os.environ.get("GUPPY_PAL", os.environ.get("SLURM_CPUS_PER_TASK", "40"))),
        help="Total core budget for all GUPPY runs (default: $GUPPY_PAL or $SLURM_CPUS_PER_TASK or 40)",
    )
    parser.add_argument(
        "--maxcore",
        type=int,
        default=int(os.environ.get("GUPPY_MAXCORE", os.environ.get("DELFIN_MAXCORE", "6000"))),
        help="Memory budget per core in MB for pool scheduling (default: $GUPPY_MAXCORE or $DELFIN_MAXCORE or 6000)",
    )
    parser.add_argument(
        "--parallel-jobs",
        type=int,
        default=int(os.environ.get("GUPPY_PARALLEL_JOBS", "4")),
        help="Maximum number of parallel GUPPY runs sharing PAL/maxcore (default: 4)",
    )
    parser.add_argument("--method", default=os.environ.get("GUPPY_XTB_METHOD", "XTB2"))
    parser.add_argument("--output", default="GUPPY_try.xyz")
    parser.add_argument("--workdir", default="GUPPY")
    parser.add_argument("--seed", type=int, default=int(os.environ.get("GUPPY_SEED", "31")))
    parser.add_argument(
        "--goat-topk",
        type=int,
        default=int(os.environ.get("GUPPY_GOAT_TOPK", "0")),
        help="Run GOAT refinement for top-k ranked XTB candidates (default: 0 = disabled)",
    )
    parser.add_argument(
        "--goat-parallel-jobs",
        type=int,
        default=int(os.environ.get("GUPPY_GOAT_PARALLEL_JOBS", os.environ.get("GUPPY_PARALLEL_JOBS", "4"))),
        help="Maximum number of parallel GOAT jobs for top-k refinement (default: $GUPPY_GOAT_PARALLEL_JOBS or $GUPPY_PARALLEL_JOBS or 4)",
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success even if some of the runs fail.",
    )
    parser.add_argument(
        "--start-strategy",
        choices=list(_ALLOWED_START_STRATEGIES),
        default=os.environ.get("GUPPY_START_STRATEGY", "isomers"),
        help=(
            "Start-geometry strategy: 'isomers' (default, deterministic isomer "
            "enumeration + safety net), 'isomers+random' (isomers + seeded random "
            "fill up to --runs), 'full' (legacy: quick + isomers + random)."
        ),
    )
    parser.add_argument(
        "--max-isomers",
        type=int,
        default=int(os.environ.get("GUPPY_MAX_ISOMERS", "100")),
        help="Cap on isomer enumerator output (default: 100).",
    )
    parser.add_argument(
        "--rmsd-cutoff",
        type=float,
        default=float(os.environ.get("GUPPY_RMSD_CUTOFF", "0.3")),
        help=(
            "Heavy-atom sorted-distance RMSD cutoff (Angstrom) for collapsing "
            "duplicate XTB candidates before GOAT (default: 0.3, set 0 to disable)."
        ),
    )
    parser.add_argument(
        "--energy-window-kcal",
        type=float,
        default=float(os.environ.get("GUPPY_ENERGY_WINDOW_KCAL", "25.0")),
        help=(
            "Drop XTB candidates above min_energy + this window (kcal/mol) "
            "before GOAT (default: 25.0, set 0 to disable)."
        ),
    )
    # The funnel, as flags.  Each is optional and each defaults to what a
    # CONTROL.txt without the key would do, so the command line and the
    # pipeline cannot drift apart by omission.
    parser.add_argument(
        "--screen",
        default="none",
        help="Hamiltonian for the single-point pre-screen: none, clash, gfnff, "
             "gfn0, gfn1, gfn2, gxtb (default: none)",
    )
    parser.add_argument(
        "--screen-keep",
        type=int,
        default=0,
        help="Keep only this many (frame, multiplicity) pairs after the "
             "screen; 0 keeps all (default: 0)",
    )
    parser.add_argument(
        "--optimise",
        choices=("none", "xtb"),
        default="xtb",
        help="Optimise the survivors, or rank on the screen alone "
             "(default: xtb)",
    )
    parser.add_argument(
        "--multiplicities",
        default="",
        help="Spin states to try every frame at, e.g. 1,3,5. Empty means the "
             "parity rule: even electron count -> 1, odd -> 2 (default: empty)",
    )
    parser.add_argument(
        "--refine",
        choices=("none", "goat", "crest"),
        default="goat",
        help="What the best optimised frames are handed to (default: goat)",
    )
    parser.add_argument(
        "--solvent",
        default="",
        help="GBSA solvent for a CREST refinement (default: gas phase)",
    )
    return parser


def _multiplicity_argument(text: str) -> List[int]:
    """``1,3,5`` or ``1 3 5`` from the command line; empty means parity."""
    found: List[int] = []
    for token in str(text or "").replace(",", " ").split():
        try:
            value = int(float(token))
        except (TypeError, ValueError):
            continue
        if value >= 1 and value not in found:
            found.append(value)
    return sorted(found)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.runs <= 0:
        parser.error("--runs must be > 0")
    if args.pal <= 0:
        parser.error("--pal must be > 0")
    if args.maxcore <= 0:
        parser.error("--maxcore must be > 0")
    if args.parallel_jobs <= 0:
        parser.error("--parallel-jobs must be > 0")
    if args.goat_topk < 0:
        parser.error("--goat-topk must be >= 0")
    if args.goat_parallel_jobs <= 0:
        parser.error("--goat-parallel-jobs must be > 0")
    if args.max_isomers <= 0:
        parser.error("--max-isomers must be > 0")
    if args.rmsd_cutoff < 0:
        parser.error("--rmsd-cutoff must be >= 0")
    if args.energy_window_kcal < 0:
        parser.error("--energy-window-kcal must be >= 0")
    if args.screen_keep < 0:
        parser.error("--screen-keep must be >= 0")
    if str(args.screen).strip().lower() not in (
            "none", "clash", "gfnff", "gfn0", "gfn1", "gfn2", "gxtb"):
        parser.error("--screen must be none, clash, gfnff, gfn0, gfn1, gfn2, "
                     "or gxtb")
    if args.multiplicities.strip() and not _multiplicity_argument(args.multiplicities):
        parser.error("--multiplicities must be a list of positive integers")

    return run_sampling(
        input_file=Path(args.input_file),
        runs=args.runs,
        charge=args.charge,
        pal=args.pal,
        maxcore=args.maxcore,
        parallel_jobs=args.parallel_jobs,
        method=str(args.method).strip() or "XTB2",
        output_file=Path(args.output),
        workdir=Path(args.workdir),
        seed=args.seed,
        allow_partial=args.allow_partial,
        goat_topk=args.goat_topk,
        goat_parallel_jobs=args.goat_parallel_jobs,
        start_strategy=args.start_strategy,
        max_isomers=args.max_isomers,
        rmsd_cutoff=args.rmsd_cutoff,
        energy_window_kcal=args.energy_window_kcal,
        screen_method=str(args.screen).strip().lower() or "none",
        keep_frames=args.screen_keep if args.screen_keep > 0 else None,
        optimise=args.optimise,
        multiplicities=_multiplicity_argument(args.multiplicities),
        refine=args.refine,
        solvent=str(args.solvent).strip(),
    )


if __name__ == "__main__":
    raise SystemExit(main())
