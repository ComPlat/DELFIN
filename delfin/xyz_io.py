import json
import logging
import math
import re
import threading
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

from delfin.common.orca_blocks import OrcaInputBuilder, collect_output_blocks, resolve_maxiter
from delfin.common.solvation import build_solvation_keyword

# import canonical selection helpers from utils
from .utils import resolve_level_of_theory
from delfin.common.control_validator import resolve_occupier_compare

# Cache QMMM splits once detected so subsequent geometries (e.g. ORCA outputs without '$')
# continue to receive the QM/XTB setup.
_QMMM_CACHE: Dict[Tuple[str, ...], Tuple[int, int]] = {}
_QMMM_CACHE_LOCK = threading.Lock()
_QMMM_CACHE_BASENAME = ".qmmm_cache.json"
_FIRST_SPHERE_CACHE_BASENAME = ".delfin_first_sphere.json"


def _cache_key(signature: Tuple[str, ...]) -> str:
    """Convert a geometry signature into a stable string key."""
    return "|".join(signature)


def _normalise_source_path(source_path: Optional[Path]) -> Optional[Path]:
    """Resolve the provided source path if possible."""
    if source_path is None:
        return None
    try:
        return source_path.resolve()
    except Exception:
        return source_path


def _candidate_cache_paths(source_path: Optional[Path],
                           basename: str = _QMMM_CACHE_BASENAME) -> List[Path]:
    """
    Return cache file locations to probe, starting from the geometry directory
    and walking up the parent chain.
    """
    if source_path is None:
        return []
    base = source_path if source_path.is_dir() else source_path.parent
    base = _normalise_source_path(base)
    if base is None:
        return []
    candidates: List[Path] = []
    seen: Set[Path] = set()
    current = base
    for _ in range(8):  # guard against deep/recursive paths
        if current in seen:
            break
        seen.add(current)
        candidates.append(current / basename)
        parent = current.parent
        if parent == current:
            break
        current = parent
    return candidates


def _load_qmmm_signature_from_disk(signature: Tuple[str, ...], source_path: Optional[Path]) -> Optional[Tuple[int, int]]:
    """Attempt to load a persisted QM/XTB split for the given signature."""
    key = _cache_key(signature)
    for cache_file in _candidate_cache_paths(source_path):
        try:
            with cache_file.open("r", encoding="utf-8") as fh:
                data = json.load(fh)
        except FileNotFoundError:
            continue
        except Exception:
            continue
        raw = data.get(key)
        if isinstance(raw, dict):
            start = raw.get("start")
            end = raw.get("end")
            if start is not None and end is not None:
                try:
                    return int(start), int(end)
                except (TypeError, ValueError):
                    continue
        if isinstance(raw, list) and len(raw) == 2:
            try:
                return int(raw[0]), int(raw[1])
            except (TypeError, ValueError):
                continue
    return None


def _persist_qmmm_signature(signature: Tuple[str, ...], qmmm_range: Tuple[int, int], source_path: Optional[Path]) -> None:
    """Store the detected QM/XTB split alongside the geometry and its parent directory."""
    if source_path is None:
        return
    key = _cache_key(signature)
    payload = [int(qmmm_range[0]), int(qmmm_range[1])]
    base = source_path if source_path.is_dir() else source_path.parent
    base = _normalise_source_path(base)
    if base is None:
        return
    targets = {base}
    parent = base.parent
    if parent != base:
        targets.add(parent)
    for target in targets:
        cache_file = target / _QMMM_CACHE_BASENAME
        try:
            with _QMMM_CACHE_LOCK:
                # The writer's read: a damaged cache is kept (quarantine)
                # and this target skipped -- rebuilding the file from a
                # lenient read's {} would drop every signature it held.
                # This sits in the mid-calculation geometry path and must
                # never propagate, so it refuses and says so in the log;
                # the doctor's state-file check lists the quarantine.
                from delfin.agent import state_file as _sf
                data, moved = _sf.read_json_for_write(cache_file, default={})
                if moved is not None:
                    logging.warning(
                        "QMMM cache %s could not be read; kept at %s, "
                        "not updating it this pass", cache_file, moved)
                    continue
                data[key] = payload
                with cache_file.open("w", encoding="utf-8") as fh:
                    json.dump(data, fh)
        except Exception:
            continue


def normalize_xyz_body(lines: Iterable[str]) -> List[str]:
    """Normalize XYZ coordinate lines by stripping blanks and trailing markers."""
    normalized: List[str] = []
    for raw in lines:
        if raw is None:
            continue
        stripped = str(raw).strip()
        if not stripped or stripped == "*":
            continue
        normalized.append(stripped + ("\n" if not stripped.endswith("\n") else ""))
    return normalized


def _geometry_signature(lines: List[str]) -> Optional[Tuple[str, ...]]:
    """
    Build a signature for a geometry based solely on element ordering.
    This stays constant across optimizations, allowing us to reuse cached
    QM/XTB splits even if coordinates change.
    """
    elements: List[str] = []
    for ln in lines:
        stripped = ln.strip()
        if not stripped or stripped in {"*", "$"}:
            continue
        parts = stripped.split()
        if not parts:
            continue
        elements.append(_elem_from_label(parts[0]))
    if not elements:
        return None
    return tuple(elements)

# -------------------------------------------------------------------------
# generic IO helpers (unchanged API)
# -------------------------------------------------------------------------
def write_to_file(lines: List[str], output_file_path: str) -> None:
    with open(output_file_path, 'w') as file:
        for line in lines:
            file.write(line + '\n')
    logging.info(f"Lines written to '{output_file_path}'")

def modify_file2(target_file, header, footer):
    with open(target_file, "r") as f:
        content = f.read()
    with open(target_file, "w") as f:
        f.write(header + content + footer)

# -------------------------------------------------------------------------
# geometry + basis helpers
# -------------------------------------------------------------------------

# Built-in radii (Å) of the first-coordination-sphere writers (FOB/NewGTO
# basis per atom, OCCUPIER) when no table is loaded: with a CONTROL scale
# given (the shipped scale=1.3), this table decides which atoms get the
# metal basis. A different convention from the Pyykko table below;
# changing it changes the inputs DELFIN writes
# (tests/test_the_inputs_delfin_writes_stay_what_they_were.py).
_COVALENT_RADII_FALLBACK: Dict[str, float] = {
    "H": 0.31, "He": 0.28,
    "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39,
    "Fe": 1.25, "Co": 1.26, "Ni": 1.21, "Cu": 1.38, "Zn": 1.31,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
}

# Static single-bond covalent radii (Å), Pyykkö & Atsumi 2009 — the same
# table ``mendeleev`` serves through ``covalent_radius_pyykko`` (its values
# are stored in pm; these are the same numbers in Å, to 2 decimals).
# This is the table _covalent_radii_table falls back to when the optional
# ``mendeleev`` package (a [chem] extra) is absent: it is the primary
# source's own content, so the bond cut-offs of topology_hard_gate and
# build_up_complex are the same with or without the install.
# Pinned against mendeleev by tests/test_covalent_radii_do_not_depend_on_the_install.py;
# keep it in sync if mendeleev ever revises the table.
_COVALENT_RADII_PYYKKO_2009: Dict[str, float] = {
    "H": 0.32, "He": 0.46, "Li": 1.33, "Be": 1.02, "B": 0.85, "C": 0.75, "N": 0.71, "O": 0.63,
    "F": 0.64, "Ne": 0.67, "Na": 1.55, "Mg": 1.39, "Al": 1.26, "Si": 1.16, "P": 1.11, "S": 1.03,
    "Cl": 0.99, "Ar": 0.96, "K": 1.96, "Ca": 1.71, "Sc": 1.48, "Ti": 1.36, "V": 1.34,
    "Cr": 1.22, "Mn": 1.19, "Fe": 1.16, "Co": 1.11, "Ni": 1.10, "Cu": 1.12, "Zn": 1.18,
    "Ga": 1.24, "Ge": 1.21, "As": 1.21, "Se": 1.16, "Br": 1.14, "Kr": 1.17, "Rb": 2.10,
    "Sr": 1.85, "Y": 1.63, "Zr": 1.54, "Nb": 1.47, "Mo": 1.38, "Tc": 1.28, "Ru": 1.25,
    "Rh": 1.25, "Pd": 1.20, "Ag": 1.28, "Cd": 1.36, "In": 1.42, "Sn": 1.40, "Sb": 1.40,
    "Te": 1.36, "I": 1.33, "Xe": 1.31, "Cs": 2.32, "Ba": 1.96, "La": 1.80, "Ce": 1.63,
    "Pr": 1.76, "Nd": 1.74, "Pm": 1.73, "Sm": 1.72, "Eu": 1.68, "Gd": 1.69, "Tb": 1.68,
    "Dy": 1.67, "Ho": 1.66, "Er": 1.65, "Tm": 1.64, "Yb": 1.70, "Lu": 1.62, "Hf": 1.52,
    "Ta": 1.46, "W": 1.37, "Re": 1.31, "Os": 1.29, "Ir": 1.22, "Pt": 1.23, "Au": 1.24,
    "Hg": 1.33, "Tl": 1.44, "Pb": 1.44, "Bi": 1.51, "Po": 1.45, "At": 1.47, "Rn": 1.42,
    "Fr": 2.23, "Ra": 2.01, "Ac": 1.86, "Th": 1.75, "Pa": 1.69, "U": 1.70, "Np": 1.71,
    "Pu": 1.72, "Am": 1.66, "Cm": 1.66, "Bk": 1.68, "Cf": 1.68, "Es": 1.65, "Fm": 1.67,
    "Md": 1.73, "No": 1.76, "Lr": 1.61, "Rf": 1.57, "Db": 1.49, "Sg": 1.43, "Bh": 1.41,
    "Hs": 1.34, "Mt": 1.29, "Ds": 1.28, "Rg": 1.21, "Cn": 1.22, "Nh": 1.36, "Fl": 1.43,
    "Mc": 1.62, "Lv": 1.75, "Ts": 1.65, "Og": 1.57,
}

_RADII_CACHE: Dict[str, Optional[Dict[str, float]]] = {}


def _load_covalent_radii(source: str = "pyykko2009") -> Optional[Dict[str, float]]:
    """Return {symbol: radius Å} using 'mendeleev' if available; otherwise None."""
    key = str(source).lower()
    if key in _RADII_CACHE:
        return _RADII_CACHE[key]
    try:
        from mendeleev import element
    except Exception as e:
        #logging.info("mendeleev not available (%s) – using fallback radii.", e)
        _RADII_CACHE[key] = None
        return None
    attr = {
        "pyykko2009": "covalent_radius_pyykko",
        "cordero2008": "covalent_radius_cordero",
    }.get(key, "covalent_radius_pyykko")
    radii: Dict[str, float] = {}
    for Z in range(1, 119):
        el = element(Z)
        r = getattr(el, attr, None)
        if r is None:
            alt = "covalent_radius_cordero" if attr == "covalent_radius_pyykko" else "covalent_radius_pyykko"
            r = getattr(el, alt, None)
        if r is not None:
            # mendeleev radii are reported in picometers; convert to Å to stay consistent
            radii[el.symbol] = float(r) / 100.0
    _RADII_CACHE[key] = radii
    return radii


def _covalent_radii_table(source: str = "pyykko2009") -> Dict[str, float]:
    """The covalent radii every bond cut-off must use: ONE decision point.

    Returns the mendeleev-served table when the optional ``mendeleev``
    package is importable, otherwise the static Pyykko-2009
    ``_COVALENT_RADII_PYYKKO_2009`` — which carries the same content, so the
    answer does not depend on the install. The fallback branch returns a
    copy, so a caller mutating its table cannot corrupt the owner's.
    Callers must NOT spell the choice out
    (``_load_covalent_radii(...) or _COVALENT_RADII_FALLBACK``):
    that expression is exactly the mechanism that drifted when the two
    sources disagreed (tests/test_covalent_radii_live_in_one_place.py).
    """
    loaded = _load_covalent_radii(source)
    if loaded:
        return loaded
    return dict(_COVALENT_RADII_PYYKKO_2009)


def _elem_from_label(label: str) -> str:
    """Extract chemical symbol from lines like 'Fe(1)' or 'Fe'."""
    m = re.match(r"([A-Za-z]{1,2})", label.strip())
    return m.group(1) if m else label.strip()

def _dist(a, b):
    return math.sqrt((a['x']-b['x'])**2 + (a['y']-b['y'])**2 + (a['z']-b['z'])**2)

def _parse_xyz_atoms(xyz_lines: List[str]):
    """
    Parse atoms from a list of coordinate lines (no count/comment).
    Returns a list of dicts with coords, element and original line index.
    """
    atoms = []
    for idx, line in enumerate(xyz_lines):
        ls = line.strip()
        if not ls or ls == '*':
            break
        parts = ls.split()
        if len(parts) < 4:
            continue
        raw = parts[0]
        elem = _elem_from_label(raw)
        try:
            x, y, z = map(float, parts[1:4])
        except ValueError:
            continue
        atoms.append({"line_idx": idx, "elem": elem, "x": x, "y": y, "z": z})
    return atoms


def split_qmmm_sections(
    coord_lines: List[str],
    source_path: Optional[Path] = None,
) -> Tuple[List[str], Optional[Tuple[int, int]], bool]:
    """
    Split coordinate lines into QM/XTB sections using a line that contains only '$' as separator.

    Returns a tuple ``(all coordinate lines without separators, qmmm_range, explicit)``, where
    ``qmmm_range`` is the ``(start, end)`` tuple for QMAtoms (or ``None`` if no split exists) and
    ``explicit`` is ``True`` when the separator was present in the current file (``False`` when the
    split is restored from cache).
    """
    normalized = list(normalize_xyz_body(coord_lines))

    qm_lines: List[str] = []
    mm_lines: List[str] = []
    separator_seen = False

    for raw in normalized:
        stripped = raw.strip()
        if stripped == "$":
            if not separator_seen:
                separator_seen = True
            continue

        line = raw if raw.endswith("\n") else raw + "\n"
        if separator_seen:
            mm_lines.append(line)
        else:
            qm_lines.append(line)

    combined = qm_lines + mm_lines

    signature = _geometry_signature(combined)

    if separator_seen and qm_lines:
        qmmm_range = (0, len(qm_lines) - 1)
        if signature:
            with _QMMM_CACHE_LOCK:
                _QMMM_CACHE[signature] = qmmm_range
            _persist_qmmm_signature(signature, qmmm_range, source_path)
        return combined, qmmm_range, True

    if signature:
        cached: Optional[Tuple[int, int]] = None
        with _QMMM_CACHE_LOCK:
            cached = _QMMM_CACHE.get(signature)
        if cached:
            return combined, cached, False

        disk_cached = _load_qmmm_signature_from_disk(signature, source_path)
        if disk_cached:
            with _QMMM_CACHE_LOCK:
                _QMMM_CACHE[signature] = disk_cached
            return combined, disk_cached, False

    return combined, None, False


def build_qmmm_block(qmmm_range: Optional[Tuple[int, int]]) -> List[str]:
    """
    Build the %QMMM block for ORCA when a QM/XTB split is present.
    """
    if not qmmm_range:
        return []

    start, end = qmmm_range
    if end < start:
        return []

    return [
        "%QMMM\n",
        f"  QMAtoms {{{start}:{end}}} end\n",
        "  Charge_Medium 0\n",
        "  Mult_Medium   1\n",
        "end\n",
    ]

def _rcov(sym: str, radii_map: Optional[Dict[str, float]]) -> float:
    if radii_map and sym in radii_map:
        return float(radii_map[sym])
    return float(_COVALENT_RADII_FALLBACK.get(sym, 1.20))

def _first_sphere_indices(atoms, metal_indices, scale, radii_map):
    """Return a set of indices of atoms that belong to the first sphere of any metal."""
    first = set()
    for im in metal_indices:
        m = atoms[im]
        r_m = _rcov(m["elem"], radii_map)
        for i, a in enumerate(atoms):
            if i == im:
                continue
            r_a = _rcov(a["elem"], radii_map)
            cutoff = scale * (r_m + r_a)
            if _dist(m, a) <= cutoff:
                first.add(i)
    return first

def _composition_key(atoms) -> str:
    """Element sequence of a geometry — the same molecule in any of its states."""
    return "|".join(a["elem"] for a in atoms)


def _first_sphere_cache_file(source_path: Optional[Path]) -> Optional[Path]:
    """Where one run keeps its coordination sphere.

    The nearest directory up the chain that holds a CONTROL.txt — the run this
    input belongs to, so an OCCUPIER subfolder and the run root share one file
    while a neighbouring job does not. Without CONTROL.txt (a bare call, a
    test) the geometry's own directory is used.
    """
    if source_path is None:
        return None
    base = source_path if source_path.is_dir() else source_path.parent
    base = _normalise_source_path(base)
    if base is None:
        return None
    current = base
    for _ in range(8):
        if (current / "CONTROL.txt").is_file():
            return current / _FIRST_SPHERE_CACHE_BASENAME
        parent = current.parent
        if parent == current:
            break
        current = parent
    return base / _FIRST_SPHERE_CACHE_BASENAME


def _load_first_sphere(key: str, source_path: Optional[Path]) -> Optional[Set[int]]:
    cache_file = _first_sphere_cache_file(source_path)
    if cache_file is None:
        return None
    try:
        with cache_file.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
    except FileNotFoundError:
        return None
    except Exception:  # noqa: BLE001
        return None
    raw = data.get(key)
    if isinstance(raw, list):
        try:
            return {int(i) for i in raw}
        except (TypeError, ValueError):
            return None
    return None


def _persist_first_sphere(key: str, indices: Set[int], source_path: Optional[Path]) -> None:
    cache_file = _first_sphere_cache_file(source_path)
    if cache_file is None:
        return
    payload = sorted(int(i) for i in indices)
    try:
        with _QMMM_CACHE_LOCK:
            # The writer's read: a damaged cache is kept (quarantine) and
            # this write refused -- rebuilding the file from a lenient
            # read's {} would drop every molecule's sphere it held. This
            # sits in the mid-calculation geometry path and must never
            # propagate, so it refuses and says so in the log; the
            # doctor's state-file check lists the quarantine.
            from delfin.agent import state_file as _sf
            data, moved = _sf.read_json_for_write(cache_file, default={})
            if moved is not None:
                logging.warning(
                    "first-sphere cache %s could not be read; kept at %s, "
                    "not updating it this pass", cache_file, moved)
                return
            data[key] = payload
            with cache_file.open("w", encoding="utf-8") as fh:
                json.dump(data, fh)
    except Exception:  # noqa: BLE001
        pass


def _resolve_first_sphere(atoms, metal_indices, scale, radii_map,
                          source_path: Optional[Path]) -> Set[int]:
    """The first coordination sphere, decided once per molecule and then kept.

    Membership is a distance test, and metal-ligand bonds lengthen on reduction.
    Deciding it again for every redox state lets a ligand drift across the
    cutoff between two states whose energies are subtracted from one another —
    the larger basis is then on that atom in one state and not in the other, and
    the difference lands in the redox potential. Measured on a Co complex with
    two DMF ligands: one Co-O bond grew 2.11 -> 2.34 -> 2.58 A over two
    reductions, crossed the 2.50 A cutoff at the second one, and moved that
    potential by 2.3 eV.

    The first geometry to ask decides, which in a normal run is the initial
    state — the reference every other state is compared against. The key is the
    element sequence, so a different molecule, or the same one with explicit
    solvent added, is decided afresh.
    """
    here = _first_sphere_indices(atoms, metal_indices, scale, radii_map)
    key = _composition_key(atoms)
    frozen = _load_first_sphere(key, source_path)
    if frozen is None:
        _persist_first_sphere(key, here, source_path)
        return here
    if frozen != here:
        gained = sorted(i + 1 for i in here - frozen)
        lost = sorted(i + 1 for i in frozen - here)
        logging.info(
            "First coordination sphere kept from the reference geometry: this "
            "one would have %s%s%s. Keeping it identical is what makes the "
            "state energies comparable.",
            f"dropped atoms {lost}" if lost else "",
            " and " if lost and gained else "",
            f"added atoms {gained}" if gained else "",
        )
    return frozen


def _implicit_token(config, solvent):
    """Build implicit solvent token."""
    return build_solvation_keyword(config.get('implicit_solvation_model'), solvent)


def _ensure_qmmm_implicit_model(
    config: Dict[str, Any],
    qmmm_range: Optional[Tuple[int, int]],
    qmmm_explicit: bool = False,
) -> None:
    """
    Ensure the implicit solvation model is compatible with QM/MM separators ('$').
    If CPCM is requested while QM/XTB is active, automatically switch to ALPB
    and emit a warning; other models are left untouched.
    For other QM/MM methods (QM/PBEH-3C, etc.), CPCM is kept as-is.
    """
    if not qmmm_range:
        return
    raw_model = config.get("implicit_solvation_model")
    if raw_model is None:
        return
    model = str(raw_model).strip()
    if not model:
        return
    if not qmmm_explicit:
        # Split restored from cache – respect the user-provided model.
        logging.debug(
            "QM/MM split inferred from cache; keeping implicit solvation model '%s'.",
            model,
        )
        return

    # Only switch to ALPB for QM/XTB (xTB requires ALPB for implicit solvation)
    # Other methods like QM/PBEH-3C support CPCM directly
    qmmm_method = str(config.get('qmmm_option', 'QM/XTB')).strip().upper()
    if model.upper() == "CPCM" and qmmm_method == "QM/XTB":
        logging.warning('Detected "$" separator with QM/XTB: CPCM is incompatible with xTB. Switching implicit_solvation_model to ALPB.')
        config["implicit_solvation_model"] = "ALPB"

def _build_freq_block(config):
    """
    Build %freq block with temperature configuration.
    Always returns %freq block when called, using temperature from config.
    """
    temperature = config.get('temperature', '298.15')
    return f"%freq\n  Temp {temperature}\nend\n"

def _build_bang_line(config, rel_token, main_basis, aux_jk, implicit,
                     include_freq=False, geom_key="geom_opt", qmmm_method: Optional[str] = None):
    """
    Construct the ORCA '!' line according to new CONTROL keys.
    include_freq=True adds the frequency keyword (FREQ or NUMFREQ based on freq_type).
    geom_key selects which geometry token to use (e.g., 'geom_opt' or 'geom_opt_OCCUPIER').
    """
    ri_jkx = str(config.get("ri_jkx", "")).strip()
    disp   = str(config.get("disp_corr", "")).strip()
    geom   = str(config.get(geom_key, "")).strip()
    initg = (str(config.get("initial_guess", "")).split() or [""])[0]

    tokens = ["!"]
    if qmmm_method:
        tokens.append(qmmm_method)
    tokens.append(str(config["functional"]).strip())
    if rel_token:
        tokens.append(rel_token)
    tokens.append(str(main_basis).strip())
    if disp:
        tokens.append(disp)
    if ri_jkx:
        tokens.append(ri_jkx)
    if aux_jk:
        tokens.append(aux_jk)
    if implicit:
        tokens.append(implicit)
    if geom:
        tokens.append(geom)
    if include_freq:
        freq_type = str(config.get("freq_type", "FREQ")).strip().upper()
        if freq_type not in ["FREQ", "NUMFREQ"]:
            freq_type = "FREQ"
        tokens.append(freq_type)
    tokens.append(initg)

    # normalize spacing
    return " ".join(t for t in tokens if t).replace("  ", " ").strip()

def is_relativistic_mode(config) -> bool:
    """Single source of truth: is DELFIN in a relativistic scalar-Hamiltonian
    run (ZORA / X2C / DKH / ...)?

    Used by every per-atom basis-assignment path (xyz_io, co2/CO2_Coordinator6,
    and future callers) to decide whether attaching SARC-family basis sets
    to light coordination-sphere atoms is safe. SARC is only defined for
    heavy elements, so when this returns True, first/second coordination
    sphere atoms MUST NOT get the per-atom metal_basisset.
    """
    raw = str(config.get('relativity', '') or '').strip().lower()
    return bool(raw) and raw not in ('', 'no', 'none', 'false', '0', 'off')


def _apply_per_atom_newgto(geom_lines: List[str], found_metals: List[str],
                           metal_basisset: Optional[str], config, radii_map,
                           source_path: Optional[Path] = None):
    """
    Append per-atom 'NewGTO "metal_basisset" end' to
    - all metal atoms (always when metal_basisset provided),
    - atoms in first coordination sphere when enabled in CONTROL.

    RELATIVISTIC SYSTEMS:
      When DELFIN is in relativistic mode (``relativity`` is ZORA/X2C/DKH),
      the metal_basisset will typically be a SARC-family basis
      (SARC-ZORA-TZVP, SARC-DKH-TZVP, ...). SARC is only defined for
      heavy elements (Rb-Xe, La-Lu, Hf-Hg, Tl-Rn, Ac-Lr). Applying the
      per-atom SARC basis to light atoms (C, N, O, H, etc.) in the first
      coordination sphere crashes ORCA with
          "There are no main basis functions on atom number N (C)"
      which is exactly what a user's Ru-complex jobs hit. For relativistic
      runs we therefore only attach the per-atom basis to the metal
      atoms themselves and let light coordination-sphere atoms fall back
      to the main (e.g. ZORA-def2-SVP) basis, which IS defined for
      light elements. Non-relativistic workflows keep the original
      behaviour (per-atom basis on the whole first coordination sphere)
      because def2-TZVP etc. cover all elements.
    """
    enable_first = str(config.get('first_coordination_sphere_metal_basisset', 'no')).lower() in ('yes','true','1','on')

    if not metal_basisset:
        return geom_lines[:]  # nothing to do

    if not found_metals and not enable_first:
        return geom_lines[:]

    atoms = _parse_xyz_atoms(geom_lines)
    if not atoms:
        return geom_lines[:]

    # metal indices by symbol
    metal_syms = {m.strip().capitalize() for m in (found_metals or [])}
    metal_indices = [i for i, a in enumerate(atoms) if a["elem"].capitalize() in metal_syms]

    sphere_scale_raw = str(config.get('first_coordination_sphere_scale', '')).strip()
    if sphere_scale_raw:
        scale = float(sphere_scale_raw)
    else:
        scale = 1.20

    if is_relativistic_mode(config):
        # Skip first-coordination-sphere per-atom basis in relativistic mode
        # (prevents SARC-ZORA-TZVP from being attached to C/N/O/H). See
        # is_relativistic_mode docstring for details.
        first = set()
    else:
        first = (
            _resolve_first_sphere(atoms, metal_indices, scale, radii_map, source_path)
            if (enable_first and metal_indices) else set()
        )

    metal_line_set = {atoms[i]['line_idx'] for i in metal_indices}
    first_line_set = {atoms[i]['line_idx'] for i in first}

    out = []
    for idx, line in enumerate(geom_lines):
        ls = line.strip()
        if not ls or ls == "*":
            out.append(line if line.endswith("\n") else line + "\n")
            continue
        if idx in metal_line_set or idx in first_line_set:
            line = line.rstrip() + f'   NewGTO "{metal_basisset}" end'
        out.append(line if line.endswith("\n") else line + "\n")
    return out

# -------------------------------------------------------------------------
# main writers (updated to new CONTROL keys + per-atom basis via utils)
# -------------------------------------------------------------------------

def read_and_modify_file(input_file_path, output_file_path, charge, multiplicity, solvent,
                         found_metals, metal_basisset, main_basisset, config, broken_sym):
    """
    Build a generic ORCA input from an existing coordinate file (plain XYZ-like block).
    Applies: new '!' line (with ri_jkx/aux_jk/relativity via utils), optional print blocks,
    and per-atom NewGTO for metals (+ optional first sphere).
    """
    input_path = Path(input_file_path)
    with input_path.open('r') as file:
        coord_lines = [ln for ln in file.readlines() if ln.strip() and ln.strip() != "*"]

    geom_lines, qmmm_range, qmmm_explicit = split_qmmm_sections(coord_lines, input_path)
    _ensure_qmmm_implicit_model(config, qmmm_range, qmmm_explicit)
    qmmm_token = str(config.get('qmmm_option', 'QM/XTB')).strip() if qmmm_range else None

    enable_first = str(config.get('first_coordination_sphere_metal_basisset', 'no')).lower() in ('yes','true','1','on')
    sphere_scale_raw = str(config.get('first_coordination_sphere_scale', '')).strip()

    load_radii = enable_first and not sphere_scale_raw
    radii_all = _load_covalent_radii(config.get("covalent_radii_source", "pyykko2009")) if load_radii else None

    # decide main/metal bases and relativity per policy; allow explicit overrides
    main, metal, rel_token, aux_jk = resolve_level_of_theory(
        found_metals, config, main_basisset, metal_basisset
    )
    implicit = _implicit_token(config, solvent)

    # FREQ only when the comparison is by Gibbs free energy
    include_freq = resolve_occupier_compare(config) == "G"
    bang = _build_bang_line(
        config,
        rel_token,
        main,
        aux_jk,
        implicit,
        include_freq=include_freq,
        geom_key="geom_opt",
        qmmm_method=qmmm_token,
    )

    output_blocks = collect_output_blocks(config, allow=True)
    builder = OrcaInputBuilder(bang)
    builder.add_resources(config['maxcore'], config['PAL'], resolve_maxiter(config))
    builder.add_broken_sym(broken_sym)
    if include_freq:
        builder.add_block(_build_freq_block(config))
    builder.add_blocks(output_blocks)

    lines = builder.lines

    # geometry
    lines.extend(build_qmmm_block(qmmm_range))
    lines.append(f"* xyz {charge} {multiplicity}\n")
    geom = _apply_per_atom_newgto(
        geom_lines, found_metals, metal, config, radii_all, Path(output_file_path),
    )
    lines.extend(geom)
    lines.append("*\n")

    with open(output_file_path, 'w') as file:
        file.writelines(lines)

def read_and_modify_file_1(input_file_path, output_file_path, charge, multiplicity, solvent,
                         found_metals, metal_basisset, main_basisset, config, broken_sym):
    """
    Build a generic ORCA input from an existing coordinate file (plain XYZ-like block).
    Applies: new '!' line (with ri_jkx/aux_jk/relativity via utils), optional print blocks,
    and per-atom NewGTO for metals (+ optional first sphere).

    NOTE: FREQ is always included on the '!' line.
    """
    input_path = Path(input_file_path)
    with input_path.open('r') as file:
        coord_lines = [ln for ln in file.readlines() if ln.strip() and ln.strip() != "*"]

    geom_lines, qmmm_range, qmmm_explicit = split_qmmm_sections(coord_lines, input_path)
    _ensure_qmmm_implicit_model(config, qmmm_range, qmmm_explicit)
    qmmm_token = str(config.get('qmmm_option', 'QM/XTB')).strip() if qmmm_range else None

    enable_first = str(config.get('first_coordination_sphere_metal_basisset', 'no')).lower() in ('yes','true','1','on')
    sphere_scale_raw = str(config.get('first_coordination_sphere_scale', '')).strip()

    load_radii = enable_first and not sphere_scale_raw
    radii_all = _load_covalent_radii(config.get("covalent_radii_source", "pyykko2009")) if load_radii else None

    # decide main/metal bases and relativity per policy; allow explicit overrides
    main, metal, rel_token, aux_jk = resolve_level_of_theory(
        found_metals, config, main_basisset, metal_basisset
    )
    implicit = _implicit_token(config, solvent)

    # ALWAYS include FREQ
    include_freq = True
    bang = _build_bang_line(
        config,
        rel_token,
        main,
        aux_jk,
        implicit,
        include_freq=include_freq,
        geom_key="geom_opt",
        qmmm_method=qmmm_token,
    )

    # Fallback guard: ensure freq keyword really present (in case _build_bang_line ignores the flag)
    freq_type = str(config.get("freq_type", "FREQ")).strip().upper()
    if freq_type not in ["FREQ", "NUMFREQ"]:
        freq_type = "FREQ"
    if freq_type not in bang.upper():
        if bang.endswith("\n"):
            bang = bang.rstrip("\n") + f" {freq_type}\n"
        else:
            bang = bang + f" {freq_type}"

    output_blocks = collect_output_blocks(config, allow=True)
    builder = OrcaInputBuilder(bang)
    builder.add_resources(config['maxcore'], config['PAL'], resolve_maxiter(config))
    builder.add_broken_sym(broken_sym)
    if include_freq:
        builder.add_block(_build_freq_block(config))
    builder.add_blocks(output_blocks)

    lines = builder.lines

    # geometry
    lines.extend(build_qmmm_block(qmmm_range))
    lines.append(f"* xyz {charge} {multiplicity}\n")
    geom = _apply_per_atom_newgto(
        geom_lines, found_metals, metal, config, radii_all, Path(output_file_path),
    )
    lines.extend(geom)
    lines.append("*\n")

    with open(output_file_path, 'w') as file:
        file.writelines(lines)


def read_xyz_and_create_input3(xyz_file_path: str, output_file_path: str, charge: int, multiplicity: int,
                               solvent: str, found_metals: List[str], metal_basisset: Optional[str], main_basisset: str, config: Dict[str, Any], broken_sym: str) -> None:
    """
    Frequency job builder (adds FREQ). Uses new CONTROL keys and per-atom basis tagging.
    """
    xyz_path = Path(xyz_file_path)
    try:
        with xyz_path.open('r') as file:
            xyz_lines = file.readlines()[2:]
    except FileNotFoundError:
        logging.error(f"File not found: {xyz_file_path}")
        return

    geom_lines, qmmm_range, qmmm_explicit = split_qmmm_sections(xyz_lines, xyz_path)
    _ensure_qmmm_implicit_model(config, qmmm_range, qmmm_explicit)
    qmmm_token = str(config.get('qmmm_option', 'QM/XTB')).strip() if qmmm_range else None

    enable_first = str(config.get('first_coordination_sphere_metal_basisset', 'no')).lower() in ('yes','true','1','on')
    sphere_scale_raw = str(config.get('first_coordination_sphere_scale', '')).strip()

    load_radii = enable_first and not sphere_scale_raw
    radii_all = _load_covalent_radii(config.get("covalent_radii_source", "pyykko2009")) if load_radii else None

    # bases + relativity
    main, metal, rel_token, aux_jk = resolve_level_of_theory(
        found_metals, config, main_basisset, metal_basisset
    )
    implicit = _implicit_token(config, solvent)

    # method line with FREQ
    include_freq = True
    bang = _build_bang_line(
        config,
        rel_token,
        main,
        aux_jk,
        implicit,
        include_freq=include_freq,
        geom_key="geom_opt",
        qmmm_method=qmmm_token,
    )

    output_blocks = collect_output_blocks(config, allow=True)
    builder = OrcaInputBuilder(bang)
    builder.add_resources(config['maxcore'], config['PAL'], resolve_maxiter(config))
    builder.add_broken_sym(broken_sym)
    if include_freq:
        builder.add_block(_build_freq_block(config))
    builder.add_blocks(output_blocks)

    lines = builder.lines

    lines.extend(build_qmmm_block(qmmm_range))
    lines.append(f"* xyz {charge} {multiplicity}\n")
    geom = _apply_per_atom_newgto(
        geom_lines, found_metals, metal, config, radii_all, Path(output_file_path),
    )
    lines.extend(geom)
    lines.append("*\n")

    with open(output_file_path, 'w') as file:
        file.writelines(lines)
    logging.info(f"XYZ file '{xyz_file_path}' processed and saved as '{output_file_path}'")
