"""Helpers for OCCUPIER sequence profiles."""
from __future__ import annotations

import copy
import os
import re
import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from delfin.common.logging import get_logger

from .occupier_auto import (
    resolve_auto_sequence_bundle,
    _parity_token,
)

_DELTA_MARKER = ".delfin_occ_delta"
_FOLDER_PATTERN = re.compile(r"(ox|red)(?:_step)?_(\d+)", re.IGNORECASE)
logger = get_logger(__name__)


def _coerce_int(value: Any, fallback: int = 0) -> int:
    """Best-effort conversion to int with fallback."""
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return int(value)
    text = str(value).strip() if value is not None else ""
    if not text:
        return fallback
    try:
        return int(text)
    except ValueError:
        return fallback


def _build_sequence_cache(blocks: Optional[List[Dict[str, Any]]]) -> Dict[int, Dict[str, List[Dict[str, Any]]]]:
    """Convert raw block definitions into a delta -> sequence map."""
    cache: Dict[int, Dict[str, List[Dict[str, Any]]]] = {}
    if not blocks:
        return cache

    for block in blocks:
        deltas = block.get("deltas") or []
        even_seq = block.get("even_seq")
        odd_seq = block.get("odd_seq")
        if not deltas:
            continue
        entry: Dict[str, List[Dict[str, Any]]] = {}
        if isinstance(even_seq, list):
            entry["even_seq"] = even_seq
        if isinstance(odd_seq, list):
            entry["odd_seq"] = odd_seq
        if not entry:
            continue
        for delta in deltas:
            parsed = _coerce_int(delta)
            if parsed not in cache:
                cache[parsed] = entry
    return cache


def _ensure_sequence_cache(config: Dict[str, Any]) -> Dict[int, Dict[str, List[Dict[str, Any]]]]:
    cache = config.get("_occupier_sequence_cache")
    if isinstance(cache, dict):
        return cache
    blocks = config.get("_occupier_sequence_blocks", [])
    cache = _build_sequence_cache(blocks)
    config["_occupier_sequence_cache"] = cache
    return cache


#: (kind, detail) of the ladder warnings already given (once per process and ladder)
_LADDER_WARNED: set = set()


def _warn_ladder_once(kind: str, message: str, detail: str) -> None:
    if (kind, detail) not in _LADDER_WARNED:
        _LADDER_WARNED.add((kind, detail))
        logger.warning(message, detail)


def _template_zero_block() -> Optional[Dict[str, Any]]:
    """The CONTROL template's ladder block for charge 0 (it names every charge)."""
    from .config import _load_template_defaults
    blocks = _load_template_defaults().get("_occupier_sequence_blocks") or []
    for block in blocks:
        if isinstance(block, dict) and any(_coerce_int(d) == 0 for d in (block.get("deltas") or [])):
            return block
    return blocks[0] if blocks else None


def _fill_start_parity_from_template(bundle: Dict[str, List[Dict[str, Any]]]) -> Dict[str, List[Dict[str, Any]]]:
    """Under auto at the start: a parity the CONTROL ladder leaves out takes the template's (review N2).

    Before, that parity had no sequence at the start and the stage stopped with
    "No sequence found".
    """
    missing = [key for key in ("even_seq", "odd_seq") if not bundle.get(key)]
    if not missing or not any(bundle.get(key) for key in ("even_seq", "odd_seq")):
        return bundle
    template = _template_zero_block() or {}
    filled = dict(bundle)
    for key in missing:
        if isinstance(template.get(key), list):
            filled[key] = copy.deepcopy(template[key])
            _warn_ladder_once(
                "one-parity", "OCCUPIER_sequence_profiles gives the start no %s; the template's is used", key)
    return filled


def _extract_custom_tree_sequences(config: Dict[str, Any]) -> tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    blocks = config.get("_occupier_sequence_blocks")
    target_block = None
    if isinstance(blocks, list) and blocks:
        for block in blocks:
            try:
                deltas = block.get("deltas") or []
            except AttributeError:
                continue
            if any(_coerce_int(delta) == 0 for delta in deltas):
                target_block = block
                break
        if target_block is None:
            # A ladder for other charges only is no ladder for the start: the
            # template's stands, at the start and as the winner rules' baseline
            # (review N1; before, the first block ran, another charge's ladder).
            target_block = _template_zero_block()
            _warn_ladder_once(
                "no-zero", "OCCUPIER_sequence_profiles has no block for charge 0 (it names %s); the start "
                "and the winner rules use the template's ladder",
                ", ".join(str(d) for b in blocks if isinstance(b, dict) for d in (b.get("deltas") or [])))
        if target_block:
            even_seq = copy.deepcopy(target_block.get("even_seq")) if isinstance(target_block.get("even_seq"), list) else []
            odd_seq = copy.deepcopy(target_block.get("odd_seq")) if isinstance(target_block.get("odd_seq"), list) else []
            return even_seq, odd_seq

    global_even = config.get("even_seq")
    global_odd = config.get("odd_seq")
    even_seq = copy.deepcopy(global_even) if isinstance(global_even, list) else []
    odd_seq = copy.deepcopy(global_odd) if isinstance(global_odd, list) else []
    return even_seq, odd_seq


def _get_custom_baseline_sequences(config: Dict[str, Any]) -> Optional[Dict[int, Dict[str, Any]]]:
    """Extract user-defined baseline sequences for own mode (no tree building).

    Returns a minimal dataset with only baseline sequences:
    {0: {"baseline": {"even": [...], "odd": [...]}}}
    """
    even_seq, odd_seq = _extract_custom_tree_sequences(config)
    if not even_seq and not odd_seq:
        return None

    # Return only baseline (no tree building needed for rule-based mode)
    return {
        0: {
            "baseline": {
                "even": even_seq,
                "odd": odd_seq,
            }
        }
    }


def _resolve_manual_sequences(config: Dict[str, Any], delta: int) -> Dict[str, List[Dict[str, Any]]]:
    method_token = str(config.get("OCCUPIER_method", "auto") or "auto").strip().lower()
    if method_token == "auto":
        return {}
    cache = _ensure_sequence_cache(config)
    bundle: Dict[str, List[Dict[str, Any]]] = {}
    entry = cache.get(delta)
    if entry:
        if "even_seq" in entry:
            bundle["even_seq"] = copy.deepcopy(entry["even_seq"])
        if "odd_seq" in entry:
            bundle["odd_seq"] = copy.deepcopy(entry["odd_seq"])
        if bundle:
            return bundle

    # Fall back to global sequences if no block matched
    global_even = config.get("even_seq")
    global_odd = config.get("odd_seq")
    if isinstance(global_even, list):
        bundle["even_seq"] = copy.deepcopy(global_even)
    if isinstance(global_odd, list):
        bundle["odd_seq"] = copy.deepcopy(global_odd)
    return bundle


def _infer_parity_hint(config: Dict[str, Any], delta: int) -> Optional[str]:
    neutral = config.get("_neutral_electrons")
    try:
        base_charge = _coerce_int(config.get("charge"), fallback=0)
    except Exception:
        base_charge = 0
    if neutral is not None:
        try:
            electrons = int(neutral) - (base_charge + delta)
            return "even" if electrons % 2 == 0 else "odd"
        except Exception:
            pass
    mult_guess = config.get("_multiplicity_guess")
    if mult_guess is not None:
        try:
            guess = int(mult_guess)
            base_even = (guess % 2 == 1)
            actual_even = base_even if (delta % 2 == 0) else not base_even
            return "even" if actual_even else "odd"
        except Exception:
            return None
    return None


def resolve_sequences_for_delta(config: Dict[str, Any], delta: int,
                                parity_hint: Optional[str] = None) -> Dict[str, List[Dict[str, Any]]]:
    """Return copies of even/odd sequences for a specific charge delta.

    With OCCUPIER_candidates=dcount the list of the stage's electron parity
    comes from the parent d count (delfin/occupier_dcount_source.py); when that
    cannot be read, the fixed sequences below stand, and the log says why.
    """
    from .occupier_dcount_source import dcount_bundle, dcount_mode
    if not dcount_mode(config):
        return _resolve_fixed_sequences_for_delta(config, delta, parity_hint)
    fixed_error: Optional[Exception] = None
    try:
        bundle = _resolve_fixed_sequences_for_delta(config, delta, parity_hint)
    except Exception as exc:  # noqa: BLE001 - re-raised below unless the d-count list stands in
        fixed_error = exc
        bundle = {}
        logger.warning("OCCUPIER: the fixed sequence for charge %+d could not be built: %s",
                       delta, exc, exc_info=True)
    derived, _note = dcount_bundle(config, delta, bundle, parity_hint or _infer_parity_hint(config, delta))
    if derived is not None:
        return derived
    if fixed_error is not None:
        raise fixed_error  # no d-count list either: fail as the fixed mode does
    if not any(bundle.get(key) for key in ("even_seq", "odd_seq")):
        # A d-count CONTROL needs no ladder of its own: when the d count falls
        # back and the CONTROL holds none, the built-in ladder of the CONTROL
        # template stands (never an empty sequence).
        from .config import _load_template_defaults
        builtin = {**config, "_occupier_sequence_blocks":
                   _load_template_defaults().get("_occupier_sequence_blocks") or []}
        builtin.pop("_occupier_sequence_cache", None)
        bundle = _resolve_fixed_sequences_for_delta(builtin, delta, parity_hint)
    return bundle


def _resolve_fixed_sequences_for_delta(config: Dict[str, Any], delta: int,
                                       parity_hint: Optional[str] = None) -> Dict[str, List[Dict[str, Any]]]:
    """The fixed even/odd sequences of a charge delta (OCCUPIER_method auto or manual)."""
    manual_bundle = _resolve_manual_sequences(config, delta)
    parity_target = parity_hint or _infer_parity_hint(config, delta)
    method = str(config.get("OCCUPIER_method", "auto") or "auto").strip().lower()
    if method == "auto":
        # Sequences come from rules applied to the previous step's populated
        # configurations. The pre-built trees this could once navigate instead
        # are gone; they held the same decision enumerated ahead of time.
        custom_tree = _get_custom_baseline_sequences(config)
        if not custom_tree:
            logger.warning("No OCCUPIER baseline sequences found; falling back to manual sequences.")
            return manual_bundle
        auto_bundle = resolve_auto_sequence_bundle(
            delta,
            parity_hint=parity_target or parity_hint,
            custom_dataset=custom_tree,
            config=config,
        )
        # Check if auto_bundle has actual sequences (not just empty dict)
        has_auto_sequences = auto_bundle and any(
            key in auto_bundle and auto_bundle[key]
            for key in ("even_seq", "odd_seq", "initial_sequence")
        )
        if has_auto_sequences:
            # Auto bundle found - augment with manual sequences if needed
            missing_even = "even_seq" not in auto_bundle
            missing_odd = "odd_seq" not in auto_bundle
            if missing_even and "even_seq" in manual_bundle:
                auto_bundle["even_seq"] = manual_bundle["even_seq"]
            if missing_odd and "odd_seq" in manual_bundle:
                auto_bundle["odd_seq"] = manual_bundle["odd_seq"]
            bundle = auto_bundle
        else:
            # No auto bundle or empty - fall back to manual sequences
            bundle = manual_bundle
        if int(delta) == 0:
            bundle = _fill_start_parity_from_template(bundle)

        # For AUTO mode, always return both sequences (DELFIN chooses at runtime)
        return bundle
    else:
        bundle = manual_bundle

    # For manual mode, filter to single parity if hint provided
    if parity_target:
        key = f"{_parity_token(parity_target)}_seq"
        seq = bundle.get(key)
        if seq:
            return {key: seq}

    return bundle


def parse_species_delta(value: Any) -> int:
    """Convert value to int with default 0."""
    return _coerce_int(value, fallback=0)


def write_species_delta_marker(folder: Path, delta: int) -> None:
    """Persist the species delta inside a stage folder (for later reuse)."""
    try:
        marker = folder / _DELTA_MARKER
        marker.write_text(f"{delta}\n", encoding="utf-8")
    except Exception:
        # Non-fatal best-effort write
        pass


def read_species_delta_marker(folder: Path) -> Optional[int]:
    """Read the stored species delta if available."""
    marker = folder / _DELTA_MARKER
    if not marker.exists():
        return None
    try:
        value = marker.read_text(encoding="utf-8").strip()
        if not value:
            return None
        return _coerce_int(value)
    except Exception:
        return None


def _infer_delta_from_name(name: str) -> Optional[int]:
    lowered = name.lower()
    if lowered.startswith("initial"):
        return 0
    match = _FOLDER_PATTERN.search(lowered)
    if match:
        kind = match.group(1).lower()
        magnitude = _coerce_int(match.group(2), fallback=0)
        if magnitude == 0:
            return 0
        sign = 1 if kind.startswith("ox") else -1
        return sign * magnitude
    return None


def infer_species_delta(folder: Optional[Path] = None, default: int = 0) -> int:
    """Infer the species delta from env markers, files, or folder names."""
    env_value = os.environ.get("DELFIN_OCCUPIER_DELTA")
    if env_value not in (None, ""):
        try:
            return _coerce_int(env_value, fallback=default)
        except Exception:
            pass

    target_folder = folder or Path.cwd()
    marker_value = read_species_delta_marker(target_folder)
    if marker_value is not None:
        return marker_value

    guessed = _infer_delta_from_name(target_folder.name)
    if guessed is not None:
        return guessed

    return default


def _is_protected_root_control(control_path: Path) -> bool:
    """True if *control_path* is a top-level run-root CONTROL.txt that must never
    be rewritten with auto-sequence blocks.

    OCCUPIER only ever rewrites the per-stage CONTROL.txt that lives inside a
    ``*_OCCUPIER`` folder. A destructive write that targets the run root instead
    is always a CWD-race leak: historically it stripped the user's
    ``OCCUPIER_sequence_profiles`` block and appended a machine-generated auto
    block into the master CONTROL.txt, silently discarding the user's settings.

    This guard refuses such writes while leaving genuine stage rewrites and
    truly standalone runs untouched.
    """
    try:
        parent = control_path.resolve().parent
    except OSError:
        return False
    # Stage folders are always ``*_OCCUPIER`` → always safe to rewrite.
    if parent.name.endswith("_OCCUPIER"):
        return False
    # Run root explicitly advertised by the managed pipeline.
    env_root = os.environ.get("DELFIN_OCC_ROOT")
    if env_root:
        try:
            if parent == Path(env_root).resolve():
                return True
        except OSError:
            pass
    # A directory that owns OCCUPIER stage sub-folders is a run root, not a
    # standalone working directory.
    try:
        for child in parent.iterdir():
            if child.is_dir() and child.name.endswith("_OCCUPIER"):
                return True
    except OSError:
        pass
    return False


def append_sequence_overrides(control_path: Path, bundle: Dict[str, List[Dict[str, Any]]]) -> None:
    """Append auto-generated sequence blocks to CONTROL.txt for the stage."""
    if not bundle:
        return

    if _is_protected_root_control(control_path):
        logger.error(
            "[occupier] BLOCKED auto-sequence override write to run-root CONTROL.txt "
            "(%s) — refusing to corrupt the master CONTROL (CWD-race guard).",
            control_path,
        )
        return

    def _format_value(val: Any) -> str:
        if isinstance(val, str):
            return json.dumps(val, ensure_ascii=False)
        return str(val)

    def _format_entry(entry: Dict[str, Any]) -> str:
        ordered_keys = ["index", "m", "BS", "from"]
        remaining = [k for k in entry.keys() if k not in ordered_keys]
        parts: List[str] = []
        for key in ordered_keys + remaining:
            if key in entry:
                parts.append(f'"{key}": {_format_value(entry[key])}')
        return "{" + ", ".join(parts) + "}"

    lines: List[str] = [
        "\n# AUTO sequence overrides (generated by DELFIN)\n",
        "# The following blocks override previous even/odd_seq definitions for this stage.\n",
    ]

    sections = (
        ("even_seq", "even electron number (auto):"),
        ("odd_seq", "odd electron number (auto):"),
    )

    for key, heading in sections:
        seq = bundle.get(key)
        if not seq:
            continue
        lines.append(f"{heading}\n")
        lines.append(f"{key} = [\n")
        for entry in seq:
            lines.append(f"  {_format_entry(entry)},\n")
        lines.append("]\n")

    with control_path.open("a", encoding="utf-8") as fh:
        fh.writelines(lines)


def _strip_section(text: str, start_marker: str, end_markers: tuple[str, ...]) -> str:
    """Remove the text block starting at start_marker up to the first end marker."""
    start = text.find(start_marker)
    if start == -1:
        return text
    end = len(text)
    search_from = start + len(start_marker)
    for marker in end_markers:
        idx = text.find(marker, search_from)
        if idx != -1 and idx < end:
            end = idx
    return text[:start] + text[end:]


_SEQUENCE_DELTA_HEADER = re.compile(r"^[+\-0-9,\s]+=\[\s*$")


def _sequence_profiles_end(text: str, start: int) -> int | None:
    """Index just past the ``<deltas>=[ ... ]`` literal following `start`.

    Returns None when the section carries no such block, in which case the
    caller falls back to the end markers.
    """
    depth = 0
    inside = False
    pos = 0
    for line in text[start:].splitlines(keepends=True):
        pos += len(line)
        if not inside:
            if _SEQUENCE_DELTA_HEADER.match(line.strip()):
                inside = True
                depth = line.count("[") - line.count("]")
                if depth <= 0:
                    return start + pos
            continue
        depth += line.count("[") - line.count("]")
        if depth <= 0:
            return start + pos
    return None


def _strip_infos_and_esd_sections(text: str) -> str:
    """Remove everything from INFOS: to the end of ESD MODULE section (including all dashes)."""
    # Find INFOS: marker
    infos_start = text.find("INFOS:")
    if infos_start == -1:
        return text

    # Look backwards to find the dash line before INFOS:
    line_start = text.rfind("\n", 0, infos_start)
    if line_start != -1:
        potential_dash_line = text[line_start+1:infos_start].strip()
        if potential_dash_line.startswith("-"):
            infos_start = line_start + 1

    # Find the last dash line after ESD MODULE (this closes the entire INFOS+ESD block)
    # We look for the third occurrence of dashes after INFOS:
    search_from = infos_start
    dash_count = 0
    end = -1

    while dash_count < 3:
        idx = text.find("-------------------------------------------------", search_from)
        if idx == -1:
            break
        dash_count += 1
        search_from = idx + 10
        if dash_count == 3:
            end = idx

    if end != -1:
        # Include the dash line and newline
        end_of_line = text.find("\n", end)
        if end_of_line != -1:
            end = end_of_line + 1
        else:
            end = end + len("-------------------------------------------------")
        return text[:infos_start] + text[end:]

    return text

def _control_text_runs_auto(text: str) -> bool:
    """Whether a CONTROL text runs the auto workflow (its sequence blocks are generated, not the user's).

    Whenever the text names OCCUPIER_candidates, resolve_occupier_candidates
    decides (auto and dcount generate, custom keeps the user's blocks for every
    step) -- the same answer every other reader gets, also for an empty value
    and a choice list (review N3).  Without it the historical text check
    stands unchanged (a literal OCCUPIER_method=auto line), so older CONTROL
    files strip exactly what they always did.
    """
    legacy = "OCCUPIER_method=auto" in text
    if "OCCUPIER_candidates" not in text:
        return legacy
    try:
        from .config import parse_control_text
        parsed = parse_control_text(text)
    except Exception:  # noqa: BLE001 - unreadable text: the historical answer
        return legacy
    if "OCCUPIER_candidates" not in parsed:   # named only in a comment or the INFOS text
        return legacy
    from delfin.common.control_validator import resolve_occupier_candidates
    return resolve_occupier_candidates(parsed) != "custom"


def remove_existing_sequence_blocks(
    control_path: Path,
    force: bool = False,
    *,
    persist: bool = True,
    preserve_auto_sequences: bool = False,
) -> str:
    """Remove the generated OCCUPIER sections before writing auto overrides.

    The CONTROL's own ladder (OCCUPIER_sequence_profiles) is kept in every
    mode, in the main CONTROL and in the stage copies: under auto it is the
    start's sequence and the baseline the winner rules read (user decision
    30.12.2026; before, auto dropped it unless the text said
    OCCUPIER_tree=own, and the template's ladder ran instead).  Without a
    ladder of its own the template's stands, as before.

    Args:
        control_path: Path to CONTROL.txt file
        force: If True, this is a copied CONTROL file: INFOS, the ESD module
               and, under auto, the earlier generated overrides go.
               If False, this is main CONTROL: under auto only the earlier
               generated overrides go.
    """
    try:
        original = control_path.read_text(encoding="utf-8")
    except OSError:
        return ""

    updated = original

    if preserve_auto_sequences:
        return original
    is_auto = _control_text_runs_auto(original)

    if force:
        # For copied CONTROL files
        if is_auto:
            # Auto mode: the ladder stays; INFOS, ESD MODULE and old overrides go
            updated = _strip_infos_and_esd_sections(updated)
            updated = _strip_section(
                updated,
                "# AUTO sequence overrides",
                (),
            )
        else:
            # Manually mode: keep OCCUPIER_sequence_profiles, remove only INFOS and ESD MODULE
            updated = _strip_infos_and_esd_sections(updated)
    else:
        # For main CONTROL file: under auto only the old generated overrides go
        if not is_auto:
            return original

        # Remove old AUTO sequence overrides if present
        updated = _strip_section(
            updated,
            "# AUTO sequence overrides",
            ("ESD MODULE", "INFOS:"),
        )

    if updated != original and persist:
        if _is_protected_root_control(control_path):
            logger.error(
                "[occupier] BLOCKED destructive CONTROL rewrite of run-root file "
                "(%s) — refusing to strip OCCUPIER sequences from the master CONTROL "
                "(CWD-race guard).",
                control_path,
            )
            return original
        control_path.write_text(updated.rstrip() + "\n", encoding="utf-8")

    return updated if updated != original else original
