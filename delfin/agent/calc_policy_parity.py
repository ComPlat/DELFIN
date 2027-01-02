"""The DELFIN-job geometry and multiplicity-note helpers of calc_policy.

Moved out of delfin/agent/calc_policy.py unchanged (module-size ratchet,
tests/fixtures/module_size_budget.txt); calc_policy re-imports every name,
so ``delfin.agent.calc_policy.geometry_text_is_smiles`` and the others stay.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional


def geometry_text_is_smiles(text: str) -> bool:
    """Whether DELFIN's geometry text is a SMILES, by the build's own detector.

    utils._smiles_the_build_reads, the rule of the run start and of
    pipeline.normalize_input_file: a SMILES, possibly with a name after it
    ("CCO ethanol") or on a line below. Its hydrogens are RDKit's, which can
    differ from the structure the SMILES converter builds next to a metal
    (spin_parity.smiles_count_is_exact).
    """
    return _smiles_of_geometry_text(text) is not None


def _smiles_of_geometry_text(text: str) -> Optional[str]:
    """The SMILES the build reads from DELFIN's geometry text (its first token), or None."""
    from delfin.utils import _smiles_the_build_reads

    return _smiles_the_build_reads(text or "")


def geometry_text_symbols(text: str) -> Optional[list]:
    """Element symbols of DELFIN's geometry text: coordinate lines (with or
    without the xyz header), or a SMILES on its own."""
    lines = [l for l in (text or "").splitlines() if l.strip()]
    if not lines:
        return None
    from delfin.agent.calc_policy import _smiles_symbols, _xyz_symbols

    if geometry_text_is_smiles(text):
        return _smiles_symbols(_smiles_of_geometry_text(text))
    return _xyz_symbols("\n".join(lines))


def geometry_count_is_exact(geometry_text: str) -> bool:
    """Whether the electron count of DELFIN's geometry text is exact.

    main's rule, kept as it is (user rule 28.12.: no relaxed refusal
    without a decision): for classic and manually a set multiplicity_0
    must fit, also where Submit and the run start only warn because
    classic does not read it on coordinates. A count on a SMILES that
    names a metal carries RDKit's hydrogens, which the built structure can
    lack (spin_parity.smiles_count_is_exact): a note then
    (delfin_parity_notes), and the run start checks on the built structure.
    """
    from delfin.common.spin_parity import smiles_count_is_exact

    return not geometry_text_is_smiles(geometry_text) or smiles_count_is_exact(
        _smiles_of_geometry_text(geometry_text))


def _delfin_job_geometry(cfg: dict, base_dir: Path) -> tuple:
    """(geometry text, problem) of a DELFIN job without a Submit geometry:
    the CONTROL's SMILES, else its input_file under ``base_dir``."""
    smiles = str(cfg.get("SMILES") or "").strip()
    if smiles:
        return smiles, ""
    name = str(cfg.get("input_file") or "input.txt").strip()
    try:
        from delfin.agent.calc_policy import _resolve

        return _resolve(Path(base_dir), name).read_text(
            encoding="utf-8", errors="replace"), ""
    except OSError:
        return None, f"CONTROL.txt: input_file {name} does not exist"


def delfin_parity_notes(text: str, base_dir: Path,
                        geometry_text: Optional[str] = None) -> list:
    """The non-blocking multiplicity notes on a DELFIN job (config.get_multiplicity_hints).

    A misfit counted on a SMILES with a metal, or in a key the run does not
    read: the job is admitted, and the verdict carries the note.
    """
    try:
        from delfin.config import get_multiplicity_hints, parse_control_text
        if geometry_text is None:
            geometry_text, _problem = _delfin_job_geometry(parse_control_text(text), base_dir)
        return get_multiplicity_hints(text, geometry_text)
    except Exception:  # noqa: BLE001 - a note never blocks the verdict
        return []
