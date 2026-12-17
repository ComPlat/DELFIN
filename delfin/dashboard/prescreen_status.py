"""Status fragment for a staged Re-rank conformers (DFT) workflow run.

The Calculations Browser reads ``submission.json`` written by
``delfin/analysis_tools/pre_gxtb_sp_workflow/prescreen.py`` and shows
the three SLURM job ids with the partition each stage went to.
"""
from __future__ import annotations

import json
from pathlib import Path

__all__ = ["prescreen_job_info", "prescreen_solvent_info"]


def prescreen_job_info(ids) -> str:
    """The status line fragment for the staged prescreen run: the three
    SLURM job ids and the partition each stage went to, from
    ``submission.json``; ``n/a`` for runs staged before the change."""
    parts = [ids.get(k, {}).get('partition') for k in
             ('gxtb', 'sp', 'collect')]
    return (
        f" | SLURM g-xTB={ids.get('gxtb_array')}"
        f" (partition {parts[0] or 'n/a'}), "
        f"DFT-SP={ids.get('sp_array')}"
        f" (partition {parts[1] or 'n/a'}), "
        f"report={ids.get('collect_job')}"
        f" (partition {parts[2] or 'n/a'})"
    )


def prescreen_solvent_info(run: Path) -> str:
    """Plain text about the solvation of a staged run, from its
    ``settings.json``: the single-point solvent, GOAT's solvation, the
    source file the solvent came from, its note and that g-xTB runs in
    the gas phase; ``''`` for old runs without ``solvent_source`` or an
    unreadable settings file."""
    try:
        settings = json.loads((Path(run) / 'settings.json').read_text())
    except (ValueError, OSError, TypeError):
        return ''
    if not isinstance(settings, dict):
        return ''
    source = settings.get('solvent_source')
    if not isinstance(source, dict) or not source:
        return ''
    parts = [
        f"SP solvent: {settings.get('sp_solvent') or 'unknown'}",
        f"GOAT solvation: {source.get('goat_solvation') or 'unknown'}",
    ]
    src = str(source.get('source') or '').strip()
    src_file = str(source.get('source_file') or '').strip()
    if src or src_file:
        name = Path(src_file).name if src_file else ''
        parts.append(f"solvent source: {src or 'unknown'}"
                     + (f" ({name})" if name else ''))
    note = str(source.get('note') or '').strip()
    if note:
        parts.append(f"note: {note}")
    parts.append("g-xTB: gas phase")
    return ' | '.join(parts)
