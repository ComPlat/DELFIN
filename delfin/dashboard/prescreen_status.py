"""Status fragment for a staged Pre-g-xTB + DFT-SP workflow run.

The Calculations Browser reads ``submission.json`` written by
``delfin/analysis_tools/pre_gxtb_sp_workflow/prescreen.py`` and shows
the three SLURM job ids with the partition each stage went to.
"""
from __future__ import annotations

__all__ = ["prescreen_job_info"]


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
