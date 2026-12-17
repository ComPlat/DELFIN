"""The On/Off toggles of the dashboard's MANTA settings row.

Each toggle mirrors one delfin-manta switch, so the dashboard and the CLI
build the same thing. structure_editor places them in the settings row and
passes their values through ``_manta_button_kwargs``.
"""
from __future__ import annotations

import ipywidgets as widgets


def determinism_dropdown() -> widgets.Dropdown:
    """Determinism (default On): the byte-identical ensemble the CLI builds."""
    return widgets.Dropdown(
        options=['On', 'Off'], value='On',
        description='Determinism:', style={'description_width': 'initial'},
        layout=widgets.Layout(width='160px'),
        tooltip='DETERMINISTIC construction (DEFAULT On) — byte-identical, reproducible ensemble, '
                'IDENTICAL to what the CLI and the development loop build (ship = validate). '
                'Off = non-deterministic embedding (racy frame count; only for exploring extra '
                'ETKDG variety). Keep On for a stable, reproducible isomer–conformer ensemble.')


def manta2_rebuild_dropdown() -> widgets.Dropdown:
    """MANTA2 rebuild (default On): the same switch as delfin-manta --manta2-rebuild / --no-manta2-rebuild."""
    return widgets.Dropdown(
        options=['On', 'Off'], value='On',
        description='MANTA2 rebuild:', style={'description_width': 'initial'},
        layout=widgets.Layout(width='180px'),
        tooltip='MANTA2 REBUILD (DEFAULT On, the best construction) — On: MANTA builds the ensemble as usual, then every '
                'frame is rebuilt by whole-molecule distance geometry around its metal shell '
                '(same as delfin-manta). Off = MANTA\'s own frames, as in the MANTA/WEDDELL paper '
                '(delfin-manta --no-manta2-rebuild).')
