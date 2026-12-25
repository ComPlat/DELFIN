"""The standalone ORCA 1H NMR input the Calc NMR panel submits.

Moved out of ``tab_calculations_browser``: the input text depends only on the
coordinates and the panel's settings (cores, memory, CPCM solvent, charge and
multiplicity), not on the tab, and so does the panel's widget set. The
submit handler stays in the tab, which owns the selection, the backend and
the status line it writes to. ``tab_calculations_browser`` re-exports
``ORCA_CPCM_TOP10_SOLVENTS`` and ``build_calc_nmr_input``.
"""

from types import SimpleNamespace

import ipywidgets as widgets

ORCA_CPCM_TOP10_SOLVENTS = (
    "chloroform",
    "water",
    "acetonitrile",
    "dmso",
    "dmf",
    "methanol",
    "ethanol",
    "thf",
    "dichloromethane",
    "toluene",
)


def build_calc_nmr_input(coord_lines, *, pal: int, maxcore: int, solvent: str,
                         charge: int = 0, multiplicity: int = 1) -> str:
    """Build a standalone ORCA 1H NMR input with CPCM solvation.

    ``charge``/``multiplicity`` are the selected species': the hard-coded
    ``0 1`` computed an ion or radical as the neutral closed-shell
    molecule and silently reported shifts for the wrong species.
    """
    solvent_name = str(solvent or "chloroform").strip() or "chloroform"
    coords_text = "\n".join(f"  {line.strip()}" for line in coord_lines if str(line).strip())
    return (
        f"!TPSS PCSSEG-1 AUTOAUX NMR CPCM({solvent_name})\n"
        f"\n"
        f"%pal\n"
        f"  nprocs {pal}\n"
        f"end\n"
        f"\n"
        f"%maxcore {maxcore}\n"
        f"\n"
        f"* xyz {int(charge)} {int(multiplicity)}\n"
        f"{coords_text}\n"
        f"*\n"
        f"\n"
        f"%EPRNMR\n"
        f"   NUCLEI = ALL H {{SHIFT, SSALL}}\n"
        f"   TAU DOBSON\n"
        f"END\n"
    )


def build_calc_nmr_panel() -> SimpleNamespace:
    """The Calc NMR panel's widgets: the hidden panel and every field the
    tab's submit handler reads (``pal``, ``maxcore``, ``time``, ``solvent``,
    ``charge``, ``multiplicity``) plus its ``submit`` button and ``status``."""
    pal = widgets.BoundedIntText(
        value=12, min=1, max=999, description='PAL',
        layout=widgets.Layout(width='130px', height='26px'),
    )
    maxcore = widgets.BoundedIntText(
        value=3000, min=100, max=99999, description='MaxCore',
        layout=widgets.Layout(width='160px', height='26px'),
    )
    time = widgets.Text(
        value='03:00:00', description='JobTime',
        layout=widgets.Layout(width='200px', height='26px'),
    )
    solvent = widgets.Dropdown(
        options=list(ORCA_CPCM_TOP10_SOLVENTS),
        value='chloroform',
        description='Solvent',
        layout=widgets.Layout(width='220px', height='26px'),
    )
    charge = widgets.BoundedIntText(
        value=0, min=-99, max=99, description='Charge',
        layout=widgets.Layout(width='150px', height='26px'),
    )
    multiplicity = widgets.BoundedIntText(
        value=1, min=1, max=20, description='Mult',
        layout=widgets.Layout(width='140px', height='26px'),
    )
    submit_btn = widgets.Button(
        description='Submit', button_style='primary',
        layout=widgets.Layout(width='100px', height='26px'),
    )
    status = widgets.HTML(value='')
    panel = widgets.VBox([
        widgets.HTML('<b>Calc NMR</b>'),
        widgets.HTML(
            '<span style="color:#555;">Generate ORCA 1H NMR input and submit SLURM job. '
            'Creates an NMR/ subfolder with the .inp file.</span>'
        ),
        widgets.HBox(
            [pal, maxcore, time, solvent,
             charge, multiplicity, submit_btn],
            layout=widgets.Layout(
                width='100%', overflow_x='hidden', gap='8px',
                flex_flow='row wrap', align_items='center',
            ),
        ),
        status,
    ], layout=widgets.Layout(
        display='none', margin='8px 0 8px 0', width='100%',
    ))
    return SimpleNamespace(pal=pal, maxcore=maxcore, time=time,
                           solvent=solvent, charge=charge,
                           multiplicity=multiplicity, submit=submit_btn,
                           status=status, panel=panel)
