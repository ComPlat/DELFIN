"""The standalone ORCA 1H NMR input the Calc NMR panel submits.

Moved out of ``tab_calculations_browser``: the input text depends only on the
coordinates and the panel's settings (cores, memory, CPCM solvent, charge and
multiplicity), not on the tab, and so does the panel's widget set. The
submit handler stays in the tab, which owns the selection, the backend and
the status line it writes to. Charge and multiplicity are filled from
what the selected structure records (``species_charge_mult``).
``tab_calculations_browser`` re-exports
``ORCA_CPCM_TOP10_SOLVENTS`` and ``build_calc_nmr_input``.
"""

import re
from pathlib import Path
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


# A number ends where neither a digit nor a decimal point follows, so a
# partial charge "q=0.3" or a spin "spin=0.5" is not read as an integer.
_INT = r"([+-]?\d+)(?![.\d])"
_COMMENT_CHARGE = re.compile(r"\b(?:charge|chrg|q)\s*[=:]\s*" + _INT, re.I)
_COMMENT_MULT = re.compile(
    r"\b(?:multiplicity|mult|spin|uhf)\s*[=:]\s*" + _INT, re.I)
# The structures a DELFIN folder's CONTROL.txt describes: the starting
# species, and the k-th oxidised / reduced one.
_INITIAL_NAMES = frozenset({"initial", "initial_opt", "input", "start"})
_STEP = re.compile(r"^(ox|red)_step_(\d+)$", re.I)


def _control_value(text: str, key: str):
    match = re.search(r"^\s*" + re.escape(key) + r"\s*=\s*" + _INT + r"\s*$",
                      text, re.M | re.I)
    return int(match.group(1)) if match else None


def _from_control(xyz: Path) -> tuple:
    """``(charge, multiplicity, charge_source, mult_source)`` that the
    CONTROL.txt beside *xyz* states for that structure, or Nones when the
    file name does not say which species of the workflow it is."""
    name = xyz.stem.lower()
    step = _STEP.match(name)
    if name not in _INITIAL_NAMES and not step:
        return None, None, "", ""
    control = xyz.parent / "CONTROL.txt"
    try:
        text = control.read_text(errors="replace") if control.is_file() else ""
    except OSError:
        text = ""
    if not text:
        return None, None, "", ""
    base = _control_value(text, "charge")
    if step:
        kind, k = step.group(1).lower(), int(step.group(2))
        charge = None if base is None else base + (k if kind == "ox" else -k)
        mult_key = f"multiplicity_{kind}{k}"
        mult = _control_value(text, mult_key)
        charge_src = (f"CONTROL.txt, charge {'+' if kind == 'ox' else '-'}{k}"
                      if charge is not None else "")
    else:
        charge = base
        mult_key = "multiplicity_0"
        mult = _control_value(text, mult_key)
        if mult is None:
            mult_key = "multiplicity"
            mult = _control_value(text, mult_key)
        charge_src = "CONTROL.txt" if charge is not None else ""
    return (charge, mult, charge_src,
            f"CONTROL.txt, {mult_key}" if mult is not None else "")


def species_charge_mult(xyz_path) -> tuple:
    """``(charge, multiplicity, charge_source, mult_source)`` recorded for
    the structure in *xyz_path*. The .xyz's own comment line comes first
    (``charge=1 mult=2``; ``uhf`` counts unpaired electrons, xTB's
    convention, and is turned into a multiplicity). A field it does not
    state is taken from the CONTROL.txt beside it, but only for a
    structure whose name says which species it is: the starting one
    (initial, input, start) or the k-th oxidation / reduction step
    (ox_step_k, red_step_k: the charge shifted by k, multiplicity_oxk /
    multiplicity_redk). A value not found is None with source ""."""
    path = Path(xyz_path)
    try:
        with path.open(errors="replace") as handle:
            handle.readline()
            comment = handle.readline()
    except OSError:
        comment = ""
    charge = mult = None
    charge_src = mult_src = ""
    found = _COMMENT_CHARGE.search(comment)
    if found:
        charge, charge_src = int(found.group(1)), "the .xyz comment line"
    found = _COMMENT_MULT.search(comment)
    if found:
        value = int(found.group(1)) + (1 if "uhf" in found.group(0).lower() else 0)
        if value >= 1:
            mult, mult_src = value, "the .xyz comment line"
    if charge is None or mult is None:
        c_charge, c_mult, c_charge_src, c_mult_src = _from_control(path)
        if charge is None and c_charge is not None:
            charge, charge_src = c_charge, c_charge_src
        if mult is None and c_mult is not None:
            mult, mult_src = c_mult, c_mult_src
    return charge, mult, charge_src, mult_src


def fill_species_fields(panel: SimpleNamespace, xyz_path) -> str:
    """Set the panel's Charge and Mult from what *xyz_path* records and
    return the status line that names each field's source, or says that it
    is assumed (charge 0, multiplicity 1)."""
    charge, mult, charge_src, mult_src = (
        species_charge_mult(xyz_path) if xyz_path is not None
        else (None, None, "", ""))
    panel.charge.value = 0 if charge is None else max(-99, min(99, charge))
    panel.multiplicity.value = 1 if mult is None else max(1, min(20, mult))
    parts = ["charge %d (%s)" % (panel.charge.value,
                                 "from " + charge_src if charge_src else "assumed"),
             "multiplicity %d (%s)" % (panel.multiplicity.value,
                                       "from " + mult_src if mult_src else "assumed")]
    text = "Species: " + ", ".join(parts) + "."
    if charge_src and mult_src:
        return '<span style="color:#555;">%s Check them before submitting.</span>' % text
    return ('<span style="color:#b26a00;">%s Set the assumed values for an ion '
            'or a radical.</span>' % text)
