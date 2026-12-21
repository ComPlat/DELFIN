"""Submit Job tab: main DELFIN job submission form."""

import base64
from . import output_guard
import html
import os
import importlib.resources
import json
import re
import shlex
import shutil
import threading
import time
from pathlib import Path

import ipywidgets as widgets
from IPython import get_ipython
from IPython.display import clear_output

from delfin.config import (
    parse_control_text,
    set_control_value,
    validate_control_text,
    get_esd_hints,
    get_occupier_hints,
    get_orca_override_hints,
)
def _input_processing():
    """Import .input_processing on first use.

    That module pulls in delfin.smiles_converter and, through it,
    delfin.manta.ml_tables, whose module level ``import stk`` costs seconds
    of every process start. The Submit tab is built before the first paint,
    so its module load must not pay for a SMILES engine the reader may not
    use in the whole session.
    """
    from . import input_processing
    return input_processing


from .constants import COMMON_LAYOUT, COMMON_STYLE
from .helpers import resolve_time_limit, create_time_limit_widgets, disable_spellcheck, parse_time_to_seconds
from . import gfn_optimize as _gfn
from . import goat_method as _goat_method
from . import tool_install as _tool_install
from . import mopac_optimize as _mopac
from . import solvents as _solvents
from . import submit_form as _submit_form
from . import submit_frames as _submit_frames
from . import submit_steps as _submit_steps
from . import structure_editor as _structure_editor
from . import constructor_preview as _constructor_preview
from . import ketcher as _ketcher
from . import separate_systems as _separate
from .molecule_viewer import (
    apply_molecule_view_style, structure_viewer_fullscreen_bootstrap_js,
    structure_viewer_fullscreen_css, structure_viewer_fullscreen_kind_js,
    submit_manip_bootstrap_js, submit_manip_version,
)






# ---------------------------------------------------------------------------
# MANTA "best version" button: SHIP-31 champion construction config + GFN2
# single-point energy RANKING, then GFN2 geometry-OPT of the top-N ranked
# structures (parallel, laptop-bounded) -> complete manifold + best-possible
# top geometries in the viewer.
# ---------------------------------------------------------------------------
# 2026-07-04 DE-BLOAT (mirrors cli_manta._CHAMPION_FLAGS — CLI + Submit tab ship the identical config;
# see cli_manta for the forensic result: old 29-flag stack 13.7% vs de-bloated 28.6% topology, 2.1x,
# never-worse in every donor class). KAPPA4 folded into the tuple; CONF_ENERGY_RANK removed (net-neg).
# SINGLE SOURCE OF TRUTH (2026-07-21): the dashboard MUST build with the EXACT
# same champion construction as the CLI and the development loop -- "das dashboard
# konstruiert wie wir".  Import cli_manta's champion list instead of a stale
# hand-copied tuple that silently DRIFTED: it was missing DET_CLASSIFY (so the
# dashboard was not even byte-deterministic) + METALLOID_MD_LEN/JOINT_DECLASH/
# DECLASH_METALLOID_LIGAND/SP3C_TET_SEAT/METALLOID_MD_CLAMP(#17)/D8_SQ_ADD(#19)/
# CN6_OH_ADD(#20)/AROM_SEAT(#21).  Now the dashboard and CLI can never diverge.
# Top-N to GFN2-optimize + parallel worker count (laptop-bounded; tune here).








def _get_smiles_charge(smi):
    """Total formal charge of a SMILES, via the constructor funnel's routine.

    Delegates to ``_derive_charge_from_smiles`` (delfin/guppy_sampling.py)
    so the Submit tab and the constructor funnel never drift into two
    charge rules.  Returns None when the SMILES cannot be parsed, so the
    tab leaves the placeholder -- the existing message explains what to
    enter -- instead of a 0 that would read as a neutral system.
    """
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(str(smi or ''), sanitize=False)
    except Exception:  # noqa: BLE001 - no RDKit, or a string the parser rejects
        return None
    if mol is None:
        return None
    # Imported lazily: guppy_sampling pulls the ORCA runtime, which the
    # dashboard should not load just to show the tab.
    from delfin.guppy_sampling import _derive_charge_from_smiles
    return _derive_charge_from_smiles(smi)


def _needs_smiles_charge(control_content, extras):
    """Return True if charge should be auto-extracted from SMILES.

    Triggers when:
    - extras['charge'] is empty or '[CHARGE]'
    - charge is not in extras AND CONTROL.txt has no charge, charge=, or charge=[CHARGE]
    """
    charge_extra = extras.get('charge', None)
    if charge_extra is not None:
        v = charge_extra.strip()
        return not v or v == '[CHARGE]'
    m = re.search(r'(?m)^charge\s*=\s*(.*)$', control_content, re.IGNORECASE)
    if not m:
        return True
    val = m.group(1).strip()
    return not val or val == '[CHARGE]'


def create_tab(ctx):
    """Create the Submit Job tab.

    Returns ``(tab_widget, refs_dict)``.
    """
    SUBMIT_MOL_HEIGHT = 650
    main_io_loop = getattr(getattr(get_ipython(), 'kernel', None), 'io_loop', None)

    # -- widgets --------------------------------------------------------
    job_name_widget = widgets.Text(
        value='', placeholder='e.g. Fe_Complex_Ox',
        description='Job Name:', layout=COMMON_LAYOUT, style=COMMON_STYLE,
    )

    job_type_widget, custom_time_widget = create_time_limit_widgets()

    coords_help = widgets.Label('Input: XYZ coordinates (header auto-removed) or SMILES string')
    coords_widget = widgets.Textarea(
        value='',
        placeholder=(
            'Paste XYZ coordinates or SMILES:\n\n'
            'XYZ example:\n42\nComment\nFe  0.0  0.0  0.0\nC   1.5  0.0  0.0\n\n'
            'SMILES example:\nCCO or c1ccccc1'
        ),
        layout=widgets.Layout(width='100%', height='200px', box_sizing='border-box',
                              overflow='hidden', min_width='0px'),
        style=COMMON_STYLE,
    )

    button_spacer = widgets.Label(value='', layout=widgets.Layout(height='10px'))

    # Draw the structure instead of typing it.  Ketcher is a browser
    # application of thirty-odd megabytes, so it is fetched when it is first

    smiles_batch_widget = widgets.Textarea(
        value='',
        placeholder=(
            "name;SMILES;key=value;...\n"
            "Ni_1;[Ni];charge=2;solvent=water\n"
            "Co_1;[Co];charge=3\n"
            "\n"
            "name1;source=20/build_complex.xyz;key=value;\n"
            "C  0.0  0.0  0.0\n"
            "H  0.0  0.0  1.0\n"
            "*\n"
            "name2;charge=1;\n"
            "XYZ\n"
            "C  0.0  0.0  0.0\n"
            "*"
        ),
        layout=widgets.Layout(width='100%', height='220px', box_sizing='border-box',
                              overflow='hidden', min_width='0px'),
        style=COMMON_STYLE,
    )

    smiles_batch_output = output_guard.guarded_output()

    smiles_prev_button = widgets.Button(
        description='\u25c0', button_style='info',
        layout=widgets.Layout(width='35px'),
    )
    smiles_next_button = widgets.Button(
        description='\u25b6', button_style='info',
        layout=widgets.Layout(width='35px'),
    )
    smiles_preview_label = widgets.HTML(
        value='<span style="font-size:12px;">0 / 0</span>',
        layout=widgets.Layout(width='50px', margin='0 2px'),
    )

    control_help = widgets.Label('CONTROL.txt - edit parameters as needed')
    control_widget = widgets.Textarea(
        # input_file, NAME, SMILES come from the input; PAL and maxcore from
        # the resource form above SUBMIT (submit_form.KEYS_THE_TAB_FILLS).
        value=_submit_form.control_for_the_field(ctx.default_control),
        layout=widgets.Layout(width='100%', height='500px', box_sizing='border-box',
                              overflow='hidden', min_width='0px'),
        style=COMMON_STYLE,
    )
    control_widget.add_class('delfin-nospell')
    disable_spellcheck(ctx)

    # The GOAT method is a CONTROL key (global_opt_method=, global_opt_mlip_model=);
    # the tab no longer mirrors it in a selector of its own. One line under the
    # CONTROL says only what needs doing: a tool the CONTROL names that is not
    # installed, or a method value the tab cannot read.
    goat_method_status = widgets.HTML(value='', layout=widgets.Layout(width='100%'))

    submit_button = widgets.Button(
        description='SUBMIT JOB', button_style='primary',
        layout=widgets.Layout(width='150px'),
    )
    validate_button = widgets.Button(
        description='VALIDATE CONTROL', button_style='warning',
        layout=widgets.Layout(width='150px'),
    )

    output_area = output_guard.guarded_output()
    # VALIDATE and SUBMIT report in one place, under the two buttons.
    validate_output = output_area
    # What SUBMIT computes -- the frame on screen, frames ticked, or the
    # SMILES they were built from -- and whether the form stays filled after
    # it (user, 21.12.2026: off by default, a submit starts fresh). The plan
    # line is refreshed further down.
    compute_choice = _submit_frames.ComputeChoice(lambda: _on_compute_choice())
    keep_input_checkbox = widgets.Checkbox(
        value=False, description='Keep input after submit', indent=False,
        layout=widgets.Layout(width='auto'),
        tooltip='On: the structure, its frames and the CONTROL stay for the next job. '
                'Off: the form is cleared after a successful submit.')
    new_button = widgets.Button(
        description='New', layout=widgets.Layout(width='70px'),
        tooltip='Clear the form: job name, input, frames and CONTROL back to the start.')
    # Under the CONTROL: checked while it is written (debounced).
    control_check = widgets.HTML(value='')
    # Where the CONTROL's charge came from -- 'charge 0 from the SMILES'.
    # Filled by the tab when the input is a SMILES and the CONTROL has no
    # charge of its own; never a second entry field.
    charge_note = widgets.HTML(value='', layout=widgets.Layout(width='100%'))


    # ── ② the 3D structure: one method, one BUILD ─────────────────────
    build_method = widgets.Dropdown(
        options=[(label, value) for label, value, _b, _c in _submit_form.BUILD_METHODS],
        value='AUTO', description='Method:', style=COMMON_STYLE,
        layout=widgets.Layout(width='340px'),
    )
    build_button = widgets.Button(
        description='BUILD', button_style='info', icon='cube',
        layout=widgets.Layout(width='120px'),
        tooltip='Build the 3D structure from the SMILES (or the drawing) with the '
                'chosen method. The result appears in the preview.',
    )
    #: Offered on a login node for the metal-complex constructors: the job
    #: builds the SMILES itself with the same tool (CONTROL smiles_converter).
    cluster_hint = widgets.HTML(value='')
    build_in_job_button = widgets.Button(
        description='Build it in the job', button_style='',
        layout=widgets.Layout(width='170px'),
        tooltip='Set smiles_converter in the CONTROL to this method: the submitted '
                'job builds the SMILES itself on the cluster.',
    )
    cluster_row = widgets.HBox(
        [cluster_hint, build_in_job_button],
        layout=widgets.Layout(gap='8px', align_items='center', display='none'),
    )

    # ── ④ the run: what, with how much ────────────────────────────────
    calculation_widget = widgets.Dropdown(
        options=list(_submit_form.CALCULATIONS), value='delfin',
        description='Calculation:', style=COMMON_STYLE,
        layout=widgets.Layout(width='380px'),
    )
    # Fukui: input (SMILES or XYZ) is the shared input box; method, basis,
    # dispersion and solvation come from the CONTROL; pre-optimisation follows
    # the input (SMILES yes, XYZ no).
    fukui_skip_cubes = widgets.Checkbox(
        value=False, description='Skip cube generation',
        style=COMMON_STYLE, layout=widgets.Layout(width='240px', display='none'),
    )
    _default_pal, _default_maxcore, _default_time = _submit_form.RESOURCE_DEFAULTS['delfin']
    pal_widget = widgets.BoundedIntText(
        value=_default_pal, min=1, max=4096, description='PAL:', style=COMMON_STYLE,
        layout=widgets.Layout(width='150px'),
        tooltip='Cores for the job (CONTROL PAL).',
    )
    maxcore_widget = widgets.BoundedIntText(
        value=_default_maxcore, min=1, max=10_000_000, description='MaxCore (MB):',
        style=COMMON_STYLE, layout=widgets.Layout(width='210px'),
        tooltip='Memory per core in MB (CONTROL maxcore).',
    )
    resource_note = widgets.HTML(value='')

    # -- state ----------------------------------------------------------
    state = {
        # Which room the editor is standing in, for a bug report written from
        # it: the same gesture behaves differently over a tab that keeps one
        # structure and a tab that keeps named blocks of them, so a report
        # that did not say which is a report that has to be guessed at.
        'editor_host': 'Submit',
        'converted_xyz_cache': {'smiles': None, 'xyz': None},
        'current_xyz_for_copy': {'content': None},
        'smiles_preview_index': 0,
        'isomers': [],
        'isomer_index': 0,
        'smiles_task_id': 0,
        'batch_preview_task_id': 0,
        'batch_preview_timer': None,
        'batch_preview_cache': {},
        'smiles_busy': False,
        'batch_preview_busy': False,
        'manip_inflight': False,
        'manip_bootstrap_done': False,
    }

    # -- handlers -------------------------------------------------------
    def _set_buttons_disabled(buttons, disabled):
        for button in buttons:
            button.disabled = disabled

    def _set_batch_preview_busy(is_busy):
        state['batch_preview_busy'] = bool(is_busy)
        _set_buttons_disabled([smiles_prev_button, smiles_next_button], is_busy)
        ctx.set_busy(state['smiles_busy'] or state['batch_preview_busy'])

    def _cancel_batch_preview_timer():
        timer = state.get('batch_preview_timer')
        if timer is not None:
            timer.cancel()
            state['batch_preview_timer'] = None

    def _schedule_ui_update(func, *args, **kwargs):
        if main_io_loop is not None:
            main_io_loop.add_callback(lambda: func(*args, **kwargs))
            return
        func(*args, **kwargs)
    # The structure editor: the viewer, its toolbar and everything that acts
    # on the structure. It is one part rather than this tab's own so that a
    # second tab can have the same editor over its own coordinates -- the ORCA
    # Builder over the block it is showing, and later the TURBOMOLE one.
    # Draw / Text beside the input label drives the drawing editor here.
    state['draw_by_toggle'] = True
    _editor = _structure_editor.build(
        ctx,
        state=state,
        coords_widget=coords_widget,
        viewer_height=SUBMIT_MOL_HEIGHT,
        schedule_ui_update=_schedule_ui_update,
        # Defined further down, so they are looked up when they are called.
        update_view=lambda *a, **k: update_molecule_view(*a, **k),
        get_smiles_charge=lambda *a, **k: _get_smiles_charge(*a, **k),
        set_buttons_disabled=lambda *a, **k: _set_buttons_disabled(*a, **k),
        # Told of every new frame list (a BUILD, Optimise all) so the Compute
        # row follows it even when the first frame's text is unchanged; false
        # leaves the frames to the editor's own stepper, as before.
        offer_structures=lambda _isomers, _quick: _sync_the_frames() or False,
    )
    mol_status = _editor.mol_status
    mol_status_fs = _editor.mol_status_fs
    mol_output = _editor.mol_output
    submit_scope_id = _editor.submit_scope_id
    submit_manip_toolbar = _editor.submit_manip_toolbar
    submit_ff_notes = _editor.submit_ff_notes
    submit_scan_plot = _editor.submit_scan_plot
    submit_labels_btn = _editor.submit_labels_btn
    submit_label_size = _editor.submit_label_size
    _set_mol_status = _editor._set_mol_status
    _clear_mol_status = _editor._clear_mol_status
    _set_manip_toolbar_enabled = _editor._set_manip_toolbar_enabled
    _ensure_manip_bootstrap = _editor._ensure_manip_bootstrap
    _run_manip_js = _editor._run_manip_js
    _remember = _editor._remember
    _push_hand_bonds = _editor._push_hand_bonds
    _refresh_constraints = _editor._refresh_constraints
    convert_smiles_button = _editor.convert_smiles_button
    convert_smiles_quick_button = _editor.convert_smiles_quick_button
    convert_smiles_uff_button = _editor.convert_smiles_uff_button
    manta_button = _editor.manta_button
    auto_button = _editor.auto_button
    best_button = _editor.best_button
    architector_button = _editor.architector_button
    molsimplify_button = _editor.molsimplify_button
    mace_button = _editor.mace_button
    rxembed_button = _editor.rxembed_button
    molassembler_button = _editor.molassembler_button
    metallogen_button = _editor.metallogen_button
    mecobi_button = _editor.mecobi_button
    xyz_copy_btn = _editor.xyz_copy_btn
    xyz_copy_status = _editor.xyz_copy_status
    isomer_nav_row = _editor.isomer_nav_row
    _clear_mol_output = _editor._clear_mol_output
    _replace_mol_output_text = _editor._replace_mol_output_text
    _replace_mol_output_view = _editor._replace_mol_output_view
    _show_mol_busy = _editor._show_mol_busy
    _set_smiles_conversion_busy = _editor._set_smiles_conversion_busy
    _show_isomer_at_index = _editor._show_isomer_at_index
    _clean_xyz_block = _editor._clean_xyz_block
    _apply_smiles_conversion_result = _editor._apply_smiles_conversion_result
    _build_mol_output_bundle = _editor._build_mol_output_bundle
    submit_draw_open_btn = _editor.submit_draw_open_btn
    submit_draw_get_btn = _editor.submit_draw_get_btn
    submit_draw_update_btn = _editor.submit_draw_update_btn
    submit_draw_frame = _editor.submit_draw_frame
    submit_draw_sync = _editor.submit_draw_sync
    submit_draw_tools = _editor.submit_draw_tools
    # Draw / Text beside the input label opens and reads the editor; the
    # DRAW toggle stays in the page (the scroll hold finds the pane by it)
    # but out of sight.
    submit_draw_open_btn.layout.display = 'none'


    def _apply_batch_preview_result(task_id, entry, preview_payload):
        if task_id != state['batch_preview_task_id']:
            return
        _set_batch_preview_busy(False)
        _render_batch_preview(entry, preview_payload)

    def _keep_the_edit_in_its_frame():
        """An edit of the frame on screen, kept in its place in the frame list.

        The viewer writes every edit through the box with one of two flags
        raised (manip_inflight for a drag or a played optimisation,
        structure_edit_inflight for the rest); Reset writes the structure as
        it was loaded. Either way it is still frame k, so frame k becomes
        this geometry: stepping away and back shows it, and SUBMIT sends it
        (user, 21.12.2026). True when the write was such an edit.
        """
        isomers = state.get('isomers') or []
        if not isomers:
            return False
        raw = coords_widget.value.strip()
        is_edit = bool(state.get('manip_inflight') or state.get('structure_edit_inflight'))
        back_to_start = (not is_edit and bool(raw)
                         and raw == str(state.get('pristine_coords') or '').strip())
        if not (is_edit or back_to_start):
            return False
        rows = _gfn.atom_lines(raw)
        if not rows:
            return False
        index = int(state.get('isomer_index', 0)) % len(isomers)
        _submit_frames.keep_in_frame(isomers, index, rows,
                                     mark=True if is_edit else None)
        _editor._show_isomer_label(index)
        return True

    def update_molecule_view(change=None):
        # The editor has put a structure in the box that is already on screen
        # -- an isomer it stepped to, a conversion it just took. Drawing it
        # again would throw the camera away and re-perceive its bonds.
        if state.get('editor_quiet'):
            return
        # Every edit the viewer makes lands here -- a drag, an optimisation,
        # a bond, Undo -- so this is where it goes back into its frame.
        frame_edit = _keep_the_edit_in_its_frame()
        if state.get('manip_inflight'):
            # Change originated from JS-side atom manipulation: the 3Dmol viewer
            # has already reflected the new coordinates. Update state/copy only.
            raw = coords_widget.value.strip()
            if raw:
                cleaned_data, input_type = _input_processing().clean_input_data(raw)
                if input_type != 'smiles':
                    lines = [l for l in cleaned_data.split('\n') if l.strip()]
                    xyz_data = (
                        f'{len(lines)}\nEdited in DELFIN viewer\n{cleaned_data}'
                    )
                    state['current_xyz_for_copy'] = {'content': xyz_data}
                    xyz_copy_btn.disabled = False
                    xyz_copy_status.value = (
                        '<span style="color:#388e3c;">XYZ ready to copy</span>'
                    )
            state['manip_inflight'] = False
            return
        # A genuinely new structure invalidates the remembered bonding. The
        # element sequence alone cannot tell two constitutional isomers apart,
        # and this is the path every real change comes through -- a paste, a
        # conversion, an isomer step, an optimisation result. Drags do not
        # reach here: they take the manip_inflight branch above, which is
        # exactly what keeps a dragged double bond a double bond.
        state['perceived'] = None
        state['perceived_for'] = None
        # Every constraint names atoms by index, which says nothing about a
        # different molecule. An edit is not a different molecule though: it
        # renumbers the one being worked on, and _apply_structure carries
        # everything across that itself, so none of this may be thrown away
        # underneath it.
        if not state.get('structure_edit_inflight'):
            # A structure the editor has not seen: it starts on this one the
            # way it starts on any other.
            _editor.reset_controls()
            state['constraints'] = []
            # A scan armed on one molecule names atoms the next one may not
            # have.  Left armed it threw on the first click after loading a
            # smaller structure, and run it walked a coordinate that was not
            # there at all -- reported as a completed scan, because the run
            # reads only whether xtb answered.
            state['scan_legs'] = []
            state['bond_edits'] = {}
            state['hand_bonds'] = {}
            state['hyb_overrides'] = {}
            state['structure_undo'] = []
            # A different molecule starts a different history, and its first
            # entry is the structure as it arrived -- which is what Reset goes
            # back to and what Undo stops at.
            state['history'] = []
            state['history_seed_pending'] = True
            state['poly_applied'] = None
            state['poly_metal'] = None
            state['poly_assignment'] = None
            # What Reset goes back to.  This is the one moment a structure is
            # the one that arrived rather than one the viewer has been working
            # on, so it is the only place worth remembering.
            state['pristine_coords'] = coords_widget.value
        state['smiles_task_id'] += 1
        _set_smiles_conversion_busy(False)
        # A structure of the user's own (a paste, a new SMILES) ends the frame
        # list; an edit of the frame on screen is still one of its frames.
        if not frame_edit:
            state['isomers'] = []
            state['isomer_index'] = 0
            isomer_nav_row.layout.display = 'none'
        raw_input = coords_widget.value.strip()

        if not raw_input:
            _replace_mol_output_text('Please enter XYZ coordinates or SMILES.')
            state['converted_xyz_cache'] = {'smiles': None, 'xyz': None}
            state['current_xyz_for_copy'] = {'content': None}
            xyz_copy_btn.disabled = True
            xyz_copy_status.value = ''
            return

        cleaned_data, input_type = _input_processing().clean_input_data(raw_input)

        if input_type == 'smiles':
            state['converted_xyz_cache'] = {'smiles': None, 'xyz': None}
            state['current_xyz_for_copy'] = {'content': None}
            xyz_copy_btn.disabled = True
            xyz_copy_status.value = ''
            _replace_mol_output_text(
                'SMILES detected. Choose a method and press BUILD (step 2), or submit the SMILES as it is.'
            )
            return

        if not frame_edit:
            # Still built from the same SMILES when it is one of its frames.
            state['converted_xyz_cache'] = {'smiles': None, 'xyz': None}
        coords = cleaned_data
        lines = [l for l in coords.split('\n') if l.strip()]
        num_atoms = len(lines)
        xyz_data = f'{num_atoms}\nGenerated by widget\n{coords}'
        state['current_xyz_for_copy'] = {'content': xyz_data}
        xyz_copy_btn.disabled = False
        xyz_copy_status.value = '<span style="color:#388e3c;">XYZ ready to copy</span>'
        _replace_mol_output_view(xyz_data)

    def handle_fukui_submit(pal_value, maxcore_value, time_limit_value):
        """Submit a Fukui-indices job (3 ORCA SPs) via local or SLURM backend.

        Reads:
          - Input geometry from ``coords_widget`` (SMILES or XYZ, same field
            the rest of the submit tab uses).
          - ORCA method / basis / dispersion / solvation / metal-basis from
            ``control_widget`` (the dashboard's CONTROL.txt textarea).
          - PAL, MaxCore and the time limit from the run's resource form.
        """
        with output_area:
            clear_output()
            job_name = job_name_widget.value.strip()
            raw_input_value = str(coords_widget.value or '').strip()
            control_text = str(control_widget.value or '').strip()
            time_limit_value = str(time_limit_value or '').strip() or '04:00:00'
            pal_value = int(pal_value or 0)
            maxcore_value = int(maxcore_value or 0)
            skip_cubes_value = bool(fukui_skip_cubes.value)

            if not job_name:
                print('Error: Job name is required!')
                return
            if not raw_input_value:
                print('Error: Paste a SMILES or XYZ block in the Input field (top of the tab).')
                return
            if pal_value <= 0:
                print('Error: Fukui PAL must be > 0.')
                return
            if maxcore_value <= 0:
                print('Error: Fukui MaxCore must be > 0.')
                return
            try:
                parse_time_to_seconds(time_limit_value)
            except Exception:
                print('Error: Fukui Time Limit must use HH:MM:SS, e.g. 04:00:00.')
                return

            # CONTROL.txt is the canonical source for charge / multiplicity /
            # functional / basis / dispersion / solvation / metal_basisset
            # — run the standard DELFIN validator before submitting so
            # the user sees the missing-key list in the dashboard instead
            # of a cryptic ORCA "INPUT ERROR" later.
            if not control_text:
                print(
                    'Error: CONTROL.txt is empty. Paste a CONTROL.txt block in '
                    'the field below the SMILES/XYZ input — Fukui needs charge, '
                    'functional, basis, dispersion, solvation etc. set there.'
                )
                return
            control_errors = validate_control_text(
                control_text, converts_smiles=_input_is_a_smiles(raw_input_value),
            )
            if control_errors:
                print('Error: CONTROL.txt is missing or invalid for Fukui submission:')
                for err in control_errors:
                    print(f'  • {err}')
                print(
                    '\nFix the values above (e.g. replace [SOLVENT] / [METAL] '
                    'placeholders with real values) and submit again.'
                )
                return

            safe_job_name = ''.join(c for c in job_name if c.isalnum() or c in ('_', '-'))
            if not safe_job_name:
                print('Error: Job name contains only invalid characters!')
                return

            cleaned_data, input_type = _input_processing().clean_input_data(raw_input_value)

            job_dir = ctx.calc_dir / safe_job_name
            try:
                job_dir.mkdir(parents=True, exist_ok=True)

                # DELFIN convention: start structure ALWAYS lives in
                # ``input.txt`` (SMILES line or XYZ block). The CLI then
                # calls ``normalize_input_file`` to produce start.txt and
                # invokes the canonical bang-line builder, exactly like
                # the classic pipeline does.
                if input_type == 'smiles':
                    (job_dir / 'input.txt').write_text(cleaned_data + '\n', encoding='utf-8')
                elif input_type == 'xyz':
                    (job_dir / 'input.txt').write_text(cleaned_data + '\n', encoding='utf-8')
                else:
                    print(f'Error: Could not classify input as SMILES or XYZ: {input_type}')
                    return

                # Pre-OPT auto-decided: SMILES inputs need optimisation,
                # XYZ inputs are assumed to be already optimised (either
                # by the user or via the QUICK CONVERT SMILES button which
                # left an XYZ in the field).
                pre_opt_value = (input_type == 'smiles')

                # CONTROL.txt drives functional / basis / dispersion /
                # solvation / metal_basisset / RI / relativity through
                # the canonical _build_bang_line path. Persisting it in
                # job_dir matches how every other DELFIN workflow runs.
                if control_text:
                    (job_dir / 'CONTROL.txt').write_text(
                        _submit_form.with_resources(control_text, pal_value, maxcore_value)
                        .rstrip() + '\n', encoding='utf-8')

                (job_dir / 'fukui_settings.json').write_text(
                    json.dumps(
                        {
                            'mode': 'fukui',
                            'input_type': input_type,
                            'pre_opt': pre_opt_value,
                            'skip_cubes': skip_cubes_value,
                            'pal': pal_value,
                            'maxcore': maxcore_value,
                            'time_limit': time_limit_value,
                        },
                        indent=2,
                    ),
                    encoding='utf-8',
                )

                # The CLI auto-detects input.txt + CONTROL.txt in the
                # job_dir, so no explicit --input is needed here.
                fukui_env = {
                    'DELFIN_FUKUI_PRE_OPT': '1' if pre_opt_value else '0',
                    'DELFIN_FUKUI_SKIP_CUBES': '1' if skip_cubes_value else '0',
                }

                result = ctx.backend.submit_delfin(
                    job_dir=job_dir,
                    job_name=safe_job_name,
                    mode='fukui',
                    time_limit=time_limit_value,
                    pal=pal_value,
                    maxcore=maxcore_value,
                    extra_env=fukui_env,
                )
            except Exception as exc:
                print(f'Failed to submit Fukui job: {exc}')
                return

            if result.returncode == 0:
                stdout = (result.stdout or '').strip()
                job_id = stdout.split()[-1] if stdout else '(unknown)'
                try:  # auto-watch (no-op unless job monitoring enabled)
                    from delfin.agent.job_monitor import auto_watch_if_enabled
                    auto_watch_if_enabled(job_id)
                except Exception:
                    pass
                print(f'Submitted Fukui job {safe_job_name} (ID: {job_id})')
                print(f'  Input type: {input_type}')
                print(f'  Pre-OPT:    {"yes" if pre_opt_value else "no"}')
                print(f'  PAL:        {pal_value}')
                print(f'  MaxCore:    {maxcore_value}')
                print(f'  Time Limit: {time_limit_value}')
                print('')
                print('Check status in Job Status tab.')
                # Clear input fields so the next submit starts fresh.
                # CONTROL.txt and the resource form stay as user preferences.
                job_name_widget.value = ''
                coords_widget.value = ''
            else:
                print(f'Submit failed: {result.stderr or result.stdout}')

    def _batch_token_looks_like_source(token):
        token = str(token or '').strip()
        if not token:
            return False
        token_lower = token.lower()
        return (
            token_lower.endswith('.xyz')
            or token.startswith('/')
            or token.startswith('./')
            or token.startswith('../')
            or token.startswith('~/')
            or bool(re.match(r'^[A-Za-z]:[\\/]', token))
        )

    def _set_control_value(control_content, key, value):
        return set_control_value(control_content, key, value)

    def _set_control_smiles(control_content, smiles):
        return _set_control_value(control_content, 'SMILES', smiles)

    def _input_is_a_smiles(raw_input):
        """Whether the tab's own input box holds a SMILES rather than an XYZ block.

        The core validator cannot see it — the box is only written into
        CONTROL.txt further down, after validation — so the tab answers for it.
        """
        raw_input = str(raw_input or '').strip()
        if not raw_input:
            return False
        try:
            cleaned_data, input_type = _input_processing().clean_input_data(raw_input)
        except Exception:  # noqa: BLE001
            return False
        return input_type == 'smiles' and bool(cleaned_data.strip())

    def _keep_the_drawing(job_dir, smiles):
        """Put the drawing beside the job it was drawn for.

        A CONTROL.txt says what was asked and an input.txt says of what; a
        structure that was drawn rather than typed has a third thing to say,
        and until now it was said only inside a browser frame that is emptied
        by the next page load.  It lands as ``drawing.ket`` in the job folder,
        which is where the Calculations tab already offers to open it.

        Only when it *is* the drawing being submitted.  The editor remembers
        the SMILES its drawing produced, so a job set up an hour later from a
        typed SMILES does not end up carrying an unrelated picture.
        """
        drawn = state.get('drawn') or {}
        body = str(drawn.get('ket') or '')
        if not body.strip() or not drawn.get('smiles'):
            return
        if not smiles or str(drawn['smiles']).strip() != str(smiles).strip():
            return
        try:
            (job_dir / 'drawing.ket').write_text(body, encoding='utf-8')
        except OSError:
            pass

    def _prepare_delfin_submit_input(raw_input, cache):
        """Return the exact payload DELFIN should receive in input.txt.

        Any XYZ visible in the textarea (preview isomer, manual paste, or
        Manipulate-edited geometry) is submitted verbatim. The cached SMILES
        from a previous conversion is still returned so CONTROL.txt can be
        annotated with it for charge auto-fill, but input.txt carries the
        XYZ coordinates the user is actually looking at.
        """
        input_content, input_type = _input_processing().clean_input_data(raw_input)
        cached_smiles = str((cache or {}).get('smiles') or '').strip() or None

        if input_type == 'smiles':
            submit_smiles = input_content.strip()
            return submit_smiles + '\n', 'smiles', submit_smiles

        return input_content, input_type, cached_smiles

    def parse_batch_entries():
        """Parse mixed SMILES/XYZ batch textarea.

        Supported formats:
        1) SMILES line:
           Name;SMILES;key=value;...
        2) XYZ block:
           Name;source=20/build_complex.xyz;key=value;...
           XYZ
           <coordinates ...>    # with or without XYZ header lines
           *
           or short form:
           Name;20/build_complex.xyz;
           <coordinates ...>
           *
        """
        entries = []
        errors = []
        lines = smiles_batch_widget.value.splitlines()
        i = 0
        while i < len(lines):
            raw_line = lines[i]
            line_no = i + 1
            line = raw_line.strip()
            i += 1
            if not line:
                continue
            if ';' not in line:
                errors.append(f"Line {line_no}: Missing ';' delimiter -> {line}")
                continue

            parts = [p.strip() for p in line.split(';')]
            name = parts[0] if parts else ''
            header_tokens = parts[1:]
            if not name:
                errors.append(f'Line {line_no}: Missing name -> {line}')
                continue

            extras = {}
            source_path = ''
            header_free_tokens = []
            force_xyz = False
            for token in header_tokens:
                if not token:
                    continue
                if '=' in token:
                    # Distinguish key=value pairs from SMILES containing '='.
                    # Use RDKit: if the whole token parses as a molecule it is
                    # SMILES, not a key=value pair.
                    _is_smi = False
                    try:
                        from rdkit import Chem
                        _mol = Chem.MolFromSmiles(token, sanitize=False)
                        _is_smi = _mol is not None and _mol.GetNumAtoms() > 0
                    except Exception:
                        _is_smi = False
                    if not _is_smi:
                        key, value = token.split('=', 1)
                        key = key.strip()
                        value = value.strip()
                        if key in {'source', 'path', 'origin'}:
                            source_path = value
                            force_xyz = True
                            continue
                        extras[key] = value
                        continue
                if token.upper() == 'XYZ':
                    force_xyz = True
                    continue
                header_free_tokens.append(token)

            # --- Lookahead: does a *-terminated XYZ block follow? ---
            has_xyz_block = False
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().upper() == 'XYZ':
                j += 1
            while j < len(lines):
                sj = lines[j].strip()
                if sj == '*':
                    has_xyz_block = True
                    break
                if ';' in sj:          # next header line → no block
                    break
                j += 1

            is_xyz = has_xyz_block or force_xyz

            # --- Resolve free tokens based on mode ---
            smiles_payload = None
            if header_free_tokens:
                if is_xyz:
                    # Pick the first source-path-looking token if we don't
                    # have one yet; silently ignore the rest.
                    if not source_path:
                        for ft in header_free_tokens:
                            if _batch_token_looks_like_source(ft):
                                source_path = ft
                                break
                else:
                    smiles_payload = header_free_tokens[0]

            # --- SMILES mode ---
            if not is_xyz:
                if not smiles_payload:
                    errors.append(f"Line {line_no}: No SMILES or XYZ coordinates for '{name}'")
                    continue
                entries.append({
                    'line_no': line_no,
                    'name': name,
                    'input_kind': 'smiles',
                    'input_raw': smiles_payload,
                    'input_content': None,
                    'extras': extras,
                    'source_path': '',
                    'header_raw': raw_line.rstrip(),
                })
                continue

            # --- XYZ mode: read optional marker + block until "*" ---
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].strip().upper() == 'XYZ':
                i += 1

            xyz_lines = []
            if has_xyz_block:
                while i < len(lines):
                    if lines[i].strip() == '*':
                        i += 1
                        break
                    xyz_lines.append(lines[i].rstrip())
                    i += 1

            xyz_raw = '\n'.join(xyz_lines).strip()
            xyz_content = _clean_xyz_block(xyz_raw) if xyz_raw else ''

            if not xyz_content and not source_path:
                errors.append(f"Line {line_no}: XYZ block for '{name}' is empty and no source path given")
                continue

            entries.append({
                'line_no': line_no,
                'name': name,
                'input_kind': 'xyz',
                'input_raw': xyz_raw,
                'input_content': xyz_content,
                'extras': extras,
                'source_path': source_path,
                'header_raw': raw_line.rstrip(),
            })
        return entries, errors

    def get_smiles_list_entries():
        entries, _errors = parse_batch_entries()
        return entries

    def batch_has_smiles_entries():
        return any(entry.get('input_kind') == 'smiles' for entry in get_smiles_list_entries())

    def update_smiles_preview_label():
        entries = get_smiles_list_entries()
        total = len(entries)
        if total == 0:
            smiles_preview_label.value = '<span style="font-size:12px;">0 / 0</span>'
        else:
            current = state['smiles_preview_index'] + 1
            smiles_preview_label.value = f'<span style="font-size:12px;">{current} / {total}</span>'

    def _batch_preview_key(entry):
        return (
            entry.get('input_kind'),
            entry.get('name'),
            entry.get('input_raw'),
            entry.get('input_content'),
            tuple(sorted((entry.get('extras') or {}).items())),
            str(entry.get('source_path') or ''),
        )

    def _render_batch_preview(entry, preview_payload):
        name = entry['name']
        extras = entry['extras']
        input_kind = entry['input_kind']
        source_path = str(entry.get('source_path') or '').strip()
        xyz_data = preview_payload.get('xyz_data')
        error = preview_payload.get('error')
        method = preview_payload.get('method')

        if error:
            lines = [f'Preview: {name}']
            if input_kind == 'smiles':
                lines.append(f"SMILES: {entry['input_raw']}")
            elif source_path:
                lines.append(f'Source: {source_path}')
            if extras:
                lines.append(f'Options: {extras}')
            lines.append(f'Error: {error}')
            _replace_mol_output_text(*lines)
            return

        lines = []
        if input_kind == 'smiles':
            lines.append(f'Preview: {name} ({method})')
            lines.append(f"SMILES: {entry['input_raw']}")
        else:
            lines.append(f'Preview: {name} (XYZ)')
            if source_path:
                lines.append(f'Source: {source_path}')
        if extras:
            lines.append(f'Options: {extras}')
        _set_mol_status(*lines)
        mol_output.outputs = _build_mol_output_bundle(xyz_data)

    def preview_smiles_at_index(index, *, delay=0.0):
        entries = get_smiles_list_entries()
        if not entries:
            _cancel_batch_preview_timer()
            state['batch_preview_task_id'] += 1
            _set_batch_preview_busy(False)
            update_smiles_preview_label()
            _replace_mol_output_text('No valid batch entries.')
            return
        if index < 0:
            index = 0
        if index >= len(entries):
            index = len(entries) - 1

        state['smiles_preview_index'] = index
        update_smiles_preview_label()
        entry = entries[index]
        state['batch_preview_task_id'] += 1
        task_id = state['batch_preview_task_id']
        _cancel_batch_preview_timer()
        _set_batch_preview_busy(True)

        status_lines = [f'Preview: {entry["name"]} [{entry["input_kind"].upper()}]']
        if entry['input_kind'] == 'smiles':
            status_lines.append(f"SMILES: {entry['input_raw']}")
        else:
            status_lines.append('XYZ coordinates')
            source_path = str(entry.get('source_path') or '').strip()
            if source_path:
                status_lines.append(f'Source: {source_path}')
        if entry['extras']:
            status_lines.append(f'Options: {entry["extras"]}')
        status_lines.append('Converting...')
        _clear_mol_output()
        _set_mol_status(*status_lines, spinner=True)

        def _worker():
            preview_key = _batch_preview_key(entry)
            preview_payload = state['batch_preview_cache'].get(preview_key)
            if preview_payload is None:
                try:
                    if entry['input_kind'] == 'smiles':
                        smi = entry['input_raw']
                        xyz_string, num_atoms, method, error = _input_processing().smiles_to_xyz_quick(smi)
                        if error:
                            preview_payload = {'error': error}
                        else:
                            preview_payload = {
                                'xyz_data': f'{num_atoms}\nPreview: {entry["name"]}\n{xyz_string}',
                                'method': method,
                            }
                    else:
                        xyz_coords = entry['input_content']
                        coord_lines = [ln for ln in xyz_coords.splitlines() if ln.strip()]
                        if not coord_lines:
                            preview_payload = {'error': 'Empty XYZ coordinates'}
                        else:
                            num_atoms = len(coord_lines)
                            preview_payload = {
                                'xyz_data': f'{num_atoms}\nPreview: {entry["name"]}\n{xyz_coords}',
                                'method': 'XYZ',
                            }
                except Exception as exc:
                    preview_payload = {'error': str(exc)}
                state['batch_preview_cache'][preview_key] = preview_payload

            _schedule_ui_update(_apply_batch_preview_result, task_id, entry, preview_payload)

        def _launch_worker():
            state['batch_preview_timer'] = None
            threading.Thread(target=_worker, daemon=True).start()

        if delay > 0:
            timer = threading.Timer(delay, _launch_worker)
            timer.daemon = True
            state['batch_preview_timer'] = timer
            timer.start()
        else:
            _launch_worker()

    def handle_smiles_prev(button):
        entries = get_smiles_list_entries()
        if not entries:
            _replace_mol_output_text('No valid batch entries.')
            return
        new_index = state['smiles_preview_index'] - 1
        if new_index < 0:
            new_index = len(entries) - 1
        preview_smiles_at_index(new_index)

    def handle_smiles_next(button):
        entries = get_smiles_list_entries()
        if not entries:
            _replace_mol_output_text('No valid batch entries.')
            return
        new_index = state['smiles_preview_index'] + 1
        if new_index >= len(entries):
            new_index = 0
        preview_smiles_at_index(new_index)

    def resolve_co2_submit_mode(control_content: str):
        """Return (mode, species_delta) derived from optional CONTROL CO2 keys."""
        try:
            parsed = parse_control_text(control_content, keep_steps_literal=True)
        except Exception:
            return 'delfin', None

        raw_flag = parsed.get('co2_coordination', 'off')
        flag = str(raw_flag).strip().lower()
        if flag not in {'on', 'yes', 'true', '1'}:
            return 'delfin', None

        raw_delta = parsed.get('co2_species_delta', 0)
        try:
            delta = int(raw_delta)
        except Exception:
            delta = 0
        return 'delfin-co2-chain', delta

    def _submit_batch(control_content_base, pal, maxcore, time_limit, *, what=''):
        """Every entry of the batch list as a job of its own (output_area).

        *control_content_base* is the CONTROL as it is submitted -- already
        validated by the caller, already the bare global optimisation when
        that is the run; each entry's own key=value pairs go on top of it,
        and the resource form's PAL and maxcore into it.
        """
        with output_area:
            job_prefix = job_name_widget.value.strip()
            if not job_prefix:
                print('Error: Job name cannot be empty (it is the prefix of every batch job)!')
                return

            entries, parse_errors = parse_batch_entries()
            for err in parse_errors:
                print(err)
            if not entries:
                print('Error: No valid batch entries.')
                return

            any_success = False
            for entry in entries:
                line_no = entry.get('line_no', '?')
                name_raw = entry.get('name', '').strip()
                extras = dict(entry.get('extras', {}))
                input_kind = entry.get('input_kind', 'smiles')
                source_path = str(entry.get('source_path') or '').strip()
                safe_name = ''.join(c for c in name_raw if c.isalnum() or c in ('_', '-'))
                if not safe_name:
                    print(f'Line {line_no}: Invalid name -> {name_raw}')
                    continue

                full_job_name = f'{job_prefix}_{safe_name}'
                safe_job_name = ''.join(c for c in full_job_name if c.isalnum() or c in ('_', '-'))
                if not safe_job_name:
                    print(f'Line {line_no}: Invalid job name -> {full_job_name}')
                    continue

                job_dir = ctx.calc_dir / safe_job_name
                job_dir.mkdir(parents=True, exist_ok=True)

                if input_kind == 'smiles':
                    smi = entry.get('input_raw', '').strip()
                    if not smi:
                        print(f'Line {line_no}: Missing SMILES payload for {safe_name}')
                        continue
                    input_content = smi + '\n'
                    control_content = _set_control_smiles(control_content_base, smi)
                else:
                    input_content = (entry.get('input_content') or '').strip()
                    if not input_content:
                        print(f'Line {line_no}: {safe_name} - empty XYZ payload')
                        continue
                    input_content = _clean_xyz_block(input_content)
                    if not input_content:
                        print(f'Line {line_no}: {safe_name} - empty XYZ payload')
                        continue
                    control_content = control_content_base

                # Auto-fill charge from SMILES if needed
                if input_kind == 'smiles' and _needs_smiles_charge(control_content, extras):
                    derived = _get_smiles_charge(smi)
                    if derived is not None:
                        extras['charge'] = str(derived)

                for key, value in extras.items():
                    control_content = _set_control_value(control_content, key, value)

                if source_path:
                    control_content = _set_control_value(control_content, 'source', source_path)

                # The entry may name its own PAL / maxcore (key=value); the
                # form's are the rest's.
                entry_pal, entry_maxcore = _submit_form.resources_in_control(control_content)
                entry_pal = entry_pal if 'PAL' in extras else pal
                entry_maxcore = entry_maxcore if 'maxcore' in extras else maxcore
                control_content = _submit_form.with_resources(
                    control_content, entry_pal, entry_maxcore)

                (job_dir / 'CONTROL.txt').write_text(control_content)
                (job_dir / 'input.txt').write_text(input_content)
                batch_metadata = {
                    'line_no': line_no,
                    'name': safe_name,
                    'input_kind': input_kind,
                    'source': source_path or None,
                    'extras': extras,
                    'header_raw': entry.get('header_raw', ''),
                }
                (job_dir / 'input_metadata.json').write_text(
                    json.dumps(batch_metadata, indent=2),
                    encoding='utf-8',
                )

                mode, co2_delta = resolve_co2_submit_mode(control_content)
                result = ctx.backend.submit_delfin(
                    job_dir=job_dir, job_name=safe_job_name, mode=mode,
                    time_limit=time_limit, pal=entry_pal, maxcore=entry_maxcore,
                    co2_species_delta=co2_delta,
                )

                if result.returncode == 0:
                    any_success = True
                    job_id = result.stdout.strip().split()[-1] if result.stdout.strip() else '(unknown)'
                    try:  # auto-watch (no-op unless job monitoring enabled)
                        from delfin.agent.job_monitor import auto_watch_if_enabled
                        auto_watch_if_enabled(job_id)
                    except Exception:
                        pass
                    if mode == 'delfin-co2-chain':
                        print(
                            f'Submitted {safe_job_name} '
                            f'[{input_kind.upper()}] (ID: {job_id}, CO2 delta: {co2_delta})'
                        )
                    else:
                        print(f'Submitted {safe_job_name} [{what}{input_kind.upper()}] (ID: {job_id})')
                else:
                    print(f'Failed {safe_job_name}: {result.stderr or result.stdout}')

            if any_success:
                print('')
                print('Check status in Job Status tab')
                reset_form()

    def _goat_refresh_from_text(change=None, *, refresh=False):
        """The line under the CONTROL: a tool it names that is not installed,
        or a global_opt_method value the tab cannot read. Empty otherwise."""
        text = control_widget.value or ''
        value, raw = _goat_method.read_method(text)
        if value == _goat_method.UNKNOWN:
            goat_method_status.value = _goat_method.status_html(raw)
            return
        try:
            note = _tool_install.missing_note(text)
        except Exception:  # noqa: BLE001 - a status line never breaks the tab
            note = ''
        goat_method_status.value = (
            f'<span style="color:#8d6e00;">{html.escape(note)}</span>' if note else '')

    def _install_then(handler, output, needed):
        """*handler* once the tools ``needed()`` names are installed.

        A missing converter or MLIP is installed first, its progress shown in
        *output*; a licensed one is not (its licence is the person's to
        accept) and the line says how.
        """
        def run(button):
            try:
                todo = _tool_install.missing(needed())
            except Exception:  # noqa: BLE001 - no check is no reason not to submit
                todo = []
            if not todo:
                handler(button)
                return
            with output:
                clear_output()

            def say(line):
                text = str(line or '').strip()
                if text.startswith('Installing') or '[delfin-install]' in text \
                        or 'error' in text.lower():
                    _schedule_ui_update(_print_into, output, text)

            def work():
                ok, message = _tool_install.ensure(todo, on_line=say)
                _schedule_ui_update(_after_install, ok, message)

            def _after_install(ok, message):
                _goat_refresh_from_text()
                if ok:
                    handler(button)
                else:
                    _print_into(output, message)

            threading.Thread(target=work, daemon=True).start()
        return run

    def _print_into(output, text):
        with output:
            print(text)

    def _set_resources_for(calculation):
        """The form set to what *calculation* asks for when nothing else says
        so; a DELFIN workflow takes PAL and maxcore from its CONTROL where the
        CONTROL states them (a CONTROL written before the form existed)."""
        pal, maxcore, time_text = _submit_form.RESOURCE_DEFAULTS[calculation]
        if calculation == 'delfin':
            stated_pal, stated_maxcore = _submit_form.resources_in_control(control_widget.value)
            pal, maxcore = stated_pal or pal, stated_maxcore or maxcore
        pal_widget.value = pal
        maxcore_widget.value = maxcore
        _set_time_limit(time_text)

    def _set_time_limit(time_text):
        hours, minutes, seconds = (int(x) for x in time_text.split(':'))
        preset = f'{hours}h' if not minutes and not seconds else None
        if preset in job_type_widget.options:
            job_type_widget.value = preset
            return
        custom_time_widget.hours_widget.value = hours
        custom_time_widget.minutes_widget.value = minutes
        custom_time_widget.seconds_widget.value = seconds
        job_type_widget.value = 'Custom'

    def reset_form():
        _cancel_batch_preview_timer()
        job_name_widget.value = ''
        state['suggested_name'] = ''
        coords_widget.value = ''
        smiles_batch_widget.value = ''
        control_widget.value = _submit_form.control_for_the_field(ctx.default_control)
        _set_resources_for(calculation_widget.value)
        state['converted_xyz_cache'] = {'smiles': None, 'xyz': None}
        state['isomers'] = []
        state['isomer_index'] = 0
        state['smiles_task_id'] += 1
        state['batch_preview_task_id'] += 1
        state['batch_preview_cache'] = {}
        _set_smiles_conversion_busy(False)
        _set_batch_preview_busy(False)
        isomer_nav_row.layout.display = 'none'
        _replace_mol_output_text('Please enter XYZ coordinates or SMILES.')
        compute_choice.choose_option(_submit_frames.SHOWN)
        _sync_the_frames()

    def _after_a_submit():
        """Keep input on: the form stays as it is, and only a name the tab
        suggested moves on to a free one so the next SUBMIT does not land in
        the folder just made. Off: cleared, as before."""
        if not keep_input_checkbox.value:
            reset_form()
            return
        if job_name_widget.value.strip() == (state.get('suggested_name') or ''):
            job_name_widget.value = ''
            state['suggested_name'] = ''
            _suggest_name()
        _refresh_the_plan()

    # -- ④ what becomes a job: the frame on screen, frames, or the SMILES --
    def _known_smiles():
        """The SMILES the frames were built from, else the SMILES in the box."""
        cached = str((state.get('converted_xyz_cache') or {}).get('smiles') or '').strip()
        if cached:
            return cached
        raw = coords_widget.value.strip()
        return raw if _input_is_a_smiles(raw) else ''

    def _sync_the_frames(change=None):
        """The Compute row follows the frame list: a new BUILD replaces the
        ticks, an edit relabels its frame, and a choice with nothing to
        choose from is switched off with a tooltip saying why."""
        isomers = state.get('isomers') or []
        # Optimise all hands back every frame at once, as a new list.
        before = state.get('pre_optimize_frames')
        same_frames_optimised = False
        if (before and before is not state.get('frames_run_seen')
                and isomers is not state.get('frames_seen')):
            _submit_frames.mark_what_a_run_changed(
                before.get('isomers') or [], isomers, _gfn.atom_lines)
            # The same frames, optimised: the ticks stay where they were.
            same_frames_optimised = len(before.get('isomers') or []) == len(isomers)
            if isomers:
                _editor._show_isomer_label(int(state.get('isomer_index', 0)))
        if before:
            state['frames_run_seen'] = before
        new_list = isomers is not state.get('frames_seen') and not same_frames_optimised
        state['frames_seen'] = isomers
        compute_choice.show_frames([entry[2] for entry in isomers],
                                   int(state.get('isomer_index', 0)), new_list=new_list)
        compute_choice.allow_option(
            _submit_frames.FRAMES, len(isomers) > 1,
            'Only one frame here: BUILD from a SMILES gives several frames to choose from.')
        compute_choice.allow_option(
            _submit_frames.SMILES, bool(_known_smiles()),
            'No SMILES known: type a SMILES, or build the structure from one.')
        _refresh_the_plan()

    def _job_folder_name_of(text):
        return ''.join(c for c in str(text or '').strip() if c.isalnum() or c in ('_', '-'))

    def _jobs_to_create():
        """[(job name, the input it gets)] the Compute choice makes, and a
        reason when it makes none."""
        name = job_name_widget.value.strip()
        if not name:
            return [], 'Job name cannot be empty!'
        safe = _job_folder_name_of(name)
        if not safe:
            return [], 'Job name contains only invalid characters!'
        choice = compute_choice.chosen
        if choice == _submit_frames.FRAMES:
            isomers = state.get('isomers') or []
            jobs = []
            for number in compute_choice.checked():
                if number > len(isomers):
                    continue
                body, _count, label = isomers[number - 1]
                rows = _gfn.atom_lines(body)
                jobs.append((f'{safe}_{number}',
                             f'{len(rows)}\nframe {number}: {label}\n' + '\n'.join(rows)))
            if not jobs:
                return [], 'No frame ticked: tick the frames to compute.'
            return jobs, ''
        if choice == _submit_frames.SMILES:
            smiles = _known_smiles()
            if not smiles:
                return [], 'No SMILES known for Start SMILES.'
            return [(safe, smiles)], ''
        raw = coords_widget.value.strip()
        if not raw:
            return [], 'Input (coordinates or SMILES) cannot be empty!'
        return [(safe, raw)], ''

    def _converter_note():
        """Start SMILES: which converter the job builds with, or that none is set."""
        converter = _submit_form.converter_for(build_method.value)
        if converter:
            return f'(SMILES, built in the job with smiles_converter={converter})'
        return (f'(SMILES; {build_method.value} has no job converter, so the CONTROL '
                f'keeps its own smiles_converter)')

    def _refresh_the_plan(change=None):
        """The line under the row: which jobs SUBMIT will create."""
        if _batch_is_the_input() or not coords_widget.value.strip():
            compute_choice.plan.value = ''
            return
        jobs, reason = _jobs_to_create()
        if reason:
            compute_choice.plan.value = _submit_frames.grey_note(reason)
            return
        names = [job for job, _raw in jobs]
        taken = [job for job in names if (ctx.calc_dir / job).exists()]
        note = ''
        isomers = state.get('isomers') or []
        if compute_choice.chosen == _submit_frames.SMILES:
            note = _converter_note()
        elif compute_choice.chosen == _submit_frames.SHOWN and len(isomers) > 1:
            note = (f'(frame {int(state.get("isomer_index", 0)) % len(isomers) + 1} '
                    f'of {len(isomers)})')
        compute_choice.plan.value = _submit_frames.plan_html(names, taken, note)

    def _jobs_that_can_go():
        """The jobs, or None after saying (in the output in use) why not."""
        if (compute_choice.chosen == _submit_frames.FRAMES
                and (state.get('isomers') or []) is not state.get('frames_seen')):
            # The frames were replaced (sorted, rebuilt) without the list
            # hearing of it: the ticks would point at other frames.
            _sync_the_frames()
            print('The frames changed since they were ticked: check the ticks and '
                  'press SUBMIT again.')
            return None
        jobs, reason = _jobs_to_create()
        if reason:
            print(f'Error: {reason}')
            return None
        taken = [job for job, _raw in jobs if (ctx.calc_dir / job).exists()]
        if taken:
            for job in taken:
                print(f'Error: the job folder {job} already exists: choose another job name.')
            return None
        return jobs

    def _site_only_goat_template():
        """A site's own only_GOAT.txt, which a bare global optimisation keeps
        as its base (submit_form.only_global_optimisation); None without one."""
        path = ctx.only_goat_template_path
        try:
            if path and Path(path).exists():
                return Path(path).read_text()
        except OSError:
            pass
        return None

    def _control_as_submitted(calculation=None):
        """The CONTROL the run gets, before the input and the resources go in."""
        text = control_widget.value
        if (calculation or calculation_widget.value) == 'goat':
            text = _submit_form.only_global_optimisation(text, _site_only_goat_template())
        return text

    def _control_for_the_jobs(calculation=None):
        """The CONTROL every job of the Compute choice gets: Start SMILES adds
        the converter of the build method chosen (the field stays as typed)."""
        text = _control_as_submitted(calculation)
        if not _batch_is_the_input() and compute_choice.chosen == _submit_frames.SMILES:
            converter = _submit_form.converter_for(build_method.value)
            if converter:
                text = _set_control_value(text, 'smiles_converter', converter)
        return text

    def _jobs_get_a_smiles():
        if not _batch_is_the_input() and compute_choice.chosen == _submit_frames.SMILES:
            return True
        if not _batch_is_the_input() and compute_choice.chosen == _submit_frames.FRAMES:
            return False
        return _input_is_smiles_now()

    def _batch_is_the_input():
        """Batch on the switch -- or a list filled while the box is empty,
        the way the agent's /batch fills it."""
        if _editor.submit_input_mode.value == 'batch':
            return True
        return not coords_widget.value.strip() and bool(smiles_batch_widget.value.strip())

    def _input_is_smiles_now():
        if _batch_is_the_input():
            return batch_has_smiles_entries()
        return _input_is_a_smiles(coords_widget.value.strip())

    def _print_validation(control_text, *, input_is_smiles, ok_line=True):
        """VALIDATE's report on *control_text*; True when nothing blocks.

        Errors block a submit; ESD, override, OCCUPIER and tool notes do not.
        """
        errors = validate_control_text(control_text, converts_smiles=input_is_smiles)
        if errors:
            print('CONTROL.txt validation failed:')
            for err in errors:
                print(f'- {err}')
        elif ok_line:
            print('CONTROL.txt looks valid.')
        for title, hints in (('ESD hints', get_esd_hints(control_text)),
                             ('ORCA override hints', get_orca_override_hints(control_text)),
                             ('OCCUPIER sequence hints', get_occupier_hints(control_text))):
            if hints:
                print(f'{title} (non-blocking):')
                for h in hints:
                    print(f'  ℹ {h}')
        # The converter and the GOAT MLIP this CONTROL names: the same rule
        # SUBMIT JOB installs by, so the report says it first.
        try:
            tool_note = _tool_install.missing_note(control_text, input_is_smiles=input_is_smiles)
        except Exception:  # noqa: BLE001 - a hint never breaks validation
            tool_note = ''
        if tool_note:
            print('Tools (non-blocking):')
            for part in tool_note.split('; '):
                print(f'  ℹ {part}')
        return not errors

    def handle_submit(button):
        """SUBMIT JOB: the calculation chosen, on the input chosen, with the
        resources in the form -- after the same check VALIDATE runs.

        Called with ``None`` by the agent's ``/submit``, which judged the job
        from the CONTROL text alone; a form asking for more than that text
        implies is then not sent (submit_form.asks_for_more_than_was_checked).
        """
        calculation = calculation_widget.value
        pal, maxcore = pal_widget.value, maxcore_widget.value
        time_limit = resolve_time_limit(job_type_widget, custom_time_widget,
                                        _submit_form.RESOURCE_DEFAULTS[calculation][2])
        with output_area:
            clear_output()
            problems = _submit_form.resource_problems(pal, maxcore)
            if problems:
                for problem in problems:
                    print(f'Error: {problem}')
                return
            if button is None and _submit_form.asks_for_more_than_was_checked(
                    control_widget.value, pal, maxcore):
                seen = _submit_form.resources_a_reader_of_the_control_sees(control_widget.value)
                print(f'Not submitted: the form asks for PAL={pal}, MaxCore={maxcore}, more '
                      f'than the CONTROL that was checked states (PAL={seen[0]}, '
                      f'maxcore={seen[1]}). Press SUBMIT JOB in the tab to send it.')
                return
        batch = _batch_is_the_input()
        if calculation == 'fukui':
            if batch:
                with output_area:
                    print('Fukui indices are computed for one structure: switch the input '
                          'from Batch to SMILES or Draw.')
                return
            if compute_choice.chosen != _submit_frames.SHOWN:
                with output_area:
                    print('Fukui indices are computed for the structure on screen: set '
                          'Compute to Shown frame.')
                return
            handle_fukui_submit(pal, maxcore, time_limit)
            return
        control_content = _control_for_the_jobs(calculation)
        with output_area:
            if not _print_validation(control_content, input_is_smiles=_jobs_get_a_smiles(),
                                     ok_line=False):
                return
        what = 'GOAT ' if calculation == 'goat' else ''
        if batch:
            _submit_batch(control_content, pal, maxcore, time_limit, what=what)
            return
        _submit_single(control_content, pal, maxcore, time_limit)

    def _submit_single(control_content, pal, maxcore, time_limit):
        """Every job the Compute choice makes: the frame on screen, each frame
        ticked (<name>_<number>), or the start SMILES -- one CONTROL, one set
        of resources. Nothing is sent when one of them cannot be."""
        with output_area:
            jobs = _jobs_that_can_go()
            if not jobs:
                return
            if (compute_choice.chosen == _submit_frames.SMILES
                    and not _submit_form.converter_for(build_method.value)):
                print(f'Note: {build_method.value} has no converter a job can run; the '
                      f'CONTROL keeps its own smiles_converter.')
            several = len(jobs) > 1
            submitted = 0
            for job_name, raw_input in jobs:
                if several:
                    print(f'--- {job_name} ---')
                if _submit_one_job(job_name, raw_input, control_content,
                                   pal, maxcore, time_limit, several=several):
                    submitted += 1
            if several:
                print(f'{submitted} of {len(jobs)} jobs submitted.')
            if submitted:
                print('')
                print('Check status in Job Status tab')
                _after_a_submit()

    def _submit_one_job(safe_job_name, raw_input, control_content, pal, maxcore,
                        time_limit, *, several=False):
        """One job folder, written and sent; True when the queue took it."""
        input_content, input_type, submit_smiles = _prepare_delfin_submit_input(
            raw_input,
            state['converted_xyz_cache'],
        )

        if not input_content:
            print('Error: No valid input found!')
            return False

        job_dir = ctx.calc_dir / safe_job_name

        try:
            job_dir.mkdir(parents=True, exist_ok=True)

            smiles_for_charge = submit_smiles
            if submit_smiles:
                control_content = _set_control_smiles(control_content, submit_smiles)

            # Auto-fill charge from SMILES if CONTROL.txt has none/empty/[CHARGE]
            if smiles_for_charge and _needs_smiles_charge(control_content, {}):
                auto_charge = _get_smiles_charge(smiles_for_charge)
                if auto_charge is not None:
                    charge_pat = r'(?m)^charge\s*=.*$'
                    if re.search(charge_pat, control_content, re.IGNORECASE):
                        control_content = re.sub(
                            charge_pat, f'charge={auto_charge}', control_content,
                            flags=re.IGNORECASE,
                        )
                    else:
                        control_content = control_content.rstrip() + f'\ncharge={auto_charge}\n'

            control_content = _submit_form.with_resources(control_content, pal, maxcore)
            (job_dir / 'CONTROL.txt').write_text(control_content)
            (job_dir / 'input.txt').write_text(input_content)
            _keep_the_drawing(job_dir, submit_smiles or (
                input_content.strip() if input_type == 'smiles' else ''))

            mode, co2_delta = resolve_co2_submit_mode(control_content)
            result = ctx.backend.submit_delfin(
                job_dir=job_dir, job_name=safe_job_name, mode=mode,
                time_limit=time_limit, pal=pal, maxcore=maxcore,
                co2_species_delta=co2_delta,
            )

            if result.returncode == 0:
                job_id = result.stdout.strip().split()[-1] if result.stdout.strip() else '(unknown)'
                try:  # auto-watch (no-op unless job monitoring enabled)
                    from delfin.agent.job_monitor import auto_watch_if_enabled
                    auto_watch_if_enabled(job_id)
                except Exception:
                    pass
                if mode == 'delfin-co2-chain':
                    print('DELFIN + CO2 chain job successfully submitted!')
                    print(f'CO2 Species Delta: {co2_delta}')
                else:
                    print('Job successfully submitted!')
                print(f'Job ID: {job_id}')
                if not several:
                    print(f'Time Limit: {time_limit}')
                    print(f'PAL: {pal}, MaxCore: {maxcore} MB')
                print(f'Input Type: {input_type.upper()}')
                print(f'Directory: {job_dir}')
                return True
            print('Error submitting job:')
            print(result.stderr)
        except Exception as e:
            print(f'Error creating job: {e}')
        return False

    def handle_validate_control(button):
        with validate_output:
            clear_output()
            _print_validation(_control_for_the_jobs(), input_is_smiles=_jobs_get_a_smiles())
            if _batch_is_the_input():
                return
            # Every job SUBMIT would create, and a folder one of them would
            # land in that is already there.
            jobs, reason = _jobs_to_create()
            if reason:
                print(f'Jobs: {reason}')
                return
            names = [job for job, _raw in jobs]
            print(f"Will submit {len(names)} job{'s' if len(names) != 1 else ''}: "
                  + ', '.join(names))
            for job in names:
                if (ctx.calc_dir / job).exists():
                    print(f'- the job folder {job} already exists: choose another job name.')

    # -- ② building: one method, one button ---------------------------
    def _chosen_build_button():
        return getattr(_editor, _submit_form.build_button_name(build_method.value))

    def handle_build(button):
        _chosen_build_button().click()

    def _preview_from_method(change=None):
        """The chosen method, shown as what it will receive (from input_for).

        Recomputed when the method changes and when the SMILES in the box
        changes; an XYZ block or an empty box clears the line.
        """
        _constructor_preview.update_preview(
            _editor.constructor_preview_label,
            _submit_form.preview_tool(build_method.value), coords_widget.value)

    def _on_login_node():
        try:
            return bool(importlib.import_module("delfin.hpc_guard").on_login_node())
        except Exception:  # noqa: BLE001
            return False

    def on_build_method(change=None):
        """Only the chosen method's settings in sight; on a login node the
        metal-complex constructors offer the cluster."""
        method = build_method.value
        if _submit_form.offers_the_cluster(method, _on_login_node()):
            cluster_hint.value = (
                "<span style='color:#555;font-size:12px'>A login node builds on one core. "
                "A large complex builds faster in the job:</span>")
            cluster_row.layout.display = ''
        else:
            cluster_row.layout.display = 'none'
        _preview_from_method()

    def handle_build_in_job(button):
        converter = _submit_form.converter_for(build_method.value)
        if not converter:
            return
        control_widget.value = _set_control_value(
            control_widget.value, 'smiles_converter', converter)
        _set_mol_status(f'smiles_converter={converter} is in the CONTROL: submit the SMILES '
                        f'as it is, and the job builds it with {converter} on the cluster.')

    # -- ④ the run ------------------------------------------------------
    def on_calculation(change=None):
        fukui_skip_cubes.layout.display = (
            '' if calculation_widget.value == 'fukui' else 'none')
        _set_resources_for(calculation_widget.value)

    def on_control_resources(change=None):
        """A PAL or maxcore line in the CONTROL (one pasted from an older
        file) is read into the form; the form is what the job gets."""
        if calculation_widget.value != 'delfin':
            return
        stated_pal, stated_maxcore = _submit_form.resources_in_control(control_widget.value)
        notes = []
        if stated_pal and stated_pal != pal_widget.value:
            pal_widget.value = stated_pal
            notes.append(f'PAL={stated_pal}')
        if stated_maxcore and stated_maxcore != maxcore_widget.value:
            maxcore_widget.value = stated_maxcore
            notes.append(f'maxcore={stated_maxcore}')
        if notes:
            resource_note.value = (
                "<span style='color:#888;font-size:12px'>Taken from the CONTROL: "
                + html.escape(', '.join(notes)) + '</span>')

    # -- ① the job name: a suggestion, never over a name of the user's --
    def _suggest_name(change=None):
        if _batch_is_the_input():
            suggestion = 'batch'
        else:
            raw = coords_widget.value.strip()
            suggestion = ''
            if raw:
                try:
                    cleaned, kind = _input_processing().clean_input_data(raw)
                    formula = _submit_form.formula_of(raw, kind, cleaned)
                except Exception:  # noqa: BLE001 - a suggestion is never an error
                    formula = ''
                # Taken also when a frame job of that name is there (<name>_<k>).
                frames = len(state.get('isomers') or [])
                suggestion = _submit_form.suggest_job_name(
                    formula, taken=lambda name: (ctx.calc_dir / name).exists() or any(
                        (ctx.calc_dir / f'{name}_{k}').exists()
                        for k in range(1, frames + 1)))
        current = job_name_widget.value.strip()
        if current and current != state.get('suggested_name'):
            return  # the user's own name stays
        state['suggested_name'] = suggestion
        job_name_widget.value = suggestion

    def _refresh_submit_ready(change=None):
        """SUBMIT waits for something to submit."""
        mode = _editor.submit_input_mode.value
        if mode == 'draw':
            submit_button.disabled = False   # the drawing is read on SUBMIT
        elif _batch_is_the_input():
            submit_button.disabled = not smiles_batch_widget.value.strip()
        else:
            submit_button.disabled = not coords_widget.value.strip()
        submit_button.tooltip = ('Enter a SMILES or XYZ, draw a structure, or fill the batch '
                                 'list first.' if submit_button.disabled else
                                 'Check the CONTROL and submit the job.')

    # -- ③ the CONTROL, checked while it is written ----------------------
    def _check_control_soon(change=None):
        timer = state.get('control_check_timer')
        if timer is not None:
            timer.cancel()
        state['control_check_id'] = state.get('control_check_id', 0) + 1
        check_id = state['control_check_id']

        def _check():
            try:  # the text VALIDATE and SUBMIT check, so the line never says otherwise
                errors = validate_control_text(_control_for_the_jobs(),
                                               converts_smiles=_jobs_get_a_smiles())
            except Exception:  # noqa: BLE001 - the line is a hint, never a crash
                return
            _schedule_ui_update(_show_control_check, check_id, errors)
            _refresh_charge_note()

        timer = threading.Timer(0.8, _check)
        timer.daemon = True
        state['control_check_timer'] = timer
        timer.start()

    def _refresh_charge_note():
        """Say where the CONTROL's charge came from, next to the field.

        'charge 0 from the SMILES' when the input is a SMILES and the tab
        fills it; nothing when the user typed the charge (their line, not
        the tab's), when the placeholder stays because the SMILES could
        not be parsed, or when the input is an XYZ block.
        """
        try:
            raw_input = coords_widget.value
            if not _input_is_a_smiles(raw_input):
                charge_note.value = ''
                return
            control_content = control_widget.value
            if not _needs_smiles_charge(control_content, {}):
                charge_note.value = ''
                return
            derived = _get_smiles_charge(str(raw_input or '').strip())
            if derived is None:
                charge_note.value = ''
                return
            charge_note.value = (
                f"<span style='color:#555;font-size:12px'>"
                f'charge {derived} from the SMILES'
                                  '</span>')
        except Exception:  # noqa: BLE001 - the note is a hint, never a crash
            charge_note.value = ''

    def _show_control_check(check_id, errors):
        if check_id != state.get('control_check_id'):
            return
        if not errors:
            control_check.value = ("<span style='color:#2e7d32;font-size:12px'>"
                                   "✓ CONTROL looks valid</span>")
            return
        shown = '; '.join(html.escape(str(e)) for e in errors[:2])
        more = f' (+{len(errors) - 2} more, see VALIDATE)' if len(errors) > 2 else ''
        control_check.value = (f"<span style='color:#c62828;font-size:12px'>✗ {shown}"
                               f"{html.escape(more)}</span>")

    # -- wiring ---------------------------------------------------------
    coords_widget.observe(update_molecule_view, names='value')
    smiles_prev_button.on_click(handle_smiles_prev)
    smiles_next_button.on_click(handle_smiles_next)

    def on_batch_change(change):
        state['smiles_preview_index'] = 0
        state['batch_preview_cache'] = {}
        # A list filled while the switch is elsewhere -- the agent's /batch
        # fills it that way -- is shown where it is used.
        if (str(change.get('new') or '').strip()
                and _editor.submit_input_mode.value != 'batch'
                and not coords_widget.value.strip()):
            _editor.submit_input_mode.value = 'batch'
        preview_smiles_at_index(0, delay=0.35)

    def on_input_mode(change=None):
        batch_mode = _editor.submit_input_mode.value == 'batch'
        batch_panel.layout.display = '' if batch_mode else 'none'
        # A batch is built per entry by its job; step ② is for one structure.
        structure_step.layout.display = 'none' if batch_mode else ''
        # And the Compute row and Keep input are about that one structure:
        # a batch is submitted and cleared as it always was.
        compute_choice.box.layout.display = 'none' if batch_mode else ''
        keep_input_checkbox.layout.display = 'none' if batch_mode else ''
        _suggest_name()
        _refresh_the_plan()
        _refresh_submit_ready()
        _check_control_soon()

    smiles_batch_widget.observe(on_batch_change, names='value')
    control_widget.observe(_goat_refresh_from_text, names='value')
    control_widget.observe(on_control_resources, names='value')
    control_widget.observe(_check_control_soon, names='value')
    _goat_refresh_from_text()
    validate_button.on_click(handle_validate_control)
    build_button.on_click(handle_build)
    build_method.observe(on_build_method, names='value')
    build_in_job_button.on_click(handle_build_in_job)
    calculation_widget.observe(on_calculation, names='value')
    calculation_widget.observe(_check_control_soon, names='value')
    coords_widget.observe(_preview_from_method, names='value')
    coords_widget.observe(_suggest_name, names='value')
    # Every write of the box -- a BUILD, a step, an edit -- is when the frame
    # list can have changed; the Compute row follows it.
    coords_widget.observe(_sync_the_frames, names='value')
    coords_widget.observe(_refresh_submit_ready, names='value')
    coords_widget.observe(_check_control_soon, names='value')
    smiles_batch_widget.observe(_suggest_name, names='value')
    smiles_batch_widget.observe(_refresh_submit_ready, names='value')
    job_name_widget.observe(_refresh_the_plan, names='value')
    build_method.observe(_refresh_the_plan, names='value')
    build_method.observe(_check_control_soon, names='value')
    new_button.on_click(lambda _b: reset_form())

    def _on_compute_choice():
        _refresh_the_plan()
        _check_control_soon()

    _submit_after_install = _install_then(
        handle_submit, output_area,
        lambda: _tool_install.needed_for_control(
            _control_for_the_jobs(), input_is_smiles=_jobs_get_a_smiles()))

    def handle_submit_clicked(button):
        # In Draw mode the drawing is read into the box first, as for a build.
        if _editor._drawing_first(lambda: handle_submit_clicked(button)):
            return
        _submit_after_install(button)

    submit_button.on_click(handle_submit_clicked)

    # -- layout ---------------------------------------------------------
    spacer = widgets.Label(value='', layout=widgets.Layout(height='10px'))

    _step = _submit_steps.step
    _control_fold = _submit_steps.ControlFold(calculation_widget, control_widget)

    batch_panel = widgets.VBox([
        smiles_batch_widget,
        widgets.HBox(
            [smiles_prev_button, smiles_preview_label, smiles_next_button],
            layout=widgets.Layout(gap='2px', align_items='center', flex_flow='row wrap'),
        ),
        smiles_batch_output,
    ], layout=widgets.Layout(display='none', width='100%'))
    # ipywidgets boxes scroll (overflow: auto), so a child a few pixels wider
    # than the pane put a left-right scrollbar under Batch (user, 21.12.2026).
    batch_panel.add_class('submit-batch-panel')

    # The editor's own buttons stay in the page -- BUILD presses the chosen
    # one, and the editor's handlers, its drawing-first rule and its install
    # step are theirs -- but out of sight: one method, one button.
    builder_buttons = widgets.HBox(
        [convert_smiles_quick_button, convert_smiles_button, convert_smiles_uff_button,
         auto_button, best_button, manta_button, architector_button, molsimplify_button, mace_button,
         rxembed_button, molassembler_button, metallogen_button, mecobi_button],
        layout=widgets.Layout(display='none'))

    structure_step = widgets.VBox([
        _step('②', '3D structure', 'from the SMILES or the drawing; an XYZ needs no build'),
        widgets.HBox([build_method, build_button],
                     layout=widgets.Layout(gap='10px', align_items='center',
                                           flex_flow='row wrap')),
        cluster_row,
        builder_buttons,
        # The WEDDELL judge on the structure on screen; it appears with one.
        _editor.weddell_check_row,
    ], layout=widgets.Layout(width='100%'))

    submit_left = widgets.VBox([
        _step('①', 'Molecule'),
        job_name_widget,
        # Ketcher's Update (or Fetch it) stands behind the switch it belongs to.
        widgets.HBox([widgets.HTML('<b>Input:</b>'),
                      _editor.submit_input_mode, submit_draw_update_btn],
                     layout=widgets.Layout(align_items='center', gap='8px')),
        coords_widget,
        # Draw puts the editor here, where the box was; Batch its list.
        submit_draw_frame,
        batch_panel,
        # One read-only line under the SMILES: what the chosen method will
        # actually receive, from ``input_for``.
        _editor.constructor_preview_label,
        widgets.HBox([submit_draw_open_btn, submit_draw_get_btn],
                     layout=widgets.Layout(gap='10px', flex_flow='row wrap')),
        submit_draw_sync, submit_draw_tools,
        structure_step,
        _step('③', 'Calculation', 'what to compute, and its settings'),
        widgets.HBox([calculation_widget, fukui_skip_cubes],
                     layout=widgets.Layout(gap='10px', align_items='center',
                                           flex_flow='row wrap')),
        goat_method_status,
        _control_fold.row,
        control_widget,
        charge_note,
        control_check,
        _step('④', 'Run'),
        # What becomes a job: the frame on screen (default), frames ticked,
        # or the start SMILES -- and the jobs that will be created.
        compute_choice.box,
        widgets.HBox([pal_widget, maxcore_widget, resource_note],
                     layout=widgets.Layout(gap='10px', align_items='center',
                                           flex_flow='row wrap')),
        job_type_widget, custom_time_widget, spacer,
        widgets.HBox([validate_button, submit_button, new_button, keep_input_checkbox],
                     layout=widgets.Layout(gap='10px', align_items='center',
                                           flex_flow='row wrap')),
        output_area,
    ], layout=widgets.Layout(
        flex='1 1 0', min_width='0', padding='10px',
        box_sizing='border-box', overflow_x='hidden',
    ))

    # The switch beside the input: typed, drawn -- or a list of them.
    _editor.submit_input_mode.options = [('SMILES', 'text'), ('Draw', 'draw'),
                                         ('Batch', 'batch')]
    _editor.submit_input_mode.tooltips = [
        'Type or paste a SMILES (or an XYZ block).',
        'Draw it in Ketcher. Back to SMILES puts the drawing into the box as a '
        'SMILES; an unchanged drawing leaves the box as typed.',
        'Several molecules at once: one line per job (name;SMILES;key=value) '
        'or named XYZ blocks.']
    _editor.submit_input_mode.observe(on_input_mode, names='value')
    on_build_method()
    on_input_mode()
    _sync_the_frames()

    xyz_copy_row = widgets.HBox(
        [xyz_copy_btn, xyz_copy_status],
        layout=widgets.Layout(gap='6px', align_items='center', flex_flow='row wrap'),
    )
    _submit_steps.tools_with_a_structure(coords_widget, _editor.submit_view_panel, xyz_copy_row)
    # What travels into the overlay, and what it is once it is there. These are
    # the same names the ORCA Builder, the Calculations browser and the Archive
    # use: there is one fullscreen, and a fix to it is a fix in all of them.
    # The order in the overlay is the order here, which is the order of
    # submit_right's children -- toolbar, status, viewer, isomer nav, copy row.
    # The picture, with the status line lying along its bottom edge rather than
    # standing in a row above it. Above it, every message of a different length
    # moved the structure the user was aiming at; here it costs no layout and
    # cannot move anything. Both copies live in the stack -- the ordinary one
    # shows in this view, the other is taken by fullscreen and shows there.
    mol_viewer_stack = widgets.Box(
        # The profile of the last walk shares this box with the
        # structure and swaps with it: one or the other, in the same
        # place, so nothing above or below moves. In a row of its own
        # under the panel it was a second panel that pushed the page
        # down and landed off the bottom of the screen.
        [mol_output, _editor.submit_scan_plot, _editor.submit_view_panel,
         _editor.submit_manip_status, mol_status],
        layout=widgets.Layout(width='100%', min_width='0'),
    )
    mol_viewer_stack.add_class('delfin-structure-viewer-stack')
    # The stack is what fullscreen takes, so the line goes with the picture it
    # is about and comes back with it. That is what the second copy existed
    # for -- a line moved by hand did not come back -- and nothing is moved by
    # hand any more.
    mol_viewer_stack.add_class('delfin-structure-fs-viewer')

    # The toolbar and the status copy are marked by the editor itself, being
    # the editor's wherever it is built; these are this tab's own.
    for _member in (mol_viewer_stack, isomer_nav_row, xyz_copy_row):
        _member.add_class('delfin-structure-fs-member')
    # A strip that keeps its own height and takes the full width, which is what
    # the shared sheet calls a toolbar; the Builder's block stepper is one too.
    isomer_nav_row.add_class('delfin-structure-fs-toolbar')
    xyz_copy_row.add_class('delfin-structure-fs-toolbar')
    mol_output.add_class('delfin-structure-fs-viewer')

    submit_right = widgets.VBox([
        # The editing toolbar above the picture (user, 21.12.2026: tried it
        # under the viewer, above reads better).
        submit_manip_toolbar, mol_viewer_stack, isomer_nav_row, xyz_copy_row,
        submit_ff_notes,
    ], layout=widgets.Layout(
        flex='1 1 0', min_width='0', padding='10px',
        box_sizing='border-box', overflow_x='hidden',
    ))
    submit_right.add_class(submit_scope_id)
    # The box the shared fullscreen gathers its members from, and the word it
    # looks this tab up by. It is the whole right-hand column rather than a new
    # wrapper around the preview: a wrapper would be another flex level between
    # submit_right and its children, and every gap and width below it would be
    # laid out differently for no gain -- only the marked members travel, and
    # they are direct children either way.
    submit_right.add_class('delfin-structure-fs-module')
    submit_right.add_class('submit-structure-fs-module')
    submit_right.add_class('submit-right-sticky')

    tab_widget = widgets.HBox(
        [submit_left, submit_right],
        # overflow-x: clip, not hidden — hidden makes this box a scroll
        # container, and a sticky child is constrained by its nearest
        # ancestor scroll container, so the rule below would be inert.
        # Clip keeps the horizontal guard of ed38ac428 without trapping.
        layout=widgets.Layout(width='100%', align_items='stretch', overflow_x='clip'),
    )
    submit_css = widgets.HTML(
        """
        <style>
        /* A narrow window (a phone, a tall narrow window): form above the
           preview, each the full width. Side by side at 390 px each pane got
           ~170 px and the preview's panel painted over the form; at 900 px
           the form's left pane cut its own buttons. */
        @media (max-width: 960px) {
            .submit-split-root.widget-hbox { flex-direction: column !important; }
            .submit-split-root > .submit-split-pane { flex: 0 0 auto !important; width: 100% !important; max-width: 100% !important; }
            /* Stacked: form above the preview, one column, the whole page
               scrolling it — a sticky pane here would pin itself against its
               stacking sibling and fight the page scroll, so the column is
               back in the flow with no offset and no own scrollport. */
            .submit-split-root > .submit-right-sticky { position: static !important; top: auto !important; max-height: none !important; overflow-y: visible !important; } }
        .submit-split-root, .submit-split-root * {
            box-sizing: border-box;
        }
        .submit-split-root {
            width: 100% !important;
            overflow-x: clip !important;
        }
        .submit-split-pane {
            min-width: 0 !important;
            overflow-x: hidden !important;
        }
        .submit-split-pane .widget-box,
        .submit-split-pane .widget-hbox,
        .submit-split-pane .widget-vbox {
            max-width: 100% !important;
        }
        .submit-split-pane .widget-output,
        .submit-split-pane .output_area,
        .submit-split-pane .output_subarea,
        .submit-split-pane .output_wrapper,
        .submit-split-pane .jp-OutputArea,
        .submit-split-pane .jp-OutputArea-child,
        .submit-split-pane .jp-OutputArea-output {
            max-width: 100% !important;
            overflow-x: hidden !important;
        }
        /* The viewer column stays in view while the long form scrolls. The
            scrolling ancestor is the Voila page (.jp-Notebook): the lumino
            tab wrappers and .jupyter-widgets carry no overflow, and the root
            uses overflow-x: clip, which does not make it a scroll container
            (hidden would trap the sticky — CSS Overflow 3 §3), so the rule
            holds against the page scroll. Precedents in this app are local:
            docx_view.py:352 and tab_agent.py:1504 stick inside their own
            scrollports, not the page; the page-level case was checked in a
            browser on 21.12.2026 (see the rule below).
            top: below the dashboard header. --dh-h is declared on .delfin-hdr
            (header_ui.py:241), which this tab is not a descendant of, so the
            variable is declared here, on the element that uses it — the
            tab_help.py:587 pattern. (The earlier max-height with a scroll
            of its own is gone, see the browser check below.) */
        /* Browser check 21.12.2026 (user): the column did not follow the
           scroll and showed its own scrollbar with the viewer cut off.
           ipywidgets gives every .widget-box overflow: auto, so the tab root
           and the boxes around it were scroll containers and the sticky was
           pinned against them instead of the page; the column's own
           max-height then cut the 650 px viewer. Now: no ancestor between
           the column and the page scrolls (overflow-y visible, x clipped),
           the column has no scrollport of its own, and the picture takes
           the window height that is left, so the whole column fits. */
        .widget-box:has(.submit-split-root:not(.lm-mod-hidden *)),
        .widget-output:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea-child:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea-output:has(.submit-split-root:not(.lm-mod-hidden *)),
        .lm-TabPanel-stackedPanel:has(.submit-split-root:not(.lm-mod-hidden *)),
        .widget-tab-contents:has(.submit-split-root:not(.lm-mod-hidden *)) {
            overflow-x: clip !important;
            overflow-y: visible !important;
        }
        .submit-split-root {
            overflow-y: visible !important;
        }
        .submit-batch-panel, .submit-batch-panel .widget-box,
        .submit-batch-panel .widget-output {
            overflow-x: clip !important;
            max-width: 100% !important;
        }
        /* The textarea is width 100% plus the 2 px side margins every
           ipywidget carries, so it stood out on the right and was cut. */
        .submit-batch-panel > *, .submit-batch-panel .widget-textarea {
            margin-left: 0 !important;
            margin-right: 0 !important;
            max-width: 100% !important;
            box-sizing: border-box !important;
        }
        .submit-batch-panel textarea {
            width: 100% !important;
            box-sizing: border-box !important;
            overflow-x: hidden !important;
            white-space: pre-wrap;
            overflow-wrap: anywhere;
        }
        .submit-right-sticky {
            --dh-h: 30px;
            position: sticky;
            top: 6px;
            align-self: flex-start;
            overflow-y: visible !important;
            z-index: 4;
        }
        .submit-split-root .submit-mol-output,
        .submit-split-root .submit-mol-output [id^="3dmolviewer_"],
        .submit-split-root .submit-scan-plot {
            height: clamp(300px, calc(100vh - 250px), 650px) !important;
        }
        .submit-mol-output .output_subarea,
        .submit-mol-output .jp-OutputArea-output,
        .submit-mol-output .jp-OutputArea-child,
        .submit-mol-output .output_area {
            padding: 0 !important;
            margin: 0 !important;
        }
        .submit-mol-output,
        .submit-mol-output .output_subarea,
        .submit-mol-output .jp-OutputArea,
        .submit-mol-output .jp-OutputArea-output,
        .submit-mol-output .jp-OutputArea-child,
        .submit-mol-output .output_area {
            overflow: hidden !important;
        }
        .submit-mol-output [id^="3dmolviewer_"] {
            overflow: hidden !important;
            max-width: 100% !important;
            max-height: 100% !important;
        }
        /* The gutter a notebook keeps for "Out[7]:". There is no Out[7] here
           and never will be, but the column is reserved all the same -- and in
           fullscreen it is a white band down the left of the picture, inside
           the blue frame. It is taken away in the ordinary view as well: the
           viewer should start where its frame starts. The overlay's half of
           this lives in the shared sheet below. */
        .submit-mol-output .jp-OutputPrompt,
        .submit-mol-output .jp-OutputArea-prompt,
        .submit-mol-output .prompt {
            display: none !important;
            width: 0 !important;
            min-width: 0 !important;
            flex: 0 0 0 !important;
            padding: 0 !important;
            margin: 0 !important;
        }
        .submit-mol-output .jp-OutputArea-child {
            padding-left: 0 !important;
            margin-left: 0 !important;
        }
        """
        # This tab's overlay used to be described here, in rules of its own,
        # beside a second implementation that did the moving. Both are the
        # shared ones now -- the same sheet and the same script the ORCA
        # Builder, the Calculations browser and the Archive are laid out by.
        + structure_viewer_fullscreen_css()
        + """
        </style>
        """
    )
    tab_widget.add_class('submit-split-root')
    submit_left.add_class('submit-split-pane')
    submit_right.add_class('submit-split-pane')
    mol_output.add_class('submit-split-pane')
    mol_output.add_class('submit-mol-output')
    _replace_mol_output_text('Please enter XYZ coordinates or SMILES.')
    # The one fullscreen, and this tab saying which viewer is its own. Sent the
    # way the other three tabs send it, so whichever the user opens first
    # installs it and the rest find it already there.
    ctx.add_init_js(
        structure_viewer_fullscreen_bootstrap_js()
        + '\n'
        + structure_viewer_fullscreen_kind_js(
            'submit', 'submit-scope-', ['_submitMolViewerByScope']))
    tab_widget = widgets.VBox([submit_css, tab_widget], layout=widgets.Layout(width='100%'))

    return tab_widget, {
        'reset_form': reset_form,
        # What SUBMIT computes, and what happens to the form after it.
        'compute': compute_choice,
        'keep_input_checkbox': keep_input_checkbox,
        'new_button': new_button,
        # What a BUILD does with the frames it made, for a test standing in
        # for a builder.
        'offer_isomers': _editor._offer_isomers,
        'mol_output': mol_output,
        'control_widget': control_widget,
        'goat_method_status': goat_method_status,
        'coords_widget': coords_widget,
        'submit_button': submit_button,
        'job_name_widget': job_name_widget,
        'smiles_batch_widget': smiles_batch_widget,
        'job_type_widget': job_type_widget,
        'custom_time_widget': custom_time_widget,
        'handle_submit': handle_submit,
        'handle_validate_control': handle_validate_control,
        # The four steps' own controls.
        'build_method': build_method,
        'build_button': build_button,
        'build_in_job_button': build_in_job_button,
        'cluster_row': cluster_row,
        'builder_buttons': builder_buttons,
        'calculation_widget': calculation_widget,
        'fukui_skip_cubes': fukui_skip_cubes,
        'pal_widget': pal_widget,
        'maxcore_widget': maxcore_widget,
        'control_check': control_check,
        'output_area': output_area,
        'batch_panel': batch_panel,
        'structure_step': structure_step,
        'control_fold': _control_fold,
        'submit_view_panel': _editor.submit_view_panel,
        'xyz_copy_row': xyz_copy_row,
        # Everything the editor is made of, under the names it uses.
        **_editor.exported,
        'submit_draw_open_btn': submit_draw_open_btn,
        'submit_draw_get_btn': submit_draw_get_btn,
        'submit_draw_update_btn': submit_draw_update_btn,
        'submit_draw_frame': submit_draw_frame,
        'submit_draw_sync': submit_draw_sync,
        'submit_draw_tools': submit_draw_tools,
        'keep_the_drawing': _keep_the_drawing,
        'submit_draw_file_sync': _editor.submit_draw_file_sync,
        'open_drawing': _editor.open_drawing,
        # The two channels the page speaks through, and the line it is
        # answered on: a test that cannot use them has to drive the editor
        # through its internals instead of the way the browser drives it.
        'editor_state': state,
        'refresh_constraints': _refresh_constraints,
    }
