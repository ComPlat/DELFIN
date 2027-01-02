"""The Submit tab's widget pieces that need no state of the tab.

A step's heading; the one check under the CONTROL (it stands in full for
every calculation), with what the calculation takes from it; the viewer's
tools, which appear with a structure to use them on.
"""

from __future__ import annotations

import html

import ipywidgets as widgets

from . import gfn_optimize as _gfn
from . import submit_form as _submit_form


def step(number: str, title: str, note: str = "") -> widgets.HTML:
    """A step's heading, bold as every tab's: the order on screen is the order of the work."""
    extra = (f" <span style='color:#6b7280;font-weight:normal;font-size:12px'>"
             f"{html.escape(note)}</span>") if note else ""
    return widgets.HTML(
        f"<div style='font-weight:bold;border-top:1px solid #e5e7eb;"
        f"padding-top:8px;margin:12px 0 4px 0'>"
        f"{number} {html.escape(title)}{extra}</div>")


def split_viewer_css() -> str:
    """The split layout both tab roots are laid out by: the sticky viewer
    column, the viewer height clamp, and the 960px stacked layout.

    One sheet, one home. The Submit tab wrote these rules inline and the ORCA
    Builder followed the Submit tab's model, so the rules moved here and both
    tabs call this function -- never a second sheet beside it. The rules are
    scoped by the classes the tabs carry (``submit-split-root`` on the tab
    root, ``submit-right-sticky`` on the viewer column, ``submit-mol-output``
    on the picture), so one sheet lays out two tabs.

    Returns the rules without a ``<style>`` wrapper: the tab embeds them in
    its own style block, beside ``structure_viewer_fullscreen_css()``.
    """
    return """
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


#: The autovalidator's own look: green check, red cross, 12px.
_VALID = "<span style='color:#2e7d32;font-size:12px'>✓ CONTROL looks valid</span>"


def _hints_by_title(control_text: str, geometry_text=None):
    """The non-blocking hints on a CONTROL: ESD, ORCA override, OCCUPIER sequence, ORCA name,
    and a multiplicity that misfits a SMILES-only electron count or a key the run does not
    read (against *geometry_text*, the structure in the input box)."""
    from delfin.config import (get_esd_hints, get_multiplicity_hints, get_occupier_hints,
                               get_orca_name_hints, get_orca_override_hints)
    return (("ESD", get_esd_hints(control_text)),
            ("ORCA override", get_orca_override_hints(control_text)),
            ("OCCUPIER sequence", get_occupier_hints(control_text)),
            ("ORCA name", get_orca_name_hints(control_text)),
            ("Multiplicity", get_multiplicity_hints(control_text, geometry_text)))


def hints_for_the_check_line(control_text: str, geometry_text=None) -> list:
    """The hints VALIDATE printed, for the line under the CONTROL, each named."""
    return [f"{title}: {hint}" for title, hints in _hints_by_title(control_text, geometry_text)
            for hint in hints]


def start_structure_reader(batch_is_the_input, coords_widget):
    """The Submit tab's reader of the one structure the jobs start from.

    The function returned gives the input box's text, None for a batch (or an
    empty box): check_line_parts and validation_report hand it to the
    validator, which checks the multiplicities set against its electrons.
    """
    def _start_structure():
        if batch_is_the_input():
            return None
        return coords_widget.value.strip() or None
    return _start_structure


def check_line_parts(calculation: str, control_text: str, *, input_is_smiles,
                     field_text: str, step2_method: str, geometry_text=None):
    """What the line under the CONTROL says about *control_text*, the text
    SUBMIT sends: (errors, notes). Errors are the validator's and the
    entry's (submit_form.entry_problems); notes the tool SUBMIT installs
    first, VALIDATE's hints, why step ② and the builder line differ, and the
    builder SUBMIT writes into an open line of *field_text*. *geometry_text*
    is the structure in the input box (None for a batch): the validator
    checks the multiplicities set against its electrons."""
    from delfin.config import validate_control_text

    from . import submit_plan as _submit_plan
    from . import tool_install as _tool_install
    errors = (validate_control_text(control_text, converts_smiles=input_is_smiles,
                                    geometry_text=geometry_text)
              + _submit_form.entry_problems(calculation, control_text))
    notes = [_tool_install.missing_note(control_text, input_is_smiles=input_is_smiles),
             *hints_for_the_check_line(control_text, geometry_text),
             _submit_plan.why_step2_and_the_line_differ(step2_method, control_text)]
    if input_is_smiles and not _submit_plan.value_of(field_text, "smiles_converter"):
        notes.append(_submit_plan.converter_note(control_text, step2_method).strip("()")
                     + ", written in at SUBMIT")
    return errors, notes


def validation_report(control_text: str, *, input_is_smiles, ok_line: bool = True,
                      calculation: str = "", geometry_text=None):
    """VALIDATE's report on *control_text*: its lines, and whether nothing blocks.

    Errors -- the validator's and what keeps the text from running as
    *calculation* (submit_form.entry_problems) -- block a submit; the hints
    (_hints_by_title) and the tools SUBMIT installs first -- the same rule
    it installs by -- do not. The one
    report: SUBMIT prints it, the agent's /control validate shows it.
    *geometry_text* as in check_line_parts.
    """
    from delfin.config import validate_control_text

    from . import tool_install as _tool_install
    errors = (validate_control_text(control_text, converts_smiles=input_is_smiles,
                                    geometry_text=geometry_text)
              + _submit_form.entry_problems(calculation, control_text))
    lines = (["CONTROL.txt validation failed:"] + [f"- {err}" for err in errors] if errors
             else ["CONTROL.txt looks valid."] if ok_line else [])
    for title, hints in _hints_by_title(control_text, geometry_text):
        if hints:
            lines += [f"{title} hints (non-blocking):"] + [f"  ℹ {hint}" for hint in hints]
    try:
        tool_note = _tool_install.missing_note(control_text, input_is_smiles=input_is_smiles)
    except Exception:  # noqa: BLE001 - a hint never breaks validation
        tool_note = ""
    if tool_note:
        lines += ["Tools (non-blocking):"] + [f"  ℹ {part}" for part in tool_note.split("; ")]
    return lines, not errors


def control_check_html(calculation: str, control_text: str, errors, notes=()) -> str:
    """The one check under the CONTROL, the same for every calculation.

    The validator's verdict first (✓, or ✗ with every error, one per line:
    there is no VALIDATE button to see more), then the keys *calculation*
    takes from the CONTROL (``settings_from_control``): set ones as "word
    value", open ones in red -- unless an error already names the key or
    its placeholder, so nothing is said twice. *notes* (a tool SUBMIT
    installs first, the builder SUBMIT writes in, the ESD, ORCA override
    and OCCUPIER hints) close the line in grey.
    """
    errors = [str(error) for error in errors or ()]
    if errors:
        head = "<br>".join("<span style='color:#c62828;font-size:12px'>✗ "
                           + html.escape(error) + "</span>" for error in errors)
    else:
        head = _VALID
    head += "".join("<br><span style='color:#6b7280;font-size:12px'>ℹ "
                    + html.escape(note) + "</span>" for note in notes or () if note)
    said = " ".join(errors).lower()
    keys = [key for key, _word, _needed in
            _submit_form.SETTINGS_FROM_CONTROL.get(calculation, ())]
    rows = _submit_form.settings_from_control(calculation, control_text)
    parts = []
    for key, (word, value, state) in zip(keys, rows):
        if state == "set":
            parts.append(f"{html.escape(word)} {html.escape(value)}")
        elif state == "open":
            if key.lower() in said or (value and value.lower() in said):
                continue
            parts.append(f"<span style='color:#c62828'>{html.escape(word)} not set</span>")
        else:
            parts.append(f"<span style='color:#6b7280'>{html.escape(word)} default</span>")
    if not parts:
        return head
    return (head + "<br><span style='font-size:12px'>" + " · ".join(parts)
            + "</span>")


def tools_with_a_structure(coords: widgets.Textarea, *tools: widgets.Widget):
    """Show *tools* only while *coords* holds atoms: a SMILES or an empty box
    has nothing to turn, pull or copy."""
    def refresh(change=None):
        has_atoms = bool(_gfn.atom_lines(coords.value or ""))
        for tool in tools:
            tool.layout.display = "" if has_atoms else "none"
    coords.observe(refresh, names="value")
    refresh()
    return refresh


def resolve_co2_submit_mode(control_content: str):
    """Return (mode, species_delta) derived from optional CONTROL CO2 keys.

    Moved unchanged from tab_submit.create_tab (module-size ratchet).
    """
    from delfin.config import parse_control_text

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
