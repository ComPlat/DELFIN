"""The Submit tab's widget pieces that need no state of the tab.

A step's heading; the calculation step's CONTROL, in full for the DELFIN
workflow and folded to one line for GOAT and Fukui; the viewer's tools,
which appear with a structure to use them on.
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


def settings_line(calculation: str, control_text: str) -> str:
    """One line: what *calculation* takes from the CONTROL, open ones in red."""
    parts = []
    for label, value, state in _submit_form.settings_from_control(calculation, control_text):
        if state == "set":
            parts.append(f"{html.escape(label)} <b>{html.escape(value)}</b>")
        elif state == "open":
            parts.append(f"<span style='color:#c62828'>{html.escape(label)} not set</span>")
        else:
            parts.append(f"<span style='color:#6b7280'>{html.escape(label)} default</span>")
    return ("<span style='color:#6b7280'>From CONTROL.txt:</span> "
            + " · ".join(parts))


class ControlFold:
    """The CONTROL in full for the DELFIN workflow, which it describes.

    GOAT and Fukui read a handful of its keys; for them one line says which
    and with what values, and the whole text stands behind Edit CONTROL.txt.
    """

    def __init__(self, calculation: widgets.Dropdown, control: widgets.Textarea):
        self.calculation, self.control = calculation, control
        self.line = widgets.HTML(value="")
        self.edit = widgets.ToggleButton(
            value=False, description="Edit CONTROL.txt", icon="pencil",
            tooltip="Show the whole CONTROL.txt these settings come from",
            layout=widgets.Layout(width="170px"))
        self.row = widgets.HBox(
            [self.line, self.edit],
            layout=widgets.Layout(gap="10px", align_items="center",
                                  flex_flow="row wrap", display="none"))
        for widget in (calculation, control, self.edit):
            widget.observe(self.refresh, names="value")
        self.refresh()

    def refresh(self, change=None) -> None:
        workflow = self.calculation.value == "delfin"
        self.control.layout.display = "" if workflow or self.edit.value else "none"
        self.row.layout.display = "none" if workflow else ""
        if not workflow:
            self.line.value = settings_line(self.calculation.value, self.control.value)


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
