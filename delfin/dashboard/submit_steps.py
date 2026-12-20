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
