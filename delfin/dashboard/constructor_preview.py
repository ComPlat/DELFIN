"""One read-only line: what the chosen constructor will actually receive.

The Submit tab and the shared structure editor both let a person pick a
constructor (the Converter dropdown, the metal-complex buttons). The rule for
what each tool builds best from lives once in
:mod:`delfin.common.constructor_inputs` (:func:`input_for`); this module is
the dashboard's window onto it, so no second copy of the rule is computed
here. When a constructor is chosen, the line under the SMILES shows the SMILES
handed to that tool, the form (as drawn / dative) and the polyhedra it will
build -- from ``input_for``, never re-derived.

The tab must not slow down and must not break: the import is lazy (the
constructor rule pulls RDKit through ``delfin.common.external_builders``), the
line is computed on selection change only, and nothing here ever raises -- a
failure to preview is shown as the note, not as a kernel traceback.
"""

from __future__ import annotations

__all__ = ["preview_line", "preview_label", "update_preview"]

import html


def preview_line(tool, smiles):
    """The one-line preview for *tool* and *smiles*, from ``input_for``.

    Returns the text to show. This never raises: whatever goes wrong -- an
    import the interpreter does not have, a SMILES the rule refuses -- comes
    back as the note on the line, because a preview must never take the tab
    down with an exception.
    """
    try:
        from delfin.common.constructor_inputs import input_for
        chosen = input_for(tool, smiles)
    except Exception as exc:                            # noqa: BLE001
        return "%s: no preview (%s)" % (tool or "the tool",
                                        str(exc)[:120])
    try:
        return _render(tool, smiles, chosen)
    except Exception:                                   # noqa: BLE001
        note = str(chosen.get("note", ""))
        return "%s: %s" % (tool or "the tool", note[:200])


def _render(tool, typed, chosen):
    """The line itself: SMILES handed over, the form, what will be built, why."""
    handed = str(chosen.get("smiles", "") or "")
    form = str(chosen.get("form", "") or "")
    geometries = chosen.get("geometries")
    polyhedra = str(chosen.get("polyhedra", "") or "")
    note = str(chosen.get("note", "") or "")
    parts = ["%s: %s" % (tool, handed if handed else typed)]
    if form:
        parts.append("(%s)" % form)
    if geometries and not isinstance(geometries, str):
        parts.append("polyhedra: %s" % ", ".join(str(g) for g in geometries))
    elif polyhedra:
        parts.append("polyhedra: %s" % polyhedra)
    if note:
        parts.append(note)
    return "  --  ".join(p for p in parts if p)


def preview_label():
    """The read-only widget under the SMILES, empty until a tool is chosen."""
    import ipywidgets as widgets
    return widgets.HTML(
        value='',
        description='',
        layout=widgets.Layout(margin='0 0 4px 0'),
    )


def _the_smiles_in(text):
    """The SMILES the input box holds, read the way the convert buttons read it, or ''
    for an XYZ block (nothing is converted, so no constructor receives anything)."""
    try:
        from delfin.dashboard.input_processing import clean_input_data
        cleaned, kind = clean_input_data(text)
    except Exception:                                   # noqa: BLE001
        return ''
    return cleaned if kind == 'smiles' else ''


def update_preview(label, tool, smiles):
    """Set *label* to the preview line for a chosen constructor.

    The SMILES and the note are outside text reaching an HTML sink, so they
    go through ``html.escape`` (the dashboard's own rule, pinned by
    ``tests/test_dashboard_html_escapes_external_text.py``). An empty box or
    an XYZ block clears the line: no SMILES, nothing the constructor would
    receive.
    """
    smiles = _the_smiles_in(smiles or '')
    if not tool or not smiles:
        label.value = ''
        return
    line = preview_line(tool, smiles)
    label.value = '<code>%s</code>' % html.escape(line)
