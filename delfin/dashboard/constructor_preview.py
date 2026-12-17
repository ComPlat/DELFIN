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

__all__ = ["preview_line", "short_line", "preview_label", "update_preview"]

import html
import re


def _chosen(tool, smiles):
    """``(input_for answer, None)`` or ``(None, why)``; never raises."""
    try:
        from delfin.common.constructor_inputs import input_for
        return input_for(tool, smiles), None
    except Exception as exc:                            # noqa: BLE001
        return None, str(exc)[:120]


_FORMS = {"dative": "dative form", "charge-separated": "charge-separated form",
          "as drawn": "as typed"}


def _on_login_node():
    """A dashboard build on a login node builds rxembed's and Molassembler's
    default shape only (delfin.dashboard.structure_editor.LOGIN_NODE_SHAPES)."""
    try:
        from delfin import hpc_guard
        return bool(hpc_guard.on_login_node())
    except Exception:                                   # noqa: BLE001
        return False


#: The most characters the polyhedra take in the visible line.
_SHORT_POLYHEDRA = 40


def _at_a_word(text, width=_SHORT_POLYHEDRA):
    """*text*, or its whole words up to *width* characters and an ellipsis.

    A word is never cut: the line once read "every geometry MeCoBi offers for
    CN 6, i". The full text is the tooltip's (:func:`preview_line`).
    """
    text = " ".join(str(text).split())
    if len(text) <= width:
        return text
    head = text[:width + 1].rsplit(" ", 1)[0] if " " in text[:width + 1] else ""
    head = head.rstrip(" ,;:-")
    return head + "…" if head else text


def short_line(tool, smiles):
    """The visible line: a few words, not the SMILES again.

    ``rxembed · dative form ✓ · 5 sites · all polyhedra``. What the tool
    gets in full, and why, is :func:`preview_line`, which the tab puts in the
    line's tooltip. A form the rule had to fall back from is marked with ⚠.
    """
    chosen, why = _chosen(tool, smiles)
    name = str(tool or "the tool")
    if chosen is None:
        return "%s · no preview" % name
    form = str(chosen.get("form", "") or "")
    note = str(chosen.get("note", "") or "")
    polyhedra = str(chosen.get("polyhedra", "") or "")
    geometries = chosen.get("geometries")
    parts = [name]
    if form:
        same = "strictly the same molecule" in note or "which the SMILES is" in note
        refused = bool(re.search(r"refuse|cannot|not the same", note))
        parts.append(_FORMS.get(form, form) + (" ✓" if same else " ⚠" if refused else ""))
    sites = re.search(r"\((\d+) sites\)", polyhedra)
    if sites:
        parts.append("%s sites" % sites.group(1))
    if geometries and not isinstance(geometries, str):
        parts.append(_at_a_word(", ".join(str(g) for g in geometries)))
    elif polyhedra.startswith("every polyhedron"):
        parts.append("default polyhedron (login node)" if _on_login_node() else "all polyhedra")
    elif polyhedra.startswith("every shape"):
        parts.append("default shape (login node)" if _on_login_node() else "all shapes")
    elif polyhedra:
        parts.append(_at_a_word(re.sub(r"\s*\(\d+ sites\)", "", polyhedra)))
    if len(parts) == 2 and parts[1] == "as typed":
        return ""   # the tool builds from what was typed: nothing to say
    return " · ".join(parts)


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
    full = preview_line(tool, smiles)
    short = short_line(tool, smiles)
    if not short:
        label.value = ''
        return
    label.value = ('<span title="%s" style="color:#555;font-size:12px;cursor:help;">'
                   '%s <span style="opacity:.6">ⓘ</span></span>'
                   % (html.escape(full, quote=True), html.escape(short)))
