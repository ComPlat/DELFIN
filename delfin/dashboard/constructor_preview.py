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


def _built_here(tool):
    """The options a dashboard build of *tool* takes on this host beyond the rule.

    ``delfin.dashboard.structure_editor.login_node_shapes`` -- the same call
    the build itself makes -- so the line and its tooltip say what is built:
    on a login node rxembed's default polyhedron and Molassembler's one
    conformer per isomer, ``{}`` elsewhere and for every other tool.
    """
    try:
        from delfin.dashboard.structure_editor import login_node_shapes
        return dict(login_node_shapes(str(tool or "").strip().lower()) or {})
    except Exception:                                   # noqa: BLE001
        return {}


def _input_for(tool, smiles, built):
    """``input_for``'s answer for what is built here (*built*: :func:`_built_here`)."""
    from delfin.common.constructor_inputs import input_for
    geometries = built.get("geometries") or built.get("shapes")
    return input_for(tool, smiles, geometries=geometries) if geometries else input_for(tool, smiles)


def _chosen(tool, smiles, built):
    """``(input_for answer, None)`` or ``(None, why)``; never raises."""
    try:
        return _input_for(tool, smiles, built), None
    except Exception as exc:                            # noqa: BLE001
        return None, str(exc)[:120]


def _login_node_words(built):
    """What a login-node build leaves out, in words, or '' (*built*: :func:`_built_here`)."""
    words = []
    if built.get("geometries") == "default":
        words.append("the default polyhedron only")
    if built.get("shapes") == "default":
        words.append("the inferred shape only")
    if built.get("num_confs"):
        n = int(built["num_confs"])
        words.append("%d conformer%s per isomer" % (n, "" if n == 1 else "s"))
    return ", ".join(words)


#: The structure editor's AUTO button tooltip: what the job builds (the
#: funnel's route, auto_builder.route_constructors) against what the
#: dashboard preview draws.
AUTO_BUTTON_TOOLTIP = (
    'AUTO (CONTROL smiles_converter=AUTO, WEDDELL picks): the job '
    'builds a metal complex with MANTA2 + Molassembler, a '
    'metal-free SMILES with ETKDG first and MANTA2 (Molassembler '
    'only when the SMILES sets no R/S or E/Z; '
    'AUTO_ORGANIC_ROUTE=no in the CONTROL builds it as a metal '
    'complex). The preview here draws the best MANTA only -- the '
    'funnel does not run in the dashboard, so for a metal-free '
    'SMILES the job usually passes on another frame (ETKDG '
    'previews that ensemble). Press BUILD for a best-MANTA '
    'manifold preview.')


_FORMS = {"dative": "dative form", "charge-separated": "charge-separated form",
          "as drawn": "as typed"}

#: The visible words for the polyhedra texts of input_for that name a whole register.
_POLYHEDRA_WORDS = (("every polyhedron", "all polyhedra"),
                    ("rxembed's default polyhedron", "default polyhedron"),
                    ("every shape", "all shapes"),
                    ("the shape Molassembler infers", "inferred shape"))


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
    On a login node it says what the build there leaves out, as the tooltip
    does: ``default polyhedron (login node)``.
    """
    built = _built_here(tool)
    chosen, why = _chosen(tool, smiles, built)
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
    words = next((short for start, short in _POLYHEDRA_WORDS if polyhedra.startswith(start)), "")
    if geometries and not isinstance(geometries, str):
        parts.append(_at_a_word(", ".join(str(g) for g in geometries)))
    elif words:
        parts.append(words)
    elif polyhedra:
        parts.append(_at_a_word(re.sub(r"\s*\(\d+ sites\)", "", polyhedra)))
    if built.get("num_confs"):
        parts.append(_login_node_words({"num_confs": built["num_confs"]}))
    if built and len(parts) > 1:
        parts[-1] += " (login node)"
    if len(parts) == 2 and parts[1] == "as typed":
        return ""   # the tool builds from what was typed: nothing to say
    return " · ".join(parts)


def preview_line(tool, smiles):
    """The one-line preview for *tool* and *smiles*, from ``input_for``.

    Returns the text to show. This never raises: whatever goes wrong -- an
    import the interpreter does not have, a SMILES the rule refuses -- comes
    back as the note on the line, because a preview must never take the tab
    down with an exception. What is built is what the build on this host
    builds (:func:`_built_here`), the same as :func:`short_line` says.
    """
    built = _built_here(tool)
    try:
        chosen = _input_for(tool, smiles, built)
    except Exception as exc:                            # noqa: BLE001
        return "%s: no preview (%s)" % (tool or "the tool",
                                        str(exc)[:120])
    try:
        return _render(tool, smiles, chosen, built)
    except Exception:                                   # noqa: BLE001
        note = str(chosen.get("note", ""))
        return "%s: %s" % (tool or "the tool", note[:200])


def _render(tool, typed, chosen, built=None):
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
    login = _login_node_words(built or {})
    if login:
        parts.append("on this login node: %s; everything on a compute node "
                     "(CONTROL, the cluster batch)" % login)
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
