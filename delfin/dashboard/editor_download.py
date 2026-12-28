"""Copy and Download XYZ: the structure shown now, to the clipboard or a file.

Kept out of :mod:`structure_editor` (which is at its size ceiling): the
buttons and the scripts they run need nothing of the editor but the text
to hand on and the status line both buttons share.

The text is a structure, and its comment line is free text from wherever the
structure came from. It enters each script through
:func:`~delfin.dashboard.helpers.js_string_literal`, never ``json.dumps``
alone: the script is rendered inside a ``<script>`` element, and a
``</script>`` in the comment line would close it early.
"""

from __future__ import annotations

import ipywidgets as widgets

from .helpers import js_string_literal

_SAVED = '<span style="color:#388e3c;">Saved to downloads</span>'
_NOTHING = '<span style="color:#d32f2f;">No XYZ to download</span>'
_COPIED = '<span style="color:#388e3c;">Copied to clipboard</span>'
_NOTHING_TO_COPY = '<span style="color:#d32f2f;">No XYZ to copy</span>'


def copy_script(text: str) -> str:
    """The JavaScript that puts *text* on the clipboard.

    The asynchronous clipboard first; where a page may not use it, a hidden
    text area and ``execCommand('copy')``; where that fails as well, a
    prompt holding the text for the user to copy by hand.
    """
    return (
        "(function(){"
        f"const text={js_string_literal(text)};"
        "function _manualPrompt(){"
        "try{window.prompt('Copy to clipboard (Cmd+C/Ctrl+C, Enter):', text);}catch(_e){}"
        "}"
        "function _legacyCopy(){"
        "try{"
        "const ta=document.createElement('textarea');"
        "ta.value=text;"
        "ta.setAttribute('readonly','readonly');"
        "ta.style.position='fixed';"
        "ta.style.top='-1000px';"
        "ta.style.left='-1000px';"
        "ta.style.opacity='0';"
        "document.body.appendChild(ta);"
        "ta.focus();"
        "ta.select();"
        "ta.setSelectionRange(0, ta.value.length);"
        "const ok=document.execCommand('copy');"
        "document.body.removeChild(ta);"
        "return !!ok;"
        "}catch(_e){return false;}"
        "}"
        "if(navigator.clipboard && navigator.clipboard.writeText){"
        "navigator.clipboard.writeText(text).catch(function(){"
        "if(!_legacyCopy()) _manualPrompt();"
        "});"
        "}else{"
        "if(!_legacyCopy()) _manualPrompt();"
        "}"
        "})();"
    )


def copy_handler(read_content, run_js, status):
    """The Copy button's click handler: what *read_content* returns, copied,
    and said so in *status*."""
    def _copy(_button=None):
        content = read_content()
        if not content:
            status.value = _NOTHING_TO_COPY
            return
        run_js(copy_script(str(content)))
        status.value = _COPIED
    return _copy


def download_script(text: str) -> str:
    """The JavaScript that saves *text* as delfin_structure_<local time>.xyz.

    The name carries the local time to the second, so two downloads of two
    states of the same molecule do not overwrite each other.
    """
    if not text.endswith('\n'):
        text += '\n'
    return (
        "(function(){"
        f"const text={js_string_literal(text)};"
        "const d=new Date();"
        "const p=function(n){return String(n).padStart(2,'0');};"
        "const name='delfin_structure_'+d.getFullYear()+p(d.getMonth()+1)"
        "+p(d.getDate())+'-'+p(d.getHours())+p(d.getMinutes())"
        "+p(d.getSeconds())+'.xyz';"
        "const blob=new Blob([text],{type:'chemical/x-xyz'});"
        "const url=URL.createObjectURL(blob);"
        "const a=document.createElement('a');"
        "a.href=url;a.download=name;a.style.display='none';"
        "document.body.appendChild(a);a.click();"
        "setTimeout(function(){document.body.removeChild(a);"
        "URL.revokeObjectURL(url);},0);"
        "})();"
    )


def download_button(copy_button, read_content, run_js, status):
    """The button, pressable exactly when Copy is (it follows Copy's
    ``disabled``, so nothing that enables Copy must remember a second
    button), saving what *read_content* returns and saying so in *status*.
    """
    button = widgets.Button(
        description='⬇ Download XYZ', button_style='success',
        layout=widgets.Layout(width='150px'), disabled=True,
        tooltip=("Save the structure shown now as an .xyz file in the "
                 "browser's download folder"))
    copy_button.observe(
        lambda change: setattr(button, 'disabled', change['new']),
        names='disabled')

    def _save(_):
        content = read_content()
        if not content:
            status.value = _NOTHING
            return
        run_js(download_script(str(content)))
        status.value = _SAVED

    button.on_click(_save)
    return button
