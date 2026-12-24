"""Download XYZ: the structure shown now, saved by the browser as a file.

Kept out of :mod:`structure_editor` (which is at its size ceiling): the
button and the script it runs need nothing of the editor but the text Copy
would hand on and the status line both buttons share.
"""

from __future__ import annotations

import json

import ipywidgets as widgets

_SAVED = '<span style="color:#388e3c;">Saved to downloads</span>'
_NOTHING = '<span style="color:#d32f2f;">No XYZ to download</span>'


def download_script(text: str, stem: str = 'delfin_structure',
                    ext: str = 'xyz', mime: str = 'chemical/x-xyz') -> str:
    """The JavaScript that saves *text* as <stem>_<local time>.<ext>.

    The name carries the local time to the second, so two downloads of two
    states of the same molecule do not overwrite each other.
    """
    if not text.endswith('\n'):
        text += '\n'
    return (
        "(function(){"
        f"const text={json.dumps(text)};"
        "const d=new Date();"
        "const p=function(n){return String(n).padStart(2,'0');};"
        f"const name='{stem}_'+d.getFullYear()+p(d.getMonth()+1)"
        "+p(d.getDate())+'-'+p(d.getHours())+p(d.getMinutes())"
        f"+p(d.getSeconds())+'.{ext}';"
        f"const blob=new Blob([text],{{type:'{mime}'}});"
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
