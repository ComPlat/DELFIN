"""Settings > Electronic Lab Notebook: which Chemotion ELN this person's agent uses.

The address is a setting (``lab.eln.base_url``, :mod:`delfin.lab.eln_tools`);
the token is a credential (``CHEMOTION_API_TOKEN``) and is stored where every
other key is stored, under Settings > Diagnosis & API key, so it never sits in
a settings file. "Test connection" sends one read (the person's collections)
and changes nothing on the server.

Any Chemotion instance works: a test or playground instance, an institute's
ELN or one on this machine (http only for localhost).
"""

from __future__ import annotations

import html

from delfin.lab import eln_api, eln_tools


def _status_html(note: str = "", *, error: bool = False) -> str:
    url = eln_api.display_url(eln_tools.base_url())
    token = eln_tools.token_present()
    rows = [
        "Address: " + (f"<code>{html.escape(url)}</code>" if url
                       else "<span style='color:#78909c'>not set</span>"),
        f"Token ({html.escape(eln_api.TOKEN_NAME)}): "
        + ("<b style='color:#2e7d32'>stored</b>" if token else
           "<span style='color:#ef6c00'>not stored &ndash; store it under "
           "Diagnosis &amp; API key</span>"),
    ]
    if note:
        colour = "#c62828" if error else "#2e7d32"
        rows.append(f"<b style='color:{colour}'>{html.escape(note)}</b>")
    return "<div style='font-size:12px; line-height:1.6'>" + "<br>".join(rows) + "</div>"


def build():
    """The section's widget (an ipywidgets VBox)."""
    import ipywidgets as widgets

    address = widgets.Text(
        value=eln_tools.base_url(),
        placeholder="https://eln.example.org (copied from the browser is fine)",
        description="ELN address",
        layout=widgets.Layout(width="520px"))
    save = widgets.Button(description="Save", button_style="primary", icon="save")
    test = widgets.Button(description="Test connection", icon="plug")
    status = widgets.HTML(_status_html())

    def _save(_b=None) -> None:
        try:
            stored = eln_tools.save_base_url(address.value)
        except ValueError as exc:
            status.value = _status_html(f"not saved: {exc}", error=True)
            return
        except Exception as exc:                        # noqa: BLE001
            status.value = _status_html(
                f"not saved ({type(exc).__name__}): {exc}", error=True)
            return
        address.value = stored
        status.value = _status_html("saved" if stored else "address cleared")

    def _test(_b=None) -> None:
        status.value = _status_html("checking …")
        try:
            got = eln_tools.check_connection()
        except Exception as exc:                        # noqa: BLE001
            status.value = _status_html(
                f"the check could not run ({type(exc).__name__})", error=True)
            return
        if got["ok"]:
            labels = ", ".join(got["collections"]) or "none"
            status.value = _status_html(
                f"connected: {len(got['collections'])} own collection(s) ({labels})")
        else:
            status.value = _status_html(f"not connected: {got['error']}", error=True)

    save.on_click(_save)
    test.on_click(_test)
    intro = widgets.HTML(
        "<div style='font-size:12px; color:#546e7a; margin-bottom:6px'>"
        "The Chemotion ELN your DELFIN agent reads from and, with your approval "
        "per entry, writes drafts to. Paste the address from the browser; the "
        "token goes under <b>Diagnosis &amp; API key</b> "
        f"(<code>{html.escape(eln_api.TOKEN_NAME)}</code>). Test connection reads "
        "your collections and changes nothing.</div>")
    return widgets.VBox([intro, address,
                         widgets.HBox([save, test], layout=widgets.Layout(gap="8px")),
                         status])
