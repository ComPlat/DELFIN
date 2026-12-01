"""Settings > Claude Code access: let Claude Code use this person's DELFIN agent.

Switched on here, the DELFIN Windows app's "Connect Claude Code" makes a key
on the person's PC and registers it through their normal login; from then
on Claude Code gives this person's DELFIN agent tasks, continues its
sessions and moves files through one working folder
(``delfin.agent.remote_gate``). The key can start nothing else. Switched
off, the door refuses everything; "Revoke" removes a PC's key.
"""

from __future__ import annotations

import html

from delfin.agent import remote_gate

MODE_LABELS = {
    "plan": "Plan only (reads, proposes, changes nothing)",
    "default": "Ask before changes (default)",
    "acceptEdits": "Edit files in the working folder without asking",
    "bypassPermissions": "Ask nothing inside the working folder (agent box only)",
}


def build():
    """The section's widget (an ipywidgets VBox)."""
    import ipywidgets as widgets

    config = remote_gate.load_config()
    enabled = widgets.Checkbox(value=config["enabled"], description="Allow Claude Code to use my DELFIN agent",
                               indent=False, layout=widgets.Layout(width="auto"))
    mode = widgets.Dropdown(options=[(v, k) for k, v in MODE_LABELS.items()],
                            value=config["max_mode"], description="At most",
                            layout=widgets.Layout(width="520px"))
    folder = widgets.Text(value=config["workspace"], description="Working folder",
                          layout=widgets.Layout(width="520px"))
    save = widgets.Button(description="Save", button_style="primary")
    status = widgets.HTML("")
    keys_box = widgets.VBox()

    def _keys() -> None:
        rows = []
        for key in remote_gate.list_keys():
            revoke = widgets.Button(description="Revoke", button_style="danger",
                                    tooltip="Remove this PC's key: Claude Code there loses access.")
            revoke.on_click(lambda _b, who=key["for"]: _revoke(who))
            rows.append(widgets.HBox([widgets.HTML(
                f"Key for <b>{html.escape(key['for'])}</b> &nbsp;<code>…{html.escape(key['key'])}</code>"),
                revoke], layout=widgets.Layout(align_items="center", gap="8px")))
        keys_box.children = tuple(rows) or (widgets.HTML(
            "<span style='color:#78909c'>No PC connected yet.</span>"),)

    def _revoke(who: str) -> None:
        try:
            done = remote_gate.revoke(who)
            status.value = "Key removed." if done else "No such key."
        except Exception as exc:
            status.value = f"<span style='color:#c62828'>{html.escape(str(exc))}</span>"
        _keys()

    def _save(_b=None) -> None:
        try:
            saved = remote_gate.save_config(enabled=enabled.value, max_mode=mode.value,
                                            workspace=folder.value.strip())
            folder.value = saved["workspace"]
            where = remote_gate.workspace_dir(saved)
            status.value = ("<span style='color:#2e7d32'>Saved. Claude Code access is "
                            + ("<b>on</b>" if saved["enabled"] else "<b>off</b>")
                            + f"; working folder <code>{html.escape(str(where))}</code>.</span>")
        except Exception as exc:
            status.value = f"<span style='color:#c62828'>{html.escape(str(exc))}</span>"

    save.on_click(_save)
    _keys()
    return widgets.VBox([
        widgets.HTML(
            "<div style='color:#546e7a;font-size:12px;max-width:760px'>"
            "Claude Code on your PC can use this DELFIN agent like a helper: give it tasks, "
            "continue its sessions, and move files through one working folder. "
            "<b>Then, in the DELFIN app on your PC, press “Connect Claude Code”</b> — it makes a key "
            "there and registers it here. The key can do nothing but this; approvals the agent "
            "asks for still come to you (dashboard, terminal, phone). "
            "“Ask nothing” is meant for the agent box, which is itself the sandbox; the agent's "
            "cage stays in every setting.</div>"),
        enabled, mode, folder, widgets.HBox([save]), status,
        widgets.HTML("<b>Connected PCs</b>"), keys_box,
    ], layout=widgets.Layout(gap="6px"))
