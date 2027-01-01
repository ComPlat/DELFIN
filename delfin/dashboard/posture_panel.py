"""The Settings tab's security-posture panel, as its own module.

This section was one of the contiguous blocks of ``tab_settings.create_tab``
(then ~5,470 lines). It reports which protection layers are active on this
host and whether an unattended run would be refused. It reads the SAME
six probes as ``delfin-agent security posture`` and as the refusal in
``cmd_run`` -- from ``delfin.agent.security_posture`` -- and probes nothing
itself: a second detector in a UI could disagree with the one that refuses,
and then the screen would show a run as fine that the product stops.

It takes no arguments and touches nothing from the tab's closure (an AST
free-name scan of its span found none), so it moves whole; ``create_tab``
reaches it through the module attribute ``tab_settings.posture_panel``,
looked up at call time, the same way a monkeypatch on the old path reaches
the other section modules of this tab.
"""

from __future__ import annotations

import html

import ipywidgets as widgets


def build():
    """Return the posture panel widget (heading, refresh button, report)."""
    # ── Security posture: what protects a session on THIS host ───────────
    # The same six probes `delfin-agent security posture` prints and
    # `cmd_run` refuses an unattended start from (security_posture). The
    # panel reads that module and does not probe anything itself: a second
    # detector in a UI could disagree with the one that refuses, and then
    # the screen would show a run as fine that the product stops.
    posture_html = widgets.HTML(value='')
    posture_refresh = widgets.Button(
        description='Check this host', button_style='',
        layout=widgets.Layout(width='170px', height='28px'),
    )

    def _render_posture(_btn=None):
        try:
            from delfin.agent import security_posture as _SP
            layers = _SP.posture(unattended=True,
                                 source=_SP.source_of_this_process())
            rows = ''.join(
                '<tr>'
                '<td style="padding:2px 10px 2px 0;">' + html.escape(l.label)
                + '</td>'
                + '<td style="padding:2px 10px 2px 0;color:'
                + {'active': '#2e7d32', 'degraded': '#b26500'}
                .get(l.state, '#c62828') + ';font-weight:600;">'
                + html.escape({'active': 'active', 'degraded': 'DEGRADED'}
                              .get(l.state, 'UNAVAILABLE')) + '</td>'
                + '<td style="padding:2px 0;color:#455a64;">'
                + html.escape(l.detail) + '</td>'
                '</tr>'
                for l in layers)
            missing = _SP.missing_required(layers)
            verdict = (
                '<span style="color:#c62828;">An unattended run is REFUSED '
                'here: ' + html.escape(', '.join(l.label for l in missing))
                + '</span>' if missing else
                '<span style="color:#2e7d32;">No layer refuses an unattended '
                'run here.</span>')
            accepted = _SP.exceptions_in_settings()
            if accepted:
                verdict += (
                    '<br><span style="color:#b26500;">Your settings accept '
                    + html.escape(', '.join(accepted))
                    + ' missing; every start that runs under that is written '
                      'to the audit log.</span>')
            posture_html.value = (
                '<table style="border-collapse:collapse;font-size:12px;">'
                + rows + '</table>'
                + '<div style="margin-top:6px;font-size:12px;">' + verdict
                + '</div>'
                + '<div style="margin-top:4px;color:#757575;font-size:11px;">'
                  'The same report on the command line: '
                  '<code>delfin-agent security posture</code>'
                '</div>')
        except Exception as exc:
            posture_html.value = (
                '<span style="color:#c62828;">Security posture unavailable: '
                + html.escape(str(exc)) + '</span>')

    posture_refresh.on_click(_render_posture)
    _render_posture()
    posture_box = widgets.VBox(
        [
            widgets.HTML(
                value=('<b style="font-size:13px;">Security posture on this '
                       'host</b><br>'
                       '<span style="color:#757575;font-size:12px;">Which '
                       'protection layers are active here, and whether an '
                       'unattended run (a swarm member, a schedule, the SSH '
                       'door) would be refused. Reads the same functions the '
                       'product decides with.</span>')),
            widgets.HBox([posture_refresh]),
            posture_html,
        ],
        layout=widgets.Layout(
            padding='8px', gap='4px', border='1px solid #e0e0e0',
            border_radius='4px',
        ),
    )

    return posture_box
