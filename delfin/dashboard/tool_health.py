"""The settings tab's tool-health section: the QM status box and its repair.

``_refresh_qm_status`` draws the QM tool rows, ``_check_tools`` runs the
health check into the log pane and ``_repair_tools`` applies the fixes the
last check proposed. They were nested in ``create_tab`` and reached nothing
outside it except the three buttons wired to them and the initial "click
Refresh" placeholder, so they are a section of their own.

Input, from :func:`install`: the widgets the rows are drawn into
(``qm_status_box``, ``check_tools_btn``, ``repair_tools_btn``,
``tool_health_out``), the two functions that produce the runtime payload they
read (``resolve_runtime_effective_values`` and ``runtime_payload_from_widgets``),
the QM installer handler ``make_single_qm_tool_handler``,
``with_buttons_disabled``, and ``set_status`` for the status line.
Output: :class:`Handlers`, the three functions ``create_tab`` wires.

The rows a press reuses live in this module's own closure (``_health_state``),
exactly as they did inside ``create_tab`` before the move: nothing outside ever
read them, so nothing is returned for them.

Every one of those arrives as an argument rather than through
``tab_settings``' module namespace, so a monkeypatch on the old path (the
widgets, ``_set_status``, ``_resolve_runtime_effective_values``,
``_runtime_payload_from_widgets``) still bites exactly where it did: the
caller looks the name up when it builds the section, and this module is
handed the result. ``collect_runtime_diagnostics`` and ``replace_children``
travel the same way, and for the same reason: ``tab_settings`` has always
held both in its own namespace, so patching it there reached the health
check before the move and has to keep reaching it now. A module-level
import here would bind a second copy that such a patch never touches.
"""

from __future__ import annotations

import html
import logging
import threading
from dataclasses import dataclass
from typing import Any, Callable

import ipywidgets as widgets


@dataclass
class Handlers:
    """The three functions ``create_tab`` wires to its QM status buttons."""

    refresh_qm_status: Callable
    check_tools: Callable
    repair_tools: Callable


def install(*, _set_status: Callable[..., Any],
            _resolve_runtime_effective_values: Callable[..., Any],
            _runtime_payload_from_widgets: Callable[..., Any],
            _make_single_qm_tool_handler: Callable[..., Any],
            _with_buttons_disabled: Callable[..., Any],
            _collect_runtime_diagnostics: Callable[..., Any],
            _replace_children: Callable[..., Any],
            qm_status_box: Any, check_tools_btn: Any,
            repair_tools_btn: Any, tool_health_out: Any) -> Handlers:
    """Build the section against *create_tab*'s widgets and read its handlers.

    The parameters keep the underscore they carry in ``create_tab`` so the
    moved bodies read the same names they read before the move.

    ``_collect_runtime_diagnostics`` and ``_replace_children`` are passed in
    rather than imported here on purpose. Before the move both were looked up
    in ``tab_settings``' own namespace on every call, so patching
    ``tab_settings.collect_runtime_diagnostics`` reached the health check. A
    module-level import in this file would bind its own copy and the old
    monkeypatch would land on a name nothing reads any more -- silently
    running the real scan instead.
    """
    def _refresh_qm_status(button=None):
        """Refresh the QM tools status box with checkmarks/crosses and install buttons."""
        try:
            runtime_payload = _runtime_payload_from_widgets()
            effective_backend, effective_orca_base, submit_templates_dir = _resolve_runtime_effective_values(
                runtime_payload
            )
            diagnostics = _collect_runtime_diagnostics(
                runtime_payload,
                backend=effective_backend,
                effective_orca_base=effective_orca_base,
                submit_templates_dir=submit_templates_dir if effective_backend == 'slurm' else None,
            )

            _QM_TOOL_NAMES = {'xtb', 'crest', 'censo', 'anmr', 'c2anmr', 'nmrplot', 'std2', 'stda', 'xtb4stda', 'dftb+', 'mopac'}
            _QM_DESCRIPTIONS = {
                'xtb': 'Extended tight-binding semi-empirical method (GFN-xTB)',
                'crest': 'Conformer-Rotamer Ensemble Sampling Tool',
                'censo': 'Conformer ensemble refinement and Boltzmann weighting',
                'anmr': 'Automatic NMR spectrum simulation from weighted conformer ensembles',
                'c2anmr': 'Prepare ANMR-compatible folder structure from a CENSO run',
                'nmrplot': 'Plot ANMR spectra from anmr.dat',
                'std2': 'Simplified TD-DFT v2 for UV/Vis spectra',
                'stda': 'Simplified Tamm-Dancoff approximation for UV/Vis',
                'xtb4stda': 'xTB optimized for sTDA input generation',
                'dftb+': 'Density-functional tight-binding method',
            }
            # Maps diagnostic name to install_qm_tools.sh argument
            _QM_INSTALL_ARGS = {
                'xtb': 'xtb',
                'crest': 'crest',
                'dftb+': 'dftb+',
                'stda': 'xtb4stda',
                'xtb4stda': 'xtb4stda',
                'std2': 'std2',
                'mopac': 'mopac',
            }

            rows = []
            for item in diagnostics:
                name = item.get('name', '')
                if name not in _QM_TOOL_NAMES:
                    continue
                installed = item.get('status') == 'ok'
                detail = item.get('detail', '')
                desc = _QM_DESCRIPTIONS.get(name, '')
                if installed and detail:
                    desc = f'{desc} — <code>{html.escape(detail)}</code>' if desc else html.escape(detail)

                icon = '&#x2705;' if installed else '&#x274C;'
                color = '#455a64' if installed else '#9e9e9e'
                label = widgets.HTML(
                    f'<span>{icon} <b>{html.escape(name)}</b>'
                    f' &mdash; <span style="color:{color};font-size:0.9em;">'
                    f'{desc}</span></span>',
                    layout=widgets.Layout(min_width='300px'),
                )

                install_arg = _QM_INSTALL_ARGS.get(name)
                if not installed and install_arg:
                    btn = widgets.Button(
                        description='Install',
                        button_style='warning',
                        layout=widgets.Layout(width='80px', height='24px'),
                    )
                    btn.on_click(lambda b, tool=install_arg: _with_buttons_disabled(
                        _make_single_qm_tool_handler(tool)
                    )(b))
                    rows.append(widgets.HBox(
                        [label, btn],
                        layout=widgets.Layout(width='100%', margin='1px 0', align_items='center'),
                    ))
                else:
                    rows.append(widgets.HBox(
                        [label],
                        layout=widgets.Layout(width='100%', margin='1px 0'),
                    ))

            # Each press of Refresh builds a fresh set of rows. The ones it
            # replaces are closed, or the kernel keeps growing by a row per
            # press and sends all of them again on every page reload.
            _replace_children(qm_status_box, rows if rows else [
                widgets.HTML('<span style="color:#616161;">No QM tool status available.</span>')
            ])
        except Exception as exc:
            logging.exception("Failed to refresh QM tools status")
            _replace_children(qm_status_box, [widgets.HTML(
                f'<span style="color:#d32f2f;">Could not load QM tools status: {html.escape(str(exc))}</span>'
            )])

    # ------------------------------------------------------------------
    # does it work, and if not, what would fix it
    # ------------------------------------------------------------------
    _health_state = {'rows': [], 'running': False}

    def _health_html(rows, conditions, note=''):
        """The check, said plainly enough to act on."""
        marks = {'ok': ('#2e7d32', '&#10003;'), 'warn': ('#ef6c00', '!'),
                 'fail': ('#c62828', '&#10007;'), 'absent': ('#757575', '&ndash;')}
        lines = []
        for row in rows:
            colour, mark = marks.get(row.level, ('#757575', '?'))
            said = html.escape(row.version or '')
            where = html.escape(row.path or '')
            lines.append(
                f'<div style="margin:2px 0;"><span style="color:{colour};'
                f'font-weight:600;">{mark} {html.escape(row.label or row.name)}'
                f'</span> <span style="color:#546e7a;">{said}</span> '
                f'<span style="color:#90a4ae;font-size:11px;">{where}</span>')
            if row.why:
                lines.append(
                    f'<div style="margin-left:18px;color:#546e7a;">'
                    f'{html.escape(row.why)}</div>')
            if row.fix:
                lines.append(
                    f'<div style="margin-left:18px;color:#455a64;">&rarr; '
                    f'{html.escape(row.fix)}</div>')
            lines.append('</div>')
        for warning in (conditions or {}).get('warnings', []):
            lines.append(
                f'<div style="margin:2px 0;color:#ef6c00;">! '
                f'{html.escape(warning)}</div>')
        if note:
            lines.append(f'<div style="margin-top:6px;color:#455a64;">'
                         f'{html.escape(note)}</div>')
        return ('<div style="font-family:monospace;font-size:12px;'
                'line-height:1.45;">' + '\n'.join(lines) + '</div>')

    def _check_tools(button=None):
        """Ask every tool a question whose answer is known.

        On a thread, and the answer is put up when it arrives: the handlers in
        this tab run on the kernel thread, so a check done inline would freeze
        every tab of the dashboard while it ran.
        """
        if _health_state['running']:
            return
        _health_state['running'] = True
        check_tools_btn.disabled = True
        repair_tools_btn.disabled = True
        tool_health_out.value = (
            '<span style="color:#546e7a;">Asking each tool to answer '
            'something &mdash; a second or two.</span>')

        def work():
            try:
                from delfin import qm_health

                conditions = qm_health.probe_environment()
                rows = qm_health.check_tools(
                    ['xtb', 'gxtb', 'crest', 'orca', 'dftb+', 'stda',
                     'xtb4stda', 'std2', 'censo', 'anmr', 'packmol'],
                    depth='answer', timeout=90.0)
                broken = [r for r in rows if r.repair]
                note = ('Everything that was asked, answered.' if not broken
                        else f'{len(broken)} can be attempted with Repair.')
                _health_state['rows'] = rows
                tool_health_out.value = _health_html(rows, conditions, note)
                repair_tools_btn.disabled = not broken
            except Exception as problem:
                logging.exception('tool health check failed')
                tool_health_out.value = (
                    f'<span style="color:#d32f2f;">The check itself failed: '
                    f'{html.escape(str(problem))}</span>')
            finally:
                _health_state['running'] = False
                check_tools_btn.disabled = False

        threading.Thread(target=work, daemon=True).start()

    def _repair_tools(button=None):
        """Put right what the check found, and prove it afterwards.

        Only what the check actually named: a repair is not a reinstall of
        everything, and a tool that answered correctly is left alone.
        """
        if _health_state['running']:
            return
        rows = [r for r in _health_state.get('rows') or [] if r.repair]
        if not rows:
            return
        _health_state['running'] = True
        repair_tools_btn.disabled = True
        check_tools_btn.disabled = True

        def work():
            from delfin import qm_health

            told = []
            try:
                for row in rows:
                    command = qm_health.repair_command(row.name, row.repair)
                    told.append(f'{row.label}: {qm_health.REPAIRS.get(row.repair, row.repair)}')
                    if command:
                        told.append('  ' + ' '.join(str(part) for part in command))
                    tool_health_out.value = (
                        '<pre style="font-size:12px;">' +
                        html.escape('\n'.join(told)) + '</pre>')
                    answer = qm_health.repair_tool(row.name, row.repair)
                    # What the installer itself said. Without it a repair that
                    # achieved nothing reads as "std2 still does not: not
                    # found" and the reason -- a missing compiler, no network,
                    # a prerequisite it refused over -- stays in a buffer
                    # nobody sees.
                    for line in (answer.get('lines') or [])[-40:]:
                        told.append('    ' + str(line))
                    told.append('  ' + str(answer.get('status') or ''))
                conditions = qm_health.probe_environment()
                after = qm_health.check_tools(
                    [r.name for r in rows], depth='answer', timeout=90.0)
                _health_state['rows'] = after
                tool_health_out.value = (
                    _health_html(after, conditions,
                                 'After the repair. Check tools again for the '
                                 'whole list.')
                    + '<pre style="font-size:11px;color:#607d8b;">'
                    + html.escape('\n'.join(told)) + '</pre>')
            except Exception as problem:
                logging.exception('tool repair failed')
                tool_health_out.value = (
                    f'<span style="color:#d32f2f;">The repair failed: '
                    f'{html.escape(str(problem))}</span>')
            finally:
                _health_state['running'] = False
                check_tools_btn.disabled = False
                repair_tools_btn.disabled = False

        threading.Thread(target=work, daemon=True).start()

    return Handlers(
        refresh_qm_status=_refresh_qm_status,
        check_tools=_check_tools,
        repair_tools=_repair_tools,
    )
