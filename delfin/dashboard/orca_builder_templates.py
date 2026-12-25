"""The ORCA builder's template fields: save, load and delete a job template.

Extracted from ``tab_orca_builder.create_tab`` so that function stays within
its size budget.  No behaviour moved with it: every method is the nested
function of the same name, verbatim, with the names it closed over replaced
by attributes on ``self``.

``_TEMPLATE_FIELDS`` is the tab's list of ``(key, widget)`` pairs and stays
in the tab -- it is the definition of what a template holds, read by the
layout as well.  The three template functions of ``delfin.user_settings`` are
injected rather than imported, on the same rule the tab follows for the other
patchable names: one binding, in the module the tests reach for.
"""

import html

from .orca_builder_views import BuilderView


class Templates(BuilderView):
    """Save / load / delete of the builder's job templates."""

    #: The tab's list under the name the moved bodies read it by. Only this
    #: one differs in SPELLING; the keywords stay as the tab passes them.
    aliases = {'template_fields': '_TEMPLATE_FIELDS'}

    def __init__(self, *, state, widgets, template_fields, load_orca_templates,
                 save_orca_template, delete_orca_template,
                 orca_template_status, orca_template_dd, orca_template_name,
                 orca_template_save_dialog, orca_template_save_btn=None,
                 orca_template_load_btn, orca_template_delete_btn,
                 orca_template_delete_dialog, orca_template_delete_prompt,
                 orca_preview, orca_level, level_switch, level_note, blocks,
                 build_keyword_line, build_coord_block, update_orca_preview,
                 strip_coord_block):
        # Everything else is bound once, in BuilderView, under the spelling
        # the bodies moved out of the tab call it by (`aliases` above).
        # ``strip_coord_block`` is a pure text helper of the tab's own module
        # (it cannot be imported here -- the tab imports this module, so that
        # way is circular). ``orca_template_save_btn`` is named by the tab's
        # signature for symmetry, read by no method below, and not kept either
        # -- exactly as before this refactor.
        self._keep_scope(
            locals(), drop=('level_switch', 'level_note', 'blocks',
                            'build_keyword_line', 'build_coord_block',
                            'orca_template_save_btn'))
        # The four below are bound after it, in the order they held before this
        # refactor. The two input builders a template re-applies keep their
        # underscore, and a template applies a level and records which blocks
        # were the tab's own -- so those two are reached through the objects
        # that own them rather than kept whole.
        self._build_keyword_line = build_keyword_line
        self._build_coord_block = build_coord_block
        self._set_level = level_switch._set_level
        self._mlip_level_note_compose = level_note._mlip_level_note_compose
        self._adopt_stored_blocks_as_auto = blocks._adopt_stored_blocks_as_auto
        self._build_method_block = blocks._build_method_block
        self._build_goat_block = blocks._build_goat_block

    # ---- the methods below are the tab's, unchanged -----------------------

    def _set_template_status(self, message='', color='#555'):
        self.orca_template_status.value = (
            f'<span style="color:{color};">{message}</span>' if message else ''
        )

    def _show_save_dialog(self, show):
        self.orca_template_save_dialog.layout.display = 'flex' if show else 'none'

    def _show_delete_dialog(self, show):
        self.orca_template_delete_dialog.layout.display = 'flex' if show else 'none'

    def _refresh_template_dd(self, select=None):
        names = sorted(self.load_orca_templates().keys())
        current = select if select is not None else self.orca_template_dd.value
        self.orca_template_dd.options = names
        if names:
            self.orca_template_dd.value = current if current in names else names[0]
        self.orca_template_load_btn.disabled = not names
        self.orca_template_delete_btn.disabled = not names

    def _collect_template_payload(self):
        payload = {key: widget.value for key, widget in self._TEMPLATE_FIELDS}
        # Also capture whatever the user typed directly into the editable INP
        # preview (manual keyword suffixes, %-blocks, extra lines), minus the
        # coordinate block, so hand edits survive a save/load round-trip.
        payload['inp_body'] = self.strip_coord_block(self.orca_preview.value)
        return payload

    def _apply_template_payload(self, payload):
        skipped = []
        if not isinstance(payload, dict):
            return skipped
        self.state['is_resetting'] = True
        try:
            # The level comes first: at MLIP the method dropdown offers
            # AIMNet2 only, so applying the method before the level would
            # refuse a valid MLIP template method (and at DFT, vice versa).
            level = payload.get('level', 'DFT')
            if level in list(self.orca_level.options):
                self.orca_level.value = level
            self._set_level(self.orca_level.value)
            for key, widget in self._TEMPLATE_FIELDS:
                if key == 'level' or key not in payload:
                    continue
                val = payload[key]
                if isinstance(widget, self.widgets.Dropdown):
                    if val not in widget.options:
                        skipped.append(f'{key}={val!r}')
                        continue
                    widget.value = val
                elif isinstance(widget, self.widgets.Checkbox):
                    widget.value = bool(val)
                elif isinstance(widget, self.widgets.IntText):
                    try:
                        widget.value = int(val)
                    except (TypeError, ValueError):
                        skipped.append(f'{key}={val!r}')
                else:
                    widget.value = '' if val is None else str(val)
        finally:
            self.state['is_resetting'] = False
        # The note belongs to the template's own level: an MLIP template
        # must show the MLIP note, a DFT one must clear it -- even though
        # the apply runs under is_resetting and the observers stay quiet.
        self.state['mlip_level_note_suffix'] = ''
        # _on_level_change() without a change Bunch returns at once -- the
        # note must follow the template's own level, whatever it was.
        self._mlip_level_note_compose()
        body = payload.get('inp_body')
        if isinstance(body, str) and body.strip():
            # Restore the manually edited settings body verbatim and append a
            # fresh coordinate block from the CURRENT coordinates (empty until
            # the user pastes new ones). Set last_auto_keywords so subsequent
            # field edits keep detecting the manual keyword suffix correctly.
            self.state['last_auto_keywords'] = self._build_keyword_line()
            # The body is what the tab itself wrote when the template was
            # saved, coordinate block aside -- so what the tab would build
            # from the applied fields is the auto one. A stored body can carry
            # a block the fields no longer generate (a %goat from a GOAT
            # template whose job type is now OPT, a %method from an MLIP one
            # now at DFT): that block is a leftover of the old settings, not
            # the user's hand work, and it has to be removable the way a
            # generated one is. Anything else in the body is the user's own.
            self.state['last_auto_method'] = self._build_method_block()
            self.state['last_auto_goat'] = self._build_goat_block()
            body = self._adopt_stored_blocks_as_auto(body.rstrip())
            self.orca_preview.value = f'{body}\n\n{self._build_coord_block()}\n'
        else:
            # No stored body (older template) -> full regen from the fields.
            self.orca_preview.value = ''
            self.update_orca_preview()
        return skipped

    def _on_template_save_click(self, _btn=None):
        self._show_delete_dialog(False)
        self.orca_template_name.value = self.orca_template_dd.value or ''
        self._show_save_dialog(True)

    def _on_template_save_confirm(self, _btn=None):
        name = (self.orca_template_name.value or '').strip()
        if not name:
            self._set_template_status('Template name must not be empty.', '#d32f2f')
            return
        try:
            self.save_orca_template(name, self._collect_template_payload())
        except Exception as exc:
            self._set_template_status(f'Could not save template: {html.escape(str(exc))}', '#d32f2f')
            return
        self._show_save_dialog(False)
        self._refresh_template_dd(select=name)
        self._set_template_status(f"Template '{html.escape(name)}' saved.", '#2e7d32')

    def _on_template_save_cancel(self, _btn=None):
        self._show_save_dialog(False)

    def _on_template_load_click(self, _btn=None):
        name = self.orca_template_dd.value
        if not name:
            self._set_template_status('No template selected.', '#d32f2f')
            return
        templates = self.load_orca_templates()
        if name not in templates:
            self._refresh_template_dd()
            self._set_template_status(f"Template '{html.escape(str(name))}' no longer exists.", '#d32f2f')
            return
        skipped = self._apply_template_payload(templates[name])
        if skipped:
            self._set_template_status(
                f"Loaded template '{html.escape(name)}' "
                f"(skipped invalid: {html.escape(', '.join(skipped))}).",
                '#ef6c00',
            )
        else:
            self._set_template_status(f"Loaded template '{html.escape(name)}'.", '#2e7d32')

    def _on_template_delete_click(self, _btn=None):
        name = self.orca_template_dd.value
        if not name:
            self._set_template_status('No template selected.', '#d32f2f')
            return
        self._show_save_dialog(False)
        self.orca_template_delete_prompt.value = (
            f"Delete template '<b>{html.escape(str(name))}</b>'? This cannot be undone."
        )
        self._show_delete_dialog(True)

    def _on_template_delete_confirm(self, _btn=None):
        name = self.orca_template_dd.value
        self._show_delete_dialog(False)
        if not name:
            return
        try:
            self.delete_orca_template(name)
        except Exception as exc:
            self._set_template_status(f'Could not delete template: {html.escape(str(exc))}', '#d32f2f')
            return
        self._refresh_template_dd()
        self._set_template_status(f"Deleted template '{html.escape(str(name))}'.", '#2e7d32')

    def _on_template_delete_cancel(self, _btn=None):
        self._show_delete_dialog(False)

