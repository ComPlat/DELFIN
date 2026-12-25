"""The ORCA builder's Level switch (DFT | MLIP) and its Level note.

Extracted from ``tab_orca_builder.create_tab`` so that function stays within
its size budget.  No behaviour moved with it: every method is the nested
function of the same name, verbatim, with the names it closed over replaced
by attributes on ``self``.

Two small classes rather than one:

* ``LevelSwitch`` applies a Level -- the method options, the greyed-out
  DFT-only fields, and the job-type round trip through GOAT.  It writes into
  ``state`` directly, which is the tab's own dict, not a copy.
* ``LevelNote`` composes the one-sentence note under the Level selector.  It
  reads the level, the solvation widgets and the plan, so those are handed in
  as callables and widgets; nothing here holds a stale reference to a tool.
"""

import html
import re

from .mlip_method import LEVELS, MLIP_JOB_TYPES, MLIP_MODELS, solvent_params


class LevelSwitch:
    """Apply one Level to a builder tab's widgets.

    ``dft_functional`` and ``dft_job_types`` live in ``state``: they are what
    the way back to DFT restores.
    """

    def __init__(self, *, state, method_options, orca_method, orca_job_type,
                 orca_basis, orca_dispersion, orca_ri, orca_aux_basis,
                 orca_autoaux, orca_mlip_preopt, orca_mlip_note,
                 orca_preview, update_orca_preview, build_keyword_line):
        self.state = state
        self.method_options = method_options
        self.orca_method = orca_method
        self.orca_job_type = orca_job_type
        self.orca_basis = orca_basis
        self.orca_dispersion = orca_dispersion
        self.orca_ri = orca_ri
        self.orca_aux_basis = orca_aux_basis
        self.orca_autoaux = orca_autoaux
        self.orca_mlip_preopt = orca_mlip_preopt
        self.orca_mlip_note = orca_mlip_note
        # What a switch has to leave alone and then report on: a hand-written
        # '!' line stays the user's own, so the observer reads the preview.
        self.orca_preview = orca_preview
        self.update_orca_preview = update_orca_preview
        self._build_keyword_line = build_keyword_line

    # ---- the methods below are the tab's, unchanged -----------------------

    def _mlip_job_type_options(self):
        """The job types MLIP covers: the measured table, in its order.

        Not filtered against the dropdown the way the DFT list is: MLIP
        covers GOAT and the DFT list does not, so intersecting the two would
        drop GOAT -- the one type it must offer. The table is the offer.
        """
        return list(MLIP_JOB_TYPES)

    def _set_level(self, level):
        """Apply one Level: method options, greyed-out DFT fields, note.

        The assignments below fire observers, each of which rebuilds the
        preview nested inside this call. None of those rebuilds composes
        the Level note: the user action composes once, at its end, when
        the widgets hold the truth (see _on_level_change). Otherwise a
        nested rebuild -- and the rebuild _on_level_change runs after this
        one -- would compose again and pop the one-shot sentence the drop
        put in the self.state before the single compose ever showed it.
        """
        previous = self.state.get('mlip_nested_rebuild', False)
        self.state['mlip_nested_rebuild'] = True
        try:
            self._apply_level(level)
        finally:
            self.state['mlip_nested_rebuild'] = previous

    def _apply_level(self, level):
        """The widget changes of one Level; _set_level owns the guard."""
        if level == 'MLIP':
            # Only a real functional is worth remembering for the way back:
            # applying an MLIP template twice would otherwise store AIMNet2
            # as the DFT functional, and switching back to DFT would then
            # try to set it against the functional list.
            if self.orca_method.value in self.method_options:
                self.state['dft_functional'] = self.orca_method.value
            self.orca_method.options = list(MLIP_MODELS)
            self.orca_method.value = next(iter(MLIP_MODELS))
            # Reassigning options is what resets value: when the list is
            # unchanged, leave it alone, and when it does change, put the
            # old value back if MLIP still covers it. OPT FREQ survives the
            # round trip instead of falling back to OPT.
            mlip_types = self._mlip_job_type_options()
            if mlip_types != list(self.orca_job_type.options):
                old = self.orca_job_type.value
                self.orca_job_type.options = mlip_types
                self.orca_job_type.value = (
                    old if old in mlip_types else 'OPT')
            for w in (self.orca_basis, self.orca_dispersion, self.orca_ri,
                      self.orca_aux_basis, self.orca_autoaux):
                w.disabled = True
            self.orca_mlip_preopt.disabled = True
            self.orca_mlip_preopt.value = False
            self.orca_mlip_note.value = ''
            self.orca_mlip_note.layout.display = 'none'
        else:
            self.orca_method.options = self.method_options
            self.orca_method.value = self.state.get('dft_functional', 'PBE0')
            dft_types = list(self.state['dft_job_types'])
            if dft_types != list(self.orca_job_type.options):
                old = self.orca_job_type.value
                self.orca_job_type.options = dft_types
                if old in dft_types:
                    self.orca_job_type.value = old
                elif old == 'GOAT':
                    # GOAT exists only as a whole MLIP job here. The DFT
                    # list has no such type, so the switch lands on OPT --
                    # and says so once, rather than silently running a
                    # different job than the one on screen.
                    self.orca_job_type.value = 'OPT'
                    self.state['mlip_level_note_extra'] = (
                        'Level DFT: GOAT does not exist as a DFT job type '
                        'in this tab; Job Type is OPT again.')
            for w in (self.orca_basis, self.orca_dispersion, self.orca_ri,
                      self.orca_aux_basis, self.orca_autoaux):
                w.disabled = False
            self.orca_mlip_preopt.disabled = False
            # Back at DFT the pre-opt note behaves as on main: shown
            # again, and the shared Level note goes empty (its compose
            # does that).
            self.orca_mlip_note.layout.display = 'flex'
            self.state['mlip_level_note'] = ''


    def _on_level_change(self, change=None):
        new_level = change.get('new') if isinstance(change, dict) else None
        if not new_level or self.state.get('is_resetting'):
            return
        self._set_level(new_level)
        # A hand-written '!' line stays the user's own (existing rule); say
        # so, otherwise the switch looks like it did nothing. The warning
        # travels in the one-shot extra key: the compose after the preview
        # rebuild shows it once, with everything else.
        last_auto = self.state.get('last_auto_keywords')
        current = self.orca_preview.value.strip()
        if current:
            m = re.search(r'^(!.*)$', current, re.MULTILINE)
            if m and last_auto and not m.group(1).startswith(last_auto):
                self.state['mlip_level_note_extra'] = (
                                 'Level changed, but the hand-written '
                                 'keyword line was kept.')
        self.update_orca_preview()
        self.state['last_auto_keywords'] = self._build_keyword_line()


class LevelNote:
    """The one sentence under the Level selector, recomputed from scratch.

    ``goat_plan``, ``mlip_paths`` and ``mlip_progext_usable`` are the tab's
    own (the plan and the resolved tool paths); they are callables so the
    note never holds a stale answer from an earlier keystroke.
    """

    def __init__(self, *, state, orca_level, orca_level_note, orca_solvent,
                 orca_solvation_type, orca_pal, goat_plan, mlip_paths,
                 mlip_progext_usable):
        self.state = state
        self.orca_level = orca_level
        self.orca_level_note = orca_level_note
        self.orca_solvent = orca_solvent
        self.orca_solvation_type = orca_solvation_type
        self.orca_pal = orca_pal
        self._goat_plan = goat_plan
        self._mlip_paths = mlip_paths
        self._mlip_progext_usable = mlip_progext_usable

    # ---- the methods below are the tab's, unchanged -----------------------

    def _mlip_install_hint(self):
        return ('orca-mlips not found; install with '
                '`python -m delfin.installer --install orca-mlips` '
                'or set DELFIN_ORCA_MLIPS_PYTHON')

    def _mlip_note_text(self, reasons, warnings):
        amber = '#b8860b'
        parts = [
            f'<span style="color:#d32f2f;">{html.escape(reasons)}</span>'
            if reasons else '',
            f'<span style="color:{amber};">{html.escape(warnings)}</span>'
            if warnings else '',
        ]
        return '<br>'.join(p for p in parts if p)

    def _mlip_level_note_compose(self, extra='', _change=None):
        """One composed Level note, recomputed from scratch each time.

        Nothing carries over between composes. The base sentence comes
        from the level widget, the solvent sentence from the solvation
        widgets and xtb, the hint from whether the runner exists. Two
        sentences travel in one-shot self.state keys that this compose pops
        as it shows them: the suffix a rebuild dropped, and the warning
        about a hand-written keyword line from the level switch. So the
        compose that follows the rebuild which dropped the suffix names
        it, and the very next compose without a drop does not -- the
        note is a property of the action, not of the session. At DFT
        the note is empty. As an observer callback it receives the
        change Bunch in ``_change`` and ignores it.
        """
        if self.state.get('mlip_nested_rebuild'):
            # A nested rebuild inside _set_level does not compose: the
            # user action composes once, at its end, and a second compose
            # here would pop the one-shot sentences and wipe them.
            return
        extra_note = self.state.pop('mlip_level_note_extra', '')
        drop = self.state.pop('mlip_level_note_suffix', '')
        if self.orca_level.value != 'MLIP':
            # At DFT the note is normally empty. A one-shot sentence still
            # gets its one compose: the Level switch that fell back from GOAT
            # to OPT has to say so, and dropping it here would make the job
            # change look like it never happened.
            self.orca_level_note.value = self._mlip_note_text('', extra_note) if extra_note else ''
            return
        if not isinstance(extra, str):
            extra = ''
        # No base sentence: the greyed-out fields carry the level's meaning.
        notes = []
        paths = self._mlip_paths()
        solvent_info = solvent_params(
            self.orca_solvent.value
            if self.orca_solvation_type.value != 'None' else None,
            paths.get('xtb_cmd'))
        if not self._mlip_progext_usable(paths.get('progext')):
            notes.append(self._mlip_install_hint())
        elif solvent_info.stand_in:
            # A stand-in liquid runs instead (e.g. 1,2-dichloroethane on
            # CH2Cl2): one short form, not the long two-sentence warning.
            notes.append('Solvent: 1,2-dichloroethane → CH2Cl2 stand-in '
                         'via xTB ALPB.')
        elif solvent_info.xtb_missing:
            # Short form: the long warning repeats the install instruction
            # the greyed-out fields and the hint already carry.
            notes.append(f'Solvent: {self.orca_solvent.value} requested, '
                         'xTB not found — gas phase.')
        elif solvent_info.warnings:
            notes.extend(solvent_info.warnings)
        elif self.orca_solvation_type.value != 'None' and solvent_info.alpb:
            notes.append(f'Solvent: {self.orca_solvent.value} via xTB ALPB.')
        if extra:
            notes.append(extra)
        # At MLIP+GOAT the input's %pal carries the planned worker count, not
        # whatever stands in the PAL field (see self._goat_plan). A silent rewrite
        # of a resource the user set would be the one thing they cannot see.
        plan = self._goat_plan()
        if plan and plan[0] != self.orca_pal.value:
            notes.append(f'GOAT on the MLIP: %pal set to {plan[0]}, '
                        f'the planned worker count')
        if extra_note:
            notes.append(extra_note)
        if drop:
            notes.append(f'Level MLIP: the extra keywords "{drop}" '
                        f'were dropped.')
        self.orca_level_note.value = self._mlip_note_text(
            '', ' '.join(n for n in notes if n))

