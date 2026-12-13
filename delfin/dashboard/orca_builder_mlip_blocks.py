"""The ORCA builder's MLIP job planning: the ``%method`` / ``%goat`` blocks.

Extracted from ``tab_orca_builder.create_tab`` so that function stays within
its size budget (``tests/fixtures/module_size_budget.txt`` on main).  No
behaviour moved with it: every method below is the nested function of the
same name, verbatim, with the names it closed over replaced by attributes on
``self``.

``GoatBlocks`` receives the widgets and the tab state it reads -- a standing
view of the caller's own objects, not a copy, so a write to
``self.state['last_auto_method']`` lands in the tab's state exactly as
before -- plus the three helpers it calls back into.
"""

import re
from pathlib import Path

from .mlip_method import (
    MLIP_CPU_WORKER_CAP, MLIP_MODELS,
    check_method, ext_params, goat_block, goat_plan, goat_workers,
    method_block, provenance as mlip_method_provenance, solvent_params,
)
from .mlip_preopt import (
    build_inputs, check, preview_text as mlip_preview_text,
    provenance as mlip_provenance, read_final_input,
)


class GoatBlocks:
    """The block tracking and the planned worker count of one builder tab.

    ``generate_orca_input``, ``mlip_paths`` and ``mlip_progext_usable`` are
    the tab's own, passed in because the blocks are built from the same final
    input and the same resolved tool paths as everything else the tab writes.
    """

    def __init__(self, *, state, orca_level, orca_job_type, orca_job_name,
                 orca_preview, orca_solvent, orca_solvation_type, orca_pal,
                 orca_method, orca_charge, orca_multiplicity,
                 orca_mlip_preopt, orca_mlip_note, orca_mlip_combined,
                 orca_mlip_header,
                 generate_orca_input, mlip_paths, mlip_progext_usable,
                 input_structure_elements,
                 resolve_progext, detect_orca_mlips, get_git_commit_info,
                 mlip_note_text, mlip_install_hint):
        self.state = state
        self.orca_level = orca_level
        self.orca_job_type = orca_job_type
        self.orca_job_name = orca_job_name
        self.orca_preview = orca_preview
        self.orca_solvent = orca_solvent
        self.orca_solvation_type = orca_solvation_type
        self.orca_pal = orca_pal
        self.orca_method = orca_method
        self.orca_charge = orca_charge
        self.orca_multiplicity = orca_multiplicity
        self.orca_mlip_preopt = orca_mlip_preopt
        self.orca_mlip_note = orca_mlip_note
        self.orca_mlip_combined = orca_mlip_combined
        self.orca_mlip_header = orca_mlip_header
        self.generate_orca_input = generate_orca_input
        # Stored under the names the moved bodies already call: their own
        # `_mlip_paths` / `_mlip_progext_usable`, now reached through self.
        self._mlip_paths = mlip_paths
        self._mlip_progext_usable = mlip_progext_usable
        self._input_structure_elements = input_structure_elements
        # Injected, never imported here: the tab imports these names
        # unqualified precisely so a test can monkeypatch them on
        # tab_orca_builder, and a second binding in this module would sit
        # outside that patch (the tab's import carries the same note).
        self.resolve_progext = resolve_progext
        self.detect_orca_mlips = detect_orca_mlips
        self.get_git_commit_info = get_git_commit_info
        # The Level note's two text helpers, owned by LevelNote: the pre-opt
        # note and the Level note word their reasons the same way, so they
        # share one implementation rather than a copy.
        self._mlip_note_text = mlip_note_text
        self._mlip_install_hint = mlip_install_hint

    # ---- the methods below are the tab's, unchanged -----------------------

    def _mlip_safe_job_name(self):
        """The same name _save_orca_job writes, from the same characters."""
        job_name = self.orca_job_name.value.strip()
        return ''.join(c for c in job_name if c.isalnum() or c in ('_', '-'))

    def _mlip_final_text(self):
        """The text the MLIP step reads: the preview, else the generated one.

        The same rule the tab already follows -- SAVE and CHECK INP build
        from the fields when the preview is empty -- so the MLIP half reads
        the same final input the rest of the tab acts on.
        """
        return self.orca_preview.value.strip() or self.generate_orca_input()

    def _unstamped_note(self, held):
        """The warning for a held value that cannot say where it came from.

        Hold writes the structure down with the value, so which molecule the
        numbers belong to is knowable and the value is simply left out when it
        is the wrong one.  A value from before that -- one restored with an
        older session -- carries numbers and nothing else, and there is no way
        to tell.  Those are still written, because refusing them would throw
        away every constraint a returning user had, and the old warning stands
        over them: it is the one case where the reader has to check.
        """
        blocks = self.state.get('xyz_blocks') or []
        shown = int(self.state.get('xyz_view_idx', 0))
        blind = [c for c in held if not c.get('structure')]
        if not (blind and len(blocks) > 1 and shown != 0):
            return ''
        return (f'# Held in the editor on {blocks[shown][0]}, while this\n'
                f'# input reads {blocks[0][0]}. Check the atom numbers.\n')

    def _block_in_text(self, name, text):
        """The ``%<name>`` block of *text*, or '' when it carries none."""
        m = re.search(rf'%{name}\b.*?\nend|%{name}\b.*?end', str(text or ''),
                      flags=re.DOTALL | re.IGNORECASE)
        return m.group(0) if m else ''

    def _block_body(self, block):
        """*block* without blank lines, for comparing two of them by content."""
        return '\n'.join(line for line in str(block or '').splitlines()
                         if line.strip())

    def _adopt_stored_blocks_as_auto(self, text):
        """Take the generated blocks out of a stored body, as the tab's own.

        A template's ``inp_body`` is the preview it was saved from, so the
        ``%method`` / ``%goat`` in it was written by this tab unless the user
        typed one.  A block that is what this tab generates for *some* job of
        the stored level is a leftover of the settings the template was saved
        with -- a ``%goat`` left at OPT, a ``%method`` left at DFT -- and not
        hand work: it is recorded as auto and taken out here, because the
        fields being applied do not generate it.  A block the tab would never
        write (another plugin, the user's own options) is theirs and stays.

        Returns the body with the auto blocks removed, and the anchors set.
        """
        # %goat: one of the blocks the planner writes at this level (the
        # worker counts of PAL 0..cap). The block itself is kept as the
        # anchor, so a refresh that sees it again still treats it as auto.
        held_goat = self._block_in_text('goat', text)
        if held_goat and not self.state.get('last_auto_goat'):
            if self._goat_block_is_a_plan(held_goat):
                self.state['last_auto_goat'] = held_goat
                if not self._build_goat_block():
                    text = self._drop_block(text, held_goat)
        # %method: the block the builder writes when the ProgExt it resolves
        # can be started -- that is the only one it ever writes.
        held_method = self._block_in_text('method', text)
        if held_method and not self.state.get('last_auto_method'):
            if self._method_block_is_a_plan(held_method):
                self.state['last_auto_method'] = held_method
                if not self._build_method_block():
                    text = self._drop_block(text, held_method)
        return text

    def _drop_block(self, text, block):
        """*text* without its first *block*, and without the blank line it left."""
        at = text.find(block)
        if at < 0:
            return text
        return (text[:at].rstrip('\n') + '\n\n'
                + text[at + len(block):].lstrip('\n'))

    def _goat_block_is_a_plan(self, block):
        """Whether *block* is a ``%goat`` the tab plans, not one the user wrote.

        The planner only ever writes ``nworkers``, so a block with any other
        option (``maxen``, ``ntemps`` ...) is the user's.  A block with just
        ``nworkers N`` is the tab's when N is a value the planner produces for
        a PAL within its cap.
        """
        body = [line.strip() for line in self._block_body(block).splitlines()[1:-1]
                if line.strip()]
        if len(body) != 1 or not body[0].lower().startswith('nworkers'):
            return False
        try:
            nworkers = int(body[0].split(None, 1)[1])
        except (IndexError, ValueError):
            return False
        return any(goat_workers(pal) == nworkers
                   for pal in range(0, MLIP_CPU_WORKER_CAP + 1))

    def _method_block_is_a_plan(self, block):
        """Whether *block* is the ``%method`` the builder writes at MLIP.

        The builder writes it for one thing: an absolute ProgExt it resolved
        from :data:`MLIP_MODELS`, with the Ext_Params it builds for that model.
        A block naming another plugin (or one no ProgExt resolves to) is the
        user's own, and stays theirs.
        """
        for backend in MLIP_MODELS.values():
            try:
                progext = self.resolve_progext(backend)
            except Exception:
                progext = None
            if not self._mlip_progext_usable(progext):
                continue
            if f'ProgExt "{progext}"' in self._block_body(block):
                return True
        return False

    def _build_method_block(self):
        """The %method block at MLIP, or '' at DFT or without a usable ProgExt.

        ProgExt must be absolute (orca-mlips resolves from its own working
        directory), so an unusable one is not written at all: ORCA would fail
        on the input rather than silently run something else. SAVE and
        SUBMIT refuse first -- this helper builds only what is safe.
        """
        if self.orca_level.value != 'MLIP':
            return ''
        paths = self._mlip_paths(fresh=True)
        progext = paths.get('progext')
        if not self._mlip_progext_usable(progext):
            return ''
        solvent_info = solvent_params(
            self.orca_solvent.value if self.orca_solvation_type.value != 'None' else None,
            paths.get('xtb_cmd'))
        params = ext_params('AIMNet2', solvent_info,
                            paths.get('xtb_cmd'), 'cpu')
        return method_block(progext, params)

    def _build_goat_block(self):
        """The %goat block at MLIP+GOAT, or '' for every other job.

        A GOAT input without one runs GOAT's own default worker count, which
        is not what this tab planned: the block is the planned worker count
        (:func:`goat_workers`: PAL, within the CPU cap) and it is written for
        every MLIP GOAT, so the saved input says how many model processes it
        starts.  ``%pal nprocs`` carries the same number -- see
        :func:`_goat_plan`.
        """
        if self.orca_level.value != 'MLIP':
            return ''
        if str(self.orca_job_type.value or '').strip().upper() != 'GOAT':
            return ''
        return goat_block(self.orca_pal.value)

    def _goat_plan(self):
        """``(nprocs, workers)`` for the current job, or None when not MLIP+GOAT.

        At MLIP+GOAT the two are one number, as on the CONTROL path: with
        ``%pal nprocs 40`` over 8 workers a GOAT did not finish in 25 min,
        with ``nprocs 8`` it finished in 9.5 min
        (docs/MLIP_GOAT_GPU.md:306).  So the planned worker count is written
        into %pal too.  Every other job keeps the PAL field.
        """
        if self.orca_level.value != 'MLIP':
            return None
        if str(self.orca_job_type.value or '').strip().upper() != 'GOAT':
            return None
        try:
            return goat_plan(self.orca_pal.value)
        except ValueError:
            return None

    def _mlip_inputs(self):
        """The two inputs (MLIP, then the user's DFT), or None when refused."""
        parsed = read_final_input(self._mlip_final_text())
        paths = self._mlip_paths()
        verdict = self._mlip_check(parsed, paths)
        if not verdict.allowed:
            return None
        basename = self._mlip_safe_job_name()
        return build_inputs(
            self._mlip_final_text(), basename=basename,
            progext=paths['progext'], xtb_cmd=paths['xtb_cmd'],
            device='cpu', backend='aimnet2')

    def _mlip_check(self, parsed, paths):
        """check() with the xtb this tab found, so a missing one is said."""
        return check(parsed, self._input_structure_elements(),
                     xtb_cmd=paths.get('xtb_cmd'), xtb_known=True)

    def _mlip_method_check(self):
        """check_method for the current job, or None at DFT.

        Errors block save/submit; warnings are shown but do not block.
        """
        if self.orca_level.value != 'MLIP':
            return None
        elements = self._input_structure_elements()
        verdict = check_method(
            self.orca_method.value, self.orca_job_type.value, elements,
            self.orca_charge.value, self.orca_multiplicity.value)
        if not verdict.ok:
            for error in verdict.errors:
                print(f'Error: {error}')
            return None
        for warning in verdict.warnings:
            print(f'Warning: {warning}')
        return verdict

    def _mlip_method_provenance_record(self, job_type, inp_content=None):
        """The mlip_method provenance record for the input being saved.

        ``inp_content`` is the text being saved: when it carries a
        ``%method`` block, its ``Ext_Params`` string is what the record
        keeps -- the record describes the job that was written, so a
        hand-edited parameter (``--device cuda`` instead of the built
        ``--device cpu``) is recorded as it is in the input, not as the
        tab would have built it.
        """
        paths = self._mlip_paths(fresh=True)
        detected = self.detect_orca_mlips()
        solvent_info = solvent_params(
            self.orca_solvent.value if self.orca_solvation_type.value != 'None' else None,
            paths.get('xtb_cmd'))
        written = self._mlip_ext_params_in(inp_content)
        # The device belongs to the input being saved: a hand-edited
        # --device lands in the record, the built 'cpu' stays the default.
        device = 'cpu'
        if written is not None:
            held = re.search(r'--device\s+(\S+)', written)
            if held:
                device = held.group(1)
        record = mlip_method_provenance(
            self.orca_method.value, job_type, paths['progext'],
            detected.get('version') or None, device, solvent_info,
            xtb_cmd=paths.get('xtb_cmd'))
        if written is not None:
            record['ext_params'] = written
        return record

    def _mlip_ext_params_in(self, inp_content):
        """The ``Ext_Params`` string in the saved text, or None."""
        if not inp_content:
            return None
        held = re.search(r'%method\b.*?\nend|%method\b.*?end',
                         inp_content, flags=re.DOTALL | re.IGNORECASE)
        if not held:
            return None
        params = re.search(r'Ext_Params\s+"([^"]*)"',
                           held.group(0), flags=re.IGNORECASE)
        return params.group(1) if params else None

    def _mlip_provenance_record(self):
        parsed = read_final_input(self._mlip_final_text())
        paths = self._mlip_paths()
        detected = self.detect_orca_mlips()
        model_version = detected.get('version') or None
        return mlip_provenance(
            parsed, backend='aimnet2', model_version=model_version,
            progext=paths['progext'], xtb_cmd=paths['xtb_cmd'],
            device='cpu', delfin_commit=self.get_git_commit_info())

    def _mlip_show(self, text):
        """Show the read-only box with *text*, or hide it (and its header) for None."""
        shown = text is not None
        self.orca_mlip_combined.value = text or ''
        self.orca_mlip_combined.layout.display = 'flex' if shown else 'none'
        self.orca_mlip_header.layout.display = 'block' if shown else 'none'

    def _mlip_fill_box(self):
        """Rebuild the box from the current final text; hide it when that fails."""
        try:
            inputs = self._mlip_inputs()
        except ValueError as exc:
            self._mlip_show(None)
            self.orca_mlip_note.value = self._mlip_note_text(
                str(exc), 'the box fills once the job has a name')
            return None
        self._mlip_show(mlip_preview_text(inputs) if inputs is not None else None)
        return inputs

    def _mlip_on_toggle(self, change=None):
        """Tick -> fill and show the combined input; untick -> hide it."""
        new_value = change.get('new') if isinstance(change, dict) else None
        if not new_value:
            self._mlip_show(None)
            return
        paths = self._mlip_paths(fresh=True)
        if not self._mlip_progext_usable(paths['progext']):
            # Unticked but NOT disabled: ticking again looks again, so an
            # orca-mlips installed meanwhile is found without a restart.
            self.orca_mlip_preopt.value = False
            self._mlip_show(None)
            self.orca_mlip_note.value = self._mlip_install_hint()
            return
        verdict = self._mlip_check(read_final_input(self._mlip_final_text()), paths)
        try:
            inputs = self._mlip_inputs()
        except ValueError as exc:
            # No job name yet: keep the tick, say what is missing; naming the
            # job refreshes the box (orca_job_name is observed).
            self._mlip_show(None)
            self.orca_mlip_note.value = self._mlip_note_text(
                str(exc), 'the box fills once the job has a name')
            return
        if inputs is None:
            self._mlip_show(None)
            self.orca_mlip_preopt.value = False
            return
        self.orca_mlip_note.value = self._mlip_note_text(
            '', ' '.join(verdict.warnings))
        self._mlip_show(mlip_preview_text(inputs))

    def _mlip_refresh(self, _change_event=None, fresh=False):
        """Re-read the FINAL preview text and say whether the MLIP step runs.

        The preview is the user's own job and is never touched: this only
        reads it.  Not allowed -> the box is disabled and unticked and the
        reasons are shown; allowed -> the box is enabled and stays unticked
        until the user ticks it.
        """
        if self.orca_level.value == 'MLIP':
            # The level wins: the whole job runs on the model, so no
            # pre-optimisation is possible and a later refresh must not
            # re-enable the checkbox just because the structure is allowed.
            self.orca_mlip_preopt.disabled = True
            self.orca_mlip_preopt.value = False
            # One note only: the shared Level note says why, so the pre-opt
            # note stays hidden here -- a refresh before the Level switch
            # may have left its verdict in it.
            self.orca_mlip_note.value = ''
            self.orca_mlip_note.layout.display = 'none'
            self._mlip_show(None)
            return
        paths = self._mlip_paths(fresh=fresh)
        if not self._mlip_progext_usable(paths['progext']):
            # Not disabled: the next tick looks for orca-mlips again.
            self.orca_mlip_preopt.value = False
            self.orca_mlip_note.value = self._mlip_install_hint()
            return
        parsed = read_final_input(self._mlip_final_text())
        verdict = self._mlip_check(parsed, paths)
        if not verdict.allowed:
            self.orca_mlip_preopt.disabled = True
            self.orca_mlip_preopt.value = False
            self._mlip_show(None)
        else:
            self.orca_mlip_preopt.disabled = False
        self.orca_mlip_note.value = self._mlip_note_text(
            ' '.join(verdict.reasons), ' '.join(verdict.warnings))
        if verdict.allowed and self.orca_mlip_preopt.value:
            # Ticked: the box follows every change of the input, so what it
            # shows is what SAVE writes.
            self._mlip_fill_box()



def mlip_progext_usable(progext):
    """Whether a ProgExt path names something that exists.

    Absolute, because orca-mlips resolves a relative one from its own working
    directory rather than the job's -- the same rule the tab applied when this
    was a nested function.
    """
    return bool(progext) and Path(progext).is_absolute() \
        and Path(progext).exists()


def mlip_paths(state, resolve_progext, find_tool_executable, fresh=False):
    """The orca-mlips / xtb paths, cached in ``state['mlip_paths']``.

    Resolution is expensive (resolve_progext may start a python), so a path
    that was FOUND lives in the tab state and is not looked up on every
    keystroke.  A path that was NOT found is never kept as an answer: every
    tick, CHECK INP and SAVE (fresh=True) looks again, so a tool the user
    installs while the dashboard runs is seen without a restart.

    The two lookups are passed in rather than imported: the tab imports
    them unqualified so tests can monkeypatch them there.
    """
    paths = state.get('mlip_paths') or {}
    finders = {
        'progext': lambda: resolve_progext('aimnet2'),
        'xtb_cmd': lambda: find_tool_executable('xtb'),
    }
    usable = {
        'progext': mlip_progext_usable,
        'xtb_cmd': lambda value: bool(value) and Path(value).exists(),
    }
    for key, find in finders.items():
        if key not in paths or (fresh and not usable[key](paths[key])):
            paths[key] = find()
    state['mlip_paths'] = paths
    return paths
