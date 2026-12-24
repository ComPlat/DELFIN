"""The ORCA builder's %geom and %constraints blocks.

Extracted from ``tab_orca_builder.create_tab`` so that function stays within
its size budget.  No behaviour moved with it: both methods are the nested
functions of the same name, verbatim, with the names they closed over
replaced by attributes on ``self``.

The two belong together: a saddle search wants a Hessian line and the
editor's holds want a Constraints section, and ORCA reads exactly one %geom
-- so the constraints are built as a %geom block and folded into the one the
geometry builder returns.
"""

from .mlip_method import MLIP_JOB_TYPES, geom_lines


class InputBlocks:
    """The %geom / %constraints half of the input this tab writes."""

    def __init__(self, *, state, orca_level, orca_job_type,
                 input_structure_elements, input_structure_atom_count,
                 unstamped_note, orca_constraint):
        self.state = state
        self.orca_level = orca_level
        self.orca_job_type = orca_job_type
        self._input_structure_elements = input_structure_elements
        self._input_structure_atom_count = input_structure_atom_count
        self._unstamped_note = unstamped_note
        # The constraint word/arity table, from the tab's own scope.
        self._ORCA_CONSTRAINT = orca_constraint

    # ---- the methods below are the tab's, unchanged -----------------------

    def _build_geom_block(self):
        """One %geom, carrying whatever wants to be in it.

        ORCA reads one; two in an input is one of them silently thrown away.
        A saddle search needs a Hessian to know which mode to climb, and the
        editor's holds need a Constraints section, and both live here.
        """
        wants_ts = 'OPTTS' in str(self.orca_job_type.value or '').upper()
        held = self._build_constraints_block()
        if self.orca_level.value == 'MLIP':
            # Measured on real ORCA 6.1.1 (SLURM 9383659): Calc_Hess alone
            # aborts in orca_propint -- both lines are required, in ONE block.
            ts_lines = geom_lines(self.orca_job_type.value) \
                if self.orca_job_type.value in MLIP_JOB_TYPES else []
            if not ts_lines and not held:
                # No Hessian lines and no holds: an empty "%geom\nend" is
                # not written at all -- ORCA reads it, but a refresh that
                # keeps inserting one accumulates blocks that mean nothing.
                return ''
            if held:
                body = held.split('%geom Constraints\n', 1)
                note = body[0] if len(body) == 2 else ''
                inside = ['  Constraints'] + [
                    line for line in body[1].splitlines()
                    if line.strip() and line.strip() != 'end'] + ['  end'] \
                    if len(body) == 2 else []
                head = ''.join(f'\n  {line}\n' for line in ts_lines)
                return note + '%geom\n' + head + '\n'.join(inside) + '\nend'
            return '%geom\n' + ''.join(
                f'  {line}\n' for line in ts_lines) + 'end'
        if not wants_ts:
            return held
        note = ''
        inside = []
        if held:
            # The notes come out with it; they are comment lines and belong
            # above the block rather than inside it.
            body = held.split('%geom Constraints\n', 1)
            if len(body) == 2:
                note = body[0]
                inside = ['  Constraints'] + [
                    line for line in body[1].splitlines()
                    if line.strip() and line.strip() != 'end'] + ['  end']
        # An initial Hessian, because a saddle search that does not know which
        # mode to climb is an ordinary optimisation with a worse convergence
        # criterion.  Recalculated every five steps: the mode being followed
        # changes character as the structure moves, and a Hessian from the
        # starting guess stops describing it.
        return (note + '%geom\n  Calc_Hess true\n  Recalc_Hess 5\n'
                + ('\n'.join(inside) + '\n' if inside else '') + 'end')

    def _build_constraints_block(self):
        """The coordinates held in the editor, in ORCA's own syntax.

        Only the ones held exactly -- Hold in "fix" mode. A "pull" is a spring
        the browser relaxes against while a structure is being dragged; it has
        no counterpart in a geometry optimisation, and writing it as a
        constraint would claim something nobody asked for.

        The atom numbers are the ones on the atoms in the viewer: ORCA counts
        from zero, and so does the numbering.
        """
        held = [c for c in (self.state.get('constraints') or [])
                if c.get('mode') == 'fix']
        if not held:
            return ''
        # And only the ones set on the structure this input actually reads.
        # A held value names atoms by number and nothing else, so it means
        # something about every structure with that many atoms: a C-C held at
        # 1.700 A on a cyclobutane went into a benzene's input as
        # "{ B 0 1 1.7000 C }", both being twelve atoms, and pulled an
        # aromatic bond a third of an angstrom out of the ring.  There was a
        # comment above it saying so, addressed to a program that does not
        # read comments.  The element column is what tells two structures
        # apart, and Hold writes it down with the value.
        elsewhere = [c for c in held
                     if c.get('structure')
                     and tuple(c['structure']) != self._input_structure_elements()]
        held = [c for c in held if c not in elsewhere]
        # A held value names atoms by number, and the numbers belong to the
        # structure it was set on. Held between atoms 0 and 2 of a water and
        # then asked of a two-atom CO, "{ B 0 2 1.5000 C }" reaches ORCA, which
        # stops on it. Anything naming an atom this input does not have is left
        # out and said out loud rather than written down.
        reads = self._input_structure_atom_count()
        dropped = 0
        if reads:
            keep = [c for c in held
                    if all(0 <= int(i) < reads for i in (c.get('atoms') or []))]
            dropped = len(held) - len(keep)
            held = keep
        if not held:
            said = ''
            if elsewhere:
                blocks = self.state.get('xyz_blocks') or []
                reads = blocks[0][0] if blocks else 'this structure'
                said += (f'# {len(elsewhere)} held value(s) were set on another '
                         f'structure and are left out:\n'
                         f'# this input reads {reads}. Hold them again while '
                         f'that one is on screen.\n')
            if dropped:
                said += (f'# {dropped} held value(s) name atoms this structure '
                         f'does not have, and are left out.\n')
            return said
        lines = []
        for entry in held:
            word, wanted = self._ORCA_CONSTRAINT.get(entry.get('kind'), ('', 0))
            atoms = list(entry.get('atoms') or [])
            if not word or len(atoms) != wanted:
                continue
            lines.append('    { %s %s %.4f C }' % (
                word, ' '.join(str(int(i)) for i in atoms),
                float(entry.get('value') or 0.0)))
        if not lines:
            return ''
        note = ''
        if elsewhere:
            blocks = self.state.get('xyz_blocks') or []
            reads = blocks[0][0] if blocks else 'this structure'
            note = (f'# {len(elsewhere)} held value(s) were set on another '
                    f'structure and are left out:\n'
                    f'# this input reads {reads}. Hold them again while that '
                    f'one is on screen.\n')
        note += self._unstamped_note(held)
        if dropped:
            note += (f'# {dropped} more held value(s) name atoms this structure '
                     f'does not have, and are left out.\n')
        return note + '%geom Constraints\n' + '\n'.join(lines) + '\n  end\nend'

