"""The MLIP pre-optimisation checkbox stands in its own row.

Variant A of the pre-optimisation layout: the Method | Job Type row holds
exactly the two dropdowns like every other row of the builder, and the
checkbox sits in a row of its own directly below it, its left slot as wide
as orca_method so the checkbox starts on the same x as Job Type, Dispersion
and Solvent.  The note follows the checkbox row, also in the right column.

Row geometry, machine-independent: a row's second field starts at the first
field's width plus the row gap, so equal slot width means the same start.
"""
import tempfile
from pathlib import Path

import pytest

from delfin.dashboard import tab_orca_builder


@pytest.fixture
def built():
    widgets = pytest.importorskip('ipywidgets')
    from delfin.dashboard.context import DashboardContext

    tmp = Path(tempfile.mkdtemp())
    ctx = DashboardContext(calc_dir=tmp / 'calc', archive_dir=tmp / 'archive',
                           office_dir=tmp / 'office')
    ctx.run_js = lambda _script: None
    tab, refs = tab_orca_builder.create_tab(ctx)
    return widgets, tab, refs


def _row_of(widgets, root, member):
    stack = [root]
    while stack:
        node = stack.pop()
        children = getattr(node, 'children', ())
        if isinstance(node, widgets.HBox) and any(c is member for c in children):
            return node
        stack.extend(children)
    raise AssertionError(f'no row holds {member.description!r}')


def _left_pane_rows(widgets, tab, job_type_row):
    stack = [tab]
    while stack:
        node = stack.pop()
        children = getattr(node, 'children', ())
        if any(c is job_type_row for c in children):
            return children
        stack.extend(children)
    raise AssertionError('left pane not found')


def test_job_type_row_holds_exactly_method_and_job_type(built):
    widgets, tab, refs = built
    row = _row_of(widgets, tab, refs['orca_job_type'])
    assert list(row.children) == [refs['orca_method'], refs['orca_job_type']]


def test_preopt_has_its_own_row_with_slot_first(built):
    widgets, tab, refs = built
    assert 'orca_preopt_slot' in refs, 'refs must expose orca_preopt_slot'
    row = _row_of(widgets, tab, refs['orca_mlip_preopt'])
    assert list(row.children) == [refs['orca_preopt_slot'],
                                  refs['orca_mlip_preopt']]
    assert row is not _row_of(widgets, tab, refs['orca_job_type'])


def test_slot_is_as_wide_as_orca_method(built):
    widgets, tab, refs = built
    slot = refs['orca_preopt_slot']
    assert slot.layout.width == refs['orca_method'].layout.width
    assert slot.layout.width == '250px'


def test_preopt_row_sits_between_job_type_row_and_note(built):
    widgets, tab, refs = built
    job_type_row = _row_of(widgets, tab, refs['orca_job_type'])
    rows = _left_pane_rows(widgets, tab, job_type_row)
    preopt_row = _row_of(widgets, tab, refs['orca_mlip_preopt'])
    note = refs['orca_mlip_note']
    assert rows.index(preopt_row) == rows.index(job_type_row) + 1
    assert rows.index(note) == rows.index(preopt_row) + 1
