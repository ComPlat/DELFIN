"""Multiplicity stands in the ORCA builder's right column.

Charge and Multiplicity were 200 px wide while every other field of the
builder's two-column block is 250 px, so the second field of the Charge row
started 50 px further left than Job Type, Dispersion, Aux Basis, Solvent and
MaxCore below it.  A row's second field starts at the first field's width
plus the row gap, so equal widths (and equal label widths) mean the same
start (both rows come from the same ``_row``, so the gap is the same).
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


def _label_width(widget):
    return widget.style.description_width


@pytest.mark.parametrize('lower', ['orca_method', 'orca_basis', 'orca_pal'])
def test_the_charge_row_starts_its_second_field_where_the_rows_below_do(built, lower):
    widgets, tab, refs = built
    charge_row = _row_of(widgets, tab, refs['orca_charge'])
    other_row = _row_of(widgets, tab, refs[lower])

    first, second = charge_row.children[:2]
    other_first, other_second = other_row.children[:2]
    assert second is refs['orca_multiplicity']

    assert first.layout.width == other_first.layout.width
    assert _label_width(first) == _label_width(other_first)
    assert _label_width(second) == _label_width(other_second)


def test_charge_and_multiplicity_are_as_wide_as_the_fields_below(built):
    _widgets, _tab, refs = built
    width = refs['orca_method'].layout.width
    assert refs['orca_charge'].layout.width == width
    assert refs['orca_multiplicity'].layout.width == refs['orca_job_type'].layout.width
