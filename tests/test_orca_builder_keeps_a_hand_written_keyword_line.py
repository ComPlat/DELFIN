"""The ORCA builder keeps a keyword line the user rewrote in the preview.

Writing ``! Opt ExtOpt`` (an MLIP run through ORCA's ExtOpt interface) into
the INP preview and then changing a dropdown used to put the generated
``! PBE0 OPT def2-SVP ...`` line back.  A line the user only extended keeps
following the dropdowns, as before.
"""
import tempfile
from pathlib import Path

import pytest

from delfin.dashboard import tab_orca_builder

WATER = ("3\nwater\nO 0.000 0.000 0.117\n"
         "H 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n")


@pytest.fixture
def refs():
    pytest.importorskip('ipywidgets')
    from delfin.dashboard.context import DashboardContext

    tmp = Path(tempfile.mkdtemp())
    ctx = DashboardContext(calc_dir=tmp / 'calc', archive_dir=tmp / 'archive',
                           office_dir=tmp / 'office')
    ctx.run_js = lambda _script: None
    _tab, refs = tab_orca_builder.create_tab(ctx)
    refs['orca_coords'].value = WATER
    return refs


def _keyword_line(refs):
    return next(line for line in refs['orca_preview'].value.splitlines()
                if line.startswith('!'))


def _other_value(widget):
    options = [o[1] if isinstance(o, tuple) else o for o in widget.options]
    return next(o for o in options if o != widget.value)


def test_a_rewritten_keyword_line_survives_a_dropdown_change(refs):
    preview = refs['orca_preview']
    generated = _keyword_line(refs)
    preview.value = preview.value.replace(generated, '! Opt ExtOpt', 1)

    refs['orca_basis'].value = _other_value(refs['orca_basis'])
    refs['orca_job_type'].value = _other_value(refs['orca_job_type'])

    assert _keyword_line(refs) == '! Opt ExtOpt'


def test_a_line_only_extended_still_follows_the_dropdowns(refs):
    preview = refs['orca_preview']
    generated = _keyword_line(refs)
    preview.value = preview.value.replace(generated, generated + ' TightSCF', 1)

    new_basis = _other_value(refs['orca_basis'])
    refs['orca_basis'].value = new_basis

    line = _keyword_line(refs)
    assert new_basis in line.split()
    assert line.endswith(' TightSCF')


def test_an_emptied_preview_is_generated_from_the_dropdowns_again(refs):
    preview = refs['orca_preview']
    preview.value = preview.value.replace(_keyword_line(refs), '! Opt ExtOpt', 1)
    preview.value = ''
    new_basis = _other_value(refs['orca_basis'])
    refs['orca_basis'].value = new_basis

    assert new_basis in _keyword_line(refs).split()
