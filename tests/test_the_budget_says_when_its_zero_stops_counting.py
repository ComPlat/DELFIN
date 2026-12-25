"""A thermal zero measured under one charge does not price another, and says so.

The budget already stops using its zero when the charge, multiplicity or
solvent box moves (an energy of another question is not a difference).  What
was missing was the sentence: the line kept reading "Measuring from this
structure ... kcal/mol to spend" until the next drag, a budget that looked in
force and was not.  Now the line changes the moment the box does, and Set here
brings it back.

Real xtb (GFN-FF) on the Diels-Alder complex of the replay test.
"""

import re
import time

import pytest

from test_the_viewer_remembers_what_you_did import _an_editor, _quiet

from delfin.dashboard import editor_journal as ej
from delfin.dashboard import gfn_optimize as gfn


def _line(part):
    return re.sub('<[^>]+>', '', part.mol_status.value or '')


@pytest.mark.parametrize('box, value', [('submit_gfn_charge', 2),
                                        ('submit_gfn_mult', 3)])
def test_a_moved_box_takes_the_zero_out_of_force_and_says_so(tmp_path, box, value):
    pytest.importorskip('ipywidgets')
    if gfn.find_xtb() is None:
        pytest.skip('needs a real xtb to measure a zero')
    part, state, _box = _an_editor(tmp_path)
    ej.press(part.submit_ff_dd, 'gfnff')
    ej.press(part.submit_thermal_btn, True)
    time.sleep(0.5)
    _quiet(part, state, 60)
    part.submit_thermal_anchor_btn.click()
    _quiet(part, state, 60)
    assert 'Measuring from this structure' in _line(part)

    ej.press(getattr(part, box), value)
    assert 'not in force' in _line(part), _line(part)

    part.submit_thermal_anchor_btn.click()
    _quiet(part, state, 60)
    assert 'Measuring from this structure' in _line(part), _line(part)
