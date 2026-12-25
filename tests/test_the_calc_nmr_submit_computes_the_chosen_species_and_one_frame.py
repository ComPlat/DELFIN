"""The Calc NMR submit computes the species the user chose, and one frame.

Two faults of the NMR submit path (delfin/dashboard/tab_calculations_browser.py),
both measured on the base through the tab's own entry point:

* the generated input hard-coded ``* xyz 0 1`` -- every selected structure,
  ion or radical included, was computed as the neutral closed-shell
  singlet, and the panel offered no Charge/Multiplicity widgets (the
  sibling Calc CENSO/ANMR panel does, so the omission is not a policy);
* the path pasted the file's lines after the first two straight into the
  coordinate block, so a multi-frame trajectory was submitted whole and
  failed in ORCA -- queue time burned instead of an instant UI refusal.

The test drives the real product path: create_tab, a click on the file,
the options dropdown's 'Calc NMR', the panel's Submit button, and the
fake backend that records what would have been submitted.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.dashboard import tab_calculations_browser as browser
from delfin.dashboard.backend_base import SubmitResult
from delfin.dashboard.context import DashboardContext

WATER = '3\nwater\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.94 0.0 -0.24\n'
TRAJ = ('3\nframe 1\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.94 0.0 -0.24\n'
        '3\nframe 2\nO 0.1 0.0 0.0\nH 0.0 0.0 0.96\nH 0.94 0.0 -0.24\n')


class FakeBackend:
    """Records every submit_orca call; answers as if sbatch took it."""

    def __init__(self):
        self.submitted = []

    def submit_orca(self, job_dir, job_name, inp_file, **kwargs):
        self.submitted.append((str(job_dir), inp_file, dict(kwargs)))
        return SubmitResult(returncode=0, stdout='12345\n', stderr='')


@pytest.fixture
def refs(tmp_path):
    calc = tmp_path / 'calc'
    for name in ('calc', 'archive', 'office'):
        (tmp_path / name).mkdir()
    (calc / 'water.xyz').write_text(WATER, encoding='utf-8')
    (calc / 'traj.xyz').write_text(TRAJ, encoding='utf-8')
    ctx = DashboardContext(calc_dir=calc, archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    ctx.run_js = lambda script: None
    backend = FakeBackend()
    ctx.backend = backend
    widget, refs = browser.create_tab(ctx)
    refs['calc_list_directory']()
    return widget, refs, backend, calc


def _label_for(refs, name):
    for option in refs['calc_file_list'].options:
        if str(option).replace('\xa0', ' ').strip().endswith(name):
            return option
    raise AssertionError(f'{name} is not in {list(refs["calc_file_list"].options)}')


def _select(refs, name):
    """One press, as the browser reports it: bridge first, selection after."""
    label = _label_for(refs, name)
    refs['calc_open_input'].value = label
    refs['calc_file_list'].value = (label,)


def _find(root, description):
    """The first widget below *root* whose description matches."""
    if getattr(root, 'description', None) == description:
        return root
    for child in (getattr(root, 'children', None) or ()):
        found = _find(child, description)
        if found is not None:
            return found
    return None


def _status_text(root):
    """Every string a widget holds in the tree (for the diagnostics)."""
    out = []

    def walk(node):
        value = getattr(node, 'value', None)
        if isinstance(value, str) and value.strip():
            out.append(value[:200])
        for child in (getattr(node, 'children', None) or ()):
            walk(child)

    walk(root)
    return '\n'.join(out)


def _open_nmr_panel(refs):
    refs['calc_options_dropdown'].value = 'Calc NMR'


def _nmr_submit(widget):
    """The Submit button of the Calc NMR panel, found through the tab tree.

    Several panels carry a 'Submit' button; the Calc NMR row is the one
    with Solvent, JobTime and Submit but no BFW and no MHz (the CENSO/ANMR
    row carries MHz; the workflow row carries BFW). The predicate is the
    same one _nmr_widgets uses -- one mechanism, one place."""
    row = _nmr_widgets(widget)
    submit = row.get('Submit')
    if submit is None:
        raise AssertionError('the Calc NMR panel has no Submit button')
    return submit


def _nmr_widgets(widget):
    """The Calc NMR row's widgets, keyed by their description.

    The row carries Solvent, JobTime and Submit, and no BFW Off and no
    MHz -- that separates it from the workflow row (BFW) and the
    CENSO/ANMR row (MHz), whatever else the panel adds to it."""
    def walk(node):
        kids = getattr(node, 'children', None) or ()
        descs = [getattr(w, 'description', None) for w in kids]
        if 'Submit' in descs and 'Solvent' in descs and 'JobTime' in descs \
                and 'BFW Off' not in descs and 'MHz' not in descs:
            return {getattr(w, 'description', None): w for w in kids}
        for child in kids:
            found = walk(child)
            if found is not None:
                return found
        return None

    row = walk(widget)
    if row is None:
        raise AssertionError('the Calc NMR panel row was not found')
    return row


def test_the_nmr_input_carries_the_chosen_charge_and_multiplicity(refs):
    """The red case: +1 / doublet must reach the coordinate block."""
    widget, refs, backend, _calc = refs
    _select(refs, 'water.xyz')
    _open_nmr_panel(refs)
    row = _nmr_widgets(widget)
    charge = row.get('Charge')
    mult = row.get('Mult')
    assert charge is not None, 'the Calc NMR panel has no Charge widget'
    assert mult is not None, 'the Calc NMR panel has no Multiplicity widget'
    charge.value = 1
    mult.value = 2
    submit = row['Submit']
    submit.click()
    if not backend.submitted:
        raise AssertionError('nothing was submitted; status says: '
                             + _status_text(widget))
    job_dir, inp_file, _kwargs = backend.submitted[0]
    inp = (Path(job_dir) / inp_file).read_text(encoding='utf-8')
    assert '* xyz 1 2' in inp, (
        f'the input hard-codes the neutral singlet:\n{inp}')


def test_a_neutral_singlet_still_gets_zero_one(refs):
    """Control, green on BOTH sides: the default species is unchanged."""
    widget, refs, backend, _calc = refs
    _select(refs, 'water.xyz')
    _open_nmr_panel(refs)
    submit = _nmr_submit(widget)
    submit.click()
    if not backend.submitted:
        raise AssertionError('nothing was submitted; status says: '
                             + _status_text(widget))
    job_dir, inp_file, _kwargs = backend.submitted[0]
    inp = (Path(job_dir) / inp_file).read_text(encoding='utf-8')
    assert '* xyz 0 1' in inp, inp


def test_a_multi_frame_trajectory_is_refused_before_submit(refs):
    """The red case: a 2-frame file must not reach the backend."""
    widget, refs, backend, _calc = refs
    _select(refs, 'traj.xyz')
    _open_nmr_panel(refs)
    submit = _nmr_submit(widget)
    submit.click()
    assert backend.submitted == [], (
        f'a multi-frame trajectory was submitted to ORCA: {backend.submitted}')
    # And the refusal names the reason in the panel's status.
    found = _status_text(widget)
    assert 'frame' in found.lower(), found

def test_the_species_recorded_beside_the_structure_fills_the_fields(refs):
    """The starting structure of a folder whose CONTROL.txt records a cation
    radical is offered as such when the panel opens, each field naming its
    source, and that species reaches the input."""
    widget, refs, backend, calc = refs
    (calc / 'CONTROL.txt').write_text('charge=1\nmultiplicity_0=2\n', encoding='utf-8')
    (calc / 'initial.xyz').write_text(WATER, encoding='utf-8')
    refs['calc_list_directory']()
    _select(refs, 'initial.xyz')
    _open_nmr_panel(refs)
    row = _nmr_widgets(widget)
    assert (row['Charge'].value, row['Mult'].value) == (1, 2), _status_text(widget)
    status = refs['calc_nmr_status'].value
    assert 'charge 1 (from CONTROL.txt)' in status, status
    assert 'multiplicity 2 (from CONTROL.txt, multiplicity_0)' in status, status
    row['Submit'].click()
    job_dir, inp_file, _kwargs = backend.submitted[0]
    assert '* xyz 1 2' in (Path(job_dir) / inp_file).read_text(encoding='utf-8')


def test_a_step_structure_beside_the_control_keeps_its_own_species(refs):
    """ox_step_1.xyz states its own charge and multiplicity; the folder's
    CONTROL.txt (the neutral starting species) must not override them."""
    widget, refs, _backend, calc = refs
    (calc / 'CONTROL.txt').write_text('charge=0\nmultiplicity_0=\n', encoding='utf-8')
    (calc / 'ox_step_1.xyz').write_text(
        WATER.replace('water', 'ox step 1 charge=1 mult=2'), encoding='utf-8')
    refs['calc_list_directory']()
    _select(refs, 'ox_step_1.xyz')
    _open_nmr_panel(refs)
    row = _nmr_widgets(widget)
    assert (row['Charge'].value, row['Mult'].value) == (1, 2)
    assert refs['calc_nmr_status'].value.count('from the .xyz comment line') == 2


def test_an_unrecorded_species_says_both_values_are_assumed(refs):
    widget, refs, _backend, calc = refs
    (calc / 'CONTROL.txt').write_text('charge=2\nmultiplicity_0=3\n', encoding='utf-8')
    _select(refs, 'water.xyz')   # not a structure the CONTROL describes
    _open_nmr_panel(refs)
    row = _nmr_widgets(widget)
    assert (row['Charge'].value, row['Mult'].value) == (0, 1)
    status = refs['calc_nmr_status'].value
    assert 'charge 0 (assumed)' in status and 'multiplicity 1 (assumed)' in status


@pytest.mark.parametrize('stem, control, expected', [
    ('ox_step_2', 'charge=+1\nmultiplicity_ox2=2\n',
     (3, 2, 'CONTROL.txt, charge +2', 'CONTROL.txt, multiplicity_ox2')),
    ('red_step_1', 'charge=0\nmultiplicity_red1=\n',
     (-1, None, 'CONTROL.txt, charge -1', '')),
    ('start', 'charge=-1\nmultiplicity=1\n',
     (-1, 1, 'CONTROL.txt', 'CONTROL.txt, multiplicity')),
])
def test_the_control_gives_the_species_of_the_named_step(tmp_path, stem, control, expected):
    from delfin.dashboard.calculations_browser.nmr_input import species_charge_mult
    (tmp_path / 'CONTROL.txt').write_text(control, encoding='utf-8')
    xyz = tmp_path / f'{stem}.xyz'
    xyz.write_text('1\n\nH 0 0 0\n', encoding='utf-8')
    assert species_charge_mult(xyz) == expected


@pytest.mark.parametrize('comment, expected', [
    ('anion charge=-1 mult=2', (-1, 2)),
    ('xtb opt chrg: 2 uhf: 1', (2, 2)),
    ('energy -76.4', (None, None)),
    ('partial q=0.3 spin=0.5', (None, None)),
])
def test_the_xyz_comment_line_carries_the_species(tmp_path, comment, expected):
    from delfin.dashboard.calculations_browser.nmr_input import species_charge_mult
    xyz = tmp_path / 's.xyz'
    xyz.write_text(f'1\n{comment}\nH 0 0 0\n', encoding='utf-8')
    assert species_charge_mult(xyz)[:2] == expected
