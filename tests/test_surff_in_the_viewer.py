"""SURFF (ORCA 7's force field) in the structure editor.

Against a stand-in ORCA 7 -- a small script that prints ORCA's banner and
writes SURFF-shaped files -- so the lookup, the input the editor writes, what
it reads back and the hide/show rule are checked on every machine.  One test
runs the real program and is skipped where no ORCA 7 is found.
"""

from __future__ import annotations

import stat
import sys
import time
from pathlib import Path

import pytest

from delfin.dashboard import editor_text, surff

_FAKE = '''#!{python}
import os, sys
from pathlib import Path
if sys.argv[1] == '--version':
    print('                 Program Version {version}  -  RELEASE   -')
    print('[file orca_main/run.cpp, line 462]: Cannot open input file: --version')
    sys.exit(1)
import time
time.sleep(float(os.environ.get('FAKE_ORCA_SLEEP') or 0))
inp = Path(sys.argv[1]).read_text()
base = Path(sys.argv[1]).stem
log = os.environ.get('FAKE_ORCA_LOG')
if log:
    with open(log, 'a') as fh:
        fh.write(inp + '#topology-given=%s\\n' % Path(base + '.surff.tmp').exists())
rows = [l.split() for l in Path(base + '.xyz0').read_text().splitlines()[2:] if l.split()]
Path(base + '.surff.tmp').write_text('topology')
n = len(rows)
Path(base + '.engrad').write_text('#\\n# Number of atoms\\n#\\n %d\\n#\\n# The current total energy in Eh\\n#\\n   -76.358362413905\\n#\\n# The current gradient in Eh/bohr\\n#\\n' % n
    + ''.join('       0.001000000000\\n' for _ in range(3 * n)))
out = ['                 Program Version {version}  -  RELEASE   -', '! SURFF']
if 'L-Opt' in inp:
    frame = '%d\\nCoordinates from ORCA-job s E -76.3\\n' % n + ''.join(
        '%s %s %s %s\\n' % (r[0], r[1], r[2], r[3]) for r in rows)
    Path(base + '_trj.xyz').write_text(frame * 3)
    Path(base + '.xyz').write_text(frame)
    out += ['***********************HURRAY********************',
            '***        THE OPTIMIZATION HAS CONVERGED     ***']
out += ['FINAL SINGLE POINT ENERGY      -76.358362413905', '',
        '                             ****ORCA TERMINATED NORMALLY****']
print('\\n'.join(out))
'''

_WATER = ('3\nwater\nO 0.000000 0.000000 0.000000\n'
          'H 0.000000 0.757000 0.587000\nH 0.000000 -0.757000 0.587000\n')


def _install(folder: Path, version: str = '7.0.0', name: str = 'orca7') -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / name
    path.write_text(_FAKE.format(python=sys.executable, version=version))
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


@pytest.fixture
def no_orca7(tmp_path, monkeypatch):
    """A PATH with nothing called orca7 on it, whatever the host has."""
    empty = tmp_path / 'empty-bin'
    empty.mkdir()
    monkeypatch.setenv('PATH', str(empty))
    monkeypatch.delenv(surff.ENV_VAR, raising=False)
    return empty


@pytest.fixture
def fake_orca7(no_orca7, monkeypatch, tmp_path):
    path = _install(no_orca7)
    log = tmp_path / 'inputs.log'
    monkeypatch.setenv('FAKE_ORCA_LOG', str(log))
    return path, log


def test_an_orca7_on_the_path_is_found_by_its_banner(fake_orca7):
    path, _ = fake_orca7
    assert surff.find_orca7() == str(path)
    assert surff.orca_version(path) == (7, 0, 0)


def test_nothing_is_found_without_one(no_orca7):
    assert surff.find_orca7() is None
    assert surff.offered() == []


def test_an_orca6_named_orca7_is_not_taken(no_orca7):
    _install(no_orca7, version='6.1.1')
    assert surff.find_orca7() is None


def test_the_environment_variable_comes_first(no_orca7, tmp_path, monkeypatch):
    _install(no_orca7, version='6.1.1')
    named = _install(tmp_path / 'elsewhere', name='orca')
    monkeypatch.setenv(surff.ENV_VAR, str(named))
    assert surff.find_orca7() == str(named)


def test_the_method_is_offered_only_where_orca7_is(fake_orca7):
    assert surff.offered() == [('SURFF', 'surff')]


def test_an_optimisation_writes_surff_and_reads_it_back(fake_orca7, tmp_path):
    _, log = fake_orca7
    kept = tmp_path / 'topology'
    frames = []
    got = surff.optimize_with_surff(
        _WATER, charge=0, solvent='water', topology=lambda xyz: kept,
        constraints=[{'kind': 'distance', 'atoms': [0, 1], 'mode': 'fix'}],
        on_frames=frames.append)
    assert got['ok'], got['status']
    assert got['energy'] == pytest.approx(-76.358362413905)
    assert got['energy_unit'] == 'Eh' and got['converged'] is True
    assert len(got['frames']) == 3 and frames[-1] == got['frames']
    asked = log.read_text()
    assert '! SURFF L-Opt ALPB(water)' in asked
    assert '{C 0 C}' in asked and '{C 1 C}' in asked
    assert '* xyzfile 0 1 s.xyz0' in asked
    assert 'SURFF fixes atoms' in got['status']
    # The topology was perceived once, kept, and handed to the next run.
    assert (kept / surff.TOPOLOGY_FILE).is_file()
    assert asked.endswith('#topology-given=False\n')
    again = surff.optimize_placing(_WATER, 'surff', max_steps=5,
                                   topology=lambda xyz: kept, timeout=None)
    assert again['ok']
    assert log.read_text().endswith('#topology-given=True\n')
    assert 'MaxIter 5' in log.read_text().split('! SURFF')[-1]


def test_one_energy_is_an_engrad_and_leaves_the_geometry(fake_orca7):
    _, log = fake_orca7
    got = surff.optimize_with_surff(_WATER, max_steps=0)
    assert got['ok'] and got['xyz'] == _WATER and got['converged'] is None
    assert '! SURFF EnGrad' in log.read_text()


def test_stop_ends_orca_and_leaves_the_structure(fake_orca7, monkeypatch):
    monkeypatch.setenv('FAKE_ORCA_SLEEP', '30')
    began = time.perf_counter()
    got = surff.optimize_with_surff(
        _WATER, should_stop=lambda: time.perf_counter() - began > 0.3)
    assert time.perf_counter() - began < 10
    assert not got['ok'] and got['xyz'] == _WATER
    assert 'stopped' in got['status']


def test_a_missing_orca7_is_said_not_crashed(no_orca7):
    got = surff.optimize_with_surff(_WATER)
    assert not got['ok'] and 'ORCA 7' in got['status']
    assert surff.needs('surff') == 'ORCA 7'


def test_a_solvent_alpb_has_no_name_for_is_refused(fake_orca7):
    got = surff.optimize_with_surff(_WATER, solvent='quicksilver')
    assert not got['ok'] and 'not a solvent' in got['status']


def test_surff_is_a_placing_engine_and_names_itself():
    assert surff.placing('surff') and surff.placing('pm7')
    assert not surff.placing('gfnff') and not surff.placing('uff')
    assert surff.engine('surff') == 'SURFF' and surff.engine('pm7') == 'MOPAC'
    assert surff.server_label('surff') == 'SURFF'
    assert surff.server_label('gfn2') == 'GFN2-xTB'


def test_reaction_tools_are_refused_in_one_headline():
    said = surff.reaction_refusal('SURFF')
    assert said and len(said) <= editor_text.HEADLINE_TARGET
    assert editor_text.compose([said]) == (said, [])
    assert surff.reaction_refusal('gfnff') == ''


def _editor(tmp_path):
    pytest.importorskip('ipywidgets')
    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    for name in ('calc', 'archive', 'office'):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / 'calc',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    ctx.run_js = lambda _script: None
    state = {}
    part = structure_editor.build(
        ctx, state=state, coords_widget=widgets.Textarea(value=_WATER),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    return part, state


def test_the_editor_hides_surff_where_there_is_no_orca7(no_orca7, tmp_path):
    part, _ = _editor(tmp_path)
    assert 'surff' not in [value for _, value in part.submit_ff_dd.options]


def test_the_editor_offers_surff_as_a_placing_method(fake_orca7, tmp_path):
    part, _ = _editor(tmp_path)
    assert ('SURFF', 'surff') in list(part.submit_ff_dd.options)
    part.submit_ff_dd.value = 'surff'
    # A placing engine: one hand, no budget, no scan, no climb.
    assert [value for _, value in part.submit_hand_dd.options] == ['move']
    assert part.submit_thermal_btn.layout.display == 'none'
    assert part.submit_scan_add_btn.layout.display == 'none'
    assert part.submit_gfn_charge.layout.display == ''
    # And ALPB is the one continuum it is offered.
    assert part.submit_gfn_solvent.layout.display == ''
    assert list(part.submit_gfn_solv_model.options) == [('ALPB', 'alpb')]


@pytest.mark.slow
@pytest.mark.skipif(surff.find_orca7() is None,
                    reason='needs an ORCA 7 (DELFIN_ORCA7 or orca7 on the PATH)')
def test_a_real_surff_optimisation_of_water(tmp_path):
    kept = tmp_path / 'topology'
    got = surff.optimize_with_surff(_WATER, topology=kept, timeout=120)
    assert got['ok'], got['status']
    assert got['converged'] is True
    assert got['energy'] < -70.0
    assert (kept / surff.TOPOLOGY_FILE).is_file()
    rows = [line.split() for line in got['xyz'].splitlines()[2:] if line.split()]
    o, h = [list(map(float, r[1:4])) for r in rows[:2]]
    oh = sum((a - b) ** 2 for a, b in zip(o, h)) ** 0.5
    assert 0.9 < oh < 1.05


_HAS_ORCA7 = pytest.mark.skipif(
    surff.find_orca7() is None,
    reason='needs an ORCA 7 (DELFIN_ORCA7 or orca7 on the PATH)')


@pytest.mark.slow
@_HAS_ORCA7
def test_a_real_drag_under_surff_follows_settles_and_undoes(tmp_path):
    """Dynamik Opt under SURFF, driven by the messages the page sends.

    The drag is answered through ORCA 7, the release settles the structure,
    and one Undo goes back to before the hand, Redo forward again -- the same
    gesture the GFN-FF undo test makes.
    """
    pytest.importorskip('ipywidgets')
    import numpy as np
    from test_the_viewer_remembers_what_you_did import (
        _COMPLEX,
        _an_editor,
        _command,
        _quiet,
        _where,
    )

    from delfin.dashboard import climb as _c
    from delfin.dashboard import editor_journal as ej

    part, state, box = _an_editor(tmp_path)
    ej.press(part.submit_ff_dd, 'surff')
    ej.press(part.submit_relax_btn, True)
    _quiet(part, state, 60)
    before = _where(box.value)
    names = _c._elements(_COMPLEX)['symbols']
    _command(part, 'grabbed', '')
    _command(part, 'gfngrab', '0,0')
    for turn in range(1, 5):
        moved = before.copy()
        moved[10:16] += np.array([0.0, 0.0, -0.6 * turn / 4])
        part.submit_manip_sync.value = _c.xyz_document(
            names, moved, f'DELFIN drag-follow held=10,11 n={turn}')
        time.sleep(0.6)
    assert int(state.get('gfn_follow_steps') or 0) >= 1
    assert 'SURFF' in str(state.get('gfn_last_status') or '')
    part.submit_manip_sync.value = _c.xyz_document(
        names, _where(box.value), 'DELFIN drag-end')
    _command(part, 'gfnfree', '')
    _quiet(part, state, 120)
    after = _where(box.value)
    assert np.abs(after - before).max() > 0.2, 'the drag must move something'

    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - after).max() < 1e-6
