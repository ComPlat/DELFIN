"""The live hand follows the cursor in process.

Measured on the viewer bench through the editor's own message loop (six
molecules, GFN-FF and GFN2, three repeats each): the pull reversed the
direction of the rest of the molecule in up to 63% of its frames, the old live
hand (four steepest-descent steps an answer) reversed in none but reached
0.09 A of a butane twist where a quasi-static reference reaches 0.58.  The
live hand now walks a limited-memory BFGS kept across the answers of a drag
(climb.STEER_STEP), with the molecule's rigid motion taken out, and computes in
process -- through tblite where xtb's own Python module is missing, which it
is on every Python past 3.10.  tblite is part of DELFIN's standard install.
"""
from __future__ import annotations

import os

import numpy as np
import pytest

from delfin.dashboard import climb as C
from delfin.dashboard import gfn_optimize as gfn

_WATER = np.array([[0.0, 0.0, 0.0], [1.81, 0.0, 0.0], [-0.45, 1.75, 0.0]])
_NUMBERS = np.array([8, 1, 1])


def test_tblite_is_installed_with_the_standard_tools():
    from delfin import installer

    tool = installer.find('tblite')
    assert tool is not None and tool.modules == ('tblite',)
    assert 'tblite' in installer.profile('standard')
    assert installer.packages()['tblite']['flag'] == 'INSTALL_TBLITE'
    script = open(os.path.join(os.path.dirname(installer.__file__), 'analysis_tools',
                               'install_analysis_tools.sh'), encoding='utf-8').read()
    assert 'install_tblite "${python_bin}"' in script
    assert 'INSTALL_TBLITE="${INSTALL_TBLITE:-1}"' in script


def test_the_settings_tab_lists_it():
    from delfin.analysis_tools import collect_analysis_summary

    assert any(t['name'] == 'tblite' for t in collect_analysis_summary()['tools'])


def test_one_place_chooses_the_engine(monkeypatch):
    """xtb's module first, then tblite for GFN2/GFN1, then the command line."""
    made = []

    class Fake:
        def __init__(self, *a, **k):
            made.append(type(self).__name__)

    class XtbPy(Fake):
        pass

    class TB(Fake):
        pass

    monkeypatch.setattr(C, '_InProcess', XtbPy)
    monkeypatch.setattr(C, '_InProcessTBLite', TB)
    monkeypatch.setattr(C, '_CommandLine', Fake)
    for xtbpy, tb, method, want in [
            (True, True, 'gfn2', 'XtbPy'), (False, True, 'gfn2', 'TB'),
            (False, True, 'gfn1', 'TB'), (False, True, 'gfnff', 'Fake'),
            (True, True, 'gfnff', 'Fake'), (False, False, 'gfn2', 'Fake')]:
        monkeypatch.setattr(C, '_xtb_python', lambda v=xtbpy: v)
        monkeypatch.setattr(C, '_tblite', lambda v=tb: v)
        made.clear()
        C._make_gradients(_NUMBERS, _WATER, method, 0, 0, None, 1)
        assert made == [want], (xtbpy, tb, method, made)
        assert C.have_fast_gradients(method) == (want != 'Fake')


def test_an_unknown_solvent_is_never_computed_in_vacuum():
    pytest.importorskip('tblite.interface')
    if C._xtb_python():
        pytest.skip("xtb's own module answers first here")
    engine = C._make_gradients(_NUMBERS, _WATER, 'gfn2', 0, 0, 'no-such-solvent', 1)
    try:
        assert isinstance(engine, C._CommandLine)
    finally:
        engine.close()


def _xtb_energy(bohr, method):
    if not gfn.find_xtb():
        pytest.skip('needs the xtb program to compare against')
    cli = C._CommandLine(_NUMBERS, bohr, method, 0, 0, None, 1)
    try:
        return cli(bohr)[0]
    finally:
        cli.close()


@pytest.mark.parametrize('method', ['gfn2', 'gfn1'])
def test_tblite_answers_xtbs_numbers(method):
    """The energy is xtb's; the gradient is the derivative of that energy.

    The gradient is checked against central differences of tblite's own
    energy rather than against ``xtb --grad``: on this very water xtb 6.7.1
    writes a gradient that is not the derivative of its own energy (1.1e-2
    Hartree/Bohr off, a net torque on a free molecule), while xtb 6.8.0 and
    tblite agree with the differences to 1e-6.
    """
    pytest.importorskip('tblite.interface')
    engine = C._InProcessTBLite(_NUMBERS, _WATER, method, 0, 0, None, 1)
    energy, grad = engine(_WATER)
    assert abs(energy - _xtb_energy(_WATER, method)) * 627.5 < 5e-3
    step = 1e-4
    for atom in range(3):
        for axis in range(3):
            up, down = _WATER.copy(), _WATER.copy()
            up[atom, axis] += step
            down[atom, axis] -= step
            slope = (engine(up)[0] - engine(down)[0]) / (2 * step)
            assert abs(slope - grad[atom, axis]) < 1e-5, (atom, axis)
    # Nothing turns a free molecule: no net force, no net torque.
    assert np.abs(grad.sum(axis=0)).max() < 1e-8
    assert np.abs(np.cross(_WATER - _WATER.mean(0), grad).sum(axis=0)).max() < 1e-8


def test_the_rigid_motion_is_taken_out():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(6, 3))
    f = C._without_rigid_motion(rng.normal(size=(6, 3)), x)
    assert np.abs(f.sum(axis=0)).max() < 1e-10                     # no net force
    assert np.abs(np.cross(x - x.mean(0), f).sum(axis=0)).max() < 1e-10   # no torque


@pytest.mark.parametrize('method', ['gfn2', 'gfn1'])
def test_the_command_line_gradient_is_the_slope_of_its_energy(method):
    """xtb 6.7.1 --grad is wrong where a bond lies along an axis; the climb
    hands it a turned copy and turns the answer back (climb._GENERIC_TURN).
    Measured before the turn: 1.1e-2 (GFN2) and 4.4e-3 (GFN1) Hartree/Bohr
    off on this water, 1.3e-3 on an SF6 on its axes; after: below 1e-6."""
    if not gfn.find_xtb():
        pytest.skip('needs the xtb program')
    engine = C._CommandLine(_NUMBERS, _WATER, method, 0, 0, None, 1)
    try:
        _energy, grad = engine(_WATER)
        step = 1e-4
        for atom in range(3):
            for axis in range(3):
                up, down = _WATER.copy(), _WATER.copy()
                up[atom, axis] += step
                down[atom, axis] -= step
                slope = (engine(up)[0] - engine(down)[0]) / (2 * step)
                assert abs(slope - grad[atom, axis]) < 1e-5, (atom, axis)
    finally:
        engine.close()
