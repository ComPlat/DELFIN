"""A finished optimisation ends where the gradient says it is at a minimum.

Optimise and Settle ran xtb at its default level, which stops at a gradient of
1e-3 Eh/bohr and an energy change of 5e-6 Eh.  That is looser than a minimum is
usually held to (max |g| 4.5e-4, RMS 3.0e-4 Eh/bohr): on 60 structures of the
viewer bench's development set 54/60 (GFN2) and 49/60 (GFN-FF) met it, although
all of them reported "converged", and some had stopped 8 to 10 kcal/mol above
where the same optimiser went on to.  See gfn_optimize.OPTIMISE_LEVEL for the
measurement.

Only the finished optimisations ask for the level.  A drag's follow, a scan
point and a climb's checks are partial relaxations with their own cycle caps,
and their command lines are unchanged.
"""
from __future__ import annotations

import os
import pathlib
import shutil
import stat
import subprocess
import tempfile
import time

import numpy as np
import pytest

from delfin.dashboard import gfn_optimize as gfn

#: Lactic acid as RDKit 2025.03 embeds it (seed 11), before any optimisation.
_LACTIC = """12
lactic acid, embedded
C -1.016122 -0.883454 0.044928
C -0.300794 0.431563 -0.269005
O -0.983890 1.483138 0.323549
C 1.075014 0.265818 0.242542
O 1.540030 1.041268 1.141682
O 1.844739 -0.761399 -0.287475
H -0.467149 -1.670000 -0.486247
H -2.056177 -0.869154 -0.316202
H -0.964086 -0.992106 1.142279
H -0.335343 0.560094 -1.352949
H -1.138282 2.257772 -0.263087
H 2.802061 -0.863539 0.079986
"""

#: The usual "normal" criterion of quantum-chemistry optimisers, Eh/bohr.
_MAX_GRADIENT = 4.5e-4


@pytest.fixture
def recording_xtb(tmp_path, monkeypatch):
    """An xtb on PATH that answers --version and records every command line."""
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    marks = tmp_path / 'args.txt'
    script = bin_dir / 'xtb'
    script.write_text(
        '#!/bin/sh\n'
        'case "$*" in *--version*) echo "xtb version 6.7.1 (recorder)"; '
        'exit 0;; esac\n'
        f'echo "$*" >> "{marks}"\n'
        'exit 1\n', encoding='utf-8')
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    # Handed in where the module asks for its binary, rather than put on PATH:
    # a host whose interpreter directory holds a real xtb finds that one first.
    monkeypatch.setattr(gfn, 'ensure_binary',
                        lambda *_a, **_k: {'ok': True, 'path': str(script)})
    yield marks


def _asked(marks):
    return [line.split() for line in marks.read_text().splitlines() if line.strip()]


def test_the_level_reaches_xtb_and_nothing_else_changes(recording_xtb):
    gfn.optimize_with_gfn(_LACTIC, 'gfn2', max_steps=None, timeout=30,
                          level=gfn.OPTIMISE_LEVEL)
    gfn.optimize_with_gfn(_LACTIC, 'gfn2', max_steps=None, timeout=30)
    gfn.relax_steps(_LACTIC, method='gfn2', cycles=10, timeout=30)
    leveled, plain, follow = _asked(recording_xtb)
    at = leveled.index('--opt')
    assert leveled[at + 1] == gfn.OPTIMISE_LEVEL == 'vtight'
    # Without a level the command line is the one it always was.
    for line in (plain, follow):
        at = line.index('--opt')
        assert at + 1 == len(line) or line[at + 1] not in gfn.OPT_LEVELS
    assert leveled[:at + 1] + leveled[at + 2:] == plain


def test_a_level_xtb_does_not_have_is_refused_before_anything_runs(recording_xtb):
    got = gfn.optimize_with_gfn(_LACTIC, 'gfn2', level='superfine')
    assert not got['ok'] and 'superfine' in got['status']
    assert not recording_xtb.exists()


def _a_part(structure=_LACTIC):
    pytest.importorskip('ipywidgets')
    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = pathlib.Path(tempfile.mkdtemp())
    for name in ('calc', 'archive', 'office'):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / 'calc', archive_dir=room / 'archive',
                           office_dir=room / 'office')
    ctx.run_js = lambda _script: None
    return structure_editor.build(
        ctx, state={}, coords_widget=widgets.Textarea(value=structure),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)


def _capturing(monkeypatch):
    """Every optimisation the editor asks for, with the level it asked at."""
    from delfin.dashboard import structure_editor

    seen = []

    def fake(xyz, method, **kw):
        # Only finished optimisations: a single point has no level to ask, and
        # a run with a cycle cap (the GFN-FF topology seed, a follow) is a
        # partial relaxation that stops on its cap.
        if kw.get('optimise', True) and kw.get('max_steps') is None:
            seen.append(kw.get('level'))
        rows = gfn.atom_lines(xyz)
        return {'ok': True, 'energy': -10.5, 'frames': [],
                'status': 'converged in 0.1 s', 'method': method,
                'xyz': '%d\nfake\n%s\n' % (len(rows), '\n'.join(rows))}

    monkeypatch.setattr(structure_editor._gfn, 'find_binary',
                        lambda _m=None: '/x/xtb')
    monkeypatch.setattr(structure_editor._gfn, 'optimize_with_gfn', fake)
    return seen


def _wait_until_up(button, seconds=30.0):
    until = time.time() + seconds
    while time.time() < until and button.value:
        time.sleep(0.02)
    time.sleep(0.2)


@pytest.mark.parametrize('which', ['submit_optimize_btn', 'submit_optimize_all_btn'])
def test_optimise_asks_for_the_level(monkeypatch, which):
    seen = _capturing(monkeypatch)
    part = _a_part()
    part.submit_ff_dd.value = 'gfn2'
    button = getattr(part, which)
    button.value = True
    _wait_until_up(button)
    assert seen and set(seen) == {gfn.OPTIMISE_LEVEL}, seen


def test_auto_stays_on_and_its_minimise_asks_for_the_level(monkeypatch):
    """Auto carries a release on to a minimum through the Optimise switch."""
    seen = _capturing(monkeypatch)
    part = _a_part()
    part.submit_ff_dd.value = 'gfn2'
    assert part.submit_auto_btn.value is True      # on unless switched off
    part._optimise_now()
    _wait_until_up(part.submit_optimize_btn)
    assert seen and set(seen) == {gfn.OPTIMISE_LEVEL}, seen


def test_the_settle_asks_for_the_level(monkeypatch):
    seen = _capturing(monkeypatch)
    part = _a_part()
    part.submit_ff_dd.value = 'gfn2'
    part._gfn_settle_now()
    until = time.time() + 30
    while part.state.get('gfn_settle_busy') and time.time() < until:
        time.sleep(0.02)
    assert seen and set(seen) == {gfn.OPTIMISE_LEVEL}, seen


def _real_xtb():
    found = gfn.find_xtb()
    if not found:
        return None
    try:
        said = subprocess.run([found, '--version'], capture_output=True,
                              text=True, timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    return found if 'xtb version' in said and 'recorder' not in said else None


def _max_gradient(binary, xyz_text):
    """|g| max at a geometry, from the same binary, in Eh/bohr."""
    room = pathlib.Path(tempfile.mkdtemp())
    try:
        (room / 'in.xyz').write_text(xyz_text)
        subprocess.run([binary, 'in.xyz', '--gfn', '2', '--grad'], cwd=room,
                       capture_output=True, timeout=120, check=True,
                       env=dict(os.environ, OMP_NUM_THREADS='1'))
        lines = (room / 'gradient').read_text().splitlines()
        n = len(gfn.atom_lines(xyz_text))
        rows = lines[2 + n:2 + 2 * n]
        return float(np.abs(np.array(
            [[float(v.replace('D', 'E')) for v in r.split()] for r in rows])).max())
    finally:
        shutil.rmtree(room, ignore_errors=True)


def test_lactic_acid_is_at_a_minimum_only_at_the_level():
    binary = _real_xtb()
    if binary is None:
        pytest.skip('needs a real xtb: the claim is about what xtb computes')
    plain = gfn.optimize_with_gfn(_LACTIC, 'gfn2', max_steps=None, timeout=300)
    tight = gfn.optimize_with_gfn(_LACTIC, 'gfn2', max_steps=None, timeout=300,
                                  level=gfn.OPTIMISE_LEVEL)
    assert plain['ok'] and tight['ok']
    # Both say converged; only one of them is.
    assert _max_gradient(binary, plain['xyz']) > _MAX_GRADIENT
    assert _max_gradient(binary, tight['xyz']) < _MAX_GRADIENT
    assert tight['energy'] <= plain['energy'] + 1e-9
