"""The viewer's saddle searches run ORCA 7 only together with an xtb 6.7.1.

Measured on the viewer's own optimise_to_saddle and neb_to_saddle (Baker's
reactions by the path finder and by NEB-TS, and held-out bands, judged by an
independent Hessian and downhill check): ORCA 7.0.0 with its bundled xtb 6.8.0
lost saddles 6.1.1 found; with XTBEXE on an xtb 6.7.1 it found the same ones to
0.0002 kcal/mol.  So :mod:`delfin.dashboard.saddle_orca` picks ORCA 7 where
:func:`delfin.dashboard.surff.find_orca7` finds one and an xtb 6.7.1 is there to
give it, and otherwise the ORCA every other workflow uses, saying so.

Every branch of that choice is driven here with stand-in binaries that answer
``--version`` the way the real ones do; one slow test runs the real pair.
"""

from __future__ import annotations

import shutil
import types
from pathlib import Path

import pytest

from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import saddle, surff
from delfin.dashboard import saddle_orca as which

_AMMONIA = ('4\nammonia\n'
            'N   0.0000   0.0000   0.00\n'
            'H   0.9377   0.0000   0.00\n'
            'H  -0.4688   0.8121   0.00\n'
            'H  -0.4688  -0.8121   0.00\n')


def _script(path: Path, body: str) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('#!/bin/sh\n' + body, encoding='utf-8')
    path.chmod(0o755)
    return str(path)


def _orca(path: Path, version: str, record: Path | None = None) -> str:
    """An ORCA that prints its banner, and records what it was started with."""
    keep = (f'echo "$0 XTBEXE=$XTBEXE" >> "{record}"\n' if record else '')
    return _script(path, (
        f'echo "Program Version {version}"\n'
        'if [ "$1" = "--version" ]; then exit 1; fi\n'
        + keep +
        'echo "*** OPTIMIZATION RUN DONE ***"\n'
        'echo "H-NEB-TS run converged"\n'))


def _xtb(path: Path, version: str, asked: Path | None = None) -> str:
    count = f'echo asked >> "{asked}"\n' if asked else ''
    return _script(path, count + f'echo "   * xtb version {version} (edcfbbe)"\n')


@pytest.fixture
def box(tmp_path, monkeypatch):
    """No ORCA 7 and no xtb anywhere but where a test puts them."""
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    monkeypatch.setenv('PATH', str(bin_dir))
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.delenv(surff.ENV_VAR, raising=False)
    monkeypatch.delenv(which.XTB_ENV_VAR, raising=False)
    old = _orca(tmp_path / 'orca_6_1_1' / 'orca', '6.1.1')
    monkeypatch.setattr(saddle, 'find_orca', lambda: old)
    return types.SimpleNamespace(tmp=tmp_path, bin=bin_dir, old=old,
                                 find=lambda: old)


def test_no_orca7_keeps_the_orca_of_every_other_workflow(box):
    _xtb(box.bin / 'xtb', '6.7.1')
    assert which.choose('gfn2', box.find) == (box.old, {})


def test_g_xtb_is_untouched_even_with_an_orca7_and_an_xtb671(box):
    _orca(box.bin / 'orca7', '7.0.0')
    _xtb(box.bin / 'xtb', '6.7.1')
    assert which.choose('gxtb', box.find) == (box.old, {})


@pytest.mark.parametrize('method', ['gfn2', 'gfn1', 'gfnff', 'GFN2'])
def test_orca7_takes_the_named_xtb671_first(box, monkeypatch, method):
    new = _orca(box.bin / 'orca7', '7.0.0')
    _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.7.1')
    named = _xtb(box.tmp / 'mine' / 'xtb', '6.7.1')
    monkeypatch.setenv(which.XTB_ENV_VAR, named)
    assert which.choose(method, box.find) == (new, {'XTBEXE': named})


def test_orca7_from_delfin_orca7_is_the_one_place_it_is_looked_for(
        box, monkeypatch):
    new = _orca(box.tmp / 'o7' / 'orca', '7.0.0')
    monkeypatch.setenv(surff.ENV_VAR, new)
    otool = _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.7.1')
    assert which.choose('gfn2', box.find) == (new, {'XTBEXE': otool})


def test_a_named_xtb_of_another_version_is_passed_over(box, monkeypatch):
    new = _orca(box.bin / 'orca7', '7.0.0')
    monkeypatch.setenv(which.XTB_ENV_VAR,
                       _xtb(box.tmp / 'mine' / 'xtb', '6.8.0'))
    otool = _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.7.1')
    assert which.choose('gfn2', box.find) == (new, {'XTBEXE': otool})


def test_the_otool_beside_an_orca_that_is_not_6_1_is_not_tried(
        box, monkeypatch):
    other = _orca(box.tmp / 'orca_6_0_1' / 'orca', '6.0.1')
    _xtb(box.tmp / 'orca_6_0_1' / 'otool_xtb', '6.7.1')
    new = _orca(box.bin / 'orca7', '7.0.0')
    on_path = _xtb(box.bin / 'xtb', '6.7.1')
    assert which.choose('gfn2', lambda: other) == (new, {'XTBEXE': on_path})


def test_the_xtb_on_the_path_is_the_last_candidate(box):
    new = _orca(box.bin / 'orca7', '7.0.0')
    _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.8.0')
    on_path = _xtb(box.bin / 'xtb', '6.7.1')
    assert which.choose('gfn2', box.find) == (new, {'XTBEXE': on_path})


def test_without_an_xtb671_the_call_falls_back_and_says_so(box):
    _orca(box.bin / 'orca7', '7.0.0')
    _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.8.0')
    _xtb(box.bin / 'xtb', '6.8.0')
    assert which.choose('gfn2', box.find) == (box.old, {})


def test_an_orca_of_version_6_on_the_orca7_name_is_not_orca7(box):
    _orca(box.bin / 'orca7', '6.1.1')
    _xtb(box.bin / 'xtb', '6.7.1')
    assert which.choose('gfn2', box.find) == (box.old, {})


def test_the_version_line_is_asked_once_per_binary(box):
    _orca(box.bin / 'orca7', '7.0.0')
    asked = box.tmp / 'asked'
    _xtb(box.bin / 'xtb', '6.7.1', asked)
    for _ in range(3):
        which.choose('gfn2', box.find)
    assert asked.read_text().count('asked') == 1


def test_the_search_starts_orca7_with_xtbexe_over_any_value_set(
        box, monkeypatch):
    record = box.tmp / 'started'
    new = _orca(box.bin / 'orca7', '7.0.0', record)
    on_path = _xtb(box.bin / 'xtb', '6.7.1')
    monkeypatch.setenv('XTBEXE', '/somewhere/else/xtb')
    got = saddle.optimise_to_saddle(_AMMONIA, 'gfn2', cores=1, timeout=30,
                                    confirm=False)
    assert got.get('ok'), got.get('status')
    assert record.read_text().split() == [new, f'XTBEXE={on_path}']
    assert which.FELL_BACK not in got['status']


def test_the_band_starts_orca7_with_xtbexe_too(box):
    record = box.tmp / 'started'
    new = _orca(box.bin / 'orca7', '7.0.0', record)
    otool = _xtb(box.tmp / 'orca_6_1_1' / 'otool_xtb', '6.7.1')
    got = saddle.neb_to_saddle(_AMMONIA, _AMMONIA, 'gfn2', cores=1,
                               timeout=30, confirm=False)
    assert record.read_text().split() == [new, f'XTBEXE={otool}']
    assert which.FELL_BACK not in str(got.get('status'))


def test_a_fall_back_runs_orca_6_and_says_it_in_one_line(box, monkeypatch):
    record = box.tmp / 'started'
    old = _orca(box.tmp / 'orca_6_1_1' / 'orca', '6.1.1', record)
    monkeypatch.setattr(saddle, 'find_orca', lambda: old)
    _orca(box.bin / 'orca7', '7.0.0', record)
    _xtb(box.bin / 'xtb', '6.8.0')
    monkeypatch.delenv('XTBEXE', raising=False)
    got = saddle.optimise_to_saddle(_AMMONIA, 'gfn2', cores=1, timeout=30,
                                    confirm=False)
    assert record.read_text().split() == [old, 'XTBEXE=']
    assert got['status'].startswith(which.FELL_BACK + ' ORCA reached')
    band = saddle.neb_to_saddle(_AMMONIA, _AMMONIA, 'gfn2', cores=1,
                                timeout=30, confirm=False)
    assert str(band['status']).startswith(which.FELL_BACK)
    assert band['status'].count(which.FELL_BACK) == 1


def test_orca_6_keeps_the_xtbexe_it_was_given(box, monkeypatch):
    record = box.tmp / 'started'
    old = _orca(box.tmp / 'orca_6_1_1' / 'orca', '6.1.1', record)
    monkeypatch.setattr(saddle, 'find_orca', lambda: old)
    monkeypatch.setenv('XTBEXE', '/the/users/xtb')
    saddle.optimise_to_saddle(_AMMONIA, 'gfn2', cores=1, timeout=30,
                              confirm=False)
    assert record.read_text().split() == [old, 'XTBEXE=/the/users/xtb']


def test_no_note_leaks_into_a_call_that_did_not_fall_back(box):
    _orca(box.bin / 'orca7', '7.0.0')
    _xtb(box.bin / 'xtb', '6.8.0')
    which.choose('gfn2', box.find)          # outside a search: noted nowhere
    got = saddle.optimise_to_saddle('', 'gxtb')
    assert which.FELL_BACK not in str(got.get('status'))


#: Baker's HCN -> HNC saddle under GFN2 (one imaginary mode near -1426 cm-1).
_HCN_TS = ('3\nHCN-HNC saddle\n'
           'C  -0.34542977  -0.14785541  -0.53607614\n'
           'N   0.60574319   0.42989330  -0.07963768\n'
           'H  -0.26031341  -0.28203790   0.61571383\n')


@pytest.mark.slow
def test_the_real_orca7_climbs_on_xtb671(monkeypatch):
    """ORCA 7 and an xtb 6.7.1, where this machine has both: the climb ends on
    the one-mode saddle, and ORCA's output names xtb 6.7.1, not 6.8.0."""
    new = surff.find_orca7()
    xtb = which.find_xtb671(saddle.find_orca) if new else None
    if not new or not xtb or gfn.find_binary('gfn2') is None:
        pytest.skip('needs ORCA 7, an xtb 6.7.1 and xtb')
    kept = {}
    real = shutil.rmtree

    def _keep(path, *args, **kwargs):
        log = Path(path) / 'out.log'
        if log.is_file():
            kept['out'] = log.read_text(encoding='utf-8', errors='ignore')
        return real(path, *args, **kwargs)

    monkeypatch.setattr(saddle, 'shutil', types.SimpleNamespace(
        **{n: getattr(shutil, n) for n in dir(shutil) if not n.startswith('__')},
    ))
    monkeypatch.setattr(saddle.shutil, 'rmtree', _keep)
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    got = saddle.optimise_to_saddle(_HCN_TS, 'gfn2', cores=1, timeout=300)
    assert got.get('ok'), got.get('status')
    assert got['verdict'].get('first_order'), got['verdict']
    out = kept.get('out', '')
    assert 'Program Version 7' in out
    assert 'xtb version 6.7.1' in out and '6.8.0' not in out
