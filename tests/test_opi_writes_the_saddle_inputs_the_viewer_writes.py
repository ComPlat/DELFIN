"""OPI would write the viewer's OptTS and NEB-TS inputs semantically
identically -- every variant, built both ways and compared, with the OPI the
``orca`` extra pins (``orca-pi`` 3.0.0, :data:`delfin.doctor.OPI_VERSION`).

The viewer writes its own ORCA input for :func:`delfin.dashboard.saddle.
optimise_to_saddle` and :func:`~delfin.dashboard.saddle.neb_to_saddle`.  OPI
may write them only if the input it builds is the same calculation: the same
simple keywords, the same blocks with the same values, the same geometry
reference, charge, multiplicity and process count.  Each variant below is
written by the viewer's real code path (a stand-in ORCA keeps the ``in.inp``
it was handed) and by OPI, and the two are compared after parsing: ORCA reads
keywords and block keys without regard to case, one ``!`` line or several,
and ``True`` as ``true``.

Equal in everything but one name: OPI 3 refuses to hand ORCA ``in.xyz``
under the base name ``in``, which is what the viewer does on purpose (an
OptTS writes the geometry it reached back over that file, and the viewer reads
it there), so OPI is given ``start.xyz`` and the file name alone is set
aside in the comparison.  That refusal is pinned too.

OPI 3 has typed keywords for everything the viewer asks for -- ``XTB2``,
``XTB1``, ``OptTS``, ``NEB-TS``, ``ExtOpt`` and ``ALPB(<solvent>)`` -- except
GFN-FF, which it spells ``gfn-ff`` and knows ``xtbff`` only as an alias; the
viewer's ``XTBFF`` goes in as a raw keyword so the comparison stays exact.
The viewer keeps its own writer all the same, and the reasons are recorded
here:

* OPI 3 cannot write the viewer's geometry reference (above);
* OPI adds an ``%output jsonpropfile/jsongbwfile`` block unless told not to
  -- a different run, so it is switched off here;
* OPI is the optional ``orca`` extra, not a core dependency, so a writer
  through it would leave a host without the extra with no saddle search, or
  need the viewer's writer beside it as a second copy;
* OPI 3's ``Calculator`` refuses an ORCA older than 7.0.0 unless its version
  check is switched off, and the system ORCA here is 6.1.1.  Writing an input
  needs no ORCA, so the check is off in this test.
"""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import pytest

from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import saddle, solvents

opi_core = pytest.importorskip('opi.core')
from opi.input.blocks import BlockGeom, BlockNeb  # noqa: E402
from opi.input.simple_keywords import (  # noqa: E402
    ExternalTools,
    Opt,
    SolvationModel,
    Solvent,
    Sqm,
)
from opi.input.structures import XyzFile  # noqa: E402

from delfin import opi_compat  # noqa: E402

Neb = opi_compat.neb_keywords()
#: The viewer's method keyword, as the typed OPI keyword of the same spelling.
_TYPED = {'XTB2': Sqm.XTB2, 'XTB1': Sqm.XTB1, 'ExtOpt': ExternalTools.EXTOPT}

_A = ('4\nammonia\n'
      'N   0.0000   0.0000   0.00\n'
      'H   0.9377   0.0000   0.00\n'
      'H  -0.4688   0.8121   0.00\n'
      'H  -0.4688  -0.8121   0.00\n')
_B = _A.replace('0.9377', '0.9500')


def test_the_pinned_opi_is_the_one_compared():
    import opi

    from delfin import doctor
    assert opi.__version__ == doctor.OPI_VERSION == '3.0.0'


def canonical(text: str) -> dict:
    """An ORCA input as ORCA reads it: keyword set, blocks, the geometry line."""
    keywords: list = []
    blocks: dict = {}
    star = None
    lines = [ln.split('#', 1)[0].strip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln]
    i = 0
    while i < len(lines):
        line = lines[i]
        low = line.lower()
        if line.startswith('!'):
            keywords += low[1:].split()
        elif low.startswith('%maxcore'):
            blocks['maxcore'] = {'': low.split()[1]}
        elif line.startswith('%'):
            name, body = low[1:].split()[0], {}
            i += 1
            while lines[i].lower() != 'end':
                key, _, value = lines[i].partition(' ')
                value = value.strip()
                body[key.lower()] = (value.lower() if value.lower()
                                     in ('true', 'false') else value)
                i += 1
            assert name not in blocks, f'block %{name} twice'
            blocks[name] = body
        elif line.startswith('*'):
            star = shlex.split(re.sub(r'^\*\s*', '* ', line).lower())
        i += 1
    return {'keywords': sorted(keywords), 'blocks': blocks, 'geometry': star}


@pytest.fixture
def recorded(tmp_path, monkeypatch):
    """The viewer's own runs, with a stand-in ORCA that keeps its input."""
    keep = tmp_path / 'kept'
    keep.mkdir()
    orca = tmp_path / 'orca' / 'orca'
    orca.parent.mkdir()
    orca.write_text(
        '#!/bin/sh\n'
        f'n=$(ls "{keep}" | wc -l)\n'
        f'cp in.inp "{keep}/$n.inp"\n'
        'echo "*** OPTIMIZATION RUN DONE ***"\n', encoding='utf-8')
    orca.chmod(0o755)
    monkeypatch.setattr(saddle, 'find_orca', lambda: str(orca))
    monkeypatch.setattr('delfin.dashboard.surff.find_orca7', lambda: None)
    real_find = gfn.find_binary
    monkeypatch.setattr(gfn, 'find_binary', lambda key: (
        str(orca) if key == 'gxtb' else real_find(key)))
    monkeypatch.setattr(saddle.os, 'cpu_count', lambda: 16)

    def last() -> str:
        files = sorted(keep.iterdir(), key=lambda p: int(p.stem))
        return files[-1].read_text(encoding='utf-8')
    return last


#: The geometry file OPI is given.  The viewer's is ``in.xyz`` beside the base
#: name ``in``, which OPI 3 refuses (see
#: :func:`test_opi_refuses_the_geometry_file_the_viewer_hands_orca`).
_OPI_START = 'start.xyz'


def _opi(tmp_path: Path, keywords: list, blocks: list, ranks: int,
         charge: int, mult: int, start: str = _OPI_START) -> str:
    work = tmp_path / 'opi'
    work.mkdir(exist_ok=True)
    (work / start).write_text(_A, encoding='utf-8')
    calc = opi_core.Calculator(basename='in', working_dir=work,
                               version_check=False)
    calc.json_via_input = False
    calc.structure = XyzFile(work / start, charge=charge, multiplicity=mult)
    calc.input.add_simple_keywords(*keywords)
    calc.input.ncores = ranks
    calc.input.memory = 2000
    if blocks:
        calc.input.add_blocks(*blocks)
    calc.write_input()
    return (work / 'in.inp').read_text(encoding='utf-8')


def _same_calculation(viewer: str, built: str) -> None:
    """Equal as ORCA reads them, the geometry file's name apart."""
    mine, theirs = canonical(viewer), canonical(built)
    assert mine['geometry'][-1] == 'in.xyz'
    assert theirs['geometry'][-1] == _OPI_START
    theirs['geometry'][-1] = 'in.xyz'
    assert mine == theirs, (viewer, built)


def test_opi_refuses_the_geometry_file_the_viewer_hands_orca(tmp_path):
    """The viewer hands ORCA ``in.xyz`` under the base name ``in`` on purpose:
    an OptTS writes the geometry it reached back over that file, and that is
    where :func:`saddle.optimise_to_saddle` reads it.  OPI 3 refuses exactly
    that pairing, so it cannot write the viewer's input as it is."""
    with pytest.raises(ValueError, match='would be overwritten'):
        _opi(tmp_path, [Sqm.XTB2, Opt.OPTTS], [], 1, 0, 1, start='in.xyz')


def _method(key: str):
    word = saddle.SADDLE_METHODS[key]
    return _TYPED.get(word) or opi_compat.make_keyword(word)


def _wet(key: str, solvent):
    liquid = '' if key == 'gxtb' else solvents.orca_keyword(solvent)
    if not liquid:
        return []
    name = re.fullmatch(r'ALPB\((.+)\)', liquid).group(1)
    return [SolvationModel.ALPB(Solvent(name.upper()))]


_OPTTS = [(m, s, cores, steps, ch, uhf)
          for m in ('gfn2', 'gfn1', 'gfnff')
          for s in (None, 'water', 'diethylether')
          for cores, steps, ch, uhf in ((1, 60, 0, 0), (8, 3, -1, 1))] + [
    ('gxtb', None, 8, 60, 0, 0), ('gxtb', None, 1, 12, 1, 1)]


@pytest.mark.parametrize('key,solvent,cores,steps,charge,uhf', _OPTTS)
def test_optts_input_is_the_same_both_ways(recorded, tmp_path, key, solvent,
                                           cores, steps, charge, uhf):
    saddle.optimise_to_saddle(_A, key, charge=charge, uhf=uhf,
                              solvent=solvent, max_steps=steps, cores=cores,
                              timeout=30, confirm=False)
    viewer = recorded()
    own = key == 'gxtb'
    geom = BlockGeom(calc_hess=True, recalc_hess=saddle.RECALC_HESS,
                     maxiter=max(5, steps), numhess=True if own else None)
    built = _opi(tmp_path, [_method(key), Opt.OPTTS, *_wet(key, solvent)],
                 [geom], 1 if own else min(cores, 16), charge, uhf + 1)
    _same_calculation(viewer, built)


_NEB = [(m, s, cores, images, ch, uhf)
        for m in ('gfn2', 'gfn1', 'gfnff')
        for s in (None, 'water')
        for cores, images, ch, uhf in ((8, 8, 0, 0), (4, 8, 1, 0),
                                       (8, 1, -1, 1), (1, 12, 0, 0))] + [
    ('gxtb', None, 8, 8, 0, 0), ('gxtb', None, 4, 6, 1, 1)]


@pytest.mark.parametrize('key,solvent,cores,images,charge,uhf', _NEB)
def test_neb_ts_input_is_the_same_both_ways(recorded, tmp_path, key, solvent,
                                            cores, images, charge, uhf):
    saddle.neb_to_saddle(_A, _B, key, charge=charge, uhf=uhf, solvent=solvent,
                         images=images, cores=cores, timeout=30,
                         confirm=False)
    viewer = recorded()
    own = key == 'gxtb'
    band = max(2, images)
    blocks = [BlockNeb(nimages=band, neb_end_xyzfile=Path('to.xyz'))]
    if own:
        blocks.append(BlockGeom(numhess=True))
    built = _opi(tmp_path, [_method(key), Neb.NEB_TS, *_wet(key, solvent)],
                 blocks, 1 if own else min(cores, band), charge, uhf + 1)
    _same_calculation(viewer, built)


def test_the_comparison_sees_a_difference():
    """The parser is not blind: one value, one keyword, the charge apart."""
    a = '! XTB2 OPTTS\n%geom\n  MaxIter 60\nend\n* xyzfile 0 1 in.xyz\n'
    assert canonical(a) == canonical(a.replace('XTB2 OPTTS', 'optts xtb2'))
    for b in (a.replace('60', '61'), a.replace('XTB2', 'XTB1'),
              a.replace('0 1', '1 1'), a.replace('%geom', '%neb')):
        assert canonical(a) != canonical(b)
