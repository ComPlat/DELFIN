"""A relaxed 2D map is a map: every cell relaxed, in order, and honest.

xtb is never run here: :func:`gfn_optimize.optimize_with_gfn` is replaced by a
fake that meets the held distances exactly, names the cell it relaxed in the
geometry's comment line (so a test can read which cell the next one was
warm-started from), and prices each cell from a table.
"""
from __future__ import annotations

import math

import pytest

from delfin.common.units import HARTREE_TO_KCAL_MOL
from delfin.dashboard import relaxed_map as rm

A = ('distance', [0, 1])
B = ('distance', [2, 3])
VA = [1.0, 1.5, 2.0]
VB = [1.1, 1.3]


def _unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def geometry(a, b, tag):
    """Four atoms whose 0-1 distance is *a* and 2-3 distance is *b*."""
    p0 = [0.11, 0.23, 0.37]
    p1 = [p0[k] + a * u for k, u in enumerate(_unit([0.48, 0.61, 0.64]))]
    p2 = [3.13, 2.71, 1.93]
    p3 = [p2[k] + b * u for k, u in enumerate(_unit([-0.52, 0.33, 0.79]))]
    rows = [f'H {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}' for p in (p0, p1, p2, p3)]
    return f'4\n{tag}\n' + '\n'.join(rows) + '\n'


START = geometry(1.2, 1.2, 'input')


def table(a, b):
    """A surface with its lowest cell at (1.5, 1.3)."""
    return -1.0 + 0.01 * (a - 1.5) ** 2 + 0.02 * (b - 1.3) ** 2


class Fake:
    def __init__(self, fail=(), shift_after=None):
        self.calls = []
        self.fail = set(fail)
        self.shift_after = shift_after

    def __call__(self, xyz, method='gfnff', **kw):
        held = kw['constraints']
        a, b = held[0]['value'], held[1]['value']
        self.calls.append({'start': xyz.splitlines()[1], 'a': a, 'b': b,
                           'kw': kw})
        if (a, b) in self.fail:
            return {'ok': False, 'xyz': xyz, 'energy': None,
                    'status': 'GFN2 did not converge.'}
        shift = (0.001 if self.shift_after is not None
                 and len(self.calls) > self.shift_after else 0.0)
        return {'ok': True, 'xyz': geometry(a, b, f'{a},{b}'),
                'energy': table(a, b) + shift, 'status': 'converged in 3'}


@pytest.fixture
def fake(monkeypatch):
    made = Fake()
    monkeypatch.setattr(rm._gfn, 'optimize_with_gfn', made)
    return made


def _use(monkeypatch, made):
    monkeypatch.setattr(rm._gfn, 'optimize_with_gfn', made)
    return made


def test_cells_are_walked_in_a_serpentine_each_from_its_neighbour(fake):
    out = rm.relaxed_map(START, A, B, VA, VB, hysteresis=False)
    walked = [(c['a'], c['b']) for c in fake.calls]
    assert walked == [(1.0, 1.1), (1.0, 1.3), (1.5, 1.3), (1.5, 1.1),
                      (2.0, 1.1), (2.0, 1.3)]
    starts = [c['start'] for c in fake.calls]
    assert starts[0] == 'input'
    assert starts[1:] == [f'{a},{b}' for a, b in walked[:-1]]
    assert out['order'] == [(0, 0), (0, 1), (1, 1), (1, 0), (2, 0), (2, 1)]
    # Both values held exactly, at the level asked for.
    for call in fake.calls:
        assert {h['mode'] for h in call['kw']['constraints']} == {'fix'}
        assert call['kw']['level'] == rm._gfn.OPTIMISE_LEVEL


def test_the_way_back_walks_the_reverse_order_from_where_it_ended(fake):
    rm.relaxed_map(START, A, B, VA, VB)
    walked = [(c['a'], c['b']) for c in fake.calls]
    assert len(walked) == 12
    assert walked[6:] == list(reversed(walked[:6]))
    assert fake.calls[6]['start'] == '2.0,1.3'


def test_a_cancel_ends_the_map_after_the_cell_that_is_running(monkeypatch):
    made = _use(monkeypatch, Fake())
    asked = []

    def stop():
        asked.append(len(made.calls))
        return len(made.calls) >= 2

    out = rm.relaxed_map(START, A, B, VA, VB, should_stop=stop)
    assert len(made.calls) == 2
    assert out['cancelled'] is True
    assert out['not_run'] == [(1, 1), (1, 0), (2, 0), (2, 1)]
    assert out['hysteresis'] is None
    assert out['energies'][0][0] is not None and out['energies'][1][1] is None


def test_a_failed_cell_is_reported_and_not_warm_started_from(monkeypatch):
    made = _use(monkeypatch, Fake(fail={(1.5, 1.3)}))
    out = rm.relaxed_map(START, A, B, VA, VB)
    assert out['energies'][1][1] is None
    assert out['geometries'][1][1] is None
    assert [(f['cell'], f['pass']) for f in out['failed']] == [
        ((1, 1), 'forward'), ((1, 1), 'backward')]
    assert 'did not converge' in out['failed'][0]['status']
    # The cell after the failure starts from the last cell that worked.
    after = [c for c in made.calls if (c['a'], c['b']) == (1.5, 1.1)][0]
    assert after['start'] == '1.0,1.3'
    assert '2 failed' in out['status']


def test_a_missed_held_value_is_a_failed_cell(monkeypatch):
    made = Fake()

    def wrong(xyz, method='gfnff', **kw):
        got = made(xyz, method, **kw)
        held = kw['constraints']
        if (held[0]['value'], held[1]['value']) == (2.0, 1.1):
            got['xyz'] = geometry(2.2, 1.1, 'missed')
        return got

    _use(monkeypatch, wrong)
    out = rm.relaxed_map(START, A, B, VA, VB, hysteresis=False)
    assert out['energies'][2][0] is None
    assert out['failed'][0]['cell'] == (2, 0)
    assert 'missed' in out['failed'][0]['status']
    # A geometry that missed its values is not a start for the next cell.
    after = [c for c in made.calls if (c['a'], c['b']) == (2.0, 1.3)][0]
    assert after['start'] == '1.5,1.1'


def test_energies_are_kcal_above_the_lowest_cell(fake):
    out = rm.relaxed_map(START, A, B, VA, VB, hysteresis=False)
    assert out['lowest'] == (1, 1)
    assert out['energies'][1][1] == 0.0
    for i, a in enumerate(VA):
        for j, b in enumerate(VB):
            want = (table(a, b) - table(1.5, 1.3)) * HARTREE_TO_KCAL_MOL
            assert out['energies'][i][j] == pytest.approx(want, abs=1e-9)
    assert min(v for row in out['energies'] for v in row) == 0.0


def test_hysteresis_is_the_way_back_minus_the_way_out(monkeypatch):
    # Every relaxation on the way back lands 1 mEh higher.
    _use(monkeypatch, Fake(shift_after=6))
    out = rm.relaxed_map(START, A, B, VA, VB)
    loop = out['hysteresis']
    step = 0.001 * HARTREE_TO_KCAL_MOL
    for row in loop['cells']:
        for d in row:
            assert d == pytest.approx(step, abs=1e-9)
    assert loop['max'] == pytest.approx(step)
    assert loop['rms'] == pytest.approx(step)
    assert loop['disagree'] == 6
    # The map keeps the lower answer of the two walks.
    assert out['energies'] == out['forward']
    assert out['backward'][1][1] == pytest.approx(step)


def test_cells_stream_as_they_land(fake):
    seen = []
    rm.relaxed_map(START, A, B, VA, VB, on_cell=seen.append)
    assert [s['done'] for s in seen] == list(range(1, 13))
    assert {s['total'] for s in seen} == {12}
    assert [s['pass'] for s in seen] == ['forward'] * 6 + ['backward'] * 6
    assert seen[0]['cell'] == (0, 0) and seen[0]['ok']


def test_the_lowest_path_finds_the_pass_between_two_minima():
    grid = [[0.0, 3.0, 9.0, 1.0],
            [2.0, 5.0, 4.0, 2.0],
            [3.0, 8.0, 7.0, 3.0]]
    got = rm.lowest_pass(grid)
    assert got['minima'] == [(0, 0), (0, 3)]
    assert got['top'] == (1, 2) and got['top_energy'] == 4.0
    assert got['path'][0] == (0, 0) and got['path'][-1] == (0, 3)


BUTANE = """14
butane
C     -1.10261211    -1.11801611    -0.48654796
C     -0.54233478     0.25681061    -0.81689123
C      0.84838747     0.50395003    -0.23165332
C      0.86845001     0.53595544     1.28879349
H     -1.28749836    -1.22861409     0.58594900
H     -0.41553663    -1.90896012    -0.80341145
H     -2.05524966    -1.26953034    -1.00429403
H     -1.23772945     1.02772986    -0.46498638
H     -0.48372104     0.35670971    -1.90729406
H      1.21719970     1.46650930    -0.60562093
H      1.54539515    -0.26295991    -0.58908447
H      0.61623321    -0.43995710     1.71381776
H      0.16092706     1.27607116     1.67571319
H      1.86808943     0.80430156     1.64551038
"""


@pytest.mark.parametrize('target', [-120.0, -60.0, 60.0, 120.0, 180.0])
def test_a_torsion_is_placed_by_turning_one_end(target):
    held = [{'kind': 'dihedral', 'atoms': [0, 1, 2, 3], 'value': target,
             'mode': 'fix'}]
    out = rm.placed(BUTANE, held)
    assert rm._miss(out, held[0]) < 0.01
    assert out.splitlines()[1] == 'butane'
    # Every C-C and C-H bond kept its length: a turn, not a twist.
    before = rm._bond_lengths(BUTANE, rm._gfn.bond_graph(BUTANE))
    after = rm._bond_lengths(out, rm._gfn.bond_graph(BUTANE))
    assert max(abs(before[p] - after[p]) for p in before) < 1e-6


def test_each_cell_is_handed_to_xtb_with_its_values_already_set(monkeypatch):
    seen = []

    def still(xyz, method='gfnff', **kw):
        # Relaxes nothing: the cell is only right if its start already was.
        seen.append(xyz)
        return {'ok': True, 'xyz': xyz, 'energy': -13.0, 'status': 'ok'}

    _use(monkeypatch, still)
    out = rm.relaxed_map(BUTANE, ('dihedral', [0, 1, 2, 3]),
                         ('angle', [0, 1, 2]), [60.0, 180.0], [110.0],
                         hysteresis=False)
    assert out['failed'] == []
    got = [rm._value_in(x, {'kind': 'dihedral', 'atoms': [0, 1, 2, 3]})
           for x in seen]
    assert got == pytest.approx([60.0, 180.0], abs=0.01)


def test_a_distance_between_unbonded_atoms_is_left_to_the_restraint():
    held = [{'kind': 'distance', 'atoms': [0, 13], 'value': 2.5,
             'mode': 'fix'}]
    assert rm.placed(BUTANE, held).splitlines()[2:] == \
        rm._ge.to_xyz(rm._ge.parse_xyz(BUTANE), comment='').splitlines()[2:]


def test_a_coordinate_with_the_wrong_atom_count_is_refused(fake):
    with pytest.raises(ValueError):
        rm.relaxed_map(START, ('angle', [0, 1]), B, VA, VB)
