"""IDPP paths (delfin.dashboard.path_idpp): endpoints, clashes, smoothness.

Smidstrup et al., J. Chem. Phys. 140, 214106 (2014).  No xtb or ORCA here:
energies are injected.
"""

import numpy as np
import pytest

from delfin.dashboard import path_idpp as idpp
from delfin.dashboard import saddle

#: How far a pair may come closer than it is at the nearer of the two ends.
#: A turning methyl passes the eclipsed form, where the 1,4 H-H pairs are
#: really 0.15 A shorter than staggered; 0.2 A leaves room for that and
#: still catches a straight line (0.47 A on the C-H bonds below).
CLASH_TOLERANCE = 0.2


def _ethane(turn_degrees: float) -> np.ndarray:
    """Staggered ethane with the second methyl turned by *turn_degrees*."""
    rows = [(0.0, 0.0, 0.765), (0.0, 0.0, -0.765)]
    for k in range(3):
        a = np.radians(120.0 * k)
        rows.append((1.02 * np.cos(a), 1.02 * np.sin(a), 1.125))
    for k in range(3):
        a = np.radians(60.0 + 120.0 * k + turn_degrees)
        rows.append((1.02 * np.cos(a), 1.02 * np.sin(a), -1.125))
    return np.array(rows)


def _closest_approach(images):
    ends = np.minimum(idpp.distances(images[0]), idpp.distances(images[-1]))
    upper = np.triu_indices(len(images[0]), 1)
    return min(float((idpp.distances(x) - ends)[upper].min()) for x in images)


def test_the_gradient_is_the_derivative_of_the_objective():
    rng = np.random.default_rng(7)
    x = rng.normal(size=(6, 3)) * 1.5
    target = idpp.distances(rng.normal(size=(6, 3)) * 1.5)
    _, grad = idpp.objective(x, target)
    step = 1e-6
    numeric = np.zeros_like(x)
    for i in range(6):
        for k in range(3):
            up, down = x.copy(), x.copy()
            up[i, k] += step
            down[i, k] -= step
            numeric[i, k] = (idpp.objective(up, target)[0]
                             - idpp.objective(down, target)[0]) / (2 * step)
    assert np.allclose(numeric, grad, atol=1e-6)


def test_the_ends_are_exact():
    a, b = _ethane(0.0), _ethane(120.0)
    kept = idpp.band(a, b, 6, align=False)['images']
    assert len(kept) == 8
    assert np.array_equal(kept[0], a) and np.array_equal(kept[-1], b)
    turned = idpp.band(a, b + [1.0, -2.0, 0.5], 6)['images']
    assert np.array_equal(turned[0], a)
    assert np.allclose(idpp.distances(turned[-1]), idpp.distances(b),
                       atol=1e-10)


def test_a_turned_methyl_keeps_its_bonds_where_a_straight_line_does_not():
    a, b = _ethane(0.0), _ethane(120.0)
    made = idpp.band(a, b, 8)
    assert made['converged']
    assert _closest_approach(made['images']) > -CLASH_TOLERANCE
    assert min(idpp.distances(x)[1, 5:].min() for x in made['images']) > 1.0
    straight = [a + s * (b - a) for s in np.linspace(0.0, 1.0, 10)]
    assert _closest_approach(straight) < -0.4
    assert min(idpp.distances(x)[1, 5:].min() for x in straight) < 0.7


def test_the_band_is_smooth():
    a, b = _ethane(0.0), _ethane(120.0)
    images = idpp.band(a, b, 8)['images']
    steps = [images[k + 1] - images[k] for k in range(len(images) - 1)]
    lengths = [np.linalg.norm(s) for s in steps]
    assert max(lengths) / min(lengths) < 1.5
    for one, two in zip(steps, steps[1:]):
        cosine = np.sum(one * two) / (np.linalg.norm(one) * np.linalg.norm(two))
        assert cosine > 0.8


def _doc(x):
    symbols = ['C', 'C'] + ['H'] * 6
    return f'{len(x)}\n\n' + ''.join(
        f'{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n' for s, p in zip(symbols, x))


def test_the_estimate_is_the_highest_interior_image():
    a, b = _ethane(0.0), _ethane(120.0)
    # A made-up surface whose top is half way across.

    def energy_of(x):
        here = np.linalg.norm(x - a)
        there = np.linalg.norm(x - idpp.aligned_onto(b, a))
        return float(np.sin(np.pi * here / (here + there)))

    got = idpp.estimate(_doc(a), _doc(b), images=7, energy_of=energy_of)
    assert got['ok'] and got['calls'] == 9
    assert got['image'] == 4
    # No barrier is claimed from an unrelaxed band.
    assert got['rise_to_image'] > 0 and got['barrier'] is None


def test_different_atoms_are_refused():
    a = _ethane(0.0)
    other = _doc(a).replace('H ', 'F ', 1)
    got = idpp.estimate(_doc(a), other, energy_of=lambda x: 0.0)
    assert not got['ok'] and got['calls'] == 0


def test_a_method_without_band_energies_is_refused():
    a = _doc(_ethane(0.0))
    got = idpp.estimate(a, a, 'gxtb')
    assert not got['ok'] and 'path finder' in got['status']


def test_atoms_in_another_order_are_named():
    a = _ethane(0.0)
    swapped = _doc(a).splitlines()
    swapped[2], swapped[4] = swapped[4], swapped[2]
    got = idpp.estimate(_doc(a), '\n'.join(swapped) + '\n',
                        energy_of=lambda x: 0.0)
    assert not got['ok'] and got['status'].startswith('Atom 1 is C')


@pytest.mark.parametrize('method, solvent, expected', [
    ('gfn2', None, 'idpp'), ('gfn2', 'water', 'path'),
    ('gfnff', None, 'path'), ('gxtb', None, 'path')])
def test_the_band_is_the_default_only_where_it_was_measured(
        monkeypatch, method, solvent, expected):
    used = []
    monkeypatch.setattr(idpp, 'estimate', lambda *a, **k: used.append(
        'idpp') or {'ok': False, 'status': 'no'})
    monkeypatch.setattr(saddle._gfn, 'walk_the_path', lambda *a, **k: used.append(
        'path') or {'ok': False, 'status': 'no'})
    saddle.path_to_saddle('x', 'y', method, solvent=solvent)
    assert used == [expected]


def test_path_to_saddle_climbs_from_the_band_when_asked(monkeypatch):
    seen = {}

    def fake_estimate(r, p, method, **kw):
        seen['estimate'] = True
        return {'ok': True, 'ts': 'guess', 'barrier': 1.0, 'calls': 12}

    def fake_climb(xyz, method, **kw):
        seen['climbed_from'] = xyz
        return {'ok': True, 'xyz': xyz, 'seconds': 0.1}

    monkeypatch.setattr(idpp, 'estimate', fake_estimate)
    monkeypatch.setattr(saddle, 'optimise_to_saddle', fake_climb)
    monkeypatch.setattr(saddle._gfn, 'walk_the_path',
                        lambda *a, **k: pytest.fail('path finder ran'))
    out = saddle.path_to_saddle('x', 'y', start='idpp')
    assert seen == {'estimate': True, 'climbed_from': 'guess'}
    assert out['ok'] and out['stage'] == 'saddle'
