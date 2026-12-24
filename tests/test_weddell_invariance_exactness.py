"""Exactness of every transform: the inverse restores the input frame (F2)."""
import numpy as np

from delfin.weddell.bench.invariance import (
    _parse_rows, atom_permutation, reflection, rotation, round4, translation,
)

ROWS = ["Fe 0.0 0.0 0.0", "O 2.1 0.0 0.0", "O -2.1 0.0 0.0",
       "C 0.0 2.0 0.0", "C 0.0 -2.0 0.0"]


def _xyz(rows):
    return [tuple(_parse_rows(rows)[1][k]) for k in range(len(rows))]


def test_permutation_inverse():
    permuted, inverse = atom_permutation(ROWS, seed=0)
    restored = [None] * len(ROWS)
    for new_i, old_i in inverse.items():
        restored[old_i] = permuted[new_i]
    assert restored == ROWS


def test_reflection_is_own_inverse():
    rows = reflection(ROWS)
    again = reflection(rows)
    assert _xyz(again) == _xyz(ROWS)


def test_translation_inverse():
    rows = translation(ROWS, 1e3)
    back = translation(rows, -1e3)
    for a, b in zip(_xyz(back), _xyz(ROWS)):
        assert all(abs(x - y) < 1e-6 for x, y in zip(a, b))


def test_rotation_preserves_distances():
    syms, xyz = _parse_rows(rotation(ROWS, seed=1))
    osyms, oxyz = _parse_rows(ROWS)
    d0 = np.linalg.norm(np.array(oxyz[0]) - np.array(oxyz[1]))
    d1 = np.linalg.norm(np.array(xyz[0]) - np.array(xyz[1]))
    assert abs(d0 - d1) < 1e-6  # rows carry 6 decimals


def test_round4_deviation_bounded():
    syms, xyz = _parse_rows(round4(ROWS))
    osyms, oxyz = _parse_rows(ROWS)
    for a, b in zip(xyz, oxyz):
        assert all(abs(x - y) <= 5e-5 for x, y in zip(a, b))
