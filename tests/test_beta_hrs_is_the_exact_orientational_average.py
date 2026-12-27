"""beta_HRS equals the isotropic orientational average it is defined as.

beta_HRS^2 = <beta_ZZZ^2> + <beta_XZZ^2> over all molecular orientations
(Bersohn, Pao, Frisch, J. Chem. Phys. 45, 3184 (1966)).  The reference here
is computed independently: the lab-frame tensor is rotated explicitly and
averaged over SO(3) with a product quadrature (Gauss-Legendre in cos(beta),
uniform in alpha and gamma), which is exact for the degree-6 polynomial in
the rotation matrix that the average involves.
"""

import itertools
import math

import numpy as np
import pytest

from delfin.parser import calculate_beta_properties

AXES = "xyz"


def _rotations(n_beta=16, n_angle=14):
    nodes, weights = np.polynomial.legendre.leggauss(n_beta)
    angles = 2.0 * np.pi * np.arange(n_angle) / n_angle
    mats, wts = [], []
    for cb, wb in zip(nodes, weights):
        sb = math.sqrt(1.0 - cb * cb)
        ry = np.array([[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]])
        for a in angles:
            rz1 = np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])
            for g in angles:
                rz2 = np.array([[math.cos(g), -math.sin(g), 0.0], [math.sin(g), math.cos(g), 0.0], [0.0, 0.0, 1.0]])
                mats.append(rz1 @ ry @ rz2)
                wts.append(wb)
    wts = np.array(wts)
    return np.array(mats), wts / wts.sum()


_R, _W = _rotations()


def _so3_beta_hrs(tensor: np.ndarray) -> float:
    lab = np.einsum("nIa,nJb,nKc,abc->nIJK", _R, _R, _R, tensor)
    return math.sqrt(float((_W * (lab[:, 2, 2, 2] ** 2 + lab[:, 0, 2, 2] ** 2)).sum()))


def _as_dict(tensor: np.ndarray) -> dict:
    return {
        a + b + c: float(tensor[AXES.index(a), AXES.index(b), AXES.index(c)])
        for a, b, c in itertools.product(AXES, repeat=3)
    }


def _kleinman(tensor: np.ndarray) -> np.ndarray:
    return sum(tensor.transpose(p) for p in itertools.permutations(range(3))) / 6.0


def _hrs(tensor: np.ndarray, mode: str) -> float:
    return calculate_beta_properties(_as_dict(tensor), 0.0, 0.0, 1.0, kleinman_mode=mode)["beta_HRS_au"]


def test_the_quadrature_reproduces_a_known_rational_average():
    # beta_xxx = beta_xyy = beta_yxy = beta_yyx = 1: <ZZZ^2> + <XZZ^2> = 24/35.
    t = np.zeros((3, 3, 3))
    for key in ("xxx", "xyy", "yxy", "yyx"):
        t[tuple(AXES.index(c) for c in key)] = 1.0
    assert _so3_beta_hrs(t) ** 2 == pytest.approx(24.0 / 35.0, rel=1e-12)
    assert _hrs(t, "off") ** 2 == pytest.approx(24.0 / 35.0, rel=1e-12)


@pytest.mark.parametrize("seed", range(6))
def test_a_kleinman_tensor_gives_the_exact_average(seed):
    t = _kleinman(np.random.default_rng(seed).normal(scale=500.0, size=(3, 3, 3)))
    for mode in ("off", "on", "auto"):
        assert _hrs(t, mode) == pytest.approx(_so3_beta_hrs(t), rel=1e-10)


@pytest.mark.parametrize("seed", range(6))
def test_a_full_non_kleinman_tensor_gives_the_exact_average(seed):
    t = np.random.default_rng(100 + seed).normal(scale=500.0, size=(3, 3, 3))
    # Raw tensor: averaged as it is.
    assert _hrs(t, "off") == pytest.approx(_so3_beta_hrs(t), rel=1e-10)
    # Kleinman mode averages the symmetrised tensor.
    assert _hrs(t, "on") == pytest.approx(_so3_beta_hrs(_kleinman(t)), rel=1e-10)


def test_the_kleinman_closed_form_pairs_beta_iii_with_beta_ijj():
    # Kleinman-reduced Bersohn expression, written out independently.
    t = _kleinman(np.random.default_rng(7).normal(size=(3, 3, 3)))
    b = lambda s: t[tuple(AXES.index(c) for c in s)]  # noqa: E731
    pairs = [(i, j) for i in AXES for j in AXES if i != j]
    value = (
        6 / 35 * sum(b(i * 3) ** 2 for i in AXES)
        + 16 / 105 * sum(b(i * 3) * b(i + j + j) for i, j in pairs)
        + 38 / 105 * sum(b(i + i + j) ** 2 for i, j in pairs)
        + 16 / 105 * sum(b(i + i + j) * b(j + k + k) for i, j, k in ("xyz", "yzx", "zxy"))
        + 20 / 35 * b("xyz") ** 2
    )
    assert _hrs(t, "on") ** 2 == pytest.approx(value, rel=1e-10)
