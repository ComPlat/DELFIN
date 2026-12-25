"""The alignment's RMSD value and its swap decision are pinned, not only RMSD 0.

The other alignment tests superpose a copy of a structure onto itself, where
every RMSD formula returns zero.  Two changes to
``tab_calculations_browser_alignment`` therefore passed them unnoticed:

* the RMSD averaged over atoms replaced by a sum over atoms, which leaves zero
  at zero and scales every nonzero value by sqrt(N);
* the local same-element swap step in ``_calc_refine_alignment_with_mapping``
  keeping a worse mapping instead of a better one.

Here the RMSD of two structures that do not superpose is compared with a value
worked out by hand and with Horn's quaternion solution, which shares no code
with the SVD in the module.  The swap step is exercised once with a better and
once with a worse result, and the function must keep the better mapping both
times.
"""

from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import tab_calculations_browser_alignment as alignment


def _horn_rmsd(reference, target):
    """Least-squares RMSD by Horn's unit-quaternion method (J. Opt. Soc. Am. A
    4, 629 (1987)): the largest eigenvalue of the 4x4 key matrix gives the
    minimal residual, without an SVD or a rotation matrix."""
    p = np.asarray(reference, dtype=float)
    q = np.asarray(target, dtype=float)
    p = p - p.mean(axis=0)
    q = q - q.mean(axis=0)
    s = p.T @ q
    sxx, sxy, sxz = s[0]
    syx, syy, syz = s[1]
    szx, szy, szz = s[2]
    key = np.array([
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ])
    largest = np.linalg.eigvalsh(key)[-1]
    residual = (p * p).sum() + (q * q).sum() - 2.0 * largest
    return float(np.sqrt(max(residual, 0.0) / p.shape[0]))


def test_a_stretched_pair_has_the_hand_computed_rmsd():
    """Two atoms 2 A apart against the same two atoms 4 A apart.

    After centring, each atom is 1 A from its partner whatever the rotation
    about the bond axis, so the RMSD is exactly 1.0.  Summing instead of
    averaging over the two atoms gives sqrt(2).
    """
    reference = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    target = np.array([[3.0, 2.0, 0.0], [7.0, 2.0, 0.0]])

    _aligned, rmsd = alignment._calc_kabsch_align(reference, target)

    assert rmsd == pytest.approx(1.0, abs=1e-12)


def test_a_distorted_molecule_has_the_rmsd_horn_computes():
    """A five-atom structure against a rotated, shifted and distorted copy."""
    reference = np.array([
        [0.000, 0.000, 0.000],
        [1.090, 0.000, 0.000],
        [-0.363, 1.028, 0.000],
        [-0.363, -0.514, 0.890],
        [-0.363, -0.514, -0.890],
    ])
    angle = np.deg2rad(37.0)
    rot = np.array([
        [np.cos(angle), -np.sin(angle), 0.0],
        [np.sin(angle), np.cos(angle), 0.0],
        [0.0, 0.0, 1.0],
    ])
    distortion = np.array([
        [0.00, 0.00, 0.00],
        [0.25, -0.10, 0.05],
        [-0.05, 0.20, 0.00],
        [0.10, 0.00, -0.15],
        [0.00, -0.20, 0.10],
    ])
    target = reference @ rot.T + np.array([2.0, -1.0, 0.5]) + distortion

    expected = _horn_rmsd(reference, target)
    aligned, rmsd = alignment._calc_kabsch_align(reference, target)

    assert expected > 0.05, "the test pair must not superpose exactly"
    assert rmsd == pytest.approx(expected, abs=1e-9)
    # The returned RMSD is the RMSD of the returned coordinates.
    direct = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    assert rmsd == pytest.approx(direct, abs=1e-12)


_REF = np.array([
    [0.000, 0.000, 0.000],
    [0.757, 0.586, 0.000],
    [-0.757, 0.586, 0.000],
])
_SYMBOLS = ["o", "h", "h"]


def _refine_with_swap_result(monkeypatch, swap_rmsd):
    """Run the refinement with the swap step answering ``swap_rmsd``.

    The element assignment is held at the starting mapping so that the swap
    step is the only thing that can change the answer.
    """
    start = np.array([0, 1, 2])
    swapped = np.array([0, 2, 1])
    swap_aligned = np.full_like(_REF, 9.0)
    monkeypatch.setattr(
        alignment, "_calc_element_assignment_for_rotation",
        lambda *_args, **_kw: start.copy(),
    )
    monkeypatch.setattr(
        alignment, "_calc_local_swap_optimize_mapping",
        lambda *_args, **_kw: (swap_aligned, swap_rmsd, swapped.copy()),
    )
    target = _REF + np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [0.0, -0.1, 0.0]])
    _, start_rmsd = alignment._calc_kabsch_align(_REF, target, mapping=start)
    aligned, rmsd, mapping = alignment._calc_refine_alignment_with_mapping(
        _SYMBOLS, _SYMBOLS, _REF, target, start,
    )
    return start_rmsd, aligned, rmsd, mapping, swap_aligned, swapped


def test_a_swap_that_lowers_the_rmsd_is_kept(monkeypatch):
    start_rmsd = _refine_with_swap_result(monkeypatch, 0.0)[0]
    assert start_rmsd > 0.01
    better = start_rmsd / 2.0
    _, aligned, rmsd, mapping, swap_aligned, swapped = _refine_with_swap_result(
        monkeypatch, better,
    )
    assert rmsd == pytest.approx(better)
    assert mapping.tolist() == swapped.tolist()
    assert np.array_equal(aligned, swap_aligned)


def test_a_swap_that_raises_the_rmsd_is_discarded(monkeypatch):
    start_rmsd = _refine_with_swap_result(monkeypatch, 0.0)[0]
    worse = start_rmsd * 2.0
    _, aligned, rmsd, mapping, swap_aligned, _ = _refine_with_swap_result(
        monkeypatch, worse,
    )
    assert rmsd == pytest.approx(start_rmsd)
    assert mapping.tolist() == [0, 1, 2]
    assert not np.array_equal(aligned, swap_aligned)
