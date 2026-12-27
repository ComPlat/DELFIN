"""SELECTION_ENERGY with the real programs (skipped where a binary is absent).

One small metal frame (ZnCl2, closed shell): every method gives a finite
energy in sp, and the held-shell optimisation (opt) gives one no higher than
the single point on the frame as built.
"""
from __future__ import annotations

import pytest

from delfin.workflows import selection_energy as se

ZNCL2 = ["Zn 0.000000 0.000000 0.000000", "Cl 2.250000 0.000000 0.000000",
         "Cl -2.250000 0.100000 0.000000"]


def _have(method):
    if method == "gxtb":
        from delfin import gxtb
        try:
            gxtb.require()
            return True
        except Exception:                           # noqa: BLE001
            return False
    from delfin.manta import _gfnff_rank as ranking
    return ranking.available(method)


@pytest.mark.parametrize("method", ["gfnff", "gfn2", "gxtb"])
def test_a_single_point_with_the_real_program(method):
    if not _have(method):
        pytest.skip(f"no {method} binary here")
    energy = se.selection_frame_energy(ZNCL2, method=method, mode="sp", charge=0,
                                       multiplicity=1)
    assert energy == energy and abs(energy) > 1.0           # finite, kcal/mol


@pytest.mark.parametrize("method", ["gfn2", "gxtb"])
def test_the_held_shell_energy_is_not_above_the_single_point(method):
    if not _have(method):
        pytest.skip(f"no {method} binary here")
    se._OPT_CACHE.clear()
    sp = se.selection_frame_energy(ZNCL2, method=method, mode="sp", charge=0, multiplicity=1)
    opt = se.selection_frame_energy(ZNCL2, method=method, mode="opt", charge=0, multiplicity=1)
    assert opt <= sp + 0.05
