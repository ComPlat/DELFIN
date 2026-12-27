"""xtb_optimize / xtb_hessian report the energy of the converged geometry.

With ``--opt`` or ``--ohess`` xtb prints the single-point SUMMARY of the
input structure before the optimisation and the SUMMARY of the converged
structure at the end. The reported ``energy_Eh`` belongs to the returned
geometry (``xtbopt.xyz``), so it must be the final value.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin.tools._registry import get
from delfin.tools.adapters import xtb_native as X

_HAS_XTB = shutil.which("xtb") is not None
# Water with a stretched O-H bond and an opened angle: the start energy lies
# about 12 kcal/mol above the optimum (GFN2-xTB, xtb 6.7.1).
_DISTORTED_H2O = "3\n\nO 0.0 0.0 0.0\nH 0.0 0.0 1.10\nH 1.05 0.0 -0.20\n"

# Excerpt of a real ``xtb w.xyz --gfn 2 --opt normal`` output (xtb 6.7.1).
_OPT_OUTPUT = """\
         :::::::::::::::::::::::::::::::::::::::::::::::::::::
         ::                     SUMMARY                     ::
         :::::::::::::::::::::::::::::::::::::::::::::::::::::
         :: total energy              -5.050635390400 Eh    ::
         :: gradient norm              0.142196446081 Eh/a0 ::
 * total energy  :    -5.0506354 Eh     change       -0.8704149E-13 Eh
 * total energy  :    -5.0705439 Eh     change       -0.1396829E-05 Eh
 total energy gain   :        -0.0199085 Eh      -12.4928 kcal/mol
         :::::::::::::::::::::::::::::::::::::::::::::::::::::
         ::                     SUMMARY                     ::
         :::::::::::::::::::::::::::::::::::::::::::::::::::::
         :: total energy              -5.070543857826 Eh    ::
         :: gradient norm              0.000984921721 Eh/a0 ::
          | TOTAL ENERGY               -5.070543857826 Eh   |
"""


def test_parse_energy_takes_the_converged_summary_not_the_start_one():
    assert X._parse_energy(_OPT_OUTPUT) == pytest.approx(-5.070543857826, abs=1e-12)


def test_parse_energy_of_a_single_point_is_unchanged():
    sp = "| TOTAL ENERGY  -5.084832242975 Eh |\n| HOMO-LUMO GAP  15.166 eV |"
    assert X._parse_energy(sp) == pytest.approx(-5.084832242975, abs=1e-12)
    assert X._parse_energy("no energy here") is None


def _xyz_energy(path: Path) -> float:
    # xtb writes "energy: <E> gnorm: ..." on the comment line of xtbopt.xyz
    comment = path.read_text().splitlines()[1].split()
    return float(comment[comment.index("energy:") + 1])


#: With --ohess the reported energy comes from the Hessian run's SCC, while
#: xtbopt.xyz carries the optimiser's last SCC at the same geometry. In gas
#: phase the two agree to the printed digit; under ALPB they differ by about
#: 5e-10 Eh (xtb 6.7.1, this molecule), which is SCC convergence noise.
#: 1e-6 Eh (6e-4 kcal/mol) leaves that noise three orders of magnitude of
#: room and stays four orders below the 2e-2 Eh start/optimum gap.
_SAME_GEOMETRY_EH = 1e-6


@pytest.mark.skipif(not _HAS_XTB, reason="xtb binary not installed")
@pytest.mark.parametrize("solvent", [None, "water"])
@pytest.mark.parametrize("step", ["xtb_optimize", "xtb_hessian"])
def test_reported_energy_belongs_to_the_returned_geometry(step, solvent,
                                                          tmp_path):
    geo = tmp_path / "h2o.xyz"
    geo.write_text(_DISTORTED_H2O)
    wd = tmp_path / step
    wd.mkdir()
    kwargs = {"solvent": solvent} if solvent else {}
    res = get(step).execute(wd, geometry=geo, cores=1, charge=0, **kwargs)
    assert res.status.value == "success"
    final = _xyz_energy(res.geometry)
    assert res.data["energy_Eh"] == pytest.approx(final, abs=_SAME_GEOMETRY_EH)
    # the start geometry's energy is far from it (the defect's symptom)
    start = X._parse_float(r"total energy\s+(-?\d+\.\d+)\s*Eh",
                           res.output_file.read_text())
    assert start - final > 0.01
