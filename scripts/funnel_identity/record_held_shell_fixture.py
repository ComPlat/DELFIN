"""Record the real ORCA/xTB runs behind tests/test_constructor_funnel.py's
held-shell check (tests/fixtures/held_shell_xtb/).

A synthetic square-planar Pt(NH3)2Cl2 with one Pt-N bond stretched to 2.30 A
is optimised twice with GFN2-xTB through ORCA: once with
MANTA_OPT=xtb_held_shell's constraints, once free.  The input DELFIN writes
and the geometry ORCA returns are kept for both, so the test checks the
physics on every machine without ORCA, and fails when DELFIN's input drifts
from the one that was recorded.

    PYTHONPATH=<delfin> python -B scripts/funnel_identity/record_held_shell_fixture.py
"""

from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "tests" / "fixtures" / "held_shell_xtb"

#: The stretched geometry (Pt-N3 2.30 A instead of 2.05 A); synthetic.
STRETCHED = [
    "Pt 0.000000 0.000000 0.000000",
    "Cl 2.300000 0.000000 0.000000",
    "Cl 0.000000 2.300000 0.000000",
    "N -2.300000 0.000000 0.000000",
    "N 0.000000 -2.050000 0.000000",
    "H -2.640000 0.950000 0.000000",
    "H -2.640000 -0.475000 0.823000",
    "H -2.640000 -0.475000 -0.823000",
    "H 0.950000 -2.390000 0.000000",
    "H -0.475000 -2.390000 0.823000",
    "H -0.475000 -2.390000 -0.823000",
]


def main() -> int:
    from delfin.guppy_sampling import _write_xtb_input, held_shell_atoms
    from delfin.orca import run_orca

    OUT.mkdir(parents=True, exist_ok=True)
    for name, fixed in (("held", held_shell_atoms(STRETCHED)), ("free", None)):
        with tempfile.TemporaryDirectory(dir=REPO / "scripts" / "funnel_identity") as tmp:
            work = Path(tmp)
            _write_xtb_input(work / "XTB.inp", STRETCHED, charge=0, multiplicity=1, pal=1,
                             maxcore=500, method="XTB2", fixed_atoms=fixed)
            if not run_orca(str(work / "XTB.inp"), str(work / "XTB.out"), working_dir=work):
                print(f"{name}: ORCA failed", file=sys.stderr)
                return 1
            target = OUT / name
            target.mkdir(exist_ok=True)
            shutil.copy(work / "XTB.inp", target / "XTB.inp")
            # ORCA's comment line names the scratch path; keep only the energy.
            lines = (work / "XTB.xyz").read_text(encoding="utf-8").splitlines()
            energy = lines[1].split(" E ")[-1].strip() if " E " in lines[1] else ""
            lines[1] = f"ORCA GFN2-xTB {name} optimisation E {energy}".rstrip()
            (target / "XTB.xyz").write_text("\n".join(lines) + "\n", encoding="utf-8")
            print(f"{name}: recorded to {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
