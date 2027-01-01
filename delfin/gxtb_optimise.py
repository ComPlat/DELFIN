"""g-xTB optimisation, free or with the held shell, through the build.

``MANTA_OPT_METHOD=gxtb`` asks the optimisation stage for g-xTB, which
ORCA has no keyword for.  This module drives the build through its CLI
directly: ``--gxtb --opt``, gas phase, and -- for the held shell -- the
same ``$fix`` block ``MANTA_OPT=xtb_held_shell`` holds with today, so the
metal and its donor atoms keep the positions the builder made.

Discovery, verification and parsing come from ``delfin/gxtb.py``: one
place the funnel reaches the build, never a flag on the xtb beside it.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path
from typing import Optional

from delfin import gxtb
from delfin.gxtb import require

from delfin.guppy_sampling import _held_shell_metal


def _metal_donor_pairs(held_atoms, xyz_path=None):
    """Every held atom pairs with the metal it was held against.

    ``held_atoms`` names the shell the ORCA route holds with ``%geom
    { C i C }`` -- each held atom is held *relative to the metal*, so
    the xtb block needs one distance line per held atom.  The metal is
    whoever ``held_shell_atoms`` picked; when the frame says atom 0 is
    not it, the pairing is refused rather than guessed.
    """
    if xyz_path is None:
        return [(i, 0) for i in held_atoms if i != 0]
    rows = Path(xyz_path).read_text(encoding="utf-8").splitlines()
    count = int(rows[0].split()[0])
    symbols = [row.split()[0] for row in rows[2:2 + count]]
    metals = [i for i, sym in enumerate(symbols)
              if _held_shell_metal(sym)]
    if not metals:
        return None
    metal = metals[0]
    return [(i, metal) for i in held_atoms if i != metal]


def _distance_of_pair(xyz_path: str, i: int, j: int) -> float:
    """The built metal-donor distance in Angstrom, read off the frame."""
    rows = Path(xyz_path).read_text(encoding="utf-8").splitlines()
    count = int(rows[0].split()[0])
    # xyz layout: count line, one comment line, then count atom rows.
    points = []
    for row in rows[2:2 + count]:
        parts = row.split()
        points.append((float(parts[1]), float(parts[2]), float(parts[3])))
    a, b = points[i], points[j]
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
                + (a[2] - b[2]) ** 2) ** 0.5


def optimise(xyz_path: str, *, charge: int = 0, uhf: int = 0,
             held_atoms=None, timeout: float = 3600.0,
             binary: Optional[str] = None, method_flags=None) -> dict:
    """One g-xTB optimisation, free or held shell; energy, coords, constraints.

    *binary* and *method_flags* (both or neither) run the same held-shell
    optimisation with another xtb Hamiltonian -- the selection's energy head
    (``SELECTION_ENERGY_MODE=opt`` with gfn2/gfnff) passes the ordinary xtb
    and ``--gfn 2``.  Without them it is the g-xTB build, verified.
    """
    if binary is None or method_flags is None:
        binary = require()
        if not gxtb.verify_binary(binary):
            raise gxtb.GxtbNotFoundError(
                "the g-xTB binary at " + binary + " failed the GFN2-probe "
                "check: it answers --gxtb and --gfn 2 identically, so it is "
                "an ordinary xtb, not the g-xTB build.  The optimisation "
                "stage does not fall back to GFN2.")
        method_flags = ["--gxtb"]
    folder = str(Path(xyz_path).parent)
    flags = [*method_flags, "--opt"]
    constraints = ""
    if held_atoms:
        # xtb holds internal coordinates only: $constrain atoms: on one
        # atom changes nothing and $fix atoms: is worse than nothing
        # (gfn_optimize.py:1744-1750, measured on 6.7.1).  The ORCA route
        # holds metal-donor DISTANCES with %geom { C i C }; the same
        # physical quantity here is a $constrain distance line per
        # metal-donor pair, with the value read off the built geometry
        # so the constraint holds what the builder made.
        rows = ["$constrain", "  force constant=20.0"]
        for i, j in _metal_donor_pairs(held_atoms, xyz_path=xyz_path):
            distance = _distance_of_pair(xyz_path, i, j)
            rows.append(
                f"  distance: {i + 1}, {j + 1}, {distance:.6f}")
        rows.append("$end")
        constraints = "\n".join(rows)
        (Path(folder) / "xtb.inp").write_text(constraints, encoding="utf-8")
        flags += ["--input", "xtb.inp"]
    done = subprocess.run(
        [binary, xyz_path, *flags, "--chrg", str(int(charge)),
            "--uhf", str(max(0, int(uhf)))],
        cwd=folder, capture_output=True, text=True, timeout=timeout,
        env={**os.environ, "OMP_NUM_THREADS": "1"})
    if done.returncode != 0:
        raise RuntimeError(
            "g-xTB optimisation failed on " + xyz_path + ": "
                + (done.stderr or done.stdout or "")[-2000:])
    energy = None
    for line in reversed((done.stdout or "").splitlines()):
        if "TOTAL ENERGY" in line:
            for token in line.split():
                try:
                    energy = float(token)
                    break
                except ValueError:
                    continue
            if energy is not None:
                break
    if energy is None:
        raise RuntimeError(
                                "g-xTB printed no TOTAL ENERGY on " + xyz_path)
    relaxed = Path(folder) / "xtbopt.xyz"
    coords = relaxed.read_text(encoding="utf-8") if relaxed.is_file() else ""
    return {"ok": True, "energy": energy, "constraints": constraints,
                                "coords": coords}
