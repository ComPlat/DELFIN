"""Anonymised calculation-tree fixtures for the results-overview tests.

Why this module exists: three test files and one tool named a colleague's
cluster home (``/pfs/<store>/home/<group>/<account>/calc``), so on any other
machine the five tests that needed that data skipped -- and a skipped test
proves nothing. The repository's own personal-data invariant refuses those
paths in a tracked file, which is the rule the stand-in below satisfies.

What the fixture is: a small synthetic run directory built here, in code, so
nothing large is committed. It has the shape the readers need and no real
chemistry:

* ``initial.xyz``            -- the start geometry (4 atoms + a metal)
* ``DELFIN_Data.json``       -- ``input.smiles`` and the redox potentials
* ``ox_step_1.xyz``          -- the optimised geometry of oxidation 1
* ``ox_step_1.inp``          -- the START geometry that step was given
* ``ox_step_1.out``          -- an ORCA-shaped output with one real result

The distinction between ``.xyz`` (optimised, as ``occupier.py`` writes it)
and ``.inp`` (the start geometry the step was handed) is the whole point of
one of the tests, so the fixture makes them deliberately DIFFERENT: a test
that reads the ``.inp`` sees the start geometry and fails.

The population: this is a 5-atom stand-in that exercises the readers' file
layout, not a physical system. A number read from it says nothing about
chemistry and is only ever compared with another number from the same
fixture.
"""

from __future__ import annotations

import json
import os

#: A 5-atom stand-in: one Zn and a pyridine-like N/C4 fragment. The two
#: geometries differ by a 0.25 A displacement of the metal, which is the
#: smallest change that is unambiguous in a distance comparison.
START_XYZ = [
    ("Zn", 0.0, 0.0, 0.0),
    ("N", 2.05, 0.0, 0.0),
    ("C", 3.30, 1.10, 0.0),
    ("C", 3.30, -1.10, 0.0),
    ("H", 4.30, 1.10, 0.0),
]

#: The same atoms after "optimisation": Zn moved 0.25 A along +z.
OPTIMISED_XYZ = [
    ("Zn", 0.0, 0.0, 0.25),
    ("N", 2.05, 0.0, 0.0),
    ("C", 3.30, 1.10, 0.0),
    ("C", 3.30, -1.10, 0.0),
    ("H", 4.30, 1.10, 0.0),
]


def _xyz_text(title: str, atoms) -> str:
    lines = [str(len(atoms)), title]
    lines += [f"{s:<3s} {x:>12.6f} {y:>12.6f} {z:>12.6f}" for s, x, y, z in atoms]
    return "\n".join(lines) + "\n"


def _inp_text(charge: int, mult: int, atoms) -> str:
    """An ORCA input carrying a start geometry in its ``* xyz`` block."""
    lines = ["! PBE def2-SVP Opt", "%pal nprocs 4 end", f"* xyz {charge} {mult}"]
    lines += [f"{s:<3s} {x:>12.6f} {y:>12.6f} {z:>12.6f}" for s, x, y, z in atoms]
    lines += ["*", ""]
    return "\n".join(lines) + "\n"


#: An ORCA-shaped output. Only the lines the readers look for are present,
#: each in the wording ORCA uses, because a parser is bound to that wording.
OUT_TEXT = """\
                                 *****************
                                 * O   R   C   A *
                                 *****************

FINAL SINGLE POINT ENERGY     -1234.567890123

                             ****ORCA TERMINATED NORMALLY****
TOTAL RUN TIME: 0 days 0 hours 0 minutes 12 seconds 345 msec
"""


def build_run(root: str, *, include_xyz: bool = True,
              include_energies: bool = True) -> str:
    """Write the stand-in run into ``root`` and return it.

    ``include_xyz=False`` writes only the ``.inp``, which is the fallback
    case: a stage whose optimised ``.xyz`` is absent must be labelled a
    start geometry rather than silently presented as optimised.
    """
    os.makedirs(root, exist_ok=True)
    with open(os.path.join(root, "initial.xyz"), "w", encoding="utf-8") as fh:
        fh.write(_xyz_text("initial geometry (stand-in fixture)", START_XYZ))

    data = {"input": {"smiles": "c1cc[nH]c1"}}
    if include_energies:
        # The shape ``_redox`` reads: computed.redox_potentials.final. Written
        # against the reader, verified by running it -- a fixture that only
        # looks plausible tests the fixture.
        data["computed"] = {
            "redox_potentials": {
                "final": {
                    "E_ox": 0.42,
                    "E_ox_2": 0.71,
                    "E_ox_3": 1.05,
                    "E_red": -1.23,
                    "E_red_2": -1.55,
                    "E_red_3": -1.88,
                },
                "E_ref": "Fc+/Fc",
            }
        }
    with open(os.path.join(root, "DELFIN_Data.json"), "w",
              encoding="utf-8") as fh:
        json.dump(data, fh)

    # The stage is handed the START geometry in its .inp ...
    with open(os.path.join(root, "ox_step_1.inp"), "w",
              encoding="utf-8") as fh:
        fh.write(_inp_text(2, 1, START_XYZ))
    # ... and leaves the OPTIMISED one in its .xyz, as occupier.py writes it.
    if include_xyz:
        with open(os.path.join(root, "ox_step_1.xyz"), "w",
                  encoding="utf-8") as fh:
            fh.write(_xyz_text("ox_step_1 optimised (stand-in fixture)",
                               OPTIMISED_XYZ))
    with open(os.path.join(root, "ox_step_1.out"), "w",
              encoding="utf-8") as fh:
        fh.write(OUT_TEXT)
    return root


def add_stage(root: str, stage: str, *, optimised: bool = True,
              charge: int = 0, mult: int = 2) -> str:
    """Add one more redox stage to a run already built by :func:`build_run`.

    ``optimised`` writes the ``.xyz`` (the result); the ``.inp`` names the
    geometry the stage was handed and is always written, because a stage
    folder always holds its input. The two carry DIFFERENT geometries, so a
    reader that prefers the ``.inp`` is caught rather than silently agreed
    with.
    """
    with open(os.path.join(root, stage + ".inp"), "w", encoding="utf-8") as fh:
        fh.write(_inp_text(charge, mult, START_XYZ))
    if optimised:
        with open(os.path.join(root, stage + ".xyz"), "w",
                  encoding="utf-8") as fh:
            fh.write(_xyz_text(f"{stage} optimised (stand-in fixture)",
                               OPTIMISED_XYZ))
    return root


def zn_n_distance(atoms) -> float:
    """Zn-N distance in ``atoms``, so a caller compares geometry not text."""
    import math
    zn = next(a for a in atoms if a[0] == "Zn")
    n = next(a for a in atoms if a[0] == "N")
    return math.dist(zn[1:4], n[1:4])
