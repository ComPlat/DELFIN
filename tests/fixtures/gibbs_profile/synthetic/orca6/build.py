#!/usr/bin/env python3
"""Write the ORCA 6-shaped synthetic outputs of this folder, reproducibly.

    python3 tests/fixtures/gibbs_profile/synthetic/orca6/build.py

Every number here is INVENTED for a test: the molecule names, the geometries
and the energies. No number, path, user name or host comes from a real
calculation, and the first line of every file is the marker the licence guard
requires (``LICENSE_GUARD.md``, rule family 2) -- no real ORCA output is
committed to this repository.

The layout comes from :func:`delfin.gibbs_profile.orca_text.orca_output`, the
same writer the tests use, so a fixture and the reader that consumes it
cannot drift into two formats. Each file carries only the sections a reader
in ``delfin.gibbs_profile`` needs:

* the ``INPUT FILE`` echo with ORCA 6's ``|  1>`` gutter (method, basis,
  solvation, and the ``* xyz <charge> <multiplicity>`` line),
* ``CARTESIAN COORDINATES (ANGSTROEM)`` (the final geometry),
* ``Total Charge`` / ``Multiplicity`` with ORCA's ``....`` leader,
* the convergence banner and ``****ORCA TERMINATED NORMALLY****``,
* ``VIBRATIONAL FREQUENCIES`` (one ``***imaginary mode***`` where a saddle is
  meant) and the ``NORMAL MODES`` table carrying that mode's displacement,
* one ``THERMOCHEMISTRY AT <T>K`` block per temperature.

The ``.out`` files are write-once artefacts: re-running this script must give
byte-identical output, or the fixtures are not reproducible.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
sys.path.insert(0, str(REPO))

from delfin.gibbs_profile.orca_text import orca_output  # noqa: E402

#: A four-atom model ("C H3", invented): enough rows for a 12-component mode.
METHANE_LIKE = (("C", 0.000000000, 0.000000000, 0.000000000),
                ("H", 0.630000000, 0.630000000, 0.630000000),
                ("H", -0.630000000, -0.630000000, 0.630000000),
                ("H", -0.630000000, 0.630000000, -0.630000000))

#: A five-atom model ("C H4 O", invented) for the cation.
CATION = (("C", -0.500000000, 0.000000000, 0.050000000),
          ("O", 0.900000000, 0.000000000, -0.150000000),
          ("H", -1.000000000, 0.850000000, -0.450000000),
          ("H", -1.000000000, -0.850000000, -0.450000000),
          ("H", 1.400000000, 0.760000000, 0.150000000))

#: Seven frequencies: six translational/rotational zeros and one real mode.
MINIMUM_FREQS = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1651.43)

#: A saddle: the same table with one imaginary mode in place of the real one.
SADDLE_FREQS = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -512.40)

#: The displacement of that imaginary mode, in bohr, 3 * 4 components and
#: clearly not symmetric: the animation test looks for the sign pattern.
SADDLE_MODE = (-0.18, 0.09, -0.04,
               0.16, -0.08, 0.05,
               -0.14, 0.11, -0.06,
               0.12, -0.10, 0.07)

QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")

#: The plain treatment as ``delfin.orca_read`` recognises it: the block has
#: to NAME RRHO (the same wording the entropy_model fixture uses), because a
#: vibrational-entropy line without the word cannot be told from one whose
#: treatment was never printed.
RRHO = ("Vibrational entropy computed according to the standard RRHO of an "
        "ideal gas")


def block(temperature_k: float, gibbs: float, *, e_el: float,
          entropy_term: float = 0.00420, entropy_line: str = QRRHO,
          zpe: float = 0.01800) -> dict:
    """One thermochemistry block: G = H - T*S, H = E_el + ZPE + thermal."""
    return dict(temperature_k=temperature_k, e_el=e_el, zpe=zpe,
                enthalpy=gibbs + entropy_term, entropy_term=entropy_term,
                gibbs=gibbs, entropy_line=entropy_line)


#: Two thermochemistry blocks, 298.15 K and 373.15 K, with different G: a
#: reader that mixes the first temperature with the last G reports
#: G(373.15) as a 298.15 K value, which is the bug this fixture is for.
TWO_TEMPERATURES_298 = block(298.15, -114.50231, e_el=-114.50000)
TWO_TEMPERATURES_373 = block(373.15, -114.49876, e_el=-114.50000,
                             entropy_term=0.00611)


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    print(f"wrote {path} ({len(text)} bytes)")


def main(argv: list[str] | None = None) -> int:
    """Write the four fixtures under HERE, or under ``argv[1]`` when given.

    The optional root lets a test rebuild them into a temporary folder and
    compare, without touching the committed files (see
    ``test_gibbs_profile_discover_reads_real_orca6_outputs.py``).
    """
    argv = sys.argv[1:] if argv is None else argv
    root = Path(argv[0]).resolve() if argv else HERE
    write(root / "two_temperatures" / "two_temp.out", orca_output(
        name="two_temp.inp",
        command="! wB97X-D4 def2-TZVP Opt Freq",
        atoms=METHANE_LIKE, frequencies=MINIMUM_FREQS,
        imaginary_index=None,
        thermochemistry=(TWO_TEMPERATURES_298, TWO_TEMPERATURES_373),
        converged=True, terminated=True))

    write(root / "unconverged" / "unconverged.out", orca_output(
        name="unconverged.inp",
        command="! wB97X-D4 def2-TZVP Opt Freq",
        atoms=METHANE_LIKE, frequencies=MINIMUM_FREQS,
        imaginary_index=None,
        thermochemistry=(block(298.15, -114.51100, e_el=-114.50000),),
        converged=False, terminated=True))

    write(root / "cation" / "cation.out", orca_output(
        name="cation.inp",
        command="! wB97X-D4 def2-TZVP CPCM(water) Opt Freq",
        charge=1, multiplicity=2,
        atoms=CATION, frequencies=MINIMUM_FREQS,
        imaginary_index=None,
        thermochemistry=(block(298.15, -114.98760, e_el=-115.00000,
                               entropy_line=RRHO),),
        converged=True, terminated=True))

    write(root / "saddle" / "saddle.out", orca_output(
        name="saddle.inp",
        command="! wB97X-D4 def2-TZVP OptTS Freq",
        atoms=METHANE_LIKE, frequencies=SADDLE_FREQS,
        imaginary_index=6, imag_mode=SADDLE_MODE,
        thermochemistry=(block(298.15, -114.48012, e_el=-114.50000),),
        converged=True, terminated=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
