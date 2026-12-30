"""R1 + R2: the held shell holds metal-donor distances honestly.

R1 -- ``_metal_donor_pairs`` hardcodes the metal as atom 0.  When the
frame's atom 0 is a donor instead (a dinuclear frame, or a builder that
put a donor first), the block holds donor-donor distances and one
metal-donor distance -- a different constraint than the ORCA route's.
The pair function must check the symbol and refuse.

R2 -- ``force constant=0.1`` is 5x softer than the softest constant the
proven writer measured (PULL 0.5 / DRAG 5.0 / FIX 20.0,
gfn_optimize.py:1038-1039); a hold that keeps the shell as built maps
to the measured FIX value.
"""
import pathlib

from delfin import gxtb_optimise
from delfin.guppy_sampling import _held_shell_metal

gxtb_optimise._held_shell_metal = _held_shell_metal

H2 = "2\nframe\nH 0 0 0\nH 0 0 0.74\n"
FE_H = "3\nframe\nFe 0 0 0\nH 1.0 0 0\nH 0 1.0 0\n"


def test_pairs_are_refused_when_atom0_is_not_a_metal():
    frame = pathlib.Path(__file__).parent / "frame-h-first.xyz"
    frame.write_text(H2, encoding="utf-8")
    assert gxtb_optimise._metal_donor_pairs([1], xyz_path=str(frame)) is None


def test_pairs_resolve_when_atom0_is_the_metal():
    frame = pathlib.Path(__file__).parent / "frame-fe-first.xyz"
    frame.write_text(FE_H, encoding="utf-8")
    assert gxtb_optimise._metal_donor_pairs([1], xyz_path=str(frame)) == [
        (1, 0)]


def test_force_constant_matches_the_measured_hold():
    source = pathlib.Path("delfin/gxtb_optimise.py").read_text(
        encoding="utf-8")
    assert "force constant=20.0" in source, (
        "the hold must use the measured FIX constant, not 0.1")
    assert "force constant=0.1" not in source
