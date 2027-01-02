"""Two rules of the CONTROL spin check: M - 1 <= N, and method=manually reads BrokenSym_0.

* M = 2S+1 counts 2S unpaired electrons, so it can be at most N+1: H2 (two
  electrons) has a singlet and a triplet, never a quintet. At e2bd58ced only
  the parity was checked, and multiplicity_0=5 for H2 passed validation and
  failed in ORCA.
* With the broken-symmetry fix of the manual initial job (branch
  fix/brokensym-newjob-leak-2812, merged before this check) the initial job
  of method=manually and its reorganisation-energy neutral single point run
  with BrokenSym_0. So BrokenSym_0 is a key the run reads: NA+NB must have
  the parity of N and fit multiplicity_0. At e2bd58ced a clash there was
  only a warning ("the initial job of method=manually runs without
  BrokenSym_0").
"""

from __future__ import annotations

_BASE = """NAME=demo
input_file=input.txt
charge={charge}
implicit_solvation_model=CPCM
solvent=water
method={method}
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""

H2 = "H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
# Cu2(OH)2: 76 electrons, 74 at charge +2.
CU2 = ("Cu 0 0 0\nCu 2.9 0 0\nO 1.45 1.2 0\nO 1.45 -1.2 0\n"
       "H 1.45 2.2 0\nH 1.45 -2.2 0\n")


def _control(method="manually", charge=0, **keys) -> str:
    return _BASE.format(method=method, charge=charge) + "".join(
        f"{k}={v}\n" for k, v in keys.items())


def _spin_errors(text: str, geometry: str) -> list:
    from delfin.config import validate_control_text

    return [e for e in validate_control_text(text, geometry_text=geometry)
            if "ultiplicity" in e or "BrokenSym" in e]


def test_a_multiplicity_above_n_plus_one_is_refused():
    """H2 quintet refused with the highest allowed ones named; the triplet,
    the singlet and the doublet of H2+ (one electron) pass."""
    from delfin.common.spin_parity import multiplicity_fits_electrons

    errors = _spin_errors(_control(multiplicity_0=5), H2)
    assert len(errors) == 1, errors
    assert errors[0].startswith("multiplicity_0=5 is impossible")
    assert "multiplicity is at most 3" in errors[0] and "Use 1 or 3" in errors[0]
    assert _spin_errors(_control(multiplicity_0=3), H2) == []
    assert _spin_errors(_control(multiplicity_0=1), H2) == []
    assert _spin_errors(_control(charge=1, multiplicity_0=2), H2) == []
    assert not multiplicity_fits_electrons(3, 1)
    assert not multiplicity_fits_electrons(3, 0) and multiplicity_fits_electrons(1, 0)


def test_broken_sym_0_of_a_manual_run_is_checked_as_read():
    """method=manually, Cu2(OH)2 2+ (74 electrons): BrokenSym_0=2,1 (three
    unpaired, odd) with multiplicity_0=1 is refused, and so is the pair
    alone against the even count; BrokenSym_0=1,1 with multiplicity_0=1
    passes. With OCCUPIER, which does not read the key, the clash stays a
    warning."""
    from delfin.config import get_multiplicity_hints

    clash = _spin_errors(_control(charge=2, multiplicity_0=1, BrokenSym_0="2,1"), CU2)
    assert len(clash) == 1 and clash[0].startswith("BrokenSym_0=2,1 and multiplicity_0=1"), clash
    alone = _spin_errors(_control(charge=2, BrokenSym_0="2,1"), CU2)
    assert len(alone) == 1 and alone[0].startswith("BrokenSym_0=2,1 is impossible"), alone
    assert _spin_errors(_control(charge=2, multiplicity_0=1, BrokenSym_0="1,1"), CU2) == []
    occupier = _control("OCCUPIER", charge=2, multiplicity_0=1, BrokenSym_0="2,1")
    assert _spin_errors(occupier, CU2) == []
    assert any(h.startswith("BrokenSym_0=2,1 and multiplicity_0=1")
               for h in get_multiplicity_hints(occupier, CU2))
