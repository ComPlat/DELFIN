"""A dispersion or relativistic token in second position is not the basis set.

``level_of_theory`` parses the ``!`` line of the ORCA 6 input echo, and the
Gibbs profile compares records by ``(method, basis, solvation)``: two records
at *different* bases must warn ("one profile is one level of theory"). On
main the basis was simply "the second word", so the two spellings DELFIN and
its users actually write —

    ! B3LYP D3BJ def2-SVP Opt Freq        (manual 3.4.1: D3BJ is dispersion)
    ! B3LYP ZORA def2-SVP D4 Opt Freq     (xyz_io.py writes the relativistic
                                           token before the basis)

— reported ``D3BJ`` / ``ZORA`` as the basis. Two runs at def2-SVP and
def2-TZVP then looked like ONE basis to the mixed-level check: the warning
that exists exactly for this case never fired, and the export named D3BJ as
the basis set.

Driven through the product reader ``discover.read_record`` over synthetic
ORCA 6 outputs, and through ``energies.build_profile`` for the warning.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.discover import read_record
from delfin.gibbs_profile.orca_text import orca_output
from delfin.gibbs_profile.types import Kind, Pathway, Route, State

CH4 = (("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63),
       ("H", -0.63, -0.63, 0.63), ("H", -0.63, 0.63, -0.63))
QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")


def _write(tmp_path, stem: str, command: str) -> "object":
    text = orca_output(
        name=f"{stem}.inp", command=command, atoms=CH4,
        frequencies=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1500.0, 1600.0),
        thermochemistry=[dict(temperature_k=298.15, e_el=-40.2, zpe=0.02,
                              enthalpy=-40.17, entropy_term=0.005,
                              gibbs=-40.18, entropy_line=QRRHO)])
    out = tmp_path / stem / f"{stem}.out"
    out.parent.mkdir(parents=True)
    out.write_text(text, encoding="utf-8")
    return out


def _basis_of(tmp_path, stem, command):
    out = _write(tmp_path, stem, command)
    return read_record(out, tmp_path).basis


# ------------------------------------------------------------ the parsing


def test_a_dispersion_token_is_not_reported_as_the_basis(tmp_path):
    """Red on main: basis was 'D3BJ'."""
    assert _basis_of(tmp_path, "svp",
                     "! B3LYP D3BJ def2-SVP Opt Freq") == "def2-SVP"


def test_a_relativistic_token_is_not_reported_as_the_basis(tmp_path):
    """Red on main: DELFIN's own line shape (rel before basis) gave 'ZORA'."""
    assert _basis_of(tmp_path, "zora",
                     "! B3LYP ZORA def2-SVP D4 Opt Freq") == "def2-SVP"


def test_a_solvent_token_after_a_composite_method_is_not_the_basis(tmp_path):
    """Red on main: for the composite ``! R2SCAN-3c CPCM(water) Opt`` the
    basis was reported as 'CPCM(water)'. A composite carries no explicit
    basis; the solvent belongs in the solvation field only."""
    out = _write(tmp_path, "comp", "! R2SCAN-3c CPCM(water) Opt")
    rec = read_record(out, tmp_path)
    assert rec.basis == "", f"composite line reported basis {rec.basis!r}"
    assert rec.solvation == "CPCM(water)"


# ------------------------------------------------------------ the control


def test_the_plain_method_basis_order_is_unchanged(tmp_path):
    """Green on main and on the branch: ``! method basis ...`` parses as
    before — the fix must not move the common case."""
    out = _write(tmp_path, "plain",
                 "! wB97X-D4 def2-TZVP CPCM(dichloromethane) Opt Freq")
    rec = read_record(out, tmp_path)
    assert rec.basis == "def2-TZVP"
    assert rec.method == "wB97X-D4"
    assert rec.solvation == "CPCM(dichloromethane)"


@pytest.mark.parametrize("command,basis", [
    ("! B3LYP SVP Opt Freq", "SVP"),
    ("! PBE0 TZVPP Opt", "TZVPP"),
    ("! HF STO-3G Opt", "STO-3G"),
    ("! HF 3-21G Opt", "3-21G"),
    ("! B3LYP 6-31G* Opt", "6-31G*"),
    ("! PBE0 pcseg-1 Opt", "pcseg-1"),
    ("! B3LYP EPR-II", "EPR-II"),
    ("! B3LYP MINIX Opt", "MINIX"),
    ("! B3LYP DefGrid2 def2-SVP Opt", "def2-SVP"),
    ("! B3LYP PAL8 cc-pVTZ", "cc-pVTZ"),
    # The first basis-shaped word is the basis, not an auxiliary set after it.
    ("! B3LYP def2-TZVP def2/J RIJCOSX", "def2-TZVP"),
    # An auxiliary set before the orbital basis is not the basis.
    ("! B3LYP RIJCOSX def2/J def2-SVP", "def2-SVP"),
    ("! RI-MP2 cc-pVTZ/C cc-pVTZ", "cc-pVTZ"),
    # A solvent whose name carries a digit is still solvation, not the basis.
    ("! R2SCAN-3c SMD(CH2Cl2) Opt", ""),
])
def test_a_basis_name_without_a_family_prefix_is_still_the_basis(
        tmp_path, command, basis):
    """Green on main (the second word), and it must stay so: a basis-shape
    rule that knew only def2-/cc-p/digit names read ``! B3LYP SVP`` as no
    basis at all, and SVP and TZVP records then compared as one level."""
    assert _basis_of(tmp_path, "b", command) == basis


# ---------------------------------------------------- the mixed-basis warning


def test_two_d3bj_records_at_different_bases_warn(tmp_path):
    """The consequence the defect names: records written ``Method D3BJ
    Basis`` at def2-SVP and def2-TZVP must warn about the mixed basis. On
    main both parsed as basis 'D3BJ' — one basis, no warning, a silently
    mixed profile."""
    a = read_record(_write(tmp_path, "small",
                           "! B3LYP D3BJ def2-SVP Opt Freq"), tmp_path)
    b = read_record(_write(tmp_path, "big",
                           "! B3LYP D3BJ def2-TZVP Opt Freq"), tmp_path)
    records = [a, b]
    states = [State("small", (a.key,), Kind.MINIMUM),
              State("big", (b.key,), Kind.MINIMUM)]
    route = Route(title="t", root=str(tmp_path), reference="small",
                  states=tuple(states),
                  pathways=(Pathway("p", ("small", "big")),),
                  standard_state="1atm")
    profile = gp_energies.build_profile(route, records)
    basis_warnings = [w for w in profile.warnings
                      if "basis" in w.lower() and "mixed" in w.lower()]
    assert basis_warnings, (
        "no mixed-basis warning although the two records were computed at "
        f"def2-SVP and def2-TZVP: warnings={profile.warnings}")
    assert "def2-SVP" in basis_warnings[0] and "def2-TZVP" in basis_warnings[0]
