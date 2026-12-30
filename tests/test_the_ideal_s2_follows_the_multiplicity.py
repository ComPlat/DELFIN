"""The per-state <S^2> check measures against S(S+1) with S = (M-1)/2.

An open-shell TDDFT reference of multiplicity M has the ideal spin
expectation value <S^2> = S(S+1) with S = (M-1)/2: 0.0 (singlet),
0.75 (doublet), 2.0 (triplet), 3.75 (quartet), 6.0 (quintet),
8.75 (sextet). The excited-state check compared each state's <S^2>
with M(M+1) instead (6.0 for a doublet, 12.0 for a triplet), so every
clean open-shell state was flagged as contaminated. It also read the
multiplicity only from an echo without the ``Mult`` keyword, which
ORCA prints (``Multiplicity          Mult            ....    2``), so a
real output always fell back to a singlet reference.

The echo line and the table shape are taken from the recorded ORCA
fixtures in tests/ (input echo, and the real-shape TDDFT table with the
D**2 X Y Z columns before the named <S**2> column).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import result_critic as rc


_IDEAL = {1: 0.0, 2: 0.75, 3: 2.0, 4: 3.75, 5: 6.0, 6: 8.75}


def _out(mult: int, s2_values: list[float]) -> str:
    rows = "".join(
        f"0-{mult}A  ->  {i}-{mult}A    {4.1 + 0.4 * i:.6f}     "
        f"{33068.0 + 3000 * i:.1f}     {302.06 - 20 * i:.2f}"
        f"     0.0335    0.500  0.1  0.2  0.0     {s2:.4f}\n"
        for i, s2 in enumerate(s2_values, start=1))
    return (
        "Multiplicity          Mult            ....    "
        f"{mult}\n"
        "Number of atoms                             ...      4\n"
        "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n"
        "-------------------------------------------------------------------\n"
        "State      Energy   Energy   Wavelength   fosc          <S**2>\n"
        "           (eV)    (cm-1)      (nm)                         (-)\n"
        "-------------------------------------------------------------------\n"
        + rows + "\n\n"
        "FINAL SINGLE POINT ENERGY     -123.456789\n"
        "ORCA TERMINATED NORMALLY\n")


def _crits(tmp_path: Path, mult: int, s2_values: list[float]):
    p = tmp_path / f"m{mult}.out"
    p.write_text(_out(mult, s2_values))
    return rc.critique_output(p)


def _flag(crits):
    return next((c for c in crits if c.rule == "uv-spin-contamination"),
                None)


@pytest.mark.parametrize("mult", sorted(_IDEAL))
def test_the_ideal_value_is_s_times_s_plus_one(mult):
    assert rc.ideal_s2(mult) == pytest.approx(_IDEAL[mult])


@pytest.mark.parametrize("mult", sorted(_IDEAL))
def test_a_clean_state_of_every_multiplicity_is_not_flagged(tmp_path, mult):
    ideal = _IDEAL[mult]
    crits = _crits(tmp_path, mult, [ideal + 0.0037, ideal + 0.01])
    assert _flag(crits) is None


@pytest.mark.parametrize("mult", sorted(_IDEAL))
def test_a_contaminated_state_of_every_multiplicity_is_flagged(tmp_path,
                                                               mult):
    ideal = _IDEAL[mult]
    crits = _crits(tmp_path, mult, [ideal + 0.0037, ideal + 0.6])
    flag = _flag(crits)
    assert flag is not None
    assert rc.finding_level(flag) == "warn"
    assert dict(flag.evidence)["ideal_s2"] == pytest.approx(ideal)
    assert dict(flag.evidence)["worst_deviation"] == pytest.approx(0.6)


def test_a_doublet_at_0_7537_is_clean(tmp_path):
    assert _flag(_crits(tmp_path, 2, [0.7537])) is None


def test_a_triplet_at_2_01_is_clean(tmp_path):
    assert _flag(_crits(tmp_path, 3, [2.01])) is None


def test_a_triplet_at_2_6_is_flagged(tmp_path):
    flag = _flag(_crits(tmp_path, 3, [2.6]))
    assert flag is not None
    assert dict(flag.evidence)["worst_deviation"] == pytest.approx(0.6)
