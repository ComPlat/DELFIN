"""Golden values for the redox arithmetic of ``calculate_redox_potentials``.

The expected potentials below were computed by hand, not by running the
function, through a route that shares no constant with it: a Gibbs energy
difference in Hartree times the CODATA 2018 Hartree energy in eV
(27.211386245988 eV) is the work per electron in eV, i.e. the potential in V
before the reference shift. The function goes through kJ/mol and the Faraday
constant (2625.4996 kJ/mol per Eh, F = 96.4853 kJ/(V mol)); both routes agree
to 1e-12 V, so a mismatch above the tolerance is a defect in the function.

Documented formulas (``delfin/cli_calculations.py``, ``docs/methodology.md``):

* oxidation, n electrons from the neutral state:
  E_ox_n = [G(+n) - G(0)] / (n F) - E_ref
* reduction, n electrons into the neutral state:
  E_red_n = [G(0) - G(-n)] / (n F) - E_ref
* M1 uses the n-electron difference divided by n (an average over steps),
  M2 the last one-electron step only, M3 the mean of M1 and M2.

The fixed seven-state set (Hartree), E_ref = 4.345 V:

======  ===========  =========================================
state   G / Eh       one-electron step
======  ===========  =========================================
+3      -999.230     G(+3) - G(+2) = 0.320
+2      -999.550     G(+2) - G(+1) = 0.250
+1      -999.800     G(+1) - G(0)  = 0.200
 0      -1000.000
-1      -1000.100    G(0)  - G(-1) = 0.100
-2      -1000.150    G(-1) - G(-2) = 0.050
-3      -1000.180    G(-2) - G(-3) = 0.030
======  ===========  =========================================

With k = 27.211386245988 V/Eh, e.g.
M1 E_ox_2 = (0.200 + 0.250) k / 2 - 4.345 = 1.777561905 V,
M2 E_ox_2 = 0.250 k - 4.345 = 2.457846561 V,
M3 E_ox_2 = (1.777561905 + 2.457846561) / 2 = 2.117704233 V.

The steps are chosen unequal so that M1, M2 and M3 differ for every
multi-electron potential: a method that returns another method's value fails.
"""

from __future__ import annotations

import pytest

from delfin.cli_calculations import calculate_redox_potentials, select_final_potentials

E_REF = 4.345
TOL = 1e-6  # V

GIBBS = {
    "+3": -999.230,
    "+2": -999.550,
    "+1": -999.800,
    "0": -1000.000,
    "-1": -1000.100,
    "-2": -1000.150,
    "-3": -1000.180,
}

KEYS = ("E_ox", "E_ox_2", "E_ox_3", "E_red", "E_red_2", "E_red_3")

# Hand-computed, see the module docstring (V vs the reference of E_ref).
EXPECTED = {
    "M1": {
        "E_ox": 1.097277249,     # 0.200 k / 1 - E_ref
        "E_ox_2": 1.777561905,   # 0.450 k / 2 - E_ref
        "E_ox_3": 2.639255803,   # 0.770 k / 3 - E_ref
        "E_red": -1.623861375,   # 0.100 k / 1 - E_ref
        "E_red_2": -2.304146032,  # 0.150 k / 2 - E_ref
        "E_red_3": -2.712316825,  # 0.180 k / 3 - E_ref
    },
    "M2": {
        "E_ox": 1.097277249,     # 0.200 k - E_ref
        "E_ox_2": 2.457846561,   # 0.250 k - E_ref
        "E_ox_3": 4.362643599,   # 0.320 k - E_ref
        "E_red": -1.623861375,   # 0.100 k - E_ref
        "E_red_2": -2.984430688,  # 0.050 k - E_ref
        "E_red_3": -3.528658413,  # 0.030 k - E_ref
    },
    "M3": {
        "E_ox": 1.097277249,
        "E_ox_2": 2.117704233,
        "E_ox_3": 3.500949701,
        "E_red": -1.623861375,
        "E_red_2": -2.644288360,
        "E_red_3": -3.120487619,
    },
}


def _run(method="1,2,3", energies=GIBBS, e_ref=E_REF):
    m1, m2, m3, flags = calculate_redox_potentials(
        {"calc_potential_method": method}, dict(energies), e_ref
    )
    return {"M1": m1, "M2": m2, "M3": m3}, flags


@pytest.mark.parametrize("method", ["M1", "M2", "M3"])
@pytest.mark.parametrize("key", KEYS)
def test_every_potential_is_the_hand_computed_one(method, key):
    results, _ = _run()
    assert results[method][key] == pytest.approx(EXPECTED[method][key], abs=TOL), (
        f"{method} {key}: got {results[method][key]!r}, hand value {EXPECTED[method][key]!r}"
    )


def test_one_electron_steps_agree_across_methods_and_multi_electron_ones_do_not():
    results, _ = _run()
    for key in ("E_ox", "E_red"):
        assert results["M1"][key] == pytest.approx(results["M2"][key], abs=1e-12)
        assert results["M3"][key] == pytest.approx(results["M1"][key], abs=1e-12)
    for key in ("E_ox_2", "E_ox_3", "E_red_2", "E_red_3"):
        assert abs(results["M1"][key] - results["M2"][key]) > 0.1
        assert abs(results["M3"][key] - results["M1"][key]) > 0.05


def test_a_harder_oxidation_is_a_more_positive_potential():
    """Raising G(+1) by 1 mEh raises E_ox by 27.2 mV; E_red does not move."""
    base, _ = _run()
    shifted = dict(GIBBS, **{"+1": GIBBS["+1"] + 0.001})
    moved, _ = _run(energies=shifted)
    assert moved["M1"]["E_ox"] - base["M1"]["E_ox"] == pytest.approx(0.0272113862, abs=1e-8)
    assert moved["M1"]["E_red"] == pytest.approx(base["M1"]["E_red"], abs=1e-12)


def test_the_reference_shift_is_subtracted_once():
    base, _ = _run(e_ref=E_REF)
    other, _ = _run(e_ref=E_REF + 0.5)
    for method in ("M1", "M2", "M3"):
        for key in KEYS:
            assert other[method][key] - base[method][key] == pytest.approx(-0.5, abs=1e-12)


@pytest.mark.parametrize(
    "selection, expected_source",
    [("1", "M1"), ("2", "M2"), ("3", "M3"), ("1,2", "M2"), ("1 2 3", "M3"), ("", "M1")],
)
def test_the_selection_prefers_m3_then_m2_then_m1(selection, expected_source):
    results, flags = _run(method=selection)
    picked = dict(zip(KEYS, select_final_potentials(results["M1"], results["M2"], results["M3"], flags)))
    for key in KEYS:
        assert picked[key] == pytest.approx(EXPECTED[expected_source][key], abs=TOL), (selection, key)


def test_a_missing_state_gives_no_potential_instead_of_a_guess():
    energies = {k: v for k, v in GIBBS.items() if k != "+2"}
    results, flags = _run(energies=energies)
    assert "E_ox_2" not in results["M1"] and "E_ox_2" not in results["M2"]
    assert "E_ox_3" not in results["M2"]  # needs G(+2) as its lower state
    assert results["M1"]["E_ox_3"] == pytest.approx(EXPECTED["M1"]["E_ox_3"], abs=TOL)
    picked = dict(zip(KEYS, select_final_potentials(results["M1"], results["M2"], results["M3"], flags)))
    assert picked["E_ox_2"] is None
