"""log K refers to 1 mol/L in solution, not to ORCA's 1 atm gas; both are shown.

User decision 2026-12-26 ("apply the correction, show both").  ORCA's free
energies are for an ideal gas at 1 atm.  K of a reaction in solution refers
to 1 mol/L for every solute and to the pure liquid for the solvent, so

    dG(1 mol/L) = dG(1 atm) + dn RT ln(RT/p) + n_S RT ln[S]

(Ho & Ertem, J. Phys. Chem. B 120, 1319 (2016); Bryantsev, Diallo & Goddard,
J. Phys. Chem. B 112, 9709 (2008)).  Nothing applied it: log K of a cycle in
which the number of species changes missed 1.39 per species at 298.15 K, and
every released solvent molecule its RT ln[S] (water: 2.38 kcal/mol).

The numbers below are worked out by hand.
"""

from __future__ import annotations

import math

import pytest

pytest.importorskip("rdkit")

from delfin.stability_constant import (  # noqa: E402
    PURE_SOLVENT_MOLARITY,
    SOLVENT_DB,
    ReactionParticipant,
    ReactionSpeciesSpec,
    ReactionStabilityAnalysis,
    SpeciesEnergy,
    _compute_reaction_delta_g,
    _write_reaction_stability_report,
    analyze_complex,
    compute_stability_constant,
    gas_to_solution_kcal,
    write_stability_report,
)

# by hand: R = 0.001987204 kcal/(mol K), RT(298.15 K) = 0.592484873 kcal/mol,
# RT/p = 0.082057366 * 298.15 = 24.465404 L/mol, ln 24.465404 = 3.197260
RT_LN_GAS_298 = 1.894328
# ln 55.5 = 4.016383
RT_LN_WATER_298 = 2.379647
# log K = -dG / (ln 10 * RT): ln 10 = 2.302585093, not the rounded 2.303
TO_LOG_K = math.log(10.0) * 0.592484873


def _species(label, g):
    return SpeciesEnergy(label=label, folder=label, charge=0, multiplicity=1,
                         e_el=g, g_rrho=0.0, g_total=g)


def test_one_species_from_1_atm_to_1_mol_per_litre():
    assert gas_to_solution_kcal(298.15) == pytest.approx(RT_LN_GAS_298, abs=2e-6)
    # the run temperature: 0.61603324 * ln(25.437784) = 0.61603324 * 3.236236
    assert gas_to_solution_kcal(310.0) == pytest.approx(1.993629, abs=2e-6)


def test_every_solvent_has_its_pure_liquid_concentration():
    assert set(PURE_SOLVENT_MOLARITY) == set(SOLVENT_DB)
    assert PURE_SOLVENT_MOLARITY["water"] == 55.5
    # 1000 * 1.0955 g/mL / 78.133 g/mol
    assert PURE_SOLVENT_MOLARITY["dmso"] == pytest.approx(14.021, abs=1e-3)
    assert all(5.0 < m < 60.0 for m in PURE_SOLVENT_MOLARITY.values())


def test_aqueous_ammine_exchange_releases_all_six_waters(tmp_path):
    # User decision 2026-12-26 ("release all m"): the complex is computed
    # without water, so the balanced cycle is
    #   [Cu(H2O)6]2+ + 4 NH3 -> [Cu(NH3)4]2+ + 6 H2O:  dn = 7 - 5 = +2, n_S = 6
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "water", 6)
    assert a.n_displaced == 6
    ligands = {lig.smiles: _species(lig.label, -56.5) for lig in a.unique_ligands}
    result = compute_stability_constant(
        a, _species("complex", -1866.0), _species("aqua", -2097.9), ligands,
        _species("water", -76.4))
    # by hand: -1866.0 + 6(-76.4) + 2097.9 + 4(56.5) = -0.5 Eh
    assert result.delta_g_hartree_1atm == pytest.approx(-0.5)
    # 2 * 1.894328 + 6 * 2.379647 = 18.066538 kcal/mol; log K -13.2429
    # (the rounded 2.303 gave -13.2405)
    assert result.standard_state_correction_kcal == pytest.approx(18.066538, abs=1e-5)
    assert result.delta_g_kcal == pytest.approx(-0.5 * 627.5095 + 18.066538, abs=1e-5)
    assert result.log_k - result.log_k_1atm == pytest.approx(-13.2429, abs=1e-4)

    report = tmp_path / "STABILITY.txt"
    write_stability_report(report, result)
    text = report.read_text(encoding="utf-8")
    assert "DeltaG(aq)" not in text
    # the equation is the one computed, all six waters on the product side
    assert "  [M(Solv)_6]^2+ + 4 NH3\n    --> [Complex]^2+ + 6 Solv\n" in text
    assert "Complex(Solv)" not in text
    assert "DeltaG = G(complex) + 6*G(Water) - G([M(Solv)_6]) - 4*G(NH3)" in text
    flat = " ".join(text.split())
    assert "dn = +2" in flat
    assert f"DeltaG(Water, 1 mol/L) = {result.delta_g_kcal:+.4f} kcal/mol" in flat
    assert f"log K(calc, 1 mol/L) = {result.log_k:.2f}" in flat
    assert f"log K(calc, 1 atm, uncorrected) = {result.log_k_1atm:.2f}" in flat
    # the result labels line up
    block = text.split("Result:")[1]
    assert len({line.index(" = ") for line in block.splitlines() if " = " in line}) == 1
    assert "[S] = 55.50 mol/L" in text


def test_the_bare_ion_cycle_gains_one_gas_term_per_bound_ligand():
    # Cu2+ + 4 NH3 -> [Cu(NH3)4]2+ in toluene: dn = -4, no solvent: log K +5.554
    # (the rounded 2.303 gave +5.553)
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "toluene", 6)
    ligands = {lig.smiles: _species(lig.label, -56.5) for lig in a.unique_ligands}
    result = compute_stability_constant(
        a, _species("complex", -1866.0), _species("ion", -1639.5), ligands, None)
    assert result.standard_state_correction_kcal == pytest.approx(-4 * RT_LN_GAS_298, abs=1e-5)
    assert result.log_k - result.log_k_1atm == pytest.approx(4 * RT_LN_GAS_298 / TO_LOG_K, abs=1e-5)
    assert result.log_k - result.log_k_1atm == pytest.approx(5.5542, abs=1e-4)


def _reaction():
    def part(coef, key, smiles):
        return ReactionParticipant(coefficient=coef, token=key, smiles=smiles, species_key=key, label=key)

    specs = [
        ReactionSpeciesSpec(key=k, smiles=s, label=k, charge=0, has_metal=False, folder_name=k)
        for k, s in (("aqua", "[Cu+2]"), ("en", "NCCN"), ("complex", "[Cu+2]"), ("water", "O"))
    ]
    return ReactionStabilityAnalysis(
        raw_reaction="r", expanded_reaction="r",
        reactants=[part(1, "aqua", "[Cu+2]"), part(2, "en", "NCCN")],
        products=[part(1, "complex", "[Cu+2]"), part(4, "water", "O")],
        unique_species=specs,
    )


def test_the_reaction_cycle_counts_species_and_the_solvent_it_releases(tmp_path):
    # 1 aqua + 2 en -> 1 complex + 4 H2O: dn = +2, n_S = +4 in water
    energies = {"aqua": -1000.0, "en": -190.0, "complex": -1075.0, "water": -76.4}
    species = {k: _species(k, g) for k, g in energies.items()}
    energy = _compute_reaction_delta_g(_reaction(), species, temperature=298.15, solvent="water")
    raw = -1075.0 + 4 * (-76.4) - (-1000.0) - 2 * (-190.0)
    assert energy.delta_g_hartree_1atm == pytest.approx(raw)
    assert (energy.species_change, energy.solvent_released) == (2, 4)
    assert energy.standard_state_correction_kcal == pytest.approx(
        2 * RT_LN_GAS_298 + 4 * RT_LN_WATER_298, abs=1e-5)
    # in another solvent the water molecules are ordinary solutes
    in_dmso = _compute_reaction_delta_g(_reaction(), species, temperature=298.15, solvent="dmso")
    assert in_dmso.solvent_released == 0
    assert in_dmso.standard_state_correction_kcal == pytest.approx(2 * RT_LN_GAS_298, abs=1e-5)

    report = tmp_path / "STABILITY.txt"
    _write_reaction_stability_report(report, _reaction(), species, energy=energy, logK_exp=None,
                                     solvent_name="Water")
    text = report.read_text(encoding="utf-8")
    assert "DeltaG(aq)" not in text and "DeltaG(Water, 1 mol/L)" in text
    assert "log K(calc, 1 atm, uncorrected)" in text


@pytest.mark.parametrize("smiles, solvent, m", [
    ("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "water", 6),
    ("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "water", 4),
    ("N->[Pt](<-N)(Cl)Cl", "dmso", 4),
    ("C1CN->[Ni+2]2(<-N1)<-NCCN->2", "acetonitrile", 6),
])
def test_the_auto_cycle_is_atom_balanced(smiles, solvent, m):
    # [M(Solv)_m] + sum L -> [Complex] + n Solv balances every element only
    # for n = m (user decision 2026-12-26), whatever the denticities.
    from collections import Counter

    from rdkit import Chem

    from delfin.stability_constant import _count_atoms_in_mol

    def atoms(s):
        mol = Chem.MolFromSmiles(s, sanitize=False)
        mol.UpdatePropertyCache(strict=False)
        return _count_atoms_in_mol(mol)

    a = analyze_complex(smiles, solvent, m)
    assert a.n_displaced == m
    left = atoms(a.solv_complex_smiles)
    for lig in a.unique_ligands:
        for el, k in atoms(lig.smiles).items():
            left[el] += k * a.ligand_counts[lig.smiles]
    right = Counter(atoms(smiles))
    for el, k in atoms(a.solvent_smiles).items():
        right[el] += k * a.n_displaced
    assert +left == +right


def _consuming_reaction():
    # [Cu(en)2]2+ + 4 H2O -> [Cu(H2O)4]2+ + 2 en: the solvent is consumed
    def part(coef, key, smiles):
        return ReactionParticipant(coefficient=coef, token=key, smiles=smiles, species_key=key, label=key)

    specs = [
        ReactionSpeciesSpec(key=k, smiles=s, label=k, charge=0, has_metal=False, folder_name=k)
        for k, s in (("complex", "[Cu+2]"), ("water", "O"), ("aqua", "[Cu+2]"), ("en", "NCCN"))
    ]
    return ReactionStabilityAnalysis(
        raw_reaction="r", expanded_reaction="r",
        reactants=[part(1, "complex", "[Cu+2]"), part(4, "water", "O")],
        products=[part(1, "aqua", "[Cu+2]"), part(2, "en", "NCCN")],
        unique_species=specs,
    )


def test_a_consumed_solvent_takes_its_pure_liquid_term_with_the_reactant_sign():
    # dn = 3 - 5 = -2, n_S = -4: -2 * 1.894328 - 4 * 2.379647 = -13.307244
    energies = {"aqua": -1000.0, "en": -190.0, "complex": -1075.0, "water": -76.4}
    species = {k: _species(k, g) for k, g in energies.items()}
    energy = _compute_reaction_delta_g(_consuming_reaction(), species, temperature=298.15, solvent="water")
    assert (energy.species_change, energy.solvent_released) == (-2, -4)
    assert energy.standard_state_correction_kcal == pytest.approx(-13.307244, abs=1e-5)
    assert energy.solvent_note == ""


def test_the_solvent_is_recognised_by_its_orca_name_too():
    from delfin.stability_constant import solvent_db_key

    assert solvent_db_key("CH2Cl2") == "dichloromethane"
    assert solvent_db_key(" H2O ") == "water"
    assert solvent_db_key("CHCl3") == "chloroform"
    assert solvent_db_key("cyclohexane") is None
    assert analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "CH2Cl2", 6).solvent_coordinating is False
    energies = {"aqua": -1000.0, "en": -190.0, "complex": -1075.0, "water": -76.4}
    species = {k: _species(k, g) for k, g in energies.items()}
    by_alias = _compute_reaction_delta_g(_consuming_reaction(), species, temperature=298.15, solvent="H2O")
    assert by_alias.solvent_released == -4 and by_alias.solvent_key == "water"


def test_an_unknown_solvent_is_said_out_loud(tmp_path, caplog):
    # Review 2026-12-26: a solvent outside the table silently lost RT ln[S].
    energies = {"aqua": -1000.0, "en": -190.0, "complex": -1075.0, "water": -76.4}
    species = {k: _species(k, g) for k, g in energies.items()}
    with caplog.at_level("WARNING"):
        energy = _compute_reaction_delta_g(_consuming_reaction(), species, temperature=298.15,
                                           solvent="cyclohexane")
    assert energy.solvent_released == 0
    assert "'cyclohexane' is not in the solvent table" in energy.solvent_note
    assert "'cyclohexane' is not in the solvent table" in caplog.text
    report = tmp_path / "STABILITY.txt"
    _write_reaction_stability_report(report, _consuming_reaction(), species, energy=energy,
                                     logK_exp=None, solvent_name="cyclohexane")
    assert "WARNING: solvent 'cyclohexane' is not in the solvent table" in report.read_text(encoding="utf-8")
    # no solvent given: nothing to warn about
    assert _compute_reaction_delta_g(_consuming_reaction(), species, temperature=298.15).solvent_note == ""


def test_dcm_and_nmp_take_their_densities_at_25_c():
    # CRC: 1.316 and 1.023 g/mL at 25 C
    assert PURE_SOLVENT_MOLARITY["dichloromethane"] == pytest.approx(1316.0 / 84.932, abs=1e-6)
    assert PURE_SOLVENT_MOLARITY["nmp"] == pytest.approx(1023.0 / 99.133, abs=1e-6)
