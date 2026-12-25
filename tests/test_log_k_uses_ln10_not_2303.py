"""log K in the stability-constant code uses ln(10), not the rounded 2.303.

The Born-Haber cycle converts a free energy of reaction to a stability
constant via ``log K = -dG / (ln10 * R * T)``.  Both code paths in
``delfin/stability_constant.py`` (cycle mode ``compute_stability_constant``
and reaction mode ``_compute_reaction_delta_g``) divided by the hand-typed
``2.303`` instead of ``ln(10) = 2.302585092994046`` -- a 1.8e-4 relative
error in every reported log K (about +5.3e-3 at dG = -40 kcal/mol).

These tests drive the two real product functions with synthetic species
energies and pin log K against the exact formula.  On the code that used
2.303 every test here fails — the numeric equalities at the pinned values,
the module constant, the docstring formula — so no added test measures
nothing; the zero-energy control rides inside the cycle test as the
harness-reaches-the-function half.
"""
from __future__ import annotations

import math

import pytest

from delfin import stability_constant as sc
from delfin.stability_constant import (
    HARTREE_TO_KCAL,
    R_KCAL,
    LigandInfo,
    ReactionParticipant,
    ReactionStabilityAnalysis,
    ReactionSpeciesSpec,
    SpeciesEnergy,
    StabilityAnalysis,
    _compute_reaction_delta_g,
    compute_stability_constant,
)


def _species(label: str, g_total: float | None) -> SpeciesEnergy:
    return SpeciesEnergy(
        label=label, folder=f"thermodynamics/{label}", charge=0,
        multiplicity=1, e_el=g_total, g_rrho=0.0, g_total=g_total,
    )


def _cycle_analysis() -> StabilityAnalysis:
    """M(solv)1 + L -> ML + 1 solv: one displaced solvent, one ligand."""
    lig = LigandInfo(smiles="O", charge=0, denticity=1, label="water")
    return StabilityAnalysis(
        complex_smiles="O",
        metals=[],
        ligands=[lig],
        unique_ligands=[lig],
        ligand_counts={"O": 1},
        solvent_name="water",
        solvent_smiles="O",
        solvent_donor="O",
        n_explicit_solvent=1,
        n_displaced=1,
        solv_complex_smiles="O",
        metal_charge=0,
    )


def _expected_log_k(delta_g_kcal: float, temperature: float) -> float:
    """The formula from the manual of the field: log K = -dG/(ln10*R*T)."""
    return -delta_g_kcal / (math.log(10.0) * R_KCAL * temperature)


def test_cycle_mode_log_k_uses_ln10():
    # dG = -40.0 kcal/mol at 298.15 K -> log K = 29.32021 (ln10),
    # while the rounded 2.303 gave 29.31492 -- 5.3e-3 too small.
    delta_g_kcal = -40.0
    temperature = 298.15
    dg_hartree = delta_g_kcal / HARTREE_TO_KCAL

    result = compute_stability_constant(
        analysis=_cycle_analysis(),
        g_complex=_species("complex", dg_hartree),
        g_solv_complex=_species("solv_complex", 0.0),
        g_ligands={"O": _species("ligand", 0.0)},
        g_solvent=_species("solvent", 0.0),
        temperature=temperature,
    )

    assert result.log_k == pytest.approx(
        _expected_log_k(result.delta_g_kcal, temperature), rel=1e-12
    )
    # Pinned independent value, not re-derived from the module's constants:
    assert result.log_k == pytest.approx(29.3202072821, abs=1e-7)
    # Control inside the same fixture: with every species energy zero the
    # free energy really is the difference wired into log K (0 / x == 0 for
    # any constant — this half passes on both codes, the equality above is
    # what the fix flips).
    zeroed = compute_stability_constant(
        analysis=_cycle_analysis(),
        g_complex=_species("complex", 0.0),
        g_solv_complex=_species("solv_complex", 0.0),
        g_ligands={"O": _species("ligand", 0.0)},
        g_solvent=_species("solvent", 0.0),
        temperature=temperature,
    )
    assert zeroed.log_k == 0.0


def test_reaction_mode_log_k_uses_ln10():
    delta_g_kcal = -20.0
    temperature = 310.0
    dg_hartree = delta_g_kcal / HARTREE_TO_KCAL

    participant_p = ReactionParticipant(
        coefficient=1, token="1*P", smiles="P", species_key="P", label="product",
    )
    participant_r = ReactionParticipant(
        coefficient=1, token="1*R", smiles="R", species_key="R", label="reactant",
    )
    spec = ReactionSpeciesSpec(
        key="P", smiles="P", label="product", charge=0,
        has_metal=False, folder_name="P",
    )
    analysis = ReactionStabilityAnalysis(
        raw_reaction="1*R>>>1*P",
        expanded_reaction="1*R>>>1*P",
        reactants=[participant_r],
        products=[participant_p],
        unique_species=[spec],
    )
    species_map = {
        "P": _species("P", dg_hartree),
        "R": _species("R", 0.0),
    }

    delta_g, d_kcal, _d_kj, log_k = _compute_reaction_delta_g(
        analysis, species_map, temperature=temperature,
    )

    assert d_kcal == pytest.approx(delta_g_kcal, rel=1e-9)
    assert log_k == pytest.approx(
        _expected_log_k(d_kcal, temperature), rel=1e-12
    )
    assert log_k == pytest.approx(14.0997093567, abs=1e-7)


def test_module_exposes_ln10_next_to_the_other_constants():
    """The rounded literal is replaced by one named constant in the owner."""
    assert sc.LN10 == math.log(10.0)


def test_docstring_formula_names_ln10():
    doc = sc.__doc__ or ""
    assert "2.303" not in doc
    assert "ln 10" in doc or "ln(10)" in doc
