"""Thermodynamics calculation for log K via a Born-Haber thermodynamic cycle.

Two cycles, chosen by stability_constant_mode:

auto (the complex of the run, built up from its solvated metal):
  coordinating solvent: the reference holds m = n_explicit_solvent solvent
  molecules and the complex is computed without solvent, so the cycle is
  atom balanced only when all m are released (user decision 2026-12-26):
    [M(Solv)_m]^x+  +  Σ count_i·L_i  →  [Complex]^y  +  m·Solv
    ΔG = G(complex) + m·G(solvent) - G(solv_complex) - Σ(count_i · G(ligand_i))
    e.g. [Cu(H2O)6]2+ + 4 NH3 → [Cu(NH3)4]2+ + 6 H2O
  non-coordinating solvent (DCM, toluene, CHCl3, nitromethane): the reference
  is the bare ion in the implicit solvent, nothing is released:
    M^x+  +  Σ count_i·L_i  →  [Complex]^y
    ΔG = G(complex) - G(M) - Σ(count_i · G(ligand_i))

reaction (user-defined, stability_reaction=a*{A}+b*{B}>>>c*{C}+d*{D}):
    ΔG = Σ c_p·G(product_p) - Σ c_r·G(reactant_r)

In both, the G of ORCA (ideal gas, 1 atm) is brought to the solution
standard state: 1 mol/L for every solute and the pure liquid for the
solvent, ΔG(1 mol/L) = ΔG(1 atm) + Δn·RT ln(RT/p) + n_S·RT ln[S], with Δn
the change in the number of species and n_S the net solvent molecules
released (auto: Δn = m - Σ count_i, n_S = m; see PURE_SOLVENT_MOLARITY);
both values are reported.
  log K = -ΔG / (ln(10) · R · T)
"""

from __future__ import annotations

import copy
import math
import os
import re
import shutil
import threading
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Optional, Set, Tuple

from delfin.common.control_validator import brokensym_ladder_multiplicity
from delfin.common.logging import get_logger
from delfin.common.orca_blocks import OrcaInputBuilder, collect_output_blocks, resolve_maxiter
from delfin.common.paths import GLOBAL_CWD_LOCK, pushd
from delfin.common.units import LN10

if TYPE_CHECKING:  # forward-ref annotations only; no runtime import cost / cycle
    from delfin.parallel_classic_manually import WorkflowJob
    from delfin.workflows.pipeline import PipelineContext

logger = get_logger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

HARTREE_TO_KCAL = 627.5095  # 1 Eh = 627.5095 kcal/mol
HARTREE_TO_KJ = 2625.5     # 1 Eh = 2625.5 kJ/mol
R_KCAL = 0.001987204       # gas constant in kcal/(mol·K)
STABILITY_REACTION_TEMPLATE = "a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}..."
THERMODYNAMICS_DIRNAME = "thermodynamics"

# ---------------------------------------------------------------------------
# Solvent database: name → {smiles, donor atom, display name}
# ---------------------------------------------------------------------------

SOLVENT_DB: Dict[str, Dict[str, Optional[str]]] = {
    "water":            {"smiles": "O",           "donor": "O",  "name": "Water"},
    "dmso":             {"smiles": "CS(=O)C",     "donor": "O",  "name": "DMSO"},
    "dmf":              {"smiles": "O=CN(C)C",    "donor": "O",  "name": "DMF"},
    "acetonitrile":     {"smiles": "CC#N",        "donor": "N",  "name": "MeCN"},
    "thf":              {"smiles": "C1CCOC1",     "donor": "O",  "name": "THF"},
    "methanol":         {"smiles": "CO",          "donor": "O",  "name": "MeOH"},
    "ethanol":          {"smiles": "CCO",         "donor": "O",  "name": "EtOH"},
    "pyridine":         {"smiles": "c1ccncc1",    "donor": "N",  "name": "Pyridine"},
    # donor None: a non-coordinating solvent.  No molecule of it binds the
    # metal; the reference is the bare metal ion in the implicit solvent.
    # User decisions 2026-12-26: DCM, toluene, CHCl3 and nitromethane.
    "dichloromethane":  {"smiles": "ClCCl",       "donor": None, "name": "DCM"},
    "toluene":          {"smiles": "Cc1ccccc1",   "donor": None, "name": "Toluene"},
    "acetone":          {"smiles": "CC(=O)C",     "donor": "O",  "name": "Acetone"},
    "chloroform":       {"smiles": "ClC(Cl)Cl",   "donor": None, "name": "CHCl3"},
    "diethylether":     {"smiles": "CCOCC",       "donor": "O",  "name": "Et2O"},
    "1,4-dioxane":      {"smiles": "C1COCCO1",    "donor": "O",  "name": "Dioxane"},
    "nitromethane":     {"smiles": "C[N+](=O)[O-]", "donor": None, "name": "MeNO2"},
    "formamide":        {"smiles": "O=CN",        "donor": "O",  "name": "Formamide"},
    "nmp":              {"smiles": "CN1CCCC1=O",  "donor": "O",  "name": "NMP"},
    "dmac":             {"smiles": "CN(C)C(=O)C", "donor": "O",  "name": "DMAc"},
}

# Ambidentate solvents whose donor atom depends on the metal ion:
# solvent -> {(metal symbol, oxidation state): donor}.  An ion not listed
# binds through the SOLVENT_DB donor.
#   DMSO: S-bound at the soft ions Ru(II), Rh(III), Pd(II), Pt(II), O-bound at
#   hard and borderline ions (M. Calligaris, Coord. Chem. Rev. 248, 351-375
#   (2004), doi:10.1016/j.ccr.2004.02.005).
SOLVENT_DONOR_BY_METAL_ION: Dict[str, Dict[Tuple[str, int], str]] = {
    "dmso": {("Ru", 2): "S", ("Rh", 3): "S", ("Pd", 2): "S", ("Pt", 2): "S"},
}

# Other names of the SOLVENT_DB solvents, as CONTROL's solvent (the ORCA CPCM
# name) may spell them; case is ignored.
SOLVENT_ALIASES: Dict[str, str] = {
    "h2o": "water",
    "dimethylsulfoxide": "dmso", "dimethyl sulfoxide": "dmso",
    "n,n-dimethylformamide": "dmf", "dimethylformamide": "dmf",
    "mecn": "acetonitrile", "ch3cn": "acetonitrile",
    "tetrahydrofuran": "thf",
    "meoh": "methanol", "etoh": "ethanol",
    "ch2cl2": "dichloromethane", "dcm": "dichloromethane",
    "chcl3": "chloroform",
    "et2o": "diethylether", "diethyl ether": "diethylether",
    "dioxane": "1,4-dioxane",
    "meno2": "nitromethane", "ch3no2": "nitromethane",
    "n-methyl-2-pyrrolidone": "nmp",
    "n,n-dimethylacetamide": "dmac", "dimethylacetamide": "dmac",
}


def solvent_db_key(solvent: str) -> Optional[str]:
    """The SOLVENT_DB key of ``solvent`` (its key or an alias), else None."""
    key = str(solvent or "").strip().lower()
    key = SOLVENT_ALIASES.get(key, key)
    return key if key in SOLVENT_DB else None


# ---------------------------------------------------------------------------
# Standard state (user decision 2026-12-26: apply the correction, show both)
# ---------------------------------------------------------------------------
# ORCA's free energies are for an ideal gas at p = 1 atm.  The equilibrium
# constant of a reaction in solution refers to c = 1 mol/L for every solute,
# and to the pure liquid for the solvent itself (its activity is 1 and it
# does not appear in K).  Per species (Ho & Ertem, J. Phys. Chem. B 120,
# 1319 (2016), doi:10.1021/acs.jpcb.6b00164; Bryantsev, Diallo & Goddard,
# J. Phys. Chem. B 112, 9709 (2008), doi:10.1021/jp802665d):
#   G(1 mol/L)   = G(1 atm) + RT ln(RT/p)            [RT/p = 24.46 L/mol at
#                                                      298.15 K: +1.89 kcal/mol]
#   G(solvent)   = G(1 mol/L) + RT ln([S] / 1 mol/L)  [S]: pure-liquid molarity
# so a reaction changes by  dn * RT ln(RT/p) + n_S * RT ln[S], where dn is
# the change in the number of species (products minus reactants) and n_S
# the net number of solvent molecules released.
GAS_CONSTANT_L_ATM = 0.082057366  # L atm / (mol K)

# Pure-liquid molarity [S] = 1000 rho / M (mol/L) from the density at 25 C
# (g/mL) and the molar mass (g/mol); densities from the CRC Handbook of
# Chemistry and Physics.  Water: the conventional 55.5 mol/L (rho(25 C)/M
# gives 55.3; RT ln of the difference is 0.002 kcal/mol).
_SOLVENT_DENSITY_MOLAR_MASS: Dict[str, Tuple[float, float]] = {
    "dmso":            (1.0955, 78.133),
    "dmf":             (0.9445, 73.095),
    "acetonitrile":    (0.7766, 41.053),
    "thf":             (0.8811, 72.107),
    "methanol":        (0.7866, 32.042),
    "ethanol":         (0.7849, 46.069),
    "pyridine":        (0.9782, 79.101),
    "dichloromethane": (1.316, 84.932),
    "toluene":         (0.8623, 92.140),
    "acetone":         (0.7845, 58.080),
    "chloroform":      (1.4788, 119.377),
    "diethylether":    (0.7076, 74.123),
    "1,4-dioxane":     (1.0280, 88.106),
    "nitromethane":    (1.1313, 61.040),
    "formamide":       (1.1292, 45.041),
    "nmp":             (1.023, 99.133),
    "dmac":            (0.9372, 87.122),
}
PURE_SOLVENT_MOLARITY: Dict[str, float] = {
    "water": 55.5,
    **{key: 1000.0 * rho / mass for key, (rho, mass) in _SOLVENT_DENSITY_MOLAR_MASS.items()},
}


def gas_to_solution_kcal(temperature: float) -> float:
    """RT ln(RT/p): a species' free energy from 1 atm (gas) to 1 mol/L."""
    return R_KCAL * temperature * math.log(GAS_CONSTANT_L_ATM * temperature)


def standard_state_correction_kcal(
    temperature: float,
    species_change: int,
    solvent_key: str = "",
    solvent_released: int = 0,
) -> float:
    """dn * RT ln(RT/p) + n_S * RT ln[S] (kcal/mol), see the table above.

    ``species_change``: products minus reactants, counted with their
    coefficients; ``solvent_released``: net solvent molecules on the product
    side (negative when consumed).
    """
    correction = species_change * gas_to_solution_kcal(temperature)
    if solvent_released:
        molarity = PURE_SOLVENT_MOLARITY[solvent_key.strip().lower()]
        correction += solvent_released * R_KCAL * temperature * math.log(molarity)
    return correction


def solvent_donor_for(solvent_key: str, metal_ion: Tuple[str, int]) -> Optional[str]:
    """The donor atom through which ``solvent_key`` binds ``metal_ion``.

    ``metal_ion`` is (symbol, oxidation state) as the analysis resolved it:
    the metal's charge after the ligands' charges are taken off the complex.
    None means the solvent does not coordinate.
    """
    key = solvent_key.strip().lower()
    symbol, oxidation_state = metal_ion
    by_ion = SOLVENT_DONOR_BY_METAL_ION.get(key, {})
    return by_ion.get((symbol, int(oxidation_state)), SOLVENT_DB[key]["donor"])


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class LigandInfo:
    """Information about a single ligand extracted from the complex SMILES."""
    smiles: str
    charge: int
    denticity: int
    label: str  # e.g. "bipy", "acac"


@dataclass
class StabilityAnalysis:
    """Complete analysis of the thermodynamics reaction."""
    complex_smiles: str
    metals: List[Tuple[str, int]]           # [(symbol, charge), ...]
    ligands: List[LigandInfo]               # all ligands (may have duplicates)
    unique_ligands: List[LigandInfo]         # unique ligands (for computation)
    ligand_counts: Dict[str, int]           # smiles → count
    solvent_name: str
    solvent_smiles: str
    solvent_donor: str
    n_explicit_solvent: int
    n_displaced: int                        # solvent released = n_explicit_solvent (all m)
    solv_complex_smiles: str
    metal_charge: int                       # total metal charge
    # False: the solvent does not coordinate; the reference is the bare metal
    # ion with implicit solvation only and no solvent is displaced.
    solvent_coordinating: bool = True
    # SOLVENT_DB key of the solvent (its pure-liquid concentration enters the
    # standard-state correction of released solvent molecules).
    solvent_key: str = ""


@dataclass
class SpeciesEnergy:
    """Energy data extracted from an ORCA output file."""
    label: str
    folder: str
    charge: int
    multiplicity: int
    e_el: Optional[float] = None       # Hartree
    g_rrho: Optional[float] = None     # Hartree (thermal free energy correction)
    g_total: Optional[float] = None    # Hartree (E_el + G_RRHO)
    occupier_mult: Optional[int] = None
    occupier_bs: Optional[str] = None
    occupier_idx: Optional[int] = None


@dataclass
class StabilityResult:
    """Final thermodynamics result.

    ``delta_g_*`` and ``log_k`` refer to the solution standard state (1 mol/L
    for every solute, released solvent at its pure-liquid concentration);
    ``*_1atm`` are the same sums of ORCA's free energies without that
    correction (every species an ideal gas at 1 atm).
    """
    delta_g_hartree: float
    delta_g_kcal: float
    delta_g_kj: float
    log_k: float
    temperature: float
    species: List[SpeciesEnergy]
    analysis: StabilityAnalysis
    logK_exp: Optional[float] = None
    standard_state_correction_kcal: float = 0.0
    delta_g_hartree_1atm: Optional[float] = None
    delta_g_kcal_1atm: Optional[float] = None
    log_k_1atm: Optional[float] = None


@dataclass
class StabilityWorkflowPlan:
    """Prepared SC workflow jobs plus the parsed reaction analysis."""
    analysis: StabilityAnalysis
    sc_dir: Path
    jobs: List["WorkflowJob"]


@dataclass
class ReactionSpeciesSpec:
    """Normalized species definition for reaction-mode thermodynamics."""
    key: str
    smiles: str
    label: str
    charge: int
    has_metal: bool
    folder_name: str
    use_input_reference: bool = False
    source_token: str = ""
    # Spin of the species.  None = OCCUPIER (or the main calculation) decides.
    multiplicity: Optional[int] = None
    broken_sym: str = ""          # "NA,NB" as in the OCCUPIER sequences, or ""
    use_occupier: bool = False
    spin_source: str = ""         # where the spin comes from, in words, for the report
    spin_suffix: str = ""         # the options as normalised text, "" when none were given


@dataclass
class ReactionParticipant:
    """Single reactant/product entry with stoichiometric coefficient."""
    coefficient: int
    token: str
    smiles: str
    species_key: str
    label: str
    is_input: bool = False
    spin_suffix: str = ""


@dataclass
class ReactionStabilityAnalysis:
    """Parsed user-defined stability-reaction."""
    raw_reaction: str
    expanded_reaction: str
    reactants: List[ReactionParticipant]
    products: List[ReactionParticipant]
    unique_species: List[ReactionSpeciesSpec]


@dataclass
class ReactionStabilityWorkflowPlan:
    """Prepared workflow jobs for reaction-mode thermodynamics."""
    analysis: ReactionStabilityAnalysis
    sc_dir: Path
    jobs: List["WorkflowJob"]


# ---------------------------------------------------------------------------
# 1. Analysis: extract ligands with denticity from complex SMILES
# ---------------------------------------------------------------------------

def analyze_complex(smiles: str, solvent: str, n_explicit_solvent: int) -> StabilityAnalysis:
    """Parse complex SMILES and build the full reaction analysis."""
    from delfin.build_up_complex import extract_ligands_from_complex, get_ligand_charge
    from delfin.smiles_converter import _METALS, RDKIT_AVAILABLE

    if not RDKIT_AVAILABLE:
        raise RuntimeError("RDKit is required for thermodynamics analysis")

    from rdkit import Chem

    # Extract metals and ligands
    metals, ligand_smiles_list, error = extract_ligands_from_complex(smiles)
    if error:
        raise ValueError(f"Cannot extract ligands from SMILES '{smiles}': {error}")
    if not metals:
        raise ValueError(f"No metal found in SMILES '{smiles}'")
    if not ligand_smiles_list:
        raise ValueError(f"No ligands found in SMILES '{smiles}'")

    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        raise ValueError(f"Could not parse complex SMILES '{smiles}' for charge analysis")
    total_complex_charge = sum(atom.GetFormalCharge() for atom in mol.GetAtoms())

    # Determine denticity per ligand by counting coordinating atoms
    denticities = _determine_denticities(smiles, ligand_smiles_list)

    # Build ligand info list
    ligands = []
    for i, (lig_smi, dent) in enumerate(zip(ligand_smiles_list, denticities)):
        charge = get_ligand_charge(lig_smi)
        label = _make_ligand_label(lig_smi, i)
        ligands.append(LigandInfo(smiles=lig_smi, charge=charge, denticity=dent, label=label))

    # Identify unique ligands
    counts: Dict[str, int] = Counter(lig.smiles for lig in ligands)
    seen: Set[str] = set()
    unique_ligands: List[LigandInfo] = []
    for lig in ligands:
        if lig.smiles not in seen:
            seen.add(lig.smiles)
            unique_ligands.append(lig)

    # Resolve solvent (its SOLVENT_DB key or an alias such as CH2Cl2)
    resolved_key = solvent_db_key(solvent)
    if resolved_key is None:
        raise ValueError(
            f"Solvent '{solvent}' not found in SOLVENT_DB. "
            f"Available: {', '.join(sorted(SOLVENT_DB.keys()))} "
            f"(aliases: {', '.join(sorted(SOLVENT_ALIASES))})"
        )
    solvent_key = resolved_key
    solv_info = SOLVENT_DB[solvent_key]

    # Total metal charge after charge-separated coordination notation is
    # unfolded into free ligands + solvated metal reference.
    metal_charge = total_complex_charge - sum(lig.charge for lig in ligands)
    if len(metals) == 1:
        metal_symbol = metals[0][0]
        metals = [(metal_symbol, metal_charge)]
    else:
        formal_charge_sum = sum(chg for _, chg in metals)
        if formal_charge_sum != metal_charge:
            logger.warning(
                "[SC] Multi-metal charge reconstruction mismatch: formal metal charge sum=%+d, "
                "resolved total metal charge=%+d from complex charge %d and ligand charges. "
                "Keeping per-metal formal charges for SMILES construction.",
                formal_charge_sum,
                metal_charge,
                total_complex_charge,
            )

    # The solvent binds the metal written last in the reference SMILES (its
    # branches follow that atom), so that ion decides an ambidentate donor.
    donor = solvent_donor_for(solvent_key, metals[-1])
    coordinating = donor is not None

    if coordinating:
        # User decision 2026-12-26 ("release all m"): the cycle is atom
        # balanced.  The reference holds m = n_explicit_solvent solvent
        # molecules and the complex is computed without solvent, so all m
        # are released:  [M(Solv)_m] + sum L -> [Complex] + m Solv.
        # (The ligands' donor-atom count is no part of the balance.)
        n_displaced = n_explicit_solvent
        n_donor_sites = sum(lig.denticity for lig in ligands)
        if n_donor_sites != n_explicit_solvent:
            logger.info(
                "[SC] The reference holds %d solvent molecules, the complex has %d "
                "donor atoms: the metal's coordination number changes in the cycle.",
                n_explicit_solvent, n_donor_sites,
            )
    else:
        # A non-coordinating solvent: no solvent molecule at the metal, none
        # displaced; the reference is the bare ion in the implicit solvent.
        logger.info(
            "[SC] %s is non-coordinating: the reference is the bare metal ion "
            "with implicit solvation only (n_explicit_solvent=%d ignored)",
            solv_info["name"], n_explicit_solvent,
        )
        n_explicit_solvent = 0
        n_displaced = 0

    # Build solvation complex SMILES
    solv_complex_smiles = build_solvation_complex_smiles(
        metals, solv_info["smiles"], donor, n_explicit_solvent,
    )

    return StabilityAnalysis(
        complex_smiles=smiles,
        metals=metals,
        ligands=ligands,
        unique_ligands=unique_ligands,
        ligand_counts=dict(counts),
        solvent_name=solv_info["name"],
        solvent_smiles=solv_info["smiles"],
        solvent_donor=donor if coordinating else "none",
        n_explicit_solvent=n_explicit_solvent,
        n_displaced=n_displaced,
        solv_complex_smiles=solv_complex_smiles,
        metal_charge=metal_charge,
        solvent_coordinating=coordinating,
        solvent_key=solvent_key,
    )


def _determine_denticities(complex_smiles: str, ligand_smiles_list: List[str]) -> List[int]:
    """Count coordinating atoms per ligand fragment by examining bonds to metals."""
    from rdkit import Chem
    from delfin.smiles_converter import _METALS

    mol = Chem.MolFromSmiles(complex_smiles, sanitize=False)
    if mol is None:
        return [1] * len(ligand_smiles_list)

    # Find metal atoms
    metal_idxs = set()
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in _METALS:
            metal_idxs.add(atom.GetIdx())

    # Find coordinating atoms per metal
    coord_atoms: Set[int] = set()
    for bond in mol.GetBonds():
        b, e = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if b in metal_idxs:
            coord_atoms.add(e)
        elif e in metal_idxs:
            coord_atoms.add(b)

    # Now remove metals and get fragments, tracking which coord atoms belong where
    edit = Chem.RWMol(mol)
    # Remove metal bonds
    bonds_to_remove = []
    for bond in edit.GetBonds():
        b, e = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if b in metal_idxs or e in metal_idxs:
            bonds_to_remove.append((b, e))
    for b, e in bonds_to_remove:
        edit.RemoveBond(b, e)

    # Remove metal atoms (reverse order)
    # Build mapping old_idx → new_idx
    removed = sorted(metal_idxs, reverse=True)
    idx_map = {}
    shift = 0
    for old_idx in range(mol.GetNumAtoms()):
        if old_idx in metal_idxs:
            shift += 1
        else:
            idx_map[old_idx] = old_idx - shift

    for m_idx in removed:
        edit.RemoveAtom(m_idx)

    try:
        frag_mol = edit.GetMol()
        frags = Chem.GetMolFrags(frag_mol, asMols=False)
    except Exception:
        return [1] * len(ligand_smiles_list)

    # Count coord atoms in each fragment
    denticities = []
    mapped_coord = {idx_map[c] for c in coord_atoms if c in idx_map}
    for frag_atom_ids in frags:
        dent = sum(1 for a in frag_atom_ids if a in mapped_coord)
        denticities.append(max(1, dent))

    # Pad if mismatch (shouldn't happen but safety)
    while len(denticities) < len(ligand_smiles_list):
        denticities.append(1)

    return denticities[:len(ligand_smiles_list)]


def _make_ligand_label(smiles: str, index: int) -> str:
    """Generate a short human-readable label for a ligand."""
    # Common ligand patterns
    known = {
        "c1ccc(-c2ccccn2)nc1": "bipy",
        "c1ccnc(-c2ccccn2)c1": "bipy",
        "CC(=O)[O-]": "acac",
        "[O-]C(C)=O": "acac",
        "[Cl-]": "Cl",
        "[Br-]": "Br",
        "[I-]": "I",
        "[O-]": "OH",
        "N": "NH3",
        "O": "H2O",
        "[NH3]": "NH3",
    }
    canonical = smiles.strip()
    for pattern, label in known.items():
        if canonical == pattern:
            return label
    # Fallback: use first 10 chars
    short = canonical[:10].replace("[", "").replace("]", "").replace("(", "").replace(")", "")
    return short or f"L{index + 1}"


def _sc_mode(config: Dict[str, Any]) -> str:
    mode = str(config.get("stability_constant_mode", "auto")).strip().lower() or "auto"
    return mode if mode in {"auto", "reaction"} else "auto"


def _compact_stability_reaction_text(value: Any) -> str:
    return re.sub(r"\s+", "", str(value or ""))


def is_stability_reaction_template(reaction: Any) -> bool:
    return _compact_stability_reaction_text(reaction) == _compact_stability_reaction_text(
        STABILITY_REACTION_TEMPLATE
    )


def _canonicalize_sc_smiles(smiles: str) -> str:
    text = _normalize_simple_species_smiles(smiles)
    if not text:
        return text
    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(text, sanitize=False)
        if mol is None:
            return text
        return Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return text


def _species_charge_from_smiles(smiles: str) -> int:
    text = _normalize_simple_species_smiles(smiles)
    if not text:
        return 0
    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(text, sanitize=False)
        if mol is None:
            return 0
        return sum(atom.GetFormalCharge() for atom in mol.GetAtoms())
    except Exception:
        return 0


def _validate_reaction_braces(reaction: str) -> None:
    level = 0
    for idx, char in enumerate(str(reaction or ""), start=1):
        if char == "{":
            level += 1
        elif char == "}":
            if level == 0:
                raise ValueError(f"stability_reaction contains unmatched '}}' at position {idx}.")
            level -= 1
    if level != 0:
        raise ValueError("stability_reaction contains unmatched '{'.")


def _split_reaction_side(side: str) -> List[str]:
    parts: List[str] = []
    current: List[str] = []
    brace_level = 0
    for char in str(side or ""):
        if char == "{":
            brace_level += 1
        elif char == "}":
            brace_level = max(0, brace_level - 1)
        if char == "+" and brace_level == 0:
            token = "".join(current).strip()
            if token:
                parts.append(token)
            current = []
            continue
        current.append(char)
    token = "".join(current).strip()
    if token:
        parts.append(token)
    return parts


def _parse_reaction_term(term: str) -> Tuple[int, str]:
    match = re.fullmatch(r"\s*(?:(\d+)\s*\*\s*)?\{(.*)\}\s*", str(term or ""))
    if not match:
        raise ValueError(
            f"Invalid stability_reaction term '{term}'. Expected e.g. 3*{{SMILES}} or {{input}}."
        )
    coeff = int(match.group(1) or "1")
    token = (match.group(2) or "").strip()
    if coeff <= 0:
        raise ValueError(f"Invalid stoichiometric coefficient in term '{term}'.")
    if not token:
        raise ValueError(f"Empty species token in term '{term}'.")
    return coeff, token


REACTION_SPIN_EXAMPLE = "{[Fe+2](N)(N)(N)(N)|m=5} + {[O][O]|m=3} >>> {[Fe+2]1(N)(N)(N)(N)OO1|occ=yes}"
REACTION_SPIN_SYNTAX_HINT = (
    "Spin options follow the SMILES inside the braces, separated by '|': "
    "m=<multiplicity> sets it by hand, occ=yes lets OCCUPIER find it (also without a metal), "
    "occ=no switches OCCUPIER off, bs=NA,NB adds broken symmetry. "
    "Without options a species with a metal gets OCCUPIER and one without is a singlet (m=1). "
    "Example: {[O][O]|m=3} for triplet O2, or the whole reaction " + REACTION_SPIN_EXAMPLE
)

SPIN_SOURCE_INPUT = "main calculation ({input})"
SPIN_SOURCE_OCCUPIER_DEFAULT = "OCCUPIER (default with a metal)"
SPIN_SOURCE_OCCUPIER_ASKED = "OCCUPIER (asked for with occ=yes)"
SPIN_SOURCE_DEFAULT_SINGLET = "default without a metal (m=1)"


class ReactionSpinError(ValueError):
    """A species' spin options cannot be run; the message carries the syntax."""

    def __init__(self, message: str) -> None:
        super().__init__(f"{message} {REACTION_SPIN_SYNTAX_HINT}")


@dataclass
class ReactionSpinOptions:
    """What the user wrote after the SMILES of one species."""
    multiplicity: Optional[int] = None
    occupier: Optional[bool] = None
    broken_sym: Optional[Tuple[int, int]] = None

    @property
    def given(self) -> bool:
        return self.multiplicity is not None or self.occupier is not None or self.broken_sym is not None



def split_reaction_species_token(token: str) -> Tuple[str, ReactionSpinOptions]:
    """Split ``SMILES|m=3|occ=no|bs=1,1`` into the SMILES and its spin options."""
    pieces = [piece.strip() for piece in str(token or "").split("|")]
    species = pieces[0]
    options = ReactionSpinOptions()
    seen: Set[str] = set()
    for piece in pieces[1:]:
        name, sep, value = piece.partition("=")
        name = name.strip().lower()
        value = value.strip()
        where = f"Species {{{token}}}"
        if name in {"q", "charge"}:
            raise ReactionSpinError(
                f"{where}: the charge is not an option, it is the sum of the formal charges "
                "written in the SMILES (e.g. [Fe+2], [O-])."
            )
        if name not in {"m", "occ", "bs"} or not sep:
            raise ReactionSpinError(f"{where}: unknown option '{piece}'. Known options are m=, occ= and bs=.")
        if name in seen:
            raise ReactionSpinError(f"{where}: option '{name}=' is given twice.")
        seen.add(name)
        if name == "m":
            if not re.fullmatch(r"[1-9]\d*", value):
                raise ReactionSpinError(
                    f"{where}: m='{value}' is not a multiplicity; m takes a whole number from 1 on "
                    "(1 singlet, 2 doublet, 3 triplet, ...)."
                )
            options.multiplicity = int(value)
        elif name == "occ":
            if value.lower() not in {"yes", "no"}:
                raise ReactionSpinError(f"{where}: occ='{value}' must be yes or no.")
            options.occupier = value.lower() == "yes"
        else:
            match = re.fullmatch(r"(\d+)\s*,\s*(\d+)", value)
            if not match:
                raise ReactionSpinError(
                    f"{where}: bs='{value}' is not two numbers NA,NB (unpaired electrons on site A and on site B)."
                )
            options.broken_sym = (int(match.group(1)), int(match.group(2)))
    return species, options


def _reaction_species_electron_count(smiles: str) -> Optional[int]:
    """Electrons of the species as written, or None when the SMILES cannot be counted reliably."""
    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(_normalize_simple_species_smiles(smiles), sanitize=False)
        if mol is None:
            return None
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(mol)
        total = 0
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() <= 0:
                return None
            total += atom.GetAtomicNum() + int(atom.GetTotalNumHs()) - atom.GetFormalCharge()
        return total
    except Exception:
        return None


def resolve_reaction_species_spin(
    token: str,
    smiles: str,
    options: ReactionSpinOptions,
    *,
    has_metal: bool,
) -> Tuple[Optional[int], str, bool, str]:
    """Decide (multiplicity, broken_sym, use_occupier, spin_source) for one species.

    Nothing is guessed: what cannot be run as written is refused with the way out.
    """
    where = f"Species {{{token}}}"
    electrons = _reaction_species_electron_count(smiles)

    if options.occupier is True:
        if options.multiplicity is not None or options.broken_sym is not None:
            raise ReactionSpinError(
                f"{where}: occ=yes lets OCCUPIER choose multiplicity and broken symmetry, so m= and bs= "
                "cannot be given with it. Keep either occ=yes or the values by hand."
            )
        return None, "", True, SPIN_SOURCE_OCCUPIER_ASKED

    if options.multiplicity is None and options.broken_sym is None:
        if has_metal:
            if options.occupier is False:
                raise ReactionSpinError(
                    f"{where}: occ=no on a species with a metal needs the multiplicity by hand, "
                    "e.g. |m=5|occ=no."
                )
            return None, "", True, SPIN_SOURCE_OCCUPIER_DEFAULT
        if electrons is not None and electrons % 2 == 1:
            raise ReactionSpinError(
                f"{where} is a radical: it has an odd number of electrons ({electrons}) and cannot be the "
                "singlet that a species without a metal is by default. Give m=2 (or m=4), or occ=yes."
            )
        return 1, "", False, SPIN_SOURCE_DEFAULT_SINGLET

    multiplicity = options.multiplicity
    broken_sym = ""
    if options.broken_sym is not None:
        n_a, n_b = options.broken_sym
        if n_a < n_b:
            raise ReactionSpinError(
                f"{where}: bs={n_a},{n_b} -- site A carries the larger number, write bs={n_b},{n_a}."
            )
        bs_mult = brokensym_ladder_multiplicity(n_a, n_b)
        if multiplicity is None:
            multiplicity = bs_mult
        elif multiplicity != bs_mult:
            raise ReactionSpinError(
                f"{where}: bs={n_a},{n_b} is a multiplicity-{bs_mult} state (|NA-NB|+1), but m={multiplicity} "
                f"is given. Write m={bs_mult} or leave m out."
            )
        if electrons is not None and (n_a + n_b) % 2 != electrons % 2:
            parity = "even" if electrons % 2 == 0 else "odd"
            raise ReactionSpinError(
                f"{where}: bs={n_a},{n_b} has {n_a + n_b} unpaired electrons, impossible with an {parity} "
                f"number of electrons ({electrons})."
            )
        if electrons is not None and n_a + n_b > electrons:
            raise ReactionSpinError(
                f"{where}: bs={n_a},{n_b} needs {n_a + n_b} unpaired electrons, the species has only {electrons}."
            )
        broken_sym = f"{n_a},{n_b}"

    if electrons is not None:
        if (multiplicity % 2 == 1) != (electrons % 2 == 0):
            if electrons % 2 == 0:
                raise ReactionSpinError(
                    f"{where}: m={multiplicity} is impossible with an even number of electrons ({electrons}); "
                    "an even count takes m=1, 3, 5, ..."
                )
            raise ReactionSpinError(
                f"{where}: m={multiplicity} is impossible with an odd number of electrons ({electrons}); "
                "an odd count takes m=2, 4, 6, ..."
            )
        if multiplicity - 1 > electrons:
            raise ReactionSpinError(
                f"{where}: m={multiplicity} needs {multiplicity - 1} unpaired electrons, the species has "
                f"only {electrons} electron{'s' if electrons != 1 else ''}."
            )

    said = f"m={multiplicity}" + (f", bs={broken_sym}" if broken_sym else "")
    return multiplicity, broken_sym, False, f"set by hand ({said})"


def _make_reaction_species_label(token: str, *, fallback_index: int) -> str:
    text = str(token or "").strip()
    if text.lower() == "input":
        return "input"
    short = re.sub(r"[^a-zA-Z0-9]+", "_", text).strip("_")
    if len(short) > 24:
        short = short[:24]
    return short or f"species_{fallback_index}"


def _spec_label_for_desc(spec: ReactionSpeciesSpec) -> str:
    return spec.label if len(spec.label) <= 32 else (spec.label[:29] + "...")


def _normalize_simple_species_smiles(smiles: Any) -> str:
    text = str(smiles or "").strip()
    if not text:
        return text
    if text.startswith("[") and text.endswith("]"):
        return text
    match = re.fullmatch(r"([A-Z][a-z]?)(?:(\d+)([+-])|([+-])(\d+)?)", text)
    if not match:
        return text
    symbol = match.group(1)
    if match.group(2) is not None and match.group(3) is not None:
        magnitude = int(match.group(2))
        sign = match.group(3)
    else:
        sign = match.group(4)
        magnitude = int(match.group(5) or "1")
    charge_text = f"{sign}{magnitude}" if magnitude != 1 else sign
    return f"[{symbol}{charge_text}]"


def _reaction_species_mol(smiles: str, *, token: str):
    from rdkit import Chem

    text = _normalize_simple_species_smiles(smiles)
    mol = Chem.MolFromSmiles(text, sanitize=False)
    if mol is None:
        raise ValueError(f"Invalid SMILES '{token}' in stability_reaction.")
    try:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            mol.UpdatePropertyCache(strict=False)
        except Exception:
            pass
    return mol


def _count_atoms_in_mol(mol: Any) -> Counter[str]:
    counts: Counter[str] = Counter()
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        counts[symbol] += 1
        try:
            h_count = int(atom.GetTotalNumHs())
        except Exception:
            h_count = 0
        if h_count:
            counts["H"] += h_count
    return counts


def _count_reaction_side_atoms(entries: List[ReactionParticipant]) -> Counter[str]:
    total: Counter[str] = Counter()
    for item in entries:
        mol = _reaction_species_mol(item.smiles, token=item.token)
        atom_counts = _count_atoms_in_mol(mol)
        for symbol, count in atom_counts.items():
            total[symbol] += count * item.coefficient
    return total


def _format_atom_balance(counts: Counter[str]) -> str:
    return ", ".join(f"{symbol}:{counts[symbol]}" for symbol in sorted(counts))


def validate_stability_reaction_syntax(
    reaction: Any,
    *,
    input_smiles: str = "",
) -> None:
    raw = str(reaction or "").strip()
    if not raw or is_stability_reaction_template(raw):
        return

    analysis = parse_stability_reaction(raw, input_smiles=input_smiles)
    reactant_atoms = _count_reaction_side_atoms(analysis.reactants)
    product_atoms = _count_reaction_side_atoms(analysis.products)
    if reactant_atoms != product_atoms:
        raise ValueError(
            "stability_reaction is not atom-balanced: "
            f"reactants [{_format_atom_balance(reactant_atoms)}] vs "
            f"products [{_format_atom_balance(product_atoms)}]."
        )


def parse_stability_reaction(
    reaction: str,
    *,
    input_smiles: str,
) -> ReactionStabilityAnalysis:
    """Parse user-defined stability_reaction syntax into normalized species entries."""
    from delfin.smiles_converter import contains_metal

    raw = str(reaction or "").strip()
    if not raw:
        raise ValueError("stability_reaction is empty.")
    _validate_reaction_braces(raw)

    if ">>>" in raw:
        left_raw, right_raw = raw.split(">>>", 1)
    elif ">>" in raw:
        left_raw, right_raw = raw.split(">>", 1)
    else:
        raise ValueError("stability_reaction must contain '>>>' (or '>>') between reactants and products.")

    left_terms = _split_reaction_side(left_raw)
    right_terms = _split_reaction_side(right_raw)
    if not left_terms or not right_terms:
        raise ValueError("stability_reaction must define at least one reactant and one product.")

    input_smiles = str(input_smiles or "").strip()
    input_key = _canonicalize_sc_smiles(input_smiles) if input_smiles else ""
    if any("{input}" in raw.lower() for raw in left_terms + right_terms) and not input_smiles:
        raise ValueError("stability_reaction uses {input}, but CONTROL.txt has no SMILES entry.")

    unique_species: Dict[str, ReactionSpeciesSpec] = {}
    species_order: List[str] = []
    # canonical SMILES -> the tokens it was written as, apart by "with options" / "without"
    written_as: Dict[str, Dict[bool, str]] = {}

    def _convert_participants(terms: List[str], side_name: str) -> List[ReactionParticipant]:
        participants: List[ReactionParticipant] = []
        for idx, term in enumerate(terms, start=1):
            coeff, token = _parse_reaction_term(term)
            species_text, spin_options = split_reaction_species_token(token)
            is_input = species_text.lower() == "input"
            if is_input and spin_options.given:
                raise ReactionSpinError(
                    f"Species {{{token}}}: {{input}} takes charge and spin from the main calculation "
                    "(charge=, multiplicity or OCCUPIER of this CONTROL.txt) and carries no options. "
                    "To compute the species in another spin state, write its SMILES out with the option."
                )
            if is_input and not input_smiles:
                raise ValueError("stability_reaction uses {input}, but CONTROL.txt has no SMILES entry.")
            smiles = input_smiles if is_input else _normalize_simple_species_smiles(species_text)
            if not smiles:
                raise ValueError(f"{side_name} term '{term}' resolves to an empty SMILES.")
            _reaction_species_mol(smiles, token=species_text)
            species_has_metal = bool(contains_metal(smiles))
            canonical = _canonicalize_sc_smiles(smiles)
            if input_key and canonical == input_key and not spin_options.given:
                # The main system written out without options is the main
                # calculation, as before.  With options it is computed for itself.
                is_input = True
            if is_input:
                multiplicity, broken_sym, use_occupier, spin_source = None, "", False, SPIN_SOURCE_INPUT
            else:
                multiplicity, broken_sym, use_occupier, spin_source = resolve_reaction_species_spin(
                    token, smiles, spin_options, has_metal=species_has_metal,
                )
            # The options as they were understood, so that two spellings of
            # the same state are one species.
            spin_suffix = ""
            if spin_options.given:
                spin_suffix = "|occ=yes" if use_occupier else (
                    f"|m={multiplicity}" + (f"|bs={broken_sym}" if broken_sym else "")
                )
            species_key = input_key if (is_input and input_key) else f"{canonical}{spin_suffix}"
            if not is_input:
                forms = written_as.setdefault(canonical, {})
                forms.setdefault(bool(spin_suffix), token)
                if len(forms) == 2:
                    raise ReactionSpinError(
                        f"Species {{{forms[False]}}} appears with and without spin options "
                        f"({{{forms[True]}}}). Write the options at every occurrence, so that it is "
                        "clear which state is meant."
                    )
            if species_key not in unique_species:
                label = _make_reaction_species_label(
                    "input" if is_input else f"{species_text}{spin_suffix}",
                    fallback_index=len(unique_species) + 1,
                )
                safe = re.sub(r"[^a-zA-Z0-9_]", "_", label).strip("_") or f"species_{len(unique_species) + 1:02d}"
                folder_name = f"spec_{len(unique_species) + 1:02d}_{safe}"
                unique_species[species_key] = ReactionSpeciesSpec(
                    key=species_key,
                    smiles=smiles,
                    label=label,
                    charge=_species_charge_from_smiles(smiles),
                    has_metal=species_has_metal,
                    folder_name=folder_name,
                    use_input_reference=is_input,
                    source_token=token,
                    multiplicity=multiplicity,
                    broken_sym=broken_sym,
                    use_occupier=use_occupier,
                    spin_source=spin_source,
                    spin_suffix=spin_suffix,
                )
                species_order.append(species_key)
            elif is_input:
                # Written out first and referred to as {input} later: the
                # main calculation's energy is used, so its spin is too.
                known = unique_species[species_key]
                known.use_input_reference = True
                known.multiplicity, known.broken_sym = None, ""
                known.use_occupier, known.spin_source = False, SPIN_SOURCE_INPUT
            participants.append(
                ReactionParticipant(
                    coefficient=coeff,
                    token=token,
                    smiles=smiles,
                    species_key=species_key,
                    label=unique_species[species_key].label,
                    is_input=unique_species[species_key].use_input_reference,
                    spin_suffix=spin_suffix,
                )
            )
        return participants

    reactants = _convert_participants(left_terms, "reactant")
    products = _convert_participants(right_terms, "product")

    def _fmt_side(entries: List[ReactionParticipant]) -> str:
        parts = []
        for item in entries:
            token = "{input}" if item.is_input else f"{{{item.smiles}{item.spin_suffix}}}"
            parts.append(f"{item.coefficient}*{token}")
        return " + ".join(parts)

    return ReactionStabilityAnalysis(
        raw_reaction=raw,
        expanded_reaction=f"{_fmt_side(reactants)} >>> {_fmt_side(products)}",
        reactants=reactants,
        products=products,
        unique_species=[unique_species[key] for key in species_order],
    )


# ---------------------------------------------------------------------------
# 2. Build solvation complex SMILES
# ---------------------------------------------------------------------------

def _donor_first_smiles(solvent_smiles: str, donor_atom: str) -> str:
    """``solvent_smiles`` rewritten to start at its first ``donor_atom``.

    The donor token carries the hydrogen count of the free solvent in brackets
    (``[OH2]``, ``[OH]C``), so the bond to the metal does not change how many
    hydrogens it has.  Without RDKit, or when the donor element is absent
    from the solvent, the SMILES is returned unchanged.
    """
    try:
        from rdkit import Chem
    except Exception:
        return solvent_smiles
    mol = Chem.MolFromSmiles(solvent_smiles)
    if mol is None:
        return solvent_smiles
    donor = next((a for a in mol.GetAtoms()
                  if a.GetSymbol() == str(donor_atom).strip().capitalize()), None)
    if donor is None:
        return solvent_smiles
    if donor.GetTotalNumHs() and donor.GetFormalCharge() == 0:
        donor.SetNumExplicitHs(donor.GetTotalNumHs())
        donor.SetNoImplicit(True)
    rooted = Chem.MolToSmiles(mol, rootedAtAtom=donor.GetIdx(), canonical=False)
    n_h = donor.GetTotalNumHs()
    if not rooted.startswith("[") and (n_h or _metal_bond_adds_hydrogens(rooted, n_h)):
        # An unbracketed donor gets its hydrogens from its valence, and the
        # metal bond counts towards it: water's O would lose one, DMSO's S
        # (valence 2/4/6) would gain one.  The bracket fixes the count.
        symbol = donor.GetSymbol().lower() if donor.GetIsAromatic() else donor.GetSymbol()
        if rooted.startswith(symbol):
            h_token = f"H{n_h}" if n_h > 1 else ("H" if n_h else "")
            rooted = f"[{symbol}{h_token}]" + rooted[len(symbol):]
    return rooted


def _metal_bond_adds_hydrogens(rooted: str, n_h: int) -> bool:
    """True if the first atom of ``rooted``, bonded to a metal, would be read
    with a hydrogen count other than ``n_h``."""
    from rdkit import Chem

    bound = Chem.MolFromSmiles(f"[Cu]({rooted})", sanitize=False)
    if bound is None:
        return False
    bound.UpdatePropertyCache(strict=False)
    return bound.GetAtomWithIdx(1).GetTotalNumHs() != n_h


def build_solvation_complex_smiles(
    metals: List[Tuple[str, int]],
    solvent_smiles: str,
    donor_atom: Optional[str],
    n_solvent: int,
) -> str:
    """Build SMILES for [M(Solv)_n]^x+ solvation complex.

    Example: Cu2+ + 6 DMSO -> [Cu+2](O=S(C)C)(O=S(C)C)(O=S(C)C)(O=S(C)C)(O=S(C)C)(O=S(C)C).
    With no donor (a non-coordinating solvent) or n_solvent 0: the bare ion.
    """
    parts = []
    for symbol, charge in metals:
        if charge > 0:
            charge_str = f"+{charge}" if charge > 1 else "+"
        elif charge < 0:
            charge_str = f"{charge}" if charge < -1 else "-"
        else:
            charge_str = ""
        parts.append(f"[{symbol}{charge_str}]")

    metal_part = "".join(parts)
    if donor_atom is None or n_solvent <= 0:
        # non-coordinating solvent: the bare metal ion
        return metal_part

    # Attach solvent molecules via donor atom: in a branch "(...)" the metal
    # bonds to the branch's FIRST atom, so the solvent is written donor-first
    # with the donor's own hydrogens stated (water -> [OH2], not O, which a
    # metal-bonded reading turns into a hydroxide).
    donor_first = _donor_first_smiles(solvent_smiles, donor_atom)
    # An aromatic donor (pyridine's n) is bonded dative: as a covalent bond
    # the extra bond to the metal leaves the ring without a Kekule structure
    # and RDKit-based converters (QUICK) reject it.
    first = donor_first.lstrip("[")
    bond = "<-" if first[:1].islower() else ""
    solvent_bonds = []
    for _ in range(n_solvent):
        solvent_bonds.append(f"({bond}{donor_first})")

    return metal_part + "".join(solvent_bonds)


# ---------------------------------------------------------------------------
# 3. SMILES → XYZ conversion for sub-jobs
# ---------------------------------------------------------------------------

def _convert_smiles_and_write(
    smiles: str,
    output_dir: Path,
    converter: str = "NORMAL",
    config: Optional[Dict[str, Any]] = None,
) -> Path:
    """Convert SMILES to XYZ and write start.txt in output_dir."""
    from delfin.workflows.pipeline import _run_guppy_for_smiles
    from delfin.smiles_converter import (
        CONSTRUCTOR_BUILDS,
        smiles_to_xyz,
        smiles_to_xyz_quick,
        smiles_to_xyz_with,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    start_path = output_dir / "start.txt"

    if converter == "QUICK":
        xyz_content, error = smiles_to_xyz_quick(smiles)
    elif converter in CONSTRUCTOR_BUILDS:
        # The same external build as CONTROL's smiles_converter (one table).
        xyz_content, error = smiles_to_xyz_with(converter, smiles, config)
    elif converter in ("MANTA", "GUPPY"):
        run_config = dict(config or {})
        _run_guppy_for_smiles(smiles, start_path, run_config)
        xyz_content = start_path.read_text(encoding="utf-8")
        error = None
    else:
        # NORMAL: try full converter, fallback to quick
        xyz_content, error = smiles_to_xyz(smiles)
        if error:
            logger.warning("NORMAL conversion failed for '%s', trying QUICK: %s", smiles, error)
            xyz_content, error = smiles_to_xyz_quick(smiles)

    if error:
        raise ValueError(f"SMILES conversion failed for '{smiles}': {error}")

    start_path.write_text(xyz_content, encoding="utf-8")
    logger.info("[SC] Wrote %s (%d atoms)", start_path, len([l for l in xyz_content.splitlines() if l.strip()]))
    return start_path


# ---------------------------------------------------------------------------
# 4. Preoptimization (xTB / GOAT / CREST)
# ---------------------------------------------------------------------------

def _is_yes_token(value: Any) -> bool:
    return str(value).strip().lower() in {"yes", "true", "1", "on"}


def _normalized_thdy_preopt(config: Dict[str, Any]) -> str:
    preopt = str(config.get("thdy_preopt", config.get("sc_preopt", "no"))).strip().upper()
    return "" if preopt == "NO" else preopt


def _resolve_main_workflow_converter(config: Dict[str, Any]) -> str:
    from delfin.workflows.pipeline import _resolve_smiles_converter

    return _resolve_smiles_converter(config)


def _resolve_main_preopt_steps(config: Dict[str, Any]) -> List[str]:
    steps: List[str] = []
    if _is_yes_token(config.get("XTB_OPT", "no")):
        steps.append("XTB")
    if _is_yes_token(config.get("XTB_GOAT", "no")):
        steps.append("GOAT")
    if _is_yes_token(config.get("CREST", "no")):
        steps.append("CREST")
    return steps


def _run_preopt(workdir: Path, config: Dict[str, Any], preopt: str,
                charge: int, multiplicity: int, solvent: str,
                *, pal_override: Optional[int] = None) -> None:
    """Run preoptimization in workdir using the specified method."""
    if preopt == "no" or not preopt:
        return

    local_config = dict(config)
    local_config["input_file"] = str((workdir / "start.txt").resolve())
    if pal_override is not None:
        local_config["PAL"] = pal_override

    if preopt.upper() == "XTB":
        from delfin.xtb_crest import XTB
        XTB(multiplicity, charge, local_config)

    elif preopt.upper() == "GOAT":
        from delfin.xtb_crest import XTB_GOAT
        XTB_GOAT(multiplicity, charge, local_config)

    elif preopt.upper() == "CREST":
        from delfin.xtb_crest import run_crest_workflow
        run_crest_workflow(
            int(local_config.get("PAL", 1) or 1),
            solvent,
            charge,
            multiplicity,
            input_file=local_config["input_file"],
            crest_dir="CREST",
        )


def _run_preopt_sequence(
    workdir: Path,
    config: Dict[str, Any],
    steps: List[str],
    charge: int,
    multiplicity: int,
    solvent: str,
    *,
    label: str,
    pal_override: Optional[int] = None,
) -> None:
    from delfin.workflows.pipeline import _skip_xtb_goat_after_guppy

    for step in steps:
        if step == "GOAT" and _skip_xtb_goat_after_guppy(config):
            logger.info("[SC] Skipping XTB_GOAT for %s: GUPPY already delivered a GOAT-refined geometry.", label)
            continue
        _run_preopt(
            workdir,
            config,
            step,
            charge,
            multiplicity,
            solvent,
            pal_override=pal_override,
        )


# ---------------------------------------------------------------------------
# 5. ORCA input generation (mirrors read_and_modify_file from xyz_io.py)
# ---------------------------------------------------------------------------

def build_orca_input(
    config: Dict[str, Any],
    coord_file: Path,
    output_file: Path,
    charge: int,
    multiplicity: int,
    found_metals: List[str],
    solvent: str,
    broken_sym: str = "",
    include_freq: bool = True,
) -> None:
    """Generate ORCA input file for a thermodynamics sub-job.

    Uses the same keyword construction as the main DELFIN workflow
    (read_and_modify_file in xyz_io.py) to ensure maximum error cancellation.
    """
    from delfin.utils import resolve_level_of_theory
    from delfin.xyz_io import (
        _build_bang_line,
        _build_freq_block,
        _implicit_token,
        _apply_per_atom_newgto,
        _load_covalent_radii,
        split_qmmm_sections,
    )

    # Read coordinate lines
    with coord_file.open("r") as f:
        coord_lines = [ln for ln in f.readlines() if ln.strip() and ln.strip() != "*"]

    geom_lines, qmmm_range, _ = split_qmmm_sections(coord_lines, coord_file)
    atom_count = len(geom_lines)

    # Resolve level of theory by the policy every other writer uses. Handing
    # main_basisset/metal_basisset in explicitly wrote them next to ZORA/X2C/DKH
    # for a 4d/5d/4f complex (e.g. "ZORA def2-SVP" with def2-TZVP on Ru): def2
    # bases with their ECP under a Hamiltonian, which ORCA 6.1.1 stops on.
    # Without a heavy metal, and under relativity=none, the policy returns
    # the same two bases.
    main, metal, rel_token, aux_jk = resolve_level_of_theory(found_metals, config)
    implicit = _implicit_token(config, solvent)

    # Build ! line
    bang = _build_bang_line(
        config,
        rel_token,
        main,
        aux_jk,
        implicit,
        include_freq=include_freq,
        geom_key="geom_opt",
    )
    if atom_count == 1:
        bang = re.sub(r"\b(?:VeryTightOpt|TightOpt|Opt)\b", "", bang, flags=re.IGNORECASE)
        bang = " ".join(bang.split())

    # Build input
    output_blocks = collect_output_blocks(config, allow=True)
    builder = OrcaInputBuilder(bang)
    builder.add_resources(config.get("maxcore", 6000), config.get("PAL", 1), resolve_maxiter(config))
    builder.add_broken_sym(broken_sym)
    if include_freq:
        builder.add_block(_build_freq_block(config))
    builder.add_blocks(output_blocks)

    lines = builder.lines

    # Geometry block
    lines.append(f"* xyz {charge} {multiplicity}\n")

    # Per-atom NewGTO for metals.  The radii are read the way the rest of the
    # run reads them (xyz_io): with a scale given in CONTROL they are not, and
    # the built-in table decides the first coordination sphere.  Read here and
    # not there, the same atom of the same complex got the metal basis in the
    # run's own jobs and the main basis in this one -- the two tables put the
    # Co-O cutoff at scale 1.3 at 2.50 and 2.26 A, and a stability constant is
    # a difference of energies, so the step lands in it.
    enable_first = str(config.get('first_coordination_sphere_metal_basisset', 'no')).lower() in ('yes', 'true', '1', 'on')
    sphere_scale_raw = str(config.get('first_coordination_sphere_scale', '')).strip()
    radii_all = None
    if enable_first and not sphere_scale_raw:
        radii_all = _load_covalent_radii(config.get("covalent_radii_source", "pyykko2009"))
    geom = _apply_per_atom_newgto(geom_lines, found_metals, metal, config, radii_all)
    lines.extend(geom)
    lines.append("*\n")

    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w") as f:
        f.writelines(lines)
    logger.info("[SC] Wrote ORCA input: %s", output_file)


# ---------------------------------------------------------------------------
# 6. Energy extraction from ORCA .out
# ---------------------------------------------------------------------------

def extract_free_energy(out_path: Path) -> SpeciesEnergy:
    """Extract electronic energy and thermal correction from ORCA output."""
    if not out_path.exists():
        raise FileNotFoundError(f"ORCA output not found: {out_path}")

    text = out_path.read_text(encoding="utf-8", errors="replace")

    # Check for successful termination
    if "ORCA TERMINATED NORMALLY" not in text:
        raise RuntimeError(f"ORCA did not terminate normally: {out_path}")

    # Extract FINAL SINGLE POINT ENERGY
    e_el = None
    for match in re.finditer(r"FINAL SINGLE POINT ENERGY\s+([-+]?\d+\.\d+)", text):
        e_el = float(match.group(1))  # take the last one

    if e_el is None:
        raise ValueError(f"Could not extract electronic energy from {out_path}")

    # Extract thermal free energy correction (from FREQ)
    g_rrho = None
    match = re.search(r"Total thermal Free Energy correction\s+\.{3}\s+([-+]?\d+\.\d+)\s+Eh", text)
    if match:
        g_rrho = float(match.group(1))

    # Also try "Final Gibbs free energy" as alternative (ORCA 6 format)
    if g_rrho is None:
        match = re.search(r"Final Gibbs free energy\s+\.{3}\s+([-+]?\d+\.\d+)\s+Eh", text)
        if match:
            # This is already E_el + G_corr, so compute G_corr
            g_total_direct = float(match.group(1))
            g_rrho = g_total_direct - e_el

    # Fallback: try without ... separator
    if g_rrho is None:
        match = re.search(r"Final Gibbs free energy\s+([-+]?\d+\.\d+)\s+Eh", text)
        if match:
            g_total_direct = float(match.group(1))
            g_rrho = g_total_direct - e_el

    g_total = e_el + g_rrho if g_rrho is not None else None

    return SpeciesEnergy(
        label="",
        folder=str(out_path.parent),
        charge=0,
        multiplicity=1,
        e_el=e_el,
        g_rrho=g_rrho,
        g_total=g_total,
    )


# ---------------------------------------------------------------------------
# 7. Thermodynamic calculation
# ---------------------------------------------------------------------------

def compute_stability_constant(
    analysis: StabilityAnalysis,
    g_complex: SpeciesEnergy,
    g_solv_complex: SpeciesEnergy,
    g_ligands: Dict[str, SpeciesEnergy],  # smiles → energy
    g_solvent: Optional[SpeciesEnergy],
    temperature: float = 298.15,
    logK_exp: Optional[float] = None,
) -> StabilityResult:
    """Compute ΔG and log K from free energies of all species.

    n = analysis.n_displaced = m, every solvent molecule of the reference
    (the complex is computed without solvent; user decision 2026-12-26).
    With a non-coordinating solvent nothing is released (n = 0): the
    solvent molecule is no species of the cycle and ``g_solvent`` may be None.
    """

    # The solvent is a species only when molecules of it are released.
    solvent_species = [g_solvent] if analysis.n_displaced else []
    if analysis.n_displaced and g_solvent is None:
        raise ValueError("The released solvent has no free energy (g_solvent is None).")

    # Check all species have G_total
    all_species = [g_complex, g_solv_complex] + solvent_species + list(g_ligands.values())
    for sp in all_species:
        if sp.g_total is None:
            raise ValueError(
                f"Species '{sp.label}' ({sp.folder}) is missing G_total. "
                "Ensure FREQ was computed for all species."
            )

    n = analysis.n_displaced

    # ΔG = G(complex) + m·G(solvent) - G(solv_complex) - Σ(count_i · G(ligand_i))
    if n:
        delta_g = g_complex.g_total + n * g_solvent.g_total - g_solv_complex.g_total
    else:
        delta_g = g_complex.g_total - g_solv_complex.g_total
    for lig in analysis.unique_ligands:
        count = analysis.ligand_counts[lig.smiles]
        delta_g -= count * g_ligands[lig.smiles].g_total

    # As computed: every species an ideal gas at 1 atm (ORCA's G).
    delta_g_1atm = delta_g
    delta_g_kcal_1atm = delta_g_1atm * HARTREE_TO_KCAL
    log_k_1atm = -delta_g_kcal_1atm / (LN10 * R_KCAL * temperature)

    # Solution standard state: products (complex + m solvent) minus
    # reactants (reference + ligands): dn = m - sum count_i; the m released
    # solvent molecules at the pure-liquid concentration (n_S = m).
    n_ligands = sum(analysis.ligand_counts[lig.smiles] for lig in analysis.unique_ligands)
    correction_kcal = standard_state_correction_kcal(
        temperature, n - n_ligands, _solvent_key_of(analysis), n,
    )
    delta_g_kcal = delta_g_kcal_1atm + correction_kcal
    delta_g = delta_g_kcal / HARTREE_TO_KCAL
    delta_g_kj = delta_g * HARTREE_TO_KJ
    log_k = -delta_g_kcal / (LN10 * R_KCAL * temperature)

    species = [g_complex, g_solv_complex] + solvent_species + [
        g_ligands[lig.smiles] for lig in analysis.unique_ligands
    ]

    return StabilityResult(
        delta_g_hartree=delta_g,
        delta_g_kcal=delta_g_kcal,
        delta_g_kj=delta_g_kj,
        log_k=log_k,
        temperature=temperature,
        species=species,
        analysis=analysis,
        logK_exp=logK_exp,
        standard_state_correction_kcal=correction_kcal,
        delta_g_hartree_1atm=delta_g_1atm,
        delta_g_kcal_1atm=delta_g_kcal_1atm,
        log_k_1atm=log_k_1atm,
    )


def _solvent_key_of(analysis: StabilityAnalysis) -> str:
    """The SOLVENT_DB key of the analysis' solvent (by key, else by SMILES)."""
    if analysis.solvent_key:
        return analysis.solvent_key
    for key, info in SOLVENT_DB.items():
        if info["smiles"] == analysis.solvent_smiles:
            return key
    return ""


# ---------------------------------------------------------------------------
# 8. Report generation
# ---------------------------------------------------------------------------

def _append_standard_state_balance(
    lines: List[str],
    result: Any,
    *,
    species_change: int,
    solvent_key: str,
    solvent_released: int,
    solvent_name: str,
) -> None:
    """The energy balance as computed (1 atm) and the standard-state step."""
    t = result.temperature
    lines.append("  As computed (every species an ideal gas at 1 atm, ORCA's G):")
    lines.append(f"  DeltaG(1 atm) = {result.delta_g_hartree_1atm:+.10f} Eh")
    lines.append(f"                = {result.delta_g_kcal_1atm:+.4f} kcal/mol")
    lines.append("")
    lines.append("  Standard state: 1 mol/L for every solute; released solvent at its")
    lines.append("  pure-liquid concentration [S] (its activity is 1, it is not in K).")
    lines.append(f"    RT ln(RT/p) = {gas_to_solution_kcal(t):+.4f} kcal/mol per species "
                 f"(1 atm -> 1 mol/L, RT/p = {GAS_CONSTANT_L_ATM * t:.2f} L/mol)")
    lines.append(f"    dn          = {species_change:+d} (species of the products minus the reactants)")
    if solvent_released:
        molarity = PURE_SOLVENT_MOLARITY[solvent_key]
        rt_ln_s = R_KCAL * t * math.log(molarity)
        lines.append(f"    RT ln[S]    = {rt_ln_s:+.4f} kcal/mol per {solvent_name} "
                     f"([S] = {molarity:.2f} mol/L), {solvent_released:+d} released")
        lines.append("    Correction  = dn*RT ln(RT/p) + n_S*RT ln[S] "
                     f"= {result.standard_state_correction_kcal:+.4f} kcal/mol")
    else:
        lines.append("    Correction  = dn*RT ln(RT/p) "
                     f"= {result.standard_state_correction_kcal:+.4f} kcal/mol")
    lines.append("")
    lines.append("  DeltaG(1 mol/L) = DeltaG(1 atm) + Correction")
    lines.append(f"                  = {result.delta_g_hartree:+.10f} Eh")
    lines.append(f"                  = {result.delta_g_kcal:+.4f} kcal/mol")
    lines.append(f"                  = {result.delta_g_kj:+.4f} kJ/mol")
    lines.append("")


def _append_result_lines(
    lines: List[str],
    thin: str,
    delta_g_kcal: float,
    log_k: float,
    delta_g_kcal_1atm: float,
    log_k_1atm: float,
    solvent_name: str,
    logK_exp: Optional[float],
    exp_note: str = "",
) -> None:
    """Result block: the standard-state value first, the uncorrected one after."""
    lines.append(thin)
    lines.append("  Result:")
    lines.append(thin)
    lines.append("")
    rows = [
        (f"DeltaG({solvent_name}, 1 mol/L)", f"{delta_g_kcal:+.4f} kcal/mol"),
        ("log K(calc, 1 mol/L)", f"{log_k:.2f}"),
        (f"DeltaG({solvent_name}, 1 atm, uncorrected)", f"{delta_g_kcal_1atm:+.4f} kcal/mol"),
        ("log K(calc, 1 atm, uncorrected)", f"{log_k_1atm:.2f}"),
    ]
    if logK_exp is not None:
        rows.append(("log K(exp)", f"{logK_exp:.2f}{exp_note}"))
        rows.append(("Delta log K (1 mol/L)", f"{log_k - logK_exp:+.2f}"))
    width = max(len(label) for label, _ in rows)
    lines.extend(f"  {label:<{width}} = {value}" for label, value in rows)
    lines.append("")


def write_stability_report(report_path: Path, result: StabilityResult) -> None:
    """Write STABILITY.txt report."""
    a = result.analysis
    lines = []

    sep = "=" * 70
    thin = "-" * 70

    lines.append(sep)
    lines.append("                DELFIN Thermodynamics Report")
    lines.append(sep)
    lines.append("")
    lines.append(f"  Complex SMILES:    {a.complex_smiles}")
    def _fmt_charge(chg: int) -> str:
        if chg == 0:
            return ""
        return f"{abs(chg)}+" if chg > 0 else f"{abs(chg)}-"

    metal_str = ", ".join(f"{sym}({_fmt_charge(chg)})" if chg else sym for sym, chg in a.metals)
    lines.append(f"  Metal:             {metal_str}")
    lines.append(f"  Solvent:           {a.solvent_name}  (SMILES: {a.solvent_smiles}, donor: {a.solvent_donor})")
    if a.solvent_coordinating:
        lines.append(f"  Explicit Solvent:  {a.n_explicit_solvent}")
    else:
        lines.append(f"  Explicit Solvent:  none. {a.solvent_name} is non-coordinating: no solvent molecule binds the metal;")
        lines.append("                     the reference is the bare metal ion, solvated by the implicit model only.")
    lines.append(f"  Temperature:       {result.temperature:.2f} K")
    lines.append("")

    # Reaction equation
    lines.append(sep)
    lines.append("  Thermodynamic Cycle (Born-Haber):")
    lines.append(sep)
    lines.append("")
    lines.append("               DeltaG_gas")
    lines.append("  Reactants --------------------------------> Products")
    lines.append("      |                                          |")
    lines.append("      | DeltaG_solv(react)          DeltaG_solv(prod)")
    lines.append("      v                                          v")
    lines.append("  Reactants(solv) --------------------> Products(solv)")
    lines.append(f"                      DeltaG({a.solvent_name})")
    lines.append("")

    # Build reaction string: the balanced equation that is computed.  The
    # complex is computed without solvent, so every one of the m solvent
    # molecules of the reference is released (user decision 2026-12-26).
    def _sup(chg: int) -> str:
        return f"^{_fmt_charge(chg)}" if chg else ""

    m_ref = f"[M(Solv)_{a.n_explicit_solvent}]" if a.solvent_coordinating else "[M]"
    reactants = f"{m_ref}{_sup(a.metal_charge)}"
    for lig in a.unique_ligands:
        count = a.ligand_counts[lig.smiles]
        charge_str = f"^{lig.charge}" if lig.charge != 0 else ""
        count_str = f"{count} " if count > 1 else ""
        reactants += f" + {count_str}{lig.label}{charge_str}"

    complex_charge = a.metal_charge + sum(lig.charge * a.ligand_counts[lig.smiles] for lig in a.unique_ligands)
    products = f"[Complex]{_sup(complex_charge)}"
    if a.n_displaced > 0:
        products += f" + {a.n_displaced} Solv"

    lines.append(f"  {reactants}")
    lines.append(f"    --> {products}")
    if a.solvent_coordinating:
        lines.append(f"  M = {metal_str}, Solv = {a.solvent_name} (bound through {a.solvent_donor}); [Complex] is")
        lines.append(f"  computed without solvent, so all {a.n_displaced} solvent molecules of the reference are released.")
    lines.append("")

    # Species details
    lines.append(sep)
    lines.append("  Species Details:")
    lines.append(sep)
    lines.append("")

    for sp in result.species:
        lines.append(f"  {sp.label}")
        lines.append(f"    Folder:       {sp.folder}")
        lines.append(f"    Charge:       {sp.charge:+d}")
        lines.append(f"    Multiplicity: {sp.multiplicity}")
        if sp.occupier_mult is not None:
            bs_str = sp.occupier_bs or "none"
            lines.append(f"    OCCUPIER:     Mult = {sp.occupier_mult}, BS = {bs_str}, Idx = {sp.occupier_idx}")
        lines.append(f"    E(el):        {sp.e_el:.10f} Eh" if sp.e_el is not None else "    E(el):        N/A")
        lines.append(f"    G(RRHO):      {sp.g_rrho:+.10f} Eh" if sp.g_rrho is not None else "    G(RRHO):      N/A")
        lines.append(f"    G(total):     {sp.g_total:.10f} Eh" if sp.g_total is not None else "    G(total):     N/A")
        lines.append("")

    # Energy balance
    lines.append(sep)
    lines.append("  Energy Balance:")
    lines.append(sep)
    lines.append("")

    # Build formula
    terms_plus = [f"G(complex)"]
    if a.n_displaced > 0:
        terms_plus.append(f"{a.n_displaced}*G({a.solvent_name})")
    terms_minus = [f"G({m_ref})"]
    for lig in a.unique_ligands:
        count = a.ligand_counts[lig.smiles]
        if count > 1:
            terms_minus.append(f"{count}*G({lig.label})")
        else:
            terms_minus.append(f"G({lig.label})")

    lines.append(f"  DeltaG = {' + '.join(terms_plus)} - {' - '.join(terms_minus)}")
    lines.append("")
    n_ligands = sum(a.ligand_counts[lig.smiles] for lig in a.unique_ligands)
    _append_standard_state_balance(
        lines, result, species_change=a.n_displaced - n_ligands,
        solvent_key=_solvent_key_of(a), solvent_released=a.n_displaced,
        solvent_name=a.solvent_name,
    )
    _append_result_lines(lines, thin, result.delta_g_kcal, result.log_k,
                         result.delta_g_kcal_1atm, result.log_k_1atm,
                         a.solvent_name, result.logK_exp, "  (from CONTROL.txt)")
    lines.append(sep)

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("[SC] Report written: %s", report_path)


# ---------------------------------------------------------------------------
# 9. Main phase function
# ---------------------------------------------------------------------------

def run_stability_constant_phase(ctx: "PipelineContext") -> bool:
    """Execute the thermodynamics calculation phase.

    This is called from cli.py after all other phases complete.
    """
    from delfin.global_scheduler import GlobalOrcaScheduler

    config = ctx.config
    if str(config.get("stability_constant", "no")).strip().lower() != "yes":
        return True
    mode = _sc_mode(config)

    logger.info("=" * 60)
    logger.info("  Thermodynamics Phase (%s)", mode)
    logger.info("=" * 60)

    smiles = str(config.get("SMILES", "")).strip()
    if not smiles and mode == "auto":
        logger.error("[SC] No SMILES found in CONTROL.txt")
        return False

    solvent = str(config.get("solvent", "")).strip()
    if not solvent:
        logger.error("[SC] No solvent specified in CONTROL.txt")
        return False

    try:
        if mode == "reaction":
            plan = build_stability_reaction_plan(ctx)
        else:
            initial_out = _find_initial_output(ctx.control_file_path.parent.resolve(), config)
            if initial_out is None:
                logger.error("[SC] Cannot find initial.out — ensure calc_initial=yes")
                return False
            logger.info("[SC] Using complex energy from: %s", initial_out)
            plan = build_stability_constant_plan(ctx, resolved_initial_out=initial_out)
    except (ValueError, RuntimeError) as exc:
        logger.error("[SC] Analysis failed: %s", exc)
        return False

    scheduler = GlobalOrcaScheduler(config, label="stability_constant")
    scheduler.add_jobs(plan.jobs)
    result = scheduler.run()

    if "sc_postprocess" in result.completed:
        logger.info("[SC] Stability constant calculation completed successfully")
        return True

    # Log failures
    for job_id, reason in result.failed.items():
        logger.error("[SC] Job %s failed: %s", job_id, reason)
    for job_id, deps in result.skipped.items():
        logger.warning("[SC] Job %s skipped (missing: %s)", job_id, ", ".join(deps))
    return False


def build_stability_constant_plan(
    ctx: "PipelineContext",
    *,
    initial_completion_dependency: Optional[str] = None,
    resolved_initial_out: Optional[Path] = None,
) -> StabilityWorkflowPlan:
    from delfin.parallel_classic_manually import WorkflowJob

    config = ctx.config
    smiles = str(config.get("SMILES", "")).strip()
    if not smiles:
        raise ValueError("No SMILES found in CONTROL.txt")

    solvent = str(config.get("solvent", "")).strip()
    if not solvent:
        raise ValueError("No solvent specified in CONTROL.txt")

    n_explicit = int(str(config.get("n_explicit_solvent", 6)).strip())
    temperature = float(str(config.get("temperature", "298.15")).strip())
    logK_exp_raw = str(config.get("logK_exp", "")).strip()
    logK_exp = float(logK_exp_raw) if logK_exp_raw else None
    sc_converter = str(config.get("thdy_smiles_converter", config.get("sc_smiles_converter", "NORMAL"))).strip().upper()
    sc_preopt = _normalized_thdy_preopt(config)
    solv_converter = _resolve_main_workflow_converter(config)
    solv_preopt_steps = _resolve_main_preopt_steps(config)

    original_cwd = ctx.control_file_path.parent.resolve()
    sc_dir = original_cwd / THERMODYNAMICS_DIRNAME
    sc_dir.mkdir(parents=True, exist_ok=True)

    logger.info("[SC] Analyzing complex SMILES: %s", smiles)
    analysis = analyze_complex(smiles, solvent, n_explicit)
    blocker = bare_ion_reference_blocker(analysis)
    if blocker:
        raise ValueError(blocker)
    logger.info("[SC] Metal: %s", analysis.metals)
    logger.info("[SC] Ligands: %s", [(l.label, l.charge, l.denticity) for l in analysis.ligands])
    logger.info("[SC] Unique ligands: %d", len(analysis.unique_ligands))
    logger.info("[SC] Solv complex SMILES: %s", analysis.solv_complex_smiles)
    logger.info("[SC] Released solvent: %d (all of the reference)", analysis.n_displaced)
    logger.info(
        "[SC] Solv complex workflow mirrors main system: smiles_converter=%s, preopt=%s",
        solv_converter,
        " + ".join(solv_preopt_steps) if solv_preopt_steps else "none",
    )

    total_cores = max(1, int(str(config.get("PAL", 1)).strip()))
    cwd_lock = GLOBAL_CWD_LOCK  # single process-wide CWD guard (see common.paths)
    jobs: List[WorkflowJob] = []
    recalc_enabled = str(os.environ.get("DELFIN_RECALC", "0")).strip().lower() in {"1", "true", "yes", "on", "y"}

    def _precomplete_orca(inp_path: Path, out_path: Path) -> bool:
        if not recalc_enabled:
            return False
        try:
            from delfin import smart_recalc

            return smart_recalc.can_precomplete(inp_path, out_path)
        except Exception:
            logger.debug("[SC] precomplete check failed for %s / %s", inp_path, out_path, exc_info=True)
            return False

    solv_dir = sc_dir / "solv_complex"
    stale = stale_reference_folder_blocker(solv_dir, analysis)
    if stale:
        raise ValueError(stale)
    # n_explicit is the CONTROL value; a non-coordinating solvent has none.
    reference_label = ("[M]" if _is_bare_ion_reference(analysis)
                       else f"[M(Solv)_{n_explicit}]")

    def _work_solv_occupier(cores: int) -> None:
        local_config = dict(config)
        _run_solv_complex_occupier(
            solv_dir=solv_dir,
            analysis=analysis,
            config=local_config,
            converter=solv_converter,
            preopt_steps=solv_preopt_steps,
            solvent=solvent,
            cores=cores,
            cwd_lock=cwd_lock,
        )

    jobs.append(WorkflowJob(
        job_id="sc_solv_occ",
        work=_work_solv_occupier,
        description=f"SC: OCCUPIER for {reference_label}",
        dependencies=set(),
        cores_min=max(1, min(total_cores, 2)),
        cores_optimal=max(2, min(total_cores, total_cores // 2)),
        cores_max=total_cores,
        working_dir=solv_dir,
        precomplete_check=lambda _dir=solv_dir: recalc_enabled and (_dir / "solv_OCCUPIER" / "OCCUPIER.txt").exists(),
    ))

    def _work_solv_freq(cores: int) -> None:
        _run_solv_complex_freq(
            solv_dir=solv_dir,
            analysis=analysis,
            config=config,
            solvent=solvent,
            cores=cores,
            cwd_lock=cwd_lock,
        )

    jobs.append(WorkflowJob(
        job_id="sc_solv_freq",
        work=_work_solv_freq,
        description=f"SC: OPT+FREQ {reference_label}",
        dependencies={"sc_solv_occ"},
        cores_min=max(1, min(total_cores, 2)),
        cores_optimal=total_cores,
        cores_max=total_cores,
        working_dir=solv_dir,
        precomplete_check=lambda _dir=solv_dir: _precomplete_orca(_dir / "solv_complex.inp", _dir / "solv_complex.out"),
    ))

    for i, lig in enumerate(analysis.unique_ligands):
        safe_label = re.sub(r"[^a-zA-Z0-9_]", "", lig.label) or f"L{i + 1}"
        lig_dir = sc_dir / f"ligand_{i + 1}_{safe_label}"

        def _work_ligand(cores: int, _lig=lig, _dir=lig_dir) -> None:
            _run_closed_shell_species(
                workdir=_dir,
                smiles=_lig.smiles,
                charge=_lig.charge,
                label=f"Ligand {_lig.label}",
                config=config,
                sc_converter=sc_converter,
                sc_preopt=sc_preopt,
                solvent=solvent,
                cores=cores,
                cwd_lock=cwd_lock,
            )

        jobs.append(WorkflowJob(
            job_id=f"sc_ligand_{i + 1}",
            work=_work_ligand,
            description=f"SC: OPT+FREQ ligand {lig.label}",
            dependencies=set(),
            cores_min=max(1, min(total_cores, 2)),
            cores_optimal=max(2, total_cores // 2),
            cores_max=total_cores,
            working_dir=lig_dir,
            precomplete_check=lambda _dir=lig_dir: _precomplete_orca(_dir / "calc.inp", _dir / "calc.out"),
        ))

    solvent_label = re.sub(r"[^a-zA-Z0-9_]", "", analysis.solvent_name) or "solvent"
    solvent_dir = sc_dir / f"solvent_{solvent_label}"

    def _work_solvent(cores: int) -> None:
        _run_closed_shell_species(
            workdir=solvent_dir,
            smiles=analysis.solvent_smiles,
            charge=0,
            label=f"Solvent {analysis.solvent_name}",
            config=config,
            sc_converter=sc_converter,
            sc_preopt=sc_preopt,
            solvent=solvent,
            cores=cores,
            cwd_lock=cwd_lock,
        )

    # The solvent molecule is a species of the cycle only when some of it is
    # displaced; a non-coordinating solvent (bare-ion reference) has none.
    if analysis.n_displaced:
        jobs.append(WorkflowJob(
            job_id="sc_solvent",
            work=_work_solvent,
            description=f"SC: OPT+FREQ solvent {analysis.solvent_name}",
            dependencies=set(),
            cores_min=1,
            cores_optimal=max(2, total_cores // 4),
            cores_max=total_cores,
            working_dir=solvent_dir,
            precomplete_check=lambda _dir=solvent_dir: _precomplete_orca(_dir / "calc.inp", _dir / "calc.out"),
        ))

    all_dep_ids = {"sc_solv_freq"} | {f"sc_ligand_{i + 1}" for i in range(len(analysis.unique_ligands))}
    if analysis.n_displaced:
        all_dep_ids.add("sc_solvent")
    if initial_completion_dependency:
        all_dep_ids.add(initial_completion_dependency)

    def _work_postprocess(cores: int) -> None:
        _run_postprocessing(
            sc_dir=sc_dir,
            initial_out=resolved_initial_out,
            analysis=analysis,
            config=config,
            temperature=temperature,
            logK_exp=logK_exp,
        )

    jobs.append(WorkflowJob(
        job_id="sc_postprocess",
        work=_work_postprocess,
        description="Thermodynamics: Compute DeltaG and log K",
        dependencies=all_dep_ids,
        cores_min=1,
        cores_optimal=1,
        cores_max=1,
        inline=True,
        working_dir=sc_dir,
    ))

    return StabilityWorkflowPlan(
        analysis=analysis,
        sc_dir=sc_dir,
        jobs=jobs,
    )


def build_stability_reaction_plan(
    ctx: "PipelineContext",
    *,
    initial_completion_dependency: Optional[str] = None,
    resolved_initial_out: Optional[Path] = None,
) -> ReactionStabilityWorkflowPlan:
    from delfin.parallel_classic_manually import WorkflowJob

    config = ctx.config
    reaction = str(config.get("stability_reaction", "")).strip()
    if not reaction or is_stability_reaction_template(reaction):
        raise ValueError("stability_constant_mode=reaction requires stability_reaction=...")

    input_smiles = str(config.get("SMILES", "")).strip()
    solvent = str(config.get("solvent", "")).strip()
    if not solvent:
        raise ValueError("No solvent specified in CONTROL.txt")

    temperature = float(str(config.get("temperature", "298.15")).strip())
    logK_exp_raw = str(config.get("logK_exp", "")).strip()
    logK_exp = float(logK_exp_raw) if logK_exp_raw else None
    sc_converter = str(config.get("thdy_smiles_converter", config.get("sc_smiles_converter", "NORMAL"))).strip().upper()
    sc_preopt = _normalized_thdy_preopt(config)
    total_cores = max(1, int(str(config.get("PAL", 1)).strip()))
    recalc_enabled = str(os.environ.get("DELFIN_RECALC", "0")).strip().lower() in {"1", "true", "yes", "on", "y"}
    cwd_lock = GLOBAL_CWD_LOCK  # single process-wide CWD guard (see common.paths)

    original_cwd = ctx.control_file_path.parent.resolve()
    sc_dir = original_cwd / THERMODYNAMICS_DIRNAME
    sc_dir.mkdir(parents=True, exist_ok=True)
    (sc_dir / "REACTION_MODE.txt").write_text(
        "stability_constant_mode=reaction\n",
        encoding="utf-8",
    )

    analysis = parse_stability_reaction(reaction, input_smiles=input_smiles)
    needs_input_reference = any(spec.use_input_reference for spec in analysis.unique_species)
    if needs_input_reference and resolved_initial_out is None:
        resolved_initial_out = _find_initial_output(original_cwd, config)
    if needs_input_reference and resolved_initial_out is None:
        if initial_completion_dependency:
            logger.info(
                "[SC] Deferring {input} energy resolution until dependency '%s' completes.",
                initial_completion_dependency,
            )
        else:
            raise ValueError(
                "stability_reaction references {input} (or the main-system SMILES), but no initial.out was found."
            )

    logger.info("[SC] Reaction mode: %s", analysis.expanded_reaction)

    def _precomplete_orca(inp_path: Path, out_path: Path) -> bool:
        if not recalc_enabled:
            return False
        try:
            from delfin import smart_recalc

            return smart_recalc.can_precomplete(inp_path, out_path)
        except Exception:
            logger.debug("[SC] reaction precomplete check failed for %s / %s", inp_path, out_path, exc_info=True)
            return False

    jobs: List[WorkflowJob] = []
    postprocess_dependencies: Set[str] = set()
    if needs_input_reference and initial_completion_dependency:
        postprocess_dependencies.add(initial_completion_dependency)

    for spec in analysis.unique_species:
        if spec.use_input_reference:
            logger.info("[SC] Reusing main-system energy for reaction species '%s'", spec.label)
            continue

        workdir = sc_dir / spec.folder_name
        job_id = f"sc_rxn_{spec.folder_name}"
        postprocess_dependencies.add(job_id)

        if spec.use_occupier:
            # The pre-optimisation before OCCUPIER runs on a first guess.  With
            # a metal that guess stays the singlet it was; a species without a
            # metal sent to OCCUPIER may be a radical, and then the lowest
            # multiplicity its electron count allows is the only one that runs.
            occ_extra: Dict[str, Any] = {}
            if not spec.has_metal:
                n_electrons = _reaction_species_electron_count(spec.smiles)
                if n_electrons is not None and n_electrons % 2 == 1:
                    occ_extra["preopt_multiplicity"] = 2

            def _work_metal(cores: int, _spec=spec, _dir=workdir, _extra=occ_extra) -> None:
                _run_metal_reaction_species(
                    workdir=_dir,
                    smiles=_spec.smiles,
                    charge=_spec.charge,
                    label=_spec.label,
                    config=config,
                    sc_converter=sc_converter,
                    sc_preopt=sc_preopt,
                    solvent=solvent,
                    cores=cores,
                    cwd_lock=cwd_lock,
                    **_extra,
                )

            jobs.append(WorkflowJob(
                job_id=job_id,
                work=_work_metal,
                description=(
                    f"SC reaction: metal species {_spec_label_for_desc(spec)}"
                    if spec.has_metal
                    else f"SC reaction: OCCUPIER species {_spec_label_for_desc(spec)}"
                ),
                dependencies=set(),
                cores_min=max(1, min(total_cores, 2)),
                cores_optimal=max(2, min(total_cores, total_cores // 2)),
                cores_max=total_cores,
                working_dir=workdir,
                precomplete_check=lambda _dir=workdir: _precomplete_orca(_dir / "calc.inp", _dir / "calc.out"),
            ))
        else:
            def _work_closed(cores: int, _spec=spec, _dir=workdir) -> None:
                _run_closed_shell_species(
                    workdir=_dir,
                    smiles=_spec.smiles,
                    charge=_spec.charge,
                    label=_spec.label,
                    config=config,
                    sc_converter=sc_converter,
                    sc_preopt=sc_preopt,
                    solvent=solvent,
                    cores=cores,
                    cwd_lock=cwd_lock,
                    multiplicity=_spec.multiplicity or 1,
                    broken_sym=_spec.broken_sym,
                )

            jobs.append(WorkflowJob(
                job_id=job_id,
                work=_work_closed,
                description=f"SC reaction: species {_spec_label_for_desc(spec)}",
                dependencies=set(),
                cores_min=1,
                cores_optimal=max(2, total_cores // 3),
                cores_max=total_cores,
                working_dir=workdir,
                precomplete_check=lambda _dir=workdir: _precomplete_orca(_dir / "calc.inp", _dir / "calc.out"),
            ))

    def _work_postprocess(_cores: int) -> None:
        _run_reaction_postprocessing(
            sc_dir=sc_dir,
            analysis=analysis,
            config=config,
            temperature=temperature,
            logK_exp=logK_exp,
            initial_out=resolved_initial_out,
        )

    jobs.append(WorkflowJob(
        job_id="sc_postprocess",
        work=_work_postprocess,
        description="Thermodynamics reaction: Compute DeltaG and log K",
        dependencies=postprocess_dependencies,
        cores_min=1,
        cores_optimal=1,
        cores_max=1,
        inline=True,
        working_dir=sc_dir,
    ))

    return ReactionStabilityWorkflowPlan(
        analysis=analysis,
        sc_dir=sc_dir,
        jobs=jobs,
    )


# ---------------------------------------------------------------------------
# Internal worker functions
# ---------------------------------------------------------------------------

def _find_initial_output(cwd: Path, config: Dict[str, Any]) -> Optional[Path]:
    """Locate the initial.out file from the main DELFIN workflow.

    Priority: initial.out in main dir (has FREQ from final calculation),
    then fallback to initial_OCCUPIER/ outputs (which may lack FREQ).
    """
    # Prefer initial.out in main directory — this is the final calculation
    # with OCCUPIER-determined multiplicity and (if enabled) FREQ.
    candidates = [cwd / "initial.out"]

    method = str(config.get("method", "OCCUPIER")).strip()
    if method == "OCCUPIER":
        # Fallback: check initial_OCCUPIER/ for outputs
        occ_dir = cwd / "initial_OCCUPIER"
        candidates.append(occ_dir / "initial.out")
        candidates.append(occ_dir / "OCCUPIER_initial.out")
        if occ_dir.is_dir():
            for f in sorted(occ_dir.glob("*.out")):
                text = f.read_text(encoding="utf-8", errors="replace")
                if "ORCA TERMINATED NORMALLY" in text:
                    candidates.append(f)
                    break

    for c in candidates:
        if c.exists():
            try:
                text = c.read_text(encoding="utf-8", errors="replace")
                if "ORCA TERMINATED NORMALLY" in text:
                    return c
            except Exception:
                continue
    return None


def bare_ion_reference_blocker(analysis: StabilityAnalysis) -> Optional[str]:
    """Why the reference of a non-coordinating solvent cannot be computed, or None.

    That reference is the bare metal ion, one atom.  OCCUPIER computes its
    spin states as single points (an atom has no geometry; user decision
    2026-12-26, delfin.occupier.occupier_geometry_keywords), so one ion is
    fine.  With several metals the bare ions are separate species, not one
    molecule: written as one SMILES they would be bonded to each other, which
    is no reference.  That case is refused.
    """
    if analysis.solvent_coordinating or len(analysis.metals) == 1:
        return None
    ions = ", ".join(sym for sym, _ in analysis.metals)
    return (
        f"{analysis.solvent_name} is non-coordinating: the reference would be the "
        f"bare metal ions ({ions}) with implicit solvation only. Several separate "
        "ions are no single reference species, so this stability constant is not "
        "computed."
    )


def _is_bare_ion_reference(analysis: StabilityAnalysis) -> bool:
    """True when the reference is one bare metal ion (non-coordinating solvent)."""
    return not analysis.solvent_coordinating and len(analysis.metals) == 1


def _write_bare_ion_start(solv_dir: Path, analysis: StabilityAnalysis) -> Path:
    """start.txt of the bare ion: the metal at the origin.  One atom has no
    geometry to build or pre-optimise, so no SMILES converter and no xTB."""
    symbol = analysis.metals[0][0]
    start_path = solv_dir / "start.txt"
    start_path.write_text(f"{symbol}   0.000000   0.000000   0.000000\n", encoding="utf-8")
    logger.info("[SC] Bare ion reference: wrote %s (%s, 1 atom)", start_path, symbol)
    return start_path


def _elements_of_start(start_path: Path) -> Counter:
    """Element counts (H included) of the coordinate lines of a start.txt."""
    counts: Counter = Counter()
    for line in start_path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            [float(x) for x in parts[1:4]]
        except ValueError:
            continue
        counts[parts[0].capitalize()] += 1
    return counts


def _elements_of_smiles(smiles: str) -> Optional[Counter]:
    """Element counts of a reference SMILES, every H it states included."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    mol.UpdatePropertyCache(strict=False)
    return +_count_atoms_in_mol(mol)


def stale_reference_folder_blocker(solv_dir: Path, analysis: StabilityAnalysis) -> Optional[str]:
    """Why ``solv_dir`` cannot hold this run's reference species, or None.

    The reference of every run lives in thermodynamics/solv_complex.  An
    earlier run with another solvent, another n_explicit_solvent, the other
    kind of reference ([M(Solv)_m] against the bare ion), or another build of
    the same formula (main wrote [Cu(OH)6] for [Cu(H2O)6]2+: 6 H instead of
    12, another electron count) left its start.txt, OCCUPIER folder and FREQ
    job there; none of it may be reused.  The reference SMILES states every
    H, and the converters write exactly those atoms (checked for QUICK and
    NORMAL), so a start.txt with other element counts, H included, means
    another species.
    """
    start_path = Path(solv_dir) / "start.txt"
    if not start_path.exists():
        return None
    expected = _elements_of_smiles(analysis.solv_complex_smiles)
    if expected is None:
        return None
    found = +_elements_of_start(start_path)
    if found == expected:
        return None

    def _formula(counts: Counter) -> str:
        # Hill order: C, H, then the other elements alphabetically
        order = [el for el in ("C", "H") if el in counts] + sorted(el for el in counts if el not in ("C", "H"))
        return "".join(f"{el}{counts[el] if counts[el] > 1 else ''}" for el in order) or "nothing"

    reference = ("the bare " + analysis.metals[0][0] + " ion" if _is_bare_ion_reference(analysis)
                 else f"[M(Solv)_{analysis.n_explicit_solvent}] = {analysis.solv_complex_smiles}")
    return (
        f"{start_path} holds another species ({_formula(found)}), left by an earlier run; "
        f"the reference here is {reference} ({_formula(expected)}). Delete or rename "
        f"{Path(solv_dir)} and run again, so no result of the other species is reused."
    )


def _run_solv_complex_occupier(
    solv_dir: Path,
    analysis: StabilityAnalysis,
    config: Dict[str, Any],
    converter: str,
    preopt_steps: List[str],
    solvent: str,
    cores: int,
    cwd_lock: threading.RLock,
) -> None:
    """Set up solvation complex folder and run OCCUPIER (like initial_OCCUPIER)."""
    from delfin.occupier import run_OCCUPIER

    blocker = bare_ion_reference_blocker(analysis)
    if blocker:
        raise RuntimeError(blocker)
    stale = stale_reference_folder_blocker(solv_dir, analysis)
    if stale:
        raise RuntimeError(stale)

    solv_dir.mkdir(parents=True, exist_ok=True)
    occ_dir = solv_dir / "solv_OCCUPIER"
    occ_dir.mkdir(parents=True, exist_ok=True)

    bare_ion = _is_bare_ion_reference(analysis)

    # Step 1: SMILES → XYZ
    start_path = solv_dir / "start.txt"
    if not start_path.exists():
        if bare_ion:
            _write_bare_ion_start(solv_dir, analysis)
        else:
            _convert_smiles_and_write(
                analysis.solv_complex_smiles, solv_dir, converter=converter, config=config,
            )

    # Step 2: Mirror the main-system preopt sequence before OCCUPIER
    # (nothing to pre-optimise for a single atom).
    if preopt_steps and not bare_ion:
        mult_guess = 1  # initial guess, OCCUPIER will determine the right one
        _run_preopt_sequence(
            solv_dir,
            config,
            preopt_steps,
            analysis.metal_charge,
            mult_guess,
            solvent,
            label="solvation complex",
            pal_override=cores,
        )

    # Step 3: Prepare OCCUPIER folder (similar to prepare_occ_folder_only_setup)
    # Copy start.txt → input.xyz in OCCUPIER folder
    input_xyz = occ_dir / "input.xyz"
    coord_text = (solv_dir / "start.txt").read_text(encoding="utf-8")
    coord_lines = [l for l in coord_text.splitlines() if l.strip()]
    n_atoms = len(coord_lines)
    with input_xyz.open("w", encoding="utf-8") as f:
        f.write(f"{n_atoms}\n\n")
        f.write("\n".join(coord_lines) + "\n")

    # Copy input.xyz to input0.xyz (backup)
    shutil.copy(input_xyz, occ_dir / "input0.xyz")

    # Create CONTROL.txt for OCCUPIER folder with solv complex charge
    _write_occupier_control(occ_dir, config, charge=analysis.metal_charge, pal=cores)

    # Step 4: Run OCCUPIER (pushd serializes on the global CWD guard;
    # work_dir anchors run_OCCUPIER's CONTROL writes to an absolute path)
    with pushd(occ_dir):
        logger.info("[SC] Running OCCUPIER in %s", occ_dir)
        run_OCCUPIER(work_dir=occ_dir)

    logger.info("[SC] OCCUPIER completed for solvation complex")


def _write_occupier_control(
    occ_dir: Path,
    config: Dict[str, Any],
    charge: int,
    *,
    pal: Optional[int] = None,
) -> None:
    """Write a CONTROL.txt for an OCCUPIER sub-folder, inheriting main settings."""
    # Prefer the original run directory over the process cwd.
    parent_control: Optional[Path] = None
    for p in [occ_dir.parent.parent.parent, occ_dir.parent.parent, occ_dir.parent, Path.cwd()]:
        candidate = p / "CONTROL.txt"
        if candidate.exists():
            parent_control = candidate
            break

    if parent_control is not None:
        shutil.copy(parent_control, occ_dir / "CONTROL.txt")
    else:
        raise FileNotFoundError("Cannot find parent CONTROL.txt for OCCUPIER setup")

    # Update charge and input_file in the copy
    control_path = occ_dir / "CONTROL.txt"
    text = control_path.read_text(encoding="utf-8")
    text = re.sub(r"charge=[+-]?\d+", f"charge={charge}", text)
    text = re.sub(r"input_file=\S+", "input_file=input.xyz", text)
    if pal is not None:
        pal_value = max(1, int(pal))
        if re.search(r"^PAL=.*$", text, flags=re.MULTILINE):
            text = re.sub(r"^PAL=.*$", f"PAL={pal_value}", text, flags=re.MULTILINE)
        else:
            text = text.rstrip() + f"\nPAL={pal_value}\n"
    if re.search(r"^maxcore=.*$", text, flags=re.MULTILINE):
        text = re.sub(r"^maxcore=.*$", f"maxcore={config.get('maxcore', 6000)}", text, flags=re.MULTILINE)
    else:
        text = text.rstrip() + f"\nmaxcore={config.get('maxcore', 6000)}\n"
    control_path.write_text(text, encoding="utf-8")


def _run_solv_complex_freq(
    solv_dir: Path,
    analysis: StabilityAnalysis,
    config: Dict[str, Any],
    solvent: str,
    cores: int,
    cwd_lock: threading.RLock,
) -> None:
    """Run OPT+FREQ for solvation complex using OCCUPIER-determined multiplicity."""
    from delfin.copy_helpers import read_occupier_file
    from delfin.orca import run_orca
    from delfin.utils import search_transition_metals
    from delfin import smart_recalc

    occ_dir = solv_dir / "solv_OCCUPIER"

    # Read OCCUPIER result
    mult, broken_sym, preferred_idx, gbw_path = read_occupier_file(
        str(occ_dir), "OCCUPIER.txt",
        multiplicity=1, broken_sym="",
        min_fspe_index=None,
        config=config,
    )

    if mult is None:
        raise RuntimeError(f"Could not read OCCUPIER results from {occ_dir / 'OCCUPIER.txt'}")

    logger.info("[SC] Solvation complex OCCUPIER result: mult=%d, BS='%s', idx=%s", mult, broken_sym, preferred_idx)

    # Find coordinate file (OCCUPIER may have produced optimized geometry)
    coord_file = solv_dir / f"input_solv_OCCUPIER.xyz"
    if not coord_file.exists():
        coord_file = solv_dir / "start.txt"
    if not coord_file.exists():
        coord_file = occ_dir / f"input{preferred_idx}.xyz" if preferred_idx else occ_dir / "input.xyz"

    # For start.txt format (no header), use directly; for .xyz format, strip header
    if coord_file.suffix == ".xyz":
        lines = coord_file.read_text(encoding="utf-8").splitlines()
        # Strip XYZ header (natoms + comment line)
        coord_lines = [l for l in lines[2:] if l.strip()]
        coord_path = solv_dir / "solv_complex_coords.txt"
        coord_path.write_text("\n".join(coord_lines) + "\n", encoding="utf-8")
    else:
        coord_path = coord_file

    # Detect metals in coordinate file
    try:
        metals = search_transition_metals(str(coord_path))
    except Exception:
        metals = [sym for sym, _ in analysis.metals]

    # Build ORCA input
    inp_path = solv_dir / "solv_complex.inp"
    out_path = solv_dir / "solv_complex.out"

    if smart_recalc.should_skip(inp_path, out_path):
        logger.info("[SC] Skipping solv_complex OPT+FREQ (recalc, inputs unchanged)")
        return

    # Override PAL with allocated cores
    sc_config = dict(config)
    sc_config["PAL"] = cores

    build_orca_input(
        config=sc_config,
        coord_file=coord_path,
        output_file=inp_path,
        charge=analysis.metal_charge,
        multiplicity=mult,
        found_metals=metals,
        solvent=solvent,
        broken_sym=broken_sym or "",
        include_freq=True,
    )

    # Add GBW reference if available
    if gbw_path and Path(gbw_path).exists():
        text = inp_path.read_text(encoding="utf-8")
        gbw_line = f'%moinp "{gbw_path}"\n'
        text = text.replace("\n* xyz", f"\n{gbw_line}* xyz", 1)
        inp_path.write_text(text, encoding="utf-8")

    # Run ORCA
    run_orca(str(inp_path), str(out_path))
    smart_recalc.store_fingerprint(inp_path)

    # Verify success
    if not out_path.exists() or "ORCA TERMINATED NORMALLY" not in out_path.read_text(encoding="utf-8", errors="replace"):
        raise RuntimeError(f"ORCA failed for solvation complex: {out_path}")

    logger.info("[SC] Solvation complex OPT+FREQ completed: %s", out_path)


def _run_closed_shell_species(
    workdir: Path,
    smiles: str,
    charge: int,
    label: str,
    config: Dict[str, Any],
    sc_converter: str,
    sc_preopt: str,
    solvent: str,
    cores: int,
    cwd_lock: threading.RLock,
    multiplicity: int = 1,
    broken_sym: str = "",
) -> None:
    """Run OPT+FREQ for a species of known spin.

    The default is the closed-shell singlet of a ligand or solvent.  Reaction
    mode passes the multiplicity (and broken symmetry ``NA,NB``) the user set
    by hand; the name is kept for the callers that know it.
    """
    from delfin.orca import run_orca
    from delfin.utils import search_transition_metals
    from delfin.smiles_converter import contains_metal
    from delfin import smart_recalc

    workdir.mkdir(parents=True, exist_ok=True)

    inp_path = workdir / "calc.inp"
    out_path = workdir / "calc.out"

    if smart_recalc.should_skip(inp_path, out_path):
        logger.info("[SC] Skipping %s (recalc, inputs unchanged)", label)
        return

    # SMILES → XYZ
    start_path = workdir / "start.txt"
    has_metal = contains_metal(smiles)
    if not start_path.exists():
        if has_metal:
            # Only reachable with a multiplicity set by hand; the build gets
            # the settings the OCCUPIER route would have given it.
            _convert_smiles_and_write(smiles, workdir, converter=sc_converter, config=config)
        else:
            _convert_smiles_and_write(smiles, workdir, converter=sc_converter)

    # Preopt
    if sc_preopt:
        _run_preopt(workdir, config, sc_preopt, charge, multiplicity, solvent, pal_override=cores)

    # Detect metals in coordinates (for basis set selection)
    if has_metal:
        try:
            metals = search_transition_metals(str(start_path))
        except Exception:
            metals = []
    else:
        metals = []

    # Build ORCA input (closed-shell mult=1 unless the caller says otherwise)
    sc_config = dict(config)
    sc_config["PAL"] = cores

    build_orca_input(
        config=sc_config,
        coord_file=start_path,
        output_file=inp_path,
        charge=charge,
        multiplicity=multiplicity,
        found_metals=metals,
        solvent=solvent,
        broken_sym=f"%scf BrokenSym {broken_sym} end" if broken_sym else "",
        include_freq=True,
    )

    # Run ORCA
    run_orca(str(inp_path), str(out_path))
    smart_recalc.store_fingerprint(inp_path)

    # Verify
    if not out_path.exists() or "ORCA TERMINATED NORMALLY" not in out_path.read_text(encoding="utf-8", errors="replace"):
        raise RuntimeError(f"ORCA failed for {label}: {out_path}")

    logger.info("[SC] %s OPT+FREQ completed: %s", label, out_path)


def _run_metal_reaction_species(
    workdir: Path,
    smiles: str,
    charge: int,
    label: str,
    config: Dict[str, Any],
    sc_converter: str,
    sc_preopt: str,
    solvent: str,
    cores: int,
    cwd_lock: threading.RLock,
    preopt_multiplicity: int = 1,
) -> None:
    """Run OCCUPIER + ORCA OPT/FREQ for a reaction species whose spin OCCUPIER finds.

    That is every species with a metal unless the user set its multiplicity,
    and any species the user marked with occ=yes.
    """
    from delfin.copy_helpers import read_occupier_file
    from delfin.occupier import run_OCCUPIER
    from delfin.orca import run_orca
    from delfin.utils import search_transition_metals
    from delfin import smart_recalc

    workdir.mkdir(parents=True, exist_ok=True)
    inp_path = workdir / "calc.inp"
    out_path = workdir / "calc.out"

    if smart_recalc.should_skip(inp_path, out_path):
        logger.info("[SC] Skipping metal species %s (recalc, inputs unchanged)", label)
        return

    start_path = workdir / "start.txt"
    if not start_path.exists():
        _convert_smiles_and_write(smiles, workdir, converter=sc_converter, config=config)

    if sc_preopt:
        _run_preopt(workdir, config, sc_preopt, charge, preopt_multiplicity, solvent, pal_override=cores)

    occ_dir = workdir / "species_OCCUPIER"
    occ_dir.mkdir(parents=True, exist_ok=True)

    input_xyz = occ_dir / "input.xyz"
    coord_text = start_path.read_text(encoding="utf-8")
    coord_lines = [line for line in coord_text.splitlines() if line.strip()]
    with input_xyz.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(coord_lines)}\n\n")
        handle.write("\n".join(coord_lines) + "\n")
    shutil.copy(input_xyz, occ_dir / "input0.xyz")

    _write_occupier_control(occ_dir, config, charge=charge, pal=cores)

    with pushd(occ_dir):
        logger.info("[SC] Running OCCUPIER for reaction species '%s' in %s", label, occ_dir)
        run_OCCUPIER(work_dir=occ_dir)

    mult, broken_sym, preferred_idx, gbw_path = read_occupier_file(
        str(occ_dir), "OCCUPIER.txt", multiplicity=1, broken_sym="",
        min_fspe_index=None, config=config, verbose=False,
    )
    if mult is None:
        raise RuntimeError(f"Could not determine preferred OCCUPIER spin state for {label}")

    coord_file = workdir / f"input_{occ_dir.name}.xyz"
    if not coord_file.exists():
        coord_file = occ_dir / (f"input{preferred_idx}.xyz" if preferred_idx and preferred_idx != 1 else "input.xyz")
    if not coord_file.exists():
        coord_file = start_path

    if coord_file.suffix == ".xyz":
        lines = coord_file.read_text(encoding="utf-8").splitlines()
        coord_lines = [line for line in lines[2:] if line.strip()]
        coord_path = workdir / "species_coords.txt"
        coord_path.write_text("\n".join(coord_lines) + "\n", encoding="utf-8")
    else:
        coord_path = coord_file

    try:
        metals = search_transition_metals(str(coord_path))
    except Exception:
        metals = []

    sc_config = dict(config)
    sc_config["PAL"] = cores
    build_orca_input(
        config=sc_config,
        coord_file=coord_path,
        output_file=inp_path,
        charge=charge,
        multiplicity=mult,
        found_metals=metals,
        solvent=solvent,
        broken_sym=broken_sym or "",
        include_freq=True,
    )

    if gbw_path and Path(gbw_path).exists():
        text = inp_path.read_text(encoding="utf-8")
        gbw_line = f'%moinp "{gbw_path}"\n'
        text = text.replace("\n* xyz", f"\n{gbw_line}* xyz", 1)
        inp_path.write_text(text, encoding="utf-8")

    run_orca(str(inp_path), str(out_path))
    smart_recalc.store_fingerprint(inp_path)

    if not out_path.exists() or "ORCA TERMINATED NORMALLY" not in out_path.read_text(encoding="utf-8", errors="replace"):
        raise RuntimeError(f"ORCA failed for metal reaction species {label}: {out_path}")

    logger.info("[SC] Metal reaction species %s completed: %s", label, out_path)


@dataclass
class ReactionEnergy:
    """dG and log K of a user-defined reaction, at the solution standard
    state and as computed (1 atm), as in StabilityResult."""
    temperature: float
    delta_g_hartree: float
    delta_g_kcal: float
    delta_g_kj: float
    log_k: float
    standard_state_correction_kcal: float
    delta_g_hartree_1atm: float
    delta_g_kcal_1atm: float
    log_k_1atm: float
    species_change: int
    solvent_key: str
    solvent_released: int
    # Why no species could be taken as the solvent (empty when it could).
    solvent_note: str = ""


def _canonical_smiles(smiles: str) -> str:
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol) if mol is not None else smiles
    except Exception:
        return smiles


def _compute_reaction_delta_g(
    analysis: ReactionStabilityAnalysis,
    species_map: Dict[str, SpeciesEnergy],
    *,
    temperature: float,
    solvent: str = "",
) -> ReactionEnergy:
    delta_g = 0.0
    for item in analysis.products:
        delta_g += item.coefficient * species_map[item.species_key].g_total
    for item in analysis.reactants:
        delta_g -= item.coefficient * species_map[item.species_key].g_total
    delta_g_kcal_1atm = delta_g * HARTREE_TO_KCAL
    log_k_1atm = -delta_g_kcal_1atm / (LN10 * R_KCAL * temperature)

    # Standard state: every species counted with its coefficient; a species
    # that is the solvent itself stands at its pure-liquid concentration.
    species_change = (sum(item.coefficient for item in analysis.products)
                      - sum(item.coefficient for item in analysis.reactants))
    solvent_key = solvent_db_key(solvent) or ""
    solvent_released = 0
    solvent_note = ""
    if solvent_key:
        solvent_smiles = _canonical_smiles(SOLVENT_DB[solvent_key]["smiles"])
        smiles_of = {spec.key: spec.smiles for spec in analysis.unique_species}
        for sign, items in ((1, analysis.products), (-1, analysis.reactants)):
            for item in items:
                if _canonical_smiles(smiles_of.get(item.species_key, "")) == solvent_smiles:
                    solvent_released += sign * item.coefficient
    elif str(solvent or "").strip():
        # Never silent: a solvent DELFIN does not know cannot be recognised
        # among the species, so a solvent molecule in the reaction would get
        # the 1 mol/L state instead of its pure liquid.
        solvent_note = (
            f"solvent '{str(solvent).strip()}' is not in the solvent table "
            f"(known: {', '.join(sorted(SOLVENT_DB))}; aliases: "
            f"{', '.join(sorted(SOLVENT_ALIASES))}). No species is taken as the "
            "solvent: a solvent molecule in the reaction is counted at 1 mol/L, "
            "not as the pure liquid (no RT ln[S] term)."
        )
        logger.warning("[SC] %s", solvent_note)
    correction = standard_state_correction_kcal(
        temperature, species_change, solvent_key, solvent_released,
    )
    delta_g_kcal = delta_g_kcal_1atm + correction
    delta_g_h = delta_g_kcal / HARTREE_TO_KCAL
    return ReactionEnergy(
        temperature=temperature,
        delta_g_hartree=delta_g_h,
        delta_g_kcal=delta_g_kcal,
        delta_g_kj=delta_g_h * HARTREE_TO_KJ,
        log_k=-delta_g_kcal / (LN10 * R_KCAL * temperature),
        standard_state_correction_kcal=correction,
        delta_g_hartree_1atm=delta_g,
        delta_g_kcal_1atm=delta_g_kcal_1atm,
        log_k_1atm=log_k_1atm,
        species_change=species_change,
        solvent_key=solvent_key,
        solvent_released=solvent_released,
        solvent_note=solvent_note,
    )


def _reaction_report_bs(spec: ReactionSpeciesSpec, sp: SpeciesEnergy) -> str:
    """The broken-symmetry label of a species for the report: NA,NB or none."""
    text = spec.broken_sym or str(sp.occupier_bs or "")
    match = re.search(r"(\d+)\s*,\s*(\d+)", text)
    return f"{match.group(1)},{match.group(2)}" if match else "none"


def _write_reaction_stability_report(
    report_path: Path,
    analysis: ReactionStabilityAnalysis,
    species_map: Dict[str, SpeciesEnergy],
    *,
    energy: ReactionEnergy,
    logK_exp: Optional[float],
    solvent_name: str = "solution",
) -> None:
    temperature = energy.temperature
    sep = "=" * 70
    thin = "-" * 70
    lines: List[str] = [
        sep,
        "           DELFIN Thermodynamics Report (Reaction Mode)",
        sep,
        "",
        "  Mode:              reaction",
        f"  Temperature:       {temperature:.2f} K",
        "",
        sep,
        "  User-defined Reaction:",
        sep,
        "",
        f"  Raw:       {analysis.raw_reaction}",
        f"  Expanded:  {analysis.expanded_reaction}",
        "",
        sep,
        "  Species Details:",
        sep,
        "",
    ]

    for spec in analysis.unique_species:
        sp = species_map[spec.key]
        lines.append(f"  {spec.label}")
        lines.append(f"    SMILES:       {spec.smiles}")
        lines.append(f"    Parsed charge:{spec.charge:+d}")
        lines.append(f"    Folder:       {sp.folder}")
        lines.append(f"    Charge:       {sp.charge:+d}")
        lines.append(f"    Multiplicity: {sp.multiplicity}")
        lines.append(f"    Broken sym:   {_reaction_report_bs(spec, sp)}")
        lines.append(f"    Spin from:    {spec.spin_source or 'not recorded'}")
        lines.append(f"    E(el):        {sp.e_el:.10f} Eh" if sp.e_el is not None else "    E(el):        N/A")
        lines.append(f"    G(RRHO):      {sp.g_rrho:+.10f} Eh" if sp.g_rrho is not None else "    G(RRHO):      N/A")
        lines.append(f"    G(total):     {sp.g_total:.10f} Eh" if sp.g_total is not None else "    G(total):     N/A")
        lines.append(
            "    Source:       reused from main input workflow"
            if spec.use_input_reference
            else "    Source:       user-defined reaction species"
        )
        lines.append("")

    lines.extend([
        sep,
        "  Energy Balance:",
        sep,
        "",
    ])
    prod_terms = [f"{item.coefficient}*G({species_map[item.species_key].label})" for item in analysis.products]
    react_terms = [f"{item.coefficient}*G({species_map[item.species_key].label})" for item in analysis.reactants]
    lines.append(f"  DeltaG = {' + '.join(prod_terms)} - {' - '.join(react_terms)}")
    lines.append("")
    _append_standard_state_balance(
        lines, energy, species_change=energy.species_change,
        solvent_key=energy.solvent_key, solvent_released=energy.solvent_released,
        solvent_name=solvent_name,
    )
    if energy.solvent_note:
        lines.append(f"  WARNING: {energy.solvent_note}")
        lines.append("")
    _append_result_lines(lines, thin, energy.delta_g_kcal, energy.log_k,
                         energy.delta_g_kcal_1atm, energy.log_k_1atm,
                         solvent_name, logK_exp)
    lines.append(sep)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_reaction_postprocessing(
    sc_dir: Path,
    analysis: ReactionStabilityAnalysis,
    config: Dict[str, Any],
    temperature: float,
    logK_exp: Optional[float],
    initial_out: Optional[Path],
) -> None:
    from delfin.copy_helpers import read_occupier_file

    species_map: Dict[str, SpeciesEnergy] = {}
    initial_occ_dir = sc_dir.parent / "initial_OCCUPIER"
    needs_input_reference = any(spec.use_input_reference for spec in analysis.unique_species)

    if needs_input_reference and initial_out is None:
        initial_out = _find_initial_output(sc_dir.parent, config)

    for spec in analysis.unique_species:
        if spec.use_input_reference:
            if initial_out is None:
                raise FileNotFoundError("Reaction mode expected a reusable main input energy, but initial.out is missing.")
            sp = extract_free_energy(initial_out)
            sp.label = spec.label
            sp.folder = str(initial_out.parent.relative_to(sc_dir.parent))
            sp.charge = spec.charge
            if initial_occ_dir.is_dir() and (initial_occ_dir / "OCCUPIER.txt").exists():
                mult, bs, idx, _gbw = read_occupier_file(
                    str(initial_occ_dir), "OCCUPIER.txt", 1, "", None, config, verbose=False,
                )
                if mult is not None:
                    sp.multiplicity = mult
                    sp.occupier_mult = mult
                    sp.occupier_bs = bs
                    sp.occupier_idx = idx
            species_map[spec.key] = sp
            continue

        out_path = sc_dir / spec.folder_name / "calc.out"
        sp = extract_free_energy(out_path)
        sp.label = spec.label
        sp.folder = f"{THERMODYNAMICS_DIRNAME}/{spec.folder_name}"
        sp.charge = spec.charge
        if spec.use_occupier:
            occ_dir = sc_dir / spec.folder_name / "species_OCCUPIER"
            if occ_dir.is_dir() and (occ_dir / "OCCUPIER.txt").exists():
                mult, bs, idx, _gbw = read_occupier_file(
                    str(occ_dir), "OCCUPIER.txt", 1, "", None, config, verbose=False,
                )
                if mult is not None:
                    sp.multiplicity = mult
                    sp.occupier_mult = mult
                    sp.occupier_bs = bs
                    sp.occupier_idx = idx
        else:
            sp.multiplicity = spec.multiplicity or 1
        species_map[spec.key] = sp

    for sp in species_map.values():
        if sp.g_total is None:
            raise ValueError(f"Species '{sp.label}' is missing G_total. Ensure OPT+FREQ completed.")

    solvent = str(config.get("solvent", "")).strip()
    energy = _compute_reaction_delta_g(
        analysis, species_map, temperature=temperature, solvent=solvent,
    )
    solvent_name = SOLVENT_DB.get(solvent_db_key(solvent) or "", {}).get("name") or solvent or "solution"

    report_path = sc_dir / "STABILITY.txt"
    _write_reaction_stability_report(
        report_path,
        analysis,
        species_map,
        energy=energy,
        logK_exp=logK_exp,
        solvent_name=solvent_name,
    )

    delta_g_kcal, log_k = energy.delta_g_kcal, energy.log_k
    logger.info("[SC] reaction DeltaG(1 mol/L) = %.4f kcal/mol (1 atm, uncorrected: %.4f)",
                delta_g_kcal, energy.delta_g_kcal_1atm)
    logger.info("[SC] reaction log K(1 mol/L) = %.2f (1 atm, uncorrected: %.2f)", log_k, energy.log_k_1atm)
    if logK_exp is not None:
        logger.info("[SC] reaction log K(exp) = %.2f  (Delta = %+.2f)", logK_exp, log_k - logK_exp)
    print("\n  Thermodynamics Result (reaction mode):")
    if energy.solvent_note:
        print(f"  WARNING: {energy.solvent_note}")
    print(f"  DeltaG(1 mol/L) = {delta_g_kcal:+.4f} kcal/mol   (1 atm, uncorrected: {energy.delta_g_kcal_1atm:+.4f})")
    print(f"  log K(1 mol/L)  = {log_k:.2f}   (1 atm, uncorrected: {energy.log_k_1atm:.2f})")
    if logK_exp is not None:
        print(f"  log K(exp) = {logK_exp:.2f}  (Delta = {log_k - logK_exp:+.2f})")
    print(f"  Report: {report_path}\n")


def _run_postprocessing(
    sc_dir: Path,
    initial_out: Optional[Path],
    analysis: StabilityAnalysis,
    config: Dict[str, Any],
    temperature: float,
    logK_exp: Optional[float],
) -> None:
    """Collect all energies and compute thermodynamics result."""
    from delfin.copy_helpers import read_occupier_file

    if initial_out is None:
        initial_out = _find_initial_output(sc_dir.parent, config)
    if initial_out is None:
        raise FileNotFoundError("Could not locate initial.out for thermodynamics post-processing")

    # 1. Complex energy (from main workflow initial.out)
    logger.info("[SC] Extracting complex energy from %s", initial_out)
    g_complex = extract_free_energy(initial_out)
    g_complex.label = f"[Complex] {analysis.complex_smiles}"
    g_complex.folder = str(initial_out.parent.relative_to(sc_dir.parent))
    g_complex.charge = analysis.metal_charge + sum(
        lig.charge * analysis.ligand_counts[lig.smiles] for lig in analysis.unique_ligands
    )

    # Try to get OCCUPIER info for complex
    occ_dir = sc_dir.parent / "initial_OCCUPIER"
    if occ_dir.is_dir() and (occ_dir / "OCCUPIER.txt").exists():
        mult, bs, idx, _ = read_occupier_file(
            str(occ_dir), "OCCUPIER.txt", 1, "", None, config, verbose=False,
        )
        if mult is not None:
            g_complex.multiplicity = mult
            g_complex.occupier_mult = mult
            g_complex.occupier_bs = bs
            g_complex.occupier_idx = idx

    # 2. Solvation complex energy
    solv_out = sc_dir / "solv_complex" / "solv_complex.out"
    logger.info("[SC] Extracting solvation complex energy from %s", solv_out)
    g_solv = extract_free_energy(solv_out)
    reference = "[M]" if _is_bare_ion_reference(analysis) else f"[M(Solv)_{analysis.n_explicit_solvent}]"
    g_solv.label = f"{reference}^{analysis.metal_charge}+"
    g_solv.folder = f"{THERMODYNAMICS_DIRNAME}/solv_complex"
    g_solv.charge = analysis.metal_charge

    # Get OCCUPIER info for solv complex
    solv_occ_dir = sc_dir / "solv_complex" / "solv_OCCUPIER"
    if solv_occ_dir.is_dir() and (solv_occ_dir / "OCCUPIER.txt").exists():
        mult, bs, idx, _ = read_occupier_file(
            str(solv_occ_dir), "OCCUPIER.txt", 1, "", None, config, verbose=False,
        )
        if mult is not None:
            g_solv.multiplicity = mult
            g_solv.occupier_mult = mult
            g_solv.occupier_bs = bs
            g_solv.occupier_idx = idx

    # 3. Ligand energies
    g_ligands: Dict[str, SpeciesEnergy] = {}
    for i, lig in enumerate(analysis.unique_ligands):
        safe_label = re.sub(r"[^a-zA-Z0-9_]", "", lig.label) or f"L{i + 1}"
        lig_out = sc_dir / f"ligand_{i + 1}_{safe_label}" / "calc.out"
        logger.info("[SC] Extracting ligand %s energy from %s", lig.label, lig_out)
        g_lig = extract_free_energy(lig_out)
        g_lig.label = f"{lig.label} (charge: {lig.charge}, dent: {lig.denticity}, count: {analysis.ligand_counts[lig.smiles]})"
        g_lig.folder = f"{THERMODYNAMICS_DIRNAME}/ligand_{i + 1}_{safe_label}"
        g_lig.charge = lig.charge
        g_lig.multiplicity = 1
        g_ligands[lig.smiles] = g_lig

    # 4. Solvent energy (a species only when some of it is displaced; a
    # non-coordinating solvent has no solvent job, see the plan)
    g_solvent: Optional[SpeciesEnergy] = None
    if analysis.n_displaced:
        solvent_label = re.sub(r"[^a-zA-Z0-9_]", "", analysis.solvent_name) or "solvent"
        solv_mol_out = sc_dir / f"solvent_{solvent_label}" / "calc.out"
        logger.info("[SC] Extracting solvent energy from %s", solv_mol_out)
        g_solvent = extract_free_energy(solv_mol_out)
        g_solvent.label = f"{analysis.solvent_name} (Solvent, released: {analysis.n_displaced})"
        g_solvent.folder = f"{THERMODYNAMICS_DIRNAME}/solvent_{solvent_label}"
        g_solvent.charge = 0
        g_solvent.multiplicity = 1

    # 5. Compute thermodynamics result
    logger.info("[SC] Computing thermodynamics result...")
    result = compute_stability_constant(
        analysis=analysis,
        g_complex=g_complex,
        g_solv_complex=g_solv,
        g_ligands=g_ligands,
        g_solvent=g_solvent,
        temperature=temperature,
        logK_exp=logK_exp,
    )

    # 6. Write report
    report_path = sc_dir / "STABILITY.txt"
    write_stability_report(report_path, result)

    # 7. Print summary
    logger.info("[SC] " + "=" * 50)
    logger.info("[SC]  DeltaG(1 mol/L) = %.4f kcal/mol (1 atm, uncorrected: %.4f)",
                result.delta_g_kcal, result.delta_g_kcal_1atm)
    logger.info("[SC]  log K(1 mol/L)  = %.2f (1 atm, uncorrected: %.2f)", result.log_k, result.log_k_1atm)
    if logK_exp is not None:
        logger.info("[SC]  log K(exp) = %.2f  (Delta = %+.2f)", logK_exp, result.log_k - logK_exp)
    logger.info("[SC] " + "=" * 50)

    print(f"\n  Thermodynamics Result:")
    print(f"  DeltaG(1 mol/L) = {result.delta_g_kcal:+.4f} kcal/mol   (1 atm, uncorrected: {result.delta_g_kcal_1atm:+.4f})")
    print(f"  log K(1 mol/L)  = {result.log_k:.2f}   (1 atm, uncorrected: {result.log_k_1atm:.2f})")
    if logK_exp is not None:
        print(f"  log K(exp) = {logK_exp:.2f}  (Delta = {result.log_k - logK_exp:+.2f})")
    print(f"  Report: {report_path}\n")
