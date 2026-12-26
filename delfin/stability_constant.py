"""Thermodynamics calculation for log K via a Born-Haber thermodynamic cycle.

Thermodynamic cycle:
  [M(Solv)_m]^x+  +  Σ L_i  →  [ML_1...L_k(Solv)_{m-n}]^y+  +  n·Solv

  ΔG = G(complex) + n·G(solvent) - G(solv_complex) - Σ(count_i · G(ligand_i))
  log K = -ΔG / (2.303 · R · T)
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

from delfin.common.logging import get_logger
from delfin.common.orca_blocks import OrcaInputBuilder, collect_output_blocks, resolve_maxiter
from delfin.common.paths import GLOBAL_CWD_LOCK, pushd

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

SOLVENT_DB: Dict[str, Dict[str, str]] = {
    "water":            {"smiles": "O",           "donor": "O",  "name": "Water"},
    "dmso":             {"smiles": "CS(=O)C",     "donor": "O",  "name": "DMSO"},
    "dmf":              {"smiles": "O=CN(C)C",    "donor": "O",  "name": "DMF"},
    "acetonitrile":     {"smiles": "CC#N",        "donor": "N",  "name": "MeCN"},
    "thf":              {"smiles": "C1CCOC1",     "donor": "O",  "name": "THF"},
    "methanol":         {"smiles": "CO",          "donor": "O",  "name": "MeOH"},
    "ethanol":          {"smiles": "CCO",         "donor": "O",  "name": "EtOH"},
    "pyridine":         {"smiles": "c1ccncc1",    "donor": "N",  "name": "Pyridine"},
    "dichloromethane":  {"smiles": "ClCCl",       "donor": "Cl", "name": "DCM"},
    "toluene":          {"smiles": "Cc1ccccc1",   "donor": "C",  "name": "Toluene"},
    "acetone":          {"smiles": "CC(=O)C",     "donor": "O",  "name": "Acetone"},
    "chloroform":       {"smiles": "ClC(Cl)Cl",   "donor": "Cl", "name": "CHCl3"},
    "diethylether":     {"smiles": "CCOCC",       "donor": "O",  "name": "Et2O"},
    "1,4-dioxane":      {"smiles": "C1COCCO1",    "donor": "O",  "name": "Dioxane"},
    "nitromethane":     {"smiles": "C[N+](=O)[O-]", "donor": "O", "name": "MeNO2"},
    "formamide":        {"smiles": "O=CN",        "donor": "O",  "name": "Formamide"},
    "nmp":              {"smiles": "CN1CCCC1=O",  "donor": "O",  "name": "NMP"},
    "dmac":             {"smiles": "CN(C)C(=O)C", "donor": "O",  "name": "DMAc"},
}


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
    n_displaced: int
    solv_complex_smiles: str
    metal_charge: int                       # total metal charge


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
    """Final thermodynamics result."""
    delta_g_hartree: float
    delta_g_kcal: float
    delta_g_kj: float
    log_k: float
    temperature: float
    species: List[SpeciesEnergy]
    analysis: StabilityAnalysis
    logK_exp: Optional[float] = None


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

    # Total displaced solvent molecules = sum of denticities across ALL ligands
    n_displaced = sum(lig.denticity for lig in ligands)
    if n_displaced > n_explicit_solvent:
        logger.warning(
            "n_displaced (%d) > n_explicit_solvent (%d) — "
            "complex has more donor atoms than explicit solvent molecules. "
            "Consider increasing n_explicit_solvent.",
            n_displaced, n_explicit_solvent,
        )

    # Resolve solvent
    solvent_key = solvent.strip().lower()
    if solvent_key not in SOLVENT_DB:
        raise ValueError(
            f"Solvent '{solvent}' not found in SOLVENT_DB. "
            f"Available: {', '.join(sorted(SOLVENT_DB.keys()))}"
        )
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

    # Build solvation complex SMILES
    solv_complex_smiles = build_solvation_complex_smiles(
        metals, solv_info["smiles"], solv_info["donor"], n_explicit_solvent,
    )

    return StabilityAnalysis(
        complex_smiles=smiles,
        metals=metals,
        ligands=ligands,
        unique_ligands=unique_ligands,
        ligand_counts=dict(counts),
        solvent_name=solv_info["name"],
        solvent_smiles=solv_info["smiles"],
        solvent_donor=solv_info["donor"],
        n_explicit_solvent=n_explicit_solvent,
        n_displaced=n_displaced,
        solv_complex_smiles=solv_complex_smiles,
        metal_charge=metal_charge,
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
        bs_mult = n_a - n_b + 1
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

def build_solvation_complex_smiles(
    metals: List[Tuple[str, int]],
    solvent_smiles: str,
    donor_atom: str,
    n_solvent: int,
) -> str:
    """Build SMILES for [M(Solv)_n]^x+ solvation complex.

    Example: Cu2+ + 6 DMSO → [Cu+2](OS(C)C)(OS(C)C)(OS(C)C)(OS(C)C)(OS(C)C)(OS(C)C)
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

    # Attach solvent molecules via donor atom
    solvent_bonds = []
    for _ in range(n_solvent):
        solvent_bonds.append(f"({solvent_smiles})")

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
    g_solvent: SpeciesEnergy,
    temperature: float = 298.15,
    logK_exp: Optional[float] = None,
) -> StabilityResult:
    """Compute ΔG and log K from free energies of all species."""

    # Check all species have G_total
    all_species = [g_complex, g_solv_complex, g_solvent] + list(g_ligands.values())
    for sp in all_species:
        if sp.g_total is None:
            raise ValueError(
                f"Species '{sp.label}' ({sp.folder}) is missing G_total. "
                "Ensure FREQ was computed for all species."
            )

    n = analysis.n_displaced

    # ΔG = G(complex) + n·G(solvent) - G(solv_complex) - Σ(count_i · G(ligand_i))
    delta_g = g_complex.g_total + n * g_solvent.g_total - g_solv_complex.g_total
    for lig in analysis.unique_ligands:
        count = analysis.ligand_counts[lig.smiles]
        delta_g -= count * g_ligands[lig.smiles].g_total

    delta_g_kcal = delta_g * HARTREE_TO_KCAL
    delta_g_kj = delta_g * HARTREE_TO_KJ
    log_k = -delta_g_kcal / (2.303 * R_KCAL * temperature)

    species = [g_complex, g_solv_complex, g_solvent] + [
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
    )


# ---------------------------------------------------------------------------
# 8. Report generation
# ---------------------------------------------------------------------------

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
    lines.append(f"  Explicit Solvent:  {a.n_explicit_solvent}")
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
    lines.append("                      DeltaG_aq")
    lines.append("")

    # Build reaction string
    reactants = f"[M(Solv)_{a.n_explicit_solvent}]^{a.metal_charge}+"
    for lig in a.unique_ligands:
        count = a.ligand_counts[lig.smiles]
        charge_str = f"^{lig.charge}" if lig.charge != 0 else ""
        count_str = f"{count} " if count > 1 else ""
        reactants += f" + {count_str}{lig.label}{charge_str}"

    n_remaining = a.n_explicit_solvent - a.n_displaced
    complex_charge = a.metal_charge + sum(lig.charge * a.ligand_counts[lig.smiles] for lig in a.unique_ligands)
    products = f"[Complex(Solv)_{n_remaining}]^{complex_charge}"
    if a.n_displaced > 0:
        products += f" + {a.n_displaced} Solv"

    lines.append(f"  {reactants}")
    lines.append(f"    --> {products}")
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
    terms_minus = [f"G([M(Solv)_{a.n_explicit_solvent}])"]
    for lig in a.unique_ligands:
        count = a.ligand_counts[lig.smiles]
        if count > 1:
            terms_minus.append(f"{count}*G({lig.label})")
        else:
            terms_minus.append(f"G({lig.label})")

    lines.append(f"  DeltaG = {' + '.join(terms_plus)} - {' - '.join(terms_minus)}")
    lines.append("")
    lines.append(f"  DeltaG = {result.delta_g_hartree:+.10f} Eh")
    lines.append(f"         = {result.delta_g_kcal:+.4f} kcal/mol")
    lines.append(f"         = {result.delta_g_kj:+.4f} kJ/mol")
    lines.append("")

    # Result
    lines.append(thin)
    lines.append("  Result:")
    lines.append(thin)
    lines.append("")
    lines.append(f"  DeltaG(aq)    = {result.delta_g_kcal:+.4f} kcal/mol")
    lines.append(f"  log K(calc)   = {result.log_k:.2f}")
    if result.logK_exp is not None:
        lines.append(f"  log K(exp)    = {result.logK_exp:.2f}  (from CONTROL.txt)")
        lines.append(f"  Delta log K   = {result.log_k - result.logK_exp:+.2f}")
    lines.append("")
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
    logger.info("[SC] Metal: %s", analysis.metals)
    logger.info("[SC] Ligands: %s", [(l.label, l.charge, l.denticity) for l in analysis.ligands])
    logger.info("[SC] Unique ligands: %d", len(analysis.unique_ligands))
    logger.info("[SC] Solv complex SMILES: %s", analysis.solv_complex_smiles)
    logger.info("[SC] Displaced solvent: %d", analysis.n_displaced)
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
        description=f"SC: OCCUPIER for [M(Solv)_{n_explicit}]",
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
        description=f"SC: OPT+FREQ [M(Solv)_{n_explicit}]",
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

    all_dep_ids = {"sc_solv_freq", "sc_solvent"} | {f"sc_ligand_{i + 1}" for i in range(len(analysis.unique_ligands))}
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

    solv_dir.mkdir(parents=True, exist_ok=True)
    occ_dir = solv_dir / "solv_OCCUPIER"
    occ_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: SMILES → XYZ
    start_path = solv_dir / "start.txt"
    if not start_path.exists():
        _convert_smiles_and_write(
            analysis.solv_complex_smiles, solv_dir, converter=converter, config=config,
        )

    # Step 2: Mirror the main-system preopt sequence before OCCUPIER.
    if preopt_steps:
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


def _compute_reaction_delta_g(
    analysis: ReactionStabilityAnalysis,
    species_map: Dict[str, SpeciesEnergy],
    *,
    temperature: float,
) -> Tuple[float, float, float, float]:
    delta_g = 0.0
    for item in analysis.products:
        delta_g += item.coefficient * species_map[item.species_key].g_total
    for item in analysis.reactants:
        delta_g -= item.coefficient * species_map[item.species_key].g_total
    delta_g_kcal = delta_g * HARTREE_TO_KCAL
    delta_g_kj = delta_g * HARTREE_TO_KJ
    log_k = -delta_g_kcal / (2.303 * R_KCAL * temperature)
    return delta_g, delta_g_kcal, delta_g_kj, log_k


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
    temperature: float,
    delta_g_h: float,
    delta_g_kcal: float,
    delta_g_kj: float,
    log_k: float,
    logK_exp: Optional[float],
) -> None:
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
    lines.append(f"  DeltaG = {delta_g_h:+.10f} Eh")
    lines.append(f"         = {delta_g_kcal:+.4f} kcal/mol")
    lines.append(f"         = {delta_g_kj:+.4f} kJ/mol")
    lines.append("")
    lines.append(thin)
    lines.append("  Result:")
    lines.append(thin)
    lines.append("")
    lines.append(f"  DeltaG(aq)    = {delta_g_kcal:+.4f} kcal/mol")
    lines.append(f"  log K(calc)   = {log_k:.2f}")
    if logK_exp is not None:
        lines.append(f"  log K(exp)    = {logK_exp:.2f}")
        lines.append(f"  Delta log K   = {log_k - logK_exp:+.2f}")
    lines.append("")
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

    delta_g_h, delta_g_kcal, delta_g_kj, log_k = _compute_reaction_delta_g(
        analysis, species_map, temperature=temperature,
    )

    report_path = sc_dir / "STABILITY.txt"
    _write_reaction_stability_report(
        report_path,
        analysis,
        species_map,
        temperature=temperature,
        delta_g_h=delta_g_h,
        delta_g_kcal=delta_g_kcal,
        delta_g_kj=delta_g_kj,
        log_k=log_k,
        logK_exp=logK_exp,
    )

    logger.info("[SC] reaction DeltaG = %.4f kcal/mol", delta_g_kcal)
    logger.info("[SC] reaction log K = %.2f", log_k)
    if logK_exp is not None:
        logger.info("[SC] reaction log K(exp) = %.2f  (Delta = %+.2f)", logK_exp, log_k - logK_exp)
    print("\n  Thermodynamics Result (reaction mode):")
    print(f"  DeltaG = {delta_g_kcal:+.4f} kcal/mol")
    print(f"  log K  = {log_k:.2f}")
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
    g_solv.label = f"[M(Solv)_{analysis.n_explicit_solvent}]^{analysis.metal_charge}+"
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

    # 4. Solvent energy
    solvent_label = re.sub(r"[^a-zA-Z0-9_]", "", analysis.solvent_name) or "solvent"
    solv_mol_out = sc_dir / f"solvent_{solvent_label}" / "calc.out"
    logger.info("[SC] Extracting solvent energy from %s", solv_mol_out)
    g_solvent = extract_free_energy(solv_mol_out)
    g_solvent.label = f"{analysis.solvent_name} (Solvent, displaced: {analysis.n_displaced})"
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
    logger.info("[SC]  DeltaG = %.4f kcal/mol", result.delta_g_kcal)
    logger.info("[SC]  log K  = %.2f", result.log_k)
    if logK_exp is not None:
        logger.info("[SC]  log K(exp) = %.2f  (Delta = %+.2f)", logK_exp, result.log_k - logK_exp)
    logger.info("[SC] " + "=" * 50)

    print(f"\n  Thermodynamics Result:")
    print(f"  DeltaG = {result.delta_g_kcal:+.4f} kcal/mol")
    print(f"  log K  = {result.log_k:.2f}")
    if logK_exp is not None:
        print(f"  log K(exp) = {logK_exp:.2f}  (Delta = {result.log_k - logK_exp:+.2f})")
    print(f"  Report: {report_path}\n")
