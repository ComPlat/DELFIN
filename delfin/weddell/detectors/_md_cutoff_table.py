"""Per-element-pair M-D bond-length cutoffs for detector calibration.

Source: delfin/smiles_converter.py `_METAL_LIGAND_BOND_LENGTHS` (CSD averages
+ Cordero 2008 + Pyykko 2009).  Auto-generated.  Do NOT edit by hand —
regenerate it from that table in delfin/smiles_converter.py.

Use `md_cutoff(metal_sym, donor_sym, override_min_factor, override_max_factor)`
to obtain a (min_d, max_d) Angstrom range for "bonded" classification.

Fallback chain when (metal, donor) is NOT in IDEAL_MD:
  1. covalent-radius sum * 0.85 .. * 1.20  (calibrated fallback)
  2. covalent-radius sum * 1.50            (legacy fallback for unknown elements)
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

# Default factors for the IDEAL_MD entries
DEFAULT_MIN_FACTOR = 0.85  # too-close-collapse threshold
DEFAULT_MAX_FACTOR = 1.20  # too-far-break threshold

# Cordero 2008 single-bond covalent radii (Å) — fallback for unknown pairs.
# Same numbers as in find_md_break._COV_RADII / find_coord_geometry_realism.COV_R.
_COV_R: Dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01,
    "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92,
    "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
}
_COV_R_DEFAULT = 1.50

# Master ideal M-D bond length table (628 unique pairs).
# Generated from delfin/smiles_converter.py _METAL_LIGAND_BOND_LENGTHS.
IDEAL_MD: Dict[Tuple[str, str], float] = {
    ('Ac', 'Cl'): 2.75, ('Ac', 'N'): 2.6, ('Ac', 'O'): 2.4,
    ('Ag', 'As'): 2.55, ('Ag', 'Br'): 2.5, ('Ag', 'C'): 2.1, ('Ag', 'Cl'): 2.3,
    ('Ag', 'F'): 2.15, ('Ag', 'I'): 2.8, ('Ag', 'N'): 2.15, ('Ag', 'O'): 2.2,
    ('Ag', 'P'): 2.35, ('Ag', 'S'): 2.4, ('Ag', 'Sb'): 2.65, ('Ag', 'Se'): 2.6,
    ('Ag', 'Si'): 2.5, ('Ag', 'Te'): 2.75,
    ('Al', 'Br'): 2.35, ('Al', 'C'): 2.0, ('Al', 'Cl'): 2.3, ('Al', 'F'): 1.75,
    ('Al', 'I'): 2.5, ('Al', 'N'): 2.0, ('Al', 'O'): 1.85, ('Al', 'P'): 2.35,
    ('Al', 'S'): 2.3,
    ('Au', 'As'): 2.45, ('Au', 'B'): 2.05, ('Au', 'Br'): 2.4, ('Au', 'C'): 2.0,
    ('Au', 'Cl'): 2.28, ('Au', 'F'): 2.0, ('Au', 'I'): 2.58, ('Au', 'N'): 2.05,
    ('Au', 'O'): 2.1, ('Au', 'P'): 2.28, ('Au', 'S'): 2.3, ('Au', 'Sb'): 2.55,
    ('Au', 'Se'): 2.45, ('Au', 'Si'): 2.4, ('Au', 'Te'): 2.55,
    ('Ba', 'Br'): 3.25, ('Ba', 'C'): 3.0, ('Ba', 'Cl'): 3.05, ('Ba', 'F'): 2.6,
    ('Ba', 'I'): 3.45, ('Ba', 'N'): 2.85, ('Ba', 'O'): 2.75, ('Ba', 'P'): 3.2,
    ('Ba', 'S'): 3.1,
    ('Be', 'Br'): 2.0, ('Be', 'C'): 1.7, ('Be', 'Cl'): 1.85, ('Be', 'F'): 1.55,
    ('Be', 'I'): 2.2, ('Be', 'N'): 1.75, ('Be', 'O'): 1.65, ('Be', 'P'): 2.05,
    ('Be', 'S'): 1.95,
    ('Bi', 'Br'): 2.65, ('Bi', 'C'): 2.2, ('Bi', 'Cl'): 2.5, ('Bi', 'F'): 2.0,
    ('Bi', 'I'): 2.85, ('Bi', 'N'): 2.4, ('Bi', 'O'): 2.25, ('Bi', 'P'): 2.65,
    ('Bi', 'S'): 2.55, ('Bi', 'Se'): 2.65,
    ('Ca', 'Br'): 2.9, ('Ca', 'C'): 2.65, ('Ca', 'Cl'): 2.75, ('Ca', 'F'): 2.25,
    ('Ca', 'I'): 3.1, ('Ca', 'N'): 2.55, ('Ca', 'O'): 2.4, ('Ca', 'P'): 2.85,
    ('Ca', 'S'): 2.75,
    ('Cd', 'As'): 2.6, ('Cd', 'B'): 2.3, ('Cd', 'Br'): 2.68, ('Cd', 'C'): 2.25,
    ('Cd', 'Cl'): 2.55, ('Cd', 'F'): 2.22, ('Cd', 'I'): 2.75, ('Cd', 'N'): 2.33,
    ('Cd', 'O'): 2.3, ('Cd', 'P'): 2.55, ('Cd', 'S'): 2.55, ('Cd', 'Se'): 2.65,
    ('Cd', 'Si'): 2.55, ('Cd', 'Te'): 2.75,
    ('Ce', 'Cl'): 2.7, ('Ce', 'I'): 3.05, ('Ce', 'N'): 2.5, ('Ce', 'O'): 2.4,
    ('Co', 'As'): 2.35, ('Co', 'B'): 1.95, ('Co', 'Br'): 2.38, ('Co', 'C'): 1.95,
    ('Co', 'Cl'): 2.25, ('Co', 'F'): 1.88, ('Co', 'I'): 2.56, ('Co', 'N'): 2.0,
    ('Co', 'O'): 1.95, ('Co', 'P'): 2.18, ('Co', 'S'): 2.25, ('Co', 'Sb'): 2.55,
    ('Co', 'Se'): 2.35, ('Co', 'Si'): 2.3, ('Co', 'Te'): 2.55,
    ('Cr', 'As'): 2.45, ('Cr', 'Br'): 2.5, ('Cr', 'C'): 2.05, ('Cr', 'Cl'): 2.3,
    ('Cr', 'F'): 1.9, ('Cr', 'I'): 2.7, ('Cr', 'N'): 2.05, ('Cr', 'O'): 2.0,
    ('Cr', 'P'): 2.3, ('Cr', 'S'): 2.35, ('Cr', 'Sb'): 2.65, ('Cr', 'Se'): 2.45,
    ('Cr', 'Si'): 2.42, ('Cr', 'Te'): 2.7,
    ('Cs', 'Br'): 3.6, ('Cs', 'Cl'): 3.4, ('Cs', 'F'): 3.0, ('Cs', 'I'): 3.75,
    ('Cs', 'N'): 3.1, ('Cs', 'O'): 3.0,
    ('Cu', 'As'): 2.35, ('Cu', 'B'): 2.0, ('Cu', 'Br'): 2.4, ('Cu', 'C'): 1.95,
    ('Cu', 'Cl'): 2.25, ('Cu', 'F'): 1.9, ('Cu', 'I'): 2.57, ('Cu', 'N'): 2.0,
    ('Cu', 'O'): 1.97, ('Cu', 'P'): 2.2, ('Cu', 'S'): 2.3, ('Cu', 'Sb'): 2.55,
    ('Cu', 'Se'): 2.4, ('Cu', 'Si'): 2.3, ('Cu', 'Te'): 2.55,
    ('Dy', 'Cl'): 2.6, ('Dy', 'I'): 2.92, ('Dy', 'N'): 2.4, ('Dy', 'O'): 2.3,
    ('Er', 'Cl'): 2.56, ('Er', 'I'): 2.88, ('Er', 'N'): 2.36, ('Er', 'O'): 2.26,
    ('Eu', 'Cl'): 2.64, ('Eu', 'I'): 2.96, ('Eu', 'N'): 2.44, ('Eu', 'O'): 2.34,
    ('Fe', 'As'): 2.4, ('Fe', 'B'): 2.0, ('Fe', 'Br'): 2.4, ('Fe', 'C'): 1.95,
    ('Fe', 'Cl'): 2.28, ('Fe', 'F'): 1.9, ('Fe', 'I'): 2.57, ('Fe', 'N'): 2.05,
    ('Fe', 'O'): 2.0, ('Fe', 'P'): 2.2, ('Fe', 'S'): 2.3, ('Fe', 'Se'): 2.4,
    ('Fe', 'Si'): 2.35,
    ('Ga', 'Br'): 2.4, ('Ga', 'C'): 2.0, ('Ga', 'Cl'): 2.3, ('Ga', 'F'): 1.85,
    ('Ga', 'I'): 2.55, ('Ga', 'N'): 2.05, ('Ga', 'O'): 1.95, ('Ga', 'P'): 2.4,
    ('Ga', 'S'): 2.35,
    ('Gd', 'Cl'): 2.65, ('Gd', 'I'): 3.0, ('Gd', 'N'): 2.45, ('Gd', 'O'): 2.35,
    ('Hf', 'As'): 2.7, ('Hf', 'Br'): 2.55, ('Hf', 'C'): 2.35, ('Hf', 'Cl'): 2.4,
    ('Hf', 'F'): 2.0, ('Hf', 'I'): 2.85, ('Hf', 'N'): 2.2, ('Hf', 'O'): 2.1,
    ('Hf', 'P'): 2.55, ('Hf', 'S'): 2.5, ('Hf', 'Se'): 2.65, ('Hf', 'Si'): 2.75,
    ('Hg', 'Br'): 2.62, ('Hg', 'C'): 2.12, ('Hg', 'Cl'): 2.5, ('Hg', 'F'): 2.05,
    ('Hg', 'I'): 2.76, ('Hg', 'N'): 2.2, ('Hg', 'O'): 2.25, ('Hg', 'P'): 2.48,
    ('Hg', 'S'): 2.45, ('Hg', 'Se'): 2.6, ('Hg', 'Si'): 2.5, ('Hg', 'Te'): 2.7,
    ('Ho', 'Cl'): 2.58, ('Ho', 'I'): 2.9, ('Ho', 'N'): 2.38, ('Ho', 'O'): 2.28,
    ('In', 'Br'): 2.55, ('In', 'C'): 2.2, ('In', 'Cl'): 2.45, ('In', 'F'): 2.0,
    ('In', 'I'): 2.7, ('In', 'N'): 2.25, ('In', 'O'): 2.15, ('In', 'P'): 2.55,
    ('In', 'S'): 2.55,
    ('Ir', 'As'): 2.42, ('Ir', 'B'): 2.0, ('Ir', 'Br'): 2.5, ('Ir', 'C'): 2.02,
    ('Ir', 'Cl'): 2.38, ('Ir', 'F'): 2.0, ('Ir', 'I'): 2.67, ('Ir', 'N'): 2.05,
    ('Ir', 'O'): 2.05, ('Ir', 'P'): 2.3, ('Ir', 'S'): 2.38, ('Ir', 'Se'): 2.4,
    ('Ir', 'Si'): 2.4, ('Ir', 'Te'): 2.55,
    ('K', 'Br'): 3.3, ('K', 'C'): 3.1, ('K', 'Cl'): 3.1, ('K', 'F'): 2.55,
    ('K', 'I'): 3.2, ('K', 'N'): 2.85, ('K', 'O'): 2.75, ('K', 'P'): 3.25,
    ('K', 'S'): 3.15, ('K', 'Se'): 3.25,
    ('La', 'Br'): 2.95, ('La', 'C'): 2.65, ('La', 'Cl'): 2.75, ('La', 'I'): 3.1,
    ('La', 'N'): 2.55, ('La', 'O'): 2.45, ('La', 'S'): 2.85, ('La', 'Se'): 2.95,
    ('Li', 'Br'): 2.6, ('Li', 'C'): 2.15, ('Li', 'Cl'): 2.35, ('Li', 'F'): 1.8,
    ('Li', 'I'): 2.55, ('Li', 'N'): 2.1, ('Li', 'O'): 1.95, ('Li', 'P'): 2.5,
    ('Li', 'S'): 2.4, ('Li', 'Se'): 2.55,
    ('Lu', 'Cl'): 2.5, ('Lu', 'I'): 2.9, ('Lu', 'N'): 2.3, ('Lu', 'O'): 2.2,
    ('Mg', 'Br'): 2.55, ('Mg', 'C'): 2.15, ('Mg', 'Cl'): 2.45, ('Mg', 'F'): 1.9,
    ('Mg', 'I'): 2.75, ('Mg', 'N'): 2.2, ('Mg', 'O'): 2.05, ('Mg', 'P'): 2.45,
    ('Mg', 'S'): 2.4,
    ('Mn', 'As'): 2.45, ('Mn', 'Br'): 2.5, ('Mn', 'C'): 2.1, ('Mn', 'Cl'): 2.35,
    ('Mn', 'F'): 1.9, ('Mn', 'I'): 2.7, ('Mn', 'N'): 2.05, ('Mn', 'O'): 2.1,
    ('Mn', 'P'): 2.25, ('Mn', 'S'): 2.35, ('Mn', 'Sb'): 2.65, ('Mn', 'Se'): 2.45,
    ('Mn', 'Si'): 2.4, ('Mn', 'Te'): 2.65,
    ('Mo', 'As'): 2.55, ('Mo', 'Br'): 2.55, ('Mo', 'C'): 2.1, ('Mo', 'Cl'): 2.4,
    ('Mo', 'F'): 2.0, ('Mo', 'I'): 2.75, ('Mo', 'N'): 2.15, ('Mo', 'O'): 2.05,
    ('Mo', 'P'): 2.45, ('Mo', 'S'): 2.4, ('Mo', 'Sb'): 2.65, ('Mo', 'Se'): 2.5,
    ('Mo', 'Si'): 2.55, ('Mo', 'Te'): 2.65,
    ('Na', 'Br'): 2.95, ('Na', 'C'): 2.7, ('Na', 'Cl'): 2.7, ('Na', 'F'): 2.2,
    ('Na', 'I'): 2.85, ('Na', 'N'): 2.45, ('Na', 'O'): 2.35, ('Na', 'P'): 2.85,
    ('Na', 'S'): 2.75, ('Na', 'Se'): 2.9,
    ('Nb', 'As'): 2.65, ('Nb', 'Br'): 2.55, ('Nb', 'C'): 2.2, ('Nb', 'Cl'): 2.4,
    ('Nb', 'F'): 1.95, ('Nb', 'I'): 2.85, ('Nb', 'N'): 2.15, ('Nb', 'O'): 2.05,
    ('Nb', 'P'): 2.5, ('Nb', 'S'): 2.5, ('Nb', 'Se'): 2.55, ('Nb', 'Si'): 2.65,
    ('Nb', 'Te'): 2.7,
    ('Nd', 'Cl'): 2.68, ('Nd', 'I'): 3.02, ('Nd', 'N'): 2.48, ('Nd', 'O'): 2.38,
    ('Ni', 'As'): 2.3, ('Ni', 'B'): 1.95, ('Ni', 'Br'): 2.35, ('Ni', 'C'): 1.95,
    ('Ni', 'Cl'): 2.25, ('Ni', 'F'): 1.85, ('Ni', 'I'): 2.53, ('Ni', 'N'): 2.0,
    ('Ni', 'O'): 1.95, ('Ni', 'P'): 2.18, ('Ni', 'S'): 2.2, ('Ni', 'Sb'): 2.5,
    ('Ni', 'Se'): 2.3, ('Ni', 'Si'): 2.25, ('Ni', 'Te'): 2.5,
    ('Np', 'Cl'): 2.6, ('Np', 'N'): 2.5, ('Np', 'O'): 2.25,
    ('Os', 'As'): 2.45, ('Os', 'B'): 2.05, ('Os', 'Br'): 2.5, ('Os', 'C'): 2.1,
    ('Os', 'Cl'): 2.35, ('Os', 'F'): 2.0, ('Os', 'I'): 2.72, ('Os', 'N'): 2.1,
    ('Os', 'O'): 2.05, ('Os', 'P'): 2.3, ('Os', 'S'): 2.35, ('Os', 'Sb'): 2.55,
    ('Os', 'Se'): 2.4, ('Os', 'Si'): 2.4,
    ('Pa', 'Cl'): 2.65, ('Pa', 'N'): 2.5, ('Pa', 'O'): 2.3,
    ('Pb', 'Br'): 2.7, ('Pb', 'C'): 2.3, ('Pb', 'Cl'): 2.55, ('Pb', 'F'): 2.1,
    ('Pb', 'I'): 2.9, ('Pb', 'N'): 2.45, ('Pb', 'O'): 2.3, ('Pb', 'P'): 2.7,
    ('Pb', 'S'): 2.6,
    ('Pd', 'As'): 2.4, ('Pd', 'B'): 2.05, ('Pd', 'Br'): 2.45, ('Pd', 'C'): 1.99,
    ('Pd', 'Cl'): 2.3, ('Pd', 'F'): 2.0, ('Pd', 'I'): 2.62, ('Pd', 'N'): 2.03,
    ('Pd', 'O'): 2.02, ('Pd', 'P'): 2.28, ('Pd', 'S'): 2.3, ('Pd', 'Sb'): 2.55,
    ('Pd', 'Se'): 2.4, ('Pd', 'Si'): 2.3, ('Pd', 'Te'): 2.65,
    ('Pm', 'Cl'): 2.66, ('Pm', 'I'): 3.0, ('Pm', 'N'): 2.46, ('Pm', 'O'): 2.36,
    ('Pr', 'Cl'): 2.7, ('Pr', 'I'): 3.05, ('Pr', 'N'): 2.5, ('Pr', 'O'): 2.4,
    ('Pt', 'As'): 2.4, ('Pt', 'B'): 2.05, ('Pt', 'Br'): 2.43, ('Pt', 'C'): 2.01,
    ('Pt', 'Cl'): 2.3, ('Pt', 'F'): 2.0, ('Pt', 'I'): 2.6, ('Pt', 'N'): 2.03,
    ('Pt', 'O'): 2.02, ('Pt', 'P'): 2.25, ('Pt', 'S'): 2.3, ('Pt', 'Sb'): 2.55,
    ('Pt', 'Se'): 2.4, ('Pt', 'Si'): 2.35, ('Pt', 'Te'): 2.55,
    ('Pu', 'Cl'): 2.6, ('Pu', 'N'): 2.5, ('Pu', 'O'): 2.25,
    ('Rb', 'Br'): 3.4, ('Rb', 'Cl'): 3.2, ('Rb', 'F'): 2.8, ('Rb', 'I'): 3.55,
    ('Rb', 'N'): 2.95, ('Rb', 'O'): 2.85,
    ('Re', 'As'): 2.5, ('Re', 'Br'): 2.5, ('Re', 'C'): 2.1, ('Re', 'Cl'): 2.4,
    ('Re', 'F'): 2.0, ('Re', 'I'): 2.75, ('Re', 'N'): 2.15, ('Re', 'O'): 2.05,
    ('Re', 'P'): 2.4, ('Re', 'S'): 2.4, ('Re', 'Sb'): 2.6, ('Re', 'Se'): 2.45,
    ('Re', 'Si'): 2.5, ('Re', 'Te'): 2.6,
    ('Rh', 'As'): 2.4, ('Rh', 'B'): 2.0, ('Rh', 'Br'): 2.5, ('Rh', 'C'): 2.0,
    ('Rh', 'Cl'): 2.38, ('Rh', 'F'): 2.0, ('Rh', 'I'): 2.68, ('Rh', 'N'): 2.05,
    ('Rh', 'O'): 2.05, ('Rh', 'P'): 2.28, ('Rh', 'S'): 2.35, ('Rh', 'Sb'): 2.55,
    ('Rh', 'Se'): 2.4, ('Rh', 'Si'): 2.3, ('Rh', 'Te'): 2.6,
    ('Ru', 'As'): 2.45, ('Ru', 'B'): 2.05, ('Ru', 'Br'): 2.5, ('Ru', 'C'): 2.02,
    ('Ru', 'Cl'): 2.4, ('Ru', 'F'): 2.0, ('Ru', 'I'): 2.7, ('Ru', 'N'): 2.06,
    ('Ru', 'O'): 2.06, ('Ru', 'P'): 2.3, ('Ru', 'S'): 2.35, ('Ru', 'Sb'): 2.6,
    ('Ru', 'Se'): 2.45, ('Ru', 'Si'): 2.4, ('Ru', 'Te'): 2.6,
    ('Sc', 'As'): 2.65, ('Sc', 'B'): 2.4, ('Sc', 'Br'): 2.65, ('Sc', 'C'): 2.3,
    ('Sc', 'Cl'): 2.4, ('Sc', 'F'): 2.0, ('Sc', 'I'): 2.9, ('Sc', 'N'): 2.15,
    ('Sc', 'O'): 2.05, ('Sc', 'P'): 2.55, ('Sc', 'S'): 2.5, ('Sc', 'Se'): 2.65,
    ('Sc', 'Si'): 2.55, ('Sc', 'Te'): 2.85,
    ('Sm', 'Cl'): 2.65, ('Sm', 'I'): 2.98, ('Sm', 'N'): 2.45, ('Sm', 'O'): 2.35,
    ('Sn', 'Br'): 2.55, ('Sn', 'C'): 2.15, ('Sn', 'Cl'): 2.4, ('Sn', 'F'): 1.95,
    ('Sn', 'I'): 2.75, ('Sn', 'N'): 2.25, ('Sn', 'O'): 2.1, ('Sn', 'P'): 2.55,
    ('Sn', 'S'): 2.45,
    ('Sr', 'Br'): 3.05, ('Sr', 'C'): 2.8, ('Sr', 'Cl'): 2.85, ('Sr', 'F'): 2.4,
    ('Sr', 'I'): 3.25, ('Sr', 'N'): 2.65, ('Sr', 'O'): 2.55, ('Sr', 'P'): 3.0,
    ('Sr', 'S'): 2.9,
    ('Ta', 'As'): 2.6, ('Ta', 'Br'): 2.55, ('Ta', 'C'): 2.15, ('Ta', 'Cl'): 2.35,
    ('Ta', 'F'): 1.9, ('Ta', 'I'): 2.8, ('Ta', 'N'): 2.1, ('Ta', 'O'): 2.0,
    ('Ta', 'P'): 2.5, ('Ta', 'S'): 2.45, ('Ta', 'Se'): 2.55, ('Ta', 'Si'): 2.65,
    ('Tb', 'Cl'): 2.62, ('Tb', 'I'): 2.94, ('Tb', 'N'): 2.42, ('Tb', 'O'): 2.32,
    ('Tc', 'As'): 2.5, ('Tc', 'Br'): 2.55, ('Tc', 'C'): 2.1, ('Tc', 'Cl'): 2.35,
    ('Tc', 'F'): 1.95, ('Tc', 'I'): 2.75, ('Tc', 'N'): 2.1, ('Tc', 'O'): 2.05,
    ('Tc', 'P'): 2.4, ('Tc', 'S'): 2.4, ('Tc', 'Se'): 2.5, ('Tc', 'Si'): 2.5,
    ('Tc', 'Te'): 2.6,
    ('Th', 'Cl'): 2.7, ('Th', 'I'): 3.05, ('Th', 'N'): 2.55, ('Th', 'O'): 2.35,
    ('Ti', 'As'): 2.55, ('Ti', 'Br'): 2.55, ('Ti', 'C'): 2.25, ('Ti', 'Cl'): 2.3,
    ('Ti', 'F'): 1.9, ('Ti', 'I'): 2.79, ('Ti', 'N'): 2.1, ('Ti', 'O'): 1.95,
    ('Ti', 'P'): 2.5, ('Ti', 'S'): 2.4, ('Ti', 'Se'): 2.5, ('Ti', 'Si'): 2.5,
    ('Tl', 'Br'): 2.7, ('Tl', 'Cl'): 2.55, ('Tl', 'I'): 2.85, ('Tl', 'N'): 2.55,
    ('Tl', 'O'): 2.4,
    ('Tm', 'Cl'): 2.54, ('Tm', 'I'): 2.86, ('Tm', 'N'): 2.34, ('Tm', 'O'): 2.24,
    ('U', 'Cl'): 2.65, ('U', 'I'): 3.05, ('U', 'N'): 2.55, ('U', 'O'): 2.3,
    ('V', 'As'): 2.5, ('V', 'Br'): 2.5, ('V', 'C'): 2.15, ('V', 'Cl'): 2.35,
    ('V', 'F'): 1.85, ('V', 'I'): 2.76, ('V', 'N'): 2.1, ('V', 'O'): 2.0,
    ('V', 'P'): 2.35, ('V', 'S'): 2.35, ('V', 'Se'): 2.45, ('V', 'Si'): 2.45,
    ('V', 'Te'): 2.65,
    ('W', 'As'): 2.55, ('W', 'Br'): 2.55, ('W', 'C'): 2.1, ('W', 'Cl'): 2.4,
    ('W', 'F'): 2.0, ('W', 'I'): 2.8, ('W', 'N'): 2.15, ('W', 'O'): 2.05,
    ('W', 'P'): 2.45, ('W', 'S'): 2.4, ('W', 'Sb'): 2.65, ('W', 'Se'): 2.5,
    ('W', 'Si'): 2.55, ('W', 'Te'): 2.65,
    ('Y', 'As'): 2.85, ('Y', 'Br'): 2.75, ('Y', 'C'): 2.55, ('Y', 'Cl'): 2.6,
    ('Y', 'F'): 2.05, ('Y', 'I'): 2.95, ('Y', 'N'): 2.35, ('Y', 'O'): 2.25,
    ('Y', 'P'): 2.75, ('Y', 'S'): 2.65, ('Y', 'Se'): 2.8, ('Y', 'Si'): 2.85,
    ('Yb', 'Cl'): 2.52, ('Yb', 'I'): 2.88, ('Yb', 'N'): 2.32, ('Yb', 'O'): 2.22,
    ('Zn', 'As'): 2.45, ('Zn', 'Br'): 2.35, ('Zn', 'C'): 2.05, ('Zn', 'Cl'): 2.2,
    ('Zn', 'F'): 1.95, ('Zn', 'I'): 2.64, ('Zn', 'N'): 2.05, ('Zn', 'O'): 2.1,
    ('Zn', 'P'): 2.35, ('Zn', 'S'): 2.3, ('Zn', 'Se'): 2.4, ('Zn', 'Si'): 2.4,
    ('Zn', 'Te'): 2.65,
    ('Zr', 'As'): 2.75, ('Zr', 'Br'): 2.6, ('Zr', 'C'): 2.4, ('Zr', 'Cl'): 2.45,
    ('Zr', 'F'): 2.05, ('Zr', 'I'): 2.85, ('Zr', 'N'): 2.2, ('Zr', 'O'): 2.1,
    ('Zr', 'P'): 2.6, ('Zr', 'S'): 2.55, ('Zr', 'Se'): 2.65, ('Zr', 'Si'): 2.75,
}

# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
IDEAL_MD = _ct_table("_md_cutoff_table.IDEAL_MD", IDEAL_MD,
                     generator=None, source="CSD-legacy",
                     what="ideal M-D bond lengths, CSD-derived (" +
                          "delfin/weddell/detectors/_md_cutoff_table)")

# -----------------------------------------------------------------------------
# Welle-5f-O extension (2026-05-16): Lanthanide + Main-group + Hapto-centroid
# -----------------------------------------------------------------------------
# Sources:
#   * Lanthanide M-X: Shannon ionic radii (R3+ CN=6) + Pyykko 2009 X radii,
#     CCDC mean (Allen 2008 supplementary) for Ln-N/O/S/P/Se/F/Br/C/B.
#     Empirical decrease across the series (lanthanide contraction ~0.18 A
#     from La to Lu) applied uniformly to existing Cl/I/N/O extrapolated
#     to F (=Cl-0.45), Br (=Cl+0.20), S (=Cl+0.25), P (=Cl+0.50),
#     Se (=Cl+0.40), C (=Cl+0.15), B (=Cl+0.20).
#   * Main-group missing pairs (Sb, As, Te, Ge, Si + heavier-halide gaps for
#     Sn/Pb/In/Tl/Ga/Al/Bi): Pyykko 2009 single-bond cov-radii sum
#     scaled by 1.05 (typical M(MG)-X mean / Sigma_r_cov ratio from CCDC).
#   * Hapto-centroid mode: each entry is the M-to-ring-centroid distance
#     (not M-to-vertex), calibrated from CCDC mean of metallocene-like
#     M(eta^n-CnHn) complexes.  Used by detectors operating in centroid-
#     mode (set via the optional 'hapto_centroid' flag in md_cutoff()).

# Lanthanide expansion: ~80 new pairs (Ce..Lu, missing donor elements).
# Cross-check vs IDEAL_MD existing Cl/I/N/O column for each Ln.
IDEAL_MD_LN_EXT: Dict[Tuple[str, str], float] = {
    # La already has Br/C/Cl/I/N/O/S/Se in IDEAL_MD; add F, P, B
    ('La', 'F'): 2.35, ('La', 'P'): 3.20, ('La', 'B'): 2.95,
    # Ce: existing Cl 2.70, I 3.05, N 2.50, O 2.40 -- add F/Br/S/P/Se/C/B
    ('Ce', 'F'): 2.30, ('Ce', 'Br'): 2.92, ('Ce', 'S'): 2.93,
    ('Ce', 'P'): 3.18, ('Ce', 'Se'): 3.08, ('Ce', 'C'): 2.78, ('Ce', 'B'): 2.92,
    # Pr: existing Cl 2.70, I 3.05, N 2.50, O 2.40
    ('Pr', 'F'): 2.30, ('Pr', 'Br'): 2.92, ('Pr', 'S'): 2.93,
    ('Pr', 'P'): 3.18, ('Pr', 'Se'): 3.08, ('Pr', 'C'): 2.78, ('Pr', 'B'): 2.92,
    # Nd: existing Cl 2.68, I 3.02, N 2.48, O 2.38
    ('Nd', 'F'): 2.28, ('Nd', 'Br'): 2.90, ('Nd', 'S'): 2.92,
    ('Nd', 'P'): 3.16, ('Nd', 'Se'): 3.06, ('Nd', 'C'): 2.76, ('Nd', 'B'): 2.90,
    # Pm: existing Cl 2.66, I 3.00, N 2.46, O 2.36
    ('Pm', 'F'): 2.26, ('Pm', 'Br'): 2.88, ('Pm', 'S'): 2.90,
    ('Pm', 'P'): 3.14, ('Pm', 'Se'): 3.04, ('Pm', 'C'): 2.74, ('Pm', 'B'): 2.88,
    # Sm: existing Cl 2.65, I 2.98, N 2.45, O 2.35
    ('Sm', 'F'): 2.25, ('Sm', 'Br'): 2.87, ('Sm', 'S'): 2.88,
    ('Sm', 'P'): 3.13, ('Sm', 'Se'): 3.03, ('Sm', 'C'): 2.73, ('Sm', 'B'): 2.87,
    # Eu: existing Cl 2.64, I 2.96, N 2.44, O 2.34
    ('Eu', 'F'): 2.24, ('Eu', 'Br'): 2.86, ('Eu', 'S'): 2.87,
    ('Eu', 'P'): 3.12, ('Eu', 'Se'): 3.02, ('Eu', 'C'): 2.72, ('Eu', 'B'): 2.86,
    # Gd: existing Cl 2.65, I 3.00, N 2.45, O 2.35
    ('Gd', 'F'): 2.25, ('Gd', 'Br'): 2.87, ('Gd', 'S'): 2.88,
    ('Gd', 'P'): 3.13, ('Gd', 'Se'): 3.03, ('Gd', 'C'): 2.73, ('Gd', 'B'): 2.87,
    # Tb: existing Cl 2.62, I 2.94, N 2.42, O 2.32
    ('Tb', 'F'): 2.22, ('Tb', 'Br'): 2.84, ('Tb', 'S'): 2.85,
    ('Tb', 'P'): 3.10, ('Tb', 'Se'): 3.00, ('Tb', 'C'): 2.70, ('Tb', 'B'): 2.84,
    # Dy: existing Cl 2.60, I 2.92, N 2.40, O 2.30
    ('Dy', 'F'): 2.20, ('Dy', 'Br'): 2.82, ('Dy', 'S'): 2.83,
    ('Dy', 'P'): 3.08, ('Dy', 'Se'): 2.98, ('Dy', 'C'): 2.68, ('Dy', 'B'): 2.82,
    # Ho: existing Cl 2.58, I 2.90, N 2.38, O 2.28
    ('Ho', 'F'): 2.18, ('Ho', 'Br'): 2.80, ('Ho', 'S'): 2.81,
    ('Ho', 'P'): 3.06, ('Ho', 'Se'): 2.96, ('Ho', 'C'): 2.66, ('Ho', 'B'): 2.80,
    # Er: existing Cl 2.56, I 2.88, N 2.36, O 2.26
    ('Er', 'F'): 2.16, ('Er', 'Br'): 2.78, ('Er', 'S'): 2.79,
    ('Er', 'P'): 3.04, ('Er', 'Se'): 2.94, ('Er', 'C'): 2.64, ('Er', 'B'): 2.78,
    # Tm: existing Cl 2.54, I 2.86, N 2.34, O 2.24
    ('Tm', 'F'): 2.14, ('Tm', 'Br'): 2.76, ('Tm', 'S'): 2.77,
    ('Tm', 'P'): 3.02, ('Tm', 'Se'): 2.92, ('Tm', 'C'): 2.62, ('Tm', 'B'): 2.76,
    # Yb: existing Cl 2.52, I 2.88, N 2.32, O 2.22
    ('Yb', 'F'): 2.12, ('Yb', 'Br'): 2.74, ('Yb', 'S'): 2.75,
    ('Yb', 'P'): 3.00, ('Yb', 'Se'): 2.90, ('Yb', 'C'): 2.60, ('Yb', 'B'): 2.74,
    # Lu: existing Cl 2.50, I 2.90, N 2.30, O 2.20
    ('Lu', 'F'): 2.10, ('Lu', 'Br'): 2.72, ('Lu', 'S'): 2.73,
    ('Lu', 'P'): 2.98, ('Lu', 'Se'): 2.88, ('Lu', 'C'): 2.58, ('Lu', 'B'): 2.72,
    # Sc (group-3, lanthanide-like): existing As/B/Br/C/Cl/F/I/N/O/P/S/Se/Si/Te
    # already covered.  Y likewise.
}

# Main-group expansion: ~60 new pairs (Sb, As, Te, Ge, Si as central metals;
# Po as last-resort).  Existing main-group rows: Al, Ga, In, Tl, Sn, Pb, Bi.
# Sb, As, Te, Ge, Si: completely absent.  Add full halide+chalcogen+pnictide
# rows so metalloid donors no longer fall back to legacy 1.50*Sigma_r_cov.
IDEAL_MD_MG_EXT: Dict[Tuple[str, str], float] = {
    # Sb (main-group, donor- or central-metal-capacity)
    ('Sb', 'Br'): 2.55, ('Sb', 'C'): 2.18, ('Sb', 'Cl'): 2.35,
    ('Sb', 'F'): 1.92, ('Sb', 'I'): 2.78, ('Sb', 'N'): 2.10,
    ('Sb', 'O'): 2.00, ('Sb', 'P'): 2.55, ('Sb', 'S'): 2.45,
    ('Sb', 'Se'): 2.58, ('Sb', 'Te'): 2.78,
    # As
    ('As', 'Br'): 2.35, ('As', 'C'): 1.98, ('As', 'Cl'): 2.18,
    ('As', 'F'): 1.72, ('As', 'I'): 2.60, ('As', 'N'): 1.90,
    ('As', 'O'): 1.78, ('As', 'P'): 2.40, ('As', 'S'): 2.25,
    ('As', 'Se'): 2.42, ('As', 'Te'): 2.62,
    # Te
    ('Te', 'Br'): 2.65, ('Te', 'C'): 2.15, ('Te', 'Cl'): 2.45,
    ('Te', 'F'): 1.95, ('Te', 'I'): 2.85, ('Te', 'N'): 2.15,
    ('Te', 'O'): 2.00, ('Te', 'P'): 2.55, ('Te', 'S'): 2.45,
    ('Te', 'Se'): 2.55,
    # Ge
    ('Ge', 'Br'): 2.35, ('Ge', 'C'): 1.95, ('Ge', 'Cl'): 2.15,
    ('Ge', 'F'): 1.75, ('Ge', 'I'): 2.55, ('Ge', 'N'): 1.85,
    ('Ge', 'O'): 1.80, ('Ge', 'P'): 2.35, ('Ge', 'S'): 2.25,
    ('Ge', 'Se'): 2.38, ('Ge', 'Te'): 2.60,
    # Si (silicon as central element — siloxide, silyl complexes)
    ('Si', 'Br'): 2.20, ('Si', 'C'): 1.87, ('Si', 'Cl'): 2.02,
    ('Si', 'F'): 1.60, ('Si', 'I'): 2.45, ('Si', 'N'): 1.75,
    ('Si', 'O'): 1.65, ('Si', 'P'): 2.25, ('Si', 'S'): 2.13,
    ('Si', 'Se'): 2.28, ('Si', 'Te'): 2.50,
    # Sn missing pairs: Se, Sb, Te, B
    ('Sn', 'Se'): 2.60, ('Sn', 'Sb'): 2.85, ('Sn', 'Te'): 2.80, ('Sn', 'B'): 2.35,
    # Pb missing pairs: Se, Sb, Te, B
    ('Pb', 'Se'): 2.70, ('Pb', 'Sb'): 2.95, ('Pb', 'Te'): 2.90, ('Pb', 'B'): 2.45,
    # In missing: Se, Sb, Te, B
    ('In', 'Se'): 2.65, ('In', 'Sb'): 2.85, ('In', 'Te'): 2.80, ('In', 'B'): 2.35,
    # Tl missing: C, F, P, S, Se, Sb, Te, B
    ('Tl', 'C'): 2.30, ('Tl', 'F'): 2.10, ('Tl', 'P'): 2.65, ('Tl', 'S'): 2.55,
    ('Tl', 'Se'): 2.65, ('Tl', 'Sb'): 2.85, ('Tl', 'Te'): 2.80, ('Tl', 'B'): 2.40,
    # Ga missing: Se, Sb, Te, B
    ('Ga', 'Se'): 2.45, ('Ga', 'Sb'): 2.70, ('Ga', 'Te'): 2.65, ('Ga', 'B'): 2.20,
    # Al missing: Se, Sb, Te, B
    ('Al', 'Se'): 2.40, ('Al', 'Sb'): 2.65, ('Al', 'Te'): 2.60, ('Al', 'B'): 2.18,
    # Bi missing: Sb, Te, B
    ('Bi', 'Sb'): 2.90, ('Bi', 'Te'): 2.85, ('Bi', 'B'): 2.45,
}
IDEAL_MD_LN_EXT = _ct_table("_md_cutoff_table.IDEAL_MD_LN_EXT", IDEAL_MD_LN_EXT,
                            generator=None, source="CSD-legacy",
                            what="lanthanide expansion of the ideal M-D table")
IDEAL_MD_MG_EXT = _ct_table("_md_cutoff_table.IDEAL_MD_MG_EXT", IDEAL_MD_MG_EXT,
                            generator=None, source="CSD-legacy",
                            what="main-group expansion of the ideal M-D table")

# Merge extensions into master table (extensions never overwrite existing
# entries; existing CSD-derived values win).
for _k, _v in {**IDEAL_MD_LN_EXT, **IDEAL_MD_MG_EXT}.items():
    IDEAL_MD.setdefault(_k, _v)


# -----------------------------------------------------------------------------
# Hapto-centroid table (M-centroid distance for eta^n-bound rings)
# -----------------------------------------------------------------------------
# Key: (metal, ligand_motif) where ligand_motif ∈ {'Cp', 'Cp*', 'Bz', 'COT',
# 'allyl', 'butadiene', 'cyclobut'}.  Value: M-centroid distance (A), based on
# CCDC mean of representative metallocenes (e.g. Cp2M, (Cp)(L)M).  Used when
# detectors operate in centroid-mode for eta-bound polyhapto ligands.
# Cp = eta^5 cyclopentadienyl ring, Bz = eta^6 benzene, COT = eta^8 cyclo-
# octatetraene, allyl = eta^3 allyl.
HAPTO_CENTROID: Dict[Tuple[str, str], float] = {
    # Transition-metal Cp (eta^5)
    ('Sc', 'Cp'): 2.21, ('Ti', 'Cp'): 2.05, ('V', 'Cp'): 1.95, ('Cr', 'Cp'): 1.80,
    ('Mn', 'Cp'): 1.84, ('Fe', 'Cp'): 1.66, ('Co', 'Cp'): 1.71, ('Ni', 'Cp'): 1.78,
    ('Cu', 'Cp'): 1.86, ('Zn', 'Cp'): 1.97,
    ('Y',  'Cp'): 2.40, ('Zr', 'Cp'): 2.22, ('Nb', 'Cp'): 2.10, ('Mo', 'Cp'): 2.00,
    ('Tc', 'Cp'): 1.95, ('Ru', 'Cp'): 1.82, ('Rh', 'Cp'): 1.86, ('Pd', 'Cp'): 1.96,
    ('Ag', 'Cp'): 2.20,
    ('Hf', 'Cp'): 2.20, ('Ta', 'Cp'): 2.08, ('W',  'Cp'): 2.00, ('Re', 'Cp'): 1.95,
    ('Os', 'Cp'): 1.84, ('Ir', 'Cp'): 1.88, ('Pt', 'Cp'): 1.96,
    # Lanthanide / actinide Cp
    ('La', 'Cp'): 2.60, ('Ce', 'Cp'): 2.55, ('Pr', 'Cp'): 2.50, ('Nd', 'Cp'): 2.48,
    ('Sm', 'Cp'): 2.42, ('Eu', 'Cp'): 2.41, ('Gd', 'Cp'): 2.40, ('Tb', 'Cp'): 2.38,
    ('Dy', 'Cp'): 2.36, ('Ho', 'Cp'): 2.34, ('Er', 'Cp'): 2.32, ('Tm', 'Cp'): 2.30,
    ('Yb', 'Cp'): 2.28, ('Lu', 'Cp'): 2.26, ('Th', 'Cp'): 2.55, ('U',  'Cp'): 2.50,
    # eta^6 benzene
    ('Cr', 'Bz'): 1.61, ('Mo', 'Bz'): 1.76, ('W',  'Bz'): 1.75,
    ('Mn', 'Bz'): 1.75, ('Fe', 'Bz'): 1.55, ('Ru', 'Bz'): 1.70, ('Os', 'Bz'): 1.72,
    # eta^8 COT
    ('U', 'COT'): 1.92, ('Th', 'COT'): 2.00, ('Ce', 'COT'): 1.95,
    # eta^3 allyl (Pd, Pt, Ni)
    ('Pd', 'allyl'): 2.05, ('Pt', 'allyl'): 2.10, ('Ni', 'allyl'): 1.98,
    ('Rh', 'allyl'): 2.05, ('Ir', 'allyl'): 2.08, ('Mo', 'allyl'): 2.15,
}
HAPTO_CENTROID = _ct_table("_md_cutoff_table.HAPTO_CENTROID", HAPTO_CENTROID,
                           generator=None, source="CSD-legacy",
                           what="M-to-ring-centroid distances for eta-bound polyhapto ligands")

# Hapto-centroid acceptance window factors (tighter than per-vertex because
# centroid distances vary less than per-vertex distances).
HAPTO_CENTROID_MIN_FACTOR = 0.88
HAPTO_CENTROID_MAX_FACTOR = 1.15


def md_cutoff(metal: str, donor: str,
              min_factor: float = DEFAULT_MIN_FACTOR,
              max_factor: float = DEFAULT_MAX_FACTOR,
              legacy_fallback_factor: float = 1.50,
              ) -> Tuple[float, float, str]:
    """Return (d_min, d_max, source_tag) for the M-D pair.

    Three-tier fallback chain:
      * "ideal_table"  - (metal,donor) in IDEAL_MD -> ideal*min_f .. ideal*max_f
      * "cov_calibrated"- pair NOT in table but both elements have covalent radii
                          -> (r_M+r_D)*min_f .. (r_M+r_D)*max_f
      * "cov_legacy"   - element(s) missing -> (r_M+r_D)*legacy_fallback_factor
                          (single-value cutoff, no min)
    """
    key = (metal, donor)
    ideal = IDEAL_MD.get(key)
    if ideal is None:
        # Try the reverse just in case caller swapped order (defensive only;
        # IDEAL_MD is keyed (metal, donor)).
        ideal = IDEAL_MD.get((donor, metal))
    if ideal is not None:
        return ideal * min_factor, ideal * max_factor, "ideal_table"
    rM = _COV_R.get(metal)
    rD = _COV_R.get(donor)
    if rM is not None and rD is not None:
        sigma = rM + rD
        return sigma * min_factor, sigma * max_factor, "cov_calibrated"
    # Last resort: use defaults / legacy 1.50*Sigma_r_cov upper bound only
    rM = rM if rM is not None else _COV_R_DEFAULT
    rD = rD if rD is not None else _COV_R_DEFAULT
    sigma = rM + rD
    return 0.0, sigma * legacy_fallback_factor, "cov_legacy"

def ideal_md(metal: str, donor: str) -> Optional[float]:
    """Return the ideal M-D bond length in Å, or None if pair missing."""
    return IDEAL_MD.get((metal, donor))


# -----------------------------------------------------------------------------
# Hapto-centroid lookup (Welle-5f-O)
# -----------------------------------------------------------------------------

def hapto_centroid_cutoff(metal: str, motif: str,
                          min_factor: float = HAPTO_CENTROID_MIN_FACTOR,
                          max_factor: float = HAPTO_CENTROID_MAX_FACTOR,
                          ) -> Optional[Tuple[float, float, str]]:
    """Return (d_min, d_max, source_tag) for an eta^n M-centroid distance.

    `motif` is one of: 'Cp' (cyclopentadienyl, eta5), 'Cp*' (alias for Cp),
    'Bz' (benzene, eta6), 'COT' (cyclooctatetraene, eta8), 'allyl' (eta3),
    'butadiene' (eta4), 'cyclobut' (eta4 cyclobutadiene).

    Returns None when (metal, motif) is not in HAPTO_CENTROID — callers
    should fall back to per-vertex md_cutoff() for the constituent C atoms.

    NOTE: this is intended as an OPTIONAL detector-side mode.  When enabled
    (set the env-flag DELFIN_DETECTOR_HAPTO_CENTROID=1 or pass
    `hapto_centroid=True` in the detector's `analyze_file`), the detector
    counts a single 'hapto-donor' for the eta^n ring instead of n
    individual M-C bonds — preventing CN-overcount for metallocenes and
    eta-bound polyhapto complexes.
    """
    key = (metal, motif if motif != "Cp*" else "Cp")
    d = HAPTO_CENTROID.get(key)
    if d is None:
        return None
    return d * min_factor, d * max_factor, "hapto_centroid"


def hapto_centroid_ideal(metal: str, motif: str) -> Optional[float]:
    """Return the ideal M-centroid distance in A for (metal, motif), or None."""
    key = (metal, motif if motif != "Cp*" else "Cp")
    return HAPTO_CENTROID.get(key)
