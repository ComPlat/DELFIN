"""Unit conversions, one value each, from CODATA.

Every one of these was open-coded somewhere in the tree and had drifted:
Hartree to kJ/mol appeared as 2625.499638 in the results overview and as a
second, slightly different number in the same module, while
``delfin_collector`` had a third. Two values that should be one are worse
than a wrong constant: a difference computed with each of them looks like a
chemical result.

The factors are CODATA 2018 (the 2019 SI redefinition, so the Hartree is
exactly ``m_e c^2 alpha^2``):

* 1 Hartree = 4.359 744 722 2071e-18 J
* 1 Hartree = 2625.499 639 231 kJ/mol   (E_h / (kJ mol^-1))
* 1 Hartree = 627.509 474 063 kcal/mol
* 1 Hartree = 27.211 386 245 988 eV
* 1 cal = 4.184 J exactly (thermochemical calorie, by definition)

The exact definition of the calorie (4.184 J, not 4.1868, which is the
International Table calorie) is the one thermochemistry uses and the one
DELFIN's writers already assumed.

Scope: this module is the source for the analysis and export paths in this
change. Other copies elsewhere in the tree are untouched by it and are a
later wave -- changing them silently would move published numbers without
a before/after measurement.
"""

from __future__ import annotations

#: Hartree -> kJ/mol.  CODATA 2018.
HARTREE_TO_KJ_MOL = 2625.4996394798254

#: Hartree -> kcal/mol.  CODATA 2018.
HARTREE_TO_KCAL_MOL = 627.5094740630558

#: Thermochemical calorie: 4.184 J exactly, by definition.
KCAL_TO_KJ = 4.184

#: Hartree -> eV.  CODATA 2018.
HARTREE_TO_EV = 27.211386245988

#: Bohr -> Angstrom.  CODATA 2018 (a_0 = 0.529 177 210 903 A).
#: ORCA prints Cartesian displacements in bohr and geometries in Angstrom;
#: this was open-coded in delfin/imag.py as well, and a viewer that displaces
#: a geometry needs the two ends to agree.
BOHR_TO_ANGSTROM = 0.529177210903

#: Molar gas constant in kcal/(mol K).  CODATA 2018: R = 8.314 462 618
#: J/(mol K) exactly (N_A k_B), over the thermochemical kilocalorie.
GAS_CONSTANT_KCAL_MOL_K = 8.314462618 / 4184.0


def hartree_to_kj_mol(value: float) -> float:
    """Energy in kJ/mol, from Hartree."""
    return value * HARTREE_TO_KJ_MOL


def hartree_to_kcal_mol(value: float) -> float:
    """Energy in kcal/mol, from Hartree."""
    return value * HARTREE_TO_KCAL_MOL


def kcal_to_kj(value: float) -> float:
    """Energy in kJ/mol, from kcal/mol."""
    return value * KCAL_TO_KJ


def kj_to_kcal(value: float) -> float:
    """Energy in kcal/mol, from kJ/mol.

    The inverse of :func:`kcal_to_kj` by the same exact constant, so a
    round trip returns the number it started from.
    """
    return value / KCAL_TO_KJ


def hartree_to_ev(value: float) -> float:
    """Energy in eV, from Hartree."""
    return value * HARTREE_TO_EV
