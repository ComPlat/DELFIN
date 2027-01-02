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

import math

#: Hartree -> kJ/mol.  CODATA 2018.
HARTREE_TO_KJ_MOL = 2625.4996394798254

#: Hartree -> kcal/mol.  CODATA 2018.
HARTREE_TO_KCAL_MOL = 627.5094740630558

#: Thermochemical calorie: 4.184 J exactly, by definition.
KCAL_TO_KJ = 4.184

#: Hartree -> eV.  CODATA 2018.
HARTREE_TO_EV = 27.211386245988

#: Bohr -> Angstrom.  CODATA 2018 (a_0 = 0.529 177 210 903 A).
#: Cross-checked against ORCA 6.1.1's own units table (manual sec. 10.3:
#: ``1 a0 = 0.5291772083 A``), which prints coarser, older display values;
#: CODATA 2018 is the source of record, not a rival definition to split with
#: the ORCA table.
#: ORCA prints Cartesian displacements in bohr and geometries in Angstrom;
#: this was open-coded in delfin/imag.py as well, and a viewer that displaces
#: a geometry needs the two ends to agree.
BOHR_TO_ANGSTROM = 0.529177210903

#: Molar gas constant in kcal/(mol K).  CODATA 2018: R = 8.314 462 618
#: J/(mol K) exactly (N_A k_B), over the thermochemical kilocalorie.
GAS_CONSTANT_KCAL_MOL_K = 8.314462618 / 4184.0

#: ln(10), the factor between a natural and a decimal logarithm
#: (log10 K = ln K / ln 10).  Exact to double precision; the rounded 2.303
#: that stood in the log K formulas is 1.8e-4 relative away from it.
LN10 = math.log(10.0)


class UnitError(ValueError):
    """A unit that is missing, unknown, ambiguous or of the wrong dimension.

    The one refusal class BOTH unit tables raise -- ``delfin/lab/units.py``
    (the lab safety kernel's closed table) and
    ``delfin/ontology/core/units.py`` (the SI mechanism a Quantity is
    registered under) -- so one ``except`` catches a refusal from either, and
    ``lab.UnitError is ontology.UnitError`` is pinned by
    tests/test_the_units_share_one_conversion_mechanism.py. It lives here for
    the same reason as :func:`affine` below, which names the import rule the
    two tables have to honour; it used to be defined in ``delfin/lab/units.py``
    and imported by the ontology core from there, which made the neutral core
    depend on one domain."""


def hartree_to_kj_mol(value: float) -> float:
    """Energy in kJ/mol, from Hartree."""
    return value * HARTREE_TO_KJ_MOL


def affine(value: float, from_factor: float, from_offset: float,
           to_factor: float, to_offset: float) -> float:
    """``value`` on one affine scale, expressed on another.

    Both DELFIN unit tables state a unit as ``base = value * factor + offset``:
    ``delfin/lab/units.py`` (the lab safety kernel's closed set of setpoints
    and readings) and ``delfin/ontology/core/units.py`` (the SI codes a
    quantity is registered under). The tables are different on purpose and
    stay different -- ``K`` is the lab's degC-based reading and the ontology's
    SI base, ``g`` is a base unit in one and 1e-3 kg in the other, and the lab
    refuses ``C``/``m`` where the ontology reads coulomb and metre. What the
    two shared was this arithmetic, written out twice; this is the one copy.

    It lives here rather than in either table because the ONTOLOGY CORE may
    import only itself and this leaf module (see
    ``tests/test_the_ontology_core_names_no_domain_vocabulary.py``), and this
    module is a leaf that imports nothing from ``delfin`` -- so ``lab.units``
    can reach it without either package depending on the other.

    The DIMENSION check is deliberately not here: this function sees five
    numbers and never a dimension, so each table refuses a cross-dimension
    conversion itself, with its own symbol names in the message. A
    ``to_factor`` of 0 would divide by zero, and no registered unit has one.
    """
    return (float(value) * from_factor + from_offset - to_offset) / to_factor


def ratio(delta: float, from_factor: float, to_factor: float) -> float:
    """A DIFFERENCE on one linear scale, expressed on another (no offset).

    The pair to :func:`affine`: a temperature INTERVAL or an energy difference
    is not a point on a scale, so the offset does not apply and only the
    factors do. It was written out twice, in the same two modules that shared
    :func:`affine`:

        delfin/lab/units.py::convert_delta      -> float(delta) * a.factor / b.factor
        delfin/ontology/core/units.py::convert_delta -> float(delta) * a.factor / b.factor

    It lives beside :func:`affine` for the same reason: the ontology core may
    import only itself and this leaf module, and this module is a leaf, so
    both tables reach it without either package depending on the other.

    As with :func:`affine`, the DIMENSION check is deliberately not here --
    this function sees three numbers and never a dimension, so each table
    refuses a cross-dimension difference itself, in its own vocabulary.
    """
    return float(delta) * from_factor / to_factor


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
