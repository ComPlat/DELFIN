"""_bond_criterion -- THE ONE source for the question: does this bond exist?

WHY THIS EXISTS (14.08.2026, an audit of the eye's constants).
The most fundamental question of the whole system was answered in the eye under
**41 different names**, and moreover in TWO INCOMPATIBLE CONVENTIONS:

    additive         d < Sigma_cov + t     t = 0.08 / 0.3 / 0.4 / 0.45 / 0.5 /
                                               0.55 / 0.6 / 0.77 / 0.85  Angstrom
    multiplicative   d < f * Sigma_cov     f = 1.05 / 1.1 / 1.15 / 1.2 / 1.3 / 1.4 /
                                               1.45 / 1.46 / 1.5 / 1.85 / 1.9 / 1.95 / 2.7 / 2.8

Five names carried DIFFERENT values in different files.  `BOND_TOL` is 0.45 in
one place and 1.30 in another -- the first is ADDED, the second MULTIPLIED.
The same name does not mean the same thing.

HOW FAR THIS DIVERGES (Sigma from Pyykko radii):

    H-H    Sigma 0.62   1.30*S 0.81   S+0.40 1.02   difference -0.21
    C-C    Sigma 1.52   1.30*S 1.98   S+0.40 1.92   difference +0.06
    Fe-N   Sigma 2.23   1.30*S 2.90   S+0.40 2.63   difference +0.27
    Fe-I   Sigma 2.91   1.30*S 3.78   S+0.40 3.31   difference +0.47
    U-I    Sigma 3.35   1.30*S 4.35   S+0.40 3.75   difference +0.60

For short bonds the additive rule is wider, for long bonds the multiplicative one --
and METAL COMPLEXES LIVE AT THE LONG END.  0.27 Angstrom on an Fe-N bond is the
difference between "bonded" and "not bonded" for a considerable share of the
borderline cases.

WHY MULTIPLICATIVE WITH 1.30 WINS.  Not a matter of taste: the BUILDER computes it
that way (`_bond_decollapse._MD_FACTOR = 1.30`, `_geometric_bonds`).  An eye that
determines the molecular graph differently from the builder does not disagree with
it about QUALITY but about WHICH ATOMS ARE CONNECTED -- the most fundamental
disagreement possible between the two.  Physically it is also better founded: the
tolerance of a bond length scales WITH the bond length.

⚠ THIS ERROR IS THE SAME IN BOTH A/B ARMS.  It is a CONSTANT and not a test, and it
vanishes in every difference -- no A/B in the world finds it.  Exactly like the
SPY-5 vertex error from the same day.
"""
from __future__ import annotations

import os

# ===== THE NUMBER.  One place, one convention. =====
# Sweepable, so that it is MEASURABLE and does not become an assertion again.
BOND_FACTOR = float(os.environ.get("WEDDELL_BOND_FACTOR", "1.30"))

# Default covalent radius for elements without a table entry.
# ⚠ THIS TOO WAS INCONSISTENT: `COV_R_DEFAULT` appears in the eye as 1.5 AND as 0.77.
# 0.77 is the carbon radius -- as a default for an UNKNOWN element that is too small,
# because unknown here almost always means "heavy metal".  1.5 is the conservative
# choice (rather see one bond too many than one too few), and an eye that OVERLOOKS
# a bond reports a torn ligand as intact.
COV_R_DEFAULT = float(os.environ.get("WEDDELL_COV_R_DEFAULT", "1.5"))


def bond_cutoff(r_a: float, r_b: float) -> float:
    """Cutoff distance below which two atoms count as bonded."""
    return BOND_FACTOR * (r_a + r_b)


def is_bonded(d: float, r_a: float, r_b: float) -> bool:
    """The one bond question.  `d` in Angstrom, `r_*` covalent radii."""
    return d < bond_cutoff(r_a, r_b)


def additive_to_factor(tol: float, sigma_ref: float = 1.52) -> float:
    """What an ADDITIVE threshold means multiplicatively -- for the migration.

    `sigma_ref` defaults to the C-C sum (1.52), because the old additive thresholds
    were recognisably calibrated on it.  Example: t = 0.40 corresponds to a factor
    of 1.26 at C-C -- but only there.  At Fe-I the same t would correspond to a
    factor of 1.14, and EXACTLY THIS spread is the error that the additive
    convention carries into metal complexes.

    The function is a TRANSLATION AID, not a recommendation: whoever migrates should
    see how far their old value deviates from the common one -- not keep it.
    """
    return (sigma_ref + tol) / sigma_ref


def factor_to_additive(factor: float, sigma_ref: float = 1.52) -> float:
    """Reverse direction of :func:`additive_to_factor`, same limitation."""
    return (factor - 1.0) * sigma_ref
