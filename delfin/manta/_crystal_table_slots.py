"""MANTA constants that read through the crystal-tables register.

Moved here from ``_energy_terms`` and ``converter_backend`` (which import them
under the same names), so those modules stay within their line budgets. The
values, their provenance notes and the order of the overrides are documented
where the constants are used; without an override each name is exactly its
default (``delfin.crystaltables.table``).
"""
from typing import Dict, Tuple

from delfin.crystaltables import table

# _energy_terms: the pi-law logistic parameters (see the note above their use there).
_TORSION_PI_LAW: Dict[str, Tuple[float, float]] = table("torsion_band._PI_LAW", default={
    "C-C": (9.00, 2.30), "C-N": (9.40, 2.00), "C-O": (6.05, 1.00),
    "C-S": (12.55, 2.85), "N-N": (5.85, 1.65),
}, source="CSD-legacy", what="pi-law logistic thr(s) parameters per pair (MANTA mirror of the torsion_band slot: one override moves both)")
_TORSION_PI_LAW_POOLED = table("torsion_band._PI_LAW_POOLED", default=(10.30, 1.95), source="CSD-legacy",
                               what="pi-law parameters pooled over all pairs (MANTA mirror of the torsion_band slot)")

# converter_backend: the interligand pair gate factor.
#    Order: the explicit DELFIN_FFFREE_INTERLIG_PAIR_FACTOR wins (read as
#    before: an empty value raises), then an override of the crystal-tables
#    slot, then the shipped 0.70; the slot's default and its export never
#    carry the variable's value, and the record names the variable.
_IL_CLASH_FACTOR = table("interlig_pair_factor", default=0.70,
                         source="COD",
                         what="interligand pair gate factor (converter_backend; DELFIN_FFFREE_INTERLIG_PAIR_FACTOR wins)",
                         env_first="DELFIN_FFFREE_INTERLIG_PAIR_FACTOR")
