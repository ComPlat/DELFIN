"""The Submit tab fills the CONTROL's charge from the SMILES (df-charge-auto).

When the input is a SMILES, the CONTROL's charge is filled from the SMILES's
formal charges -- with the same routine the constructor funnel uses
(``_derive_charge_from_smiles`` in ``delfin/guppy_sampling.py``), not a
second rule. A charge the user typed stays; an unparseable SMILES leaves the
placeholder so the existing message explains what to enter; an XYZ input
keeps today's behaviour.
"""

from delfin.dashboard import tab_submit


def test_neutral_smiles_charge_is_zero():
    assert tab_submit._get_smiles_charge('C') == 0


def test_cationic_smiles_charge():
    assert tab_submit._get_smiles_charge('[N+]') == 1


def test_anionic_complex_charge():
    # Cd(II) bound to an N+ centre: -2 + 1 = -1.
    assert tab_submit._get_smiles_charge('[Cd-2]-[N+]') == -1


def test_unparseable_smiles_signals_ambiguous_not_zero():
    # The placeholder stays when the SMILES cannot be parsed: the routine
    # must not answer 0, which would read as a neutral system.
    assert tab_submit._get_smiles_charge('definitely not a SMILES') is None


def test_a_user_typed_charge_stays():
    # A batch line (or CONTROL) with its own charge= is never overwritten.
    assert tab_submit._needs_smiles_charge('charge=2\n', {'charge': '2'}) is False
    assert tab_submit._needs_smiles_charge('charge=[CHARGE]\n', {}) is True
