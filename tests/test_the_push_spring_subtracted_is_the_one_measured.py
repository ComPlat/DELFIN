"""The restraint spring this package subtracts, measured on its real shape.

Control for tests/test_a_push_ends_in_a_checked_saddle.py: it must pass on
the base AND on the branch, because the push's pricing rests on
:func:`gfn_optimize.restraint_energy` behaving on a ``mode='push'`` entry the
way the editor's loop found it behaves (the residue agreeing with an
unconstrained single point). If this test fails, the push_ts numbers are
wrong for a reason outside push_ts.
"""

import math


def test_a_push_entrys_spring_is_the_k_d_squared_the_editor_subtracts():
    from delfin.dashboard import gfn_optimize as gfn

    def value_in(xyz, entry):
        rows = [line.split() for line in gfn.atom_lines(xyz)]
        i, j = [int(a) for a in entry['atoms']]
        return math.dist([float(x) for x in rows[i][1:4]],
                         [float(x) for x in rows[j][1:4]])

    # H2 with its bond held a reach past where it stands: the same entry
    # shape _push_once hands optimize_with_gfn (mode 'push', its own force).
    stretched = ("2\n\n"
                 "H 0.0 0.0 0.0\n"
                 "H 1.5 0.0 0.0\n")
    held = [{'kind': 'distance', 'atoms': [0, 1], 'mode': 'push',
             'value': 2.5, 'force': gfn.push_constant(8.0)}]
    bias = gfn.restraint_energy(stretched, held, value_in)
    # push_constant(8.0) is k whose ceiling over PUSH_REACH is 8 kcal/mol/A,
    # so at the measured gap d = 1.0 A the spring is 0.5 * 8 * 1^2 = 4 kcal.
    # Measured on this code: 3.99999983 -- the residue of the Bohr conversion,
    # which is why the editor trusts the subtraction to 0.0000 kcal/mol.
    import pytest
    kcal = bias * 627.509474063
    assert kcal == pytest.approx(4.0, abs=1e-5)
    # No push on it: no spring, not None -- so a caller can always subtract.
    assert gfn.restraint_energy(stretched, [], value_in) == 0.0
