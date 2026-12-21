"""The viewer bench's judge (experiments/viewer-bench/vbench) says what protocol v1 says."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments' / 'viewer-bench'))
from vbench import geometry, irc, judge, stats  # noqa: E402


def test_convergence_levels_and_units():
    g = np.full((3, 3), 2.0e-4)
    assert judge.converged(g, 'normal') and not judge.converged(g, 'tight')
    assert judge.converged(g * judge.EH_BOHR_IN_KCAL_A, 'normal', unit='kcal/mol/A')
    g[0, 0] = 1e-2
    assert not judge.converged(g, 'normal')
    assert judge.converged(g, 'normal', free=[False, True, True])


def test_outcome_classes():
    a = frozenset({(0, 1)})
    assert judge.outcome(a, frozenset(), 0, 0, 0) == 'TORN'
    assert judge.outcome(a, a, 0.05, 0.0, 0.02) == 'SAME'
    assert judge.outcome(a, a, -1.0, 0.0, 0.5) == 'LOWER'
    assert judge.outcome(a, a, 2.0, 0.0, 0.5) == 'HIGHER'
    assert judge.outcome(a, a, 0.05, 0.0, 0.8) == 'SAME-ENERGY-OTHER-PLACE'


def test_a_changed_graph_is_judged_against_the_reference():
    s, r, o = frozenset({(0, 1)}), frozenset({(1, 2)}), frozenset({(0, 2)})
    assert judge.torn_kind(s, s, r) == 'KEPT'
    assert judge.torn_kind(s, r, r) == 'HEALED'
    assert judge.torn_kind(r, o, r) == 'BROKEN'
    assert judge.torn_kind(s, o, r) == 'OTHER'
    assert judge.torn_kind(s, o, None) == 'UNKNOWN'


def test_saddle_classes():
    r, p, o = frozenset({(0, 1)}), frozenset({(1, 2)}), frozenset({(0, 2)})
    assert judge.saddle(None, None, r, p) == 'FAILED'
    assert judge.saddle([-300, 50], [r, p], r, p, 0.05) == 'CORRECT'
    assert judge.saddle([-300, 50], [p, r], r, p, 0.6) == 'OTHER-SADDLE-SAME-ENDS'
    assert judge.saddle([-300, 50], [r, o], r, p) == 'WRONG-REACTION'
    assert judge.saddle([-300, -120], [r, p], r, p) == 'NOT-A-SADDLE'
    assert judge.saddle([-30, 50], [r, p], r, p) == 'NOT-A-SADDLE'
    assert judge.is_minimum([-10, 30]) and not judge.is_minimum([-25])


def test_symmetric_rmsd_sees_through_a_methyl_turn():
    pytest.importorskip('rdkit')
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles('CC'))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    x = m.GetConformer().GetPositions()
    # Rotate one methyl by 120 degrees about the C-C axis: same structure,
    # hydrogens renumbered.
    c0, c1 = x[0], x[1]
    axis = (c1 - c0) / np.linalg.norm(c1 - c0)
    t = 2 * math.pi / 3
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K
    y = x.copy()
    for i, a in enumerate(m.GetAtoms()):
        if a.GetSymbol() == 'H' and a.GetNeighbors()[0].GetIdx() == 1:
            y[i] = c1 + R @ (x[i] - c1)
    plain = geometry.kabsch_rmsd(x, y)
    best, how = geometry.symmetric_rmsd(sym, x, y)
    assert how == 'symmetric'
    assert plain > 0.3 and best < 0.01


def test_the_followers_reach_both_wells_of_a_double_well():
    # E = (x^2 - 1)^2 + y^2 for one 'atom' moving in x and y; saddle at 0.
    def eg(p):
        p = np.asarray(p, float).reshape(-1, 3)
        x, y = p[0, 0], p[0, 1]
        e = (x * x - 1) ** 2 + y * y
        g = np.zeros_like(p)
        g[0, 0] = 4 * x * (x * x - 1)
        g[0, 1] = 2 * y
        return e, g
    a, b = irc.follow(np.zeros((1, 3)), np.array([[1.0, 0, 0]]), eg, [1.0],
                      push=0.05, step=0.05, gtol=1e-6)
    assert sorted([round(a[0, 0], 2), round(b[0, 0], 2)]) == [-1.0, 1.0]


def test_statistics_match_known_values():
    lo, hi = stats.wilson(16, 21)
    assert abs(lo - 0.549) < 0.01 and abs(hi - 0.897) < 0.01
    assert abs(stats.mcnemar_exact(1, 9) - 0.0215) < 1e-3
    r1 = stats.paired_median_ratio([10, 20, 30, 40], [5, 10, 15, 20])
    r2 = stats.paired_median_ratio([10, 20, 30, 40], [5, 10, 15, 20])
    assert r1 == r2 and r1['median'] == 0.5


def test_bond_graph_is_the_editors_rule():
    sym = ['C', 'C']
    assert geometry.bond_graph(sym, [[0, 0, 0], [1.54, 0, 0]]) == frozenset({(0, 1)})
    assert geometry.bond_graph(sym, [[0, 0, 0], [2.2, 0, 0]]) == frozenset()
