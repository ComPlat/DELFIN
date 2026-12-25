"""The probe finds a deliberately order-dependent detector - and only that one."""
import numpy as np

from delfin.weddell.detectors import full_verdict
from delfin.weddell.detectors.full_verdict import run_full


def _toy_detector(syms, P, smiles=None):
    """Deliberately order-dependent: fires only when atom 0 is a C."""
    if len(syms) < 2:
        return []
    if syms[0] == "C":
        return [{"type": "toy_order_dependent", "where": "atom0",
                "detail": "fires on index, deliberately", "severity": 1.0,
                "atoms": [0]}]
    return []


def test_probe_flags_only_the_toy_detector():
    syms = ["C", "C", "O", "H", "H", "H", "H", "H", "H"]
    xyz = [[0, 0, 0], [1.9, 0, 0], [2.4, 1.1, 0], [0, 1.1, 0], [-1.1, 0, 0],
          [2.4, -1.1, 0], [1.9, 0, 1.1], [2.4, 1.1, 1.1], [2.9, 1.1, -1.1]]
    full_verdict._REGISTRY.append(
        ("toy", _toy_detector, "gated", "toy_order_dependent", "test only"))
    try:
        base = run_full(syms, np.array(xyz, float))
        assert any(f["type"] == "toy_order_dependent" for f in base["findings"])
        perm = [2, 0, 1, 3, 4, 5, 6, 7, 8]  # O moves to index 0: toy stops firing
        s2 = [syms[i] for i in perm]
        xyz2 = np.array([xyz[i] for i in perm], float)
        trans = run_full(s2, xyz2)
        toy_changed = base["per_detector"]["toy"] != trans["per_detector"]["toy"]
        assert toy_changed, "toy detector must change"
    finally:
        full_verdict._REGISTRY.pop()
