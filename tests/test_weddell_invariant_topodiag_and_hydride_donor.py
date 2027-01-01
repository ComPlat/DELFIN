"""Two detector contracts, each behind a default-off switch.

* WEDDELL2_INVARIANT=1 (order-free topology diagnostic): the missing-bond
  rows carried 'd_min' where adapt_topodiag reads 'dist', so every missing
  bond was reported "d 0.0A" at the floor severity 3.0, and cat_stats was
  an empty dict, so the find_topology_diagnostic_v2 CLI printed no
  per-category lines.
* WEDDELL2_HYDRIDE_DONOR=1 (whole_system_realism's decoordination term): a
  metal whose only ligands are hydrides was called fully DECOORDINATED,
  because the donor search skipped every H.

With both switches off the shipped verdicts are untouched (Paper-1 byte
identity); the tests below pin that too. Constructed structures only.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from delfin.weddell.detectors import whole_system_anomaly as WSA
from delfin.weddell.detectors.invariant_topology import analyze_frame_invariant

pytest.importorskip("rdkit")


# --- WEDDELL2_INVARIANT ---------------------------------------------------------------

def _ethanol_torn_xv5():
    """C-C-O heavy atoms with the C-O bond torn to 3.5 A, plus H."""
    syms = ["C", "C", "O", "H", "H", "H", "H", "H", "H"]
    P = np.array([[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [5.02, 0.0, 0.0],
                  [-0.36, 1.03, 0.0], [-0.36, -0.51, 0.89], [-0.36, -0.51, -0.89],
                  [1.88, 1.03, 0.0], [1.88, -0.51, 0.89], [5.35, 0.9, 0.0]])
    return syms, P


def test_the_invariant_path_reports_the_real_distance(monkeypatch):
    from delfin.weddell.detectors.full_verdict import adapt_topodiag
    monkeypatch.setenv("WEDDELL2_INVARIANT", "1")
    syms, P = _ethanol_torn_xv5()
    rows = [f for f in adapt_topodiag(syms, P, "CCO") if f["type"] == "topodiag_missing"]
    assert rows, "the torn C-O bond must be reported"
    assert "d 3.5A" in rows[0]["detail"]
    assert rows[0]["severity"] > 3.0


def test_the_invariant_path_matches_the_ordered_path_on_an_ordered_frame(monkeypatch):
    from delfin.weddell.detectors.full_verdict import adapt_topodiag
    syms, P = _ethanol_torn_xv5()
    monkeypatch.delenv("WEDDELL2_INVARIANT", raising=False)
    ordered = adapt_topodiag(syms, P, "CCO")
    monkeypatch.setenv("WEDDELL2_INVARIANT", "1")
    invariant = adapt_topodiag(syms, P, "CCO")
    pick = [(f["type"], f["detail"], f["severity"], f["atoms"]) for f in ordered]
    assert pick == [(f["type"], f["detail"], f["severity"], f["atoms"]) for f in invariant]


def test_the_invariant_record_carries_cat_stats():
    rec = analyze_frame_invariant(["C", "C", "O"], [(0, 1, 1), (1, 2, 1)], ["C", "C", "O"],
                                  [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (5.0, 0.0, 0.0)])
    assert rec["cat_stats"] == {"organic": {"ok": 1, "missing": 1, "n": 2}}


# --- WEDDELL2_HYDRIDE_DONOR -----------------------------------------------------------

def _octahedron_xv5(metal, ligand, d):
    syms = [metal] + [ligand] * 6
    P = [[0.0, 0.0, 0.0]]
    for axis in range(3):
        for sign in (1.0, -1.0):
            v = [0.0, 0.0, 0.0]
            v[axis] = sign * d
            P.append(v)
    return syms, np.array(P)


def _decoord(rec):
    return [a for a in rec["worst_anomalies"] if a["type"] == "decoord"]


def test_a_homoleptic_hydride_is_called_decoordinated_by_default(monkeypatch):
    monkeypatch.delenv("WEDDELL2_HYDRIDE_DONOR", raising=False)
    assert _decoord(WSA.whole_system_realism(*_octahedron_xv5("Fe", "H", 1.55), top=20))


def test_with_the_switch_a_hydride_is_a_donor(monkeypatch):
    monkeypatch.setenv("WEDDELL2_HYDRIDE_DONOR", "1")
    rec = WSA.whole_system_realism(*_octahedron_xv5("Fe", "H", 1.55), top=20)
    assert not _decoord(rec)


def test_with_the_switch_a_detached_metal_is_still_decoordinated(monkeypatch):
    monkeypatch.setenv("WEDDELL2_HYDRIDE_DONOR", "1")
    # the "hydrides" are 4 A away: no M-H bond, the metal is detached
    rec = WSA.whole_system_realism(*_octahedron_xv5("Fe", "H", 4.0), top=20)
    assert _decoord(rec)


@pytest.mark.parametrize("d", [2.8, 3.0, 3.4])
def test_with_the_switch_an_h_beyond_an_m_h_bond_is_no_donor(monkeypatch, d):
    # The M-H limit is covalent(M) + covalent(H) + 0.4 A (2.13 A for Fe), not
    # the heavy-donor limit covalent(M) + 2.2 A (3.62 A for Fe): an H at
    # 2.8-3.4 A is no bond, so the metal stays detached even with the switch.
    monkeypatch.setenv("WEDDELL2_HYDRIDE_DONOR", "1")
    rec = WSA.whole_system_realism(*_octahedron_xv5("Fe", "H", d), top=20)
    assert _decoord(rec)


def test_a_complex_with_heavy_donors_reads_the_same_either_way(monkeypatch):
    syms, P = _octahedron_xv5("Co", "N", 1.95)
    syms = list(syms) + ["H"]
    P = np.vstack([P, [[0.0, 1.0, 1.0 * math.sqrt(2)]]])
    monkeypatch.delenv("WEDDELL2_HYDRIDE_DONOR", raising=False)
    off = WSA.whole_system_realism(syms, P, top=20)
    monkeypatch.setenv("WEDDELL2_HYDRIDE_DONOR", "1")
    assert WSA.whole_system_realism(syms, P, top=20) == off
