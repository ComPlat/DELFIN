"""WEDDELL2 fast-prefilter track (WEDDELL2_FAST_PREFILTER, default off).

Within one run_full call the judge calls ``_geometric_bonds(syms, P)`` from
several detectors on the SAME frame content.  Under the switch the bond graph
is memoised per frame content; with the switch off every call goes to the
uncached function exactly as before (byte-identical verdicts).

RED before the change: ``_geometric_bonds_frame`` and the memo stats do not
exist yet.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

import delfin.manta._bond_decollapse as bd  # noqa: E402
from delfin.weddell.detectors import full_verdict as FV  # noqa: E402

SWITCH = "WEDDELL2_FAST_PREFILTER"


def _embed(smiles: str):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(m)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    P = np.array(m.GetConformer().GetPositions(), float)
    return syms, P


def _reset_memo():
    assert hasattr(bd, "_bond_graph_memo_clear"), "memo clear hook is not implemented"
    bd._bond_graph_memo_clear()


def test_switch_defaults_off(monkeypatch):
    monkeypatch.delenv(SWITCH, raising=False)
    assert hasattr(bd, "_bond_graph_memo_on")
    assert bd._bond_graph_memo_on() is False


def test_switch_off_does_not_memoise(monkeypatch):
    """With the switch off the helper calls _geometric_bonds every time."""
    monkeypatch.delenv(SWITCH, raising=False)
    _reset_memo()
    syms, P = _embed("CCO")
    a = bd._geometric_bonds_frame(syms, P)
    b = bd._geometric_bonds_frame(syms, P)
    assert list(a) == list(b) == list(bd._geometric_bonds(syms, P))
    computed, hits = bd._bond_graph_memo_stats()
    assert computed == 0 and hits == 0


def test_switch_on_memoises_one_computation_per_frame(monkeypatch):
    monkeypatch.setenv(SWITCH, "1")
    _reset_memo()
    syms, P = _embed("CCO")
    ref = list(bd._geometric_bonds(syms, P))
    first = bd._geometric_bonds_frame(syms, P)
    second = bd._geometric_bonds_frame(syms, P)
    assert list(first) == ref
    assert list(second) == ref
    computed, hits = bd._bond_graph_memo_stats()
    assert computed == 1
    assert hits == 1


def test_switch_on_tracks_a_changed_frame(monkeypatch):
    """Defect present: a crushed bond changes the content key and the memo answers
    the new graph, never a stale one."""
    monkeypatch.setenv(SWITCH, "1")
    _reset_memo()
    syms, P = _embed("CCO")
    _ = bd._geometric_bonds_frame(syms, P)
    P2 = np.array(P, float)
    P2[1] = P2[0] + (P2[1] - P2[0]) * 0.3
    got = bd._geometric_bonds_frame(syms, P2)
    assert list(got) == list(bd._geometric_bonds(syms, P2))
    computed, _ = bd._bond_graph_memo_stats()
    assert computed == 2


def test_run_full_memoises_with_switch_on(monkeypatch):
    syms, P = _embed("CCO")
    monkeypatch.setenv(SWITCH, "1")
    _reset_memo()
    FV.run_full(syms, P, "CCO")
    computed_on, hits_on = bd._bond_graph_memo_stats()
    assert computed_on == 1
    assert hits_on >= 1, "the battery's repeat callers did not hit the memo"
    monkeypatch.delenv(SWITCH, raising=False)
    _reset_memo()
    FV.run_full(syms, P, "CCO")
    computed_off, hits_off = bd._bond_graph_memo_stats()
    assert computed_off == 0 and hits_off == 0


def test_full_verdict_is_byte_identical_on_and_off(monkeypatch):
    """Switch on gives the exact JSON record the switch-off battery gives."""
    syms, P = _embed("CCO")
    monkeypatch.delenv(SWITCH, raising=False)
    off = json.dumps(FV.run_full(syms, P, "CCO"), sort_keys=True, default=str)
    monkeypatch.setenv(SWITCH, "1")
    on = json.dumps(FV.run_full(syms, P, "CCO"), sort_keys=True, default=str)
    assert on == off
