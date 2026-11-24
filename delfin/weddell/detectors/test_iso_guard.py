"""Tests for iso_guard (DELFIN_EYE_ISO_BUDGET, 12.10.2026).  Run: python -m pytest delfin/weddell/detectors/test_iso_guard.py
Synthetic (no crystal data): a graph shaped like ScCl2(OAsPh3)4 -- four hubs with three six-rings each --, once
renumbered isomorphically, once with a moved ring bond (same degree multiset, not isomorphic)."""
import os
import random
import sys
import time

import networkx as nx                                   # noqa: E402
from networkx.algorithms import isomorphism             # noqa: E402
from delfin.weddell.detectors import iso_guard  # noqa: E402


def _hub_graph(n_hubs=4, rings=3):
    G = nx.Graph(); k = 0
    for h in range(n_hubs):
        hub = k; G.add_node(hub, el="As"); k += 1
        o = k; G.add_node(o, el="O"); G.add_edge(hub, o); k += 1
        for _ in range(rings):
            ring = list(range(k, k + 6)); k += 6
            for a in ring:
                G.add_node(a, el="C")
            for i in range(6):
                G.add_edge(ring[i], ring[(i + 1) % 6])
            G.add_edge(hub, ring[0])
    return G


def _relabel(G, seed=7):
    nodes = list(G.nodes()); perm = nodes[:]; random.Random(seed).shuffle(perm)
    return nx.relabel_nodes(G, dict(zip(nodes, perm)), copy=True)


def _broken(G):
    """Not isomorphic with the same degree and element multiset: in one ring the para bond 3-4 is replaced by a
    bond 3-4' into the neighbouring ring and vice versa (two rings fuse into one twelve-membered ring)."""
    H = G.copy()
    r1 = [n for n in H if H.nodes[n]["el"] == "C"][:6]
    r2 = [n for n in H if H.nodes[n]["el"] == "C"][6:12]
    H.remove_edge(r1[3], r1[4]); H.remove_edge(r2[3], r2[4])
    H.add_edge(r1[3], r2[4]); H.add_edge(r2[3], r1[4])
    return H


def _is_valid_iso(G1, G2, m, label="el"):
    if m is None or len(m) != G1.order() or len(set(m.values())) != G2.order():
        return False
    if any(G1.nodes[a][label] != G2.nodes[b][label] for a, b in m.items()):
        return False
    return all(G2.has_edge(m[a], m[b]) for a, b in G1.edges()) and G1.number_of_edges() == G2.number_of_edges()


def test_off_is_plain_vf2(monkeypatch):
    monkeypatch.delenv("DELFIN_EYE_ISO_BUDGET", raising=False)
    G = _hub_graph(2, 2); H = _relabel(G)
    GM = isomorphism.GraphMatcher(G, H, node_match=lambda a, b: a["el"] == b["el"])
    assert GM.is_isomorphic()
    assert iso_guard.iso_mapping(G, H) == dict(GM.mapping)


def test_on_within_budget_identical_mapping(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    G = _hub_graph(2, 2); H = _relabel(G)
    GM = isomorphism.GraphMatcher(G, H, node_match=lambda a, b: a["el"] == b["el"])
    assert GM.is_isomorphic()
    assert iso_guard.iso_mapping(G, H) == dict(GM.mapping)


def test_on_wl_rejects_noniso_fast(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    G = _hub_graph(4, 3); H = _relabel(_broken(G))
    assert sorted(d for _, d in G.degree()) == sorted(d for _, d in H.degree())
    t = time.time()
    assert iso_guard.iso_mapping(G, H) is None
    assert time.time() - t < 5.0


def test_on_budget_exhausted_falls_back_to_vf2pp(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    monkeypatch.setenv("EYE_ISO_VF2_STEPS", "5")   # budget deliberately small: the VF2++ branch must take over
    G = _hub_graph(4, 3); H = _relabel(G, seed=11)
    before = iso_guard.STATS["vf2_budget_hit"]
    m = iso_guard.iso_mapping(G, H)
    assert iso_guard.STATS["vf2_budget_hit"] == before + 1
    assert _is_valid_iso(G, H, m)


def test_budget_is_deterministic(monkeypatch):
    monkeypatch.setenv("DELFIN_EYE_ISO_BUDGET", "1")
    monkeypatch.setenv("EYE_ISO_VF2_STEPS", "5")
    G = _hub_graph(4, 3); H = _relabel(G, seed=3)
    assert iso_guard.iso_mapping(G, H) == iso_guard.iso_mapping(G, H)
