"""iso_guard -- graph isomorphism for the eye's structure mappings WITHOUT the silent VF2 hang (12.10.2026).

WHY.  Four detectors map a structure onto its SMILES/crystal graph with networkx' VF2 (`GraphMatcher.is_isomorphic`):
smiles_geometry_check.ccdc_mapping, find_ml_bond_length._full_graph_mapping, conjugated_torsion._build_crystal_map,
find_isomer_coverage (SMILES -> crystal map).  VF2 has no budget.  On (pseudo-)symmetric graphs it backtracks
combinatorially:
  * one frame of ScCl2(OAsPh3)4 (twelve phenyls): the frame graph is NOT isomorphic to the SMILES graph (same
    element/degree multiset, different Weisfeiler-Lehman hash); VF2 tries the equivalent phenyl assignments before
    it can say "no" -- the eye chunk ran > 95 min at 100 % CPU (one chunk of a revalidation).
  * a Ni porphyrinoid with tBu-aryl and phenyl groups: the graphs ARE isomorphic, VF2 does not find the
    match in 400 s per frame, VF2++ finds it in < 0.01 s (one chunk of a revalidation ran into the 36 000 s wall).
No endless loop: a combinatorial explosion, exponential in the number of interchangeable groups.

WHAT (switch DELFIN_EYE_ISO_BUDGET=1; default 0 = plain VF2, byte-identical to before):
  1. VF2's own pre-checks (order, degree sequence) plus the edge count, then the Weisfeiler-Lehman hash with the
     element label.  Unequal => provably NOT isomorphic (the hash is an isomorphism invariant), so `None` is exactly
     what VF2 would have answered -- only at once.
  2. VF2 exactly as before, with a DETERMINISTIC step budget (feasibility checks, not seconds:
     EYE_ISO_VF2_STEPS, default 200 000).  Within budget: the identical mapping VF2 always returned.
  3. Budget exhausted: VF2++ (networkx vf2pp_isomorphism, label-aware ordering) decides and maps.  The mapping is
     a valid isomorphism; it may be another automorph than VF2 would have reached -- on frames where VF2 never
     returned, so no earlier reading exists to differ from.  Every such event is counted (STATS) and reported on
     stderr ("[iso_guard] ..."), never silent.
"""
import os
import sys

STATS = {"calls": 0, "wl_reject": 0, "vf2_budget_hit": 0, "vf2pp_iso": 0, "vf2pp_noniso": 0, "max_steps": 0}


def iso_budget_on():
    return os.environ.get("DELFIN_EYE_ISO_BUDGET", "0") == "1"


def _steps_budget():
    try:
        return max(1, int(os.environ.get("EYE_ISO_VF2_STEPS", "200000") or 200000))
    except Exception:
        return 200000


class _Budget(Exception):
    pass


def iso_mapping(G1, G2, label="el", mono=False):
    """Mapping {G1 node -> G2 node} of a label-preserving isomorphism (node attribute `label` equal), or None.
    Switch off: plain VF2 (GraphMatcher(G1, G2, node_match=label equality).is_isomorphic(), GM.mapping).
    mono=True (WEDDELL2 K13): a label-preserving MONOMORPHISM of G2 into G1 over all nodes (every G2 edge present in
    G1, extra G1 edges allowed; GraphMatcher.subgraph_is_monomorphic), same step budget; budget exhausted -> VF2++
    isomorphism when the edge counts are equal, else None (counted).  mono=False is the historical function."""
    from networkx.algorithms import isomorphism

    def _nm(a, b):
        return a[label] == b[label]

    if not iso_budget_on():
        GM = isomorphism.GraphMatcher(G1, G2, node_match=_nm)
        if mono:
            ok = G1.order() == G2.order() and GM.subgraph_is_monomorphic()
            return dict(GM.mapping) if ok else None
        return dict(GM.mapping) if GM.is_isomorphic() else None

    import networkx as nx
    STATS["calls"] += 1
    if mono:
        if G1.order() != G2.order() or G1.number_of_edges() < G2.number_of_edges():
            return None
    else:
        if G1.order() != G2.order() or G1.number_of_edges() != G2.number_of_edges():
            return None
        if sorted(d for _, d in G1.degree()) != sorted(d for _, d in G2.degree()):
            return None
        if nx.weisfeiler_lehman_graph_hash(G1, node_attr=label) != nx.weisfeiler_lehman_graph_hash(G2, node_attr=label):
            STATS["wl_reject"] += 1
            return None

    budget = _steps_budget()
    count = [0]

    class _GM(isomorphism.GraphMatcher):
        def syntactic_feasibility(self, G1_node, G2_node):
            count[0] += 1
            if count[0] > budget:
                raise _Budget()
            return super().syntactic_feasibility(G1_node, G2_node)

    GM = _GM(G1, G2, node_match=_nm)
    try:
        ok = GM.subgraph_is_monomorphic() if mono else GM.is_isomorphic()
        STATS["max_steps"] = max(STATS["max_steps"], count[0])
        if os.environ.get("EYE_ISO_TRACE", "0") == "1":      # calibrating the budget (diagnostic only)
            print(f"[iso_guard] steps={count[0]} n={G1.order()} iso={ok}", file=sys.stderr, flush=True)
        return dict(GM.mapping) if ok else None
    except _Budget:
        pass
    STATS["vf2_budget_hit"] += 1
    if mono and G1.number_of_edges() != G2.number_of_edges():
        STATS["mono_budget_none"] = STATS.get("mono_budget_none", 0) + 1
        print(f"[iso_guard] monomorphism > {budget} steps ({G1.order()} nodes) -> no map", file=sys.stderr, flush=True)
        return None
    m = nx.vf2pp_isomorphism(G1, G2, node_label=label)
    STATS["vf2pp_iso" if m is not None else "vf2pp_noniso"] += 1
    print(f"[iso_guard] VF2 > {budget} steps ({G1.order()} nodes) -> VF2++: "
          f"{'isomorphic' if m is not None else 'not isomorphic'}", file=sys.stderr, flush=True)
    return dict(m) if m is not None else None
