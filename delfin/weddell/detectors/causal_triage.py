#!/usr/bin/env python3
"""causal_triage — the eye's UNDERSTANDING layer: ROOT vs. CASCADE.

The battery (`whole_system_realism` + `full_verdict.run_full`) SEES every anomaly and
localises it to atoms.  But when many axes fire at once they are NOT independent — the axes
form a physical CAUSAL chain:

    topology -> bond-length -> hybridisation/local-geom -> coordination-polyhedron
             -> metal-position -> steric-clash   (protons ride on the heavy frame)

A wrong topology poisons every downstream geometry; a stretched bond pyramidalises the sp2
centre it belongs to; a distorted polyhedron pushes the metal out of the pi-plane.  "The
construction must fix the ROOT (the bond length / the polyhedron), then the
SYMPTOMS (metal-in-plane) resolve by themselves" (user 2026-07-15).

This layer takes the localized findings from `full_verdict.run_full` and, per co-located
REGION (a connected set of findings that share atoms), reports:
  * the ROOT      — the most-UPSTREAM axis that actually fired in that region, localised, and
  * the CASCADE   — the downstream consequences that the root plausibly caused.
So the eye does not just SEE the anomalies but UNDERSTANDS how they connect, and the loop can
react to the ROOT (attribute the region to one cause) instead of double-counting a root and
all of its symptoms.  It also yields a ROOT-AWARE gate score: root_severity + a discounted
sum of the cascade, so a build that removes a root (collapsing its whole cascade) shows a
clear, attributable improvement.

License-clean, reference-free, NO new dependency: consumes the in-memory findings list that
`run_full` already produces (each `{type, where, detail, severity, atoms:[int], sources:[],
types:[], hard:bool}`).  Byte-neutral to the score: it only READS findings, adds a section.
"""
from __future__ import annotations

# ---------------------------------------------------------------------------
# the causal DAG — every axis maps to a LAYER; lower layer = more UPSTREAM = closer to root.
# A defect in layer L can CAUSE defects in layers > L within the same atomic region, never the
# reverse.  Completeness (isomer/conformer/stereo) is ORTHOGONAL (a MANIFOLD property, not a
# frame-geometry cause) -> its own layer 9, never a frame root.
# ---------------------------------------------------------------------------
L_TOPOLOGY = 0    # connectivity wrong -> poisons ALL downstream geometry
L_BOND = 1        # bond length wrong (stretched / collapsed / torn / M-D)
L_HYB = 2         # local hybridisation / geometry wrong (pyramidal sp2, sp3-linear, ring pucker, angle)
L_POLY = 3        # coordination polyhedron wrong (CShM, coord-angle, chelate plane)
L_METALPOS = 4    # metal placed wrong (in pi-plane, donor mis-direction) -- downstream of poly+bond
L_STERIC = 5      # steric clash -- usually a LEAF symptom
L_PROTON = 6      # proton placement -- rides on the heavy frame, usually a leaf
L_OTHER = 8
L_COMPLETE = 9    # orthogonal (manifold completeness), never a frame-geometry root

_LAYER_NAME = {
    L_TOPOLOGY: "topology", L_BOND: "bond-length", L_HYB: "hybridisation/local-geom",
    L_POLY: "coordination-polyhedron", L_METALPOS: "metal-position", L_STERIC: "steric-clash",
    L_PROTON: "proton", L_OTHER: "other", L_COMPLETE: "completeness",
}

# ordered (prefix, layer) rules — the FIRST rule whose prefix matches a finding type string wins,
# so MORE-SPECIFIC prefixes are listed before their generic parents (hapto_decoord before hapto_).
_LAYER_RULES = [
    # ---- L0 topology (deepest root: wrong connectivity) ----
    ("topoloss", L_TOPOLOGY), ("topodiag", L_TOPOLOGY), ("smiles_topology", L_TOPOLOGY),
    ("mdbreak", L_TOPOLOGY), ("bridging_drift", L_TOPOLOGY), ("cyclometal", L_TOPOLOGY),
    ("stereo_cip", L_TOPOLOGY), ("mm_distance", L_TOPOLOGY), ("core_explode", L_TOPOLOGY),
    ("core_decoord", L_TOPOLOGY), ("coordgeom_decoord", L_TOPOLOGY),
    ("geomfault_fragmented", L_TOPOLOGY), ("geomfault_isolated", L_TOPOLOGY),
    # ---- L1 bond-length ----
    ("core_bond", L_BOND), ("core_torn", L_BOND), ("core_md", L_BOND),
    ("geomfault_overstretch", L_BOND), ("geomfault_collision", L_BOND),
    ("severe_overlap", L_BOND), ("metal_overlap", L_BOND), ("metal_hydride", L_BOND),
    ("xh_stretch", L_BOND), ("xh_collision", L_BOND), ("xh_orphan", L_BOND),
    ("tmc_", L_BOND), ("aromatic_bla", L_BOND), ("ligspec_carbonyl", L_BOND),
    # ---- L2 hybridisation / local geometry ----
    ("pyramidal_sp2", L_HYB), ("core_planar", L_HYB), ("core_sp3donor", L_HYB),
    ("core_angle", L_HYB), ("core_termgroup", L_HYB), ("sp3_flattened", L_HYB),
    ("sp3c_donor_linear", L_HYB), ("donor_local_geom_linear", L_HYB), ("methyl_broken", L_HYB),
    ("hrealism_", L_HYB), ("aromatic_homa", L_HYB), ("nitrate_broken", L_HYB),
    ("h_anomaly_arom_oop", L_HYB), ("h_anomaly_methyl", L_HYB), ("h_anomaly_sp3", L_HYB),
    ("ligspec_", L_HYB), ("smiles_", L_HYB),
    # ---- L3 coordination polyhedron ----
    ("core_coord", L_POLY), ("core_geom", L_POLY), ("coordangle_rmsd", L_POLY),
    ("chelate_oop", L_POLY), ("donor_collapse", L_POLY), ("mdangle_unphysical", L_POLY),
    ("hapto_slip", L_POLY), ("hapto_cc_irregular", L_POLY), ("hapto_nonplanar", L_POLY),
    # ---- L4 metal-position ----
    ("metal_in_pi_plane", L_METALPOS), ("pi_face_slip", L_METALPOS), ("sp2_donor", L_METALPOS),
    ("mddir_", L_METALPOS), ("hapto_decoord", L_METALPOS),
    # ---- L5 steric clash (leaf symptom) ----
    ("core_clash", L_STERIC), ("intclash_pair", L_STERIC), ("hapto_substituent_clash", L_STERIC),
    ("donor_h_fold", L_STERIC), ("donor_lone_pair_clash", L_STERIC), ("severe_atom", L_STERIC),
    # ---- L6 proton ----
    ("core_hhclash", L_PROTON), ("core_hclash", L_PROTON), ("xh_hh_clash", L_PROTON),
    ("xh_mhydride", L_PROTON), ("h_axis_", L_PROTON), ("h_anomaly_", L_PROTON),
    ("donor_h", L_PROTON), ("hclash", L_PROTON), ("hhclash", L_PROTON),
    # ---- L9 completeness (orthogonal) ----
    ("isomer", L_COMPLETE), ("conformer", L_COMPLETE), ("stereo_geom", L_COMPLETE),
    # ===== GAP CLOSURE 2026-08-11 =====
    # Measured over one evaluation run (9586 systems, 455785 findings): **32221 findings** matched NO
    # prefix above and fell through to L_OTHER = 8.  That is not harmless.  `_layer_of` takes the
    # SMALLEST matching layer, and the triage picks as root the most upstream finding of a
    # region -- a finding on layer 8 can therefore **by construction never become a root** and is
    # always discounted as cascade.  Every root statistic was distorted by this, including the one
    # we are about to use to decide where the next construction work starts.
    # Largest single item: `bond_too_short` with **25537 frames** -- the fourth-largest finding type
    # of the whole census, pure bond length according to its own docstring, and still unclassified.
    # With this line L1 grows by 29 %.
    #
    # WARNING: where the name is unambiguous, so is the assignment.  Where it is not, the reasoning
    # is given alongside, so that a later reader can revise it instead of inheriting it unchecked:
    ("bond_too_short", L_BOND),      # pure bond length, like core_bond / xh_stretch
    ("hapto_ch_broken", L_BOND),     # a BROKEN C-H bond; the remaining hapto_* rules
                                     # concern position (L_POLY) or detachment (L_METALPOS), not length
    ("ml_asym", L_BOND),             # asymmetry of the METAL-LIGAND LENGTHS (trans influence,
                                     # radial outliers) -- the same quantity as core_md
    ("conj_torsion", L_HYB),         # twisted conjugated torsion = local geometry,
                                     # next to pyramidal_sp2 and core_planar
    ("proton_", L_PROTON),           # covers proton_valence_impossible / _extra_H / _missing_H
    ("ring_pierced", L_TOPOLOGY),    # a pierced ring is a connectivity catastrophe,
                                     # not a geometry deviation
]


def _layer_of(finding):
    """The most-UPSTREAM layer among the finding's own type + every merged source/type string.
    A finding that several detectors agree on takes the deepest (smallest) layer any of them
    implies, so a bond+pyramidal co-detection is treated as bond-rooted."""
    cands = [finding.get("type", "")]
    cands += [str(t) for t in finding.get("types", []) or []]
    cands += [str(s) for s in finding.get("sources", []) or []]
    best = L_OTHER
    for t in cands:
        t = str(t)
        for pref, lay in _LAYER_RULES:
            if t.startswith(pref):
                if lay < best:
                    best = lay
                break
    return best


def _atoms(f):
    return sorted({int(x) for x in (f.get("atoms") or []) if x is not None})


class _UF:
    """union-find over finding indices."""
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def _cluster_regions(findings):
    """Connected components of findings that SHARE >=1 atom.  Findings with no atoms
    (structure-level, e.g. topoloss) are each their own singleton region."""
    n = len(findings)
    uf = _UF(n)
    atom_to_fis = {}
    for i, f in enumerate(findings):
        for a in _atoms(f):
            atom_to_fis.setdefault(a, []).append(i)
    for a, fis in atom_to_fis.items():
        for j in fis[1:]:
            uf.union(fis[0], j)
    comps = {}
    for i in range(n):
        comps.setdefault(uf.find(i), []).append(i)
    return list(comps.values())


# fraction of a cascade finding's severity that still counts once its ROOT is credited.
# (A symptom is not free — an unphysical clash is real — but it is not an INDEPENDENT defect;
# most of its "badness" is the root's.  Tunable; 0.35 keeps clean-CCDC ordering intact.)
_CASCADE_DISCOUNT = 0.35


def triage(findings):
    """Group localized findings into causal REGIONS and, per region, name the ROOT (the most
    upstream axis that fired) and its CASCADE (downstream consequences).  Returns:

      {
        "n_regions": int,
        "roots": [ {                      # one per region, most-severe region first
            "root": {type, where, detail, severity, atoms, layer, layer_name},
            "cascade": [ {type, where, severity, layer, layer_name}, ... ],  # layer-ordered
            "region_atoms": [int, ...],
            "n_findings": int,
            "root_severity": float,
            "region_severity": float,       # root + discounted cascade (root-aware)
            "explain": "bond-length C36-N35 (root) -> hybridisation C36 -> ...",
        }, ... ],
        "n_root_defects": int,              # independent roots (regions with >=1 hard finding)
        "root_gate_score": float,           # sum of region_severity over HARD regions
        "worst_root": {...} | None,
      }
    Only findings themselves drive this; the numeric realism SCORE is untouched."""
    regs = _cluster_regions(findings)
    out_regions = []
    for fis in regs:
        items = []
        for i in fis:
            f = findings[i]
            items.append((_layer_of(f), float(f.get("severity", 0.0)), f))
        # ROOT = most upstream layer; tie-break by higher severity
        items.sort(key=lambda t: (t[0], -t[1]))
        root_layer, root_sev, root_f = items[0]
        cascade = items[1:]
        # region severity: root + discounted cascade (a symptom is not an independent defect)
        region_sev = round(root_sev + _CASCADE_DISCOUNT * sum(s for _, s, _ in cascade), 3)
        region_atoms = sorted({a for _, _, f in items for a in _atoms(f)})
        any_hard = any(bool(f.get("hard")) for _, _, f in items)
        chain = [f"{_LAYER_NAME[root_layer]} {root_f.get('where', '')}"]
        for lay, _s, f in cascade:
            chain.append(f"{_LAYER_NAME[lay]} {f.get('where', '')}")
        out_regions.append({
            "root": {"type": root_f.get("type"), "where": root_f.get("where", ""),
                     "detail": root_f.get("detail", ""), "severity": round(root_sev, 3),
                     "atoms": _atoms(root_f), "layer": root_layer,
                     "layer_name": _LAYER_NAME[root_layer]},
            "cascade": [{"type": f.get("type"), "where": f.get("where", ""),
                         "severity": round(s, 3), "layer": lay, "layer_name": _LAYER_NAME[lay]}
                        for lay, s, f in cascade],
            "region_atoms": region_atoms, "n_findings": len(items),
            "root_severity": round(root_sev, 3), "region_severity": region_sev,
            "any_hard": any_hard,
            "explain": " -> ".join(chain[:6]),
        })
    out_regions.sort(key=lambda r: -r["region_severity"])
    hard_regions = [r for r in out_regions if r["any_hard"]]
    return {
        "n_regions": len(out_regions),
        "roots": out_regions,
        "n_root_defects": len(hard_regions),
        "root_gate_score": round(sum(r["region_severity"] for r in hard_regions), 3),
        "worst_root": out_regions[0] if out_regions else None,
    }


def triage_run_full(run_full_result):
    """Convenience: take a `full_verdict.run_full` result dict and return its causal triage."""
    return triage(run_full_result.get("findings", []))


if __name__ == "__main__":
    import json
    import os
    import sys
    import numpy as np
    from delfin.weddell.detectors import full_verdict as FV

    def _rf(path):
        L = open(path).read().splitlines()
        n = int(L[0].split()[0])
        s = []
        Q = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0])
                Q.append([float(x) for x in t[1:4]])
        return s, np.array(Q, float)

    p = sys.argv[1]
    smi = sys.argv[2] if len(sys.argv) > 2 else None
    s, P = _rf(p)
    r = FV.run_full(s, P, smi)
    ct = triage(r.get("findings", []))
    print(json.dumps(ct, indent=2))
