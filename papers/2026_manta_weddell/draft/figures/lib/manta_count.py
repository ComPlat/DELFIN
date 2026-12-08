"""The counted isomer space of a SMILES, taken from MANTA's own enumerator (not typed by hand).

MANTA decomposes the SMILES into metal, polyhedron and ligands (``delfin.manta.decompose``) and
enumerates the coordination isomers as orbits of donor-to-vertex maps under the PROPER rotation
group of the polyhedron (``delfin.manta.polya_isomer_count``; Burnside/Polya).  Enantiomers are
therefore counted as distinct isomers.  This module calls exactly those two functions with the
shipped construction switches (``delfin.cli_manta.construction_env('champion')``) and the ligand
specification the construction backend builds (``converter_backend._fffree_chelate_isomers``).

Two numbers are returned:

``n_shipped``   the enumerator with the shipped ligand specification (a bidentate is 'asymmetric'
                when its two donor ELEMENTS differ -- the rule of the construction backend);
``n_graph``     the same enumerator with the two arms of every bidentate distinguished when the
                ligand graph has no automorphism exchanging them (topological equivalence).

For a ligand whose two donors are the same element but graph-inequivalent (an unsymmetrically
substituted diimine) the two differ; ``n_graph`` is the isomer space in the chemical sense.
Usage as a check:  python figures/lib/manta_count.py "<SMILES>" [--delfin PATH]
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import os
import sys

DEFAULT_DELFIN = _paper_path("DELFIN_prov")


def _arms_equivalent(mol, donors):
    """True when a graph automorphism of the ligand maps its first donor onto its second."""
    from rdkit import Chem
    if len(donors) != 2:
        return None
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    return ranks[donors[0]] == ranks[donors[1]]


def manta_isomer_count(smiles, delfin_path=None):
    """dict(n_shipped, n_graph, geometry, cn, ligands, counts_enantiomers=True, source=...)."""
    delfin_path = delfin_path or DEFAULT_DELFIN
    if delfin_path not in sys.path:
        sys.path.insert(0, delfin_path)
    from delfin.cli_manta import construction_env
    os.environ.update(construction_env("champion"))
    from rdkit import Chem
    from delfin.manta import converter_backend as CB
    from delfin.manta import decompose as DEC
    from delfin.manta import polya_isomer_count as PIC
    d = DEC.decompose(smiles)
    if d is None:
        return None
    gk = CB._GEOM_TO_POLYA.get(d["geometry"])
    specs, specs_graph, ligs = [], [], []
    for lg in d["ligands"]:
        s = dict(type=Chem.MolToSmiles(lg["mol"]), denticity=lg["denticity"],
                 asym=len(set(lg.get("donor_elems", []))) > 1, rigid_planar=bool(lg.get("rigid_planar")))
        specs.append(s)
        g = dict(s)
        don = lg.get("donor_local_idxs") or []
        eq = _arms_equivalent(lg["mol"], don) if lg["denticity"] == 2 else None
        if eq is False:
            g["asym"] = True
        specs_graph.append(g)
        ligs.append(dict(denticity=lg["denticity"], donors="".join(lg.get("donor_elems", [])),
                         asym_elements=s["asym"], asym_graph=g["asym"]))
    n_ship = len(PIC.enumerate_chelate_configs(gk, specs)) if d.get("has_chelate") else None
    n_graph = len(PIC.enumerate_chelate_configs(gk, specs_graph)) if d.get("has_chelate") else None
    if not d.get("has_chelate"):
        from collections import Counter
        spec = dict(Counter(s["type"] for s in specs))
        n_ship = n_graph = PIC.count_isomers(gk, spec)
    return dict(n_shipped=n_ship, n_graph=n_graph, geometry=d["geometry"], polyhedron=gk, cn=d.get("cn"),
                ligands=ligs, counts_enantiomers=True,
                source="delfin.manta.polya_isomer_count.enumerate_chelate_configs "
                       "(orbits under the proper rotation group; enantiomers distinct)")


if __name__ == "__main__":
    import argparse
    import json
    ap = argparse.ArgumentParser()
    ap.add_argument("smiles")
    ap.add_argument("--delfin", default=DEFAULT_DELFIN)
    a = ap.parse_args()
    smi = open(a.smiles).read().strip() if os.path.exists(a.smiles) else a.smiles
    print(json.dumps(manta_isomer_count(smi, a.delfin), indent=1))
