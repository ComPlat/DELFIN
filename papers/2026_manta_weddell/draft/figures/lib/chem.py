"""Chemistry helpers for figure labels: a short, fundamental description of a complex from its
SMILES graph (metal, coordination number, donor set, largest denticity, charge) and the
coordination geometry read from a built frame.  No identifiers of database entries."""
from __future__ import annotations

from collections import Counter

import numpy as np

from render.molrender import METALS, perceive_bonds

DENT_WORD = {1: "monodentate", 2: "bidentate", 3: "tridentate", 4: "tetradentate", 5: "pentadentate",
             6: "hexadentate"}

HAPTO_NOTE = "hapto"


def describe_smiles(smiles):
    """dict(metal, n_metal, cn, donors, max_dent, n_lig, charge, hapto, heavy)."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return None
    m.UpdatePropertyCache(strict=False)
    met = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in METALS]
    ms = set(met)
    comp, cid = {}, 0
    for a in m.GetAtoms():
        if a.GetIdx() in ms or a.GetIdx() in comp:
            continue
        stack = [a.GetIdx()]
        comp[a.GetIdx()] = cid
        while stack:
            x = stack.pop()
            for n in m.GetAtomWithIdx(x).GetNeighbors():
                j = n.GetIdx()
                if j not in ms and j not in comp:
                    comp[j] = cid
                    stack.append(j)
        cid += 1
    donors, dent = [], Counter()
    hapto = False
    for i in met[:1]:
        nb = [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in ms]
        for x in nb:
            donors.append(m.GetAtomWithIdx(x).GetSymbol())
            dent[comp[x]] += 1
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                if m.GetBondBetweenAtoms(nb[x], nb[y]) is not None:
                    hapto = True
    heavy = sum(1 for a in m.GetAtoms() if a.GetSymbol() != "H")
    return dict(metal=m.GetAtomWithIdx(met[0]).GetSymbol() if met else None, n_metal=len(met),
                cn=len(donors), donors=donor_string(donors), max_dent=max(dent.values()) if dent else 0,
                n_lig=len(set(comp.values())), charge=sum(a.GetFormalCharge() for a in m.GetAtoms()),
                hapto=hapto, heavy=heavy)


def donor_string(donors):
    c = Counter(donors)
    order = sorted(c, key=lambda e: (-c[e], e))
    return "".join(e + (str(c[e]) if c[e] > 1 else "") for e in order)


def geometry_of_frame(symbols, xyz, bonds=None, expected_cn=None):
    """Coordination geometry from the donor directions of the first metal of a built frame.
    With ``expected_cn`` (from the SMILES graph) the nearest ``expected_cn`` neighbours are used;
    None is returned when the perceived bonding disagrees with it (no guessing)."""
    bonds = bonds if bonds is not None else perceive_bonds(symbols, xyz)
    mi = next((i for i, s in enumerate(symbols) if s in METALS), None)
    if mi is None:
        return None
    nb = [j if i == mi else i for i, j in bonds if mi in (i, j)]
    nb = [j for j in nb if symbols[j] not in METALS]
    if expected_cn:
        if len(nb) != expected_cn:
            return None
    n = len(nb)
    if n < 2:
        return None
    v = np.array([xyz[j] - xyz[mi] for j in nb])
    v /= np.linalg.norm(v, axis=1)[:, None]
    ang = sorted((np.degrees(np.arccos(np.clip(v[a] @ v[b], -1, 1))) for a in range(n) for b in range(a + 1, n)),
                 reverse=True)
    if n == 2:
        return "linear" if ang[0] > 160 else "bent"
    if n == 3:
        return "T-shaped" if ang[0] > 150 else ("trigonal planar" if sum(ang) > 350 else "trigonal pyramidal")
    if n == 4:
        tau4 = (360 - ang[0] - ang[1]) / 141.0
        return "square planar" if tau4 < 0.3 else ("tetrahedral" if tau4 > 0.7 else "see-saw")
    if n == 5:
        tau5 = (ang[0] - ang[1]) / 60.0
        return "trigonal bipyramidal" if tau5 > 0.5 else "square pyramidal"
    if n == 6:
        return "octahedral" if sum(1 for a in ang if a > 150) >= 3 else "trigonal prismatic"
    return f"{n}-coordinate"


def short_description(d, geometry=None):
    """e.g. 'Pt, square planar, N2Cl2, bidentate' -- words only, no identifiers."""
    if not d:
        return ""
    parts = [d["metal"] or "?"]
    if d.get("hapto"):
        parts.append("hapto")
    parts.append(geometry or f"CN {d['cn']}")
    parts.append(d["donors"] + " donors")
    if d.get("max_dent", 0) >= 2:
        parts.append(DENT_WORD.get(d["max_dent"], f"{d['max_dent']}-dentate") + " ligand")
    return ", ".join(parts)


def formula_with_charge(formula, charge):
    if not charge:
        return formula
    s = ("+" if charge > 0 else "−") if abs(charge) == 1 else f"{abs(charge)}{'+' if charge > 0 else chr(8722)}"
    return f"[{formula}]{s}"


def formula_mathtext(formula, charge=0):
    """Hill formula with subscripts (and charge superscript) as matplotlib mathtext."""
    out, num = "", ""
    for ch in formula:
        if ch.isdigit():
            num += ch
        else:
            if num:
                out += "$_{" + num + "}$"
                num = ""
            out += ch
    if num:
        out += "$_{" + num + "}$"
    if charge:
        sg = "+" if charge > 0 else "−"
        out = "[" + out + "]$^{" + (str(abs(charge)) if abs(charge) > 1 else "") + sg + "}$"
    return out


def smiles_metal_bonds(smiles, symbols, xyz, bonds, max_matches=2000):
    """Metal-ligand bonds of a built frame taken from the SMILES graph, not from distances.

    The frame's heavy-atom graph without metal bonds (from ``bonds``) is matched onto the SMILES
    graph without its metals (elements and connectivity only; bond orders, charges and hydrogens
    ignored).  Graph symmetry can map a donor onto an equivalent non-donor (e.g. the far N of a
    monodentate 4,4'-bipyridine), so among all matches the one with the shortest sum of
    metal-donor distances is taken.  Returns the frame's metal-ligand bonds [(metal, atom), ...] or
    None when the frame does not map (then the caller keeps its distance-based bonds).  Only
    frames with one metal of each SMILES metal element are handled."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    if not smiles:
        return None
    ref = Chem.MolFromSmiles(smiles, sanitize=False)
    if ref is None:
        return None
    met_ref = [a.GetIdx() for a in ref.GetAtoms() if a.GetSymbol() in METALS]
    met_fr = [i for i, s in enumerate(symbols) if s in METALS]
    if not met_ref or sorted(ref.GetAtomWithIdx(i).GetSymbol() for i in met_ref) != sorted(symbols[i] for i in met_fr) \
            or len(set(symbols[i] for i in met_fr)) != len(met_fr):
        return None

    def heavy_graph(elems, edges):
        m = Chem.RWMol()
        for e in elems:
            a = Chem.Atom(e)
            a.SetNoImplicit(True)
            m.AddAtom(a)
        for i, j in edges:
            if m.GetBondBetweenAtoms(i, j) is None:
                m.AddBond(i, j, Chem.BondType.SINGLE)
        return m.GetMol()

    rkeep = [a.GetIdx() for a in ref.GetAtoms() if a.GetSymbol() not in METALS and a.GetSymbol() != "H"]
    rpos = {i: k for k, i in enumerate(rkeep)}
    redges = [(rpos[b.GetBeginAtomIdx()], rpos[b.GetEndAtomIdx()]) for b in ref.GetBonds()
              if b.GetBeginAtomIdx() in rpos and b.GetEndAtomIdx() in rpos]
    fkeep = [i for i, s in enumerate(symbols) if s not in METALS and s != "H"]
    fpos = {i: k for k, i in enumerate(fkeep)}
    fedges = [(fpos[i], fpos[j]) for i, j in bonds if i in fpos and j in fpos]
    if len(rkeep) != len(fkeep) or len(redges) != len(fedges):
        return None
    q = heavy_graph([ref.GetAtomWithIdx(i).GetSymbol() for i in rkeep], redges)
    t = heavy_graph([symbols[i] for i in fkeep], fedges)
    matches = t.GetSubstructMatches(q, uniquify=False, maxMatches=max_matches, useChirality=False)
    if not matches:
        return None
    X = np.asarray(xyz, float)
    fmet = {symbols[i]: i for i in met_fr}
    want = []                                   # (frame metal, SMILES position of the donor)
    for mr in met_ref:
        el = ref.GetAtomWithIdx(mr).GetSymbol()
        for nb in ref.GetAtomWithIdx(mr).GetNeighbors():
            if nb.GetIdx() in rpos:
                want.append((fmet[el], rpos[nb.GetIdx()]))
    best = None
    for mt in matches:
        cost = sum(float(np.linalg.norm(X[fkeep[mt[p]]] - X[m])) for m, p in want)
        if best is None or cost < best[0]:
            best = (cost, mt)
    return [(m, fkeep[best[1][p]]) for m, p in want]
