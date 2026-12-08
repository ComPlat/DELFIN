"""rx_v3_lib.py -- shared pieces of the rxembed v3 run (15.11.2026; user decisions: dative input form, every geometry
of the coordination number).  Imported by rx_input_v3.py (input rule, run once before any result) and rx_one_v3.py
(one system).  Runs in ../env (rxembed 0.2.0 = 9c0ba5a6, RDKit 2026.9.1).  No coordinates are read anywhere.

* dative_from_spec(spec): the dative SMILES of a tool-neutral spec (DELFIN split_complex_smiles, the split every other
  tool got): metal with formal charge = oxidation state of the spec, every ligand with its own charge, every
  metal-donor bond a dative bond donor->metal (a hapto face = each face atom ->M, as rxembed's README writes Cp/arene;
  hydride = [H-]->M as the README asks for explicit hydrides).
* strict_key(mol): heavy-atom graph incl. metal-donor bonds (element + connectivity, bond orders / charges / aromaticity
  ignored) with the H count of EVERY heavy atom as atom label, plus total charge and total H.  Stricter than the
  fairness_v2 key (fv2lib.molecule_key: total H and H on the metal only), which is reported beside it.
* rx_sites(smi): per metal centre the number of coordination sites rxembed itself counts (its canonical metal graph,
  donor bonds, haptic faces collapsed to one centroid site: identity/arrangements._enumerated), and
  geometries_for_cn(sites) = rxembed's own polyhedron register for that site count, default first.
"""
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

NONMETALS = {"H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As",
             "Se", "Br", "Kr", "Sb", "Te", "I", "Xe", "At", "Rn"}


def rxv3_parse_lig(smi):
    """A spec ligand SMILES with explicit H atoms kept as atoms (coordList indexes them; = fv2lib.parse_lig)."""
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    return Chem.MolFromSmiles(smi, pp)


def dative_from_spec(spec):
    """-> dative SMILES of the complex a spec describes; raises ValueError when it cannot be written."""
    rw = Chem.RWMol()
    metal = Chem.Atom(spec["metal"])
    metal.SetFormalCharge(int(spec["metal_ox"]))
    metal.SetNoImplicit(True)
    metal.SetNumExplicitHs(0)
    mi = rw.AddAtom(metal)
    for lig in spec["ligands"]:
        if lig["smiles"] == "[H-]":
            h = Chem.Atom(1)
            h.SetFormalCharge(-1)
            h.SetNoImplicit(True)
            hi = rw.AddAtom(h)
            rw.AddBond(hi, mi, Chem.BondType.DATIVE)
            continue
        lm = rxv3_parse_lig(lig["smiles"])
        if lm is None:
            raise ValueError("ligand SMILES does not parse: " + lig["smiles"])
        off = rw.GetNumAtoms()
        for a in lm.GetAtoms():
            na = Chem.Atom(a.GetAtomicNum())
            na.SetFormalCharge(a.GetFormalCharge())
            na.SetIsotope(a.GetIsotope())
            na.SetNumExplicitHs(a.GetTotalNumHs())
            na.SetNoImplicit(True)
            na.SetNumRadicalElectrons(a.GetNumRadicalElectrons())
            rw.AddAtom(na)
        for b in lm.GetBonds():
            rw.AddBond(b.GetBeginAtomIdx() + off, b.GetEndAtomIdx() + off, b.GetBondType())
        for c in lig["coordList"]:
            rw.AddBond(c + off, mi, Chem.BondType.DATIVE)  # begin atom = donor: donor->metal
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def rxv3_parse_any(smi):
    m = Chem.MolFromSmiles(smi)
    if m is not None:
        return m
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is not None:
        m.UpdatePropertyCache(strict=False)
    return m


def strict_key(mol):
    """(canonical labelled skeleton, total charge, total H) -- see module doc."""
    keep, hcount = [], {}
    n_h = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            n_h += 1
            if a.GetDegree() == 1 and a.GetNeighbors()[0].GetAtomicNum() != 1:
                continue  # terminal H atom: folded into its heavy atom's count
            keep.append(a.GetIdx())
            hcount[a.GetIdx()] = 0
            continue
        keep.append(a.GetIdx())
        h = a.GetTotalNumHs()  # implicit + explicit-count H
        n_h += h
        h += sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1 and nb.GetDegree() == 1)
        hcount[a.GetIdx()] = h
    pos = {old: i for i, old in enumerate(keep)}
    g = Chem.RWMol()
    for i in keep:
        at = Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum())
        at.SetNoImplicit(True)
        at.SetIsotope(1 + hcount[i])
        g.AddAtom(at)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in pos and j in pos:
            g.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)
    gm = g.GetMol()
    gm.UpdatePropertyCache(strict=False)
    return (Chem.MolToSmiles(gm, canonical=True),
            int(sum(a.GetFormalCharge() for a in mol.GetAtoms())), n_h)


def rx_sites(smi):
    """-> list of {'metal', 'sym', 'q', 'sites', 'faces', 'geoms'} per metal centre, as rxembed reads `smi`."""
    from rxembed import api
    from rxembed.graph import metal_indices
    from rxembed.metal.centres import chemical_graph, collapse_haptic
    from rxembed.metal.polyhedra import geometries_for_cn
    from rxembed.metal.sphere import LigandFacts

    mol = api._mol_from_source(smi, "rx.isomers")
    facts = LigandFacts(chemical_graph(mol))
    out = []
    for m in metal_indices(mol):
        donors = [d for d, mm in facts.donor_bonds if mm == m]
        col = collapse_haptic(facts.mol, donors)
        n = len(col.sites)
        atom = mol.GetAtomWithIdx(m)
        out.append({"metal": m, "sym": atom.GetSymbol(), "q": atom.GetFormalCharge(), "sites": n,
                    "faces": len(col.haptic), "geoms": [p.code for p in geometries_for_cn(n)]})
    return out


def geometry_choice(sites):
    """The geometry= list for one system: every polyhedron of rxembed's register for the site count of its one metal
    centre.  None (= rxembed's default) when it is not determinable: no metal, several metals (rxembed refuses one
    geometry= for every metal, _reject_unenumerable), or a site count without a register entry.  -> (list|None, note)."""
    if not sites:
        return None, "default:no_metal_read"
    if len(sites) > 1:
        return None, "default:multimetal(%d)" % len(sites)
    s = sites[0]
    if not s["geoms"]:
        return None, "default:no_register_for_%d_sites" % s["sites"]
    return list(s["geoms"]), "all_cn%d" % s["sites"]
