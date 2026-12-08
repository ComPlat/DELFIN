#!/usr/bin/env python3
"""heldout_composition.py -- SMILES-graph composition of one complex, for the held-out representativeness analysis.

Used by data/si_analyses.py (analysis `heldout`).  Everything is read from the as-written SMILES graph
(RDKit, sanitize=False), no build:

  * the stratum features of the held-out selector itself (row, topo, cn, dent, donors, size, charge) are
    taken from the selector's own `featurize` (justus_batch/competitors/select_heldout.py, named in
    final_inputs.yaml), so the strata used for the design weights are exactly the drawing strata;
  * centre element, heavy atoms of the complex, donor atoms on the centre by element class;
  * ligand classes on the centre (ligand = connected component after deleting every metal atom; its
    donor atoms on the centre split into contact groups = connected pieces of the donor set):
      monodentate  one donor atom
      chelating    >= 2 separate contact groups
      hapto        a contact group of >= 2 bonded atoms
      macrocycle   the ligand has a ring of >= 9 atoms with >= 3 atoms bonded to a metal
    exclusive class of the complex: multinuclear > hapto > macrocycle > chelate > monodentate only;
  * d-electron count of the centre by cutting the metal-donor bonds of the SMILES as written (see _d_count;
    group numbers from delfin.manta._oxidation_state; None = several d-block metals, a non-d-block centre,
    hapto, nitrosyl, or a count outside 0..10).
"""
from __future__ import annotations

import importlib.util
import os

_SEL = None
CACHE_VERSION = "dcut-528"   # bump whenever a feature definition changes (invalidates the private cache)

DONOR_CLASS = {"N": "N", "O": "O", "P": "P", "S": "S", "C": "C", "F": "X", "Cl": "X",
               "Br": "X", "I": "X", "Se": "Ch", "Te": "Ch", "H": "H"}


def load_selector(path):
    global _SEL
    if _SEL is None:
        spec = importlib.util.spec_from_file_location("select_heldout_ref", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _SEL = mod
    return _SEL


def _pool_worker_load_selector(selector_path):
    load_selector(selector_path)


def stratum_key(f):
    """Primary drawing stratum of the selector: (row, topo, cn bin, denticity bin)."""
    S = _SEL
    return f"{f['row']}|{f['topo']}|{S.cn_bin(f['cn'])}|{S.dent_bin(f['dent'])}"


def _d_count(m, centre_idx, metals):
    """d-electron count of a mononuclear d-block centre: cut every metal-donor bond of the SMILES as written.

    The input SMILES write every metal-donor contact as a bond and mark an L-type donor with a formal charge
    (a carbonyl O on the metal is [O+]=C, a pyridine N [N+], an ammine [NH3+]; the metal carries the
    balance, e.g. [Cu-2]).  Cutting the metal-donor bonds with the hydrogen counts frozen as written, a
    donor left closed-shell is L-type; a donor left with an open valence is X-type and is closed by a
    negative charge, except a two-valent C, which is a singlet carbene (L-type).  OS = total charge - sum
    of the ligand charges (hydrides -1 each), d = group - OS.  Same logic as _ox_cut of #528 (DELFIN
    branch work/2026-10-09-oxidation-state, commit 76f60094), rebuilt here, not imported: against the
    oxidation state of the CSD chemical name it is right for 90.6 % of Batch_v2 (the donor table of
    delfin.manta._oxidation_state 47 %, the earlier bond-order sum of this module counted four-bonded P and
    carbenes as X-type).  None: several d-block metals, a centre outside the d block, hapto (adjacent donor
    atoms), nitrosyl (NO+ / NO- not in the SMILES), OS outside 0..8 or d outside 0..10."""
    from rdkit import Chem
    from delfin.manta._oxidation_state import _OX_GROUP
    mi = int(centre_idx)
    msym = m.GetAtomWithIdx(mi).GetSymbol()
    if msym not in _OX_GROUP or sum(1 for a in m.GetAtoms() if a.GetSymbol() in _OX_GROUP) != 1:
        return None
    try:
        rw = Chem.RWMol(m)
        if any(b.GetIsAromatic() for b in rw.GetBonds()):
            Chem.Kekulize(rw, clearAromaticFlags=True)  # bond orders as integers, as written
        rw.UpdatePropertyCache(strict=False)
        total = int(sum(a.GetFormalCharge() for a in rw.GetAtoms()))
        donors = sorted(n.GetIdx() for n in rw.GetAtomWithIdx(mi).GetNeighbors())
        dset = set(donors)
        for i in donors:
            if any(k.GetIdx() in dset for k in rw.GetAtomWithIdx(i).GetNeighbors()):
                return None                              # hapto: adjacent donor atoms
        for i in donors:
            a = rw.GetAtomWithIdx(i)
            heavy = [n for n in a.GetNeighbors() if n.GetIdx() != mi and n.GetAtomicNum() > 1]
            if a.GetSymbol() == "N" and len(heavy) == 1 and heavy[0].GetSymbol() == "O" and a.GetTotalNumHs() == 0:
                return None                              # nitrosyl
        n_hydride = rw.GetAtomWithIdx(mi).GetTotalNumHs()
        for a in rw.GetAtoms():                          # H counts frozen as written WITH the metal bond
            a.SetNumExplicitHs(a.GetTotalNumHs())
            a.SetNoImplicit(True)
        for i in donors:
            rw.RemoveBond(mi, i)
        for b in rw.GetBonds():                          # dative inside a ligand -> +/- single bond
            if b.GetBondType() == Chem.BondType.DATIVE:
                b.SetBondType(Chem.BondType.SINGLE)
                s, e = b.GetBeginAtom(), b.GetEndAtom()
                s.SetFormalCharge(s.GetFormalCharge() + 1)
                e.SetFormalCharge(e.GetFormalCharge() - 1)
        cut = rw.GetMol()
        cut.UpdatePropertyCache(strict=False)
        Chem.AssignRadicals(cut)
        for i in donors:
            a = cut.GetAtomWithIdx(i)
            r = a.GetNumRadicalElectrons()
            if r == 0:
                continue                                 # L-type: closed shell without the metal
            val = sum(bd.GetBondTypeAsDouble() for bd in a.GetBonds()) + a.GetTotalNumHs()
            if a.GetSymbol() == "C" and int(round(val)) == 2:
                a.SetFormalCharge(0)                     # singlet carbene
            else:
                a.SetFormalCharge(a.GetFormalCharge() - r)  # X-type: fill the open valence
            a.SetNumRadicalElectrons(0)
        lig = sum(a.GetFormalCharge() for a in cut.GetAtoms() if a.GetIdx() != mi) - n_hydride
    except Exception:  # noqa: BLE001  (not determinable)
        return None
    os_ = total - int(lig)
    if os_ < 0 or os_ > 8:
        return None
    d = _OX_GROUP[msym] - os_
    return d if 0 <= d <= 10 else None


def features(smi):
    """dict of every compared feature of one SMILES (or {'ok': False})."""
    from rdkit import Chem
    S = _SEL
    f = S.featurize(smi)
    if not f.get("ok"):
        return {"ok": False}
    m = Chem.MolFromSmiles(smi, sanitize=False)
    m.UpdatePropertyCache(strict=False)
    metals = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in S.NONMETALS]
    f["stratum"] = stratum_key(f)
    f["n_heavy"] = m.GetNumHeavyAtoms()
    out = {k: f[k] for k in ("row", "topo", "cn", "dent", "charge", "n_metals", "stratum", "n_heavy", "centre")}
    out["ok"] = True
    if not metals:
        out.update(lig_class="no metal", donor_atoms={}, d=None, lig_flags=[])
        return out

    def ncoord(i):
        a = m.GetAtomWithIdx(i)
        return a.GetDegree() + a.GetTotalNumHs()
    c = max(metals, key=lambda i: (ncoord(i), m.GetAtomWithIdx(i).GetAtomicNum(), -i))  # selector's rule
    mset = set(metals)
    ca = m.GetAtomWithIdx(c)
    # ligand components without metals
    comp, seen = {}, set()
    for a in m.GetAtoms():
        s = a.GetIdx()
        if s in mset or s in seen:
            continue
        stack, mem = [s], []
        seen.add(s)
        while stack:
            x = stack.pop()
            mem.append(x)
            for nb in m.GetAtomWithIdx(x).GetNeighbors():
                y = nb.GetIdx()
                if y not in mset and y not in seen:
                    seen.add(y)
                    stack.append(y)
        for x in mem:
            comp[x] = s
    donors_by_lig = {}
    donor_atoms = {}
    for nb in ca.GetNeighbors():
        y = nb.GetIdx()
        cls = "M" if y in mset else DONOR_CLASS.get(nb.GetSymbol(), "Z")
        donor_atoms[cls] = donor_atoms.get(cls, 0) + 1
        if y not in mset:
            donors_by_lig.setdefault(comp[y], []).append(y)
    if ca.GetTotalNumHs():
        donor_atoms["H"] = donor_atoms.get("H", 0) + ca.GetTotalNumHs()
    flags = set()
    for lig, D in donors_by_lig.items():
        Ds = set(D)
        groups, seen_d = [], set()
        for d0 in D:
            if d0 in seen_d:
                continue
            g, st = [], [d0]
            seen_d.add(d0)
            while st:
                x = st.pop()
                g.append(x)
                for nb in m.GetAtomWithIdx(x).GetNeighbors():
                    y = nb.GetIdx()
                    if y in Ds and y not in seen_d:
                        seen_d.add(y)
                        st.append(y)
            groups.append(g)
        if len(D) == 1:
            flags.add("monodentate")
        if len(groups) >= 2:
            flags.add("chelating")
        if any(len(g) >= 2 for g in groups):
            flags.add("hapto")
    # macrocycles: rings of the metal-free graph
    rw = Chem.RWMol(m)
    for a in rw.GetAtoms():
        a.SetIntProp("o", a.GetIdx())
    for i in sorted(metals, reverse=True):
        rw.RemoveAtom(i)
    lm = rw.GetMol()
    try:
        lm.UpdatePropertyCache(strict=False)
        rings = Chem.GetSymmSSSR(lm)
    except Exception:  # noqa: BLE001
        rings = []
    for ring in rings:
        if len(ring) < 9:
            continue
        orig = [lm.GetAtomWithIdx(i).GetIntProp("o") for i in ring]
        n_bound = sum(1 for i in orig if any(nb.GetIdx() in mset for nb in m.GetAtomWithIdx(i).GetNeighbors()))
        if n_bound >= 3:
            flags.add("macrocycle")
            break
    if len(metals) >= 2:
        flags.add("multinuclear")
    if f["topo"] in ("hapto", "multi+hapto"):
        flags.add("hapto")
    lig_class = ("multinuclear" if "multinuclear" in flags else "hapto" if "hapto" in flags
                 else "macrocycle" if "macrocycle" in flags else "chelate" if "chelating" in flags
                 else "monodentate only")
    out.update(lig_class=lig_class, lig_flags=sorted(flags), donor_atoms=donor_atoms,
               d=_d_count(m, c, metals))
    return out


def features_many(smiles, selector_path, workers=8):
    """{smiles: features} for distinct SMILES, in a small process pool."""
    from multiprocessing import get_context
    uniq = sorted(set(smiles))
    load_selector(selector_path)
    if workers <= 1:
        return {s: features(s) for s in uniq}
    with get_context("fork").Pool(workers, initializer=_pool_worker_load_selector, initargs=(selector_path,)) as pool:
        res = pool.map(features, uniq, chunksize=500)
    return dict(zip(uniq, res))


if __name__ == "__main__":  # self-test: expected d counts fixed by the chemistry, not by an earlier run
    import sys
    from rdkit import Chem
    sel = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
        "~/agent_workspace/justus_batch/competitors/select_heldout.py")
    load_selector(sel)
    cases = [  # SMILES (DELFIN encoding), expected d or None, note
        ("[NH3+][Pt-2]([NH3+])(Cl)Cl", 8, "cisplatin, Pt(II)"),
        ("CC1=CC(C)=[O+][Cu-2]2([O]1)[O]C(C)=CC(C)=[O+]2", 9, "Cu(acac)2, Cu(II)"),
        ("ClC1=CC2=[N+]3C(=C1)C1=CC=CC=[N+]1[Cd-3]3([I])([I])[N+]1=CC=CC=C21", 10, "CdI2(terpy), Cd(II)"),
        ("[O+]#[C][Cr-6]([C]#[O+])([C]#[O+])([C]#[O+])([C]#[O+])[C]#[O+]", 6, "Cr(CO)6, Cr(0)"),
        ("CCO[C+]1N(C2=CC=CC=C2)N(C2=CC=CC=C2)[C+](OCC)[Cr-6]1([C]#[O+])([C]#[O+])([C]#[O+])[C]#[O+]", 6,
         "Cr(CO)4(bis-carbene), Cr(0): carbene C is L-type"),
        ("C1C[NH+]2CCC[NH+]3CC[NH+]4CCC[NH+](C1)[Ni-2]234", 8, "[Ni(cyclam)]2+, Ni(II)"),
        ("C[P+](C)(C)[Pd-2]([Cl])([Cl])[P+](C)(C)C", 8, "PdCl2(PMe3)2, Pd(II): four-bonded P is L-type"),
        ("CN1C=CN(C)[C+]1[Au-]Cl", 10, "Au(NHC)Cl, Au(I): NHC carbene is L-type"),
        ("CC#[N+][Cu-3]([N+]#CC)([N+]#CC)[N+]#CC", 10, "[Cu(MeCN)4]+, Cu(I)"),
        ("O=[Re]([Cl])([Cl])[Cl]", 2, "ReOCl3, Re(V)"),
        ("[Cl][Fe-2]([Cl])([Cl])[N]=O", None, "nitrosyl: not determinable"),
        ("[Cl][Pt-]1([Cl])[CH2][CH2]1", None, "hapto: not determinable"),
    ]
    bad = 0
    for smi, exp, note in cases:
        m = Chem.MolFromSmiles(smi, sanitize=False)
        m.UpdatePropertyCache(strict=False)
        metals = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in _SEL.NONMETALS]
        got = _d_count(m, metals[0], metals)
        ok = got == exp
        bad += not ok
        print(("ok  " if ok else "FAIL"), note, "| d =", got, "expected", exp)
    r = features(cases[1][0])
    print("features(Cu(acac)2):", r.get("centre"), r.get("cn"), r.get("lig_class"), "d =", r.get("d"))
    sys.exit(1 if bad else 0)
