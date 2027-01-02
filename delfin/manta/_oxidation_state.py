"""_oxidation_state.py — Oxidation state and d-electron count from the LIGAND BALANCE.

WHY (16.08.2026, user).  Three measured open work items hang on the same missing number:

  1. `smiles_converter._PREFERRED_CN4_GEOMETRY` lists `'Cu': 'TH'` -- tetrahedral.  That holds
     for Cu(I) d10.  **Cu(II) is d9 and square-planar up to JT-elongated octahedral**,
     and Cu(II) is by far the more common case.  The same row for both states.  Likewise
     `'Au': 'SQ'` -- correct for Au(III) d8, wrong for Au(I) d10, which is LINEAR.
     The builder already thinks in d-counts (the comments there say "d8 metals",
     "d6 low-spin", "d0-d5, d7, d10") -- but as a hard-wired ELEMENT LIST.
  2. JAHN-TELLER is strong exactly for unequal e_g occupation: **d4 HS, d7 LS, d9**.  The
     e_g orbitals point at the ligands, the distortion lies at 0.2-0.4 A -- measurable.
     (The t2g cases d1/d2/d4 LS/d5 LS/d6 HS/d7 HS lie at ~0.05 A and vanish in the
     noise.)  Measured on 16.08. against crystal M-D length distributions: Cu-N and Cu-O
     show a clearly skewed long upper tail -- the "two long" bonds.  Mn and Cr do NOT,
     because in crystal structures they occur predominantly as Mn(II) d5
     and Cr(III) d3 -- **not JT-active**.  This cannot be decided at the ELEMENT,
     only at the STATE.
  3. The M-D length key: HS and LS differ by 0.1-0.2 A (Co(II) HS ~2.1,
     Co(III) LS ~1.9).  The builder table carries ONE value per (metal, donor).

⚠ WHY NOT FROM THE FORMAL CHARGE.  DELFIN writes formal charges that the SMILES writer
sets for VALENCE SATISFACTION: `[Cu-2]`, `[Re-2]`, `[Ti-2]`, `[O-][Re]`.  These are not
physical oxidation states -- the metal carries a NEGATIVE formal charge there, while
in reality it is positive.  The SUM of all formal charges, by contrast, is correct: it is the
total charge of the complex.

THE CALCULATION is the classical ionic counting:

    OS(metal)  =  total charge(complex)  -  sum(ligand charges)

    Example [Cu(acac)2], neutral:   0 - (-1 -1) = +2  ->  Cu(II), d9   ✓
    Example [Re(=O)Cl3(PPh3)2]:     0 - (-2 -3 +0) = +5 -> Re(V), d2   ✓

    d-count = group number - OS

⚠⚠ THE MOST IMPORTANT RULE: WHEN IN DOUBT, NOTHING.  If even ONE donor cannot be classified,
this module returns `None` -- no estimated state.  A WRONG oxidation state is
worse than none, because it actively spoils the geometry choice: it would treat a Cu(I) d10 as
d9 and force a JT elongation on it that it does not have.  On `None` the caller falls
back to today's behaviour, and that is byte-identical by construction.

Likewise `None` for SEVERAL metals: the total charge can then not be distributed
unambiguously (a mixed-valence Fe(II)/Fe(III) would otherwise be Fe(2.5) twice).

Geometry-free, deterministic, without crystal, without an element table with radii.

⚠ THE DONOR TABLE BELOW READS THE WRITTEN SMILES WRONG (#528, 09.10.2026).  It classifies a donor
by element and neighbour COUNT, but the SMILES this module receives write every metal-donor
contact as a bond and say with bond orders and formal charges which donors are L-type: a
carbonyl O on the metal is `[O+]=C` (acac, carboxylate, ketone, amide), an imine `C=[N+]`, a
nitrile `N#C`, a thione `[S+]=C` -- the table counts all of them as anions.  Cu(acac)2 comes
out as Cu(IV) d7 instead of Cu(II) d9, a Cd(II) Schiff-base complex as Cd(IV) d8.  Checked
against the oxidation states that crystal-structure names state, the table is wrong about as
often as it is right; an alcohol donor (R-OH) or a ligand charge on a non-donor atom (a
zwitterion, a counter-ion in the SMILES) is enough to break it.

THE CUT (`DELFIN_OXSTATE_CUT=1`, default OFF -> byte-identical).  Every metal-donor bond is
removed from the SMILES AS WRITTEN and each donor's open valence is closed with electrons: a
donor that is closed-shell without the metal is L-type (0), a donor left with r open valences
takes charge -r (Cl -> Cl-, [O] -> O-, M=O -> O2-, [O+]=C -> O=C, [N+]=C -> N=C); a donor C
left with only two sigma bonds is a neutral singlet carbene; metal-bound H is hydride; a dative
bond inside a ligand counts as a charge-separated single bond.  OS = total charge - sum of the
ligand charges after the cut, so a counter-ion or a zwitterion cancels.  The same cut sets
the spin of the optional xtb step (`_spin_rule.analyse_smiles`, branch work/2026-09-29-spin-rule);
against the same names it is right in the large majority of cases.  Still None (the doubt rule): several metals,
hapto binding (adjacent donor atoms), a nitrosyl (linear NO+ and bent NO- are the same SMILES;
structure names usually count NO+, the cut NO-), a valence the cut cannot read, OS outside 0..8.
"""
from __future__ import annotations

import logging
import os
from typing import Dict, Optional, Tuple

_LOG = logging.getLogger(__name__)

# Group number of the transition metals -- d-count = group - OS.
_OX_GROUP: Dict[str, int] = {
    "Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9, "Ni": 10, "Cu": 11, "Zn": 12,
    "Y": 3, "Zr": 4, "Nb": 5, "Mo": 6, "Tc": 7, "Ru": 8, "Rh": 9, "Pd": 10, "Ag": 11, "Cd": 12,
    "La": 3, "Hf": 4, "Ta": 5, "W": 6, "Re": 7, "Os": 8, "Ir": 9, "Pt": 10, "Au": 11, "Hg": 12,
}

# JT-STRONG: unequal e_g occupation.  (d-count, low_spin) -> True.
# d4 HS (t2g3 eg1) | d7 LS (t2g6 eg1) | d9 (t2g6 eg3, one hole).
# d9 is spin-independent -- there is only one occupation.
_OX_JT_STRONG = {(4, False), (7, True), (9, True), (9, False)}


def _ox_donor_charge(atom, metal_idx: int) -> Optional[int]:
    """Ionic charge of ONE donor atom.  None = not classifiable -> abort.

    Classification is by the element, the heavy non-metal neighbours and the
    H count -- not by the formal charge, which is exactly what is unusable here.
    """
    sym = atom.GetSymbol()
    nh = atom.GetTotalNumHs()
    heavy = [n for n in atom.GetNeighbors()
             if n.GetSymbol() != "H" and n.GetIdx() != metal_idx]
    nheavy = len(heavy)

    if sym in ("F", "Cl", "Br", "I"):
        return -1 if (nheavy == 0 and nh == 0) else None      # halide; otherwise organically bound

    if sym == "O":
        if nheavy == 0 and nh == 0:
            return -2                                          # terminal oxo
        if nheavy == 0 and nh == 1:
            return -1                                          # hydroxide
        if nheavy == 0 and nh == 2:
            return 0                                           # aqua
        if nheavy == 1 and nh == 0:
            return -1                                          # alkoxide / carboxylate O / phenolate
        if nheavy == 2 and nh == 0:
            return 0                                           # ether
        return None

    if sym == "S":
        if nheavy == 0 and nh == 0:
            return -2                                          # sulfido
        if nheavy == 1 and nh == 0:
            return -1                                          # thiolate
        if nheavy == 2 and nh == 0:
            return 0                                           # thioether
        return None

    if sym == "N":
        if nheavy == 0 and nh == 0:
            return -3                                          # nitrido
        if atom.GetIsAromatic():
            return 0                                           # pyridine / imidazole -- L-type
        # ⚠ AMIDE VERSUS AMMINE -- the self-test exposed it (cisplatin read as
        # Pt(IV) d6 instead of Pt(II) d8).  A metal-bound NH3 and an NR2 amide BOTH have
        # "two substituents next to the metal" in the graph; the bond to the metal consumes
        # one valence.  The distinction is made at the HYDROGEN: if the N carries an H, in
        # these SMILES it is practically always a neutral amine/ammine -- a deprotonated amide
        # would be written with an explicit charge.  Only an N with TWO heavy substituents and
        # NO H is an amide.
        if nh > 0:
            return 0                                           # ammine / amine / imine -- L-type
        if nheavy == 1:
            return -2                                          # imido
        if nheavy == 2:
            return -1                                          # amide
        if nheavy == 3:
            return 0                                           # tertiary amine -- L-type
        return None

    if sym == "P":
        if nheavy + nh == 3:
            return 0                                           # phosphane -- L-type
        if nheavy + nh == 2:
            return -1                                          # phosphide
        return None

    if sym == "C":
        # Carbonyl (C with terminal O) and isonitrile are L-type; alkyl/aryl are X-type.
        for n in heavy:
            if n.GetSymbol() == "O" and len([q for q in n.GetNeighbors()
                                             if q.GetSymbol() != "H"]) == 1:
                return 0                                       # CO
        if atom.GetIsAromatic() or nheavy + nh >= 1:
            return -1                                          # alkyl / aryl / cyclopentadienyl C
        return None

    return None                                                # unknown donor -> abort


OXSTATE_CUT_FLAG = "DELFIN_OXSTATE_CUT"


def mol_keeping_hydride_charge(smi):
    """``Chem.MolFromSmiles(smi)``, but a charged H on a metal keeps its charge.

    How RDKit's default parse reads a hydride written as an atom of its own
    ([H-]->[Fe+2], [H-][Fe+2]) depends on the release (measured 02.01.2027).
    Up to release 2025.09.1 it removes the H into the metal's H count and
    drops the H's minus with it, so the complex reads one unit too positive
    and the metal one oxidation state too high.  From 2025.09.2 on it keeps the
    charged H as an atom: the charge is right, but the H is then a sixth graph
    neighbour of the metal, not a metal H.  A proton written on a metal
    ([H+][Co-]) loses its plus on every release measured.  Here the SMILES
    is read with every H kept (removeHs=False, as
    ``delfin.common.constructor_inputs._rdkit_mol`` reads) and each charged H
    on a single bond or arrow to a metal (``_elements.METALS``) is folded into
    that metal, its charge included: [H-]->[Fe+2] becomes [FeH+], the bracket
    form every DELFIN reader already reads right (the H counted as hydride,
    the metal +1 per H; IUPAC 2016, Karen et al.), on every RDKit release
    alike.  The remaining hydrogens are
    removed as the default parse removes them, so the atoms keep the default
    order.  A SMILES without such a hydride, or one that cannot be read with
    its hydrogens kept, comes back as the default parse, byte for byte.  None
    when the default parse cannot read it; the second reading is then not
    tried.  The second reading is silent: RDKit's log is blocked for it only,
    never switched off for the process.

    Here and not next to ``_rdkit_mol``: the WEDDELL judge reads it, and the
    judge's cache key counts every file the judge loads; this module is in
    that key already, the constructor modules and their imports are not.
    """
    from rdkit import Chem, rdBase
    from delfin.manta._elements import METALS

    default = Chem.MolFromSmiles(smi)
    if default is None or "[H" not in str(smi):     # unreadable, or no H written as an atom of its own
        return default
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    try:
        with rdBase.BlockLogs():
            kept = Chem.MolFromSmiles(smi, pp)
    except Exception:  # noqa: BLE001 - unreadable with its H: the default reading stands
        kept = None
    if kept is None:
        return default
    fold = []
    for atom in kept.GetAtoms():
        if atom.GetAtomicNum() != 1 or atom.GetFormalCharge() == 0 or atom.GetIsotope():
            continue
        if atom.GetDegree() != 1:
            continue                                    # bridging H stays an atom, as by default
        metal = atom.GetNeighbors()[0]
        if metal.GetSymbol() not in METALS:
            continue
        if atom.GetBonds()[0].GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DATIVE):
            continue
        fold.append((atom.GetIdx(), metal.GetIdx()))
    if not fold:
        return default
    rw = Chem.RWMol(kept)
    for h, m in fold:
        metal = rw.GetAtomWithIdx(m)
        metal.SetFormalCharge(metal.GetFormalCharge() + rw.GetAtomWithIdx(h).GetFormalCharge())
        metal.SetNumExplicitHs(metal.GetNumExplicitHs() + 1)
        metal.SetNoImplicit(True)
    for h, _m in sorted(fold, reverse=True):
        rw.RemoveAtom(h)
    try:
        with rdBase.BlockLogs():
            folded = rw.GetMol()
            Chem.SanitizeMol(folded)
            return Chem.RemoveHs(folded, implicitOnly=False, updateExplicitCount=True, sanitize=True)
    except Exception:  # noqa: BLE001 - the fold must never lose a SMILES the default reads
        return default


def _ox_cut(mol, metal_idx: int) -> Optional[Tuple[int, int]]:
    """(OS, d) by cutting every metal-donor bond of the SMILES as written (#528), or None."""
    r = _ox_cut_full(mol, metal_idx)
    return None if r is None else (r[0], r[1])


def _ox_cut_full(mol, metal_idx: int):
    """(OS, d, cut mol, donor indices) of the cut in ``_ox_cut``, or None.

    The cut mol is the complex with every metal-donor bond removed and each donor's open
    valence closed with electrons: the ligands as closed-shell fragments carrying their
    ionic charges, the metal left as an isolated atom, atom indices unchanged.  The
    bond-valence M-D targets (_ml_targets_bv) classify the donors on exactly this mol, so
    the oxidation state and the donor classes come from one reading of the SMILES.
    """
    from rdkit import Chem
    m = mol.GetAtomWithIdx(int(metal_idx))
    msym = m.GetSymbol()
    if msym not in _OX_GROUP:
        return None
    if sum(1 for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP) != 1:
        return None
    rw = Chem.RWMol(mol)
    if any(b.GetIsAromatic() for b in rw.GetBonds()):
        Chem.Kekulize(rw, clearAromaticFlags=True)     # bond orders as integers, as written
    rw.UpdatePropertyCache(strict=False)
    total = int(sum(a.GetFormalCharge() for a in rw.GetAtoms()))
    mi = int(metal_idx)
    donors = sorted(n.GetIdx() for n in rw.GetAtomWithIdx(mi).GetNeighbors())
    dset = set(donors)
    for i in donors:
        if any(k.GetIdx() in dset for k in rw.GetAtomWithIdx(i).GetNeighbors()):
            return None                                 # hapto: adjacent donor atoms
    for i in donors:
        a = rw.GetAtomWithIdx(i)
        heavy = [n for n in a.GetNeighbors() if n.GetIdx() != mi and n.GetAtomicNum() > 1]
        if a.GetSymbol() == "N" and len(heavy) == 1 and heavy[0].GetSymbol() == "O" \
                and a.GetTotalNumHs() == 0:
            return None                                 # nitrosyl: NO+ / NO- not in the SMILES
    n_hydride = rw.GetAtomWithIdx(mi).GetTotalNumHs()
    # hydrogen counts frozen as written WITH the metal bond (else Cl -> HCl after the cut)
    for a in rw.GetAtoms():
        a.SetNumExplicitHs(a.GetTotalNumHs())
        a.SetNoImplicit(True)
    for i in donors:
        rw.RemoveBond(mi, i)
    for b in rw.GetBonds():                             # dative inside a ligand -> +/- single bond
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
            continue                                    # L-type: closed shell without the metal
        val = sum(bd.GetBondTypeAsDouble() for bd in a.GetBonds()) + a.GetTotalNumHs()
        if a.GetSymbol() == "C" and int(round(val)) == 2:
            a.SetFormalCharge(0)                        # singlet carbene, whatever the writer put
        else:
            a.SetFormalCharge(a.GetFormalCharge() - r)  # X-type: fill the open valence
        a.SetNumRadicalElectrons(0)
    lig = sum(a.GetFormalCharge() for a in cut.GetAtoms() if a.GetIdx() != mi) - n_hydride
    os_ = total - int(lig)
    if os_ < 0 or os_ > 8:
        return None
    d = _OX_GROUP[msym] - os_
    if d < 0 or d > 10:
        return None
    return os_, d, cut, donors


def oxidation_state(mol, metal_idx: int) -> Optional[Tuple[int, int]]:
    """(oxidation state, d-electron count) or None.

    None means EXPLICITLY "not determinable", not "zero" -- the caller must then fall
    back to its current behaviour.  Reasons for None: several metals, unknown
    donor, unknown metal, unphysical result.
    """
    if mol is None:
        return None
    if os.environ.get(OXSTATE_CUT_FLAG, "0") == "1":
        try:
            return _ox_cut(mol, metal_idx)
        except Exception as exc:
            _LOG.debug("oxidation-state (cut): nicht bestimmbar (%s)", exc)
            return None
    try:
        m = mol.GetAtomWithIdx(int(metal_idx))
        msym = m.GetSymbol()
        if msym not in _OX_GROUP:
            return None
        metals = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP]
        if len(metals) != 1:
            return None                       # distribution over several centres is not unambiguous
        total = int(sum(a.GetFormalCharge() for a in mol.GetAtoms()))
        lig = 0
        for n in m.GetNeighbors():
            q = _ox_donor_charge(n, int(metal_idx))
            if q is None:
                return None                   # ONE unknown donor is enough -- guess nothing
            lig += q
        os_ = total - lig
        if os_ < 0 or os_ > 8:
            return None                       # unphysical -> the balance does not add up
        d = _OX_GROUP[msym] - os_
        if d < 0 or d > 10:
            return None
        return os_, d
    except Exception as exc:
        _LOG.debug("oxidation-state: nicht bestimmbar (%s)", exc)
        return None




# ⚠ A JT QUERY IS DELIBERATELY NOT HERE YET.  It would have no caller today -- the
# JT enumeration (three elongation axes per octahedron) is not built.  The reach guard
# reported exactly that, and it is right: unreachable code cannot change anything, and writing
# it anyway is the same mistake this project found three times today.
# `_OX_JT_STRONG` above carries the knowledge as DATA; the query comes with its consumer.


if __name__ == "__main__":  # pragma: no cover -- self-test on known cases
    # Every case is recomputed by hand; the expected state is fixed by the chemistry,
    # not by an earlier run of this module.  A self-test that only confirms its own
    # output from yesterday tests nothing.
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    CASES = [
        ("CC(=O)C=C(C)[O][Cu][O]C(C)=CC(C)=O", 2, 9, "Cu(acac)2 -- d9, JT-aktiv"),
        ("Cl[Pt](Cl)(N)N", 2, 8, "cis-Platin -- d8"),
        ("[O][Re](Cl)(Cl)Cl", 5, 2, "Re(V) oxo-trichlorid"),
        ("[Ni](C#[O])(C#[O])(C#[O])C#[O]", 0, 10, "Ni(CO)4 -- d10, alle L-Typ"),
        ("Cl[Fe](Cl)Cl", 3, 5, "FeCl3 -- d5"),
    ]
    ok = bad = 0
    for smi, exp_os, exp_d, note in CASES:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            mol = Chem.MolFromSmiles(smi, sanitize=False)
            if mol is not None:
                try:
                    Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
                except Exception:
                    pass
        if mol is None:
            print(f"  ?? {smi}  -- SMILES nicht lesbar ({note})"); bad += 1; continue
        mi = next((a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP), None)
        r = oxidation_state(mol, mi) if mi is not None else None
        if r is None:
            print(f"  -- {smi}\n     None (nicht bestimmbar) -- erwartet OS {exp_os}, d{exp_d}  [{note}]")
            bad += 1
            continue
        got_os, got_d = r
        mark = "OK" if (got_os, got_d) == (exp_os, exp_d) else "!!"
        ok += (mark == "OK"); bad += (mark != "OK")
        print(f"  {mark} {smi}\n     OS {got_os} d{got_d}   erwartet OS {exp_os} d{exp_d}   [{note}]")
    print(f"\n  {ok} richtig, {bad} nicht.  "
          f"'None' ist KEIN Fehler des Verfahrens -- es ist die Weigerung zu raten.")
