"""transinf.py -- round 31 (PDG_ORDER_TRANSINF): the crystal-free, universal trans-influence score.

For one frame, every pair of donors trans to each other at a metal (D-M-D angle > TRANS_DEG in
the frame geometry) contributes a pair penalty from the class table PAIR below; the score is
the sum, and LOWER is more plausible.  The donor CLASS comes from the SMILES graph alone
(element + connectivity, universal rules); the trans GEOMETRY comes from the frame.  No
SMILES-specific, system-specific or crystal-derived rule appears here.

Class table (literature-style, the classical TRANS-INFLUENCE series -- the ground-state
weakening of the M-X bond by a ligand L trans to it, as systematised by Basolo & Pearson,
Mechanisms of Inorganic Reactions, 2nd ed., Wiley, 1967, and tabulated e.g. in Cotton,
Advanced Inorganic Chemistry):
  "S"  strong sigma donor / strong trans influence: hydride, alkyl/aryl C, carbene C, silyl,
       phosphine/phosphite P.  These donate hard sigma density into the metal and weaken
       whatever sits trans to them most strongly (H > alkyl ~ PR3 at the top of the series).
  "P"  strong pi acceptor with a large trans influence: CO C, isocyanide C, nitrosyl N.
       Their influence is large too (they drain d density away from the trans bond), but a
       pair of two of them trans to each other is less costly than a sigma-strong pair, so
       the PAIR table gives them a SMALLER penalty (CO-CO / NO-NO / CO-NO trans).
  "W"  weak trans influence: halide, O donor, N donor (amine/pyridine/imine/isocyanato-N),
       S donor, group-13, other metals.  The bottom of the series.

Pair table ("antisymbiosis"): a strong-influence ligand trans to a WEAK one is the
favourable pairing -- the strong ligand's trans weakening falls on a bond that does not
compete for the same metal d density (a strong sigma donor paired against a pi acceptor
that receives it, or against a weak donor).  The classical donor-acceptor ("push-pull",
antisymbiotic) trans pair, so it earns a BONUS (negative penalty):
    S-S: +2      S-P: +2      P-P: +1      S-W: -1      P-W: -1      W-W:  0
"""
import math

TRANS_DEG = 150.0                       # the task's trans threshold (D-M-D angle)
TRANS_COS = math.cos(math.radians(TRANS_DEG))   # angle > 150 deg  <=>  cos < -sqrt(3)/2

PEN_STRONG_STRONG = 2    # two strong trans-influence ligands trans (S-S or S-P)
PEN_PI_PI = 1            # two strong PI acceptors trans (P-P): the smaller penalty
BONUS_ANTI = -1          # antisymbiosis: a strong-influence ligand trans to a weak one

PAIR = {("S", "S"): PEN_STRONG_STRONG,
        ("S", "P"): PEN_STRONG_STRONG,
        ("P", "P"): PEN_PI_PI,
        ("S", "W"): BONUS_ANTI,
        ("P", "W"): BONUS_ANTI,
        ("W", "W"): 0}


_RANK = {"S": 0, "P": 1, "W": 2}      # trans-influence strength, strong -> weak


def _pair(c1, c2):
    if _RANK[c1] > _RANK[c2]:
        c1, c2 = c2, c1
    return PAIR[(c1, c2)]


def _bond_order(mol, a, b):
    """the bond order of the a-b bond (mol-level, so the neighbor b is an atom index)."""
    bd = mol.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx())
    return bd.GetBondTypeAsDouble() if bd is not None else 1.0


def classify_donor(mol, a, metals):
    """the trans-influence class ("S" / "P" / "W") of a metal-bound donor atom a, from the
    graph alone (a's element and its non-metal neighbors).  mol: the molecule a lives in;
    metals: the set of metal indices."""
    s = a.GetSymbol()
    if s == "H":
        return "S"            # hydride: top of the trans-influence series
    if s == "P":
        return "S"            # phosphine / phosphite P
    if s == "Si":
        return "S"            # silyl (a carbanionic sigma donor, as the series' alkyls)
    if s == "C":
        # a metal-bound C is a strong sigma donor (alkyl / aryl / alkenyl / carbene C) unless
        # it is a CO / isocyanide carbon -- one whose other heavy neighbor is O or N with a
        # multiple bond: then it is a strong pi acceptor
        for b in a.GetNeighbors():
            if b.GetIdx() in metals:
                continue
            if b.GetSymbol() in ("O", "N") and _bond_order(mol, a, b) >= 2.0:
                return "P"
        return "S"
    if s == "N":
        # a nitrosyl N (M-N with exactly one heavy neighbor, an O at a multiple bond) is a
        # strong pi acceptor; every other N donor (amine, pyridine, imine, isocyanato-N) is a
        # weak-influence donor
        heavy = [b for b in a.GetNeighbors() if b.GetIdx() not in metals]
        if len(heavy) == 1 and heavy[0].GetSymbol() == "O" \
                and _bond_order(mol, a, heavy[0]) >= 2.0:
            return "P"
        return "W"
    return "W"                # O, S, Se, Te, halide, B, another metal: weak trans influence


def _norm(v):
    return math.hypot(float(v[0]), float(v[1]), float(v[2]))


def transinf_score(mol, X, metals):
    """the trans-influence score of one frame: sum over every metal of the PAIR penalties of
    its trans donor pairs (D-M-D angle > TRANS_DEG).  Lower is more plausible.

    mol: the rdkit Mol whose atom indices line up with X (the prototype's AddHs mol);
    X: (n,3) coordinates of the frame; metals: the list of metal atom indices.
    A donor is every atom bonded to the metal in the graph (a hydride H included); a bridging
    donor bonded to two metals is counted at each.  Deterministic: the graph and the frame
    are fixed, and the pair iteration follows the (fixed) neighbor order."""
    mset = set(metals)
    total = 0
    for m in metals:
        M = mol.GetAtomWithIdx(m)
        donors = [nb.GetIdx() for nb in M.GetNeighbors()]
        cls = [classify_donor(mol, mol.GetAtomWithIdx(d), mset) for d in donors]
        pm = X[m]
        for i in range(len(donors)):
            v1 = X[donors[i]] - pm
            n1 = _norm(v1)
            if n1 < 1e-12:
                continue
            for j in range(i + 1, len(donors)):
                v2 = X[donors[j]] - pm
                n2 = _norm(v2)
                if n2 < 1e-12:
                    continue
                cos = (v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (n1 * n2)
                if cos < TRANS_COS:          # D-M-D angle > 150 deg
                    total += _pair(cls[i], cls[j])
    return total
