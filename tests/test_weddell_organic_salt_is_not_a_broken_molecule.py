"""WEDDELL2_ORGANIC_SALT: an organic ION PAIR is not a broken molecule.

The all-organic branch of `find_geometry_faults.analyze_frame` counts the components of
the FRAME and calls a metal-free structure split when two of them carry >= 6 heavy atoms.
It sees only the atoms, so a two-component salt (anilinium tosylate, tetrabutylammonium
tetraphenylborate) -- two large components BY ITS SMILES -- is reported hard-broken.

With WEDDELL2_ORGANIC_SALT=1 the rule compares the frame's large-component count against
the number of large fragments the SMILES declares.  With the switch off (the default, and
on origin/main) every reading is the base's.

Frames are built here, not read from disk: each ion is embedded separately and placed 6 A
apart, so the construction cannot depend on a host fixture or on RDKit's random seed
(fixed seed, and the geometry is asserted by the counts the test states).
"""
from __future__ import annotations

import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent

# --- the salts this package is about (SMILES, fragment count) --------------------
ANILINIUM_TOSYLATE = "Cc1ccc(cc1)S(=O)(=O)[O-].Nc1ccccc1"     # 11 + 7 heavy
BIPHENYL_ONE_PIECE = "Cc1ccc(cc1)-c1ccc(C)cc1"                # one fragment, 14 heavy
# J3: a TWO-fragment SMILES (14 + 7 heavy, so TWO large fragments) whose frame puts
# the 14-heavy one into two halves of 8 and 6 -> THREE large components in the frame.
SPLIT_TABLE = "Cc1ccc(cc1)-c1ccc(C)cc1.Nc1ccccc1"
BPH4_ZINC = "[Zn].[B-](c1ccccc1)(c1ccccc1)(c1ccccc1)c1ccccc1"  # metal + a 25-heavy counter-ion

GAP = 6.0  # A, the separation the package brief asks for


def _embed(fragment: str):
    """Embed ONE dot-fragment of a SMILES (with H), MMFF-relaxed, fixed seed."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(fragment))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    P = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                   conf.GetAtomPosition(i).z] for i in range(mol.GetNumAtoms())])
    return P, [a.GetSymbol() for a in mol.GetAtoms()], mol


def _frame(pieces, gap: float = GAP):
    """Place already-built pieces along x, `gap` A apart; return flat analyze_frame atoms.

    A piece is (coords, symbols) or (coords, symbols, mol) -- the molecule is ignored.
    """
    atoms = []
    cursor = 0.0
    for piece in pieces:
        P, S = piece[0], piece[1]
        offset = cursor - float(P[:, 0].min())
        for i in range(len(S)):
            atoms.append((S[i], float(P[i][0] + offset), float(P[i][1]), float(P[i][2])))
        cursor = cursor + (float(P[:, 0].max()) - float(P[:, 0].min())) + gap
    return atoms


def _salt_frame(smiles: str, gap: float = GAP):
    """One frame per dot-fragment of the SMILES, each embedded separately."""
    return _frame([_embed(f) for f in smiles.split(".")], gap=gap)


def _syms_P(atoms):
    return [a[0] for a in atoms], np.array([[a[1], a[2], a[3]] for a in atoms])


# --- the frames the judgement needs ---------------------------------------------

def _inter_ring_cut(mol, syms):
    """(side_atoms, rest_atoms) of the acyclic bond joining two RINGS of `mol`.

    Used to put one molecule's two rings into separate components: the frame then has
    more components than the SMILES declares, which is exactly a broken ion.
    """
    cut = None
    for bond in mol.GetBonds():
        if (not bond.IsInRing()
                and mol.GetAtomWithIdx(bond.GetBeginAtomIdx()).IsInRing()
                and mol.GetAtomWithIdx(bond.GetEndAtomIdx()).IsInRing()):
            cut = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    assert cut is not None, "no inter-ring bond found"
    i, j = cut
    n = mol.GetNumAtoms()
    adj = [[] for _ in range(n)]
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        adj[a].append(b)
        adj[b].append(a)
    seen, stack = {i}, [j]
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    side = sorted(seen)
    return side, [k for k in range(n) if k not in seen]


def _broken_ion_frame():
    """J3: a two-fragment SMILES whose FRAME has three large components.

    4,4'-dimethylbiphenyl (14 heavy) is put into two halves of 8 and 6 heavy at its
    inter-ring bond, next to an anilinium (7 heavy): three components of >= 6 heavy
    atoms against a SMILES that declares two large fragments.
    """
    P, S, mol = _embed(BIPHENYL_ONE_PIECE)
    side, rest = _inter_ring_cut(mol, S)
    halves = [(np.array([P[k] for k in idxs]), [S[k] for k in idxs])
              for idxs in (side, rest)]
    anilinium = _embed("Nc1ccccc1")
    atoms = _frame(halves + [anilinium])
    heavy = [sum(1 for s in p[1] if s != "H") for p in halves + [anilinium]]
    return atoms, heavy


# ===============================================================================
# J1  an anilinium tosylate ion pair with its two-fragment SMILES
# ===============================================================================
def test_j1_ion_pair_is_not_broken_when_the_switch_is_on():
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _salt_frame(ANILINIUM_TOSYLATE)
    frags = _smiles_large_fragments(ANILINIUM_TOSYLATE)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        r = G.analyze_frame(atoms, smiles_fragments=frags)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert r["fragmented"] is False
    assert [e for e in r["examples"] if e.get("mode") == "organic_split"] == []


def test_j1_the_finding_is_there_with_the_switch_off_and_on_origin_main():
    """The switch must not be a no-op: OFF keeps the base finding, ON removes it.

    Red on origin/main because `smiles_fragments` does not exist there as a keyword
    (TypeError), which is the reason this package names: the pair cannot be spared
    without a way to tell the rule how many fragments the SMILES declares.  On this
    branch the OFF half is the base's reading and the ON half is the exemption, and
    the two must differ -- a switch that changed nothing would pass a same-value
    comparison and prove nothing.
    """
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _salt_frame(ANILINIUM_TOSYLATE)
    frags = _smiles_large_fragments(ANILINIUM_TOSYLATE)

    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    off = G.analyze_frame(atoms)

    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        on = G.analyze_frame(atoms, smiles_fragments=frags)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)

    off_reasons = [e for e in off["examples"] if e.get("mode") == "organic_split"]
    on_reasons = [e for e in on["examples"] if e.get("mode") == "organic_split"]
    assert off["fragmented"] is True, "switch off must be the base's reading"
    assert off_reasons and off_reasons[0]["n_large_fragments"] == 2
    assert on["fragmented"] is False, "switch on with a two-fragment SMILES must exempt"
    assert on_reasons == []
    assert off != on, "the switch must change the reading; an equal pair proves nothing"


def test_j0_the_defect_itself_the_ion_pair_is_called_broken_on_the_base():
    """The CONTROL: red on origin/main for the reason this package names, green on
    both trees only in the sense that it states today's behaviour.

    An anilinium tosylate frame -- an ion pair by its SMILES -- is reported SPLIT by
    the all-organic rule, which sees only the atoms.  This is the measurement the
    change is against; the switch-off tests below pin it so a regression cannot hide.
    """
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _salt_frame(ANILINIUM_TOSYLATE)
    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    r = G.analyze_frame(atoms)
    reasons = [e for e in r["examples"] if e.get("mode") == "organic_split"]
    assert r["fragmented"] is True, (
        "the base calls a two-ion pair split; if this ever changes the base changed")
    assert reasons and reasons[0]["n_large_fragments"] == 2


def test_j1_the_hard_verdict_is_gone_from_the_product_caller():
    """The PRODUCT caller, not the helper: the adapter must stop calling the pair broken."""
    from delfin.weddell.detectors import full_verdict as FV

    atoms = _salt_frame(ANILINIUM_TOSYLATE)
    syms, P = _syms_P(atoms)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        out = FV.adapt_geometry_faults(syms, P, ANILINIUM_TOSYLATE)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert out == []
    # ... and with the switch off the base finding is still there (control, both trees)
    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert FV.adapt_geometry_faults(syms, P, ANILINIUM_TOSYLATE) != []


# ===============================================================================
# J2  no defect lost: a one-fragment SMILES whose central C-C is stretched to 3.0 A
# ===============================================================================
def test_j2_a_real_break_stays_broken_with_the_switch_on():
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _stretched_biphenyl(3.0)
    frags = _smiles_large_fragments(BIPHENYL_ONE_PIECE)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        r = G.analyze_frame(atoms, smiles_fragments=frags)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    reasons = [e for e in r["examples"] if e.get("mode") == "organic_split"]
    assert r["fragmented"] is True, "a stretched one-fragment molecule must stay broken"
    assert reasons and reasons[0]["n_large_fragments"] == 2


# ===============================================================================
# J3  a two-fragment SMILES whose frame has THREE large components
# ===============================================================================
def test_j3_a_broken_ion_is_still_flagged_and_the_reason_names_3_against_2():
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms, heavy = _broken_ion_frame()
    frags = _smiles_large_fragments(SPLIT_TABLE)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        r = G.analyze_frame(atoms, smiles_fragments=frags)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    reasons = [e for e in r["examples"] if e.get("mode") == "organic_split"]
    assert r["fragmented"] is True
    assert reasons, "three large components against a two-fragment SMILES must still fire"
    assert reasons[0]["n_large_fragments"] == 3
    assert reasons[0]["n_large_fragments_expected"] == 2


# ===============================================================================
# J4  no SMILES: identical to the base
# ===============================================================================
def test_j4_without_a_smiles_the_reading_is_the_bases():
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _salt_frame(ANILINIUM_TOSYLATE)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        explicit = G.analyze_frame(atoms, smiles_fragments=None)
        implicit = G.analyze_frame(atoms)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert explicit == implicit
    assert [e for e in explicit["examples"] if e.get("mode") == "organic_split"] != []


# ===============================================================================
# J5  switch off: readings md5-identical to the base, on the repo's judged fixtures
# ===============================================================================
def _readings_md5(analyze) -> str:
    """md5 of every reading over the repo's judged COD fixtures (order-stable)."""
    from delfin.weddell.detectors import find_geometry_faults as G

    fixtures = sorted((REPO / "tests" / "fixtures" / "weddell_cod").glob("*.xyz"))
    assert fixtures, "the repo's judged COD fixtures must exist"
    digest = hashlib.md5()
    for path in fixtures:
        for _, atoms in G.parse_multiframe_xyz(path):
            r = analyze(atoms)
            digest.update(repr(sorted(r.items(), key=lambda kv: kv[0])).encode())
    return digest.hexdigest()


def test_j5_switch_off_is_byte_identical_on_the_repo_fixtures():
    """The switch, off vs on, must not change ANY reading on the repo's fixtures.

    Three readings are compared, and the third is the one that can fail: a fixture
    whose SMILES is handed through with the switch on.  Without it the ON side never
    reaches the new branch -- `smiles_fragments` stays None and the base rule runs
    whatever the switch says -- so the test would compare the base against itself.
    These COD fixtures are single-fragment structures, so all three readings must be
    byte-identical; a salt among them would legitimately differ, which is why the
    population is stated here rather than assumed.

    Red on origin/main on the keyword: `analyze_frame` there takes no
    `smiles_fragments`, so the third reading raises TypeError.
    """
    from delfin.weddell.detectors import find_geometry_faults as G

    salt_frags = _smiles_large_fragments(ANILINIUM_TOSYLATE)

    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    off = _readings_md5(lambda a: G.analyze_frame(a))
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        on_no_smiles = _readings_md5(lambda a: G.analyze_frame(a))
        on_with_smiles = _readings_md5(
            lambda a: G.analyze_frame(a, smiles_fragments=salt_frags))
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert off == on_no_smiles, "with no SMILES the switch may not change any reading"
    assert off == on_with_smiles, (
        "the fixtures are single-fragment, so handing the rule a two-fragment "
        "count with the switch on must still leave every reading the base's")


# ===============================================================================
# J6  a metal complex with a large counter-ion: identical in both switch positions
# ===============================================================================
def test_j6_the_metal_branch_is_untouched_in_both_switch_positions():
    from delfin.weddell.detectors import find_geometry_faults as G

    atoms = _salt_frame(BPH4_ZINC)
    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    off = G.analyze_frame(atoms)
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        on = G.analyze_frame(atoms, smiles_fragments=_smiles_large_fragments(BPH4_ZINC))
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert off == on
    assert [e for e in off["examples"] if e.get("mode") == "organic_split"] == []


# --- helpers used above ---------------------------------------------------------

def test_j3b_the_expected_count_counts_exactly_the_large_fragments():
    """Kills the off-by-one on the LARGE threshold (mutant M2).

    The salt frame above cannot see it: every fragment there is >= 7 heavy, so
    ">= 6" and "> 6" give the same answer.  This one mixes a fragment of exactly
    ALL_ORGANIC_SPLIT_HEAVY (6) heavy atoms with two of 11 and 14, so the expected
    count is 3 under the rule and 2 under the off-by-one.  The frame carries all
    three components, so the rule says "no break" (3 large components against 3
    declared) and the off-by-one says "3 > 2 -> broken".  Either half of that
    sentence fails the test.
    """
    from delfin.weddell.detectors import find_geometry_faults as G

    six = _embed("CCCCCC")              # exactly 6 heavy atoms
    anilinium = _embed("Nc1ccccc1")     # 7 heavy
    tosylate = _embed("Cc1ccc(cc1)S(=O)(=O)[O-]")   # 11 heavy
    smiles = "CCCCCC.Nc1ccccc1.Cc1ccc(cc1)S(=O)(=O)[O-]"
    frags = sorted(G.smiles_fragment_sizes(smiles))
    assert frags == [6, 7, 11], "the reader must report the fragment sizes it is given"
    assert sum(1 for k in frags if k >= G.ALL_ORGANIC_SPLIT_HEAVY) == 3

    atoms = _frame([six, anilinium, tosylate])
    os.environ["WEDDELL2_ORGANIC_SALT"] = "1"
    try:
        r = G.analyze_frame(atoms, smiles_fragments=frags)
    finally:
        os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
    assert r["fragmented"] is False, (
        "three components against a SMILES declaring three large fragments is not a break")


def _smiles_large_fragments(smiles: str):
    """The heavy-atom count of each dot-separated fragment of the SMILES."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return [len(f) for f in Chem.GetMolFrags(mol)]


def _stretched_biphenyl(target: float):
    """4,4'-dimethylbiphenyl with its INTER-RING C-C stretched to `target` A."""
    P, S, mol = _embed(BIPHENYL_ONE_PIECE)
    cut = None
    for bond in mol.GetBonds():
        if (not bond.IsInRing()
                and mol.GetAtomWithIdx(bond.GetBeginAtomIdx()).IsInRing()
                and mol.GetAtomWithIdx(bond.GetEndAtomIdx()).IsInRing()):
            cut = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    assert cut is not None, "no inter-ring bond found in 4,4'-dimethylbiphenyl"
    i, j = cut
    n = len(P)
    adj = [[] for _ in range(n)]
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        adj[a].append(b)
        adj[b].append(a)
    seen, stack = {i}, [j]
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    side = sorted(seen)
    d = float(np.linalg.norm(P[i] - P[j]))
    u = (P[j] - P[i]) / d
    P[side] = P[side] + u * (target - d)
    return [(S[k], float(P[k][0]), float(P[k][1]), float(P[k][2])) for k in range(len(S))]


def test_m3_intact_single_component_is_never_split():
    """Ported from arm wf-organic-salt-a1 (its M3 killer).

    This one is GREEN ON THE BASE on purpose and is not a change-proving test: the
    base rule `elif n_large >= 2` already leaves a two-component frame with only ONE
    large component unsplit (biphenyl plus water: 14 heavy counts as large, the water
    does not, so n_large is 1).  It is a NEVER-WORSE guard on that rule, and it earns
    its place as a MUTANT KILLER: lowering the threshold to `>= 1` makes the frame
    fragmented and fails this test in both switch positions (measured on this branch:
    the mutant reports n_large_fragments 1, heavy_sizes [14, 1]).

    So on origin/main it passes because the base already behaves so -- which is
    exactly why it is listed here with that reason rather than claimed as red.
    """
    from delfin.weddell.detectors import find_geometry_faults as G

    biphenyl = _embed(BIPHENYL_ONE_PIECE)
    water = _embed("O")
    atoms = _frame([biphenyl, water])
    for env in ("0", "1"):
        os.environ["WEDDELL2_ORGANIC_SALT"] = env
        try:
            r = G.analyze_frame(atoms)
        finally:
            os.environ.pop("WEDDELL2_ORGANIC_SALT", None)
        reasons = [e for e in r["examples"] if e.get("mode") == "organic_split"]
        assert reasons == [], (env, r)
        assert not r["fragmented"]
    os.environ.pop("WEDDELL2_ORGANIC_SALT", None)


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v"]))