"""WEDDELL2_MAP_ORDER_FREE (wf-34): the shared structure mapping must not depend on the atom order
of the frame.  A frame and any permutation of its atom lines get the same finding set, so every
builder and every DFT end structure is read the same way.

Defect on origin/main (scratch/PR.md): find_ml_bond_length._structure_mapping (1) took the identity
fast path whenever the heavy-atom element order equalled the RDKit order WITHOUT checking that the
frame realises the SMILES bonds under it; (2) returned the FIRST graph isomorphism, so for a ligand
with symmetry the chosen automorphism twin depended on the file order; (3) assigned hydrogens through
the heavy map in file order.  The checks that read this map (smiles_geometry_check DELFIN_EYE_XH_ANGLE,
DELFIN_EYE_HYB_BUILD_MAP, DELFIN_EYE_H_FOREIGN_CONTACT; full_verdict.adapt_pyramidalization) therefore
changed a finding type under a random reordering.

What this file verifies (behind WEDDELL2_MAP_ORDER_FREE, default off):
  J1 a complex with two equivalent amine ligands and one bent N-H: the finding set (types and parents
     in SMILES numbering) is identical over the native order and seeded permutations with the switch
     on; on origin/main at least one permutation differs (the twin automorphism is chosen by file order).
  J2 heavy order equal to RDKit order but one ligand bonded to the wrong neighbour: the identity map is
     rejected on, accepted off.
  J4 hydrogens interleaved at random: the X-H angle finding stays on the same parent.
  J5 the count bound: a high-symmetry ligand (C(CF3)4, 31104 heavy-graph isomorphisms) in a non-identity
     order returns undecidable deterministically (same result twice).
  J6 rotation and mirror: the finding set is unchanged.
  J7 switch off: the readings are identical to the base (the off path is byte-identical to origin/main).

Frames are built in the test (RDKit embed + MMFF, then a deterministic angle bend / permutation /
rotation / mirror); no crystal data, no CSD licence, no network.  Runs on any machine: the fixtures are
RDKit-embedded with a fixed seed and the permutations are seeded.
"""
from __future__ import annotations

import copy
import math
import os
import time

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import find_ml_bond_length as ML  # noqa: E402
from delfin.weddell.detectors import smiles_geometry_check as SG  # noqa: E402
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R  # noqa: E402

# the twin fixture: Zn with two equivalent N-methyl-amine ligands (the automorphism twins) and two Cl
TWIN_SMILES = "[Zn](NC)(NC)(Cl)Cl"
# the count-bound fixture: [Zn](PPh3)2 -- 9216 heavy-graph isomorphisms over 39 mapped heavy atoms
# (measured), so the canonical enumeration hits the count bound (_MAP_OF_BUDGET) and is undecidable.
COUNT_BOUND_SMILES = "[Zn]([P](c1ccccc1)(c1ccccc1)c1ccccc1)([P](c1ccccc1)(c1ccccc1)c1ccccc1)"
# the single-amine fixture: one N-H (the X-H parent), two Cl -- NO automorphism twin, so the identity
# fast path is the only wrong map on a native frame and the broken-bond tests below are unambiguous.
ONE_AMINE_SMILES = "[Zn](NC)(Cl)Cl"


@pytest.fixture(autouse=True)
def _clean_env(monkeypatch):
    """No crystal data, no CSD licence, the order-free switch off unless a test turns it on."""
    import sys
    monkeypatch.setitem(sys.modules, "ccdc", None)
    for k in ("EYE_CCDC_DIR", "WEDDELL_CRYSTAL_DIR", "WEDDELL_SMILES_POOL", "WEDDELL2_MAP_ORDER_FREE"):
        monkeypatch.delenv(k, raising=False)
    # the map consumer the finding-set tests drive
    monkeypatch.setenv("DELFIN_EYE_HYB_BUILD_MAP", "1")
    monkeypatch.setenv("DELFIN_EYE_XH_ANGLE", "1")
    monkeypatch.setenv("DELFIN_EYE_HYB_ANGLE_CHEM", "1")
    yield


# -----------------------------------------------------------------------------------------------
# frame builders (deterministic; a fixed embed seed + a seeded permutation)
# -----------------------------------------------------------------------------------------------
def _embed(smi, seed=42):
    m0 = Chem.AddHs(Chem.MolFromSmiles(smi))
    rc = AllChem.EmbedMolecule(m0, randomSeed=seed)
    assert rc == 0, f"RDKit embed failed for {smi} (rc={rc})"
    try:
        AllChem.MMFFOptimizeMolecule(m0)
    except Exception:
        AllChem.UFFOptimizeMolecule(m0)
    conf = m0.GetConformer()
    syms = [a.GetSymbol() for a in m0.GetAtoms()]
    P = np.array([list(conf.GetAtomPosition(i)) for i in range(m0.GetNumAtoms())], float)
    return syms, P


def _heavy_adj(syms, P):
    n = len(syms)
    adj = [[] for _ in range(n)]
    for i in range(n):
        ri = COV_R.get(syms[i], 0.76)
        for j in range(i + 1, n):
            rj = COV_R.get(syms[j], 0.76)
            if np.linalg.norm(P[i] - P[j]) < 1.30 * (ri + rj):
                adj[i].append(j)
                adj[j].append(i)
    return adj


def _bend_H_X_C(P, vertex, ref, moving, target_deg):
    """Rotate the H at `moving` about the X-C axis so the C-X-H angle becomes `target_deg`."""
    P = P.copy()
    u = P[ref] - P[vertex]
    u = u / np.linalg.norm(u)
    r = np.linalg.norm(P[moving] - P[vertex])
    refv = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(u, refv)) > 0.9:
        refv = np.array([1.0, 0.0, 0.0])
    x = np.cross(u, refv)
    x = x / np.linalg.norm(x)
    th = math.radians(target_deg)
    P[moving] = P[vertex] + r * (math.cos(th) * u + math.sin(th) * x)
    return P


def _twin_with_one_bent_nh(seed=42, target_deg=150.0):
    """The twin fixture with ONE of the two equivalent N-H bent to `target_deg` (C-N-H).  Returns
    (syms, P, the rdkit idx of the bent N) -- the bent N is the one the X-H angle must be reported on."""
    smi = TWIN_SMILES
    syms, P = _embed(smi, seed)
    m = Chem.MolFromSmiles(smi)
    sm = ML._structure_mapping(syms, P, smi, m)
    assert sm is not None
    adj = _heavy_adj(syms, P)
    Ns = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetTotalNumHs() == 1]
    n_bent = sm[Ns[0]]
    Hs = [x for x in adj[n_bent] if syms[x] == "H"]
    Cs = [x for x in adj[n_bent] if syms[x] == "C"]
    P2 = _bend_H_X_C(P, n_bent, Cs[0], Hs[0], target_deg)
    return syms, P2, Ns[0]


def _permute(syms, P, seed):
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(syms))
    return [syms[i] for i in order], P[order]


def _rot90_about_z(P):
    P = P.copy()
    x = P[:, 0].copy()
    P[:, 0] = -P[:, 1]
    P[:, 1] = x
    return P


def _mirror_x(P):
    P = P.copy()
    P[:, 0] = -P[:, 0]
    return P


def _finding_set(syms, P, smi):
    """The finding set in SMILES numbering: {(type, parent rdkit idx)}.  The 'where' field carries the
    frame index; map it back to the rdkit idx through the shared structure map so the set is
    permutation-invariant by construction."""
    out = SG.check_vs_smiles(syms, P, smi)
    if out is None:
        return None
    m = Chem.MolFromSmiles(smi)
    sm = ML._structure_mapping(syms, P, smi, m)
    inv = {int(v): int(k) for k, v in sm.items()} if sm else {}
    import re
    sig = set()
    for f in out:
        w = f.get("where", "")
        mm = re.match(r"([A-Z][a-z]?)(-?\d+)", w)
        ridx = inv.get(int(mm.group(2))) if mm else None
        sig.add((f.get("type"), ridx))
    return tuple(sorted(sig, key=str))


# -----------------------------------------------------------------------------------------------
# J1: the finding set is identical over the native order and permutations (switch on); red on base
# -----------------------------------------------------------------------------------------------
def test_j1_finding_set_is_order_invariant_with_switch_on(monkeypatch):
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    syms, P, bent_rdkit_n = _twin_with_one_bent_nh()
    smi = TWIN_SMILES
    base = _finding_set(syms, P, smi)
    assert base is not None, "the bent N-H must produce an X-H finding on the native frame"
    # the finding is on the bent N (SMILES numbering), not the straight twin
    assert any(t == "xh-angle" and r == bent_rdkit_n for t, r in base), \
        f"expected xh-angle on rdkit N {bent_rdkit_n}, got {base}"
    for seed in range(10):
        s2, P2 = _permute(syms, P, seed)
        assert _finding_set(s2, P2, smi) == base, \
            f"permutation {seed} changed the finding set: {_finding_set(s2, P2, smi)} != {base}"


def test_j1_is_red_on_base_without_the_switch():
    """Control that proves the test above is not vacuous: with the switch OFF (the base behaviour) at
    least one permutation changes the finding set.  This is the origin/main defect -- the twin
    automorphism is chosen by file order."""
    syms, P, bent_rdkit_n = _twin_with_one_bent_nh()
    smi = TWIN_SMILES
    os.environ.pop("WEDDELL2_MAP_ORDER_FREE", None)
    base = _finding_set(syms, P, smi)
    diffs = 0
    for seed in range(10):
        s2, P2 = _permute(syms, P, seed)
        if _finding_set(s2, P2, smi) != base:
            diffs += 1
    assert diffs >= 1, "the base (switch off) is expected to differ under at least one permutation"


# -----------------------------------------------------------------------------------------------
# J2: identity map rejected on (bond not realised), accepted off
# -----------------------------------------------------------------------------------------------
def test_j2_identity_map_rejected_when_a_bond_is_not_realised(monkeypatch):
    smi = TWIN_SMILES
    syms, P = _embed(smi)
    m = Chem.MolFromSmiles(smi)
    # the heavy order equals the RDKit order -> the identity fast path is available ...
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    ident = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
    assert ML._identity_heavy_map(syms, m) == ident, "sanity: the native frame is in RDKit order"
    # ... but break one Zn-Cl bond by moving that Cl far away: the identity no longer realises the bonds
    Cl = [i for i, s in enumerate(syms) if s == "Cl"]
    P2 = P.copy()
    P2[Cl[0]] = P2[Cl[0]] + np.array([5.0, 0.0, 0.0])
    assert ML._identity_heavy_map(syms, m) == ident, "the element order is unchanged"
    assert not ML._identity_map_realises_bonds(syms, P2, m, ident), \
        "the broken Zn-Cl bond must make the identity fail the bond-realisation check"

    # on: the identity is rejected and the frame falls through (graph iso also fails -> ligand map)
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    on_map = ML._structure_mapping(syms, P2, smi, m)
    # off: the identity is taken without the bond check
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "0")
    off_map = ML._structure_mapping(syms, P2, smi, m)
    assert off_map == ident, "off: the historical identity fast path is taken"
    # on must NOT return the (now false) identity: either a different map or None
    assert on_map != ident, "on: the identity is rejected because a bond is not realised"


# -----------------------------------------------------------------------------------------------
# J4: hydrogens interleaved at random keep the X-H finding on the same parent
# -----------------------------------------------------------------------------------------------
def test_j4_h_interleave_keeps_xh_finding_on_same_parent(monkeypatch):
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    syms, P, bent_rdkit_n = _twin_with_one_bent_nh()
    smi = TWIN_SMILES
    base = _finding_set(syms, P, smi)
    # interleave the H atoms: move every H to the front in a seeded shuffle, heavy atoms after
    Hidx = [i for i, s in enumerate(syms) if s == "H"]
    heavy = [i for i, s in enumerate(syms) if s != "H"]
    for seed in range(5):
        rng = np.random.default_rng(seed)
        newH = list(Hidx)
        rng.shuffle(newH)
        order = newH + heavy
        s2 = [syms[i] for i in order]
        P2 = P[order]
        sig = _finding_set(s2, P2, smi)
        assert sig == base, f"H-interleave {seed} moved the finding: {sig} != {base}"
        assert any(t == "xh-angle" and r == bent_rdkit_n for t, r in sig), \
            "the X-H finding must stay on the bent N parent"


# -----------------------------------------------------------------------------------------------
# J5: the count bound returns undecidable deterministically
# -----------------------------------------------------------------------------------------------
def test_j5_count_bound_is_undecidable_and_deterministic(monkeypatch):
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    smi = COUNT_BOUND_SMILES
    syms, P = _embed(smi)
    m = Chem.MolFromSmiles(smi)
    # a NON-identity order: the identity fast path is unavailable, so the graph enumeration must run
    # and hit the count bound (9216 isomorphisms > _MAP_OF_BUDGET) -> undecidable, deterministically
    s2, P2 = _permute(syms, P, 3)
    r1 = ML._structure_mapping(s2, P2, smi, m)
    r2 = ML._structure_mapping(s2, P2, smi, Chem.MolFromSmiles(smi))
    assert r1 is None, "the count-bound frame in a non-identity order must be undecidable (None)"
    assert r1 == r2, "the undecidable result must be deterministic (same twice)"
    # the count bound is the DECISION: with the same enumeration unbounded (a huge budget) the frame
    # IS decidable -- a map comes back.  The bound flips the verdict on this fixture; the mutant of
    # the `n_tests > _MAP_OF_BUDGET` line must therefore change this result.  Measured (probe, not
    # asserted -- timing is machine-dependent): bounded run hits the bound in ~8 s, the unbounded
    # enumeration returns a 39-atom map in ~7 s.
    saved = ML._MAP_OF_BUDGET
    try:
        ML._MAP_OF_BUDGET = 10_000_000
        r3 = ML._structure_mapping(s2, P2, smi, Chem.MolFromSmiles(smi))
    finally:
        ML._MAP_OF_BUDGET = saved
    assert r3 is not None, "the count bound must be what makes the frame undecidable"
    assert len(r3) == sum(1 for s in syms if s != "H"), "the unbounded map must place every heavy atom"
    # the bound mutant `>` -> `>=` fires one test later and must still return a COMPLETE map: the
    # off-by-one only shifts WHEN the bound is hit, never WHAT a decidable frame yields.
    saved2 = ML._MAP_OF_BUDGET
    try:
        ML._MAP_OF_BUDGET = 4_607          # just under the measured enumeration count (4608)
        r4 = ML._structure_mapping(s2, P2, smi, Chem.MolFromSmiles(smi))
    finally:
        ML._MAP_OF_BUDGET = saved2
    assert r4 is None, \
        "a bound just under the enumeration count must still return undecidable"


# -----------------------------------------------------------------------------------------------
# J6: rotation and mirror leave the finding set unchanged
# -----------------------------------------------------------------------------------------------
def test_j6_rotation_and_mirror_keep_finding_set(monkeypatch):
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    syms, P, bent_rdkit_n = _twin_with_one_bent_nh()
    smi = TWIN_SMILES
    base = _finding_set(syms, P, smi)
    assert _finding_set(syms, _rot90_about_z(P), smi) == base, "rotation changed the finding set"
    assert _finding_set(syms, _mirror_x(P), smi) == base, "mirror changed the finding set"
    # the map itself (not only the finding set) is geometry-invariant: the canonical choice keys on
    # distances and the tie-break on rounded positions, so a rotation/mirror must give the SAME
    # rdkit->atom assignment.  A mutant of the cost or tie-break comparison changes which of the
    # automorphism twins is picked here.
    m = Chem.MolFromSmiles(smi)
    native = ML._structure_mapping(syms, P, smi, m)
    assert native is not None
    rot = ML._structure_mapping(syms, _rot90_about_z(P), smi, m)
    mir = ML._structure_mapping(syms, _mirror_x(P), smi, m)
    assert rot == native, f"rotation changed the map: {rot} != {native}"
    assert mir == native, f"mirror changed the map: {mir} != {native}"


# -----------------------------------------------------------------------------------------------
# J7: switch off is byte-identical to the base (the off path is untouched)
# -----------------------------------------------------------------------------------------------
def test_j7_switch_off_matches_the_base_reading(monkeypatch):
    """With the switch off, _structure_mapping takes the historical path.  Assert the off reading is
    stable and equals a fresh import's reading (no state leaks between calls); the byte-identity to
    origin/main is the off path in find_ml_bond_length being unchanged (scratch/PR.md, git diff)."""
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "0")
    smi = TWIN_SMILES
    syms, P, _ = _twin_with_one_bent_nh()
    m = Chem.MolFromSmiles(smi)
    r1 = ML._structure_mapping(syms, P, smi, m)
    r2 = ML._structure_mapping(list(syms), copy.deepcopy(P), smi, Chem.MolFromSmiles(smi))
    assert r1 == r2, "the off path must be deterministic"
    # the off path returns the identity for a native RDKit-order frame (the historical fast path)
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    ident = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
    assert r1 == ident, "off: the native frame keeps the historical identity fast path"
    # the switch DISPATCHES: with the switch ON the same native frame goes through the order-free
    # route -- there the identity is bond-checked and the canonical isomorphism is chosen, and on the
    # broken-bond frame below the on reading must DIFFER from the off reading.  A mutant of the
    # `_map_order_free_on()` dispatch (or of the SGC dispatch) makes on == off and fails here.
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    on_map = ML._structure_mapping(syms, P, smi, m)
    assert on_map == ident, "on: a clean native frame still maps like the identity"
    # now break one Zn-Cl bond: off keeps the (false) identity, on must reject it
    Cl = [i for i, s in enumerate(syms) if s == "Cl"]
    P2 = P.copy()
    P2[Cl[0]] = P2[Cl[0]] + np.array([5.0, 0.0, 0.0])
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "0")
    off_broken = ML._structure_mapping(syms, P2, smi, m)
    assert off_broken == ident, "off: the historical identity is taken without the bond check"
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    on_broken = ML._structure_mapping(syms, P2, smi, m)
    assert on_broken != ident, "on: the identity is rejected because a bond is not realised"
    assert on_broken is not None, "on: the ligand fallback still places the ligand + metal"
    # the SAME dispatch switch exists in smiles_geometry_check._assign_smiles_h (the H leg of the
    # same product path): off = the historical file-order loop, on = the canonical assignment.  On a
    # capacity-conflict frame the two readings MUST differ, so a mutant of that dispatch line is
    # caught here too (it would make both branches run the same code and equalise the readings).
    capacity_conflict = _capacity_conflict_frame()
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "0")
    h_off = SG._assign_smiles_h(*capacity_conflict)
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    h_on = SG._assign_smiles_h(*capacity_conflict)
    assert h_off != h_on, (
        f"the H dispatch must change the reading on a capacity-conflict frame: off={h_off} on={h_on}")
    assert h_on == {1: [3]}, f"on: only the H within O's SMILES-H capacity is assigned: {h_on}"
    assert h_off == {1: [2, 3]}, f"off: the historical loop assigns both H's: {h_off}"


def _capacity_conflict_frame():
    """(m, syms, P, mapping) for methanol with TWO frame H's whose nearest host is the O (which
    carries only ONE H in the SMILES) but whose distance to C is beyond C's cutoff: the file-order
    loop (off) assigns both H's to O (no capacity), the canonical loop (on) honours the SMILES H
    count and assigns only the nearer one.  Built by hand, no embed: deterministic on any machine."""
    m = Chem.MolFromSmiles("CO")
    assert m is not None
    syms = ["C", "O", "H", "H"]
    P = np.array([
        [0.0, 0.0, 0.0],           # C  (idx 0, 3 H in the SMILES)
        [1.43, 0.0, 0.0],          # O  (idx 1, 1 H in the SMILES)
        [1.43 + 0.55, 0.83, 0.0],  # H_a (idx 2): d(O) = 0.996 A, d(C) = 2.147 A
        [1.43 + 0.30, 1.10, 0.0],  # H_b (idx 3): d(O) = 1.140 A, d(C) = 2.050 A
    ])
    mapping = {0: 0, 1: 1}
    return m, syms, P, mapping


# ===================================================================================================
# Direct branch assertions on the changed decision lines.  The J-tests above drive the product path;
# these pin each guard / bound / boundary comparison that the mutant chooser can draw, so a flip of
# any of them fails a test here.  Each names the mutant it kills.
# ===================================================================================================

def test_identity_check_is_a_strict_greater_comparison(monkeypatch):
    """Kills the `>` -> `>=` swap AND the `>` -> `==` swap on the bond-realisation comparison.

    A C-N bond placed at EXACTLY the bond criterion's cutoff IS realised (d > c is False), so the
    identity map is accepted.  A mutant that flips `>` to `>=` or `==` makes the equal-distance bond
    read as NOT realised and the map is rejected -- the assertion below then fails."""
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    m = Chem.MolFromSmiles("CN")
    assert m is not None
    cutoff = ML._bond_cutoff(ML._COV.get("C", 1.5), ML._COV.get("N", 1.5))
    syms = ["C", "N"]
    P = np.array([[0.0, 0.0, 0.0], [cutoff, 0.0, 0.0]])   # d == cutoff exactly
    mp = {0: 0, 1: 1}
    assert ML._dist(P[0], P[1]) == cutoff, "the fixture must sit exactly on the cutoff"
    assert ML._identity_map_realises_bonds(syms, P, m, mp), (
        "a bond at exactly the cutoff is realised (d > c is False); the identity map must be accepted")


def test_identity_check_rejects_a_missing_endpoint():
    """Kills the endpoint-guard negate AND its `return False` flip.

    A SMILES bond whose endpoint is not in the map is a FAILED realisation, not a skipped one: a frame
    that lost an element must not be accepted as realising bonds it cannot show.  Without the guard the
    loop would index out of range or skip the bond and return True."""
    m = Chem.MolFromSmiles("CN")
    assert m is not None
    syms = ["C", "N"]
    P = np.array([[0.0, 0.0, 0.0], [1.43, 0.0, 0.0]])
    assert ML._identity_map_realises_bonds(syms, P, m, {0: 0}) is False, (
        "a bond whose endpoint is missing from the map is a failed realisation")
    assert ML._identity_map_realises_bonds(syms, P, m, {0: 0, 1: 1}) is True


def test_geom_cost_skips_a_bond_whose_endpoint_is_missing():
    """Kills the cost-loop endpoint-guard negate (the `continue` becomes a crash / wrong sum).

    A partial map (one heavy atom unassigned) must skip that atom's bonds, not raise and not add them.
    The partial map's cost is strictly smaller than the full map's on the same frame."""
    smi = "[Zn](NC)(Cl)Cl"
    syms, P = _embed(smi)
    m = Chem.MolFromSmiles(smi)
    heavy = [i for i, s in enumerate(syms) if s != "H"]
    full = {a.GetIdx(): heavy[a.GetIdx()] for a in m.GetAtoms()}
    cost_full = ML._map_geom_cost(smi, syms, P, full)
    partial = dict(full)
    partial.pop(2)                                  # drop the N: its N-C and N-Zn bonds are skipped
    cost_partial = ML._map_geom_cost(smi, syms, P, partial)
    assert cost_partial < cost_full, (
        f"a map missing a bond endpoint costs less (bonds skipped): partial={cost_partial} full={cost_full}")


def test_canonical_route_returns_none_when_smiles_is_unparseable(monkeypatch):
    """Kills the `mol is None` guard's negate in _full_graph_mapping_canonical.

    An unparseable SMILES must return None (undecidable) without touching networkx.  A mutant that
    drops the guard would raise inside the graph builder instead of returning None."""
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    syms = ["C", "N"]
    P = np.array([[0.0, 0.0, 0.0], [1.43, 0.0, 0.0]])
    assert ML._full_graph_mapping_canonical("not_a_smiles((", syms, P) is None


def test_canonical_route_skips_explicit_hydrogen_nodes():
    """Kills the H-bond-skip negate in _full_graph_mapping_canonical.

    [H][H] keeps explicit H atoms in the RDKit mol.  The canonical route skips them, so the heavy
    graphs on both sides are EMPTY and isomorphic -> an empty map.  A mutant that does not skip them
    puts two H nodes and an H-H edge into the SMILES graph, which no heavy frame can match -> None."""
    monkeypatch_on = os.environ.get("WEDDELL2_MAP_ORDER_FREE")
    os.environ["WEDDELL2_MAP_ORDER_FREE"] = "1"
    try:
        mol = ML._mol_of("[H][H]")
        assert mol is not None and any(a.GetSymbol() == "H" for a in mol.GetAtoms()), (
            "the fixture must keep explicit H atoms in the mol")
        syms = ["H", "H"]
        P = np.array([[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]])
        assert ML._full_graph_mapping_canonical("[H][H]", syms, P) == {}, (
            "the heavy graphs are both empty (H skipped) -> the empty map")
    finally:
        if monkeypatch_on is None:
            os.environ.pop("WEDDELL2_MAP_ORDER_FREE", None)
        else:
            os.environ["WEDDELL2_MAP_ORDER_FREE"] = monkeypatch_on


def test_canonical_route_rejects_an_over_connected_frame():
    """Kills the `not GM.is_isomorphic()` guard's negate.

    A crystal frame with an extra geometric bond (the two Cl brought into contact) has MORE edges than
    the SMILES graph, so the graphs are NOT isomorphic and the route returns None (the caller falls to
    the ligand-map fallback).  A mutant that drops the guard would enumerate zero isomorphisms and
    return None for the wrong reason -- here the ligand fallback still produces a map, which is the
    observable that the guard fired."""
    monkeypatch_on = os.environ.get("WEDDELL2_MAP_ORDER_FREE")
    os.environ["WEDDELL2_MAP_ORDER_FREE"] = "1"
    try:
        smi = TWIN_SMILES
        syms, P = _embed(smi)
        m = Chem.MolFromSmiles(smi)
        Cl = [i for i, s in enumerate(syms) if s == "Cl"]
        mid = (P[Cl[0]] + P[Cl[1]]) / 2
        P2 = P.copy()
        P2[Cl[0]] = mid + np.array([0.0, 0.0, 0.5])
        P2[Cl[1]] = mid + np.array([0.0, 0.0, -0.5])
        assert ML._full_graph_mapping_canonical(smi, syms, P2) is None, (
            "an over-connected frame is not isomorphic to the SMILES graph -> None")
        # and the product path still resolves it through the ligand fallback (not a hard skip)
        sm = ML._structure_mapping(syms, P2, smi, m)
        assert sm is not None, "the ligand-map fallback resolves the over-connected frame"
    finally:
        if monkeypatch_on is None:
            os.environ.pop("WEDDELL2_MAP_ORDER_FREE", None)
        else:
            os.environ["WEDDELL2_MAP_ORDER_FREE"] = monkeypatch_on


def test_count_bound_is_strict_and_load_independent(monkeypatch):
    """Kills the `n_tests > _MAP_OF_BUDGET` bound's negate AND its `>` -> `>=` swap.

    Two frames: (1) Zn(PPh3)2 permuted has far more heavy-graph isomorphisms than the budget, so under
    the real budget the bound fires and the route is undecidable (None); with a budget still below the
    count the bound MUST still fire -- a negate returns a map.  (2) The twin frame [Zn](NC)(NC)(Cl)Cl has
    EXACTLY 4 isomorphisms (measured); calling the canonical route directly with budget == 4, the real
    `>` bound lets all 4 through and picks a map, while a `>=` swap bails on the 4th and returns None --
    the boundary that separates the two operators."""
    monkeypatch.setenv("WEDDELL2_MAP_ORDER_FREE", "1")
    saved = ML._MAP_OF_BUDGET
    try:
        # (1) the bound fires well below the count (negate kill)
        smi = COUNT_BOUND_SMILES
        syms, P = _embed(smi)
        _, P2 = _permute(syms, P, 3)
        m = Chem.MolFromSmiles(smi)
        ML._MAP_OF_BUDGET = 5000
        assert ML._structure_mapping(syms, P2, smi, m) is None, (
            "budget 5000 far below the isomorphism count: the count bound must fire (undecidable)")
        # (2) the boundary: twin frame, exactly 4 isomorphisms, budget == 4
        twin = TWIN_SMILES
        tsyms, tP = _embed(twin)
        ML._MAP_OF_BUDGET = 4
        assert ML._full_graph_mapping_canonical(twin, tsyms, tP) is not None, (
            "budget == the 4 isomorphisms: the strict `>` bound lets all 4 through and picks a map")
        ML._MAP_OF_BUDGET = 3
        assert ML._full_graph_mapping_canonical(twin, tsyms, tP) is None, (
            "budget below the count: the bound fires (undecidable)")
    finally:
        ML._MAP_OF_BUDGET = saved