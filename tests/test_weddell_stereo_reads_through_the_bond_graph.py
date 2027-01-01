"""WEDDELL_STEREO_GRAPHMAP: the stereo check reads a frame through its bond graph, not its atom order.

Off (default, Paper-1 byte identity) the reader pairs the heavy atoms per element in file order: a
correct frame in another atom order is read with centres swapped. On, the verdict is the same for
every atom order, a planted inversion is still caught, and a frame whose bond graph is not that of
the SMILES is undecidable. The global-optimiser stereo gate uses the same mapping and does not
depend on the switch.
"""
from __future__ import annotations

import random

import numpy as np
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import stereo_consistency as SC  # noqa: E402

SW = "WEDDELL_STEREO_GRAPHMAP"
# three stereocentres, two of them neighbours; no symmetry
MENTHOL = "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"
MESO = "C[C@@H](O)[C@H](C)O"          # meso-2,3-butanediol (R,S)
CHIRAL_DIOL = "C[C@@H](O)[C@@H](C)O"  # (R,R) / (S,S), the diastereomer of MESO


def _gm_rows(smiles, seed=0xF00D):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=seed) == 0
    conf = m.GetConformer()
    return [(a.GetSymbol(), *conf.GetAtomPosition(a.GetIdx())) for a in m.GetAtoms()]


def _gm_text(rows):
    return f"{len(rows)}\n\n" + "\n".join(
        f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, x, y, z in rows) + "\n"


def _gm_permuted(rows, seed):
    order = random.Random(seed).sample(range(len(rows)), len(rows))
    return [rows[i] for i in order]


def _gm_label(report):
    return (report.get("ok"), report.get("n_mismatched_centers"), report.get("n_mismatched_bonds"),
            tuple(sorted((c["atom_idx"], c["declared"], c["actual"])
                         for c in report.get("mismatched_centers") or [])))


def test_the_switch_is_off_by_default(monkeypatch):
    monkeypatch.delenv(SW, raising=False)
    assert SC.stereo_graphmap_enabled() is False
    rows = _gm_permuted(_gm_rows(MENTHOL), 3)
    assert SC.stereo_consistency_report(_gm_text(rows), MENTHOL) == \
        SC.stereo_report_in_smiles_order(_gm_text(rows), MENTHOL)


def test_off_reads_the_file_order_and_flips_a_correct_frame(monkeypatch):
    """The defect the switch removes: one correct frame, many atom orders, different verdicts."""
    monkeypatch.delenv(SW, raising=False)
    rows = _gm_rows(MENTHOL)
    assert SC.stereo_consistency_report(_gm_text(rows), MENTHOL)["ok"] is True
    labels = {_gm_label(SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, s)), MENTHOL))
              for s in range(12)}
    assert len(labels) > 1


def test_on_the_verdict_does_not_depend_on_the_atom_order(monkeypatch):
    monkeypatch.setenv(SW, "1")
    for smiles in (MENTHOL, MESO, CHIRAL_DIOL, "C/C=C/C(=O)O[C@@H](C)c1ccccc1"):
        rows = _gm_rows(smiles)
        labels = {_gm_label(SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, s)), smiles))
                  for s in range(12)}
        assert labels == {(True, 0, 0, ())}, smiles


def test_on_the_mirror_image_is_inverted_at_every_centre(monkeypatch):
    monkeypatch.setenv(SW, "1")
    rows = [(s, -x, y, z) for s, x, y, z in _gm_rows(MENTHOL)]
    for seed in range(4):
        r = SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, seed)), MENTHOL)
        assert r["ok"] is False and r["n_mismatched_centers"] == 3
        assert all(c["actual"] in ("R", "S") for c in r["mismatched_centers"])


def test_on_a_planted_inversion_of_one_centre_is_caught_in_any_atom_order(monkeypatch):
    monkeypatch.setenv(SW, "1")
    flipped = Chem.Mol(Chem.MolFromSmiles(MENTHOL))
    centre = Chem.FindMolChiralCenters(flipped)[0][0]
    flipped.GetAtomWithIdx(centre).InvertChirality()
    rows = _gm_rows(Chem.MolToSmiles(flipped))    # a frame of the diastereomer, judged against MENTHOL
    for seed in range(6):
        r = SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, seed)), MENTHOL)
        assert r["ok"] is False and r["n_mismatched_centers"] == 1, seed
        assert r["atom_mapping"] == "graph"


def test_on_symmetry_a_meso_frame_matches_and_its_diastereomer_does_not(monkeypatch):
    monkeypatch.setenv(SW, "1")
    for seed in range(6):
        meso = _gm_permuted(_gm_rows(MESO), seed)
        assert SC.stereo_consistency_report(_gm_text(meso), MESO)["ok"] is True
        mirrored = [(s, -x, y, z) for s, x, y, z in meso]
        assert SC.stereo_consistency_report(_gm_text(mirrored), MESO)["ok"] is True  # its own mirror image
        wrong = _gm_text(_gm_permuted(_gm_rows(CHIRAL_DIOL), seed))
        assert SC.stereo_consistency_report(wrong, MESO)["ok"] is False


def test_on_another_bond_graph_is_undecidable_and_the_judge_stays_silent(monkeypatch):
    from delfin.weddell.detectors import full_verdict as FV
    monkeypatch.setenv(SW, "1")
    no_h = [r for r in _gm_rows(MENTHOL) if r[0] != "H"]     # same heavy atoms, other hydrogen count
    r = SC.stereo_consistency_report(_gm_text(no_h), MENTHOL)
    assert r["ok"] is None and r["atom_mapping"] == "none"
    assert r["n_declared_centers"] == 3
    syms = [s for s, *_ in no_h]
    P = np.array([p for _, *p in no_h], float)
    assert FV.adapt_stereo_cip(syms, P, MENTHOL) == []


def _gm_frame_with_a_contact(smiles):
    """ETKDG frame of *smiles* whose terminal Cl is turned (C-Cl length kept) a
    quarter of the way toward the first stereocentre: one contact read as a bond."""
    rows = _gm_rows(smiles)
    P = np.array([p for _, *p in rows], float)
    tmpl = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cl = next(a for a in tmpl.GetAtoms() if a.GetSymbol() == "Cl")
    c = cl.GetNeighbors()[0].GetIdx()
    centre = Chem.FindMolChiralCenters(Chem.MolFromSmiles(smiles))[0][0]
    d = np.linalg.norm(P[cl.GetIdx()] - P[c])
    u = 0.725 * (P[cl.GetIdx()] - P[c]) / d + 0.275 * (P[centre] - P[c]) / np.linalg.norm(P[centre] - P[c])
    P[cl.GetIdx()] = P[c] + d * u / np.linalg.norm(u)
    return [(s, *P[i]) for i, (s, *_r) in enumerate(rows)]


def test_on_a_contact_read_as_a_bond_does_not_hide_the_stereo(monkeypatch):
    """The gate maps only equal bond graphs; the judge also maps a frame that
    holds every SMILES bond plus a contact, so a clash cannot hide an inversion."""
    from rdkit.Chem import rdDetermineBonds

    from delfin.weddell.detectors import _stereo_graphmap as GM
    smiles = "CC(=O)[C@@H](CCl)[C@H](O)c1ccccc1"
    rows = _gm_frame_with_a_contact(smiles)
    geo = Chem.MolFromXYZBlock(_gm_text(rows))
    rdDetermineBonds.DetermineConnectivity(geo)
    heavy_bonds = sum(1 for b in geo.GetBonds()
                      if b.GetBeginAtom().GetAtomicNum() > 1 and b.GetEndAtom().GetAtomicNum() > 1)
    assert heavy_bonds == Chem.MolFromSmiles(smiles).GetNumBonds() + 1
    assert GM.frames_in_smiles_order(_gm_text(rows), smiles) == []        # the gate: no mapping
    flipped = Chem.MolFromSmiles(smiles)
    flipped.GetAtomWithIdx(Chem.FindMolChiralCenters(flipped)[1][0]).InvertChirality()
    flipped = Chem.MolToSmiles(flipped)
    monkeypatch.setenv(SW, "1")
    for seed in range(6):
        text = _gm_text(_gm_permuted(rows, seed))
        assert SC.stereo_consistency_report(text, smiles)["ok"] is True
        r = SC.stereo_consistency_report(text, flipped)
        assert r["ok"] is False and r["n_mismatched_centers"] == 1


def test_on_nothing_declared_and_unreadable_smiles_answer_as_before(monkeypatch):
    text = _gm_text(_gm_rows("CCO"))
    monkeypatch.setenv(SW, "1")
    on = (SC.stereo_consistency_report(text, "CCO"), SC.stereo_consistency_report(text, "C1CC"))
    monkeypatch.delenv(SW)
    off = (SC.stereo_consistency_report(text, "CCO"), SC.stereo_consistency_report(text, "C1CC"))
    assert on == off
    assert on[0]["ok"] is True and on[1]["ok"] is None


def test_the_judge_finding_follows_the_molecule_not_the_order(monkeypatch):
    """full_verdict.adapt_stereo_cip, the judge's stereo axis: off a correct permuted frame can be
    reported inverted; on it never is."""
    from delfin.weddell.detectors import full_verdict as FV
    rows = _gm_rows(MENTHOL)
    fired_off = 0
    for seed in range(12):
        perm = _gm_permuted(rows, seed)
        syms = [s for s, *_ in perm]
        P = np.array([p for _, *p in perm], float)
        monkeypatch.delenv(SW, raising=False)
        fired_off += bool(FV.adapt_stereo_cip(syms, P, MENTHOL))
        monkeypatch.setenv(SW, "1")
        assert FV.adapt_stereo_cip(syms, P, MENTHOL) == []
    assert fired_off > 0


def test_the_stereo_gate_shares_the_mapping_and_ignores_the_switch(monkeypatch):
    from delfin.common import stereo_gate
    from delfin.weddell.detectors import _stereo_graphmap as GM
    assert stereo_gate._stereo_gate_symmetry is GM.stereo_graph_symmetry
    assert stereo_gate._stereo_gate_mapping is GM.stereo_graph_mapping
    assert stereo_gate.frames_in_smiles_order is GM.frames_in_smiles_order
    assert stereo_gate.MAX_MAPPINGS == GM.MAX_MAPPINGS
    frames = [{"xyz": _gm_text(_gm_permuted(_gm_rows(MENTHOL), s))} for s in range(4)]
    frames.append({"xyz": _gm_text([(s, -x, y, z) for s, x, y, z in _gm_rows(MENTHOL)])})
    monkeypatch.delenv(SW, raising=False)
    off = stereo_gate.gate_frames(MENTHOL, frames)
    monkeypatch.setenv(SW, "1")
    assert stereo_gate.gate_frames(MENTHOL, frames) == off
    assert [v["matches_smiles"] for v in off] == [True] * 4 + [False]


# --- what coordinates cannot show: isotope-only and charge-only stereo ---
ISOTOPE_ONLY = "[13CH3][C@H](O)C"
CHARGE_ONLY = "C[C@H](C(=O)N(C)C)C([O-])=[N+](C)C"


def _gm_flip_smiles(smiles):
    mol = Chem.MolFromSmiles(smiles)
    centre = Chem.FindMolChiralCenters(mol)[0][0]
    mol.GetAtomWithIdx(centre).InvertChirality()
    return Chem.MolToSmiles(mol)


@pytest.mark.parametrize("smiles", [ISOTOPE_ONLY, CHARGE_ONLY])
def test_on_stereo_resting_on_what_coordinates_cannot_show_is_never_read_as_a_match(
        monkeypatch, smiles):
    """The two groups differ only by a 13C, or only by the resonance form: the
    coordinates cannot tell them apart. In SMILES order the frame carries the
    distinction (as switch off reads it); in any other order the answer is
    undecidable -- never "matches" for the inverted frame."""
    from delfin.common import stereo_gate

    monkeypatch.setenv(SW, "1")
    flipped = Chem.MolFromSmiles(smiles)
    flipped.GetAtomWithIdx(Chem.FindMolChiralCenters(flipped)[0][0]).InvertChirality()
    flipped = Chem.AddHs(flipped)
    assert AllChem.EmbedMolecule(flipped, randomSeed=0xF00D) == 0
    conf = flipped.GetConformer()
    # the inverted frame in SMILES order: the same atoms, one centre's tag changed
    inverted = [(a.GetSymbol(), *conf.GetAtomPosition(a.GetIdx())) for a in flipped.GetAtoms()]
    correct = _gm_rows(smiles)
    assert SC.stereo_consistency_report(_gm_text(inverted), smiles)["ok"] is False
    assert SC.stereo_consistency_report(_gm_text(correct), smiles)["ok"] is True
    for rows in (inverted, correct):
        shuffled = rows[::-1]
        report = SC.stereo_consistency_report(_gm_text(shuffled), smiles)
        assert report["ok"] is None and "cannot show" in report["error"]
        gate = stereo_gate._stereo_gate_frame_verdict(_gm_text(shuffled), smiles)
        assert gate["undecidable"] is True
    assert stereo_gate._stereo_gate_frame_verdict(_gm_text(inverted), smiles)["matches_smiles"] \
        is False


# --- bounded work ---
_C_CF3_3_ARM = "C[C@H](C(C(F)(F)F)(C(F)(F)F)C(F)(F)F)O"


def test_six_equal_chiral_arms_are_searched_in_bounded_time():
    """Six C(CF3)3-bearing chiral arms on a ring: every symmetry test is a
    canonical ranking, no backtracking search (the old pinned search ran past
    ten minutes)."""
    import time

    from delfin.weddell.detectors import _stereo_graphmap as GM

    smiles = "c1(" + _C_CF3_3_ARM + ")c(" + _C_CF3_3_ARM + ")c(" + _C_CF3_3_ARM + ")c(" \
        + _C_CF3_3_ARM + ")c(" + _C_CF3_3_ARM + ")c1" + _C_CF3_3_ARM
    GM.stereo_graph_symmetry.cache_clear()
    start = time.monotonic()
    _wanted, symmetry, bound_reached, hidden = GM.stereo_graph_symmetry(smiles, GM.MAX_MAPPINGS)
    assert time.monotonic() - start < 15.0
    assert (len(symmetry), bound_reached, hidden) == (12, False, False)


def test_a_search_past_its_work_bound_is_undecidable(monkeypatch):
    from delfin.weddell.detectors import _stereo_graphmap as GM

    arm = "C[C@H](C)O"
    smiles = "c1(" + ")c(".join([arm] * 5) + ")c1" + arm
    one_inverted = "c1(C[C@@H](C)O)c(" + ")c(".join([arm] * 4) + ")c1" + arm
    rows = _gm_permuted(_gm_rows(one_inverted), 4)
    monkeypatch.setenv(SW, "1")
    GM.stereo_graph_symmetry.cache_clear()
    assert SC.stereo_consistency_report(_gm_text(rows), smiles)["ok"] is False
    monkeypatch.setattr(GM, "MAX_ISOMORPHISM_TESTS", 2)
    GM.stereo_graph_symmetry.cache_clear()
    report = SC.stereo_consistency_report(_gm_text(rows), smiles)
    GM.stereo_graph_symmetry.cache_clear()
    assert report["ok"] is None and "bound" in report["error"]


def _gm_eight_arms(arm):
    half = f"CC(C{arm})C{arm}"
    return f"C({half})({half})({half}){half}"


def test_eight_equal_arms_stop_at_the_test_count_not_the_clock_and_hide_nothing():
    """Eight equal chiral arms: the count of isomorphism tests binds, in both
    passes and long before the watchdog, so the verdict does not depend on the
    load. Each pass has its own budget: the full-graph pass is cut short too,
    and a pass cut short says nothing about hidden placements."""
    import time

    from delfin.weddell.detectors import _stereo_graphmap as GM

    GM.stereo_graph_symmetry.cache_clear()
    start = time.monotonic()
    known = GM.stereo_graph_symmetry(_gm_eight_arms("[C@H](C)O"), GM.MAX_MAPPINGS)
    elapsed = time.monotonic() - start
    GM.stereo_graph_symmetry.cache_clear()
    _wanted, _symmetry, bound_reached, hidden = known
    assert bound_reached is True and hidden is False
    assert f"frame graph: {GM.MAX_MAPPINGS} placements and " \
           f"{GM.MAX_ISOMORPHISM_TESTS} isomorphism tests" in known.why
    assert f"full graph: {GM.MAX_MAPPINGS} placements and " \
           f"{GM.MAX_ISOMORPHISM_TESTS} isomorphism tests" in known.why
    assert "watchdog" not in known.why
    assert elapsed < GM.MAX_MAPPING_SECONDS / 2


def test_a_full_graph_pass_cut_short_reports_the_bound_not_hidden_placements(monkeypatch):
    """The full-graph pass starved of tests (as when both passes shared one
    budget) finds only the identity; that must not read as placements the
    coordinates cannot show."""
    from delfin.weddell.detectors import _stereo_graphmap as GM

    made = []
    real = GM._StereoGraphBudget

    def stereo_test_budget(tests, seconds):
        made.append(tests)
        return real(tests if len(made) == 1 else 0, seconds)

    monkeypatch.setattr(GM, "_StereoGraphBudget", stereo_test_budget)
    GM.stereo_graph_symmetry.cache_clear()
    known = GM.stereo_graph_symmetry(_gm_eight_arms("[C@H](C)O"), GM.MAX_MAPPINGS)
    GM.stereo_graph_symmetry.cache_clear()
    assert len(made) == 2
    assert known[2] is True and known[3] is False
    assert "full graph: " in known.why and " 0 isomorphism tests" in known.why


def test_a_search_the_watchdog_stops_says_its_result_depends_on_the_load(monkeypatch):
    from delfin.weddell.detectors import _stereo_graphmap as GM

    arm = "C[C@H](C)O"
    smiles = "c1(" + ")c(".join([arm] * 5) + ")c1" + arm
    monkeypatch.setattr(GM, "MAX_MAPPING_SECONDS", 0.0)
    GM.stereo_graph_symmetry.cache_clear()
    graph = GM.stereo_graph_mapping(_gm_text(_gm_rows(smiles)), smiles)
    GM.stereo_graph_symmetry.cache_clear()
    assert graph.bound_reached and "depends on the load" in graph.note


def test_on_more_contacts_than_allowed_says_so(monkeypatch):
    """A cubylmethanol frame judged against a chain of ten heavy atoms: five
    bonds the SMILES does not have, more than MAX_CONTACTS."""
    from delfin.weddell.detectors import _stereo_graphmap as GM

    monkeypatch.setenv(SW, "1")
    frame = _gm_text(_gm_rows("OCC12C3C4C1C5C2C3C45"))
    report = SC.stereo_consistency_report(frame, "C[C@H](O)CCCCCCC")
    assert report["ok"] is None
    assert f"more than {GM.MAX_CONTACTS} contacts" in report["error"]
    assert "stereo not read" in report["error"]


# --- contacts ---
# 3-methylcyclohexene with its methyl carbon pushed onto C1 (graph distance 3): the
# frame's bond graph is the SMILES graph plus that contact, and it holds the SMILES
# graph twice -- once with the methyl on the stereocentre, once on the sp2 carbon.
_GM_AMBIGUOUS_CONTACT = """\
C 0.153967 1.503083 -0.096619
C 0.807714 0.191339 -0.339517
C 0.352272 -0.996302 0.492300
C -1.098328 -1.276438 0.211967
C -1.870581 -0.095833 -0.316989
C -1.312085 1.196207 0.219308
C 0.010349 1.343849 0.210745
H 0.411139 2.083684 -1.030550
H 0.470095 2.126720 0.739264
H 0.670338 0.533913 -0.196460
H 0.452655 0.027496 -1.376825
H 0.972009 -1.900876 0.317968
H 0.462357 -0.688941 1.571441
H -1.624678 -1.600091 1.152727
H -1.207253 -2.132634 -0.496359
H -2.935347 -0.151698 -0.052557
H -1.731884 -0.087257 -1.415402
H -1.960814 1.985589 0.601971
H 0.497663 2.251143 0.582066"""


def test_on_a_contact_that_opens_a_second_reading_is_undecidable(monkeypatch):
    smiles = "C[C@H]1CCCC=C1"
    rows = [(t[0], *map(float, t[1:])) for t in
            (ln.split() for ln in _GM_AMBIGUOUS_CONTACT.splitlines())]
    monkeypatch.setenv(SW, "1")
    for seed in range(4):
        text = _gm_text(_gm_permuted(rows, seed))
        for judged in (smiles, _gm_flip_smiles(smiles)):
            report = SC.stereo_consistency_report(text, judged)
            assert report["ok"] is None and "second placement" in report["error"]


def test_on_up_to_three_contacts_are_mapped():
    """A Na+ 2.3 A from a carboxylate oxygen reads as three bonds: the salt is
    still mapped, the correct frame matches and its mirror image does not."""
    import os

    smiles = "[Na+].C[C@H](N)C(=O)[O-]"
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](N)C(=O)[O-]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=0xBEEF) == 0
    conf = mol.GetConformer()
    rows = [(a.GetSymbol(), *conf.GetAtomPosition(a.GetIdx())) for a in mol.GetAtoms()]
    oxygen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() == -1)
    x, y, z = rows[oxygen][1:]
    rows = rows + [("Na", x + 2.3, y, z)]
    mirror = [(s, -a, b, c) for s, a, b, c in rows]
    os.environ[SW] = "1"
    try:
        for seed in range(4):
            assert SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, seed)), smiles)["ok"] is True
            assert SC.stereo_consistency_report(_gm_text(_gm_permuted(mirror, seed)), smiles)["ok"] \
                is False
    finally:
        os.environ.pop(SW, None)


def test_on_the_reported_mismatch_does_not_depend_on_the_atom_order(monkeypatch):
    """Two equivalent centres, one inverted: of the readings with one mismatch the
    one at the lowest SMILES atom index is reported, in every atom order."""
    smiles = "O[C@@H](c1ccccc1)C[C@@H](O)c1ccccc1"
    rows = _gm_rows("O[C@H](c1ccccc1)C[C@@H](O)c1ccccc1")
    monkeypatch.setenv(SW, "1")
    seen = set()
    for seed in range(12):
        report = SC.stereo_consistency_report(_gm_text(_gm_permuted(rows, seed)), smiles)
        seen.add((report["ok"], tuple(c["atom_idx"] for c in report["mismatched_centers"])))
    assert seen == {(False, (1,))}
