"""isomer_key2: invariance, mirror pairs, chemist labels, noise, time, switch off.

Every structure is constructed (tests/_weddell2_isokey2_support.py); no crystal
data.  The instrument is delfin/weddell/bench/isomer_key2.py.
"""
from __future__ import annotations

import pathlib
import re
import time

import numpy as np
import pytest

from delfin.weddell.bench import isomer_key2 as K
from tests import _weddell2_isokey2_support as S

CASES = {
    "tris_delta": lambda: S.tris(delta=True),
    "tris_lambda": lambda: S.tris(delta=False),
    "tris_ab_delta": lambda: S.tris(delta=True, a="N", b="O"),
    "cis_bis": lambda: S.chelated("Co", S.OCT, [(0, 3, "N", "N"), (2, 5, "N", "N")], [(4, "Cl"), (1, "Cl")]),
    "trans_bis": lambda: S.chelated("Co", S.OCT, [(0, 2, "N", "N"), (1, 3, "N", "N")], [(4, "Cl"), (5, "Cl")]),
    "ma4b2_cis": lambda: S.mono("Co", S.OCT, ["Cl", "N", "Cl", "N", "N", "N"]),
    "ma4b2_trans": lambda: S.mono("Co", S.OCT, ["Cl", "Cl", "N", "N", "N", "N"]),
    "ma3b3_fac": lambda: S.mono("Co", S.OCT, ["Cl", "N", "Cl", "N", "Cl", "N"]),
    "ma3b3_mer": lambda: S.mono("Co", S.OCT, ["Cl", "Cl", "Cl", "N", "N", "N"]),
    "sp_cis": lambda: S.mono("Pt", S.SQP, ["Cl", "Cl", "N", "N"]),
    "sp_trans": lambda: S.mono("Pt", S.SQP, ["Cl", "N", "Cl", "N"]),
    "tet_abcd": lambda: S.mono("Zn", S.TET, ["F", "Cl", "Br", "N"]),
    "tet_a2b2": lambda: S.mono("Zn", S.TET, ["Cl", "Cl", "N", "N"]),
    "oct_abcdef": lambda: S.mono("Co", S.OCT, ["F", "Cl", "Br", "N", "O", "P"]),
}
CHIRAL = {"tris_delta", "tris_lambda", "tris_ab_delta", "cis_bis", "tet_abcd", "oct_abcdef"}


def _rec(name):
    return K.read_frame(*CASES[name]())


@pytest.mark.parametrize("name", sorted(CASES))
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_the_keys_do_not_change_under_permutation_rotation_translation(name, seed):
    syms, P = CASES[name]()
    a, b = K.read_frame(syms, P), K.read_frame(*S.moved(syms, P, seed))
    assert (a["strict"], a["mirror"]) == (b["strict"], b["mirror"])
    assert sorted(a["labels"]) == sorted(b["labels"])


@pytest.mark.parametrize("name", sorted(CASES))
def test_a_mirror_image_differs_strictly_only_when_the_frame_is_chiral(name):
    syms, P = CASES[name]()
    a, b = K.read_frame(syms, P), K.read_frame(*S.mirrored(syms, P))
    assert a["mirror"] == b["mirror"]                       # merged key: always equal
    assert a["chiral"] == b["chiral"] == (name in CHIRAL)
    assert (a["strict"] != b["strict"]) == (name in CHIRAL)


def test_delta_and_lambda_are_a_mirror_pair_and_carry_their_label():
    d, l = _rec("tris_delta"), _rec("tris_lambda")
    assert d["strict"] != l["strict"] and d["mirror"] == l["mirror"]
    assert ("", "Delta") in d["centres"][0]["labels"]
    assert ("", "Lambda") in l["centres"][0]["labels"]
    assert d["centres"][0]["poly"] == "OC-6"
    m = K.read_frame(*S.mirrored(*S.tris(delta=True)))
    assert m["strict"] == l["strict"]                       # the mirrored Delta IS the Lambda


def test_cis_bis_chelate_is_chiral_and_trans_is_not():
    cis, trans = _rec("cis_bis"), _rec("trans_bis")
    assert cis["mirror"] != trans["mirror"]
    assert ("Cl", "cis") in cis["centres"][0]["labels"]
    assert ("Cl", "trans") in trans["centres"][0]["labels"]
    assert any(lab in (("", "Delta"), ("", "Lambda")) for lab in cis["centres"][0]["labels"])
    assert not any(lab[1] in ("Delta", "Lambda") for lab in trans["centres"][0]["labels"])


@pytest.mark.parametrize("a,b,el,la,lb", [
    ("ma4b2_cis", "ma4b2_trans", "Cl", "cis", "trans"),
    ("ma3b3_fac", "ma3b3_mer", "Cl", "fac", "mer"),
    ("ma3b3_fac", "ma3b3_mer", "N", "fac", "mer"),
    ("sp_cis", "sp_trans", "Cl", "cis", "trans"),
])
def test_cis_trans_and_fac_mer_are_different_isomers_with_the_right_label(a, b, el, la, lb):
    ra, rb = _rec(a), _rec(b)
    assert ra["mirror"] != rb["mirror"] and ra["strict"] != rb["strict"]
    assert (el, la) in ra["centres"][0]["labels"]
    assert (el, lb) in rb["centres"][0]["labels"]
    assert not ra["chiral"] and not rb["chiral"]


def test_the_polyhedron_symbols():
    assert _rec("sp_cis")["centres"][0]["poly"] == "SP-4"
    assert _rec("tet_abcd")["centres"][0]["poly"] == "T-4"
    assert _rec("ma4b2_cis")["centres"][0]["poly"] == "OC-6"


def test_all_isomers_of_ma2b2c2_are_told_apart():
    """[MA2B2C2]: five diastereomers, one of them (all cis) chiral -> 6 strict, 5 merged."""
    import itertools
    strict, merged = set(), set()
    for perm in set(itertools.permutations(["F", "F", "Cl", "Cl", "N", "N"])):
        r = K.read_frame(*S.mono("Co", S.OCT, list(perm)))
        strict.add(r["strict"])
        merged.add(r["mirror"])
    assert (len(strict), len(merged)) == (6, 5)


@pytest.mark.parametrize("name", sorted(CASES))
def test_noise_of_a_builder_does_not_change_the_key(name):
    syms, P = CASES[name]()
    ref = K.read_frame(syms, P)
    for seed in range(20):
        got = K.read_frame(*S.noisy(syms, P, 0.05, seed))
        assert got["strict"] == ref["strict"], seed


def test_hapticity_is_one_donor_with_its_label():
    ring = [[1.2 * np.cos(2 * np.pi * k / 5), 1.2 * np.sin(2 * np.pi * k / 5), 1.7] for k in range(5)]
    syms = ["Fe"] + ["C"] * 5 + ["Cl", "Cl", "N"]
    legs = [[2.2 * np.cos(a) * 0.82, 2.2 * np.sin(a) * 0.82, -2.2 * 0.57] for a in (0.0, 2.094, 4.189)]
    P = np.array([[0, 0, 0]] + ring + legs, float)
    rec = K.read_frame(syms, P)
    c = rec["centres"][0]
    assert c["CN"] == 4 and ("C", "eta5") in c["labels"]
    assert rec["strict"] == K.read_frame(*S.moved(syms, P, 5))["strict"]


def test_same_isomer_is_tolerant_and_still_tells_isomers_apart():
    fac, mer = _rec("ma3b3_fac"), _rec("ma3b3_mer")
    assert K.same_isomer(fac, fac) and not K.same_isomer(fac, mer)
    d, l = _rec("tris_delta"), _rec("tris_lambda")
    assert not K.same_isomer(d, l) and K.same_isomer(d, l, mirror=True)


def test_one_key_takes_well_under_a_second():
    syms, P = S.tris()
    K.read_frame(syms, P)                                   # group tables are built once
    t0 = time.perf_counter()
    for _ in range(5):
        K.read_frame(syms, P)
    assert (time.perf_counter() - t0) / 5 < 1.0


def test_the_identity_reads_coordinate_rows_and_the_query_hook_has_values():
    syms, P = CASES["ma4b2_trans"]()
    rows = [f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(syms, P)]
    assert K.identity(True)(rows) == K.read_frame(syms, P)["mirror"]
    frame, centres = K.where_values(K.read_frame(syms, P))
    assert set(K.where_fields()) == {"iso", "chiral", "margin", "isokey", "isokey_m"}
    assert ("Cl", "trans") in centres[0]["iso"] and frame["isokey_m"]


def test_switch_off_nothing_reads_the_module(monkeypatch):
    monkeypatch.delenv(K.ENV, raising=False)
    from delfin.workflows import selection
    before = selection.isomer_identity()
    assert K.install(selection) is False and selection.isomer_identity() == before
    root = pathlib.Path(K.__file__).resolve().parents[2]
    users = [p for p in root.rglob("*.py")
             if p.name != "isomer_key2.py" and re.search(r"\bisomer_key2\b", p.read_text(errors="replace"))]
    # The frame query (a bench instrument that nothing of the package reads) imports the key lazily
    # and only with the switch on; test_weddell2_frame_query_isomer.py proves the off path never does.
    # The query lives in delfin/weddell/pick.py; bench/frame_query.py keeps the bench names by import.
    allowed = {root / "weddell" / "bench" / "frame_query.py", root / "weddell" / "pick.py"}
    assert [p for p in users if p not in allowed] == []
    # the registry must match reality: the product module exists and IS the
    # second user of the lazy read (red on origin/main, where pick.py is absent)
    assert (root / "weddell" / "pick.py").is_file()
    assert root / "weddell" / "pick.py" in users


def test_switch_on_installs_the_identity_and_none_restores(monkeypatch):
    monkeypatch.setenv(K.ENV, "1")
    from delfin.workflows import selection
    try:
        assert K.install(selection) is True and selection.isomer_identity()[1] == "weddell.isomer_key2"
    finally:
        selection.set_isomer_identity(None)
    assert selection.isomer_identity()[1] == "weddell.coord_isomer_fp"
