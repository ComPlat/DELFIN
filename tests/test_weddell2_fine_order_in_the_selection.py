"""WEDDELL2_FINE_ORDER: F, the mean COD coordinate surprise of a frame, as a place in both orders.

Step B of the WEDDELL fine order (plan WEDDELL_FEIN_B_2612, O1).  With the switch on the judge child
writes ``cod_fine = [F, F_met, max_s, n]`` into every reading it can score; SORT FRAMES
(``order_by_realism``) and the funnel (``rank_candidates``) read it FROM THE READINGS:

    SORT FRAMES: (unreadable, n_hard, cod_coord_score, dead zone(sort number), fine key, position)
    funnel:      (hard, -crystal frequency, not clean, cod_coord_score, fine key, tool, emit, index)

The shortlist floor compares against the order without the excess score AND without F (user decision
D2, 27.12.2026: the floor stays as shipped).  The energy head (SELECTION_ENERGY) is unchanged: with an
energy chosen the energy orders, F only breaks ties inside a basket (D1).  A relaxed ensemble in SORT
FRAMES with no energy chosen is ordered as with the switch off, F has no effect (D3).  Off: every reading and both orders are
byte-identical to origin/main (test 7 pins the md5 on the gold frames).

The numbered tests follow WORK.md O1; COD data only (the two CC0 frames in tests/data/cod_coord_golden
and a small table built from jittered copies of them, tests/_weddell2_fine_support.py).
"""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import _fine_order_gold as gold
import _weddell2_fine_support as sup
from conftest import child_env

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SWITCH = "WEDDELL2_FINE_ORDER"
CODLIK = "WEDDELL2_COD_LIKELIHOOD"
sys.path.insert(0, HERE)
import selection_energy_case as case  # noqa: E402

pytestmark = pytest.mark.skipif(not sup.HAVE_SMALL_TABLE, reason=sup.NO_TABLE_REASON)

#: md5 of the gold readings and both orders under the best judge with the switch absent, computed on
#: exports of origin/main 6a571ec0b and da5ab9892, each with py3.11 (the CI env) and py3.13: the
#: same four values in all four (o1_gold_pin.py / o1_gold_dump.py with tests/_fine_order_gold.py).
#: The readings digest leaves out the fields that name the environment (gold.GOLD_ENV_FIELDS).
#: Regenerate only from a main tree, never from this branch.
GOLD_PIN_BASE = {"readings": "a8139b6cfe05f8cd408c3bea75630e3e",
                 "sort": "0877d7bc5c5ef59afbeb6f54962c8a3d",
                 "funnel": "089bca382b325e104a27d611bb24e530",
                 "judge": "b7128f3a11a37d79fc240597e4433d67"}


def _cf():
    from delfin.weddell.detectors import cod_fine
    return cod_fine


# ------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("fine_order")
    table = sup.build_small_table(str(tmp))
    frames = gold.gold_frames()
    paths = []
    for k, (syms, pts) in enumerate(frames):
        p = tmp / f"g{k}.xyz"
        p.write_text(sup.xyz_text(syms, pts, f"g{k}"))
        paths.append(str(p))
    bad = tmp / "other_spec.tsv.gz"
    with gzip.open(bad, "wt", encoding="utf-8") as fh:
        fh.write('# meta: {"spec": "cod_coord_v0"}\n')
    return {"tmp": tmp, "table": table, "frames": frames, "paths": paths, "bad_table": str(bad)}


def _fo_child(setup, paths=None, **env_extra):
    env = child_env(setup["tmp"])
    for k in [k for k in env if k.startswith(gold.GOLD_DROP_PREFIXES)]:
        del env[k]
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1", "DELFIN_CRYSTAL_TABLES_DIR": "none"})
    env.update(env_extra)
    out = subprocess.run([sys.executable, os.path.join(HERE, "_fine_order_child.py")]
                         + list(paths or setup["paths"]),
                         env=env, cwd=ROOT, capture_output=True, text=True, timeout=900)
    assert out.returncode == 0, out.stderr[-3000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


@pytest.fixture(scope="module")
def child_runs(setup):
    """Readings of the gold frames against the small table: off, F on, both on, likelihood only."""
    tab = {"WEDDELL2_COD_COORD_TABLE": setup["table"]}
    return {"off": _fo_child(setup, **tab),
            "fine": _fo_child(setup, **{SWITCH: "1"}, **tab),
            "both": _fo_child(setup, **{SWITCH: "1", CODLIK: "1"}, **tab),
            "codlik": _fo_child(setup, **{CODLIK: "1"}, **tab)}


@pytest.fixture(scope="module")
def gold_runs(tmp_path_factory):
    """The gold frames under the best judge (real judge children), switch absent and switch on."""
    home = tmp_path_factory.mktemp("fine_gold_home")
    out = {}
    with pytest.MonkeyPatch.context() as mp:
        for k in [k for k in os.environ if k.startswith(gold.GOLD_DROP_PREFIXES)]:
            mp.delenv(k)
        mp.setenv("DELFIN_CRYSTAL_TABLES_DIR", "none")
        mp.setenv("OMP_NUM_THREADS", "1")
        mp.setenv("HOME", str(home))
        out["off"] = gold.gold_readings_and_orders("best")
        mp.setenv(SWITCH, "1")
        out["on"] = gold.gold_readings_and_orders("best")
    return out


def _fo_frame(gate, fine=None, n_hard=0, cl=None, **extra):
    f = {"n_hard": n_hard, "gate_score": gate}
    if cl is not None:
        f["cod_coord_score"] = cl
    if fine is not None:
        f["cod_fine"] = list(fine)
    f.update(extra)
    return f


def _fo_cand(i, fine=None, n_hard=0, cl=None, tool_rank=0, emitted=None, arrangement=None,
             error=None, isomer_key=None, gate=0.1):
    from delfin.workflows.selection import Candidate
    judge = {"error": error} if error else {"n_hard": n_hard, "gate_score": gate}
    if not error and cl is not None:
        judge["cod_coord_score"] = cl
    if not error and fine is not None:
        judge["cod_fine"] = list(fine)
    return Candidate(index=i, coords=[f"Pt 0 0 {i}"], label=f"f{i}", tool=f"t{tool_rank}",
                     tool_rank=tool_rank, emitted=i if emitted is None else emitted, judge=judge,
                     arrangement=arrangement, arrangement_read=arrangement is not None,
                     isomer_key=isomer_key)


def _fo_rank(cands, **kw):
    from delfin.workflows.selection import rank_candidates
    return [c.index for c in rank_candidates(cands, table=kw.pop("table", None),
                                             pattern=kw.pop("pattern", None), **kw)]


# -------------------------------------------------------------- 1. the reading carries cod_fine
def test_01_the_reading_carries_cod_fine_only_with_the_switch_in_the_child(setup, child_runs):
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable
    table = CodCoordTable(setup["table"])
    on, off = child_runs["fine"], child_runs["off"]
    assert on["fine_imported"] and not off["fine_imported"], "off: the judge never imports the module"
    assert on["registry"] == off["registry"], "F is a field, not a detector"
    for k, (row_on, row_off) in enumerate(zip(on["frames"], off["frames"])):
        assert "cod_fine" not in row_off["record"] and not row_off["has_field"]
        rec = row_on["record"]["cod_fine"]
        assert isinstance(rec, list) and len(rec) == 4, rec
        f, f_met, max_s, n = rec
        for v in (f, f_met, max_s):
            assert isinstance(v, float) and round(v, 3) == v, rec
        assert isinstance(n, int) and n > 10
        assert max_s >= f > 0.0
        syms, pts = setup["frames"][k]
        assert rec == _cf().fine_record(syms, pts, table), "the child writes what fine_record reads"


# -------------------------------------------------------------- 2. the orders read the readings
def _fo_reader_frames(with_field=True):
    fines = ([1.40, 1.20, 3.0, 40], [0.90, 0.80, 2.0, 40], [1.10, 1.00, 2.5, 40])
    gates = (0.05, 0.02, 0.0)
    return [_fo_frame(g, fine=f if with_field else None) for g, f in zip(gates, fines)]


def _fo_reader_cands(with_field=True):
    fines = ([1.40, 1.20, 3.0, 40], [0.90, 0.80, 2.0, 40], [1.10, 1.00, 2.5, 40])
    return [_fo_cand(i, fine=f if with_field else None) for i, f in enumerate(fines)]


@pytest.mark.parametrize("parent", [None, "0", "1"])
def test_02_both_orders_follow_the_readings_never_the_parent_environment(monkeypatch, parent):
    from delfin.dashboard.weddell_check import order_by_realism
    if parent is None:
        monkeypatch.delenv(SWITCH, raising=False)
    else:
        monkeypatch.setenv(SWITCH, parent)
    assert order_by_realism(_fo_reader_frames(True)) == [1, 2, 0]      # F decides inside the dead zone
    assert order_by_realism(_fo_reader_frames(False)) == [2, 1, 0]     # today's order: the score
    assert _fo_rank(_fo_reader_cands(True)) == [1, 2, 0]
    assert _fo_rank(_fo_reader_cands(False)) == [0, 1, 2]


def test_02b_the_parent_order_follows_the_configuration_the_judge_child_ran_with(setup, monkeypatch):
    """The switch reaches only the child (through its configuration); this process never has it."""
    from delfin.common import weddell_judge as wj
    from delfin.dashboard.weddell_check import order_by_realism
    from delfin.workflows import selection

    for k in [k for k in os.environ if k.startswith(gold.GOLD_DROP_PREFIXES)]:
        monkeypatch.delenv(k)
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", "none")
    monkeypatch.setenv("HOME", str(setup["tmp"] / "home_2b"))
    plain = wj.config_env
    extra = {SWITCH: "1", "WEDDELL2_COD_COORD_TABLE": setup["table"]}
    monkeypatch.setattr(wj, "config_env", lambda config="default": dict(plain(config), **extra))
    frames = setup["frames"][:3]
    rec = wj.judge_xyz(gold.gold_text(frames), None, mode="full", config="default", frames="all",
                       workers=1)
    fr = rec.get("frames") or []
    assert len(fr) == 3 and all("cod_fine" in f for f in fr), rec.get("error")
    assert SWITCH not in os.environ
    order = order_by_realism(fr)
    plain_order = order_by_realism([{k: v for k, v in f.items() if k != "cod_fine"} for f in fr])
    fine_keys = [_cf().fine_key(f) for f in fr]
    assert order == sorted(range(3), key=lambda k: (int(fr[k].get("n_hard") or 0),
                                                    _cf().dead_zone(float(fr[k]["gate_score"])),
                                                    fine_keys[k], k))
    cands = [selection.Candidate(index=k, coords=gold.gold_rows(s, p), label=f"g{k}", tool="t",
                                 tool_rank=0, emitted=k) for k, (s, p) in enumerate(frames)]
    selection.judge_candidates(cands, "", config_name="default", workers=1)
    assert [c.judge["cod_fine"] for c in cands] == [f["cod_fine"] for f in fr]
    assert plain_order == sorted(range(3), key=lambda k: (int(fr[k].get("n_hard") or 0),
                                                          float(fr[k]["gate_score"]), k))


# -------------------------------------------------------------- 3. the SORT FRAMES key
def test_03_sort_frames_key_hard_excess_dead_zone_then_F_position_last():
    from delfin.dashboard.weddell_check import order_by_realism
    frames = [
        _fo_frame(0.00, [0.20, 0.20, 0.5, 9], n_hard=1, cl=0.0),   # 0 hard: behind every frame without
        _fo_frame(0.05, [1.30, 1.30, 2.0, 9], cl=0.0),             # 1 in the dead zone
        _fo_frame(0.08, [1.10, 1.10, 2.0, 9], cl=0.0),             # 2 in the dead zone, better F
        _fo_frame(0.09, [0.50, 0.50, 1.0, 9], cl=0.0),             # 3 beyond it: behind 1 and 2
        _fo_frame(0.00, [0.40, 0.40, 1.0, 9], cl=1.5),             # 4 excess: behind every cl 0
        {"error": "not judged"},                                    # 5 unreadable: last
        _fo_frame(None, [0.10, 0.10, 0.2, 9], realism_score=None),  # 6 no score: unreadable too
    ]
    assert order_by_realism(frames) == [2, 1, 3, 4, 0, 6, 5]   # unreadable last (F among them)
    cf = _cf()
    assert cf.FINE_DEAD_ZONE == 0.087
    assert cf.dead_zone(0.087) == 0.0 and cf.dead_zone(0.0871) == 0.0871 and cf.dead_zone(0.0) == 0.0


def test_03b_F_before_F_met_before_the_worst_coordinate_then_the_position():
    from delfin.dashboard.weddell_check import order_by_realism
    frames = [
        _fo_frame(0.01, [1.0, 1.2, 3.0, 9]),     # 0
        _fo_frame(0.01, [1.0, 1.1, 3.5, 9]),     # 1 F_met beats 0
        _fo_frame(0.01, [1.0, 1.1, 3.2, 9]),     # 2 max s beats 1
        _fo_frame(0.01, [1.0, 1.1, 3.2, 9]),     # 3 a full tie with 2: the position
        _fo_frame(0.01),                          # 4 no fine record: behind every scored frame
        _fo_frame(0.01, [0.9, 1.9, 9.0, 9]),     # 5 F first
    ]
    assert order_by_realism(frames) == [5, 2, 3, 1, 0, 4]
    assert order_by_realism(frames[::-1]) == [0, 2, 3, 4, 5, 1], "a full tie keeps its input position"
    assert _cf().fine_key({"cod_fine": [1.0, None, 3.0, 5]}) == (0, 1.0, 1.0, 3.0)
    assert _cf().fine_key({"cod_fine": ["x", 1, 2, 3]}) == _cf().UNSCORED_KEY
    assert _cf().fine_key({"cod_fine": [float("nan"), 1, 2, 3]}) == _cf().UNSCORED_KEY


# -------------------------------------------------------------- 4. the funnel key
class _FoTable:
    def frequency(self, pattern, arrangement):
        return {"A": 5, "B": 1}.get(arrangement, 0)


def test_04_funnel_key_hard_frequency_clean_excess_F_tool_emit():
    cands = [
        _fo_cand(0, [0.10, 0.10, 0.5, 9], n_hard=1, cl=0.0, arrangement="A"),   # hard
        _fo_cand(1, [0.20, 0.20, 0.5, 9], cl=0.0, arrangement="B"),             # less frequent
        _fo_cand(2, [0.30, 0.30, 0.5, 9], cl=1.0, arrangement="A"),             # excess
        _fo_cand(3, [1.50, 1.50, 3.0, 9], cl=0.0, arrangement="A", tool_rank=0, emitted=0),
        _fo_cand(4, [1.00, 1.00, 3.0, 9], cl=0.0, arrangement="A", tool_rank=1, emitted=0),
        _fo_cand(5, [1.00, 1.00, 3.0, 9], cl=0.0, arrangement="A", tool_rank=1, emitted=1),
        _fo_cand(6, None, cl=0.0, arrangement="A", tool_rank=0, emitted=2),     # judged, no F
        _fo_cand(7, error="timeout", arrangement="A"),                          # no reading
    ]
    assert _fo_rank(cands, table=_FoTable(), pattern="P") == [4, 5, 3, 6, 2, 1, 0, 7]
    plain = _fo_rank(cands, table=_FoTable(), pattern="P", codlik=False, fine=False)
    assert plain == [3, 2, 6, 4, 5, 1, 0, 7], "the floor's order: without the excess and without F"
    assert _fo_rank(cands, table=_FoTable(), pattern="P", fine=False) == [3, 6, 4, 5, 2, 1, 0, 7]


# -------------------------------------------------------------- 5. the floor
def _fo_floor_pool(n=16, pushed=(0, 1, 2, 3, 4, 5), conformer=False, codlik=False):
    out = [_fo_cand(i, [5.0 if i in pushed else 1.0, 1.0, 6.0, 9], cl=(9.0 if i in pushed else 0.0)
                    if codlik else None, isomer_key=f"iso{i}") for i in range(n)]
    if conformer:
        out.append(_fo_cand(n, [0.5, 0.5, 1.0, 9], cl=0.0 if codlik else None, isomer_key="iso0"))
    return out


def _fo_run_selection(cands, tmp_path, top_k=10, energy=None, settings=None):
    from delfin.workflows import selection as sel
    keys = {c.coords[0]: c.isomer_key for c in cands}
    previous = sel.isomer_identity()
    sel.set_isomer_identity(lambda coords: keys[coords[0]], "test")
    try:
        settings = settings or sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN",
                                                     scope="ISOMERS_CONFORMERS", top_k=top_k,
                                                     conformers_per_isomer=1)
        return sel.run_selection(cands, smiles="", settings=settings, workdir=tmp_path,
                                 judge=lambda cs, smiles: None)
    finally:
        sel.set_isomer_identity(*previous)


@pytest.mark.parametrize("codlik", [False, True])
def test_05_the_floor_compares_without_the_excess_and_without_F_and_holds_with_F_alone(tmp_path, codlik):
    result = _fo_run_selection(_fo_floor_pool(codlik=codlik), tmp_path)
    got = [c.index for c in result.selected]
    assert sorted(got) == [0, 1, 2, 3, 4, 6, 7, 8, 9, 10]
    assert got == [6, 7, 8, 9, 10, 0, 1, 2, 3, 4]          # inside the shortlist: F's order
    report = json.loads(result.report_path.read_text(encoding="utf-8"))
    assert any(n.startswith("COD coordinate likelihood and fine order F: the first 5 frame(s)")
               for n in report["notes"])
    assert report["fine"] == {"n_scored": 16, "dead_zone": 0.087}
    assert all("cod_fine" in f["judge"] for f in report["frames"])
    # a floor frame leads its isomer: a later conformer of isomer 0 with the best F of all stays out
    with_conformer = _fo_run_selection(_fo_floor_pool(conformer=True, codlik=codlik), tmp_path / "c")
    got = [c.index for c in with_conformer.selected]
    assert 0 in got and 16 not in got and got[0] == 0     # F puts isomer 0 first, its floor frame leads
    # without the field the selection is today's: no floor note of F, no report key
    pool = _fo_floor_pool(codlik=codlik)
    for c in pool:
        del c.judge["cod_fine"]
    plain = _fo_run_selection(pool, tmp_path / "p")
    plain_report = json.loads(plain.report_path.read_text(encoding="utf-8"))
    assert [c.index for c in plain.selected] == (list(range(10)) if not codlik
                                                 else [6, 7, 8, 9, 10, 0, 1, 2, 3, 4])
    assert "fine" not in plain_report and not any("fine order" in n for n in plain_report["notes"])


# -------------------------------------------------------------- 6. the energy head
_FO_ENERGY_F = {0: 0.8, 1: 1.2, 2: 0.5, 5: 1.0}     # F's order of the clean frames: 2, 0, 5, 1


def _fo_energy_judge(cands, _smiles):
    for cand in cands:
        cand.judge = dict(case.JUDGE[cand.index])
        if cand.index in _FO_ENERGY_F:
            cand.judge["cod_fine"] = [_FO_ENERGY_F[cand.index], 1.0, 4.0, 30]


def _fo_energy_run(tmp_path, monkeypatch, judge, calls=None, **energy):
    from delfin.workflows import selection as sel
    from delfin.workflows import selection_energy as se
    monkeypatch.setattr(se, "selection_frame_energy", case.energy_case_stub(calls))
    ctx = se.EnergyContext(charge=0, multiplicities=(1,), first=1, source="test", assumed=False)
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(**energy),
                               workdir=tmp_path / "SELECT", judge=judge, notes=["constructed case"],
                               energy_context=ctx)
    report = json.loads(result.report_path.read_text(encoding="utf-8"))
    return [row["index"] for row in report["frames"]], report


def test_06_the_energy_head_is_unchanged_and_F_decides_inside_a_basket(tmp_path, monkeypatch):
    calls = []
    order, report = _fo_energy_run(tmp_path / "a", monkeypatch, _fo_energy_judge, calls,
                                   energy_method="gfn2")
    assert order == case.ENERGY_ORDER_M1, "an energy chosen: the energy orders (user decision D1)"
    assert {c["index"] for c in calls} == {0, 1, 2, 5}, "only clean frames get an energy"
    assert report["selection_energy"]["applied"]
    wide = dict(energy_method="gfn2", energy_tie_kcal=10.0)
    order, _ = _fo_energy_run(tmp_path / "b", monkeypatch, _fo_energy_judge, None, **wide)
    assert order == [2, 0, 5, 1, 3, 4], "one basket: WEDDELL's place with F decides"
    order, _ = _fo_energy_run(tmp_path / "c", monkeypatch, case.energy_case_judge, None, **wide)
    assert order == [0, 1, 5, 2, 3, 4], "the same basket without F: today's place"


# -------------------------------------------------------------- 7. off is byte-identical
def test_07_off_readings_and_both_orders_are_the_base_on_the_gold_frames(gold_runs):
    off, on = gold_runs["off"], gold_runs["on"]
    assert off["error"] is None and len(off["readings"]) == 6
    assert gold.gold_digest(off) == GOLD_PIN_BASE
    assert not any("cod_fine" in r for r in off["readings"])
    assert all("cod_fine" in r for r in on["readings"]), "the switch is real: on, every reading carries F"
    assert all("cod_fine" in j for j in on["judge"])
    for (outer, inner) in gold.GOLD_ENV_FIELDS:          # left out of the digest: the same on and off
        assert ([r.get(outer, {}).get(inner) for r in off["readings"]]
                == [r.get(outer, {}).get(inner) for r in on["readings"]])


# -------------------------------------------------------------- 8. the reading cache
def test_08_a_reading_cached_without_the_switch_is_never_served_with_it(setup, monkeypatch):
    from delfin.common import weddell_judge as wj
    for k in [k for k in os.environ if k.startswith(gold.GOLD_DROP_PREFIXES)]:
        monkeypatch.delenv(k)
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", "none")
    monkeypatch.setenv("HOME", str(setup["tmp"] / "home_8"))
    monkeypatch.setenv("WEDDELL2_COD_COORD_TABLE", setup["table"])
    text = gold.gold_text(setup["frames"][:2])
    cache = wj.JudgeCache()
    first = wj.judge_xyz(text, None, mode="full", config="default", frames="all", workers=1, cache=cache)
    assert len(cache) >= 2 and not any("cod_fine" in f for f in first["frames"])
    env_off = wj._judge_child_env("default")
    monkeypatch.setenv(SWITCH, "1")
    env_on = wj._judge_child_env("default")
    tables = wj._crystal_tables_used(env_on)
    assert (wj._judge_fingerprint("full", None, "default", env_off, tables)
            != wj._judge_fingerprint("full", None, "default", env_on, tables))
    on = wj.judge_xyz(text, None, mode="full", config="default", frames="all", workers=1, cache=cache)
    assert all("cod_fine" in f for f in on["frames"]), "served from the cache made without the switch"
    monkeypatch.delenv(SWITCH)
    again = wj.judge_xyz(text, None, mode="full", config="default", frames="all", workers=1, cache=cache)
    assert again["frames"] == first["frames"]


def test_08b_with_F_alone_the_record_and_the_cache_key_name_the_table_F_reads(setup, tmp_path):
    """F reads the COD coordinate table: with WEDDELL2_FINE_ORDER=1 alone the result's record of its
    tables names it (with its checksum when it is yours), so a table replaced at the same path
    changes the cache key.  The line stays out (F does not read it); off and the likelihood alone
    are recorded as before."""
    import shutil

    from delfin.common import weddell_judge as wj
    from delfin.crystaltables import tables_provenance
    rel_table, rel_line = "weddell/cod_coord_q.tsv.gz", "embedded/cod_coord_likelihood.P999.tsv"
    shipped = os.path.join(ROOT, "delfin", "weddell", "calibration", "cod_coord_q.tsv.gz")
    folder = tmp_path / "tables"
    (folder / "weddell").mkdir(parents=True)
    mine = folder / "weddell" / "cod_coord_q.tsv.gz"
    shutil.copyfile(setup["table"], mine)
    env = {"HOME": str(tmp_path), "DELFIN_CRYSTAL_TABLES_DIR": str(folder)}
    off = tables_provenance(env)["tables"]
    fine = tables_provenance(dict(env, **{SWITCH: "1"}))["tables"]
    codlik = tables_provenance(dict(env, **{CODLIK: "1"}))["tables"]
    assert rel_table not in off and rel_line not in off
    assert fine[rel_table].startswith("folder:") and rel_line not in fine
    assert codlik[rel_table] == fine[rel_table] and rel_line in codlik
    assert {k: v for k, v in fine.items() if k != rel_table} == off
    clean = {"HOME": str(tmp_path), "DELFIN_CRYSTAL_TABLES_DIR": str(tmp_path / "absent")}
    assert tables_provenance(dict(clean, **{SWITCH: "1"}))["tables"][rel_table] == "shipped"
    on_env = dict(env, **{SWITCH: "1"})
    before = wj._judge_fingerprint("full", None, "default", on_env, tables_provenance(on_env))
    shutil.copyfile(shipped, mine)                  # another table at the same path
    after = wj._judge_fingerprint("full", None, "default", on_env, tables_provenance(on_env))
    assert before != after, "a reading with the old F would be served from the cache"
    assert tables_provenance(env)["tables"] == off  # off: the table is still not read, not recorded


# -------------------------------------------------------------- 9. one implementation
def test_09_the_bench_score_and_the_product_record_give_the_same_numbers(setup):
    import delfin.weddell.bench.fine_order as fo
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable, score_frame_detail
    cf = _cf()
    table = CodCoordTable(setup["table"])
    assert fo._fine_mean is cf.fine_mean and fo.KEY_DECIMALS == cf.FINE_DECIMALS
    frames = list(setup["frames"])
    for syms, pts in list(frames):
        frames += list(sup.variants(syms, pts).values())
    for syms, pts in frames:
        bench = fo.fine_score(syms, pts, table)
        assert bench == cf.fine_summary(score_frame_detail(table, syms, pts))
        rec = cf.fine_record(syms, pts, table)
        assert rec == [round(bench["F"], 3), round(bench["F_met"], 3), round(bench["max"]["s"], 3),
                       bench["n"]]
        assert cf.fine_key({"cod_fine": rec}) == fo.fine_key(bench)
    assert cf.fine_record(["He"], np.zeros((1, 3)), table) is None
    assert fo.fine_key(fo.fine_score(["He"], np.zeros((1, 3)), table)) == cf.UNSCORED_KEY


#: [F, F_met, max_s, n] of the six gold frames against the shipped COD table, by the bench
#: fine_score of an export of origin/main 6a571ec0b (o1_base_fine.py), 6 decimals.  Regenerate
#: only from a main tree, never from this branch.
GOLD_F_BASE = ([0.844281, 1.278422, 4.987563, 53], [0.946501, 1.187288, 5.306559, 53],
               [1.425405, 1.659196, 7.122804, 53], [1.817831, 1.712501, 8.667835, 71],
               [1.798161, 2.171362, 8.667835, 67], [2.292555, 2.305469, 9.87276, 56])


def test_09b_the_bench_score_and_the_product_record_give_the_numbers_of_the_base():
    import delfin.weddell.bench.fine_order as fo
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable
    cf = _cf()
    table = CodCoordTable(os.path.join(ROOT, "delfin", "weddell", "calibration", "cod_coord_q.tsv.gz"))
    for (syms, pts), want in zip(gold.gold_frames(), GOLD_F_BASE):
        s = fo.fine_score(syms, pts, table)
        got = [s["F"], s["F_met"], s["max"]["s"], s["n"]]
        assert got[3] == want[3] and all(abs(g - w) < 1e-6 for g, w in zip(got[:3], want[:3])), (got, want)
        assert cf.fine_record(syms, pts, table) == [round(w, 3) for w in want[:3]] + [want[3]]


# -------------------------------------------------------------- 10. invariance
def _fo_linear_frames():
    nitrile = (["Cu", "N", "C", "C", "C", "O", "N", "N"],
               np.array([[0.0, 0.0, 0.0], [1.95, 0.0, 0.0], [3.10, 0.0, 0.0], [4.56, 0.0, 0.0],
                         [5.08, 1.44, 0.0], [6.45, 1.60, 0.35], [-1.95, 0.0, 0.0], [0.0, 2.0, 0.1]]))
    alkyne = (["Cu", "C", "C", "C", "C", "N", "N"],
              np.array([[0.0, 0.0, 0.0], [1.90, 0.0, 0.0], [3.11, 0.0, 0.0], [4.57, 0.0, 0.0],
                        [5.10, 1.42, 0.0], [0.0, 1.98, 0.0], [0.0, -1.98, 0.05]]))
    return [nitrile, alkyne]


def _fo_ensemble_orders(frames, table):
    from delfin.dashboard.weddell_check import order_by_realism
    recs = [_cf().fine_record(s, p, table) for s, p in frames]
    readings = [_fo_frame(0.0, fine=r) if r is not None else _fo_frame(0.0) for r in recs]
    cands = [_fo_cand(i, fine=r) for i, r in enumerate(recs)]
    return order_by_realism(readings), _fo_rank(cands)


def test_10_F_and_both_orders_are_invariant_also_with_a_linear_fragment(setup):
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable, score_frame_detail
    cf = _cf()
    table = CodCoordTable(setup["table"])
    rng = np.random.RandomState(11)
    for base in list(setup["frames"][:2]) + _fo_linear_frames():
        syms, pts = base
        ref = cf.fine_summary(score_frame_detail(table, syms, pts))
        for label, (s2, p2) in sup.variants(syms, pts).items():
            got = cf.fine_summary(score_frame_detail(table, s2, p2))
            assert got["n"] == ref["n"] and got["ill_defined"] == ref["ill_defined"], label
            for key in ("F", "F_met"):
                assert abs(got[key] - ref[key]) < 1e-9, (label, key)
            assert abs(got["max"]["s"] - ref["max"]["s"]) < 1e-9, label
            assert cf.fine_record(s2, p2, table) == cf.fine_record(syms, pts, table), label
        ensemble = [(syms, pts + a * rng.normal(0.0, 1.0, pts.shape)) for a in (0.0, 0.02, 0.05, 0.09)]
        ref_orders = _fo_ensemble_orders(ensemble, table)
        for name in ("permuted", "rotated", "mirrored", "all"):
            moved = [sup.variants(s, p)[name] for s, p in ensemble]
            assert _fo_ensemble_orders(moved, table) == ref_orders, name
    syms, pts = _fo_linear_frames()[0]
    assert score_frame_detail(table, syms, pts)["ill_defined"] == 1, "the nitrile has a linear torsion"


# -------------------------------------------------------------- 11. hard verdict unchanged
def test_11_the_hard_set_and_n_hard_of_every_reading_are_the_same_on_and_off(child_runs, gold_runs):
    for on_name, off_name in (("fine", "off"), ("both", "codlik")):
        on, off = child_runs[on_name]["frames"], child_runs[off_name]["frames"]
        assert len(on) == len(off) == 6
        for a, b in zip(on, off):
            assert a["n_hard"] == b["n_hard"] and a["hard"] == b["hard"]
            assert {k: v for k, v in a["record"].items() if k != "cod_fine"} == b["record"]
            assert "cod_fine" in a["record"]
    for a, b in zip(gold_runs["on"]["readings"], gold_runs["off"]["readings"]):
        assert {k: v for k, v in a.items() if k != "cod_fine"} == b, "on = off plus the one field"


# -------------------------------------------------------------- 12. cost
def test_12_rx_coords_runs_once_per_frame_with_both_switches_on(child_runs):
    for name in ("both", "fine", "codlik"):
        calls = [row["rx_calls"] for row in child_runs[name]["frames"]]
        assert calls == [1] * 6, (name, calls)
    assert all("cod_fine" in row["record"] for row in child_runs["both"]["frames"])
    assert all("cod_coord_score" in row["record"] for row in child_runs["both"]["frames"])
    assert [row["rx_calls"] for row in child_runs["off"]["frames"]] == [0] * 6


# -------------------------------------------------------------- 13. no table
def test_13_without_a_table_no_field_todays_order_and_only_a_spec_error_raises(setup, child_runs,
                                                                                 monkeypatch, tmp_path):
    from delfin.dashboard.weddell_check import order_by_realism
    none = _fo_child(setup, **{SWITCH: "1", "WEDDELL2_COD_COORD_TABLE": "none"})
    assert none["fine_imported"]
    off = child_runs["off"]["frames"]
    assert [r["record"] for r in none["frames"]] == [r["record"] for r in off]
    readings = [r["record"] for r in none["frames"]]
    assert order_by_realism(readings) == order_by_realism([r["record"] for r in off])
    unreadable = setup["tmp"] / "unreadable.tsv.gz"
    unreadable.write_bytes(b"\x1f\x8b not a gzip stream")
    broken = _fo_child(setup, **{SWITCH: "1", "WEDDELL2_COD_COORD_TABLE": str(unreadable)})
    assert [r["record"] for r in broken["frames"]] == [r["record"] for r in off]
    spec = _fo_child(setup, paths=setup["paths"][:1],
                     **{SWITCH: "1", "WEDDELL2_COD_COORD_TABLE": setup["bad_table"]})
    assert spec["frames"][0].get("error_type") == "CodTableSpecError"
    sup.no_table(monkeypatch, tmp_path)
    syms, pts = setup["frames"][0]
    assert _cf().fine_record(syms, pts) is None and _cf().verdict_fine(syms, pts) is None
    nan = pts.copy()
    nan[2, 1] = float("nan")
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable
    assert _cf().fine_record(syms, nan, CodCoordTable(setup["table"])) is None


# ------------------------------- D3: a relaxed ensemble is ordered as without F (no energy chosen)
def test_d3_a_relaxed_ensemble_without_a_chosen_energy_is_ordered_as_without_F_and_says_so():
    """User decision 27.12./31.12.: a relaxed ensemble (every frame a file energy) with no energy
    chosen is ordered as with the switch off -- by the sort number, F has no effect -- and the
    panel says so.  Three orders that differ: the file's [0, 1, 2], without F (sort number)
    [2, 1, 0], with F [1, 2, 0]."""
    from delfin.dashboard import weddell_check as wc
    fines = ([1.40, 1.20, 3.0, 40], [0.90, 0.80, 2.0, 40], [1.10, 1.00, 2.5, 40])
    gates = (0.05, 0.03, 0.01)                       # inside the dead zone: with F, F decides
    frames = [_fo_frame(g, fine=f, label=f" -45.{k}1234567 gnorm 0.0001")
              for k, (g, f) in enumerate(zip(gates, fines))]
    plain = [{k: v for k, v in f.items() if k != "cod_fine"} for f in frames]
    assert wc.file_energies(frames)
    assert wc.order_by_realism(plain) == [2, 1, 0]
    assert wc.order_by_realism(frames) == [2, 1, 0], "as without F: neither F nor the file's order"
    result = {"notes": ["n"], "full": {"frames": frames}}
    shown = wc.reorder(result, wc.order_by_realism(frames))
    assert shown["notes"] == ["n", wc.FILE_ENERGY_NOTE]
    builder = [dict(f, label=f"candidate {k}") for k, f in enumerate(frames)]
    assert not wc.file_energies(builder) and wc.order_by_realism(builder) == [1, 2, 0]
    assert "notes" not in wc.reorder({"full": {"frames": builder}}, [1, 2, 0])
    assert wc.reorder({"full": {"frames": plain}}, [2, 1, 0]).get("notes") is None
    energy = {"frames": [{"index": k, "energy_kcal": {"1": 0.0}} for k in (1, 2, 0)],
              "multiplicities": [1], "first_multiplicity": 1, "tie_kcal": 10.0, "applied": True}
    assert wc.order_by_realism(frames, energy) == [1, 2, 0], "an energy chosen: F breaks the tie"
    assert wc.fine_note({"full": {"frames": frames}, "energy": energy}) is None


def test_d3_relative_energies_read_as_a_builder_ensemble_the_stated_limit():
    """The limit the README states: relative energies (the first frame 0.0) are no file energies,
    so F orders such an ensemble; a builder whose every label carries a negative decimal number
    reads as relaxed."""
    from delfin.dashboard import weddell_check as wc
    fines = ([1.40, 1.20, 3.0, 40], [0.90, 0.80, 2.0, 40], [1.10, 1.00, 2.5, 40])
    gates = (0.05, 0.03, 0.01)
    relative = [_fo_frame(g, fine=f, label=f" {e:.4f} kcal/mol") for g, f, e in zip(gates, fines, (0.0, 0.31, 0.77))]
    assert not wc.file_energies(relative)
    assert wc.order_by_realism(relative) == [1, 2, 0]
    assert wc.fine_note({"full": {"frames": relative}}) is None
    placeholder = [dict(f, label="energy 0.0") for f in relative]      # a builder writing 0.0 everywhere
    assert not wc.file_energies(placeholder) and wc.order_by_realism(placeholder) == [1, 2, 0]
    negative = [_fo_frame(g, fine=f, label=f"candidate shift -{k + 1}.5") for k, (g, f) in enumerate(zip(gates, fines))]
    assert wc.file_energies(negative) and wc.order_by_realism(negative) == [2, 1, 0]


def test_d3_sort_energies_takes_its_head_from_the_order_with_F(monkeypatch):
    from delfin.dashboard import weddell_check as wc
    from delfin.workflows import selection_energy as se
    seen = {}

    def _fo_fake(frames, request, cancel=None):
        seen["head"] = list(frames)
        return {}, {k: {"notes": []} for k in frames}, {}, []
    monkeypatch.setattr(se, "compute_selection_energies", _fo_fake)
    frames = _fo_reader_frames(True)
    wc.sort_energies(frames, [["H 0 0 0"]] * 3, {"method": "gfn2", "k": 2})
    assert seen["head"] == [1, 2]


def test_13b_a_failure_of_F_warns_once_per_process_and_leaves_the_frame_without_the_field(
        monkeypatch, caplog):
    import logging
    cf = _cf()
    calls = []

    def _fo_broken(symbols, coords, table=None):
        calls.append(1)
        raise ValueError("broken rows")
    monkeypatch.setattr(cf, "fine_record", _fo_broken)
    monkeypatch.setattr(cf, "_WARNED_FAILED", set())
    with caplog.at_level(logging.WARNING, logger=cf.__name__):
        assert cf.verdict_fine(["Cu"], np.zeros((1, 3))) is None
        assert cf.verdict_fine(["Cu"], np.zeros((1, 3))) is None
    warned = [r for r in caplog.records if r.name == cf.__name__ and "could not be computed" in r.getMessage()]
    assert len(calls) == 2 and len(warned) == 1 and "broken rows" in warned[0].getMessage()


def test_12b_the_shared_rows_are_always_those_of_the_frame_asked_for(setup, monkeypatch):
    """cached_frame_detail returns the rows it read, not whatever the slot holds by then: another
    thread that fills the slot right after this one wrote it cannot hand over its frame's rows."""
    from delfin.weddell.detectors import cod_coord_likelihood as L
    table = L.CodCoordTable(setup["table"])
    (sa, pa), (sb, pb) = setup["frames"][0], setup["frames"][3]
    other = L.score_frame_detail(table, list(sb), np.asarray(pb, float))
    arr_b = np.ascontiguousarray(np.asarray(pb, float))
    key_b = (tuple(sb), arr_b.shape, arr_b.tobytes())

    class _FoRacingSlot(list):
        """The slot as a second thread sees it: right after any write, it stores frame b."""
        def __setitem__(self, idx, value):
            super().__setitem__(idx, value)
            if isinstance(idx, slice):
                super().__setitem__(slice(None), [table, key_b, other])
    monkeypatch.setattr(L, "_DETAIL", _FoRacingSlot([None, None, None]))
    got = L.cached_frame_detail(table, list(sa), pa)
    assert got == L.score_frame_detail(table, list(sa), np.asarray(pa, float)) and got != other
    assert L.cached_frame_detail(table, list(sb), pb) is other      # the slot serves its own frame


def test_paths_are_files_of_this_tree():
    assert Path(_cf().__file__).resolve().is_relative_to(Path(ROOT).resolve())
