"""SELECTION_RANKING=CRYSTAL reads the crystal-frequency table (R2).

What is pinned here:

* which table the selection reads: the crystal-tables folder's
  ``ranking/crystal_frequency.tsv``, else the shipped COD table, else none --
  and with none, ``CRYSTAL`` runs the ``CLEAN`` order and the report says so;
  the report names the table, its content checksum and the shipped one's;
* the keys of a built frame come from the same definition as the keys of the
  table (``ranking_build``): a structure read as a frame and read as a crystal
  gives one arrangement key and one pattern;
* a pattern without a table row keeps the CLEAN order (R1), per system;
* a frame with a hard WEDDELL finding is never ranked above one without,
  whatever its crystal frequency; a broken frame realises no arrangement;
* the order and the report are deterministic.

Every geometry and every table here is synthetic (written in this file); no
crystal structure and no CSD data are used.
"""
from __future__ import annotations

import dataclasses
import json
import os
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

from delfin import crystaltables as CT
from delfin.crystaltables import ranking as RK
from delfin.crystaltables import ranking_build as RB
from delfin.workflows import selection as sel

ROOT = Path(__file__).resolve().parents[1]
SMI = "[Pt](Cl)(Cl)([NH3])[NH3]"
PATTERN = "Pt|4|1:Cl,1:Cl,1:N,1:N"
_H_DOWN = ["H 0.950000 -2.390000 0.000000", "H -0.475000 -2.390000 0.823000",
           "H -0.475000 -2.390000 -0.823000"]
#: Idealised square-planar Pt(NH3)2Cl2: Pt-N 2.05, Pt-Cl 2.30, N-H 1.01.
CIS = ["Pt 0.000000 0.000000 0.000000", "Cl 2.300000 0.000000 0.000000",
       "Cl 0.000000 2.300000 0.000000", "N -2.050000 0.000000 0.000000",
       "N 0.000000 -2.050000 0.000000", "H -2.390000 0.950000 0.000000",
       "H -2.390000 -0.475000 0.823000", "H -2.390000 -0.475000 -0.823000"] + _H_DOWN
TRANS = ["Pt 0.000000 0.000000 0.000000", "Cl 2.300000 0.000000 0.000000",
         "Cl -2.300000 0.000000 0.000000", "N 0.000000 2.050000 0.000000",
         "N 0.000000 -2.050000 0.000000", "H 0.950000 2.390000 0.000000",
         "H -0.475000 2.390000 0.823000", "H -0.475000 2.390000 -0.823000"] + _H_DOWN
TABLE_VARS = [s.env for s in CT.SLOTS if s.env] + [CT.WEDDELL_DIR_ENV, CT.ROOT_ENV]


@pytest.fixture
def no_tables(monkeypatch, tmp_path):
    """No table variable, the crystal-tables folder switched off (a test names its own),
    no registered loader."""
    for v in TABLE_VARS:
        monkeypatch.delenv(v, raising=False)
    monkeypatch.setenv(CT.ROOT_ENV, "none")
    monkeypatch.setattr(sel, "_TABLE_LOADERS", [])
    return tmp_path


def _cr_folder_table(root: Path, rows) -> Path:
    path = root / "ranking" / "crystal_frequency.tsv"
    RB.rk_write({p: Counter(a) for p, a in rows.items()}, str(path), "synthetic test table", "test")
    return root


def _cr_cand(index, *, hard=False, judged=True, gate=0.5, tool_rank=0, emitted=None, coords=None):
    c = sel.Candidate(index=index, coords=list(coords or [f"Pt 0 0 {index}"]), label=f"f{index}",
                      tool="manta2", tool_rank=tool_rank,
                      emitted=index if emitted is None else emitted)
    if judged:
        c.judge = {"n_hard": 1 if hard else 0, "gate_score": gate,
                   "hard_types": ["clash"] if hard else []}
    return c


class _CrGivenKeys(RK.SelectionTable):
    """The real table, but the frames' keys are given (no key child)."""

    def __init__(self, table, keys, pattern=PATTERN):
        super().__init__(table=table)
        self._keys, self._pattern = keys, pattern

    def frame_keys(self, frames, smiles, workers=1):
        return self._pattern, [self._keys.get(f[0]) for f in frames], []


def _cr_given(monkeypatch, rows, keys, pattern=PATTERN):
    tab = RK.RankingTable(rows={p: dict(a) for p, a in rows.items()}, origin="explicit")
    table = _CrGivenKeys(tab, keys, pattern)
    monkeypatch.setattr(sel, "_TABLE_LOADERS", [lambda: table])
    return table


def _cr_select(cands, tmp_path, name, **kw):
    settings = sel.SelectionSettings(mode="WEDDELL", **dict({"ranking": "CRYSTAL", "scope": "ALL"}, **kw))
    res = sel.run_selection(cands, smiles=SMI, settings=settings, workdir=tmp_path / name,
                            judge=lambda cs, smiles: None)
    return res, json.loads(res.report_path.read_text())


# --------------------------------------------------------------------------- which table
def test_the_table_comes_from_the_folder_then_the_shipped_file_then_nowhere(no_tables, monkeypatch):
    root = _cr_folder_table(no_tables / "ct", {PATTERN: {"square_planar|ClNClN|": 3}})
    env = dict(os.environ, **{CT.ROOT_ENV: str(root)})
    folder = RK.selection_table(env)
    assert folder.table.origin == "folder" and folder.support(PATTERN) == 3
    prov = folder.provenance()
    assert prov["same_as_shipped"] is False
    assert prov["content_sha256"] == CT.table_content_sha256(str(root / "ranking" / "crystal_frequency.tsv"))
    assert prov["shipped_content_sha256"] == CT.table_content_sha256(RK.RANKING_SLOT.shipped)

    shipped = RK.selection_table(dict(os.environ, **{CT.ROOT_ENV: "none"}))
    assert shipped.table.origin == "shipped" and shipped.provenance()["same_as_shipped"] is True
    assert shipped.table.source.startswith("COD") and len(shipped.table) > 10000

    gone = dataclasses.replace(RK.RANKING_SLOT, shipped=str(no_tables / "not_there.tsv"))
    monkeypatch.setattr(RK, "RANKING_SLOT", gone)
    assert RK.selection_table(dict(os.environ, **{CT.ROOT_ENV: "none"})) is None
    empty = _cr_folder_table(no_tables / "empty", {})
    assert RK.selection_table(dict(os.environ, **{CT.ROOT_ENV: str(empty)})) is None

    monkeypatch.setenv(CT.ROOT_ENV, "none")
    res, report = _cr_select([_cr_cand(0), _cr_cand(1, hard=True)], no_tables, "clean")
    assert res.ranking_used == "CLEAN" and report["ranking_requested"] == "CRYSTAL"
    assert report["crystal_ranking"] is None
    assert any("ran the CLEAN order" in n for n in report["notes"])


def test_the_folder_table_ranks_real_frames_and_the_report_says_which(no_tables, monkeypatch):
    """The real path: key child, folder table, order, report -- twice, byte-identical."""
    pattern, keys, errors = RK.frame_keys([CIS, TRANS], SMI)
    assert errors == [] and pattern == PATTERN
    cis_key, trans_key = keys
    assert cis_key and trans_key and cis_key != trans_key
    root = _cr_folder_table(no_tables / "ct", {PATTERN: {trans_key: 5, cis_key: 1},
                                               "Pt|4|1:Cl,1:Cl,1:Cl,1:Cl": {"square_planar|ClClClCl|": 9}})
    monkeypatch.setenv(CT.ROOT_ENV, str(root))

    def _cr_two_frames():
        return [_cr_cand(0, coords=CIS), _cr_cand(1, coords=TRANS)]

    res, report = _cr_select(_cr_two_frames(), no_tables, "a")
    assert res.ranking_used == "CRYSTAL"
    assert [c.label for c in res.selected] == ["f1", "f0"]       # trans: 5 crystals, cis: 1
    cr = report["crystal_ranking"]
    assert cr["pattern"] == PATTERN and cr["pattern_support"] == 6 and cr["pattern_arrangements"] == 2
    assert cr["table"]["origin"] == "folder" and cr["table"]["same_as_shipped"] is False
    assert cr["table"]["content_sha256"] != cr["table"]["shipped_content_sha256"]
    assert cr["frames_with_arrangement"] == 2 and cr["key_errors"] == []
    assert [f["arrangement"] for f in report["frames"]] == [trans_key, cis_key]
    assert [f["crystal_frequency"] for f in report["frames"]] == [5.0, 1.0]

    _cr_select(_cr_two_frames(), no_tables, "b")
    assert (no_tables / "a" / "selection_report.json").read_bytes() == \
        (no_tables / "b" / "selection_report.json").read_bytes()
    assert (no_tables / "a" / "selected.xyz").read_bytes() == (no_tables / "b" / "selected.xyz").read_bytes()

    clean, _ = _cr_select(_cr_two_frames(), no_tables, "c", ranking="CLEAN")
    assert [c.label for c in clean.selected] == ["f0", "f1"]      # builder order


_AS_CRYSTAL = r"""
import json, sys
from delfin.crystaltables import ranking_build as RB
print("__CT__" + json.dumps(list(RB.rk_structure_row(sys.argv[1]))))
"""


def test_a_frame_and_a_crystal_of_the_same_structure_get_one_key(tmp_path):
    """The frames' keys and the table's keys are one definition (ranking_build)."""
    pattern, keys, _ = RK.frame_keys([TRANS], SMI)
    xyz = tmp_path / "trans.xyz"
    xyz.write_text(f"{len(TRANS)}\nsynthetic\n" + "\n".join(TRANS) + "\n")
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT)] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    r = subprocess.run([sys.executable, "-c", _AS_CRYSTAL, str(xyz)], env=env,
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    row = json.loads([ln for ln in r.stdout.splitlines() if ln.startswith("__CT__")][-1][len("__CT__"):])
    assert row[3] == pattern and row[5] == keys[0]


# --------------------------------------------------------------------------- the order
def test_a_pattern_without_a_row_keeps_the_clean_order(no_tables, monkeypatch):
    keys = {f"Pt 0 0 {i}": k for i, k in enumerate(["A", "B", "C", "B"])}
    _cr_given(monkeypatch, {"Pt|4|1:Cl,1:Cl,1:Cl,1:Cl": {"B": 50, "C": 7}}, keys)
    spec = [dict(), dict(judged=False), dict(hard=True), dict()]
    crystal, report = _cr_select([_cr_cand(i, **s) for i, s in enumerate(spec)], no_tables, "r2",
                                 keep_hard=True)
    clean, _ = _cr_select([_cr_cand(i, **s) for i, s in enumerate(spec)], no_tables, "r1",
                          ranking="CLEAN", keep_hard=True)
    # A frame without a reading ranks after every judged frame, the hard one too
    # (user decision 26.12.: an unjudged frame is unchecked).
    assert [c.index for c in crystal.selected] == [c.index for c in clean.selected] == [0, 3, 2, 1]
    assert report["crystal_ranking"]["pattern_support"] == 0
    assert any("no crystal-table row" in n for n in report["notes"])
    assert all(f["crystal_frequency"] == 0.0 for f in report["frames"])


def test_a_hard_frame_is_never_ranked_above_a_clean_one(no_tables, monkeypatch):
    names = ["top", "mid", "low", "none"]
    keys = {f"Pt 0 0 {i}": names[i % 4] for i in range(40)}
    _cr_given(monkeypatch, {PATTERN: {"top": 90, "mid": 9, "low": 1}}, keys)
    # the hard frame carries the most frequent arrangement; the clean one the rarest
    four = [dict(hard=True), dict(), dict(judged=False), dict()]
    idx = [0, 1, 2, 6]
    res, _ = _cr_select([_cr_cand(i, **s) for i, s in zip(idx, four)], no_tables, "keep", keep_hard=True)
    assert [c.index for c in res.selected] == [1, 6, 0, 2]   # not judged after every judged frame
    gated, rep2 = _cr_select([_cr_cand(i, **s) for i, s in zip(idx, four)], no_tables, "gate")
    assert [c.index for c in gated.selected] == [1, 6, 2] and rep2["dropped"][0]["index"] == 0
    rng = random.Random(20261218)
    table = sel.load_crystal_table()[0]
    for trial in range(200):
        cands = [_cr_cand(i, hard=rng.random() < 0.4, judged=rng.random() < 0.8,
                          gate=rng.choice([0.2, 1.5, 3.0, 6.0]), tool_rank=rng.randrange(3))
                 for i in range(rng.randrange(1, 12))]
        for c in cands:
            c.arrangement, c.arrangement_read = keys[c.coords[0]], True
        order = sel.rank_candidates(cands, table=table, pattern=PATTERN)
        # judged before not judged, then every non-hard frame first
        hard = [(not c.has_reading, c.hard) for c in order]
        assert hard == sorted(hard), trial


def test_a_broken_frame_realises_no_arrangement(no_tables, monkeypatch):
    keys = {"Pt 0 0 0": "top", "Pt 0 0 1": "low"}
    _cr_given(monkeypatch, {PATTERN: {"top": 90, "low": 1}}, keys)
    res, report = _cr_select([_cr_cand(0, gate=3.0), _cr_cand(1, gate=2.99)], no_tables, "b")
    assert [c.index for c in res.selected] == [1, 0]
    assert [(f["index"], f["broken"], f["crystal_frequency"]) for f in report["frames"]] == \
        [(1, False, 1.0), (0, True, 0.0)]


def test_the_order_does_not_depend_on_the_input_order(no_tables, monkeypatch):
    names = ["top", "mid", "low", "none"]
    keys = {f"Pt 0 0 {i}": names[i % 4] for i in range(30)}
    table = _cr_given(monkeypatch, {PATTERN: {"top": 90, "mid": 9, "low": 9}}, keys)
    rng = random.Random(7)
    base = [_cr_cand(i, hard=rng.random() < 0.3, judged=rng.random() < 0.8, tool_rank=rng.randrange(2),
                     emitted=rng.randrange(5)) for i in range(30)]
    for c in base:
        c.arrangement, c.arrangement_read = keys[c.coords[0]], True
    first = [c.index for c in sel.rank_candidates(list(base), table=table, pattern=PATTERN)]
    for _ in range(20):
        shuffled = list(base)
        rng.shuffle(shuffled)
        assert [c.index for c in sel.rank_candidates(shuffled, table=table, pattern=PATTERN)] == first
