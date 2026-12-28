"""The two public orders read the COD coordinate likelihood when the judge scored the frames with it.

SORT FRAMES (dashboard.weddell_check.order_by_realism): unreadable last, fewer hard findings first,
then -- readings with cod_coord_score -- the lower score, then the WEDDELL score, then the build order.
Funnel (workflows.selection.rank_candidates): every judged frame before every frame not judged (PR 1584),
then hard last among the judged frames, crystal frequency, clean before not judged,
then -- readings with cod_coord_score -- the lower score, then the tool preference and the emitted
order.  The readings carry cod_coord_score only when the judge ran with WEDDELL2_COD_LIKELIHOOD=1
(full_verdict), so the order follows the configuration the judge ran with, never the environment of
the process that sorts.  The score is a sort position only: a frame with a hard finding never moves
ahead of one without, a frame not judged never ahead of a clean one.  Readings without the field (the
switch off): both orders are today's.
"""
from __future__ import annotations

import math
import os

import pytest

import _weddell2_fine_support as sup
from delfin.dashboard.weddell_check import order_by_realism
from delfin.workflows.selection import Candidate, rank_candidates

SWITCH = "WEDDELL2_COD_LIKELIHOOD"


def _cl_parent(monkeypatch, parent):
    if parent is None:
        monkeypatch.delenv(SWITCH, raising=False)
    else:
        monkeypatch.setenv(SWITCH, parent)


def _cl_frames(with_score=True):
    rows = [
        {"n_hard": 0, "gate_score": 0.10, "cod_coord_score": 4.2},    # best score, beyond the line
        {"n_hard": 0, "gate_score": 0.30, "cod_coord_score": 0.0},    # within the line
        {"n_hard": 1, "gate_score": 2.00, "cod_coord_score": 0.0},    # hard, within the line
        {"n_hard": 0, "gate_score": 0.20, "cod_coord_score": 0.0},
        {"error": "unreadable"},
    ]
    if not with_score:
        rows = [{k: v for k, v in f.items() if k != "cod_coord_score"} for f in rows]
    return rows


@pytest.mark.parametrize("parent", [None, "0", "1"])
def test_sort_frames_without_the_field_is_todays_order_whatever_the_parent_env(monkeypatch, parent):
    _cl_parent(monkeypatch, parent)
    assert order_by_realism(_cl_frames(with_score=False)) == [0, 3, 1, 2, 4]


@pytest.mark.parametrize("parent", [None, "0", "1"])
def test_sort_frames_with_the_field_puts_the_frame_within_the_line_first(monkeypatch, parent):
    _cl_parent(monkeypatch, parent)
    order = order_by_realism(_cl_frames())
    assert order == [3, 1, 0, 2, 4]
    assert order.index(2) > order.index(0), "a hard frame never moves ahead of a frame without one"


def test_sort_frames_reads_a_nan_score_as_within_the_line():
    """NaN counts as 0 (mutant M2: a raw NaN compares neither below nor above any number)."""
    frames = [{"n_hard": 0, "gate_score": 0.1, "cod_coord_score": 0.5},
              {"n_hard": 0, "gate_score": 0.1, "cod_coord_score": float("nan")},
              {"n_hard": 0, "gate_score": 0.1, "cod_coord_score": None}]
    assert order_by_realism(frames) == [1, 2, 0]


def _cl_cands(with_score=True):
    rows = [  # (n_hard, tool_rank, emitted, score); None: the judge could not read the frame
        (0, 0, 0, 3.0),      # MANTA2 first frame, beyond the line
        (0, 1, 0, 0.0),      # the second tool's first frame, within it
        (1, 0, 1, 0.0),      # hard
        (0, 0, 2, 0.5),
        (None, 0, 3, None),  # not judged: after every clean frame, whatever their scores
    ]
    out = []
    for i, (h, rank, em, s) in enumerate(rows):
        judge = {"error": "timeout"} if h is None else {"n_hard": h, "gate_score": 0.1}
        if with_score and h is not None:
            judge["cod_coord_score"] = s
        out.append(Candidate(index=i, coords=[], label=f"f{i}", tool="t%d" % rank, tool_rank=rank,
                             emitted=em, judge=judge))
    return out


def _cl_rank(cands):
    return [c.index for c in rank_candidates(cands, table=None, pattern=None)]


@pytest.mark.parametrize("parent", [None, "1"])
def test_funnel_without_the_field_is_todays_order(monkeypatch, parent):
    _cl_parent(monkeypatch, parent)
    assert _cl_rank(_cl_cands(with_score=False)) == [0, 3, 1, 2, 4]


@pytest.mark.parametrize("parent", [None, "0", "1"])
def test_funnel_orders_by_the_score_after_clean_before_the_tool(monkeypatch, parent):
    """The score sorts after the hard key and before the tool preference.  (Since PR 1584 every judged
    frame goes first, so a score placed before "clean" is an equivalent mutation: among judged frames
    "not clean" is "hard", which key 0 already orders.)"""
    _cl_parent(monkeypatch, parent)
    assert _cl_rank(_cl_cands()) == [1, 3, 0, 2, 4]


def test_funnel_reads_a_nan_score_as_within_the_line():
    cands = _cl_cands()
    cands[1].judge["cod_coord_score"] = float("nan")    # the second tool: within the line, as 0
    cands[3].judge["cod_coord_score"] = 0.2
    assert _cl_rank(cands) == [1, 3, 0, 2, 4]


@pytest.mark.parametrize("bad", [None, "x", float("nan"), float("inf")])
def test_a_missing_or_odd_score_never_raises(bad):
    frames = _cl_frames()
    frames[0]["cod_coord_score"] = bad
    order = order_by_realism(frames)
    assert sorted(order) == [0, 1, 2, 3, 4]
    if not (isinstance(bad, float) and math.isinf(bad)):
        assert order == [0, 3, 1, 2, 4]      # read as 0: within the line, the WEDDELL score decides


@pytest.mark.skipif(not sup.HAVE_LOCAL, reason="the golden COD frames are not on this branch")
def test_the_order_in_the_parent_follows_the_config_the_judge_ran_with(monkeypatch, tmp_path):
    """The judge child gets the switch from its configuration only (this process never exports it):
    the readings carry cod_coord_score, and both orders of this process sort by it."""
    from delfin.common import weddell_judge as wj
    from delfin.weddell.detectors.cod_coord_likelihood import METALS, rx_graph
    from delfin.workflows import selection

    monkeypatch.delenv(SWITCH, raising=False)
    monkeypatch.delenv("WEDDELL2_COD_COORD_TABLE", raising=False)
    line = tmp_path / "line.tsv"
    line.write_text("# source: test\nvalue\t2.0\n")
    plain = wj.config_env
    extra = {SWITCH: "1", "DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999": str(line)}
    monkeypatch.setattr(wj, "config_env", lambda config="default": dict(plain(config), **extra))
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    adj, _ = rx_graph(syms, pts)
    m = next(i for i, e in enumerate(syms) if e in METALS)
    d = sorted(adj[m])[0]
    far = pts.copy()
    far[d] = pts[m] + (pts[d] - pts[m]) * 1.08          # one M-L bond 8 % too long: beyond the line
    frames = [far, pts]
    text = "".join(sup.xyz_text(syms, q, f"f{k}") for k, q in enumerate(frames))
    rec = wj.judge_xyz(text, None, mode="full", config="default", frames="all", workers=1)
    fr = rec.get("frames") or []
    assert len(fr) == 2 and all("cod_coord_score" in f for f in fr), rec.get("error")
    assert fr[0]["cod_coord_score"] > fr[1]["cod_coord_score"], [(f.get("n_hard"), f["cod_coord_score"]) for f in fr]
    assert int(fr[0].get("n_hard") or 0) == int(fr[1].get("n_hard") or 0), [f.get("n_hard") for f in fr]
    assert SWITCH not in os.environ
    assert order_by_realism(fr) == [1, 0]
    worse = dict(fr[1], gate_score=float(fr[0].get("gate_score") or 0.0) + 1.0)
    assert order_by_realism([fr[0], worse]) == [1, 0]        # the likelihood decides, not the WEDDELL score
    assert order_by_realism([{k: v for k, v in f.items() if k != "cod_coord_score"} for f in (fr[0], worse)]) == [0, 1]
    cands = [Candidate(index=k, coords=[f"{s} {x:.8f} {y:.8f} {z:.8f}" for s, (x, y, z) in zip(syms, q)],
                       label=f"f{k}", tool="t", tool_rank=0, emitted=k) for k, q in enumerate(frames)]
    selection.judge_candidates(cands, "", config_name="default", workers=1)
    assert all("cod_coord_score" in c.judge for c in cands)
    assert cands[0].judge["cod_coord_score"] > cands[1].judge["cod_coord_score"]
    assert cands[0].hard == cands[1].hard and _cl_rank(cands) == [1, 0]


def _cl_floor_pool(n=16, pushed=(0, 1, 2, 3, 4, 5), conformers=False):
    """n clean frames of n isomers (MANTA2 order 0..n-1); the frames in *pushed* score far beyond
    the line, the others 0, so the likelihood alone would push them behind the top-10 cut.  With
    *conformers*, isomer 0 also has a second conformer at the end that scores within the line."""
    out = []
    for i in range(n):
        out.append(Candidate(index=i, coords=[f"Pt 0 0 {i}"], label=f"f{i}", tool="manta2", tool_rank=0,
                             emitted=i, judge={"n_hard": 0, "gate_score": 0.1,
                                               "cod_coord_score": 9.0 if i in pushed else 0.0},
                             isomer_key=f"iso{i}"))
    if conformers:
        out.append(Candidate(index=n, coords=[f"Pt 0 0 {n}"], label=f"f{n}", tool="manta2", tool_rank=0,
                             emitted=n, judge={"n_hard": 0, "gate_score": 0.1, "cod_coord_score": 0.0},
                             isomer_key="iso0"))
    return out


def _cl_run_selection(cands, tmp_path, top_k=10):
    from delfin.workflows import selection as sel
    keys = {c.coords[0]: c.isomer_key for c in cands}
    previous = sel.isomer_identity()
    sel.set_isomer_identity(lambda coords: keys[coords[0]], "test")
    try:
        settings = sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN", scope="ISOMERS_CONFORMERS",
                                         top_k=top_k, conformers_per_isomer=1)
        return sel.run_selection(cands, smiles="", settings=settings, workdir=tmp_path,
                                 judge=lambda cs, smiles: None)
    finally:
        sel.set_isomer_identity(*previous)


def test_the_floor_keeps_the_first_frames_of_todays_order_whatever_the_score(tmp_path):
    """The likelihood would push frames 0..5 behind the cut; the floor (half of top_k = 5) keeps
    frames 0..4 of today's order in the shortlist, and the score fills the other 5 places with
    frames 6..10 in its order.  A selection without the floor dies here (it keeps none of 0..4)."""
    from delfin.workflows.selection import CODLIK_FLOOR_SHARE, SelectionSettings, codlik_floor_size
    assert CODLIK_FLOOR_SHARE == 0.5 and codlik_floor_size(SelectionSettings(top_k=10)) == 5
    assert codlik_floor_size(SelectionSettings(top_k=1)) == 1
    got = [c.index for c in _cl_run_selection(_cl_floor_pool(), tmp_path).selected]
    assert sorted(got) == [0, 1, 2, 3, 4, 6, 7, 8, 9, 10]
    assert got == [6, 7, 8, 9, 10, 0, 1, 2, 3, 4]        # inside the shortlist: the score's order
    without = rank_candidates(_cl_floor_pool(), table=None, pattern=None)
    assert not {0, 1, 2, 3, 4} & {c.index for c in without[:10]}       # what the floor prevents


def test_the_floor_frame_leads_its_isomer(tmp_path):
    """A later conformer of a floor isomer with a better score does not replace the floor frame."""
    cands = _cl_floor_pool(conformers=True)
    got = [c.index for c in _cl_run_selection(cands, tmp_path).selected]
    assert 0 in got and 16 not in got


def test_without_the_field_the_selection_is_todays(tmp_path):
    cands = _cl_floor_pool()
    for c in cands:
        del c.judge["cod_coord_score"]
    res = _cl_run_selection(cands, tmp_path)
    assert [c.index for c in res.selected] == list(range(10))
    assert not any("floor" in n for n in res.notes)
