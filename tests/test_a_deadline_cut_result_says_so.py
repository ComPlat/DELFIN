"""A result a time limit cut short says so; an uncut result is unchanged.

Two time limits can leave the construction with an incomplete ensemble and
nothing in the output said so:

* the builder deadline of #1539: Molassembler's shape combinations each get a
  time share of the build deadline, and the outer limit kills the build
  process and keeps the frames it had finished; either way the funnel took
  the frames as a normal result;
* the WEDDELL judge's per-frame limit: a frame the judge gave no answer on in
  time is "not judged", and a frame not judged is never dropped by the hard
  gate, so the selection can change (seen on a real run under heavy load: 16
  of 96 frames not judged, 36 instead of 44 frames dropped, 7 instead of 4
  selected; the selection report said it in a note, the construct log and
  start_info.json said nothing).

The behaviour stays: the frames still go on.  What changes is that the cut
is recorded -- one WARNING line in the construct log, ``deadline_truncated``
and the counts in start_info.json and in the selection report -- and only
for a cut run.  No real Molassembler, judge or ORCA run is started.
"""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
from pathlib import Path
from types import ModuleType

import pytest

from delfin.cluster_bench.tool_workers import smiles_tools as st
from delfin.common import external_builders as eb
from delfin.common import weddell_judge as wj
from delfin.workflows import constructor_funnel as cf
from delfin.workflows import selection as sel

CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"


# ---------------------------------------------------------------------------
# Molassembler: a shape stopped by its time share
# ---------------------------------------------------------------------------

def _dl_masm_stand_in():
    """A scine_molassembler stand-in: one non-metal molecule, so one shape
    combination ('none'), as in the #1539 test."""
    fake = ModuleType("scine_molassembler")
    fake.io = ModuleType("scine_molassembler.io")
    fake.io.experimental = ModuleType("scine_molassembler.io.experimental")

    class _Graph:
        V = 1

        def element_type(self, i):
            return "C"

    class _Mol:
        def __init__(self):
            self.graph = _Graph()

    fake.io.experimental.from_smiles_multiple = lambda smiles: [_Mol()]
    fake.shapes = ModuleType("scine_molassembler.shapes")
    fake.dg = ModuleType("scine_molassembler.dg")
    fake.shapes.Shape = type("Shape", (), {"__members__": {}})
    fake.shapes.size = lambda s: 1
    return fake


def _dl_shape_writer(n_enumerated, n_embedded, hang):
    """A ``_masm_one_shape`` stand-in: enumerates *n_enumerated* isomers,
    embeds *n_embedded* of them (one frame each), then hangs (*hang*) or
    writes the end marker as the real shape child does."""
    def one_shape(_masm, _mol, _setting, prefix, _iso0, opts, out_path):
        with open(out_path + ".jsonl", "w") as fh:
            fh.write(json.dumps({"isomers": n_enumerated, "capped": False}) + "\n")
            for k in range(n_embedded):
                fh.write(json.dumps({"frames": [{"label": f"iso{k}-conf0", "symbols": ["H"],
                                                 "coords": [[float(k), 0.0, 0.0]],
                                                 "energy": None}],
                                     "n_dg_errors": 0}) + "\n")
        if hang:
            time.sleep(60)
        with open(out_path, "w") as fh:
            json.dump({"done": True}, fh)
    return one_shape


def test_a_shape_stopped_by_its_time_share_records_the_cut(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "scine_molassembler", _dl_masm_stand_in())
    monkeypatch.setattr(st, "_masm_one_shape", _dl_shape_writer(3, 1, hang=True))
    t0 = time.time()
    frames, extra = st.run_molassembler(CISPLATIN, str(tmp_path),
                                        {"wall_s": 1.0, "deadline": t0 + 1.0})
    assert len(frames) == 1                  # the truncated result still comes back
    cut = extra["deadline_cut"]
    assert cut["unit"] == "isomers"
    assert cut["shape_combinations_cut"] == 1 and cut["shape_combinations_total"] == 1
    assert cut["isomers_embedded_in_cut_shapes"] == 1
    assert cut["isomers_enumerated_in_cut_shapes"] == 3
    assert cut["frames_returned"] == 1
    assert cut["shape_combinations_without_result"] == 0
    # The limit that stopped the shape is its share (about the 1 s deadline).
    assert 0.5 <= cut["share_deadline_s"] <= 1.0
    line = sel.deadline_cut_line({"stage": "build", "tool": "molassembler",
                                  "deadline_s": 1800, **cut})
    assert f"time share of up to {cut['share_deadline_s']} s" in line
    assert "1800 s build limit" in line


def test_a_stopped_shape_that_left_no_result_is_a_cut_without_frames(tmp_path, monkeypatch):
    """The only shape is stopped before it wrote anything: no frame comes
    back, and the cut still says so, as a shape without a result."""
    def hangs_at_once(_masm, _mol, _setting, prefix, _iso0, opts, out_path):
        time.sleep(60)

    monkeypatch.setitem(sys.modules, "scine_molassembler", _dl_masm_stand_in())
    monkeypatch.setattr(st, "_masm_one_shape", hangs_at_once)
    frames, extra = st.run_molassembler(CISPLATIN, str(tmp_path),
                                        {"wall_s": 1.0, "deadline": time.time() + 1.0})
    assert frames == []
    cut = extra["deadline_cut"]
    assert cut["shape_combinations_cut"] == 1
    assert cut["shape_combinations_without_result"] == 1
    assert cut["isomers_embedded_in_cut_shapes"] == 0
    assert cut["frames_returned"] == 0
    line = sel.deadline_cut_line({"stage": "build", "tool": "molassembler",
                                  "deadline_s": 1800, **cut})
    assert "1 of them stopped before any result" in line


def test_a_shape_that_finishes_records_no_cut(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "scine_molassembler", _dl_masm_stand_in())
    monkeypatch.setattr(st, "_masm_one_shape", _dl_shape_writer(3, 3, hang=False))
    frames, extra = st.run_molassembler(CISPLATIN, str(tmp_path),
                                        {"wall_s": 30.0, "deadline": time.time() + 30.0})
    assert len(frames) == 3
    # exactly the keys an uncut build always had
    assert set(extra) == {"n_isomers", "n_dg_errors", "per_geometry", "shapes", "n_components"}


# ---------------------------------------------------------------------------
# build_frames: the cut reaches the caller's report
# ---------------------------------------------------------------------------

def _dl_patch_child(monkeypatch, result=None, hang_with_partial=False, hang=False):
    def fake_popen(cmd, **kwargs):
        req = json.loads(Path(cmd[-2]).read_text())
        if hang_with_partial:
            partial = Path(req["options"]["partial_xyz"])
            partial.parent.mkdir(parents=True, exist_ok=True)
            partial.write_text("1\nf1\nPt 0.0 0.0 0.0\n1\nf2\nCl 1.0 1.0 1.0\n")
        Path(cmd[-1]).write_text(json.dumps(result or {"frames": [], "error": None}))

        class _Proc:
            returncode = 0
            pid = 999999

            def wait(self, timeout=None):
                if hang or hang_with_partial:
                    raise subprocess.TimeoutExpired("molassembler", timeout)
                return 0

        return _Proc()

    import delfin.common.manta_build as manta_build
    from delfin import hpc_guard
    monkeypatch.setattr(subprocess, "Popen", fake_popen)
    monkeypatch.setattr(eb, "tool_python", lambda tool, environ=None: "/fake/python")
    monkeypatch.setattr("delfin.common.constructor_inputs.input_for",
                        lambda tool, smiles, geometries=None: {"smiles": smiles, "options": {}})
    monkeypatch.setattr(manta_build, "kill_process_group", lambda proc: None)
    monkeypatch.setattr(hpc_guard, "is_stopped", lambda pid: False)


_DL_FRAMES = [{"label": "iso0-conf0", "symbols": ["Pt"], "coords": [[0.0, 0.0, 0.0]],
               "energy": None},
              {"label": "iso1-conf0", "symbols": ["Pt"], "coords": [[1.0, 1.0, 1.0]],
               "energy": None}]


def test_build_frames_reports_a_time_share_cut(tmp_path, monkeypatch):
    cut = {"unit": "isomers", "shape_combinations_cut": 2, "shape_combinations_total": 5,
           "shape_combinations_without_result": 1, "isomers_embedded_in_cut_shapes": 1,
           "isomers_enumerated_in_cut_shapes": 4, "frames_returned": 2}
    _dl_patch_child(monkeypatch, {"frames": _DL_FRAMES, "error": None, "deadline_cut": cut})
    report = {}
    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=600.0,
                                    workdir=str(tmp_path), report=report)
    assert error is None and len(frames) == 2
    assert report["deadline_truncated"] is True
    assert report["tool"] == "molassembler" and report["deadline_s"] == 600
    assert report["isomers_embedded_in_cut_shapes"] == 1
    assert report["isomers_enumerated_in_cut_shapes"] == 4
    assert report["frames_returned"] == 2


def test_build_frames_reports_the_outer_limit_cut(tmp_path, monkeypatch):
    _dl_patch_child(monkeypatch, hang_with_partial=True)
    report = {}
    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=2.0,
                                    workdir=str(tmp_path), report=report)
    assert len(frames) == 2 and "partial: deadline" in error
    assert report["deadline_truncated"] is True
    assert report["deadline_s"] == 2 and report["frames_returned"] == 2
    assert report["unit"] == "frames" and "outer time limit" in report["cut_by"]


def test_an_uncut_build_leaves_the_report_empty_and_the_frames_unchanged(tmp_path, monkeypatch):
    _dl_patch_child(monkeypatch, {"frames": _DL_FRAMES, "error": None})
    report = {}
    with_report = eb.build_frames("molassembler", CISPLATIN, timeout=600.0,
                                  workdir=str(tmp_path), report=report)
    without = eb.build_frames("molassembler", CISPLATIN, timeout=600.0, workdir=str(tmp_path))
    assert report == {}
    assert with_report == without and with_report[1] is None


# ---------------------------------------------------------------------------
# The funnel: one WARNING line and the cut in the list
# ---------------------------------------------------------------------------

_DL_CUT = {"deadline_truncated": True, "stage": "build", "tool": "molassembler",
           "deadline_s": 1800, "unit": "isomers", "shape_combinations_cut": 2,
           "shape_combinations_total": 5, "isomers_embedded_in_cut_shapes": 3,
           "isomers_enumerated_in_cut_shapes": 9, "frames_returned": 12}
# One entry of deadline_cuts: the run-level flag deadline_truncated is not part
# of an entry, for build and judge entries alike.
_DL_ENTRY = {k: v for k, v in _DL_CUT.items() if k != "deadline_truncated"}


def test_the_external_build_hands_the_cut_to_the_pool(monkeypatch):
    def fake_build_frames(tool, smiles, *, options=None, report=None):
        report.update(_DL_CUT)
        return [("Pt 0 0 0", 1, "Molassembler iso0-conf0")], None

    monkeypatch.setattr(eb, "build_frames", fake_build_frames)
    frames, error, cut = cf._build_one("molassembler", CISPLATIN, {}, {}, None)
    assert frames and error is None
    assert cut == _DL_CUT


def test_a_cut_build_logs_one_warning_and_is_recorded(monkeypatch, caplog):
    def fake_build(tool, smiles, settings, config, best):
        cut = dict(_DL_CUT) if tool == "molassembler" else None
        return [(["Pt 0 0 0"], f"{tool} frame")], None, cut

    monkeypatch.setattr(cf, "_build_one", fake_build)
    plan = cf.FunnelPlan(converter="AUTO", tools=["manta2", "molassembler"], substitutable=False)
    cuts = []
    with caplog.at_level(logging.WARNING):
        cands, log = cf.build_pool("X", plan, {}, {}, deadline_cuts=cuts)
    assert [c.tool for c in cands] == ["manta2", "molassembler"]
    assert cuts == [_DL_ENTRY]
    lines = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert len(lines) == 1
    assert "DEADLINE CUT" in lines[0] and "molassembler" in lines[0]
    assert "1800 s" in lines[0] and "3 of 9 isomers" in lines[0]
    assert log == ["manta2: 1 frame(s)", "molassembler: 1 frame(s)"]


def test_an_uncut_pool_logs_no_warning(monkeypatch, caplog):
    monkeypatch.setattr(cf, "_build_one",
                        lambda tool, smiles, settings, config, best:
                        ([(["Pt 0 0 0"], f"{tool} frame")], None))
    plan = cf.FunnelPlan(converter="AUTO", tools=["manta2", "molassembler"], substitutable=False)
    cuts = []
    with caplog.at_level(logging.WARNING):
        cf.build_pool("X", plan, {}, {}, deadline_cuts=cuts)
    assert cuts == []
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


# ---------------------------------------------------------------------------
# The WEDDELL judge: frames its time limit left unjudged
# ---------------------------------------------------------------------------

@pytest.fixture
def _dl_no_login_node(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: False)
    monkeypatch.delenv("DELFIN_WEDDELL_WORKERS", raising=False)


def _dl_judge_child(request, env, timeout, on_answer=None, cancel=None, **_kw):
    """Answers every frame, except one whose comment says HANG (or, relabelled
    by the selection, whose oxygen sits at x = 99.0): there it is
    stopped at the time limit, as the real wrapper reports it."""
    answers = []
    for path in request["files"]:
        text = Path(path).read_text()
        if "HANG" in text.splitlines()[1] or " 99.0 " in text:
            return answers, wj._Stuck("the judge gave no answer on this frame for "
                                      "600 s and was stopped")
        answers.append({"realism_score": 1.0, "gate_score": 1.0, "n_findings": 0,
                        "n_hard": 0, "findings": []})
        if on_answer is not None:
            on_answer(len(answers))
    return answers, None


#: The deadline schema of a judge cut; the CPU-time PR adds what the limit
#: counts and what the retry and the backstop were (clock, retry_deadline_s,
#: wall_backstop_s, frames_stopped_by_wall_backstop).
_DL_JUDGE_SCHEMA = ("unit", "deadline_s", "frames_judged",
                    "frames_not_judged_at_time_limit", "frames_total")


def _dl_frames(comments):
    return "".join(f"3\n{c}\nO {k}.0 0.0 0.0\nH {k}.9 0.0 0.0\nH {k}.0 0.9 0.0\n"
                   for k, c in enumerate(comments))


def test_a_judge_stopped_at_its_limit_records_the_cut(monkeypatch, _dl_no_login_node):
    monkeypatch.setattr(wj, "_run_judge_child", _dl_judge_child)
    comments = [f"frame {k}" if k != 2 else "HANG 2" for k in range(6)]
    record = wj.judge_xyz(_dl_frames(comments), "O", frames="all", workers=1)
    assert record["deadline_cut"]["clock"] == "cpu_time"
    assert {k: v for k, v in record["deadline_cut"].items() if k in _DL_JUDGE_SCHEMA} == {
                                      "unit": "frames", "deadline_s": int(wj.frame_timeout()),
                                      "frames_judged": 5,
                                      "frames_not_judged_at_time_limit": 1,
                                      "frames_total": 6}


def test_a_judge_that_answers_everything_records_no_cut(monkeypatch, _dl_no_login_node):
    monkeypatch.setattr(wj, "_run_judge_child", _dl_judge_child)
    record = wj.judge_xyz(_dl_frames([f"frame {k}" for k in range(6)]), "O",
                          frames="all", workers=1)
    assert "deadline_cut" not in record


def test_the_selection_warns_and_records_a_judge_cut(monkeypatch, caplog, _dl_no_login_node):
    monkeypatch.setattr(wj, "_run_judge_child", _dl_judge_child)
    frames = wj.xyz_frames(_dl_frames([f"frame {k}" for k in range(4)]))
    cands = [sel.Candidate(index=k, coords=list(rows), label=f"frame {k}", tool="test",
                           tool_rank=0, emitted=k)
             for k, (_c, rows) in enumerate(frames)]
    # The selection labels the frames itself; frame 1 hangs by its oxygen.
    cands[1].coords[0] = "O 99.0 0.0 0.0"
    cuts = []
    with caplog.at_level(logging.WARNING):
        sel.judge_candidates(cands, "O", config_name="default", workers=1, deadline_cuts=cuts)
    assert len(cuts) == 1
    assert cuts[0]["stage"] == "judge" and cuts[0]["tool"] == "weddell"
    assert "deadline_truncated" not in cuts[0]          # one entry schema
    assert cuts[0]["frames_judged"] == 3 and cuts[0]["frames_total"] == 4
    lines = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert len(lines) == 1 and "DEADLINE CUT" in lines[0] and "3 of 4 frames judged" in lines[0]


# ---------------------------------------------------------------------------
# The outputs: selection report and start_info.json
# ---------------------------------------------------------------------------

def _dl_candidates():
    cands = [sel.Candidate(index=k, coords=[f"Pt 0 0 {k}"], label=f"f{k}", tool="manta2",
                           tool_rank=0, emitted=k) for k in range(2)]
    for c in cands:
        c.judge = {"n_hard": 0, "n_findings": 0}
    return cands


def _dl_select(tmp_path, cuts):
    settings = sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN", scope="ONE")
    kwargs = {} if cuts is None else {"deadline_cuts": cuts}
    sel.run_selection(_dl_candidates(), smiles="", settings=settings, workdir=tmp_path,
                      judge=lambda cs, smiles: None, **kwargs)
    return (tmp_path / "selection_report.json").read_text()


def test_the_selection_report_carries_the_cut(tmp_path):
    report = json.loads(_dl_select(tmp_path, [dict(_DL_ENTRY)]))
    assert report["deadline_truncated"] is True
    assert report["deadline_cuts"] == [_DL_ENTRY]


def test_an_uncut_selection_report_is_byte_identical(tmp_path):
    plain = _dl_select(tmp_path / "a", None)
    empty = _dl_select(tmp_path / "b", [])
    assert plain == empty
    assert "deadline" not in plain


def _dl_write_start_info(folder, cuts):
    folder.mkdir()
    start = folder / "start.txt"
    start.write_text("O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n", encoding="utf-8")
    winner = sel.Candidate(index=0, coords=["O 0.0 0.0 0.0", "H 0.9 0.0 0.0",
                                            "H -0.45 0.78 0.0"],
                           label="MANTA2 frame_1", tool="manta2", tool_rank=0, emitted=0)
    winner.isomer_rank = 1
    winner.judge = {"n_hard": 0, "n_findings": 2}
    settings = {"method": "XTB2",
                "selection": {"screen": "none", "optimise": "none", "refine": None}}
    kwargs = {} if cuts is None else {"deadline_cuts": cuts}
    cf._write_funnel_start_info("CCO", start, survivors=[(winner, None, None)],
                                isomer_rank=None, settings=settings, versions=None, **kwargs)
    return (folder / "start_info.json").read_text()


def test_start_info_carries_the_cut_after_the_schema(tmp_path):
    from delfin.workflows.pipeline import START_INFO_KEYS
    data = json.loads(_dl_write_start_info(tmp_path / "cut", [dict(_DL_ENTRY)]))
    # and, with the CPU-time PR, which built frame won the cut run
    assert list(data) == list(START_INFO_KEYS) + ["deadline_truncated", "deadline_cuts",
                                                  "winner_frame"]
    assert data["deadline_truncated"] is True
    assert data["deadline_cuts"] == [_DL_ENTRY]


def test_an_uncut_start_info_is_byte_identical(tmp_path):
    from delfin.workflows.pipeline import START_INFO_KEYS
    plain = _dl_write_start_info(tmp_path / "plain", None)
    empty = _dl_write_start_info(tmp_path / "empty", [])
    assert plain == empty
    assert list(json.loads(plain)) == list(START_INFO_KEYS)


# ---------------------------------------------------------------------------
# molSimplify: geometries the wall budget skipped or stopped
# ---------------------------------------------------------------------------

_DL_XYZ = "3\nframe\nCo 0.000 0.000 0.000\nN 1.930 0.000 0.000\nCl 0.000 0.000 2.220\n"


def _dl_molsimplify_child(sleep_on=None):
    """'oct' builds; *sleep_on* spends the wall budget in its first attempt and
    hangs (as the real child joined at the budget bound reports it)."""
    def fake_child(inputs, timeout=None):
        geo = inputs.get("-geometry")
        if geo == sleep_on:
            if inputs.get("-skipANN") != "True":
                time.sleep(1.2)
            return (None, None, True)
        rundir = Path(inputs["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        (rundir / (inputs["-name"] + ".xyz")).write_text(_DL_XYZ)
        return (0, None, False)
    return fake_child


_DL_GEOS = [("oct", {"-geometry": "oct"}), ("tbp", {"-geometry": "tbp"}),
            ("sq", {"-geometry": "sq"})]


def test_molsimplify_records_geometries_the_wall_budget_cut(monkeypatch, tmp_path):
    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 5.0)
    monkeypatch.setattr(eb, "_molsimplify_child", _dl_molsimplify_child(sleep_on="tbp"))
    monkeypatch.setattr(eb, "molsimplify_inputs", lambda spec: list(_DL_GEOS))
    frames, extra = eb._run_molsimplify({"cn": 6}, str(tmp_path / "w"), {"wall_s": 1.0})
    assert len(frames) == 1                       # 'oct' still comes back
    assert extra["per_geometry"]["sq"] == "not started: wall budget used"
    assert extra["deadline_cut"] == {
        "unit": "geometries", "cut_by": "wall budget of the build deadline",
        "wall_budget_s": 1.0, "geometries_built": 1, "geometries_total": 3,
        "geometries_not_started": 1, "geometries_stopped": 1, "frames_returned": 1}
    line = sel.deadline_cut_line({"stage": "build", "tool": "molsimplify",
                                  "deadline_s": 61, **extra["deadline_cut"]})
    assert "wall budget of 1.0 s (61 s build limit)" in line
    assert "1 of 3 geometries built (1 not started, 1 stopped)" in line


def test_molsimplify_within_its_budget_records_no_cut(monkeypatch, tmp_path):
    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 5.0)
    monkeypatch.setattr(eb, "_molsimplify_child", _dl_molsimplify_child())
    monkeypatch.setattr(eb, "molsimplify_inputs", lambda spec: list(_DL_GEOS))
    frames, extra = eb._run_molsimplify({"cn": 6}, str(tmp_path / "w"), {"wall_s": 30.0})
    assert len(frames) == 3
    assert set(extra) == {"per_geometry"}


# ---------------------------------------------------------------------------
# A cut that leaves no frame at all
# ---------------------------------------------------------------------------

def test_a_build_that_failed_without_a_cut_leaves_the_report_empty(tmp_path, monkeypatch):
    """No frame and an error, but no time limit had a part: an ordinary
    failure, exactly as before -- the report stays empty."""
    _dl_patch_child(monkeypatch, {"frames": [], "error": "Molassembler returned no structure"})
    report = {}
    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=600.0,
                                    workdir=str(tmp_path), report=report)
    assert frames == [] and error == "Molassembler: Molassembler returned no structure"
    assert report == {}


def test_every_shape_stopped_reports_the_cut_with_no_frame(tmp_path, monkeypatch):
    cut = {"unit": "isomers", "shape_combinations_cut": 1, "shape_combinations_total": 1,
           "shape_combinations_without_result": 1, "isomers_embedded_in_cut_shapes": 0,
           "isomers_enumerated_in_cut_shapes": 0, "frames_returned": 0}
    _dl_patch_child(monkeypatch, {"frames": [], "error": "Molassembler returned no structure",
                                  "deadline_cut": cut})
    report = {}
    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=600.0,
                                    workdir=str(tmp_path), report=report)
    assert frames == [] and "returned no structure" in error
    assert report["deadline_truncated"] is True and report["frames_returned"] == 0
    assert report["shape_combinations_without_result"] == 1


def test_the_outer_limit_without_partial_frames_is_reported(tmp_path, monkeypatch):
    _dl_patch_child(monkeypatch, hang=True)
    report = {}
    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=2.0,
                                    workdir=str(tmp_path), report=report)
    assert frames == [] and "did not finish" in error
    assert report["deadline_truncated"] is True and report["frames_returned"] == 0
    assert report["unit"] == "frames" and report["deadline_s"] == 2


def test_the_outer_limit_of_another_builder_is_reported(tmp_path, monkeypatch):
    """MetalloGen keeps its finished arrangements on disk and returns none:
    the build failed because of the limit, and the report says so."""
    _dl_patch_child(monkeypatch, hang_with_partial=True)
    report = {}
    frames, error = eb.build_frames("metallogen", CISPLATIN, timeout=2.0,
                                    options={"orca": "/fake/orca"},
                                    workdir=str(tmp_path), report=report)
    assert frames == [] and "kept in" in error
    assert report["deadline_truncated"] is True and report["tool"] == "metallogen"
    assert report["frames_returned"] == 0


def test_a_build_the_limit_left_without_frames_is_recorded_and_substituted(
        monkeypatch, caplog):
    zero = dict(_DL_CUT, frames_returned=0)

    def fake_build(tool, smiles, settings, config, best):
        if tool == "molassembler":
            return [], "Molassembler did not finish within 1800 s", dict(zero)
        return [(["Pt 0 0 0"], f"{tool} frame")], None, None

    monkeypatch.setattr(cf, "_build_one", fake_build)
    monkeypatch.setattr("delfin.common.auto_builder.installed_tools",
                        lambda *a, **k: ["manta2", "molassembler", "rxembed", "normal"])
    plan = cf.FunnelPlan(converter="AUTO", tools=["manta2", "molassembler"], substitutable=True)
    cuts = []
    with caplog.at_level(logging.WARNING):
        cands, log = cf.build_pool("X", plan, {}, {}, deadline_cuts=cuts)
    assert [c.tool for c in cands] == ["manta2", "rxembed"]
    assert cuts == [{k: v for k, v in zero.items() if k != "deadline_truncated"}]
    lines = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert sum("DEADLINE CUT" in m for m in lines) == 1
    assert any("molassembler failed" in m for m in lines)


def test_the_external_build_hands_a_zero_frame_cut_to_the_pool(monkeypatch):
    def fake_build_frames(tool, smiles, *, options=None, report=None):
        report.update(dict(_DL_CUT, frames_returned=0))
        return [], "Molassembler did not finish within 1800 s"

    monkeypatch.setattr(eb, "build_frames", fake_build_frames)
    frames, error, cut = cf._build_one("molassembler", CISPLATIN, {}, {}, None)
    assert frames == [] and "did not finish" in error
    assert cut["deadline_truncated"] is True and cut["frames_returned"] == 0


# ---------------------------------------------------------------------------
# The judge: frames never tried because its processes did not start in time
# ---------------------------------------------------------------------------

def _dl_judge_child_never_starts(request, env, timeout, on_answer=None, cancel=None, **_kw):
    """Answers frames until one whose comment says BOOTALWAYS: from there on
    every child hangs while starting, as under a stalled file system."""
    answers = []
    for path in request["files"]:
        if "BOOTALWAYS" in Path(path).read_text().splitlines()[1]:
            stuck = wj._Stuck("the judge did not start within 600 s and was stopped")
            stuck.at_startup = True
            return answers, stuck
        answers.append({"realism_score": 1.0, "gate_score": 1.0, "n_findings": 0,
                        "n_hard": 0, "findings": []})
        if on_answer is not None:
            on_answer(len(answers))
    return answers, None


def test_frames_never_tried_count_as_cut_by_the_time_limit(monkeypatch, _dl_no_login_node):
    monkeypatch.setattr(wj, "_run_judge_child", _dl_judge_child_never_starts)
    comments = ["frame 0", "frame 1", "BOOTALWAYS 2", "BOOTALWAYS 3"]
    record = wj.judge_xyz(_dl_frames(comments), "O", frames="all", workers=1)
    assert [f.get("error") for f in record["frames"]][2:] == [wj.NOT_TRIED] * 2
    assert record["deadline_cut"]["clock"] == "cpu_time"
    assert {k: v for k, v in record["deadline_cut"].items() if k in _DL_JUDGE_SCHEMA} == {
                                      "unit": "frames", "deadline_s": int(wj.frame_timeout()),
                                      "frames_judged": 2,
                                      "frames_not_judged_at_time_limit": 2,
                                      "frames_total": 4}


# ---------------------------------------------------------------------------
# ETKDG (#1534): its own time limit, in process
# ---------------------------------------------------------------------------

def test_an_etkdg_ensemble_its_time_limit_cut_is_reported(tmp_path):
    """A real in-process ETKDG build of eicosane under a 3 s limit (the same
    case as the builder's own partial-ensemble test): the frames it finished
    come back, labelled partial as before, and the report counts them."""
    pytest.importorskip("rdkit")
    report = {}
    frames, error = eb.build_frames("etkdg", "C" * 20, timeout=3, workdir=str(tmp_path),
                                    report=report)
    assert error is None and frames
    assert all("partial" in label for _b, _n, label in frames)
    assert report["deadline_truncated"] is True and report["tool"] == "etkdg"
    assert report["unit"] == "conformers" and report["deadline_s"] == 3
    assert report["frames_returned"] == len(frames)
    assert report["conformers_optimised"] < report["conformers_requested"]


def test_an_etkdg_build_within_its_limit_leaves_the_report_empty(tmp_path):
    pytest.importorskip("rdkit")
    report = {}
    frames, error = eb.build_frames("etkdg", "CCO", workdir=str(tmp_path), report=report)
    assert error is None and frames
    assert report == {}


def test_an_etkdg_limit_that_left_no_conformer_is_reported(tmp_path, monkeypatch):
    def timed_out_worker(*_a, **_k):
        return {"frames": [], "timed_out": True, "wall_s": 2.0, "n_confs": 0,
                "n_optimised": 0, "n_conformers_requested": 30,
                "error": "ETKDG reached its time limit of 2 s before a conformer was finished"}

    monkeypatch.setattr(eb, "_worker", timed_out_worker)
    report = {}
    frames, error = eb.build_frames("etkdg", "CCO", timeout=2, workdir=str(tmp_path),
                                    report=report)
    assert frames == [] and "time limit" in error
    assert report["deadline_truncated"] is True and report["frames_returned"] == 0
    assert (report["conformers_optimised"], report["conformers_requested"]) == (0, 30)
    line = sel.deadline_cut_line({k: v for k, v in report.items()
                                  if k != "deadline_truncated"})
    assert "etkdg (build) stopped at its 2 s limit: 0 of 30 conformers optimised" in line
