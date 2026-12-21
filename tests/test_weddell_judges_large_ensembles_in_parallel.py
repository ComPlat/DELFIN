"""WEDDELL judges a large ensemble in parallel, with progress, and the same answer.

A Molassembler build of one Cd complex gave 2128 frames; the dashboard's
WEDDELL CHECK judged them in ONE child process with ONE 600 s limit, and the
limit stopped it with no answer at all. The judge (delfin.weddell) is not
touched: the wrapper around it (delfin.common.weddell_judge.judge_xyz) splits
the frames into chunks for a few worker processes, judges a repeated geometry
once, remembers what it judged when given a cache, gives each chunk its own
time limit, reports its progress and can be stopped -- and its record is the
record of the serial run, frame for frame.

The ensembles here are generated (an organic molecule and a simple metal
complex, shaken a little): no crystal data is read.
"""

from __future__ import annotations

import io
import json
import random
import threading

import pytest

from delfin.common import weddell_judge as wj
from delfin.dashboard import weddell_check as wc

ETHANOL = [
    ("C", 0.000, 0.000, 0.000), ("C", 1.520, 0.000, 0.000), ("O", 2.010, 1.340, 0.000),
    ("H", -0.380, -1.020, 0.000), ("H", -0.380, 0.510, 0.883), ("H", -0.380, 0.510, -0.883),
    ("H", 1.900, -0.510, 0.883), ("H", 1.900, -0.510, -0.883), ("H", 2.980, 1.320, 0.000),
]
CISPLATIN = [
    ("Pt", 0.000, 0.000, 0.000), ("Cl", 2.300, 0.000, 0.000), ("Cl", 0.000, 2.300, 0.000),
    ("N", -2.050, 0.000, 0.000), ("N", 0.000, -2.050, 0.000),
    ("H", -2.400, 0.950, 0.000), ("H", -2.400, -0.470, 0.820), ("H", -2.400, -0.470, -0.820),
    ("H", 0.950, -2.400, 0.000), ("H", -0.470, -2.400, 0.820), ("H", -0.470, -2.400, -0.820),
]
@pytest.fixture(autouse=True)
def _not_a_login_node(monkeypatch):
    """A machine of its own unless a test says otherwise; no worker setting leaks in."""
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: False)
    monkeypatch.delenv("DELFIN_WEDDELL_WORKERS", raising=False)


SMILES_ETHANOL = "CCO"
SMILES_CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"


def _ensemble(atoms, n, *, seed, repeat_every=0, sigma=0.05):
    """*n* frames of *atoms*, each shaken by *sigma* A; every *repeat_every*-th
    frame repeats the frame before it exactly (as a builder repeats frames)."""
    rng = random.Random(seed)
    blocks, last = [], None
    for k in range(n):
        if repeat_every and last is not None and k % repeat_every == 0:
            rows = last
        else:
            rows = [f"{s} {x + rng.gauss(0, sigma):.4f} {y + rng.gauss(0, sigma):.4f} "
                    f"{z + rng.gauss(0, sigma):.4f}" for s, x, y, z in atoms]
        last = rows
        blocks.append(f"{len(rows)}\nframe {k + 1}\n" + "\n".join(rows) + "\n")
    return "".join(blocks)


# ---------------------------------------------------------------------------
# The real judge: parallel == serial, frame for frame
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("atoms,smiles,seed", [(ETHANOL, SMILES_ETHANOL, 1),
                                               (CISPLATIN, SMILES_CISPLATIN, 2)])
def test_parallel_judging_gives_the_serial_record(monkeypatch, atoms, smiles, seed):
    text = _ensemble(atoms, 30, seed=seed, repeat_every=7)
    # The serial reference: one worker, every frame judged even when repeated.
    monkeypatch.setattr(wj, "_DEDUP", False)
    serial = wj.judge_xyz(text, smiles, config="best", frames="all", workers=1)
    monkeypatch.setattr(wj, "_DEDUP", True)
    parallel = wj.judge_xyz(text, smiles, config="best", frames="all", workers=3)
    assert not serial.get("error") and not parallel.get("error")
    assert len(serial["frames"]) == 30
    assert [f["label"] for f in parallel["frames"]] == [f"frame {k + 1}" for k in range(30)]
    assert json.dumps(parallel, sort_keys=True) == json.dumps(serial, sort_keys=True)


# ---------------------------------------------------------------------------
# A stand-in judge child, to count and steer the work
# ---------------------------------------------------------------------------

class _Counting:
    """A judge child that answers from the frame's own coordinates and counts calls."""

    def __init__(self, fail_if=None):
        self.launches = 0
        self.files = 0
        self.fail_if = fail_if
        self.envs = []
        self.lock = threading.Lock()

    def __call__(self, request, env, timeout, on_answer=None, cancel=None):
        with self.lock:
            self.launches += 1
            self.files += len(request["files"])
            self.envs.append(env)
        if self.fail_if and any(self.fail_if in p for p in request["files"]):
            return [], f"the judge was stopped after {timeout:g} s"
        if request["mode"] == "coverage":
            return [{"n_frames": 1, "n_distinct_coord_isomers": 1,
                     "group_theoretic": {"verdict": "no-theory"}}], None
        answers = []
        for path in request["files"]:
            rows = open(path).read().splitlines()[2:]
            score = round(sum(float(r.split()[1]) for r in rows), 4)
            answers.append({"realism_score": score, "gate_score": score,
                            "n_findings": 0, "n_hard": 0, "findings": []})
            if on_answer is not None:
                on_answer(len(answers))
        return answers, None


def test_a_repeated_geometry_is_judged_once(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    text = _ensemble(ETHANOL, 12, seed=3, repeat_every=3)   # frames 3, 6, 9 repeat
    record = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", workers=2)
    assert child.files == 12 - 3
    frames = record["frames"]
    assert [f["index"] for f in frames] == list(range(12))
    assert frames[3]["realism_score"] == frames[2]["realism_score"]
    assert frames[3]["label"] == "frame 4"


def test_a_cache_spares_the_second_call_all_judge_work(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    cache = wj.JudgeCache(max_entries=1000)
    text = _ensemble(CISPLATIN, 20, seed=4)
    first = wj.judge_xyz(text, SMILES_CISPLATIN, frames="all", workers=3, cache=cache)
    launches = child.launches
    assert launches >= 1 and child.files == 20
    again = wj.judge_xyz(text, SMILES_CISPLATIN, frames="all", workers=3, cache=cache)
    assert child.launches == launches and child.files == 20
    assert again == first
    # Another SMILES or configuration is another question.
    wj.judge_xyz(text, None, frames="all", workers=3, cache=cache)
    assert child.files == 40
    # The coverage of the same ensemble is remembered too.
    wj.judge_xyz(text, SMILES_CISPLATIN, mode="coverage", cache=cache)
    files = child.files
    wj.judge_xyz(text, SMILES_CISPLATIN, mode="coverage", cache=cache)
    assert child.files == files


def test_the_cache_is_bounded(monkeypatch):
    cache = wj.JudgeCache(max_entries=5)
    for k in range(12):
        cache.put(f"k{k}", {"v": k})
    assert len(cache) == 5 and cache.get("k11") == {"v": 11} and cache.get("k0") is None


def test_the_cache_can_live_on_disk(tmp_path, monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    text = _ensemble(ETHANOL, 6, seed=5)
    first = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", workers=1,
                         cache=wj.JudgeCache(path=tmp_path / "cache.sqlite"))
    again = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", workers=1,
                         cache=wj.JudgeCache(path=tmp_path / "cache.sqlite"))
    assert child.files == 6 and again == first


def test_each_worker_runs_on_one_thread(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    monkeypatch.setenv("OMP_NUM_THREADS", "64")
    wj.judge_xyz(_ensemble(ETHANOL, 40, seed=6), SMILES_ETHANOL, frames="all", workers=3)
    assert child.launches == 3
    for env in child.envs:
        assert env["OMP_NUM_THREADS"] == "1" and env["OPENBLAS_NUM_THREADS"] == "1"
        assert env["MKL_NUM_THREADS"] == "1"


# ---------------------------------------------------------------------------
# How many workers: a normal machine, a login node, the override
# ---------------------------------------------------------------------------

def test_the_worker_policy_of_a_normal_machine(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: False)
    monkeypatch.setattr(wj, "_cpu_count", lambda: 384)
    monkeypatch.delenv("DELFIN_WEDDELL_WORKERS", raising=False)
    assert wj.worker_policy(5000)["workers"] == 16
    assert wj.worker_policy(5000)["nice"] == 0
    monkeypatch.setattr(wj, "_cpu_count", lambda: 8)
    assert wj.worker_policy(5000)["workers"] == 2
    monkeypatch.setattr(wj, "_cpu_count", lambda: 2)
    assert wj.worker_policy(5000)["workers"] == 1
    # never more workers than the frames fill with a sensible chunk each
    monkeypatch.setattr(wj, "_cpu_count", lambda: 384)
    assert wj.worker_policy(3 * wj.MIN_CHUNK)["workers"] == 3
    assert wj.worker_policy(1)["workers"] == 1
    # the setting overrides
    monkeypatch.setenv("DELFIN_WEDDELL_WORKERS", "5")
    assert wj.worker_policy(5000)["workers"] == 5
    assert wj.worker_policy(5000, requested=7)["workers"] == 7


def test_a_login_node_gets_at_most_two_workers_under_nice(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: True)
    monkeypatch.setattr(wj, "_cpu_count", lambda: 96)
    monkeypatch.delenv("DELFIN_WEDDELL_WORKERS", raising=False)
    policy = wj.worker_policy(2128)
    assert policy["workers"] == 2 and policy["nice"] > 0 and policy["login_node"]
    monkeypatch.setenv("DELFIN_WEDDELL_WORKERS", "32")
    assert wj.worker_policy(2128)["workers"] == 2
    assert wj.worker_policy(2128, requested=16)["workers"] == 2


def test_a_login_node_says_a_large_ensemble_belongs_in_a_job(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: True)
    advice = wc.login_node_advice(2128)
    assert advice and "job" in advice and "2128" in advice
    assert wc.login_node_advice(40) is None
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: False)
    assert wc.login_node_advice(2128) is None


def test_the_child_runs_under_nice_on_a_login_node(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: True)
    seen = []

    def child(request, env, timeout, on_answer=None, cancel=None):
        seen.append(request.get("nice"))
        return [{"realism_score": 0.0, "n_findings": 0, "n_hard": 0, "findings": []}
                for _ in request["files"]], None

    monkeypatch.setattr(wj, "_run_judge_child", child)
    wj.judge_xyz(_ensemble(ETHANOL, 4, seed=7), SMILES_ETHANOL, frames="all")
    assert seen and all(n and n > 0 for n in seen)


# ---------------------------------------------------------------------------
# A time limit per chunk: a failed chunk costs its own frames only
# ---------------------------------------------------------------------------

def test_a_failed_chunk_reports_its_own_frames_only(monkeypatch):
    child = _Counting(fail_if="frame00005")
    monkeypatch.setattr(wj, "_run_judge_child", child)
    text = _ensemble(ETHANOL, 30, seed=8)
    record = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", workers=3)
    assert not record.get("error")
    frames = record["frames"]
    assert len(frames) == 30
    failed = [f["index"] for f in frames if f.get("error")]
    assert 5 in failed and 0 < len(failed) < 30
    assert all("stopped after" in f["error"] for f in frames if f.get("error"))
    assert all(f.get("realism_score") is not None for f in frames if not f.get("error"))
    assert any("not judged" in n for n in record["notes"])


def test_the_time_limit_grows_with_the_chunk():
    assert wj.chunk_timeout(200) > wj.chunk_timeout(20) > wj.chunk_timeout(1) > 0
    assert wj.chunk_timeout(2128) > wj.DEFAULT_TIMEOUT


def test_one_frame_that_runs_out_of_time_is_still_a_judge_error(monkeypatch):
    child = _Counting(fail_if="frame")
    monkeypatch.setattr(wj, "_run_judge_child", child)
    record = wj.judge_xyz(_ensemble(ETHANOL, 1, seed=9), SMILES_ETHANOL)
    assert "stopped after" in record["error"]


# ---------------------------------------------------------------------------
# Progress and stop
# ---------------------------------------------------------------------------

def test_progress_counts_up_to_the_total(monkeypatch):
    monkeypatch.setattr(wj, "_run_judge_child", _Counting())
    seen = []
    text = _ensemble(CISPLATIN, 50, seed=10, repeat_every=5)
    wj.judge_xyz(text, SMILES_CISPLATIN, frames="all", workers=3,
                 progress=lambda done, total: seen.append((done, total)))
    assert seen and seen[-1] == (50, 50)
    counts = [d for d, _t in seen]
    assert counts == sorted(counts) and all(t == 50 for _d, t in seen)


def test_progress_counts_what_the_cache_already_knows(monkeypatch):
    monkeypatch.setattr(wj, "_run_judge_child", _Counting())
    cache = wj.JudgeCache()
    text = _ensemble(ETHANOL, 10, seed=11)
    wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache)
    seen = []
    wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache,
                 progress=lambda done, total: seen.append((done, total)))
    assert seen[-1] == (10, 10)


def test_a_stop_ends_the_judging(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    stop = threading.Event()
    stop.set()
    record = wj.judge_xyz(_ensemble(ETHANOL, 20, seed=12), SMILES_ETHANOL,
                          frames="all", workers=2, cancel=stop)
    assert record.get("error") == wj.STOPPED
    assert child.launches == 0


def test_the_real_child_streams_its_answers_and_can_be_stopped():
    """The real child: a progress tick per judged frame, and a stop ends it."""
    text = _ensemble(ETHANOL, 6, seed=13)
    ticks = []
    record = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", workers=1,
                          progress=lambda d, t: ticks.append(d))
    assert not record.get("error") and ticks[-1] == 6 and len(ticks) >= 2
    stop = threading.Event()
    threading.Timer(0.5, stop.set).start()
    stopped = wj.judge_xyz(_ensemble(ETHANOL, 200, seed=14), SMILES_ETHANOL,
                           frames="all", workers=1, cancel=stop)
    assert stopped.get("error") == wj.STOPPED or any(
        f.get("error") == wj.STOPPED for f in stopped.get("frames") or [])


# ---------------------------------------------------------------------------
# Every caller gets it: the dashboard, the funnel, the command line
# ---------------------------------------------------------------------------

def test_the_dashboard_check_passes_progress_stop_and_cache(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    text = _ensemble(ETHANOL, 24, seed=15)
    cache = wj.JudgeCache()
    ticks = []
    out = wc.run_check(text, typed_smiles=SMILES_ETHANOL, cache=cache,
                       progress=lambda d, t: ticks.append((d, t)), cancel=threading.Event())
    assert len(out["full"]["frames"]) == 24 and ticks[-1] == (24, 24)
    files = child.files
    wc.run_check(text, typed_smiles=SMILES_ETHANOL, cache=cache)
    assert child.files == files                 # pressed again: nothing judged again


def test_the_progress_line_of_the_panel():
    line = wc.progress_html(412, 2128, workers=4)
    assert "412/2128" in line and "4 workers" in line and "2128 frames" in line


def test_the_funnel_judges_through_the_parallel_wrapper(monkeypatch):
    from delfin.workflows import selection as sel
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    rows = _ensemble(ETHANOL, 30, seed=16)
    frames = wj.xyz_frames(rows)
    cands = [sel.Candidate(index=k, coords=list(r), label=f"frame {k}", tool="test",
                           tool_rank=0, emitted=k)
             for k, (_c, r) in enumerate(frames)]
    sel.judge_candidates(cands, SMILES_ETHANOL, config_name="default", workers=3)
    assert all(c.judge and "error" not in c.judge for c in cands)
    assert child.files == 30
    # one call through the wrapper: its workers, not a chunk per thread
    assert child.launches == 3


def test_the_command_line_judges_with_a_progress_line(monkeypatch, capsys):
    from delfin import cli_weddell_judge as cwj
    monkeypatch.setattr(wj, "_run_judge_child", _Counting())
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ensemble.xyz"
        path.write_text(_ensemble(ETHANOL, 20, seed=17))
        code = cwj.main([str(path), "--smiles", SMILES_ETHANOL, "--workers", "2", "--json"])
    out, err = capsys.readouterr()
    assert code == 0
    record = json.loads(out)
    assert len(record["full"]["frames"]) == 20
    assert "20/20" in err and "WEDDELL" in err


# ---------------------------------------------------------------------------
# The isomer line: never "7 of 5", never a negative number missing
# ---------------------------------------------------------------------------

def test_more_isomers_built_than_counted_is_said_honestly():
    iso = {"verdict": "complete", "n_frames": 60, "n_built_distinct": 7, "n_theory": 5,
           "gap": 0, "dedup_method": "molbar", "metal": "Cd", "cn": 6}
    line = wc._isomer_line(iso)
    assert "7 of 5" not in line and "-2" not in line
    assert "complete" not in line.replace("incomplete", "")
    assert "7 distinct isomers built" in line and "5" in line and "2 are extra" in line
    page = wc.check_html({"smiles": "C", "notes": [], "full": {"frames": []},
                          "coverage": {"n_frames": 2128, "coverage": {"isomers": iso}}})
    assert "7 of 5" not in page and "-2 missing" not in page


def test_fewer_isomers_built_still_reads_as_before():
    iso = {"verdict": "INCOMPLETE-MANIFOLD", "n_built_distinct": 3, "n_theory": 5,
           "gap": 2, "dedup_method": "molbar"}
    line = wc._isomer_line(iso)
    assert "3 of 5 possible isomers built, 2 missing" in line
    full = {"verdict": "complete", "n_built_distinct": 5, "n_theory": 5, "gap": 0}
    assert "5 of 5 possible isomers built" in wc._isomer_line(full)
    assert "missing" not in wc._isomer_line(full)


# ---------------------------------------------------------------------------
# The editor: a live count while it judges, and a Stop button
# ---------------------------------------------------------------------------

def test_the_editor_counts_while_it_judges_and_stops_on_request(monkeypatch):
    from test_weddell_sorts_the_frames_and_marks_the_atoms import (
        WATER, _editor, _rows, _wait_for)
    part, state, coords, _scripts = _editor(WATER)
    state["isomers"] = [(_rows(float(k)), 3, f"f{k}") for k in range(10)]
    state["isomer_index"] = 0
    coords.value = f"3\nshown\n{_rows(0.0)}"
    seen = {}

    def slow_run_check(shown, **request):
        seen.update(request)
        request["progress"](4, 10)
        assert request["cancel"].wait(30)       # until Stop is pressed
        return {"smiles": None, "notes": [], "coverage": None, "full": {
            "config": "default", "notes": ["6 of 10 frames were not judged: stopped on request"],
            "frames": [dict(index=k, label=f"f{k}", realism_score=0.1, gate_score=0.1,
                            n_findings=0, n_hard=0, findings=[]) if k < 4
                       else dict(index=k, label=f"f{k}", error=wj.STOPPED)
                       for k in range(10)]}}

    monkeypatch.setattr(wc, "run_check", slow_run_check)
    part.weddell_sort_button.click()
    assert _wait_for(part.weddell_output, "4/10")
    assert part.weddell_stop_button.layout.display == ""
    assert isinstance(seen["cache"], wj.JudgeCache)
    part.weddell_stop_button.click()
    assert _wait_for(part.weddell_output, "not judged")
    assert part.weddell_stop_button.layout.display == "none"
    # a stopped run does not reorder the frames
    assert [item[2] for item in state["isomers"]] == [f"f{k}" for k in range(10)]


def test_delfin_weddell_judge_reaches_the_parallel_judge(monkeypatch, tmp_path, capsys):
    from delfin import cli
    monkeypatch.setattr(wj, "_run_judge_child", _Counting())
    path = tmp_path / "ensemble.xyz"
    path.write_text(_ensemble(ETHANOL, 18, seed=18, repeat_every=6))
    assert cli.main(["weddell", "judge", str(path), "--smiles", SMILES_ETHANOL,
                     "--cache-dir", str(tmp_path / "cache")]) == 0
    out, err = capsys.readouterr()
    assert "18/18" in err and len(out.strip().splitlines()) >= 18
    assert (tmp_path / "cache" / "weddell_readings.sqlite").is_file()
