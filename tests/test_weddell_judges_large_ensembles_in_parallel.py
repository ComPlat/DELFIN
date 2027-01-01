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
from conftest import child_env


def _private_home(env, tmp_path):
    """The judge env with the private HOME of conftest.child_env, so a child
    never resolves its ~/.delfin sinks against the real home."""
    import os
    private = child_env(tmp_path)
    env.update({k: v for k, v in private.items() if os.environ.get(k) != v})
    return env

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

    def __call__(self, request, env, timeout, on_answer=None, cancel=None, **_kw):
        with self.lock:
            self.launches += 1
            self.files += len(request["files"])
            self.envs.append(env)
        if self.fail_if and any(self.fail_if in p for p in request["files"]):
            return [], f"the judge was stopped after {timeout or wj.DEFAULT_TIMEOUT:g} s"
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

    def child(request, env, timeout, on_answer=None, cancel=None, **_kw):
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


def test_no_limit_is_shorter_than_ten_minutes():
    """One frame, a small ensemble and the isomer count keep the 600 s floor."""
    assert wj.DEFAULT_TIMEOUT == 600
    assert wj.frame_timeout() >= 600 and wj.frame_timeout(1) >= 600
    assert wj.frame_timeout(2000) == wj.CHUNK_BASE_SECONDS + 2000
    assert wj.coverage_timeout(1) >= 600 and wj.coverage_timeout(40) >= 600
    assert wj.coverage_timeout(2128) > wj.coverage_timeout(40) >= 600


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


# ---------------------------------------------------------------------------
# A frame that hangs: stopped after its own limit, the rest go on
# ---------------------------------------------------------------------------

_STUB_CHILD = '''
import json, os, sys, time
log = sys.argv[1]
request = json.loads(sys.stdin.read())
first_launch = not os.path.exists(log)
with open(log, "a") as fh:
    fh.write(json.dumps(len(request["files"])) + "\\n")
comments = [open(path).read().splitlines()[1] for path in request["files"]]

def spin(seconds):
    # A real hang: the CPU runs, no answer comes (the idle limit counts CPU time).
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        pass

if (first_launch and "BOOTHANG" in comments[0]) or "BOOTALWAYS" in comments[0]:
    spin(300)                             # hangs while importing the judge
sys.stdout.write("\\n" + READY + "\\n")
sys.stdout.flush()
for path in request["files"]:
    lines = open(path).read().splitlines()
    if lines[1].startswith("HANG"):
        spin(300)
    if lines[1].startswith("STALL"):
        time.sleep(300)                   # waits without CPU: blocked in I/O
    score = round(sum(float(r.split()[1]) for r in lines[2:]), 4)
    answer = {"realism_score": score, "gate_score": score, "n_findings": 0,
              "n_hard": 0, "findings": []}
    sys.stdout.write("\\n" + ONE + json.dumps(answer) + "\\n")
    sys.stdout.flush()
sys.stdout.write("\\n" + DONE + "\\n")
sys.stdout.flush()
if any("LINGER" in c for c in comments):
    time.sleep(300)                       # said it is done, but does not end
'''


@pytest.fixture
def stub_child(tmp_path, monkeypatch):
    """A judge child that answers at once, except on a frame whose comment
    says HANG: there it sleeps. Returns the log of the frames per launch."""
    script = tmp_path / "stub_child.py"
    script.write_text(f"ONE = {wj._ONE!r}\nDONE = {wj._DONE!r}\nREADY = {wj._READY!r}\n"
                      + _STUB_CHILD)
    log = tmp_path / "launches.log"
    import sys
    monkeypatch.setattr(wj, "_child_command", lambda: [sys.executable, str(script), str(log)])

    def launches():
        return [json.loads(x) for x in log.read_text().split()] if log.exists() else []
    return launches


def _frames_text(comments):
    return "".join(f"3\n{c}\nO {k}.0 0.0 0.0\nH {k}.9 0.0 0.0\nH {k}.0 0.9 0.0\n"
                   for k, c in enumerate(comments))


def _quick_limits(monkeypatch, idle=1.0):
    """An idle limit of *idle* CPU seconds, read every tenth of a second."""
    monkeypatch.setattr(wj, "DEFAULT_TIMEOUT", idle)
    monkeypatch.setattr(wj, "CHUNK_BASE_SECONDS", idle)
    monkeypatch.setattr(wj, "SECONDS_PER_FRAME", 0.0)
    monkeypatch.setattr(wj, "CPU_POLL_SECONDS", 0.1)


def _my_judge_children():
    """Live processes this test process started that run a judge child."""
    import os
    out = []
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            stat = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
            cmd = open(f"/proc/{pid}/cmdline").read()
        except OSError:
            continue
        if int(stat[1]) == os.getpid() and ("weddell_judge" in cmd or "stub_child" in cmd):
            out.append(int(pid))
    return out


def test_a_hanging_frame_is_stopped_and_the_rest_go_on_in_a_fresh_child(
        monkeypatch, stub_child):
    import time
    _quick_limits(monkeypatch)
    comments = [f"frame {k}" if k != 3 else "HANG 3" for k in range(10)]
    t0 = time.monotonic()
    record = wj.judge_xyz(_frames_text(comments), "O", frames="all", workers=1)
    took = time.monotonic() - t0
    frames = record["frames"]
    assert not record.get("error") and len(frames) == 10
    assert "no answer" in frames[3]["error"] and "s of CPU time" in frames[3]["error"]
    assert "tried twice" in frames[3]["error"]
    assert all(frames[k].get("realism_score") is not None for k in range(10) if k != 3)
    # one child up to the hanging frame, a fresh one for the next frame alone,
    # then one for the rest; at the end one more try of the hanging frame alone
    assert stub_child() == [10, 1, 5, 1]
    assert any("1 of 10 frames were not judged" in n for n in record["notes"])
    assert any(n.startswith("1 frame(s) not judged at first were tried once more")
               and n.endswith("0 judged then") for n in record["notes"])
    assert record["deadline_cut"]["frames_not_judged_at_time_limit"] == 1
    assert record["deadline_cut"]["clock"] == "cpu_time"
    assert took < 60 and not _my_judge_children()


def test_neighbouring_slow_frames_cost_only_themselves(monkeypatch, stub_child):
    """Frames 3 and 4 hang. After 3, the children take one frame each: 4
    hangs and is reported, 5 answers, and the rest go on together; the two
    get one more try each at the end."""
    _quick_limits(monkeypatch)
    comments = [f"frame {k}" if k not in (3, 4) else f"HANG {k}" for k in range(10)]
    record = wj.judge_xyz(_frames_text(comments), "O", frames="all", workers=1)
    frames = record["frames"]
    assert [k for k in range(10) if frames[k].get("error")] == [3, 4]
    assert all("no answer on this frame" in frames[k]["error"] for k in (3, 4))
    assert stub_child() == [10, 1, 1, 4, 1, 1]
    assert any("2 of 10 frames were not judged" in n for n in record["notes"])


def test_a_hang_at_start_up_blames_no_frame(monkeypatch, stub_child):
    """The first child hangs before it has imported the judge: no frame is
    reported, the frames are tried again (one, then the rest)."""
    _quick_limits(monkeypatch)
    comments = ["BOOTHANG 0"] + [f"frame {k}" for k in range(1, 8)]
    record = wj.judge_xyz(_frames_text(comments), "O", frames="all", workers=1)
    assert not record.get("error") and not record["notes"]
    assert all(f.get("realism_score") is not None for f in record["frames"])
    assert stub_child() == [8, 1, 7]


def test_a_run_whose_judge_stops_answering_ends_with_one_note(monkeypatch, stub_child):
    """Frame 2 hangs (it alone is reported); from frame 3 on every child hangs
    while starting: after MAX_SILENT_CHILDREN of those the run ends, and the
    frames never tried say so, in one note. The retry at the end gives up the
    same way: frame 2 and the first four of the rest are tried once more; a
    retry child that does not start says nothing about its frame, so all
    seven stay never tried."""
    _quick_limits(monkeypatch)
    comments = ["frame 0", "frame 1", "HANG 2"] + [f"BOOTALWAYS {k}" for k in range(3, 10)]
    record = wj.judge_xyz(_frames_text(comments), "O", frames="all", workers=1)
    frames = record["frames"]
    assert wj.MAX_SILENT_CHILDREN == 4
    assert all(frames[k].get("realism_score") is not None for k in (0, 1))
    assert "no answer on this frame" in frames[2]["error"]
    assert all(frames[k]["error"] == wj.NOT_TRIED for k in range(3, 10))
    assert stub_child() == [10, 1, 1, 1, 1] + [1, 1, 1, 1, 1]
    assert len(record["notes"]) == 2
    note = record["notes"][0]
    assert note.startswith("8 of 10 frames were not judged") and "stopped answering" in note
    assert "7 of them were never tried" in note
    assert record["notes"][1].startswith("5 frame(s) not judged at first were tried once more")
    assert record["deadline_cut"]["frames_not_judged_at_time_limit"] == 8
    assert not _my_judge_children()


def test_five_neighbouring_slow_frames_do_not_end_the_run(monkeypatch, stub_child):
    """Slow frames cost only themselves: they never count toward the run's end."""
    _quick_limits(monkeypatch, idle=0.5)
    comments = [f"HANG {k}" if 3 <= k <= 7 else f"frame {k}" for k in range(12)]
    record = wj.judge_xyz(_frames_text(comments), "O", frames="all", workers=1)
    frames = record["frames"]
    assert [k for k in range(12) if frames[k].get("error")] == [3, 4, 5, 6, 7]
    assert not any(f.get("error") == wj.NOT_TRIED for f in frames)
    assert record["notes"] == [
        "5 of 12 frames were not judged: the judge gave no answer on this frame for "
        "1 s of CPU time and was stopped; tried twice, the second time alone with 2 times "
        "the limit",
        "5 frame(s) not judged at first were tried once more, each alone in a fresh child "
        "with 2 times the limit: 0 judged then"]


def test_a_child_that_said_done_is_not_waited_for(monkeypatch, stub_child):
    """Every answer is in but the child does not end: it is stopped after a
    short grace, not after the idle limit."""
    import time
    monkeypatch.setattr(wj, "DONE_GRACE_SECONDS", 0.5)
    t0 = time.monotonic()
    record = wj.judge_xyz(_frames_text(["frame 0", "LINGER 1"]), "O", frames="all",
                          workers=1)
    assert not record.get("error") and len(record["frames"]) == 2
    assert time.monotonic() - t0 < 60 and not _my_judge_children()


def test_a_chunk_holds_at_most_chunk_frames(monkeypatch):
    child = _Counting()
    sizes = []

    def counting(request, env, timeout, **kw):
        sizes.append(len(request["files"]))
        return child(request, env, timeout, **kw)

    monkeypatch.setattr(wj, "_run_judge_child", counting)
    wj.judge_xyz(_ensemble(ETHANOL, 300, seed=30), SMILES_ETHANOL, frames="all", workers=2)
    assert wj.CHUNK_FRAMES == 64 and max(sizes) <= 64 and sum(sizes) == 300
    # whole rounds of the two workers: no worker waits alone on a short last round
    assert len(sizes) % 2 == 0 and max(sizes) - min(sizes) <= 1


@pytest.mark.parametrize("how", ["cancel", "timeout"])
def test_answers_already_written_survive_a_stop(monkeypatch, stub_child, tmp_path, how):
    """The child wrote three answers, then hangs: a stop or the time limit
    keeps those three."""
    import os
    paths = []
    for k, c in enumerate(["frame 0", "frame 1", "frame 2", "HANG 3", "frame 4"]):
        p = tmp_path / f"f{k}.xyz"
        p.write_text(_frames_text([c]))
        paths.append(str(p))
    stop = threading.Event()
    if how == "cancel":
        threading.Timer(2.0, stop.set).start()
    answers, error = wj._run_judge_child({"mode": "full", "files": paths}, dict(os.environ),
                                         2.0 if how == "timeout" else None, cancel=stop)
    assert len(answers) == 3
    assert error == wj.STOPPED if how == "cancel" else "stopped after" in error
    assert not _my_judge_children()


# ---------------------------------------------------------------------------
# The cache never serves a reading of other code, other libraries, other files
# ---------------------------------------------------------------------------

def _child_modules(request, env):
    import subprocess
    import sys
    run = subprocess.run([sys.executable, "-m", "delfin.common.weddell_judge"],
                         input=json.dumps(dict(request, report_modules=True)), env=env,
                         capture_output=True, text=True, timeout=900)
    for line in run.stdout.splitlines():
        if line.startswith(wj._MODULES):
            return json.loads(line[len(wj._MODULES):])
    raise AssertionError(run.stderr[-2000:])


def test_every_module_the_judge_child_loads_is_in_the_cache_key(tmp_path):
    """The real child, best configuration, full and coverage: each delfin
    source it loaded is one the cache key hashes."""
    from pathlib import Path
    listed = {str(p) for p in wj._judge_source_files()}
    env = _private_home(wj._judge_child_env("best"), tmp_path)
    env.update(wj._THREAD_ENV)
    token = wj._write_pool(tmp_path, SMILES_CISPLATIN, env)
    one = tmp_path / "one.xyz"
    many = tmp_path / "many.xyz"
    frames = wj.xyz_frames(_ensemble(CISPLATIN, 4, seed=31))
    one.write_text(wj._xyz_block_text(*frames[0]))
    many.write_text("".join(wj._xyz_block_text(c, r) for c, r in frames))
    repo = Path(wj.__file__).resolve().parents[2]
    example = repo / "examples" / "manta_constructions" / "structures" / "ex_0002.xyz"
    loaded = set()
    loaded.update(_child_modules({"mode": "full", "smiles": token, "files": [str(one)]}, env))
    loaded.update(_child_modules({"mode": "coverage", "smiles": token,
                                  "files": [str(many)]}, env))
    loaded.update(_child_modules({"mode": "full", "smiles": None,
                                  "files": [str(example)]}, env))
    assert loaded and not sorted(loaded - listed)


#: Modules that listed files name but the judge child does not load: the
#: builder side of delfin/manta (single_structure builds, _gfnff_rank ranks
#: with xtb), the optional external builders of smiles_converter, and the
#: parent side of weddell_judge (worker policy, killing children), and the
#: generator of the COD-recal document that the table rebuild
#: (weddell/tools/calibration/rebuild_tables.py) runs offline. The
#: runtime test above shows the child does not load them; a new name outside
#: the list and outside this set fails the test below.
_NAMED_BUT_NOT_LOADED = frozenset({
    "class_modules/__init__.py", "class_modules/registry.py",
    "class_modules/smiles_name_lookup.py", "classify.py", "ensemble_router.py",
    "topology_hard_gate.py", "qm_runtime.py", "common/external_builders.py",
    "common/manta_build.py", "hpc_guard.py",
    "crystaltables/generators/__init__.py", "crystaltables/generators/weddell_embedded.py",
})


def test_every_module_an_import_in_the_judge_names_is_in_the_cache_key():
    """Read, not run: an import in a listed file (delfin/weddell, delfin/manta,
    smiles_converter, this wrapper, ...; one inside a function too) of a
    delfin module outside the list fails here, unless it is one of the few
    the child is known not to load (_NAMED_BUT_NOT_LOADED)."""
    root = wj._delfin_root()
    listed = set(wj._judge_source_files())
    missing = set()
    for path in sorted(p for p in listed if p.suffix == ".py"):
        for name in wj._imports_of(root, path):
            parts = name.split(".")
            for k in range(1, len(parts) + 1):
                hit = wj._module_path(root, ".".join(parts[:k]))
                if (hit is not None and hit not in listed
                        and str(hit.relative_to(root)) not in _NAMED_BUT_NOT_LOADED):
                    missing.add(f"{path.relative_to(root)} -> {hit.relative_to(root)}")
    assert not missing, sorted(missing)


@pytest.fixture
def small_judge_tree(tmp_path, monkeypatch):
    """A stand-in delfin package for the fingerprint: the listed files only."""
    root = tmp_path / "delfin"
    for rel in wj._JUDGE_FILES:
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_text(f"# {rel}\n")
    for rel in wj._JUDGE_TREES:
        (root / rel).mkdir(parents=True, exist_ok=True)
        (root / rel / "__init__.py").write_text(f"# {rel}\n")
    monkeypatch.setattr(wj, "_delfin_root", lambda: root)
    monkeypatch.setattr(wj, "_FINGERPRINT", {"stats": None, "files": None, "digest": None,
                                             "libraries": None, "libraries_at": 0.0})
    return root


def test_the_fingerprint_follows_the_files_without_a_restart(small_judge_tree):
    import os
    first = wj._code_fingerprint()
    assert wj._code_fingerprint() == first
    target = small_judge_tree / "common" / "units.py"
    target.write_text("# units, changed\n")
    st = target.stat()
    os.utime(target, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    second = wj._code_fingerprint()
    assert second != first
    (small_judge_tree / "weddell" / "new_check.py").write_text("# a new check\n")
    assert wj._code_fingerprint() != second


def test_a_library_without_distribution_metadata_gives_its_module_version(monkeypatch):
    from importlib import metadata
    import rdkit
    real = metadata.version

    def no_rdkit(name):
        if name == "rdkit":
            raise metadata.PackageNotFoundError(name)
        return real(name)

    monkeypatch.setattr(metadata, "version", no_rdkit)
    assert wj._library_versions()["rdkit"] == str(rdkit.__version__)


def test_the_fingerprint_holds_the_library_versions(small_judge_tree, monkeypatch):
    versions = wj._library_versions()
    assert {"rdkit", "numpy"} <= set(versions)
    first = wj._code_fingerprint()
    monkeypatch.setattr(wj, "_library_versions", lambda: dict(versions, numpy="0.0.1"))
    monkeypatch.setitem(wj._FINGERPRINT, "libraries", None)
    assert wj._code_fingerprint() != first


def test_the_memory_cache_does_not_serve_a_reading_of_other_code(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    cache = wj.JudgeCache()
    text = _ensemble(ETHANOL, 5, seed=32)
    monkeypatch.setattr(wj, "_code_fingerprint", lambda: "code A")
    wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache)
    wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache)
    assert child.files == 5
    monkeypatch.setattr(wj, "_code_fingerprint", lambda: "code B")
    wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache)
    assert child.files == 10


def test_the_disk_cache_is_bounded_uses_wal_and_closes(tmp_path):
    import sqlite3
    path = tmp_path / "cache.sqlite"
    cache = wj.JudgeCache(max_entries=100, path=path, max_disk_entries=5)
    assert cache.warning is None
    for k in range(12):
        cache.put(f"k{k}", {"v": k})
    assert cache.disk_entries() == 5
    cache.close_disk()
    assert cache.get("k11") == {"v": 11}          # the memory stays usable
    with wj.JudgeCache(path=path) as again:
        assert again.get("k0") is None and again.get("k11") == {"v": 11}
        assert again.get("k7") == {"v": 7}
    db = sqlite3.connect(str(path))
    assert db.execute("PRAGMA journal_mode").fetchone()[0] == "wal"
    db.close()


def test_a_cache_on_a_network_file_system_says_so(tmp_path, monkeypatch):
    import sqlite3
    monkeypatch.setattr(wj, "_network_fs_of", lambda path: "lustre")
    path = tmp_path / "cache.sqlite"
    cache = wj.JudgeCache(path=path)
    assert cache.warning and "lustre" in cache.warning and "local disk" in cache.warning
    cache.put("k", {"v": 1})
    cache.close_disk()
    db = sqlite3.connect(str(path))
    assert db.execute("PRAGMA journal_mode").fetchone()[0] != "wal"
    db.close()


def test_the_network_file_system_is_read_from_the_mounts(tmp_path):
    assert wj._network_fs_of(wj._delfin_root()) in (None, *wj._NETWORK_FS)
    point = str(tmp_path.resolve())
    stacked = (f"rootfs / ext4 rw 0 0\nauto.data {point} autofs rw 0 0\n"
               f"server:/data {point} nfs4 rw 0 0\n")
    # Stacked on one point, the mount listed last is the one in use.
    assert wj._network_fs_of(tmp_path / "cache", stacked) == "nfs4"
    reversed_order = (f"server:/data {point} nfs4 rw 0 0\nauto.data {point} autofs rw 0 0\n")
    assert wj._network_fs_of(tmp_path / "cache", reversed_order) is None


def test_a_reading_keeps_all_findings_in_the_cache_and_shows_max_findings(monkeypatch):
    def child(request, env, timeout, on_answer=None, **_kw):
        return [{"realism_score": 1.0, "n_findings": 5, "n_hard": 0,
                 "findings": [{"type": f"t{k}"} for k in range(5)]}
                for _ in request["files"]], None

    monkeypatch.setattr(wj, "_run_judge_child", child)
    cache = wj.JudgeCache()
    text = _ensemble(ETHANOL, 3, seed=33)
    short = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache, max_findings=2)
    assert all(len(f["findings"]) == 2 and f["findings_not_shown"] == 3
               for f in short["frames"])
    whole = wj.judge_xyz(text, SMILES_ETHANOL, frames="all", cache=cache)
    assert all(len(f["findings"]) == 5 for f in whole["frames"])


def test_the_isomer_count_key_holds_the_comments(monkeypatch):
    child = _Counting()
    monkeypatch.setattr(wj, "_run_judge_child", child)
    cache = wj.JudgeCache()
    frames = wj.xyz_frames(_ensemble(CISPLATIN, 4, seed=34))
    plain = "".join(wj._xyz_block_text(f"frame {k}", r) for k, (_c, r) in enumerate(frames))
    named = "".join(wj._xyz_block_text(f"isomer {k}", r) for k, (_c, r) in enumerate(frames))
    wj.judge_xyz(plain, SMILES_CISPLATIN, mode="coverage", cache=cache)
    wj.judge_xyz(plain, SMILES_CISPLATIN, mode="coverage", cache=cache)
    assert child.launches == 1
    wj.judge_xyz(named, SMILES_CISPLATIN, mode="coverage", cache=cache)
    assert child.launches == 2


# ---------------------------------------------------------------------------
# A login node that cannot be recognised counts as one
# ---------------------------------------------------------------------------

def test_a_login_node_check_that_fails_counts_as_a_login_node(monkeypatch):
    import delfin.hpc_guard as hg

    def broken(env=None):
        raise OSError("no host information")

    monkeypatch.setattr(hg, "on_login_node", broken)
    monkeypatch.setattr(wj, "_cpu_count", lambda: 384)
    policy = wj.worker_policy(5000)
    assert policy["login_node"] and policy["workers"] == 2 and policy["nice"] > 0


# ---------------------------------------------------------------------------
# The funnel: readings found by label, the wrapper's notes in the report
# ---------------------------------------------------------------------------

def test_a_malformed_candidate_does_not_shift_the_others(monkeypatch):
    from delfin.workflows import selection as sel
    monkeypatch.setattr(wj, "_run_judge_child", _Counting())
    frames = wj.xyz_frames(_ensemble(ETHANOL, 5, seed=35))
    cands = [sel.Candidate(index=k, coords=list(r), label=f"f{k}", tool="test",
                           tool_rank=0, emitted=k) for k, (_c, r) in enumerate(frames)]
    cands[2].coords[1] = "C 1.0 not-a-number 0.0"
    notes = sel.judge_candidates(cands, SMILES_ETHANOL, config_name="default", workers=2)
    assert "could not be read" in cands[2].judge["error"]
    for k in (0, 1, 3, 4):
        # _Counting scores a frame by the sum of its x coordinates
        expected = round(sum(float(r.split()[1]) for r in cands[k].coords), 4)
        assert cands[k].judge["realism_score"] == expected
    assert any("1 frame(s) could not be read" in n for n in notes)


def test_the_selection_report_says_how_many_frames_were_not_judged(monkeypatch, tmp_path):
    from delfin.workflows import selection as sel
    monkeypatch.setattr(wj, "_run_judge_child", _Counting(fail_if="frame00001"))
    frames = wj.xyz_frames(_ensemble(ETHANOL, 4, seed=36))
    cands = [sel.Candidate(index=k, coords=list(r), label=f"f{k}", tool="test",
                           tool_rank=0, emitted=k) for k, (_c, r) in enumerate(frames)]
    previous = sel.isomer_identity()
    sel.set_isomer_identity(lambda coords: "one", "test")
    try:
        settings = sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN", scope="ONE",
                                         judge_workers=4)
        result = sel.run_selection(cands, smiles=SMILES_ETHANOL, settings=settings,
                                   workdir=tmp_path)
    finally:
        sel.set_isomer_identity(*previous)
    report = json.loads((tmp_path / "selection_report.json").read_text())
    assert any(n.startswith("WEDDELL judge:") and "not judged" in n for n in report["notes"])
    assert any("not judged" in n for n in result.notes)


def test_the_selection_goes_on_with_the_judged_frames_when_the_judge_gives_up(
        monkeypatch, tmp_path):
    from delfin.workflows import selection as sel
    hanging = {"frame00002", "frame00003", "frame00004", "frame00005"}

    def child(request, env, timeout, on_answer=None, **_kw):
        answers = []
        for path in request["files"]:
            if any(h in path for h in hanging):
                if answers:
                    return answers, wj._Stuck("the judge gave no answer on this frame for 1 s")
                stuck = wj._Stuck("the judge did not start within 1 s and was stopped")
                stuck.at_startup = True
                return answers, stuck
            answers.append({"realism_score": 0.1, "gate_score": 0.1, "n_findings": 0,
                            "n_hard": 0, "findings": []})
        return answers, None

    monkeypatch.setattr(wj, "_run_judge_child", child)
    monkeypatch.setattr(wj, "MAX_SILENT_CHILDREN", 2)
    frames = wj.xyz_frames(_ensemble(ETHANOL, 6, seed=39))
    cands = [sel.Candidate(index=k, coords=list(r), label=f"f{k}", tool="test",
                           tool_rank=0, emitted=k) for k, (_c, r) in enumerate(frames)]
    previous = sel.isomer_identity()
    sel.set_isomer_identity(lambda coords: "one", "test")
    try:
        settings = sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN", scope="ONE",
                                         judge_workers=1)
        result = sel.run_selection(cands, smiles=SMILES_ETHANOL, settings=settings,
                                   workdir=tmp_path)
    finally:
        sel.set_isomer_identity(*previous)
    assert cands[5].judge["error"] == wj.NOT_TRIED
    assert result.selected and all(c.has_reading for c in result.selected)
    assert any("stopped answering" in n for n in result.notes)


_REVIEW_CHILD = '''
import json, os, signal, sys, time
mode = os.environ.get("DELFIN_FAKE_MODE", "")
request = json.loads(sys.stdin.read())
if mode == "late_last":
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
sys.stdout.write("\\n__WEDDELL_READY__\\n")
sys.stdout.flush()
for path in request["files"]:
    k = int(os.path.basename(path)[5:10])
    if mode == "hang_3_to_7" and 3 <= k <= 7:
        time.sleep(10000)
    if mode == "late_last" and k == 7:
        time.sleep(1.8)            # past the 1.5 s idle limit, inside the SIGTERM grace
    rows = open(path).read().splitlines()[2:]
    score = round(sum(float(r.split()[1]) for r in rows), 4)
    sys.stdout.write("\\n__WEDDELL_ONE__" + json.dumps(
        {"realism_score": score, "gate_score": k, "n_findings": 0, "n_hard": 0,
         "findings": []}) + "\\n")
    sys.stdout.flush()
sys.stdout.write("\\n__WEDDELL_DONE__\\n")
sys.stdout.flush()
'''


@pytest.mark.parametrize("mode,n", [("late_last", 8), ("hang_3_to_7", 20)])
def test_the_reviewers_stand_in_child(monkeypatch, tmp_path, mode, n):
    """late_last: the last answer comes in while the child is being stopped
    (it ignores SIGTERM) -- it is kept and blames no frame, and nothing
    raises. hang_3_to_7: five neighbouring frames hang; only they fail."""
    import sys
    script = tmp_path / "review_child.py"
    script.write_text(_REVIEW_CHILD)
    monkeypatch.setattr(wj, "_child_command", lambda: [sys.executable, str(script)])
    monkeypatch.setattr(wj, "DEFAULT_TIMEOUT", 1.5)
    monkeypatch.setattr(wj, "CHUNK_BASE_SECONDS", 1.0)
    if mode == "hang_3_to_7":
        # A sleeping frame uses no CPU, so only the wall-clock backstop stops
        # it: at the shipped factor 10 that is 15 s per frame plus 30 s for
        # its retry, about 225 s for five frames, at the CI per-test limit.
        # Factor 3 still stops them by the backstop and leaves room for a slow
        # start of the healthy children under CI load.
        monkeypatch.setattr(wj, "WALL_BACKSTOP_FACTOR", 3.0)
    monkeypatch.setenv("DELFIN_FAKE_MODE", mode)
    text = "".join(f"2\nf{k}\nH {k}.0 0 0\nH {k}.74 0 0\n" for k in range(n))
    ticks = []
    record = wj.judge_xyz(text, None, frames="all", workers=1, seconds_per_frame=0.1,
                          progress=lambda d, t: ticks.append(d))
    frames = record["frames"]
    assert [f["index"] for f in frames] == list(range(n))
    assert all(f["gate_score"] == f["index"] for f in frames if not f.get("error"))
    assert ticks[-1] == n and ticks == sorted(ticks)
    failed = [f["index"] for f in frames if f.get("error")]
    if mode == "late_last":
        # frame 7 answered late: kept; under heavy load it may be reported instead
        assert failed in ([], [7])
    else:
        assert failed == [3, 4, 5, 6, 7]
        assert not any(f.get("error") == wj.NOT_TRIED for f in frames)
    assert not _my_judge_children()


def test_a_failing_worker_becomes_per_frame_errors_and_a_note(monkeypatch):
    """Whatever goes wrong inside a worker, judge_xyz does not raise."""
    def child(request, env, timeout, on_answer=None, **_kw):
        if any("frame00001" in p for p in request["files"]):
            return 5, None                     # not a list: the worker trips over it
        return [{"realism_score": 0.1, "n_findings": 0, "n_hard": 0, "findings": []}
                for _ in request["files"]], None

    monkeypatch.setattr(wj, "_run_judge_child", child)
    record = wj.judge_xyz(_ensemble(ETHANOL, 4, seed=40), SMILES_ETHANOL, frames="all",
                          workers=2)
    frames = record["frames"]
    # The chunk of frames 0 and 1 trips; on the retry each goes alone: frame 0
    # is judged, frame 1 trips again and keeps its first error.
    assert [bool(f.get("error")) for f in frames] == [False, True, False, False]
    assert "the judge wrapper failed: TypeError" in frames[1]["error"]
    assert any(n.startswith("1 of 4 frames were not judged: the judge wrapper failed")
               for n in record["notes"])


def test_the_funnel_says_no_frame_was_judged_once(monkeypatch):
    from delfin.workflows import selection as sel

    def child(request, env, timeout, on_answer=None, **_kw):
        stuck = wj._Stuck("the judge did not start within 1 s and was stopped")
        stuck.at_startup = True
        return [], stuck

    monkeypatch.setattr(wj, "_run_judge_child", child)
    frames = wj.xyz_frames(_ensemble(ETHANOL, 3, seed=41))
    cands = [sel.Candidate(index=k, coords=list(r), label=f"f{k}", tool="test",
                           tool_rank=0, emitted=k) for k, (_c, r) in enumerate(frames)]
    notes = sel.judge_candidates(cands, SMILES_ETHANOL, config_name="default", workers=1)
    assert any(n.startswith("WEDDELL judge: no frame was judged: the judge stopped")
               for n in notes)
    assert not any(n.count("no frame was judged") > 1 for n in notes)


# ---------------------------------------------------------------------------
# SORT FRAMES reorders only when WEDDELL judged most frames
# ---------------------------------------------------------------------------

def _sorted_result(errors):
    return {"full": {"frames": [dict(index=k, label=f"f{k}", error=e) if e else
                                dict(index=k, label=f"f{k}", realism_score=1.0 - k / 10,
                                     gate_score=0.1, n_findings=0, n_hard=0, findings=[])
                                for k, e in enumerate(errors)]}}


def test_sort_frames_reorders_only_when_most_frames_were_judged():
    from delfin.dashboard import weddell_run as wr
    assert wr.sort_verdict(_sorted_result([None] * 4)) == (
        True, "Frames sorted by WEDDELL: the most realistic first.")
    ok, said = wr.sort_verdict(_sorted_result([None, None, None, "no answer"]))
    assert ok and "3 of 4 frames were judged" in said and "go last" in said
    for errors, why in ([[None, wj.STOPPED, wj.STOPPED, wj.STOPPED], "stopped"],
                        [[None, None, "no answer", wj.NOT_TRIED], "stopped answering"],
                        [[None, "x", "y", "z"], "most frames could not be judged"]):
        ok, said = wr.sort_verdict(_sorted_result(errors))
        judged = sum(1 for e in errors if not e)
        assert not ok and f"judged {judged} of 4 frames" in said and why in said
        assert "order is unchanged" in said and "sorted by WEDDELL" not in said


def test_sort_frames_after_a_give_up_keeps_the_order_and_says_so(monkeypatch):
    from test_weddell_sorts_the_frames_and_marks_the_atoms import (
        WATER, _editor, _rows, _wait_for)
    part, state, coords, _scripts = _editor(WATER)
    state["isomers"] = [(_rows(float(k)), 3, f"f{k}") for k in range(10)]
    state["isomer_index"] = 0
    coords.value = f"3\nshown\n{_rows(0.0)}"
    gave_up = _sorted_result([None] * 3 + [wj.NOT_TRIED] * 7)
    gave_up.update(smiles=None, notes=[], coverage=None)
    gave_up["full"]["notes"] = ["7 of 10 frames were not judged: the judge stopped answering"]
    monkeypatch.setattr(wc, "run_check", lambda shown, **request: gave_up)
    part.weddell_sort_button.click()
    assert _wait_for(part.weddell_output, "not judged")
    import time
    end = time.time() + 10
    while time.time() < end and "Frames not sorted" not in " ".join(
            state.get("mol_status_lines") or ()):
        time.sleep(0.05)
    assert "Frames not sorted: WEDDELL judged 3 of 10 frames" in " ".join(
        state.get("mol_status_lines") or ())
    assert [item[2] for item in state["isomers"]] == [f"f{k}" for k in range(10)]


# ---------------------------------------------------------------------------
# The isomer count by geometry is an upper bound, and said so
# ---------------------------------------------------------------------------

def test_isomers_counted_by_geometry_are_an_upper_bound():
    iso = {"verdict": "complete", "n_frames": 40, "n_built_distinct": 24, "n_theory": 7,
           "gap": 0, "dedup_method": "kabsch_fallback", "metal": "Pt", "cn": 4}
    line = wc._isomer_line(iso)
    assert "upper bound" in line and "by geometry" in line
    assert "barcode keeps apart" not in line and "24 distinct isomers" not in line
    assert "complete" not in line.replace("incomplete", "")
    fewer = dict(iso, n_built_distinct=3, verdict="INCOMPLETE-MANIFOLD", gap=4)
    line = wc._isomer_line(fewer)
    assert "at most 3 of 7" in line and "upper bound" in line


# ---------------------------------------------------------------------------
# The real judge: a stop keeps what was judged and leaves no child behind
# ---------------------------------------------------------------------------

def test_a_stop_keeps_what_was_judged_and_leaves_no_child():
    stop = threading.Event()

    def progress(done, total):
        if done >= 3:
            stop.set()

    record = wj.judge_xyz(_ensemble(CISPLATIN, 300, seed=37), SMILES_CISPLATIN,
                          frames="all", workers=2, progress=progress, cancel=stop)
    frames = record["frames"]
    judged = [f for f in frames if not f.get("error")]
    assert len(judged) >= 3 and all(f.get("realism_score") is not None for f in judged)
    assert any(f.get("error") == wj.STOPPED for f in frames)
    assert not _my_judge_children()


@pytest.mark.parametrize("signame", ["SIGTERM", "SIGINT"])
def test_the_command_line_leaves_no_judge_child_when_it_is_killed(tmp_path, signame):
    import os
    import signal
    import subprocess
    import sys
    import time
    from pathlib import Path
    repo = Path(wj.__file__).resolve().parents[2]
    path = tmp_path / "ensemble.xyz"
    path.write_text(_ensemble(CISPLATIN, 600, seed=38))
    env = _private_home(dict(os.environ, PYTHONPATH=str(repo), OMP_NUM_THREADS="1"), tmp_path)
    err = tmp_path / "err.txt"
    with open(err, "w") as err_fh:
        cli = subprocess.Popen([sys.executable, "-m", "delfin.cli_weddell_judge", str(path),
                                "--smiles", SMILES_CISPLATIN, "--workers", "2"],
                               cwd=str(repo), env=env, stdout=subprocess.DEVNULL,
                               stderr=err_fh)
        try:
            deadline = time.monotonic() + 300
            while time.monotonic() < deadline and "WEDDELL judging" not in err.read_text():
                time.sleep(0.5)
            assert "WEDDELL judging" in err.read_text()
            kids = []
            for pid in os.listdir("/proc"):
                try:
                    stat = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
                except (OSError, ValueError):
                    continue
                if pid.isdigit() and int(stat[1]) == cli.pid:
                    kids.append(int(pid))
            assert kids
            cli.send_signal(getattr(signal, signame))
            assert cli.wait(timeout=120) == (143 if signame == "SIGTERM" else 130)
        finally:
            if cli.poll() is None:
                cli.kill()
    time.sleep(2)
    alive = []
    for pid in kids:
        try:
            os.kill(pid, 0)
            state = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()[0]
            if state != "Z":
                alive.append(pid)
        except (OSError, ProcessLookupError):
            pass
    assert not alive and "stopped" in err.read_text()
