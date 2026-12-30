"""A loaded machine must not decide which frame WEDDELL picks.

26.12., real-run gate, ex_0004 (a Co(III) tris-chelate): during a 16-minute
stall of /home both heads under test started from a different MANTA2 frame
than main -- same label "OC-6-chelate-1-conf3", 1.83 A apart.  MANTA2 had
built the same 48 frames.  The WEDDELL judge had not judged them all: its
children waited out a frame's idle limit (600 s) on the wall clock, the
stall made the first two frames of each of the eight chunks run out of it,
and a frame without a reading ranked behind every clean one -- so pool
frame 2 won instead of frame 0, and Molassembler frames with hard findings
went past the hard gate.  Patching only the judge's clock (400 times faster
for the first 4 s) reproduced the slow runs' selection byte for byte.

What holds now:

* the idle limit counts the CPU time of the child's process tree: a child
  that only waits uses none, so a stall picks the same winner as a quiet
  machine (the 400x clock stall below);
* a real hang -- the CPU runs, no answer comes -- is still stopped by it;
* a child that uses no CPU at all is stopped by the wall-clock backstop
  (WALL_BACKSTOP_FACTOR times the limit), and the record says so;
* every frame not judged gets one more try at the end, alone in a fresh
  child with twice the limit;
* a frame a limit still leaves unjudged ranks after every judged frame
  (user decision 26.12.), and the selection report and start_info.json say
  the run was cut (``deadline_truncated``, ``deadline_cuts``) and which built
  frame won (``winner_frame``) -- keys an uncut run never carries;
* the crystal arrangement-key child counts CPU time the same way.
"""
import json
import time
import types

import pytest

from delfin.common import weddell_judge as wj
from delfin.crystaltables import ranking as rk
from delfin.workflows import constructor_funnel as cf
from delfin.workflows import selection as sel


@pytest.fixture(autouse=True)
def _not_a_login_node(monkeypatch):
    import delfin.hpc_guard as hg
    monkeypatch.setattr(hg, "on_login_node", lambda env=None: False)
    monkeypatch.delenv("DELFIN_WEDDELL_WORKERS", raising=False)


# A judge child that answers from its frames, steered by the candidate index
# in each frame's comment ("candidate K"): "stall" frames wait (no CPU) the
# first time a child starts on them, "spin" frames burn CPU without an
# answer, "sleep" frames wait for good, "hard" frames carry a hard finding,
# "crashonce" frames break the first child that reaches them.
_STUB = '''
import json, os, sys, time
plan = json.loads(sys.argv[1])
log = sys.argv[2]
request = json.loads(sys.stdin.read())
ks = [int(open(p).read().splitlines()[1].split()[-1]) for p in request["files"]]
seen = open(log).read().split() if os.path.exists(log) else []
with open(log, "a") as fh:
    fh.write(" ".join("f%d" % k for k in ks[:1]) + " " + " ".join("a%d" % k for k in ks) + "\\n")

def spin(seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        pass

sys.stdout.write("\\n" + READY + "\\n")
sys.stdout.flush()
for j, (k, path) in enumerate(zip(ks, request["files"])):
    if j == 0 and k in plan.get("stall", []) and ("f%d" % k) not in seen:
        time.sleep(plan.get("stall_s", 2.5))
    if k in plan.get("work", []):
        spin(plan.get("work_s", 0.6))     # honest work: CPU, then an answer
    if k in plan.get("spin", []):
        spin(300)
    if k in plan.get("sleep", []):
        time.sleep(300)
    if k in plan.get("crashonce", []) and ("a%d" % k) not in seen:
        sys.exit(3)
    rows = open(path).read().splitlines()[2:]
    score = round(sum(float(r.split()[1]) for r in rows), 4)
    hard = k in plan.get("hard", [])
    answer = {"realism_score": score, "gate_score": 1.0 if hard else 0.1,
              "n_findings": 1 if hard else 0, "n_hard": 1 if hard else 0,
              "findings": [{"type": "stub_hard", "hard": True}] if hard else []}
    sys.stdout.write("\\n" + ONE + json.dumps(answer) + "\\n")
    sys.stdout.flush()
sys.stdout.write("\\n" + DONE + "\\n")
sys.stdout.flush()
'''


@pytest.fixture
def stub_judge(tmp_path, monkeypatch):
    """Install the stub judge child with a behaviour plan; returns its launch log."""
    import sys
    script = tmp_path / "stub_judge_child.py"
    script.write_text(f"ONE = {wj._ONE!r}\nDONE = {wj._DONE!r}\nREADY = {wj._READY!r}\n"
                      + _STUB, encoding="utf-8")

    def use(plan, name="launches"):
        log = tmp_path / f"{name}.log"
        monkeypatch.setattr(wj, "_child_command",
                            lambda: [sys.executable, str(script), json.dumps(plan), str(log)])
        return log
    return use


def _water_rows(k):
    return [f"O {k}.0 0.0 0.0", f"H {k}.9 0.0 0.0", f"H {k}.0 0.9 0.0"]


# Twelve built frames like ex_0004's pool, in pool order: three MANTA2 frames
# under one label (0-2), three more of the same isomer (3-5), then six
# Molassembler frames of a second isomer (6-11).
_LABELS = (["MANTA2 OC-6-chelate-1-conf3"] * 3 + ["MANTA2 OC-6-chelate-2-conf3"] * 3
           + [f"Molassembler octahedron-iso0-conf{k}" for k in range(6)])


def _ex0004_like_pool():
    return [sel.Candidate(index=k, coords=_water_rows(k), label=_LABELS[k],
                          tool="manta2" if k < 6 else "molassembler",
                          tool_rank=0 if k < 6 else 1, emitted=k if k < 6 else k - 6)
            for k in range(12)]


def _run_the_selection(tmp_path, monkeypatch, name, *, keep_hard=False):
    iso = {tuple(_water_rows(k)): ("A" if k < 6 else "B") for k in range(12)}
    monkeypatch.setitem(sel._IDENTITY, "fn", lambda coords: iso[tuple(coords)])
    monkeypatch.setitem(sel._IDENTITY, "name", "test")
    settings = sel.SelectionSettings(mode="WEDDELL", ranking="CLEAN", top_k=10,
                                     conformers_per_isomer=2, keep_hard=keep_hard,
                                     judge_workers=2)
    result = sel.run_selection(_ex0004_like_pool(), smiles="O", settings=settings,
                               workdir=tmp_path / name, versions={})
    report = json.loads((tmp_path / name / "selection_report.json").read_text())
    return result, report, (tmp_path / name / "selected.xyz").read_bytes()


def _judge_clock_runs_fast(monkeypatch, factor=400.0, window=4.0):
    """The judge's clock runs *factor* times fast for the first *window* real
    seconds, then at normal speed: a stall of factor x window seconds as the
    judge's wall clock sees it (the reproduction of 26.12.: 400 x 4 s)."""
    real = time.monotonic
    t0 = [None]

    def fake():
        now = real()
        if t0[0] is None:
            t0[0] = now
        dt = now - t0[0]
        return t0[0] + (factor * dt if dt < window else factor * window + dt - window)

    shim = types.SimpleNamespace(**{k: getattr(time, k) for k in dir(time)
                                    if not k.startswith("__")})
    shim.monotonic = fake
    monkeypatch.setattr(wj, "time", shim)


# ---------------------------------------------------------------------------
# A stall that only waits: the same winner as on a quiet machine
# ---------------------------------------------------------------------------

def test_a_stall_picks_the_same_winner_as_a_quiet_machine(tmp_path, monkeypatch, stub_judge):
    """The 26.12. pattern: each chunk's first two frames stall when first
    offered (2.5 s of waiting, no CPU) while the judge's clock runs 400 times
    fast -- 1000 s per frame as the wall clock sees it, past the 600 s limit.
    The selection is the quiet run's, byte for byte: winner pool frame 0."""
    stub_judge({})
    quiet, _quiet_report, quiet_xyz = _run_the_selection(tmp_path, monkeypatch, "quiet")
    assert quiet.selected[0].index == 0
    stub_judge({"stall": [0, 1, 6, 7], "stall_s": 2.5}, name="stalled")
    _judge_clock_runs_fast(monkeypatch)
    loaded, loaded_report, loaded_xyz = _run_the_selection(tmp_path, monkeypatch, "loaded")
    assert [f["index"] for f in loaded_report["frames"] if "error" in f["judge"]] == []
    assert loaded.selected[0].index == 0
    assert loaded_xyz == quiet_xyz
    assert (tmp_path / "loaded" / "selection_report.json").read_bytes() == \
        (tmp_path / "quiet" / "selection_report.json").read_bytes()
    assert "deadline_truncated" not in loaded_report


# ---------------------------------------------------------------------------
# A real hang is still stopped; a child blocked for good by the backstop
# ---------------------------------------------------------------------------

def _quick_cpu_limits(monkeypatch, idle, backstop):
    monkeypatch.setattr(wj, "DEFAULT_TIMEOUT", idle)
    monkeypatch.setattr(wj, "CHUNK_BASE_SECONDS", idle)
    monkeypatch.setattr(wj, "SECONDS_PER_FRAME", 0.0)
    monkeypatch.setattr(sel, "JUDGE_SECONDS_PER_FRAME", 0.0)
    monkeypatch.setattr(wj, "CPU_POLL_SECONDS", 0.1, raising=False)
    monkeypatch.setattr(wj, "WALL_BACKSTOP_FACTOR", backstop, raising=False)


def _candidate_frames_text(n):
    return "".join(f"3\ncandidate {k}\n" + "\n".join(_water_rows(k)) + "\n" for k in range(n))


def test_a_real_cpu_hang_is_still_stopped(monkeypatch, stub_judge):
    """A child that burns CPU without an answer runs out of the limit in CPU
    time -- long before the (here 60 s) wall-clock backstop -- on the first
    try and on the retry; the frame is reported and the run says it was cut."""
    _quick_cpu_limits(monkeypatch, idle=1.0, backstop=60.0)
    stub_judge({"spin": [1]})
    t0 = time.monotonic()
    record = wj.judge_xyz(_candidate_frames_text(4), "O", frames="all", workers=1)
    took = time.monotonic() - t0
    frames = record["frames"]
    assert [f["index"] for f in frames if f.get("error")] == [1]
    assert "of CPU time" in frames[1]["error"] and "tried twice" in frames[1]["error"]
    assert took < 40
    cut = record["deadline_cut"]
    assert cut["frames_not_judged_at_time_limit"] == 1 and cut["clock"] == "cpu_time"
    assert cut["frames_stopped_by_wall_backstop"] == 0


def test_waiting_is_not_hanging_and_a_child_blocked_for_good_is_flagged(monkeypatch, stub_judge):
    """Frame 1 waits 1.5 s (no CPU) -- three times the 0.5 s limit -- and is
    judged. Frame 2 waits for good: the wall-clock backstop (4 x the limit)
    stops it, on both tries, and the record says it was the backstop."""
    _quick_cpu_limits(monkeypatch, idle=0.5, backstop=4.0)
    stub_judge({"stall": [1], "stall_s": 1.5, "sleep": [2]})
    record = wj.judge_xyz(_candidate_frames_text(4), "O", frames="all", workers=1)
    frames = record["frames"]
    assert frames[1].get("realism_score") is not None
    assert [f["index"] for f in frames if f.get("error")] == [2]
    assert "wall-clock backstop" in frames[2]["error"]
    assert any("wall-clock backstop stopped it" in n for n in record["notes"])
    assert record["deadline_cut"]["frames_stopped_by_wall_backstop"] == 1


def test_a_frame_that_failed_once_is_judged_on_the_retry(monkeypatch, stub_judge):
    """A child that broke on frame 2 the first time (the rest of its chunk,
    frames 2-4, went with it): the retry judges each of them, alone."""
    _quick_cpu_limits(monkeypatch, idle=1.0, backstop=10.0)
    log = stub_judge({"crashonce": [2]})
    record = wj.judge_xyz(_candidate_frames_text(5), "O", frames="all", workers=1)
    assert not any(f.get("error") for f in record["frames"])
    assert "deadline_cut" not in record
    assert any(n.startswith("3 frame(s) not judged at first") and n.endswith(": 3 judged then")
               for n in record["notes"])
    assert log.read_text().splitlines()[1:] == ["f2 a2", "f3 a3", "f4 a4"]


# ---------------------------------------------------------------------------
# Still unjudged after the retry: last, and the run says it was cut
# ---------------------------------------------------------------------------

def test_a_frame_still_unjudged_ranks_after_every_judged_frame(tmp_path, monkeypatch,
                                                               stub_judge):
    """Pool frame 0 hangs on both tries. It is kept, but goes after every
    judged frame -- after the hard one too (kept here) --, the winner is
    frame 1, and the report says the run was cut."""
    _quick_cpu_limits(monkeypatch, idle=1.0, backstop=60.0)
    stub_judge({"spin": [0], "hard": [3]})
    result, report, _xyz = _run_the_selection(tmp_path, monkeypatch, "cut", keep_hard=True)
    order = [f["index"] for f in report["frames"]]
    assert order[-1] == 0 and "error" in report["frames"][-1]["judge"]
    assert order.index(3) < order.index(0)
    assert result.selected[0].index == 1
    assert report["deadline_truncated"] is True
    (entry,) = report["deadline_cuts"]
    assert entry["stage"] == "judge" and entry["tool"] == "weddell"
    assert entry["frames_not_judged_at_time_limit"] == 1 and entry["frames_total"] == 12


def test_the_cut_line_names_the_clock_and_the_retry_limit():
    entry = {"stage": "judge", "tool": "weddell", "unit": "frames", "deadline_s": 600,
             "frames_judged": 94, "frames_not_judged_at_time_limit": 2, "frames_total": 96,
             "clock": "cpu_time", "retry_deadline_s": 1200, "wall_backstop_s": 6000,
             "frames_stopped_by_wall_backstop": 1}
    line = sel.deadline_cut_line(entry)
    assert "600 s CPU-time limit per frame, 1200 s on the one retry" in line
    assert "1 frame(s) by the 6000 s wall-clock backstop" in line
    assert "94 of 96 frames judged" in line and "ranks after every judged frame" in line
    entry.update(clock="wall", frames_stopped_by_wall_backstop=0)
    line = sel.deadline_cut_line(entry)
    assert "600 s wall-clock limit per frame" in line and "backstop" not in line


def _write_start_info_for(folder, winner, deadline_cuts):
    folder.mkdir()
    start = folder / "start.txt"
    start.write_text("\n".join(winner.coords) + "\n", encoding="utf-8")
    winner.judge, winner.isomer_key, winner.isomer_rank = {"n_hard": 0, "n_findings": 0}, "A", 1
    settings = {"selection": {"screen": "none", "optimise": "none", "refine_topk": 0,
                              "refine": None},
                "goat_topk": 0, "method": "XTB2"}
    cf._write_funnel_start_info("O", start, survivors=[(winner, None, None)],
                                isomer_rank=None, settings=settings, versions={},
                                deadline_cuts=deadline_cuts)
    return json.loads((folder / "start_info.json").read_text())


def test_start_info_names_the_cut_and_the_winning_frame_only_when_cut(tmp_path):
    entry = {"stage": "judge", "tool": "weddell", "unit": "frames",
             "frames_not_judged_at_time_limit": 2}
    cut = _write_start_info_for(tmp_path / "cut", _ex0004_like_pool()[2], [entry])
    assert cut["deadline_truncated"] is True and cut["deadline_cuts"] == [entry]
    frame = cut["winner_frame"]
    assert (frame["pool_index"], frame["tool"], frame["emitted"]) == (2, "manta2", 2)
    assert frame["label"] == "MANTA2 OC-6-chelate-1-conf3"
    assert len(frame["geometry_sha256_16"]) == 16
    # an uncut run carries none of the three keys
    uncut = _write_start_info_for(tmp_path / "uncut", _ex0004_like_pool()[2], [])
    assert not {"deadline_truncated", "deadline_cuts", "winner_frame"} & set(uncut)


# ---------------------------------------------------------------------------
# The clock itself: the whole process tree, reset at every answer
# ---------------------------------------------------------------------------

_SLEEPING_PARENT = '''
import subprocess, sys, time
spin = "import time\\nend = time.monotonic() + 20\\nwhile time.monotonic() < end:\\n    pass\\n"
child = subprocess.Popen([sys.executable, "-c", spin])
time.sleep(30)
'''


def test_the_cpu_clock_counts_a_spinning_grandchild_under_a_sleeping_child(tmp_path):
    """The judge child may start work of its own; that work is the child's
    CPU time too. Here the child sleeps and its own child spins."""
    import subprocess
    import sys
    from conftest import child_env
    from delfin.common.manta_build import kill_process_group, process_tree_cpu_seconds
    script = tmp_path / "sleeping_parent.py"
    script.write_text(_SLEEPING_PARENT, encoding="utf-8")
    proc = subprocess.Popen([sys.executable, str(script)], start_new_session=True,
                            env=child_env(tmp_path))
    try:
        time.sleep(3.0)
        own = process_tree_cpu_seconds(proc.pid)
        assert own is not None and own > 1.0, own
    finally:
        kill_process_group(proc)


def test_honest_work_over_several_frames_is_never_stopped(monkeypatch, stub_judge):
    """One child judges five frames at 0.6 s of CPU each -- 3 s together, three
    times the 1 s limit, each frame under it. The limit counts from the last
    answer, so nothing is stopped: one child, every frame judged, no note."""
    _quick_cpu_limits(monkeypatch, idle=1.0, backstop=60.0)
    log = stub_judge({"work": [0, 1, 2, 3, 4], "work_s": 0.6})
    record = wj.judge_xyz(_candidate_frames_text(5), "O", frames="all", workers=1)
    assert not any(f.get("error") for f in record["frames"])
    assert record["notes"] == [] and "deadline_cut" not in record
    assert len(log.read_text().splitlines()) == 1


def _judged(k, *, hard=False, judged=True):
    cand = sel.Candidate(index=k, coords=_water_rows(k), label=f"frame {k}", tool="manta2",
                         tool_rank=0, emitted=k)
    cand.judge = ({"n_hard": 1 if hard else 0, "n_findings": 1 if hard else 0,
                   "gate_score": 1.0 if hard else 0.1, "hard_types": ["stub_hard"] if hard else []}
                  if judged else {"error": "the judge gave no answer on this frame"})
    return cand


def test_the_hard_gate_never_lets_an_unchecked_frame_win(monkeypatch):
    """Every judged frame has a hard finding, one frame was not judged: dropping
    the hard ones would make the unchecked frame the winner. The gate keeps
    them all, as when every frame is hard: judged hard frames first."""
    cands = [_judged(0, judged=False), _judged(1, hard=True), _judged(2, hard=True)]
    ordered = sel.rank_candidates(cands, table=None, pattern=None)
    kept, drops, note = sel.hard_gate(ordered, keep_hard=False)
    assert [c.index for c in kept] == [1, 2, 0] and drops == []
    assert "rather than let an unchecked frame win" in note
    # unchanged: every frame hard -> all kept, the old note
    ordered = sel.rank_candidates([_judged(1, hard=True), _judged(2, hard=True)],
                                  table=None, pattern=None)
    kept, drops, note = sel.hard_gate(ordered, keep_hard=False)
    assert [c.index for c in kept] == [1, 2] and note.startswith("every frame has a hard")
    # unchanged: a judged clean frame -> the hard one dropped, the unjudged one last
    ordered = sel.rank_candidates([_judged(0, judged=False), _judged(1, hard=True),
                                   _judged(2)], table=None, pattern=None)
    kept, drops, _note = sel.hard_gate(ordered, keep_hard=False)
    assert [c.index for c in kept] == [2, 0] and [d["index"] for d in drops] == [1]
    # unchanged: nothing judged and nothing hard -> all kept, nothing dropped
    ordered = sel.rank_candidates([_judged(0, judged=False), _judged(1, judged=False)],
                                  table=None, pattern=None)
    kept, drops, note = sel.hard_gate(ordered, keep_hard=False)
    assert [c.index for c in kept] == [0, 1] and drops == [] and note.startswith("0 frame(s)")


# ---------------------------------------------------------------------------
# The crystal arrangement-key child counts CPU time too
# ---------------------------------------------------------------------------

_KEY_STUB = '''
import json, sys, time
mode = sys.argv[1]
request = json.loads(sys.stdin.read())
if mode == "wait":
    time.sleep(1.5)
elif mode == "spin":
    end = time.monotonic() + 300
    while time.monotonic() < end:
        pass
print(MARKER + json.dumps({"pattern": "P", "keys": ["k"] * len(request["frames"]),
                           "error": None}))
'''


@pytest.mark.parametrize("mode", ["wait", "spin"])
def test_the_key_child_waits_out_a_stall_but_not_a_hang(tmp_path, monkeypatch, mode):
    import sys
    script = tmp_path / "key_child.py"
    script.write_text(f"MARKER = {rk._KEY_MARKER!r}\n" + _KEY_STUB, encoding="utf-8")
    monkeypatch.setattr(rk, "_key_child_command", lambda: [sys.executable, str(script), mode],
                        raising=False)
    monkeypatch.setattr(wj, "CPU_POLL_SECONDS", 0.1, raising=False)
    t0 = time.monotonic()
    pattern, keys, error = rk._run_key_child("O", [_water_rows(0), _water_rows(1)], 0.5)
    if mode == "wait":
        assert (pattern, keys, error) == ("P", ["k", "k"], None)
    else:
        assert pattern is None and keys == [None, None] and "CPU time" in error
        assert time.monotonic() - t0 < 4.0   # the 5 s backstop did not do it
