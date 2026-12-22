"""A failed molSimplify child attempt is retried with -skipANN, with full bookkeeping.

In the real tool environment molSimplify's octahedral bond-length ANN does not
raise a Python exception: TensorFlow aborts the whole process, so the in-process
``try/except -skipANN`` retry could never engage and an octahedral build such as
[NH3][Co](Cl)(Cl)([NH3])([NH3])Cl failed, although ``-skipANN True`` alone builds
it fine.  Each startgen_pythonic attempt now runs in a fresh child
(:data:`delfin.common.external_builders._molsimplify_child`); when that child
dies by signal, exits non-zero -- with or without a (partial) xyz -- or writes
no structure or hangs past DEFAULT_TIMEOUT (terminated, then killed if still
alive, and reported as timed out), the geometry is retried once with
``-skipANN: True`` in a fresh child, and the parent keeps running; a geometry
that times out twice takes at most two timeouts.

Bookkeeping (``per_geometry``): every retry leaves a ``<geo>_ann`` record --
``ANN attempt timed out after N s``, ``ANN attempt aborted by signal N``,
``ANN attempt exited with code N`` or ``ANN attempt wrote no structure`` -- and
a failed retry is recorded as timed out, with its signal, or with its exit
code, plus, when the child left an exception in its rundir, the exception type
and its first 160 characters, the signal taking the place of the (negative)
exit code when the child died by signal.  A zero exit with its xyz stays a
success: one call, no -skipANN.

The child is monkeypatched for most tests (no real molSimplify, no absolute
host paths); the last two run the real ``_molsimplify_child`` -- one with a
target that kills itself with SIGABRT, so the real exitcode -> signal mapping
is exercised, one with a target that sleeps past a shrunken DEFAULT_TIMEOUT,
so the real timeout, terminate and kill path is.
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import time
from pathlib import Path

import pytest

from delfin.common import external_builders as eb

XYZ_BODY = (
    "3\n"
    "[Co(NH3)5]Cl frame\n"
    "Co 0.000 0.000 0.000\n"
    "N 1.930 0.000 0.000\n"
    "Cl 0.000 0.000 2.220\n"
)

PARTIAL_XYZ = "1\npartial frame\nCo 0.000 0.000 0.000\n"


def _fake_child_factory(calls):
    """A stand-in for _molsimplify_child: the first 'oct' attempt dies by
    SIGABRT, every other attempt (including the 'oct' retry with -skipANN)
    writes the expected xyz and exits 0."""

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        if call.get("-geometry") == "oct" and call.get("-skipANN") != "True":
            return (-6, 6, False)  # SIGABRT, as TensorFlow aborts the real child
        rundir = call["-rundir"]
        Path(rundir).mkdir(parents=True, exist_ok=True)
        (Path(rundir) / (call["-name"] + ".xyz")).write_text(XYZ_BODY)
        return (0, None, False)

    return fake_child


def test_an_aborted_ann_attempt_is_retried_with_skipann(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"}),
                                      ("tpr", {"-geometry": "tpr"})])
    monkeypatch.setattr(eb, "_molsimplify_child", _fake_child_factory(calls))

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    # 'oct': the aborted attempt and the successful retry, same rundir and name.
    oct_calls = [c for c in calls if c.get("-geometry") == "oct"]
    assert len(oct_calls) == 2
    assert oct_calls[0].get("-skipANN") is None
    assert oct_calls[1]["-skipANN"] == "True"
    assert oct_calls[0]["-rundir"] == oct_calls[1]["-rundir"]
    assert oct_calls[0]["-name"] == oct_calls[1]["-name"] == "delfin_oct"
    # 'tpr': the first attempt succeeded, so it is called exactly once, no retry.
    tpr_calls = [c for c in calls if c.get("-geometry") == "tpr"]
    assert len(tpr_calls) == 1
    assert tpr_calls[0].get("-skipANN") is None

    # The fallback is recorded, both geometries came back, one frame each.
    assert per_geo["oct"] == "ok"
    assert per_geo["tpr"] == "ok"
    assert per_geo["oct_ann"] == "ANN attempt aborted by signal 6"
    oct_frames = [f for f in frames if f["label"] == "oct"]
    assert len(oct_frames) == 1
    assert oct_frames[0]["symbols"] == ["Co", "N", "Cl"]
    assert [f["label"] for f in frames] == ["oct", "tpr"]


def test_a_nonzero_exit_with_a_partial_xyz_is_retried_and_not_used(
        monkeypatch, tmp_path):
    """A failed exit is a failed attempt even if a (partial) xyz is left
    behind -- the retry runs in a clean rundir and only its xyz is used."""
    calls = []

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        rundir = Path(call["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        if call.get("-geometry") == "oct" and call.get("-skipANN") != "True":
            (rundir / (call["-name"] + ".xyz")).write_text(PARTIAL_XYZ)
            return (1, None, False)
        (rundir / (call["-name"] + ".xyz")).write_text(XYZ_BODY)
        return (0, None, False)

    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    oct_calls = [c for c in calls if c.get("-geometry") == "oct"]
    assert len(oct_calls) == 2
    assert oct_calls[0].get("-skipANN") is None
    assert oct_calls[1]["-skipANN"] == "True"
    # The partial output was discarded with the rundir: one 'ok' geometry,
    # exactly one frame, the full structure of the clean retry.
    assert per_geo["oct"] == "ok"
    assert len(frames) == 1
    assert frames[0]["label"] == "oct"
    assert frames[0]["symbols"] == ["Co", "N", "Cl"]
    assert per_geo["oct_ann"] == "ANN attempt exited with code 1"


def test_a_failed_retry_is_recorded_with_its_exit_code_and_error(monkeypatch,
                                                                  tmp_path):
    """A retry that fails is not discarded -- per_geometry carries its exit
    code and, from the error JSON the child left behind, the exception type
    and message."""
    calls = []
    message = ("the ligand cannot be placed at the site and the whole build "
               "must be abandoned in favour of another geometry entirely, "
               "because every remaining placement fails")

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        if call.get("-geometry") == "oct" and call.get("-skipANN") != "True":
            return (-6, 6, False)  # first attempt: SIGABRT, no xyz
        rundir = Path(call["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        (rundir / "delfin_error.json").write_text(
            f'{{"type": "ValueError", "message": "{message}"}}')
        return (3, None, False)  # the -skipANN retry fails without a structure

    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    assert len(calls) == 2
    assert per_geo["oct_ann"] == "ANN attempt aborted by signal 6"
    assert per_geo["oct"] == (f"ValueError: {message} (exit code 3)")
    assert frames == []


@pytest.mark.parametrize("first,record", [
    ((-6, 6, False), "ANN attempt aborted by signal 6"),
    ((1, None, False), "ANN attempt exited with code 1"),
    ((0, None, False), "ANN attempt wrote no structure"),
])
def test_every_retry_kind_leaves_its_ann_record(monkeypatch, tmp_path,
                                                first, record):
    """Signal death, non-zero exit and missing xyz each leave their
    '<geo>_ann' record, and each is retried once with -skipANN."""
    calls = []

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        rundir = Path(call["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        if call.get("-skipANN") != "True":
            return first  # dies / exits non-zero / exits 0, no xyz in all three
        (rundir / (call["-name"] + ".xyz")).write_text(XYZ_BODY)
        return (0, None, False)

    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    assert per_geo["oct_ann"] == record
    assert per_geo["oct"] == "ok"
    oct_calls = [c for c in calls if c.get("-geometry") == "oct"]
    assert len(oct_calls) == 2
    assert oct_calls[1]["-skipANN"] == "True"
    assert len(frames) == 1


def _self_killer_target(inputs: dict) -> None:
    """Test target for a real _molsimplify_child run: kill the child itself
    with SIGABRT, as TensorFlow's Keras-2.2 abort does to the real one.

    Module level (not a closure): a spawn child resolves the pickled target
    by re-importing this module, so the killer must be importable there.
    """
    os.kill(os.getpid(), signal.SIGABRT)


def test_the_real_child_maps_a_sigabrt_death_to_signal_6(monkeypatch,
                                                         tmp_path):
    """No monkeypatch of _molsimplify_child: the real spawn child machinery
    runs a target that kills itself with SIGABRT, and the real
    (exit_code, signal) mapping yields (-6, 6)."""
    monkeypatch.setattr(eb, "_molsimplify_child_runner", _self_killer_target)

    code, sig, timed_out = eb._molsimplify_child({"-rundir": str(tmp_path) + "/"})
    assert code == -6
    assert sig == 6
    assert timed_out is False


def _sleeper_target(inputs: dict) -> None:
    """Test target for a real _molsimplify_child run: the attempt without
    -skipANN records its own pid and sleeps past DEFAULT_TIMEOUT (shrunken by
    its test), as a molSimplify child that hangs instead of aborting would;
    the -skipANN attempt writes the expected structure and exits 0, as the
    build does in reality once the ANN is skipped.

    Module level (not a closure): a spawn child resolves the pickled target
    by re-importing this module, so the sleeper must be importable there.
    """
    if inputs.get("-skipANN") != "True":
        # The rundir is deleted before the retry, so the pid is recorded in
        # the work dir, which survives.
        rundir = Path(inputs["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        (rundir.parent / "delfin_pid").write_text(str(os.getpid()))
        time.sleep(60)
    else:
        rundir = Path(inputs["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        (rundir / (inputs["-name"] + ".xyz")).write_text(XYZ_BODY)


def _hang_target(inputs: dict) -> None:
    """Test target for a real _molsimplify_child run: sleep past any join
    bound, with or without -skipANN, as a molSimplify child that hangs
    instead of aborting would; a hung attempt never writes its structure.

    Module level (not a closure): a spawn child resolves the pickled target
    by re-importing this module, so the sleeper must be importable there.
    """
    time.sleep(60)


def test_a_hanging_child_times_out_is_killed_and_is_retried(monkeypatch,
                                                            tmp_path):
    """The real spawn child runs a target that sleeps past a shrunken
    DEFAULT_TIMEOUT (set through the same module attribute the code reads):
    the attempt is reported as timed out, the child is no longer alive when
    the build returns, and the geometry is retried with -skipANN."""
    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 1.0)
    monkeypatch.setattr(eb, "_molsimplify_child_runner", _sleeper_target)
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])

    work = tmp_path / "work"
    t0 = time.monotonic()
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    elapsed = time.monotonic() - t0
    per_geo = extra["per_geometry"]

    # The hung attempt is recorded as timed out and the retried child wrote
    # the structure; both attempts bound by the same timeout, so the whole
    # build takes at most two timeouts plus the terminate/join grace.
    assert per_geo["oct_ann"] == "ANN attempt timed out after 1 s"
    assert per_geo["oct"] == "ok"
    assert len(frames) == 1
    assert frames[0]["label"] == "oct"
    assert elapsed < 2 * 1.0 + 12
    # The hung child (it said its own pid before sleeping) is no longer alive.
    pid = int((work / "delfin_pid").read_text().strip())
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        pass
    else:
        pytest.fail(f"the timed-out child {pid} is still alive")


def test_a_failed_retry_with_an_error_and_a_signal_records_the_signal(
        monkeypatch, tmp_path):
    """A retry that died by signal and, in its last breath, wrote the
    exception it was raising into delfin_error.json is recorded with the
    signal in place of the (negative) exit code: the exception is what the
    child tried to say, the signal is how it ended."""
    message = ("the ligand cannot be placed at the site and the whole build "
               "must be abandoned in favour of another geometry entirely, "
               "because every remaining placement fails")

    def fake_child(inputs):
        call = dict(inputs)
        if call.get("-geometry") == "oct" and call.get("-skipANN") != "True":
            return (-6, 6, False)  # first attempt: SIGABRT, no xyz
        rundir = Path(call["-rundir"])
        rundir.mkdir(parents=True, exist_ok=True)
        (rundir / "delfin_error.json").write_text(
            f'{{"type": "ValueError", "message": "{message}"}}')
        return (-6, 6, False)  # the -skipANN retry: same death, error left

    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    assert per_geo["oct_ann"] == "ANN attempt aborted by signal 6"
    assert per_geo["oct"] == f"ValueError: {message} (aborted by signal 6)"
    assert frames == []


def test_a_wall_budget_bounds_the_build_and_stops_later_geometries(
        monkeypatch, tmp_path):
    """A wall_s budget (as build_frames gives molSimplify one) is spent by the
    build as a whole, not per attempt: each hanging child attempt joins with
    the smaller of DEFAULT_TIMEOUT and what is left of the budget, so the
    build returns within the budget instead of two timeouts per geometry, and
    a geometry reached after the budget is spent is recorded as not started
    rather than attempted (the outer kill no longer fires mid-retry)."""
    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 1.5)
    monkeypatch.setattr(eb, "_molsimplify_child_runner", _hang_target)
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"}),
                                      ("sq", {"-geometry": "sq"})])

    work = tmp_path / "work"
    t0 = time.monotonic()
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {"wall_s": 2.5})
    elapsed = time.monotonic() - t0
    per_geo = extra["per_geometry"]

    # The first geometry gets its (budgeted) attempts and is timed out; the
    # second, reached after the budget ran out, is never attempted.
    # The ANN attempt's join bound is the per-attempt cap (1.5 s, the budget
    # was still full), so it is recorded with the cap and no budget note; the
    # retry's bound is whatever the budget had left (under 1.5 s), so it is
    # recorded with that (rounded) bound and named wall budget.
    assert per_geo["oct"] == "timed out after 1 s (wall budget)"
    assert per_geo["oct_ann"] == "ANN attempt timed out after 2 s"
    assert per_geo["sq"] == "not started: wall budget used"
    assert frames == []
    # Without the budget the same build would take up to two geometries x two
    # attempts x 1.5 s = 6 s; with the 2.5 s budget it stays within it (plus
    # the terminate/join grace).
    assert elapsed < 2.5 + 3.0


def test_without_a_wall_budget_every_geometry_gets_two_attempts(
        monkeypatch, tmp_path):
    """No wall_s in options -> the old behaviour holds: every geometry gets
    its full two attempts (ANN + -skipANN retry) even when both hang, and
    nothing is recorded as not started."""
    calls = []

    def fake_child(inputs):
        calls.append(dict(inputs))
        return (None, None, True)  # hangs, in every attempt

    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 5.0)
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"}),
                                      ("sq", {"-geometry": "sq"})])

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    for geo in ("oct", "sq"):
        geo_calls = [c for c in calls if c.get("-geometry") == geo]
        assert len(geo_calls) == 2  # the ANN attempt and its -skipANN retry
        assert geo_calls[1]["-skipANN"] == "True"
        assert per_geo[geo] == "timed out after 5 s"
    assert not any(v == "not started: wall budget used"
                   for v in per_geo.values())
    assert frames == []


@pytest.mark.parametrize("rcode,rsig,rerr,expected", [
    (3, 6, ("ValueError", "the site is occupied"),
     "ValueError: the site is occupied (aborted by signal 6)"),
    (3, 6, ("ValueError", ""),
     "ValueError (aborted by signal 6)"),
    (3, None, ("ValueError", "the site is occupied"),
     "ValueError: the site is occupied (exit code 3)"),
    (3, None, ("ValueError", ""),
     "ValueError (exit code 3)"),
    (3, 6, None, "aborted by signal 6"),
    (3, None, None, "exited with code 3"),
    (0, None, None, "no structure written"),
])
def test_every_failed_retry_arm_is_reachable(monkeypatch, tmp_path,
                                             rcode, rsig, rerr, expected):
    """Each way a -skipANN retry can fail leaves its own <geo> record, and the
    arms no longer shadow each other: an exception with an EMPTY message plus
    a signal is recorded as the type with the signal (no stray ': '), and an
    exception with a message plus an exit code is recorded with the message."""
    calls = []

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        if call.get("-skipANN") != "True":
            return (-6, 6, False)  # first attempt: SIGABRT, no xyz
        if rerr is not None:
            rundir = Path(call["-rundir"])
            rundir.mkdir(parents=True, exist_ok=True)
            (rundir / "delfin_error.json").write_text(json.dumps(
                {"type": rerr[0], "message": rerr[1]}))
        return (rcode, rsig, False)  # the -skipANN retry fails in this form

    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    assert per_geo["oct_ann"] == "ANN attempt aborted by signal 6"
    assert per_geo["oct"] == expected
    assert frames == []
    assert len(calls) == 2
    assert calls[1]["-skipANN"] == "True"


def test_a_timed_out_retry_is_recorded_as_timed_out(monkeypatch, tmp_path):
    """A retry that hangs past its join bound (the real spawn child, no wall
    budget so the full DEFAULT_TIMEOUT applies) is recorded as timed out, not
    as a bare no-structure or signal."""
    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 1.0)
    monkeypatch.setattr(eb, "_molsimplify_child_runner", _hang_target)
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {})
    per_geo = extra["per_geometry"]

    assert per_geo["oct_ann"] == "ANN attempt timed out after 1 s"
    assert per_geo["oct"] == "timed out after 1 s"
    assert frames == []


def test_a_timed_out_budget_attempt_records_the_budget_bound(monkeypatch, tmp_path):
    """A hung attempt whose join bound the wall budget set (it is smaller than
    the per-attempt cap) is recorded with that bound and named wall budget --
    the record says the time that was really spent, not int(DEFAULT_TIMEOUT)."""
    def fake_child(inputs, timeout=None):
        return (None, None, True)  # hangs, in every attempt

    monkeypatch.setattr(eb, "DEFAULT_TIMEOUT", 5.0)
    monkeypatch.setattr(eb, "_molsimplify_child", fake_child)
    monkeypatch.setattr(eb, "molsimplify_inputs",
                        lambda spec: [("oct", {"-geometry": "oct"})])

    work = tmp_path / "work"
    frames, extra = eb._run_molsimplify({"cn": 6}, str(work), {"wall_s": 2.0})
    per_geo = extra["per_geometry"]

    # The wall_s budget (2 s) is smaller than DEFAULT_TIMEOUT (5 s), so each
    # attempt's join bound is the budget, not the cap: the record names that
    # bound (whole seconds) and says the budget set it.
    assert per_geo["oct"] == "timed out after 2 s (wall budget)"
    assert per_geo["oct_ann"] == "ANN attempt timed out after 2 s (wall budget)"
    assert frames == []


def test_build_frames_gives_molsimplify_the_wall_budget(monkeypatch, tmp_path):
    """The outer build_frames route hands molSimplify the wall budget
    (max(30, timeout - 60)) in the request options it writes, so the build
    stays inside the interpreter limit.  The subprocess call is faked: it reads
    the request back and returns a clean result, so no tool is actually run."""
    timeout = 600.0
    captured = {}

    class _FakeProc:
        returncode = 0

        def wait(self, timeout=None):
            return 0

    def fake_popen(cmd, **kwargs):
        # cmd is [python, -m, delfin.common.external_builders, key, request, result]
        req = json.loads(Path(cmd[-2]).read_text())
        captured["options"] = req["options"]
        Path(cmd[-1]).write_text(json.dumps({"frames": [], "per_geometry": {}}))
        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", fake_popen)
    monkeypatch.setattr(eb, "tool_python", lambda tool, environ=None: "/fake/python")
    monkeypatch.setattr("delfin.common.constructor_inputs.input_for",
                        lambda tool, smiles, geometries=None:
                        {"smiles": smiles, "options": {}})

    frames, error = eb.build_frames("molsimplify", "[Co]", timeout=timeout,
                                    workdir=str(tmp_path))

    assert error is None
    assert frames == []
    # The wall budget build_frames gives molSimplify: max(30, timeout - 60).
    # If 'molsimplify' is dropped from the tuple, or 'wall_s' renamed, the key
    # is absent and this assertion fails.
    assert captured["options"]["wall_s"] == max(30.0, timeout - 60.0)
