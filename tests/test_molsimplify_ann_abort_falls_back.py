"""A molSimplify child killed by the Keras-2.2 ANN (SIGABRT) is retried with -skipANN.

In the real tool environment molSimplify's octahedral bond-length ANN does not
raise a Python exception: TensorFlow aborts the whole process, so the in-process
``try/except -skipANN`` retry could never engage and an octahedral build such as
[NH3][Co](Cl)(Cl)([NH3])([NH3])Cl failed, although ``-skipANN True`` alone builds
it fine.  Each startgen_pythonic attempt now runs in a fresh child
(:data:`delfin.common.external_builders._molsimplify_child`); when that child
dies by signal -- or exits without its xyz -- the geometry is retried once with
``-skipANN: True`` in a fresh child, and the parent keeps running.

The child is monkeypatched here (no real molSimplify, no absolute host
paths): the first attempt for the 'oct' geometry simulates death by
SIGABRT, and the retry writes the expected xyz.
"""

from __future__ import annotations

from pathlib import Path

from delfin.common import external_builders as eb

XYZ_BODY = (
    "3\n"
    "[Co(NH3)5]Cl frame\n"
    "Co 0.000 0.000 0.000\n"
    "N 1.930 0.000 0.000\n"
    "Cl 0.000 0.000 2.220\n"
)


def _fake_child_factory(calls):
    """A stand-in for _molsimplify_child: the first 'oct' attempt dies by
    SIGABRT, every other attempt (including the 'oct' retry with -skipANN)
    writes the expected xyz and exits 0."""

    def fake_child(inputs):
        call = dict(inputs)
        calls.append(call)
        if call.get("-geometry") == "oct" and call.get("-skipANN") != "True":
            return (-6, 6)  # SIGABRT, as TensorFlow aborts the real child
        rundir = call["-rundir"]
        Path(rundir).mkdir(parents=True, exist_ok=True)
        (Path(rundir) / (call["-name"] + ".xyz")).write_text(XYZ_BODY)
        return (0, None)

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
    assert "signal 6" in per_geo["oct_ann"]
    assert "ANN skipped" in per_geo["oct_ann"]
    oct_frames = [f for f in frames if f["label"] == "oct"]
    assert len(oct_frames) == 1
    assert oct_frames[0]["symbols"] == ["Co", "N", "Cl"]
    assert [f["label"] for f in frames] == ["oct", "tpr"]
