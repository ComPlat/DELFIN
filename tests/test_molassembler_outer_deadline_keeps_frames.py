"""The Molassembler outer deadline keeps the frames the build finished.

Two losses, measured by the coordinator on real builds (6 of 6 cases): the
child anchors its own deadline only in ``_masm_all_shapes`` -- AFTER
``from_smiles_multiple`` parsed the SMILES, which took 81-1125 s -- so the
child overruns the outer limit, the parent kills it and the build returns
nothing; and the parent's TimeoutExpired branch returns ``[]`` even when
``partial.xyz`` holds the arrangements the build had finished.

No real long Molassembler build is started: the child's stand-in module
follows the fake-masm pattern of ``tests/test_molassembler_enumerates_through_ranking_feedback.py``
(molecule stand-in, ``_masm_one_shape`` monkeypatched), the parent's
subprocess stand-in the Popen stand-in of
``tests/test_molsimplify_ann_abort_falls_back.py``.
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path
from types import ModuleType

from delfin.common import external_builders as eb
from delfin.cluster_bench.tool_workers import smiles_tools as st

CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"


def _fake_masm_module(parse_seconds):
    """A scine_molassembler stand-in: the parse step sleeps, then returns one
    non-metal molecule (no centre -> one 'none' shape combination)."""
    fake = ModuleType("scine_molassembler")
    fake.io = ModuleType("scine_molassembler.io")
    fake.io.experimental = ModuleType("scine_molassembler.io.experimental")

    class _FakeGraph:
        V = 1

        def element_type(self, i):
            return "C"

    class _FakeMol:
        def __init__(self):
            self.graph = _FakeGraph()

    def from_smiles_multiple(smiles):
        time.sleep(parse_seconds)
        return [_FakeMol()]

    fake.io.experimental.from_smiles_multiple = from_smiles_multiple
    fake.shapes = ModuleType("scine_molassembler.shapes")
    fake.dg = ModuleType("scine_molassembler.dg")
    fake.shapes.Shape = type("Shape", (), {"__members__": {}})
    fake.shapes.size = lambda s: 1
    return fake


# -- (a) the child's deadline starts at process start, not after the parse ---

def test_run_molassembler_returns_inside_wall_after_a_slow_parse(tmp_path, monkeypatch):
    """A fake scine_molassembler whose parse step sleeps 2 s:
    run_molassembler with wall_s 3 returns within 3.5 s (today about 5 s: the
    deadline is anchored after the parse at smiles_tools.py:523, so the parse
    eats into the wall budget and the shape spends its whole share after it)."""
    monkeypatch.setitem(sys.modules, "scine_molassembler", _fake_masm_module(2))

    def fake_one_shape(_masm, _mol, _setting, prefix, _iso0, opts, out_path):
        # One finished frame (the progress file's first line plus one
        # result), then the shape hangs: the deadline must stop it.
        with open(out_path + ".jsonl", "w") as fh:
            fh.write(json.dumps({"isomers": 1, "capped": False, "n_states": 1,
                                 "loop_children": 0, "feedback_leaves": 0}) + "\n")
            fh.write(json.dumps({"frames": [{"label": "iso0-conf0",
                                             "symbols": ["H"],
                                             "coords": [[0.0, 0.0, 0.0]],
                                             "energy": None}],
                                             "n_dg_errors": 0}) + "\n")
        time.sleep(60)

    monkeypatch.setattr(st, "_masm_one_shape", fake_one_shape)

    t0 = time.time()
    frames, extra = st.run_molassembler(CISPLATIN, str(tmp_path),
                                        {"wall_s": 3.0, "deadline": t0 + 3.0})
    spent = time.time() - t0
    # The parse itself did run (2 s), and the ABSOLUTE deadline still bounds
    # the whole build: the shape's share is what remains of it, so the slow
    # parse does not push the build past the wall budget.
    assert spent >= 2.0
    assert spent < 3.5, f"overran: {spent:.2f} s"
    assert len(frames) == 1
    assert frames[0]["label"] == "iso0-conf0"

# -- (b) the parent's TimeoutExpired branch returns the finished frames ------

def test_build_frames_timeout_returns_the_finished_partial_frames(tmp_path, monkeypatch):
    """build_frames with timeout 35 and a child whose parse step takes 6 s:
    the TimeoutExpired branch reads partial.xyz the same way the existing
    partial-frames path does (st_read_xyz_frames) and returns the frames the
    build had finished, recorded as 'partial: deadline' in the builder report
    -- instead of 'did not finish' with no frames."""
    def fake_popen(cmd, **kwargs):
        req = json.loads(Path(cmd[-2]).read_text())
        # The child parsed (6 s), appended the frames it finished to the
        # partial.xyz the request names, and hung past the outer limit.
        partial = Path(req["options"]["partial_xyz"])
        partial.parent.mkdir(parents=True, exist_ok=True)
        partial.write_text(
            "1\nfake frame one E=na\nPt 0.0 0.0 0.0\n"
            "1\nfake frame two E=na\nCl 1.0 1.0 1.0\n")
        Path(cmd[-1]).write_text(json.dumps({"frames": [], "error": None}))

        class _FakeProc:
            returncode = 0
            pid = 999999

            def wait(self, timeout=None):
                # The child hangs past the outer limit: _wait_watching's loop
                # spins until its deadline passes, then the TimeoutExpired
                # re-raised here reaches build_frames' except branch.
                raise subprocess.TimeoutExpired("molassembler", timeout)

        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", fake_popen)
    monkeypatch.setattr(eb, "tool_python",
                        lambda tool, environ=None: "/fake/python")
    monkeypatch.setattr("delfin.common.constructor_inputs.input_for",
                        lambda tool, smiles, geometries=None:
                        {"smiles": smiles, "options": {}})
    # The fake child has no real process group, and the wait guard must not
    # read the real process table for the stand-in pid.
    import delfin.common.manta_build as manta_build
    from delfin import hpc_guard
    monkeypatch.setattr(manta_build, "kill_process_group", lambda proc: None)
    monkeypatch.setattr(hpc_guard, "is_stopped", lambda pid: False)

    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=35.0,
                                    workdir=str(tmp_path))
    assert frames, "the finished frames of partial.xyz were not returned"
    assert len(frames) == 2
    assert "partial: deadline" in (error or "")


def test_a_fast_build_is_byte_identical(tmp_path, monkeypatch):
    """A build that finishes in time is byte-identical to today: same frames,
    same order."""
    def fake_popen(cmd, **kwargs):
        req = json.loads(Path(cmd[-2]).read_text())
        Path(cmd[-1]).write_text(json.dumps({
            "frames": [{"label": "iso0-conf0", "symbols": ["Pt"],
                        "coords": [[0.0, 0.0, 0.0]], "energy": -1.0},
                       {"label": "iso1-conf0", "symbols": ["Pt"],
                        "coords": [[1.0, 1.0, 1.0]], "energy": None}],
            "error": None}))
        class _FakeProc:
            returncode = 0

            def wait(self, timeout=None):
                return 0

        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", fake_popen)
    monkeypatch.setattr(eb, "tool_python",
                        lambda tool, environ=None: "/fake/python")
    monkeypatch.setattr("delfin.common.constructor_inputs.input_for",
                        lambda tool, smiles, geometries=None:
                        {"smiles": smiles, "options": {}})

    frames, error = eb.build_frames("molassembler", CISPLATIN, timeout=600.0,
                                    workdir=str(tmp_path))
    assert error is None
    # Lowest energy first, a frame without an energy last -- the order the
    # builder already gives (external_builders.py:1452-1455), unchanged.
    assert [f[2] for f in frames] == [
                                "Molassembler iso0-conf0 (E = -1.0000 eV)",
                               "Molassembler iso1-conf0"]
