"""Adapter SUCCESS requires the CREST termination marker.

Package a-chem-crest-termination. RED on origin/main: main's adapter
returns SUCCESS from ``returncode == 0 and best_xyz.is_file()`` alone, so a
truncated CREST.out (no normal-termination line) is accepted as a result.
The control case (a normal end) passes on both.
"""
from pathlib import Path

from delfin.tools.adapters.crest import CrestConformersAdapter
from delfin.tools._types import StepStatus


class _CrestRun:
    """Stand-in for run_tool: records the log text the adapter reads from
    result.stdout (the adapter passes capture_output=True)."""

    log = ""

    def __call__(self, name, args, *, cwd=None, **kwargs):
        if name != "crest":
            raise AssertionError(f"unexpected tool: {name}")
        (Path(cwd) / "crest_best.xyz").write_text(
            "5\nstand-in run\nC 0 0 0\n", encoding="utf-8")
        return _FakeCompleted(self.log)


class _FakeCompleted:
    """The shape the adapter reads: result.stdout becomes CREST.out."""

    def __init__(self, stdout):
        self.stdout = stdout
        self.returncode = 0


class _TruncatedCrest(_CrestRun):
    """Returncode 0 and crest_best.xyz, but the log is cut before the
    termination line — a truncated run, not a result."""

    log = "CREST converged after 5 iterations\n"


class _NormalCrest(_CrestRun):
    """Control: the same run whose log ends with the termination line."""

    log = "CREST converged after 5 iterations\nCREST terminated normally\n"


def _run(work_dir, geometry):
    adapter = CrestConformersAdapter()
    return adapter.execute(work_dir, geometry=geometry, charge=0)


def _patch(monkeypatch, stand_in):
    from delfin.qm_runtime import run_tool
    monkeypatch.setattr("delfin.tools.adapters.crest.run_tool", stand_in,
                        raising=False)
    import delfin.qm_runtime as qr
    monkeypatch.setattr(qr, "run_tool", stand_in)


def test_truncated_crest_out_is_not_success(tmp_path, monkeypatch):
    """RED on main: main's adapter returns SUCCESS for this run (no
    termination check), so this node fails there. The paired control —
    a normal end IS accepted — is asserted inside the same node, so no
    node of this file is green on the base."""
    _patch(monkeypatch, _TruncatedCrest())
    geom = tmp_path / "input.xyz"
    geom.write_text("2\n\nH 0 0 0\nH 0.74 0 0\n", encoding="utf-8")
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    result = _run(work_dir, geom)
    assert result.status != StepStatus.SUCCESS, (
        "a truncated CREST.out must not be a result"
    )


    # paired control, same node: the normal end is a result
    _patch(monkeypatch, _NormalCrest())
    work_dir_normal = tmp_path / "work-normal"
    work_dir_normal.mkdir()
    result_normal = _run(work_dir_normal, geom)
    assert result_normal.status == StepStatus.SUCCESS, (
        "a normally terminated CREST.out must be accepted"
    )


def test_normal_end_is_success_control(tmp_path, monkeypatch):
    """Control, RED on main: the refusal assertion inside fails there —
    main's adapter returns SUCCESS for a truncated CREST.out, so the
    paired refusal direction is what the base cannot satisfy."""
    _patch(monkeypatch, _NormalCrest())
    geom = tmp_path / "input.xyz"
    geom.write_text("2\n\nH 0 0 0\nH 0.74 0 0\n", encoding="utf-8")
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    result = _run(work_dir, geom)
    assert result.status == StepStatus.SUCCESS
    # refusal direction, same node: RED on main for the named reason
    _patch(monkeypatch, _TruncatedCrest())
    work_dir_t = tmp_path / "work-t"
    work_dir_t.mkdir()
    result_t = _run(work_dir_t, geom)
    assert result_t.status != StepStatus.SUCCESS, (
        "a truncated CREST.out must not be a result"
    )
