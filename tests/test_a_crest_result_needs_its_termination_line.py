"""A CREST result is accepted only after CREST's own termination line, and a
headerless xyz reaches the SOLVATOR input with every atom.

Red on the base for the reasons each test names:

* ``crest_terminated_normally`` did not exist; the recalc skip of
  ``run_crest_workflow``, the CREST adapter's SUCCESS and tadf_xtb's CREST
  recalc skip accepted a truncated or abnormally ended CREST.out.
* ``XTB_SOLVATOR`` dropped the first two lines of every xyz unconditionally
  (``lines[2:]``), so a headerless 3-atom file reached the SOLVATOR input
  with 1 atom.

Provenance of the marker text: no real CREST.out ships in this repository
(``find tests/fixtures -iname "*crest*"`` finds nothing) and the CREST
binary is not runnable in this cage, so the log bodies below are STATED,
reproducible constructions: the termination line is CREST's documented
end-of-run statement as named in the package brief, and the cut variant is
the same text truncated before that line (a stated edit, never presented as
a recorded program output). The real-run probe in scratch/PR.md names the
check that confirms the wording against a real CREST.out; if the real line
differs, ``run_evidence.CREST_TERMINATED_NORMALLY`` is a one-line change
and every caller routes through it.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin import tadf_xtb, xtb_crest
import delfin.agent.run_evidence as run_evidence_module

# The marker helper is new in this change; on the base it does not exist,
# and the tests that name its absence fail on their own assertion instead
# of at collection.
crest_terminated_normally = getattr(
    run_evidence_module, "crest_terminated_normally", None)
CREST_TERMINATED_NORMALLY = getattr(
    run_evidence_module, "CREST_TERMINATED_NORMALLY", None)
from delfin.tools._types import StepStatus
from delfin.tools.adapters.crest import CrestConformersAdapter

# ---------------------------------------------------------------------------
# The two CREST.out texts: terminated, and the same cut before the line.
# The cut is the stated edit "remove the last line".
# ---------------------------------------------------------------------------

_CREST_OUT_TERMINATED = (
    "  -------------------------------------------------------------------\n"
    " | CREST search for input.xyz                                         |\n"
    "  -------------------------------------------------------------------\n"
    "normal termination of xtb\n"          # xtb's own line: must NOT stand in
    "CREST terminated normally.\n"          # CREST's own line: the marker
)
_CREST_OUT_CUT = _CREST_OUT_TERMINATED.rsplit("CREST terminated normally.", 1)[0]
assert "CREST terminated normally." not in _CREST_OUT_CUT


# ---------------------------------------------------------------------------
# run_evidence.crest_terminated_normally itself
# ---------------------------------------------------------------------------

def test_a_complete_crest_log_is_terminated(tmp_path: Path):
    assert crest_terminated_normally is not None, (
        "run_evidence.crest_terminated_normally does not exist on this tree"
    )
    out = tmp_path / "CREST.out"
    out.write_text(_CREST_OUT_TERMINATED, encoding="utf-8")
    assert crest_terminated_normally(out) is True


def test_a_log_cut_before_the_termination_line_is_not_accepted(tmp_path: Path):
    """Red on the base: the function did not exist; on the base's callers a
    cut log was accepted as a finished result."""
    assert crest_terminated_normally is not None, (
        "run_evidence.crest_terminated_normally does not exist on this tree"
    )
    out = tmp_path / "CREST.out"
    out.write_text(_CREST_OUT_CUT, encoding="utf-8")
    assert crest_terminated_normally(out) is False


def test_an_xtb_line_alone_is_not_crest_termination(tmp_path: Path):
    """CREST runs xTB underneath, so its log carries xtb's termination lines
    too; a log with only those (e.g. killed after the last xtb step) must
    not count as a finished CREST search."""
    assert crest_terminated_normally is not None, (
        "run_evidence.crest_terminated_normally does not exist on this tree"
    )
    out = tmp_path / "CREST.out"
    out.write_text("normal termination of xtb\n", encoding="utf-8")
    assert crest_terminated_normally(out) is False


def test_a_missing_log_is_not_a_termination(tmp_path: Path):
    assert crest_terminated_normally is not None, (
        "run_evidence.crest_terminated_normally does not exist on this tree"
    )
    assert crest_terminated_normally(tmp_path / "nope.out") is False


def test_the_marker_is_matched_as_a_whole_line(tmp_path: Path):
    """A line that merely CONTAINS the phrase (embedded in other text) is
    not the termination statement; the whole-line rule is the point."""
    assert crest_terminated_normally is not None, (
        "run_evidence.crest_terminated_normally does not exist on this tree"
    )
    out = tmp_path / "CREST.out"
    out.write_text("someone wrote that CREST terminated normally. they lie\n",
                   encoding="utf-8")
    assert crest_terminated_normally(out) is False


# ---------------------------------------------------------------------------
# Caller 1: run_crest_workflow's recalc skip (product entry point)
# ---------------------------------------------------------------------------

_H2_WITH_HEADER = "2\nh2\nH 0 0 0\nH 0.74 0 0\n"


def _drive_run_crest_workflow(monkeypatch, tmp_path: Path, *, crest_out_text: str,
                              recalc: bool) -> dict:
    """Drive xtb_crest.run_crest_workflow with the CREST binary replaced by
    a stand-in that writes crest_best.xyz and the given CREST.out text;
    returns the record of what happened. With recalc=True the work dir is
    pre-populated as a finished stage would be: the previous run's
    crest_best.xyz and the given CREST.out log."""
    record: dict = {"crest_calls": 0}
    work = tmp_path / "CREST"
    work.mkdir()
    if recalc:
        (work / "crest_best.xyz").write_text(_H2_WITH_HEADER, encoding="utf-8")
        (work / "CREST.out").write_text(crest_out_text, encoding="utf-8")

    def _fake_run_tool(name, args, **kwargs):
        record["crest_calls"] += 1
        stdout = kwargs.get("stdout")
        if stdout is not None:
            stdout.write(crest_out_text)
        (Path(kwargs["cwd"]) / "crest_best.xyz").write_text(
            _H2_WITH_HEADER, encoding="utf-8")
        return None

    monkeypatch.setenv("DELFIN_RECALC", "1" if recalc else "0")
    monkeypatch.setattr(xtb_crest, "run_tool", _fake_run_tool)
    monkeypatch.setattr(xtb_crest, "find_tool_executable",
                        lambda tool: "/usr/bin/stand-in-crest")
    # The product path imports crest_terminated_normally from
    # delfin.agent.run_evidence; patch that module's attribute so the
    # caller sees it on the base (where it does not exist) and on the
    # branch (where the callers read it from there).
    import delfin.agent.run_evidence as run_evidence_module
    monkeypatch.setattr(run_evidence_module, "crest_terminated_normally",
                        crest_terminated_normally, raising=False)
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.txt"
    source.write_text(_H2_WITH_HEADER, encoding="utf-8")
    xtb_crest.run_crest_workflow(
        1, "water", 0, 1, "input.txt", crest_dir="CREST", config={})
    return record


def test_recalc_keeps_a_crest_result_whose_run_terminated(
        monkeypatch, tmp_path: Path):
    """Control (green on base and branch): the skip still fires for a
    complete log."""
    record = _drive_run_crest_workflow(
        monkeypatch, tmp_path, crest_out_text=_CREST_OUT_TERMINATED,
        recalc=True)
    assert record["crest_calls"] == 0


def test_recalc_refuses_a_crest_result_whose_log_was_cut(
        monkeypatch, tmp_path: Path):
    """Red on the base: the skip checked file existence only, so a truncated
    CREST.out was accepted and CREST was not rerun."""
    record = _drive_run_crest_workflow(
        monkeypatch, tmp_path, crest_out_text=_CREST_OUT_CUT, recalc=True)
    assert record["crest_calls"] == 1, (
        "a recalc skip kept a CREST result whose log lacks the "
        f"termination line: {record}"
    )


# ---------------------------------------------------------------------------
# Caller 2: the CREST adapter's SUCCESS
# ---------------------------------------------------------------------------

def _drive_adapter(monkeypatch, tmp_path: Path, *, crest_out_text: str,
                   returncode: int = 0) -> StepStatus:
    work_dir = tmp_path / "step"
    work_dir.mkdir()
    geometry = tmp_path / "input.xyz"
    geometry.write_text(_H2_WITH_HEADER, encoding="utf-8")

    # The adapter imports run_tool inside execute() from delfin.qm_runtime,
    # so the patch target is that module, not the adapter's namespace.
    def _fake_run_tool(name, args, **kwargs):
        (work_dir / "crest_best.xyz").write_text(_H2_WITH_HEADER,
                                                 encoding="utf-8")
        return subprocess.CompletedProcess(args=[], returncode=returncode,
                                           stdout=crest_out_text)

    import delfin.qm_runtime as qm_runtime
    monkeypatch.setattr(qm_runtime, "run_tool", _fake_run_tool)
    adapter = CrestConformersAdapter()
    result = adapter.execute(work_dir, geometry=geometry, charge=0, cores=1)
    return result.status


def test_adapter_accepts_a_terminated_crest_run(monkeypatch, tmp_path: Path):
    """Control (green on base and branch)."""
    assert _drive_adapter(monkeypatch, tmp_path,
                          crest_out_text=_CREST_OUT_TERMINATED) == \
        StepStatus.SUCCESS


def test_adapter_refuses_a_cut_crest_log(monkeypatch, tmp_path: Path):
    """Red on the base: SUCCESS came from returncode == 0 and
    crest_best.xyz alone, so a truncated log was accepted."""
    assert _drive_adapter(monkeypatch, tmp_path,
                          crest_out_text=_CREST_OUT_CUT) == \
        StepStatus.FAILED


# ---------------------------------------------------------------------------
# Caller 3: tadf_xtb's CREST stage recalc skip (product entry point run_cli)
# ---------------------------------------------------------------------------

def _install_tadf_stand_in(monkeypatch, tmp_path: Path, *, crest_out_text: str,
                           calls: list) -> None:
    from delfin.tadf_xtb import PreflightCheck

    def _fake_run_tool(name, args, *, cwd=None, env=None, check=False,
                       capture_output=False, text=True, stdout=None,
                       stderr=None, track_process=False):
        calls.append(name)
        cwd_path = Path(cwd) if cwd else Path(".")
        if name == "xtb" and "--opt" in args:
            (cwd_path / "xtb_opt.out").write_text(
                "normal termination of xtb\n", encoding="utf-8")
            (cwd_path / "xtbopt.xyz").write_text(_H2_WITH_HEADER,
                                                 encoding="utf-8")
        elif name == "crest":
            (cwd_path / "crest_best.xyz").write_text(_H2_WITH_HEADER,
                                                     encoding="utf-8")
            if stdout is not None:
                stdout.write(crest_out_text)
        elif name == "xtb4stda":
            (cwd_path / "wfn.xtb").write_text("stand-in wfn\n",
                                              encoding="utf-8")
            if stdout is not None:
                stdout.write(f"stand-in {name}\n")
        elif stdout is not None:
            stdout.write(f"stand-in {name}\n")
        return None

    monkeypatch.setattr(tadf_xtb, "run_tool", _fake_run_tool)
    monkeypatch.setattr(
        tadf_xtb, "_collect_preflight_checks",
        lambda **_kwargs: [PreflightCheck("stand-in", True, "test")])
    monkeypatch.delenv("DELFIN_RECALC", raising=False)
    monkeypatch.delenv("DELFIN_SMART_RECALC", raising=False)


def _run_tadf_cli(workdir: Path, source: Path, *extra: str) -> int:
    saved = os.environ.get("DELFIN_RECALC")
    try:
        return tadf_xtb.run_cli([
            "--xyz-file", str(source),
            "--label", "mol",
            "--workdir", str(workdir),
            "--pal", "1",
            "--maxcore", "500",
            "--crest",
            *extra,
        ])
    finally:
        if saved is None:
            os.environ.pop("DELFIN_RECALC", None)
        else:
            os.environ["DELFIN_RECALC"] = saved


def test_tadf_recalc_keeps_a_terminated_crest_stage(monkeypatch, tmp_path: Path):
    """Control (green on base and branch)."""
    calls: list = []
    _install_tadf_stand_in(monkeypatch, tmp_path,
                           crest_out_text=_CREST_OUT_TERMINATED, calls=calls)
    source = tmp_path / "h2.xyz"
    source.write_text(_H2_WITH_HEADER, encoding="utf-8")
    run_dir = tmp_path / "runs"
    assert _run_tadf_cli(run_dir, source) == 0
    calls.clear()
    assert _run_tadf_cli(run_dir, source, "--recalc") == 0
    assert "crest" not in calls, calls


def test_tadf_recalc_refuses_a_cut_crest_log(monkeypatch, tmp_path: Path):
    """Red on the base: the skip checked its stamp and crest_best.xyz only,
    so a stamped stage whose log was cut was kept. The structure the stage
    handed on is removed here: with it in place, the recalc keeps it (the
    guard tested in tests/test_one_crest_end_reader_reads_the_tail.py)."""
    calls: list = []
    _install_tadf_stand_in(monkeypatch, tmp_path,
                           crest_out_text=_CREST_OUT_CUT, calls=calls)
    source = tmp_path / "h2.xyz"
    source.write_text(_H2_WITH_HEADER, encoding="utf-8")
    run_dir = tmp_path / "runs"
    assert _run_tadf_cli(run_dir, source) == 0
    (run_dir / "mol" / "crest_best.xyz").unlink()
    calls.clear()
    assert _run_tadf_cli(run_dir, source, "--recalc") == 0
    assert "crest" in calls, (
        "the recalc skip kept a stamped CREST stage whose log was cut "
        f"before the termination line: {calls}"
    )


# ---------------------------------------------------------------------------
# Point B: the xyz header is stripped only when line 1 is an atom count
# ---------------------------------------------------------------------------

_HEADERLESS_3_ATOM = (
    "H 0.00000000000000  0.00000000000000  0.00000000000000\n"
    "H 0.00000000000000  0.00000000000000  0.74000000000000\n"
    "O 0.00000000000000  0.86000000000000 -0.24000000000000\n"
)
_WITH_HEADER_3_ATOM = "3\nwater\n" + _HEADERLESS_3_ATOM


def test_a_headerless_xyz_reaches_the_solvator_input_whole(
        monkeypatch, tmp_path: Path):
    """Red on the base: XTB_SOLVATOR wrote lines[2:] unconditionally, so a
    headerless 3-atom file reached the SOLVATOR input with 1 atom."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "lo.xyz"
    source.write_text(_HEADERLESS_3_ATOM, encoding="utf-8")

    def _stop_before_orca(*args, **kwargs):
        raise RuntimeError("stop before the QM run")

    monkeypatch.setattr(xtb_crest, "run_orca", _stop_before_orca)
    with pytest.raises(RuntimeError, match="stop before the QM run"):
        xtb_crest.XTB_SOLVATOR(
            "lo.xyz", 1, 0, "water", 0,
            {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000})

    solv_input = tmp_path / "XTB_SOLVATOR" / "XTB_SOLVATOR.inp"
    body = solv_input.read_text(encoding="utf-8")
    coord_lines = [line for line in body.splitlines()
                   if line.strip() and not line.startswith(("!", "%", "*"))]
    assert len(coord_lines) == 3, (
        f"a headerless 3-atom xyz reached the SOLVATOR input with "
        f"{len(coord_lines)} atoms: {coord_lines}"
    )


def test_a_headered_xyz_still_has_its_header_stripped(
        monkeypatch, tmp_path: Path):
    """Control (green on base and branch): the standard header is still
    dropped, so the SOLVATOR input holds exactly the 3 coordinate lines."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "with_header.xyz"
    source.write_text(_WITH_HEADER_3_ATOM, encoding="utf-8")

    def _stop_before_orca(*args, **kwargs):
        raise RuntimeError("stop before the QM run")

    monkeypatch.setattr(xtb_crest, "run_orca", _stop_before_orca)
    with pytest.raises(RuntimeError, match="stop before the QM run"):
        xtb_crest.XTB_SOLVATOR(
            "with_header.xyz", 1, 0, "water", 0,
            {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000})

    solv_input = tmp_path / "XTB_SOLVATOR" / "XTB_SOLVATOR.inp"
    body = solv_input.read_text(encoding="utf-8")
    # The two header lines are gone: no line equals the bare count or comment.
    lines = [line for line in body.splitlines() if line.strip()]
    assert "3" not in lines and "water" not in lines
    coord_lines = [line for line in lines
                   if not line.startswith(("!", "%", "*"))]
    assert len(coord_lines) == 3, coord_lines


def test_strip_xyz_header_helper_keeps_a_headerless_file(tmp_path: Path):
    """The shared helper gets the same guard (its other call sites write a
    count header themselves and are unaffected)."""
    src = tmp_path / "lo.xyz"
    dst = tmp_path / "copy.xyz"
    src.write_text(_HEADERLESS_3_ATOM, encoding="utf-8")
    xtb_crest._strip_xyz_header(src, dst)
    assert dst.read_text(encoding="utf-8") == _HEADERLESS_3_ATOM


def test_crest_marker_constant_is_the_documented_phrase():
    """The constant the whole package routes through names CREST's own
    end-of-run statement; the real-run probe checks it against a real
    CREST.out."""
    assert CREST_TERMINATED_NORMALLY == "CREST terminated normally."

def test_strip_xyz_header_guard_boundary_exact(tmp_path: Path):
    """The guard decides between strip and keep at three file shapes; a
    mutant that flips the comparison operator or the and/or boundary changes
    the output of at least one shape, so every operator swap is killed."""
    cases = {
        # exactly at the boundary (2 lines): stripped, result is empty
        "2_lines_digit": ("2\ncomment\n", ""),
        # one below the boundary (1 line): copied whole
        "1_line_digit": ("3", "3"),
        # above the boundary (4 lines): exactly 2 atoms remain
        "4_lines_digit": ("4\ncomment\nH 0 0 0\nO 1 1 1\n", "H 0 0 0\nO 1 1 1\n"),
        # headerless: the guard's else branch keeps every line
        "headerless": ("H 0 0 0\nO 1 1 1\nN 2 2 2\n",
                       "H 0 0 0\nO 1 1 1\nN 2 2 2\n"),
    }
    for name, (content, expected) in cases.items():
        src = tmp_path / f"{name}.xyz"
        dst = tmp_path / f"{name}.out.xyz"
        src.write_text(content, encoding="utf-8")
        xtb_crest._strip_xyz_header(src, dst)
        got = dst.read_text(encoding="utf-8")
        assert got == expected, f"{name}: wrote {got!r}, expected {expected!r}"
