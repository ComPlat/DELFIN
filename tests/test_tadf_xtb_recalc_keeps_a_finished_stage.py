"""`delfin tadf_xtb --recalc` keeps a finished stage instead of computing it again.

The `--recalc` flag of `delfin tadf_xtb` is documented as "Recalc mode: keep
finished stages instead of computing them again." It called
`delfin.cli._enter_recalc_mode()`, which sets DELFIN_RECALC and patches
`run_orca`/`XTB`/`XTB_GOAT`/`run_crest_workflow`/`XTB_SOLVATOR` — functions
`delfin/tadf_xtb.py` does not call for its xTB / xtb4stda / stda stages. So
every finished stage was computed again under the flag.

The test drives the product entry point `tadf_xtb.run_cli` (what the
`delfin tadf_xtb` subcommand calls), with the QM executables replaced by a
stand-in that writes the output files a real run leaves. The xTB log it
writes is a trimmed copy of a real xTB 6.7.1 `--opt` run of H2 (xTB is
LGPL-3.0, its output may ship; LICENSE_GUARD.md rule family 2 notes exactly
that). The sTDA state tables are NOT written, because xtb4stda is not
available in this workspace; the stages are still reached and their skip
decision is what this test measures.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin import tadf_xtb
from delfin.tadf_xtb import PreflightCheck

# Trimmed copy of the real xTB 6.7.1 `xtb h2.xyz --opt --chrg 0 --uhf 0` log:
# the setup header line and the termination block, kept verbatim.
_REAL_XTB_OPT_EXCERPT = """\
          |                Calculation Setup                |
           -------------------------------------------------

          program call               : xtb h2.xyz --opt --chrg 0 --uhf 0
          coordinate file            : h2.xyz
          omp threads                :                     2
Note: The following floating-point exceptions are signalling: IEEE_DIVIDE_BY_ZERO IEEE_DENORMAL
normal termination of xtb
         :: total charge               0.000000000000 e     ::
         :::::::::::::::::::::::::::::::::::::::::::::::::::::


optimized geometry written to: xtbopt.xyz


           -------------------------------------------------
          | TOTAL ENERGY               -0.982686139534 Eh   |
          | GRADIENT NORM               0.000194791857 Eh/α |
          | HOMO-LUMO GAP              16.086335351238 eV   |
           -------------------------------------------------
"""

# The optimized geometry xTB 6.7.1 wrote for that run (xtbopt.xyz).
_REAL_XTB_OPT_XYZ = """\
2
 energy: -0.982686139534 gnorm: 0.000194791857 xtb: 6.7.1 (edcfbbe)
H           -0.01848467372883        0.00000000000000        0.00000000000000
H            0.75848467372883        0.00000000000000        0.00000000000000
"""

# Trimmed copy of the real xTB 6.7.1 `xtb h2.xyz --chrg 0 --uhf 0` single
# point log: the energy block and the termination lines, kept verbatim.
_REAL_XTB_SP_EXCERPT = """\
           -------------------------------------------------
          | TOTAL ENERGY               -0.981983694723 Eh   |
          | GRADIENT NORM               0.029902840595 Eh/α |
          | HOMO-LUMO GAP              17.886336076517 eV   |
           -------------------------------------------------

------------------------------------------------------------------------
 * finished run on 2026/12/27 at 19:37:49.592
------------------------------------------------------------------------
Note: The following floating-point exceptions are signalling: IEEE_DENORMAL
normal termination of xtb
"""

_INPUT_XYZ = "2\n\nH 0 0 0\nH 0.74 0 0\n"


class _StandInTools:
    """Stands in for xtb, xtb4stda, stda and crest; records every call."""

    def __init__(self):
        self.calls: list[tuple[str, tuple[str, ...]]] = []

    def run_tool(self, name, args, *, cwd=None, env=None, check=False,
                 capture_output=False, text=True, stdout=None, stderr=None,
                 track_process=False):
        self.calls.append((name, tuple(str(a) for a in args)))
        cwd_path = Path(cwd) if cwd else Path(".")
        if name == "xtb" and "--opt" in args:
            (cwd_path / "xtb_opt.out").write_text(_REAL_XTB_OPT_EXCERPT, encoding="utf-8")
            (cwd_path / "xtbopt.xyz").write_text(_REAL_XTB_OPT_XYZ, encoding="utf-8")
        elif name == "xtb":
            (cwd_path / "xtb_sp.out").write_text(_REAL_XTB_SP_EXCERPT, encoding="utf-8")
        elif name == "crest":
            (cwd_path / "crest_best.xyz").write_text(_REAL_XTB_OPT_XYZ, encoding="utf-8")
            if stdout is not None:
                # A finished CREST run ends with CREST's own termination
                # line (the marker run_evidence.crest_terminated_normally
                # matches); without it the recalc skip does not keep the
                # stage's own files. The wording is checked against a real
                # CREST 3.0.2 output in
                # tests/test_a_real_crest_output_carries_the_marker.py.
                stdout.write("stand-in crest\n")
                stdout.write("CREST terminated normally.\n")
        elif name == "xtb4stda":
            (cwd_path / "wfn.xtb").write_text("stand-in wfn\n", encoding="utf-8")
            if stdout is not None:
                stdout.write("stand-in xtb4stda\n")
        elif name in ("stda", "std2"):
            if stdout is not None:
                stdout.write("stand-in excited-state run\n")
        else:
            raise AssertionError(f"unexpected tool call: {name} {args}")
        return None


def _install(monkeypatch) -> _StandInTools:
    stand_in = _StandInTools()
    monkeypatch.setattr(tadf_xtb, "run_tool", stand_in.run_tool)
    monkeypatch.setattr(
        tadf_xtb, "_collect_preflight_checks",
        lambda **_kwargs: [PreflightCheck("stand-in", True, "test")],
    )
    monkeypatch.delenv("DELFIN_RECALC", raising=False)
    monkeypatch.delenv("DELFIN_SMART_RECALC", raising=False)
    return stand_in


def _run(workdir: Path, source: Path, *extra: str) -> int:
    import os

    saved = os.environ.get("DELFIN_RECALC")
    try:
        return tadf_xtb.run_cli([
            "--xyz-file", str(source),
            "--label", "mol",
            "--workdir", str(workdir),
            "--pal", "1",
            "--maxcore", "500",
            *extra,
        ])
    finally:
        # cli._enter_recalc_mode() sets DELFIN_RECALC directly (not through
        # monkeypatch); put the test's own environment back.
        if saved is None:
            os.environ.pop("DELFIN_RECALC", None)
        else:
            os.environ["DELFIN_RECALC"] = saved


@pytest.fixture
def workspace(tmp_path: Path, monkeypatch) -> tuple[Path, Path, _StandInTools]:
    source = tmp_path / "h2.xyz"
    source.write_text(_INPUT_XYZ, encoding="utf-8")
    return tmp_path / "runs", source, _install(monkeypatch)


def test_recalc_keeps_every_finished_stage(workspace):
    """Red on main: the second, --recalc run called every tool again."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    first_tools = [name for name, _ in tools.calls]
    assert first_tools.count("xtb") == 1 and "xtb4stda" in first_tools
    assert "stda" in first_tools

    tools.calls.clear()
    assert _run(run_dir, source, "--recalc") == 0

    assert tools.calls == [], (
        "`--recalc` on an unchanged finished run computed again: "
        f"{tools.calls}"
    )


def test_a_run_without_recalc_computes_every_stage_again(workspace):
    """Control (green on main and on the branch): no flag, no skip."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    tools.calls.clear()
    assert _run(run_dir, source) == 0
    assert [name for name, _ in tools.calls].count("xtb") == 1


def test_recalc_recomputes_a_stage_whose_input_changed(workspace):
    """Control: the skip is not blind — a changed geometry reruns the stage."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    source.write_text("2\n\nH 0 0 0\nH 0.90 0 0\n", encoding="utf-8")
    tools.calls.clear()
    assert _run(run_dir, source, "--recalc") == 0

    assert [name for name, _ in tools.calls].count("xtb") == 1, (
        "a recalc after the geometry changed must run the xTB stage again, "
        f"got {tools.calls}"
    )


def test_recalc_keeps_a_finished_single_point_stage(workspace):
    """`--t1-opt` reaches _run_xtb_singlepoint; its finished stage is kept too."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source, "--t1-opt") == 0
    assert [name for name, _ in tools.calls].count("xtb") >= 2, tools.calls

    tools.calls.clear()
    assert _run(run_dir, source, "--t1-opt", "--recalc") == 0

    assert tools.calls == [], (
        "`--recalc --t1-opt` recomputed finished stages: " f"{tools.calls}"
    )


def test_recalc_keeps_a_finished_crest_stage(workspace):
    """`--crest` reaches _run_crest; its finished stage is kept too."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source, "--crest") == 0
    assert "crest" in [name for name, _ in tools.calls], tools.calls

    tools.calls.clear()
    assert _run(run_dir, source, "--crest", "--recalc") == 0

    assert tools.calls == [], (
        "`--recalc --crest` recomputed finished stages: " f"{tools.calls}"
    )


def test_recalc_recomputes_a_crest_stage_with_a_truncated_log(workspace):
    """RED on main: the CREST stage skip accepted ``CREST.out`` on file
    existence alone, so a run cut before the normal-termination line was
    kept as a result. Here the log is cut and the structure the stage
    handed on is gone, so nothing later depends on a kept structure and
    the second run must compute the stage again."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source, "--crest") == 0
    # state the reproducible cut: drop the termination line from the
    # recorded CREST.out, leaving a truncated run
    recorded = Path(run_dir) / "mol" / "crest" / "CREST.out"
    log = recorded.read_text(encoding="utf-8")
    cut = log.replace("CREST terminated normally.\n", "")
    assert "CREST terminated normally" not in cut
    recorded.write_text(cut, encoding="utf-8")
    (Path(run_dir) / "mol" / "crest_best.xyz").unlink()

    tools.calls.clear()
    assert _run(run_dir, source, "--crest", "--recalc") == 0
    assert "crest" in [name for name, _ in tools.calls], (
        "a truncated CREST.out was kept on recalc — the stage must run "
        f"again, got {tools.calls}"
    )


def test_recalc_recomputes_when_the_recorded_log_is_gone(workspace):
    """A stamp whose log was removed is not a finished stage."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    opt_log = run_dir / "mol" / "s0_xtb_opt" / "xtb_opt.out"
    assert opt_log.exists()
    opt_log.unlink()

    tools.calls.clear()
    assert _run(run_dir, source, "--recalc") == 0

    assert [name for name, _ in tools.calls].count("xtb") == 1, (
        "a stage whose log is missing must be computed again, "
        f"got {tools.calls}"
    )


# The same real xTB 6.7.1 --opt log as above, ending the way xTB ends a run
# that failed: its "#ERROR!" line and "abnormal termination of xtb" in place of
# the normal end (the form tests/fixtures/science_workspace/run_d.out carries).
_REAL_XTB_OPT_ABNORMAL_EXCERPT = _REAL_XTB_OPT_EXCERPT.replace(
    "normal termination of xtb\n",
    "          #ERROR! SCF not converged\n"
    "          abnormal termination of xtb\n",
)


def _end_the_opt_log_with(run_dir: Path, text: str) -> None:
    opt_log = run_dir / "mol" / "s0_xtb_opt" / "xtb_opt.out"
    assert opt_log.exists()
    opt_log.write_text(text, encoding="utf-8")


def test_recalc_recomputes_a_stage_whose_log_ended_abnormally(workspace):
    """Red on main: "abnormal termination of xtb" contains the normal phrase,
    so a stamped stage whose xTB run failed counted as finished and was kept."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    assert "abnormal termination of xtb" in _REAL_XTB_OPT_ABNORMAL_EXCERPT
    _end_the_opt_log_with(run_dir, _REAL_XTB_OPT_ABNORMAL_EXCERPT)

    tools.calls.clear()
    assert _run(run_dir, source, "--recalc") == 0

    assert [name for name, _ in tools.calls].count("xtb") == 1, (
        "a stage whose xTB log ended abnormally must be computed again, "
        f"got {tools.calls}"
    )


def test_recalc_still_keeps_a_stage_whose_log_ended_normally(workspace):
    """Control (green on main and on the branch): the same log rewritten with
    its normal end is still a finished stage."""
    run_dir, source, tools = workspace

    assert _run(run_dir, source) == 0
    _end_the_opt_log_with(run_dir, _REAL_XTB_OPT_EXCERPT)

    tools.calls.clear()
    assert _run(run_dir, source, "--recalc") == 0

    assert [name for name, _ in tools.calls].count("xtb") == 0, tools.calls
