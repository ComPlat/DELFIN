"""A classic run whose single ORCA job failed exits non-zero and says why.

Task item (3): the same rule as the OCCUPIER stage, for a classic (non-OCCUPIER)
run whose ORCA job failed. Before the fix the classic phase warned
"Classic workflows completed with issues; continuing"
(delfin/workflows/pipeline.py:656) and ``delfin/cli.py`` dropped the
result on the floor -- exit 0, a finished-looking DELFIN.txt.

The seam: ``cli.run_classic_phase`` monkeypatched to return the scheduler's
own failure record (``WorkflowRunResult.failed``, exactly what
``execute_classic_workflows`` builds from ``manager.failed_jobs``,
delfin/workflows/engine/classic.py:1974). No ORCA runs.
"""

from __future__ import annotations

import os
import re

import pytest


_BASE = {
    "input_file": "input.txt",
    "charge": "0",
    "solvent": "water",
    "method": "classic",
    "smiles_converter": "NORMAL",
    "global_optimizer": "none",
    "XTB_preOPT": "no",
    "IMAG": "no",
    "calc_initial": "yes",
    "oxidation_steps": "",
    "reduction_steps": "",
    "ESD_modul": "no",
    "hyperpol_xTB": "no",
    "tadf_xTB": "no",
    "co2_coordination": "off",
    "thermodynamics": "no",
    "ESD_modus": "tddft",
}

_GEOMETRY = (
    "O  0.0000  0.0000  0.1173\n"
    "H  0.0000  0.7572 -0.4692\n"
    "H  0.0000 -0.7572 -0.4692\n"
)


def _control_text(**overrides: str) -> str:
    """The shipped template with *overrides* applied, key by key."""
    from delfin.define import TEMPLATE

    text = TEMPLATE
    for key, value in {**_BASE, **overrides}.items():
        if not re.search(rf"(?m)^{re.escape(key)}\s*=.*$", text):
            continue
        text, count = re.subn(
            rf"(?m)^{re.escape(key)}\s*=.*$", f"{key}={value}", text)
        assert count == 1, f"{key} does not appear exactly once in the template"
    return text


def _workspace(tmp_path, **overrides):
    ws = tmp_path / ("classic_failed_orca")
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "CONTROL.txt").write_text(_control_text(**overrides), encoding="utf-8")
    (ws / "input.txt").write_text(_GEOMETRY, encoding="utf-8")
    return ws


@pytest.fixture()
def run_control(tmp_path, monkeypatch):
    """Run ``delfin <workspace>`` with the classic phase returning a failure.

    ``run_classic_phase`` is replaced by a recorder that returns the
    WorkflowRunResult the scheduler itself produces for a failed job --
    the seam of ``tests/test_a_control_files_physics_reaches_the_lint.py``,
    extended with the phase's return value.
    """
    import delfin.cli as cli

    cli._load_full_cli_dependencies()

    def _record(ctx):
        from delfin.workflows.engine.classic import WorkflowRunResult
        return {
            "result": WorkflowRunResult(
                # The scheduler names the main job 'classic_initial'
                # (classic.py:2175) and injects 'scheduler_error' itself when
                # the whole scheduler crashes (classic.py:1978/:2067).
                failed={"classic_initial": "RuntimeError: ORCA execution error"},
            ),
            "ground_multiplicity": ctx.multiplicity,
        }

    monkeypatch.setattr(cli, "run_classic_phase", _record)
    monkeypatch.setattr(cli, "run_manual_phase", lambda ctx: True)
    # cli.main sets DELFIN_FFFREE_* construction flags from os.environ; a
    # leftover from another test would change what the next one builds.
    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}

    def _run(**overrides) -> tuple:
        ws = _workspace(tmp_path, **overrides)
        try:
            rc = cli.main([str(ws), "--no-cleanup"])
        except SystemExit as exc:
            rc = int(exc.code) if exc.code is not None else 0
        finally:
            for key in [k for k in os.environ if k.startswith("DELFIN_")]:
                if key not in env_before:
                    del os.environ[key]
            os.environ.update(env_before)
        return rc, ws

    return _run


def test_a_classic_run_whose_orca_job_failed_exits_non_zero(run_control):
    """The CLI must carry the scheduler's failure record into the exit code:
    a classic run whose single ORCA job failed has no result, and DELFIN.txt
    must say so instead of reading as a finished run."""
    rc, ws = run_control()
    assert rc != 0, (
        "classic phase returned a failed ORCA job but the CLI exited 0 -- "
        "the failure was swallowed between the scheduler and the exit"
    )
    report = ws / "DELFIN.txt"
    assert report.exists(), "DELFIN.txt must carry the failure line"
    assert "Run failed: no result" in report.read_text(encoding="utf-8")
    assert "RuntimeError: ORCA execution error" in report.read_text(encoding="utf-8")


def test_a_classic_run_whose_scheduler_crashed_exits_non_zero(run_control, monkeypatch):
    """R1: the scheduler itself injects 'scheduler_error' into ``failed``
    when the whole scheduler crashes (classic.py:1978/:2067). That case must
    exit non-zero too — a crashed scheduler produces no result, so a
    finished-looking report would be the same bug class as item (3)."""
    import delfin.cli as cli

    cli._load_full_cli_dependencies()

    def _record(ctx):
        from delfin.workflows.engine.classic import WorkflowRunResult
        return {
            "result": WorkflowRunResult(
                failed={"scheduler_error": "RuntimeError: scheduler crashed"},
            ),
            "ground_multiplicity": ctx.multiplicity,
        }

    monkeypatch.setattr(cli, "run_classic_phase", _record)
    monkeypatch.setattr(cli, "run_manual_phase", lambda ctx: True)
    rc, ws = run_control()
    assert rc != 0, (
        "scheduler_error present but the CLI exited 0 -- the scheduler "
        "crash was swallowed"
    )
    report = ws / "DELFIN.txt"
    assert "scheduler_error" in report.read_text(encoding="utf-8"), (
        "DELFIN.txt must name scheduler_error as the first error"
    )
